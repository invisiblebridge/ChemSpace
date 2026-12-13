"""Tests for the five foundations: rates/QC, photochemistry, MD, surface chemistry, atmospheres.

Quantum-chemistry jobs need PySCF (WSL). They run only when CHEMSPACE_WSL_TESTS=1.
"""

import math
import os
from pathlib import Path

import numpy as np
import pytest

from chemspace import rates

ROOT = Path(__file__).resolve().parents[1]


# ---------- rate theory ----------

def test_langevin_analytic():
    k = rates.langevin(1.0, 1.0)
    assert k == pytest.approx(2 * math.pi * 4.80320471e-10 * math.sqrt(1e-24 / 1.66053906660e-24), rel=1e-9)


def test_su_chesnavich_limits():
    mu = rates.reduced_mass(29, 27)
    assert rates.su_chesnavich(2.6, 0.0, mu, 10) == pytest.approx(rates.langevin(2.6, mu))
    assert rates.su_chesnavich(2.6, 3.0, mu, 10) > rates.su_chesnavich(2.6, 3.0, mu, 300) > rates.langevin(2.6, mu)


def test_eckart_tunnelling():
    assert rates.eckart_kappa(500, 5000, 5000, 1000) == pytest.approx(rates.wigner(500, 1000), rel=0.02)
    ks = [rates.eckart_kappa(1500, 2000, 8000, T) for T in (300, 100, 50)]
    assert 1 < ks[0] < ks[1] < ks[2]


def test_fit_kooij_recovers_parameters():
    T = np.array([10, 20, 50, 100, 200, 300.0])
    k = 3e-11 * (T / 300) ** -0.7 * np.exp(-15 / T)
    f = rates.fit_kooij(T, k)
    assert f["alpha"] == pytest.approx(3e-11, rel=1e-6) and f["beta"] == pytest.approx(-0.7, abs=1e-6)
    assert f["gamma"] == pytest.approx(15, abs=1e-5)


# ---------- quantum chemistry (pure parts) ----------

def test_rotational_constants_water():
    from chemspace.qc import rotational_constants
    B = rotational_constants("O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692")["B_cm1"]
    assert B[0] == pytest.approx(27.4, abs=0.3) and B[2] == pytest.approx(9.5, abs=0.2)
    assert rotational_constants("C 0 0 0; O 0 0 1.128")["linear"]


@pytest.mark.skipif(os.environ.get("CHEMSPACE_WSL_TESTS") != "1", reason="needs PySCF under WSL")
def test_wsl_qc_water_dipole(tmp_path):
    from chemspace.jobs import Job, JobStore, WSLExecutor
    r = WSLExecutor(JobStore(tmp_path)).run(Job("qc.properties", {"atoms": "O 0 0 0.1173; H 0 0.7572 -0.4692; H 0 -0.7572 -0.4692",
                                                                  "method": "b3lyp", "basis": "aug-cc-pvdz"}))
    assert r.ok and r.outputs["dipole_D"] == pytest.approx(1.85, abs=0.1)


# ---------- jobs ----------

def test_jobs_cache_and_ids(tmp_path):
    from chemspace.jobs import Job, JobStore, LocalExecutor
    j = Job("rates.capture", {"kind": "langevin", "masses": [3.0, 12.0], "alpha_A3": 1.8})
    assert j.id == Job("rates.capture", {"masses": [3.0, 12.0], "alpha_A3": 1.8, "kind": "langevin"}).id
    ex = LocalExecutor(JobStore(tmp_path))
    r1 = ex.run(j)
    assert r1.ok and (tmp_path / j.id / "result.json").exists()
    r2 = ex.run(j)
    assert r2.finished == r1.finished          # served from cache
    bad = ex.run(Job("rates.capture", {"kind": "nonsense", "masses": [1, 1]}))
    assert not bad.ok and "nonsense" in bad.error


# ---------- photochemistry ----------

def test_draine_field_and_cross_section_normalisation():
    from chemspace import photo
    E = np.linspace(5.0, 13.6, 4000)
    total = np.trapezoid(photo.draine_field(E[E >= 6.0]), E[E >= 6.0])
    assert 1.5e8 < total < 2.5e8                 # ~2e8 photons cm^-2 s^-1 between 6 and 13.6 eV
    E2 = np.linspace(0, 20, 20001)
    sig = photo.cross_section(E2, [10.0], [0.5], fwhm_eV=0.4)
    integral_nu = np.trapezoid(sig, E2) * photo.EV_TO_HZ
    assert integral_nu == pytest.approx(0.026540 * 0.5, rel=1e-4)


# ---------- molecular dynamics ----------

def test_md_morse_frequency_and_energy_conservation():
    from chemspace import md
    De, a, re = 4.746, 1.942, 0.7414
    mH = 1.00782503
    x0 = np.array([[0, 0, 0], [0, 0, re + 0.02]])
    tr = md.run_md(md.Morse(De, a, re), x0, np.zeros_like(x0), np.array([mH, mH]), 0.05, 4000, stride=1)
    assert abs(tr.total[-1] - tr.total[0]) < 1e-5
    r = tr.positions[:, 1, 2] - tr.positions[:, 0, 2]
    crossings = np.nonzero(np.diff(np.sign(r - re)) > 0)[0]
    period_fs = np.mean(np.diff(crossings)) * 0.05
    mu = mH / 2
    nu_expected = a / (2 * math.pi * 2.99792458e10) * math.sqrt(2 * De * 1.602176634e-12 / (mu * 1.66053906660e-24)) * 1e8
    nu_md = 1 / (period_fs * 1e-15) / 2.99792458e10
    assert nu_md == pytest.approx(nu_expected, rel=0.02)


# ---------- surface chemistry ----------

@pytest.fixture(scope="module")
def gas_grain():
    from chemspace.environment import TMC1_RATE22
    from chemspace.network import load_umist_rates
    from chemspace.surface import GrainModel, add_grain_chemistry, load_binding_energies
    net, rep = add_grain_chemistry(load_umist_rates(ROOT / "data/umist22/rate22_final.rates"),
                                   load_binding_energies(ROOT / "data/surface/binding_energies.csv"),
                                   ROOT / "data/surface/grain_reactions.csv")
    return net, rep, TMC1_RATE22.with_(grain=GrainModel())


def test_surface_rates_physical(gas_grain):
    net, rep, env = gas_grain
    fr = next(r for r in net.reactions if r.key == "ext:FR-CO")
    t_freeze_yr = 1 / fr.rate_coefficient(env) / 3.15576e7
    assert 1e4 < t_freeze_yr < 1e7                     # CO depletion time at n_H2 = 1e4 cm^-3
    td = next(r for r in net.reactions if r.key == "ext:TD-CO")
    assert td.rate_coefficient(env) < 1e-30            # CO does not thermally desorb at 10 K
    hco = next(r for r in net.reactions if r.label == "#H + #CO -> #HCO" and r.rtype == "LH")
    oh = next(r for r in net.reactions if r.label == "#H + #O -> #OH" and r.rtype == "LH")
    assert hco.rate_coefficient(env) < oh.rate_coefficient(env)   # barrier slows H + CO
    assert rep.n_lh > 50 and rep.n_cd > 30


def test_gas_grain_conserves_and_forms_ice(gas_grain):
    from chemspace.environment import RATE22_LOW_METAL_PER_NH, initial_abundances_per_H2
    from chemspace.kinetics import compile_model, element_totals, run
    net, _, env = gas_grain
    m = compile_model(net, env)
    res = run(m, initial_abundances_per_H2(RATE22_LOW_METAL_PER_NH), t_end_yr=1e6, n_out=21)
    assert res.success
    e0, e1 = element_totals(m, res.x[0]), element_totals(m, res.x[-1])
    for el in ("C", "O", "N"):
        assert abs(e1[el] - e0[el]) / e0[el] < 1e-8
    assert res.abundance_at("#H2O", 1e6) > 1e-5 and res.abundance_at("CH3OH", 1e6) > 1e-11


# ---------- atmospheres ----------

def test_chapman_ozone_layer():
    from chemspace.atmosphere import chapman_column
    r = chapman_column().steady_state({"O": 1e-12, "O3": 1e-7})
    n = r["n"]["O3"]
    z_peak = r["z_km"][np.argmax(n)]
    column_DU = np.sum(n * np.gradient(r["z_km"]) * 1e5) / 2.687e16
    assert 15 <= z_peak <= 40 and 200 < column_DU < 800
    assert r["z_km"][np.argmax(r["x"]["O3"])] > z_peak        # mixing-ratio peak above number-density peak
