import math
from pathlib import Path

import numpy as np
import pytest

from chemspace.environment import (RATE22_LOW_METAL_PER_NH, TMC1_RATE22, ZETA_REF, Environment,
                                   initial_abundances_per_H2)
from chemspace.judge import judge
from chemspace.kinetics import charge_total, compile_model, element_totals, run
from chemspace.library import Library, PropertyRecord
from chemspace.network import Network, RateFit, Reaction, check_balance, load_umist_rates
from chemspace.observations import load_observations
from chemspace.species import parse_species

ROOT = Path(__file__).resolve().parents[1]
RATES = ROOT / "data" / "umist22" / "rate22_final.rates"
OBS = ROOT / "data" / "observations" / "tmc1_rate22_tableA1.csv"


# ---------- species ----------

@pytest.mark.parametrize("name,charge,comp", [
    ("HCO+", 1, {"H": 1, "C": 1, "O": 1}),
    ("C4H-", -1, {"C": 4, "H": 1}),
    ("CH3OCH3", 0, {"C": 2, "H": 6, "O": 1}),
    ("HC11N", 0, {"H": 1, "C": 11, "N": 1}),
    ("SiH3", 0, {"Si": 1, "H": 3}),
    ("c-C3H2", 0, {"C": 3, "H": 2}),
])
def test_parse_species(name, charge, comp):
    s = parse_species(name)
    assert s.charge == charge
    assert dict(s.composition) == comp


def test_electron_and_bad_names():
    assert parse_species("e-").charge == -1
    with pytest.raises(ValueError):
        parse_species("Xx2")


# ---------- network ----------

@pytest.fixture(scope="module")
def umist():
    return load_umist_rates(RATES)


def test_umist_counts_and_balance(umist):
    assert len(umist.reactions) == 8767          # every line, including the repaired line 5488
    assert len(umist.species) == 737
    assert not [r for r in umist.reactions if check_balance(r, umist.species)]


def test_rate_formulas():
    env = Environment("t", temperature=10.0, n_H2=1e4, zeta=2 * ZETA_REF, A_V=2.0, G0=1.0)
    fit = RateFit(alpha=1e-10, beta=-0.5, gamma=20.0, tmin=10, tmax=300)
    two = Reaction(1, "NN", ("A", "B"), ("C",), [fit])
    assert two.rate_coefficient(env) == pytest.approx(1e-10 * (10 / 300) ** -0.5 * math.exp(-2.0))
    cp = Reaction(2, "CP", ("A",), ("A+", "e-"), [RateFit(1e-17, 0, 0, 10, 41000)], pseudo="CRP")
    assert cp.rate_coefficient(env) == pytest.approx(2e-17)
    ph = Reaction(3, "PH", ("A",), ("B",), [RateFit(1e-9, 0, 1.7, 10, 41000)], pseudo="PHOTON")
    assert ph.rate_coefficient(env) == pytest.approx(1e-9 * math.exp(-3.4))
    cr = Reaction(4, "CR", ("A",), ("B",), [RateFit(1.3e-17, 0, 250, 10, 41000)], pseudo="CRPHOT")
    assert cr.rate_coefficient(env) == pytest.approx(1.3e-17 * 250 / 0.5 * 2)


def test_extrapolation_flag():
    r = Reaction(1, "NN", ("A", "B"), ("C",), [RateFit(1e-10, 0, 0, 50, 300)])
    assert r.select_fit(10.0)[1] is True
    assert r.select_fit(100.0)[1] is False


# ---------- kinetics ----------

def test_analytic_two_body_decay():
    """A + B -> C with x_B >> x_A: x_A decays exponentially at rate k n x_B."""
    species = {s: parse_species(s) for s in ("H", "He", "HeH+", "H+")}
    k = 1e-10
    rx = [Reaction(1, "IN", ("H", "He"), ("HeH+", "H+"), [RateFit(k, 0, 0, 1, 1e5)])]
    # (element/charge balance is irrelevant for this numerical test)
    net = Network("toy", rx, species)
    env = Environment("toy", 10.0, 1e4, 0.0, 10.0, h2_grain_k0=0.0)
    m = compile_model(net, env)
    res = run(m, {"H": 1e-8, "He": 1.0}, t_end_yr=10.0, t_start_yr=0.1, n_out=20, rtol=1e-9, atol=1e-30)
    t_s = res.times_yr * 3.15576e7
    expect = 1e-8 * np.exp(-k * 1e4 * t_s)
    assert np.allclose(res.abundance("H"), expect, rtol=1e-4, atol=1e-20)


def test_tmc1_conservation_and_reference(umist):
    m = compile_model(umist, TMC1_RATE22)
    res = run(m, initial_abundances_per_H2(RATE22_LOW_METAL_PER_NH), t_end_yr=1e6, n_out=31)
    assert res.success
    e0, e1 = element_totals(m, res.x[0]), element_totals(m, res.x[-1])
    for el, v in e0.items():
        if v > 0:
            assert abs(e1[el] - v) / v < 1e-9, el
    assert abs(charge_total(m, res.x[-1])) < 1e-12
    # CO takes up most carbon; published RATE22 model gives 1.7e-4 at 1.6e5 yr.
    assert res.abundance_at("CO", 1.6e5) == pytest.approx(1.7e-4, rel=0.1)


# ---------- judge ----------

def test_judge_reproduces_rate22_table8():
    """Feeding the paper's own model column through our judge must give its Table 8 values."""
    obs = load_observations(OBS)
    assert len(obs) == 149 and sum(not o.upper_limit for o in obs) == 134
    det = np.array([np.log10(o.source_model / o.value) for o in obs if not o.upper_limit])
    assert np.mean(np.abs(det)) == pytest.approx(1.89, abs=0.01)
    keep = det[np.abs(det) <= 4]
    assert np.mean(np.abs(keep)) == pytest.approx(1.41, abs=0.015)
    assert det.size - keep.size == 9
    assert int(np.sum(np.abs(det) <= 1)) == 55


# ---------- library ----------

def test_library_roundtrip_and_apply(tmp_path, umist):
    lib = Library(tmp_path / "lib.jsonl")
    with pytest.raises(ValueError):
        lib.add(PropertyRecord("rate_coefficient", "umist:1", {"alpha": 1}, 2.0, "", 1, "computed", "x"))
    target = umist.reactions[0]
    lib.add(PropertyRecord("rate_coefficient", f"umist:{target.index}", {"alpha": 7e-10, "beta": 0.0, "gamma": 0.0},
                           1.3, "test method", 3, "computed", "unit-test"))
    net2 = lib.apply(umist)
    r2 = next(r for r in net2.reactions if r.index == target.index)
    assert r2.fits[0].alpha == 7e-10 and r2.uncertainty_factor(10.0) == 1.3
    assert umist.reactions[0].fits[0].alpha != 7e-10   # original network untouched


# ---------- sensitivity ----------

def test_noise_threshold_corrects_for_many_reactions():
    from chemspace.sensitivity import SensitivityResult
    s = SensitivityResult(1.0, ["A"], list(range(8767)), np.zeros(8767), np.zeros((96, 8767)), np.zeros((96, 1)), 0)
    assert 0.44 < s.noise_level() < 0.49


# ---------- extensions ----------

def test_positional_isomer_names():
    a, b = parse_species("1-C10H7CN"), parse_species("2-C10H7CN")
    assert a.isomer == "1" and b.isomer == "2" and a.composition == b.composition
    assert parse_species("c-C9H8").composition == {"C": 9, "H": 8}


def test_extension_merge(tmp_path, umist):
    from chemspace.network import EXTENSION_COLUMNS, extend_network, load_extension_csv
    rows = [
        # new species, sourced: formed and destroyed
        "X1,NN,CN,C10H8,1-C10H7CN,H,,,1e-10,0,0,10,300,M,1.5,10.0/test,Test 2020,",
        "X2,IN,C+,1-C10H7CN,C10H7CN+,C,,,1e-9,-0.5,0,10,300,E,10,,Capture estimate,analogy",
        "X3,NN,C6H5,CH2CHCCH,C10H8,H,,,1e-11,0,0,10,300,C,3,,Calc 2021,",
        # unbalanced: must be rejected
        "X4,NN,CN,C10H8,C10H7CN,,,,1e-10,0,0,10,300,M,1.5,,Bad,",
        # duplicate of a RATE22 reaction (CN + C6H6 -> C6H5CN + H)
        "X5,NN,CN,C6H6,C6H5CN,H,,,9e-11,0,0,10,300,M,1.5,,Dup,",
        # missing reference: whole file must fail -> tested separately
    ]
    f = tmp_path / "ext.csv"
    f.write_text("# test\n" + ",".join(EXTENSION_COLUMNS) + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    net, rep = extend_network(umist, load_extension_csv(f))
    assert {r.notes["id"] for r in rep.added} == {"X1", "X2", "X3"}
    assert [r.notes["id"] for r, _ in rep.rejected_unbalanced] == ["X4"]
    assert [r.notes["id"] for r, _ in rep.duplicates_of_base] == ["X5"]
    assert "1-C10H7CN" in rep.new_species and "C10H8" in rep.new_species
    assert any("C10H7CN+" in d for d in rep.dead_ends)   # formed, never destroyed
    assert len(net.reactions) == len(umist.reactions) + 3
    assert next(r for r in net.reactions if r.key == "ext:X1").uncertainty_factor(10.0) == 1.5

    bad = tmp_path / "bad.csv"
    bad.write_text(",".join(EXTENSION_COLUMNS) + "\nY1,NN,CN,C10H8,1-C10H7CN,H,,,1e-10,0,0,10,300,M,1.5,,,\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no reference"):
        load_extension_csv(bad)


def test_upstream_trace_skips_recycling(umist):
    from chemspace.kinetics import trace_upstream
    m = compile_model(umist, TMC1_RATE22)
    res = run(m, initial_abundances_per_H2(RATE22_LOW_METAL_PER_NH), t_end_yr=2e5, n_out=21)
    steps = trace_upstream(m, res.x[-1], "C6H5CN", depth=3)
    assert steps[0]["main_route"] == "CN + C6H6 -> C6H5CN + H"   # not C6H5CNH+ + e- (recycling)
    assert steps[1]["species"] == "C6H6"


def test_clamp_counterfactual(umist):
    m = compile_model(umist, TMC1_RATE22, clamp={"CH3CCH": 1.2e-8})
    res = run(m, initial_abundances_per_H2(RATE22_LOW_METAL_PER_NH), t_end_yr=1e5, n_out=11)
    assert res.success
    assert np.allclose(res.abundance("CH3CCH"), 1.2e-8, rtol=1e-9)
    free = run(compile_model(umist, TMC1_RATE22), initial_abundances_per_H2(RATE22_LOW_METAL_PER_NH), t_end_yr=1e5, n_out=11)
    assert res.abundance_at("C6H5CN", 1e5) > 10 * free.abundance_at("C6H5CN", 1e5)
