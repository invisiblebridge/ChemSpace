"""Quantum chemistry: molecular properties and reaction energetics from electronic structure.

Backend: PySCF (Linux; on Windows, jobs run under WSL via ``jobs.WSLExecutor``).
PySCF is imported lazily so the rest of ChemSpace does not depend on it.

A molecule spec is a dict:
    {"atoms": "O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469",   # Å, ';'-separated
     "charge": 0, "spin": 0,          # spin = 2S (number of unpaired electrons)
     "method": "b3lyp",               # hf | mp2 | ccsd | ccsd(t) | any DFT functional name
     "basis": "def2-svp"}

Job kinds (see jobs.py): qc.energy, qc.optimize, qc.frequencies, qc.properties, qc.binding_energy.
Everything returned carries the method, basis and PySCF version for provenance.
"""

from __future__ import annotations

import math

import numpy as np

HARTREE_TO_K = 315775.02480407
HARTREE_TO_EV = 27.211386245988
BOHR_TO_A = 0.529177210903
AU_POL_TO_A3 = 0.148184711
AU_DIPOLE_TO_D = 2.541746473

# Most abundant isotope masses (amu) for rotational constants.
ISOTOPE_MASS = {"H": 1.00782503, "D": 2.01410178, "He": 4.00260325, "C": 12.0, "N": 14.00307401,
                "O": 15.99491462, "F": 18.99840316, "Na": 22.98976928, "Mg": 23.98504170,
                "Al": 26.98153853, "Si": 27.97692653, "P": 30.97376200, "S": 31.97207117,
                "Cl": 34.96885268, "Ar": 39.96238312, "Fe": 55.93493633}


def parse_atoms(atoms: str) -> list[tuple[str, np.ndarray]]:
    out = []
    for item in atoms.replace("\n", ";").split(";"):
        item = item.strip()
        if not item:
            continue
        el, *xyz = item.split()
        out.append((el, np.array([float(v) for v in xyz])))
    return out


def format_atoms(atoms: list[tuple[str, np.ndarray]]) -> str:
    return "; ".join(f"{el} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}" for el, x in atoms)


def rotational_constants(atoms: str) -> dict:
    """Rotational constants (cm^-1 and MHz) from a geometry. Pure numpy."""
    at = parse_atoms(atoms)
    m = np.array([ISOTOPE_MASS[el.split("-")[-1]] for el, _ in at])
    r = np.array([x for _, x in at])
    com = (m[:, None] * r).sum(0) / m.sum()
    r = r - com
    I = np.zeros((3, 3))
    for mi, ri in zip(m, r):
        I += mi * (np.dot(ri, ri) * np.eye(3) - np.outer(ri, ri))
    moments = np.sort(np.linalg.eigvalsh(I))             # amu Å^2
    h, c, amu = 6.62607015e-34, 2.99792458e10, 1.66053906660e-27
    linear = len(at) > 1 and moments[0] < 1e-6 * max(moments[2], 1e-12)
    used = moments[2:] if linear else [m_ for m_ in moments if m_ > 1e-6]   # linear: one B from I_perp
    B = sorted((h / (8 * math.pi ** 2 * c * Ii * amu * 1e-20) for Ii in used), reverse=True)   # cm^-1
    return {"B_cm1": B, "B_MHz": [b * 29979.2458 for b in B], "linear": bool(linear), "moments_amuA2": moments.tolist()}


# ---------------------------------------------------------------------------
# PySCF plumbing
# ---------------------------------------------------------------------------

def _pyscf():
    import pyscf  # noqa: F401  (imported lazily)
    from pyscf import cc, dft, gto, mp, scf
    return pyscf, gto, scf, dft, mp, cc


def build_mol(spec: dict):
    _, gto, *_ = _pyscf()
    return gto.M(atom=spec["atoms"], basis=spec.get("basis", "def2-svp"), charge=spec.get("charge", 0),
                 spin=spec.get("spin", 0), unit="Angstrom", verbose=0)


def mean_field(mol, method: str):
    _, _, scf, dft, _, _ = _pyscf()
    method = method.lower()
    wf_methods = {"hf", "mp2", "ccsd", "ccsd(t)"}
    if method in wf_methods:
        mf = scf.RHF(mol) if mol.spin == 0 else scf.UHF(mol)
    else:
        mf = dft.RKS(mol) if mol.spin == 0 else dft.UKS(mol)
        mf.xc = method
    mf.conv_tol = 1e-10
    return mf


def total_energy(spec: dict) -> tuple[float, object]:
    """Total electronic energy (Hartree) at the requested level, and the converged mean field."""
    _, _, _, _, mp, cc = _pyscf()
    mol = build_mol(spec)
    method = spec.get("method", "b3lyp").lower()
    mf = mean_field(mol, method)
    e = mf.kernel()
    if not mf.converged:
        raise RuntimeError("SCF did not converge")
    if method == "mp2":
        e = mp.MP2(mf).run().e_tot
    elif method in ("ccsd", "ccsd(t)"):
        mycc = cc.CCSD(mf).run()
        e = mycc.e_tot + (mycc.ccsd_t() if method == "ccsd(t)" else 0.0)
    return float(e), mf


def _software() -> dict:
    pyscf, *_ = _pyscf()
    return {"pyscf": pyscf.__version__}


# ---------------------------------------------------------------------------
# Job entry points
# ---------------------------------------------------------------------------

def energy_job(spec: dict) -> dict:
    e, _ = total_energy(spec)
    return {"energy_Eh": e, "method": spec.get("method", "b3lyp"), "basis": spec.get("basis", "def2-svp"),
            "_software": _software()}


def optimize_job(spec: dict) -> dict:
    from pyscf.geomopt.geometric_solver import optimize
    mol = build_mol(spec)
    mf = mean_field(mol, spec.get("method", "b3lyp"))
    mol_eq = optimize(mf, maxsteps=spec.get("maxsteps", 100))
    coords = mol_eq.atom_coords(unit="Angstrom")
    atoms = format_atoms([(mol_eq.atom_symbol(i), coords[i]) for i in range(mol_eq.natm)])
    e, _ = total_energy({**spec, "atoms": atoms})
    return {"atoms": atoms, "energy_Eh": e, "method": spec.get("method", "b3lyp"), "basis": spec.get("basis", "def2-svp"),
            "rotational": rotational_constants(atoms), "_software": _software()}


def frequencies_job(spec: dict) -> dict:
    """Harmonic frequencies (cm^-1; imaginary ones reported as negative) and ZPE (K)."""
    from pyscf.hessian import thermo
    mol = build_mol(spec)
    mf = mean_field(mol, spec.get("method", "b3lyp"))
    mf.kernel()
    hess = mf.Hessian().kernel()
    res = thermo.harmonic_analysis(mol, hess)
    f = np.asarray(res["freq_wavenumber"])
    freqs = [float(-abs(v.imag)) if np.iscomplexobj(f) and abs(v.imag) > 1e-6 else float(np.real(v)) for v in f]
    real = [v for v in freqs if v > 0]
    return {"freqs_cm1": freqs, "n_imaginary": sum(v < 0 for v in freqs),
            "zpe_K": 0.5 * sum(real) * 1.438776877, "energy_Eh": float(mf.e_tot),
            "method": spec.get("method", "b3lyp"), "basis": spec.get("basis", "def2-svp"), "_software": _software()}


def properties_job(spec: dict) -> dict:
    """Dipole moment (D), static isotropic polarisability (Å^3, finite field) and rotational constants."""
    mol = build_mol(spec)
    method = spec.get("method", "b3lyp")
    mf = mean_field(mol, method)
    mf.kernel()
    dip = np.asarray(mf.dip_moment(unit="Debye", verbose=0))
    # finite-field polarisability: H' = F . r (electrons), central differences
    F = spec.get("field_au", 1e-3)
    charges = mol.atom_charges()
    orig = (charges[:, None] * mol.atom_coords()).sum(0) / charges.sum()
    with mol.with_common_orig(orig):
        r = mol.intor_symmetric("int1e_r", comp=3)
    h0 = mf.get_hcore()
    alpha = np.zeros((3, 3))
    for j in range(3):
        mus = []
        for s in (+1, -1):
            m2 = mean_field(mol, method)
            m2.get_hcore = (lambda *a, s=s, j=j: h0 + s * F * r[j])
            m2.kernel(dm0=mf.make_rdm1())
            mus.append(np.asarray(m2.dip_moment(unit="AU", verbose=0)))
        alpha[:, j] = (mus[0] - mus[1]) / (2 * F)
    iso = float(np.trace(alpha) / 3 * AU_POL_TO_A3)
    return {"dipole_D": float(np.linalg.norm(dip)), "dipole_vector_D": dip.tolist(),
            "polarizability_A3": iso, "polarizability_tensor_au": alpha.tolist(),
            "rotational": rotational_constants(spec["atoms"]), "energy_Eh": float(mf.e_tot),
            "method": method, "basis": spec.get("basis", "def2-svp"), "_software": _software()}


def binding_energy_job(inp: dict) -> dict:
    """Binding energy of an adsorbate to a (water-ice) cluster: Eb = E(surf) + E(ads) - E(complex).

    inputs: surface (atoms), adsorbate (atoms), charge/spin for the adsorbate, method, basis,
    counterpoise (bool, Boys-Bernardi correction with ghost atoms). Positive = bound. Returned in K.
    The geometry is taken as given (optimise the complex first with qc.optimize).
    """
    base = {k: inp[k] for k in ("method", "basis") if k in inp}
    ads_q, ads_s = inp.get("charge", 0), inp.get("spin", 0)
    e_cx, _ = total_energy({**base, "atoms": inp["surface"] + "; " + inp["adsorbate"], "charge": ads_q, "spin": ads_s})
    if inp.get("counterpoise", True):
        ghost = lambda atoms: "; ".join(f"ghost-{a.split()[0]} {' '.join(a.split()[1:])}" for a in atoms.split(";") if a.strip())
        e_s, _ = total_energy({**base, "atoms": inp["surface"] + "; " + ghost(inp["adsorbate"])})
        e_a, _ = total_energy({**base, "atoms": inp["adsorbate"] + "; " + ghost(inp["surface"]), "charge": ads_q, "spin": ads_s})
    else:
        e_s, _ = total_energy({**base, "atoms": inp["surface"]})
        e_a, _ = total_energy({**base, "atoms": inp["adsorbate"], "charge": ads_q, "spin": ads_s})
    eb = (e_s + e_a - e_cx) * HARTREE_TO_K
    return {"binding_energy_K": float(eb), "E_complex_Eh": e_cx, "E_surface_Eh": e_s, "E_adsorbate_Eh": e_a,
            "counterpoise": inp.get("counterpoise", True), "method": base.get("method", "b3lyp"),
            "basis": base.get("basis", "def2-svp"), "_software": _software()}
