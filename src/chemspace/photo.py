"""Photochemistry from first principles: electronic excitations -> cross-sections -> photorates.

Pipeline:
1. ``tddft_job`` (PySCF TDDFT / TDA): vertical excitation energies and oscillator strengths.
2. ``cross_section``: broaden each transition into an absorption cross-section sigma(E), cm^2,
   using sigma(nu) = (pi e^2 / m_e c) f g(nu)  (0.026540 cm^2 Hz per unit oscillator strength).
3. ``photorate``: integrate sigma(E) * eta(E) over a radiation field. The default is the
   Draine (1978) interstellar field, 4 pi I(E) with
   I(E) = 1.658e6 E - 2.152e5 E^2 + 6.919e3 E^3  photons cm^-2 s^-1 sr^-1 eV^-1, 5-13.6 eV,
   giving the unshielded rate alpha of the UMIST PH formula k = alpha exp(-gamma A_V).

The dust-shielding factor gamma depends on the wavelength of absorption and on the grain
extinction curve; v0.1 does not compute it (pass a value, or take one from an analogue
species). Bound-bound absorption that does not dissociate is handled by the dissociation
yield eta(E) (default: 1 above a threshold energy, 0 below).
"""

from __future__ import annotations

import math

import numpy as np

SIGMA_PREFACTOR = 0.026540          # pi e^2 / (m_e c), cm^2 Hz
EV_TO_HZ = 2.417989242e14


def draine_field(E_eV: np.ndarray) -> np.ndarray:
    """Draine (1978) ISRF as photons cm^-2 s^-1 eV^-1 (integrated over 4 pi), 5-13.6 eV, else 0."""
    E = np.asarray(E_eV, dtype=float)
    I = 1.658e6 * E - 2.152e5 * E ** 2 + 6.919e3 * E ** 3
    return np.where((E >= 5.0) & (E <= 13.6), 4 * math.pi * I, 0.0)


def cross_section(E_eV: np.ndarray, excitations_eV: list[float], osc: list[float], fwhm_eV: float = 0.5) -> np.ndarray:
    """Gaussian-broadened absorption cross-section (cm^2) on the energy grid ``E_eV``."""
    E = np.asarray(E_eV, dtype=float)
    s = fwhm_eV / (2 * math.sqrt(2 * math.log(2)))
    sigma = np.zeros_like(E)
    for e0, f in zip(excitations_eV, osc):
        g = np.exp(-0.5 * ((E - e0) / s) ** 2) / (s * math.sqrt(2 * math.pi))   # eV^-1
        sigma += SIGMA_PREFACTOR * f * g / EV_TO_HZ
    return sigma


def photorate(E_eV: np.ndarray, sigma_cm2: np.ndarray, field=draine_field, threshold_eV: float | None = None,
              yield_fn=None) -> float:
    """Unshielded photodissociation rate (s^-1) = integral sigma(E) eta(E) F(E) dE."""
    E = np.asarray(E_eV, dtype=float)
    eta = np.ones_like(E) if yield_fn is None else yield_fn(E)
    if threshold_eV is not None:
        eta = np.where(E >= threshold_eV, eta, 0.0)
    return float(np.trapezoid(sigma_cm2 * eta * field(E), E))


def tddft_job(spec: dict) -> dict:
    """inputs: molecule spec (see qc.py) + nstates, tda (bool), fwhm_eV, threshold_eV, gamma_AV (optional)."""
    from .qc import HARTREE_TO_EV, _software, build_mol, mean_field
    mol = build_mol(spec)
    mf = mean_field(mol, spec.get("method", "b3lyp"))
    mf.kernel()
    td = mf.TDA() if spec.get("tda", False) else mf.TDDFT()
    td.nstates = spec.get("nstates", 10)
    td.kernel()
    exc = [float(e * HARTREE_TO_EV) for e in td.e]
    osc = [float(f) for f in td.oscillator_strength()]
    E = np.linspace(5.0, 13.6, 2000)
    sig = cross_section(E, exc, osc, spec.get("fwhm_eV", 0.5))
    k = photorate(E, sig, threshold_eV=spec.get("threshold_eV"))
    return {"excitations_eV": exc, "oscillator_strengths": osc, "sigma_grid_eV": [5.0, 13.6, 2000],
            "sigma_peak_cm2": float(sig.max()), "photorate_ISRF_s": k,
            "umist_PH": {"alpha": k, "gamma": spec.get("gamma_AV")},
            "caveats": "vertical excitations only; dissociation yield assumed 1 above threshold; gamma not computed",
            "method": f"TD-{spec.get('method', 'b3lyp')}" + (" (TDA)" if spec.get("tda") else ""),
            "basis": spec.get("basis", "def2-svp"), "_software": _software()}
