"""Rate theory: from molecular properties to rate coefficients.

Rung 1 (seconds): capture theories for barrierless reactions
  - Langevin (ion + non-polar neutral)
  - Su–Chesnavich parametrised ion + dipole capture (the KIDA "ionpol" form)
  - Long-range dispersion capture for neutral + neutral (Georgievskii & Klippenstein 2005)
Rung 3 (with quantum-chemistry input): canonical transition-state theory with
  partition functions and Wigner or Eckart tunnelling corrections.
Plus fitting of any k(T) to the modified Arrhenius (Kooij) form used by UMIST/KIDA.

Units: CGS internally. Polarisability in Å^3, dipole in Debye, masses in amu,
energies in K (E/k_B) unless stated, frequencies in cm^-1.
"""

from __future__ import annotations

import math

import numpy as np
from scipy import integrate, optimize

KB = 1.380649e-16           # erg/K
H = 6.62607015e-27          # erg s
HBAR = H / (2 * math.pi)
C_LIGHT = 2.99792458e10     # cm/s
AMU = 1.66053906660e-24     # g
E_ESU = 4.80320471e-10      # statC
DEBYE = 1e-18               # statC cm
CM1_TO_K = H * C_LIGHT / KB  # 1.4388 K per cm^-1


def reduced_mass(m1_amu: float, m2_amu: float) -> float:
    return m1_amu * m2_amu / (m1_amu + m2_amu)


# ---------------------------------------------------------------------------
# Capture theories (rung 1)
# ---------------------------------------------------------------------------

def langevin(alpha_A3: float, mu_amu: float) -> float:
    """Langevin rate (cm^3 s^-1) for an ion + non-polar neutral. Temperature independent."""
    alpha = alpha_A3 * 1e-24
    mu = mu_amu * AMU
    return 2 * math.pi * E_ESU * math.sqrt(alpha / mu)


def su_chesnavich(alpha_A3: float, dipole_D: float, mu_amu: float, T: float) -> float:
    """Ion + polar neutral capture rate (Su & Chesnavich 1982 parametrisation).

    k = k_L * K(x), with x = mu_D / sqrt(2 alpha k_B T):
      K = 0.4767 x + 0.6200              for x >= 2
      K = (x + 0.5090)^2 / 10.526 + 0.9754  for x < 2
    This is the form KIDA uses for its 'ionpol' reactions (Wakelam et al. 2012).
    """
    kL = langevin(alpha_A3, mu_amu)
    if dipole_D <= 0:
        return kL
    x = dipole_D * DEBYE / math.sqrt(2 * alpha_A3 * 1e-24 * KB * T)
    K = 0.4767 * x + 0.6200 if x >= 2 else (x + 0.5090) ** 2 / 10.526 + 0.9754
    return kL * K


def dispersion_capture(C6_au: float, mu_amu: float, T: float) -> float:
    """Neutral + neutral capture on a -C6/r^6 potential (cm^3 s^-1).

    k = pi * Gamma(2/3) * (2 C6 / k_B T)^(1/3) * (8 k_B T / (pi mu))^(1/2)
    (Georgievskii & Klippenstein 2005). C6 in atomic units (E_h a0^6).
    """
    eh, a0 = 4.3597447222071e-11, 5.29177210903e-9   # erg, cm
    C6 = C6_au * eh * a0 ** 6
    mu = mu_amu * AMU
    return math.pi * math.gamma(2 / 3) * (2 * C6 / (KB * T)) ** (1 / 3) * math.sqrt(8 * KB * T / (math.pi * mu))


def c6_london(alpha1_A3: float, alpha2_A3: float, ip1_eV: float, ip2_eV: float) -> float:
    """London estimate of C6 (atomic units) from polarisabilities and ionisation potentials."""
    a1, a2 = alpha1_A3 / 0.148184711, alpha2_A3 / 0.148184711   # Å^3 -> a0^3
    i1, i2 = ip1_eV / 27.211386, ip2_eV / 27.211386
    return 1.5 * a1 * a2 * i1 * i2 / (i1 + i2)


# ---------------------------------------------------------------------------
# Partition functions and transition-state theory (rung 3)
# ---------------------------------------------------------------------------

def q_trans_per_cm3(m_amu: float, T: float) -> float:
    m = m_amu * AMU
    return (2 * math.pi * m * KB * T / H ** 2) ** 1.5


def q_rot(rot_consts_cm1: list[float], T: float, sigma: int = 1) -> float:
    """Classical rigid-rotor partition function. 1 constant = linear, 3 = nonlinear, [] = atom."""
    B = [b for b in rot_consts_cm1 if b and b > 0]
    if not B:
        return 1.0
    if len(B) == 1:
        return KB * T / (sigma * H * C_LIGHT * B[0])
    A, Bb, Cc = (b * CM1_TO_K for b in B[:3])
    return math.sqrt(math.pi) / sigma * math.sqrt(T ** 3 / (A * Bb * Cc))


def q_vib(freqs_cm1: list[float], T: float) -> float:
    """Harmonic vibrational partition function, energies measured from the zero-point level."""
    q = 1.0
    for f in freqs_cm1:
        if f > 0:
            q /= 1.0 - math.exp(-f * CM1_TO_K / T)
    return q


def zpe_K(freqs_cm1: list[float]) -> float:
    return 0.5 * sum(f for f in freqs_cm1 if f > 0) * CM1_TO_K


def wigner(imag_freq_cm1: float, T: float) -> float:
    u = imag_freq_cm1 * CM1_TO_K / T
    return 1 + u * u / 24.0


def _logcosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2 * x)) - math.log(2)


def eckart_transmission(E_K, imag_freq_cm1: float, V1_K: float, V2_K: float) -> np.ndarray:
    """Transmission probability through an unsymmetric Eckart barrier (Johnston & Heicklen 1962).

    E is the energy above the reactants (K); V1 / V2 are the ZPE-corrected barrier
    heights from the reactant / product side (K); the barrier curvature is set by the
    imaginary frequency. Computed in log space so it is stable at 10 K.
    """
    E = np.atleast_1d(np.asarray(E_K, dtype=float))
    hnu = imag_freq_cm1 * CM1_TO_K
    a1, a2 = 2 * math.pi * V1_K / hnu, 2 * math.pi * V2_K / hnu
    s = 1 / math.sqrt(a1) + 1 / math.sqrt(a2)
    xi = E / V1_K
    A = 2 * np.sqrt(np.clip(a1 * xi, 0, None)) / s                      # 2*pi*a
    B = 2 * np.sqrt(np.clip(a1 * xi + a2 - a1, 0, None)) / s           # 2*pi*b (energy above products)
    D = 2 * math.sqrt(abs(a1 * a2 - math.pi ** 2 / 4))                  # 2*pi*d
    lnum = np.logaddexp(_logcosh(A - B), _logcosh(D))
    lden = np.logaddexp(_logcosh(A + B), _logcosh(D))
    P = 1 - np.exp(lnum - lden)
    P[E < max(0.0, V1_K - V2_K)] = 0.0                                  # energetically closed
    return np.clip(P, 0.0, 1.0)


def eckart_kappa(imag_freq_cm1: float, V1_K: float, V2_K: float, T: float, n: int = 40000) -> float:
    """Eckart tunnelling factor kappa(T): thermally averaged transmission relative to the
    classical over-the-barrier flux. Reliable at low T, unlike the Wigner correction."""
    if V1_K <= 0:
        return 1.0
    Es = np.linspace(0.0, V1_K + 50 * T, n)
    num = integrate.trapezoid(eckart_transmission(Es, imag_freq_cm1, V1_K, V2_K) * np.exp(-(Es - V1_K) / T), Es)
    return float(num / T)


def tst_bimolecular(T: float, barrier_K: float, reactants: list[dict], ts: dict,
                    tunnelling: str = "eckart", reverse_barrier_K: float | None = None) -> float:
    """Canonical TST rate (cm^3 s^-1) for A + B -> TS.

    Each species dict: mass (amu), rot (cm^-1 list), sigma, freqs (cm^-1, real only),
    mult (electronic degeneracy). ``barrier_K`` is the ZPE-corrected barrier.
    ``ts`` also needs 'imag' (imaginary frequency magnitude, cm^-1) for tunnelling.
    """
    def q(s, trans=True):
        qq = (q_trans_per_cm3(s["mass"], T) if trans else 1.0) * q_rot(s.get("rot", []), T, s.get("sigma", 1))
        return qq * q_vib(s.get("freqs", []), T) * s.get("mult", 1)

    q_ts = q(ts)
    q_r = 1.0
    for r in reactants:
        q_r *= q(r)
    k = KB * T / H * q_ts / q_r * math.exp(-barrier_K / T)
    if tunnelling == "wigner":
        k *= wigner(ts["imag"], T)
    elif tunnelling == "eckart":
        V2 = reverse_barrier_K if reverse_barrier_K is not None else barrier_K
        k *= eckart_kappa(ts["imag"], barrier_K, V2, T)
    return k


# ---------------------------------------------------------------------------
# Fitting to the UMIST / KIDA modified Arrhenius form
# ---------------------------------------------------------------------------

def fit_kooij(T: np.ndarray, k: np.ndarray, fix_gamma_zero: bool = False) -> dict:
    """Least-squares fit of ln k = ln alpha + beta ln(T/300) - gamma/T. Returns alpha, beta, gamma, max error."""
    T, k = np.asarray(T, float), np.asarray(k, float)
    lk = np.log(k)
    cols = [np.ones_like(T), np.log(T / 300.0)] + ([] if fix_gamma_zero else [-1.0 / T])
    A = np.vstack(cols).T
    coef, *_ = np.linalg.lstsq(A, lk, rcond=None)
    alpha, beta = math.exp(coef[0]), coef[1]
    gamma = 0.0 if fix_gamma_zero else coef[2]
    pred = alpha * (T / 300.0) ** beta * np.exp(-gamma / T)
    return {"alpha": alpha, "beta": float(beta), "gamma": float(gamma), "tmin": float(T.min()), "tmax": float(T.max()),
            "max_rel_error": float(np.max(np.abs(pred / k - 1)))}


# ---------------------------------------------------------------------------
# Job entry points
# ---------------------------------------------------------------------------

def capture_job(inp: dict) -> dict:
    """inputs: kind (ion-dipole | langevin | dispersion), masses [m1, m2] (amu), alpha_A3,
    dipole_D, C6_au, temperatures (K)."""
    mu = reduced_mass(*inp["masses"])
    Ts = inp.get("temperatures", [10, 20, 50, 100, 200, 300])
    kind = inp["kind"]
    if kind == "langevin":
        ks = [langevin(inp["alpha_A3"], mu) for _ in Ts]
    elif kind == "ion-dipole":
        ks = [su_chesnavich(inp["alpha_A3"], inp.get("dipole_D", 0.0), mu, T) for T in Ts]
    elif kind == "dispersion":
        ks = [dispersion_capture(inp["C6_au"], mu, T) for T in Ts]
    else:
        raise ValueError(kind)
    fit = fit_kooij(np.array(Ts), np.array(ks), fix_gamma_zero=True)
    return {"temperatures": Ts, "k": ks, "fit": fit, "method": f"capture theory ({kind})",
            "_software": {"chemspace.rates": "0.1"}}


def tst_job(inp: dict) -> dict:
    Ts = inp.get("temperatures", [10, 20, 50, 100, 200, 300])
    ks = [tst_bimolecular(T, inp["barrier_K"], inp["reactants"], inp["ts"], inp.get("tunnelling", "eckart"),
                          inp.get("reverse_barrier_K")) for T in Ts]
    fit = fit_kooij(np.array(Ts), np.array(ks))
    return {"temperatures": Ts, "k": ks, "fit": fit, "method": f"TST + {inp.get('tunnelling', 'eckart')} tunnelling",
            "_software": {"chemspace.rates": "0.1"}}
