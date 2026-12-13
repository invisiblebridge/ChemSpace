"""The environment vector E: the physical conditions a network is evaluated in."""

from __future__ import annotations

from dataclasses import dataclass, replace

# UMIST RATE22 normalises cosmic-ray rates to a total electron production rate
# zeta_0 = 1.36e-17 s^-1 (Millar et al. 2024, Sect. 2.2).
ZETA_REF = 1.36e-17
SECONDS_PER_YEAR = 3.15576e7


@dataclass(frozen=True)
class Environment:
    """Physical conditions for a single-point (0-D) chemical model.

    Abundances in ChemSpace are fractional abundances relative to ``n_H2``.
    """

    name: str
    temperature: float          # gas kinetic temperature, K
    n_H2: float                 # H2 number density used as the abundance reference, cm^-3
    zeta: float                 # cosmic-ray ionisation rate, s^-1
    A_V: float                  # visual extinction, mag
    G0: float = 1.0             # UV field scaling relative to the standard ISRF
    albedo: float = 0.5         # FUV dust albedo omega for cosmic-ray-induced photons
    h2_grain_k0: float = 5.2e-17  # H2 formation on grains: k = k0 (T/300)^0.5 cm^3 s^-1, per n_H
    grain: object | None = None   # surface.GrainModel; used only by networks with surface chemistry

    @property
    def n_H(self) -> float:
        """Total hydrogen nuclei density, assuming hydrogen is essentially all H2."""
        return 2.0 * self.n_H2

    def with_(self, **changes) -> "Environment":
        return replace(self, **changes)


# Dark-cloud parameters used by UMIST RATE22 for TMC-1 (Millar et al. 2024, Sect. 4.1).
TMC1_RATE22 = Environment(
    name="TMC-1 (RATE22 dark cloud)",
    temperature=10.0,
    n_H2=1.0e4,
    zeta=1.3e-17,
    A_V=10.0,
)

# Initial abundances for the RATE22 O-rich "low metal" TMC-1 model (Table 7 of
# Millar et al. 2024), given there relative to total H nuclei n_H. Elements start
# atomic and neutral, hydrogen almost entirely as H2. C/O = 0.44.
# Note: the machine-readable rate22_revised_CtoO_0.44.specs file lists S = 1.5e-6
# relative to H2 (i.e. 7.5e-7 per H), half the Table 7 value; we follow the paper.
RATE22_LOW_METAL_PER_NH = {
    "H2": 0.5, "H": 5.0e-5, "He": 0.09, "C": 1.4e-4, "N": 7.5e-5, "O": 3.2e-4,
    "F": 2.0e-8, "Na": 2.0e-9, "Mg": 7.0e-9, "Si": 8.0e-9, "P": 3.0e-9,
    "S": 1.5e-6, "Cl": 4.0e-9, "Fe": 3.0e-9,
}


def initial_abundances_per_H2(per_nH: dict[str, float]) -> dict[str, float]:
    """Convert abundances relative to n_H into abundances relative to n(H2)."""
    return {k: 2.0 * v for k, v in per_nH.items()}
