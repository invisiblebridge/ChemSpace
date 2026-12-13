"""The judge: compare model predictions with observations.

Implements the RATE22 TMC-1 metrics (Millar et al. 2024, Eq. 41 and Table 8) so our
numbers can be compared directly with the published ones:

- D     : mean absolute difference of log10 abundances over detected species
- D_red : the same, excluding species off by more than 4 orders of magnitude
- N_R   : number of species excluded from D_red
- N     : number of detected species within an order of magnitude

The paper's text calls D the 'average modulus of the difference'. Its printed Eq. 41
looks like an RMS, but only the mean-absolute form reproduces Table 8 when applied
to the paper's own model column (checked: D = 1.89, D_red = 1.42, N_R = 9, N = 55).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .kinetics import Result
from .observations import Observation


@dataclass
class SpeciesVerdict:
    species: str
    observed: float
    predicted: float
    upper_limit: bool
    log_diff: float               # log10(predicted / observed)
    sigma_dex: float

    @property
    def agrees_factor10(self) -> bool:
        if self.upper_limit:
            return self.log_diff <= 1.0
        return abs(self.log_diff) <= 1.0


@dataclass
class Judgement:
    time_yr: float
    D: float
    D_red: float
    N_R: int
    N_within_10: int
    n_detected: int
    verdicts: list[SpeciesVerdict]
    missing_species: list[str] = field(default_factory=list)

    def worst(self, n: int = 10, detected_only: bool = True) -> list[SpeciesVerdict]:
        v = [x for x in self.verdicts if not (detected_only and x.upper_limit)]
        return sorted(v, key=lambda x: -abs(x.log_diff))[:n]

    def verdict(self, species: str) -> SpeciesVerdict | None:
        return next((v for v in self.verdicts if v.species == species), None)


def judge(result: Result, observations: list[Observation], time_yr: float, floor: float = 1e-30) -> Judgement:
    x = result.at(time_yr)
    idx = result.model.index
    verdicts, missing = [], []
    for o in observations:
        if o.species not in idx:
            missing.append(o.species)
            continue
        p = max(float(x[idx[o.species]]), floor)
        verdicts.append(SpeciesVerdict(o.species, o.value, p, o.upper_limit, float(np.log10(p / o.value)), o.sigma_dex))
    det = np.array([v.log_diff for v in verdicts if not v.upper_limit])
    D = float(np.mean(np.abs(det))) if det.size else float("nan")
    keep = det[np.abs(det) <= 4.0]
    D_red = float(np.mean(np.abs(keep))) if keep.size else float("nan")
    return Judgement(
        time_yr=time_yr, D=D, D_red=D_red, N_R=int(det.size - keep.size),
        N_within_10=int(np.sum(np.abs(det) <= 1.0)), n_detected=int(det.size),
        verdicts=verdicts, missing_species=missing,
    )


def best_time(result: Result, observations: list[Observation], t_min_yr: float = 1e4, t_max_yr: float = 1e7) -> Judgement:
    """Scan output times and return the judgement with the most species within a
    factor of 10, breaking ties with the lowest D (the RATE22 'best fit' criterion)."""
    best = None
    for t in result.times_yr:
        if not (t_min_yr <= t <= t_max_yr):
            continue
        j = judge(result, observations, t)
        if best is None or (j.N_within_10, -j.D) > (best.N_within_10, -best.D):
            best = j
    return best
