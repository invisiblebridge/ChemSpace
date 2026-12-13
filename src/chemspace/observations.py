"""Measurements: observed abundances with uncertainties and references."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Observation:
    species: str
    value: float                   # fractional abundance relative to H2
    upper_limit: bool
    reference: str
    sigma_dex: float = 0.5         # 1-sigma observational uncertainty in log10 (default: factor ~3)
    source_model: float | None = None  # abundance from a published model (for solver validation)


def merge_observations(base: list[Observation], extra: list[Observation]) -> list[Observation]:
    """Combine observation sets; a species in ``extra`` replaces the same species in ``base``."""
    names = {o.species for o in extra}
    return [o for o in base if o.species not in names] + list(extra)


def load_observations(path: str | Path, sigma_dex: float = 0.5, sigma_floor: float = 0.3) -> list[Observation]:
    """Load an observation table (CSV with '#' comment lines).

    Required columns: species, observed, is_upper_limit. Optional: reference,
    sigma_dex, rate22_calculated. Published TMC-1 compilations rarely give per-species
    uncertainties, so ``sigma_dex`` (default 0.5 dex, a factor of ~3) is applied where
    none is given. This is a stated assumption, not a measured value.

    Published per-species errors are usually statistical only and omit the N(H2)
    uncertainty (about a factor of 2), so every sigma is floored at ``sigma_floor``.
    """
    obs = []
    with open(path, encoding="utf-8") as fh:
        rows = csv.DictReader(ln for ln in fh if not ln.startswith("#"))
        for r in rows:
            calc = r.get("rate22_calculated")
            obs.append(Observation(
                species=r["species"],
                value=float(r["observed"]),
                upper_limit=r.get("is_upper_limit", "0") in ("1", "true", "True"),
                reference=r.get("reference", "") or r.get("ref_code", ""),
                sigma_dex=max(float(r["sigma_dex"]) if r.get("sigma_dex") else sigma_dex, sigma_floor),
                source_model=float(calc) if calc not in (None, "") else None,
            ))
    return obs
