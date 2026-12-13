"""The decision policy: which calculation is worth running next?

For each species the model gets wrong, the policy decides between:

- Loop 1 (missing data): the discrepancy is within what the current rate
  uncertainties can produce, so the right move is to compute the rates that
  control it. Candidate "experiments" are ranked by expected information gain
  per unit cost, using the experiment cost ladder (programme doc, Section 2.3).
- Loop 2 (missing structure): no plausible change to the existing rates can
  explain the discrepancy, so the network itself is probably incomplete (a
  missing pathway, species or mechanism), or the physical model is wrong.

Rung costs and the method suggestions below are planning heuristics, to be
calibrated against what the library learns.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .judge import Judgement
from .kinetics import Result, flux_analysis, trace_upstream
from .network import Reaction
from .sensitivity import SensitivityResult

RUNG_COST = {1: 1.0, 2: 10.0, 3: 100.0, 4: 1000.0}
RUNG_NAME = {
    1: "rung 1: analytic / ML triage",
    2: "rung 2: DFT screening",
    3: "rung 3: high-level theory",
    4: "rung 4: laboratory measurement (partner)",
}


def suggest_experiment(r: Reaction, T: float) -> tuple[int, str]:
    """Pick the cheapest rung that could plausibly improve this rate, and a method."""
    fit, extrapolated = r.select_fit(T)
    good_already = fit.accuracy in ("A", "B")
    if r.rtype in ("TD", "CRD", "PD", "FR"):
        return 2, "Binding-energy distribution on amorphous water-ice clusters (qc.binding_energy, counterpoise-corrected)"
    if r.rtype == "LH":
        if r.notes.get("surface", {}).get("Ea", 0) > 0:
            return 3, "Surface reaction barrier on an ice cluster (DFT + CCSD(T) single points) with tunnelling (rates.tst, Eckart)"
        return 2, "Binding energies and diffusion barriers of both reactants on ice (qc.binding_energy; diffusion from MD/NEB)"
    if r.rtype == "CDES":
        return 3, "Chemical desorption probability from ab initio MD of the product's energy dissipation on ice (md.run)"
    if r.rtype in ("DR", "RR", "REA", "CP"):
        return 4, "Storage-ring / afterglow measurement of rate and product branching (theory unreliable for these)"
    if r.rtype in ("IN", "CE") and fit.gamma == 0.0:
        if good_already:
            return 4, "Already well constrained; only new low-T ion-trap or CRESU data would improve it"
        return 1, "Capture theory (Langevin / ADO / SACM with dipole from rate22_dipole.specs), then check product branching with DFT"
    if r.rtype in ("RA", "AD"):
        return 3, "Statistical (RRKM / phase-space) radiative association or associative detachment rate on a CCSD(T)-F12 surface"
    if r.rtype in ("NN", "MN", "CD", "IN", "CE"):
        if fit.gamma > 0.0 or extrapolated:
            return 3, "CCSD(T)-F12 barrier + TST with tunnelling (instanton if H-transfer) at 10 K; branching via master equation"
        return 2, "DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless"
    if r.rtype in ("PH", "CR"):
        return 2, "Excited-state (EOM-CC / MRCI) photodissociation cross-section and product channels"
    return 3, "High-level rate calculation"


@dataclass
class ExperimentProposal:
    reaction: Reaction
    rung: int
    method: str
    cost: float
    expected_gain: float          # sum over targets of rho^2 * spread^2 (dex^2): variance the rate controls
    priority: float               # expected_gain / cost
    targets: dict[str, float]     # species -> Spearman rho
    current_factor: float
    current_provenance: str
    extrapolated: bool

    def as_dict(self) -> dict:
        fit, _ = self.reaction.select_fit(10.0)
        return {
            "reaction_key": self.reaction.key, "reaction": self.reaction.label, "origin": self.reaction.origin,
            "type": self.reaction.rtype, "rung": self.rung, "method": self.method,
            "cost": self.cost, "expected_gain_dex2": round(self.expected_gain, 4),
            "priority": round(self.priority, 6), "targets": {k: round(v, 3) for k, v in self.targets.items()},
            "current_uncertainty_factor": self.current_factor, "current_provenance": self.current_provenance,
            "used_outside_validated_T_range": self.extrapolated,
            "current_reference": fit.reference, "current_doi": fit.doi,
        }


@dataclass
class StructuralQuestion:
    species: str
    log_diff: float
    model_spread_dex: float
    obs_sigma_dex: float
    producers: list[tuple[str, float]]
    destroyers: list[tuple[str, float]]
    upstream: list[dict] = field(default_factory=list)

    @property
    def question(self) -> str:
        direction = "under" if self.log_diff < 0 else "over"
        if direction == "under":
            return (f"{self.species} is {direction}produced by 10^{abs(self.log_diff):.1f}; rate uncertainties "
                    f"cannot explain it. Search for missing formation pathways or precursors (including grain-surface "
                    f"formation, which a gas-phase network lacks), or reconsider the physical conditions.")
        return (f"{self.species} is {direction}produced by 10^{abs(self.log_diff):.1f}; rate uncertainties "
                f"cannot explain it. Search for missing destruction channels, wrong product branching, "
                f"or grain-surface depletion not in a gas-phase model.")


@dataclass
class Decision:
    loop1_species: list[str]
    loop2_species: list[str]
    consistent_species: list[str]
    proposals: list[ExperimentProposal]
    structural: list[StructuralQuestion]
    notes: list[str] = field(default_factory=list)


def decide(
    judgement: Judgement,
    sens: SensitivityResult,
    result: Result,
    targets: list[str],
    T: float,
    n_proposals: int = 15,
    explain_sigma: float = 2.0,
) -> Decision:
    """Classify each target and rank experiments.

    A discrepancy counts as explainable by data (Loop 1) if
    |log_diff| <= explain_sigma * sqrt(model_spread^2 + obs_sigma^2).
    """
    loop1, loop2, ok = [], [], []
    structural = []
    x_t = result.at(judgement.time_yr)
    for sp in targets:
        v = judgement.verdict(sp)
        if v is None or v.upper_limit:
            continue
        spread = sens.spread_dex(sp)
        tol = explain_sigma * np.hypot(spread, v.sigma_dex)
        if abs(v.log_diff) <= v.sigma_dex:
            ok.append(sp)
        elif abs(v.log_diff) <= tol:
            loop1.append(sp)
        else:
            loop2.append(sp)
            fa = flux_analysis(result.model, x_t, sp, top=4)
            structural.append(StructuralQuestion(
                sp, v.log_diff, spread, v.sigma_dex,
                [(r.label, frac) for r, _, frac in fa["production"]],
                [(r.label, frac) for r, _, frac in fa["destruction"]],
                trace_upstream(result.model, x_t, sp, depth=4),
            ))

    # Rank experiments over every discrepant species: Loop 2 species still benefit from
    # better data on their key reactions, but Loop 1 species are where data alone can close the gap.
    weights = {sp: 1.0 for sp in loop1}
    weights.update({sp: 0.5 for sp in loop2})
    gain: dict[int, float] = {}
    tgt: dict[int, dict[str, float]] = {}
    noise = sens.noise_level()
    for sp, w in weights.items():
        rho = sens.correlations(sp)
        spread = sens.spread_dex(sp)
        for j in np.nonzero(np.abs(rho) > noise)[0]:
            gain[j] = gain.get(j, 0.0) + w * rho[j] ** 2 * spread ** 2
            tgt.setdefault(j, {})[sp] = float(rho[j])

    proposals = []
    for j, g in gain.items():
        r = sens.reactions[j]
        rung, method = suggest_experiment(r, T)
        fit, extrap = r.select_fit(T)
        cost = RUNG_COST[rung]
        proposals.append(ExperimentProposal(
            reaction=r, rung=rung, method=method, cost=cost, expected_gain=g,
            priority=g / cost, targets=tgt[j], current_factor=fit.uncertainty_factor,
            current_provenance=fit.provenance, extrapolated=extrap,
        ))
    proposals.sort(key=lambda p: -p.priority)

    notes = [f"Correlations below |rho| = {noise:.2f} are treated as sampling noise ({sens.n_samples} samples; family-wise 5% threshold over {len(sens.reactions)} reactions). More samples lower this threshold."]
    if sens.n_failed:
        notes.append(f"{sens.n_failed} Monte Carlo samples failed to integrate and were dropped.")
    return Decision(loop1, loop2, ok, proposals[:n_proposals], structural, notes)
