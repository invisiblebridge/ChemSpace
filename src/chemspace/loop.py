"""Orchestration: one turn of the closed discovery loop.

MODEL -> PREDICT -> JUDGE -> DECIDE -> (EXPERIMENT) -> REMEMBER -> MODEL

Autonomy level in v0.1 is *assisted* (programme doc, Section 2.5): the loop runs the
model, judges it, runs the sensitivity analysis and ranks experiments, then stops and
writes a report for a researcher. The researcher runs the chosen calculation and
records the result in the library; the next iteration uses it automatically.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .environment import Environment
from .judge import Judgement, best_time, judge
from .kinetics import Result, compile_model, element_totals, run
from .library import Library
from .network import Network
from .observations import Observation
from .policy import RUNG_NAME, Decision, decide
from .sensitivity import SensitivityResult, monte_carlo


@dataclass
class Iteration:
    number: int
    result: Result
    judgement: Judgement
    sensitivity: SensitivityResult | None
    decision: Decision | None
    report_path: Path
    timings: dict


def validate_against_source_model(result: Result, observations: list[Observation], time_yr: float) -> dict:
    """Compare our abundances with the published model values shipped in the
    observation table (for the RATE22 table: UMIST's own O-rich model at 1.6e5 yr)."""
    x = result.at(time_yr)
    d = []
    for o in observations:
        if o.source_model and o.species in result.model.index:
            ours = max(float(x[result.model.index[o.species]]), 1e-40)
            d.append((o.species, o.source_model, ours, float(np.log10(ours / o.source_model))))
    if not d:
        return {}
    ld = np.array([z[3] for z in d])
    return {
        "time_yr": time_yr, "n_species": len(d),
        "median_abs_dex": float(np.median(np.abs(ld))),
        "frac_within_factor2": float(np.mean(np.abs(ld) <= np.log10(2))),
        "frac_within_factor10": float(np.mean(np.abs(ld) <= 1)),
        "largest": sorted(d, key=lambda z: -abs(z[3]))[:8],
    }


class DiscoveryLoop:
    def __init__(self, network: Network, env: Environment, initial: dict[str, float],
                 observations: list[Observation], library: Library, workdir: str | Path):
        self.network = network
        self.env = env
        self.initial = initial
        self.observations = observations
        self.library = library
        self.workdir = Path(workdir)
        self.workdir.mkdir(parents=True, exist_ok=True)

    def _next_number(self) -> int:
        existing = [int(p.name.split("_")[1]) for p in self.workdir.glob("iteration_*") if p.name.split("_")[1].isdigit()]
        return max(existing, default=0) + 1

    def iterate(self, n_samples: int = 64, workers: int | None = None, seed: int = 0,
                targets: list[str] | None = None, top: int = 15, reference_time_yr: float | None = 1.6e5) -> Iteration:
        timings = {}
        t0 = time.time()
        net = self.library.apply(self.network)           # REMEMBER -> MODEL
        model = compile_model(net, self.env)
        result = run(model, self.initial)                # PREDICT
        timings["model_s"] = time.time() - t0

        judgement = best_time(result, self.observations)  # JUDGE
        if targets is None:
            targets = [v.species for v in judgement.verdicts if not v.upper_limit and abs(v.log_diff) > 1.0]

        t1 = time.time()
        sens = monte_carlo(net, self.env, self.initial, judgement.time_yr, n_samples, seed, workers)
        timings["sensitivity_s"] = time.time() - t1
        decision = decide(judgement, sens, result, targets, self.env.temperature, n_proposals=top)  # DECIDE

        n = self._next_number()
        out = self.workdir / f"iteration_{n:03d}"
        out.mkdir(parents=True, exist_ok=True)
        extra = {}
        if reference_time_yr:
            extra["reference_judgement"] = judge(result, self.observations, reference_time_yr)
            extra["validation"] = validate_against_source_model(result, self.observations, reference_time_yr)
        report = write_report(out, n, net, self.env, result, judgement, sens, decision, targets, timings, self.library, **extra)
        return Iteration(n, result, judgement, sens, decision, report, timings)


def _origin(p) -> str:
    return "" if p.reaction.origin == "UMIST RATE22" else f" [{p.reaction.origin}]"


def _fmt(x: float) -> str:
    return f"{x:.2e}"


def write_report(out: Path, n: int, net: Network, env: Environment, result: Result, j: Judgement,
                 sens: SensitivityResult, dec: Decision, targets: list[str], timings: dict, library: Library,
                 reference_judgement: Judgement | None = None, validation: dict | None = None) -> Path:
    act = net.activation_report(env)
    e0, e1 = element_totals(result.model, result.x[0]), element_totals(result.model, result.x[-1])
    max_drift = max((abs(e1[k] - e0[k]) / e0[k] for k in e0 if e0[k] > 0), default=0.0)
    lib_n = len(library.records())

    L = [f"# ChemSpace discovery loop — iteration {n}", ""]
    L += [f"**Environment:** {env.name}: T = {env.temperature} K, n(H2) = {env.n_H2:.1e} cm⁻³, "
          f"ζ = {env.zeta:.2e} s⁻¹, A_V = {env.A_V} mag.  ",
          f"**Network:** {net.summary()}  ",
          f"**Library records applied:** {lib_n}  ",
          f"**Solver:** {'ok' if result.success else 'FAILED: ' + result.message}; "
          f"max element drift {max_drift:.1e}; model {timings['model_s']:.1f} s, "
          f"sensitivity {timings['sensitivity_s']:.0f} s ({sens.n_samples} samples).", ""]

    L += ["## 1. Model (activate step)", "",
          f"{act['n_extrapolated']} of {act['n_reactions']} rate fits are used outside their validated "
          f"temperature range at {env.temperature} K: "
          + ", ".join(f"{k} {v}" for k, v in act["extrapolated_by_type"].items()) + ".", ""]

    if validation:
        L += ["## 2. Solver validation against the published RATE22 model", "",
              f"At {validation['time_yr']:.1e} yr, for {validation['n_species']} species: median |Δlog| = "
              f"{validation['median_abs_dex']:.2f} dex; {validation['frac_within_factor2']:.0%} within a factor of 2; "
              f"{validation['frac_within_factor10']:.0%} within a factor of 10.", "",
              "| Species | RATE22 model | ChemSpace | Δlog |", "|---|---|---|---|"]
        L += [f"| {s} | {_fmt(a)} | {_fmt(b)} | {d:+.2f} |" for s, a, b, d in validation["largest"]]
        L += [""]

    L += ["## 3. Judge: model versus TMC-1 observations", "",
          "| Time (yr) | D | D_red | N_R | N within ×10 | detected |", "|---|---|---|---|---|---|"]
    if reference_judgement:
        r = reference_judgement
        L += [f"| {r.time_yr:.1e} (RATE22 reference time) | {r.D:.2f} | {r.D_red:.2f} | {r.N_R} | {r.N_within_10} | {r.n_detected} |"]
    L += [f"| {j.time_yr:.1e} (best fit) | {j.D:.2f} | {j.D_red:.2f} | {j.N_R} | {j.N_within_10} | {j.n_detected} |", "",
          "Published RATE22 values at 1.6e5 yr: D = 1.89, D_red = 1.41, N_R = 9, N = 55 of 134 (Millar et al. 2024, Table 8).", ""]
    if j.missing_species:
        L += [f"**Observed species absent from the network ({len(j.missing_species)}):** "
              + ", ".join(j.missing_species) + ". These are Loop 2 problems at the species level: "
              "the network cannot predict them at all.", ""]
    L += ["Largest discrepancies (detected species):", "", "| Species | Observed | Model | Δlog | Model spread (dex) |", "|---|---|---|---|---|"]
    for v in j.worst(15):
        L += [f"| {v.species} | {_fmt(v.observed)} | {_fmt(v.predicted)} | {v.log_diff:+.2f} | {sens.spread_dex(v.species):.2f} |"]
    L += [""]

    L += ["## 4. Decide", "",
          f"Targets: {len(targets)} detected species off by more than a factor of 10.  ",
          f"- **Consistent within observational error:** {len(dec.consistent_species)}",
          f"- **Loop 1, missing data** (gap explainable by current rate uncertainties): {len(dec.loop1_species)} — "
          + (", ".join(dec.loop1_species) or "none"),
          f"- **Loop 2, missing structure** (gap too large for any plausible rate change): {len(dec.loop2_species)} — "
          + (", ".join(dec.loop2_species) or "none"), ""]
    L += [f"- {note}" for note in dec.notes] + [""]

    L += ["### 4.1 Loop 1: ranked calculations (experiment cost ladder)", "",
          "| # | Reaction | Type | Now (F, provenance) | Rung | Priority | Main targets (ρ) |", "|---|---|---|---|---|---|---|"]
    for i, p in enumerate(dec.proposals, 1):
        tg = ", ".join(f"{k} ({v:+.2f})" for k, v in sorted(p.targets.items(), key=lambda kv: -abs(kv[1]))[:3])
        flag = " ⚠ extrapolated" if p.extrapolated else ""
        L += [f"| {i} | `{p.reaction.label}` ({p.reaction.key}) | {p.reaction.rtype} | ×{p.current_factor:g}, "
              f"{p.current_provenance}{flag}{_origin(p)} | {p.rung} | {p.priority:.3g} | {tg} |"]
    L += ["", "Suggested methods:", ""]
    for i, p in enumerate(dec.proposals[:8], 1):
        L += [f"{i}. `{p.reaction.label}` — {RUNG_NAME[p.rung]}: {p.method}."]
    L += [""]

    L += ["### 4.2 Loop 2: structural questions", ""]
    if not dec.structural:
        L += ["None this iteration.", ""]
    for q in dec.structural:
        L += [f"**{q.species}** (Δlog {q.log_diff:+.2f}; model spread {q.model_spread_dex:.2f} dex): {q.question}", ""]
        if q.producers:
            L += ["Main production now: " + "; ".join(f"`{lab}` ({f:.0%})" for lab, f in q.producers)]
        if q.destroyers:
            L += ["Main destruction now: " + "; ".join(f"`{lab}` ({f:.0%})" for lab, f in q.destroyers)]
        if len(q.upstream) > 1:
            chain = " ← ".join(f"{s['species']} ({s['abundance']:.1e})" for s in q.upstream)
            L += ["", f"Upstream trace (main route, least-abundant precursor at each step): {chain}"]
        L += [""]

    L += ["## 5. Next step (assisted autonomy)", "",
          "Pick calculations from 4.1, run them, and record each result in the library "
          "(`chemspace record ...`). The next iteration uses them automatically. Loop 2 questions need "
          "a researcher until automated pathway search (network growth) is built.", ""]

    path = out / "report.md"
    path.write_text("\n".join(L), encoding="utf-8")
    data = {
        "iteration": n, "environment": env.__dict__, "best_time_yr": j.time_yr,
        "metrics": {"D": j.D, "D_red": j.D_red, "N_R": j.N_R, "N_within_10": j.N_within_10, "n_detected": j.n_detected},
        "loop1_species": dec.loop1_species, "loop2_species": dec.loop2_species,
        "consistent_species": dec.consistent_species, "missing_species": j.missing_species,
        "proposals": [p.as_dict() for p in dec.proposals],
        "structural_questions": [{"species": q.species, "log_diff": q.log_diff, "question": q.question,
                                  "producers": q.producers, "destroyers": q.destroyers, "upstream": q.upstream} for q in dec.structural],
        "timings": timings,
    }
    (out / "decision.json").write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")
    return path
