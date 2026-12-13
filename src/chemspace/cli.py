"""Command-line entry point: ``chemspace baseline | loop | record``."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from .environment import RATE22_LOW_METAL_PER_NH, TMC1_RATE22, initial_abundances_per_H2
from .judge import best_time, judge
from .kinetics import compile_model, run
from .library import Library, PropertyRecord
from .loop import DiscoveryLoop, validate_against_source_model
from .network import extend_network, load_extension_csv, load_umist_rates
from .observations import load_observations, merge_observations

ROOT = Path(__file__).resolve().parents[2]
RATES = ROOT / "data" / "umist22" / "rate22_final.rates"
OBS = ROOT / "data" / "observations" / "tmc1_rate22_tableA1.csv"
LIBRARY = ROOT / "library" / "library.jsonl"
RUNS = ROOT / "runs"
SURFACE = ROOT / "data" / "surface"


def _setup(args):
    net = load_umist_rates(RATES)
    for ext in args.ext or []:
        net, rep = extend_network(net, load_extension_csv(ext), replace_duplicates=args.replace_duplicates)
        print(f"extension {Path(ext).name}: +{len(rep.added)} reactions, +{len(rep.new_species)} species, "
              f"{len(rep.rejected_unbalanced)} rejected (unbalanced), {len(rep.duplicates_of_base)} duplicates of base"
              + (" (replaced)" if args.replace_duplicates else " (kept base)")
              + f", {len(rep.ranges_merged)} added as new temperature ranges of base reactions")
        for r, why in rep.rejected_unbalanced:
            print(f"  rejected {r.notes['id']}: {r.label}: {'; '.join(why)}")
        for d in rep.dead_ends:
            print(f"  warning: {d}")
    obs = load_observations(OBS)
    for extra in args.obs or []:
        obs = merge_observations(obs, load_observations(extra))
    x0 = initial_abundances_per_H2(RATE22_LOW_METAL_PER_NH)
    env = TMC1_RATE22
    if args.grains:
        from .surface import GrainModel, add_grain_chemistry, load_binding_energies
        net, grep = add_grain_chemistry(net, load_binding_energies(SURFACE / "binding_energies.csv"),
                                        SURFACE / "grain_reactions.csv")
        env = TMC1_RATE22.with_(grain=GrainModel(cd_efficiency=args.cd))
        print(f"grain chemistry: {grep.n_freeze} freeze-out, {grep.n_desorb} desorption, {grep.n_lh} surface reactions, "
              f"{grep.n_cd} chemical-desorption channels (f_CD = {args.cd}); {len(grep.skipped)} reactions skipped")
    return net, obs, x0, env


def cmd_baseline(args) -> None:
    net, obs, x0, env = _setup(args)
    lib = Library(LIBRARY)
    net = lib.apply(net)
    print(net.summary())
    t = time.time()
    clamp = dict((kv.split("=")[0], float(kv.split("=")[1])) for kv in (args.clamp or []))
    if clamp:
        print("COUNTERFACTUAL: holding " + ", ".join(f"{k} = {v:.2e}" for k, v in clamp.items()) + " (not a prediction)")
    res = run(compile_model(net, env, clamp=clamp), x0)
    print(f"solved in {time.time() - t:.1f} s: {res.message}")
    v = validate_against_source_model(res, obs, 1.6e5)
    print(f"vs published RATE22 model at 1.6e5 yr: median |dlog| {v['median_abs_dex']:.2f} dex, "
          f"{v['frac_within_factor2']:.0%} within x2, {v['frac_within_factor10']:.0%} within x10 ({v['n_species']} species)")
    for jj, label in ((judge(res, obs, 1.6e5), "at 1.6e5 yr"), (best_time(res, obs), "best fit")):
        print(f"{label:>12}: t={jj.time_yr:.2e} yr  D={jj.D:.2f}  D_red={jj.D_red:.2f}  N_R={jj.N_R}  "
              f"N(within x10)={jj.N_within_10}/{jj.n_detected}")
    print("published RATE22 at 1.6e5 yr: D=1.89 D_red=1.41 N_R=9 N=55/134")
    if args.targets:
        jj = best_time(res, obs)
        print(f"targets at best time {jj.time_yr:.2e} yr:")
        for sp in args.targets.split(","):
            v = jj.verdict(sp)
            if v is None:
                print(f"  {sp:12s} not in network or not observed")
            else:
                lim = "<" if v.upper_limit else " "
                print(f"  {sp:12s} observed {lim}{v.observed:.2e}  model {v.predicted:.2e}  dlog {v.log_diff:+.2f}")


def cmd_loop(args) -> None:
    net, obs, x0, env = _setup(args)
    loop = DiscoveryLoop(net, env, x0, obs, Library(LIBRARY), RUNS / args.run_name)
    targets = args.targets.split(",") if args.targets else None
    it = loop.iterate(n_samples=args.samples, workers=args.workers, seed=args.seed, targets=targets, top=args.top)
    d = it.decision
    print(f"iteration {it.number}: best time {it.judgement.time_yr:.2e} yr, N within x10 = "
          f"{it.judgement.N_within_10}/{it.judgement.n_detected}")
    print(f"Loop 1 (data): {len(d.loop1_species)} species; Loop 2 (structure): {len(d.loop2_species)} species")
    for i, p in enumerate(d.proposals[:5], 1):
        print(f"  {i}. {p.reaction.label}  [rung {p.rung}, priority {p.priority:.3g}]")
    print(f"report: {it.report_path}")


def cmd_record(args) -> None:
    lib = Library(LIBRARY)
    rec = lib.add(PropertyRecord(
        quantity="rate_coefficient",
        subject=args.reaction if ":" in args.reaction else f"umist:{args.reaction}",
        value={"alpha": args.alpha, "beta": args.beta, "gamma": args.gamma},
        uncertainty_factor=args.factor, method=args.method, rung=args.rung,
        provenance=args.provenance, reference=args.reference,
        valid_tmin=args.tmin, valid_tmax=args.tmax, notes=args.notes or "",
    ))
    print(f"recorded {rec.subject} ({rec.method}) in {LIBRARY}")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(prog="chemspace", description="Closed-loop computational discovery for astrochemistry")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(sp):
        sp.add_argument("--ext", action="append", help="extension network CSV (repeatable)")
        sp.add_argument("--obs", action="append", help="extra observation CSV, overrides same species (repeatable)")
        sp.add_argument("--grains", action="store_true", help="add gas-grain (surface) chemistry")
        sp.add_argument("--cd", type=float, default=0.01, help="chemical desorption efficiency (with --grains)")
        sp.add_argument("--replace-duplicates", action="store_true",
                        help="let extension rates replace base reactions with the same reactants and products")
        sp.add_argument("--targets", help="comma-separated species")
        sp.add_argument("--clamp", action="append", metavar="SPECIES=VALUE",
                        help="counterfactual: hold a species at a fixed abundance relative to H2 (baseline only)")

    bp = sub.add_parser("baseline", help="run the TMC-1 model and compare with observations and with RATE22")
    common(bp)
    bp.set_defaults(fn=cmd_baseline)

    lp = sub.add_parser("loop", help="run one iteration of the discovery loop")
    common(lp)
    lp.add_argument("--run-name", default="tmc1", help="subdirectory of runs/ for this campaign")
    lp.add_argument("--samples", type=int, default=64)
    lp.add_argument("--workers", type=int, default=None)
    lp.add_argument("--seed", type=int, default=0)
    lp.add_argument("--top", type=int, default=15)
    lp.set_defaults(fn=cmd_loop)

    rp = sub.add_parser("record", help="record a computed or measured rate coefficient in the library")
    rp.add_argument("--reaction", required=True, help="reaction key: UMIST index (e.g. 7545) or ext:<id>")
    rp.add_argument("--alpha", type=float, required=True)
    rp.add_argument("--beta", type=float, default=0.0)
    rp.add_argument("--gamma", type=float, default=0.0)
    rp.add_argument("--factor", type=float, required=True, help="1-sigma multiplicative uncertainty")
    rp.add_argument("--method", required=True)
    rp.add_argument("--rung", type=int, required=True)
    rp.add_argument("--provenance", default="computed", choices=["computed", "measured", "estimated", "literature"])
    rp.add_argument("--reference", required=True)
    rp.add_argument("--tmin", type=float)
    rp.add_argument("--tmax", type=float)
    rp.add_argument("--notes")
    rp.set_defaults(fn=cmd_record)

    args = p.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    main()
