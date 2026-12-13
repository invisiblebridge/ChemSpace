"""Layer 3 (v0.1): reactions, rate expressions with provenance and uncertainty,
and the *activate* operation of the adaptive network engine.

Every rate fit carries its validity range, provenance (source type, DOI, reference)
and an uncertainty factor F, interpreted as the 1-sigma multiplicative factor of a
lognormal distribution (the convention used by KIDA and by Monte Carlo studies such
as Vasyunin et al. 2008).
"""

from __future__ import annotations

import math
import copy
from dataclasses import dataclass, field
from pathlib import Path

from .environment import ZETA_REF, Environment
from .species import PSEUDO_SPECIES, Species, parse_species

# UMIST accuracy codes (McElroy et al. 2013; Millar et al. 2024):
#   A: error < 25%   B: < 50%   C: within a factor of 2
#   D: within an order of magnitude   E: highly uncertain
# E has no stated bound; we use a factor of 10 as a planning value and flag it.
ACCURACY_FACTOR = {"A": 1.25, "B": 1.5, "C": 2.0, "D": 10.0, "E": 10.0}

# UMIST source-type codes for each rate fit.
SOURCE_TYPE = {"M": "measured", "C": "calculated", "E": "estimated", "L": "literature"}

# Rate-formula classes, decided by the pseudo-reactant (not the reaction-type code).
TWO_BODY, COSMIC_RAY, CR_PHOTON, PHOTON = "two-body", "cosmic-ray", "cr-photon", "photon"


@dataclass(frozen=True)
class RateFit:
    alpha: float
    beta: float
    gamma: float
    tmin: float
    tmax: float
    source_type: str = ""
    accuracy: str = ""
    doi: str = ""
    reference: str = ""
    factor: float | None = None   # explicit 1-sigma uncertainty factor (overrides the accuracy code)

    @property
    def uncertainty_factor(self) -> float:
        if self.factor is not None:
            return self.factor
        return ACCURACY_FACTOR.get(self.accuracy, 10.0)

    @property
    def provenance(self) -> str:
        return SOURCE_TYPE.get(self.source_type, self.source_type or "unknown")

    def covers(self, T: float) -> bool:
        return self.tmin <= T <= self.tmax


@dataclass
class Reaction:
    index: int
    rtype: str                       # UMIST reaction-type code (IN, NN, DR, PH, ...)
    reactants: tuple[str, ...]       # real species only (pseudo-reactants removed)
    products: tuple[str, ...]
    fits: list[RateFit]
    pseudo: str | None = None        # PHOTON / CRP / CRPHOT, if any
    origin: str = "UMIST RATE22"     # where this reaction came from (database, library, hypothesis)
    notes: dict = field(default_factory=dict)

    @property
    def key(self) -> str:
        """Stable identifier used by the library: ``umist:<index>`` or ``ext:<id>``."""
        if "id" in self.notes:
            return f"ext:{self.notes['id']}"
        return f"umist:{self.index}"

    @property
    def signature(self) -> tuple:
        """Order-independent identity of the chemical transformation."""
        return (tuple(sorted(self.reactants)), self.pseudo, tuple(sorted(self.products)))

    @property
    def formula_class(self) -> str:
        if self.rtype in ("FR", "TD", "CRD", "PD"):
            return "surface-1"
        return {None: TWO_BODY, "CRP": COSMIC_RAY, "CRPHOT": CR_PHOTON, "PHOTON": PHOTON}[self.pseudo]

    @property
    def label(self) -> str:
        lhs = list(self.reactants) + ([self.pseudo] if self.pseudo else [])
        return f"{' + '.join(lhs)} -> {' + '.join(self.products)}"

    def select_fit(self, T: float) -> tuple[RateFit, bool]:
        """Return the fit used at temperature T and whether T is outside its validity range.

        If no fit covers T, the fit with the nearest range is used and the
        extrapolation is reported (this is what the *activate* step flags).
        """
        for fit in self.fits:
            if fit.covers(T):
                return fit, False
        nearest = min(self.fits, key=lambda f: min(abs(T - f.tmin), abs(T - f.tmax)))
        return nearest, True

    def rate_coefficient(self, env: Environment, multiplier: float = 1.0) -> float:
        """Rate coefficient in cm^3 s^-1 (two-body) or s^-1 (one-body), RATE22 formulae."""
        if "surface" in self.notes:
            from .surface import surface_rate
            return surface_rate(self, env) * multiplier
        T = env.temperature
        fit, _ = self.select_fit(T)
        a, b, g = fit.alpha, fit.beta, fit.gamma
        cls = self.formula_class
        if cls == TWO_BODY:
            k = a * (T / 300.0) ** b * math.exp(-g / T)
        elif cls == COSMIC_RAY:
            k = a * env.zeta / ZETA_REF
        elif cls == CR_PHOTON:
            k = a * (T / 300.0) ** b * g / (1.0 - env.albedo) * env.zeta / ZETA_REF
        else:  # PHOTON
            k = a * env.G0 * math.exp(-g * env.A_V)
        return k * multiplier

    def uncertainty_factor(self, T: float) -> float:
        fit, extrapolated = self.select_fit(T)
        return fit.uncertainty_factor


@dataclass
class Network:
    name: str
    reactions: list[Reaction]
    species: dict[str, Species]

    @property
    def species_names(self) -> list[str]:
        return list(self.species)

    def reactions_involving(self, name: str) -> list[Reaction]:
        return [r for r in self.reactions if name in r.reactants or name in r.products]

    def activation_report(self, env: Environment) -> dict:
        """The *activate* step, v0.1: which rate fits are being used outside their
        validated temperature range in this environment."""
        T = env.temperature
        extrapolated = [r for r in self.reactions if r.select_fit(T)[1]]
        by_type: dict[str, int] = {}
        for r in extrapolated:
            by_type[r.rtype] = by_type.get(r.rtype, 0) + 1
        return {
            "temperature": T,
            "n_reactions": len(self.reactions),
            "n_extrapolated": len(extrapolated),
            "extrapolated_by_type": dict(sorted(by_type.items(), key=lambda kv: -kv[1])),
            "extrapolated": extrapolated,
        }

    def summary(self) -> str:
        types: dict[str, int] = {}
        for r in self.reactions:
            types[r.rtype] = types.get(r.rtype, 0) + 1
        t = ", ".join(f"{k}:{v}" for k, v in sorted(types.items()))
        return f"{self.name}: {len(self.species)} species, {len(self.reactions)} reactions ({t})"


def load_umist_rates(path: str | Path, name: str = "UMIST RATE22") -> Network:
    """Load a UMIST ``.rates`` file (colon-separated, RATE12/RATE22 format).

    Fields: index:type:R1:R2:P1:P2:P3:P4:NT, then NT groups of
    alpha:beta:gamma:Tmin:Tmax:source_type:accuracy:doi:reference.
    """
    reactions: list[Reaction] = []
    species: dict[str, Species] = {}

    def add_species(n: str) -> None:
        if n and n not in PSEUDO_SPECIES and n not in species:
            species[n] = parse_species(n)

    import csv

    with open(path, encoding="utf-8", errors="replace") as fh:
        def clean(ln: str) -> str:
            ln = ln.rstrip()
            # RATE22 line 5488 has a stray doubled quote ("...50%"":); repair unbalanced quotes.
            if ln.count('"') % 2:
                ln = ln.replace('"":', '":')
            return ln

        lines = (clean(ln) for ln in fh if ln.strip() and not ln.startswith("#"))
        # DOIs can contain ':' so the split must respect double quotes.
        for f in csv.reader(lines, delimiter=":", quotechar='"'):
            idx, rtype = int(f[0]), f[1]
            r_all = [x for x in f[2:4] if x]
            # Radiative association lists PHOTON as a product; it carries no matter.
            p_all = tuple(x for x in f[4:8] if x and x not in PSEUDO_SPECIES)
            nt = int(f[8])
            fits = []
            for k in range(nt):
                g = f[9 + 9 * k: 18 + 9 * k]
                fits.append(RateFit(
                    alpha=float(g[0]), beta=float(g[1]), gamma=float(g[2]),
                    tmin=float(g[3]), tmax=float(g[4]), source_type=g[5], accuracy=g[6],
                    doi=g[7], reference=g[8],
                ))
            pseudo = next((x for x in r_all if x in PSEUDO_SPECIES), None)
            reactants = tuple(x for x in r_all if x not in PSEUDO_SPECIES)
            for s in (*reactants, *p_all):
                add_species(s)
            reactions.append(Reaction(idx, rtype, reactants, p_all, fits, pseudo))
    return Network(name=name, reactions=reactions, species=species)


def check_balance(reaction: Reaction, species: dict[str, Species]) -> list[str]:
    """Return a list of problems (element or charge imbalance) for a reaction."""
    from collections import Counter

    lhs, rhs = Counter(), Counter()
    q_l = q_r = 0
    for s in reaction.reactants:
        lhs += species[s].composition
        q_l += species[s].charge
    for s in reaction.products:
        rhs += species[s].composition
        q_r += species[s].charge
    if reaction.pseudo in ("CRP", "CRPHOT", "PHOTON"):
        pass  # photons and cosmic rays carry no elements or charge
    problems = []
    if lhs != rhs:
        problems.append(f"elements {dict(lhs)} != {dict(rhs)}")
    if q_l != q_r:
        problems.append(f"charge {q_l} != {q_r}")
    return problems


# ---------------------------------------------------------------------------
# Extension networks: literature reactions that the base database lacks.
# ---------------------------------------------------------------------------

EXTENSION_COLUMNS = (
    "reaction_id", "rtype", "reactant1", "reactant2", "product1", "product2", "product3", "product4",
    "alpha", "beta", "gamma", "tmin", "tmax", "source_type", "uncertainty_factor", "doi", "reference", "notes",
)
EXTENSION_INDEX_BASE = 100_000


def load_extension_csv(path: str | Path) -> list[Reaction]:
    """Load an extension network (CSV with ``EXTENSION_COLUMNS``; '#' lines are comments).

    Every row must carry a source type, an uncertainty factor and a reference: the
    same provenance rule as the library.
    """
    import csv

    path = Path(path)
    out: list[Reaction] = []
    with open(path, encoding="utf-8") as fh:
        rows = csv.DictReader(ln for ln in fh if ln.strip() and not ln.startswith("#"))
        missing = set(EXTENSION_COLUMNS) - set(rows.fieldnames or [])
        if missing:
            raise ValueError(f"{path.name}: missing columns {sorted(missing)}")
        for n, row in enumerate(rows, 1):
            rid = row["reaction_id"].strip()
            if not (row["reference"].strip() or row["doi"].strip()):
                raise ValueError(f"{path.name}:{rid}: no reference or DOI")
            if not row["source_type"].strip() or not row["uncertainty_factor"].strip():
                raise ValueError(f"{path.name}:{rid}: source_type and uncertainty_factor are required")
            r_all = [row["reactant1"].strip(), row["reactant2"].strip()]
            r_all = [x for x in r_all if x]
            pseudo = next((x for x in r_all if x in PSEUDO_SPECIES), None)
            reactants = tuple(x for x in r_all if x not in PSEUDO_SPECIES)
            products = tuple(x for k in ("product1", "product2", "product3", "product4")
                             if (x := row[k].strip()) and x not in PSEUDO_SPECIES)
            fit = RateFit(
                alpha=float(row["alpha"]), beta=float(row["beta"] or 0), gamma=float(row["gamma"] or 0),
                tmin=float(row["tmin"] or 0), tmax=float(row["tmax"] or 1e5),
                source_type=row["source_type"].strip(), doi=row["doi"].strip(),
                reference=row["reference"].strip(), factor=float(row["uncertainty_factor"]),
            )
            out.append(Reaction(
                index=EXTENSION_INDEX_BASE + n, rtype=row["rtype"].strip(), reactants=reactants,
                products=products, fits=[fit], pseudo=pseudo, origin=f"extension:{path.stem}",
                notes={"id": rid, "notes": row["notes"].strip()},
            ))
    return out


@dataclass
class ExtensionReport:
    added: list[Reaction]
    new_species: list[str]
    rejected_unbalanced: list[tuple[Reaction, list[str]]]
    duplicates_of_base: list[tuple[Reaction, Reaction]]
    dead_ends: list[str]          # new species with formation but no destruction, or vice versa
    ranges_merged: list = field(default_factory=list)  # (extension, base) pairs combined as extra T ranges


def extend_network(base: Network, reactions: list[Reaction], name: str | None = None,
                   replace_duplicates: bool = False) -> tuple[Network, ExtensionReport]:
    """Merge extension reactions into a copy of ``base``.

    Unbalanced reactions are rejected. A reaction that duplicates a base reaction is
    skipped (and reported) unless ``replace_duplicates`` is set, in which case the
    extension's sourced rate replaces the base one.
    """
    species = dict(base.species)
    new_species = []
    for r in reactions:
        for s in (*r.reactants, *r.products):
            if s not in species:
                species[s] = parse_species(s)
                new_species.append(s)

    by_sig = {r.signature: i for i, r in enumerate(base.reactions)}
    merged = list(base.reactions)
    added, rejected, dups, ranges_merged = [], [], [], []
    for r in reactions:
        problems = check_balance(r, species)
        if problems:
            rejected.append((r, problems))
            continue
        if r.signature in by_sig:
            i = by_sig[r.signature]
            b = merged[i]
            overlaps = any(f.tmin < g.tmax and g.tmin < f.tmax for f in r.fits for g in b.fits)
            if not overlaps:
                # Same reaction, new temperature range: add it as another fit (UMIST multi-range semantics).
                combined = copy.copy(b)
                combined.fits = sorted([*b.fits, *r.fits], key=lambda f: f.tmin)
                combined.notes = {**b.notes, "extra_range_from": r.notes.get("id")}
                merged[i] = combined
                ranges_merged.append((r, b))
                added.append(r)
                continue
            dups.append((r, b))
            if replace_duplicates:
                merged[i] = r
                added.append(r)
            continue
        merged.append(r)
        added.append(r)

    # drop species that only appeared in rejected reactions
    used = {s for r in merged for s in (*r.reactants, *r.products)}
    new_species = [s for s in dict.fromkeys(new_species) if s in used]
    species = {k: v for k, v in species.items() if k in used or k in base.species}

    dead = []
    for s in new_species:
        made = any(s in r.products for r in merged)
        lost = any(s in r.reactants for r in merged)
        if not (made and lost):
            dead.append(s + (" (never destroyed)" if made else " (never formed)"))

    net = Network(name=name or f"{base.name} + {len(added)} extension reactions", reactions=merged, species=species)
    return net, ExtensionReport(added, new_species, rejected, dups, dead, ranges_merged)
