"""Surface chemistry on interstellar dust and ice (two-phase rate equations).

Surface species carry a ``#`` prefix (``#CO``). Processes, after Hasegawa, Herbst &
Leung (1992), Hasegawa & Herbst (1993) and Garrod, Wakelam & Herbst (2007):

FR   freeze-out (accretion)        k = S pi a^2 v_th n_d                        [s^-1]
TD   thermal desorption            k = nu0 exp(-Eb / Td)                         [s^-1]
CRD  cosmic-ray heating desorption k = 3.16e-19 (zeta/1.3e-17) nu0 exp(-Eb/70 K) [s^-1]
PD   CR-induced UV photodesorption k = F_UV Y / (4 Ns)  (sub-monolayer approximation)
LH   surface reaction (diffusive)  k = kappa (R_i + R_j) / n_d                   [cm^3 s^-1]
     R = nu0 exp(-Ed/Td) / N_sites,  Ed = f_diff * Eb,
     kappa = 1, or max(exp(-Ea/Td), exp(-(2 w / hbar) sqrt(2 mu kB Ea))) with w = 1 Å
CDES chemical desorption: a fraction f_CD of single-product LH reactions puts the
     product straight into the gas (Garrod et al. 2007 use a ~ 0.01).

Binding energies come from a data file with provenance (default: the UCLCHEM species
file, MIT licence). These are standard *rate-equation* approximations; they become
the place where computed binding-energy and diffusion-barrier *distributions* from
quantum chemistry (Layer 2) enter the model.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

from .environment import Environment
from .network import Network, RateFit, Reaction, check_balance
from .species import parse_species

KB = 1.380649e-16
AMU = 1.66053906660e-24
HBAR = 1.054571817e-27

SURFACE_TYPES = {"FR", "TD", "CRD", "PD", "LH", "CDES"}

# Species that never freeze in this model (standard practice).
NO_FREEZE = {"H2", "He", "e-"}


@dataclass(frozen=True)
class GrainModel:
    radius_cm: float = 1.0e-5          # 0.1 micron
    dust_to_H: float = 1.3e-12         # grains per H nucleus
    site_density: float = 1.5e15       # binding sites per cm^2
    diffusion_ratio: float = 0.5       # Ed / Eb
    cd_efficiency: float = 0.01        # chemical desorption fraction
    photodesorption_yield: float = 1e-3
    cr_uv_flux: float = 1e4            # photons cm^-2 s^-1 at zeta = 1.3e-17
    sticking: float = 1.0
    barrier_width_cm: float = 1.0e-8   # 1 Å rectangular barrier for tunnelling
    dust_temperature: float | None = None   # default: gas temperature
    competition: bool = True           # reaction-diffusion competition for barrier reactions

    @property
    def n_sites(self) -> float:
        return 4 * math.pi * self.radius_cm ** 2 * self.site_density


@dataclass
class BindingEnergy:
    species: str          # gas-phase name, e.g. "CO"
    E_K: float
    mass_amu: float
    source: str
    estimated: bool = False


def load_binding_energies(path: str | Path) -> dict[str, BindingEnergy]:
    out = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(ln for ln in fh if not ln.startswith("#")):
            out[r["species"]] = BindingEnergy(r["species"], float(r["E_bind_K"]), float(r["mass_amu"]),
                                              r["source"], r.get("estimated", "0") in ("1", "true"))
    return out


def _nu0(E_K: float, m_amu: float, g: GrainModel) -> float:
    return math.sqrt(2 * g.site_density * E_K * KB / (math.pi ** 2 * m_amu * AMU))


def surface_rate(r: Reaction, env: Environment) -> float:
    """Rate coefficient for a surface process (see module docstring)."""
    g: GrainModel = env.grain if env.grain is not None else GrainModel()
    Td = g.dust_temperature or env.temperature
    n_d = g.dust_to_H * env.n_H
    p = r.notes["surface"]
    if r.rtype == "FR":
        v = math.sqrt(8 * KB * env.temperature / (math.pi * p["mass"] * AMU))
        return g.sticking * math.pi * g.radius_cm ** 2 * v * n_d
    if r.rtype == "TD":
        return _nu0(p["Eb"], p["mass"], g) * math.exp(-p["Eb"] / Td)
    if r.rtype == "CRD":
        return 3.16e-19 * (env.zeta / 1.3e-17) * _nu0(p["Eb"], p["mass"], g) * math.exp(-p["Eb"] / 70.0)
    if r.rtype == "PD":
        return g.cr_uv_flux * (env.zeta / 1.3e-17) * g.photodesorption_yield / (4 * g.site_density)
    if r.rtype in ("LH", "CDES"):
        R, hops, nus = 0.0, 0.0, []
        for Eb, m in p["reactants"]:
            nu = _nu0(Eb, m, g)
            hop = nu * math.exp(-g.diffusion_ratio * Eb / Td)
            hops += hop
            nus.append(nu)
            R += hop / g.n_sites
        Ea = p.get("Ea", 0.0)
        if Ea > 0:
            mu = p["mu"] * AMU
            prob = max(math.exp(-Ea / Td), math.exp(-2 * g.barrier_width_cm / HBAR * math.sqrt(2 * mu * KB * Ea)))
            if g.competition:
                # Reaction-diffusion competition (Chang et al. 2007; Garrod & Pauly 2011): once the
                # reactants meet, they attempt to react at nu * prob per second until one hops away.
                k_r = max(nus) * prob
                kappa = k_r / (k_r + hops)
            else:
                kappa = prob
        else:
            kappa = 1.0
        frac = p.get("branch", 1.0) * (g.cd_efficiency if r.rtype == "CDES" else (1 - g.cd_efficiency) if p.get("has_cd") else 1.0)
        return frac * kappa * R / n_d
    raise ValueError(r.rtype)


@dataclass
class GrainReport:
    n_freeze: int
    n_desorb: int
    n_lh: int
    n_cd: int
    skipped: list[str]


def add_grain_chemistry(network: Network, binding: dict[str, BindingEnergy], lh_path: str | Path,
                        name: str | None = None) -> tuple[Network, GrainReport]:
    """Return a copy of ``network`` with freeze-out, desorption and surface reactions.

    ``lh_path``: CSV with columns id,reactant1,reactant2,product1,product2,branch,Ea_K,source,notes
    (surface species written with '#'). Ion freeze-out is not included in v0.1.
    """
    species = dict(network.species)
    rx = list(network.reactions)
    idx = 200_000
    skipped = []
    nf = nd = nl = ncd = 0

    def add_sp(n):
        if n not in species:
            species[n] = parse_species(n)

    def fit(src, factor):
        return [RateFit(0.0, 0.0, 0.0, 0.0, 1e5, source_type="L", reference=src, factor=factor)]

    for sp, be in binding.items():
        if sp in NO_FREEZE or sp not in network.species:
            continue
        s = f"#{sp}"
        add_sp(s)
        common = {"Eb": be.E_K, "mass": be.mass_amu}
        f_unc = 3.0 if be.estimated else 2.0
        for rt, reac, prod, F in (("FR", (sp,), (s,), 1.5), ("TD", (s,), (sp,), f_unc),
                                  ("CRD", (s,), (sp,), 3.0), ("PD", (s,), (sp,), 3.0)):
            idx += 1
            rx.append(Reaction(idx, rt, reac, prod, fit(be.source, F), origin="grain model",
                               notes={"id": f"{rt}-{sp}", "surface": dict(common)}))
            nf += rt == "FR"
            nd += rt != "FR"

    with open(lh_path, encoding="utf-8") as fh:
        for row in csv.DictReader(ln for ln in fh if not ln.startswith("#")):
            r1, r2 = row["reactant1"], row["reactant2"]
            prods = tuple(x for x in (row["product1"], row.get("product2", "")) if x)
            g1, g2 = r1.lstrip("#"), r2.lstrip("#")
            if g1 not in binding or g2 not in binding:
                skipped.append(f"{row['id']}: no binding energy for {g1 if g1 not in binding else g2}")
                continue
            for s in (r1, r2, *prods):
                add_sp(s)
            m1, m2 = binding[g1].mass_amu, binding[g2].mass_amu
            p = {"reactants": [(binding[g1].E_K, m1), (binding[g2].E_K, m2)],
                 "Ea": float(row.get("Ea_K") or 0.0), "mu": m1 * m2 / (m1 + m2),
                 "branch": float(row.get("branch") or 1.0)}
            gas_prod = prods[0].lstrip("#") if len(prods) == 1 else None
            has_cd = gas_prod is not None and gas_prod in network.species
            p["has_cd"] = has_cd
            idx += 1
            rx.append(Reaction(idx, "LH", (r1, r2), prods, fit(row["source"], 3.0), origin="grain model",
                               notes={"id": row["id"], "surface": p}))
            nl += 1
            if has_cd:
                idx += 1
                rx.append(Reaction(idx, "CDES", (r1, r2), (gas_prod,), fit(row["source"], 10.0), origin="grain model",
                                   notes={"id": row["id"] + "-CD", "surface": dict(p)}))
                ncd += 1

    net = Network(name or f"{network.name} + grains", rx, species)
    bad = [r.notes["id"] for r in rx[len(network.reactions):] if check_balance(r, species)]
    if bad:
        raise ValueError(f"unbalanced grain reactions: {bad}")
    return net, GrainReport(nf, nd, nl, ncd, skipped)
