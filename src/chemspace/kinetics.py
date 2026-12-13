"""Reference gas-phase kinetics backend.

A small, transparent stiff solver for 0-D gas-phase networks (plus H2 formation on
grains). It is the development backend for the discovery loop: quick to rebuild when
the network changes and easy to extend with gradients later. Results that a paper
rests on must be cross-checked against UCLCHEM / NAUTILUS (see the programme doc).

Units: fractional abundances x_i = n_i / n(H2)_ref, time in seconds internally,
reported in years.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp

from .environment import SECONDS_PER_YEAR, Environment
from .network import TWO_BODY, Network, Reaction


@dataclass
class CompiledModel:
    network: Network
    env: Environment
    species: list[str]
    index: dict[str, int]
    reactions: list[Reaction]
    keff: np.ndarray          # effective first-order coefficients (s^-1 per unit abundance product)
    r1: np.ndarray            # first reactant index
    r2: np.ndarray            # second reactant index, or n_species (constant 1) for one-body
    S: sparse.csr_matrix      # net stoichiometry, n_species x n_reactions
    k_grain: float            # H2 formation on grains, s^-1 (per H atom), times n_H
    i_H: int | None
    i_H2: int | None
    clamped: dict[int, float] | None = None   # counterfactual: species held at fixed abundance

    @property
    def n(self) -> int:
        return len(self.species)

    def rates(self, x: np.ndarray) -> np.ndarray:
        """Reaction rates (abundance units per second) for each reaction."""
        xe = np.append(x, 1.0)
        return self.keff * xe[self.r1] * xe[self.r2]

    def rhs(self, t: float, x: np.ndarray) -> np.ndarray:
        dx = self.S @ self.rates(x)
        if self.i_H is not None:
            form = self.k_grain * x[self.i_H]
            dx[self.i_H] -= 2.0 * form
            dx[self.i_H2] += form
        if self.clamped:
            dx[list(self.clamped)] = 0.0
        return dx

    def jac(self, t: float, x: np.ndarray) -> sparse.csr_matrix:
        xe = np.append(x, 1.0)
        m = len(self.reactions)
        two = self.r2 < self.n
        rows = np.concatenate([np.arange(m), np.nonzero(two)[0]])
        cols = np.concatenate([self.r1, self.r2[two]])
        data = np.concatenate([self.keff * xe[self.r2], self.keff[two] * xe[self.r1[two]]])
        D = sparse.csr_matrix((data, (rows, cols)), shape=(m, self.n))
        J = (self.S @ D).tolil()
        if self.i_H is not None:
            J[self.i_H, self.i_H] -= 2.0 * self.k_grain
            J[self.i_H2, self.i_H] += self.k_grain
        J = J.tocsr()
        if self.clamped:
            rows = np.zeros(self.n)
            rows[list(self.clamped)] = 1.0
            J = sparse.diags(1.0 - rows) @ J
        return J


def compile_model(network: Network, env: Environment, multipliers: dict[int, float] | np.ndarray | None = None,
                  clamp: dict[str, float] | None = None) -> CompiledModel:
    """Evaluate all rate coefficients for ``env`` and build the ODE system.

    ``multipliers`` scales rate coefficients, keyed by position in ``network.reactions``
    (array) or by reaction index (dict). Used for sensitivity analysis.
    """
    species = network.species_names
    index = {s: i for i, s in enumerate(species)}
    n = len(species)
    reactions = network.reactions
    m = len(reactions)

    mult = np.ones(m)
    if isinstance(multipliers, dict):
        pos = {r.index: j for j, r in enumerate(reactions)}
        for idx, f in multipliers.items():
            mult[pos[idx]] = f
    elif multipliers is not None:
        mult = np.asarray(multipliers, dtype=float)

    keff = np.empty(m)
    r1 = np.empty(m, dtype=int)
    r2 = np.empty(m, dtype=int)
    rows, cols, vals = [], [], []
    for j, r in enumerate(reactions):
        k = r.rate_coefficient(env, mult[j])
        if r.formula_class == TWO_BODY:
            if len(r.reactants) != 2:
                raise ValueError(f"two-body reaction {r.index} has {len(r.reactants)} reactants")
            keff[j] = k * env.n_H2
            r1[j], r2[j] = index[r.reactants[0]], index[r.reactants[1]]
        else:
            if len(r.reactants) != 1:
                raise ValueError(f"one-body reaction {r.index} has {len(r.reactants)} reactants")
            keff[j] = k
            r1[j], r2[j] = index[r.reactants[0]], n
        for s in r.reactants:
            rows.append(index[s]); cols.append(j); vals.append(-1.0)
        for s in r.products:
            rows.append(index[s]); cols.append(j); vals.append(1.0)
    S = sparse.csr_matrix((vals, (rows, cols)), shape=(n, m))

    k_grain = env.h2_grain_k0 * (env.temperature / 300.0) ** 0.5 * env.n_H
    return CompiledModel(
        network=network, env=env, species=species, index=index, reactions=reactions,
        keff=keff, r1=r1, r2=r2, S=S, k_grain=k_grain,
        i_H=index.get("H"), i_H2=index.get("H2"),
        clamped={index[s]: v for s, v in (clamp or {}).items()} or None,
    )


@dataclass
class Result:
    model: CompiledModel
    times_yr: np.ndarray
    x: np.ndarray             # shape (n_times, n_species)
    success: bool
    message: str

    def abundance(self, species: str) -> np.ndarray:
        return self.x[:, self.model.index[species]]

    def at(self, time_yr: float) -> np.ndarray:
        """Abundances at ``time_yr`` (log-log interpolation between output times)."""
        lt = np.log10(self.times_yr)
        lx = np.log10(np.clip(self.x, 1e-40, None))
        t = np.log10(time_yr)
        out = np.array([np.interp(t, lt, lx[:, i]) for i in range(lx.shape[1])])
        return 10.0 ** out

    def abundance_at(self, species: str, time_yr: float) -> float:
        return float(self.at(time_yr)[self.model.index[species]])


def initial_vector(model: CompiledModel, initial: dict[str, float]) -> np.ndarray:
    x0 = np.zeros(model.n)
    unknown = [s for s in initial if s not in model.index]
    if unknown:
        raise KeyError(f"initial species not in network: {unknown}")
    for s, v in initial.items():
        x0[model.index[s]] = v
    # Charge neutrality: electrons balance any initial ions.
    if "e-" in model.index:
        charge = sum(v * model.network.species[s].charge for s, v in initial.items() if s != "e-")
        x0[model.index["e-"]] = max(charge, 0.0)
    return x0


def run(
    model: CompiledModel,
    initial: dict[str, float],
    t_end_yr: float = 1e7,
    n_out: int = 121,
    t_start_yr: float = 1.0,
    rtol: float = 1e-6,
    atol: float = 1e-25,
) -> Result:
    """Integrate the network from t=0 to ``t_end_yr`` with a sparse-Jacobian BDF solver."""
    x0 = initial_vector(model, initial)
    if model.clamped:
        # Counterfactual species are held at their value from t = 0. Element totals are
        # then not conserved; that is the point of the experiment, so report it, don't hide it.
        for i, v in model.clamped.items():
            x0[i] = v
    t_end_s = t_end_yr * SECONDS_PER_YEAR
    # logspace can overshoot the end by one ulp; clip so t_eval stays inside t_span.
    t_eval_s = np.minimum(np.logspace(np.log10(t_start_yr), np.log10(t_end_yr), n_out) * SECONDS_PER_YEAR, t_end_s)
    sol = solve_ivp(
        model.rhs, (0.0, t_end_s), x0, method="BDF",
        t_eval=t_eval_s, jac=model.jac, rtol=rtol, atol=atol,
    )
    x = np.clip(sol.y.T, 0.0, None)
    return Result(model=model, times_yr=sol.t / SECONDS_PER_YEAR, x=x, success=sol.success, message=sol.message)


def element_totals(model: CompiledModel, x: np.ndarray) -> dict[str, float]:
    totals: dict[str, float] = {}
    for s, i in model.index.items():
        for el, cnt in model.network.species[s].elements:
            totals[el] = totals.get(el, 0.0) + cnt * x[i]
    return totals


def charge_total(model: CompiledModel, x: np.ndarray) -> float:
    return float(sum(model.network.species[s].charge * x[i] for s, i in model.index.items()))


def flux_analysis(model: CompiledModel, x: np.ndarray, species: str, top: int = 5) -> dict:
    """Main production and destruction reactions of ``species`` at state ``x``.

    This is the first diagnostic in Layer 5: before computing anything, see which
    reactions actually make and destroy the molecule the model gets wrong.
    """
    i = model.index[species]
    rates = model.rates(x)
    row = model.S.getrow(i).toarray().ravel()
    contrib = row * rates
    prod = [(model.reactions[j], contrib[j]) for j in np.argsort(-contrib)[:top] if contrib[j] > 0]
    dest = [(model.reactions[j], -contrib[j]) for j in np.argsort(contrib)[:top] if contrib[j] < 0]
    tot_p = contrib[contrib > 0].sum()
    tot_d = -contrib[contrib < 0].sum()
    return {
        "species": species,
        "production_total": tot_p,
        "destruction_total": tot_d,
        "production": [(r, v, v / tot_p if tot_p else 0.0) for r, v in prod],
        "destruction": [(r, v, v / tot_d if tot_d else 0.0) for r, v in dest],
    }


def trace_upstream(model: CompiledModel, x: np.ndarray, species: str, depth: int = 3,
                   skip: frozenset = frozenset({"e-", "H2", "H", "He", "CRP", "CRPHOT", "PHOTON"})) -> list[dict]:
    """Follow the dominant production route of ``species`` back through its precursors.

    At each step: take the main production reaction, then continue from its least
    abundant heavy reactant (the likely bottleneck). Returns one dict per step. This
    answers "which upstream molecule limits this one?" before any calculation is run.
    """
    steps, seen, current = [], set(), species
    for _ in range(depth):
        if current in seen:
            break
        seen.add(current)
        fa = flux_analysis(model, x, current, top=8)

        def recycles(rx) -> bool:
            # e.g. C10H7CNH+ + e- -> C10H7CN: the ion is mostly made *from* `current`,
            # so this route returns material rather than forming it.
            for s in rx.reactants:
                if s in skip or s not in model.index:
                    continue
                src = flux_analysis(model, x, s, top=1)["production"]
                if src and current in src[0][0].reactants:
                    return True
            return False

        routes = [(r, share) for r, _, share in fa["production"] if not recycles(r)]
        if not routes:
            steps.append({"species": current, "abundance": float(x[model.index[current]]), "main_route": None, "share": 0.0})
            break
        r, share = routes[0]
        steps.append({"species": current, "abundance": float(x[model.index[current]]), "main_route": r.label, "share": share})
        heavy = [s for s in r.reactants if s not in skip and s in model.index]
        if not heavy:
            break
        current = min(heavy, key=lambda s: x[model.index[s]])
    return steps
