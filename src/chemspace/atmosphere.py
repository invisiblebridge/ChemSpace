"""Atmospheric chemistry: a 1-D column photochemistry-diffusion model.

The same "environment-aware network" idea as the cloud models, on an altitude grid:

    dx_i/dt = (P_i - L_i) / n + (1/n) d/dz ( K n dx_i/dz )

- x_i: mixing ratios of evolving species; fixed species (e.g. N2, O2) are held at set ratios
- chemistry: two-body Arrhenius, three-body with JPL fall-off, and photolysis
- photolysis: stellar photon flux in wavelength bands, attenuated by the overlying columns
  of every absorber along a slant path (Beer–Lambert, zenith angle mu0)
- transport: eddy diffusion K(z), zero-flux boundaries (or a fixed bottom mixing ratio)

Steady state is found by integrating in time to ~1000 years, with photolysis recomputed
from the current composition at every step; ozone-like species can have a surface
dry-deposition sink.

This is a foundation for planetary and exoplanetary work (Titan, hot Jupiters). It is
checked against the textbook Chapman ozone layer, not against a production code.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.integrate import solve_ivp


@dataclass
class AtmReaction:
    reactants: tuple[str, ...]
    products: tuple[str, ...]
    kind: str                  # "2B", "3B", "PH"
    params: dict
    label: str = ""

    def k(self, T: np.ndarray, M: np.ndarray) -> np.ndarray:
        if self.kind == "2B":
            p = self.params
            return p["A"] * (T / 300.0) ** p.get("n", 0.0) * np.exp(-p.get("E", 0.0) / T)
        if self.kind == "3B":
            # JPL form: k0 = A0 (T/300)^-n0, kinf = Ainf (T/300)^-ninf; effective 2nd-order k in cm^3 s^-1
            p = self.params
            k0 = p["A0"] * (T / 300.0) ** (-p.get("n0", 0.0)) * M
            if "Ainf" not in p:
                return k0
            kinf = p["Ainf"] * (T / 300.0) ** (-p.get("ninf", 0.0))
            r = k0 / kinf
            return k0 / (1 + r) * p.get("Fc", 0.6) ** (1.0 / (1 + np.log10(r) ** 2))
        raise ValueError(self.kind)


@dataclass
class Band:
    name: str
    flux_top: float                     # photons cm^-2 s^-1 at the top of the atmosphere
    sigma: dict[str, float]             # absorber -> cross-section (cm^2) in this band


@dataclass
class Column:
    z_km: np.ndarray
    T: np.ndarray
    n: np.ndarray                       # total number density, cm^-3
    Kzz: np.ndarray                     # eddy diffusion, cm^2 s^-1
    species: list[str]                  # evolving
    fixed: dict[str, float]             # fixed mixing ratios (e.g. {"O2": 0.21, "N2": 0.78})
    reactions: list[AtmReaction]
    bands: list[Band]
    mu0: float = 0.5                    # cos(zenith angle); 0.5 = 60 deg, a common diurnal average
    diurnal_factor: float = 0.5         # fraction of time illuminated
    bottom_fixed: dict[str, float] = field(default_factory=dict)
    deposition_cm_s: dict[str, float] = field(default_factory=dict)   # dry deposition velocity at the surface

    def __post_init__(self):
        self.nz = len(self.z_km)
        self.ns = len(self.species)
        self.idx = {s: i for i, s in enumerate(self.species)}
        self.dz = np.gradient(self.z_km) * 1e5      # cm

    # ---- composition helpers ----
    def densities(self, y: np.ndarray) -> dict[str, np.ndarray]:
        X = y.reshape(self.nz, self.ns)
        d = {s: X[:, i] * self.n for s, i in self.idx.items()}
        d.update({s: f * self.n for s, f in self.fixed.items()})
        return d

    def photolysis_rates(self, dens: dict[str, np.ndarray]) -> dict[int, np.ndarray]:
        """J(z) for every PH reaction, attenuated by overlying absorber columns."""
        tau = {b.name: np.zeros(self.nz) for b in self.bands}
        for b in self.bands:
            for s, sig in b.sigma.items():
                if s not in dens:
                    continue
                col = np.cumsum((dens[s] * self.dz)[::-1])[::-1]     # column above each level
                tau[b.name] += sig * col / self.mu0
        J = {}
        for j, r in enumerate(self.reactions):
            if r.kind != "PH":
                continue
            absorber = r.reactants[0]
            Jz = np.zeros(self.nz)
            for b in self.bands:
                sig = r.params.get("sigma", {}).get(b.name, b.sigma.get(absorber, 0.0))
                Jz += sig * r.params.get("yield", 1.0) * b.flux_top * np.exp(-tau[b.name])
            J[j] = Jz * self.diurnal_factor
        return J

    def rhs_factory(self, J: dict[int, np.ndarray] | None = None):
        """Right-hand side. With ``J=None`` photolysis is recomputed from the current
        composition at every call (exact, the default); a dict freezes it."""
        M = self.n
        kz = {j: r.k(self.T, M) for j, r in enumerate(self.reactions) if r.kind != "PH"}
        # transport coefficients at interfaces
        Kn_half = 0.5 * (self.Kzz[1:] * self.n[1:] + self.Kzz[:-1] * self.n[:-1])
        dz_half = np.diff(self.z_km) * 1e5

        def rhs(t, y):
            dens = self.densities(np.clip(y, 0, None))
            Jt = J if J is not None else self.photolysis_rates(dens)
            dn = np.zeros((self.nz, self.ns))
            for j, r in enumerate(self.reactions):
                rate = Jt[j] if r.kind == "PH" else kz[j]
                for s in r.reactants:
                    rate = rate * dens[s]
                for s in r.reactants:
                    if s in self.idx:
                        dn[:, self.idx[s]] -= rate
                for s in r.products:
                    if s in self.idx:
                        dn[:, self.idx[s]] += rate
            X = y.reshape(self.nz, self.ns)
            dX = dn / self.n[:, None]
            flux = -Kn_half[:, None] * np.diff(X, axis=0) / dz_half[:, None]    # upward flux at interfaces
            div = np.zeros_like(X)
            div[:-1] -= flux / self.dz[:-1, None]
            div[1:] += flux / self.dz[1:, None]
            dX += div / self.n[:, None]
            for s, vd in self.deposition_cm_s.items():
                dX[0, self.idx[s]] -= vd * X[0, self.idx[s]] / self.dz[0]
            for s, v in self.bottom_fixed.items():
                dX[0, self.idx[s]] = 0.0
            return dX.ravel()
        return rhs

    def sparsity(self):
        nz, ns = self.nz, self.ns
        blocks = sparse.kron(sparse.diags([1.0, 1.0, 1.0], [-1, 0, 1], shape=(nz, nz)), np.ones((ns, ns)))
        return blocks.tocsr()

    def steady_state(self, x0: dict[str, float], t_end: float = 3e10, rtol: float = 1e-6) -> dict:
        """Integrate to (near) steady state with photolysis recomputed continuously.

        Convergence is checked by the residual |dx/dt| * t_end / x over the grid.
        """
        y = np.zeros((self.nz, self.ns))
        for s, v in x0.items():
            y[:, self.idx[s]] = v
        for s, v in self.bottom_fixed.items():
            y[0, self.idx[s]] = v
        rhs = self.rhs_factory()
        # Photolysis couples every level to all levels above it, so a banded sparsity pattern
        # would be wrong. Small columns use a dense finite-difference Jacobian.
        nvar = self.nz * self.ns
        sol = solve_ivp(rhs, (0, t_end), y.ravel(), method="BDF",
                        jac_sparsity=None if nvar <= 600 else self.sparsity(), rtol=rtol, atol=1e-30)
        yf = np.clip(sol.y[:, -1], 0, None)
        resid = np.abs(rhs(t_end, yf)) * (0.1 * t_end) / (yf + 1e-30)
        X = yf.reshape(self.nz, self.ns)
        return {"z_km": self.z_km, "x": {s: X[:, i] for s, i in self.idx.items()},
                "n": {s: X[:, i] * self.n for s, i in self.idx.items()},
                "converged": bool(sol.success and np.nanmax(resid[yf > 1e-25]) < 1e-2),
                "max_relative_change_per_0.1t": float(np.nanmax(resid[yf > 1e-25])), "solver": sol.message}


def chapman_column(nz: int = 41, top_km: float = 80.0) -> Column:
    """Pure-oxygen Chapman chemistry on an Earth-like column: an illustrative test case.

    Rate coefficients are standard JPL-style values (O + O2 + M and O + O3). The two
    absorption bands use effective, rounded cross-sections and fluxes for the O2
    Herzberg continuum (200-242 nm) and the O3 Hartley band (242-310 nm). They are
    chosen to reproduce the qualitative ozone layer, not quantitative ozone.
    """
    z = np.linspace(0, top_km, nz)
    T = np.interp(z, [0, 11, 20, 32, 47, 51, 71, 80], [288, 217, 217, 229, 271, 271, 215, 197])
    n = 2.55e19 * np.exp(-z / 7.0)
    K = np.full(nz, 1e5)
    rx = [
        AtmReaction(("O2",), ("O", "O"), "PH", {}, "O2 + hv -> 2 O"),
        AtmReaction(("O", "O2"), ("O3",), "3B", {"A0": 6.0e-34, "n0": 2.4}, "O + O2 + M -> O3 + M"),
        AtmReaction(("O3",), ("O2", "O"), "PH", {}, "O3 + hv -> O2 + O"),
        AtmReaction(("O", "O3"), ("O2", "O2"), "2B", {"A": 8.0e-12, "E": 2060.0}, "O + O3 -> 2 O2"),
    ]
    bands = [
        Band("herzberg", 2.0e13, {"O2": 7.0e-24, "O3": 5.0e-19}),
        Band("hartley", 1.0e15, {"O3": 5.0e-18}),
    ]
    return Column(z, T, n, K, ["O", "O3"], {"O2": 0.21, "N2": 0.78}, rx, bands, deposition_cm_s={"O3": 0.3})
