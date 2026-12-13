"""Global Monte Carlo sensitivity analysis: which uncertain rates control each prediction.

Every rate coefficient is sampled from a lognormal distribution with 1-sigma factor F
(its uncertainty factor), the model is rerun, and each target species' log abundance
is rank-correlated (Spearman) with each reaction's log multiplier. This is the
established approach in astrochemistry (e.g. Vasyunin et al. 2008; Wakelam et al.;
Byrne et al. 2024). The output feeds the decision policy.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.stats import norm, rankdata

from .environment import Environment
from .kinetics import compile_model, run
from .network import Network

_W: dict = {}


def _init_worker(network: Network, env: Environment, initial: dict, time_yr: float) -> None:
    _W.update(network=network, env=env, initial=initial, time_yr=time_yr)


def _run_sample(mult: np.ndarray) -> np.ndarray:
    net, env = _W["network"], _W["env"]
    model = compile_model(net, env, mult)
    t = _W["time_yr"]
    try:
        res = run(model, _W["initial"], t_end_yr=t, n_out=2, t_start_yr=t / 10.0)
        if not res.success:
            return np.full(model.n, np.nan)
        return np.log10(np.clip(res.x[-1], 1e-40, None))
    except Exception:  # a failed sample is dropped, not fatal
        return np.full(model.n, np.nan)


@dataclass
class SensitivityResult:
    time_yr: float
    species: list[str]
    reactions: list           # network.reactions, in sample-column order
    sigma_ln: np.ndarray      # per-reaction ln(F)
    z: np.ndarray             # (n_samples, n_reactions) standard-normal draws
    logx: np.ndarray          # (n_samples, n_species) log10 abundances
    n_failed: int

    @property
    def n_samples(self) -> int:
        return self.logx.shape[0]

    def noise_level(self, alpha: float = 0.05) -> float:
        """|rho| threshold for significance, corrected for testing every reaction.

        Under the null hypothesis rho ~ N(0, 1/(N-1)). With thousands of reactions a
        plain 3/sqrt(N) cut admits dozens of chance correlations per species, so we use
        a Bonferroni family-wise threshold over all reactions.
        """
        m = len(self.reactions)
        z = norm.ppf(1.0 - alpha / (2.0 * m))
        return float(z / np.sqrt(max(self.n_samples - 1, 1)))

    def spread_dex(self, species: str) -> float:
        """1-sigma spread of the predicted log10 abundance: the model's own uncertainty."""
        i = self.species.index(species)
        return float(np.nanstd(self.logx[:, i]))

    def interval(self, species: str, lo: float = 5, hi: float = 95) -> tuple[float, float]:
        i = self.species.index(species)
        return tuple(10 ** np.nanpercentile(self.logx[:, i], [lo, hi]))

    def correlations(self, species: str) -> np.ndarray:
        """Spearman rank correlation of each reaction's multiplier with the species' abundance."""
        i = self.species.index(species)
        y = self.logx[:, i]
        ok = np.isfinite(y)
        y = y[ok]
        if y.size < 5 or np.ptp(y) == 0:
            return np.zeros(len(self.reactions))
        ry = rankdata(y)
        rz = rankdata(self.z[ok], axis=0)
        ry = (ry - ry.mean()) / ry.std()
        rz = (rz - rz.mean(0)) / np.where(rz.std(0) > 0, rz.std(0), 1.0)
        return (rz * ry[:, None]).mean(0)

    def top_reactions(self, species: str, n: int = 10) -> list[tuple]:
        rho = self.correlations(species)
        order = np.argsort(-np.abs(rho))[:n]
        return [(self.reactions[j], float(rho[j])) for j in order]


def monte_carlo(
    network: Network,
    env: Environment,
    initial: dict[str, float],
    time_yr: float,
    n_samples: int = 64,
    seed: int = 0,
    workers: int | None = None,
) -> SensitivityResult:
    """Run ``n_samples`` models with all rates perturbed within their uncertainties.

    Must be called under ``if __name__ == "__main__":`` on Windows when ``workers > 1``.
    """
    rng = np.random.default_rng(seed)
    T = env.temperature
    sigma = np.array([np.log(r.uncertainty_factor(T)) for r in network.reactions])
    z = rng.standard_normal((n_samples, len(network.reactions)))
    mults = np.exp(z * sigma)
    if workers == 1:
        _init_worker(network, env, initial, time_yr)
        out = [_run_sample(m) for m in mults]
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                                 initargs=(network, env, initial, time_yr)) as ex:
            out = list(ex.map(_run_sample, mults, chunksize=1))
    logx = np.array(out)
    failed = int(np.sum(~np.isfinite(logx).all(axis=1)))
    return SensitivityResult(time_yr, network.species_names, network.reactions, sigma, z, logx, failed)
