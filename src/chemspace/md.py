"""Molecular dynamics: individual molecular encounters, from classical force fields to ab initio.

A small, dependency-free integrator layer:
- velocity Verlet (NVE) and a BAOAB Langevin thermostat (NVT)
- force providers: Lennard-Jones, Morse, and an ab initio provider (PySCF energies and
  gradients, Born-Oppenheimer MD), all behind one ``energy_forces(positions)`` interface
- an encounter driver for sticking / scattering trajectories: a projectile shot at a
  thermostatted target, classified as stuck or reflected

Units: Å, amu, fs, eV. 1 eV/(Å amu) = 9.648533e-3 Å/fs^2.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

ACC = 9.648533212e-3          # (eV/Å)/amu -> Å/fs^2
KB_EV = 8.617333262e-5        # eV/K


class LennardJones:
    """Pairwise LJ: params[(el_i, el_j)] = (epsilon_eV, sigma_Å); Lorentz-Berthelot mixing if missing."""

    def __init__(self, elements: list[str], params: dict[str, tuple[float, float]], cutoff: float = 12.0):
        self.el = elements
        self.p = params
        self.cut = cutoff

    def _pair(self, a, b):
        ea, sa = self.p[a]
        eb, sb = self.p[b]
        return math.sqrt(ea * eb), 0.5 * (sa + sb)

    def energy_forces(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        n = len(x)
        E, F = 0.0, np.zeros_like(x)
        for i in range(n - 1):
            d = x[i + 1:] - x[i]
            r = np.linalg.norm(d, axis=1)
            for k, j in enumerate(range(i + 1, n)):
                if r[k] > self.cut:
                    continue
                eps, sig = self._pair(self.el[i], self.el[j])
                sr6 = (sig / r[k]) ** 6
                E += 4 * eps * (sr6 * sr6 - sr6)
                fmag = 24 * eps * (2 * sr6 * sr6 - sr6) / r[k]      # -dV/dr
                f = fmag * d[k] / r[k]
                F[j] += f
                F[i] -= f
        return E, F


class Morse:
    """A single Morse bond between atoms 0 and 1 (for tests and diatomic dynamics)."""

    def __init__(self, De_eV: float, a_inv_A: float, re_A: float):
        self.De, self.a, self.re = De_eV, a_inv_A, re_A

    def energy_forces(self, x):
        d = x[1] - x[0]
        r = np.linalg.norm(d)
        e = math.exp(-self.a * (r - self.re))
        E = self.De * (1 - e) ** 2
        dVdr = 2 * self.De * self.a * e * (1 - e)
        F = np.zeros_like(x)
        F[1] = -dVdr * d / r
        F[0] = -F[1]
        return E, F


class AbInitio:
    """Born-Oppenheimer forces from PySCF (energy + analytic gradient) at each step."""

    def __init__(self, elements: list[str], charge: int = 0, spin: int = 0, method: str = "b3lyp", basis: str = "def2-svp"):
        self.el, self.charge, self.spin, self.method, self.basis = elements, charge, spin, method, basis

    def energy_forces(self, x):
        from .qc import HARTREE_TO_EV, BOHR_TO_A, build_mol, mean_field
        atoms = "; ".join(f"{e} {p[0]} {p[1]} {p[2]}" for e, p in zip(self.el, x))
        mol = build_mol({"atoms": atoms, "basis": self.basis, "charge": self.charge, "spin": self.spin})
        mf = mean_field(mol, self.method)
        E = mf.kernel()
        g = mf.nuc_grad_method().kernel()                    # Hartree / Bohr
        return E * HARTREE_TO_EV, -np.asarray(g) * HARTREE_TO_EV / BOHR_TO_A


@dataclass
class Trajectory:
    times_fs: np.ndarray
    positions: np.ndarray       # (n_frames, n_atoms, 3), every ``stride`` steps
    potential: np.ndarray
    kinetic: np.ndarray

    @property
    def total(self) -> np.ndarray:
        return self.potential + self.kinetic


def kinetic_energy(v: np.ndarray, m: np.ndarray) -> float:
    return float(0.5 * np.sum(m[:, None] * v * v) / ACC)


def run_md(force, x0: np.ndarray, v0: np.ndarray, masses: np.ndarray, dt_fs: float, n_steps: int,
           thermostat: dict | None = None, stride: int = 1, rng: np.random.Generator | None = None,
           thermostat_atoms: np.ndarray | None = None, stop=None) -> Trajectory:
    """Velocity Verlet (NVE), or BAOAB Langevin if ``thermostat={"T": K, "gamma_fs": 1/fs}``.

    ``thermostat_atoms``: boolean mask of atoms coupled to the bath (default: all).
    ``stop(x, v)`` may end the run early (e.g. when a projectile has left the surface).
    """
    x, v, m = x0.astype(float).copy(), v0.astype(float).copy(), np.asarray(masses, float)
    rng = rng or np.random.default_rng(0)
    E, F = force.energy_forces(x)
    a = F * ACC / m[:, None]
    ts, xs, pes, kes = [0.0], [x.copy()], [E], [kinetic_energy(v, m)]
    mask = np.ones(len(m), bool) if thermostat_atoms is None else np.asarray(thermostat_atoms, bool)
    if thermostat:
        g = thermostat["gamma_fs"]
        c1 = math.exp(-g * dt_fs)
        sig = np.sqrt((1 - c1 * c1) * KB_EV * thermostat["T"] * ACC / m)[:, None]
    for step in range(1, n_steps + 1):
        v += 0.5 * dt_fs * a                                   # B
        x += 0.5 * dt_fs * v                                   # A
        if thermostat:                                         # O
            noise = rng.standard_normal(v.shape)
            v[mask] = c1 * v[mask] + sig[mask] * noise[mask]
        x += 0.5 * dt_fs * v                                   # A
        E, F = force.energy_forces(x)
        a = F * ACC / m[:, None]
        v += 0.5 * dt_fs * a                                   # B
        if step % stride == 0:
            ts.append(step * dt_fs); xs.append(x.copy()); pes.append(E); kes.append(kinetic_energy(v, m))
        if stop is not None and stop(x, v):
            break
    return Trajectory(np.array(ts), np.array(xs), np.array(pes), np.array(kes))


def sticking_probability(force_factory, target_x: np.ndarray, target_m: np.ndarray, projectile_m: float,
                         collision_energy_eV: float, T_surface: float, n_traj: int = 20, dt_fs: float = 1.0,
                         n_steps: int = 4000, seed: int = 0, start_height: float = 8.0, escape_height: float = 10.0) -> dict:
    """Shoot a projectile at a thermostatted target along -z from random lateral positions.

    A trajectory counts as *stuck* if the projectile has not escaped beyond ``escape_height``
    above the target's top when the run ends. A foundation for computed sticking coefficients
    (Layer 2); production use needs a realistic ice model and potential.
    """
    rng = np.random.default_rng(seed)
    top = target_x[:, 2].max()
    stuck = 0
    for _ in range(n_traj):
        lateral = target_x[:, :2].mean(0) + rng.uniform(-2, 2, 2)
        x0 = np.vstack([target_x, [lateral[0], lateral[1], top + start_height]])
        m = np.append(target_m, projectile_m)
        v0 = np.zeros_like(x0)
        v0[-1, 2] = -math.sqrt(2 * collision_energy_eV * ACC / projectile_m)
        mask = np.append(np.ones(len(target_m), bool), False)
        traj = run_md(force_factory(), x0, v0, m, dt_fs, n_steps, {"T": T_surface, "gamma_fs": 0.01},
                      stride=50, rng=rng, thermostat_atoms=mask,
                      stop=lambda x, v: x[-1, 2] > top + escape_height and v[-1, 2] > 0)
        stuck += traj.positions[-1, -1, 2] <= top + escape_height
    return {"sticking": stuck / n_traj, "n_traj": n_traj, "collision_energy_eV": collision_energy_eV,
            "T_surface": T_surface}


def md_job(inp: dict) -> dict:
    """inputs: provider (lj | morse | abinitio), elements, positions (Å), masses (amu), dt_fs, n_steps,
    thermostat (optional), velocities (optional), provider params."""
    el = inp["elements"]
    x0 = np.array(inp["positions"], float)
    m = np.array(inp["masses"], float)
    prov = inp["provider"]
    if prov == "lj":
        force = LennardJones(el, {k: tuple(v) for k, v in inp["lj_params"].items()})
    elif prov == "morse":
        force = Morse(*inp["morse"])
    elif prov == "abinitio":
        force = AbInitio(el, inp.get("charge", 0), inp.get("spin", 0), inp.get("method", "b3lyp"), inp.get("basis", "def2-svp"))
    else:
        raise ValueError(prov)
    v0 = np.array(inp.get("velocities", np.zeros_like(x0)), float)
    tr = run_md(force, x0, v0, m, inp.get("dt_fs", 0.5), inp.get("n_steps", 1000), inp.get("thermostat"),
                stride=inp.get("stride", 10))
    return {"times_fs": tr.times_fs.tolist(), "potential_eV": tr.potential.tolist(), "kinetic_eV": tr.kinetic.tolist(),
            "final_positions": tr.positions[-1].tolist(),
            "energy_drift_eV": float(tr.total[-1] - tr.total[0]) if not inp.get("thermostat") else None,
            "provider": prov, "_software": {"chemspace.md": "0.1"}}
