"""Experiments as jobs: the robot of the self-driving lab.

A *job* is one calculation on the cost ladder (a capture rate, a DFT energy, a TDDFT
spectrum, an MD run, ...). It is described by a JSON-serialisable spec, identified by a
hash of that spec (so identical calculations are never run twice), dispatched to an
*executor*, and its result is stored with full provenance. Results that are molecular
properties can then be written to the library.

Executors:
- ``LocalExecutor``: runs in this Python process.
- ``WSLExecutor``: runs in a Linux environment under WSL (where PySCF is installed),
  by handing a job file to ``python -m chemspace.jobs <job.json>``. An HPC/SLURM executor
  would follow the same file-in, file-out contract.
"""

from __future__ import annotations

import hashlib
import importlib
import json
import platform
import subprocess
import sys
import time
import traceback
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

_REGISTRY: dict[str, str] = {
    # kind -> "module:function". Modules are imported lazily so that, e.g., PySCF is
    # only needed where quantum-chemistry jobs actually run.
    "rates.capture": "chemspace.rates:capture_job",
    "rates.tst": "chemspace.rates:tst_job",
    "qc.energy": "chemspace.qc:energy_job",
    "qc.optimize": "chemspace.qc:optimize_job",
    "qc.properties": "chemspace.qc:properties_job",
    "qc.frequencies": "chemspace.qc:frequencies_job",
    "qc.binding_energy": "chemspace.qc:binding_energy_job",
    "photo.tddft": "chemspace.photo:tddft_job",
    "md.run": "chemspace.md:md_job",
}


def register(kind: str, target: str) -> None:
    _REGISTRY[kind] = target


def resolve(kind: str) -> Callable[[dict], dict]:
    if kind not in _REGISTRY:
        raise KeyError(f"unknown job kind {kind!r}; known: {sorted(_REGISTRY)}")
    mod, fn = _REGISTRY[kind].split(":")
    return getattr(importlib.import_module(mod), fn)


@dataclass
class Job:
    kind: str
    inputs: dict
    rung: int = 1
    purpose: str = ""              # e.g. the reaction key or loop question this serves

    @property
    def id(self) -> str:
        blob = json.dumps({"kind": self.kind, "inputs": self.inputs}, sort_keys=True)
        return f"{self.kind.replace('.', '-')}-{hashlib.sha256(blob.encode()).hexdigest()[:12]}"


@dataclass
class JobResult:
    job_id: str
    kind: str
    ok: bool
    outputs: dict
    error: str = ""
    seconds: float = 0.0
    host: str = field(default_factory=platform.node)
    software: dict = field(default_factory=dict)
    finished: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))


def execute(job: Job) -> JobResult:
    """Run a job in this process (used by every executor, ultimately)."""
    t0 = time.time()
    try:
        out = resolve(job.kind)(job.inputs)
        sw = out.pop("_software", {})
        return JobResult(job.id, job.kind, True, out, seconds=time.time() - t0, software=sw)
    except Exception as exc:  # a failed experiment is a result too
        return JobResult(job.id, job.kind, False, {}, error=f"{exc!r}\n{traceback.format_exc()}", seconds=time.time() - t0)


class JobStore:
    """File-based store: runs/jobs/<job_id>/{job.json,result.json}. Results are cached by job id."""

    def __init__(self, root: str | Path):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def dir(self, job: Job) -> Path:
        d = self.root / job.id
        d.mkdir(parents=True, exist_ok=True)
        return d

    def write_job(self, job: Job) -> Path:
        p = self.dir(job) / "job.json"
        p.write_text(json.dumps(asdict(job), indent=2), encoding="utf-8")
        return p

    def cached(self, job: Job) -> JobResult | None:
        p = self.root / job.id / "result.json"
        if p.exists():
            r = JobResult(**json.loads(p.read_text(encoding="utf-8")))
            return r if r.ok else None
        return None

    def save(self, result: JobResult) -> None:
        (self.root / result.job_id).mkdir(parents=True, exist_ok=True)
        (self.root / result.job_id / "result.json").write_text(json.dumps(asdict(result), indent=2), encoding="utf-8")


class LocalExecutor:
    def __init__(self, store: JobStore):
        self.store = store

    def run(self, job: Job, use_cache: bool = True) -> JobResult:
        if use_cache and (c := self.store.cached(job)):
            return c
        self.store.write_job(job)
        res = execute(job)
        self.store.save(res)
        return res


def to_wsl_path(p: Path) -> str:
    p = Path(p).resolve()
    drive = p.drive.rstrip(":").lower()
    return f"/mnt/{drive}" + p.as_posix()[len(p.drive):]


class WSLExecutor(LocalExecutor):
    """Run jobs inside WSL, where Linux-only codes (PySCF) are installed.

    ``python`` is the interpreter of a WSL virtual environment that has chemspace
    installed (``uv pip install -e /mnt/c/.../engine``) plus the compute packages.
    """

    def __init__(self, store: JobStore, python: str = "~/chemspace/qcenv/bin/python",
                 distro: str = "Ubuntu", threads: int | None = None):
        super().__init__(store)
        self.python, self.distro, self.threads = python, distro, threads

    def run(self, job: Job, use_cache: bool = True, timeout: float | None = None) -> JobResult:
        if use_cache and (c := self.store.cached(job)):
            return c
        jp = self.store.write_job(job)
        env = f"OMP_NUM_THREADS={self.threads} " if self.threads else ""
        cmd = ["wsl", "-d", self.distro, "--", "bash", "-lc",
               f"{env}{self.python} -m chemspace.jobs '{to_wsl_path(jp)}'"]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        rp = jp.parent / "result.json"
        if not rp.exists():
            res = JobResult(job.id, job.kind, False, {}, error=f"WSL run failed ({proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
            self.store.save(res)
            return res
        return JobResult(**json.loads(rp.read_text(encoding="utf-8")))


def _worker(job_path: str) -> None:
    """Entry point inside the executing environment: job.json in, result.json out."""
    p = Path(job_path)
    job = Job(**json.loads(p.read_text(encoding="utf-8")))
    res = execute(job)
    (p.parent / "result.json").write_text(json.dumps(asdict(res), indent=2), encoding="utf-8")


if __name__ == "__main__":
    _worker(sys.argv[1])
