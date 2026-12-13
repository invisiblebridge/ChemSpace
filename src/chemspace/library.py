"""Memory: the open molecular library.

An append-only JSON-lines file. Every record carries the value, its uncertainty, its
validity range, the method and level of theory, the cost-ladder rung that produced
it, and its provenance. A value without provenance is refused.

The library feeds back into the model: ``apply`` returns a copy of the network in
which each reaction with a library rate record uses that record instead of the
database value.
"""

from __future__ import annotations

import copy
import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

from .network import Network, RateFit

QUANTITIES = {"rate_coefficient", "branching_ratio", "binding_energy", "diffusion_barrier",
              "photo_cross_section", "rotational_constant", "dipole_moment"}


@dataclass
class PropertyRecord:
    quantity: str                 # one of QUANTITIES
    subject: str                  # "umist:<index>" or "ext:<id>" for a reaction, or a species key
    value: dict                   # e.g. {"alpha":..,"beta":..,"gamma":..} or {"value":.., "unit":..}
    uncertainty_factor: float     # 1-sigma multiplicative factor
    method: str                   # e.g. "CCSD(T)-F12/cc-pVTZ-F12 + instanton TST"
    rung: int                     # experiment cost-ladder rung that produced it (0-5)
    provenance: str               # computed / measured / estimated / literature
    reference: str                # paper, dataset DOI, or internal calculation ID
    valid_tmin: float | None = None
    valid_tmax: float | None = None
    notes: str = ""
    created: str = field(default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds"))

    def validate(self) -> None:
        if self.quantity not in QUANTITIES:
            raise ValueError(f"unknown quantity {self.quantity!r}")
        if not (self.method and self.provenance and self.reference):
            raise ValueError("a library record needs method, provenance and reference")
        if self.uncertainty_factor < 1.0:
            raise ValueError("uncertainty_factor is multiplicative and must be >= 1")
        if self.quantity == "rate_coefficient" and not {"alpha", "beta", "gamma"} <= set(self.value):
            raise ValueError("rate_coefficient value needs alpha, beta, gamma")


class Library:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.touch(exist_ok=True)

    def add(self, record: PropertyRecord) -> PropertyRecord:
        record.validate()
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(asdict(record)) + "\n")
        return record

    def records(self) -> list[PropertyRecord]:
        out = []
        with open(self.path, encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    out.append(PropertyRecord(**json.loads(line)))
        return out

    def latest(self, quantity: str) -> dict[str, PropertyRecord]:
        """Most recent record per subject (later records supersede earlier ones)."""
        out: dict[str, PropertyRecord] = {}
        for r in self.records():
            if r.quantity == quantity:
                out[r.subject] = r
        return out

    def apply(self, network: Network) -> Network:
        """Return a copy of ``network`` with library rate coefficients substituted."""
        rates = self.latest("rate_coefficient")
        if not rates:
            return network
        net = copy.copy(network)
        net.reactions = []
        for r in network.reactions:
            rec = rates.get(r.key)
            if rec is None:
                net.reactions.append(r)
                continue
            r2 = copy.copy(r)
            r2.fits = [RateFit(
                alpha=rec.value["alpha"], beta=rec.value["beta"], gamma=rec.value["gamma"],
                tmin=rec.valid_tmin if rec.valid_tmin is not None else 0.0,
                tmax=rec.valid_tmax if rec.valid_tmax is not None else 1e5,
                source_type={"computed": "C", "measured": "M"}.get(rec.provenance, "E"),
                reference=rec.reference, factor=rec.uncertainty_factor,
            )]
            r2.origin = f"ChemSpace library ({rec.method})"
            net.reactions.append(r2)
        return net


def record_rate_from_job(library: "Library", job, result, reaction_key: str, uncertainty_factor: float,
                         notes: str = "", inputs_from: list | None = None) -> PropertyRecord:
    """Turn a successful rate job (rates.capture / rates.tst) into a library record.

    The reference is the job id, so the calculation can always be traced and rerun;
    ``inputs_from`` lists the job ids of upstream calculations (e.g. the QC polarisability).
    """
    if not result.ok:
        raise ValueError(f"job {result.job_id} failed; nothing to record")
    fit = result.outputs["fit"]
    chain = f" (inputs: {', '.join(inputs_from)})" if inputs_from else ""
    return library.add(PropertyRecord(
        quantity="rate_coefficient", subject=reaction_key,
        value={"alpha": fit["alpha"], "beta": fit["beta"], "gamma": fit["gamma"]},
        uncertainty_factor=uncertainty_factor, method=result.outputs["method"], rung=job.rung,
        provenance="computed", reference=f"chemspace-job:{result.job_id}{chain}",
        valid_tmin=fit["tmin"], valid_tmax=fit["tmax"],
        notes=(notes + f" Fit max error {fit['max_rel_error']:.1%}.").strip(),
    ))
