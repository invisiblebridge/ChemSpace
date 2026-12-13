"""Layer 1: species identity.

A composite species key that goes beyond SMILES/InChI: charge, spin, electronic
state, nuclear-spin isomer, isotopes and phase are first-class fields. Version 0.1
fills the fields it can derive from UMIST-style names (elements, charge, phase) and
leaves the rest as ``None`` until a data source provides them.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field

# Average atomic masses (amu) for elements that occur in UMIST RATE22.
ELEMENT_MASS = {
    "H": 1.008, "D": 2.014, "He": 4.003, "C": 12.011, "N": 14.007, "O": 15.999,
    "F": 18.998, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.086,
    "P": 30.974, "S": 32.06, "Cl": 35.45, "Ar": 39.948, "K": 39.098,
    "Ca": 40.078, "Ti": 47.867, "Fe": 55.845,
}

# Pseudo-reactants used in rate files for one-body processes.
PSEUDO_SPECIES = {"PHOTON", "CRP", "CRPHOT"}

ELECTRON = "e-"

_ELEMENT_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
# Isomer prefixes such as c-C3H2, l-C3H, o-H2, p-H2, and positional isomers
# such as 1-C10H7CN / 2-C10H7CN (1- and 2-cyanonaphthalene).
_ISOMER_PREFIX = re.compile(r"^(c|l|t|o|p|cis|trans|\d+)-(?=[A-Za-z])")


@dataclass(frozen=True)
class Species:
    """Composite identity of a chemical species.

    ``name`` is the label used by the source database (UMIST/KIDA style).
    """

    name: str
    elements: tuple[tuple[str, int], ...]
    charge: int
    isomer: str | None = None
    phase: str = "gas"
    # Fields for later versions (filled from quantum chemistry or databases).
    spin_multiplicity: int | None = None
    electronic_state: str | None = None
    nuclear_spin_isomer: str | None = None
    extra: tuple = field(default=(), compare=False)

    @property
    def composition(self) -> Counter:
        return Counter(dict(self.elements))

    @property
    def mass(self) -> float:
        return sum(ELEMENT_MASS[e] * n for e, n in self.elements)

    @property
    def n_atoms(self) -> int:
        return sum(n for _, n in self.elements)

    @property
    def is_electron(self) -> bool:
        return self.name == ELECTRON

    def key(self) -> str:
        """Stable string key including the composite fields."""
        parts = [self.name, f"q={self.charge}", f"phase={self.phase}"]
        if self.isomer:
            parts.append(f"isomer={self.isomer}")
        if self.spin_multiplicity:
            parts.append(f"2S+1={self.spin_multiplicity}")
        if self.electronic_state:
            parts.append(f"state={self.electronic_state}")
        if self.nuclear_spin_isomer:
            parts.append(f"nspin={self.nuclear_spin_isomer}")
        return "|".join(parts)


def parse_species(name: str) -> Species:
    """Parse a UMIST-style species label into a :class:`Species`.

    Handles charges (``HCO+``, ``C4H-``), electrons (``e-``), repeated element
    groups (``CH3OCH3``), and isomer prefixes (``c-C5H``).
    """
    if name in PSEUDO_SPECIES:
        raise ValueError(f"{name!r} is a pseudo-reactant, not a species")
    if name == ELECTRON:
        return Species(name=name, elements=(), charge=-1)

    body = name
    phase = "gas"
    if body.startswith("#"):          # surface (ice) species, UCLCHEM/KIDA convention
        phase = "surface"
        body = body[1:]
    charge = 0
    while body and body[-1] in "+-":
        charge += 1 if body[-1] == "+" else -1
        body = body[:-1]

    prefixes = []
    while (m := _ISOMER_PREFIX.match(body)):
        prefixes.append(m.group(1))
        body = body[m.end():]
    isomer = "-".join(prefixes) or None

    counts: Counter = Counter()
    pos = 0
    for tok in _ELEMENT_TOKEN.finditer(body):
        if tok.start() != pos:
            raise ValueError(f"cannot parse species name {name!r}")
        element, n = tok.group(1), tok.group(2)
        if element not in ELEMENT_MASS:
            raise ValueError(f"unknown element {element!r} in {name!r}")
        counts[element] += int(n) if n else 1
        pos = tok.end()
    if pos != len(body) or not counts:
        raise ValueError(f"cannot parse species name {name!r}")

    return Species(name=name, elements=tuple(sorted(counts.items())), charge=charge, isomer=isomer, phase=phase)
