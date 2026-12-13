"""Build data/surface/{binding_energies,grain_reactions}.csv from the UCLCHEM default files.

Run from the project root:  .venv\\Scripts\\python scripts\\build_surface_data.py

UCLCHEM writes two-letter elements in capitals (SI, CL, MG ...); RATE22 uses Si, Cl, Mg.
Adds the C3 -> CH3CCH hydrogenation chain on grains (not in the UCLCHEM default network),
with estimated binding energies flagged as such.
"""

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "surface" / "uclchem"
OUT = ROOT / "data" / "surface"
UCL = "UCLCHEM default_species.csv (commit ec9f78b, MIT licence)"

CAPS = {"SI": "Si", "CL": "Cl", "MG": "Mg", "FE": "Fe", "NA": "Na", "HE": "He"}


def fix(name: str) -> str:
    return re.sub(r"SI|CL|MG|FE|NA|HE", lambda m: CAPS[m.group(0)], name)


def main() -> None:
    be = {}
    with open(SRC / "default_species.csv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            n = r["NAME"]
            if n.startswith("#") and float(r["BINDING_ENERGY"]) > 0:
                be[fix(n[1:])] = (float(r["BINDING_ENERGY"]), float(r["MASS"]), UCL, 0)
    # Estimates for the propyne chain (UCLCHEM has #C3H2 = 5900 K and #CH3CCH = 3000 K).
    est = "ChemSpace estimate by analogy (C3 ~ C2H, C3H ~ C2H, CH2CCH ~ CH3CCH); replace with computed values"
    be.setdefault("C3", (3000.0, 36.0, est, 1))
    be.setdefault("C3H", (3000.0, 37.0, est, 1))
    be.setdefault("CH2CCH", (3000.0, 39.0, est, 1))

    with open(OUT / "binding_energies.csv", "w", encoding="utf-8", newline="") as fh:
        fh.write("# Binding energies to amorphous water ice (K). Single values; distributions come later from Layer 2.\n")
        w = csv.writer(fh)
        w.writerow(["species", "E_bind_K", "mass_amu", "source", "estimated"])
        for k, (e, m, s, est_flag) in sorted(be.items()):
            w.writerow([k, e, m, s, est_flag])

    rows = []
    with open(SRC / "default_grain_network.csv", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("!") or ",LH," not in line:
                continue
            f = line.strip().split(",")
            r1, r2, prods = fix(f[0]), fix(f[1]), [fix(x) for x in f[3:7] if x]
            if r1 == "#H" and r2 == "#H":
                continue                      # H2 formation is parameterised separately
            if not (r1.startswith("#") and r2.startswith("#")) or len(prods) > 2:
                continue                      # Eley-Rideal-like entries skipped in v0.1
            branch, ea = float(f[7]), float(f[9])
            if branch == 0:
                continue                      # switched off in UCLCHEM
            rows.append([f"UCL{len(rows) + 1:03d}", r1, r2, prods[0], prods[1] if len(prods) > 1 else "",
                         branch, ea, "UCLCHEM default_grain_network.csv (Quénard et al. 2018 based; commit ec9f78b)", ""])

    hick = ("Hickson, Wakelam & Loison 2016, Molecular Astrophysics 3-4, 1 (grain hydrogenation route to CH3CCH; "
            "citation from memory, verify); barrierless H addition assumed")
    for r1, p in (("#C3", "#C3H"), ("#C3H", "#C3H2"), ("#C3H2", "#CH2CCH"), ("#CH2CCH", "#CH3CCH")):
        rows.append([f"PRO{len(rows) + 1:03d}", "#H", r1, p, "", 1.0, 0.0, hick, "propyne chain"])

    with open(OUT / "grain_reactions.csv", "w", encoding="utf-8", newline="") as fh:
        fh.write("# Surface (Langmuir-Hinshelwood) reactions. branch = branching fraction, Ea_K = activation barrier.\n")
        w = csv.writer(fh)
        w.writerow(["id", "reactant1", "reactant2", "product1", "product2", "branch", "Ea_K", "source", "notes"])
        w.writerows(rows)
    print(f"{len(be)} binding energies, {len(rows)} surface reactions")


if __name__ == "__main__":
    main()
