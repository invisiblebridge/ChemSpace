# ChemSpace engine (v0.1)

The first working version of the [ChemSpace](README.md) research loop for
astrochemistry, where the experiments are calculations and the measurements come from telescopes.

```
MODEL → PREDICT → JUDGE → DECIDE → (EXPERIMENT) → REMEMBER → MODEL
```

v0.1 runs at **assisted autonomy**: the loop runs the model, judges it against TMC-1 observations,
runs a global sensitivity analysis, classifies every discrepancy as Loop 1 (missing data) or Loop 2
(missing structure), ranks calculations on the experiment cost ladder, and writes a report. A
researcher runs the chosen calculation and records the result; the next iteration uses it.

## Quick start

```powershell
cd engine
uv venv --python 3.13 .venv
uv pip install --python .venv -e ".[dev]"
.venv\Scripts\chemspace baseline                         # ~10 s: run TMC-1, validate, judge
.venv\Scripts\chemspace loop --samples 160 --workers 11  # ~5 min: one loop iteration, writes runs/tmc1/iteration_NNN/report.md
.venv\Scripts\python -m pytest -q                        # 19 tests
```

Record a result (it then supersedes the database value in every later iteration):

```powershell
.venv\Scripts\chemspace record --reaction 7545 --alpha 1.0e-10 --factor 1.5 --rung 3 `
  --method "CCSD(T)-F12/cc-pVTZ-F12 + TST with tunnelling" --reference "calc-2026-001"
```

### Aromatic ladder (flagship)

```powershell
.venv\Scripts\chemspace loop --ext data/extensions/aromatics_candidates.csv --obs data/observations/tmc1_aromatics.csv `
  --targets C6H5CN,C6H5CCH,C5H5CN,1-C10H7CN,2-C10H7CN,c-C9H8,c-C9H7CN --run-name tmc1-aromatics --samples 160 --workers 11
```

The extension adds 92 literature-sourced reactions and 16 species (indene, indenyl, naphthalene, naphthyl,
1-/2-cyanonaphthalene, cyanoindene, dihydronaphthalene and their ions) to RATE22; sources and caveats are in
[`data/extensions/aromatics_SOURCES.md`](data/extensions/aromatics_SOURCES.md). Extension reactions must carry a
source type, an uncertainty factor and a reference; unbalanced rows are rejected, and a row duplicating a RATE22
reaction over a new temperature range is added as an extra fit of that reaction.

**First result (iteration 1, at the best-fit time 2×10⁵ yr):**

| Species | Observed | Model | Gap | Loop |
|---|---|---|---|---|
| Benzonitrile C₆H₅CN | 1.7×10⁻¹⁰ | 5×10⁻¹³ | ×340 | 1 (data) |
| Phenylacetylene C₆H₅CCH | 2.5×10⁻¹⁰ | 6×10⁻¹³ | ×450 | 1 (data) |
| Cyanocyclopentadiene C₅H₅CN | 1.0×10⁻¹⁰ | 1×10⁻²⁰ | ×10¹⁰ | 2 (structure) |
| 1-/2-Cyanonaphthalene | 7×10⁻¹¹ each | ~1×10⁻¹⁹ | ×10⁹ | 2 (structure) |
| Indene, cyanoindene | 9×10⁻¹⁰, 2×10⁻¹¹ | none formed | — | 2 (structure) |

The upstream traces locate the bottleneck in the **small unsaturated hydrocarbons**, not in the ring chemistry:
cyanonaphthalene ← naphthalene (10⁻¹⁷) ← phenyl + vinylacetylene ← vinylacetylene (9×10⁻¹³) ← C₂H + C₂H₄ ← C₂H₄ (6×10⁻¹¹);
C₅H₅CN ← 1,3-butadiene (7×10⁻¹⁸) ← C₄H₇⁺ ← C₂H₄⁺. Indene has **no formation route** in the literature-sourced network
(its one barrierless source, CH + styrene, needs styrene, which RATE22 lacks), so indene and cyanoindene are pure
missing-structure problems. These are the questions the next iterations, and network growth, must answer.

**Iteration 2** adds `data/extensions/benzene_routes_2026.csv` (measured l-C₃H₃⁺ + C₃H₄ rates, the computed C₂H₄ + l-C₃H₃⁺
channel, and 10 K tunnelling rates for C₂H/CN/OH + H₂; sources in `benzene_routes_2026_SOURCES.md`) and the competing
hypothesis `hypothesis_phenylium_slow.csv`. Counterfactual runs (`--clamp SPECIES=VALUE` holds a species at a fixed
abundance) show that **propyne supply is the bottleneck for single-ring aromatics**: with propyne at its observed level,
benzonitrile goes from ×300 to ×6 too low. The two-ring gap (~10³) is not fixed by supplying propyne or vinylacetylene,
so it needs new ring-growth chemistry. Full write-up: [`runs/tmc1-aromatics/FINDINGS.md`](runs/tmc1-aromatics/FINDINGS.md).

```powershell
# counterfactual example: what if propyne were at its observed abundance?
.venv\Scripts\chemspace baseline --ext data/extensions/aromatics_candidates.csv --ext data/extensions/benzene_routes_2026.csv `
  --replace-duplicates --obs data/observations/tmc1_aromatics.csv --targets C6H5CN,1-C10H7CN --clamp CH3CCH=1.2e-8
```

## What each module does

| Loop component | Module | v0.1 contents |
|---|---|---|
| Model: species identity | `species.py` | Composite species key (charge, isomer, phase; spin, state, nuclear-spin fields reserved) |
| Model: network | `network.py` | UMIST RATE22 loader, rate formulae, provenance and uncertainty per fit, element/charge balance check, **activate** report (fits used outside their validated T range) |
| Model: environment | `environment.py` | Environment vector; RATE22 TMC-1 parameters and initial abundances |
| Predict | `kinetics.py` | Reference gas-phase backend: sparse-Jacobian BDF solver, H₂ formation on grains, conservation checks, production/destruction flux analysis, upstream precursor trace, counterfactual clamping |
| Measurement | `observations.py`, `data/observations/` | 149 TMC-1 observations (134 detections, 15 upper limits) with references |
| Judge | `judge.py` | RATE22 metrics (D, D_red, N_R, N within ×10), best-time search |
| Decision policy | `sensitivity.py`, `policy.py` | Lognormal Monte Carlo over all rates, Spearman ranking with multiple-testing-corrected significance, Loop 1 / Loop 2 classification, cost-ladder rung and method per reaction, priority = information gain / cost |
| Memory | `library.py`, `library/library.jsonl` | Append-only property library; refuses values without method, provenance and reference; feeds back into the network |
| Orchestration | `loop.py`, `cli.py` | One loop iteration, Markdown + JSON report |

## Validation so far

- **Network:** all 8,767 RATE22 reactions load (one malformed line, 5488, is repaired); 737 species; every reaction balances in elements and charge.
- **Solver against the published RATE22 model:** for 146 species at 1.6×10⁵ yr, median |Δlog| = 0.18 dex, 74% within a factor of 2, 99% within a factor of 10. Elements are conserved to ~10⁻¹⁴.
- **Judge against the published metrics:** applied to the paper's own model column, our judge reproduces RATE22 Table 8 exactly (D = 1.89, D_red = 1.41, N_R = 9, N = 55). Our own model gives D = 1.93, D_red = 1.37, N = 52 at 1.6×10⁵ yr.
- **Analytic test:** a pseudo-first-order decay matches the exact solution to 10⁻⁴.

Remaining differences from the published model (for example HC₃S, CH₂NH, C₉H/C₁₀H) probably come from details we do not reproduce exactly: the sulphur abundance (the paper's Table 7 and the machine-readable `.specs` file disagree by a factor of 2), the H₂-formation treatment, and the solver. They should be understood before any result relies on those species.

## Data and sources

- `data/umist22/`: UMIST Database for Astrochemistry RATE22 files from <https://umistdatabase.uk/downloads>. Millar, Walsh, Van de Sande & Markwick 2024, A&A 682, A109.
- `data/observations/tmc1_rate22_tableA1.csv`: Table A.1 of the same paper, extracted from the arXiv PDF (2311.03936). Each row keeps the paper's reference code and citation for the observed value. The extraction reproduces the paper's Table 8 statistics, which is a strong check, but spot-check any value before citing it.
- Observational uncertainties are not given per species in that table; the judge assumes 0.5 dex (a factor of about 3). This is a stated assumption.

## Known limits of v0.1

- **Gas phase only.** No freeze-out or grain-surface chemistry, so ice-formed molecules (CH₃OH, CH₃OCH₃, HCOOCH₃, ...) are correctly flagged as Loop 2 problems but cannot be fixed yet.
- **Aromatic extension is literature-limited.** Of its 92 reactions, 43 are estimates (factor-10 uncertainty) and none has a low-temperature measurement. The two most relevant 2026 papers (Loison & Jacovella, A&A 715, A35, on C-atom addition; A&A 709, A255, on benzene) could not be read in full, so their reactions are not yet included. The Burkhardt et al. 2021 indene ion rates were read from scrambled text and need a spot-check against the journal table.
- **No network growth yet.** Loop 2 produces questions with flux diagnostics, not proposed pathways.
- **Experiments are not executed automatically.** The cost ladder chooses and justifies them; people run them.
- **Sensitivity is brute-force Monte Carlo** (~1–2 s per sample per core). A differentiable solver would give exact local sensitivities.

## Next steps (Phase 0 → Phase 1)

1. Cross-check against UCLCHEM once `gfortran` is installed in WSL (`sudo apt-get install -y gfortran`). The UCLCHEM source is already cloned at `~/chemspace/UCLCHEM` in WSL.
2. Add KIDA (kida.uva.2024) as a second network, with its per-reaction uncertainty factors F₀ and g.
3. Add the Loison & Jacovella 2026 C-addition network and the A&A 709, A255 benzene revisions (needs the PDFs), and styrene chemistry for an indene source.
4. Implement the first Loop 1 executor: capture-theory rates (rung 1) using dipole moments from `rate22_dipole.specs` plus polarizabilities.
5. Begin the **grow** operation: reaction families with capture-theory triage, starting from the benzonitrile supply question.
6. Add freeze-out and a simple grain-surface module, or use UCLCHEM/NAUTILUS for grain chemistry.
