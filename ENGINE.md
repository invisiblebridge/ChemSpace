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
uv venv --python 3.13 .venv
uv pip install --python .venv -e ".[dev]"
.venv\Scripts\chemspace baseline                         # ~10 s: run TMC-1, validate, judge
.venv\Scripts\chemspace loop --samples 160 --workers 11  # ~5 min: one loop iteration, writes runs/tmc1/iteration_NNN/report.md
.venv\Scripts\python -m pytest -q                        # 31 tests (set CHEMSPACE_WSL_TESTS=1 to include the PySCF test)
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

## Capabilities (foundations)

ChemSpace's experiments are calculations. Each runs as a **job** (`jobs.py`): a JSON spec with a content hash, so
identical calculations are never repeated. A job is run by an executor (in-process, or under WSL where PySCF lives;
an HPC executor would use the same file-in, file-out contract), and its result can be written to the library with
the job id as its reference (`library.record_rate_from_job`).

| Capability | Module | What works now | Validated against |
|---|---|---|---|
| **Quantum chemistry** | `qc.py` (PySCF, via WSL) | Energies (HF, DFT, MP2, CCSD(T)); geometry optimisation; harmonic frequencies and ZPE; dipole, finite-field polarisability, rotational constants; counterpoise-corrected binding energies | H₂O dipole 1.854 D (exp. 1.855); H₂O polarisability 1.445 Å³ (exp. ~1.45); CO B = 1.932 cm⁻¹ (exp. Bₑ 1.931); water dimer 4.4 kcal/mol (CCSD(T)/CBS 4.97; small basis) |
| **Rate theory** | `rates.py` | Langevin, Su–Chesnavich ion–dipole and dispersion capture; TST with partition functions; Wigner and Eckart tunnelling; fit to the UMIST/KIDA Kooij form | Analytic Langevin; Eckart → Wigner at high T; Kooij fit round-trip |
| **Photochemistry** | `photo.py` | TDDFT excitations → broadened cross-sections → photorates in the Draine ISRF (UMIST PH α) | H₂O → OH + H: 5.7×10⁻¹⁰ s⁻¹ vs RATE22/Heays et al. 2017 7.7×10⁻¹⁰ s⁻¹ |
| **Molecular dynamics** | `md.py` | Velocity Verlet and BAOAB Langevin; Lennard-Jones, Morse and ab initio (PySCF gradient) forces; sticking-probability driver | Morse H₂ vibrational frequency within 2%; NVE energy conservation |
| **Surface chemistry** | `surface.py`, `data/surface/` | Two-phase gas–grain rate equations: freeze-out, thermal / cosmic-ray / photo desorption, diffusive surface reactions with tunnelling and reaction–diffusion competition, chemical desorption; UCLCHEM binding energies and surface network (MIT) plus the C₃ → CH₃CCH chain | Element conservation 10⁻¹⁵; water ice ~10⁻⁴; TMC-1 fit improves from 56 to 90 of 136 species within ×10 |
| **Atmospheric chemistry** | `atmosphere.py` | 1-D column: eddy diffusion, two-body, three-body fall-off and photolysis with slant-path optical depth, surface deposition, steady state | Chapman ozone layer: number-density peak 26 km, mixing-ratio peak ~40 km, 438 DU (pure-O Chapman overestimates Earth's ~300 DU) |

**First closed-loop experiment.** The policy ranked H₃⁺ + C → CH⁺ + H₂ (RATE22 2.0×10⁻⁹, factor-2 uncertainty) as the
top calculation. A rung-2 job computed α(C) = 1.86 Å³ (B3LYP/aug-cc-pVTZ); a rung-1 capture job gave
k = 2.06×10⁻⁹ cm³ s⁻¹; the result is in `library/library.jsonl` with uncertainty ×1.5 and the job chain as its
reference, and every later run uses it.

Run with gas–grain chemistry: add `--grains` (and `--cd 0.01` for the chemical-desorption efficiency) to `baseline` or `loop`.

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
| Experiments | `jobs.py`, `qc.py`, `rates.py`, `photo.py`, `md.py` | Jobs and executors; the calculations on the cost ladder |
| Environments | `surface.py`, `atmosphere.py` | Gas–grain chemistry; 1-D planetary columns |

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

- **Grain chemistry is a two-phase rate-equation model.** No ion freeze-out, no bulk ice (three-phase), no non-diffusive mechanisms; photodesorption uses a sub-monolayer approximation. Binding energies are single values (UCLCHEM file), three of them (C₃, C₃H, CH₂CCH) are estimates, and the Hickson et al. 2016 citation for the C₃ chain is from memory and must be checked.
- **Quantum chemistry is foundation-level.** No transition-state search yet (TST needs a TS geometry supplied); no dispersion correction for DFT binding energies; ice is represented by small clusters. Photorates lack the dust-shielding factor γ and the cosmic-ray-induced UV field.
- **The atmosphere model is checked only on Chapman ozone** with rounded, illustrative band parameters; a real planetary network (e.g. Titan) needs wavelength-resolved cross-sections and a sourced network.
- **Aromatic extension is literature-limited.** Of its 92 reactions, 43 are estimates (factor-10 uncertainty) and none has a low-temperature measurement. The two most relevant 2026 papers (Loison & Jacovella, on C-atom addition — publication status unclear; A&A 709, A255, on benzene) could not be read in full, so their reactions are not yet included. The Burkhardt et al. 2021 indene ion rates were read from scrambled text and need a spot-check against the journal table.
- **No network growth yet.** Loop 2 produces questions with flux diagnostics, not proposed pathways.
- **Experiments are not yet launched automatically from the policy.** The job layer runs them; mapping each proposal to a job spec (geometries, method choice) still needs a person.
- **Sensitivity is brute-force Monte Carlo** (~1–2 s per sample per core). A differentiable solver would give exact local sensitivities.

## Next steps (Phase 0 → Phase 1)

1. **Automate proposal → job.** For rung-1 proposals, build the capture job automatically from library or QC dipoles and polarisabilities.
2. **Binding-energy and diffusion distributions** on larger amorphous-ice clusters (with dispersion-corrected DFT), starting with the species the surface sensitivity ranks highest (O freeze-out already appears).
3. **Transition-state search** (NEB / dimer via geomeTRIC or ASE) so that rung-3 barriers run end to end.
4. **Network growth:** reaction families with capture-theory triage, aimed at the indene and cyanoindene gap, the only remaining Loop 2 problems with grains on.
5. **UCLCHEM / NAUTILUS cross-check** of the gas–grain results (UCLCHEM needs `gfortran` in WSL: `sudo apt-get install -y gfortran`).
6. **A sourced Titan network** in the 1-D column model, with wavelength-resolved cross-sections, as the first planetary target.
7. **KIDA** (kida.uva.2024) as a second gas-phase network with its F₀ and g uncertainty factors.
