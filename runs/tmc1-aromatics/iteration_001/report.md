# ChemSpace discovery loop — iteration 1

**Environment:** TMC-1 (RATE22 dark cloud): T = 10.0 K, n(H2) = 1.0e+04 cm⁻³, ζ = 1.30e-17 s⁻¹, A_V = 10.0 mag.  
**Network:** UMIST RATE22 + 92 extension reactions: 753 species, 8858 reactions (AD:142, CD:14, CE:663, CP:12, CR:437, DR:841, IN:3507, MN:1501, NN:1030, PH:509, RA:152, REA:30, RR:20)  
**Library records applied:** 0  
**Solver:** ok; max element drift 8.7e-15; model 6.8 s, sensitivity 363 s (160 samples).

## 1. Model (activate step)

583 of 8858 rate fits are used outside their validated temperature range at 10.0 K: NN 501, IN 36, RA 16, CD 13, DR 10, CE 6, AD 1.

## 2. Solver validation against the published RATE22 model

At 1.6e+05 yr, for 145 species: median |Δlog| = 0.18 dex; 74% within a factor of 2; 99% within a factor of 10.

| Species | RATE22 model | ChemSpace | Δlog |
|---|---|---|---|
| HC3S | 3.20e-10 | 5.01e-12 | -1.81 |
| CH2NH | 1.50e-11 | 1.52e-12 | -0.99 |
| C10H | 1.40e-11 | 1.73e-12 | -0.91 |
| C10H- | 2.80e-13 | 4.73e-14 | -0.77 |
| CH3C8H | 5.90e-21 | 1.02e-21 | -0.76 |
| C9H | 1.20e-11 | 2.13e-12 | -0.75 |
| NCS | 1.70e-12 | 9.45e-12 | +0.75 |
| HSCN | 2.40e-13 | 1.13e-12 | +0.67 |

## 3. Judge: model versus TMC-1 observations

| Time (yr) | D | D_red | N_R | N within ×10 | detected |
|---|---|---|---|---|---|
| 1.6e+05 (RATE22 reference time) | 2.31 | 1.37 | 17 | 52 | 136 |
| 2.0e+05 (best fit) | 2.30 | 1.41 | 15 | 56 | 136 |

Published RATE22 values at 1.6e5 yr: D = 1.89, D_red = 1.41, N_R = 9, N = 55 of 134 (Millar et al. 2024, Table 8).

**Observed species absent from the network (2):** c-C5H, c-C3HCCH. These are Loop 2 problems at the species level: the network cannot predict them at all.

Largest discrepancies (detected species):

| Species | Observed | Model | Δlog | Model spread (dex) |
|---|---|---|---|---|
| c-C9H8 | 9.04e-10 | 1.00e-30 | -20.96 | 0.92 |
| c-C9H7CN | 2.10e-11 | 1.00e-30 | -19.32 | 2.15 |
| CH3CHCH2 | 4.00e-09 | 7.42e-22 | -12.73 | 1.43 |
| CH3CHCHCN | 1.80e-11 | 7.04e-24 | -12.41 | 1.50 |
| C5H6 | 1.20e-09 | 8.59e-21 | -11.14 | 1.59 |
| C5H5CN | 1.00e-10 | 1.46e-20 | -9.83 | 1.27 |
| 2-C10H7CN | 7.05e-11 | 7.24e-20 | -8.99 | 2.24 |
| 1-C10H7CN | 7.35e-11 | 1.65e-19 | -8.65 | 2.26 |
| CH3OCH3 | 2.50e-10 | 1.10e-18 | -8.36 | 1.03 |
| CH3OH | 4.80e-09 | 2.37e-15 | -6.31 | 1.09 |
| HCOOCH3 | 1.10e-10 | 2.14e-16 | -5.71 | 1.56 |
| CH3COCH3 | 1.40e-11 | 1.72e-16 | -4.91 | 1.12 |
| H2CCCHC3N | 1.20e-11 | 8.04e-16 | -4.17 | 1.23 |
| CH3C4H | 1.30e-09 | 1.11e-13 | -4.07 | 1.05 |
| H2CCCHCCH | 1.20e-09 | 1.11e-13 | -4.03 | 1.11 |

## 4. Decide

Targets: 7 detected species off by more than a factor of 10.  
- **Consistent within observational error:** 0
- **Loop 1, missing data** (gap explainable by current rate uncertainties): 2 — C6H5CN, C6H5CCH
- **Loop 2, missing structure** (gap too large for any plausible rate change): 5 — C5H5CN, 1-C10H7CN, 2-C10H7CN, c-C9H8, c-C9H7CN

- Correlations below |rho| = 0.36 are treated as sampling noise (160 samples; family-wise 5% threshold over 8858 reactions). More samples lower this threshold.

### 4.1 Loop 1: ranked calculations (experiment cost ladder)

| # | Reaction | Type | Now (F, provenance) | Rung | Priority | Main targets (ρ) |
|---|---|---|---|---|---|---|
| 1 | `CH4 + C5H2+ -> C6H5+ + H` (umist:2992) | IN | ×2, literature | 1 | 0.229 | C6H5CN (+0.37) |
| 2 | `H3+ + C -> CH+ + H2` (umist:3447) | IN | ×2, literature | 1 | 0.138 | C5H5CN (+0.42) |
| 3 | `O + C2H -> CO + CH` (umist:7545) | NN | ×10, literature | 2 | 0.0792 | C6H5CCH (-0.61) |
| 4 | `C6H5 + HCCCHCHCN -> 1-C10H7CN + H` (ext:AROM007) | NN | ×10, literature [extension:aromatics_candidates] | 2 | 0.0406 | 1-C10H7CN (+0.40) |
| 5 | `H2 + CRP -> H2+ + e-` (umist:827) | CP | ×2, literature | 4 | 0.00036 | 2-C10H7CN (+0.38) |

Suggested methods:

1. `CH4 + C5H2+ -> C6H5+ + H` — rung 1: analytic / ML triage: Capture theory (Langevin / ADO / SACM with dipole from rate22_dipole.specs), then check product branching with DFT.
2. `H3+ + C -> CH+ + H2` — rung 1: analytic / ML triage: Capture theory (Langevin / ADO / SACM with dipole from rate22_dipole.specs), then check product branching with DFT.
3. `O + C2H -> CO + CH` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.
4. `C6H5 + HCCCHCHCN -> 1-C10H7CN + H` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.
5. `H2 + CRP -> H2+ + e-` — rung 4: laboratory measurement (partner): Storage-ring / afterglow measurement of rate and product branching (theory unreliable for these).

### 4.2 Loop 2: structural questions

**C5H5CN** (Δlog -9.83; model spread 1.27 dex): C5H5CN is underproduced by 10^9.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C2N + CH2CHCHCH2 -> C5H5CN + H` (53%); `C5H5CNH+ + e- -> C5H5CN + H` (45%); `CN + C5H6 -> C5H5CN + H` (2%)
Main destruction now: `H3O+ + C5H5CN -> C5H5CNH+ + H2O` (45%); `HCO+ + C5H5CN -> C5H5CNH+ + CO` (28%); `H3+ + C5H5CN -> C5H5CNH+ + H2` (13%); `H+ + C5H5CN -> C5H5+ + HCN` (7%)

Upstream trace (main route, least-abundant precursor at each step): C5H5CN (1.5e-20) ← CH2CHCHCH2 (6.8e-18) ← C4H7+ (9.5e-19) ← C2H4+ (1.1e-11)

**1-C10H7CN** (Δlog -8.65; model spread 2.26 dex): 1-C10H7CN is underproduced by 10^8.6; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `1-C10H7CNH+ + e- -> 1-C10H7CN + H` (36%); `C6H5 + HCCCHCHCN -> 1-C10H7CN + H` (32%); `CN + C10H8 -> 1-C10H7CN + H` (32%)
Main destruction now: `H3O+ + 1-C10H7CN -> 1-C10H7CNH+ + H2O` (40%); `HCO+ + 1-C10H7CN -> 1-C10H7CNH+ + CO` (25%); `H3+ + 1-C10H7CN -> 1-C10H7CNH+ + H2` (12%); `C+ + 1-C10H7CN -> C6H5+ + C2N + C4H2` (11%)

Upstream trace (main route, least-abundant precursor at each step): 1-C10H7CN (1.6e-19) ← HCCCHCHCN (2.6e-14) ← CH2CHCCH (8.9e-13) ← C2H4 (5.9e-11)

**2-C10H7CN** (Δlog -8.99; model spread 2.24 dex): 2-C10H7CN is underproduced by 10^9.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + C10H8 -> 2-C10H7CN + H` (65%); `2-C10H7CNH+ + e- -> 2-C10H7CN + H` (35%)
Main destruction now: `H3O+ + 2-C10H7CN -> 2-C10H7CNH+ + H2O` (40%); `HCO+ + 2-C10H7CN -> 2-C10H7CNH+ + CO` (25%); `H3+ + 2-C10H7CN -> 2-C10H7CNH+ + H2` (12%); `C+ + 2-C10H7CN -> C6H5+ + C2N + C4H2` (11%)

Upstream trace (main route, least-abundant precursor at each step): 2-C10H7CN (7.2e-20) ← C10H8 (9.6e-18) ← CH2CHCCH (8.9e-13) ← C2H4 (5.9e-11)

**c-C9H8** (Δlog -20.96; model spread 0.92 dex): c-C9H8 is underproduced by 10^21.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C9H9+ + e- -> c-C9H8 + H` (100%)
Main destruction now: `C + c-C9H8 -> C10H7 + H` (99%); `H3O+ + c-C9H8 -> C9H9+ + H2O` (0%); `HCO+ + c-C9H8 -> C9H9+ + CO` (0%); `H3+ + c-C9H8 -> C9H9+ + H2` (0%)

**c-C9H7CN** (Δlog -19.32; model spread 2.15 dex): c-C9H7CN is underproduced by 10^19.3; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `c-C9H7CNH+ + e- -> c-C9H7CN + H` (100%); `CN + c-C9H8 -> c-C9H7CN + H` (0%)
Main destruction now: `H3O+ + c-C9H7CN -> c-C9H7CNH+ + H2O` (39%); `HCO+ + c-C9H7CN -> c-C9H7CNH+ + CO` (24%); `H3+ + c-C9H7CN -> c-C9H7CNH+ + H2` (13%); `C+ + c-C9H7CN -> C5H5+ + C5H2 + CN` (3%)

Upstream trace (main route, least-abundant precursor at each step): c-C9H7CN (1.0e-40) ← c-C9H8 (1.0e-40)

## 5. Next step (assisted autonomy)

Pick calculations from 4.1, run them, and record each result in the library (`chemspace record ...`). The next iteration uses them automatically. Loop 2 questions need a researcher until automated pathway search (network growth) is built.
