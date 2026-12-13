# ChemSpace discovery loop — iteration 3

**Environment:** TMC-1 (RATE22 dark cloud): T = 10.0 K, n(H2) = 1.0e+04 cm⁻³, ζ = 1.30e-17 s⁻¹, A_V = 10.0 mag.  
**Network:** UMIST RATE22 + 92 extension reactions + 18 extension reactions + grains: 842 species, 9296 reactions (AD:142, CD:14, CDES:44, CE:663, CP:12, CR:437, CRD:81, DR:841, FR:81, IN:3520, LH:56, MN:1501, NN:1030, PD:81, PH:509, RA:153, REA:30, RR:20, TD:81)  
**Library records applied:** 1  
**Solver:** ok; max element drift 1.0e-14; model 9.7 s, sensitivity 157 s (160 samples).

## 1. Model (activate step)

582 of 9296 rate fits are used outside their validated temperature range at 10.0 K: NN 498, IN 37, RA 17, CD 13, DR 10, CE 6, AD 1.

## 2. Solver validation against the published RATE22 model

At 1.6e+05 yr, for 145 species: median |Δlog| = 0.28 dex; 52% within a factor of 2; 94% within a factor of 10.

| Species | RATE22 model | ChemSpace | Δlog |
|---|---|---|---|
| CH3OH | 1.70e-15 | 1.35e-12 | +2.90 |
| CH3OCH3 | 5.50e-19 | 5.09e-17 | +1.97 |
| HC3S | 3.20e-10 | 9.48e-12 | -1.53 |
| C5H6 | 1.10e-20 | 3.10e-19 | +1.45 |
| CH3CHCHCN | 6.20e-24 | 1.07e-22 | +1.24 |
| H2S | 3.50e-13 | 5.41e-12 | +1.19 |
| C5H5CN | 1.50e-20 | 1.75e-19 | +1.07 |
| H2CCCS | 6.20e-14 | 6.84e-13 | +1.04 |

## 3. Judge: model versus TMC-1 observations

| Time (yr) | D | D_red | N_R | N within ×10 | detected |
|---|---|---|---|---|---|
| 1.6e+05 (RATE22 reference time) | 2.08 | 1.35 | 11 | 61 | 136 |
| 2.3e+06 (best fit) | 1.24 | 0.84 | 6 | 90 | 136 |

Published RATE22 values at 1.6e5 yr: D = 1.89, D_red = 1.41, N_R = 9, N = 55 of 134 (Millar et al. 2024, Table 8).

**Observed species absent from the network (2):** c-C5H, c-C3HCCH. These are Loop 2 problems at the species level: the network cannot predict them at all.

Largest discrepancies (detected species):

| Species | Observed | Model | Δlog | Model spread (dex) |
|---|---|---|---|---|
| c-C9H8 | 9.04e-10 | 1.00e-30 | -20.96 | 3.22 |
| c-C9H7CN | 2.10e-11 | 1.00e-30 | -19.32 | 2.99 |
| CH3CHCH2 | 4.00e-09 | 5.23e-15 | -5.88 | 1.50 |
| CH3CHCHCN | 1.80e-11 | 6.40e-17 | -5.45 | 1.95 |
| C5H5CN | 1.00e-10 | 6.36e-15 | -4.20 | 2.16 |
| C5H6 | 1.20e-09 | 1.19e-13 | -4.00 | 1.65 |
| CH3COCH3 | 1.40e-11 | 1.97e-15 | -3.85 | 1.37 |
| C6H2 | 8.00e-12 | 3.97e-08 | +3.70 | 1.29 |
| C5H2 | 1.40e-12 | 3.69e-09 | +3.42 | 1.33 |
| 2-C10H7CN | 7.05e-11 | 4.48e-14 | -3.20 | 3.03 |
| 1-C10H7CN | 7.35e-11 | 5.83e-14 | -3.10 | 3.13 |
| HCOOCH3 | 1.10e-10 | 2.71e-13 | -2.61 | 1.48 |
| C3H+ | 2.40e-12 | 1.08e-14 | -2.35 | 0.71 |
| HCS+ | 1.00e-09 | 5.96e-12 | -2.23 | 0.71 |
| CH3OCH3 | 2.50e-10 | 1.89e-12 | -2.12 | 1.48 |

## 4. Decide

Targets: 8 detected species off by more than a factor of 10.  
- **Consistent within observational error:** 0
- **Loop 1, missing data** (gap explainable by current rate uncertainties): 6 — CH3CCH, C6H5CN, C6H5CCH, C5H5CN, 1-C10H7CN, 2-C10H7CN
- **Loop 2, missing structure** (gap too large for any plausible rate change): 2 — c-C9H8, c-C9H7CN

- Correlations below |rho| = 0.36 are treated as sampling noise (160 samples; family-wise 5% threshold over 9296 reactions). More samples lower this threshold.

### 4.1 Loop 1: ranked calculations (experiment cost ladder)

| # | Reaction | Type | Now (F, provenance) | Rung | Priority | Main targets (ρ) |
|---|---|---|---|---|---|---|
| 1 | `C+ + CH3 -> C2H+ + H2` (umist:2150) | IN | ×2, literature | 1 | 1.96 | C5H5CN (-0.39), 2-C10H7CN (-0.37) |
| 2 | `O -> #O` (ext:FR-O) | FR | ×1.5, literature [grain model] | 2 | 0.228 | C6H5CN (+0.43), 2-C10H7CN (+0.41) |

Suggested methods:

1. `C+ + CH3 -> C2H+ + H2` — rung 1: analytic / ML triage: Capture theory (Langevin / ADO / SACM with dipole from rate22_dipole.specs), then check product branching with DFT.
2. `O -> #O` — rung 2: DFT screening: Binding-energy distribution on amorphous water-ice clusters (qc.binding_energy, counterpoise-corrected).

### 4.2 Loop 2: structural questions

**c-C9H8** (Δlog -20.96; model spread 3.22 dex): c-C9H8 is underproduced by 10^21.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C9H9+ + e- -> c-C9H8 + H` (100%)
Main destruction now: `H3+ + c-C9H8 -> C9H9+ + H2` (42%); `H3O+ + c-C9H8 -> C9H9+ + H2O` (27%); `HCO+ + c-C9H8 -> C9H9+ + CO` (9%); `H+ + c-C9H8 -> C6H5+ + CH2CCH + H` (7%)

**c-C9H7CN** (Δlog -19.32; model spread 2.99 dex): c-C9H7CN is underproduced by 10^19.3; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `c-C9H7CNH+ + e- -> c-C9H7CN + H` (100%); `CN + c-C9H8 -> c-C9H7CN + H` (0%)
Main destruction now: `H3+ + c-C9H7CN -> c-C9H7CNH+ + H2` (47%); `H3O+ + c-C9H7CN -> c-C9H7CNH+ + H2O` (27%); `HCO+ + c-C9H7CN -> c-C9H7CNH+ + CO` (10%); `H+ + c-C9H7CN -> C6H5+ + CH2CCH + CN` (3%)

Upstream trace (main route, least-abundant precursor at each step): c-C9H7CN (1.0e-40) ← c-C9H8 (1.0e-40)

## 5. Next step (assisted autonomy)

Pick calculations from 4.1, run them, and record each result in the library (`chemspace record ...`). The next iteration uses them automatically. Loop 2 questions need a researcher until automated pathway search (network growth) is built.
