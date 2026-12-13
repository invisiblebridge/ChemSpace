# ChemSpace discovery loop — iteration 1

**Environment:** TMC-1 (RATE22 dark cloud): T = 10.0 K, n(H2) = 1.0e+04 cm⁻³, ζ = 1.30e-17 s⁻¹, A_V = 10.0 mag.  
**Network:** UMIST RATE22: 737 species, 8767 reactions (AD:142, CD:14, CE:663, CP:12, CR:428, DR:831, IN:3447, MN:1501, NN:1018, PH:509, RA:152, REA:30, RR:20)  
**Library records applied:** 0  
**Solver:** ok; max element drift 2.1e-14; model 10.9 s, sensitivity 112 s (160 samples).

## 1. Model (activate step)

584 of 8767 rate fits are used outside their validated temperature range at 10.0 K: NN 502, IN 36, RA 16, CD 13, DR 10, CE 6, AD 1.

## 2. Solver validation against the published RATE22 model

At 1.6e+05 yr, for 146 species: median |Δlog| = 0.18 dex; 74% within a factor of 2; 99% within a factor of 10.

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
| 1.6e+05 (RATE22 reference time) | 1.93 | 1.37 | 13 | 52 | 132 |
| 2.0e+05 (best fit) | 1.93 | 1.41 | 11 | 56 | 132 |

Published RATE22 values at 1.6e5 yr: D = 1.89, D_red = 1.41, N_R = 9, N = 55 of 134 (Millar et al. 2024, Table 8).

**Observed species absent from the network (2):** c-C5H, c-C3HCCH. These are Loop 2 problems at the species level: the network cannot predict them at all.

Largest discrepancies (detected species):

| Species | Observed | Model | Δlog | Model spread (dex) |
|---|---|---|---|---|
| CH3CHCH2 | 4.00e-09 | 7.42e-22 | -12.73 | 1.42 |
| CH3CHCHCN | 1.80e-11 | 7.04e-24 | -12.41 | 1.46 |
| C5H6 | 1.20e-09 | 8.60e-21 | -11.14 | 1.69 |
| C5H5CN | 1.00e-10 | 1.46e-20 | -9.83 | 1.20 |
| CH3OCH3 | 2.50e-10 | 1.10e-18 | -8.36 | 0.84 |
| CH3OH | 4.80e-09 | 2.37e-15 | -6.31 | 1.09 |
| HCOOCH3 | 1.10e-10 | 2.14e-16 | -5.71 | 1.32 |
| CH3COCH3 | 1.40e-11 | 1.72e-16 | -4.91 | 0.94 |
| H2CCCHC3N | 1.20e-11 | 8.04e-16 | -4.17 | 1.23 |
| CH3C4H | 1.30e-09 | 1.11e-13 | -4.07 | 1.06 |
| H2CCCHCCH | 1.20e-09 | 1.11e-13 | -4.03 | 1.03 |
| CH2CHCN | 6.50e-10 | 6.74e-14 | -3.98 | 1.13 |
| C5O | 1.50e-12 | 1.43e-08 | +3.98 | 0.64 |
| HCCCH2CN | 2.80e-10 | 3.25e-14 | -3.93 | 1.15 |
| CH3C6H | 7.00e-11 | 1.24e-14 | -3.75 | 1.04 |

## 4. Decide

Targets: 76 detected species off by more than a factor of 10.  
- **Consistent within observational error:** 0
- **Loop 1, missing data** (gap explainable by current rate uncertainties): 31 — OH, C2H, HNC, HCCN, HNCO, HCNO, CH2CHOH, HCS, HCS+, H2CS, C3N-, C4H2, C2H5CN, CH2CHCHO, C2S, HSCN, HNCS, C5H2, H2CCCS, HC5NH+, C6H4, HC5O, HC4S, H2CCCHC4H, C7N-, HC7N, HC7NH+, C6H5CCH, CH3C7N, C10H, HC9N
- **Loop 2, missing structure** (gap too large for any plausible rate change): 45 — NH3, HCN, HCO, CH3OH, H2S, CH2CCH, CH3CCH, CH2CN, HCCO, CH3CN, CH3CHCH2, CH3CHO, CH3OCH3, C2H5OH, NS, CH2CHCCH, HC3O, CH2CHCN, NCCNH+, HCCCHO, HC2S+, CH3COCH3, H2CCS, HCOOCH3, SO2, CH3C4H, H2CCCHCCH, HCCCH2CN, H2CCCHCN, C5H6, CH3CHCHCN, HCSCN, C5O, H2CCHC3N, HCCCHCHCN, C4S, CH3C6H, H2CCCHC3N, C5H5CCH, C5H4CCH2, C5H5CN, HC7O, C6H5CN, C10H-, HC11N

- Correlations below |rho| = 0.36 are treated as sampling noise (160 samples; family-wise 5% threshold over 8767 reactions). More samples lower this threshold.

### 4.1 Loop 1: ranked calculations (experiment cost ladder)

| # | Reaction | Type | Now (F, provenance) | Rung | Priority | Main targets (ρ) |
|---|---|---|---|---|---|---|
| 1 | `H3+ + C -> CH+ + H2` (#3447) | IN | ×2, literature | 1 | 0.958 | C2H5CN (+0.54), CH3OCH3 (+0.45), C5H5CN (+0.43) |
| 2 | `O + C2H -> CO + CH` (#7545) | NN | ×10, literature | 2 | 0.351 | C2H (-0.93), C6H5CCH (-0.72), CH2CHCCH (-0.50) |
| 3 | `O + C2S -> CO + CS` (#7548) | NN | ×10, calculated | 2 | 0.119 | C2S (-0.90) |
| 4 | `CH4 + C6H2+ -> CH3C6H2+ + H` (#2997) | IN | ×2, literature | 1 | 0.0731 | CH3C6H (+0.37) |
| 5 | `C + CH2CHCN -> CH2C3N + H` (#7932) | NN | ×10, estimated | 2 | 0.0228 | CH2CHCN (-0.60) |
| 6 | `CH + CH2CHCHCH2 -> C5H6 + H` (#7960) | NN | ×10, literature | 2 | 0.0211 | C5H6 (+0.39) |
| 7 | `H2 + C -> CH2` (#8631) | RA | ×2, literature | 3 | 0.0162 | SO2 (+0.56), NH3 (+0.56), HCNO (+0.53) |
| 8 | `N + HC4S -> HCN + C3S` (#8042) | NN | ×2, estimated | 2 | 0.0159 | HC4S (-0.48) |
| 9 | `O + HCS -> HS + CO` (#7609) | NN | ×10, calculated | 2 | 0.0116 | HCS (-0.46) |
| 10 | `OH + C2H -> HCCO + H` (#8014) | NN | ×10, estimated | 2 | 0.0102 | HCCO (+0.43) |
| 11 | `S + CH2CCH -> H2CCCS + H` (#7912) | NN | ×2, calculated | 2 | 0.00921 | H2CCCS (+0.36) |
| 12 | `CH2 + S -> HCS + H` (#7203) | NN | ×2, calculated | 2 | 0.0076 | HCS (+0.37) |
| 13 | `S + C2H3 -> H2CCS + H` (#7906) | NN | ×2, calculated | 2 | 0.00661 | H2CCS (+0.51) |
| 14 | `H2CO + C2H3 -> CH2CHCHO + H` (#8038) | NN | ×10, calculated ⚠ extrapolated | 3 | 0.006 | CH2CHCHO (+0.63) |
| 15 | `H2 + CRP -> H2+ + e-` (#827) | CP | ×2, literature | 4 | 0.00545 | HCN (-0.67), C5H2 (+0.65), CH3CCH (+0.64) |

Suggested methods:

1. `H3+ + C -> CH+ + H2` — rung 1: analytic / ML triage: Capture theory (Langevin / ADO / SACM with dipole from rate22_dipole.specs), then check product branching with DFT.
2. `O + C2H -> CO + CH` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.
3. `O + C2S -> CO + CS` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.
4. `CH4 + C6H2+ -> CH3C6H2+ + H` — rung 1: analytic / ML triage: Capture theory (Langevin / ADO / SACM with dipole from rate22_dipole.specs), then check product branching with DFT.
5. `C + CH2CHCN -> CH2C3N + H` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.
6. `CH + CH2CHCHCH2 -> C5H6 + H` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.
7. `H2 + C -> CH2` — rung 3: high-level theory: Statistical (RRKM / phase-space) radiative association or associative detachment rate on a CCSD(T)-F12 surface.
8. `N + HC4S -> HCN + C3S` — rung 2: DFT screening: DFT + CCSD(T) single points to test for a (submerged) barrier; capture-theory rate if barrierless.

### 4.2 Loop 2: structural questions

**NH3** (Δlog -2.84; model spread 0.67 dex): NH3 is underproduced by 10^2.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `NH4+ + e- -> NH3 + H` (100%); `NH4+ + C3S -> HC3S+ + NH3` (0%); `C4- + NH4+ -> C4 + NH3 + H` (0%); `C5- + NH4+ -> C5 + NH3 + H` (0%)
Main destruction now: `C + NH3 -> H2NC + H` (49%); `C + NH3 -> H2CN + H` (49%); `NH3 + H3O+ -> NH4+ + H2O` (0%); `NH3 + S+ -> S + NH3+` (0%)

**HCN** (Δlog +1.81; model spread 0.63 dex): HCN is overproduced by 10^1.8; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `HCNH+ + e- -> HCN + H` (55%); `N + HCO -> HCN + O` (23%); `N + CH2 -> HCN + H` (15%); `H2O + CNC+ -> HCO+ + HCN` (2%)
Main destruction now: `H3O+ + HCN -> HCNH+ + H2O` (44%); `HCN + HCO+ -> HCNH+ + CO` (27%); `H3+ + HCN -> HCNH+ + H2` (12%); `C+ + HCN -> CNC+ + H` (8%)

**HCO** (Δlog +1.26; model spread 0.38 dex): HCO is overproduced by 10^1.3; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `CH2 + O -> HCO + H` (96%); `H2COH+ + e- -> HCO + H + H` (1%); `H2CO+ + e- -> HCO + H` (0%); `O + HCCS -> HCO + CS` (0%)
Main destruction now: `H + HCO -> CO + H2` (21%); `O + HCO -> CO2 + H` (19%); `O + HCO -> CO + OH` (19%); `N + HCO -> HCN + O` (18%)

**CH3OH** (Δlog -6.31; model spread 1.09 dex): CH3OH is underproduced by 10^6.3; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH3OH2+ + e- -> CH3OH + H` (74%); `H3+ + CH3CHO -> CH3+ + CH3OH` (26%); `H2COOCH3+ + e- -> CH3OH + HCO` (0%); `CH3OH2+ + HCOOH -> HCOOH2+ + CH3OH` (0%)
Main destruction now: `C + CH3OH -> CH3 + HCO` (99%); `H3O+ + CH3OH -> CH3OH2+ + H2O` (0%); `HCO+ + CH3OH -> CH3OH2+ + CO` (0%); `H3+ + CH3OH -> CH3+ + H2O + H2` (0%)

**H2S** (Δlog -2.62; model spread 0.66 dex): H2S is underproduced by 10^2.6; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `H3S+ + e- -> H2S + H` (57%); `S + H2S+ -> H2S + S+` (21%); `HCN + H3S+ -> H2S + HCNH+` (11%); `HNC + H3S+ -> H2S + HCNH+` (9%)
Main destruction now: `C + H2S -> HCS + H` (99%); `H3O+ + H2S -> H3S+ + H2O` (0%); `HCO+ + H2S -> H3S+ + CO` (0%); `S+ + H2S -> S2+ + H2` (0%)

**CH2CCH** (Δlog -2.58; model spread 0.57 dex): CH2CCH is underproduced by 10^2.6; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C + C2H4 -> CH2CCH + H` (99%); `C2 + CH4 -> CH2CCH + H` (1%); `C3H5+ + e- -> CH2CCH + H2` (0%); `C4- + H2CCCH+ -> C4 + CH2CCH` (0%)
Main destruction now: `O + CH2CCH -> HCCCHO + H` (65%); `N + CH2CCH -> HC3N + H2` (15%); `C + CH2CCH -> C4H2 + H` (10%); `H + CH2CCH -> CH3CCH` (4%)

**CH3CCH** (Δlog -3.67; model spread 0.91 dex): CH3CCH is underproduced by 10^3.7; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `H + CH2CCH -> CH3CCH` (97%); `C3H5+ + e- -> CH3CCH + H` (3%); `C + C2H5 -> CH3CCH + H` (0%); `CH + C2H4 -> CH3CCH + H` (0%)
Main destruction now: `C + CH3CCH -> C4H3 + H` (85%); `C + CH3CCH -> C4H2 + H2` (15%); `H3O+ + CH3CCH -> C3H5+ + H2O` (0%); `HCO+ + CH3CCH -> C3H5+ + CO` (0%)

**CH2CN** (Δlog -3.37; model spread 0.59 dex): CH2CN is underproduced by 10^3.4; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `N + C2H3 -> CH2CN + H` (93%); `C2H5CNH+ + e- -> CH3 + CH2CN + H` (5%); `CO + CH3CN+ -> CH2CN + HCO+` (2%); `CH3CN+ + e- -> CH2CN + H` (0%)
Main destruction now: `O + CH2CN -> HCOCN + H` (79%); `C + CH2CN -> HC3N + H` (12%); `N + CH2CN -> H2CN + CN` (8%); `S + CH2CN -> HCSCN + H` (1%)

**HCCO** (Δlog -2.84; model spread 1.04 dex): HCCO is underproduced by 10^2.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `OH + C2H -> HCCO + H` (79%); `H2CCO+ + e- -> HCCO + H` (13%); `C2H + O2 -> HCCO + O` (8%)
Main destruction now: `O + HCCO -> CO + CO + H` (66%); `H + HCCO -> CH2 + CO` (34%); `H3O+ + HCCO -> H2CCO+ + H2O` (0%); `HCO+ + HCCO -> H2CCO+ + CO` (0%)

**CH3CN** (Δlog +1.89; model spread 0.80 dex): CH3CN is overproduced by 10^1.9; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `CH3CNH+ + e- -> CH3CN + H` (100%); `CH3 + CN- -> CH3CN + e-` (0%); `CH3 + CN -> CH3CN` (0%)
Main destruction now: `H3O+ + CH3CN -> CH3CNH+ + H2O` (35%); `HCO+ + CH3CN -> CH3CNH+ + CO` (23%); `H3+ + CH3CN -> CH3CNH+ + H2` (10%); `C+ + CH3CN -> C2H3+ + CN` (9%)

**CH3CHCH2** (Δlog -12.73; model spread 1.42 dex): CH3CHCH2 is underproduced by 10^12.7; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH2CHCHCH2 + CRPHOT -> CH3CHCH2 + C` (88%); `CH + CH3CH3 -> CH3CHCH2 + H` (10%); `C3H7+ + e- -> CH3CHCH2 + H` (1%); `CH2CHCHCH2 + PHOTON -> CH3CHCH2 + C` (0%)
Main destruction now: `C + CH3CHCH2 -> C4H3 + H + H2` (100%); `H3O+ + CH3CHCH2 -> C3H7+ + H2O` (0%); `CN + CH3CHCH2 -> CH2CHCN + CH3` (0%); `CH + CH3CHCH2 -> CH2CHCHCH2 + H` (0%)

**CH3CHO** (Δlog -2.16; model spread 0.85 dex): CH3CHO is underproduced by 10^2.2; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `O + C2H5 -> CH3CHO + H` (43%); `CH3CHOH+ + e- -> CH3CHO + H` (38%); `CH2CHOH2+ + e- -> CH3CHO + H` (20%); `C2H5OH+ + e- -> CH3CHO + H2` (0%)
Main destruction now: `H3O+ + CH3CHO -> CH3CHOH+ + H2O` (39%); `HCO+ + CH3CHO -> CH3CHOH+ + CO` (28%); `CN + CH3CHO -> CH3 + HCOCN` (4%); `C+ + CH3CHO -> CH3CHO+ + C` (4%)

**CH3OCH3** (Δlog -8.36; model spread 0.84 dex): CH3OCH3 is underproduced by 10^8.4; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH3 + CH3O -> CH3OCH3` (84%); `CH3OCH4+ + e- -> CH3OCH3 + H` (16%)
Main destruction now: `H3O+ + CH3OCH3 -> CH3OCH4+ + H2O` (48%); `HCO+ + CH3OCH3 -> CH3OCH4+ + CO` (28%); `C+ + CH3OCH3 -> CH3OCH3+ + C` (8%); `H3+ + CH3OCH3 -> H2COH+ + CH4 + H2` (4%)

**C2H5OH** (Δlog -3.43; model spread 0.98 dex): C2H5OH is underproduced by 10^3.4; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C2H5OH2+ + e- -> C2H5OH + H` (100%); `H3+ + CH3COCH3 -> CH3+ + C2H5OH` (0%); `NH3 + C2H5OH2+ -> NH4+ + C2H5OH` (0%)
Main destruction now: `H3O+ + C2H5OH -> C2H5OH2+ + H2O` (47%); `HCO+ + C2H5OH -> C2H5OH2+ + CO` (28%); `C+ + C2H5OH -> C2H5OH+ + C` (6%); `C+ + C2H5OH -> H2COH+ + C2H3` (6%)

**NS** (Δlog -1.39; model spread 0.45 dex): NS is underproduced by 10^1.4; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `O + NCS -> CO + NS` (58%); `N + HS -> NS + H` (38%); `NH + S -> NS + H` (3%); `HNS+ + e- -> NS + H` (0%)
Main destruction now: `O + NS -> S + NO` (46%); `N + NS -> S + N2` (30%); `C + NS -> S + CN` (19%); `O + NS -> SO + N` (5%)

**CH2CHCCH** (Δlog -3.13; model spread 0.96 dex): CH2CHCCH is underproduced by 10^3.1; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C2H + C2H4 -> CH2CHCCH + H` (68%); `CH + CH3CCH -> CH2CHCCH + H` (24%); `CH2CHCCH2+ + e- -> CH2CHCCH + H` (9%); `C2 + CH3CH3 -> CH2CHCCH + H + H` (0%)
Main destruction now: `HCO+ + CH2CHCCH -> CH2CHCCH2+ + CO` (25%); `CN + CH2CHCCH -> HCCCHCHCN + H` (22%); `CN + CH2CHCCH -> H2CCHC3N + H` (22%); `C+ + CH2CHCCH -> C3H3+ + C2H` (7%)

**HC3O** (Δlog +1.69; model spread 0.60 dex): HC3O is overproduced by 10^1.7; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `O + C3H- -> HC3O + e-` (74%); `H2C3OH+ + e- -> HC3O + H + H` (26%)
Main destruction now: `H3O+ + HC3O -> HC3OH+ + H2O` (41%); `HCO+ + HC3O -> HC3OH+ + CO` (26%); `H3+ + HC3O -> HC3OH+ + H2` (12%); `H+ + HC3O -> HC3O+ + H` (6%)

**CH2CHCN** (Δlog -3.98; model spread 1.13 dex): CH2CHCN is underproduced by 10^4.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH2CHCNH+ + e- -> CH2CHCN + H` (82%); `CN + C2H4 -> CH2CHCN + H` (16%); `CH3 + HCCN -> CH2CHCN + H` (2%); `NH3 + CH2CHCNH+ -> NH4+ + CH2CHCN` (0%)
Main destruction now: `C + CH2CHCN -> CH2C3N + H` (96%); `HCO+ + CH2CHCN -> CH2CHCNH+ + CO` (1%); `HCNH+ + CH2CHCN -> CH2CHCNH+ + HCN` (1%); `HCNH+ + CH2CHCN -> CH2CHCNH+ + HNC` (1%)

**NCCNH+** (Δlog -2.33; model spread 0.85 dex): NCCNH+ is underproduced by 10^2.3; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `HCO+ + NCCN -> NCCNH+ + CO` (72%); `H3+ + NCCN -> NCCNH+ + H2` (27%); `N2H+ + NCCN -> NCCNH+ + N2` (1%); `C2H3+ + NCCN -> NCCNH+ + C2H2` (0%)
Main destruction now: `NCCNH+ + e- -> NCCN + H` (44%); `NCCNH+ + e- -> HNC + CN` (44%); `H2O + NCCNH+ -> H3O+ + NCCN` (7%); `HCN + NCCNH+ -> HCNH+ + NCCN` (6%)

**HCCCHO** (Δlog +1.85; model spread 0.63 dex): HCCCHO is overproduced by 10^1.8; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `O + CH2CCH -> HCCCHO + H` (55%); `HCCCHOH+ + e- -> HCCCHO + H` (45%); `C2H + H2CO -> HCCCHO + H` (0%); `C6H- + HCCCHOH+ -> HCCCHO + C6H + H` (0%)
Main destruction now: `H3O+ + HCCCHO -> HCCCHOH+ + H2O` (43%); `HCO+ + HCCCHO -> HCCCHOH+ + CO` (28%); `H3+ + HCCCHO -> HCCCHOH+ + H2` (12%); `C+ + HCCCHO -> HCO+ + C3H` (11%)

**HC2S+** (Δlog -2.05; model spread 0.56 dex): HC2S+ is underproduced by 10^2.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C2H3+ + S -> HC2S+ + H2` (72%); `H2 + C2S+ -> HC2S+ + H` (18%); `C2H2 + S+ -> HC2S+ + H` (6%); `C2H2+ + S -> HC2S+ + H` (3%)
Main destruction now: `C + HC2S+ -> C3S+ + H` (55%); `HC2S+ + e- -> C2S + H` (22%); `HC2S+ + e- -> CS + CH` (22%); `HC2S+ + C3S -> HC3S+ + C2S` (0%)

**CH3COCH3** (Δlog -4.91; model spread 0.94 dex): CH3COCH3 is underproduced by 10^4.9; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH3COCH4+ + e- -> CH3COCH3 + H` (100%)
Main destruction now: `H3O+ + CH3COCH3 -> CH3COCH4+ + H2O` (42%); `HCO+ + CH3COCH3 -> CH3COCH4+ + CO` (22%); `C+ + CH3COCH3 -> CH3COCH3+ + C` (10%); `C+ + CH3COCH3 -> CH3CO+ + C2H3` (10%)

**H2CCS** (Δlog -3.70; model spread 0.72 dex): H2CCS is underproduced by 10^3.7; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `S + C2H3 -> H2CCS + H` (100%); `H3C2S+ + e- -> H2CCS + H` (0%); `C6H- + H3C2S+ -> H2CCS + C6H + H` (0%); `C4H- + H3C2S+ -> H2CCS + C4H + H` (0%)
Main destruction now: `C + H2CCS -> HC3S + H` (33%); `C + H2CCS -> CS + C2H2` (33%); `C + H2CCS -> C3S + H2` (33%); `H3O+ + H2CCS -> H3C2S+ + H2O` (0%)

**HCOOCH3** (Δlog -5.71; model spread 1.32 dex): HCOOCH3 is underproduced by 10^5.7; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `H2COOCH3+ + e- -> HCOOCH3 + H` (100%); `O + CH3OCH2 -> HCOOCH3 + H` (0%)
Main destruction now: `H3O+ + HCOOCH3 -> H2COOCH3+ + H2O` (46%); `HCO+ + HCOOCH3 -> H2COOCH3+ + CO` (33%); `C+ + HCOOCH3 -> HCOOCH3+ + C` (7%); `H3+ + HCOOCH3 -> CH3OH2+ + CO + H2` (7%)

**SO2** (Δlog -2.84; model spread 1.32 dex): SO2 is underproduced by 10^2.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `O + SO -> SO2` (93%); `OH + SO -> SO2 + H` (7%); `HOSO+ + e- -> SO2 + H` (0%); `H2O + HOSO+ -> SO2 + H3O+` (0%)
Main destruction now: `C + SO2 -> CO + SO` (100%); `C+ + SO2 -> SO+ + CO` (0%); `H+ + SO2 -> SO2+ + H` (0%); `H3+ + SO2 -> HOSO+ + H2` (0%)

**CH3C4H** (Δlog -4.07; model spread 1.06 dex): CH3C4H is underproduced by 10^4.1; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C5H5+ + e- -> CH3C4H + H` (100%); `C2H + CH3CCH -> CH3C4H + H` (0%); `C2H + CH2CCH2 -> CH3C4H + H` (0%); `C5H4CCH2 + CRPHOT -> CH3C4H + C2H2` (0%)
Main destruction now: `C + CH3C4H -> C6H2 + H2` (100%); `HCO+ + CH3C4H -> C5H5+ + CO` (0%); `H3+ + CH3C4H -> C5H5+ + H2` (0%); `C+ + CH3C4H -> C5H3+ + CH` (0%)

**H2CCCHCCH** (Δlog -4.03; model spread 1.03 dex): H2CCCHCCH is underproduced by 10^4.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C5H5+ + e- -> H2CCCHCCH + H` (100%); `C2H + CH2CCH2 -> H2CCCHCCH + H` (0%); `C2H + CH3CCH -> H2CCCHCCH + H` (0%); `C2 + CH3CHCH2 -> H2CCCHCCH + H + H` (0%)
Main destruction now: `C + H2CCCHCCH -> C6H2 + H2` (100%); `HCO+ + H2CCCHCCH -> C5H5+ + CO` (0%); `C+ + H2CCCHCCH -> C6H3+ + H` (0%); `H2CCCHCCH + CRPHOT -> H2CCC + C2H2` (0%)

**HCCCH2CN** (Δlog -3.93; model spread 1.15 dex): HCCCH2CN is underproduced by 10^3.9; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + CH2CCH2 -> HCCCH2CN + H` (51%); `HCCCH2CNH+ + H2O -> HCCCH2CN + H3O+` (27%); `HCCCH2CNH+ + e- -> HCCCH2CN + H` (22%); `HCCCH2CNH+ + NH3 -> HCCCH2CN + NH4+` (0%)
Main destruction now: `HCO+ + HCCCH2CN -> HCCCH2CNH+ + CO` (48%); `H3+ + HCCCH2CN -> HCCCH2CNH+ + H2` (22%); `C+ + HCCCH2CN -> C3H+ + CH2CN` (20%); `He+ + HCCCH2CN -> C2H+ + CH2CN + He` (3%)

**H2CCCHCN** (Δlog -2.85; model spread 1.10 dex): H2CCCHCN is underproduced by 10^2.9; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + CH2CCH2 -> H2CCCHCN + H` (34%); `H2CCCHCNH+ + H2O -> H2CCCHCN + H3O+` (28%); `H2CCCHCNH+ + e- -> H2CCCHCN + H` (23%); `CN + CH3CCH -> H2CCCHCN + H` (15%)
Main destruction now: `HCO+ + H2CCCHCN -> H2CCCHCNH+ + CO` (49%); `H3+ + H2CCCHCN -> H2CCCHCNH+ + H2` (22%); `C+ + H2CCCHCN -> C3H3+ + C2N` (20%); `He+ + H2CCCHCN -> C2H+ + CH2CN + He` (3%)

**C5H6** (Δlog -11.14; model spread 1.69 dex): C5H6 is underproduced by 10^11.1; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH + CH2CHCHCH2 -> C5H6 + H` (59%); `C5H7+ + e- -> C5H6 + H` (41%)
Main destruction now: `C + C5H6 -> C6H5 + H` (100%); `CN + C5H6 -> C5H5CN + H` (0%); `H3O+ + C5H6 -> C5H7+ + H2O` (0%); `HCO+ + C5H6 -> C5H7+ + CO` (0%)

**CH3CHCHCN** (Δlog -12.41; model spread 1.46 dex): CH3CHCHCN is underproduced by 10^12.4; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + CH3CHCH2 -> CH3CHCHCN + H` (68%); `CH3CHCHCNH+ + e- -> CH3CHCHCN + H` (32%); `C6H- + CH3CHCHCN+ -> CH3CHCHCN + C6H` (0%); `C4H- + CH3CHCHCN+ -> CH3CHCHCN + C4H` (0%)
Main destruction now: `H3O+ + CH3CHCHCN -> CH3CHCHCNH+ + H2O` (33%); `C+ + CH3CHCHCN -> CH3CHCHCN+ + C` (28%); `HCO+ + CH3CHCHCN -> CH3CHCHCNH+ + CO` (21%); `H3+ + CH3CHCHCN -> CH3CHCHCNH+ + H2` (10%)

**HCSCN** (Δlog -1.84; model spread 0.62 dex): HCSCN is underproduced by 10^1.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `S + CH2CN -> HCSCN + H` (51%); `CN + H2CS -> HCSCN + H` (49%); `C6H- + HCSCNH+ -> HCSCN + C6H + H` (0%); `C4H- + HCSCNH+ -> HCSCN + C4H + H` (0%)
Main destruction now: `H3O+ + HCSCN -> HCSCNH+ + H2O` (43%); `HCO+ + HCSCN -> HCSCNH+ + CO` (28%); `H3+ + HCSCN -> HCSCNH+ + H2` (13%); `C+ + HCSCN -> HCS+ + C2N` (11%)

**C5O** (Δlog +3.98; model spread 0.64 dex): C5O is overproduced by 10^4.0; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `HC5O+ + e- -> C5O + H` (43%); `O + C5- -> C5O + e-` (41%); `HC5OH+ + e- -> C5O + H + H` (14%); `He+ + C6O -> C+ + C5O + He` (1%)
Main destruction now: `H3O+ + C5O -> HC5O+ + H2O` (41%); `HCO+ + C5O -> HC5O+ + CO` (26%); `H3+ + C5O -> HC5O+ + H2` (12%); `H+ + C5O -> C5O+ + H` (6%)

**H2CCHC3N** (Δlog -3.13; model spread 1.09 dex): H2CCHC3N is underproduced by 10^3.1; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + CH2CHCCH -> H2CCHC3N + H` (59%); `H2CCHC3NH+ + e- -> H2CCHC3N + H` (40%); `C2H + CH2CHCN -> H2CCHC3N + H` (1%)
Main destruction now: `H3O+ + H2CCHC3N -> H2CCHC3NH+ + H2O` (41%); `HCO+ + H2CCHC3N -> H2CCHC3NH+ + CO` (26%); `H3+ + H2CCHC3N -> H2CCHC3NH+ + H2` (12%); `C+ + H2CCHC3N -> C3H3+ + C3N` (11%)

**HCCCHCHCN** (Δlog -3.07; model spread 1.02 dex): HCCCHCHCN is underproduced by 10^3.1; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + CH2CHCCH -> HCCCHCHCN + H` (41%); `HCCCHCHCNH+ + e- -> HCCCHCHCN + H` (40%); `C3N + C2H4 -> HCCCHCHCN + H` (19%)
Main destruction now: `H3O+ + HCCCHCHCN -> HCCCHCHCNH+ + H2O` (41%); `HCO+ + HCCCHCHCN -> HCCCHCHCNH+ + CO` (26%); `H3+ + HCCCHCHCN -> HCCCHCHCNH+ + H2` (12%); `H+ + HCCCHCHCN -> HCCCHCHCN+ + H` (6%)

**C4S** (Δlog +2.60; model spread 0.60 dex): C4S is overproduced by 10^2.6; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `S + C4H -> C4S + H` (58%); `HC4S+ + e- -> C4S + H` (37%); `C + HC3S -> C4S + H` (5%); `C + H2CCCS -> C4S + H2` (1%)
Main destruction now: `H3O+ + C4S -> HC4S+ + H2O` (45%); `HCO+ + C4S -> HC4S+ + CO` (24%); `H3+ + C4S -> HC4S+ + H2` (11%); `C+ + C4S -> C5+ + S` (10%)

**CH3C6H** (Δlog -3.75; model spread 1.04 dex): CH3C6H is underproduced by 10^3.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CH3C6H2+ + e- -> CH3C6H + H` (100%); `CH3CCH + C4H -> CH3C6H + H` (0%); `CH2CCH2 + C4H -> CH3C6H + H` (0%); `CH3CHCH2 + C4H -> CH3C6H + H2 + H` (0%)
Main destruction now: `C + CH3C6H -> C8H2 + H2` (100%); `HCO+ + CH3C6H -> CH3C6H2+ + CO` (0%); `H3+ + CH3C6H -> CH3C6H2+ + H2` (0%); `C+ + CH3C6H -> C8H2+ + H2` (0%)

**H2CCCHC3N** (Δlog -4.17; model spread 1.23 dex): H2CCCHC3N is underproduced by 10^4.2; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C3N + CH3CCH -> H2CCCHC3N + H` (54%); `H2CCCHC3NH+ + e- -> H2CCCHC3N + H` (34%); `CN + H2CCCHCCH -> H2CCCHC3N + H` (9%); `C3N + CH2CCH2 -> H2CCCHC3N + H` (3%)
Main destruction now: `HCO+ + H2CCCHC3N -> H2CCCHC3NH+ + CO` (43%); `H3+ + H2CCCHC3N -> H2CCCHC3NH+ + H2` (20%); `H+ + H2CCCHC3N -> H2CCCHC3N+ + H` (10%); `C+ + H2CCCHC3N -> C4H3+ + C3N` (9%)

**C5H5CCH** (Δlog -3.72; model spread 1.24 dex): C5H5CCH is underproduced by 10^3.7; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C5H5CCH2+ + e- -> C5H5CCH + H` (91%); `C5H4CCH3+ + e- -> C5H5CCH + H` (8%); `CH3 + C6H4 -> C5H5CCH + H` (0%); `C3H + CH2CHCHCH2 -> C5H5CCH + H` (0%)
Main destruction now: `H3O+ + C5H5CCH -> C5H5CCH2+ + H2O` (51%); `HCO+ + C5H5CCH -> C5H5CCH2+ + CO` (32%); `H3+ + C5H5CCH -> C5H5CCH2+ + H2` (15%); `C5H5CCH + CRPHOT -> C5H5 + C2H` (2%)

**C5H4CCH2** (Δlog -3.36; model spread 1.40 dex): C5H4CCH2 is underproduced by 10^3.4; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C5H5CCH2+ + e- -> C5H4CCH2 + H` (92%); `C5H4CCH3+ + e- -> C5H4CCH2 + H` (8%); `CH3 + C6H4 -> C5H4CCH2 + H` (0%); `C2H + C5H6 -> C5H4CCH2 + H` (0%)
Main destruction now: `H3O+ + C5H4CCH2 -> C5H4CCH3+ + H2O` (45%); `HCO+ + C5H4CCH2 -> C5H4CCH3+ + CO` (34%); `C5H4CCH2 + CRPHOT -> CH3C4H + C2H2` (7%); `C5H4CCH2 + CRPHOT -> C5H5 + C2H` (7%)

**C5H5CN** (Δlog -9.83; model spread 1.20 dex): C5H5CN is underproduced by 10^9.8; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C2N + CH2CHCHCH2 -> C5H5CN + H` (53%); `C5H5CNH+ + e- -> C5H5CN + H` (45%); `CN + C5H6 -> C5H5CN + H` (2%)
Main destruction now: `H3O+ + C5H5CN -> C5H5CNH+ + H2O` (45%); `HCO+ + C5H5CN -> C5H5CNH+ + CO` (28%); `H3+ + C5H5CN -> C5H5CNH+ + H2` (13%); `H+ + C5H5CN -> C5H5+ + HCN` (7%)

**HC7O** (Δlog +1.69; model spread 0.65 dex): HC7O is overproduced by 10^1.7; rate uncertainties cannot explain it. Search for missing destruction channels, wrong product branching, or grain-surface depletion not in a gas-phase model.

Main production now: `HC7OH+ + e- -> HC7O + H` (68%); `O + C7H- -> HC7O + e-` (32%); `H2C7OH+ + e- -> HC7O + H + H` (0%)
Main destruction now: `H3O+ + HC7O -> HC7OH+ + H2O` (40%); `HCO+ + HC7O -> HC7OH+ + CO` (25%); `H3+ + HC7O -> HC7OH+ + H2` (12%); `H+ + HC7O -> HC7O+ + H` (6%)

**C6H5CN** (Δlog -2.50; model spread 1.09 dex): C6H5CN is underproduced by 10^2.5; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `CN + C6H6 -> C6H5CN + H` (59%); `C6H5CNH+ + e- -> C6H5CN + H` (41%)
Main destruction now: `H3O+ + C6H5CN -> C6H5CNH+ + H2O` (40%); `HCO+ + C6H5CN -> C6H5CNH+ + CO` (25%); `H3+ + C6H5CN -> C6H5CNH+ + H2` (12%); `C+ + C6H5CN -> C6H5+ + C2N` (11%)

**C10H-** (Δlog -3.03; model spread 0.92 dex): C10H- is underproduced by 10^3.0; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `C10H + e- -> C10H-` (70%); `H + C10- -> C10H-` (21%); `O + C11H- -> CO + C10H-` (9%)
Main destruction now: `O + C10H- -> CO + C9H-` (41%); `H + C10H- -> C10H2 + e-` (30%); `C + C10H- -> C11H + e-` (13%); `C + C10H- -> C5H- + C6` (13%)

**HC11N** (Δlog -2.56; model spread 0.95 dex): HC11N is underproduced by 10^2.6; rate uncertainties cannot explain it. Search for missing formation pathways or precursors (including grain-surface formation, which a gas-phase network lacks), or reconsider the physical conditions.

Main production now: `H + C11N- -> HC11N + e-` (50%); `HC11NH+ + e- -> HC11N + H` (21%); `H2C11NH+ + e- -> HC11N + H2` (20%); `C2H + HC9N -> HC11N + H` (4%)
Main destruction now: `HCO+ + HC11N -> HC11NH+ + CO` (67%); `H3+ + HC11N -> HC11NH+ + H2` (18%); `H+ + HC11N -> HC11N+ + H` (9%); `He+ + HC11N -> C10H+ + CN + He` (6%)

## 5. Next step (assisted autonomy)

Pick calculations from 4.1, run them, and record each result in the library (`chemspace record ...`). The next iteration uses them automatically. Loop 2 questions need a researcher until automated pathway search (network growth) is built.
