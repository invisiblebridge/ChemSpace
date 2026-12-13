# Aromatic ladder in TMC-1: findings from loop iterations 1–2

*Engine v0.1, gas-phase RATE22 + extensions, TMC-1 conditions (10 K, n(H₂) = 10⁴ cm⁻³), compared at the best-fit time of 2×10⁵ yr. Iteration reports: `iteration_001/report.md` (aromatics extension) and `iteration_002/report.md` (+ 2026 benzene routes).*

## 1. Where the model stands

| Species | Observed | Iteration 1 | Iteration 2 | Loop verdict |
|---|---|---|---|---|
| Propyne CH₃CCH | 1.2×10⁻⁸ | 2.6×10⁻¹² | 2.6×10⁻¹² | Loop 2 (structure) |
| Benzonitrile C₆H₅CN | 1.7×10⁻¹⁰ | 5.1×10⁻¹³ | 5.5×10⁻¹³ | Loop 2 in iteration 2 (was Loop 1) |
| Phenylacetylene C₆H₅CCH | 2.5×10⁻¹⁰ | 5.6×10⁻¹³ | 5.7×10⁻¹³ | Loop 1 / 2 |
| 1-Cyanonaphthalene | 7.4×10⁻¹¹ | 1.7×10⁻¹⁹ | 1.8×10⁻¹⁹ | Loop 2 |
| 2-Cyanonaphthalene | 7.1×10⁻¹¹ | 7.2×10⁻²⁰ | 7.7×10⁻²⁰ | Loop 2 |
| C₅H₅CN | 1.0×10⁻¹⁰ | 1.5×10⁻²⁰ | 1.6×10⁻²⁰ | Loop 2 |
| Indene, cyanoindene | 9.0×10⁻¹⁰, 2.1×10⁻¹¹ | not formed | not formed | Loop 2: no source |

Adding the 2026 measured l-C₃H₃⁺ + C₃H₄ → C₆H₅⁺ rates (iteration 2) changes benzonitrile by less than 10%.

## 2. Counterfactual experiments: what limits benzonitrile?

Each run holds one species at its observed abundance from t = 0 (`--clamp`). These are diagnostic experiments, not predictions.

| Scenario | C₆H₅CN | C₆H₅CCH | 1-CNN | 2-CNN |
|---|---|---|---|---|
| Iteration 2 network, free | ×310 low | ×440 low | ×10⁸·⁶ low | ×10⁹·⁰ low |
| Iteration 1 network, propyne clamped (control) | **×5.5 low** | **×4.4 low** | ×10³·⁴ low | ×10³·⁶ low |
| Iteration 2 network, propyne clamped | **×6.5 low** | **×5.9 low** | ×10³·⁴ low | ×10³·⁶ low |
| + slow phenylium hypothesis, propyne clamped | ×20 low | ×18 low | ×10³·⁸ low | ×10⁴·¹ low |
| + slow phenylium hypothesis, free | ×1100 low | ×1600 low | ×10⁹·² low | ×10⁹·⁵ low |
| Iteration 2, propyne **and** vinylacetylene clamped | ×6.5 low | — | ×10³·³ low | ×10³·⁵ low |

**Conclusions:**

1. **Propyne supply is the main bottleneck for single-ring aromatics in this network.** With propyne at its observed level, benzonitrile and phenylacetylene come within a factor of ~6 of observations (from ×300–450). The route C₃H₃⁺ + C₃H₄ → C₆H₅⁺ → C₆H₇⁺ → C₆H₆ → (+CN) C₆H₅CN then works.
2. **The new measured C₃H₃⁺ + C₃H₄ rate is not what was missing.** The control run with the older KIDA estimate gives the same result. The measurement (2.0×10⁻⁹) confirms the route at roughly the estimated speed (3.7×10⁻⁹ at 10 K) and slightly lowers the yield.
3. **Propyne in the model** is made almost only by H + CH₂CCH → CH₃CCH (radiative association, 97%) and destroyed almost only by atomic C. Its observed abundance (1.2×10⁻⁸) is 4,600× higher. Grain-surface formation, which this gas-phase model lacks, is the obvious structural candidate. The H + CH₂CCH radiative-association rate is the top calculation the loop proposes for it.
4. **The slow-phenylium hypothesis matters but is not decisive.** Kocheril et al.'s upper limit for C₆H₅⁺ + H₂ costs a further factor of ~3 in benzonitrile. If propyne is fixed, the two hypotheses for the phenylium rate (×6 vs ×20 low) become distinguishable, but not before.
5. **Two-ring species need new chemistry, not more feedstock.** With propyne fixed, the cyanonaphthalenes stay ~10³·⁵ low. Vinylacetylene is also observed (1.2×10⁻⁹, Cernicharo et al. 2021) and underpredicted ×1300. But holding it at its observed level as well barely helps (10³·⁴ → 10³·³). So the gap is not backbone supply: the naphthalene growth chemistry (phenyl + vinylacetylene alone) is insufficient by ~10³. That is a genuine Loop 2 result: a missing or much faster ring-growth route is needed. Carbon-atom addition (Loison & Jacovella 2026) is the leading published candidate.
6. **Indene has no formation route** in the sourced network. Its only barrierless literature source, CH + styrene, requires styrene, which is absent. Recent work proposes carbon-atom addition instead (Loison & Jacovella 2026), but it could not be accessed.

## 3. What the loop recommends next

- **Loop 2 (structure):** add grain-surface formation of propyne (C₃ / C₃H hydrogenation on ice) with a gas-grain backend (UCLCHEM or NAUTILUS). Then re-test the propyne-clamped conclusion as a free prediction.
- **Loop 1 (data):** H + CH₂CCH → CH₃CCH radiative association (rung 3); O + C₂H → CO + CH (rung 2, ×10 uncertain, controls C₂H and phenylacetylene); H₃⁺ + C → CH⁺ + H₂ (rung 1).
- **Literature:** obtain A&A 709, A255 and Loison & Jacovella 2026 (blocked by a bot check; a manual download is needed). The carbon-addition network may supply both the indene source and a propyne-independent route to aromatics.
- **Network growth (first target):** generate candidate ring-growth reactions onto C₆H₅ / C₆H₆ / C₉H₇ (C-atom addition, CH addition, ion routes) with capture-theory triage, and keep those that close the 10³ two-ring gap without breaking the rest of the inventory.

## Caveats

- The model is gas-phase only and uses a single-point physical model. Clamping one species changes element budgets slightly (by design).
- 43 of the 92 aromatic-extension reactions are estimates (×10). The 2026 measured ion rates were taken at 0.3 eV collision energy, not at 10 K.
- Observational uncertainties are floored at 0.3 dex. N(H₂) = 10²² cm⁻² is assumed for GOTHAM column densities.

## 4. Iteration 3: gas–grain chemistry (the counterfactual becomes a prediction)

`--grains` adds a two-phase gas–grain model (freeze-out, desorption, 56 surface reactions with reaction–diffusion competition, 1% chemical desorption; UCLCHEM binding energies and surface network plus the C₃ → CH₃CCH hydrogenation chain). Best-fit time moves to 2.3 Myr.

| | Gas-only (iter. 2) | Gas–grain (iter. 3) | Observed |
|---|---|---|---|
| Species within ×10 (of 136) | 56 | **90** | — |
| Mean log error D | 2.29 | **1.24** | — |
| CH₃CCH | 2.6×10⁻¹² | 2.8×10⁻⁹ | 1.2×10⁻⁸ |
| CH₃OH | 2.7×10⁻¹⁵ | 1.4×10⁻⁸ | 4.8×10⁻⁹ |
| C₆H₅CN | 5.5×10⁻¹³ | 1.5×10⁻¹¹ | 1.7×10⁻¹⁰ |
| C₆H₅CCH | 5.7×10⁻¹³ | 1.8×10⁻¹¹ | 2.5×10⁻¹⁰ |
| 1-C₁₀H₇CN | 1.8×10⁻¹⁹ | 5.8×10⁻¹⁴ | 7.4×10⁻¹¹ |
| Indene | none | none | 9.0×10⁻¹⁰ |

**Conclusions:**
1. **Grain-surface formation of propyne, released by chemical desorption, does what the counterfactual predicted.** Propyne rises 1000-fold to within ×4 of observations, and benzonitrile and phenylacetylene follow to within ×11–14.
2. **With grains on, only indene and cyanoindene remain Loop 2 (structural) problems.** Everything else is now within the model's propagated uncertainty.
3. **For the cyanonaphthalenes that is mostly because the model is very uncertain.** Their predicted spread is ~3 dex at 2.3 Myr, so a 10³ gap is not yet distinguishable from rate uncertainty. The loop's answer is to pin down the controlling rates first (top significant: C⁺ + CH₃ → C₂H⁺ + H₂, and O freeze-out).
4. **Caveats:** the C₃-chain binding energies are estimates; the chemical-desorption efficiency is uncertain (1% vs 3% shifts benzonitrile by ×2); the best-fit time is late (2.3 Myr) and should be cross-checked against a three-phase code.
