# Sources for aromatics_candidates.csv and observations/tmc1_aromatics.csv

Compiled 2026-12-13. A generator script (scratch, not part of the repo) computed the derived numbers (Su-Chesnavich conversions and Langevin mass scaling). It also checked element and charge balance: all 92 reactions balance.

## Contents

- 92 reactions: 60 IN, 13 NN, 10 DR, 9 CR.
- By source_type: L = 47, E = 43, C = 2, M = 0.
- There are no measured (M) rates. None of the reactions involving the new species has been measured at low temperature (Byrne et al. 2024 makes the same point).
- 16 new species:
  - Neutrals: c-C9H8, c-C9H7, C10H8, C10H7, 1-C10H7CN, 2-C10H7CN, c-C9H7CN, C10H10, C10H9.
  - Ions: C10H9+, C10H8+, C9H9+, C9H8+, 1-C10H7CNH+, 2-C10H7CNH+, c-C9H7CNH+.
- Every other species used exists in the RATE22 species list. UMIST names used: C2N for CCN, H2CCC for l-C3H2, C3H for l-C3H, C3H3+ for c-C3H3+, H2CCCH+ for l-C3H3+, CH2CCH for propargyl.
- Species meanings:
  - C10H10 is 1,4-dihydronaphthalene.
  - C10H9 is the neutral hydronaphthyl radical, distinct from C10H9+ (protonated naphthalene).
  - c-C9H7CN lumps all cyanoindene isomers; only 2-cyanoindene is observed.
  - C10H7 lumps 1- and 2-naphthyl.

## Rate-law conventions

**Ion + polar neutral (KIDA "ionpol1", Su-Chesnavich).** The source networks give k = kL·(0.62 + 0.4767·x·√(300/T)). We converted these to the UMIST form alpha·(T/300)^-0.5, with alpha = k(10 K)·√(10/300). The converted rate is exact at 10 K and is a few-percent to tens-of-percent too high above ~50 K. The notes column of each such row gives kL, x and k(10 K).

**CRPHOT rows.** These use the UMIST form with alpha = 1.3e-17. gamma values are copied from the analogous RATE22 molecule; all CRPHOT rows are E.

**PHOTON rows.** None are included. At A_V = 10 the external field rates are ~1e-18 s^-1, negligible next to CRPHOT. If added, the RATE22 benzonitrile analogue is 1.95e-11·exp(-1.7 A_V).

## Sources

1. **McGuire, B. A. et al. 2021, Science 371, 1265.** "Detection of two interstellar polycyclic aromatic hydrocarbons via spectral matched filtering." doi:10.1126/science.abb7535; arXiv:2103.09984.
   - Network values were taken from the NAUTILUS input file distributed with Byrne et al. 2024 (source 3):
     - C6H5 + CH2CHCCH → C10H8 + H: 2.5e-10.
     - C6H5 + 1,3-butadiene → C10H10 + H: 3e-10.
     - C10H10/C10H9 + H abstractions: 3e-10.
     - CN + C10H8 → 1-/2-CNN + H: 1.5e-10 each.
     - C6H5 + "C4H3CN" → 1-CNN + H: 3e-10.
     - All ion + C10H8/C10H10/C10H9/CNN capture rates (kL and x).
   - Observed column densities of 1-/2-CNN.
   - Isomer mapping: in the network, "C10CNH7" has x = 3.614 and "C10H7CN" has x = 4.046. The dipole ratio of 1-CNN (4.7 D) to 2-CNN (5.2 D) implies that C10CNH7 = 1-CNN and C10H7CN = 2-CNN. The C6H5 + C4H3CN → C10CNH7 reaction, which McGuire calls the "1-CNN analogue", is consistent with this.
   - Caveat: McGuire's own text says CN + C10H8 and the ion rates are estimates (Smith et al. 2006 IE-EA criterion; Woon & Herbst 2009 capture theory). These rows are labelled L because they come from a published network. They are still estimates at source.

2. **Burkhardt, A. M. et al. 2021, ApJL 913, L18.** Indene detection. doi:10.3847/2041-8213/abfd3a; arXiv:2104.15117.
   - From Table A1:
     - CH + c-C9H8 → C10H8 + H: 1e-10.
     - C + c-C9H8 → C10H7 + H: 1e-10.
     - CN + c-C9H8 → c-C9H7CN + H: 1e-10.
     - Indene ion rates: He+ kL = 4.5e-9 and C+ kL = 2.6e-9, both with x = 0.66 and the source branchings.
     - Cyanoindene ion kL values, all with x = 3.9: H3+ 5.6e-9, He+ 4.8e-9, H+ 9.6e-9, C+ 2.8e-9, HCO+ 1.8e-9.
   - From Table 3: the column densities of benzonitrile, indene (DR2), CNNs and cyanocyclopentadienes.
   - Table A1 was read from the arXiv PDF text and the ar5iv HTML, which interleave poorly. Indene He+ and C+ rows came from ar5iv (IDs -95 to -89). The PDF-text layout suggested different kL values (He+ 2.6e-9) and is ambiguous; please spot-check against the journal table.
   - The source table includes CCCH3 product channels; CCCH3 is not in RATE22, so these were merged into the CH2CCH channels.

3. **Byrne, A. N., Xue, C., Van Voorhis, T. & McGuire, B. A. 2024, PCCP 26, 26734.** "Sensitivity analysis of aromatic chemistry to gas-phase kinetics in a dark molecular cloud model." doi:10.1039/D4CP03229B; arXiv:2410.09212. Zenodo data: doi:10.5281/zenodo.13257329 (Model-Inputs.zip → gas_reactions.in, from the BATMAN development branch).
   - Note: the brief's citation "Byrne et al. ApJ 2023, doi:10.3847/1538-4357/acf863" is a different paper (source 4). The sensitivity analysis is this PCCP paper.
   - Taken from it:
     - The network file itself, from which all McGuire 2021 values were read.
     - C2H + 1,3-butadiene → C6H6 + H: 1.2e-10 (network comment cites Jones et al. 2011).
     - CH + c-C5H6 → C6H6 + H: 2.7e-10 (network comment cites McCarthy et al. 2020/21 for exothermicity; the kinetic source is not stated).
     - c-/l-C3H3+ + CH3CCH → C6H5+ + H2: 6.81e-10·(T/300)^-0.5 (KIDA kida.uva.2014 entry; original measurement not traced).
     - Key-reaction ranking used for prioritisation. C10H7CN is most sensitive to C6H5 + CH2CHCCH, CH4 + C5H2+ → C6H5+, CN + C10H8, and C6H6 CR-photodissociation.

4. **Byrne, A. N. et al. 2023, ApJ 957, 88.** "Astrochemical Modeling of Propargyl Radical Chemistry in TMC-1." doi:10.3847/1538-4357/acf863; arXiv:2309.07341.
   - CH2CCH + CH2CCH → C6H5 + H: 4.0e-11. This is the room-temperature high-pressure-limit measurement adopted as an estimate. The VRC-TST value at 10 K is 6e-11 (Georgievskii et al. 2007). Products follow Miller & Klippenstein 2003.
   - Caveat: RATE22 row 8043 has the same channel but is valid only for 1080-1550 K, so the two rows will add if the engine does not respect tmin/tmax.

5. **Sita, M. L. et al. 2022, ApJL 938, L12.** "Discovery of Interstellar 2-Cyanoindene." doi:10.3847/2041-8213/ac92f4; arXiv:2209.06851.
   - Indene DR4 N = 9.04±0.96e12.
   - 2-cyanoindene N = 2.10(+0.60/-0.46)e11.
   - Upper limits for the other cyanoindene isomers.
   - PES result that CN + indene addition is barrierless at all sites.

6. **Parker, D. S. N. et al. 2012, PNAS 109, 53.** doi:10.1073/pnas.1113827108. HAVA route C6H5 + vinylacetylene → naphthalene + H, barrierless; the k used is from McGuire.

7. **Kaiser, R. I. et al. 2012, J. Phys. Chem. A 116, 4248.** doi:10.1021/jp301775z. C6H5 + 1,3-butadiene → 1,4-dihydronaphthalene + H.

8. **Mebel, A. M., Landera, A. & Kaiser, R. I. 2017, J. Phys. Chem. A 121, 901.** doi:10.1021/acs.jpca.6b09735. Caveat only: at 60 K, radiative stabilisation may compete with the naphthalene + H exit of HAVA.

9. **Doddipatla, S. et al. 2021, Sci. Adv. 7, eabd4044.** doi:10.1126/sciadv.abd4044. CH + styrene → indene + H, barrierless (4e-10 in Burkhardt). NOT included, because styrene is not in RATE22 (see gaps).

10. **Yang, Z., Galimova, G. R., He, C., Goettl, S. J., Li, X., Mebel, A. M. & Kaiser, R. I. 2025, JACS 147, 47359.** doi:10.1021/jacs.5c15459. Supports C + indene → 1-/2-naphthyl + H being barrierless. Only the abstract was accessible, so no rate was taken from it. It also reports C2 + styrene → naphthyl.

11. **Jones, B. M. et al. 2011, PNAS 108, 452.** doi:10.1073/pnas.1012468108. Product assignment for C2H + 1,3-butadiene → C6H6 + H. Lockyear et al. 2015 (Int. J. Mass Spectrom. 378, 232, doi:10.1016/j.ijms.2014.08.025) find fulvene to be the dominant C6H6 isomer at 298 K, so the benzene branching is uncertain.

12. **Smith, I. W. M. et al. 2006, Faraday Discuss. 133, 137.** doi:10.1039/b600721j. The IE-EA < 8.75 eV criterion underlying the CN + C10H8 estimate.

13. **Woon, D. E. & Herbst, E. 2009, ApJS 185, 273.** doi:10.1088/0067-0049/185/2/273. Capture-rate formalism used by the source networks.

14. **Millar, T. J. et al. 2024, A&A 682, A109 (UMIST RATE22).** doi:10.1051/0004-6361/202346908. Used only as the analogue template for E rows:
    - C6H5CNH+ DR: 1.5e-7·(T/300)^-0.5 per channel.
    - C6H7+ → C6H6 + H: 5e-7.
    - C6H6+ DR: 2 × 1.5e-7.
    - H3+/HCO+/H3O+/He+ + C6H5 (themselves E in RATE22).
    - CRPHOT gammas: C6H6 1470, C6H5 750, C6H5CN 3000.

15. **Cooke, I. R. et al. 2020, ApJL 891, L41.** doi:10.3847/2041-8213/ab7a9c. CN + C6H6 = 3.6-5.4e-10 at 15-295 K, cited in notes as evidence that CN + C10H8 may exceed 1.5e-10. It is already in RATE22.

16. **Cernicharo, J. et al. 2021, A&A 649, L15.** doi:10.1051/0004-6361/202141156; arXiv:2104.13991. QUIJOTE indene N = (1-2)e13 (comment line only).

17. **McCarthy, M. C. et al. 2021, Nat. Astron. 5, 176.** doi:10.1038/s41550-020-01213-y. Exothermicity of CH + c-C5H6 → C6H6 + H, as cited by the network.

## Which numbers are estimates (source_type E, uncertainty factor 10)

All 43 E rows fall into these groups:

- **Proton transfer products** for H3+, HCO+ and H3O+ with C10H8, c-C9H8, 1-/2-CNN and c-C9H7CN, by analogy with the RATE22 benzonitrile channels. The source networks instead fragment to C6H5+/C5H5+ or omit the reaction.
  - Total k comes from McGuire/Burkhardt where available.
  - H3O+ rates are Langevin-scaled from the HCO+ value by √(μ_HCO+/μ_H3O+).
  - Indene + H+/H3+/HCO+/H3O+ are mass-scaled from Burkhardt's He+ kL.
- **All DR rows** for the new ions, using RATE22 analogues. No measurements were found for protonated naphthalene, protonated indene, protonated CNN or C10H8+.
- **All radical (C10H7, c-C9H7) + ion rows**, by analogy with RATE22 C6H5 rows, which are themselves E.
- **All CRPHOT rows.** The fragmentation products for C10H7 (→ C6H5 + C4H2) and c-C9H7 (→ C6H5 + C3H2) are assumed only to avoid adding species. No literature supports them.

Note that many L rows (for example CN + C10H8, all capture rates, H abstraction from C10H10/C10H9) are estimates in their original source.

## Could not verify / not accessed

- **Loison, J.-C., Jacovella, U. et al. 2026, A&A 709, A255,** "Formation of benzene and its derivatives in dense molecular clouds" (doi:10.1051/0004-6361/202659618).
  - The paper exists; Crossref lists 8 authors: Loison, Jacovella, Rossi, Rasmussen, Thissen, Pattathadathil, Alcaraz, Wakelam.
  - aanda.org returned HTTP 403 to automated fetches, and no CDS table was found. Only the abstract was read.
  - Its key finding: benzene forms mainly via l-C3H3+ and l-C3H5+ + C3H4 ionic routes, plus C + c-C5H6.
  - None of its revised rate values are in the CSV. The C3H3+ + CH3CCH rows use the older KIDA 2014 value.
- **Loison, J.-C. & Jacovella, U. 2026, A&A 715, A35 (November 2026),** "Carbon addition as the dominant pathway for aromatic growth in dense molecular clouds" (doi:10.1051/0004-6361/202661544).
  - The paper EXISTS. It is a NAUTILUS gas-grain network built on barrierless C-atom addition followed by H-atom addition, supported by quantum chemistry.
  - The abstract says growth proceeds from small aromatics to larger PAHs with minimal carbon loss. The model reproduces C6H5CN, C6H5C2H, C9H7 and C10H7CN and predicts comparable abundances across successive PAH sizes.
  - The full text and any reaction tables could not be retrieved (403 from aanda.org; no arXiv or CDS copy found).
  - Its reactions CAN in principle be added: they use the same NAUTILUS/KIDA formalism, and C + c-C9H8 → C10H7 + H is already here. Doing so would need the paper's tables and new species such as C7Hx, C8Hx, C9H5-7 and C11Hx.
  - Recommendation: download the PDF manually and extract the C + aromatic and H + radical reactions. This would likely supply the missing indene source, since C-addition growth from C6H5CCH or C8 species reaches C9.
- **Original kinetic sources** behind the KIDA/BATMAN values for C3H3+ + CH3CCH and CH + c-C5H6.
- **KIDA online datasheets.** The KIDA web search URL returned 404, so no datasheets were consulted directly.
- **No low-temperature measurement** of CN + naphthalene or CN + indene was found.

## Main gaps

1. **No indene source from RATE22 species.**
   - The only published barrierless indene route is CH + styrene (Doddipatla 2021, 4e-10). The Burkhardt styrene chain needs toluene, C5H8, C6H8 and CCCH3, none of which are in RATE22.
   - As a result, c-C9H8, c-C9H7, c-C9H7CN, C9H8+, C9H9+ and c-C9H7CNH+ are fed only by indene. They stay inert unless indene is given an initial abundance or styrene chemistry is added.
   - Ready-to-add row if styrene (C6H5C2H3) is introduced: CH + C6H5C2H3 → c-C9H8 + H, 4.0e-10, L (Burkhardt Table A1 rxn 1 / Doddipatla 2021).
   - C6H5 + C3H3 (propargyl) → indene/indenyl has only combustion-regime theory (Morozov & Mebel 2020 PCCP, doi:10.1039/D0CP00306A), so it was not added.
2. **No measured low-T rates** for any naphthalene or indene reaction. The HAVA rate (2.5e-10) is the most sensitive and is theoretical.
3. **Ion-chain PAH growth is not included,** because no rates exist. Candidate reactions: C6H6 + C4H3+ → C10H8+ + H, C6H5+ + 2 C2H2 → C10H9+, and C10H7+ + H2 radiative association.
4. **Destruction of C10H7 and c-C9H7 by H+ and C+ is not included** (it would need C10H7+ and C9H7+). Radical + H recombination is also absent.
5. **Larger PAHs are not included:** acenaphthylene, cyanopyrenes, cyanocoronene, and the C11 species from indene + C2/CCH.
