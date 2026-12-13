# Sources for benzene_routes_2026.csv and hypothesis_phenylium_slow.csv

Compiled 2026-12-13 from open-access arXiv full texts. The two A&A papers we wanted (A&A 709, A255, on benzene formation; Loison & Jacovella 2026, on carbon addition) are behind a bot check on aanda.org and were **not** used.

## benzene_routes_2026.csv (18 reactions)

| IDs | Reactions | Source | Type | Notes |
|---|---|---|---|---|
| B26001–004 | l-C₃H₃⁺ (UMIST `H2CCCH+`) + propyne → C₆H₅⁺ + H₂ (0.81), C₄H₅⁺, C₆H₆⁺, C₄H₃⁺ | Rossi et al. 2026, arXiv:2610.11985, Table 1 | M, ×3 | Measured at 0.3 eV collision energy (CERISES / SOLEIL), applied T-independent at 10 K. B26001 replaces the KIDA estimate AROM015 (6.8×10⁻¹⁰ (T/300)⁻⁰·⁵, i.e. 3.7×10⁻⁹ at 10 K) when run with `--replace-duplicates`. |
| B26005–008 | l-C₃H₃⁺ + allene → same four channels | Rossi et al. 2026, Table 2 | M, ×3 | As above. |
| B26009–013 | l-C₃H₃⁺ + propene → C₃H₅⁺, C₄H₅⁺, C₄H₇⁺, C₆H₅⁺, C₅H₆⁺ | Rossi et al. 2026, Table 3 | M, ×3 | Rates measured; neutral co-products and the C₃H₄ isomer assigned by mass balance (an estimate). |
| B26014 | l-C₃H₃⁺ + C₂H₄ → C₃H₅⁺ + C₂H₂ | Mallo et al. 2025, A&A 704, A249 (arXiv:2510.27501), Table 1 | C, ×2 | 7.15×10⁻¹⁰ (T/300)⁰·⁵¹, fitted 80–300 K. The C₅H₅⁺ + H₂ channel duplicates RATE22 5485 and is not replaced. |
| B26015 | l-C₃H₃⁺ + C₂H₄ → C₅H₇⁺ (radiative association) | Mallo et al. 2025, Table 1 | C, ×3 | 3.25×10⁻¹⁴. |
| B26016–018 | H₂ + C₂H / OH / CN → C₂H₂ / H₂O / HCN + H | Willis et al. 2026, ApJ (doi:10.3847/1538-4357/ae632c; arXiv:2604.21892), abstract | C, ×3 | Tunnelling-enabled H abstraction at 10 K (MESMER on new surfaces): 1.66×10⁻¹⁵, 8.17×10⁻¹⁶, 3.15×10⁻¹⁶ cm³ s⁻¹. RATE22's fits for these start at ≥200 K and extrapolate to ~10⁻²² or below at 10 K; these are added as a separate 5–20 K range. |

## hypothesis_phenylium_slow.csv (1 reaction, a competing hypothesis)

- HYP001: c-C₆H₅⁺ + H₂ → C₆H₇⁺ + hν at **9×10⁻¹⁴** instead of RATE22's 6.0×10⁻¹¹ (reaction 8630, measured, accuracy A).
- Source: Kocheril, Zagorec-Marks & Lewandowski 2025, *Nat. Astron.* (doi:10.1038/s41550-025-02504-y). The 9×10⁻¹⁴ figure is an experimental **upper limit** quoted from Kocheril (private communication) by Willis et al. 2026.
- Loison et al. (2025) argue instead that the phenylium routes should be removed altogether.
- Use only as an explicit scenario, run with `--replace-duplicates`.
