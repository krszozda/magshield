# Badhwar–O'Neill GCR model inputs (BON2014 / BON2020) — sourced numbers

Report of a research agent (25 Nov 2026). Legend: **[S]** stated verbatim in the source; **[D]** derived from source tables (unit conversion, ratios, interpolation); **[I]** inferred. Every raw text used is in `sources_txt/` (see §8). Nothing is recalled from memory; gaps are listed in §7.

## 1. Scope

Inputs needed to implement per-species GCR spectra (Z = 1–28) in `simulation/gcr.py`: the local-interstellar-spectrum (LIS) functional form and per-ion parameters of BON2014 (NASA/TP-2015-218569) and BON2020 (NASA/TP-2019-220419 = Slaba & Whitman 2020, Space Weather 18, e2020SW002456), the modulation formalism and whatever epoch values of the modulation potential are printed, plus independent flux measurements for pytest checks and a 2009-vs-1977 sanity ratio. The CREME96/ISO 15390 fallback was not needed (the full BON table is available) and was not pursued.

## 2. LIS functional form — verbatim

### 2a. BON2020, NASA/TP-2019-220419, p. 2, eq. (1) [S]
> fLIS (T) = j0 β^δ (T + m)^−γ, (1)
> where T is the ion kinetic energy (MeV/n), m is the proton rest mass (MeV), β is the ion velocity relative to the speed of light, and j0, γ, and δ are free parameters for each ion. The units of fLIS are particles/(m2-MeV/n-sr-sec). The values of j0 and γ fix the magnitude and high-energy slope of the GCR spectrum for each ion. The δ parameter controls the lower energy behavior in conjunction with the solar modulation potential.

(pdftotext renders the Greek letters as `b d` and `-g`; the symbol assignment above follows the sentence that defines them.) The LIS is the boundary condition at 100 AU; it is transported to 1 AU by a numerical steady-state, spherically symmetric Fokker–Planck solution (eq. 3, p. 3), not by the force-field closed form.

### 2b. BON2014, NASA/TP-2015-218569, p. 3, eq. (2) [S]
> U0 ∝ jion(T)|Rb=100 AU = j0 β^δ (T + T0)^−γ (2)
> where j0, δ, and γ are free parameters for each particular GCR ion, and β = v/c is the velocity of the ion relative to the speed of the light.

with T0 "the rest energy of the GCR particle" (p. 2, below the Fokker–Planck equation) and the flux axis of the data plots "Differential flux [particles/m2.s.sr.MeV/n]" (Fig. 1, p. 8). "In the model, the flux of any ion beyond nickel (Z > 28) is obtained by scaling from the silicon result." [S]

### 2c. Unit check of eq. (1) against AMS-02 [D] — IMPORTANT
Plugging Table B1 into eq. (1) **with T and m in MeV** gives absolute fluxes 10^12–10^13 below AMS-02 and the discrepancy differs by a factor 5 between species, so that reading is wrong. **With T and m in GeV** the spectral shape is reproduced and the residual is a near-constant factor: AMS-02 / eq.(1) at ≥30 GeV/n (where modulation is <5 %) is H 1.95–2.0×10⁴, He 2.0–2.4×10⁴, C 1.7–1.9×10⁴, O 1.54–1.57×10⁴, Fe 1.38–1.43×10⁴ (CRDB AMS-02 points converted to per MeV/n per m², see §5). The factor falls to 0.4–0.8×10⁴ at 1 GeV/n, as expected from modulation. Hence the printed eq. (1) is **not** in the stated units as written; a species-dependent normalisation of order 10⁴ is missing (it may be absorbed in the Fokker–Planck solver's density-to-flux conversion — [I], unverified). **Recommendation:** use (γ, δ) from Table B1 for the spectral *shape* with T, m in GeV, and fix the absolute normalisation of each species to a measured flux (e.g. AMS-02 at 10 GeV/n, §5), or use the species abundances already in `gcr.py`. The same problem (same magnitude) exists for the BON2014 Table 2 values.

## 3. Per-ion LIS parameters

### 3a. BON2020, Table B1 (TP p. 21), j0 in the units of eq. (1) [S]
| Z | j0 | γ | δ | Z | j0 | γ | δ |
|---|---|---|---|---|---|---|---|
| 1 | 9.35958×10⁻⁴ | 2.80583 | 2.12 | 15 | 7.00114×10⁻⁹ | 3.07083 | 1.76 |
| 2 | 5.31867×10⁻⁵ | 2.78079 | −2.04 | 16 | 5.86173×10⁻⁸ | 2.70070 | −1.74 |
| 3 | 1.60292×10⁻⁷ | 3.11530 | 1.86 | 17 | 6.09709×10⁻⁹ | 3.10022 | 0.78 |
| 4 | 9.40500×10⁻⁸ | 3.04829 | 1.95 | 18 | 1.32512×10⁻⁸ | 3.00133 | 2.75 |
| 5 | 2.19596×10⁻⁷ | 3.05504 | 0.78 | 19 | 8.60410×10⁻⁹ | 3.06630 | 0.29 |
| 6 | 1.65248×10⁻⁶ | 2.72725 | −1.40 | 20 | 3.14380×10⁻⁸ | 2.73290 | −1.88 |
| 7 | 3.15343×10⁻⁷ | 2.89393 | −1.66 | 21 | 4.02263×10⁻⁹ | 3.05437 | −1.18 |
| 8 | 1.78878×10⁻⁶ | 2.69771 | −1.95 | 22 | 1.26982×10⁻⁸ | 3.03093 | −1.10 |
| 9 | 1.89162×10⁻⁸ | 3.02882 | 0.26 | 23 | 6.53956×10⁻⁹ | 3.01542 | −1.39 |
| 10 | 2.47948×10⁻⁷ | 2.73606 | −1.25 | 24 | 1.69119×10⁻⁸ | 2.91752 | −1.21 |
| 11 | 4.00947×10⁻⁸ | 2.78163 | −1.95 | 25 | 1.39910×10⁻⁸ | 2.79527 | −0.88 |
| 12 | 2.86573×10⁻⁷ | 2.74120 | −1.57 | 26 | 1.91393×10⁻⁷ | 2.61473 | −2.68 |
| 13 | 4.88895×10⁻⁸ | 2.79137 | −1.20 | 27 | 9.70709×10⁻¹⁰ | 2.65139 | −2.98 |
| 14 | 2.71499×10⁻⁷ | 2.65875 | −1.80 | 28 | 1.18883×10⁻⁸ | 2.53385 | −3.71 |

Raw text: `sources_txt/bon2020_tp2019_220419.txt` (search "Table B1"); identical values in the Space Weather preprint `sources_txt/bon2020_slaba_whitman_preprint_ntrs20200003201.txt`.

### 3b. BON2014, Table 2 (TP p. 5) [S]
| Z | γ | δ | j0 | Z | γ | δ | j0 |
|---|---|---|---|---|---|---|---|
| 1 | 2.75 | −2.82 | 9.50×10⁻⁴ | 15 | 3.15 | 2.00 | 5.68×10⁻⁹ |
| 2 | 2.80 | −2.00 | 4.53×10⁻⁵ | 16 | 2.70 | −1.00 | 5.78×10⁻⁸ |
| 3 | 3.21 | −0.69 | 6.37×10⁻⁸ | 17 | 3.13 | 2.00 | 5.99×10⁻⁹ |
| 4 | 2.93 | 1.50 | 1.20×10⁻⁷ | 18 | 2.90 | 0.60 | 1.68×10⁻⁸ |
| 5 | 3.00 | −0.40 | 2.40×10⁻⁷ | 19 | 3.13 | 0.80 | 7.90×10⁻⁹ |
| 6 | 2.70 | −2.00 | 1.60×10⁻⁶ | 20 | 2.75 | −1.60 | 3.23×10⁻⁸ |
| 7 | 2.95 | −0.60 | 2.65×10⁻⁷ | 21 | 3.15 | 0.40 | 3.50×10⁻⁹ |
| 8 | 2.73 | −1.90 | 1.50×10⁻⁶ | 22 | 3.00 | −0.50 | 1.44×10⁻⁸ |
| 9 | 3.08 | 0.40 | 1.63×10⁻⁸ | 23 | 3.00 | −0.50 | 7.14×10⁻⁹ |
| 10 | 2.75 | −1.60 | 2.35×10⁻⁷ | 24 | 2.90 | −1.00 | 1.78×10⁻⁸ |
| 11 | 2.73 | −1.80 | 4.60×10⁻⁸ | 25 | 2.80 | −1.00 | 1.39×10⁻⁸ |
| 12 | 2.70 | −2.40 | 3.03×10⁻⁷ | 26 | 2.60 | −2.40 | 2.00×10⁻⁷ |
| 13 | 2.75 | −1.40 | 5.30×10⁻⁸ | 27 | 2.60 | −2.50 | 1.11×10⁻⁹ |
| 14 | 2.65 | −2.40 | 2.65×10⁻⁷ | 28 | 2.55 | −2.40 | 1.19×10⁻⁸ |

Raw text: `sources_txt/bon2014_tp2015_218569.txt`. Note the sign flip of δ for H between BON2014 (−2.82) and BON2020 (+2.12) [S].

## 4. Modulation: formalism and printed values

### 4a. Diffusion coefficient
BON2020 TP p. 2, eq. (2) [S]: κ(r,t)/Vsw = β R k0 /(ϕ(t) Vsw) · [1 + (r/r0)²], "where R is the ion rigidity (MV), ϕ(t) the solar modulation potential, Vsw = 400 km/s is the solar wind speed (specified as a constant), r0 = 4 AU, and k0 = 8.8×10²⁰ cm²/s." Transport: Fokker–Planck eq. (3) with α = (T+2m)/(T+m), LIS at 100 AU, solution at 1 AU.
BON2014 TP p. 7, eq. (3) [S]: κ(r,t) = (κ0/Vs) β P [1 + (r/r0)²]/ϕ(t), Vs ≈ 400 km/s, κ0 = 1.6×10²¹ cm²/s, P in MV, r0 = 4.0 AU; "the value of κ0 is chosen somewhat arbitrarily, therefore the values of φ(t) are not significant. They simply define the level of modulation for a given period of time within the context of our choice of parameters." **The two TPs print different κ0 (8.8×10²⁰ vs 1.6×10²¹ cm²/s) and slightly different placement of Vsw [S]; BON ϕ values are therefore version-specific and not interchangeable with force-field ϕ (Usoskin/Oulu) [I].**

### 4b. BON2020 per-ion modulation potential (TP pp. 4–6)
- Calibration range: ϕ ∈ [100, 2000] MV, "This interval extends over the range of ϕ values estimated for the past 250 years from SSN" [S].
- Eq. (4)/(5): ϕ_Z(t) = [a_Z − b_Z · ln F_ACE(t, Z)]², F_ACE = ACE/CRIS integral flux of ion Z ("multiplying the differential fluxes in each energy bin of the data set by their bin widths and summing across all bins"). For oxygen the text gives a = 52.51, b = 6.50 (r² = 0.99999126) [S].
- Table B2 (p. 21) lists (a, b) for Z = 5–28; for Z = 8 it prints a = 6.49624149, b = 53.17273558 — i.e. **the column labels in Table B2 are swapped relative to eq. (4)/(5) and the text** [D]. Full table in `sources_txt/bon2020_tp2019_220419.txt`.
- Eq. (6): F_ACE(ϕ8) = exp[(a8 − √ϕ8)/b8] (inverse, used when a single input ϕ is given; "the value is interpreted by the model as the oxygen solar modulation potential") [S]. Z = 1–4 use the oxygen ϕ [S].
- Appendix A, eq. (15), Table A1: F_Z = α F_8 + β, linear regression of ACE/CRIS integral fluxes on oxygen (e.g. Z = 26: α = 0.17033059, β = 4.42746263) [S].
- Eq. (7), SSN mapping (p. 6): F8(SSN) = c1 + c2 SSN(ln SSN) + c3 (ln SSN)² + c4 SSN, c1 = 255.3375, c2 = 0.22131531, c3 = 20.95727, c4 = −74.465603, r² = 0.915; SSN = Royal Observatory of Belgium **version 2** monthly values "smoothed over a 12 month forward window" and time-delayed with the empirical function of Nymmik [2000] "exactly the same as in BON2014" [S]. The Nymmik delay function itself is not printed in either TP.
- Accuracy: "average relative error ... <1%", "within ±15% of a large fraction of the available measurements (26,269 of 27,646 ≈ 95%)" [S].

### 4c. Printed epoch values of the modulation potential
| Epoch | ϕ (MV) | Model / convention | Source | Tag |
|---|---|---|---|---|
| "near solar minimum" | 428 | Badhwar–O'Neill 1992 in HZETRN | Cucinotta et al., NASA/TP-2003-210792, Fig. 3a/3b captions, Table captions | [S] |
| "solar maximum" | 1050 | same | same | [S] |
| 1977 solar minimum | 481 | "Badhwar-O'Neill model" via HZETRN2020 (version not stated in extract) | Hesse-Withbroe & Arquilla 2025, Table 1: "481 MV — 1977 Solar Min (worst-case GCR conditions)" | [S] |
| 1997 (ACE oxygen, low energy) | 452 | BO'13 | O'Neill & Kim 2014 slides, slide 7: "1997 452 MV 4.6%" | [S] |
| 1999 (BESS p/He) | 745 | BO'13 | same, slide 4: "1999 phi=745 MV (BES)" | [S] |
| 2001 (ACE oxygen) | 1032 | BO'13 | same, slide 7: "2001 1032 MV 5.5%" | [S] |
| 1998–2015 range | ≈400–1000 (axis of Fig. 2, no numbers) | BON2014 from SSN | BON2014 TP Fig. 2 | [S, image only] |
| 2009 (Dec) / 1977 (Nov) / 1997 (Aug) / 2014 (Dec) | 255 / 408 / 394 / 731 | **force-field, Usoskin/Oulu scale — NOT BON** | gcr_weighting_inputs.md §2 (Oulu Phi_mon.txt) | [S] |

**BON2020-convention values for 1977, 1997, 2009/2010 and a maximum are NOT printed in the TP** (it defines ϕ_Z through eqs. 5–7 and drives the model by dates). Recipe if needed [I]: take ACE/CRIS integral oxygen flux for the period (or SSN V2 through eq. 7), apply eq. (5) with the oxygen (a, b) = (52.51, 6.50), then eqs. (15)+(5) for the other ions. Not done here because the ACE/CRIS integral-flux unit used for F_ACE is not stated in the TP.

### 4d. Force-field ϕ attached to the validation data (CRDB) [S]
CRDB's REST output carries a "phi [MV]" column: a *force-field* mean level over the data-taking period, reconstructed from neutron monitors (Ghelfi et al. 2017 algorithm; "φ[Ghe17](t) ≈ φ[Uso17](t) ≈ φ[Uso05](t) + 100 MV", Maurin et al. 2020 §2.2.2, excerpt in `sources_txt/maurin2020_crdb_phi_excerpt.txt`; which of the three keys the REST column returns is not stated in the header). Values returned: ACE-CRIS 1997/08–1998/04 **551.3**; 2001/05–2003/09 **880**; 2009/03–2010/01 **439.1**; BESS 1997/07 518.4; BESS 1998/07 591.4; AMS01 1998/06 629.6; BESS-Polar II 2007/12–2008/01 505.6; PAMELA 2006/07–2008/12 517.6; AMS-02 2011/05–2013/11 660.8; 2011/05–2016/05 678.6; 2011/05–2018/05 636.6; 2011/05–2019/10 609.8. These are on the Ghelfi/Usoskin scale, ~100 MV above the Oulu Usoskin-2005 scale used in `gcr.py` [S/I].

## 5. Validation numbers for pytest

Differential fluxes in particles/(m² sr s GeV/n) at kinetic energy per nucleon. CRDB REST (`rest.php?num=<X>&energy_type=EKN|R&format=csv`, accessed 2026-11-25) — full filtered output with bin edges and errors in `sources_txt/crdb_extract_H_He_C_O_Fe.txt`, raw rows in `sources_txt/crdb_raw_rows_acecris_ams02_pamela.csv`. AMS-02 and PAMELA are published per GV; conversion to per GeV/n is flux_T = flux_R · (A/Z)(T+m)/p_n (per-nucleon mass m = M/A) [D]; CRDB rounds AMS-02 systematics.

### 5a. AMS-02 (ISS, 2011/05–2018/05; Fe 2011/05–2019/10) [D from S]
| Species | T ≈ 1 GeV/n | T ≈ 10 GeV/n | T ≈ 100 GeV/n | Ref (ADS) |
|---|---|---|---|---|
| H | 817 @ 0.9225 (R 1.607 GV; 705.5/GV ±0.2 stat ±8 syst) | 21.64 @ 9.644 (R 10.54 GV; 21.55/GV ±0.21 syst) | 0.04009 @ 103.0 | 2021PhR...894....1A |
| He | 88.37 @ 1.033 (R 3.461 GV; 38.90/GV ±0.53) | 1.231 @ 10.07 (R 21.93 GV; 0.6131/GV ±0.0081) | 0.003064 @ 99.7 | 2021PhR...894....1A |
| C | 2.446 @ 1.034 (1.077/GV ±0.026) | 0.03854 @ 10.07 (0.01920/GV ±0.00045) | 9.836×10⁻⁵ @ 99.7 | 2021PhR...894....1A |
| O | 2.298 @ 1.034 (1.012/GV ±0.029) | 0.03892 @ 10.08 (0.01939/GV ±0.00053) | 1.087×10⁻⁴ @ 99.7 | 2021PhR...894....1A |
| Fe | 0.1599 @ 1.075 (R 3.825 GV; 0.06577/GV ±0.003) | 0.004241 @ 10.13 (R 23.73 GV; 0.001962/GV ±8.4×10⁻⁵) | 1.270×10⁻⁵ @ 107.6 | 2021PhRvL.126d1104A |

Period-dependence at 1 GeV/n (same AMS-02 instrument, growing data sets): He 82.91 (2011–13) → 80.98 (2011–16) → 88.37 (2011–18) → 91.14 (2011–19) → 92.66 (2011–23); O 2.127 → 2.298 → 2.350 → 2.401 → 2.344 — i.e. ±6 % modulation drift; at 10 GeV/n the spread is <1.5 % [D]. Derived ratios at 10 GeV/n [D]: He/H 0.0569, C/H 1.78×10⁻³, O/H 1.80×10⁻³, Fe/H 1.96×10⁻⁴ (slightly below the earlier AMS-derived table in gcr_weighting_inputs.md §1a because of different data periods and rounding).

### 5b. PAMELA (2006/07–2008/12, Adriani et al. 2011, Science 332, 69; C: 2014ApJ...791...93A) [D from S]
H 1053 @ 0.986 GeV/n (919/GV ±1 stat ±40 syst), 21.61 @ 9.96 GeV/n; He 105.3 @ 0.985, 1.271 @ 9.94; C 2.451 @ 1.127, 0.03654 @ 9.81. CRDB ϕ_FF 517.6–525.9 MV. PAMELA 1 GeV/n fluxes are 20–29 % above AMS-02 2011–18 for H and He, as expected for the approach to the 2009 minimum [D].

### 5c. BESS 1997/07 and 1998/07 (Shikaze et al. 2007, Astropart. Phys. 28, 154) [S]
H: 1200 ±10 ±60 @ 0.926 GeV (1997), 979 ±10 ±52 (1998); 27.3 ±0.8 ±1.3 @ 9.26 GeV (1997), 24.1 ±0.1 ±1.5 (1998). He: 123 ±3 ±7 @ 0.926 GeV/n (1997), 109 ±3 ±6 (1998); 1.43 @ 9.26 (1997), 1.42 (1998). BESS-Polar II (2007/12–2008/01): He 107.1 ±0.2 ±3.2 @ 0.972, 1.355 @ 9.53 (2016ApJ...822...65A).

### 5d. ACE/CRIS, Lave et al. 2013, ApJ 770, 117, Tables 4–6 (intensities in 10⁻⁹ (cm² s sr MeV/n)⁻¹; "Systematic and statistical uncertainties are combined in quadrature") [S]
| Element @ MeV/n | 1997–98 min (1997/08/05–1998/04/20) | 2001–03 max | 2009–10 min (2009/03/23–2010/01/13) |
|---|---|---|---|
| C @ 117.3 | 710.9 ± 22.5 | 163.5 ± 5.1 | 888.1 ± 27.7 |
| O @ 80.4 | 574.4 ± 17.2 | 122.2 ± 3.6 | 704.5 ± 20.5 |
| O @ 138.4 | 745.7 ± 23.8 | 180.3 ± 5.7 | 920.5 ± 28.9 |
| O @ 230.8 | 754.4 ± 32.0 | 220.5 ± 9.2 | 924.0 ± 38.5 |
| Mg @ 173.4 | 150.0 ± 5.3 | 42.3 ± 1.4 | 185.2 ± 6.2 |
| Si @ 191.1 | 112.0 ± 4.1 | 32.4 ± 1.1 | 137.2 ± 4.7 |
| Fe @ 150.4 | 71.6 ± 2.5 | 21.2 ± 0.7 | 87.7 ± 2.8 |
| Fe @ 265.0 | 76.2 ± 3.0 | 26.7 ± 1.0 | 92.4 ± 3.5 |
| Fe @ 455.9 | 59.2 ± 3.8 | 28.2 ± 1.7 | 70.1 ± 4.3 |

Unit conversion (corrected 2026-11-25 during code integration; the agent's original line said ×10 and 9205): 1×10⁻⁹ (cm² s sr MeV/n)⁻¹ = 1×10⁻² (m² sr s GeV/n)⁻¹ (10⁴ cm²/m² × 10³ MeV/GeV × 10⁻⁹), so O @ 138.4 MeV/n in 2009–10 = 9.205 /(m² sr s GeV/n) [D]; the CRDB values quoted here (O 7.969×10³, C 8.055×10³) are therefore in a different unit or mis-scaled and are not used — the code (`gcr.bon_validation_table`) uses the Lave tables with the 10⁻² conversion. Full 26-element tables in `sources_txt/lave2013_apj770_117_acecris.txt`. Max/min(1997) ratios [D]: C 0.23, O 0.24, Mg 0.28, Si 0.29, Fe 0.35 at 120–265 MeV/n — a 3–4× solar-cycle swing at ~0.1–0.3 GeV/n.

### 5e. Voyager 1 beyond the heliopause (2012/09–2012/12, Stone et al. 2013, Science 341, 150) — LIS anchor [S]
H 2.332×10⁴ ± 1.7×10³ @ 78.9 MeV; He 1634 ± 171 @ 123.9 MeV/n; C 33.43 ± 3.4 @ 91.4 MeV/n; O 30.45 ± 3.4 @ 108.8 MeV/n, all in /(m² sr s GeV/n). These are essentially unmodulated and bound the low-energy LIS; ratio to 1 AU at the same energy is ≈20–30× for H/He at solar minimum [I from 5a–5c].

## 6. GCR intensity in 2009–2010 vs 1997–98 and 1977 — sanity ratios

Mewaldt et al. 2010, ApJ Letters 723, L1–L6 (doi:10.1088/2041-8205/723/1/L1; text in `sources_txt/mewaldt2010_apjl723_L1.txt`) [S]:
- "the measured intensities of major species from C to Fe were each 20%–26% greater in late 2009 than in the 1997–1998 solar minimum" at ~70–450 MeV/n (abstract; ACE News #134 wording identical, `sources_txt/acenews134_mewaldt2010.txt`).
- "The peak He intensities (3 rotation averages) in the 1997–1998 and 1976–1977 (A > 0) minima agree to within 2%. The He estimates for late 2009 exceed those in 1997 by 20% ± 2% and those in 1965 and 1987 by ∼40%."
- Protons: "inferred >120 MeV proton intensity was 13.7% greater than" 1997–98; "GCR protons increased by 14% ± 2% from late 1997 to late 2009"; "a 21.8% increase at 200 MeV nucleon⁻¹ ... corresponds to a ∼11% increase in the >100 MeV nucleon⁻¹ GCR intensity of A/Z ≈ 2 nuclei. Hydrogen (A/Z = 1) varies somewhat more than He"; "Intensity increases at higher energies are expected to be smaller."
- "Early in 2010 the intensity decreased to 1997–1998 levels" (ACE News #134).
Derived [D] from Lave 2013 Tables 4/6: 2009–10 / 1997–98 = C 1.249, O 1.234, Mg 1.235, Si 1.225, Fe 1.213 (at 117–265 MeV/n), consistent with the 20–26 % statement. **Combined sanity check [D/I]: 2009–10 minimum vs 1977 minimum ≈ +20 % for He and heavy ions at 0.1–0.4 GeV/n (1977 ≈ 1997 within 2 %), ≈ +14 % for >120 MeV protons (vs 1997; the 1977 proton value is not given), and smaller above 1 GeV/n.** A model that gives 1977 → 2009 flux ratios far outside 1.1–1.3 at a few hundred MeV/n is inconsistent with these data.

## 7. Caveats and what was NOT found
1. **Units of eq. (1)**: see §2c — the printed form does not give the stated units; use shape + external normalisation.
2. Table B2 column labels (a, b) are swapped relative to eqs. (4)–(6) [D].
3. BON2020's ϕ is per-ion and defined through ACE/CRIS integral flux; BON2014 used a single ϕ from SSN V1 with the Nymmik (2000) time lag (function not printed). BON ϕ scales differ between versions (κ0 8.8×10²⁰ vs 1.6×10²¹ cm²/s) and from force-field ϕ.
4. **NOT FOUND**: BON2020/BON2014 numeric ϕ for the 1977, 1997, 2009/2010 minima and for a maximum (1990/2000/2014). Tried: both TPs (full text grep), the Space Weather article page (HTTP 403), NTRS search for Slaba & Blattnig 2014a (record 20140006233 has no downloadable file), O'Neill & Kim 2014 slides (only 1997/1999/2001 BO'13 values), web searches. Available proxies are in §4c.
5. **NOT FOUND**: a published proton or alpha flux ratio 2009 vs 1977 at ≥1 GeV; only the He statement (1977 ≈ 1997, 2009 = 1997 + 20 %) and the >120 MeV proton +14 % (vs 1997).
6. AMS-02 periods (2011–2018/2023) are not solar minimum; PAMELA 2006–08 and BESS 1997 are closer to minimum conditions. ACE/CRIS covers only 50–500 MeV/n.
7. CRDB's AMS-02 rows carry rounded systematics; the ADS references given are the authoritative tables.
8. The ISO 15390 / CREME96 parameters were not retrieved (not needed once Table B1 was obtained).

## 8. Sources (all accessed 2026-11-25)
- Slaba T.C., Whitman K., *The Badhwar-O'Neill 2020 Model*, NASA/TP-2019-220419 (Nov 2019), https://ntrs.nasa.gov/api/citations/20190033460/downloads/20190033460.pdf → `sources_txt/bon2020_tp2019_220419.txt` (eq. 1–2 p. 2; eq. 3 p. 3; eq. 4–6 pp. 4–6; eq. 7 p. 6–7; Table 1 p. 9; Appendix A/Table A1 p. 20; Tables B1–B2 p. 21). Journal version: Space Weather 18, e2020SW002456 (2020); preprint copy NTRS 20200003201 → `sources_txt/bon2020_slaba_whitman_preprint_ntrs20200003201.txt`.
- O'Neill P.M., Golge S., Slaba T.C., *Badhwar–O'Neill 2014 Galactic Cosmic Ray Flux Model Description*, NASA/TP-2015-218569 (March 2015), https://ntrs.nasa.gov/api/citations/20150003026/downloads/20150003026.pdf → `sources_txt/bon2014_tp2015_218569.txt` (eq. 2 p. 3; Table 2 p. 5; eq. 3 p. 7; Fig. 2 p. 9).
- O'Neill P.M., Kim M.-H.Y., *Badhwar-O'Neill 2011 Galactic Cosmic Ray Model Update and Future Improvements* (slides, 7 Feb 2014), NTRS 20140003931, https://ntrs.nasa.gov/api/citations/20140003931/downloads/20140003931.pdf → `sources_txt/oneill_kim2014_bon11_slides_ntrs20140003931.txt`.
- Cucinotta F.A. et al., NASA/TP-2003-210792 (2003), https://spaceradiation.larc.nasa.gov/nasapapers/2003/20030032352.pdf → `sources_txt/cucinotta2003_tp2003_210792.txt` (ϕ = 428 / 1050 MV captions).
- Hesse-Withbroe J.L., Arquilla K.S. (2025), arXiv:2509.09051, Table 1 → `sources_txt/hesse2025.txt` line ~294.
- Lave K.A. et al., *Galactic cosmic-ray energy spectra and composition during the 2009–2010 solar minimum period*, ApJ 770:117 (2013), NTRS copy https://ntrs.nasa.gov/api/citations/20140010417/downloads/20140010417.pdf → `sources_txt/lave2013_apj770_117_acecris.txt`.
- Mewaldt R.A. et al., *Record-setting cosmic-ray intensities in 2009 and 2010*, ApJ Lett. 723, L1 (2010), https://authors.library.caltech.edu/records/d0mwj-88n55/files/Mewaldt2010p12070Astrophys_J_Lett.pdf → `sources_txt/mewaldt2010_apjl723_L1.txt`; ACE News #134 (7 Oct 2010), https://izw1.caltech.edu/ACE/ACENews/ACENews134.pdf → `sources_txt/acenews134_mewaldt2010.txt`.
- Cosmic-Ray Database (CRDB v4.x), LPSC Grenoble, REST API https://lpsc.in2p3.fr/crdb/rest.php?num=H&energy_type=EKN&format=csv (and R, He, C, O, Fe) → `sources_txt/crdb_extract_H_He_C_O_Fe.txt`, `sources_txt/crdb_raw_rows_acecris_ams02_pamela.csv`. Underlying publications (ADS codes in the extracts): AMS-02 Phys. Rep. 894, 1 (2021); PRL 126, 041104 (2021); PRL 119, 251101 (2017); PRL 114, 171103 (2015); PAMELA Science 332, 69 (2011), ApJ 791, 93 (2014); BESS Astropart. Phys. 28, 154 (2007); BESS-Polar ApJ 822, 65 (2016); Voyager 1 Science 341, 150 (2013); ACE/CRIS ApJ 770, 117 (2013).
- Maurin D. et al., *Cosmic-ray database update ... (CRDB v4.0)*, Universe 6, 102 (2020), arXiv:2005.14663 → `sources_txt/maurin2020_crdb_phi_excerpt.txt` (definition of the ϕ column).
- Earlier agent report `gcr_weighting_inputs.md` §2 for the Oulu force-field ϕ values (not re-fetched here).
