# GCR weighting inputs for a magnetic-shield transmission curve — sourced numbers

Report of a research agent (25 Nov 2026). Legend: **[S]** stated verbatim in the source; **[D]** derived from source tables (interpolation / unit conversion / sums); **[I]** inferred. Nothing invented; gaps are stated.

## 1. GCR elemental abundances relative to H (by number, equal kinetic energy per nucleon)

### 1a. AMS-02 derived [D]
Method: AMS publishes fluxes per GV. For equal T (GeV/n): R_p = √(T²+2Tm_p); R_X = (A/Z)·R_p. Converting per-GV to per-(GeV/n) multiplies each by (A/Z)·(T+m)/R_p, so X/p|_T = (A/Z)_X · J_X(R_X) / J_p(R_p). Log-log interpolation of the published bin tables. Data periods differ (p 2011–2013; He/C/O 2011–2016; Ne/Mg/Si 2011–2018; Fe 2011–2019): mixed, mostly moderate-to-high modulation, not a solar-minimum snapshot.

| Species | X/H at 1 GeV/n (R_p=1.70 GV, R_X=3.39 GV; Fe 3.65 GV) | X/H at 10 GeV/n (R_p=10.9 GV, R_X=21.8 GV; Fe 23.5 GV) | Sources |
|---|---|---|---|
| He | 0.118 (p/He = 8.4) | 0.063 (p/He = 15.9) | AMS Phys. Rep. 894 (2021) tables 5, 7 |
| C | 3.28×10⁻³ | 1.97×10⁻³ | table 8 |
| O | 3.08×10⁻³ | 1.99×10⁻³ | table 9 |
| Ne | 4.87×10⁻⁴ | 3.43×10⁻⁴ | PRL 124, 211102 (2020) |
| Mg | 5.91×10⁻⁴ | 4.09×10⁻⁴ | same |
| Si | 4.41×10⁻⁴ | 3.29×10⁻⁴ | same |
| Fe | 2.22×10⁻⁴ (p/Fe ≈ 4500) | 2.19×10⁻⁴ | PRL 126, 041104 (2021) |

Published same-rigidity ratios (cross-checks) [S/D]: p/He 8.16 (1.92–2.15 GV), 5.47 @10.9 GV, 4.64 @50 GV; He/O 40.2 (2.15–2.40 GV), 29.0 @60 GV; C/O 1.04 → 0.94 @60 GV; Fe/O 0.0699 (2.65–2.97 GV) rising to 0.155 ± 0.006 constant above 80.5 GV [S]; Ne/O ≈ 0.16–0.17, Mg/O ≈ 0.19–0.21, Si/O ≈ 0.14–0.17.
URLs: https://ams02.space/fr/node/624 ; https://ams02.space/fr/node/617 ; https://ams02.space/fr/node/599 ; https://pos.sissa.it/395/129/

### 1b. Historical compilation at ~1 GeV/n — Mewaldt (1989), Si ≡ 1000 [S]
Simpson (1983) itself is paywalled. Mewaldt, "Elemental composition and energy spectra of galactic cosmic rays", NASA CR 1989, NTRS 19890019095, Table 1 (points to Simpson 1983 and Mewaldt 1983): H 3×10⁶, He 2.7±0.6×10⁵, C 6400±211, O 5930±107, Ne 993±26, Mg 1240±28, Si 1000, Fe 587±17 → relative to H [D]: He 0.090, C 2.1×10⁻³, O 2.0×10⁻³, Ne 3.3×10⁻⁴, Mg 4.1×10⁻⁴, Si 3.3×10⁻⁴, Fe 2.0×10⁻⁴. Footnote: uncertainties of widely separated charges "may be somewhat greater than indicated"; H given to one significant figure.

Uncertainty: AMS fluxes ±3–5 % systematic; the dominant uncertainty for a solar-minimum case is modulation (±10–20 % at 1 GeV/n for H vs A/Z=2 ratios [I]); at 10 GeV/n the ratios are modulation-independent.

## 2. Badhwar–O'Neill 2020 model
Slaba & Whitman, NASA/TP-2019-220419, https://ntrs.nasa.gov/api/citations/20200003201/downloads/20200003201.pdf ; Space Weather 18 (2020) e2020SW002456; software BON2020 v2.3 (MSC-26835-1).
Form [S, text-extracted]: LIS f_LIS(T) = j0 · β^δ · (T + m)^(−γ); diffusion κ/V_sw = β R k0/(φ V_sw)·[1 + (r/r0)²], V_sw = 400 km/s, r0 = 4 AU, k0 = 8.8×10²⁰ cm²/s; numerical steady-state Fokker–Planck from 100 AU to 1 AU (not the force-field closed form: BON φ is not interchangeable with neutron-monitor force-field φ); per-ion φ_Z(t) = [a_Z − b_Z ln F_ACE]²; calibration range φ 100–2000 MV; accuracy: 95 % of 27 646 data within ±15 %.
Table B1 (j0, γ, δ) for Z = 1–28 is reproduced in the agent transcript; e.g. Z=1: 9.35958×10⁻⁴, 2.80583, 2.12; Z=2: 5.31867×10⁻⁵, 2.78079, −2.04; Z=8: 1.78878×10⁻⁶, 2.69771, −1.95; Z=26: 1.91393×10⁻⁷, 2.61473, −2.68.
**CAVEAT [I]:** plugging Table B1 into the extracted eq. (1) gives O/H and Fe/H at 10 GeV/n 2.7× and 5.5× the AMS values and an absolute proton flux orders of magnitude off; the extracted form or its units is incomplete. Verify against the PDF before use.
Modulation potentials: BON convention φ = 428 MV "near solar minimum", 1050 MV "solar maximum" (NASA/TP-2003-210792); 481 MV for the 1977 minimum (Hesse-Withbroe 2025). Force-field φ, Usoskin/Oulu scale (Burger 2000 LIS), https://cosmicrays.oulu.fi/phi/Phi_mon.txt: Nov 1977 408 MV; Aug 1997 394; Dec 2009 255 (deepest modern minimum); Apr 2020 269; maxima Nov 2003 1281, Jun 1991 2016, Dec 2014 731, Oct 2024 1072, Nov 2025 1162. "The exact value of the modulation parameter depends on the reference LIS."

## 3. Contribution of species to free-space GCR dose equivalent
### 3a. Cucinotta et al., NASA/TP-2003-210792 (2003), Tables 4a–4c [S]
HZETRN, Badhwar–O'Neill 1992, near solar minimum φ = 428 MV, point dose equivalent (cSv/yr) in aluminium slab, by element. https://spaceradiation.larc.nasa.gov/nasapapers/2003/20030032352.pdf

| Z | 0 g/cm² | 5 g/cm² | 20 g/cm² |
|---|---|---|---|
| n | 0 | 0.65 | 2.00 |
| H | 9.37 | 19.33 | 24.24 |
| He | 4.11 | 18.08 | 19.69 |
| C | 4.03 | 3.47 | 1.72 |
| N | 1.73 | 1.48 | 0.83 |
| O | 11.90 | 9.28 | 4.02 |
| Ne | 4.26 | 3.20 | 1.43 |
| Mg | 10.63 | 7.44 | 2.95 |
| Si | 13.36 | 9.06 | 3.22 |
| S | 4.11 | 2.82 | 1.12 |
| Ca | 3.92 | 2.81 | 1.11 |
| Fe | 26.80 | 16.77 | 5.13 |
| Ni | ≈1.45 | ≈0.85 | 0.24 |
| Total | 120.11 | 113.88 | 76.64 |

Charge-group shares [D]: 0 g/cm²: H 7.8 %, He 3.4 %, Z=3–10 19.2 %, Z=11–20 34.7 %, Z=21–28 34.9 % (Fe 22.3 %, Z≥3 88.8 %); 5 g/cm²: 17.0 / 15.9 / 16.3 / 26.0 / 24.3 % (+0.6 % n); 20 g/cm²: 31.6 / 25.7 / 11.5 / 15.7 / 12.9 % (+2.6 % n). H and He rise with depth because of secondaries.

### 3b. Corroborating statements [S]
Durante & Cucinotta, Rev. Mod. Phys. 83 (2011) 1245: HZE particles "provide the main contribution to the equivalent dose in deep space"; Durante 2012: "iron alone provides approximately the same dose equivalent of the protons in deep space". NASA/JSC overview: GCR ≈ 85 % protons, 14 % He, 1 % heavier; behind 3 g/cm² Al "HZE particles account for most of the radiation risk". Simonsen et al. 2020 (GCR Simulator, OSTI 1631946), absorbed dose in female BFO behind 20 g/cm² Al, solar min, 134 mGy/yr: H 64.2 %, He 16.8 %, HZE 6.6 %, π/EM 11.6 %, n 0.8 % (neutrons ≈ 10 % of dose equivalent). Norbury, Slaba, Rusek (NTRS 20160006381): "Heavy ions dominate dose equivalent only for thin shielding; for realistic thick shielding, neutrons & light ions contribute significantly". MAARSS Monte Carlo: barrel share of total dose 56 % for protons rising to 83 % for the highest-Z nuclei.
Uncertainty: BON1992-based; modern models change Q-weighted shares by 10–20 % [I]; with the NASA Q the Fe share drops.

## 4. LET in water and quality factors
### 4a. Proton stopping power — NIST PSTAR, liquid water [S]
| T_p (MeV) | LET (keV/µm) | CSDA range (g/cm²) |
|---|---|---|
| 10 | 4.57 | 0.123 |
| 100 | 0.729 | 7.72 |
| 150 | 0.545 | 15.8 |
| 250 | 0.391 | 37.9 |
| 500 | 0.274 | 117 |
| 1000 | 0.221 | 325 |
| 2000 | 0.202 | 805 |
| 10000 | 0.213 | 4700 |
https://physics.nist.gov/PhysRefData/Star/Text/PSTAR.html

### 4b. Heavy ions at 1 GeV/n
Fe 1000 MeV/n: LET 150.4 keV/µm, range 26.8 cm water, β = 0.84 [S] (Chancellor et al., Radiat. Res. 185, 2016); NSRL measured 151.4 keV/µm [S]. Z²·LET_p(1 GeV) scaling [D]: He 0.88; C 7.96; O 14.1; Ne 22.1; Mg 31.8; Si 43.3; Fe 149.5 keV/µm (Fe within 0.6 % of published).

### 4c. Quality factors
ICRP 60 Q(L) (retained in ICRP 103/123) [S]: 1 for L < 10 keV/µm; 0.32 L − 2.2 for 10 ≤ L ≤ 100; 300/√L for L > 100 (unrestricted LET in water). Applied [D]: p 10 MeV → 1.0; p 1 GeV → 1.0; He, C 1 GeV/n → 1.0; O 1 GeV/n → 2.3; Fe 1 GeV/n → 24.5. ICRP 92 (2003) keeps Q(L) as operational function. NASA Q (NASA/TM-2012-217357, eqs. 9–10, Table 4) [S]: P(Z,E) = [1 − exp(−Z*²/(κβ²))]^m; Q_NASA = (1 − P) + 6.24 (Σ0/α_γ) P / LET; m = 3; κ = 550 (1000 for Z ≤ 4); Σ0/α_γ = 7000/6.24 (solid cancer), 1750/6.24 (leukaemia) µm² Gy; thindown E_TD = 0.2 MeV/u.

## 5. Published cutoff / bending power vs dose-equivalent reduction
### 5a. MAARSS NIAC Phase I (Westover et al., 12 Nov 2012), NTRS 20130000761 [S]
https://ntrs.nasa.gov/api/citations/20130000761/downloads/20130000761.pdf — analytical HZETRN, BON2010, ICRP 60 Q, dose equivalent in 24 cm water sphere, quasi-spherical field of inner radius 4 m. Zero-field reference (5.1 g/cm² Al): 737.4 mSv/yr (Table A.3); free-space CREME09 point DE 1320 mSv/yr, skin 921, BFO 521.
Proton cutoff energy at centre vs B×L (Table A.1, GeV): 1T×1m 0.038; 1T×5m 0.494; 1T×8m 0.915; 2T×4m 1.09; 4T×2m 1.27; 5T×2m 1.73; 2T×10m 3.03; 4T×5m 3.49; 5T×5m 4.56; 8T×5m 7.77; 10T×10m 18.4. Z>2 average cutoff (Table A.2) ≈ 0.25–0.45× the proton value at the same B×L.
Annual DE vs B×L (Table A.3, mSv/yr): 1T×1m 737; 1T×4m 701; 1T×8m 488 (−34 %); 2T×4m 422 (−43 %); 2T×5m 355; 2T×10m 175 (−76 %); 4T×5m 151 (−80 %); 5T×4m 145; 5T×5m 110 (−85 %); 8T×5m 56 (−92 %); 10T×10m 14 (−98 %). Infinite-cylinder variant (Table A.4): 1T×8m 389; 2T×5m 277; 4T×5m 114; 5T×5m 83. End-cap passive-only (Table 8.3): 0 g/cm² 108.9, 10 g/cm² 77.8, 20 g/cm² 60.0, 50 g/cm² 43.2 mSv/yr. "At approximately 3.5 Tm the 0 g/cm² case actually results in a lower dose equivalent value than the 5 g/cm² case" (secondaries). Monte Carlo (Geant, CREME2009, solar min): free-space annual DE skin/BFO/body 117.7/62.4/51.5 cSv; 1.8 cm Al hull alone cuts skin 35 %, BFO/body 30 %; 8 T·m solenoid → rigidity cutoff 5.6 GV (90°), proton KE cutoff 4.7 GeV; 8 T·m BFO 45.1 (total) / 30.8 (barrel) cSv/yr; 20 T·m: further 25 % barrel reduction but only ~5 % total (end-caps).
### 5b. Ambroglini, Battiston, Burger, Front. Oncol. 6:97 (2016) [S]
CREME2009 solar-min, BFO dose equivalent cSv/yr: habitat alone 35.6±1.8; ESA LTSC toroid 19 T·m 19.2±1.1; HTSC racetrack 4.9 T·m 26.7±1.1; 4 T·m double-helix 29.3±2.3; SR2S toroid 8 T·m 21.9 (off) → 16.7 (on); body dose remaining: 8 T·m 0.76, 11.5 T·m 0.63, 23 T·m 0.52 [D]; "100 Tm field accounts for about 70 % of the dose reduction"; secondaries from support structure dominate residual at low B·L. https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2016.00097/full
### 5c. Hesse-Withbroe & Arquilla, arXiv:2509.09051 (2025) [S]
BON, φ = 481 MV, HZETRN2020, free space 514 mSv/yr; solenoid: 1 T·m 477 (−7 %); 15 T·m (3T×5m) 246 (−52 %); 100 T·m (10T×10m) 188 (−63 %) vs ~80 (−84 %) in the 2014 model. Diminishing returns beyond ~20 T·m; magnetic beats passive only when required reduction > ~60 %. ESA ESTEC study: 4–5 T·m active+passive → 40 % GCR dose reduction. Simple relation [I]: R_c[GV] ≈ 0.3 B[T] L[m] for 90° turning; MAARSS's geometry-specific value for 8 T·m is 5.6 GV, so geometry factors matter by > 2×.
### 5d. Geomagnetic cutoff — DOSTEL on ISS (Caprotti et al. 2021, arXiv:2107.01672) [S]
Dorman fit N(R_c) = N0 [1 − exp(−α R_c^(−κ))]; 2014–2017 periods: α 5.08 → 3.04 GV^κ, κ ≈ 1.09–1.13. Fraction of zero-cutoff dose rate remaining [D]: 1 GV 0.95–0.99; 2 GV 0.76–0.90; 3 GV 0.60–0.77; 5 GV 0.41–0.56; 10 GV 0.22–0.31; 15 GV 0.15–0.21. Absorbed dose in silicon behind ISS shielding, not Q-weighted.

## Recommended reference set — "solar minimum, free space" [I unless marked]
1. Abundances by number at equal E/n (~1 GeV/n): He/H 0.11, C/H 3.2×10⁻³, O/H 3.0×10⁻³, Ne/H 4.8×10⁻⁴, Mg/H 5.8×10⁻⁴, Si/H 4.3×10⁻⁴, Fe/H 2.2×10⁻⁴ (±10 %, He ±15 %); ≥10 GeV/n: He 0.063, C 2.0×10⁻³, O 2.0×10⁻³, Ne 3.4×10⁻⁴, Mg 4.1×10⁻⁴, Si 3.3×10⁻⁴, Fe 2.2×10⁻⁴.
2. Spectral shapes: BON2020 software rather than hand-made spectra; if force-field, choose φ consistently with the LIS.
3. Modulation: BON scale 430–480 MV (1977 minimum, NASA worst case); Usoskin/Oulu scale ≈ 400 MV typical minimum, 255 MV extreme (Dec 2009); maxima ≈ 1050 (BON) / 1200–1300 MV (Oulu).
4. Dose-equivalent weights, free space, ICRP 60 Q [S/D]: H 7.8 %, He 3.4 %, Z=3–10 19 %, Z=11–20 35 %, Z=21–28 35 % (Fe 22 %); behind 5 g/cm² Al 17/16/16/26/24 %; behind 20 g/cm² Al 32/26/12/16/13 % (+2.6 % n). ±20 %.
5. LET / Q anchors: p 1 GeV 0.221 keV/µm (Q 1); p 10 MeV 4.57 (Q 1); Fe 1 GeV/n 150 keV/µm (Q 24.5); O 1 GeV/n 14.1 (Q 2.3).
6. Rigidity-cutoff sanity curve: MAARSS Tables A.1/A.3 pairs (proton cutoff ≈ 0.9 GeV → −34 %; ≈ 3.5 GeV → −80 %; ≈ 7.8 GeV → −92 %), heavy ions cut at ~0.25–0.45× the proton energy per nucleon at the same B×L.

Not obtained: Simpson 1983 table (paywalled); Durante & Cucinotta 2011 per-Z figure values; Voyager/PAMELA numeric ratios; Q-weighted LEO dose-equivalent vs cutoff table; MAARSS Tables 6.3–6.5 (images); BON2020 eq. (1) exact form.
