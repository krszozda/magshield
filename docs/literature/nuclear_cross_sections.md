# Nuclear inelastic cross sections for the attenuation model (retrieved 2026-11-25)

Inputs for a nuclear-attenuation (mean-free-path) model of primary protons and heavier GCR ions in
polyethylene (CH₂), water, aluminium and coil-pack metals (Cu, Fe/steel, Nb/Ti, REBCO ≈ Cu + Hastelloy ≈ Ni).
[S] = stated by the cited source as printed, [D] = derived here from source numbers, [I] = inference.
Raw excerpts of every source are in `sources_txt/` (file names given per section). Access date for all URLs: 2026-11-25.

## 1. Scope

- Proton–nucleus **inelastic (reaction, "nonelastic") cross sections** σ_R ≡ σ_tot − σ_el for H, C, O, Al, Fe, Ni, Cu, 20 MeV–10 GeV:
  the Letaw–Silberberg–Tsao (1983) formula and the Tripathi–Cucinotta–Wilson (1996/1999) universal parameterisation,
  with measured points from EXFOR entries (Menet 1971, Kirkby & Link 1966, Carlson 1975, Renberg 1972, Schwaller 1979,
  Auce 2005, Jaros 1978, Dietrich 2002) for pytest.
- Proton–proton inelastic cross section from the PDG 2022/2024 hadronic data files (total and elastic compilations).
- Nucleus–nucleus reaction cross sections (Bradt–Peters geometric form with fitted constants; Tripathi; measured
  C+C, He+C, N/O/Ne/Mg + C/Al/Cu, Fe + C/Cu/CH₂/Al, Si + C/Al/CH₂).
- Nuclear interaction lengths λ_I (g/cm²) from PDG for a sanity check.

Conventions: energies are **kinetic** energies in the laboratory frame, per nucleon for ions (A MeV). 1 b = 1000 mb = 10⁻²⁴ cm².
Mean free path λ = A_molar / (N_A Σ σ) in g/cm² [D].

## 2. Formulas (verbatim, with constants and validity)

### 2.1 Letaw, Silberberg & Tsao (1983), ApJS 51, 271–276

The original paper could **not** be read in full: ADS (`articles.adsabs.harvard.edu`) returned HTTP 500/empty for the scan and
the PDF on 2026-11-25, NTRS 19830041529 has no download, and only page 271 (abstract + introduction) is in the Wayback Machine
(OCR in `sources_txt/letaw1983_p271_ocr.txt`). The formula is therefore taken from three independent secondary quotations that
agree with each other (`sources_txt/letaw1983_formula_quotations.txt`):

- Kumar, Maji, Gupta & Kumar, arXiv:2602.21192 (24 Feb 2026), eqs. (2)–(4) [S]:

      σ(h.e.) = 45 A^0.7 [1 + 0.016 sin(5.3 − 2.63 ln A)]        (mb, A = target mass number)
      σ(E)    = σ(h.e.) · f(E)
      f(E)    = 1 − 0.62 exp(−E/200) sin(10.9 E^−0.28)           (E = proton kinetic energy in MeV)

- Wilson, Townsend, Buck et al., NASA TM-4053 (1988), eq. (3.4): "Letaw et al. assume the energy dependence for all nuclei to be
  the same and approximated by f(E) = 1 − 0.62 exp(−E/200) sin(10.9 E^−0.28) … where the nucleon kinetic energy is in units of
  MeV" [S] (the exponent −0.28 is garbled in the OCR of the scanned report: "s i n ( 1 0 . 9 ~ - ~ . ~ ~ )", but the arXiv and
  Moskalenko quotations print it). TM-4053 also states: "Equation (3.1) reproduces the Bobchenko data to within 2 percent (ref. 8)" [S].
- Moskalenko, Strong, Ormes & Potgieter, ApJ 565, 280 (2002), arXiv:astro-ph/0106567, eq. (B3) [S]: σ_pA^inel = 45 A^0.7 δ(T_p)
  [1 + 0.016 sin(5.3 − 2.63 ln A)] × {1 − 0.62 e^(−T_p/0.2) sin(10.9 (10³ T_p)^−0.28) for T_p ≤ 3 GeV; 1 for T_p > 3 GeV},
  with δ = 1 + 0.75 exp(−T_p/0.075) for beryllium and 1 otherwise (T_p in GeV; the δ factor and the 3 GeV cut are GALPROP's
  additions, not Letaw's).

Validity and accuracy as stated by Letaw et al. themselves on p. 271 [S, OCR]: "The formula is valid with a varying degree of
accuracy down to proton energies of 10 MeV. At high energies (> 2 GeV) the formula reproduces experimental data to within reported
errors (~2%)"; "at energies down to 100 MeV the data are reproduced by our formula to better than 10%, while down to 10 MeV it is
accurate only within a factor of 2"; "Our fit at high energy is based on a condensation of data from Bobchenko et al. (1979) in the
energy range 5–9 GeV"; the formula is for "protons on nuclei with charge greater than 1" (i.e. **not** for hydrogen). The
high-energy A^0.7 fit replaces a kA^(2/3) fit with k = 50.7 "(corresponding to a nucleon radius of 1.27 × 10⁻¹³ cm)" [S].
arXiv:2602.21192 adds that the formula "fails to accurately predict cross sections below the Coulomb barrier and for heavier nuclei
and low-energy region" and that it can go negative at low energy for light nuclei [S].

High-energy limits [D] (A = natural molar masses): C 252.5 mb, O 308.8, Al 453.4, Fe 761.9, Ni 788.0, Cu 831.1 mb.

### 2.2 Tripathi, Cucinotta & Wilson — "Universal parameterization of absorption cross sections"

Sources: NASA TP-3621 (January 1997; journal version NIM B 117, 347 (1996)), NTRS 19970011098,
`sources_txt/tripathi1997_tp3621.txt` (pdftotext + tesseract OCR of the equations page); NASA/TP-1999-209726 (December 1999,
"Light systems"; journal version NIM B 155, 349 (1999)), NTRS 20000004258, `sources_txt/tripathi1999_tp209726.txt`;
cross-checked against the implementation description in Luoni et al. 2021 (arXiv:2105.11981, §3.4),
`sources_txt/luoni2021_crosssection_models.txt`. Both NASA PDFs are scans; equation constants below are as read from the OCR
and confirmed by Luoni's rendering unless flagged.

Definition [S]: σ_R = σ_T − σ_el (TP-3621 eq. 1). Validity [S]: "valid for the entire energy range from a few AMeV to a few AGeV";
"treats proton-nucleus collision as a special case of nucleus-nucleus collision, where the projectile has charge and mass number of
one"; "more accurate than earlier reported empirical models (ref. 10 = Townsend & Wilson 1986), which were accurate above 100 AMeV
but showed large errors up to 25 percent at lower energies".

TP-3621 ("Tripathi96"), E = kinetic energy in A MeV, E_cm = colliding-system c.m. energy in MeV, r₀ = 1.1 fm [S]:

    σ_R = π r₀² (A_p^{1/3} + A_T^{1/3} + δ_E)² (1 − B/E_cm)                                      (3)
    B   = 1.44 Z_p Z_T / R                                                                        (4)
    R   = r_p + r_T + 1.2 (A_p^{1/3} + A_T^{1/3}) / E_cm^{1/3}                                    (5)  [the "1.2" is read from OCR "12(4p + Ay }"; TP-209726 OCR: "R = rp + r T + E13 cm"]
    r_i = 1.29 r_rms,i          (i = P, T; equivalent hard-sphere radius from the rms radius)       (6)
    δ_E = 1.85 S + 0.16 S / E_cm^{1/3} − C_E + 0.91 (A_T − 2 Z_T) Z_p / (A_T A_p)                   (7)
    S   = A_p^{1/3} A_T^{1/3} / (A_p^{1/3} + A_T^{1/3})        (mass-asymmetry term)               (8)
    C_E = D [1 − exp(−E/40)] − 0.292 exp(−E/792) cos(0.229 E^{0.453})                             (9)
    D   = 1.75 (ρ_Ap + ρ_AT) / (ρ_AC + ρ_AC)     (densities in the hard-sphere model, scaled to ¹²C+¹²C)   (10)
    D   = 2.05  for proton–nucleus (single constant, "because there is not much compression effect")       [S]
    D   = 2.77 − 8.0×10⁻³ A_T + 1.8×10⁻⁵ A_T² − 0.8 / {1 + exp[(250 − E)/75]}   for alpha–nucleus          (11)
    D/3 for lithium projectiles [S]

"There are no adjustable parameters in the model except that, for proton-nucleus collisions, this method of calculating the Coulomb
interaction barrier underestimates its value for the very light closed-shell nuclei of alpha and carbon … Consequently, for these
two cases, the Coulomb barrier should be increased by a factor of 27 and 3.5, respectively, for a better fit." [S]
Note: Luoni et al. print C_E with "(1 + exp(−E/T₁))"; the TP-3621 text reads "D[1 − exp(−E/40)]" and TP-209726 reads
"D[1 − exp(−E/T₁)]" — the minus sign is the original [S]. In TP-3621 T₁ = 40 is written out explicitly.

Data used by TP-3621 for the proton figures (p + ⁹Be, ¹²C, ²⁷Al, ⁵⁶Fe) [S]: "references 15 and 23" = Bauhoff, W.: Tables of Reaction
and Total Cross Sections for Proton-Nucleus Scattering Below 1 GeV, At. Data & Nucl. Data Tables 35, 429–447 (1986) and Jaros et al.,
PRC 18, 2273 (1978). The TP contains plots only, no numerical data tables.

NASA/TP-1999-209726 ("Tripathi99", light systems, A ≤ 4 for projectile or target) [S]:

    σ_R = π r₀² (A_p^{1/3} + A_T^{1/3} + δ_E)² (1 − R_c B/E_cm) X_m                               (3)
    C_E = D [1 − exp(−E/T₁)] − 0.292 exp(−E/792) cos(0.229 E^{0.453})                             (9)
    X_m = 1 − X₁ exp(−E/(X₁ S_L))                                                                  (14)
    X₁  = 2.83 − 3.1×10⁻² A_T + 1.7×10⁻⁴ A_T²     (X₁ = 5.2 for n + ⁴He)                           (15)
    S_L = 1.2 + 1.6 [1 − exp(−E/15)]                                                               (16)
    n(p) + X:  T₁ = 18 (23),  D = 1.85 + 0.16 / {1 + exp[(500 − E)/200]}                           (10)
    d + X:     T₁ = 23,       D = 1.65 + 0.1 / {1 + exp[(500 − E)/200]}      [second constant OCR "0," — Luoni Table 1 for ²H+⁴He gives 1.65 + 0.22/…] (11)
    ³He + X:   T₁ = 40,       D = 1.55                                                             (12)
    ⁴He + X:   D = 2.77 − 8.0×10⁻³ A_T + 1.8×10⁻⁵ A_T² − 0.8 / {1 + exp[(250 − E)/G]}, T₁ and G from its Table 1  (13)
    R_c (system-dependent Coulomb multiplier) from its Table 2; for medium/heavy systems T₁ = 40 "gave very good results" [S].

Luoni et al. (2021) note that PHITS uses X_m = 1 for all charged projectiles because it reproduces the published Tripathi99 curves and
the data better, and list the PHITS T₁/D values: ¹H+³He 58/1.70, ¹H+⁴He 40/2.05, ¹H+⁶Li 40/2.05, ¹H+⁷Li 37/2.15, ¹H+(A_T>7) 40/2.05
[S]. Geant4 and PHITS treat the lighter partner as the projectile; Geant4 uses r_i = 1.29 × 0.6 × 1.36 A_i^{1/3}/r₀ fm instead of
1.29 r_rms (Luoni eq. 19) [S]. The r_rms values needed for eq. (6) were not retrieved here (Tripathi refers to his ref. 7 for the
radius routine; Luoni uses de Vries et al. 1987 for Z ≤ 26 and r_rms = 0.84 A^{1/3} + 0.55 fm for Z > 26 [S]).

### 2.3 Other proton–nucleus fits seen (for reference only)

Shen et al. (1991), as quoted in arXiv:2602.21192 eqs. (5)–(8) [S]: σ_p = 42.6 A^0.701 f_p(A) g_p(E) h_p(A,E), f_p = 1 + 0.0144
sin(3.63 − 2.82 ln A), g_p = 1 − 0.67 exp(−E/150) sin(12 E^−0.289), h_p = 1/[1 + (0.018 A² − 1.15 A) E⁻²] — "caution is needed … for
lighter nuclei (A < 64) … where the h_p term can cause the cross section to become negative".
NASA TM-4053 eq. (3.2)–(3.3) (Wilson et al. 1988) [S, OCR partly garbled]: σ = 45 A^0.7 (1 − 0.018 sin θ_A), θ_A = 2.94 ln A + 0.63
sin[3.92 ln A − 2.329] − 0.176, "fits the Bobchenko data to within the 1.2-percent difference".

## 3. Measured proton–nucleus reaction cross sections (for pytest)

All values are EXFOR compilations of the original tables (plain-text entries from the IAEA master repository
`https://www-nds.iaea.org/nrdc/exfor-master/entry/<x>/<xNNNN>.txt`, copied verbatim to `sources_txt/exfor_*.txt`). Quantity is
(P,NON) = nonelastic/reaction cross section unless stated. Energies as listed (incident proton kinetic energy, MeV).

| projectile → target | E (MeV) | σ_R (mb) | uncertainty | source (EXFOR entry; method/status) |
|---|---|---|---|---|
| p → ¹²C | 30.0 / 40.0 / 49.5 / 60.8 | 447 / 371 / 345 / 310 | ±20 / 11 / 13 / 13 | Menet et al., PRC 4, 1114 (1971); O0081, Tables II–V |
| p → ¹²C | 81 / 100 / 119 / 141 / 158 / 180 | 279 / 275 / 237 / 222 / 212 / 211 | stat ±10 / 21 / 7 / 5 / 4 / 3, syst 1 % | Auce et al., PRC 71, 064606 (2005); D0356, Table 1 |
| p → ¹²C | 99.1 | 245 | 1.8 % (authors) | Kirkby & Link, Can. J. Phys. 44, 1847 (1966); O0340 |
| p → C (nat) | 231 / 345 / 464 / 552 | 215.2 / 218.8 / 228.5 / 229.2 | ±5.4 / 5.1 / 5.1 / 5.4 | Renberg et al., Nucl. Phys. A183, 81 (1972); O0213.003 (rows with 0 g/cm² Cu absorber; second row per energy with absorber: 218 / 219.5 / 231.7 / 232.8) |
| p → C (nat) | 540 / 812 / 1101 / 1386 / 1669 / 2665 / 3508 | 239 / 261 / 274 / 275 / 268 / 270 / 272 | ±8.15 (7.37 at 1386) | Dietrich et al., J. Nucl. Sci. Technol. Suppl. 2, 269 (2002), BNL/AGS E943; C1232.003 — **digitised from Fig. 2, status PRELM** |
| ¹²C → p (inverse kinematics) | 870 / 2100 A MeV | 262 / 269 | ±13.5 / 14 (syst 5 %) | Jaros et al., PRC 18, 2273 (1978); O0744 (1-H-1(6-C-12,NON)) |
| ¹²C → p | 3660 A MeV | 250 | ±2 | Bobchenko et al., Yad. Fiz. 30, 1553 (1979), as quoted for the monitor reaction in EXFOR A0661 (Korejwo et al. 2000) |
| p → ¹⁶O | 18.8–47.7 (74 points) | 531 (18.8) … 524 (20.9) … 490 (31.1) … 453 (40.2) … 418 (47.7) | ±12–21 | Carlson et al., PRC 12, 1167 (1975); O0330, Table I |
| p → O (from H₂O − 2 H, CALC) | 231 / 345 / 464 / 552 | 295 / 282 / 288 / 290 | ±12 / 14 / 15 / 15 | Renberg 1972; O0213.013 (water target 295/284/296/304 ± 12–13 mb) |
| p → ²⁷Al | 40.0 / 60.8 | 645 / 499 | ±35 / 27 | Menet 1971; O0081 |
| p → ²⁷Al | 99.7 | 430 | 1.8 % | Kirkby & Link 1966; O0340 |
| p → ²⁷Al | 234 / 348 / 466 / 554 | 400.8 / 401.8 / 421.4 / 424.8 | ±7.1 / 7.0 / 8.2 / 8.0 | Renberg 1972; O0213.004 |
| p → ²⁷Al | 527 / 793 / 1075 / 1364 / 1655 / 2645 / 3457 | 425 / 466 / 472 / 481 / 476 / 476 / 481 | ±11.5–14.6 | Dietrich 2002 (E943); C1232.004 (digitised, PRELM) |
| p → ⁵⁶Fe | 40.0 / 60.8 | 991 / 899 | ±43 / 32 | Menet 1971; O0081 |
| p → Fe (nat) | 98.7 | 747 | 1.8 % | Kirkby & Link 1966; O0340 |
| p → Fe (nat) | 230 / 345 / 463 / 552 | 683 / 678 / 701 / 702 | ±12 / 11 / 13 / 12 | Renberg 1972; O0213.005 |
| p → ⁵⁸Ni | 30.0 / 40.0 / 49.5 / 60.8 | 1011 / 955 / 856 / 807 | ±30 / 34 / 29 / 25 | Menet 1971; O0081 |
| p → ⁵⁸Ni | 81 | 846 | ±34 stat, 2 % syst | Auce 2005; D0356 |
| p → Ni (nat) | 98.5 | 771 | 1.8 % | Kirkby & Link 1966; O0340 |
| p → Cu (nat) | 99 | 835 | 1.8 % | Kirkby & Link 1966; O0340 |
| p → Cu (nat) | 225 / 340 / 459 / 548 | 761 / 751 / 775 / 777 | ±17 | Renberg 1972; O0213.006 |
| p → Cu (nat) | 535 / 804 / 1090 / 1384 / 1679 / 2683 / 3560 | 791 / 841 / 863 / 862 / 862 / 867 / 862 | ±24–27 | Dietrich 2002 (E943); C1232.005 (digitised, PRELM) |
| p → Pb (nat), W (nat) | 534–3512 | Pb 1700–1860; W 1610–1770 | ±47–58 | Dietrich 2002; C1232.006/.007 (for A-scaling tests only) |

Also in EXFOR O0213: ⁹Be, Ge, Sn, Pb, NaI and CH₂ (polyethylene 247/240/222/216 ± 7 mb at 552/464/343/231 MeV, from which the
authors derive p+H nonelastic 7/4/1/−1 ± 4 mb — consistent with the pp values of §4) [S]. Renberg et al. also measured with
Cu absorbers in the detector ("MISC" column); both rows are printed in the raw file.

Comparison with the Letaw formula [D] (`σ_Letaw` from §2.1 with natural A): p+C 231 MeV 218 vs 215 ± 5 measured; 552 MeV 243 vs
229 ± 5 (+6 %); 1.1 GeV 252 vs 274 ± 8 (−8 %, digitised data); 3.5 GeV 252.5 vs 272 ± 8 and 250 ± 2 (Bobchenko). p+Al 234 MeV 392 vs
401 ± 7; 554 MeV 437 vs 425 ± 8; 1.08 GeV 452 vs 472 ± 12. p+Fe 230 MeV 659 vs 683 ± 12; 552 MeV 733 vs 702 ± 12 (+4 %). p+Cu 225 MeV
717 vs 761 ± 17 (−6 %); 548 MeV 799 vs 777 ± 17; 1.09 GeV 829 vs 863 ± 25. Low energy: p+C 30 MeV 370 vs 447 ± 20 (−17 %); 60.8 MeV
288 vs 310 ± 13; p+Ni 60.8 MeV 898 vs 807 ± 25 (+11 %) — consistent with Letaw's own "<10 % down to 100 MeV, factor 2 down to 10 MeV".
Suggested pytest tolerances: 10 % for 100 MeV–10 GeV against the Renberg/Dietrich/Jaros points; 25 % for 30–100 MeV.

Not obtained: Bauhoff (1986) and Carlson (1996, ADNDT 63, 93) compilations (Elsevier, not open); Bobchenko et al. (1979) original
table (not in EXFOR; only the 12C+p monitor value above); Zeitlin et al. 1997 (PRC 56, Fe fragmentation) — eScholarship and OSTI
returned HTML shells.

## 4. Proton–proton inelastic cross section

Source: PDG hadronic cross-section data files, `https://pdg.lbl.gov/2022/hadronic-xsections/rpp2022-pp_total.dat` and
`rpp2022-pp_elastic.dat` (the 2024 page links to these files; copied in full to `sources_txt/pdg_rpp2022_pp_total.dat`,
`pdg_rpp2022_pp_elastic.dat`; 289 and 154 points; columns: PLAB (GeV/c), σ (mb), stat. errors, syst. errors (%), reference) [S].
σ_inel = σ_tot − σ_el [D], using the nearest measured points (T from p_lab with m_p = 938.272 MeV [S, PDG 2024 listing]):

| T_p (GeV) | p_lab (GeV/c) | σ_tot (mb) [ref] | σ_el (mb) [ref] | σ_inel (mb) [D] |
|---|---|---|---|---|
| 0.27 | 0.757 | 23.85 ± 0.10 [Schwaller 72] | ≈ σ_tot (no elastic point; Renberg CH₂−C gives −1 ± 4 at 231 MeV) | ≈ 0 |
| 0.41 | 0.963 | 26.3 ± 0.1 [Schwaller 72] | 24.0 ± 1.0 [Focardi 65, 0.979] | 2.3 ± 1.0 |
| 0.50 | 1.093 | 31.25 ± 0.34 [Schwaller 79] | 25.8 ± 0.5 [Shimizu 82B, 1.111] | 5.4 ± 0.6 |
| 0.60 | 1.215 | 39.0 ± 0.5 [Shimizu 82B] | 25.3 ± 0.5 [Shimizu 82B] | 13.7 ± 0.7 |
| 0.77 | 1.424 | 46.0 ± 0.6 [Shimizu 82B] | 24.3 ± 0.6 [Shimizu 82B] | 21.7 ± 0.8 |
| 0.99 | 1.687 | 48.0 ± 0.6 [Shimizu 82B] | 24.7 ± 0.5 [Shimizu 82B] | 23.3 ± 0.8 |
| 1.26 | 1.990 | 47.0 ± 0.6 [Shimizu 82B] | 22.1 ± 0.5 [Shimizu 82B] | 24.9 ± 0.8 |
| 2.02 | 2.82 | 45.01 ± 0.04 [Bugg 66] | 19.21 ± 0.48 [Fickinger 62, 2.806] | 25.8 ± 0.5 |
| 2.85 | 3.67 | 42.1 ± 1.2 [Hart 62] | 15.32 ± 0.76 [Smith 61] | 26.8 ± 1.4 |
| 4.66 | 5.52 | 40.88 ± 0.04 [Bugg 66] | 11.99 ± 0.25 [Alexander 67] | 28.9 ± 0.3 |
| 9.1 | 10.01 | 41.1 ± 1.7 [Almeida 68]; 39.9 ± 0.6 [Galbraith 65, 10.0] | 10.2 ± 0.6 [Almeida 68] | 30.9 ± 1.8 (29.7 with Galbraith) |

Independent checks: Jaros et al. 1978 (EXFOR O0744) σ_tot(pp) = 47.94 ± 0.26 mb at 0.87 GeV/n and 45.54 ± 0.25 mb at 2.1 GeV/n [S];
Schwaller et al. 1979 (EXFOR O0561.002) pp total 24.2 (179 MeV) → 34.8 ± 0.4 mb (555 MeV) [S].
Pion-production thresholds [D] with PDG 2024 masses (m_p = 938.27208816, m_n = 939.56542052, m_π± = 139.57039, m_π0 = 134.9768 MeV
[S], `sources_txt/pdg2024_masses.txt`): T_th(pp→ppπ⁰) = 279.7 MeV, T_th(pp→dπ⁺) = 287.5 MeV, T_th(pp→pnπ⁺) = 292.3 MeV, i.e. σ_inel(pp)
= 0 below ≈ 280 MeV and the "≈ 290 MeV" threshold in the task statement is the pnπ⁺ channel. A simple table interpolation of the
σ_inel column (0 below 0.28 GeV, rising to ≈ 23 mb at 1 GeV, ≈ 30 mb at 10 GeV) is adequate for the hydrogen content of CH₂/H₂O.
The Letaw formula must not be used for A = 1 (stated for Z > 1).

## 5. Nucleus–nucleus reaction cross sections

### 5.1 Bradt–Peters geometric form and fitted constants

Form (Bradt & Peters, Phys. Rev. 77, 54 (1950)), as printed in the sources:

- Geant4 Physics Reference Manual, "Nucleus-nucleus cross sections" [S]: "A first simple expression was proposed in [BP50]:
  σ_{1,2} = π(R₁ + R₂ − c)², where R₁ and R₂ are the radii of the two interacting nuclei (R = r₀ A^{1/3}), r₀ ≃ 1.36 fm, and
  c ∼ 0–1.5 fm, depending on a projectile energy."
- Luoni et al. 2021 eq. (2) [S]: σ_R = π r₀² (A_p^{1/3} + A_T^{1/3} + δ)², "r₀ is the nucleon radius and δ is the overlap transparency
  parameter"; "Most of the nuclear reaction cross-section semi-empirical parameterizations are based on the geometrical Bradt-Peters
  approach".
- Westfall et al. 1979 (⁵⁶Fe at 1.88 GeV/n, LBL report = PRC 19, 1309; `sources_txt/westfall1979_fe56_fragmentation.txt`) [S]:
  "For σ_ΔZ≥1 and for all targets other than hydrogen, the best fit parameters were **r₀ = 1.35 ± 0.02 fm and b = 0.83 ± 0.12** with a
  χ² of 20 for 7 degrees of freedom. Similarly, for σ_ΔM≥1, the best fit parameters were **r₀ = 1.47 ± 0.04 fm and b = 1.12 ± 0.16** with a
  χ² of 16." (Bradt–Peters form σ = π r₀² (A_p^{1/3} + A_T^{1/3} − b)², "using an effective A of 0.089 for the hydrogen target".)
  → **this is the r₀ = 1.35 fm, b = 0.83 pair the task asked about; it is a fit to Fe charge-changing cross sections, and the
  mass-changing (= reaction) fit is r₀ = 1.47 fm, b = 1.12.**
- Zeitlin et al. 2011 (PRC 83, 034909; ¹⁴N, ¹⁶O, ²⁰Ne, ²⁴Mg at 290–1000 A MeV on C…Pb) [S]: "σ_cc = 10 π r₀² (A_t^{1/3} + A_p^{1/3} − b)²
  [mb, r₀ in fm] … Tuning the parameters to values of **b = 0.938 and r₀ = 1.375 fm** yields results that … agree with the data to
  better than 0.3 %" (energy-independent; standard deviation of the ratio 0.041; "for the 600 MeV/nucleon ²⁰Ne data reported earlier,
  we found good agreement … for b = 0.86 and r₀ = 1.34 fm").
- Giorgini 2008 (Fe, Si, C beams 0.3–10 A GeV on CH₂, CR39, Al) [S]: σ_tot = π r₀² (A_P^{1/3} + A_T^{1/3} − b₀)² with **r₀ = 1.31 fm,
  b₀ = 1.0** (plus an electromagnetic-dissociation contribution for the plotted curves), A_CH₂ = 4.7 (average nuclear mass per atom).
- NASA TP-3324 (John, Townsend, Wilson, Tripathi 1993; `sources_txt/john1993_tp3324_bradt_peters.txt`) [S]: in the geometric limit
  σ_abs = π r₀² (A_p^{1/3} + A_T^{1/3})², "r₀ = 1.25 fm" for A > 16 (1.20 fm for 7 ≤ A ≤ 16, 0.56 fm for A = 4), with an
  energy-dependent effective radius and Coulomb correction; "Figures 27–30 … the agreement is good for the heavier as well as for the
  proton projectiles."

Evaluations [D] (mb): Fe+C: Westfall-cc 1599, Westfall-mass 1694, Zeitlin 1592, Giorgini 1411; Fe+Al: 2058 / 2210 / 2059 / 1830;
Fe+Cu: 2794 / 3043 / 2809 / 2504; C+C: 805 / 812 / 787 / 691; He+C: 532 / 516 / 513 / 446. Charge-changing fits (Westfall-cc, Zeitlin)
reproduce the reaction cross section of §5.2 to ≈ 5–10 % for A_p ≥ 12; the mass-changing fit (1.47/1.12) is the one to use for
"any nuclear interaction".

### 5.2 Measured nucleus–nucleus points

| system | E (A MeV) | σ (mb) | quantity | source |
|---|---|---|---|---|
| ¹²C + C | 870 / 2100 | 939 ± 49 / 888 ± 50 (syst 5 %) | σ_inel (nonelastic) | Jaros 1978, EXFOR O0744 (12C(12C,NON)); σ_tot 1256 ± 54 / 1347 ± 53 |
| ⁴He + C | 870 / 2100 | 516 ± 5 (also 542 ± 16) / 523 ± 5 (547 ± 3) | σ_inel | Jaros 1978, O0744 |
| ²H + C | 870 / 2100 | 411 ± 21 / 422 (431 ± 3.5) | σ_inel | Jaros 1978, O0744 |
| ⁴He + p | 870 / 2100 | 120 ± 6 / 111 ± 6 | σ_inel | Jaros 1978, O0744 |
| ¹⁴N + C / Al / Cu | 290 | 750 ± 14 / 1190 ± 31 / 1794 ± 64 | σ_cc (charge-changing) | Zeitlin 2011, Table III |
| ¹⁴N + C / Al / Cu | 400 | 795 ± 19 / 1170 ± 36 / 1784 ± 45 | σ_cc | Zeitlin 2011 |
| ¹⁶O + C / Al / Cu | 290 | 863 ± 20 / 1219 ± 41 / 1798 ± 60 | σ_cc | Zeitlin 2011 |
| ¹⁶O + C / Al / Cu | 400 | 842 ± 22 / 1186 ± 27 / 1772 ± 51 | σ_cc | Zeitlin 2011 |
| ¹⁶O + C / Al / Cu | 600 | 902 ± 28 / 1206 ± 29 / 1892 ± 40 | σ_cc | Zeitlin 2011 |
| ¹⁶O + C / Al / Cu | 1000 | 856 ± 26 / 1260 ± 19 / 1864 ± 40 | σ_cc | Zeitlin 2011 |
| ²⁰Ne + C / Al / Cu | 400 | 1034 ± 21 / 1438 ± 26 / 2140 ± 47 | σ_cc | Zeitlin 2011 |
| ²⁰Ne + C / Al / Cu | 600 | 986 ± 14 / 1349 ± 30 / 1993 ± 35 | σ_cc | Zeitlin 2011 |
| ²⁴Mg + C / Al / Cu | 400 | 1028 ± 18 / 1480 ± 38 / 2244 ± 79 | σ_cc | Zeitlin 2011 |
| N, O, Ne, Mg + C (Webber, Kish & Schrier 1990, PRC 41, 520 as re-tabulated by Zeitlin 2011 Table IV) | 516 / 441 / 491 / 903 / 468 / 599 / 309 | N 796 ± 8; O 794 ± 8 / 823 ± 8 / 813 ± 8; Ne 951 ± 10 / 980 ± 10; Mg 1097 ± 11 | σ_cc | Zeitlin 2011 Table IV, "Ref. [18]" = Webber et al. |
| N, O, Ne, Mg + H (Webber 1990 via Zeitlin Table IV) | 516 / 441 / 491 / 903 / 468 / 599 / 309 | N 227 ± 6; O 232 / 247 / 248 ± 6; Ne 298 ± 7 / 319 ± 8; Mg 310 ± 8 | σ_cc | same |
| ⁵⁶Fe + C / Cu / H | 1880 (minus 0.14 / 0.60 GeV/n target energy loss) | 1560 ± 50 / 2710 ± 70 / 680 ± 40 | σ_ΔZ≥1 | Westfall 1979, Table IV |
| ⁵⁶Fe + C / Cu / H | 1880 | 1660 ± 60 / 2940 ± 100 / 750 ± 50 | σ_ΔM≥1 (mass-changing ≈ reaction) | Westfall 1979, Table IV (also Li 1430, Be 1670, S 2220, Ag 3710, Ta 4970, Pb 5100, U 5920) |
| ⁵⁶Fe + CH₂ | 300 / 410 / 1000 / 3000 / 5000 / 10000 | 949 ± 61 / 948 ± 54 / 1105 ± 60 / 904 ± 140 / 1041 ± 130 / 1147 ± 97 | σ_tot (total charge-changing) | Giorgini 2008, Table 1 (A_T = 4.7 per atom) |
| ⁵⁶Fe + Al | 300 / 410 / 1000 | 2008 ± 144 / 1950 ± 126 / 1870 ± 131 | σ_tot (cc) | Giorgini 2008, Table 1 |
| ²⁸Si + CH₂ / C / Al / H | 1000 | 694 ± 70 / 1117 ± 62 / 1397 ± 138 / 483 ± 76 | σ_tot (cc) | Giorgini 2008, Table 2 (also Al 1533 ± 133 at 3000, CH₂ 757 ± 168 at 5000) |
| ¹²C + CH₂ / Al | 290 | 460 ± 53 / 1155 ± 108 | σ_tot (cc) | Giorgini 2008, Table 2 |

Caveat on quantities: charge-changing σ_cc excludes neutron-removal channels and is therefore smaller than σ_R; Westfall's Fe data
show σ_ΔM≥1/σ_ΔZ≥1 = 1.06 (C) to 1.18 (U) [D]. Jaros's (NON) values are true nonelastic cross sections. The Giorgini values are
energy-independent within errors ("The total cross sections are almost energy independent" [S]).

### 5.3 Tripathi for nucleus–nucleus
Use §2.2 with D from eq. (10) (densities in the hard-sphere model) for A_p ≥ 5, eq. (11)/(13) for alphas, D/3 for Li; Luoni et al.
report Tripathi96 "tends to overestimate the data at high energies, Tripathi99 underestimates the data at low and mid energies"
and that none of the parameterisations is symmetric under projectile–target exchange because of the neutron-excess term [S].

## 6. Nuclear interaction lengths (sanity check)

PDG "Atomic and Nuclear Properties of Materials" (pdg.lbl.gov/2024/AtomicNuclearProperties; `sources_txt/pdg2024_atomic_nuclear_properties.txt`).
Definition [S]: "Nuclear collision and interaction cross sections based on Glauber model are calculated using code by Sergei
Striganov (FNAL). Table entries are for 200 GeV/c neutrons. Cross sections are reasonably independent of momentum over this region";
"For compounds and mixtures, Bragg addition (mass fraction weighted sum) is used to calculate … the reciprocals of … nuclear
collison length, and nuclear interaction length." λ_T uses σ_total, λ_I uses σ_inelastic (table headers "Nucl. coll. length λ_T",
"Nucl. inter. length λ_I").

| material | ρ (g/cm³) | λ_T (g/cm²) | **λ_I (g/cm²)** | λ_I (cm) | [D] λ from measured σ_R at 0.5–1 GeV |
|---|---|---|---|---|---|
| H₂ (gas) | 8.376E-05 | 42.8 | 52.0 | — | 72.8 (σ_pp,inel = 23 mb at 1 GeV; 200 GeV σ_inel is larger) |
| C (amorphous, 2.0) | 2.000 | 59.2 | 85.8 | 42.90 | 72.8 (274 mb, Dietrich 1.1 GeV) |
| polyethylene (CH₂)ₙ | 0.890 | 56.1 | 78.5 | 88.18 | 72.8 (σ_C 274 + 2×23 mb) |
| water | 1.000 | 58.5 | 83.3 | 83.33 | 89.0 (σ_O 290 mb Renberg 552 MeV + 2×23) |
| Al | 2.699 | 69.7 | 107.2 | 39.70 | 94.9 (472 mb, Dietrich 1.08 GeV) |
| Ti | 4.540 | 78.8 | 126.2 | 27.80 | — |
| Fe | 7.874 | 81.7 | 132.1 | 16.77 | 132 (702 mb, Renberg 552 MeV) |
| Ni | 8.902 | 82.6 | 134.1 | 15.06 | — |
| Cu | 8.960 | 84.2 | 137.3 | 15.32 | 122 (863 mb, Dietrich 1.09 GeV) |
| Nb | 8.570 | 92.3 | 154.3 | 18.00 | — |

The PDG λ_I are for 200 GeV/c, where σ_inel(pA) is ≈ 10–20 % larger than at 1 GeV for light nuclei (hence λ_I(1 GeV) is a little
longer for C/CH₂ and shorter where the 1 GeV plateau value is used above — the two columns bracket the truth) [I]. The values
"~80 g/cm² CH₂, ~105 g/cm² Al" quoted in `spe_and_passive_inputs.md` §3 are the PDG λ_I rounded [D].

## 7. Caveats

1. Letaw's original equations were not read from the 1983 paper; the formula is reconstructed from three agreeing secondary
   quotations plus Letaw's own abstract/introduction (OCR). The energy factor's exponent (−0.28) comes from arXiv:2602.21192 and
   Moskalenko et al. 2002 (TM-4053's OCR is garbled there).
2. Tripathi's constants are from OCR of scanned NASA TPs cross-checked with Luoni et al. 2021; the "1.2" in the Coulomb radius
   (eq. 5) is read from OCR "12(4p + Ay }" and is the only constant not independently confirmed in print here. The rms radii for
   r_i were not retrieved. Luoni's sign in C_E ("1 + exp") contradicts both NASA TPs ("1 − exp"); the TPs are taken as authoritative.
3. The Dietrich (E943) values are digitised from a figure (EXFOR status CURVE/PRELM) with "No information" on the error source;
   Renberg 1972, Menet 1971, Auce 2005, Carlson 1975 and Jaros 1978 are table values. Kirkby & Link 1966 values have no per-point
   error in EXFOR (1.8 % quoted by the authors). Carlson et al. 1996 and Bauhoff 1986 compilations were not accessible.
4. Nucleus–nucleus "charge-changing" data (Zeitlin, Giorgini, Westfall σ_ΔZ≥1, Webber) underestimate the reaction cross section by
   the neutron-removal channels (≈ 6–18 % per Westfall's Fe table); Jaros C+C/He+C and Westfall σ_ΔM≥1 are the reaction-type numbers.
5. pp: σ_inel below 280 MeV is zero by kinematics; between 0.28 and 0.6 GeV it rises steeply (2 → 14 mb) so the hydrogen term in CH₂
   and water matters only above ≈ 0.5 GeV. Elastic pp scattering does not remove the proton from the beam (it changes direction and
   shares energy) and is not an attenuation process in a mean-free-path model.
6. The PDG λ_I are 200 GeV/c values; for 0.2–10 GeV protons the measured σ_R(E) in §3 should be used and λ_I only as a cross-check.

## 8. Sources (URLs, all accessed 2026-11-25)

- Letaw, J. R.; Silberberg, R.; Tsao, C. H.: ApJS 51, 271–276 (1983). Page 271 scan via Wayback:
  http://web.archive.org/web/20220120234231im_/https://articles.adsabs.harvard.edu/cgi-bin/t2png?bg=%23FFFFFF&/seri/ApJS./0051/600/0000271.000&db_key=AST&bits=4&res=100&filetype=.gif ; NTRS record (no file) https://ntrs.nasa.gov/citations/19830041529
- Kumar, Maji, Gupta, Kumar, "Empirical formula for total inelastic cross-section of proton-nucleus scattering", arXiv:2602.21192 — https://arxiv.org/pdf/2602.21192
- Wilson, Townsend, Buck, Chun, Hong, Lamkin, "Nucleon-Nucleus Interaction Data Base: Total Nuclear and Absorption Cross Sections", NASA TM-4053 (1988) — https://ntrs.nasa.gov/api/citations/19880017551/downloads/19880017551.pdf
- Moskalenko, Strong, Ormes, Potgieter, ApJ 565, 280 (2002) — https://arxiv.org/pdf/astro-ph/0106567
- Tripathi, Cucinotta, Wilson, "Universal Parameterization of Absorption Cross Sections", NASA TP-3621 (Jan 1997) — https://ntrs.nasa.gov/api/citations/19970011098/downloads/19970011098.pdf
- Tripathi, Cucinotta, Wilson, "Universal Parameterization of Absorption Cross Sections — Light Systems", NASA/TP-1999-209726 — https://ntrs.nasa.gov/api/citations/20000004258/downloads/20000004258.pdf
- Tripathi, Wilson, Cucinotta, "New Parameterization of Neutron Absorption Cross Sections", NASA TP-3656 (1997) — https://ntrs.nasa.gov/api/citations/19970022375/downloads/19970022375.pdf (not used)
- Luoni et al., "Total nuclear reaction cross-section database for radiation protection in space and heavy-ion therapy applications", arXiv:2105.11981 (Phys. Med. Biol. 2021) — https://arxiv.org/pdf/2105.11981 ; database web app https://www.gsi.de/fragmentation
- John, Townsend, Wilson, Tripathi, "Geometric Model From Microscopic Theory for Nuclear Absorption", NASA TP-3324 (1993) — https://ntrs.nasa.gov/api/citations/19930023180/downloads/19930023180.pdf
- Geant4 Physics Reference Manual, Nucleus–nucleus cross sections — https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/hadronic/Cross_Section/NNXSection/introduction.html
- EXFOR entries (IAEA master repository, plain text): O0213 (Renberg 1972) https://www-nds.iaea.org/nrdc/exfor-master/entry/o/o0213.txt ; C1232 (Dietrich 2002) …/entry/c/c1232.txt ; O0081 (Menet 1971) …/entry/o/o0081.txt ; O0340 (Kirkby & Link 1966) …/entry/o/o0340.txt ; D0356 (Auce 2005) …/entry/d/d0356.txt ; O0330 (Carlson 1975) …/entry/o/o0330.txt ; O0744 (Jaros 1978) …/entry/o/o0744.txt ; O0561 (Schwaller 1979, totals) …/entry/o/o0561.txt ; A0661 (Korejwo 2000, Bobchenko monitor) …/entry/a/a0661.txt . Entry numbers located with `gh search code` in github.com/IAEA-NDS/exfor_master.
- PDG hadronic cross sections: https://pdg.lbl.gov/2024/hadronic-xsections/ → https://pdg.lbl.gov/2022/hadronic-xsections/rpp2022-pp_total.dat , …/rpp2022-pp_elastic.dat
- PDG Atomic and Nuclear Properties: https://pdg.lbl.gov/2024/AtomicNuclearProperties/ (HTML/polyethylene.html, water_liquid.html, aluminum_Al.html, copper_Cu.html, iron_Fe.html, nickel_Ni.html, niobium_Nb.html, titanium_Ti.html, carbon_amorphous_C.html, hydrogen_gas.html, explain_mix.html) and the review https://pdg.lbl.gov/2024/reviews/rpp2024-rev-atomic-nuclear-prop.pdf
- PDG 2024 particle listings (masses): https://pdg.lbl.gov/2024/listings/rpp2024-list-p.pdf , rpp2024-list-n.pdf , rpp2024-list-pi-plus-minus.pdf , rpp2024-list-pi-zero.pdf
- Westfall et al., "Fragmentation of relativistic 56Fe", LBL-8138 (1978) = PRC 19, 1309 (1979) — https://escholarship.org/content/qt04b0v42b/qt04b0v42b.pdf
- Zeitlin et al., "Fragmentation of 14N, 16O, 20Ne, and 24Mg nuclei at 290 to 1000 MeV/nucleon", arXiv:1102.2848 (PRC 83, 034909, 2011) — https://arxiv.org/pdf/1102.2848
- Giorgini (BIOSHIELD-B44/BINFRA), "Fragmentation cross sections of Fe26+, Si14+ and C6+ ions of 0.3–10 A GeV on CR39, polyethylene and aluminum targets", arXiv:0812.0236 — https://arxiv.org/pdf/0812.0236
- Webber, Kish & Schrier, PRC 41, 520 (1990): not accessible; C- and H-target values quoted via Zeitlin 2011 Table IV.
- Tried and failed: Zeitlin et al. 1997 PRC 56 (eScholarship qt0wv717mv, OSTI 550367 → HTML shells); Carlson 1996 ADNDT 63, 93 and Bauhoff 1986 ADNDT 35, 429 (paywalled); Bobchenko 1979 (not in EXFOR); IAEA EXFOR web retrieval (JavaScript challenge) — replaced by the exfor-master text files; academia.edu copy of TP-3621 (403).
