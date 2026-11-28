# Active magnetic shields: GCR dose response vs bending power, and mass / stored energy — numerical anchors from transport-code studies

Purpose: calibrate the MAGSHIELD dose proxy (dose vs cutoff / bending power) and the magnet-mass scaling against
published results computed with real transport codes (HZETRN 2010/2020, Geant3, Geant4). Compiled 2026-11-25.

Tags: **[S]** stated in the source text/table; **[D ± x %]** digitised from a figure (method and raw numbers in
`sources_txt/`); **[I]** inferred/computed here from stated numbers (formula given). "NOT FOUND" = looked for and absent
from the accessible text.

Already in hand elsewhere in this folder and **not repeated** here: MAARSS Phase II Table A.3 (cutoff-only table,
737 mSv/yr zero field), Singleterry NASA/TP-2015-218689 fits (BD_total = −0.35·BL + 39.1 cSv/yr, M = 3·BL + 12 t),
SR2S headline numbers (8 T·m 95.8 t; 23 T·m 137 t), ARSSEM masses (4/5/6/10 T·m = 40.0/46.4/58.0/149 t), MAARSS stored
energies (410 / 2520 / 5440 MJ per solenoid). They are only cross-referenced in the synthesis.

Raw extracts written for this note (all in `docs/literature/sources_txt/`):

| file | content |
|---|---|
| `hesse2025_fig6_fig7_fig8_digitised.txt` | pixel-digitised Figs 6, 7, 8 of arXiv:2509.09051 (method, calibration, every point) |
| `maarss_phase2_ntrs20190002579_tables_8.1_13.1_15.1_fig15.2.txt` | transcribed image tables 8.1 (both), 13.1, 15.1, ch. 15 assumptions, digitised Fig 15.2 |
| `arssem2012_arxiv1209_1907_tables_4.2_5.1-5.7_transcribed.txt` | transcribed image tables 4.1/4.2, 5.1–5.7, 6.1 |
| `sr2s_frontiers2016_fonc_00097_tables_and_fig13.txt` | compact transcription of Tables 1–15 + digitised Fig 13 |
| (pre-existing) `hesse2025.txt`, `maarss_phase1.txt`, `maarss_phase2.txt`, `ntrs20130000761.txt`, `arssem.txt`, `frontiers2016.txt`, `singleterry2015.txt` | full-text extracts |

---

## 1. Hesse-Withbroe & Arquilla 2025 — "Modernization of a rapid analysis model for solenoidal magnetic radiation shields" (arXiv:2509.09051)

URL: https://arxiv.org/abs/2509.09051 (PDF https://arxiv.org/pdf/2509.09051, 31 pp., preprint submitted to Elsevier).
Code: **HZETRN2020** (RAADFRG fragmentation), point dose equivalent in water; GCR: 1977 solar minimum, Φ = 481 MV.
Model: updated Washburn (2013) semi-analytical magnetic attenuation (surface-flux integrals over barrel, transition,
inner and endcap surfaces, Monte-Carlo-verified) + HZETRN transport through shield material and habitat.

### 1.1 Set-up (Table 1 and §2–3) [S]

| parameter | value |
|---|---|
| habitat | cylinder, height 10 m, radius 3 m; sidewall 12 g/cm² Al, endcaps 25 g/cm² Al |
| dose point | axial centreline, h_p = 4.95 m (end of habitat, worst case), r_p = 0 |
| shield | annular cylinder of uniform B, inner radius r_i = 4 m, thickness D ("depth"), height h_s (20 m for Fig 6; 10–50 m in Fig 7; 10 m in Fig 8) |
| bending power | B·D (uniform annular field; the 4/π coil-field correction is applied to the **mass model only**, not to the dose) |
| zero-field reference | **514 mSv/yr** "at a point protected only by the habitat pressure vessel" (Fig 7 caption) |
| endcaps | particles entering through the endcaps are transported through 25 g/cm² and are not deflected (the 20 m shields overhang the 10 m habitat, so transition-surface flux is partly shielded; in Fig 8 the 10 m shields "protect only the sidewall") |

Text anchors [S]: 1 T × 1 m (20 m tall) → 477 mSv/yr; 3 T × 5 m → 246; 10 T × 10 m → 188 mSv/yr; "larger shields
with weaker magnetic fields are more mass efficient"; original model "underestimated the performance of small, weak
shields and significantly overestimated the performance of larger shields with bending powers above 10 T-m";
reductions "by an order of magnitude or more are unlikely to be achieved using magnetic shields alone"; the 10 T × 10 m
shield reaches "only 63 %" reduction (text §4, compare Musenich et al. 2018).

### 1.2 Mass model (§2, Appendix A) [S]

- Four subsystems: **superconductor** (cabling producing the field), **structure** (radial support against hoop stress,
  axial support, coil-to-coil support against inter-coil forces), **power** (flux pump, solar arrays), **thermal**
  (cryocoolers, radiators; loads from the Sun, the habitat and splice resistive heating). Mass = Σ subsystem masses; each
  from "basic physical principles and heuristic relationships"; full derivations in Washburn (2013) thesis and Washburn
  et al. (2015).
- Worked example (radial support): magnetic pressure P_B = B²/(2μ0) (Eq. A.1); hoop stress σ_t = P_B·D/(2 t_w) (A.2);
  with factor of safety F_S: σ_t,max = B² D F_S/(4 μ0 t_w) (A.3); hence
  **m_radial = ρ_radial · B² · D² · π · h_s · F_S / (4 μ0 σ_u,radial)** (A.4), with ρ = density and σ_u = ultimate
  tensile strength of the radial support material. (Note: here "D" in A.2–A.4 is the coil diameter of the hoop formula;
  the paper uses the same symbol for shield depth.)
- Field-uniformity factor: for N_coils = 2π(r_i + D/2)/D solenoids filling the annulus, the ratio of annulus volume to
  coil-bore volume is ε = 4/π, so coils must produce **4B/π in their bores** to give the averaged annular field B; the
  factor is applied only to the mass estimate.
- Default material properties and superconductor engineering current density: **NOT stated in the arXiv text** (Table 1
  lists only transport/geometry inputs). The original Washburn defaults are documented in MAARSS ch. 15 (§3.3 below):
  YBCO tape 5 cm × 0.1 mm, J_e = 87 kA/cm² (= 870 A/mm²) at 40 K, Kevlar 49 radial, M55J/954-6 axial and coil-to-coil,
  F_S = 2.0, CS = 0.5. Hesse's "ongoing work" (§5) intends to update these technology parameters.

### 1.3 Figure 6 — 20 m tall shields: mass and dose vs (B, D) [D]

Digitised from the embedded bitmap (contours ±3 % in B, ±5 % where a label interrupts the line; mass from the colour map
±10 %; full list of ~70 contour points and a B×D mass grid in `sources_txt/hesse2025_fig6_fig7_fig8_digitised.txt`).
Dose = point dose equivalent at the endcap-centreline point; fraction f = dose/514 relative to vessel-only.

| B (T) | D (m) | B·D (T·m) | mass (t) | dose (mSv/yr) | f = dose/514 | tag |
|---|---|---|---|---|---|---|
| 1.0 | 1.0 | 1 | 21 | 477 | 0.93 | mass [D ±15 %], dose [S] |
| 1.56 | 1.25 | 1.95 | 36 | 450 | 0.88 | [D ±10 %] |
| 1.30 | 1.75 | 2.3 | 33 | 450 | 0.88 | [D ±10 %] |
| 2.65 | 1.25 | 3.3 | 65 | 400 | 0.78 | [D ±10 %] |
| 1.79 | 2.25 | 4.0 | 51 | 400 | 0.78 | [D ±10 %] |
| 1.25 | 4.25 | 5.3 | **45** (min on this contour) | 400 | 0.78 | [D ±10 %] |
| 1.04 | 6.25 | 6.5 | 56 | 400 | 0.78 | [D ±10 %] |
| 3.80 | 1.25 | 4.75 | 100 | 350 | 0.68 | [D ±10 %] |
| 2.41 | 2.50 | 6.0 | 75 | 350 | 0.68 | [D ±10 %] |
| 1.66 | 4.75 | 7.9 | **68** (min) | 350 | 0.68 | [D ±10 %] |
| 1.36 | 7.50 | 10.2 | 74 | 350 | 0.68 | [D ±10 %] |
| 1.23 | 9.75 | 12.0 | 85 | 350 | 0.68 | [D ±10 %] |
| 5.41 | 1.25 | 6.8 | 153 | 300 | 0.58 | [D ±10 %] |
| 3.24 | 2.50 | 8.1 | 109 | 300 | 0.58 | [D ±10 %] |
| 2.54 | 3.75 | 9.5 | **100** (min) | 300 | 0.58 | [D ±10 %] |
| 2.09 | 5.25 | 11.0 | 100 | 300 | 0.58 | [D ±10 %] |
| 1.81 | 7.50 | 13.6 | 110 | 300 | 0.58 | [D ±10 %] |
| 1.68 | 9.75 | 16.4 | 127 | 300 | 0.58 | [D ±10 %] |
| 8.50 | 1.25 | 10.6 | 240 | 250 | 0.49 | [D ±10 %] |
| 4.55 | 2.50 | 11.4 | 168 | 250 | 0.49 | [D ±10 %] |
| 3.04 | 4.75 | 14.4 | **152** (min) | 250 | 0.49 | [D ±10 %] |
| 2.52 | 7.50 | 18.9 | 175 | 250 | 0.49 | [D ±10 %] |
| 2.28 | 9.75 | 22.2 | 202 | 250 | 0.49 | [D ±10 %] |
| 3.0 | 5.0 | 15 | 163 | 246 | 0.48 | mass [D ±10 %], dose [S] |
| 9.05 | 2.50 | 22.6 | 446 | 200 | 0.39 | [D ±10 %] |
| 6.46 | 3.25 | 21.0 | 328 | 200 | 0.39 | [D ±10 %] |
| 5.29 | 4.25 | 22.5 | **311** (min) | 200 | 0.39 | [D ±10 %] |
| 4.28 | 6.25 | 26.8 | 328 | 200 | 0.39 | [D ±10 %] |
| 3.93 | 7.50 | 29.5 | 347 | 200 | 0.39 | [D ±10 %] |
| 10 | 10 | 100 | ≈2450 (top of colour scale) | 188 | 0.37 | mass [D ±15 %], dose [S] |

Named-configuration masses (20 m tall) [D ±10 %]: 1T×8m 51 t; 1T×10m 73 t; 2T×4m 75 t; 2T×5m 82 t; 2T×10m 179 t;
3T×4m 137 t; 4T×4m 201 t; 4T×5m 237 t; 5T×5m 314 t; 10T×2m 458 t. (Cross-check: Fig 7's 20 m markers give 2T×4m 68 t,
2T×5m 80 t, 3T×4m 135 t, 3T×5m 160 t — agreement within 10 %.)

Right panel of Fig 6 (original − updated model) [D ±10 %]: mass difference +20 to +60 % (the 4/π factor raises mass
everywhere, most at high B and D); dose difference from −20 mSv/yr (small weak shields: original was pessimistic) to
+60 mSv/yr (B ≳ 7 T, D ≳ 5 m: original was optimistic). Contour "0 mSv/yr difference" runs roughly from (B = 1.3, D = 7)
to (B = 8, D = 1).

### 1.4 Figure 7 — minimum-mass shield vs relative dose reduction, h_s = 10–50 m [D]

r = 1 − dose/514. Curves read at r = 0.3 … 0.7 (mass ±5 %; curve extents noted). All five curves **start at r ≈ 0.23**
(the cheapest design, 1 T × 8 m, already gives 23 %), so **r = 0.2 is below the plotted range** for every height.

| r (dose mSv/yr) | h = 10 m | 20 m | 30 m | 40 m | 50 m |
|---|---|---|---|---|---|
| 0.20 (411) | below range | below range | below range | below range | below range |
| 0.23 (396) | 34 t | 52 t | ≈67 t (first point at 0.24) | 78 t | ≈99 t (first point at 0.25) |
| 0.30 (360) | 43 t | 67 t | 85 t | 99 t | 114 t |
| 0.40 (308) | 82 t | 95 t | 115 t | ≈140 t | 155 t |
| 0.50 (257) | — (curve ends at r ≈ 0.47, ≈180 t) | 143 t | 168 t | 191 t | 216 t |
| 0.60 (206) | — | ≈290 t (ends at r ≈ 0.62, ≈330 t) | 257 t | 288 t | 309 t |
| 0.70 (154) | — | — | — (ends at 0.67, ≈400 t) | 585 t | 511 t |
| 0.75 (129) | — | — | — | — (ends at 0.71, ≈650 t) | 812 t (ends at 0.76, ≈870 t) |

Marked designs [S labels, D positions]: 1T×8m = 10 m curve (r 0.23, 34 t); 2T×4m = 10 m (0.30, 43 t); 2T×5m = 10 m
(0.33, 51 t); 3T×4m = 10 m (0.39, 72 t) and 20 m (0.49, 135 t); 3T×5m = 20 m (0.52, 160 t) and 30 m (0.585, 238 t);
4T×4m = 30 m (0.625, 295 t); 4T×5m = 50 m (0.68, ≈450 t) and ≈(0.71–0.72, 590–650 t) on the 40/50 m curves.
Lower bound printed on the figure [S]: **m_min ≈ 5.18 · 10^(2.86 r) t** (e.g. r = 0.3 → 37 t, 0.5 → 139 t, 0.7 → 521 t).
Observation [S]: for r ≲ 0.45 short shields (10–20 m) are lightest; above r ≈ 0.6 the 30–50 m shields take over
because strong fields in small shields are heavy (mass ∝ B²).

### 1.5 Figure 8 — active vs passive, 10 m tall shields, sidewall only [D]

Dose equivalent (mSv/yr) vs shield mass (t); habitat of Table 1; the dashed line at **234 mSv/yr** [D ±2 %] is the
contribution of the unshielded endcaps (floor for any sidewall shield). Values ±4 mSv/yr, masses ±3 %.

| mass (t) | Al | HDPE | Al/HDPE 50/50 | magnetic, updated model | magnetic, original model |
|---|---|---|---|---|---|
| 10 | 470 | 387 | 383 | — | 458 |
| 15 | 462 | 380 | 382 | 433 | 448 |
| 20 | 456 | 377 | 383 | 430 | 435 |
| 30 | 447 | 373 | 384 | 399 | 399 |
| 40 | 441 | 371 | 387 | 374 | 358 |
| 50 | 437 | 370 | 389 | 351 | 337 |
| 75 | 435 | 373 | 394 | 315 | 306 |
| 100 | 438 | 376 | 395 | 297 | 287 |
| 150 | 448 | 380 | 391 | ≈280 | 273 |
| 200 | 458 | 383 | 381 | 273 | 267 |
| 240 (end of updated curve) | 463 | 383 | 371 | ≈268 | 265 |
| 300 | 468 | 381 | 356 | — | 263 |
| 368 (end of original curve) | 469 | 378 | 339 | — | ≈259 |
| 500 | 460 | 367 | 310 | — | — |
| 1000 | 396 | 323 | 256 | — | — |

Crossovers [D]: updated magnetic curve crosses **HDPE at ≈41 t (≈364 mSv/yr)** and the Al/HDPE mixture at ≈36 t
(≈377 mSv/yr); it is below pure Al for every mass ≥ 15 t. Text [S]: "outperforms passive shields utilizing polyethylene
when the requisite annual dose equivalent is below about 350 mSv/yr". Al and HDPE curves are non-monotonic (neutron
build-up: Al rises from 435 t at 60–75 t to 469 at 350 t; HDPE from 370 at 50 t to 383 at 200 t) — the thick-shield
minimum discussed by Norman et al. 2017 (in hand).

---

## 2. Washburn, Blattnig, Singleterry, Westover 2014 / 2015

- Washburn S. et al., "Analytical-HZETRN model for rapid assessment of active magnetic radiation shielding", *Adv.
  Space Res.* 53 (2014) 8–17, doi:10.1016/j.asr.2013.09.038 — NTRS 20140006033 is a metadata-only record (API
  `downloads: []`); Elsevier full text not accessible. **Tables NOT FOUND.**
- Washburn S. et al., "Active magnetic radiation shielding system analysis and key technologies", *Life Sci. Space Res.*
  4 (2015) 22–34, doi:10.1016/j.lssr.2014.12.004 — no NTRS copy found (search of the NTRS API for Washburn/Westover
  returns only 20140006033, 20130000761, 20190002579, 20140003415, 20150017038). **Tables NOT FOUND.**
- Washburn S., 2013, "A Model for the Rapid Evaluation of Active Magnetic Shielding Design", PhD thesis, Univ. of
  Colorado Boulder, https://scholar.colorado.edu/concern/graduate_thesis_or_dissertations/2z10wq42f — server returns
  HTTP 403 to automated fetches; not read.

What *is* available in open sources (MAARSS Phase I ch. 15 = Phase II ch. 15, which state that the "full discussion of
these results are in the paper Active Magnetic Radiation Shielding System Analysis and Key Technologies"; and Hesse 2025
§2 describing the original model) — transcribed in §3.3 below:
- Dose/mass contour map vs (B, L) = MAARSS Fig 15.2 (digitised, §3.4) with its mass breakdown Table 15.1 for 1 T × 10 m.
- **Cutoff definition (original model)** [S, Hesse §2]: analytical kinetic-energy cutoff K_co,i(θ) for each shield surface
  (barrel, outer transition, endcap) assuming (i) uniform field in an annular cylinder including the gaps between coils,
  (ii) every particle approaching along the most-penetrating horizontal incidence angle α = 0, (iii) flux integrated only
  over directions that intersect the phantom (no "focused-in" particles), (iv) dose on the central axis; the cutoff
  Heaviside function multiplies the free-space spectrum which is then transported by HZETRN. The updated 2025 model
  removes (ii)–(iv) and adds inner/inner-transition surfaces.
- **Endcaps**: not shielded by the field in either model; endcap flux is transported through 25 g/cm² Al (+1.36 g/cm²
  water in MAARSS) and added to the barrel contribution; in MAARSS the field thickness L is the radial annulus thickness
  and the shield is 20 m long around a 10 m habitat.
- Passive-thickness tables of the ASR 2014 paper: NOT FOUND.

---

## 3. MAARSS Phase I (NTRS 20130000761, Nov 2012) and Phase II (NTRS 20190002579, Nov 2014) final reports

URLs: https://ntrs.nasa.gov/api/citations/20130000761/downloads/20130000761.pdf ;
https://ntrs.nasa.gov/api/citations/20190002579/downloads/20190002579.pdf (the project brief calls the Phase II report
"NASA/TP-2014-217390"; the NTRS record is titled "Magnet Architectures and Active Radiation Shielding Study (MAARSS)
Final Report for NASA Innovative Advanced Concepts Phase II"). The Phase I text extract `ntrs20130000761.txt`
is the same report as `maarss_phase1.txt` (different extraction). Dose code for all MAARSS Monte-Carlo tables: **Geant3**
(W. Burger, INFN); the Geant4 re-evaluation is in the SR2S Frontiers paper (§4).

### 3.1 Dose tables [S]

**Table 8.1 (both reports, printed p. 23)** — 6-around-1 solenoid array, coils 8 m diameter × 20 m, solar minimum,
habitat region, fringe field not included; skin / BFO / body, cSv/yr:

| Z | 8 T·m (36 t) skin | BFO | body | 20 T·m (72 t) skin | BFO | body |
|---|---|---|---|---|---|---|
| 1 | 7.9 | 7.6 | 7.4 | 6.4 | 5.8 | 5.9 |
| 2 | 3.8 | 3.4 | 3.4 | 2.9 | 2.7 | 2.6 |
| 3–10 | 15.4 | 10.8 | 5.2 | 9.6 | 7.0 | 2.8 |
| 11–20 | 12.6 | 6.9 | 5.2 | 7.0 | 4.3 | 2.9 |
| 21–28 | 5.6 | 2.1 | 2.0 | 3.6 | 1.6 | 1.3 |
| **total** | **45.3** | **30.8** | **23.2** | **29.5** | **21.4** | **15.5** |
| fraction of 8 T·m dose | | | | 0.65 | 0.69 | 0.67 |

No zero-field row. The field-off reference for the same 6+1 shield is in SR2S Tables 7/9 (Geant3: BFO 27.6 → 26.1;
Geant4: 25.6 → 23.6, §4). The 8 T·m row equals SR2S Table 5 (6+1 shield, barrel) except skin 45.3 vs 45.5.

**Table 13.1 (Phase II, printed p. 47)** — habitats alone (no field), Geant3, solar min: Phase I habitat (18 mm Al)
skin 78.2 ± 2.1 / BFO 48.5 ± 1.5 / body 38.8 ± 0.9; Phase II habitat (40 mm Al, 3.5× mass) 56.9 ± 3.1 / 39.6 ± 1.5 /
32.3 ± 1.0; ratio 0.73 / 0.82 / 0.83 (full Z rows in the sources_txt file).
Text: with the Phase II habitat the 8 T·m field "results in a ≈ 5 % reduction of the doses provided by the habitat's
passive shielding, and the solenoids' coils and support structures"; a 50 cm inter-coil gap costs ≈ 5 % efficiency;
the fringe field gives no GCR benefit (15–20 % for SEP protons at the endcaps).

**Barrel vs endcaps**: not tabulated in the MAARSS reports themselves; see SR2S Tables 5/6 (§4).

### 3.2 Key-parameter / stored-energy table [S] and implied MJ/t [I]

Table 8.1 (second table of that number, printed p. 24), per shield solenoid (6 per shield; check: ½·0.43 H·(43.5 kA)² =
407 MJ ✓):

| config | B | coil diameter | length | volume | current | stored energy per coil | inductance | turns | magnetic pressure |
|---|---|---|---|---|---|---|---|---|---|
| 8 T·m (baseline) | 1.0 T | 8.0 m | 20 m | 1,053 m³ | 43.5 kA | 410 MJ | 0.43 H | 400 | 4 atm |
| 20 T·m | 2.5 T | 8.0 m | 20 m | 1,053 m³ | 108.8 kA | 2,520 MJ | 1.1 H | 400/1000 | 25 atm |
| 20 T·m | 1.0 T | 20 m | 30 m | 9,425 m³ | 50.0 kA | 4,580 MJ | 3.7 H | 600 | 4 atm |
| 25 T·m | 1.5 T | 16.7 m | 25 m | 5,475 m³ | 72 kA | 5,440 MJ | 2.1 H | 500 | 9 atm |

Masses available for these: 8 T·m "36 t" (Table 8.1 header), 6 × 7.5 t = 45 t cold mass (Phase II §14.1), 49.5 t
engineering estimate (SR2S Table 4); 20 T·m "72 t" (Table 8.1 header; the dose row was computed for the 2.5 T × 8 m option
of §8.1 — the report does not say which 20 T·m column the 72 t belongs to); 1 T × 20 m and 25 T·m masses NOT FOUND.

| config | total stored energy [I] = 6 × per-coil | mass | MJ/t [I] |
|---|---|---|---|
| 8 T·m, 1 T × 8 m dia × 20 m, 6 coils | 2,460 MJ | 36 / 45 / 49.5 t | 68 / 55 / 50 |
| 20 T·m, 2.5 T × 8 m × 20 m | 15,120 MJ | 72 t (if this column) | 210 |
| 20 T·m, 1 T × 20 m × 30 m | 27,480 MJ | NOT FOUND | — |
| 25 T·m, 1.5 T × 16.7 m × 25 m | 32,640 MJ | NOT FOUND | — |

Also [S]: cool-down enthalpy 300 → 40 K = 1,275 MJ per 7,500 kg coil (Al properties) — i.e. 3× the stored magnetic
energy of the baseline coil.

### 3.3 Washburn trade-space model as documented in MAARSS ch. 15 [S]

Assumptions (Phase I ch. 15 / Phase II ch. 15, identical): YBCO tape 5 cm × 0.1 mm, **J_e = 87 kA/cm²** (29 kA/cm² at
77 K self-field × 3 at 40 K); radial structure **Kevlar 49**; axial and coil-to-coil structure **TorayCA M55J / HexPly
954-6** (60 % fibre); CS = 0.5, F_S = 2.0; thermal = cryocirculator with 3× cryocooler mass for fans/heat exchangers/
piping, Al 6061; power = YBCO flux pump; radiators and solar arrays excluded from the barrel mass; shield r_i = 4 m,
l = 20 m; habitat r = 3 m, l = 10 m, wall 13.0 g/cm² Al 6061 + 1.36 g/cm² water, endcaps 25.0 g/cm² Al + 1.36 g/cm² water;
HZETRN 2010; shield mass "smeared" over a cylinder at mid-field and the barrel flux transported through it; dose at the
worst-case point (axial centreline at the endcap wall); endcap contribution computed separately (field has no effect).

**Table 15.1 — system masses, 1 T × 10 m** [S]: superconductor 34.5 t; structure radial 6.0, axial 6.9, coil-to-coil
2.0; thermal (less radiators) 4.6; power (less solar arrays) 0.2; radiator 5.9; solar array 0.9. Sum less radiators/solar
= **54.2 t** [I]; with them 61.0 t [I]. Superconductor = 64 % of the counted mass; structure 27 %.

Mass tables vs B and L for the other subsystems: NOT tabulated in the reports (only Fig 15.2 total-mass colour map and
Fig 15.3 sensitivity: ≥ 4× improvement in both structural strength/mass and superconductor current/mass needed to fit a
2 m-thick, 150 mSv/yr shield into one SLS Block I launch; asymptotes above ≈ 15×).

### 3.4 Figure 15.2 (both reports) — annual dose equivalent and system mass vs (B, L) [S text, D figure]

Text anchors [S]: 10 T × 2 m → ≈150 mSv/yr; 2 T × 10 m → ≈200 mSv/yr; cheapest 150 mSv/yr design ≈ 4 T × 4.75 m at
≈ 200 t. Zero-field dose of this habitat/model: NOT stated.

Digitised (contours ±3 % in B, mass colour ±10 %, colour scale saturates at 1000 t; rows L < 5 m not resolvable):

| L (m) | B at 350 | 300 | 250 | 200 | 175 | 150 | 125 | 100 | 75 mSv/yr |
|---|---|---|---|---|---|---|---|---|---|
| 5 | 1.40 | 1.74 | 2.19 | 2.82 | 3.24 | ≈3.7 | 4.70 | 6.33 | 11.7 |
| 7 | 1.13 | 1.42 | 1.78 | 2.28 | 2.63 | 3.10 | 3.83 | 5.19 | 9.69 |
| 9 | 0.96 | 1.20 | 1.53 | 1.97 | 2.29 | 2.72 | 3.35 | 4.56 | 8.66 |
| 12 | 0.81 | 1.02 | 1.30 | 1.68 | 1.97 | 2.36 | 2.94 | 4.02 | 7.80 |
| mass (t) along the L = 7 m row | 53 | 69 | 85 | 115 | 131 | 162 | 225 | 359 | 993 |
| mass (t) along the L = 12 m row | 53 | 69 | 92 | 131 | 155 | 210 | 288 | 484 | ≥1000 |

Implied B·L at fixed dose [I from the rows above]: 300 mSv/yr ≈ 8.7–12 T·m; 200 ≈ 14–20 T·m; 150 ≈ 18–28 T·m; 125 ≈
24–35 T·m; 100 ≈ 32–48 T·m; 75 ≈ 59–94 T·m — the required bending power at a given dose grows with L (thicker, weaker
fields) in this model, i.e. B·L is *not* the sole similarity variable here (contrast Hesse Fig 6 where the 250 contour
spans 10.6–22 T·m the same way).
Mass grid [D ±10 %]: 1T×10m 60 t (Table 15.1: 54 t ✓); 2T×10m 140 t; 4T×4.75m 170 t (text ≈ 200 t); 10T×2m 311 t;
5T×5m 234 t; 3T×5m 123 t; 2T×4m ≈ 60–77 t; 8T×5m ≈ 500 t; 10T×10m > 1000 t.

---

## 4. SR2S — Ambroglini, Battiston, Burger 2016, Frontiers in Oncology 6:97 (open access)

URL: https://www.frontiersin.org/articles/10.3389/fonc.2016.00097 (doi:10.3389/fonc.2016.00097). Dose = annual dose
equivalent in six water cylinders (24 cm × 180 cm; skin 0.2 cm, BFO 4.8 cm depth, body = full cylinder); "barrel
acceptance" = ~75 % of 4π. Geant3 for the ESA/ARSSEM and NIAC-era tables, Geant4 (QGSP-BERT-HP) for Tables 8–15.
Full transcription in `sources_txt/sr2s_frontiers2016_fonc_00097_tables_and_fig13.txt`.

| table | configuration | B·L (T·m) | passive material | dose quantity | field off | field on | on/off | code |
|---|---|---|---|---|---|---|---|---|
| T1 | free space, solar min | — | none | skin/BFO/body | 117.7 / 62.4 / 51.5 | — | — | Geant3 |
| T2 | habitat only (ESA study) | 0 | 4.54 t habitat | BFO, barrel | 35.6 ± 1.8 | — | — | Geant3 |
| T2 | LTSC toroid | 19 | 12.5 t (sim) | BFO, barrel | — | 19.2 ± 1.1 | 0.54 vs habitat [I] | Geant3 |
| T2 | HTSC double-helix solenoid toroid | 4 | 11.2 t sim / 47.2 t eng | BFO, barrel | — | 29.3 ± 2.3 | 0.82 vs habitat [I] | Geant3 |
| T2 | HTSC racetrack toroid | 4.9 | 28.0 t sim / 46.4 t eng | BFO, barrel | — | 26.7 ± 1.1 | 0.75 vs habitat [I] | Geant3 |
| T3 (text) | DH solenoid, field alone vs field + Al coils | 2 | 1 cm Al coils | BFO | — | — | field alone ≈ 0.90; field + coils 0.78 | Geant3 |
| T4 | NIAC 6+1 extendable solenoid | 6.3 (avg; nominal 1 T × 8 m) | 46.2 t sim / 49.5 t eng | BFO, barrel | — | 30.9 ± 0.9 | 0.84 vs habitat 36.7 ± 1.1 [I] | Geant3 |
| T5 | 6+1 "8 T·m", barrel | 8 (nominal) | shield + NIAC habitat | skin/BFO/body | — | 45.5 / 30.9 / 23.2 | — | Geant3 |
| T5 | same + NEA spacecraft | 8 | + propulsion stage | skin/BFO/body | — | 48.3 / 33.2 / 25.6 | 1.06–1.10 vs shield alone | Geant3 |
| T6 | 6+1, **endcap** regions | (unshielded) | shield + habitat | skin/BFO/body | — | 24.5 / 14.2 / 13.1 | — | Geant3 |
| T6 | same + NEA spacecraft | — | + propulsion stage | skin/BFO/body | — | 19.5 / 12.4 / 11.0 | 0.80–0.87 | Geant3 |
| **T7** | 6+1, barrel | 6.3 | shield + NIAC Phase I habitat | skin/BFO/body | 37.5 / 27.6 / 22.0 | 36.5 / 26.1 / 20.8 | **0.97 / 0.95 / 0.95** | Geant3 |
| T8 | free space | — | none | skin/BFO/body | 117.7 / 62.4 / 51.5 (G3) vs 76.2 / 43.9 / 50.7 (G4) | — | — | G3 vs G4 |
| **T9** | 6+1, barrel | 6.3 | shield + Phase I habitat | skin/BFO/body | 36.4 / 25.6 / 28.8 | 33.2 / 23.6 / 26.2 | **0.91 / 0.92 / 0.91** | Geant4 |
| **T13** | continuous-coil toroid (CCT) | 8 | 96 t shield + habitat | skin/BFO/body | 23.8 / 21.9 / 22.1 | 18.7 / 16.7 / 17.4 | **0.79 / 0.76 / 0.79** | Geant4 |
| T14 | 6+1 ES vs CCT, BFO barrel | 6.3 / 8 | 35 t / 96 t (sim) | BFO | 25.6 / 21.9 | 23.6 / 16.7 | field share of reduction 7.8 % / 23.7 %; vs habitat −12.3 % / −59.4 % | Geant4 |
| **T15** | CCT, protons + He only | 8 | 96 t | body | 19.0 ± 1.0 | 14.4 ± 0.6 | 0.76 (24 ± 2 %) | Geant4 |
| T15 | CCT | 11.5 | 137 t | body (p+He) | 20.3 ± 2.1 | 12.8 ± 1.8 | 0.63 (37 ± 9 %) | Geant4 |
| T15 | CCT | 23 | 137 t | body (p+He) | 20.3 ± 2.1 | 10.5 ± 1.2 | 0.52 (48 ± 6 %) | Geant4 |
| **Fig 13 [D ±0.3 cSv]** | CCT | 8 / 11.5 / 23 / 50 / 100 | 96–137 t | body (p+He) | 19.0 / 19.8 / 19.8 / 19.8 / 19.8 | 15.0 / 13.5 / 10.9 / 7.5 / 5.8 | 0.79 / 0.68 / 0.55 / 0.38 / 0.29; bar chart "field contribution" 21 / 32 / 45 / 62 / 71 % | Geant4 |

Text [S]: 23 T·m, 140 t CCT → BFO ≈ 10 cSv/yr, "the presence of the magnetic field is responsible for 50 % of the
total reduction"; Z > 2 contribute ≈ 50 % of the solenoid-shield dose but only ≈ 15 % of the CCT dose (the 96 t of coil
material absorbs them); Geant4 secondaries 30–40 % of dose vs ≈ 10 % in Geant3.
Stored energy of the SR2S magnets: NOT FOUND in this paper.

---

## 5. ARSSEM — Battiston et al. 2012, arXiv:1209.1907 (ESA study)

URL: https://arxiv.org/abs/1209.1907 (PDF https://arxiv.org/pdf/1209.1907). Code: Geant3-based "AMS code"; dose as in §4.
Full transcription (all Z rows) in `sources_txt/arssem2012_arxiv1209_1907_tables_4.2_5.1-5.7_transcribed.txt`.
Free space (solar min): skin 117.7 / BFO 62.4 / body 51.5 cSv/yr.

| table | configuration | B·L (T·m) | passive material | skin | BFO | body | fraction of free space (skin/BFO/body) | tag |
|---|---|---|---|---|---|---|---|---|
| 5.1 | Geom02 reference toroid (Hoffman 2005 geometry) | 18.8 | coils | 43.5 | 27.3 | 23.9 | 0.37 / 0.44 / 0.46 | [S] |
| 5.7 | Geom01 bare habitat, 1.5 cm (4 g/cm²) Al | 0 | 4 g/cm² Al | 74.2 | 45.2 | 36.8 | 0.63 / 0.72 / 0.71 | [S] |
| 5.2 | Geom13 DH solenoid array, with Al coils | 4 | 2 cm Al coils | 54.0 | 35.2 | 30.5 | 0.46 / 0.56 / 0.59 | [S] |
| 5.2 | Geom13sb, same field, **no coil material** | 4 | none | 65.2 | 40.4 | 33.7 | 0.55 / 0.65 / 0.65 | [S] |
| 5.3 | Geom13h, coils filled with LiH₂ (11 g/cm²) | 4 | LiH₂ | 29.7 | 21.8 | 21.1 | 0.25 / 0.35 / 0.41 | [S] |
| 5.3 | Geom13sc, **field off**, coils filled with LH₂ | 0 | LH₂ 11 g/cm² | 31.4 | 23.4 | 22.2 | 0.27 / 0.38 / 0.43 | [S] |
| 5.4 | Geom14-2T, 2 m DH barrel solenoids | 4 | Al coils (2 cm at 4 T) | 58.5 | 37.1 | 31.0 | 0.50 / 0.59 / 0.60 | [S] |
| 5.4 | Geom14-4T | 8 | Al coils | 55.2 | 35.9 | 30.4 | 0.47 / 0.58 / 0.59 | [S] |
| 5.4 | Geom14-8T | 16 | Al coils | 37.3 | 24.4 | 21.8 | 0.32 / 0.39 / 0.42 | [S] |
| 5.5 | Geom15, 12 racetrack MgB₂ coils + 5 DH endcap coils | 4.9 | coils | 55.5 | 35.3 | 31.4 | 0.47 / 0.57 / 0.61 | [S] |
| 5.7 | Geom14-2T vs Geom01 | 4 | — | — | — | — | fraction of spacecraft dose 0.79 / 0.82 / 0.84 | [S] |
| 5.7 | Geom14-8T vs Geom01 | 16 | — | — | — | — | 0.50 / 0.54 / 0.59 | [S] |

Table 5.6 (barrel region only, BFO): Geom02 19 T·m 19.2 cSv (12.5 t in simulation); Geom13sc LH₂ 17.3 (27.9 t);
Geom14-2T 4 T·m 29.3 (4.8 t); Geom14-8T 16 T·m 16.8 (19.3 t); Geom15 4.9 T·m 26.7 (24.1 t). Solar max: Geom14-2T barrel
BFO 20.6 (−30 %). Field-only effects stated [S]: "4 Tm B field without the presence of the coils would reduce by a
factor of 2 the HZE, but would not affect significantly p, He"; with LH₂ in the coils the 4 T·m field adds only ≈ 10 %
(Table 5.3: BFO 21.8 vs 23.4 → on/off = 0.93 [I]).
Magnet data: Table 4.2 racetrack toroid 5 T·m: overall current density **117 A/mm²**, 2.92 MA per coil, ⟨∫B dl⟩ = 4.899
T·m; Table 4.4 masses 4/5/6/10 T·m = 40.0/46.4/58.0/149 t (coils 21.5/26.4/27.5/62.9 t, structure 18.6/20/30.5/85.6 t);
Table 6.1 system 46.3–48.2 t. Stored energies: NOT FOUND. Quoted from Hoffman et al. 2005 (p. 30): double toroid
9.2 T × 1.7 m (15.6 T·m), magnet mass 400–1600 t, LHe 52–75 t, **stored energy 16 GJ** → 10–40 MJ/t [I].

## 6. Spillantini et al. 2007, Radiat. Meas. 42, 14–23 (doi:10.1016/j.radmeas.2006.04.028)

Paywalled; only abstract-level records found (DLR elib 48229, INIS, CERN 1059894). **Dose tables NOT FOUND.**

---

## 7. Synthesis

### 7.1 Dose reduction vs bending power (fraction of the dose of the *same hull without field*)

Sorted by bending power. "Field-only" = same geometry and material with the field switched off (the clean comparison);
"vs vessel" = compared with the bare habitat (includes the passive effect of the coil/structure mass).

| B·L (T·m) | shield type, code | dose quantity | fraction (field on / field off) | comparison type | source |
|---|---|---|---|---|---|
| 1 (1 T × 1 m, 20 m tall) | solenoid, HZETRN2020 | point DE | 0.93 (477/514) | vs vessel (model mass ≈ 21 t included) | Hesse 2025 text §4 [S] |
| 2 (DH solenoid toroid) | Geant3 | BFO | ≈ 0.90 field alone; 0.78 field + 1 cm Al coils | field-only (text) | SR2S Table 3 text [S] |
| ≈2 (1.56 T × 1.25 m) | solenoid, HZETRN2020 | point DE | 0.88 | vs vessel | Hesse Fig 6 [D] |
| 4 (DH, LH₂-filled coils) | Geant3 | BFO | 0.93 (21.8/23.4) | field-only | ARSSEM Table 5.3 [I] |
| 4 (DH Geom14-2T) | Geant3 | BFO | 0.82 (37.1/45.2) | vs 4 g/cm² vessel (coils included) | ARSSEM Table 5.7 [S] |
| 4 → 8 (Geom14 2 T → 4 T) | Geant3 | BFO | 0.97 (35.9/37.1) | field doubled, coils thicker | ARSSEM Table 5.4 [I] |
| 4 → 16 (Geom14 2 T → 8 T) | Geant3 | BFO | 0.66 (24.4/37.1) | field ×4, coils thicker | ARSSEM Table 5.4 [I] |
| 5.3 (min-mass 400 contour) | solenoid, HZETRN2020 | point DE | 0.78 | vs vessel | Hesse Fig 6 [D] |
| 6.3 (6+1 solenoid, 1 T × 8 m) | Geant3 | skin/BFO/body | 0.97 / 0.95 / 0.95 | field-only | SR2S Table 7 [S] |
| 6.3 | Geant4 | skin/BFO/body | 0.91 / 0.92 / 0.91 | field-only | SR2S Table 9 [S] |
| 8 (6+1, Phase II habitat 40 mm Al) | Geant3 | — | ≈ 0.95 | field-only | MAARSS II §13 text [S] |
| 8 (min-mass 350 contour) | solenoid, HZETRN2020 | point DE | 0.68 | vs vessel | Hesse Fig 6 [D] |
| 8 (CCT toroid, 96 t) | Geant4 | skin/BFO/body | 0.79 / 0.76 / 0.79 | field-only | SR2S Table 13 [S] |
| 8 (CCT) | Geant4 | body, p+He only | 0.76 (Table) / 0.79 (Fig 13) | field-only | SR2S T15 [S] / Fig 13 [D] |
| ≈10 (min-mass 300 contour) | solenoid, HZETRN2020 | point DE | 0.58 | vs vessel | Hesse Fig 6 [D] |
| 11.5 (CCT, 137 t) | Geant4 | body, p+He | 0.63 (Table) / 0.68 (Fig 13) | field-only | SR2S [S]/[D] |
| 14.4 (min-mass 250 contour) | solenoid, HZETRN2020 | point DE | 0.49 | vs vessel | Hesse Fig 6 [D] |
| 15 (3 T × 5 m) | solenoid, HZETRN2020 | point DE | 0.48 (246/514) | vs vessel | Hesse text [S] |
| 8 → 20 (6+1 array) | Geant3 | skin/BFO/body | 0.65 / 0.69 / 0.67 | field 2.5× (both on) | MAARSS Table 8.1 [S] |
| 22.5 (min-mass 200 contour) | solenoid, HZETRN2020 | point DE | 0.39 | vs vessel | Hesse Fig 6 [D] |
| 23 (CCT, 137 t) | Geant4 | body, p+He | 0.52 (Table) / 0.55 (Fig 13) | field-only | SR2S [S]/[D] |
| 23 (CCT) | Geant4 | BFO | ≈ 10 cSv vs 21.9 off → ≈ 0.46; "field = 50 % of total reduction" | field-only (text) | SR2S §7.4 [S]/[I] |
| 50 (CCT, hypothetical) | Geant4 | body, p+He | 0.38 | field-only | SR2S Fig 13 [D] |
| 100 (CCT, hypothetical) | Geant4 | body, p+He | 0.29 | field-only | SR2S Fig 13 [D] |
| 100 (10 T × 10 m, 20 m tall) | solenoid, HZETRN2020 | point DE | 0.37 (188/514) | vs vessel | Hesse text [S] |
| (for contrast, in hand) 8 / 20 / 50 / 100 T·m cutoff-only, no material, no endcaps | HZETRN, MAARSS II Table A.3 | point DE | 0.66 / 0.24 / 0.076 / 0.019 | pure cutoff | already in hand |

Readings: (i) with realistic material and 4π geometry the field-only reduction is **≈ 5–10 % at 6–8 T·m for solenoids**
(SR2S T7/T9, MAARSS) and **≈ 25 % at 8 T·m for the massive toroid** (SR2S T13), rising to ≈ 50 % at 23 T·m and only
≈ 70 % at 100 T·m for protons+He; (ii) Hesse's HZETRN point-dose model, which includes the shield's own mass and the
unshielded endcaps, gives 0.78 at 5 T·m, 0.58 at 10 T·m, 0.39 at 22 T·m and saturates at ≈ 0.37 by 100 T·m — the
endcap floor (≈ 234 of 514 mSv/yr for 10 m shields, Fig 8) dominates the saturation; (iii) the cutoff-only Table A.3
values are 2–20× too optimistic above ≈ 10 T·m and must not be used as a dose proxy without material and leakage terms.

### 7.2 Mass vs bending power and stored energy

| config | B·L (T·m) | mass (t) | stored energy (MJ) | MJ/t | tags / notes |
|---|---|---|---|---|---|
| Hoffman 2005 double toroid, 9.2 T × 1.7 m (AMS-02 extrapolation) | 15.6 | 400–1600 | 16,000 | 10–40 | [S] via ARSSEM p. 30 |
| MAARSS 6+1, 1 T × 8 m dia × 20 m, 6 coils | 8 | 36 / 45 / 49.5 | 6 × 410 = 2,460 | 68 / 55 / 50 | energy [S] per coil; total and MJ/t [I] |
| MAARSS 6+1, 2.5 T × 8 m × 20 m | 20 | 72 (if this option) | 6 × 2,520 = 15,120 | 210 | [S]/[I] |
| MAARSS 6+1, 1 T × 20 m dia × 30 m | 20 | NOT FOUND | 6 × 4,580 = 27,480 | — | |
| MAARSS 6+1, 1.5 T × 16.7 m × 25 m | 25 | NOT FOUND | 6 × 5,440 = 32,640 | — | |
| ARSSEM racetrack toroid 12 coils | 4 / 5 / 6 / 10 | 40.0 / 46.4 / 58.0 / 149 | NOT FOUND | — | masses [S]; J = 117 A/mm² |
| SR2S CCT (MgB₂) | 8 / 11.5–23 | 95.8 / 137 | NOT FOUND | — | masses in hand |
| Washburn/MAARSS Fig 15.2, 1 T × 10 m (r_i 4 m, 20 m long) | 10 | 54 (Table 15.1) / 60 [D] | 4,500 [I: B²/2μ0 × π(14²−4²)×20 m³, uniform annulus] | 75–83 | energy is a model-free estimate, not stated by the source |
| same model, 2 T × 10 m | 20 | 140 [D] | 18,000 [I, same formula] | 129 | |
| same model, 4 T × 4.75 m | 19 | 170 [D] / ≈ 200 [S] | 24,200 [I] | 120–140 | |
| same model, 10 T × 2 m | 20 | 311 [D] | 50,000 [I] | 160 | |
| Hesse 2025 Fig 6/7, 20 m tall: 1 T × 8 m | 8 | 51 [D] | 3,200 [I] | 63 | mass includes 4/π coil-field factor; energy for the averaged field |
| 2 T × 4 m | 8 | 75 [D] | 4,800 [I] | 64 | |
| 3 T × 5 m | 15 | 163 [D] | 14,600 [I] | 90 | |
| 4 T × 5 m | 20 | 237 [D] | 26,000 [I] | 110 | |
| 5 T × 5 m | 25 | 314 [D] | 40,600 [I] | 129 | |
| 10 T × 10 m | 100 | ≈ 2,450 [D] | 450,000 [I] | ≈ 184 | |
| Hesse minimum-mass envelope | — | m_min ≈ 5.18·10^(2.86 r) t | — | — | [S], r = fractional reduction vs 514 mSv/yr |
| Singleterry 2015 fit (in hand) | BL | 3·BL + 12 | — | — | for comparison: 8 T·m → 36 t, 20 → 72 t (= MAARSS Table 8.1 headers) |

Readings: engineering studies cluster at **≈ 50–70 MJ/t for 1 T-class, 8–10 m solenoids**, rising to ≈ 130–200 MJ/t
for 2.5–5 T coils (mass ∝ B² D² h in the hoop term, Hesse Eq. A.4, while energy ∝ B² × volume — so MJ/t grows with B
at fixed geometry only through the superconductor and thermal terms); the AMS-02-extrapolated toroid of Hoffman 2005 is
an order of magnitude heavier per MJ. Hesse's Fig 7 shows the minimum mass for a given reduction rising roughly as
10^(2.86 r): 50 % reduction ≈ 140–190 t, 60 % ≈ 260–310 t, 70 % ≈ 500–600 t (20 m-tall or taller shields).

### 7.3 Pitfalls when combining these numbers

1. **Different habitats and dose points.** Hesse/Washburn: point dose in water at the endcap centreline of a 12 g/cm²
   Al sidewall / 25 g/cm² endcap cylinder (HZETRN 2010 → 2020; MAARSS adds 1.36 g/cm² water). ARSSEM/SR2S: skin/BFO/body
   in six water cylinders inside a 4 g/cm² Al (Columbus-like, ARSSEM) or NIAC 18 mm → 40 mm Al habitat, barrel-region
   acceptance only (≈ 75 % of 4π). Zero-field references therefore differ: 514 mSv/yr (Hesse vessel-only, HZETRN2020),
   737 mSv/yr (MAARSS Table A.3, bare point), 45.2 cSv BFO (ARSSEM Geom01), 25.6 cSv BFO (NIAC habitat, Geant4),
   21.9 cSv BFO (CCT field off, Geant4). Compare *fractions*, never absolute doses, across sources.
2. **End-cap leakage.** No solenoid design shields the endcaps: Hesse Fig 8's 10 m shields have a 234 mSv/yr floor
   (≈ 45 % of the vessel-only dose); SR2S Table 6 gives endcap doses 24.5/14.2/13.1 cSv vs barrel 45.5/30.9/23.2 for the
   6+1; MAARSS' fringe field helps only SEP protons. Hesse's 20–50 m shields reduce leakage by overhanging the 10 m
   habitat, which is why taller shields win at high reduction (Fig 7).
3. **Code and physics-list differences.** Geant3 vs Geant4 free-space BFO 62.4 vs 43.9 cSv/yr (SR2S Table 8);
   secondaries 10 % vs 30–40 % of dose; Z > 2 share of BFO 73 % vs 60 %. Field-only reductions for the same 6+1 shield:
   0.95 (G3) vs 0.92 (G4). HZETRN 2010 → 2020 and the original → updated Hesse model shift doses by −20 to +60 mSv/yr
   and masses by +20–60 % (Fig 6 right panel). ARSSEM/MAARSS Geant3 doses were produced with the "AMS code" (Geant3).
4. **"Bending power" means different things.** Hesse/Washburn: B × D with D the radial thickness of a uniform annular
   field (gap-filled; the 4/π bore-field correction applies to mass only). MAARSS: nominal 1 T × 8 m coil *diameter*
   = 8 T·m, whereas SR2S quotes the *average* field integral across the 8 m coil, 6.3 T·m, for the same hardware.
   ARSSEM: ⟨∫B dl⟩ over the toroid (4.899 T·m for the "5 T·m" racetrack); Geom14 "2 T/4 T/8 T" = 4/8/16 T·m for 2 m
   coils. SR2S CCT 8/11.5/23 T·m: toroidal field × radial extent; the 50 and 100 T·m points keep the 23 T·m geometry
   and mass. The MAARSS Table A.3 cutoff table (in hand) is B × L of a uniform slab with no material.
5. **Shield material is part of the "passive" dose.** In SR2S the 96 t CCT removes most Z > 2 dose passively (field share
   of the total reduction only 24 % at 8 T·m); in ARSSEM the Al coils *raise* p/He dose while cutting HZE; in Hesse the
   smeared shield mass is transported by HZETRN and thick Al/HDPE build-up explains the non-monotonic passive curves.
6. **Masses are not like-for-like.** "Msim" (material in the Monte Carlo) vs "Meng" (engineering estimate) differ by up
   to 4× (SR2S Table 2: 11.2 vs 47.2 t); MAARSS Fig 15.2 masses exclude radiators and solar arrays (11 % of the 1 T × 10 m
   total); MAARSS "36 t / 72 t" headers vs 45 t cold mass vs 49.5 t engineering for the same 8 T·m shield.
7. **Stored energies.** Only MAARSS states them (per coil, ×6 for the shield). All other MJ figures above are [I] from
   B²/2μ0 × annulus volume and ignore the field enhancement inside the coils (×(4/π)² ≈ 1.6 in Hesse's convention) and
   fringe fields — treat them as lower bounds for the coil-stored energy.
