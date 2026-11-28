# Transport-code benchmarks for passive shielding (retrieved 2026-11-25)

Published dose-vs-depth results from full transport codes (HZETRN/BRYNTRN, OLTARIS, FLUKA, Geant4,
HETC-HEDS, MCNP6, PHITS) collected to (a) validate the primary-proton-only Bethe model in
`simulation/passive.py` and (b) quantify the secondary (neutron, target-fragment, π/EM) contribution it omits.
[S] = stated by the source as printed, [D] = derived here from the source's own numbers, [I] = inference.
Raw text of every source is in `sources_txt/` (file named in each section). Nothing in this file comes
from memory; values the sources only plot (no table) are marked "figure only".

## Scope

- SPE: August 1972 (King 1974 exponential, NASA Langley fit, Band fit), October 1989 (summed Band fits of
  the 19/22/24 Oct events = the proposed NASA design-basis spectrum; also Xapsos/GOES and the older
  exponential-in-rigidity fit), September 29 1989, February 1956 (Webber spectrum; "1956 event" of
  Townsend 1988), plus HZETRN doses in Al for the 1976 and 2006 GLEs and 2005 sub-GLEs.
- GCR: 1977 solar minimum (Badhwar–O'Neill 1996/2010 variants) and solar maximum, Al and polyethylene
  (PE) from 0 to 100 g/cm², HZETRN2005/2010/2015, OLTARIS, Monte Carlo ensemble.
- Active-vs-passive statements with numbers for the same spectra (MAARSS, Singleterry 2015,
  Ambroglini 2016, Hesse-Withbroe 2025, Choutko/ARSSEM already in `active_shielding_literature.md`).
- Units as printed: cGy / rad (1 rad = 1 cGy), cSv / rem (1 rem = 1 cSv), cGy-Eq (NASA short-term limit
  unit = absorbed dose × RBE, RBE = 1.5 for protons), mSv/yr, mSv/day.

## 1. SPE benchmarks

### 1.1 August 1972 and February 1956 — slab, 5-cm tissue depth (BFO proxy), BRYNTRN

Townsend, Nealy, Wilson, NASA TM-100620 (1988), `sources_txt/townsend1988_tm100620_spe_depth_dose.txt`.
BRYNTRN, slab ("equivalent to isotropic incidence on spherical shells"), ICRP-26 Q, dose evaluated at 5 cm
tissue behind the shield, quality factor 20 assigned to all target fragments and recoils ("major
shortcomings" listed by the authors). The "Protons" column includes incident and secondary protons; the
"HZE" column is target-fragment + recoil contribution. Spectra: the TM's ref. 2 (not reproduced). [S]

| event | shield | g/cm² | protons (rem) | HZE (rem) | total dose eq (rem) | total dose (rad) | HZE share of H [D] |
|---|---|---|---|---|---|---|---|
| Aug 1972 | water | 1 | 287.8 | 23.1 | 310.9 | 288 | 7 % |
| Aug 1972 | water | 2 | 222.5 | 18.7 | 241.2 | 222.8 | 8 % |
| Aug 1972 | water | 5 | 113.8 | 10.8 | 124.6 | 114 | 9 % |
| Aug 1972 | water | 10 | 45.5 | 5.2 | 50.7 | 45.7 | 10 % |
| Aug 1972 | water | 15 | 21.0 | 2.9 | 23.9 | 21.1 | 12 % |
| Aug 1972 | water | 20 | 10.6 | 1.8 | 12.4 | 10.7 | 15 % |
| Aug 1972 | water | 30 | 3.2 | 0.8 | 4.0 | 3.2 | 20 % |
| Aug 1972 | water | 50 | 0.4 | 0.3 | 0.7 | 0.43 | 43 % |
| Aug 1972 | Al | 1 | 306.5 | 24.5 | 331.0 | 306.7 | 7 % |
| Aug 1972 | Al | 5 | 144.9 | 13.5 | 158.4 | 145.2 | 9 % |
| Aug 1972 | Al | 10 | 67.6 | 7.5 | 75.1 | 67.7 | 10 % |
| Aug 1972 | Al | 20 | 19.7 | 3.2 | 22.9 | 19.8 | 14 % |
| Aug 1972 | Al | 50 | 1.4 | 0.7 | 2.1 | 1.4 | 33 % |
| Feb 1956 | water | 5 | 29.3 | 9.2 | 38.5 | 29.8 | 24 % |
| Feb 1956 | water | 10 | 23.2 | 8.3 | 31.5 | 23.6 | 26 % |
| Feb 1956 | water | 20 | 17.7 | 7.1 | 24.8 | 18.1 | 29 % |
| Feb 1956 | water | 50 | 9.9 | 4.6 | 14.5 | 10.1 | 32 % |
| Feb 1956 | Al | 5 | 31.9 | 9.7 | 41.6 | 32.3 | 23 % |
| Feb 1956 | Al | 20 | 20.0 | 8.0 | 28.0 | 20.4 | 29 % |
| Feb 1956 | Al | 50 | 12.7 | 6.0 | 18.7 | 13.0 | 32 % |

(Nov 1960 and composite Al/water shields are in the source file, Tables I–V.) In absorbed dose the HZE
column is ≤ 1 % of the total at every depth (e.g. Aug 1972 water 5 g/cm²: 0.5 of 114 rad) [D] — the
target-fragment term matters for dose equivalent (through Q = 20), not for dose. Water beats Al at equal
areal density at every thickness: Aug 1972 at 10 g/cm², 50.7 vs 75.1 rem [S]. Design statements [S]: "To
reduce the estimated dose equivalents below the astronaut annual limit of 50 rem, approximately 10 g/cm2
of water shielding or 13 g/cm2 of aluminum shielding is required. The August 1972 flare is the limiting
event"; for the 30-day 25 rem limit "20 g/cm2 of water or 28 g/cm2 of aluminum", limited by Feb 1956.

### 1.2 October 1989 (summed Band) and August 1972 (King) — sphere, organ doses, OLTARIS

Townsend, de Wet, Zaman, ICES-2018-240 (2018), `sources_txt/townsend2018_ices240_oct1989_al_pe_organ_doses.txt`
(the ICES version of Townsend et al., Life Sci. Space Res. 17, 32–39, 2018, whose journal text could not be
fetched — Elsevier captcha). OLTARIS (HZETRN), spherical shell 0.1–20 g/cm² of Al or PE, CAM/CAF
phantoms; Oct 1989 = sum of Band fits of 19a/19b/22/24 Oct (Table 1 parameters identical to Raukunen's
GLE 43/43ESP/44/45 used in `simulation/gcr.py`), Aug 1972 = King J(>E) = 7.9e9 exp((30−E)/26.5). Skin,
eye and BFO in cGy-Eq (= cGy × 1.5); effective dose in cSv. [S]

Female (CAF):

| spectrum | shield | g/cm² | skin cGy-Eq | eye | BFO cGy-Eq | CNS cGy | heart cGy | E cSv |
|---|---|---|---|---|---|---|---|---|
| Oct 1989 | Al | 0.4 | 3719 | 874 | 136 | 68 | 59 | 229 |
| Oct 1989 | Al | 1 | 1346 | 562 | 114 | 62 | 55 | 144 |
| Oct 1989 | Al | 5 | 176 | 142 | 57 | 38 | 38 | 59 |
| Oct 1989 | Al | 10 | 71 | 66 | 34 | 24 | 26 | 37 |
| Oct 1989 | Al | 20 | 28 | 28 | 18 | 22 | 16 | 23 |
| Oct 1989 | PE | 1 | 868 | 446 | 104 | 59 | 53 | 119 |
| Oct 1989 | PE | 5 | 113 | 99 | 46 | 32 | 33 | 46 |
| Oct 1989 | PE | 10 | 45 | 44 | 25.5 | 18 | 21 | 27 |
| Oct 1989 | PE | 20 | 17 | 17 | 12 | 8 | 11 | 14 |
| Aug 1972 King | Al | 0.4 | 3696 | 1606 | 260 | 111 | 71 | 338 |
| Aug 1972 King | Al | 1 | 2169 | 1164 | 213 | 96 | 63 | 252 |
| Aug 1972 King | Al | 5 | 376 | 279 | 74 | 41 | 30 | 81 |
| Aug 1972 King | Al | 10 | 103 | 84 | 28 | 16 | 15 | 35 |
| Aug 1972 King | Al | 20 | 18 | 17 | 8 | 4 | 6 | 15 |
| Aug 1972 King | PE | 1 | 1625 | 964 | 188 | 88 | 58 | 213 |
| Aug 1972 King | PE | 5 | 212 | 168 | 49 | 28 | 22 | 53 |
| Aug 1972 King | PE | 10 | 46 | 40 | 15 | 9 | 9 | 19 |
| Aug 1972 King | PE | 20 | 6 | 6 | 4 | 2 | 3 | 7 |

Male (CAM) values are within a few per cent of these for ≥ 5 g/cm² (Tables 8–11 in the source file; e.g.
Oct 1989 Al 10: BFO 33, E 39; PE 10: BFO 24, E 27). Caveat: Table 7 of the paper is headed "Al Shield"
but is the PE case (text and identical Table 11 values). Statements [S]: "polyethylene reduces organ dose
and effective doses, compared to aluminum, by more than 20% for all shield thicknesses"; "the organ doses
are generally higher for the August 1972 event than for the October 1989 event series, except for the
thicker shields, where the doses from the October 1989 series are more than 50% higher"; "a storm shelter
on the order of 20 g cm-2 appears adequate to protect against short-term effects". Derived [D]: BFO PE/Al
ratio at 10 g/cm² = 0.75 (Oct 1989) and 0.54 (Aug 1972); at 20 g/cm² = 0.67 and 0.50.

### 1.3 August 1972 — King vs NASA Langley vs Band representations, Al sphere, FAX phantom

Townsend, de Wet, Zaman, ICES-2019-35 (2019), `sources_txt/townsend2019_ices35_aug1972_king_larc_band.txt`.
OLTARIS, Al sphere 0.4–20 g/cm², female FAX phantom, cis-lunar; Band parameters 4 Aug (J0 6.47e10,
R0 71.3 MV, γ1 0.869, γ2 7.95) + 7 Aug (6.34e6, 298 MV, 3.26, 6.27). Units Gy-Eq (Gy for CNS). [S]

| Al g/cm² | skin King / LaRC / Band | BFO King / LaRC / Band | CNS King / LaRC / Band |
|---|---|---|---|
| 0.4 | 46.3 / 35.4 / 144 | 2.1 / 2.1 / 1.6 | 1.00 / 1.14 / 0.51 |
| 1 | 26.3 / 21.2 / 39.8 | 1.7 / 1.7 / 1.11 | 0.89 / 1.01 / 0.44 |
| 5 | 4.3 / 4.2 / 2.46 | 0.59 / 0.68 / 0.31 | 0.37 / 0.46 / 0.20 |
| 10 | 1.1 / 1.3 / 0.64 | 0.22 / 0.28 / 0.14 | 0.15 / 0.20 / 0.10 |
| 20 | 0.18 / 0.24 / 0.12 | 0.06 / 0.08 / 0.06 | 0.03 / 0.05 / 0.03 |

"the organ doses for the internal organs (BFO, CNS, and heart) are approximately half those obtained with
the King and NASA Langley parameterizations" for the Band fit [S]. Note the phantom dependence: King BFO
at 5 g/cm² Al is 59 cGy-Eq here (FAX) vs 74 cGy-Eq in 1.2 (CAF) [D].

Independent confirmation of the King-vs-Band gap in a habitat geometry (OLTARIS, male phantom, HDU
habitat): Walker et al. 2013 (`sources_txt/ntrs20140000593.txt`, Table 1) effective dose in crew quarters
450 (Xapsos 95 %), 311 (Aug 1972 King), 190 (Aug 1972 Band), 106 (Sept 1989 OLTARIS), 102 (Sept 1989
Band) mSv; RadWorks 2015 (`sources_txt/radworks2015_spe_effective_dose_table.txt`, Table 1, treadmill
location) 161 (Aug 72 King), 108 (Aug 72 Band), 71 (Sept 89 OLTARIS), 63 (Sept 89 Band), 221 (Oct 89
Xapsos–GOES), 275 (one-year 95th percentile Xapsos–ESP) mSv [S].

### 1.4 August 1972 in Al vs polyethylene structures — BRYNTRN + CAM

Wilson, Cucinotta, Kim, Shinn, Jones, Chang (NTRS 20040100724),
`sources_txt/wilson2004_aug1972_al_vs_pe_organ_doses.txt`, Tables 3–4, cSv (cGy), IMP-8 fluence. [S]

| structure (g/cm²) | Al skin | Al BFO | PE skin | PE BFO |
|---|---|---|---|---|
| space suit (0.4) | 9350 (4830) | 217 (157) | 6770 (3620) | 212 (151) |
| pressure vessel (1) | 3560 (2120) | 180 (130) | 2510 (1540) | 174 (120) |
| equipment room (5) | 427 (294) | 65 (47) | 267 (184) | 50 (34) |
| shelter (10) | 110 (76) | 24 (17) | 58 (40) | 16 (10) |

Dose-equivalent/dose ratio at BFO [D]: 1.38–1.41 (Al), 1.40–1.6 (PE), i.e. Q well above 1 even for a
proton event because of target fragments. "a shelter with 10 g/cm2 of aluminum will provide sufficient
shielding to meet the 30 day limits" [S].

### 1.5 September 29 1989 — HZE contribution, HZETRN + CAM

Kim et al., NASA/TP-1999-209320, `sources_txt/kim1999_sep1989_hze_tables.txt` (Tables 2–3; the later
conference version `sources_txt/kim2004_sep1989_local_tissue.txt` Table 1 repeats the dose-equivalent
table). Al: space suit 0.3, pressure vessel 1, equipment room 5 g/cm². [S]

| quantity | suit | vessel | room |
|---|---|---|---|
| skin dose, cGy (Z=1 / total) | 780.9 / 890.0 | 296.0 / 306.6 | 39.9 / 40.6 |
| skin dose eq, cSv (Z=1 / Z=2 / total) | 1738 / 1149 / 2952 | 554 / 82 / 643 | 57.7 / 6.6 / 64.7 |
| BFO dose, cGy (total) | 28.0 | 23.8 | 13.3 |
| BFO dose eq, cSv (Z=1 / total) | 37.8 / 42.2 | 31.4 / 35.1 | 16.8 / 19.3 |

Helium (Z = 2) is 39 % of skin dose equivalent in a suit but < 10 % at BFO; Z ≥ 3 is negligible [D].

### 1.6 October 1989 Band fit — layered Al/HDPE, HZETRN 2005 vs FLUKA

Atwell, Koontz, Reddell, Rojdev, AIAA Space 2010 (NTRS 20100030502),
`sources_txt/atwell2010_oct1989_band_layered_shields.txt`. Absorbed dose at the centre of a hemisphere
(lunar surface, 2π) and the free-space (4π) value; combined 19–24 Oct 1989 Band spectra. [S]

| lay-up | areal density | free-space dose, cGy | lunar-surface dose, cGy |
|---|---|---|---|
| Al 10 / HDPE 10 / Al 10 | 30 | 8.9 | 4.45 |
| C-fibre 10 / HDPE 10 / C-fibre 10 | 30 | 7.3 | 3.65 |
| Al 10 / HDPE 10 | 20 | 16.66 | 8.33 |
| Al 6 / HDPE 10 | 16 | 22.90 | 11.45 |
| GCR 1977 solar min, Al 10 / HDPE 10 | 20 | 0.0400 cGy/day | 0.0200 cGy/day |

"the exponential in rigidity fit to the Oct 1989 SPE spectra … considerably underestimates the radiation
exposure when compared with the Band function fit" — Al/HDPE/Al 30 g/cm²: 0.80 vs 4.45 cGy (lunar
surface) [S], a factor 5.6 [D]. "FLUKA results were within 18-27% of the HZETRN" [S]. "placing the
polyethylene external to the aluminum always produces a significantly lower dose than placing the aluminum
external to the polyethylene" [S]. SPE total "was 2 to 3 orders of magnitude greater than the solar
minimum GCR dose over a range of shielding mass thicknesses ranging from 14 to 20 g/cm2" [S].

### 1.7 Smaller events in Al slabs — HZETRN 2005 (already on file)

Atwell et al., ICES 2015 sub-GLE report, `sources_txt/nasa_subgle_band_fits.txt` Table 2, cGy(Si) in Al
slabs: 2006 Dec 13 GLE 24.57 / 8.527 / 3.461 / 1.231 / 0.2282 at 2 / 5 / 10 / 20 / 50 g/cm²; 2005 Sept 7
sub-GLE 37.39 / 8.767 / 2.801 / 0.7995 / 0.1256; 1976 Apr 30 GLE 4.406 / 1.338 / 0.4988 / 0.1656 / 0.029 [S].
Useful as pure-proton Band-spectrum slab benchmarks with the same Band form as our code [I].

### 1.8 Code-to-code comparison for an SPE — February 1956 Webber spectrum

Heinbockel, Slaba et al., NASA/TP-2009-215560, `sources_txt/heinbockel2009_webber1956_code_comparison.txt`.
20 g/cm² Al slab followed by 30 g/cm² water; HZETRN vs HETC-HEDS vs FLUKA. Curves only (figures 3–4);
quantitative comparison given as RMS over depth [S]: dose RMS HZETRN–HETC 0.176 cGy, HZETRN–FLUKA 0.212
cGy, FLUKA–HETC 0.043 cGy; dose equivalent RMS HZETRN–HETC 1.085 cSv, HZETRN–FLUKA 0.184 cSv, FLUKA–HETC
1.008 cSv. "The low energy (< 20 MeV) neutrons contribute to the dose equivalent next to only the primary
source protons"; with updated neutron conversion factors "the total dose equivalent from HETC-HEDS
increases by approximately a factor of 1.25" and the three codes then agree [S]. HZETRN "does not transport
… pions, muons, positrons, electrons, and photons" [S]. The absolute dose values behind 20 g/cm² Al are not
tabulated — NOT FOUND as numbers.

Adams et al., COSPAR 2010 (`sources_txt/adams2010_cospar_code_comparison.txt`): Oct 1989 and Jan 2005 SPE
and 1977 GCR, Al and CH₂ slabs and a 10 g/cm² spherical shell (r = 150 cm), HZETRN(1995/2005), UPROP,
FLUKA, Geant4: "FLUKA, Geant4 & HZETRN are consistent in dose, some difference in dose equivalent";
"HZETRN results are close to Monte Carlo results, except for neutrons" [S]. Slides only, no numbers.

### 1.9 Deep-slab check values

Slaba, Blattnig, Badavi, NASA/TP-2010-216213 (`sources_txt/slaba2010_tp216213_table2.txt`, Table 2),
corrected HZETRN at 100 g/cm²: Aug 1972 King SPE 0.328 cGy in Al, 0.0618 cGy in water; 1977 GCR
0.0472 cGy/day in Al, 0.0378 cGy/day in water [S].

Mars surface (atmosphere as CO₂ shield; CP-3360 Simonsen chapter, `sources_txt/cp3360_shielding_strategies_excerpts.txt`,
Table 7; BRYNTRN/HZETRN, 2π sky, low-density model gives 16.0 g/cm² CO₂ overhead rising to 59.6 g/cm² at 75° zenith): BFO
dose equivalent at 0 km, Aug 1972 2.2–4.6 cSv, Oct 1989 1.2–2.7, Sept 1989 1.0–2.0, Feb 1956 8.5–9.9 cSv;
GCR solar min 10.5–11.9 cSv/yr, solar max 5.7–6.1 cSv/yr (range = high/low density atmosphere) [S].

## 2. GCR benchmarks

### 2.1 Tabulated dose equivalent vs depth

| environment / code | geometry | shield | depth g/cm² | dose equivalent | source |
|---|---|---|---|---|---|
| 1977 solar min, HZETRN | slab, point | none | 0 | 120 cSv/yr | Wilson et al. (NTRS 20040110318) Table I [S] |
| same | | Al | 1.5148 | 130.9 cSv/yr | same |
| same | | PE | 1.5148 | 113.1 cSv/yr | same |
| same | | Al | 5 | 113.9 cSv/yr | same |
| same | | PE | 5 | 86.4 cSv/yr | same |
| 1977 solar min, HZETRN/BRYNTRN+CAMERA, effective dose | sphere, phantom | Al | 5 | 1.03 Sv per Mars swing-by mission | Cucinotta, Kim, Ren 2006/07 Table 3a [S] |
| same | | Al | 20 | 0.87 Sv | Table 3b [S] |
| near solar max (φ = 1100 MV) + Aug 1972 SPE, effective dose | sphere, phantom | Al | 5 | 1.21 Sv | Table 4a [S] |
| same | | Al | 20 | 0.54 Sv | Table 4b [S] |
| solar min, BO'10, Geant4 (MAARSS) | 4 m habitat, 5.1 g/cm² Al, no field | Al | 5.1 | 737.4 mSv/yr | MAARSS Phase II Table A.3 [S] |
| solar min, HZETRN2020, φ = 481 MV | 3 m × 10 m habitat, pressure vessel only | Al | — | 514 mSv/yr | Hesse-Withbroe 2025 (see `active_shielding_literature.md`) [S] |
| solar min 1977, HZETRN 2005 | hemisphere | Al 10 + HDPE 10 | 20 | 0.040 cGy/day (free space), absorbed | Atwell 2010 Table 5 [S] |
| solar max | same | same | 20 | 0.006 cGy/day (lunar surface) | Atwell 2010 conclusions [S] |
| STS-81 measurement vs HZETRN/BRYNTRN | PE spheres with TEPC | PE | 0 / 1.934 / 4.322 / 7.903 / 12.68 | measured 0.479 / 0.441 / 0.316 / 0.371 / 0.290 mSv/day; calculated 0.521 / 0.400 / 0.368 / 0.322 / 0.298 | Cucinotta & Wilson (NTRS 19990040264) Table I [S] |
| Mars surface, solar min / max | MEREM (Geant4) vs HZETRN (ISO, Matthiä, BON2010 GCR) | atmosphere | — | 273.8 vs 252.5 / 245.8 / 224.5 mSv/yr; 156.4 vs 183.0 / 165.9 / 155.3 | Slaba 2013 Table 1 [S] |
| MSL/RAD cruise 2011–12, measured | inside MSL spacecraft | mixed | — | 1.8 mSv/day GCR average (JPL release); 0.66 ± 0.12 Sv round trip (abstract); 332 ± 23 µGy/day (Si) / 461 ± 92 µGy/day (plastic) | Zeitlin 2013; Guo 2015 [S] |

The Wilson Table I numbers give PE/Al dose-equivalent ratios of 0.86 at 1.5 g/cm² and 0.76 at 5 g/cm² [D]
("polyethylene is 16 percent more effective than aluminum … with only 1.5148 g/cm2" [S]). Shielding-mass
sensitivity from Cucinotta 2007 [S]: "At solar minimum, it is seen that a four-fold addition of mass
reduces the cancer risk by only about 15%"; "for heavy shielding (≥ 20 g/cm2), GCR dominates over SPE's".

### 2.2 Statements on the shape of the GCR dose-vs-depth curve (verbatim)

- Slaba, Mertens, Blattnig 2013 (`sources_txt/slaba2013_mars_shielding_optimization.txt`): "In free space,
  the exposure is reduced by about 45-65% for dose equivalent and 25-35% for effective dose over the first
  20 g/cm2 of shielding. In the case of aluminum, a clear minimum occurs in the dose equivalent-depth curve
  and a less pronounced minimum occurs in the effective dose-depth curve at about 45 g/cm2." (HZETRN-π/EM,
  BON2010, solar min, free-space curve plotted only.) On the Mars surface "dose equivalent values
  monotonically increase with aluminum thickness by 63% from 0 g/cm2 to 100 g/cm2 … For polyethylene, dose
  equivalent values are reduced by more than a factor of 2". [S]
- Norman et al. 2017 (`sources_txt/norman2017_thick_gcr_shielding_minimum.txt`), 1977 solar min, equal
  Al or PE slabs in front of and behind a 0.3 mm water target, FLUKA, Geant4, MCNP6, PHITS, 3DHZETRN:
  "The Monte Carlo benchmarks verified the existence of the local minimum in dose equivalent as a function
  thickness in aluminum shielding. 3DHZETRN, along with all Monte Carlo models, found the minimum to occur
  at smaller thickness nearer to 20 g/cm2. For polyethylene shielding … the minimum is extremely shallow or
  the dose equivalent simply flattens out after approximately 20 g/cm2." Earlier HZETRN2010: "the dose
  equivalent decreases until approximately 40 g/cm2 of aluminum shielding, after which the dose equivalent
  begins to increase". Curves only (Figure 3). [S]
- Norbury et al. 2019 (`sources_txt/norbury2019_advances_shielding_excerpts.txt`): "increased aluminum
  shielding beyond the minimum at 20 g/cm2 actually results in worse radiation protection, and adding a
  hydrogen rich shielding material, such as polyethylene or human tissue, beyond 20 g/cm2 has a only very
  small impact on astronaut exposure"; "the HZETRN2005 solution, which relied on the straight-ahead
  approximation and lacked the pion, muon, and EM components, significantly under-estimates exposure levels
  in both aluminum and polyethylene"; "at very large thicknesses beyond 100 g/cm2, the dose equivalent
  again falls monotonically". [S]
- Cucinotta, Kim, Chappell, NASA/TM-2012-217357 (`sources_txt/cucinotta_tm2012_217357_fig4_excerpt.txt`),
  Fig. 4b annual GCR effective dose vs Al and PE depth to 120 g/cm², solar min and max (figure only):
  "shielding only provides a minor reduction in GCR organ dose equivalent. Most of the reduction occurs in
  the first 20 g/cm2 of material at solar minimum. The reduced number of low energy particles at solar
  maximum reduces even this benefit from shielding. To significantly reduce GCR beyond this initial
  reduction would require several meters of hydrocarbon shielding." [S]
- Chancellor et al. 2018 (`sources_txt/chancellor2017_arxiv1710_07311_excerpt.txt`, review): "Aluminum
  shielding greater than 20-30g/cm2 could only reduce the GCR effective dose by no more than 25%. An
  equivalent mass of polyethylene would only provide about a 35% reduction in GCR dose." (their refs
  30–32) [S]
- MAARSS Phase II §7 (OLTARIS, 1977 solar min, spheres of Al / LH₂ / HDPE / water, 150 mSv criterion;
  `sources_txt/ntrs20130000761.txt` lines 3965–4060): "for a single launch of just shielding materials
  (89,375 lbm to TMI), if water or polyethylene is used, the mission length is recommended not to exceed
  130 days"; "for the 400 days in deep space … 24 heavy lift launches are needed of pure polyethylene";
  "for missions that last longer than 225 days, the same mass of polyethylene or water allow more days for
  a mission than liquid hydrogen" (density effect). Curves only. [S]
- Durante & Cucinotta 2011, Rev. Mod. Phys. 83, 1245 (`sources_txt/durante_cucinotta2011_rmp_abstract.txt`):
  only the abstract was accessible — "Passive shielding can be effective for solar particle events;
  however, it is limited for galactic cosmic rays (GCR)." Figure values NOT FOUND (paywall).

### 2.3 Code-to-code agreement for GCR

Heinbockel et al., NASA/TP-2009-215956 (`sources_txt/heinbockel2009_gcr1977_code_comparison.txt`): 1977
solar-min GCR on 20 g/cm² Al + 30 g/cm² water; per-element RMS differences over depth (units as printed,
"Gy/day" and "Sv/day" — likely cGy/cSv per day given GCR magnitudes [I]): H dose 0.0115 (HZETRN–HETC),
0.0119 (HZETRN–FLUKA), 0.0026 (HETC–FLUKA); H dose eq 0.0112 / 0.0124 / 0.0212; Fe dose eq 0.0005 /
0.0037 / 0.0043 [S]. Absolute values are figures only. Norman 2017: "The variation among the 3D models
relative to the average … is small and grows slightly with increasing shielding depth" [S]. Atwell 2010:
HZETRN vs FLUKA within 18–27 % (SPE) [S]. Slaba 2013: HZETRN within 20 % of Geant4-based MEREM on Mars [S].

## 3. Secondary-particle fractions relevant to a primary-only model

- SPE target fragments (Q = 20) are 7–15 % of 5-cm dose equivalent for Aug 1972 behind 1–20 g/cm² of
  water or Al, 20–43 % beyond 30 g/cm², and 23–32 % for the harder Feb 1956 spectrum at 5–50 g/cm²; in
  absorbed dose they are ≤ 1 % (Townsend 1988, Tables I–IV) [S, D].
- Dose-equivalent to dose ratio at the BFO for Aug 1972 in CAM phantom: 1.4–1.6 (Wilson, Tables 3–4) [D].
- For a SPE in 20 g/cm² Al + water: low-energy (< 20 MeV) neutrons are the second-largest contributor to
  dose equivalent after primary protons; neutron conversion-factor choice alone changes HETC's dose
  equivalent by ×1.25 (Heinbockel 2009 SPE) [S].
- GCR: "for hydrogen shielding, the GCR effective dose is larger than the point dose because target
  fragments in tissue contribute about 50% of the effective dose, even though very little secondary
  radiation is produced directly in the hydrogen shield" (Cucinotta 2007) [S]. The Al dose-equivalent
  minimum near 20 g/cm² is "primarily due to the build-up of secondary neutrons produced in the front and
  back shields. These neutrons produce high LET fragments with short range" (Norbury 2019) [S]; "all models
  show the production of nucleons and light ions as the main contributors to the build-up in exposure
  beyond the minimum" (Norman 2017) [S].
- Straight-ahead HZETRN2005 (the physics closest to a 1-D primary model with simple secondaries)
  "significantly under-estimates exposure levels in both aluminum and polyethylene" for GCR beyond ~20
  g/cm² (Norbury 2019) [S].
- Sept 1989 heavy ions: Z ≥ 2 give 39 % of skin dose equivalent in a 0.3 g/cm² suit, ~10 % at BFO, and
  < 1 % in absorbed BFO dose (Kim 1999) [D].

Implication for `simulation/passive.py` [I]: against the "Protons" columns of Townsend 1988 the Bethe
primary model should agree to within the secondary-proton share (not separated in the source); against the
total dose-equivalent columns it is expected to be low by ~10 % (Aug 1972, ≤ 20 g/cm²) to ~30 % (Feb 1956),
and it cannot reproduce the GCR minimum, which is a neutron/light-ion effect.

## 4. Active vs passive — published numbers for the same spectra

- MAARSS Phase I/II (`sources_txt/ntrs20130000761.txt` lines 5150–5165): "analysis was completed for a 6m
  diameter by 10m length cylindrical habitat that resulted in 141 metric tons of 75 cm thick polyethylene
  providing similar protection as that from a 6+1 expanding coil array at 8 Tm with a simulated mass of 36
  metric tons. The Blood Forming Organ (BFO) dose was ~50 mSv for a 180 hour SPE from October of 1989."
  (constant habitable volume, i.e. the PE is a 75 cm shell around the full habitat, not a storm shelter) [S].
  GCR: 8 Tm barrel-only BFO 309 mSv/yr, with "naked" end caps 451 mSv/yr; body dose 232 / 363 mSv/yr;
  "the reduction is not significant enough to provide significantly greater mission duration" [S].
- Singleterry et al., NASA/TP-2015-218689 (`sources_txt/singleterry2015.txt`): Table 1 — 8 Tm: body dose
  23.2 cSv/yr (magnetic region) / 36.3 (total), 36 t; 20 Tm: 15.5 / 32.1 cSv/yr, 72 t; linear fits
  BD = −0.35·IMF + 39.1 (total) and M = 3·IMF + 12 t. Table 2: 400-day Mars transit at 15 cSv — 2 SLS
  launches (active, 21.89 Tm, 77.67 t, end caps assumed perfect) vs 8.5 (polyethylene mass only) [S].
- Ambroglini et al. 2016 (`sources_txt/frontiers2016.txt`): "The 6 + 1 extendable solenoid shield results
  in a BFO dose equivalent of 23.6 cSv/y, the field is responsible for 8% of the total dose reduction. The
  dose level of the continuous-coil toroid configuration, 16.7 cSv/y, is 30% lower. The toroidal field
  contributes at the level of ~25% to the total dose reduction." [S] — i.e. most of the "active" reduction
  in those Geant4 models is the passive mass of coils and structure [I].
- Hesse-Withbroe & Arquilla 2025 (`sources_txt/hesse2025.txt` lines 522–527): "a supplementary active
  shield universally outperforms aluminum passive shields across all dose thresholds, and outperforms
  passive shields utilizing polyethylene when the requisite annual dose equivalent is below about 350
  mSv/yr (approximately a 60% reduction relative to the free space dose)." [S]
- Older claims (Choutko 31 t ≡ 800 t Al; ARSSEM 7 t shelter > 15 g/cm² passive for SPE; MAARSS II "does
  not offer dramatic improvements over passive shielding") are in `active_shielding_literature.md` §
  "Break-even statements". SR2S/Vuolo 2016 numbers for a PE-equivalent mass: NOT FOUND (unitn PDF link
  returned HTML; CORDIS summary only says "a factor two in reduction of the CR dose").

Confrontation with our result [I]: the only like-for-like SPE number (MAARSS, Oct 1989, BFO ≈ 50 mSv) is
for a 75 cm PE shell around a 6 m × 10 m habitat (141 t) versus a 36 t magnet; a storm shelter rather than
a whole-habitat shell is what our mass comparison assumes, so the two are not in conflict. Townsend 2018
shows that 10–20 g/cm² of PE (≈ 0.1–0.2 t/m²) already brings the Oct 1989 BFO dose to 25–12 cGy-Eq.

## 5. Caveats

1. Spectrum definitions differ: King 1974 exponential (J0 7.9e9, E0 26.5 MeV) vs NASA Langley fit vs
   Band fits (two-component Aug 1972); exponential-in-rigidity Oct 1989 fits of the 1989–92 Radiation
   Research papers "incorrectly extrapolated … above 100 MeV" and underestimate thick-shield doses by ×5–6
   relative to Band (Atwell 2010). The Band Oct 1989 sum is the harder spectrum; Aug 1972 King dominates
   below ~5 g/cm², Oct 1989 above ~10–20 g/cm².
2. Event-integrated fluences throughout (no peak-rate values here); MAARSS quotes a "180 hour" Oct 1989.
3. Geometry: Townsend 1988 is a slab with the dose at 5 cm tissue depth; Townsend 2018/2019 and RadWorks
   are spherical shells or habitats with CAM/CAF/FAX phantoms (organ doses); Atwell 2010 is a hemisphere
   on the lunar surface (2π) with a free-space 4π value. Phantom choice alone changes King BFO at 5 g/cm²
   Al from 59 (FAX) to 74 (CAF) cGy-Eq.
4. Units: cGy-Eq (NASA short-term limits, RBE 1.5) is not dose equivalent (Q(L)); rem/cSv in the 1988–99
   papers use ICRP-26 Q with Q = 20 for all target fragments; effective dose uses tissue weights.
5. Code generation matters for GCR: HZETRN2005 (straight-ahead, no π/EM) vs 2010 (bi-directional
   neutrons) vs 2015/3DHZETRN; the Al minimum moved from ~40–45 to ~20 g/cm² between generations.
   Free-space GCR levels also depend on the GCR model (BO'96 ≈ 120 cSv/yr "0-cm" vs BO'10 737 mSv/yr
   behind 5.1 g/cm²).
6. Several key results are published only as figures (Heinbockel dose curves, Slaba 2013 Fig. 4, Norman
   2017 Fig. 3, TM-2012 Fig. 4b, MAARSS Fig. 7.1); their numerical values were not digitised here.
7. NOT FOUND: Townsend et al. 2018 LSSR journal tables (captcha; ICES-2018-240 used instead, same
   authors/method); Durante & Cucinotta 2011 figures (paywall); Hu et al. 2009 Health Phys. organ doses;
   Townsend 1991/1992 Radiation Research tables (OSTI abstracts only); any Geant4/PHITS/MCNPX table of
   skin/BFO dose vs Al/PE depth for Oct 1989 (only the qualitative Adams 2010 slides and the FLUKA-vs-HZETRN
   18–27 % statement); SR2S/Vuolo 2016 PE-equivalent masses; Wilson et al. 1999 Radiat. Meas. 30, 361
   (journal paywall; NTRS versions of the same group's work used instead).

## 6. Sources (all accessed 2026-11-25)

- Townsend, Nealy, Wilson, NASA TM-100620, 1988 — https://ntrs.nasa.gov/api/citations/19880016043/downloads/19880016043.pdf
- Townsend, de Wet, Zaman, ICES-2018-240 — https://ttu-ir.tdl.org/items/8ca0932e-2c10-4955-a861-ee912b280ae0
- Townsend, de Wet, Zaman, ICES-2019-35 — https://ttu-ir.tdl.org/items/dca465e7-ba88-48f7-a894-52985c705269
- Townsend et al., Life Sci. Space Res. 17, 32–39, 2018, doi:10.1016/j.lssr.2018.02.002 (not retrieved)
- Townsend, Shinn, Wilson, Radiat. Res. 126, 1991 — https://www.osti.gov/biblio/5768784 (abstract)
- Townsend, Cucinotta, Shinn, Wilson, Radiat. Res. 130, 1992 — https://www.osti.gov/biblio/6973452 (abstract)
- Walker et al. 2013, NTRS 20140000593 — https://ntrs.nasa.gov/api/citations/20140000593/downloads/20140000593.pdf
- Simon et al. 2015, RadWorks, NTRS 20150001237 — https://ntrs.nasa.gov/api/citations/20150001237/downloads/20150001237.pdf
- Wilson et al., Biological response to SPE exposures, NTRS 20040100724 — https://ntrs.nasa.gov/api/citations/20040100724/downloads/20040100724.pdf
- Kim et al., NASA/TP-1999-209320 — https://ntrs.nasa.gov/api/citations/19990051001/downloads/19990051001.pdf
- Kim et al., local tissue environment Sept 1989, NTRS 20040100696 — https://ntrs.nasa.gov/api/citations/20040100696/downloads/20040100696.pdf
- Atwell, Koontz, Reddell, Rojdev, AIAA 2010, NTRS 20100030502 — https://ntrs.nasa.gov/api/citations/20100030502/downloads/20100030502.pdf
- Atwell et al., ICES 2015 sub-GLE, NTRS 20150009484 (on file as nasa_subgle_band_fits.txt)
- Heinbockel et al., NASA/TP-2009-215560 — https://ntrs.nasa.gov/api/citations/20090007469/downloads/20090007469.pdf
- Heinbockel et al., NASA/TP-2009-215956 — https://ntrs.nasa.gov/api/citations/20090042972/downloads/20090042972.pdf
- Adams et al., COSPAR 2010, NTRS 20100033275 — https://ntrs.nasa.gov/api/citations/20100033275/downloads/20100033275.pdf
- Slaba, Blattnig, Badavi, NASA/TP-2010-216213 — https://spaceradiation.larc.nasa.gov/nasapapers/2010/20100013958.pdf
- Slaba, Mertens, Blattnig, NASA/TP-2013-217983 — https://ntrs.nasa.gov/api/citations/20130012456/downloads/20130012456.pdf
- Norman et al. 2017, NTRS 20170005580 — https://ntrs.nasa.gov/api/citations/20170005580/downloads/20170005580.pdf
- Norbury et al. 2019, NTRS 20200002751 — https://ntrs.nasa.gov/api/citations/20200002751/downloads/20200002751.pdf
- Wilson et al., Materials for shielding astronauts, NTRS 20040110318 — https://ntrs.nasa.gov/api/citations/20040110318/downloads/20040110318.pdf
- Cucinotta, Kim, Ren, NTRS 20070005030 (Radiat. Meas. 41, 1173) — https://ntrs.nasa.gov/api/citations/20070005030/downloads/20070005030.pdf
- Cucinotta & Wilson, NTRS 19990040264 — https://ntrs.nasa.gov/api/citations/19990040264/downloads/19990040264.pdf
- Cucinotta, Kim, Chappell, NASA/TM-2012-217357 — https://three.jsc.nasa.gov/articles/TM-2012--217357.pdf
- Wilson, Miller, Konradi, Cucinotta (eds.), NASA CP-3360, 1997 — https://kiss.caltech.edu/new_website/workshops/csc2011/references/radiation/Shielding%20Strategies%20for%20Human%20Space%20Exploration_Wilson.pdf
- Chancellor et al., arXiv:1710.07311 — https://arxiv.org/pdf/1710.07311
- Zeitlin et al., Science 340, 1080, 2013 — https://www.science.org/doi/10.1126/science.1235989 (abstract);
  JPL release https://www.jpl.nasa.gov/news/data-from-nasa-rovers-voyage-to-mars-aids-planning/ ; Guo et al. https://arxiv.org/pdf/1503.06631
- Durante & Cucinotta, Rev. Mod. Phys. 83, 1245, 2011 — https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.83.1245 (abstract)
- MAARSS Phase I/II, Singleterry 2015, ARSSEM, Ambroglini 2016, Hesse-Withbroe 2025 — already in `sources_txt/`
  (ntrs20130000761.txt, singleterry2015.txt, arssem.txt, frontiers2016.txt, hesse2025.txt).
