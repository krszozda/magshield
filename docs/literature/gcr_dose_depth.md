# GCR dose vs shielding depth behind aluminium and polyethylene (solar minimum)

Purpose: numerical input for a passive dose-vs-thickness curve D(t) for Al and PE (CH2/HDPE), 0 to ≥ 100 g/cm²,
solar-minimum GCR (1977-type, Badhwar–O'Neill φ ≈ 410–480 MV), including the free-space value in the same series,
the aluminium minimum and the polyethylene flattening. Compiled 2026-11-25 from the sources below; raw text extracts
and digitised tables are in `sources_txt/` (file names given per source).

Tags: [S] stated in text/table of the source; [D] digitised from a figure (reading error given); [I] our inference.
Units are converted to mSv/yr where the source uses cSv/yr (1 cSv = 10 mSv) or mSv/day (× 365).

Already-held values (see `transport_benchmarks.md` §2.1) are repeated only where needed for consistency:
Wilson et al. NTRS 20040110318 Table I (1977 min, HZETRN, point: none 1200; Al 1.5148 → 1309, PE 1.5148 → 1131;
Al 5 → 1139, PE 5 → 864 mSv/yr) [S]; MAARSS Phase II Table A.3 (737.4 mSv/yr behind 5.1 g/cm² Al, BON2010, HZETRN
analytical) [S]; Hesse-Withbroe 2025 (514 mSv/yr pressure vessel only, HZETRN2020, φ = 481 MV) [S].

---

## 1. Source tables

### 1.1 Townsend, Nealy, Wilson, Simonsen 1990, NASA TM-4167 — the only fully TABULATED Al depth-dose series found
URL: https://ntrs.nasa.gov/api/citations/19900008219/downloads/19900008219.pdf — Tables I–XII (pp. 5–11).
Extract: `sources_txt/townsend1990_tm4167_gcr_dose_depth_tables.txt`.
Code: interim HZE-code + BRYNTRN coupling (HZETRN ancestor), straight-ahead, NO mesons, ICRP-26 Q(L), Q = 20 for all
multiply-charged target fragments; GCR: NRL (CREME) solar-minimum spectrum. The authors state the neglected terms
"probably alone result in a 15- to 30-percent under-estimate of the exposure" [S]. Geometry: slab; dose in tissue at
0 cm (skin) and 5 cm (BFO) depth. All values annual.

| material | depth g/cm² | quantity | value | unit | environment | code | geometry | tag |
|---|---|---|---|---|---|---|---|---|
| none | 0 | skin (0 cm) dose eq. | 1206 (water tab.) / 1177 (LH2 tab.) | mSv/yr | solar min (NRL) | HZE+BRYNTRN 1990 | slab | [S] |
| none | 0 | BFO (5 cm) dose eq. | 611 | mSv/yr | same | same | slab | [S] |
| none | 0 | absorbed dose skin / BFO | 171 / 140 | mGy/yr | same | same | slab | [S] |
| Al | 1 / 2 / 3 / 4 / 5 | skin dose eq. | 868 / 828 / 790 / 754 / 722 | mSv/yr | same | same | slab | [S] |
| Al | 6 / 8 / 10 / 15 / 20 / 30 | skin dose eq. | 694 / 644 / 603 / 527 / 476 / 413 | mSv/yr | same | same | slab | [S] |
| Al | 1 / 2 / 3 / 4 / 5 | BFO dose eq. | 588 / 568 / 549 / 533 / 517 | mSv/yr | same | same | slab | [S] |
| Al | 6 / 8 / 10 / 15 / 20 / 30 / 50 | BFO dose eq. | 503 / 478 / 457 / 417 / 388 / 352 / 309 | mSv/yr | same | same | slab | [S] |
| Al | 1 … 30 | skin absorbed dose | 155 → 147 (flat) | mGy/yr | same | same | slab | [S] |
| Al | 1 … 50 | BFO absorbed dose | 140 → 127 | mGy/yr | same | same | slab | [S] |
| water (PE proxy, NOT PE) | 0/1/2/5/10/15/20/25/30/40/50 | skin dose eq. | 1206/826/761/611/463/379/328/296/273/246/229 | mSv/yr | same | same | slab | [S] |
| water | 0 … 50 | skin absorbed dose | 171 → 109 | mGy/yr | same | same | slab | [S] |
| water, solar MAX | 0/5/10/20/30/50 | skin dose eq. | 451/240/196/149/127/110 | mSv/yr | solar max (NRL) | same | slab | [S] |
| LH2 | 0/3/10/25/50/75/100 | skin dose eq. | 1177/413/162/97/74/54/38 | mSv/yr | solar min | same | slab | [S] |
| LH2 | 0/3/10/25/50/75/100 | BFO dose eq. | 611/341/172/117/87/62/43 | mSv/yr | solar min | same | slab | [S] |

Per-particle split (Table V, skin, Al): the HZE term falls 694 → 131 mSv/yr from 1 to 30 g/cm² while neutrons rise
4 → 87 and protons 75 → 127 [S] — the mechanism of the later-found minimum is visible even though this code shows no
minimum (no bidirectional neutrons, no π/EM). Normalised, BFO: Al 5 → 0.85, 10 → 0.75, 20 → 0.64, 30 → 0.58,
50 → 0.51 [I].

### 1.2 Cucinotta, Kim, Ren 2005, NASA/TP-2005-213164, Figure 7 (p. 17)
URL: https://ntrs.nasa.gov/api/citations/20050196720/downloads/20050196720.pdf. Extract + digitised values:
`sources_txt/cucinotta2005_tp213164_fig7_digitised.txt`. HZETRN/BRYNTRN + QMSFRG, CAMERA phantom for effective
dose; solar-minimum GCR (Badhwar–O'Neill, 1977-type); log axis, read by eye [D ± 10 %].

| material | depth g/cm² | quantity | value (mSv/yr) | environment | code | geometry | tag |
|---|---|---|---|---|---|---|---|
| none | 0 | point dose eq. | 1100 | solar min | HZETRN 2005-era | slab | [D ± 10 %] |
| Al | 1 / 2 / 5 / 10 / 15 / 20 / 30 | point dose eq. | 1220 / 1180 / 1060 / 970 / 870 / 780 / 680 | same | same | slab | [D ± 10 %] |
| PE | 1 / 2 / 5 / 10 / 15 / 20 / 30 | point dose eq. | 1130 / 1080 / 940 / 700 / 570 / 500 / 440 | same | same | slab | [D ± 10 %] |
| LH2 | 1 / 2 / 5 / 10 / 20 / 30 | point dose eq. | 970 / 800 / 480 / 260 / 140 / 115 | same | same | slab | [D ± 10 %] |
| none | 0 | effective dose | 710 | same | same + CAMERA | phantom | [D ± 10 %] |
| Al | 2 / 5 / 10 / 15 / 20 / 30 | effective dose | 700 / 660 / 600 / 570 / 550 / 520 | same | same | phantom | [D ± 10 %] |
| PE | 2 / 5 / 10 / 15 / 20 / 30 | effective dose | 690 / 630 / 560 / 520 / 490 / 460 | same | same | phantom | [D ± 10 %] |

Text [S]: effective dose "is larger than the point dose because target fragments in tissue contribute about 50% of the
effective dose … Clearly, calculations or measurements of point dose equivalents misrepresent the effectiveness" of
shielding. The Al bump above the unshielded value at 1–2 g/cm² is the same artefact as Wilson 2004 Table I (1309 behind
1.5 g/cm² vs 1200 unshielded) — a legacy target-fragment/Q = 20 treatment.

### 1.3 Cucinotta, Kim, Chappell 2011, NASA/TP-2011-216155, Table 2.7 (pp. 30–31) — stated organ doses at 5 and 20 g/cm² Al
URL: https://ntrs.nasa.gov/api/citations/20130001648/downloads/20130001648.pdf. Extract:
`sources_txt/cucinotta2011_tp216155_table2_7_organ_doses_al.txt`. Annual GCR at solar minimum (1977-type, modulation
428 MV quoted for 1977 vs ~410 MV for 2009 [S]), HZETRN/QMSFRG, male phantom, NASA 2011 quality factor for H.

| material | depth g/cm² | quantity | value | unit | tag |
|---|---|---|---|---|---|
| Al | 5 | point dose eq. H / absorbed D | 1140.7 / 218.2 | mSv/yr, mGy/yr | [S] |
| Al | 5 | avg. BFO H / D | 614.0 / 185.7 | mSv/yr, mGy/yr | [S] |
| Al | 5 | effective dose E (wT ICRP-1991 / 2007) | 611.1 / 620.7 | mSv/yr | [S] |
| Al | 5 | skin H, lens H, colon H, lung H | 832.3, 806.3, 606.2, 590.9 | mSv/yr | [S] |
| Al | 20 | point dose eq. H / absorbed D | 751.4 / 210.7 | mSv/yr, mGy/yr | [S] |
| Al | 20 | avg. BFO H / D | 494.2 / 182.0 | mSv/yr, mGy/yr | [S] |
| Al | 20 | effective dose E (wT 1991 / 2007) | 492.5 / 496.7 | mSv/yr | [S] |
| Al | 20 | skin H, lens H, colon H, lung H | 599.8, 574.0, 491.3, 484.4 | mSv/yr | [S] |

Ratios 20/5 g/cm² [I]: point H 0.66; BFO H 0.80; E 0.80; absorbed dose 0.97–0.98 (nearly flat — shielding changes
quality, not energy deposition).

### 1.4 Cucinotta, Kim, Chappell 2012, NASA/TM-2012-217357, Figure 4b (p. 13) — effective dose to 120 g/cm² (NSCR-2012)
URL: https://three.jsc.nasa.gov/articles/TM-2012-217357.pdf. Digitised values (automatic colour extraction, gridline
calibration, ± 8 mSv/yr): `sources_txt/cucinotta_tm2012_217357_fig4b_digitised.txt` (caption text in
`cucinotta_tm2012_217357_fig4_excerpt.txt`). NASA/TP-2013-217375 ("… 2012") was NOT FOUND on NTRS; this TM carries
the same NSCR-2012 figure. Male phantom, HZETRN, deep space.

| material | depth g/cm² | quantity | solar min, NASA Q (mSv/yr) | solar min, ICRP-2007 Q (mSv/yr) | solar max, NASA Q | tag |
|---|---|---|---|---|---|---|
| none | 0 | effective dose | 657 | 697 | ~290 | [D ± 8] |
| Al | 5 | effective dose | 607 | 628 | 283 | [D] |
| Al | 10 | effective dose | 576 | ~576 | 278 | [D] |
| Al | 20 | effective dose | 540 | 525 | 265 | [D] |
| Al | 30 | effective dose | 529 | 504 | 268 | [D] |
| Al | 40 / 50 / 60 | effective dose | 518 / 518 / 518 | 485 / 479 / — | 268 / 273 / 277 | [D] |
| Al | 75 / 100 / 120 | effective dose | 520 / 518 / 514 | 473 / 470 / 464 | 283 / 291 / 293 | [D] |
| PE | 5 / 10 / 20 | effective dose | 578 / 526 / 484 | — / 514 / 454 | 272 / 251 / 239 | [D] |
| PE | 30 / 40 / 50 / 60 | effective dose | 475 / 467 / 464 / 461 | 439 / 442 / 438 / 416 | 239 / 240 / 243 / 245 | [D] |
| PE | 75 / 100 / 120 | effective dose | 452 / 433 / 411 | 409 / 390 / 371 | 246 / 243 / 236 | [D] |

Shape [I]: Al plateaus at 0.79 of free space from 40 g/cm² on (no minimum visible at this resolution: 518 → 514 at 120);
PE keeps declining slowly (0.66 at 100, 0.63 at 120). At solar maximum the Al curve rises again beyond ~30 g/cm².
Text [S]: "Most of the reduction occurs in the first 20 g/cm2 of material at solar minimum … To significantly reduce
GCR beyond this initial reduction would require several meters of hydrocarbon shielding."

### 1.5 Cucinotta et al. 2013, PLoS ONE 8:e74988, Figure 3 (p. 4) — organ dose equivalent at 0 and 20 g/cm² Al over six solar cycles
URL: https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0074988&type=printable. Extract:
`sources_txt/cucinotta2013_plos_fig3_gcr_organ_dose_cycles.txt` [D ± 15 mSv/yr, by eye].
H_solid(0) at solar minima 1954/1965/1977/1987/1997/2009 = 670/585/630/550/635/665 mSv/yr; H_solid(20 g/cm² Al) =
530/485/505/465/505/530 mSv/yr; absorbed dose D(0) ≈ 165 and D(20) ≈ 185 mGy/yr at the 1977 minimum (dose rises
behind Al). H(20)/H(0) ≈ 0.80 at every minimum [I]. Phantom organ dose, NASA model.

### 1.6 Slaba, Mertens, Blattnig 2013, NASA/TP-2013-217983, Figure 4 (p. 6) — FREE-SPACE sphere, HZETRN-π/EM, BON2010 475 MV
URL: https://ntrs.nasa.gov/api/citations/20130012456/downloads/20130012456.pdf. Digitised (automatic colour
extraction, ± 2 % of reading; the dashed curves are ½ × free space, values below are × 2):
`sources_txt/slaba2013_tp217983_fig4_free_space_digitised.txt`. Geometry: spherical shell of thickness t, point dose
equivalent (ICRP-60 Q) at centre / effective dose with FAX phantom and ICRP-103 wT [S]. Code generation: HZETRN
2010-era with π/EM cascade and bi-directional neutron transport [S].

| material | depth g/cm² | point dose eq. (mSv/yr) | effective dose (mSv/yr) | tag |
|---|---|---|---|---|
| none | 0 | 950 | 472 (PE series 477) | [D ± 3 %] |
| Al | 2 / 5 / 10 / 15 | 878 / 766 / 644 / 566 | 453 / 424 / 388 / 363 | [D] |
| Al | 20 / 25 / 30 / 35 | 513 / 485 / 460 / 453 | 348 / 338 / 330 / 325 | [D] |
| Al | 40 / 45 / 50 | **447 (min)** / 455 / 463 | 321 / 321 / **320 (min)** | [D] |
| Al | 60 / 75 / 100 | 496 / 563 / 677 | 323 / 328 / 336 | [D] |
| PE | 2 / 5 / 10 / 15 | 775 / 620 / 465 / 378 | 440 / 394 / 341 / 310 | [D] |
| PE | 20 / 25 / 30 / 40 | 325 / 300 / 274 / 253 | 293 / 283 / 275 / 268 | [D] |
| PE | 50 / 75 / 100 | 246 / 242 / 239 | 266 / 264 / 262 | [D] |

Text [S]: free-space reduction over the first 20 g/cm² "about 45-65% for dose equivalent and 25-35% for effective
dose"; Al minimum in dose equivalent is "clear", in effective dose "less pronounced … at about 45 g/cm2" and "within the
transport code uncertainty"; curves "reach a maximum value just beyond 100 g/cm2, and decline monotonically" after.

### 1.7 Slaba 2015 (GSFC Space Weather workshop slides), slide 13 — the LEGACY HZETRN curve (straight-ahead, no pions)
URL: https://ccmc.gsfc.nasa.gov/publicData/SWxWorkshops/2015/Slaba1_radhazard_gsfc-swrc_sep2015_tcs.pdf. Digitised
(dark-pixel extraction, ± 10 mSv/yr): `sources_txt/slaba2015_gsfc_slides_hzetrn_legacy_curves_digitised.txt`.
1977 solar min, front slab only, target point behind it.

| material | depth g/cm² | point dose eq. (mSv/yr) | effective dose (mSv/yr) | tag |
|---|---|---|---|---|
| Al | 0 / 5 / 10 / 15 / 20 | 900 / 732 / 613 / 534 / 479 | 440 / 397 / 363 / 341 / 321 | [D] |
| Al | 30 / 40 / 50 / 60 / 75 / 100 | 409 / 372 / 351 / 341 / 338 / 343 | 297 / 284 / 277 / 273 / 270 / 270 | [D] |

This is the "exposure is not effectively mitigated … increased shielding only slightly decreases exposures beyond
~40 g/cm2" paradigm [S]; it coincides with the modern curve up to ~10 g/cm² (0.81, 0.68 at 5, 10) and then keeps
falling to a floor of 0.38 instead of turning up [I].

### 1.8 Clowdsley/Norman et al. 2017 (NTRS 20170005580), Figure 3 — Monte-Carlo verification of the Al minimum (= Slaba et al. 2017 LSSR data)
URL: https://ntrs.nasa.gov/api/citations/20170005580/downloads/20170005580.pdf. Digitised (automatic colour
extraction, ± 10 mSv/yr; black 3DHZETRN curves by eye ± 20): `sources_txt/norman2017_fig3_al_pe_dose_equivalent_digitised.txt`.
Geometry: 0.3 mm water detector between TWO equal slabs of thickness T (front and back) — the x-axis is T, the total
material is 2T, and isotropic path lengths exceed T. 1977 solar-min GCR, point dose equivalent, five MC codes + 3DHZETRN.
The journal paper's tables (Slaba et al., LSSR 12, 1–15, 2017) are closed access — NOT FOUND; the abstract only says
"a local minimum in the dose equivalent versus aluminum thickness curve near 20 g/cm2" and for PE "no local minimum".

| material | T g/cm² | MC mean of 5 codes (mSv/yr) | FLUKA / G4-QMD / G4-INCLXX / MCNP6 / PHITS | 3DHZETRN N=34 | code spread [S] | tag |
|---|---|---|---|---|---|---|---|
| none | 0 | 911 | 910 / 915 / 915 / 910 / 905 | 900 | ± 2 % | [D] |
| Al | 5 | 769 | 752 / ~760 / ~760 / 801 / 771 | 755 | ± 3 % | [D] |
| Al | 10 | 677 | 646 / 657 / 672 / 721 / 687 | 700 | ± 5 % | [D] |
| Al | 20 | **610 (min)** | 567 / 577 / 598 / 673 / 633 | 680 | ± 9 % | [D] |
| Al | 30 | 634 | 577 / 589 / 616 / 714 / 676 | 700 | ± 10 % | [D] |
| Al | 45 | 744 | 661 / 688 / 733 / 830 / 808 | 760 | ± 11 % | [D] |
| Al | 60 | 881 | 766 / 817 / 883 / 977 / 961 | 850 | ± 12 % | [D] |
| Al | 100 | 1155 | 975 / 1097 / 1187 / 1252 / 1264 | 975 | ± 13 % | [D] |
| PE | 5 | 646 | ~645 / ~640 / ~640 / 659 / 639 | 630 | ± 2 % | [D] |
| PE | 10 | 497 | ~500 / 479 / 487 / 517 / 500 | 480 | ± 4 % | [D] |
| PE | 20 | 367 | 365 / 341 / 357 / 380 / 392 | 345 | ± 6 % | [D] |
| PE | 30 | 325 | 335 / 296 / 296 / 340 / 356 | 300 | ± 9 % | [D] |
| PE | 45 / 60 / 100 | 308 / 311 / 307 | (273–348) / (269–353) / (270–341) | 285 / 275 / 265 | ± 12–13 % | [D] |

3DHZETRN N=1 (no backward transport) gives the legacy monotonic curve (325 mSv/yr at 100 g/cm² Al) [D]. Slaba's own
caveat on this geometry (2015 slide 17) [S]: it "makes the local minimum appear to be more dramatic than what would be
expected in a realistic vehicle (infinite lateral dimensions)" and the minimum "is not as pronounced if effective dose
is considered".

### 1.9 Hesse-Withbroe & Arquilla 2025 (arXiv:2509.09051), Figure 8 — habitat with passive sidewall shields, HZETRN2020, φ = 481 MV
URL: https://arxiv.org/pdf/2509.09051. Digitised (± 5 mSv/yr): `sources_txt/hesse2025_arxiv2509_09051_fig8_passive_digitised.txt`.
The x-axis is shield MASS; conversion to areal density is ours [I]: shield cylinder r = 4 m, h = 10 m → 251 m²,
1 t ≈ 0.40 g/cm². The habitat itself already has a 12 g/cm² Al sidewall and 25 g/cm² Al endcaps (Table 1 [S]); the
endcap (unshielded) contribution is fixed at 233 mSv/yr [D]; reference "pressure vessel only" = 514 mSv/yr [S].

| material | added mass t (≈ g/cm²) | point dose eq. (mSv/yr) | tag |
|---|---|---|---|
| Al | 0 / 10 (4) / 20 (8) / 30 (12) / 50 (20) | 487 / 467 / 453 / 444 / **435 (min)** | [D] |
| Al | 125 (50) / 200 (80) / 250 (100) / ~330 (130) | 441 / 457 / 463 / **468 (max)** | [D] |
| Al | 600 (240) / 800 (320) / 1000 (400) | 448 / 421 / 394 | [D] |
| HDPE | 0 / 10 (4) / 20 (8) / 50 (20) / 150 (60) / 500 (200) / 1000 (400) | 398 / 383 / 375 / 369 (min) / 379 / 366 / 322 | [D] |
| Al/HDPE 50:50 | 0 / 50 (20) / 125 (50) / 300 (120) / 500 (200) / 1000 (400) | 384 / 388 / 393 / 355 / 309 / 255 | [D] |

Cross-check: an independent digitisation of the same figure (`sources_txt/hesse2025_fig6_fig7_fig8_digitised.txt`,
pdfimages bitmap + colour tracing) agrees within ± 5 mSv/yr (Al 50 t 437 vs 435; HDPE 50 t 370 vs 369; mix 125 t 394
vs 393; endcap floor 234 vs 233) [D].

Caveat [I]: the three curves do not share a common 0-t value (487 / 398 / 384), so the HDPE and mixture "0 t" points
are not true zero-thickness points; use only the Al series and the shape. Al minimum at +20–24 g/cm² over a 12 g/cm²
wall (≈ 32–36 g/cm² total), maximum near +130 g/cm², decline beyond — consistent with Slaba 2013.

### 1.10 Other numerical anchors (stated, few depths only)
- Simonsen & Slaba 2020, NASA/TP-20205008710 (`sources_txt/simonsen_slaba2020_tp_20gcm2_rates.txt`), BON2020 + HZETRN2020,
  20 g/cm² Al, outside-body rates: solar min (June 1976) 0.47 mGy/d, 1.24 mSv/d dose eq. (= 453 mSv/yr), 1.06 mSv/d
  effective (= 387 mSv/yr); solar max (June 2001) 0.23 mGy/d, 0.65 mSv/d, 0.56 mSv/d [S]. (Cf. Slaba 2013 at 20 g/cm²
  Al: 513 / 348 mSv/yr with BON2010 — ~ 10 % model-generation difference.)
- MAARSS Phase II Table A.3: 737.4 mSv/yr behind 5.1 g/cm² Al, 4 m habitat, BON2010, point dose eq. [S] (held);
  MAARSS free-space CREME09 point dose eq. 1320 mSv/yr, BFO 521 [S] (held).
- Wilson et al. 2004 Table I [S] (held): 1977 min, legacy HZETRN, point: 1200 / Al 5 → 1139 / PE 5 → 864 mSv/yr.
- Zeitlin et al. 2013 MSL/RAD cruise (held): 1.84 mSv/d ≈ 672 mSv/yr behind the MSL stack — 2011–12 modulation, not
  solar minimum; cross-check only.
- Heinbockel et al. 2009, NASA/TP-2009-215560 (NTRS 20090042972): HZETRN/HETC/FLUKA, 1977 solar min, but only
  per-element (H, He, C, O, Mg, Si, Fe) dose and dose-equivalent curves in a WATER slab and RMS tables — no Al/PE totals;
  not used.
- arXiv:2205.13786 (Geant4, Mars surface): absorbed dose only (µGy/d) behind 10 g/cm² of various materials — surface, not
  free space; not used.

### 1.11 NOT FOUND
- Slaba et al. 2017 LSSR 12:1–15 tables (closed access; same data as §1.8 figure).
- NASA/TP-2013-217375 (Cucinotta "… 2012") — not on NTRS/three.jsc; §1.4 TM carries the same NSCR-2012 depth figure.
- NASA/TP-2006-213490 — not located; NTRS 20070005030 (Radiat. Meas. 2006 preprint, held) gives only 5 vs 20 g/cm².
- Dobynde et al. 2021, Space Weather 19:e2021SW002749 "Beating 1 Sievert" — Wiley/DSpace/GFZ copies blocked for
  automated fetch; abstract only: optimum "~30 g/cm2" of aluminium (Al only, Geant4-type transport), dose increases beyond.
- Simonsen & Slaba 2021 LSSR (ensemble), Walsh et al. 2019 LSSR — not open; no depth tables located.

---

## 2. Recommended composite curves

Normalisation: D(t)/D(0) with D(0) the free-space value of the SAME series. Depth grid 0, 5, 10, 20, 30, 40, 50, 75, 100 g/cm².

### 2.1 Aluminium

| quantity / source (geometry, code) | 0 | 5 | 10 | 20 | 30 | 40 | 50 | 75 | 100 | min (value, depth) |
|---|---|---|---|---|---|---|---|---|---|---|
| **point dose eq., Slaba 2013 (sphere, HZETRN-π/EM 2010-era, BON2010 475 MV)** — RECOMMENDED | 1.00 | 0.81 | 0.68 | 0.54 | 0.48 | **0.47** | 0.49 | 0.59 | 0.71 | 0.47 at ~40 |
| point dose eq., Norman 2017 MC mean (slab sandwich 2T, 3D MC) | 1.00 | 0.84 | 0.74 | **0.67** | 0.70 | ~0.78 | ~0.87 | ~1.1 | 1.27 | 0.67 at ~20 |
| point dose eq., 3DHZETRN N=34 (same sandwich) | 1.00 | 0.84 | 0.78 | 0.76 | 0.78 | ~0.82 | ~0.88 | ~1.0 | 1.08 | 0.76 at ~20 |
| point dose eq., legacy straight-ahead HZETRN (Slaba 2015 slide) | 1.00 | 0.81 | 0.68 | 0.53 | 0.45 | 0.41 | 0.39 | 0.38 | 0.38 | floor 0.38 (no min) |
| point dose eq., Cucinotta 2011 Table 2.7 (5 → 20 only) | — | 1.00 | — | 0.66 | — | — | — | — | — | — |
| **effective dose, Slaba 2013 (sphere, FAX, ICRP-103)** — RECOMMENDED for BFO/organ | 1.00 | 0.90 | 0.82 | 0.74 | 0.70 | 0.68 | **0.68** | 0.70 | 0.71 | 0.68 at 45–50 |
| effective dose, TM-2012 NASA Q (male phantom) | 1.00 | 0.92 | 0.88 | 0.82 | 0.80 | 0.79 | 0.79 | 0.79 | 0.79 | plateau 0.79 from 40 |
| effective dose, TM-2012 ICRP-2007 Q | 1.00 | 0.90 | 0.83 | 0.75 | 0.72 | 0.70 | 0.69 | 0.68 | 0.67 | still falling (0.67 at 120) |
| BFO dose eq., Townsend 1990 (slab, 1990 code) | 1.00 | 0.85 | 0.75 | 0.64 | 0.58 | — | 0.51 | — | — | no min |
| organ H (solid), PLoS 2013 (0 → 20 only) | 1.00 | — | — | 0.80 | — | — | — | — | — | — |

Reasoning [I]:
- Up to 10 g/cm² every post-1990 series agrees to ± 0.03 (0.81–0.84 at 5, 0.68–0.74 at 10 for point dose; 0.90–0.92 at 5
  for effective dose), so the first 10 g/cm² are robust.
- Between 10 and 100 g/cm² the shape is set by neutron/light-ion build-up and depends on geometry and code generation:
  the slab-sandwich MC benchmark (§1.8) puts the minimum at ~20 g/cm² with only a 33 % reduction and a return to the
  free-space level at ~65 g/cm²; the spherical-shell HZETRN-2010 curve (§1.6) puts it at ~40 g/cm² with a 53 % reduction.
  Norman 2017 states that 3-D transport moved the minimum "nearer to 20 g/cm2" relative to HZETRN2010's "approximately
  40 g/cm2", so the recommended sphere curve probably has its minimum too deep: treat the minimum as 0.47–0.67 located
  at 20–40 g/cm², and the 100 g/cm² value as 0.7–1.3 (sphere vs slab). For a habitat-like enclosure (Hesse 2025, §1.9)
  the Al minimum lies at ~+20 g/cm² over a 12 g/cm² wall and the rise to the 130 g/cm² maximum is only +8 %, i.e. closer
  to the sphere curve than to the slab sandwich.
- For organ/BFO quantities the body's own 30 g/cm² of tissue damps the build-up: use Slaba 2013 effective dose
  (0.68 floor at 45–50) with TM-2012 (0.79 plateau) as the upper envelope; the Cucinotta 2011 stated ratio E(20)/E(5) =
  0.80 agrees with Slaba's 0.74/0.90 = 0.82.

### 2.2 Polyethylene (CH2)

| quantity / source | 0 | 5 | 10 | 20 | 30 | 40 | 50 | 75 | 100 | floor |
|---|---|---|---|---|---|---|---|---|---|---|
| **point dose eq., Slaba 2013 (sphere)** — RECOMMENDED | 1.00 | 0.65 | 0.49 | 0.34 | 0.29 | 0.27 | 0.26 | 0.25 | 0.25 | 0.25, flat from ~50 |
| point dose eq., Norman 2017 MC mean (sandwich) | 1.00 | 0.71 | 0.55 | 0.41 | 0.36 | ~0.34 | ~0.34 | ~0.34 | 0.34 | 0.34, flat from ~45 |
| point dose eq., 3DHZETRN N=34 (sandwich) | 1.00 | 0.70 | 0.53 | 0.38 | 0.33 | ~0.32 | ~0.31 | ~0.30 | 0.29 | 0.29 |
| point dose eq., Wilson 2004 Table I / Cucinotta 2005 Fig 7 (legacy) | 1.00 | 0.72 / 0.85 | — / 0.64 | — / 0.45 | — / 0.40 | — | — | — | — | — |
| **effective dose, Slaba 2013 (sphere, FAX)** — RECOMMENDED | 1.00 | 0.83 | 0.72 | 0.61 | 0.58 | 0.56 | 0.56 | 0.55 | 0.55 | 0.55 |
| effective dose, TM-2012 NASA Q | 1.00 | 0.89 | 0.81 | 0.74 | 0.73 | 0.72 | 0.71 | 0.69 | 0.66 | 0.63 at 120, still falling |
| effective dose, Cucinotta 2005 Fig 7 | 1.00 | 0.89 | 0.79 | 0.69 | 0.65 | — | — | — | — | — |
| water skin dose eq., Townsend 1990 (water ≠ PE; 11 % vs 14 % H) | 1.00 | 0.51 | 0.38 | 0.27 | 0.23 | 0.20 | 0.19 | — | — | — |

Reasoning [I]: no source shows a PE minimum; all modern series flatten between 40 and 60 g/cm². Point-dose floors
0.25 (sphere) – 0.34 (sandwich); effective-dose floors 0.55 (Slaba) – 0.66 (TM-2012 at 100). The PE/Al ratio at equal
areal density in the recommended series is 0.80 (5), 0.72 (10), 0.63 (20), 0.57 (40), 0.35 (100) for point dose and
0.93 / 0.88 / 0.82 / 0.83 / 0.78 for effective dose.

### 2.3 Absolute free-space values to attach to the curves (solar minimum, 1977-type, 4π)

| quantity | value (mSv/yr) | series / basis | tag |
|---|---|---|---|
| point dose equivalent (ICRP-60 Q), modern (BON2010/2014 + HZETRN-π/EM or MC) | **900–950** (Norman 911; Slaba 2013 950; Slaba 2015 900) | §1.6, §1.8, §1.7 | [D ± 3 %] |
| point dose equivalent, legacy (CREME/BO'96, Q = 20 target fragments) | 1200 (Wilson 2004) / 1206 (Townsend 1990) / 1100 (Cucinotta 2005) | held, §1.1, §1.2 | [S]/[D] |
| point dose equivalent, CREME09 (MAARSS) | 1320 | held | [S] |
| effective dose, FAX phantom, ICRP-103 wT, ICRP-60 Q, BON2010 475 MV | **472–477** (Slaba 2013) | §1.6 | [D ± 3 %] |
| effective dose, male, NASA Q / ICRP-2007 Q (NSCR-2012) | 657 / 697 (TM-2012); 710 (Cucinotta 2005) | §1.4, §1.2 | [D] |
| organ dose eq. for solid cancer, NASA model | 630 (1977) – 670 (2009) | §1.5 | [D ± 15] |
| BFO dose equivalent, 1990 code, ICRP-26 Q | 611 (Townsend 1990) | §1.1 | [S] |
| absorbed dose (point / BFO) | 171 / 140 (Townsend 1990); ~165 organ (PLoS 2013) | §1.1, §1.5 | [S]/[D] |

Recommended pairing [I]: point curve × 950 mSv/yr and effective/BFO curve × 475 mSv/yr (one consistent BON2010/
ICRP-60/FAX series); quote the NASA-Q organ series (650–700 mSv/yr free space, 0.79 plateau) as the conservative
alternative. Resulting floors: Al point ≈ 450 mSv/yr (sphere, 40 g/cm²) or ≈ 610 (sandwich, 20 g/cm²); Al effective
≈ 320 mSv/yr at 45–50 g/cm²; PE point ≈ 240 mSv/yr beyond 75 g/cm²; PE effective ≈ 260 mSv/yr at 100 g/cm².

---

## 3. Pitfalls

1. **Quantity mixing.** Point dose equivalent (Q(L) at a point, no body) ≈ 2 × effective/BFO dose in free space
   (950 vs 475, Slaba 2013; 1100 vs 710 in Cucinotta 2005 because the NASA model gives target fragments ~50 % of E).
   Absorbed dose is almost flat with depth (Townsend: 155 → 147 mGy/yr skin 1–30 g/cm² Al; Cucinotta 2011: 218 → 211
   point, 186 → 182 BFO) and even rises behind 20 g/cm² Al in the PLoS series — never normalise dose equivalent with an
   absorbed-dose curve. Gray-equivalent (RBE 1.5, G column of Table 2.7) is a third quantity.
2. **Quality factor.** NASA Q (2011+) gives higher E than ICRP-60/2007 Q(L) at depth (TM-2012: Al plateau 518 vs 470
   mSv/yr) and lower at zero depth (657 vs 697): the normalised Al curve floors at 0.79 (NASA Q) vs 0.67 (ICRP Q at
   120 g/cm²). Legacy codes used Q = 20 for all target fragments (Townsend 1990 item 4), which produces the Al bump at
   1–2 g/cm² (1309 > 1200 mSv/yr in Wilson 2004).
3. **Code generation.** HZETRN ≤ 2005 (straight-ahead, no π/μ/EM, forward neutrons only) is monotonic with a floor of
   0.38 (Al point) / 0.61 (E); HZETRN2010 (bi-directional neutrons + π/EM) gives the Al minimum at ~40–45 g/cm²;
   3DHZETRN/FLUKA/Geant4/MCNP6/PHITS move it to ~20 g/cm² in slab geometry. Norbury 2019 (held): HZETRN2005
   "significantly under-estimates exposure levels in both aluminum and polyethylene". Code-to-code spread grows from
   ± 2 % (0 g/cm²) to ± 13 % (100 g/cm²) [S, §1.8].
4. **Geometry.** Front slab (legacy), equal front+back slabs labelled by the one-side thickness (Norman: total 2T,
   isotropic path lengths > T), spherical shell (Slaba 2013), finite habitats (MAARSS: 5.1 g/cm² Al, 4 m; Hesse 2025:
   12 g/cm² walls + 25 g/cm² endcaps). The same 20 g/cm² label is 0.54 (sphere) or 0.67 (sandwich) of free space.
5. **φ / GCR model.** 1977 minimum = 428 MV (BON), 475 MV (BON2010 label in Slaba 2013), 481 MV (Hesse 2025); 2009
   minimum ≈ 410 MV, ~5 % higher dose (PLoS 2013: 665 vs 630). CREME/BO'96 free-space point dose is 1200–1320 mSv/yr
   vs 900–950 for BON2010/2014 — a 25–40 % offset that is mostly model, not physics; BON2020 vs BON2010 at 20 g/cm² Al
   differs by ~10 % (453 vs 513 mSv/yr dose eq.). Keep one GCR model per curve.
6. **Units and periods.** cSv/yr (Townsend, Wilson, Cucinotta 2005) vs mSv/yr vs mSv/day (Simonsen 2020, RAD).
   MSL/RAD 1.84 mSv/d is a 2011–12 (near-maximum) measurement behind an unquantified MSL stack — not a solar-minimum
   free-space anchor.
7. **Beyond 100 g/cm².** Al dose equivalent peaks "just beyond 100 g/cm2" (Slaba 2013) / ~130 g/cm² (Hesse 2025) and
   then falls monotonically; Norbury 2019: "at very large thicknesses beyond 100 g/cm2, the dose equivalent again falls".
   Do not extrapolate the 60–100 g/cm² rise.
8. **Water ≠ polyethylene.** Townsend's water tables are not PE (H mass fraction 0.11 vs 0.14); PE attenuates ~10 %
   more per g/cm² in the first 20 g/cm² (Norman 2017 vs Townsend water, [I]).
9. **Digitising.** [D] values from log axes (Cucinotta 2005) are ± 10 %; from linear colour plots ± 2–3 % of reading;
   solid/dashed crossings at 5–10 g/cm² in TM-2012 Fig. 4b are ambiguous (marked ~).

---

## 4. File index

| source | URL | exact location | extract file |
|---|---|---|---|
| Townsend 1990 TM-4167 | https://ntrs.nasa.gov/api/citations/19900008219/downloads/19900008219.pdf | Tables I–XII pp. 5–11 | `sources_txt/townsend1990_tm4167_gcr_dose_depth_tables.txt` |
| Cucinotta 2005 TP-2005-213164 | https://ntrs.nasa.gov/api/citations/20050196720/downloads/20050196720.pdf | Fig. 7 p. 17 | `sources_txt/cucinotta2005_tp213164_fig7_digitised.txt` |
| Cucinotta 2011 TP-2011-216155 | https://ntrs.nasa.gov/api/citations/20130001648/downloads/20130001648.pdf | Table 2.7 pp. 30–31 | `sources_txt/cucinotta2011_tp216155_table2_7_organ_doses_al.txt` |
| Cucinotta 2012 TM-2012-217357 | https://three.jsc.nasa.gov/articles/TM-2012-217357.pdf | Fig. 4b p. 13 | `sources_txt/cucinotta_tm2012_217357_fig4b_digitised.txt` |
| Cucinotta 2013 PLoS ONE | https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0074988&type=printable | Fig. 3 p. 4 | `sources_txt/cucinotta2013_plos_fig3_gcr_organ_dose_cycles.txt` |
| Slaba 2013 TP-2013-217983 | https://ntrs.nasa.gov/api/citations/20130012456/downloads/20130012456.pdf | Fig. 4 p. 6 (dashed = ½ free space) | `sources_txt/slaba2013_tp217983_fig4_free_space_digitised.txt` |
| Slaba 2015 GSFC slides | https://ccmc.gsfc.nasa.gov/publicData/SWxWorkshops/2015/Slaba1_radhazard_gsfc-swrc_sep2015_tcs.pdf | slides 13, 17 | `sources_txt/slaba2015_gsfc_slides_hzetrn_legacy_curves_digitised.txt` |
| Clowdsley/Norman 2017 NTRS 20170005580 | https://ntrs.nasa.gov/api/citations/20170005580/downloads/20170005580.pdf | Fig. 3 p. 3 | `sources_txt/norman2017_fig3_al_pe_dose_equivalent_digitised.txt` |
| Hesse-Withbroe 2025 arXiv:2509.09051 | https://arxiv.org/pdf/2509.09051 | Table 1 p. 7, Fig. 8 p. 15 | `sources_txt/hesse2025_arxiv2509_09051_fig8_passive_digitised.txt` |
| Simonsen & Slaba 2020 TP-20205008710 | https://ntrs.nasa.gov/api/citations/20205008710/downloads/NASA-TP-20205008710.pdf | Table 2 p. 9 | `sources_txt/simonsen_slaba2020_tp_20gcm2_rates.txt` |
| Wilson 2004 NTRS 20040110318 (held) | https://ntrs.nasa.gov/api/citations/20040110318/downloads/20040110318.pdf | Table I | `sources_txt/wilson2004_materials_gcr_table1.txt` |
| Slaba 2017 LSSR abstract (held) | doi 10.1016/j.lssr.2016.12.003 | abstract only | `sources_txt/europepmc_abstracts_slaba2017_heilbronn2015_spurny2007.txt` |
