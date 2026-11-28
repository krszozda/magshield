# Trapped protons in the radiation belts: spectra, dose vs aluminium depth, electrons, anisotropy

Purpose: sourced inputs for the experiment "does a small toroidal magnet beat aluminium for a satellite in the belts?".
Compiled 2026-11-26. Tags: **[S]** stated in the source (text or table), **[D]** digitised from a figure (reading error given),
**[I]** our inference / arithmetic on source numbers. Raw extracts in `sources_txt/` (file names per source in §7); every
digitised or transcribed number, including the fuzzy-digit flags of the 1976 line-printer tables, is in
`sources_txt/trapped_protons_digitised_and_transcribed_values.txt`.

Units: omnidirectional flux in cm⁻² s⁻¹ (integral, > E) or cm⁻² s⁻¹ MeV⁻¹ (differential); dose in rad per year (1 rad = 0.01 Gy)
in the detector material the source used (tissue for Watts & Wright 1976, silicon for the AE9/AP9 package). All fluxes are
4π omnidirectional unless stated.

Headline numbers: at the heart of the inner belt (L = 1.5, geomagnetic equator) AP8 gives > 10 MeV 2.1 × 10⁵ and > 100 MeV
1.3 × 10⁴ cm⁻² s⁻¹ [D]; the same > 10 MeV flux averaged over the ISS orbit (400 km, 51.6°) is 13–20 cm⁻² s⁻¹ [S] — four
orders of magnitude lower, because the ISS only grazes the belt in the South Atlantic Anomaly for ~10 % of its time; a GTO
(30 600 × 500 km) sees 7 × 10³ cm⁻² s⁻¹ > 10 MeV [D/I]. Trapped electrons dominate the unshielded dose but are gone by
≈ 2 g/cm² of aluminium (W&W Table, §4), so the "magnet vs aluminium" comparison is a > 30 MeV proton problem behind ≥ 2 g/cm².

---

## 1. Orbits and models

| id (for `benchmarks.py`) | orbit | model / epoch | what the source gives | source |
|---|---|---|---|---|
| `inner_belt_L1p5_equator` | geomagnetic equator, L = 1.5 (dipole altitude 3 190 km, 0°) and the L-profile 1.15–3 | AP-8 at B = B₀ (ECSS Fig. I-2: caption silent on MIN/MAX, see §6.4; Sawyer–Vette Fig. 133: AP8MIN = AP8MAX at B/B₀ = 1) | integral flux > 1/10/30/100 MeV vs L (vector) + full 0.1–400 MeV spectrum at L = 1.5 (scan) + B/B₀ ladder | ECSS-E-ST-10-04C Annex I Fig. I-2; Sawyer & Vette 1976 Figs 132–134 |
| `iss_400km_51p6deg` | circular 400 km, 51.6° (SAA-dominated) | AP-8 MIN, SPENVIS, Jensen–Cain 1960 field, solar-min 2007 [S]; AP-8 MAX differential [S] | integral + differential at 1.5/20/60/100 MeV [S], curve 0.1–400 MeV [D]; model ratios PSB97/LATRM/TPM-1 | Lauenstein & Barth 2005 Fig. 1–2, Tables II/III (captions swapped, §6.1) |
| `iss_like_400km_57deg_ww1976` | circular 400 km, 57° (also 200–800 km, 28.5–90°) | AP8MAX "projected to the 1980 time frame", AE4-AE6 MAX, MSFC orbit-average code [S] | integral + differential proton flux at 20 energies 0.05–600 MeV; electron flux; **dose vs spherical Al shell 0.1–50 g/cm² split into proton / electron / bremsstrahlung / GCR** | Watts & Wright 1976, NASA TM X-73358, App. A and C |
| `gto_30600x500km_10deg` | GTO 30 600 × 500 km, 10° | AP8MAX and AP9 v1.10 mean; dose "Ax8max" = AE8MAX + AP8MAX, semi-infinite slab, rad(Si) | differential fluence per year 0.1–400 MeV [D]; total dose vs mm Al 0.1–30 mm [D] | Huston, Ginet & Johnston, NSREC 2013 slides 14–15 |
| `heo_molniya_2000x26750km_63p4deg` | 2 000 × 26 750 km, 63.4°, ω = 270° (perigee south) | AP-8 MAX, SPENVIS, GSFC 12/66 field, solar-max 2012 | differential flux at 1.5/10/20/60 MeV [S] + 0.1–300 MeV curve [D]; CRRESPRO / TPM-1 ratios | Lauenstein & Barth 2005 Table IV, Fig. 5 |
| (rejected) GPS 20 200 km, 55° | — | AP8MAX / AP9 | trapped protons end at 4 MeV (AP8) / 15 MeV (AP9); GPS proton dose is solar protons, not trapped | Huston 2013 slide 17; Chen et al. 2020 [S] (§6.5) |
| (secondary) LEO 800 km × 90° | polar LEO | AP8MAX / AP9 mean; Ax8max dose | spectrum and dose vs depth [D ± 30 %] | Huston 2013 slides 11–12; W&W 57°/800 km tables |

Model facts [S]: AP-8 covers 0.1–400 MeV and L = 1.15–6.6; AP8MIN is epoch 1964, AP8MAX epoch 1970, and "AP8MAX differs
from AP8MIN only for altitudes less than about 1000 km and for L values less than 3.0 Earth radii" (Sawyer & Vette 1976 §I).
"The accuracy of the predicted fluxes is within a factor of 2 for AP8" (ECSS I.1.3.2). AP-8 must be run with the field
model of its epoch (Jensen–Cain 1960 for MIN, GSFC 12/66 extrapolated to 1970 for MAX), otherwise the SAA is misplaced
(Lauenstein & Barth 2005; ECSS). Armstrong & Colborn 2000 [S]: from flux, dose and activation data below ~2000 km "the AP8
model underpredicts by about a factor of 2 … independent of proton energy (at least above about 15 MeV)", for both AP8MIN
and AP8MAX; "a factor of 2 correction … should be applied and then a design margin applied".

---

## 2. Spectra per orbit

### 2.1 Inner-belt heart: geomagnetic equator, L = 1.5 (and the L-profile)

**ECSS-E-ST-10-04C (2008) Figure I-2(b)** — "proton omnidirectional fluxes, integral in energy, on the geomagnetic equator
for various energy thresholds", AP-8 "as stored in these models … for positions on the geomagnetic equator (B = B₀)". The
figure in the ecss.nl PDF is a vector drawing; the polylines were extracted with pymupdf and converted with the frame
calibration (reading error < 5 %) [D]. Values at selected L (cm⁻² s⁻¹):

| L | > 1 MeV | > 10 MeV | > 30 MeV | > 100 MeV | note |
|---|---|---|---|---|---|
| 1.15 | 5.4e2 | 4.7e2 | 2.7e2 | 7.5e1 | model inner edge |
| 1.20 | 4.3e3 | 4.2e3 | 3.7e3 | 2.3e3 | ISS SAA passes sit at L ≈ 1.2–1.4, B/B₀ ≈ 1.1–1.3 (not at B₀) |
| 1.30 | 3.6e4 | 2.8e4 | 1.7e4 | 8.5e3 | ≈ 2 000 km circular equatorial orbit |
| 1.40 | 1.5e5 | 8.2e4 | 3.5e4 | 1.5e4 | > 100 MeV peak (1.46e4 at L = 1.40) |
| **1.50** | **5.2e5** | **2.1e5** | **3.8e4** | **1.3e4** | > 30 MeV peak (3.8e4 at L = 1.49) |
| 1.60 | 1.1e6 | 3.3e5 | 3.1e4 | 7.3e3 | |
| 1.70 | 2.4e6 | 3.4e5 | 2.0e4 | 4.0e3 | > 10 MeV peak (3.44e5 at L = 1.70) |
| 2.00 | 8.4e6 | 2.2e5 | 6.0e3 | 4.4e2 | |
| 2.50 | 3.1e7 | 4.0e4 | 4.7e2 | 4.5 | |
| 3.00 | 3.8e7 | 2.3e3 | 6.5 | – | > 1 MeV peak 4.0e7 at L = 2.7 |

**Sawyer & Vette 1976 Figure 133** ("AP8MIN and AP8MAX flux vs energy comparison plot for L = 1.50 R_E", B₀ = 0.0923 G) gives
the whole spectrum at B/B₀ = 1.00 (only the AP8MIN curve is drawn there; the AP8MAX dashed curve is not distinguishable
from it, i.e. no solar-cycle effect at the equator for L = 1.5). Read by eye from a 300-dpi render [D ± 20 %]:

| E (MeV) | 0.1 | 1 | 2 | 4 | 6 | 10 | 15 | 20 | 30 | 50 | 70 | 100 | 150 | 200 | 300 | 400 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| > E, cm⁻² s⁻¹ | 5.2e5 | 5.2e5 | 4.9e5 | 4.1e5 | 2.9e5 | 1.7e5 | 9.2e4 | 5.7e4 | 3.4e4 | 2.0e4 | 1.5e4 | 1.1e4 | 6.2e3 | 3.5e3 | 1.2e3 | 5.7e2 |

Cross-check [I]: ECSS vector vs Sawyer–Vette scan at L = 1.5: > 1 MeV 5.21e5 vs 5.2e5; > 10 MeV 2.06e5 vs 1.7e5; > 30 MeV
3.78e4 vs 3.4e4; > 100 MeV 1.26e4 vs 1.1e4 — agreement within 20 %, i.e. two independent renderings of the same AP-8
tables. The spectrum is flat below ~4 MeV, falls ~E⁻¹·⁵ from 6 to 30 MeV, flattens again (E⁻⁰·⁸) between 30 and 100 MeV
and steepens to E⁻³ above 200 MeV; the differential flux at 100 MeV is ≈ 100 cm⁻² s⁻¹ MeV⁻¹ [I].

Recommended literal (merged: ECSS values at 1, 10, 30, 100 MeV, Sawyer–Vette elsewhere; B/B₀ = 1 point spectrum, which is
also the orbit average of a circular equatorial orbit at L = 1.5 in a dipole):

```python
"inner_belt_L1p5_equator": {
    "orbit": "geomagnetic equator, L = 1.5 (dipole altitude ~3190 km, 0 deg); point spectrum at B/B0 = 1 = orbit average of a circular equatorial orbit",
    "model": "AP-8 (AP8MIN = AP8MAX at B/B0 = 1 for L = 1.5)", "kind": "integral_omnidirectional",
    "energy_mev": [0.1, 1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0, 400.0],
    "flux_cm2_s": [5.2e5, 5.21e5, 4.9e5, 4.1e5, 2.9e5, 2.06e5, 9.2e4, 5.7e4, 3.78e4, 2.0e4, 1.5e4, 1.26e4, 6.2e3, 3.5e3, 1.2e3, 5.7e2],
    "uncertainty": "ECSS vector points (1, 10, 30, 100 MeV) +-5 %; Sawyer-Vette scan points +-20 %",
    "source": "ECSS-E-ST-10-04C (2008) Annex I Fig. I-2(b), vector extraction [D]; Sawyer & Vette 1976, NSSDC 76-06, Fig. 133 (L = 1.50, B/B0 = 1.00) [D]",
},
"inner_belt_equatorial_L_profile": {   # same source, ECSS Fig. I-2(b) [D +-5 %]
    "L": [1.15, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 2.0, 2.5, 3.0],
    "gt1_mev":   [5.4e2, 4.3e3, 3.6e4, 1.5e5, 5.2e5, 1.1e6, 2.4e6, 4.0e6, 8.4e6, 3.1e7, 3.8e7],
    "gt10_mev":  [4.7e2, 4.2e3, 2.8e4, 8.2e4, 2.1e5, 3.3e5, 3.4e5, 3.4e5, 2.2e5, 4.0e4, 2.3e3],
    "gt30_mev":  [2.7e2, 3.7e3, 1.7e4, 3.5e4, 3.8e4, 3.1e4, 2.0e4, 1.4e4, 6.0e3, 4.7e2, 6.5],
    "gt100_mev": [7.5e1, 2.3e3, 8.5e3, 1.5e4, 1.3e4, 7.3e3, 4.0e3, 2.1e3, 4.4e2, 4.5, None],
},
```

### 2.2 ISS-like LEO: 400 km, 51.6° (solar minimum, AP-8 MIN) — Lauenstein & Barth 2005

Orbit average of 20 revolutions at four ascending-node longitudes, 2007, SPENVIS, Jensen–Cain 1960 field [S]. The paper's
Tables II and III carry each other's captions (§6.1): the numbers below are those consistent with Fig. 1/Fig. 2 (400 km) and
with Watts & Wright and the APEXRAD/TRP tables.

| E (MeV) | AP-8 MIN integral > E (cm⁻² s⁻¹) [S] | AP-8 MIN differential (cm⁻² s⁻¹ MeV⁻¹) [S] | AP-8 MAX differential [S] | PSB97 / AP-8 [S] | LATRM / AP-8 [S] | TPM-1 min / AP-8 MIN [S] |
|---|---|---|---|---|---|---|
| 1.5 | 64 | 38 | 6.8 | – | – | 0.11 |
| 20 | 13 | 0.20 | 0.064 | 3.5 | 2.9 | 2.5 |
| 60 | 8.6 | 0.10 | 0.043 | 3.7 | 2.7 | 2.5 |
| 100 | 5.3 | 0.068 | 0.035 | 4.2 | – | 3.2 |

Fig. 1 open squares (AP-8 MIN integral, 0.1–500 MeV), read by eye on a 300-dpi crop [D ± 25 %]: 0.1 MeV 450; 0.2 390; 0.3 320;
0.5 260; 0.7 220; 1 110; 1.5 70; 2 60; 3 45; 5 35; 7 25; 10 20; 15 17; 20 14; 30 12; 40 11; 60 9.5; 80 8; 100 6; 150 3;
200 1.5; 300 0.4; 400 0.1 cm⁻² s⁻¹. Text [S]: "the consensus of the post-AP8 models suggests that AP-8 under-predicts proton
flux above 10 MeV by more than a factor of two for this orbit"; "for lower energies, TPM-1 predicts as much as a factor of nine
(at 1.5–2 MeV) less average flux than does AP-8 during solar minimum".

```python
"iss_400km_51p6deg": {
    "orbit": "circular 400 km, 51.6 deg (ISS), orbit average, solar minimum (2007)",
    "model": "AP-8 MIN via SPENVIS (Jensen-Cain 1960)", "kind": "integral_omnidirectional",
    "energy_mev": [0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0, 60.0, 100.0, 200.0, 300.0, 400.0],
    "flux_cm2_s": [450, 320, 260, 110, 64, 60, 45, 35, 20, 13, 12, 8.6, 5.3, 1.5, 0.4, 0.1],
    "differential_cm2_s_mev": {"energy_mev": [1.5, 20.0, 60.0, 100.0], "ap8min": [38, 0.20, 0.10, 0.068], "ap8max": [6.8, 0.064, 0.043, 0.035]},
    "uncertainty": "[S] at 1.5, 20, 60, 100 MeV (table, captions swapped in print); other points Fig. 1 by eye +-25 %",
    "post_ap8_models_over_ap8": "PSB97 3.5-4.2x and LATRM 2.7-2.9x at 20-100 MeV; TPM-1 0.11x at 1.5 MeV, 2.5-3.2x at 20-100 MeV",
    "source": "Lauenstein & Barth 2005, NSREC Data Workshop W-16 (NTRS 20050209938), Fig. 1 and Table III-as-printed [S]/[D]",
},
```

### 2.3 ISS-like LEO, independent 1976 computation: 400 km, 57°, AP8MAX — Watts & Wright 1976 (NASA TM X-73358)

"The fluxes were obtained by using James Vette's new model environments AP8 max for the protons and AE4–AE6 max for the
electrons in a program that averages the flux along the orbital trajectory for several orbits … an uncertainty factor of four
in the electron environment and two in the proton environment" [S]; "enhancement of the proton belt by perhaps a factor of two
during the quiet part of the cycle" [S]. Appendix A tabulates integral and differential fluxes per cm² per day for 200–800 km
and 28.5/35/45/57/90°; the 57° / 400 km column, converted to per second [S → I]:

| E (MeV) | 0.05 | 0.25 | 0.5 | 1 | 1.5 | 2 | 3 | 4.5 | 6 | 10 | 15 | 30 | 50 | 100 | 200 | 300 | 400 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| > E (cm⁻² s⁻¹) | 5.5e3 | 2.2e3 | 715 | 319 | 205 | 148 | 90 | 50 | 34 | 18.4 | 12.6 | 8.5 | 5.8 | 2.7 | 0.73 | 0.25 | 0.07–0.11 |
| dJ/dE (cm⁻² s⁻¹ MeV⁻¹) | 3.6e4 | 6.5e3 | 1.5e3 | 382 | 155 | 86 | 41 | 15 | 6.2 | 2.0 | 0.56 | 0.19 | 0.11 | 0.039 | 0.0087 | 0.0024 | 0.0007 |

(The integral recomputed from the differential column agrees within 5 % from 1 to 300 MeV [I]; the 400 MeV integral digit was
fuzzy.) For 57° / 800 km: > 10 MeV 230, > 30 MeV 92, > 100 MeV 42 cm⁻² s⁻¹; for 35° / 400 km: > 10 MeV ≈ 21, > 100 MeV 2.7 [S→I].

Comparison with 2.2 [I]: W&W AP8MAX (1976 code, 57°) vs Lauenstein AP8MIN (SPENVIS, 51.6°): > 100 MeV 2.7 vs 5.3 (MIN/MAX = 2,
as expected at 400 km); > 15–20 MeV 12.6 vs 13; > 1.5 MeV 205 vs 64 (W&W higher — the low-energy end of AP-8 at low altitude is
the least trusted part of the model, cf. TPM-1 0.11×). The agreement at > 20 MeV between two independent orbit integrations
28 years apart fixes the ISS > 20 MeV orbit average at 13 ± 3 cm⁻² s⁻¹ (AP-8) and settles the table-swap question.

```python
"iss_like_400km_57deg_ww1976": {
    "orbit": "circular 400 km, 57 deg, orbit average", "model": "AP8MAX (epoch 1970, projected to 1980), MSFC code 1976",
    "kind": "integral_omnidirectional",
    "energy_mev": [0.05, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.75, 4.5, 6.0, 10.0, 15.0, 30.0, 50.0, 100.0, 200.0, 300.0],
    "flux_cm2_s": [5.5e3, 2.2e3, 715, 319, 205, 148, 114, 90, 65, 50, 34, 18.4, 12.6, 8.5, 5.8, 2.7, 0.73, 0.25],
    "differential_cm2_s_mev": [3.6e4, 6.5e3, 1.5e3, 382, 155, 86, 57, 41, 25, 15, 6.2, 2.0, 0.56, 0.19, 0.11, 0.039, 0.0087, 0.0024],
    "source": "Watts & Wright 1976, NASA TM X-73358, Appendix A pp. 77 and 82 (per cm2 per day, /86400) [S]",
},
```

### 2.4 GTO 30 600 × 500 km × 10° (AP8MAX; AP9 mean for comparison) — Huston, Ginet & Johnston 2013

Slide 14 "Proton Mean Spectra – GTO", fluence per year, read from the 560 × 420 px raster upscaled ×3 [D ± 25 %]; converted to
flux with 3.156 × 10⁷ s/yr and integrated with power-law segments [I]:

| E (MeV) | 0.1 | 0.4 | 1 | 2 | 4 | 6 | 10 | 15 | 20 | 30 | 50 | 80 | 100 | 150 | 200 | 300 | 400 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AP8MAX fluence (cm⁻² MeV⁻¹ yr⁻¹) | 7e15 | 1.3e15 | 1.0e14 | 7.6e12 | 1.1e12 | 3.2e11 | 5.4e10 | 1.4e10 | 3.3e9 | 7.9e8 | 2.9e8 | 1.4e8 | 9.5e7 | 5.4e7 | 1.9e7 | 6.9e6 | 3.5e6 |
| dJ/dE (cm⁻² s⁻¹ MeV⁻¹) [I] | 2.2e8 | 4.1e7 | 3.2e6 | 2.4e5 | 3.5e4 | 1.0e4 | 1.7e3 | 444 | 105 | 25 | 9.2 | 4.4 | 3.0 | 1.7 | 0.60 | 0.22 | 0.11 |
| > E (cm⁻² s⁻¹) [I] | 3.9e7 | 1.1e7 | 1.3e6 | 2.6e5 | 6.6e4 | 2.7e4 | 7.0e3 | 2.5e3 | 1.3e3 | 795 | 492 | 310 | 237 | 124 | 72 | 36 | 20 |

AP9 v1.10 perturbed mean: identical to AP8MAX within the reading error below 15 MeV, 1.5× at 20 MeV, 3× at 30–60 MeV and
4–5× at 100–400 MeV [D]; "AP9 fluxes generally higher, especially at low altitude … higher in heart of inner zone" [S].

```python
"gto_30600x500km_10deg": {
    "orbit": "GTO 30600 x 500 km, 10 deg, orbit average", "model": "AP8MAX (AE9/AP9 package v1.10 comparison run)",
    "kind": "differential_omnidirectional",
    "energy_mev": [0.1, 0.4, 1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 20.0, 30.0, 50.0, 80.0, 100.0, 150.0, 200.0, 300.0, 400.0],
    "differential_cm2_s_mev": [2.2e8, 4.1e7, 3.2e6, 2.4e5, 3.5e4, 1.0e4, 1.7e3, 444, 105, 25, 9.2, 4.4, 3.0, 1.7, 0.60, 0.22, 0.11],
    "integral_cm2_s": [3.9e7, 1.1e7, 1.3e6, 2.6e5, 6.6e4, 2.7e4, 7.0e3, 2.5e3, 1.3e3, 795, 492, 310, 237, 124, 72, 36, 20],
    "ap9_mean_over_ap8max": {"energy_mev": [10, 20, 30, 60, 100, 400], "ratio": [1.0, 1.5, 3, 3, 4, 5]},
    "uncertainty": "+-0.1 decade (raster, 25 %); integral derived [I]",
    "source": "Huston, Ginet & Johnston, NSREC 2013 (AFRL 377ABW-2013-0574) slide 14 [D]",
},
```

### 2.5 HEO / Molniya-type 2 000 × 26 750 km, 63.4°, ω = 270° (AP-8 MAX) — Lauenstein & Barth 2005 Table IV, Fig. 5

| E (MeV) | 0.1 | 0.3 | 1 | 1.5 | 2 | 3 | 5 | 7 | 10 | 15 | 20 | 30 | 40 | 60 | 100 | 150 | 200 | 300 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AP-8 MAX dJ/dE (cm⁻² s⁻¹ MeV⁻¹) | 6e7 | 2.3e7 | 4e6 | **1.4e6** | 6e5 | 2e5 | 4e4 | 1.5e4 | **5.5e3** | 1.2e3 | **283** | 50 | 15 | **2.9** | 1.0 | 0.3 | 0.12 | 0.035 |
| > E (cm⁻² s⁻¹) [I] | 1.7e7 | 9.5e6 | 2.3e6 | 1.1e6 | 6.4e5 | 2.9e5 | 9.6e4 | 4.6e4 | 1.8e4 | 4.9e3 | 1.8e3 | 538 | 256 | 116 | 48 | 20 | 10.5 | 3.9 |

Bold = Table IV [S]; the rest Fig. 5 by eye [D ± 25 %]; integrals by power-law segments [I]. Ratios to AP-8 MAX [S]: CRRESPRO
quiet 0.29 / 0.14 / 0.11 / 0.78 and active 0.37 / 0.62 / 0.17 / 3.0 at 1.5 / 10 / 20 / 60 MeV; TPM-1 quiet 0.098 / 0.024 /
0.030 / 0.17. Note the soft spectrum: this orbit's protons are the L = 2–3 low-energy population, > 30 MeV is only 540 cm⁻² s⁻¹.

```python
"heo_molniya_2000x26750km_63p4deg": {
    "orbit": "2000 x 26750 km, 63.4 deg, omega = 270 deg, orbit average, solar maximum (2012)", "model": "AP-8 MAX via SPENVIS",
    "kind": "differential_omnidirectional",
    "energy_mev": [0.1, 0.3, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 100.0, 150.0, 200.0, 300.0],
    "differential_cm2_s_mev": [6e7, 2.3e7, 4e6, 1.4e6, 6e5, 2e5, 4e4, 1.5e4, 5.5e3, 1.2e3, 283, 50, 15, 2.9, 1.0, 0.3, 0.12, 0.035],
    "integral_cm2_s": [1.7e7, 9.5e6, 2.3e6, 1.1e6, 6.4e5, 2.9e5, 9.6e4, 4.6e4, 1.8e4, 4.9e3, 1.8e3, 538, 256, 116, 48, 20, 10.5, 3.9],
    "uncertainty": "[S] at 1.5, 10, 20, 60 MeV; others Fig. 5 by eye +-25 %; integral derived [I]",
    "source": "Lauenstein & Barth 2005 (NTRS 20050209938) Table IV and Fig. 5 [S]/[D]",
},
```

---

## 3. Dose vs aluminium depth per orbit

### 3.1 400 km / 57° and 28.5° (and 800 km / 57°) — Watts & Wright 1976 Appendix C (the only split source found)

Geometry [S]: "point tissue receiver at the center of a spherical aluminum shell of the given thickness" for trapped protons
(method of their Ref. 18) and cosmic rays (interpolated from Ref. 13); electrons and bremsstrahlung "isotropically incident on
an aluminum infinite plane shield rather than a sphere" (Ref. 19) — "the differences in dose rates for the two geometries are
insignificant when compared to environmental uncertainties". Rads/day in tissue; multiply by 365.25 for rad/yr. Environment:
AP8MAX protons, AE4–AE6 MAX electrons (no solar protons). No nuclear secondaries are mentioned for the proton term.

57.0°, 400 km [S] (rad/day; rad/yr in brackets for the proton and total columns):

| t (g/cm² Al) | 0.10 | 0.25 | 0.50 | 0.75 | 1.0 | 1.5 | 2.0 | 3.0 | 4.0 | 5.0 | 6.0 | 8.0 | 10 | 15 | 20 | 25 | 30 | 40 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| protons | 3.904 (1426) | 1.147 (419) | 0.592 (216) | 0.409 (149) | 0.312 (114) | 0.226 (83) | 0.180 (66) | 0.129 (47) | 0.103 (38) | 0.085 (31) | 0.072 (26) | 0.054 (20) | 0.042 (15) | 0.026 (9.5) | 0.018 (6.6) | 0.012 (4.4) | 0.009 (3.3) | 0.005 (1.8) | 0.003 (1.1) |
| electrons | 35.563 | 10.621 | 3.038 | 1.022 | 0.366 | 0.031 | 0.001 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| bremsstrahlung | 0.006 | 0.005 | 0.004 | 0.003 | 0.003 | 0.002 | 0.002 | 0.002 | 0.001 | 0.001 | 0.001 | 0.001 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| cosmic rays | 0.013 | 0.013 | 0.013 | 0.013 | 0.013 | 0.012 | 0.012 | 0.012 | 0.012 | 0.012 | 0.012 | 0.012 | 0.012 | 0.012 | 0.011 | 0.011 | 0.011 | 0.010 | 0.009 |
| total | 39.49 (14 420) | 11.79 (4 305) | 3.647 (1 332) | 1.448 (529) | 0.694 (254) | 0.273 (100) | 0.197 (72) | 0.144 (53) | 0.118 (43) | 0.099 (36) | 0.086 (31) | 0.067 (24) | 0.055 (20) | 0.039 (14) | 0.030 (11) | 0.024 (8.8) | 0.020 (7.3) | 0.016 (5.8) | 0.013 (4.7) |

28.5°, 400 km [S]: protons 0.937 / 0.498 / 0.333 / 0.264 / 0.221 / 0.177 / 0.151 / 0.118 / 0.098 / 0.083 / 0.072 / 0.056 / 0.045 /
0.029 / 0.020 / 0.015 / 0.011 / 0.007 / 0.004 rad/day on the same grid (0.1 → 50 g/cm²); electrons 0.186 / 0.019 / 0.003 / 0.001
then 0; bremsstrahlung 0; cosmic rays 0.005 throughout; totals 1.129 → 0.010.
57.0°, 800 km [S]: protons 41.8 / 11.3 / 5.57 / 3.79 / 2.86 / 2.10 / 1.68 / 1.25 / 1.04 / 0.89 / 0.78 / 0.625 / 0.522 / 0.374 / 0.284 /
0.224 / 0.181 / 0.126 / 0.091 rad/day; electrons 103.6 / 24.6 / 6.65 / 2.19 / 0.762 / 0.063 / 0.002 then 0; bremsstrahlung
≤ 0.016; cosmic 0.015 → 0.012; totals 145.5 → 0.103.

Shape [I]: behind 2 g/cm² the ISS-like proton dose is 66 rad/yr (57°) or 55 rad/yr (28.5°); it falls to 0.5× at 5 g/cm², 0.23×
at 10, 0.10× at 20 and 0.03× at 50 g/cm² (57°). The 57°/28.5° proton ratio is 4.2 at 0.1 g/cm² but only 1.0–1.2 beyond
2 g/cm² — the higher inclination adds soft protons and the outer-zone electron "horns" (electron dose 35.6 vs 0.19 rad/day at
0.1 g/cm²), not penetrating protons. Text [S]: "the trapped proton component is dominant for shield thicknesses from 1.0 to
30 g/cm² … cosmic rays place a lower limit on dose rates achievable of approximately 0.01 rads/day independent of shield
thickness"; "no calculation was made for bremsstrahlung [in the Spacelab model] because … the bremsstrahlung dose rate is
unimportant when compared to the dose rate resulting from other particles".

```python
"dose_depth_ww1976_400km_57deg": {
    "geometry": "tissue point at centre of spherical Al shell (protons, GCR); isotropic slab (electrons, bremsstrahlung)",
    "environment": "AP8MAX + AE4/AE6 MAX, orbit average 400 km x 57 deg", "unit": "rad(tissue)/yr",
    "thickness_g_cm2": [0.10, 0.25, 0.50, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0],
    "trapped_protons": [1426, 419, 216, 149, 114, 83, 66, 47, 38, 31, 26, 20, 15.3, 9.5, 6.6, 4.4, 3.3, 1.8, 1.1],
    "trapped_electrons": [12990, 3879, 1110, 373, 134, 11.3, 0.4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    "bremsstrahlung": [2.2, 1.8, 1.5, 1.1, 1.1, 0.7, 0.7, 0.7, 0.4, 0.4, 0.4, 0.4, 0, 0, 0, 0, 0, 0, 0],
    "gcr": [4.7, 4.7, 4.7, 4.7, 4.7, 4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.0, 4.0, 4.0, 3.7, 3.3],
    "total": [14424, 4305, 1332, 529, 254, 100, 72, 53, 43, 36, 31, 24.5, 20.1, 14.2, 11.0, 8.8, 7.3, 5.8, 4.7],
    "source": "Watts & Wright 1976, NASA TM X-73358, Appendix C p. 127 (rads/day x 365.25) [S]",
},
"dose_depth_ww1976_400km_28p5deg_protons": {"thickness_g_cm2": [0.10, 0.25, 0.50, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0],
    "trapped_protons_rad_yr": [342, 182, 122, 96, 81, 65, 55, 43, 36, 30, 26, 20, 16.4, 10.6, 7.3, 5.5, 4.0, 2.6, 1.5],
    "source": "Watts & Wright 1976, Appendix C p. 112 [S]"},
"dose_depth_ww1976_800km_57deg_protons": {"thickness_g_cm2": [0.10, 0.25, 0.50, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0],
    "trapped_protons_rad_yr": [15280, 4127, 2036, 1384, 1046, 766, 613, 455, 380, 326, 286, 228, 191, 137, 104, 82, 66, 46, 33],
    "source": "Watts & Wright 1976, Appendix C p. 129 [S] (fuzzy digits at 0.75-1.5 and 4-5 g/cm2, +-3 %)"},
```

### 3.2 GTO 30 600 × 500 km × 10° — Huston 2013 slide 15 (total dose, AE8MAX + AP8MAX, rad(Si)/yr, semi-infinite slab)

[D ± 25 %]: 0.1 mm 8.9e6; 0.2 4.5e6; 0.3 2.9e6; 0.5 1.4e6; 0.8 5.9e5; 1.0 3.7e5; 1.5 1.4e5; 2 5.8e4; 3 2.1e4; 4 1.0e4; 5 4.0e3;
6 2.2e3; 8 1.3e3; 10 9.8e2; 14 7.4e2; 20 5.2e2; 25 4.5e2; 30 3.4e2 rad(Si)/yr. The curve breaks at 4–6 mm Al (1.1–1.6 g/cm²):
above it the electron/bremsstrahlung term is gone and the slope is the trapped-proton slope (×0.35 per decade of thickness,
10 → 30 mm). Ax9 mean is 1.0–1.3× Ax8max below 3 mm and 3–4× at 10–30 mm (AP9's harder high-energy tail). No split is given;
the proton-only curve is therefore ≈ the Ax8max curve beyond 6 mm and bounded above by it between 2 and 6 mm [I].

```python
"dose_depth_huston2013_gto_total_ax8max": {
    "geometry": "semi-infinite slab, rad(Si), AE9/AP9 v1.10 dose kernels", "environment": "AE8MAX + AP8MAX, GTO 30600 x 500 km x 10 deg",
    "thickness_mm_al": [0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 20.0, 25.0, 30.0],
    "total_rad_si_yr": [8.9e6, 4.5e6, 2.9e6, 1.4e6, 5.9e5, 3.7e5, 1.4e5, 5.8e4, 2.1e4, 1.0e4, 4.0e3, 2.2e3, 1.3e3, 9.8e2, 7.4e2, 5.2e2, 4.5e2, 3.4e2],
    "proton_dominated_above_mm": 6.0, "ax9_mean_over_ax8max": {"mm": [1, 3, 5, 10, 30], "ratio": [1.1, 1.3, 2, 3.5, 3.3]},
    "source": "Huston, Ginet & Johnston, NSREC 2013 slide 15 [D +-25 %]",
},
```

### 3.3 Secondary anchors

* LEO 800 km × 90°, Huston slide 12, Ax8max total rad(Si)/yr vs mm Al [D ± 30 %]: 0.1 mm 3.6e4; 0.5 4.4e3; 1 1.5e3; 2 5.5e2;
  3 3.2e2; 5 1.5e2; 10 85; 20 50; 30 36. Beyond 5 mm this is the proton term; compare W&W 57°/800 km protons (tissue, sphere):
  5 g/cm² (18.5 mm) 326 rad/yr vs Huston ~40 rad(Si)/yr at 18.5 mm — a factor ~8, of which inclination (57° vs 90°: polar
  orbits spend less time in the SAA) and the 1976 vs 2013 transport account for unknown shares; do not mix the two series [I].
* APEXRAD (measured, APEX 362 × 2544 km, 70°, 1994–96) vs CREME96/TRP-AP8MIN, rad/yr, 4π [S] (CREME help page): 35°/500 km:
  360 / 300 / 180 (APEXRAD) vs 261 / 201 / 159 (AP8MIN) at 82 / 232 / 457 mils Al (0.56 / 1.6 / 3.1 g/cm²); 70°/1000 km: 3600 /
  2000 / 1600 vs 1846 / 1266 / 958; 35°/1000 km: 5200 / 4000 / 3600 vs 3746 / 2576 / 1950. "In most other cases, AP8MIN
  predicts a dose which is only ~50–70 % of that predicted by APEXRAD" [S]. The 1000 km rows are the nearest published
  dose-depth anchor to a "2000 km inner-belt" orbit; no SHIELDOSE table for a ~2000 km circular orbit was found (§6.8).
* ISS internal: NASA pre-flight worst-case total dose "< 20 rad(Si)/year" inside the pressurised elements (NTRS 20060056405,
  via search snippet, not read in full) — consistent with W&W 10–20 g/cm² values (15–20 rad/yr) [I].

---

## 4. Trapped electrons in the same orbits (why they are treated separately)

Fluxes. ECSS Fig. I-2(a), AE-8 at the equator [D ± 5 %]: at L = 1.5 the integral flux > 0.5 / 1 / 2 / 3 / 4 MeV is 5.6e6 /
8.5e5 / 1.6e5 / 1.0e4 / 74 cm⁻² s⁻¹; at L = 2.0 (slot) 7.3e6 / 7.5e4 / 3.1e3 / 1.0e2 / 3.8; in the outer zone the peaks are
1.1e7 (> 0.5 MeV, L = 4.6), 3.8e6 (> 1 MeV, L = 4.4), 7.0e5 (> 2 MeV, L = 4.0), 1.7e4 (> 4 MeV, L = 3.4) and 2.3e3 (> 5 MeV,
L = 3.2). AE-8 ends at 7 MeV; no trapped electron exists above ~7–10 MeV in the model, and CRRES saw up to 30 MeV only in
the 1991 injection (Lauenstein & Barth [S]). ISS-like orbit (W&W 57° / 400 km, AE4–AE6 MAX) [S → I]: > 0.5 MeV 1.0e4, > 1 MeV
3.6e3, > 2 MeV 700, > 3 MeV 124, > 3.75 MeV 11, > 4.5 MeV 0.07 cm⁻² s⁻¹ — i.e. the electron flux at 400 km/57° exceeds the
proton flux > 1 MeV (319) by 10× at 1 MeV but is softer than any proton spectrum. HEO 8 000 × 26 750 km (Lauenstein Table V,
AE-8 MAX) [S]: > 0.5 MeV 2.1e6, > 1 MeV 7.0e5, > 2 MeV 1.3e5, > 4 MeV 3.4e3; the newer CRRESELE average is 0.06–0.17× AE-8
above 2 MeV, and "the AE8 trapped electron model clearly overpredicts the electron fluxes in the outer electron belt …
a factor of 5 to 10 in the peak regions" (Armstrong & Colborn [S]).

Range and dose. In the W&W 400 km/57° table the electron dose falls from 35.6 rad/day at 0.1 g/cm² to 0.366 at 1.0 and 0.001 at
2.0 g/cm² Al (×10⁻⁴·⁵ over 1.9 g/cm²), while the proton dose falls only from 3.9 to 0.18 (×0.05) [S]; at 800 km the electron
term is 104 rad/day at 0.1 g/cm² and 0.002 at 2 g/cm². The GTO total-dose curve shows the same break at 4–6 mm (1.1–1.6
g/cm²) [D]. Bremsstrahlung is ≤ 0.016 rad/day everywhere in W&W, i.e. < 5 % of the proton dose beyond 1 g/cm². Rigidity [I]: a
1 MeV electron has p = 1.42 MeV/c, R = 1.42 MV; 5 MeV → 5.5 MV; 7 MeV → 7.5 MV; a 30 MeV proton has R = 239 MV and a 100 MeV
proton 444 MV. A toroid sized to deflect 100 MeV protons (bending power ~1.5 T m) therefore excludes every trapped electron
trivially, but 2 g/cm² of aluminium (7.4 mm) already does that for free — so the electron term must be removed from both
sides of the comparison, and the comparison is proton-only behind ≥ 2 g/cm². The practical consequences for a small satellite
are (a) the unshielded "total dose" figures (10⁴–10⁷ rad/yr) are electron figures and irrelevant to the magnet question,
(b) the electron-generated bremsstrahlung behind the vessel wall is negligible next to the proton dose in LEO/GTO.

---

## 5. Angular distribution of trapped protons (the isotropy assumption)

**Pitch-angle (mirror-point) anisotropy.** Trapped protons bounce between mirror points; the omnidirectional AP-8 flux at a
point is the flux of particles whose mirror field B_m ≥ local B. At L = 1.5 Sawyer & Vette Fig. 133 shows the flux falling
with B/B₀ [D ± 20 %]: at 0.1–1 MeV, 5.2e5 (B/B₀ = 1.00), 8.7e4 (1.40), 9.6e3 (2.00), 1.4e3 (2.40), 69 (2.60); at 100 MeV
1.1e4, 9e3, 3e3, ~3e2, ~10. Converting mirror B/B₀ to equatorial pitch angle (sin²α_eq = B₀/B_m) gives α_eq = 90°, 57.7°,
45°, 40.2°, 38.3°: the low-energy equatorial distribution drops by 6× from 90° to 58° and by 50× to 45°, the 100 MeV
distribution only by 1.2× to 58° and 3.7× to 45°, and both collapse near 38–40°, well outside the dipole loss cone (for L = 1.5
the 100 km atmosphere sits at B/B₀ = 4.5, α_lc = 28°) [I]. In the equatorial plane the flux is therefore confined to local
pitch angles within roughly ±35° (low E) to ±50° (100 MeV) of 90°; averaged over bounce, the particles seen off the equator are
near their mirror points, so at low altitude "the angular distributions for trapped particle fluxes in low Earth orbit are
'pancake' shaped, with most of the particles arriving from directions perpendicular to the magnetic field lines. Thus, actual
dose could be considerably different from the dose predicted using isotropic fluxes if the shielding perpendicular to the
magnetic field is markedly different from the average shielding" (Watts & Wright 1976 [S]). Anderson et al. 2004 [S] use
the Heckman–Nakano / Kern form J(θ,λ)/J₄π ∝ exp[−(θ−π/2)²/(2σ_θ²)] × exp[−(r_g/h_s) cos I cos λ] with σ_θ = √(h_s/(K sin I))
(scale height h_s, dip angle I, gyroradius r_g): "near a mirror point, the spiraling particle paths are nearly normal to the
field lines (i.e., pitch angle approaches 90°)". Van Allen Probes/REPT (Selesnick et al. 2014, abstract [S]): "equatorial pitch
angle distributions show that trapped solar protons are confined near the magnetic equator but that CRAND protons can reach low
altitudes. Narrow pitch angle distributions near the outer edge of the inner belt are characteristic of proton trapping limits";
Lozinski et al. 2021 fit j ∝ sinⁿ(α_eq) at L = 2 and find that "anisotropy of proton pitch angle distributions at L < 1.5 shows
either an increase or decrease toward higher L depending on D_LL" and that the 90° flux at 2–20 MeV decreased while the 45°
flux increased over 2014–2018 ("a steady reduction in anisotropy") [S]. PAMELA (350–610 km) [S]: fluxes "exhibit high angular
and radial dependencies"; equatorially mirroring protons are observable only up to L ≈ 1.18, and the measured distributions
"result in strips of limited width parallel to the 'drift loss cone'"; the unidirectional adaptation of AP8MIN (UP8-min)
"overestimat[es] fluxes by about one order of magnitude" at these altitudes while PSB97's pitch-angle dependence "appear[s] to
be consistent" with the data.

**East–West effect (low altitude).** CREME help [S]: "omnidirectional does not imply isotropic … the low-altitude trapped
proton flux is highly anisotropic, with the flux concentrated about a plane which is perpendicular to the local magnetic field
line. In addition, there is also the so-called 'east-west effect', by which more protons arrive from westerly directions than
from easterly directions … Anisotropies are more pronounced at high energies, where the protons have larger gyroradii … [and]
decrease with increasing altitude". ECSS I.1.4.2 [S]: "The ratio of the East and West peak fluxes is about 4,6 for 100 MeV
protons in an ISS type orbit. Measurements from MIR are also available which are consistent with this ratio"; "the current
standard AP-8 model does not treat this effect". Lauenstein & Barth [S]: "while this effect averages out in non-oriented
spacecraft, it is important for missions with fixed orientations such as the International Space Station."

**Implication for the Störmer/transmission model [I].** Our transmission assumes isotropic incidence on the toroid. For a
spinning or tumbling satellite the omnidirectional AP-8 flux times an isotropic transmission is the right orbit average; for a
stabilised satellite the incident protons arrive (i) nearly perpendicular to B at the local point, and (ii) at the equator
within ±35–50° of the plane normal to B. A toroid whose axis is kept along B (the magnetic-equatorial orientation for an
equatorial orbit) is hit mostly at normal incidence through its "barrel", which is its best-shielded direction; a toroid with
its axis perpendicular to B receives the pancake through its end-caps. The anisotropy therefore changes the answer by the
end-cap/barrel transmission ratio, which can be a factor of several, and must be treated as an orientation parameter rather
than averaged away. At low altitude the east–west factor (4.6 at 100 MeV) adds a longitude-of-arrival asymmetry that an
axially symmetric toroid does not see but a one-sided passive shield does.

---

## 6. Pitfalls / what not to compare

1. **Lauenstein & Barth 2005 Tables II and III have swapped captions.** As printed, "Table II … 400 km 51.6°" lists 442 / 143 /
   96 / 65 cm⁻² s⁻¹ and "Table III … 800 km 98°" lists 64 / 13 / 8.6 / 5.3. Their own Fig. 1 (400 km) shows the AP-8 MIN integral
   curve at ≈ 14 cm⁻² s⁻¹ at 20 MeV and Fig. 3 (800 km) at ≈ 1.5 × 10², the differential values follow the same pattern
   (Fig. 2 vs Fig. 4), Watts & Wright give 12.6 (> 15 MeV) and 230 (> 10 MeV) for 400 and 800 km, and the APEXRAD/TRP doses
   scale the same way. Use 64 / 13 / 8.6 / 5.3 for the ISS orbit [I]. The model-ratio columns (PSB97, LATRM, TPM-1) were kept
   with the numbers they sit next to in print; they are plausible for either orbit (factors 2–4) so the risk is small.
2. **Omnidirectional ≠ isotropic** (§5). AP-8 integral fluxes are 4π-integrated counts per cm² per second; a Störmer transmission
   derived for an isotropic distribution applied to a pancake distribution is an orientation-dependent approximation.
3. **AP-8 is low by ~2× at LEO and the new models are higher.** Armstrong & Colborn (factor 2, > 15 MeV, below 2000 km);
   Lauenstein & Barth (PSB97/LATRM 2.7–4.2× at 20–100 MeV for the ISS orbit); Huston 2013 (AP9 "generally higher, especially at
   low altitude … higher in heart of inner zone"; "uncertainty in flux due to space weather and measurement uncertainty can be a
   factor of 5–10"); APEXRAD (AP8MIN dose 50–70 % of measured). Conversely PAMELA finds the unidirectional AP8 adaptation 10×
   too high at L < 1.2, 350–610 km, > 70 MeV — the low-altitude edge is where the model is worst in both directions. Quote any
   AP-8 result with a factor-2 band, and never add a design margin on top of an already "corrected" flux twice.
4. **Solar minimum vs maximum, epochs and field models.** At 400 km AP8MIN exceeds AP8MAX by ~2× (W&W text; Lauenstein AP-8 MAX
   differential 0.035 vs 0.068 at 100 MeV); above ~1000 km or at B/B₀ = 1 for L ≥ 1.5 the two are identical (Sawyer & Vette). The
   ECSS Fig. I-2 caption does not say which version is plotted; at L ≥ 1.5 it does not matter, at L = 1.15–1.3 it does. The
   inner-belt heart is *not* solar-cycle dependent in AP-8; the long-term ~75 % variation found by Lozinski at 7.5 MeV, L = 1.3,
   and the 1991-type injections are outside the model.
5. **GPS is not a trapped-proton orbit.** At 20 200 km / 55° the AP8MAX fluence ends at 4 MeV and AP9's at 15 MeV (Huston slide
   17); Chen et al. 2020 [S]: "the four model curves are overlapping … for energies > ~10 MeV due to the dominance of SEP
   particles"; protons there are solar, and 100 mil Al removes the trapped ones. MEO between 2000 and 8000 km (L = 1.3–2.3) is
   the real proton problem; the GTO and the Molniya perigee pass through it, which is why those orbits are listed.
6. **Dose quantities differ between sources.** W&W: tissue, centre of an aluminium sphere, protons without nuclear secondaries,
   1976 ranges. AE9/AP9 package (Huston): rad(Si), semi-infinite slab (one-sided irradiation, which for protons equals the
   transmission dose of a slab — SPENVIS SHIELDOSE help [S]), total of electrons + bremsstrahlung + protons, dose kernels with
   10 % stated accuracy for the mono-energetic depth-dose data (SHIELDOSE help [S]). SHIELDOSE-2 offers "no nuclear attenuation"
   (default) or local charged-secondary deposition (NOM/SPENVIS sd2 input list [S]). A sphere of radius t sees the full 4π
   flux through t everywhere; a slab of thickness t under 2π irradiation sees mean path 2t — do not compare slab and sphere
   numbers at equal t, and do not compare rad(Si) with rad(tissue) better than ~10 %.
7. **Thresholds and ranges.** 1 MeV protons stop in 0.0037 g/cm² Al, 10 MeV in 0.17, 30 MeV in 1.1, 100 MeV in 9.8 g/cm² (NIST
   PSTAR, see `spe_and_passive_inputs.md`). Behind the 2 g/cm² that any pressure vessel or electronics box has, only the > 40 MeV
   part of the spectra in §2 matters: for the ISS orbit that is ≈ 10 cm⁻² s⁻¹, for GTO ≈ 600, for L = 1.5 ≈ 2.5 × 10⁴. A magnet
   that only bends < 30 MeV protons changes nothing a 2 g/cm² wall has not already done.
8. **No published SHIELDOSE table for a ~2000 km circular orbit was found.** The nearest anchors are W&W 800 km (protons 613
   rad/yr behind 2 g/cm² at 57°), the APEXRAD/TRP 1000 km rows (1 266 rad/yr AP8MIN at 232 mils, 70°) and the GTO curve. For
   the inner-belt-heart experiment the passive side has to be computed from the L = 1.5 spectrum with our own range–energy
   model and checked against the GTO and 800 km curves in shape, not in absolute value.
9. **Point spectrum vs orbit average.** The L = 1.5 table is a point (B/B₀ = 1) spectrum; it is the orbit average only for a
   circular geomagnetic-equatorial orbit (dipole altitude 3190 km). Any inclined orbit at that altitude samples B/B₀ > 1 and
   the slot, and its average is lower (the > 10 MeV flux falls 2.4× between B/B₀ = 1 and 1.4 at L = 1.5 [D]).
10. **Secular drift of the SAA** (0.3° yr⁻¹ westward, ~10° since the models were built — ECSS I.1.4.3 [S]) moves the LEO flux
    in longitude, not its orbit average; it matters for time-resolved or oriented analyses only.
11. **Huston's "Ax8max" dose curves contain electrons.** Below 5 mm Al the GTO and polar-LEO curves are electron curves; use them
    for protons only beyond ~6 mm (1.6 g/cm²).

---

## 7. Sources

1. ECSS-E-ST-10-04C, *Space engineering — Space environment*, ECSS Secretariat, ESA-ESTEC, 15 November 2008 (second issue),
   https://ecss.nl/wp-content/uploads/standards/ecss-e/ECSS-E-ST-10-04C15November2008.pdf — clause 9.2.1, Annex I §I.1.2–I.1.4,
   Figure I-2 (p. 165, vector) and I-3. Extract: `sources_txt/ecss_e_st_10_04c_2008_annexI_trapped_fig_i2_extracted.txt`
   (includes the full extracted polylines). Rev.1 DIR1 (2019) was also downloaded; its trapped-radiation figures are unchanged.
2. Sawyer D. M., Vette J. I., *AP-8 Trapped Proton Environment for Solar Maximum and Solar Minimum*, NSSDC/WDC-A-R&S 76-06
   (NASA-TM-X-72605), December 1976, https://ntrs.nasa.gov/api/citations/19770012039/downloads/19770012039.pdf — §I text; Figs
   132–134 (flux vs energy at L = 1.20 / 1.50 / 2.00 for B/B₀ steps). Extract: `sources_txt/sawyer_vette1976_ap8_nssdc76-06_ocr_excerpts.txt`.
3. Lauenstein J.-M., Barth J. L., *Radiation Belt Modeling for Spacecraft Design: Model Comparisons for Common Orbits*, IEEE NSREC
   2005 Radiation Effects Data Workshop paper W-16, NTRS 20050209938, https://ntrs.nasa.gov/api/citations/20050209938/downloads/20050209938.pdf
   — Figs 1–5, Tables I–V. Extract: `sources_txt/lauenstein_barth2005_nsrec_w16_model_comparisons.txt`.
4. Watts J. W. Jr., Wright J. J., *Charged Particle Radiation Environment for the Spacelab and Other Missions in Low Earth Orbit —
   Revision A*, NASA TM X-73358, Marshall Space Flight Center, 29 November 1976, https://ntrs.nasa.gov/api/citations/19770010036/downloads/19770010036.pdf
   — text pp. 1–7, Appendix A pp. 74–93, Appendix C pp. 110–134. Extract: `sources_txt/watts_wright1976_tmx73358_spacelab_leo_environment.txt`.
5. Huston S. L., Ginet G. P., Johnston W. R., *AE9/AP9 model comparisons* (Ax8 vs Ax9), IEEE NSREC, 9 July 2013, AFRL
   377ABW-2013-0574, https://www.vdl.afrl.af.mil/programs/ae9ap9/files/presentations/20130709_NSREC_Huston_AE9AP9modelcomparisons.pdf
   — slides 10–18. Extract: `sources_txt/huston2013_nsrec_ae9ap9_vs_ae8ap8_slides.txt`. (The companion paper, Ginet et al. 2013,
   *Space Sci. Rev.* 179, 579–615, doi:10.1007/s11214-013-9964-y, is open access at MIT DSpace but the server returned HTTP 429
   during this session; not read.)
6. Armstrong T. W., Colborn B. L., *Evaluation of Trapped Radiation Model Uncertainties for Spacecraft Design*, SAIC-TN-99020 /
   NASA CR-2000-210072, February 2000, https://ntrs.nasa.gov/api/citations/20000021571/downloads/20000021571.pdf — §1.4.
   Extract: `sources_txt/armstrong_colborn2000_saic_tn99020_ap8_ae8_uncertainties.txt`. Companion SAIC-TN-99030 (NTRS 20000021429) downloaded, not used.
7. CREME-MC help pages (Vanderbilt): *Omnidirectional Trapped Proton Fluxes* (quoting Watts, Parnell & Heckman 1989, AIP Conf.
   Proc. 186, and Daly et al. 1996, IEEE TNS 43, 403) and *APEXRAD* (tables vs Gussenhoven et al. 1997, IEEE TNS 44, 2161),
   https://creme.isde.vanderbilt.edu/CREME-MC/help/ ; SPENVIS help *Ionising dose model SHIELDOSE* (Seltzer 1980),
   https://spenvis.oma.be/help/background/shieldose/shieldose.html ; ESA NoM model page *SHIELDOSE-2* input list,
   https://nom.esa.int/models/sd2 . Extract: `sources_txt/creme_mc_help_ap8_anisotropy_apexrad_tables.txt`.
8. Adriani O. et al. (PAMELA collaboration), *Trapped proton fluxes at low Earth orbits measured by the PAMELA experiment*,
   ApJ Letters 799:L4 (2015), arXiv:1412.1258. Extract: `sources_txt/pamela2015_arxiv1412_1258_trapped_protons.txt`.
9. Anderson B. M., Nealy J. E., Luetke N. J., Sandridge C. A., Qualls G. D., *Simulation of Spatial and Temporal Radiation
   Exposures for ISS in the South Atlantic Anomaly*, AIAA/ICES 2004, NTRS 20040152077. Extract: `sources_txt/anderson2004_iss_saa_ap8min_hzetrn.txt`.
10. Selesnick R. S., Baker D. N., Jaynes A. N., Li X., Kanekal S. G., Hudson M. K., Kress B. T., *Observations of the inner
    radiation belt: CRAND and trapped solar protons*, JGR Space Physics 119, 6541–6552 (2014), doi:10.1002/2014JA020188 —
    abstract only (publisher copy paywalled; the DTIC reprint AD1034440 was refused to automated download).
11. Lozinski A. R., Horne R. B., Glauert S. A., Del Zanna G., Claudepierre S. G., *Modeling Inner Proton Belt Variability at
    Energies 1 to 10 MeV Using BAS-PRO*, JGR Space Physics 126 (2021), doi:10.1029/2021JA029777 (NERC open repository).
    Extract: `sources_txt/lozinski2021_jgr_inner_proton_belt_baspro.txt`.
12. Chen Y., Carver M. R., Morley S. K., Hoover A. S., *Determining Ionizing Doses in Medium Earth Orbits Using Long-Term GPS
    Particle Measurements*, IEEE Aerospace Conference 2021, arXiv:2012.00117. Extract: `sources_txt/chen2020_arxiv2012_00117_gps_dose.txt`.
13. Digitised / transcribed numbers for all of the above: `sources_txt/trapped_protons_digitised_and_transcribed_values.txt`.

Looked for and not usable: Stassinopoulos & Raymond 1988 (Proc. IEEE 76, 1423; paywalled, no open copy found); Ginet et al. 2013
(HTTP 429); SPENVIS/OMERE example outputs for an ISS orbit (none published with numbers; the MIT Suzaku SPENVIS reports need a
login); NTRS 20160013712 (AE9/AP9 vs AP8 for ISS) is an abstract only; Vette 1991 NSSDC 91-29 (model history, no flux tables);
Xapsos et al. 2003 probabilistic low-altitude model (no orbit tables in the open copy).
