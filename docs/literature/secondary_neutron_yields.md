# Thick-target secondary neutron source terms — sourced numbers (retrieved 2026-11-25)

Report of a research agent. Conventions as in `README.md`: **[S]** number stated by the cited source,
**[D]** derived from source tables/figures (method stated), **[I]** inference. Raw extracts of everything
read are in `sources_txt/` (file names given per section).

## Scope

The MAGSHIELD model treats the superconducting coil pack (Cu/steel/REBCO, tens of cm, hundreds of g/cm²)
as a perfect absorber: a GCR ion that hits it is counted as removed. In reality the pack is a *thick
(stopping-length) target* and re-emits secondary neutrons (plus charged fragments) toward the habitat;
the same physics sets the neutron source term inside polyethylene (PE) and aluminium slabs. This note
collects (1) total neutron yields per incident proton for thick C, Al, Fe/Cu, Pb targets at 0.1–5 GeV,
(2) yields per heavy ion (He … Fe, 100–800 MeV/n), (3) neutron fluence-to-dose coefficients at
1–1000 MeV, (4) published statements on the secondary (neutron + fragment) share of dose equivalent
behind Al and PE, and lists what could **not** be found.

## 1. Proton thick-target total neutron yields

### 1.1 Tesch (1985) compilation as reproduced in NCRP Report 144, Fig. 3.21

Verbatim [S] (NCRP 144, §3.4.3, pp. 77–80; `sources_txt/ncrp144_excerpts.txt`):

> "Figure 3.21 summarizes the total yields per incident proton for selected materials spanning the
> periodic table and a large range of incident proton kinetic energies (Tesch, 1985). This figure is
> the result of an extensive literature search of both measurements and calculations. Except at the
> highest energies, these data are for targets longer than the range of the incident protons. The
> plotted values are maximal, and, above ∼300 MeV, include some multiplicity effects due to secondary
> particle production in thick targets for proton energies above ∼300 MeV. An important feature is
> that, between 50 and 500 MeV, the neutron yield increases as Ep², while above 1 GeV it is
> approximately linear in Ep. […] Comparisons with the original references cited by Tesch reveal that
> the smoothed curves through all the data given in Figure 3.21 agree with individual measurements and
> calculations to within about a factor of two."

Tesch's own paper (Radiat. Prot. Dosim. 11(3), 165–172, 1985) is paywalled; only its abstract was
retrieved ("A simple method for the rough estimation of the neutron dose equivalent behind the lateral
concrete shielding of low energy (50–1000 MeV) proton accelerators …", `sources_txt/abstracts_tesch1985_kurosawa1999_2000.txt`).
**The numerical constants of his E² fit were NOT found** (see §7). NCRP 144 gives the curves only as a
figure, so they were digitised here (page rendered at 400 dpi, axes calibrated on the major ticks, dark
pixel runs read in the column at each energy; method and raw output in
`sources_txt/ncrp144_fig321_tesch_digitized.txt`). Curve assignment follows the right-hand labels
(Pb,Ta > Sn > Cu,Fe > Al > C); the curves cross near 100 MeV, so values at ≤ 150 MeV are given as an
unassigned cluster.

| Ep (MeV) | C | Al | Cu, Fe | Sn | Pb, Ta | note |
|---|---|---|---|---|---|---|
| 100 | ≈ 0.045 (lowest curve) | 0.10–0.28 (four curves, unassigned) | | | | crossing region |
| 150 | 0.106 | 0.214 | 0.46 | 0.60 | 0.70 | assignment by label order |
| 200 | 0.186 | 0.36 | 0.80 | 0.98 | 1.25 | |
| 300 | 0.40 | 0.73 | 1.57 | 1.9 | 2.7 | |
| 500 | 0.91 | 1.54 | 3.15 | 4.1 | 6.4 | |
| 700 | 1.45 | 2.35 | 4.7 | 6.4 | 10.9 | |
| 1000 | 2.2 | 3.6 | 7.1 | 10.1 | 17.9 | |
| 2000 | 4.7 | 7.4 | 14.8 | 21.8 | 41 | |
| 3000 | 7.2 | 11.1 | 22.3 | 33 | 64 | |
| 5000 | 11.9 | 18.2 | 37 | 55 | 108 | |

All entries **[D]**, n/p (neutrons per incident proton, all neutron energies, 4π), read-off error
≈ ±15 % on top of the factor-of-two scatter NCRP assigns to the curves. Material ratios at 1 GeV from
this table, C : Al : Cu-Fe : Sn : Pb = 0.31 : 0.50 : 1 : 1.4 : 2.5 [D], versus the PDG rule below.

### 1.2 Particle Data Group rule of thumb [S]

PDG review "Radioactivity and radiation protection" (2005 edition, §29.3.2;
`sources_txt/pdg2005_radioactivity_radiation_protection.txt`):

> "At proton accelerators neutron yields emitted per incident proton by different target materials are
> roughly independent [4] of proton energy between 20 MeV and 1 GeV and are given by the ratio
> C:Al:Cu-Fe:Sn:Ta-Pb = 0.3 : 0.6 : 1.0 : 1.5 : 1.7. Above 1 GeV the neutron yield [5] is proportional
> to E^m, where 0.80 ≤ m ≤ 0.85."

(The *ratio* is energy independent; the absolute yield is not.)

### 1.3 Carpenter semi-empirical formula (spallation-source form) [S]

Filges & Goldenbaum, *Handbook of Spallation Research* (Wiley-VCH 2009), ch. 1, eqs. (1.4)–(1.5)
(`sources_txt/filges_goldenbaum_2009_ch1_excerpt.txt`):

> "Carpenter [56] used the measurements of Figure 1.9 to determine a semiempirical relation for the
> neutron yield y(E) production for incident proton beam energies 0.2 GeV ≤ E ≤ 1.5 GeV as follows:
> y(E) = 0.1(A + 20)(E_GeV − 0.12) for 9 ≤ A ≤ 238 U, (1.4) and y(E) = 50(E_GeV − 0.12) for 238U, (1.5)
> where A is the atomic weight (g/mole) and E_GeV is the incident proton energy in GeV. These
> semiempirical formulas (1.4) and (1.5) are only valid for targets of diameter 10 cm and length 60 cm."

Same source: at 1 GeV, "yield_uranium/yield_lead = 36.9/20.8 = 1.77" (ING measurements, 10 cm × 60 cm
targets) [S]; Table 1.3 lists "1000 MeV protons on thick Hg target — spallation — 30 (n/proton)" [S].

Evaluation of eq. (1.4) **[D]** (`sources_txt/derived_kurosawa_carpenter_evaluations.txt`):

| E (GeV) | C (A=12) | Al (27) | Fe (56) | Cu (63.5) | Pb (207) |
|---|---|---|---|---|---|
| 0.2 | 0.26 | 0.38 | 0.61 | 0.67 | 1.8 |
| 0.5 | 1.22 | 1.79 | 2.9 | 3.2 | 8.6 |
| 0.8 | 2.2 | 3.2 | 5.2 | 5.7 | 15.4 |
| 1.0 | 2.8 | 4.1 | 6.7 | 7.4 | 20.0 |
| 1.5 | 4.4 | 6.5 | 10.5 | 11.5 | 31 |

Cross-check [D]: at 1 GeV eq. (1.4) gives Pb 20.0 / Fe 6.7 / Al 4.1 / C 2.8 versus the digitised Tesch
curves 17.9 / 7.1 / 3.6 / 2.2 — agreement within ≈ 20 % for all four materials, i.e. within the stated
factor-of-two scatter. Note the formula was fitted for A ≥ 9 and a specific cylinder geometry.

### 1.4 Wallace & Sondhaus 1962 (UCRL-10439), aluminium [S]

"Techniques used in shielding calculations for high-energy accelerators: applications to space
shielding", Table 1 (`sources_txt/wallace_sondhaus_1962_ucrl10439.txt`): total neutron thick-target
yield on Al — **450 MeV: 1.3 n/p; 600 MeV: 2.1 n/p; 850 MeV: 3.3 n/p** [S] (cascade neutrons per
inelastic collision 1.30/1.40/1.55, evaporation neutrons per inelastic collision 1.30/1.50/1.60,
residual excitation 63/72/88 MeV). Text: "for the lightweight elements the number of evaporation
neutrons is quite constant at about one neutron per proton over a wide energy range." Their Fig. 1
("Measured total neutron yields per proton stopping in a thick target for C, Al, Cu and Pb, from Moyer")
is a figure only. Consistent with the digitised Tesch Al curve (500 MeV 1.5, 700 MeV 2.4, 1 GeV 3.6) [D].

### 1.5 Measured mean multiplicities, 197 MeV protons on thick Pb (Lott et al. 1998) [S]

EXFOR entry O0954 (Lott, Cnigniet, Galin, Goldenbaum, Hilscher et al., NIM A 414, 117, 1998; ORION 4π
Gd-scintillator; `sources_txt/exfor_o0954_lott1998_thick_pb_200mev.txt`), subentry 005, "mean neutron
multiplicities corrected for background and efficiency", 197 MeV protons, Pb 12 cm diameter:

| Pb thickness (g/cm²) | 22.7 | 34.05 | 56.75 | 113.5 | 227 | 283.75 |
|---|---|---|---|---|---|---|
| neutrons per incident proton | 0.83 ± 0.04 | 1.108 ± 0.02 | 1.374 | 1.433 | 1.452 | 1.45 |

Per *reaction* (subentry 007): 6.7–7.3 n. 188 MeV deuterons (subentry 006): 1.16 → 1.434 n/d. The
authors note the efficiency was taken equal to that for Cf neutrons, "although high-energy neutrons may
be produced in the reactions". Range of 197 MeV p in Pb is 4.7 cm (stated) — the ≥ 56.75 g/cm² entries
are stopping-length. Tesch curve at 200 MeV for Pb: 1.25 n/p [D] — consistent.

### 1.6 Other proton data located but not reduced to totals

- Cierjacks et al., KfK 3097B (1980), 590 MeV p on 10 cm × 60 cm Pb: "the yield from distances greater
  than 30 cm is less than 1 per cent of the total yield" [S]; absolute n/p only in figures
  (`sources_txt/cierjacks1980_kfk3097b_590mev_pb.txt`).
- Iwamoto et al., JAEA 2005 proceedings, 250 MeV p on thick C/Al/Fe/Pb: forward-direction integrated
  yields (10–50 MeV and 50–250 MeV) shown only as figures (`sources_txt/iwamoto2005_jaea_250mev_thick_targets.txt`).
- Nakamura, Fujii, Shin, NSE 83, 444 (1983), 30 and 52 MeV on C/Fe/Cu/Pb: total yields in SINBAD
  tables, but oecd-nea.org blocks automated access (Cloudflare) — not retrieved.
- Sullivan's formula (NCRP 144 eq. 3.31, 5 < Ep < 500 GeV) gives hadron fluence per interacting proton
  at 1 m from a Cu target, F(θ) = 1/(2[θ + 35/√Ep]²) hadrons cm⁻² (θ in degrees, Ep in GeV, E > 40 MeV)
  [S] — outside our energy range, listed for completeness.

## 2. Heavy-ion thick-target neutron yields

### 2.1 Experimental base (HIMAC, Kurosawa/Nakamura/Heilbronn) [S]

Nakamura & Heilbronn, "Introduction to 'Handbook on Secondary Particle Production and Transport by High
Energy Heavy Ions'", SATIF-10 proceedings (OECD/NEA 2010), Table 1
(`sources_txt/nakamura_heilbronn_handbook_intro_oecd2010.txt`): double-differential thick-target
(stopping-length) yields measured for He (100, 155, 160, 177.5, 180 MeV/n), C (100, 155, 180, 400),
Ne (100, 180, 400), Si (800), Ar (400), Fe (400), Nb (272, 435), Xe (400 MeV/n) on C, Al, Cu, Pb
(e.g. Fe 400 MeV/n: C 6.0 cm, Al 4.0 cm, Cu 1.5 cm, Pb 1.5 cm; C 400 MeV/n: C 20, Al 15, Cu 5, Pb 5 cm),
angles 0–90° (HIMAC). Spectral shape [S]: "the spectra in the forward direction have a broad peak at the
high energy end. The peak energy usually occurs at about 60 to 70% of the beam energy per nucleon. […]
Neutrons with energies up to 2.5 times the incoming beam energy per nucleon can be produced by these
processes. At energies below 20 MeV, the spectra are dominated by the breakup of the target […]
essentially isotropic." The numerical data are distributed as RSICC package MIS-001 (not downloaded).
Kurosawa et al. NSE 132, 30 (1999) abstract: heavy-ion code "agree with the measured results within a
factor of 2" [S]; PRC 62, 044615 (2000) abstract: "The total neutron yields for each system were
obtained by integrating over the angular distributions, and we could estimate the total yields using a
simple formula" [S] (abstracts in `sources_txt/abstracts_tesch1985_kurosawa1999_2000.txt`; the paper
itself is paywalled — its per-system yield table was **not** obtained).

### 2.2 Kurosawa total-yield formula [S]

Heilbronn, Nakamura, Iwata, Kurosawa, Iwase, Townsend, "Overview of secondary neutron production
relevant to shielding in space", LBNL 2004 (`sources_txt/heilbronn2004_overview_lbnl.txt`), eq. (1),
formula read from the rendered page (also on Nakamura's SATIF-10 slide 18,
`sources_txt/nakamura_satif10_2010_excerpt.txt`):

> "Kurosawa found that the total yields above 5 MeV integrated between 0° and 90° could be estimated with
> the following formula:
>
>   Y = (1.5 × 10⁻⁶ / N_T^{1/3}) · E_P² · (A_P^{1/3} + A_T^{1/3})² · N_P · A_P / Z_P²        (1)
>
> where N_T and N_P are the neutron numbers of the target and projectile, A_T and A_P are the mass
> numbers of the target and projectile, Z_P is the atomic number of the projectile, and E_P is the
> incident energy per nucleon."

Same source: "It was found that the Kurosawa results verified the result found by Cecil that the total
yield shows very little dependence on target mass. Clearly, there is a dependence on projectile mass";
and for Cecil et al. (160 and 177.5 MeV/n He on C, H₂O, steel, Pb, 0–150°): "the total yield of
neutrons (above 10 MeV) was roughly independent of target material, at about 0.5 neutrons per incoming
He ion" [S].

Evaluation of eq. (1) **[D]** (n/ion, E_n > 5 MeV, 0–90°; `sources_txt/derived_kurosawa_carpenter_evaluations.txt`):

| projectile | 100 MeV/n (C / Al / Cu / Pb target) | 400 MeV/n | 800 MeV/n |
|---|---|---|---|
| He | 0.25 / 0.26 / 0.29 / 0.34 | 4.0 / 4.2 / 4.6 / 5.4 | 15.9 / 16.8 / 18.3 / 21.6 |
| C | 0.35 / 0.35 / 0.36 / 0.40 | 5.5 / 5.6 / 5.8 / 6.5 | 22.2 / 22.3 / 23.3 / 25.9 |
| Ne | 0.41 / 0.41 / 0.41 / 0.45 | 6.6 / 6.5 / 6.6 / 7.2 | 26.5 / 26.0 / 26.5 / 28.6 |
| Si | 0.47 / 0.45 / 0.45 / 0.48 | 7.5 / 7.3 / 7.3 / 7.7 | 30.0 / 29.0 / 29.1 / 30.8 |
| Fe | 0.77 / 0.72 / 0.70 / 0.71 | 12.3 / 11.5 / 11.2 / 11.3 | 49 / 46 / 45 / 45 |

**Caveat on the coefficient [D]:** on Nakamura's slide the plotted "Eq.(6)" line (normalised yield vs
energy) reads ≈ 0.008 at 100, ≈ 0.13 at 400 and ≈ 0.55 at 800 MeV/n, whereas 1.5 × 10⁻⁶ · E_P² gives
0.015 / 0.24 / 0.96 — a constant factor ≈ 1.8 below the printed coefficient. The E² scaling and the
projectile/target dependence are reliable; the absolute level should be taken as uncertain by a factor
≈ 2 until the PRC paper is checked. Cecil's 0.5 n/He (> 10 MeV, 160–177 MeV/n) lies between the two
readings (eq. 1 at 170 MeV/n gives 0.7–1.0 n/He [D]).

**Caveat on "thick target" [I]:** the HIMAC targets are stopping-length for the *primary ion* only
(e.g. 6 cm C for 400 MeV/n Fe); projectile fragments and knock-on nucleons, which carry the same
velocity, leave the target essentially un-attenuated. In a coil pack hundreds of g/cm² thick those
secondaries are also stopped, so the pack's neutron output per ion lies between the Kurosawa value and
roughly A_P × Y_p(E/n) with Y_p from §1.1 (Fe 400 MeV/n on Cu: 11 n/ion from eq. 1 vs 56 × 0.6 ≈ 34 n
from the per-nucleon proton yield [D]) — i.e. the pack cannot be a perfect absorber.

### 2.3 Lower-energy heavy ions (for completeness) [S]

NCRP 144 §3.5 quotes the Clapier & Zaidins (1983) fit for 3–86 MeV/amu, Y(W,Z) = C(Z) W^{H(Z)} with
H(Z) = 1.22√Z (eq. 3.36; `sources_txt/ncrp144_excerpts.txt`); the text extraction lost the exponent signs
of C(Z) (Table 3.7 prints e.g. "Carbon 6 2.7 2.5 10⁶", presumably 2.5 × 10⁻⁶) — not used here.

## 3. Neutron fluence-to-dose conversion coefficients (pSv cm²)

| E_n (MeV) | H*(10)/Φ, ICRP 74/ICRU 57 values on the IAEA TRS-403 grid [S]¹ | H*(10)/Φ exact ICRP 74 points (IAEA SRS-16 Table XXVI) [S]² | E/Φ ICRP 116 AP [S]³ | E/Φ ICRP 116 ISO [S]³ | h* = max-E ambient dose (ICRP 2010 data, ICRU/ICRP draft 2017) [S]⁴ | E/Φ ICRP 74 AP (TRS-403 Table 2.II) [S]¹ |
|---|---|---|---|---|---|---|
| 1.0 | 427 (1.00E+06) | 425 at 1.2 MeV | 301 | 137 | 301 | 299 |
| 2.0 | 413 (1.99E+06) | 416 at 2.5 MeV; 413 at 2.8 MeV | 407 | 203 | 407 | 396 |
| 5.0 | 401 (5.01E+06) | 405 at 5.0 MeV | 494 | 290 | 494 | 480 |
| 10 | 491 (1.00E+07) | — | 500 | 332 | 500 | 498 |
| 14.8–20 | 596 (1.58E+07) | 536 at 14.8 MeV; 584 at 19.0 MeV | 477 (20) | 352 (20) | 477 (20) | 480 (1.58E+07) |
| 25–40 | 400 (2.51E+07); 399 (3.98E+07) | — | 453 (30) | 358 (30) | 453 (30) | 457; 436 |
| 50 | — | 400 (ICRU 57 value quoted on the FLUKA forum)⁵ | 433 | 371 | 433 | — |
| 63–100 | 320 (6.30E+07); 259 (1.00E+08) | — | 420 (75); 402 (100) | 387; 397 | 439 (75); 444 (100) | 428; 432 |
| 150–200 | 259 (1.58E+08); 0 above | — | 373 (150); 359 (200) | 412; 426 | 446 (150); 448 (200) | 462 (1.58E+08) |
| 500 / 1000 | — | — | 422 / 537 | 521 / 642 | 533 / 663 | — |

¹ IAEA TRS-403 (2001) Tables 2.II/2.III, source "[16] ICRP Publication 74 / ICRU Report 57"; the
report states "the energy structure has been modified to meet the needs of this report" and that bin
re-averaging "may lead to slight deviations" — hence 427 at the 1.00E+06 grid point versus the exact
ICRP 74 value 425 at 1.2 MeV. Values at 2.51E+07 and above are the ICRU 57 extension to 200 MeV on the
same grid (`sources_txt/iaea_trs403_2001_dose_tables.txt`).
² IAEA Safety Reports Series 16 (2000) Table XXVI, monoenergetic ISO calibration energies
(`sources_txt/iaea_srs16_2000_tables_xxv_xxvi.txt`).
³ ICRP Publication 116 (2010) Table A.5, from the ICRP-hosted Japanese edition (numbers identical;
`sources_txt/icrp116_tableA5_neutrons.txt`). Full table 1 meV – 10 GeV, six geometries, in the extract.
⁴ ICRU/ICRP Joint Report, final draft July 2017, Table A.1.2 "(ICRP, 2010)" — marked NOT TO BE
REFERENCED; included only because it extends to 10 GeV; identical to ICRP 116 AP below 20 MeV
(`sources_txt/icru_icrp_draft2017_tableA12_neutron_ambient_dose.txt`).
⁵ FLUKA user forum thread (CERN, 2025) stating ICRU 57 H*(10) at 50 MeV = 400 pSv cm² and Pelliccioni
(2000) = 359 pSv cm²; secondary source, not verified against ICRU 57 itself.

Veinot & Hertel (2011, OSTI 1017408; `sources_txt/veinot_hertel_2011_osti1017408.txt`) give only
spectrum-averaged H*(10) values (ICRP-60/74 set: 380, 107, 394, 410, 242, 384, 317 pSv cm² for seven
workplace spectra) — useful as a sanity band (100–400 pSv cm²) for moderated fields. The exact ICRP 74
Table A.41/A.42 column at 10, 20, 50, 100 MeV was **not** obtained from a primary copy (§7).

## 4. Secondary (neutron + target fragment) share of dose equivalent — published statements

**GCR, HZETRN, Al spheres and ISS/STS locations — Walker, Townsend & Norbury, Adv. Space Res. 51, 1792
(2013), as reprinted in Norbury et al., "Advances in Space Radiation Physics and Transport", NASA NTRS
20200002751 (`sources_txt/norbury2019_ntrs20200002751_excerpts.txt`).** Verbatim from §5.6 of the
NASA report [S]:

> "It has been pointed out (Norbury and Slaba, 2014) that heavy nuclei contribute significantly to dose
> equivalent only for thin shielding, such as 5 g/cm², whereas for the typical thicker shielding of about
> 20 g/cm² used in modern spacecraft, the contribution of Fe to dose equivalent is small, because heavy
> nuclei get broken up into smaller secondary fragments as they traverse thick shielding. This is
> illustrated in Figure 24, where, it can be seen that for many detector locations, it is the neutrons
> and light ions that dominate dose equivalent (Walker et al., 2013)."

Reprinted Walker text (right column clipped in the NTRS PDF, "…" marks clipping) [S]: "heavy ion
contributions to the [BFO] dose equivalent vary from 57% for the astronaut at the center of a 1 g/cm²
aluminum sphere, to less [than 1]0% for the astronaut located next to the wall of a [30 g/c]m² aluminum
sphere, or at the ISS Liulin-107 loca[tion] … remaining complex geometry locations are 10–29%. …
[heavy] ion contributions at all Liulin locations (10–17%) ar[e] lower than those for the astronaut at
the center of a […] cm² aluminum sphere (20%). Finally, note that at t[he] Liulin locations, the neutron
contributions to BFO [dose] equivalent exceed those from the sum of all heavy i[ons]".

Figure 24 (stacked bars "Calculated percent contribution to blood forming organ (BFO) dose equivalent
… Reprinted from Walker et al. (2013) and Norbury and Slaba (2014)", 1977 solar-minimum GCR), Z = 0
(neutron) segment read off the rendered figure **[D, ±2 %]**: free space 0 %; Al sphere centre 1 / 5 /
30 g/cm²: ≈ 2 / 2.5 / 8.5 %; off-centre (next to wall) 1 / 5 / 30 g/cm²: ≈ 2 / 5 / 16.5 %; STS dloc1 /
dloc3: ≈ 8.5 / 4.5 %; ISS Liulin-103/104/107/108: ≈ 17 / 21.5 / 24 / 24 %; TEPC-sm p327: ≈ 8.5 %. In the
same bars Z = 1 + Z = 2 (light ions, largely secondary) are ≈ 70 % at the 30 g/cm² sphere centre, so
neutrons + light ions ≈ 80 % there [D].

**Slaba et al., "Optimal shielding thickness for galactic cosmic ray environments", Life Sci. Space Res.
12, 1–15 (2017), abstract [S]** (`sources_txt/europepmc_abstracts_slaba2017_heilbronn2015_spurny2007.txt`):

> "Recent studies with HZETRN have suggested, however, that dose equivalent values actually increase
> beyond ∼20 g/cm² of aluminum shielding, primarily as a result of neutron build-up in the shielding
> geometry. In this work, various Monte Carlo (MC) codes and 3DHZETRN are evaluated in slab geometry to
> verify the existence of a local minimum in the dose equivalent versus aluminum thickness curve near
> 20 g/cm². The same codes are also evaluated in polyethylene shielding, where no local minimum is
> observed […] Variation of transport model results for light ions (Z ≤ 2) and neutron-induced target
> fragments, which contribute significantly to dose equivalent for thick shielding, is also highlighted
> and indicates that significant uncertainties are still present in the models for some particles."

**Boscolo et al., Frontiers in Physics 8:365 (2020), Introduction [S]** (quote obtained via page fetch,
`sources_txt/webfetch_quotes_boscolo2020_smith2015.txt`): "behind thick shielding (≥ 20 g/cm²), up to
80–90% of the total dose equivalent to various body organs comes from light secondary fragments and
neutrons" (citing Walker 2013, Slaba 2016, Slaba 2017).

**Heilbronn et al., Life Sci. Space Res. 7, 90–99 (2015), abstract [S]:** "a significant fraction of
the neutron fluence and neutron effective dose lies in the region above 20 MeV up to several hundred
MeV. These results are consistent over thicknesses of shielding that range from very thin (2.7 g/cm²)
to thick (54 g/cm²), and over both shielding materials considered (aluminum and water)." (No percentage
in the abstract.)

**Norman et al., NASA NTRS 20170005580 (2017) [S]:** "with forward-backward neutron transport and EM
transport included, the dose equivalent decreases until approximately 40 g/cm² of aluminum shielding,
after which the dose equivalent begins to increase"; polyethylene "results do not show the increase in
dose equivalent with increasing shield thickness" (verified in the PDF text,
`sources_txt/norman2017_ntrs20170005580_thick_gcr_shielding.txt`).

**Measured, LEO (for scale):** Spurný, Ploc, Dachev, Radiat. Prot. Dosim. 126, 519 (2007), abstract [S]:
"neutron contribution representing approximately 40% of the total dose equivalent for the flight
duration outside of the SAA" (ISS and Foton, Si-diode spectrometer). Smith et al., Radiat. Prot. Dosim.
(2015), doi:10.1093/rpd/ncv181, Introduction [S]: earlier bubble-detector/TEPC/DB-8 comparisons
"suggesting that neutrons account for ∼30 % of the total dose equivalent in LEO".

**SPE:** no verbatim statement of the neutron/secondary share of dose equivalent behind Al or PE for a
large SPE was found (§7).

## 5. What this means for the model [I]

- A 1 GeV proton stopped in the Cu/steel pack releases ≈ 7 neutrons (±×2), a 400 MeV/n Fe ion between
  ≈ 10 (Kurosawa, > 5 MeV, forward hemisphere) and several tens (if its fragments are also stopped).
  With H*(10) ≈ 400–600 pSv cm² per neutron at 1–20 MeV and ≈ 300–450 pSv cm² at 50–1000 MeV, the pack
  is a neutron source of the same order as 20–30 g/cm² of Al, where neutrons alone are ≈ 10–25 % and
  neutrons + light ions ≈ 80 % of BFO dose equivalent in the HZETRN/Walker calculations.
- Interception by the pack should therefore be modelled as "absorber + isotropic-ish neutron source
  (evaporation, < 20 MeV) + forward cascade source (up to the beam energy per nucleon)", not as removal.
- For PE and Al slabs the same yields apply per nucleon; the Slaba 2017 result (local minimum near
  20 g/cm² Al, none in PE) is the published benchmark any secondary-neutron treatment must reproduce.

## 6. Caveats

1. Tesch values are digitised from a smoothed figure (±15 % reading, ×2 intrinsic scatter); Tesch's own
   constants are not available. Carpenter's formula is for 10 cm × 60 cm cylinders, A ≥ 9, 0.2–1.5 GeV.
2. Kurosawa yields are > 5 MeV, 0–90° only and stopping-length for the primary ion only; the printed
   coefficient disagrees by ≈ 1.8× with the plotted fit line on the same author's slide.
3. H*(10) values at 10–200 MeV come from the TRS-403 re-binned grid, not from the ICRP 74/ICRU 57 table
   itself; ICRP 116 AP/ISO and the 2017 draft h* are exact table values.
4. The neutron percentages behind Al come from a figure (Walker 2013 reprint); the text of Walker 2013
   is clipped in the NTRS PDF. All GCR shares are 1977 solar-minimum spectrum, HZETRN, quality factor as
   in the respective papers.
5. Nothing here concerns charged target fragments or the energy spectrum of the emitted neutrons beyond
   the qualitative statements in §2.1.

## 7. Not found (and what was tried)

- Tesch 1985 E² formula constants: paper paywalled (Oxford Academic); Fermilab TM-1834 (Cossairt) and
  USPAS copies blocked by Cloudflare; IAEA TRS-283 (Thomas & Stevenson 1988) not online; PTCOG Report 1
  link dead; Agosteo compilations not located in open form.
- Armstrong & Chandler / ORNL HETC thick-target yield tables: OSTI returned HTTP 429 (rate limit) on
  every attempt; search found only thin-target 590 MeV (KFA) and 800 MeV abstracts.
- Meigo et al. (JAERI) 0.5/1.5/3 GeV thick-target totals; Iwamoto 2008 NIM A 593 (140–350 MeV)
  integrated yields: only figures in the open proceedings.
- Kurosawa PRC 62 044615 per-system total-yield table and RSICC MIS-001 data: paywalled / registration.
- Nakamura & Heilbronn handbook tables (World Scientific 2006): not online.
- ICRP 74 Table A.41/A.42 H*(10) column as printed (needed at 10, 20, 50, 100 MeV): not found in any
  open reproduction (ORAU/NIOSH reports cite it without values; oecd-nea.org and escholarship.org
  intermittently blocked; cdc.gov stacks returned HTML).
- Pelliccioni 2000 high-energy H*(10) table: FLUKA-forum attachment requires login.
- Any verbatim "neutrons contribute X % behind 20 g/cm² Al" sentence in an HZETRN paper, and any SPE
  secondary-share statement: Norbury 2019 §5.6 and Walker 2013 give the numbers only in a figure;
  Slaba 2017 gives mechanism, not a percentage.

## 8. Sources (all accessed 2026-11-25)

1. NCRP Report No. 144, *Radiation Protection for Particle Accelerator Facilities* (2003), §3.4.3
   Fig. 3.21 (Tesch 1985), §3.4.3.4 eq. 3.31 (Sullivan), §3.5 eq. 3.36 — read from
   https://wiki.classe.cornell.edu/pub/Safety/SafetyManuals/NCRP-Report-No.-1442_35196_1710766516.pdf
2. K. Tesch, "A simple estimation of the lateral shielding for proton accelerators in the energy range
   50 to 1000 MeV", Radiat. Prot. Dosim. 11(3), 165–172 (1985) — abstract via
   https://www.osti.gov/etdeweb/biblio/5084357
3. Particle Data Group, "Radioactivity and radiation protection" (rev. 2005),
   https://ccwww.kek.jp/pdg/2005/reviews/radiorpp.pdf
4. D. Filges, F. Goldenbaum, *Handbook of Spallation Research*, Wiley-VCH 2009, ch. 1 (Carpenter
   formula eqs. 1.4–1.5, Table 1.3, Fig. 1.9), https://application.wiley-vch.de/books/sample/3527407146_c01.pdf
5. R. Wallace, C. Sondhaus, UCRL-10439 (1962), https://escholarship.org/uc/item/5zq5767k
6. B. Lott et al., NIM A 414, 117 (1998), EXFOR entry O0954,
   https://www-nds.iaea.org/nrdc/exfor-master/entry/o/o0954.txt
7. S. Cierjacks et al., KfK 3097B (1980), https://publikationen.bibliothek.kit.edu/270015331/3812176
8. Y. Iwamoto et al., JAEA nuclear-data proceedings 2005, https://wwwndc.jaea.go.jp/nds/proceedings/2005/iwamoto_y.pdf
9. T. Nakamura, L. Heilbronn, "Introduction to Handbook on Secondary Particle Production and Transport by
   High Energy Heavy Ions", SATIF-10, OECD/NEA 2010, https://inspirehep.net/files/5b56215e1d1c9af099731a190d2dad93
10. L. Heilbronn et al., "Overview of secondary neutron production relevant to shielding in space",
    LBNL 2004, https://escholarship.org/uc/item/1nh2s8n5
11. T. Nakamura, SATIF-10 slides (CERN, 2–4 June 2010),
    https://indico.cern.ch/event/62629/contributions/2055111/attachments/1005437/1430193/SATIF10.pdf
12. T. Kurosawa et al., Nucl. Sci. Eng. 132, 30 (1999), abstract https://wx1.ans.org/pubs/journals/nse/a_2047;
    Phys. Rev. C 62, 044615 (2000), abstract https://journals.aps.org/prc/abstract/10.1103/PhysRevC.62.044615;
    RSICC MIS-001 description https://rsicc.ornl.gov/codes/mis/mis0/mis-001.html
13. IAEA TRS-403, *Compendium of Neutron Spectra and Detector Responses for Radiation Protection Purposes*
    (2001), https://www-pub.iaea.org/MTCD/Publications/PDF/TRS403_scr.pdf
14. IAEA Safety Reports Series No. 16 (2000), https://www-pub.iaea.org/MTCD/Publications/PDF/P074_scr.pdf
15. ICRP Publication 116 (2010), Table A.5, Japanese edition hosted by ICRP, https://icrp.org/docs/P116_Japanese.pdf
16. ICRU/ICRP Draft Joint Report *Operational Quantities for External Radiation Exposure* (final draft
    July 2017), https://icrp.org/docs/ICRU%20and%20ICRP%20Draft%20Joint%20Report%20Operational%20Quantities%20for%20External%20Radiation%20Exposure.pdf
17. K. G. Veinot, N. E. Hertel, RCO-2011-002 (Y-12), https://www.osti.gov/servlets/purl/1017408
18. FLUKA user forum, "Calculation of fluence-to-personal dose equivalent conversion coefficients by
    definition" (2025), https://fluka-forum.web.cern.ch/t/calculation-of-fluence-to-personal-dose-equivalent-conversion-coefficients-by-definition/7495
19. J. W. Norbury et al., *Advances in Space Radiation Physics and Transport*, NASA NTRS 20200002751,
    https://ntrs.nasa.gov/api/citations/20200002751/downloads/20200002751.pdf (incl. reprint of
    S. A. Walker, L. W. Townsend, J. W. Norbury, Adv. Space Res. 51, 1792 (2013))
20. T. C. Slaba et al., Life Sci. Space Res. 12, 1–15 (2017), doi:10.1016/j.lssr.2016.12.003 (abstract via
    Europe PMC REST API)
21. L. H. Heilbronn et al., Life Sci. Space Res. 7, 90–99 (2015), doi:10.1016/j.lssr.2015.10.005 (abstract via Europe PMC)
22. F. Spurný, O. Ploc, T. Dachev, Radiat. Prot. Dosim. 126, 519–523 (2007), doi:10.1093/rpd/ncm104 (abstract via Europe PMC)
23. M. B. Smith et al., Radiat. Prot. Dosim. (2015), doi:10.1093/rpd/ncv181, https://pmc.ncbi.nlm.nih.gov/articles/PMC4884878
24. D. Boscolo et al., Front. Phys. 8:365 (2020), doi:10.3389/fphy.2020.00365,
    https://www.frontiersin.org/journals/physics/articles/10.3389/fphy.2020.00365/full
25. R. B. Norman et al., "Early Results from the Advanced Radiation Protection Thick GCR Shielding
    Project", NASA NTRS 20170005580, https://ntrs.nasa.gov/api/citations/20170005580/downloads/20170005580.pdf
