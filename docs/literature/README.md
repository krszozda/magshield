# Literature notes gathered by research agents (25 Nov 2026)

These files are reports written by web-research agents for this project. Every number is marked
**[S]** (stated by the cited source), **[D]** (derived from source tables) or **[I]** (inference).
They are inputs to the model and to the discussion, not results of the simulation.

- `engineering_limits.md` — HTS conductor performance, built magnets (MJ per tonne), virial bound and
  the empirical factor to real magnets, stress limits, cryocoolers, quench protection, launch mass.
- `gcr_weighting_inputs.md` — AMS-02 abundances relative to hydrogen, Badhwar–O'Neill 2020 parameters
  (with a caveat on the text-extracted equation), free-space dose-equivalent shares by charge group
  (NASA/TP-2003-210792), LET and quality factors, published cutoff-vs-dose relations (MAARSS,
  Ambroglini 2016, Hesse-Withbroe 2025, DOSTEL/ISS).
- `active_shielding_literature.md` — concepts 1962–2025 (Hoffman, ARSSEM, MAARSS, SR2S, Slough, CREW HaT …) with energies, masses, claimed dose reductions, scaling laws, break-even statements and open problems.
- `gcr_dose_depth.md` — GCR dose vs. aluminium/polyethylene depth from transport codes (Townsend 1990 tables, Cucinotta 2005/2011/2012, Slaba 2013 sphere curves, Norman 2017 Monte-Carlo benchmark, Hesse 2025 Fig. 8), composite normalised curves, floors, free-space values, pitfalls (point vs. organ dose, NASA vs. ICRP Q, code generation).
- `active_shield_response.md` — transport-code dose reduction and mass of active shields vs. bending power and stored energy: Hesse-Withbroe 2025 Figs 6–8 digitised + mass model, MAARSS Phase II dose/energy/mass tables, SR2S field-on/off tables, ARSSEM tables; synthesis with MJ/t and seven pitfalls.
- `sources_txt/` — plain-text extracts of the primary reports the agents read (for grep, not for redistribution;
  this directory is git-ignored and is not part of the public repository, so the citations below are the way back to the sources).

What was taken into the code from them:
- `simulation/gcr.py`: `SPECIES` abundances (AMS-02 derived), `TP2003_FREE_SPACE_SHARES`,
  `MAARSS_CUTOFF_TABLE` and the cross-checks built on them.
- `simulation/inductance.py`: `MAGNET_SPECIFIC_ENERGY_MJ_PER_T`, `CREDIBLE_PEAK_FIELD_T`.
- v0.8.0: `simulation/benchmarks.py` `GCR_DEPTH_CURVES` (Slaba 2013 sphere point/effective curves, Norman 2017 slab MC) from
  `gcr_dose_depth.md`; `ACTIVE_ANCHORS` (SR2S Geant4 field-only, Hesse 2025 vs vessel) from `active_shield_response.md`; the
  MAARSS stored energies and 50–70 MJ/t are quoted in the crossover report and limitations.
- v0.7.0: `simulation/nuclear.py` (Letaw formula, pp table, EXFOR test points from `nuclear_cross_sections.md`),
  `simulation/secondaries.py` (Tesch/Kurosawa yields, H*(10) table from `secondary_neutron_yields.md`),
  `simulation/benchmarks.py` (Townsend 1988/2018, Wilson 2004 tables from `transport_benchmarks.md`),
  `simulation/gcr.py` BON2020 Table B1 shapes and the AMS-02/ACE/CRIS anchors from `gcr_bon_model.md`
  (the ACE/CRIS unit line in that file is off by 10³; the code comment gives the correct conversion).

## spe_and_passive_inputs.md (2026-11-25)
Band-function parameters for the large solar particle events (Raukunen et al. 2018, Table 2), their
cross-check against the King 1972 fit and the October 1989 fluences, and the NIST PSTAR stopping
power / range tables for polyethylene, water and aluminium used to validate `simulation/passive.py`.

## transport_benchmarks.md (2026-11-25)
Published dose-vs-depth results from full transport codes (BRYNTRN/HZETRN, OLTARIS, FLUKA, Geant4, HETC,
MCNP6, PHITS) for the August 1972, October 1989, September 1989 and February 1956 events in Al, water and
polyethylene (Townsend 1988 slab tables with the target-fragment split; Townsend ICES 2018/2019 organ-dose
tables for King vs Band spectra; Atwell 2010 layered shields), GCR dose equivalent vs Al/PE depth and the
20 g/cm² Al minimum (Wilson, Cucinotta, Slaba, Norman, Norbury), MSL/RAD cruise values, secondary-particle
fractions missing from the primary-only Bethe model, and the active-vs-passive numbers (MAARSS, Singleterry,
Ambroglini, Hesse-Withbroe). Raw text of each source in `sources_txt/` (townsend1988_*, townsend2018_*,
townsend2019_*, heinbockel2009_*, atwell2010_*, slaba2013_*, norman2017_*, norbury2019_*, …).

## gcr_bon_model.md (2026-11-25)
Badhwar–O'Neill GCR model inputs: the LIS form f_LIS(T) = j0 β^δ (T+m)^−γ verbatim from NASA/TP-2019-220419
(BON2020) and TP-2015-218569 (BON2014), the full per-ion parameter tables for Z = 1–28 (both versions),
the diffusion-coefficient / Fokker–Planck modulation formalism, the per-ion ϕ_Z(ACE/CRIS) and SSN-V2
mappings with all fitted constants, the few printed epoch ϕ values (428/1050 MV BON1992; 452/745/1032 MV
BO'13 for 1997/1999/2001; 481 MV for the 1977 minimum in Hesse-Withbroe 2025), AMS-02 / PAMELA / BESS /
ACE-CRIS / Voyager-1 flux anchors for H, He, C, O, Fe at 0.1, 1, 10, 100 GeV/n (via CRDB) and the
2009-vs-1997/1977 intensity ratios (Mewaldt 2010, Lave 2013). Key caveat: the printed LIS equation does
not reproduce absolute fluxes in its stated units (factor ≈10⁴ with T in GeV); use it for shape only.
BON2020-convention ϕ for 1977/1997/2009/maximum is not printed anywhere found.

## secondary_neutron_yields.md (2026-11-25)
Thick-target secondary-neutron source terms for the "coil pack as free shielding" question: total neutron
yield per proton vs energy (Tesch 1985 curves via NCRP 144, Carpenter/Filges formula, Wallace–Sondhaus
Al table, Lott 1998 thick Pb at 200 MeV), per heavy ion (Kurosawa 2000 formula, Cecil ~0.5 n/He),
neutron fluence-to-dose coefficients (ICRP 74 H*(10) via IAEA TRS-403/SRS-16, ICRP 116 effective dose,
ICRU/ICRP 2017 draft h*), and published neutron/secondary shares of dose equivalent behind Al and PE
(Walker 2013 via Norbury 2019, Slaba 2017, Boscolo 2020, Spurny 2007, Smith 2015). Not found: Tesch's
constants, IAEA TRS-283, Armstrong–Chandler tables, Kurosawa's per-system yield table, Agosteo compilations.

## nuclear_cross_sections.md (2026-11-25)
Inputs for a nuclear-attenuation model: the Letaw–Silberberg–Tsao (1983) proton–nucleus inelastic formula (verbatim from three
agreeing quotations; the original scan is only partly archived) and the Tripathi–Cucinotta–Wilson universal parameterisation
(NASA TP-3621 and TP-1999-209726, OCR'd and cross-checked against Luoni et al. 2021); ~60 measured p + C/O/Al/Fe/Ni/Cu reaction
cross sections 19 MeV–3.5 GeV from EXFOR entries (Menet 1971, Kirkby 1966, Carlson 1975, Renberg 1972, Auce 2005, Jaros 1978,
Dietrich 2002); pp inelastic from the PDG total/elastic data files with the pion thresholds; Bradt–Peters constants (Westfall 1979
r0 = 1.35 fm, b = 0.83 for charge-changing / 1.47, 1.12 for mass-changing; Zeitlin 2011; Giorgini 2008) with measured C+C, He+C,
N/O/Ne/Mg + C/Al/Cu, Fe + C/Cu/CH2/Al points; PDG nuclear interaction lengths. Raw EXFOR entries, PDG data files and report
excerpts are in `sources_txt/` (exfor_*.txt, pdg_*.dat, tripathi*.txt, letaw1983_*.txt, westfall1979_*.txt, zeitlin2011_*.txt,
giorgini2008_*.txt, luoni2021_*.txt, john1993_*.txt, pdg2024_*.txt).

## gcr_dose_depth.md and active_shield_response.md (2026-11-26)
Two agents for v0.8.0. The first found exactly one fully tabulated aluminium depth series (Townsend 1990, a 1990 code
without the build-up) and digitised the modern curves by colour extraction (±2–3 %); the recommended composite is the
Slaba 2013 free-space sphere (point and effective dose from one consistent series). The second digitised Hesse-Withbroe
2025 Figs 6–8 and established that the MAARSS Table A.3 cutoff table, used as an "anchor" in v0.5–v0.7, is a cutoff-only
HZETRN response (no leakage, no structure) and is 2–20× too optimistic above ~10 T m against SR2S Geant4 and HZETRN2020;
Washburn 2014/2015 tables and Spillantini 2007 were not accessible.

## trapped_protons.md (2026-11-26)
Inputs for the "small toroid vs aluminium in the radiation belts" experiment. Three solid trapped-PROTON datasets with
Python literals: the inner-belt heart (AP-8 at the geomagnetic equator, L = 1.5, 0.1–400 MeV, from the ECSS-E-ST-10-04C
Fig. I-2 vector curves cross-checked against Sawyer & Vette 1976 Fig. 133, plus the L-profile 1.15–3), the ISS orbit
(Lauenstein & Barth 2005 AP-8 MIN table and curve — their Tables II/III are printed with swapped captions, resolved against
Watts & Wright 1976 and APEXRAD — plus the independent 1976 AP8MAX orbit integration at 400 km/57°), and a GTO (Huston 2013
AP8MAX/AP9 spectra and total dose vs mm Al); a Molniya-type HEO (Lauenstein Table IV) as a fourth. Dose vs aluminium depth
with the proton / electron / bremsstrahlung / GCR split comes from Watts & Wright 1976 Appendix C (400 km at 57° and 28.5°,
800 km at 57°); no SHIELDOSE table for a ~2000 km orbit exists in the open literature. Electron spectra (ECSS AE-8 equatorial
profile, W&W LEO, AE-8 MAX HEO) and why they drop out behind 2 g/cm²; pitch-angle anisotropy quantified from the Sawyer–Vette
B/B₀ ladder (equatorial distribution collapses by 38–45°, energy dependent), the pancake/East–West statements (ECSS 4.6 at
100 MeV for ISS, CREME, Watts & Wright, Anderson 2004, PAMELA, Selesnick 2014, Lozinski 2021); eleven pitfalls (GPS is not
a trapped-proton orbit, AP-8 ×2 low at LEO, slab vs sphere, rad(Si) vs tissue, Ax8max curves contain electrons …).
Raw extracts and every digitised number in `sources_txt/` (ecss_*, sawyer_vette1976_*, lauenstein_barth2005_*,
watts_wright1976_*, huston2013_*, armstrong_colborn2000_*, creme_mc_help_*, pamela2015_*, anderson2004_*, lozinski2021_*,
chen2020_*, trapped_protons_digitised_and_transcribed_values.txt).
