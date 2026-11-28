# Active magnetic shielding of spacecraft against GCR/SEP: quantitative state of the art (literature survey, Nov 2026)

Report of a research agent. Numbers are quoted as the source states them; "[inferred]" marks the agent's own arithmetic or reading. Dose units follow the source (cSv/y = 10 mSv/y). "BL" = bending power ∫B·dl in T·m. Extracted full texts of the primary reports were saved under `docs/literature/sources_txt/` (copied from the session scratchpad).

## 1. Hoffman, Fisher, Batishchev (MIT) — NIAC Phase I, 2005
"Use of Superconducting Magnet Technology for Astronaut Radiation Protection", 2 May 2005. https://www.niac.usra.edu/files/studies/final_report/988Hoffman.pdf
- Geometry: double-toroidal-solenoid (endcap–barrel–endcap), 16 main coils + 8-coil toroidal plug; torus major radius ≈ 4–5 m; field-free habitat 200 m³ (6–7 m). Baseline 9 T over 1.5 m; parametric ⟨BL⟩ = 5, 10, 25 T·m.
- Field/BL: 9.2 T × 1.7 m = 15.6 T·m. Cutoff rule E(GeV) < 0.3·∫B dl. "To achieve 30 T·m … I ≈ 10 MA"; linear force ~10⁷ N/m.
- Stored energy: 16 GJ (scaled from AMS-02: 0.9 T, 5.5 MJ, 2357 kg); quench dump mass "almost 5000 tons".
- Mass: coils 244 t → 395 t by AMS fractions → 1600 t with B² structure scaling; "between 400 and 1600 t"; LHe 52–75 t for 3 years; cryocooler power 117–169 kW.
- Reduction: 2-D tracing, ideal field flux ×10.7 (all protons < 2 GeV rejected), realistic 1/r field ×3.3; 3-D MC: "95 % of particles with E < 4 GeV cut at ⟨BL⟩ ~ 10 T·m; to 5 % … ~25 T·m". Claim: dose reduced "by a factor of at least three".
- Method: test-particle tracing, no material. Caveats: no secondaries, no comparison with passive shielding, mass scaling "grossly naïve".

## 2. Choutko, Hofer, Ting (AMS) — 2004 (via ARSSEM)
Toroid endcap + barrel; shielded volume 5.5 m × 4 m (69 m³); average BL 17 T·m; annual BFO 13–24 rem/y; flux reduction ×4–7; magnet "system weight" 31 t vs "equivalent aluminum absorber 800 t" — earliest break-even claim. Geant3 + FLUKA; structure not modelled.

## 3. Deployed / unconfined large coils — Cocks; Adams et al. 2005; Shepherd & Kress 2007; Shepherd 2009
- Adams et al., NASA/TM-2005-213688: Cocks deployed HTS loop R = 10 km needs I = 1.05×10⁸ A, E = ½LI² = 10¹⁵ J ("240 kilo-tons of TNT") — "impractical"; "if magnetic shielding can be made to work, it must be through the use of a very large weak field… a multicoil configuration". Notes Störmer point-dipole theory misapplied to large loops. https://ntrs.nasa.gov/api/citations/20050180620/downloads/20050180620.pdf
- Shepherd & Kress, Space Weather 5, S04001 (2007): "the correct use of the analysis by Störmer requires that the radius of such a coil be much smaller than the dimension of the region being shielded… the energy of the particles shielded from a given region decreases as the radius of a coil with a constant magnetic moment increases". (Matches MAGSHIELD experiment 9.)
- Shepherd & Shepherd, J. Spacecraft Rockets 46(1):177 (2009): toroidal exterior coil; no dose/mass numbers obtainable.

## 4. Spillantini (ESA Topical Team) — 2010/2011 (via ARSSEM)
Toroid barrel for a 10 m × 6 m habitat (282 m³), 2 m field region. Proton flux reduction 34/59/75/80 % at B(R₁) = 2/4/6/8 T; 6.1/12.5/20.3 T·m ↔ 0.59/0.82/0.85 dose reduction (doses assumed ∝ flux). Mass: 62 t (5 m, 12.5 T·m), 90 t (20.3 T·m, cold mass × 1.5). Analytic, no MC.

## 5. ARSSEM (ESA, Battiston et al.) — 2012, arXiv:1209.1907
- 15 toroidal geometries; two engineered at 4–5 T·m: 12-coil MgB₂ racetrack toroid and a Halbach array of 12 YBCO Double-Helix solenoids. Habitat 4 m × 5.5 m, 1.8 cm Al.
- Racetrack toroid (5 T·m, cutoff ≈ 250 MeV protons): mass 4 T·m 40.0 t (coils 21.5 + structure 18.6); 5 T·m 46.4 t; 6 T·m 58.0 t; 10 T·m double toroid 149 t; 15 T·m "NA". "Approaching 10–15 T·m the structural weight grows with the square power of the bending power."
- DH Halbach array: 12 coils 2 m dia × 18 m, 2 T, 4 T·m; ~1000 kg per coil; system 46.3–48.2 t. Stored energy not given.
- Geant3 + FLUKA, CREME-2009, solar min, Z ≤ 28. BFO free space 62.4 cSv/y. Geom02 (18.8 T·m): factor 2.5 (44 %). Geom13 (4 T·m DH): "nearly a factor of 2 (56 %)"; field alone halves the HZE dose "but would not affect significantly p, He". Geom14: 4 T·m → 40 %; 16 T·m → 61 %.
- Headline: "At 4–5 T·m the combined effect of passive and active shielding would provide a 40 % reduction of the dose due to GCR with respect to empty space" and ~20 % vs a 4 g/cm² Al vessel; cutoff ≈ 250 MeV → "very effective in shielding SPE burst".
- Break-even: a 7 t racetrack "active shelter" better than 15 g/cm² passive for SPE. Material traversed must stay ≤ 10–20 g/cm² (for Z < 3 it increases dose).
- Caveats: secondaries from coils/structure; non-MC studies (Hoffman, Spillantini) got factor 10 while full MC was "1.5–2 less effective"; crew fringe-field exposure.

## 6. MAARSS (NASA NIAC, Westover & Meinke) — Phase I 2012, Phase II 2014
Phase I https://ntrs.nasa.gov/api/citations/20130000761/downloads/20130000761.pdf ; Phase II NASA/TP-2014-217390 https://ntrs.nasa.gov/api/citations/20190002579/downloads/20190002579.pdf
- "6+1" expandable solenoid array: six YBCO solenoids 8 m × 20 m at 1 T around a 6 m × 10 m habitat, plus a counter-wound compensation solenoid; peak BL 8 T·m, average 6.3 T·m.
- Energy per solenoid: 8 T·m: 1.0 T, 43.5 kA, 400 turns, 0.43 H, 410 MJ, 4 atm; 20 T·m at 2.5 T: 2520 MJ, 25 atm; 25 T·m: 5440 MJ. Array ≈ 2.5 GJ at 8 T·m [inferred]. Inter-coil repulsion ≈ 10 MN per coil. Cool-down 1275 MJ per 7500 kg coil.
- Mass: 36 t (8 T·m) / 72 t (20 T·m) labels; Phase II: 50 t for the 6-coil system incl. contingency; inconsistent across documents (35–50 t).
- Crew field: with compensation ~10–66 G mean in habitat.
- Dose (Geant3, solar min, cSv/y): 8 T·m: skin 45.3, BFO 30.8, body 23.2; 20 T·m: 29.5/21.4/15.5. Phase II: field on vs off "≈ 5 % reduction"; Geant4 0.92. Habitat wall 18 → 40 mm Al alone cuts dose 20 %.
- Endcap/cusp leakage: dose reduction along the axis "is compensated by a dose increase as a result of secondaries created in the spacecraft structure, which enter the field region and are deflected back toward the habitat".
- Phase II trade (Analytical-HZETRN): minimum-mass design for 150 mSv/yr ≈ 4 T × 4.75 m → ~200 t; 1 T × 10 m case: SC 34.5 t, structure 14.9 t, thermal 4.6 t, radiator 5.9 t (≈ 61 t). "Performance improvements of 4× are necessary for both the structural and superconductor systems."
- Conclusion (verbatim): "The configuration studied here does not offer dramatic improvements over passive shielding."

## 7. NASA solenoid analytic/trade models — Washburn 2014/2015, Singleterry 2015, Hesse-Withbroe & Arquilla 2025
- Washburn et al. (NTRS 20140006033; LSSR 4:22, 2015): "bending powers greater than 15 T·m and passive thicknesses greater than 40 g/cm² have a limited impact… higher field strengths are more effective than thicker fields."
- Singleterry et al., NASA/TP-2015-218689: linear fits to MAARSS: BD_total = −0.35·BL + 39.1; BD_magnetic = −0.642·BL + 28.3 cSv/y; M(t) = 3·BL + 12. For 15 cSv in a year: 20.8 T·m → 74 t (perfect end caps) vs 69.9 T·m → 219 t (unshielded caps). "The linear scalability of this type of system especially for mass is unknown."
- Hesse-Withbroe & Arquilla, arXiv:2509.09051 (2025): HZETRN2020, φ = 481 MV, habitat 3 m × 10 m; pressure vessel only 514 mSv/yr; 3 T × 5 m → 246 mSv/yr (minimum-mass design for < 250); 10 T × 10 m: 188 mSv/yr (−63 %, was −84 % in the 2014 model); ~40 % of dose enters via inner surfaces; "larger shields with weaker magnetic fields are more mass efficient"; active beats Al always, beats polyethylene only below ~350 mSv/yr (> ~60 % reduction).

## 8. SR2S (EU FP7, 2013–2015): Vuolo 2016, Ambroglini 2016, Calvelli 2017 "pumpkin", Musenich 2018
- Continuous-coil toroid: 120 MgB₂ racetracks around a 4.5 m × 6 m habitat; Al–B₄C support cylinder 16.8 t; full 8 T·m configuration 95.8 t; 11.5 and 23 T·m variants 137 t. Stored energy not given.
- Geant4, CREME-2009, solar min; free-space BFO 43.9 cSv/y (Geant4) vs 62.4 (Geant3).
- BFO barrel: 8 T·m field off 21.9 → on 16.7 cSv/y (field −24 %); 23 T·m → ~10 cSv/y, "the presence of the magnetic field is responsible for 50 % of the total reduction". For BL ≤ 8 T·m the proton dose exceeds free space (secondaries in the support cylinder).
- Field share of total reduction across studies: ≈ 5 % (NIAC Geant3) → 8 % (Geant4) → 24 % (SR2S 8 T·m) → 50 % (23 T·m).
- "Pumpkin" MT4: four non-axial 3-coil toroids ≈ 50 t; "could provide a factor two… with suitable technical developments"; "gaps in magnetic coverage may exist". Musenich 2018: unconventional configurations "provide better shielding than a traditional toroidal magnet of the same weight"; "a superconducting toroid having 8 T·m shielding power could completely eliminate the risk due to SPE and can provide a partial protection to GCR… Magnetic shielding, as sole countermeasure… cannot be a final solution."
- Two-coil unconfined concept: 2 × 18 MA-turn 10 m × 20 m coils → ~40 % habitat dose reduction.

## 9. Mini-magnetosphere / plasma-assisted — Winglee 2000, Bamford et al. 2014 (arXiv:1406.1159)
Deflection by a thin electrostatic sheath sustained by captured plasma, not by vacuum bending; coil 3 m, 5.6 MA-turns, B₀ ≈ 6.4 T, 16 + 5 kW, total mass 1.5 t; SEP storm-shelter only, no GCR claim; plasma retention "could only be determined experimentally in space".

## 10. Slough (MSNW) — Magnetospheric Dipolar Torus, NIAC Phase II 2021 (NTRS 20250005979)
Toroidal habitat (major radius 10–12 m, ~500 m³) with HTSC surface toroidal currents → external dipole-like field, field-free habitat, coils inside the shielded region. B₀₀ 0.64–1.5 T; 12 MA; full deflection of H ≤ 1.2 GeV at 0.64 T. Metric Ω = Σ(I·L)/V_hab for 75 % deflection of isotropic 500 MeV protons: ESA toroid 55, NASA 6+1 22, DTM 1.7 MA·m⁻². Mass: HTSC 0.5–1 t, system ~5–10 t (estimate). Test particle only, no matter; "secondaries left to future work".

## 11. CREW HaT (D'Onghia & Desiati) — arXiv:2209.13624; NIAC Phase I 2024 (NTRS 20250002403)
8 ReBCO racetracks in a Halbach torus; 2024: elliptical coils 4 × 2 m, Halbach radius 8 m, 10⁷ A-turns per coil, 10 T peak, 40 K; 4.4–5.4 MJ per coil; 15.5 t per coil → ~120 t. Geant4 phantom × transmission: free space 500 → 304 mSv/yr (−40 %); behind 20 g/cm² Al 328 → 270 (−18 %); cap leakage acknowledged; "equivalent to … passive shielding layers with an excess mass of approximately 100 tons" — parity, not a win [inferred].

## 12. Spherical field-reversed array — Durrance/Chesny 2020/2021
Shell-like coil array with magnetic null in the habitat; a secondary snippet attributes "54 t, 45 % dose reduction vs free space; equivalent toroid 80 t" — unverified.

## 13. Ferrone et al. 2021/2023
Geant4 REID studies: "few shielding options were able to meet current risk tolerance limits without relying on astronauts of advanced age (> 60 years)… all magnetic configurations provided substantial benefit at 7 T"; 2023 review lists code and policy gaps.

## Synthesis table
| Concept (year) | Topology | BL / B | Stored energy | Mass | Dose/flux reduction (baseline) | Method |
|---|---|---|---|---|---|---|
| Hoffman 2005 | Double toroidal solenoid, 16+8 coils | 15.6 T·m | 16 GJ | 400–1600 t | flux ×3.3–10.7; "factor ≥ 3" dose | test particle, no matter |
| Choutko 2004 | Toroid barrel + endcap | 17 T·m | n/a | 31 t | flux ×4–7 | Geant3+FLUKA, no structure |
| Spillantini 2010/11 | Toroid barrel | 6–20 T·m | n/a | 62–90 t | proton flux −34…80 % | analytic |
| ARSSEM racetrack 2012 | 12-coil MgB₂ toroid | 4–6 T·m | n/a | 40–58 t | ~40 % vs free space, ~20 % vs 4 g/cm² Al | Geant3+FLUKA |
| ARSSEM Double Helix 2012 | 12 YBCO DH solenoids | 4 T·m | n/a | 46–48 t | 40 % (4 T·m) → 61 % (16 T·m) | Geant3+FLUKA |
| MAARSS 6+1 2012/14 | 6 × 8 m × 20 m solenoids | 8 T·m (1 T) | 410 MJ/coil, ≈ 2.5 GJ | 36–50 t; ~200 t for 150 mSv/yr | field on/off ≈ 5–8 % | Geant3/4 + HZETRN |
| Singleterry 2015 | same | 8–21 T·m | n/a | M = 3·BL + 12 t | BD = −0.64·BL + 28.3 | linear fit |
| Hesse-Withbroe 2025 | 6-solenoid array | 1–100 T·m | n/a | n/a | 514 → 246 mSv/yr (3 T × 5 m) | HZETRN2020 |
| SR2S CCT 2013–16 | 120 MgB₂ racetracks | 8 / 11.5 / 23 T·m | n/a | 96 / 137 / 137 t | field −24 % (8 T·m); 50 % of reduction at 23 T·m | Geant4 |
| SR2S pumpkin MT4 | 4 non-axial toroids | n/a | n/a | ≈ 50 t | "factor two" (conditional) | Geant4 (paywalled) |
| Bamford 2014 | 3 m coil + plasma | 5.6 MA-turns | n/a | 1.5 t | SEP shelter only | hybrid plasma sim |
| Slough DTM 2021 | toroidal habitat, surface currents | 0.64–1.5 T, 12 MA | n/a | ~5–10 t (estimate) | H ≤ 1.2 GeV deflected | test particle |
| CREW HaT 2022/24 | 8-coil Halbach torus | 10⁷ A-turns/coil, 10 T | 4.4–5.4 MJ/coil | ~120 t | −40 % free space; −18 % behind 20 g/cm² Al | Geant4 × transmission |

## Scaling laws stated in the literature
1. Cutoff: E_cut(GeV) ≈ 0.3·∫B dl; 5 T·m ↔ 250 MeV protons; toroid Ξ = (μ₀I/2π) ln(R_e/R_i).
2. Dose vs BL: returns flatten beyond ~15–20 T·m; field share of total reduction rises 5 % → 50 % from 6 to 23 T·m; proton dose drops below free space only above ~11.5 T·m because of structure secondaries.
3. Mass vs BL: structural mass ∝ (BL)² at fixed radius; larger-radius / lower-B is lighter for fixed BL. **No source quotes a virial-theorem mass estimate** — a gap MAGSHIELD fills.
4. Stored energy: only MAARSS tabulates it (410 MJ → 5.4 GJ per coil); Hoffman 16 GJ; Cocks loop 10¹⁵ J.
5. Passive thickness: > 40 g/cm² little further gain; thin (≤ 10–20 g/cm²) structures increase Z < 3 dose.

## Break-even statements vs passive shielding
Choutko: 31 t magnet ≡ 800 t Al (structure not modelled). ARSSEM: 7 t shelter > 15 g/cm² passive for SPE; 46–48 t → 40 % vs free space. MAARSS II: "does not offer dramatic improvements over passive shielding". Singleterry: 2 launches (active) vs 8.5 (polyethylene) for 15 cSv/yr, end caps assumed perfect. Hesse 2025: active beats Al always, beats PE only when required dose < ~350 mSv/yr. Musenich: 20 T·m toroid (~140 t) acceptable for a Mars return; HDPE for half dose on a 100 m³ habitat > 80 t. CREW HaT: ≈ 100 t passive equivalent at ≈ 100 t system mass.

## Topologies the literature considers most promising
1. Non-axial multi-toroid "pumpkin" (SR2S): ~50 t, fewer secondaries, self-supporting; open: field superposition in habitat, coverage gaps.
2. Open, large-scale weak-field topologies: Slough's Dipolar Torus, CREW HaT Halbach torus; "very large weak field… multicoil" (Adams 2005). Open: cap/polar leakage, no secondaries-inclusive MC for DTM.
3. Large-diameter low-field solenoid arrays (MAARSS and HZETRN descendants): most complete mass model; optimum ≈ 3–4 T × 5 m; marginal without 4× material gains.
4. Thin-walled Double-Helix Halbach array (ARSSEM): 40 % at 4 T·m with ~47 t.
5. Hybrid active + passive: low-Z layer behind a modest (8–20 T·m) field that replaces the SEP storm shelter; "the field alone cannot be a final solution".

## Open problems the community states
Secondaries from coils/structure dominate at BL ≲ 10 T·m; endcap/cusp/polar leakage; realistic mass (structural ∝ (BL)², "scalability unknown", no virial benchmark); stored energy and quench (0.4–5 GJ per coil); superconductor and structure need ≥ 4× performance; cryogenics at 20–40 K; charging, fringe fields, docking; simulation fidelity (Geant3 vs Geant4 ~30 %); radiobiology (no interplanetary limits); ground validation only at SEP-like energies.

## Inferred vs stated
MAARSS stored energies per solenoid checked against B²/2μ₀·V; the ≈ 2.5 GJ array total and the 61 t sum are the agent's; "parity, not a win" for CREW HaT is a reading of two stated numbers; Durrance/Chesny figures unverified; Shepherd 2007/2009, Spillantini 2010/11, Calvelli 2017, Musenich 2014, Choutko 2004 full texts were not accessible.
