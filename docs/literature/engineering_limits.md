# Engineering limits for a large superconducting coil system in space — sourced numbers

Report of a research agent (25 Nov 2026). Conventions: **[S]** = number taken from a cited source; **[I]** = inference/arithmetic from sourced inputs (assumptions stated). "Je" = engineering current density over the whole conductor cross-section; "Jc" = current density in the REBCO layer only (10–100× larger — do not mix).

## 1. HTS (REBCO) conductor performance

### 1.1 Tape-level Jc / Je / Ic

| Condition | Value | Note | Ref |
|---|---|---|---|
| 77 K, self-field, 4 mm SuperPower tape | Ic min 120–160 A (AP), 80–120 A (HM); measured 190.9 A on enhanced AP | Vendor spec; tape ≈ 0.1 mm thick → Je ≈ 300–400 A/mm² [I] | [1],[2] |
| 77 K, 1.5 T | Je ≈ 1700 A/cm² = 17 A/mm² | "too low for a 3 T-class magnet at LN2" | [3] |
| 77 K → low T "lift factor" (Ic(4.2 K,15 T,B∥c)/Ic(77 K,sf)) | 1.64 (production), 3.06, 4.72 (R&D 7.5 % Zr), 8.76 (R&D 15 % Zr) | strongly process-dependent | [2] |
| 4.1 K, B∥c, 4 mm thick-film R&D tape | Ic = 1408 A @5 T, 989 @8 T, 835 @10 T, 729 @12 T, 615 @15 T, 561 @17 T | SuperPower 2017 | [2] |
| 4.2 K, 14 T | Je > 5 kA/mm² (thick-film REBCO, lab tape) | Majkic et al. | [4] |
| 4.2 K, 19–20 T | Je(non-Cu) 1.5–2 kA/mm² routinely; record commercial Je > 2000 A/mm² at 4.2 K/20 T; Ic 450–570 A per 4 mm | Geneva full-width measurements; SuperOx production | [5],[4] |
| 20 K, 19–20 T | Je ≈ 1 kA/mm² (non-Cu, Geneva); commercial production (40 µm substrate + 5 µm Cu/side): Je 500–1400 A/mm², 87 % of wires > 700 A/mm²; record > 1000 A/mm²; Ic 220–270 A per 4 mm | SPARC spec: ≥ 700 A/mm², later raised to 750 A/mm² at 20 K, 20 T | [4],[5] |
| 20 K, 20 T, tape in VIPER-type cable design | Je(tape) = 933 A/mm² (scaling law) | muon-collider solenoid study | [6] |
| 20 K, 3.5 T (B⊥) | Ic > 320 A (YBCO tape used in 10 MJ SMES) | width not stated in extract | [7] |
| 20–50 K, 0.5–19 T | Jc ∝ B^-α, α ≈ 0.55 (PLD tapes: Bruker, Fujikura, SuperOx) to 0.75 (SuperPower), nearly constant for 5–40 K; full Jc(T,B,θ) surfaces 4.2–77 K from 6 manufacturers — values only in figures | Senatore et al. 2016 | [8] |
| 40 K (shield design assumption) | Je = 87 kA/cm² (870 A/mm²) assuming 3× the 77 K/self-field value (29 kA/cm²) | MAARSS design input, not a measurement | [9] |

Public per-wire datasets Ic(T,B,θ) for 20–60 K exist in the Robinson Research Institute HTS wire database [10]; tabulated 30 K/50 K numbers could not be extracted from search results — treat 30–50 K values as "measure for the specific wire" (Robinson warns 77 K→low-T correlations only hold within a wire type) [10].

### 1.2 Cables (CORC, VIPER/NINT, STAR) — engineering Je

| Cable | Je / performance | Ref |
|---|---|---|
| CORC wire (2024) | Je = 530 A/mm² at 20 T (extrapolated from 12 T data; 4.2 K implied) | [11] |
| CORC cable (2013–2016) | Je > 200 A/mm² at 20 T, 4.2 K; Ic = 5021 A at 4.2 K, 19 T | [12],[13] |
| CORC 3 mm wire (16 × 2 mm tapes, 30 µm substrate) | Ic > 1000 A at 77 K | [2] |
| STAR-type wire (older) | < 200 A/mm² at 20 T, 4.2 K | [14] |
| NINT winding pack (SPARC TFMC, 20 K, 20.1 T) | WP current density 153 A/mm²; SPARC TF coil design 94 A/mm² | whole winding pack incl. steel plates | [15] |
| ITER TF Nb3Sn CICC | 68 kA, 11.8 T, 5 K | [16] |

### 1.3 Nb3Sn / NbTi / MgB2 / Bi-2212 comparison

| Material | Tc | Representative Jc/Je | Field limit | Ref |
|---|---|---|---|---|
| NbTi | 9.2 K | Jc(4.2 K, 5 T) ≈ 2750–3000 A/mm² (modern), 1100–1400 A/mm² at 8 T; alloy Bc2 ≈ 14 T; magnets use 1.9 K to gain ≈ 3 T in Je | practical ≤ ~10 T | [17],[18],[19],[20] |
| Nb3Sn | 18 K | non-Cu Jc(4.2 K, 12 T) ≈ 3000 A/mm², 1700 A/mm² at 15 T | ≈ 30 T | [21],[22],[17] |
| MgB2 | 39 K | Je(21.5 K, 4 T) ≈ 200 A/mm²; "2–3× lighter than any other superconductor" | low-field only | [17] |
| Bi-2212 (50 bar OP round wire) | ~90 K | Je(4.2 K, 15 T) = 1320, (4.2 K, 30 T) = 930 A/mm² | > 30 T | [23] |
| REBCO | ~90 K | see §1.1 | > 45 T demonstrated | [24] |

Key point for space [I]: REBCO's unique asset is not Je at 4 K (Nb3Sn is competitive there) but usable Je at 20–50 K, which moves the cryogenic load into a regime where space cryocoolers exist (§5).

## 2. Real magnets: field, stored energy, mass, MJ per tonne

MJ/t values are arithmetic from the sourced E and M [I]; note what the mass includes.

| Magnet (year) | Peak field | Stored energy | Mass (what it includes) | MJ/t | Ref |
|---|---|---|---|---|---|
| CMS solenoid (2008) | 4 T | 2.6 GJ (also quoted 2.7) | 220–225 t cold mass (coil + Al shell; excl. vacuum tank and 12 000 t yoke) | 11.6 (CMS: "largest E/M of any large SC magnet ever built") | [25],[26] |
| ATLAS barrel toroid | 3.9 T | 1080 MJ | 370 t cold mass / 830 t total | 2.9 / 1.3 | [27],[26] |
| ATLAS end-cap toroid (each) | 4.1 T | 250 MJ | 239 t total | 1.0 | [26] |
| ATLAS central solenoid | 2.6 T | 40 MJ (38 MJ) | 5.7 t (5 t) total | 7.0–7.6 | [26],[27] |
| ALEPH / DELPHI / CLEO2 / ZEUS | 1.2–1.8 T | 137 / 108 / 25 / 16 MJ | 25 / 25 / 7 / 3.4 t cold mass | 5.5 / 4.3 / 3.6 / 4.7 | [26] |
| ITER TF system (18 coils) | 11.8 T | 41 GJ (2.2–2.3 GJ/coil) | 6540 t coil total (WP + cases; 826 t conductor); ≈ 360 t/coil | 6.3 | [26],[16],[28] |
| ITER CS / PF | 12.8 / 6 T | 7 / 4 GJ | 974 / 2163 t | 7.2 / 1.8 | [26] |
| ITER whole magnet system | — | 51 GJ | ≈ 10 000 t | ≈ 5 | [26],[16] |
| SPARC TFMC (2021, REBCO NI, 20 K) | 20.1 T on conductor | 110 MJ | 10 058 kg magnet (WP 5113 kg); CFS FAQ 9265 kg; 270 km REBCO; 40.5 kA; 822 kN/m Lorentz load | 10.9 (magnet) / 21.5 (WP only) | [15],[29],[30] |
| SPARC TF coil (2021 design) | 23 T | 316 MJ | 18 025 kg (WP 7975 kg) | 17.5 | [15] |
| MFTF yin-yang (1982, NbTi) | 7.68 T | 410 MJ | 375 t | 1.1 (winding J = 25 A/mm²) | [26] |
| Tore Supra TF (1988, NbTi 1.8 K) | 9.3 T | 610 MJ | 160 t magnet | 3.8 | [26] |
| EAST (NbTi CICC) | 5.8 T | 300 MJ | 194 t cold mass / 414 t total | 1.5 / 0.7 | [26] |
| AMS-02 SC magnet (space-qualified, NbTi 1.8 K, never flown) | 0.87 T | 5.15 MJ (48.4 H, 459.5 A) | 2300 kg excl. vacuum vessel ("3 ton" in ARSSEM) | 2.2 (1.7) | [31],[17] |
| 10 MJ hybrid MgB2/YBCO SMES (BJTU, 2024, LH2 cooled 15–20 K) | — | 11.9 MJ | ≈ 12 000 kg magnet | 1.0 | [7] |
| NHMFL 32 T all-SC (REBCO insert in 15 T LTS, 2017) | 32 T | 8.3 MJ | not found | — | [32] |
| 45.5 T "Little Big Coil" LBC3 (NI REBCO in 31.1 T resistive) | 45.5 T (14.4 T insert) | — | winding J = 1260–1420 A/mm²; est. peak stress 691 MPa (re-analysed ~800 MPa); coil damaged | — | [24],[33] |
| Tokamak Energy Demo4 (REBCO) | target 20 T on conductor | ≈ 18 MJ | not found; tested to 12.5 T forced discharges, 17 K | — | [34] |

Empirical envelope [I]: complete LTS magnets 1–7 MJ/t; the best large magnets (CMS cold mass, TFMC incl. steel structure) ≈ 11 MJ/t; the SPARC TF design ≈ 17.5 MJ/t. Nothing built exceeds ≈ 20 MJ/t even for the winding pack alone. The only space-qualified SC magnet (AMS-02) reached 2.2 MJ/t.

## 3. Virial-theorem bound and the empirical factor

**Statement [S]:** For any magnet, structural mass M and stored energy E obey M ≳ ρ E / σ_w (ρ structure density, σ_w working stress); Hassenzahl (LBL, 1988) states it "is valid for all magnetic systems", shows it holds for any multi-coil geometry (force-compensated coils cannot beat it), citing Moon, J. Appl. Phys. 53(12), 9112–9121 (1982) [35]. Quoted by Swanson (PPPL 2022) as "the smallest possible structural mass from the magnetic Virial theorem" [36]. Levy (Avco, 1962) warned that practical factors "make the minimum weights estimated by the virial theorem unduly optimistic" for space radiation shields [37].

**Thin-solenoid form [S]:** Washburn/Hesse-Withbroe radial-support mass m = ρ B² D² π h F_S /(4 μ0 σ_u) [38]; with E = (B²/2μ0)(πD²/4)h this is m = 2 F_S ρ E/σ_u [I]: a tension-only thin solenoid sits at 2× the ideal virial minimum before any safety factor.

**How close do designs get [S]:** optimised solenoid with toroidal insert "only a few percent greater" than the virial mass (Hilal, Arici, Cuban 1985) [39]; Swanson's virial efficiency reaches 0.5 for B ≪ √(2μ0σ) and 1 only near the material limit [36]; force-balanced coils claim up to 1/3 of the TF+CS support structure (400 MPa, 8000 kg/m³ steel) [40],[41].

**Empirical ratio actual mass / virial mass [I]** (steel ρ = 8000 kg/m³, σ_w = 400 MPa; Al 2700, 150 MPa assumed): SPARC TFMC ≈ 4.6 (≈ 2.3 structure only); SPARC TF design ≈ 2.9; ITER TF ≈ 8 (≈ 4 cases alone); CMS ≈ 4.7; ATLAS barrel toroid ≈ 19. Conclusion [I]: real complete magnets weigh 3–8× the virial minimum (open toroids up to ~20×); a factor ~4 is a reasonable planning number.

**Virial floor [I]:**

| Structure (ρ, σ) | 100 MJ | 1 GJ |
|---|---|---|
| Steel 316LN (8000, 400 MPa) | 2.0 t | 20 t |
| Al alloy (2700, 200 MPa) | 1.35 t | 13.5 t |
| REBCO tape carrying its own load (8900, 500 MPa) | 1.8 t | 18 t |
| CFRP, practical allowable ~1500 MPa, ρ ≈ 1600 | ≈ 0.11 t | ≈ 1.1 t |
| Zylon fibre only (1560, 5800 MPa) | 0.027 t | 0.27 t |

Multiply by the empirical 3–8 for a real system.

## 4. Stress limits

REBCO tape (axial/hoop) [S]: irreversible stress limit (95 % Ic retention), 77 K self-field: Bruker 660–670 MPa; Fujikura 690–700; SuNAM 740–750; SuperOx 740–760; SuperPower 800–820 MPa; at 4.2 K, 19 T all within 740–840 MPa; Rp0.2 694–957 MPa; E 149–187 GPa; irreversible strain 0.45–0.72 % [42]. Vendor spec 550 MPa critical axial tensile stress at 77 K [1]. Operating stresses: ≈ 500 MPa in REBCO NMR coils, ≈ 330 MPa in HTS fusion designs [42]; LBC 691 MPa (≈ 800 with screening currents), damaged [24],[33]; TFMC 822 kN/m peak Lorentz load [15]. Design takeaway [I]: 500 MPa defensible design stress; 700–800 MPa damage threshold.

Geometric consequence [I]: hoop stress in a self-supporting winding σ ≈ B·J·R. With σ = 500 MPa, R = 5 m, B = 5 T → J ≤ 20 A/mm². Multi-metre space coils are stress-limited to winding current densities of tens of A/mm² (cf. MFTF 25 A/mm²), far below HTS Je; the structure, not the conductor, is the mass driver (MAARSS: "structural and superconductor systems are the large mass drivers" [9]).

Composite/structural specific strength [S]: Toray T1100G 7000 MPa (fibre), 1.79 g/cm³ [43]; Zylon 5.8 GPa, 1.56 g/cm³ [44]; Kevlar 49 3.2–3.6 GPa, 1.40–1.45 g/cm³ [45],[46]; Dyneema SK99 42.5 cN/dtex (≈ 4.1 GPa [I]), ≈ 0.97 g/cm³ [47]. MAARSS baseline: Kevlar 49 radial, Toray M55J/954-6 axial, F_S = 2 [9]. Fibre strengths are room-temperature, uniaxial values; cryogenic composite allowables and creep are not covered.

## 5. Space-specific constraints

Cryocoolers (W electrical per W lift) [S]: Creare reverse turbo-Brayton (NASA GRC 2025) 18.6 W @ 19 K, ≈ 1.8 kW, 95 W/W (prior SOA 370, goal 60) [48],[49]; NG HEC pulse tube 2 W @ 45 K, ≤ 180 W (≈ 90 W/W [I]) [50]; NG 35 K micro cooler 0.3 W @ 35 K, 8.9 W, 6.2 kg [51]; Lockheed 2-stage PT 0.5 W @ 35 K, 57 W [52]; ground units: Cryomech AL325 100 W @ 25 K, 11.2 kW, 470 kg; Stirling SPC-4T 320 W @ 20 K, 40 kW, 1000 kg [9]. NASA review: 12–50 K SOA space cryocoolers lift at most ≈ 20 W per unit [53]. Carnot minimum from 300 K [I]: 14 W/W at 20 K, 5 at 50 K, 2.9 at 77 K. MAARSS: removing 500–640 W at 20–30 K needs 56–88 kW input and 3.0–4.8 t of coolers; "cryocoolers alone will not be sufficient"; JWST-class sunshields recommended; cool-down enthalpy 1275 MJ per 7500 kg coil from 300 K to 40 K [9]. ARSSEM: evaporative cooling impractical for long missions (AMS-02 2500 L superfluid He for 3 years) [17],[54].

Quench protection [S]: ITER TF 68 kA, 41 GJ; fast discharge to ≈ 5 kA in 30 s; detection must call discharge in < 1.5 s [55]; time constants 15–19 s [56]. HTS: normal-zone propagation ≈ 15 mm/s (STEP), ≈ 5.5 cm/s (MAARSS) — too slow for voltage detection; MAARSS proposes fibre-optic detection within 1 ms, 10 kV peak with 0.25 Ω dump, hot spot 108 K; assumed a 100 mm wide, 40 kA @ 27 K tape that "does not exist" [9],[57]. NI self-protection: TFMC open-circuit quench at 31.5 kA produced ≈ 3 s cascades and localized damage [15],[30]; "failures of protection have often been reported, particularly in large stored energy NI REBCO magnets"; STEP's ≈ 18 GJ protection "has yet to be demonstrated" [57],[58]. 300 MJ HTS solenoid study: 61 kA, 5 kV dump, 100 mV detection [6].

Launch and deployability [S]: Starship fairing 9 m / 8 m dynamic envelope, ≈ 17–22 m usable height, ≈ 1000–1100 m³, 100–150 t to LEO [59],[60]; SLS 70/130 t [9]; ARSSEM assumed 80–100 t and 10 m envelope [17]. MAARSS: coils launched warm, no vacuum vessel, cooled and energised in HEO; expandable 16 m coils at 1.5 T; expandable YBCO test coil changed shape in ≈ 1 s at full current without quench [9]. Shield study masses: MAARSS 1 T × 10 m case 61 t (SC 34.5 t, structure 14.9 t, thermal 4.6 t, radiator 5.9 t) and ≈ 200 t for a 4 T × 4.75 m, 150 mSv/yr design [9]; ARSSEM Double-Helix 4 T·m: 46–48 t total [17]; Hoffman toroids 400–1600 t with 16 GJ and 117–169 kW cryocooler power; Choutko 31 t; Spillantini 90 t [17]; Hesse-Withbroe (2025): minimum-mass solenoid for < 250 mSv/yr is 20 m tall, 3 T × 5 m; larger weaker shields are more mass-efficient [38].

Radiation and thermal [S]: REBCO neutron tolerance: Ic enhanced up to ≈ 3×10²² n/m² at 30 K/15 T, then degrades [61]; in situ 14 MeV at 40 K: Ic falls linearly at 0.03 A per 10¹² n/cm², recovered by room-temperature anneal [62]; cold proton irradiation degrades 40 % faster than at 300 K [63]. No source quantifying GCR/SPE dose to a shield coil was found — gap. HTS can be kept at 120 K passively at 1 AU [64]; MAARSS requires HTS < 40 K and JWST-class sunshield [9]; ≈ 40 K passive is JWST-demonstrated at L2 [65].

## 6. What a 100 MJ / 1 GJ space coil would realistically weigh; credible field by 2030–2040

Sourced anchors: best built complete magnets ≈ 11 MJ/t (CMS cold mass, SPARC TFMC incl. steel) [25],[15]; best design ≈ 17.5 MJ/t (SPARC TF) [15]; ordinary LTS 1–7 MJ/t [26]; only space-qualified SC magnet 2.2 MJ/t [31]; shield studies 46–61 t for 4–10 T·m class and ≈ 200 t for 4 T × 4.75 m [17],[9]; virial floor steel 2 t/100 MJ, 20 t/GJ [35],[40]; real magnets 3–8× above virial (§3).

Inference [I]:
- **100 MJ system:** magnet (conductor + structure) ≈ 6–10 t if TFMC-class engineering (11–17 MJ/t) transfers to space, ≈ 15–25 t at conventional 4–7 MJ/t. Add sunshield/thermal (≈ 3 t), cryocoolers (≈ 1–5 t), power and dump → total plausibly 10–30 t, one heavy-lift launch. Composite structures could in principle cut the virial floor 10×, but no large cryogenic composite-structured magnet exists; do not assume better than ≈ 20 MJ/t before 2040.
- **1 GJ system:** magnet ≈ 60–100 t at 10–17 MJ/t, ≈ 150–250 t at 4–7 MJ/t; plus ≈ 10–30 t thermal/cryo/dump → ≈ 80–280 t, 1–3 Starship-class launches with on-orbit assembly; cool-down ≈ 170 MJ per 1000 kg from 300 K to 40 K; quench protection at GJ scale undemonstrated even on the ground.
- **Credible peak field on conductor:** 20 T at 20 K is demonstrated on the ground at 110 MJ/10 t (2021) [15], so Je is not the limit. For a multi-metre shield coil the limit is hoop stress σ ≈ BJR with 500 MPa tape allowable and 3–8× virial structure: serious shield studies converge on 1–4 T in the coil (MAARSS 1–2.5 T, ARSSEM 4 T·m, Hesse-Withbroe 3 T × 5 m) [9],[17],[38]. Assessment: by 2030–2040, 2–5 T on conductor at 30–50 K is credible for 5–10 m class coils; 8–10 T only for sub-metre compact coils; 20 T on conductor at multi-metre radius is not credible on mass grounds. Operating at 40–50 K rather than 20 K roughly halves cryocooler input per watt and keeps REBCO lift factors ≈ 2–3 over 77 K at a few tesla — this, not Je, is where HTS pays off.

Not found / gaps: tabulated commercial Ic at 30 K and 50 K in field; masses of the 32 T NHMFL and Demo4 magnets; mass of space 20 K cryocoolers; GCR dose to coils; cryogenic allowables for CFRP/Zylon structures; Moon 1982 full text (cited via Hassenzahl and Swanson).

## References
1. SuperPower Inc., 2G HTS Wire Specification, https://superpower-inc.com/specification.aspx
2. D. Hazelton, WAMHTS-4 Barcelona, 2017, https://indico.cern.ch/event/588810/contributions/2473740/attachments/1416151/2168254/6_-_DREW_HAZELTON.pdf
3. arXiv:1902.09789, https://arxiv.org/pdf/1902.09789
4. A. Molodyk et al., Sci. Rep. 11, 2084 (2021), https://doi.org/10.1038/s41598-021-81559-z
5. C. Senatore group, https://archive-ouverte.unige.ch/unige:180726 ; https://indico.cern.ch/event/1220254/contributions/5270668/attachments/2607765/4504754/HiTAT-Senatore.pdf
6. arXiv:2410.16779, https://arxiv.org/pdf/2410.16779
7. BJTU 10 MJ hybrid HTS SMES (2024), https://indico.cern.ch/event/1296489/contributions/5881355/
8. C. Senatore et al., SuST 29, 014002 (2016), https://arxiv.org/pdf/1512.01930
9. Westover, Meinke, Nerolich, Washburn, Battiston, MAARSS NIAC Phase II Final Report (2019), https://ntrs.nasa.gov/api/citations/20190002579/downloads/20190002579.pdf
10. Wimbush & Strickland, HTS wire critical current database, https://figshare.com/collections/A_high_temperature_superconducting_HTS_wire_critical_current_database/2861821
11. CORC wires, SuST 37, 115007 (2024)
12. van der Laan et al., OSTI 1241442, https://www.osti.gov/pages/biblio/1241442
13. NIST CORC cable to 20 T (2013), https://www.osti.gov/servlets/purl/1076558
14. NIMS MDR, REBCO round cables
15. Z. Hartwig et al., SPARC TFMC Program, IEEE TAS 34 (2024), https://arxiv.org/pdf/2308.12301
16. ITER Organization, https://iter.org/newsline/-/3200 ; https://ywc-apps.iter.org/mach/magnets
17. R. Battiston et al., ARSSEM, ESA study, arXiv:1209.1907, https://arxiv.org/pdf/1209.1907
18. KEK Nb-Ti strand, https://epaper.kek.jp/p95/ARTICLES/TPE/TPE01.PDF
19. CERN CAS, Superconductors for Magnets I (2013)
20. P. J. Lee (NHMFL), Je vs B plot, https://nationalmaglab.org/media/4v0fnuzu/je_vs_b-041118a.pdf
21. A. Godeke, Nb3Sn performance boundaries, https://www.osti.gov/servlets/purl/979019
22. arXiv:2306.13071
23. J. Jiang et al., Bi-2212, https://pmc.ncbi.nlm.nih.gov/articles/PMC7968414
24. S. Hahn et al., Nature 570, 496 (2019), https://www.nature.com/articles/s41586-019-1293-1
25. CMS Collaboration, JINST 3 S08004 (2008), ch. 2, https://jinst.sissa.it/LHC/CMS/ch02.pdf
26. P. Védrine, Large Superconducting Magnet Systems, arXiv:1501.07169, https://arxiv.org/pdf/1501.07169
27. ATLAS magnet system, https://atlas.cern/detector/magnet-system
28. US ITER TFCC fact sheet (2026)
29. CFS Magnet FAQ, https://htsmagnet.cfs.energy/magnet-faq/
30. Z. Hartwig, TFMC seminar CERN 2022
31. AMS-02 SC magnet, ICRC 2005; Blau et al. IEEE TAS 2002; Harrison et al. 2009
32. H. Weijers, NHMFL 32 T
33. NHMFL LBC screening-current re-analysis (2026)
34. Tokamak Energy Demo4 presentations
35. W. Hassenzahl, LBL-24993 (1988), https://escholarship.org/uc/item/0b08n8vh (cites Moon 1982)
36. C. P. S. Swanson, arXiv:2206.04712, https://arxiv.org/pdf/2206.04712v1
37. R. H. Levy, The Prospects for Active Shielding (1962), https://www.osti.gov/biblio/4729651
38. Hesse-Withbroe & Arquilla, arXiv:2509.09051 (2025), https://arxiv.org/pdf/2509.09051
39. Hilal, Arici, Cuban (1985), https://escholarship.org/content/qt2zs3c0tx/qt2zs3c0tx.pdf
40. Nomura group, force-balanced coils, EUCAS 2025
41. Tsutsui, Nomura, Shimada, virial-limit coils
42. C. Barth et al., SuST 28, 045011 (2015), https://arxiv.org/pdf/1502.06713
43. Toray T1100G datasheet
44. Zylon properties
45. Kevlar 49 properties
46. Princeton MAE fibre glossary
47. Dyneema product portfolio
48. NASA GRC, Creare 20 K cryocooler (2025/2026)
49. Creare, Cryocoolers 22
50. Northrop Grumman HEC cryocoolers
51. NG 35 K cooler, NTRS 20040068196
52. Lockheed two-stage 35 K pulse tube
53. NASA, Cryocooler Technology Opportunities (2024), NTRS 20240007249
54. ESA, Long life for AMS-02 (2011)
55. ITER magnet protection, https://www.iter.org/node/33169
56. KIT ITER TF transient analysis
57. UKAEA/STEP and Tokamak Energy quench abstracts, EUCAS 2025; PMC11423674
58. Tokamak Energy partial insulation, MT-27 (2021)
59. SpaceX Starship Users Guide Rev 1.0 (2020)
60. eoPortal Starship; Aerospace Corp. CSPS super-heavy-lift table (2026)
61. Fischer, Eisterer et al., SuST 2018
62. Adams et al. (Oxford), in situ cryogenic neutron irradiation of REBCO
63. D. Fischer (MIT), RADSUM 2025
64. NASA KSC (Nurge), passive HTS cooling at 1 AU; JPL poster R24202
65. arXiv:2605.08239 (JWST 40 K passive at L2)
