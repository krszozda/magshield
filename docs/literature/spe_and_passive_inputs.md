# SPE spectra and passive-shelter inputs (retrieved 2026-11-25)

Inputs for the SPE shelter study (`simulation/gcr.py` SPE_BAND_EVENTS, `simulation/passive.py`).
[S] = taken from the source as printed, [D] = derived here.

## 1. Band-function fits of event-integrated proton fluences

Source: Raukunen, Vainio, Tylka, Dietrich, Jiggens, Heynderickx, Dierckxsens, Crosby, Ganse, Siipola,
"Two solar proton fluence models based on ground level enhancement observations",
J. Space Weather Space Clim. 8, A04 (2018), doi:10.1051/swsc/2017031 (open access, CC-BY), Table 2 [S].
Full table copied to `sources_txt/raukunen2018_table2_band_parameters.txt`; GLE dates in
`sources_txt/raukunen2018_table1_gle_list.txt`.

Form (their eq. 1, the Tylka & Dietrich 2009 Band function; stated in words in the text, equation image not
copied): omnidirectional event-integrated integral fluence, R in GV,

    J(>R) = J0 R^-γ1 exp(-R/R0)                                 for R <= (γ2 - γ1) R0 ≡ R1
    J(>R) = J0 R^-γ2 R1^(γ2 - γ1) exp(γ1 - γ2)                  for R >  R1

J(>R) in protons cm^-2; function and first derivative continuous at R1. Valid above ~10 MeV
(R > 0.137 GV) — NASA sub-GLE report (Atwell et al., ICES 2015, NTRS 20150009484, copied to
`sources_txt/nasa_subgle_band_fits.txt`) states this validity limit for the same fits [S].
"ESP" rows are the energetic-storm-particle (shock) component fitted separately for the largest events;
the design spectrum of an event is the sum of its GLE and ESP components [D].

| GLE | date | J0 (p/cm²) | γ1 | γ2 | R0 (GV) | used as |
|---|---|---|---|---|---|---|
| 5 | 1956-02-23 | 1.75E+08 | 1.76 | 5.04 | 0.566 | `feb1956` |
| 24 | 1972-08-04 | 6.47E+10 | 0.87 | 7.95 | 0.0713 | `aug1972` |
| 42 | 1989-09-29 | 1.80E+05 | 2.06 | 2.63 | 3.66 | `sep1989` |
| 42ESP | 1989-09-29 | 2.03E+10 | −0.11 | 4.58 | 0.0945 | `sep1989` |
| 43 | 1989-10-19 | 1.22E+09 | 0.53 | 5.81 | 0.162 | `oct1989` |
| 43ESP | 1989-10-19 | 9.09E+09 | 0.91 | 4.43 | 0.0844 | `oct1989` |
| 44 | 1989-10-22 | 1.09E+09 | 1.23 | 7.25 | 0.135 | `oct1989` |
| 45 | 1989-10-24 | 4.42E+07 | 2.18 | 5.65 | 0.385 | `oct1989` |
| 65 | 2003-10-28 | 8.44E+09 | 0.01 | 6.48 | 0.0888 | `oct2003` |
| 65ESP | 2003-10-28 | 1.12E+08 | 2.81 | 8.92 | 0.171 | `oct2003` |
| 66 | 2003-10-29 | 7.62E+07 | 2.04 | 6.86 | 0.206 | `oct2003` |
| 67 | 2003-11-02 | 2.27E+06 | 3.50 | 7.01 | 0.321 | `oct2003` |
| 69 | 2005-01-20 | 3.80E+08 | 0.72 | 5.78 | 0.204 | `jan2005` |

Checks [D] (`tests/test_passive.py`): the Band fit of GLE 24 gives N(>30 MeV) = 7.85e9 cm^-2 against
7.9e9 in the King (1974) exponential fit of the same event (0.7 %); the October 1989 sum gives
N(>30) = 4.2e9 and N(>100) = 4.5e8 cm^-2, the values quoted for the "design reference" October 1989
episode in the shielding literature. The sum of Band components integrates (dN/dE over 10–1000 MeV)
to N(>10) − N(>1000) to 0.2 %.

Not obtained: Tylka & Dietrich (2009) ICRC paper itself (galprop.stanford.edu refused connections);
Mewaldt et al. (2005) differential fits for October 2003. Raukunen's table is the published,
peer-reviewed form of the same analysis extended to 2012, so it is used directly.

## 2. Stopping powers and ranges — NIST PSTAR

Source: NIST PSTAR (physics.nist.gov/PhysRefData/Star/Text/PSTAR.html), queried 2026-11-25 for
polyethylene (material 221), liquid water (276) and aluminium (013) [S]; raw tables in
`sources_txt/nist_pstar_pe_water_al.json` (columns: E MeV, electronic, nuclear, total stopping power
MeV cm²/g, CSDA range, projected range g/cm², detour factor). Compositions (compos.pl) [S]:
polyethylene ρ = 0.94 g/cm³, I = 57.4 eV, H 0.143711 / C 0.856289 by weight → Z/A = 0.57034 [D];
water ρ = 1.00, I = 75.0 eV, Z/A = 0.55508; aluminium ρ = 2.6989, I = 166 eV, Z/A = 0.48181.

Bethe formula without shell/density/Barkas corrections (`passive.electronic_stopping_power`) against PSTAR [D]:

| material | S error 10 / 100 / 1000 MeV | CSDA range error 10 / 100 / 1000 MeV |
|---|---|---|
| polyethylene | +0.4 / +0.05 / +0.7 % | −1.0 / −0.05 / −0.2 % |
| water | +0.7 / +0.07 / +0.06 % | −1.4 / −0.1 / 0.0 % |
| aluminium | +1.6 / +0.2 / +1.0 % | −2.6 / −0.4 / −0.6 % |

Range-energy anchors used in the text: 10 g/cm² polyethylene stops protons below 120 MeV, 15 g/cm² below
151 MeV, 20 g/cm² below 178 MeV; 5 g/cm² of water (the BFO-depth proxy) below 81 MeV.

## 3. What is deliberately not modelled
Nuclear inelastic collisions (mean free path ~80 g/cm² CH₂, ~105 g/cm² Al), secondary neutrons and
fragments, the alpha and heavy-ion component of SPEs, event anisotropy, and oblique path lengths
through a shell. See `docs/limitations.md`.
