"""Published transport-code results used to confront the straight-ahead Bethe model (experiment 11).
Every number is transcribed from docs/literature/transport_benchmarks.md with its source; nothing here is
computed by this code.  Units converted to Gy / Sv.

Geometry tags
-------------
"slab_5cm"      : slab shield, dose at 5 cm of tissue behind it (BRYNTRN, Townsend et al. 1988) - the
                  same geometry as our BFO-depth proxy (5 g/cm2 of water), directly comparable.
"sphere_phantom": spherical shell around a CAM/CAF/FAX phantom, organ-averaged BFO or skin (OLTARIS,
                  Townsend et al. 2018; BRYNTRN+CAM, Wilson et al. 2004).  Body self-shielding puts the
                  organ-averaged BFO deeper than 5 g/cm2 on average, so LEVELS are not comparable with
                  the proxy; the depth dependence (ratio to the thinnest shield of the series) is.
"""

CGY = 0.01

# Townsend, Nealy & Wilson, NASA TM-100620 (1988), Tables I-II: Aug 1972 (King-type spectrum, the TM's
# ref. 2 is not reproduced), BRYNTRN slab, 5 cm tissue.  "dose" = total absorbed dose [rad -> Gy];
# "protons_h" = dose equivalent of incident + SECONDARY protons [rem -> Sv]; "total_h" includes target
# fragments with Q = 20.  transport_benchmarks.md section 1.1.
TOWNSEND_1988 = {
    "event": "king1972", "geometry": "slab_5cm", "tissue_depth_g_cm2": 5.0, "code": "BRYNTRN", "source": "Townsend et al. 1988, NASA TM-100620",
    "series": {
        "water": {"thickness_g_cm2": [1, 2, 5, 10, 15, 20, 30, 50],
                  "dose_gy": [288, 222.8, 114, 45.7, 21.1, 10.7, 3.2, 0.43],
                  "protons_h_sv": [287.8, 222.5, 113.8, 45.5, 21.0, 10.6, 3.2, 0.4],
                  "total_h_sv": [310.9, 241.2, 124.6, 50.7, 23.9, 12.4, 4.0, 0.7]},
        "aluminium": {"thickness_g_cm2": [1, 5, 10, 20, 50],
                      "dose_gy": [306.7, 145.2, 67.7, 19.8, 1.4],
                      "protons_h_sv": [306.5, 144.9, 67.6, 19.7, 1.4],
                      "total_h_sv": [331.0, 158.4, 75.1, 22.9, 2.1]},
    },
}
for _m in TOWNSEND_1988["series"].values():
    for _k in ("dose_gy", "protons_h_sv", "total_h_sv"):
        _m[_k] = [v * CGY for v in _m[_k]]

# Townsend, de Wet & Zaman, ICES-2018-240 (OLTARIS/HZETRN, spherical shell, female CAF phantom).
# Oct 1989 = sum of the four Band fits identical to our "oct1989"; Aug 1972 = King.  Skin and BFO in
# cGy-Eq = cGy x 1.5 -> absorbed dose in Gy.  transport_benchmarks.md section 1.2.
TOWNSEND_2018 = {
    "geometry": "sphere_phantom", "code": "OLTARIS (HZETRN), CAF", "source": "Townsend, de Wet & Zaman, ICES-2018-240",
    "series": {
        ("oct1989", "aluminium"): {"thickness_g_cm2": [1, 5, 10, 20], "skin_gy": [1346, 176, 71, 28], "bfo_gy": [114, 57, 34, 18]},
        ("oct1989", "polyethylene"): {"thickness_g_cm2": [1, 5, 10, 20], "skin_gy": [868, 113, 45, 17], "bfo_gy": [104, 46, 25.5, 12]},
        ("king1972", "aluminium"): {"thickness_g_cm2": [1, 5, 10, 20], "skin_gy": [2169, 376, 103, 18], "bfo_gy": [213, 74, 28, 8]},
        ("king1972", "polyethylene"): {"thickness_g_cm2": [1, 5, 10, 20], "skin_gy": [1625, 212, 46, 6], "bfo_gy": [188, 49, 15, 4]},
    },
}
for _m in TOWNSEND_2018["series"].values():
    for _k in ("skin_gy", "bfo_gy"):
        _m[_k] = [v * CGY / 1.5 for v in _m[_k]]

# Wilson et al. (NTRS 20040100724), BRYNTRN + CAM, Aug 1972 (IMP-8 fluence): BFO dose [cGy] and dose
# equivalent [cSv]; the H/D ratio 1.4-1.6 at the BFO is a target for the quality-factor treatment.
WILSON_2004 = {
    "event": "king1972", "geometry": "sphere_phantom", "code": "BRYNTRN + CAM", "source": "Wilson et al., NTRS 20040100724",
    "series": {
        "aluminium": {"thickness_g_cm2": [0.4, 1, 5, 10], "bfo_gy": [1.57, 1.30, 0.47, 0.17], "bfo_sv": [2.17, 1.80, 0.65, 0.24],
                      "skin_gy": [48.3, 21.2, 2.94, 0.76], "skin_sv": [93.5, 35.6, 4.27, 1.10]},
        "polyethylene": {"thickness_g_cm2": [0.4, 1, 5, 10], "bfo_gy": [1.51, 1.20, 0.34, 0.10], "bfo_sv": [2.12, 1.74, 0.50, 0.16],
                         "skin_gy": [36.2, 15.4, 1.84, 0.40], "skin_sv": [67.7, 25.1, 2.67, 0.58]},
    },
}

# Townsend, de Wet & Zaman, ICES-2019-35: Aug 1972 BFO in Al sphere, FAX phantom, King vs Band fit
# [Gy-Eq -> Gy]: the spectrum representation alone changes the BFO dose by ~2x.
KING_VS_BAND_BFO_GY = {"thickness_g_cm2": [1, 5, 10, 20], "king": [1.7 / 1.5, 0.59 / 1.5, 0.22 / 1.5, 0.06 / 1.5],
                       "band": [1.11 / 1.5, 0.31 / 1.5, 0.14 / 1.5, 0.06 / 1.5]}

# Secondary-particle shares quoted by the transport studies (transport_benchmarks.md sections 1.1, 1.4, 3).
SECONDARY_SHARE_STATEMENTS = [
    "Townsend et al. 1988: target fragments + recoils are 7-15 % of the Aug 1972 dose equivalent behind <= 20 g/cm2 (Q = 20 assigned), <= 1 % of absorbed dose",
    "Wilson et al. 2004: BFO dose equivalent / dose = 1.38-1.6 for Aug 1972 behind Al or PE (CAM phantom)",
    "Townsend et al. 1988: 'Protons' column includes secondary protons; it carries 97 % of the dose equivalent at 5 g/cm2 water and 80 % at 30 g/cm2",
]


def slab_series() -> list[dict]:
    """Flat list of the directly comparable slab benchmarks: event, material, thickness, tissue depth, Gy."""
    out = []
    for mat, ser in TOWNSEND_1988["series"].items():
        for t, d, hp, ht in zip(ser["thickness_g_cm2"], ser["dose_gy"], ser["protons_h_sv"], ser["total_h_sv"]):
            out.append({"event": TOWNSEND_1988["event"], "material": mat, "thickness_g_cm2": float(t), "tissue_depth_g_cm2": 5.0,
                        "quantity": "absorbed dose", "value_gy": d, "protons_h_sv": hp, "total_h_sv": ht,
                        "geometry": "slab_5cm", "source": TOWNSEND_1988["source"]})
    return out


def phantom_series() -> list[dict]:
    """Phantom-geometry series (levels not comparable, depth dependence is)."""
    out = []
    for (ev, mat), ser in TOWNSEND_2018["series"].items():
        out.append({"event": ev, "material": mat, "thickness_g_cm2": list(map(float, ser["thickness_g_cm2"])), "bfo_gy": ser["bfo_gy"],
                    "skin_gy": ser["skin_gy"], "geometry": "sphere_phantom", "source": TOWNSEND_2018["source"]})
    for mat, ser in WILSON_2004["series"].items():
        out.append({"event": WILSON_2004["event"], "material": mat, "thickness_g_cm2": list(map(float, ser["thickness_g_cm2"])),
                    "bfo_gy": ser["bfo_gy"], "skin_gy": ser["skin_gy"], "bfo_sv": ser["bfo_sv"], "geometry": "sphere_phantom", "source": WILSON_2004["source"]})
    return out


# ---------------------------------------------------------------------------
# GCR dose vs shield depth (experiment 12), transcribed from docs/literature/gcr_dose_depth.md section 2
# (composite curves; every number digitised or stated there with its source).  relative_dose = D(t) / D(0)
# of the SAME series, solar minimum (1977-type, BON2010 phi = 475 MV unless noted).
#   point_dose_equivalent : Slaba, Mertens & Blattnig 2013, NASA/TP-2013-217983 Fig. 4, free-space sphere,
#                           HZETRN-pi/EM, ICRP-60 Q, point detector [D +- 3 %]; free space 950 mSv/yr.  Comparable
#                           with the MAARSS point-like 737 mSv/yr behind 5.1 g/cm2 Al (0.81 x 950 = 770).
#   effective_dose        : same report and figure, FAX phantom, ICRP-103 tissue weights [D +- 3 %]; free space 475 mSv/yr.
#                           The body's own ~30 g/cm2 damps the build-up: shallower floors.
#   point_dose_equivalent_slab_mc : Clowdsley/Norman et al. 2017 (NTRS 20170005580) Fig. 3, mean of FLUKA, Geant4,
#                           MCNP6, PHITS (slab sandwich, 3-D) [D]; the aluminium minimum moves to ~20 g/cm2 and the dose
#                           returns to free space by ~65 g/cm2 - the pessimistic envelope for aluminium.
# ---------------------------------------------------------------------------
_GCR_DEPTHS = [0.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 75.0, 100.0]
GCR_DEPTH_CURVES = {
    "point_dose_equivalent": {
        "aluminium": {"thickness_g_cm2": _GCR_DEPTHS, "relative_dose": [1.00, 0.81, 0.68, 0.54, 0.48, 0.47, 0.49, 0.59, 0.71],
                      "free_space_msv_yr": 950.0, "source": "Slaba, Mertens & Blattnig 2013, NASA/TP-2013-217983 Fig. 4 (sphere, point dose equivalent) [D]"},
        "polyethylene": {"thickness_g_cm2": _GCR_DEPTHS, "relative_dose": [1.00, 0.65, 0.49, 0.34, 0.29, 0.27, 0.26, 0.25, 0.25],
                         "free_space_msv_yr": 950.0, "source": "Slaba, Mertens & Blattnig 2013, NASA/TP-2013-217983 Fig. 4 (sphere, point dose equivalent) [D]"},
    },
    "effective_dose": {
        "aluminium": {"thickness_g_cm2": _GCR_DEPTHS, "relative_dose": [1.00, 0.90, 0.82, 0.74, 0.70, 0.68, 0.68, 0.70, 0.71],
                      "free_space_msv_yr": 475.0, "source": "Slaba, Mertens & Blattnig 2013, NASA/TP-2013-217983 Fig. 4 (sphere, FAX effective dose) [D]"},
        "polyethylene": {"thickness_g_cm2": _GCR_DEPTHS, "relative_dose": [1.00, 0.83, 0.72, 0.61, 0.58, 0.56, 0.56, 0.55, 0.55],
                         "free_space_msv_yr": 475.0, "source": "Slaba, Mertens & Blattnig 2013, NASA/TP-2013-217983 Fig. 4 (sphere, FAX effective dose) [D]"},
    },
    "point_dose_equivalent_slab_mc": {
        "aluminium": {"thickness_g_cm2": _GCR_DEPTHS, "relative_dose": [1.00, 0.84, 0.74, 0.67, 0.70, 0.78, 0.87, 1.10, 1.27],
                      "free_space_msv_yr": 911.0, "source": "Clowdsley/Norman et al. 2017, NTRS 20170005580 Fig. 3, Monte-Carlo mean (slab sandwich) [D]"},
        "polyethylene": {"thickness_g_cm2": _GCR_DEPTHS, "relative_dose": [1.00, 0.71, 0.55, 0.41, 0.36, 0.34, 0.34, 0.34, 0.34],
                         "free_space_msv_yr": 911.0, "source": "Clowdsley/Norman et al. 2017, NTRS 20170005580 Fig. 3, Monte-Carlo mean (slab sandwich) [D]"},
    },
}

# ---------------------------------------------------------------------------
# Transport-code GCR dose reduction of active shields (experiment 12), from docs/literature/active_shield_response.md
# section 7.1.  "x_type" says what the abscissa is: "bending_power_tm" (B x radial field extent of the design, as the
# source defines it) or "cutoff_tm" (sharp cutoff rigidity).  "reduction" = 1 - (dose with field / reference dose).
# ---------------------------------------------------------------------------
ACTIVE_ANCHORS = {
    # SR2S continuous-coil toroid (120 MgB2 racetracks around a 4.5 m x 6 m habitat), Geant4, CREME-2009 solar minimum,
    # body dose from protons + He with the field ON / OFF in the same geometry (Ambroglini, Battiston & Burger 2016,
    # Front. Oncol. 6:97, Table 15 and Fig. 13; the 50 and 100 T m points keep the 23 T m hardware).  Below 8 T m the
    # 4 T m point is ARSSEM's field-only effect of the 2 T Double-Helix toroid (Battiston et al. 2012, Tables 5.3/5.7,
    # 0.90-0.93 -> 0.08) and the curve is taken to zero at 1 T m.  The clean "field-only" comparison for a toroid, with
    # real material and secondaries, barrel acceptance (~75 % of 4 pi).
    "sr2s_geant4_field_only": {"x_type": "bending_power_tm", "x": [1.0, 4.0, 8.0, 11.5, 23.0, 50.0, 100.0],
                               "reduction": [0.0, 0.08, 0.225, 0.345, 0.465, 0.62, 0.71],
                               "source": "SR2S: Ambroglini, Battiston & Burger 2016 Table 15 / Fig. 13 (Geant4, field on/off, p+He body dose) [S]/[D]; "
                                         "4 T m from ARSSEM 2012 Tables 5.3/5.7 [I]"},
    # Hesse-Withbroe & Arquilla 2025 (arXiv:2509.09051), HZETRN2020, BON phi = 481 MV, 3 m x 10 m habitat (12 g/cm2 Al
    # sidewall, 25 g/cm2 endcaps), six-solenoid annulus 20 m tall, point dose equivalent at the endcap centreline, relative
    # to the vessel-only 514 mSv/yr: includes the passive effect of the shield's own mass and the unshielded endcaps.
    # Text values at 1, 15 and 100 T m [S]; minimum-mass contour points of Fig. 6 at 5.3, 8, 10, 14.4, 22.5 T m [D +- 10 %].
    "hesse2025_vs_vessel": {"x_type": "bending_power_tm", "x": [1.0, 2.0, 5.3, 8.0, 10.0, 14.4, 15.0, 22.5, 100.0],
                            "reduction": [0.07, 0.12, 0.22, 0.32, 0.42, 0.51, 0.52, 0.61, 0.63],
                            "source": "Hesse-Withbroe & Arquilla 2025, arXiv:2509.09051 text and Fig. 6 (HZETRN2020 solenoid array vs vessel-only) [S]/[D]"},
}


# ---------------------------------------------------------------------------
# Trapped-proton spectra (experiment 14).  Orbit-averaged omnidirectional AP-8 spectra transcribed or digitised by the
# literature pass (docs/literature/trapped_protons.md, which carries the [S]/[D]/[I] tags, uncertainties and the model
# caveats: AP-8 is ~2x low at LEO against PSB97/LATRM/AP9; AP9 mean is 3-5x AP8MAX above 30 MeV in GTO).  Fluxes in
# cm^-2 s^-1 (integral, > E) or cm^-2 s^-1 MeV^-1 (differential).  "dose_vs_al": published dose behind aluminium for the
# SAME environment, used to check this code's slab model (tissue point at the centre of an Al sphere = normal-incidence
# slab for every ray).
# ---------------------------------------------------------------------------
_WW_T = [0.10, 0.25, 0.50, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0]
TRAPPED_PROTON_SPECTRA = {
    "inner_belt_L1p5_equator": {
        "label": "inner belt, L = 1.5 equator (~3200 km)", "model": "AP-8, B/B0 = 1 (MIN = MAX here)",
        "energy_mev": [0.1, 1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, 300.0, 400.0],
        "integral_flux_cm2_s": [5.2e5, 5.21e5, 4.9e5, 4.1e5, 2.9e5, 2.06e5, 9.2e4, 5.7e4, 3.78e4, 2.0e4, 1.5e4, 1.26e4, 6.2e3, 3.5e3, 1.2e3, 5.7e2],
        "source": "ECSS-E-ST-10-04C (2008) Annex I Fig. I-2(b) vector points (1, 10, 30, 100 MeV, +-5 %) and Sawyer & Vette 1976 NSSDC 76-06 Fig. 133 (+-20 %) [D]",
    },
    "iss_400km_51p6deg": {
        "label": "ISS 400 km, 51.6 deg, solar min", "model": "AP-8 MIN (SPENVIS)",
        "energy_mev": [0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0, 60.0, 100.0, 200.0, 300.0, 400.0],
        "integral_flux_cm2_s": [450, 320, 260, 110, 64, 60, 45, 35, 20, 13, 12, 8.6, 5.3, 1.5, 0.4, 0.1],
        "source": "Lauenstein & Barth 2005, NSREC Data Workshop W-16 (NTRS 20050209938), Fig. 1 and Table III (captions swapped in print) [S]/[D +-25 %]",
    },
    "leo_400km_57deg_ww1976": {
        "label": "400 km, 57 deg, solar max (1976 study)", "model": "AP8MAX (MSFC 1976)",
        "energy_mev": [0.05, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.75, 4.5, 6.0, 10.0, 15.0, 30.0, 50.0, 100.0, 200.0, 300.0],
        "differential_flux_cm2_s_mev": [3.6e4, 6.5e3, 1.5e3, 382, 155, 86, 57, 41, 25, 15, 6.2, 2.0, 0.56, 0.19, 0.11, 0.039, 0.0087, 0.0024],
        "integral_flux_cm2_s": [5.5e3, 2.2e3, 715, 319, 205, 148, 114, 90, 65, 50, 34, 18.4, 12.6, 8.5, 5.8, 2.7, 0.73, 0.25],
        "source": "Watts & Wright 1976, NASA TM X-73358, Appendix A pp. 77 and 82 [S]",
        "dose_vs_al": {"quantity": "trapped-proton absorbed dose, tissue point at the centre of an aluminium sphere", "unit": "Gy/yr",
                       "thickness_g_cm2": _WW_T,
                       "dose_gy_yr": [v * 0.01 for v in [1426, 419, 216, 149, 114, 83, 66, 47, 38, 31, 26, 20, 15.3, 9.5, 6.6, 4.4, 3.3, 1.8, 1.1]],
                       "electrons_gy_yr": [v * 0.01 for v in [12990, 3879, 1110, 373, 134, 11.3, 0.4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
                       "source": "Watts & Wright 1976, NASA TM X-73358, Appendix C p. 127 (rad/day x 365.25) [S]; 1976 transport, no nuclear secondaries"},
    },
    "gto_30600x500km_10deg": {
        "label": "GTO 30600 x 500 km, 10 deg, solar max", "model": "AP8MAX (AE9/AP9 v1.10 comparison run; AP9 mean 3-5x higher above 30 MeV)",
        "energy_mev": [0.1, 0.4, 1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 20.0, 30.0, 50.0, 80.0, 100.0, 150.0, 200.0, 300.0, 400.0],
        "differential_flux_cm2_s_mev": [2.2e8, 4.1e7, 3.2e6, 2.4e5, 3.5e4, 1.0e4, 1.7e3, 444, 105, 25, 9.2, 4.4, 3.0, 1.7, 0.60, 0.22, 0.11],
        "source": "Huston, Ginet & Johnston, NSREC 2013 (AFRL 377ABW-2013-0574) slide 14 [D +-25 %]",
    },
    "heo_molniya_2000x26750km": {
        "label": "Molniya HEO 2000 x 26750 km, 63.4 deg, solar max", "model": "AP-8 MAX (SPENVIS)",
        "energy_mev": [0.1, 0.3, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 100.0, 150.0, 200.0, 300.0],
        "differential_flux_cm2_s_mev": [6e7, 2.3e7, 4e6, 1.4e6, 6e5, 2e5, 4e4, 1.5e4, 5.5e3, 1.2e3, 283, 50, 15, 2.9, 1.0, 0.3, 0.12, 0.035],
        "source": "Lauenstein & Barth 2005 (NTRS 20050209938) Table IV and Fig. 5 [S]/[D +-25 %]",
    },
}
