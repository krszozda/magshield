r"""Galactic cosmic-ray proton spectrum (force-field approximation).

Model: Gleeson & Axford (1968) force-field solution with the local
interstellar spectrum (LIS) parametrisation of Burger, Potgieter & Heber
(2000) as given by Usoskin et al. (2005, J. Geophys. Res. 110, A12108, eqs. 1-2):

    J(T, phi) = J_LIS(T + Phi) * T (T + 2 E0) / ((T + Phi)(T + Phi + 2 E0))
    J_LIS(T)  = 1.9e4 * P(T)^-2.78 / (1 + 0.4866 P(T)^-2.51)

with T the kinetic energy per nucleon [GeV], E0 = 0.938 GeV the proton rest
energy, P(T) = sqrt(T (T + 2 E0)) the rigidity [GV], Phi = (Z e / A) phi the
modulation energy (for protons Phi = phi), phi the modulation potential
(~0.4 GV at solar minimum, ~1.0-1.2 GV at solar maximum), and J in
particles m^-2 s^-1 sr^-1 GeV^-1.

Scope and caveats
-----------------
* Protons only.  Helium and heavier nuclei carry a large part of the GCR dose
  (iron alone ~10-15 % of dose equivalent) and are not included.
* The weighting below is a *flux* weighting: the fraction of the GCR proton
  flux that reaches the protected volume.  Dose needs LET-dependent quality
  factors and the material response; that is deliberately not claimed here.
* The LIS itself is uncertain at the tens-of-percent level; the model is for
  weighting transmission curves, not for absolute flux prediction.
"""

from __future__ import annotations

import numpy as np

E0_GEV = 0.938272                  # proton rest energy [GeV]
GV_PER_TM = 0.299792458            # 1 T m = 0.2998 GV rigidity


def rigidity_gv(kinetic_energy_gev):
    T = np.asarray(kinetic_energy_gev, dtype=float)
    return np.sqrt(T * (T + 2 * E0_GEV))


def kinetic_energy_from_rigidity_gv(rigidity_gv_value):
    """Proton kinetic energy [GeV] for a rigidity [GV] (inverse of rigidity_gv)."""
    R = np.asarray(rigidity_gv_value, dtype=float)
    return np.sqrt(R**2 + E0_GEV**2) - E0_GEV


def lis_proton_flux(kinetic_energy_gev):
    """Local interstellar proton spectrum [m^-2 s^-1 sr^-1 GeV^-1] (Burger et al. 2000)."""
    P = rigidity_gv(kinetic_energy_gev)
    return 1.9e4 * P**-2.78 / (1 + 0.4866 * P**-2.51)


def modulated_proton_flux(kinetic_energy_gev, phi_gv: float = 0.55):
    """Force-field modulated proton spectrum at 1 AU [m^-2 s^-1 sr^-1 GeV^-1]."""
    T = np.asarray(kinetic_energy_gev, dtype=float)
    Phi = phi_gv
    return lis_proton_flux(T + Phi) * T * (T + 2 * E0_GEV) / ((T + Phi) * (T + Phi + 2 * E0_GEV))


def flux_weighted_transmission(rigidities_tm, transmissions, phi_gv: float = 0.55,
                               t_min_gev: float = 0.01, t_max_gev: float = 100.0, n: int = 2000) -> dict:
    """Fraction of the GCR proton flux (and of the proton number above 10 MeV)
    that reaches the protected volume, given a transmission curve T(R).

    T(R) is interpolated linearly in log R; outside the tabulated range it is
    clamped to the end values (document the range!).  Returns the weighted
    transmission, the unshielded integral flux and the energy at which the
    integrand peaks."""
    R = np.asarray(rigidities_tm, dtype=float)
    Tr = np.asarray(transmissions, dtype=float)
    order = np.argsort(R)
    R, Tr = R[order], Tr[order]
    T_gev = np.logspace(np.log10(t_min_gev), np.log10(t_max_gev), n)
    J = modulated_proton_flux(T_gev, phi_gv)
    Rtm = rigidity_gv(T_gev) / GV_PER_TM
    Tint = np.interp(np.log(Rtm), np.log(R), Tr, left=Tr[0], right=Tr[-1])
    total = np.trapezoid(J, T_gev)
    passed = np.trapezoid(J * Tint, T_gev)
    return {
        "weighted_transmission": float(passed / total),
        "integral_flux_m2_s_sr": float(total),
        "phi_gv": phi_gv,
        "peak_energy_gev": float(T_gev[np.argmax(J * T_gev)]),   # peak of the flux per log-energy
        "rigidity_range_tm": (float(R[0]), float(R[-1])),
    }


# ---------------------------------------------------------------------------
# Heavier nuclei and a dose-equivalent proxy
# ---------------------------------------------------------------------------
# Relative GCR abundances by number at EQUAL KINETIC ENERGY PER NUCLEON (1 GeV/n),
# relative to hydrogen, derived from the AMS-02 rigidity spectra (p, He, C, O:
# Phys. Rep. 894 (2021) 1; Ne, Mg, Si: PRL 124, 211102 (2020); Fe: PRL 126, 041104
# (2021)) by converting per-GV fluxes to per-(GeV/n) at the species' rigidity
# R_X = (A/Z) R_p.  Mixed 2011-2019 data (moderate modulation); at a deep solar
# minimum He/H is plausibly 5-10 % lower.  Uncertainty ~ +-10 % (He +-15 %).
# Cross-check: Mewaldt (1989, NTRS 19890019095, Si = 1000 compilation citing
# Simpson 1983) gives He 0.090, C 2.1e-3, O 2.0e-3, Ne 3.3e-4, Mg 4.1e-4,
# Si 3.3e-4, Fe 2.0e-4 relative to H.  At 10 GeV/n the AMS ratios are He 0.063,
# C 2.0e-3, O 2.0e-3, Ne 3.4e-4, Mg 4.1e-4, Si 3.3e-4, Fe 2.2e-4 (modulation
# insensitive); the constant-ratio simplification used here is therefore high
# by up to ~1.6x for He and ~1.5x for C, O above 10 GeV/n.
# Species not listed (N, S, Ca, Ni, ...) carry ~15 % of the free-space dose
# equivalent (NASA/TP-2003-210792) and are not represented.
# `heavy_ion_scale` in the dose functions multiplies all Z >= 2 entries so the
# sensitivity of a result to these numbers can be reported.
SPECIES = {
    #  name : (Z, A, abundance / H at 1 GeV/n)
    "H":  (1, 1, 1.0),
    "He": (2, 4, 0.11),
    "C":  (6, 12, 3.2e-3),
    "O":  (8, 16, 3.0e-3),
    "Ne": (10, 20, 4.8e-4),
    "Mg": (12, 24, 5.8e-4),
    "Si": (14, 28, 4.3e-4),
    "Fe": (26, 56, 2.2e-4),
}

# Free-space (0 g/cm2) GCR dose-equivalent shares by charge group, ICRP 60 Q,
# Badhwar-O'Neill 1992 at phi = 428 MV, HZETRN: NASA/TP-2003-210792 (Cucinotta
# et al. 2003), Table 4a.  Used to validate the dose proxy's species weighting.
TP2003_FREE_SPACE_SHARES = {"H": 0.078, "He": 0.034, "Z3_10": 0.192, "Z11_20": 0.347, "Z21_28": 0.349, "Fe": 0.223}

# MAARSS NIAC Phase I (Westover et al. 2012, NTRS 20130000761), Tables A.1/A.3:
# proton cutoff kinetic energy at the centre of a quasi-spherical field vs. annual
# dose equivalent (5.1 g/cm2 Al, BON2010, ICRP 60 Q); zero-field 737.4 mSv/yr.
MAARSS_CUTOFF_TABLE = [  # (B x L label, proton cutoff energy GeV, dose equivalent mSv/yr)
    ("1T x 1m", 0.038, 737.0), ("1T x 5m", 0.494, None), ("1T x 8m", 0.915, 488.0), ("2T x 4m", 1.09, 422.0),
    ("2T x 10m", 3.03, 175.0), ("4T x 5m", 3.49, 151.0), ("5T x 5m", 4.56, 110.0), ("8T x 5m", 7.77, 56.0),
    ("10T x 10m", 18.4, 14.0),
]
MAARSS_ZERO_FIELD_MSV = 737.4
NUCLEON_REST_GEV = 0.931494      # atomic mass unit energy, used for A > 1

M_E_C2_MEV = 0.510998950
WATER_MEAN_EXCITATION_EV = 75.0
BETHE_K_KEV_PER_UM = 0.307075 * 0.5551 * 0.1    # K * (Z/A)_water * rho, in keV/um when the bracket is dimensionless


def species_rigidity_tm(kinetic_energy_per_nucleon_gev, Z: int, A: int):
    """Rigidity [T m] of an ion with kinetic energy T per nucleon.
    p c per nucleon = sqrt(T (T + 2 E0)); R = A p c / (Z e c) -> (A/Z) * sqrt(T(T+2E0)) [GV] / 0.2998."""
    T = np.asarray(kinetic_energy_per_nucleon_gev, dtype=float)
    E0 = E0_GEV if A == 1 else NUCLEON_REST_GEV
    return (A / Z) * np.sqrt(T * (T + 2 * E0)) / GV_PER_TM


def species_flux(kinetic_energy_per_nucleon_gev, species: str, phi_gv: float = 0.55, heavy_ion_scale: float = 1.0,
                 model: str = "burger"):
    """Force-field modulated flux of `species` per (m^2 s sr GeV/n).  model="burger": the proton
    LIS *shape* in energy per nucleon scaled by the abundance ratio (SPECIES, 8 elements);
    model="bon2020": the Badhwar-O'Neill 2020 LIS shape of the element normalised to AMS-02 (any of
    the 28 elements, see bon_species_flux; phi_gv then means the effective potential of
    SOLAR_EPOCHS_PHI_GV).  Modulation energy Phi = (Z/A) phi per nucleon in both cases."""
    if model == "bon2020":
        Z, _ = _species_za(species)
        return bon_species_flux(kinetic_energy_per_nucleon_gev, Z, phi_gv) * (heavy_ion_scale if Z > 1 else 1.0)
    Z, A, abundance = SPECIES[species]
    T = np.asarray(kinetic_energy_per_nucleon_gev, dtype=float)
    E0 = E0_GEV if A == 1 else NUCLEON_REST_GEV
    Phi = (Z / A) * phi_gv
    j = lis_proton_flux(T + Phi) * T * (T + 2 * E0) / ((T + Phi) * (T + Phi + 2 * E0))
    scale = abundance * (heavy_ion_scale if Z > 1 else 1.0)
    return scale * j


def beta_from_kinetic_per_nucleon(kinetic_energy_per_nucleon_gev, A: int):
    T = np.asarray(kinetic_energy_per_nucleon_gev, dtype=float)
    E0 = E0_GEV if A == 1 else NUCLEON_REST_GEV
    gamma = 1 + T / E0
    return np.sqrt(1 - 1 / gamma**2)


def let_water_kev_per_um(kinetic_energy_per_nucleon_gev, Z: int, A: int):
    """Unrestricted LET in water from the Bethe formula (no shell/density corrections,
    fully stripped ion):  L = K Z^2/beta^2 [ln(2 m_e c^2 beta^2 gamma^2 / I) - beta^2].
    Checks: 10 MeV proton 4.60 keV/um (NIST PSTAR 4.57), minimum-ionising proton 0.20 keV/um,
    1 GeV/n iron 149 keV/um."""
    beta = beta_from_kinetic_per_nucleon(kinetic_energy_per_nucleon_gev, A)
    b2 = beta**2
    g2 = 1 / (1 - b2)
    bracket = np.log(2 * M_E_C2_MEV * 1e6 * b2 * g2 / WATER_MEAN_EXCITATION_EV) - b2
    return BETHE_K_KEV_PER_UM * Z**2 / b2 * np.maximum(bracket, 0.1)


def icrp60_quality_factor(let_kev_per_um):
    """ICRP Publication 60 Q(L): 1 for L < 10, 0.32 L - 2.2 for 10 <= L <= 100, 300/sqrt(L) above (keV/um)."""
    L = np.asarray(let_kev_per_um, dtype=float)
    return np.where(L < 10, 1.0, np.where(L <= 100, 0.32 * L - 2.2, 300.0 / np.sqrt(np.maximum(L, 1e-30))))


def dose_weighted_transmission(rigidities_tm, transmissions, phi_gv: float = 0.55, heavy_ion_scale: float = 1.0,
                               species=tuple(SPECIES), t_min_gev: float = 0.01, t_max_gev: float = 100.0, n: int = 1500,
                               model: str = "burger") -> dict:
    """Dose-equivalent *proxy* weighted transmission.

    Each species' flux is weighted by L(T) * Q(L) (dose per particle ~ LET, times
    the ICRP 60 quality factor) and by the transmission at that species' rigidity.
    T(R) is species independent (depends on rigidity only).  Returns the overall
    weighted transmission, the unshielded share of each species in the proxy, and
    each species' own weighted transmission.

    This is a proxy: thin-target dose behind no material, no fragmentation, no
    secondaries, approximate abundances (see SPECIES).  Use it to compare
    configurations, never as an absolute dose."""
    R = np.asarray(rigidities_tm, dtype=float)
    Tr = np.asarray(transmissions, dtype=float)
    order = np.argsort(R)
    R, Tr = R[order], Tr[order]
    T_gev = np.logspace(np.log10(t_min_gev), np.log10(t_max_gev), n)
    total, passed, per_species = 0.0, 0.0, {}
    if species == "all":
        species = ALL_ELEMENTS
    for s in species:
        Z, A = _species_za(s)
        J = species_flux(T_gev, s, phi_gv, heavy_ion_scale, model)
        L = let_water_kev_per_um(T_gev, Z, A)
        w = J * L * icrp60_quality_factor(L)
        Rs = species_rigidity_tm(T_gev, Z, A)
        Tint = np.interp(np.log(Rs), np.log(R), Tr, left=Tr[0], right=Tr[-1])
        tot_s = np.trapezoid(w, T_gev)
        pas_s = np.trapezoid(w * Tint, T_gev)
        per_species[s] = {"unshielded_share": tot_s, "weighted_transmission": pas_s / tot_s}
        total += tot_s
        passed += pas_s
    for s in per_species:
        per_species[s]["unshielded_share"] /= total
    return {"weighted_transmission": float(passed / total), "phi_gv": phi_gv, "heavy_ion_scale": heavy_ion_scale,
            "species": per_species, "rigidity_range_tm": (float(R[0]), float(R[-1])), "model": model}


# ---------------------------------------------------------------------------
# Solar particle events (SPE)
# ---------------------------------------------------------------------------
def spe_king1972_differential_fluence(kinetic_energy_mev):
    """August 1972 event, King (1974) fit: integral fluence
        N(>E) = 7.9e9 exp((30 - E) / 26.5)   protons cm^-2,  E in MeV (valid ~10-200 MeV),
    differentiated:  dN/dE = (7.9e9 / 26.5) exp((30 - E) / 26.5)  [cm^-2 MeV^-1].
    A classic worst-case design spectrum (J. H. King, J. Spacecraft Rockets 11, 401, 1974);
    the true 1972 spectrum is harder than this exponential above ~200 MeV, so the weighting
    below cuts off at 1 GeV and the result should be read as indicative."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    return 7.9e9 / 26.5 * np.exp((30.0 - E) / 26.5)


def spe_exponential_rigidity_fluence(kinetic_energy_mev, j0_per_cm2: float = 1e10, r0_mv: float = 100.0):
    """Generic SPE spectrum exponential in rigidity: N(>R) = J0 exp(-R/R0), R0 ~ 50-150 MV typical;
    returned as a differential fluence in energy [cm^-2 MeV^-1]."""
    E = np.asarray(kinetic_energy_mev, dtype=float) / 1000.0
    R_mv = rigidity_gv(E) * 1000.0
    dR_dE = (E + E0_GEV) / np.sqrt(E * (E + 2 * E0_GEV))       # dR/dE in GV per GeV = MV per MeV
    return j0_per_cm2 / r0_mv * np.exp(-R_mv / r0_mv) * dR_dE


def spe_weighted_transmission(rigidities_tm, transmissions, spectrum: str = "king1972", e_min_mev: float = 10.0,
                              e_max_mev: float = 1000.0, n: int = 2000, dose_proxy: bool = True,
                              tissue_depth_g_cm2: float = 0.0, **spectrum_kwargs) -> dict:
    """Fraction of an SPE proton fluence (and of its dose proxy, LET x Q(L)) that reaches the
    protected volume given a transmission curve T(R).  `spectrum`: 'king1972', 'exp_rigidity'
    or a Band-fit event name from SPE_BAND_EVENTS ('aug1972', 'oct1989', 'oct2003', ...).
    `tissue_depth_g_cm2`: 0 weights each proton by LET x Q at the habitat boundary (skin
    proxy); 5 g/cm2 of water slows/stops it first (blood-forming-organ depth proxy).
    Protons only (SPEs are proton dominated; the alpha component is ignored).  Isotropic
    incidence assumed; real events are anisotropic early on."""
    R = np.asarray(rigidities_tm, dtype=float)
    Tr = np.asarray(transmissions, dtype=float)
    order = np.argsort(R)
    R, Tr = R[order], Tr[order]
    E = np.logspace(np.log10(e_min_mev), np.log10(e_max_mev), n)
    J = spe_differential_fluence(E, spectrum, **spectrum_kwargs)
    Rtm = rigidity_gv(E / 1000.0) / GV_PER_TM
    Tint = np.interp(np.log(Rtm), np.log(R), Tr, left=Tr[0], right=Tr[-1])
    out = {"spectrum": spectrum, "fluence_weighted_transmission": float(np.trapezoid(J * Tint, E) / np.trapezoid(J, E)),
           "integral_fluence_above_e_min_cm2": float(np.trapezoid(J, E)),
           "median_energy_mev": float(E[np.searchsorted(np.cumsum(J * np.gradient(E)), 0.5 * np.sum(J * np.gradient(E)))])}
    if dose_proxy:
        w = J * spe_dose_weight_at_depth(E, tissue_depth_g_cm2)
        out["dose_weighted_transmission"] = float(np.trapezoid(w * Tint, E) / np.trapezoid(w, E))
        out["tissue_depth_g_cm2"] = float(tissue_depth_g_cm2)
    return out


def dose_proxy_group_shares(phi_gv: float = 0.55, heavy_ion_scale: float = 1.0) -> dict:
    """Unshielded shares of the dose proxy by the TP-2003 charge groups (H, He, Z=3-10, Z=11-20, Z=21-28)."""
    d = dose_weighted_transmission([0.1, 10.0], [1.0, 1.0], phi_gv, heavy_ion_scale)
    sh = {k: v["unshielded_share"] for k, v in d["species"].items()}
    groups = {"H": sh["H"], "He": sh["He"], "Z3_10": sh["C"] + sh["O"] + sh["Ne"], "Z11_20": sh["Mg"] + sh["Si"],
              "Z21_28": sh["Fe"], "Fe": sh["Fe"]}
    return groups


def step_cutoff_curve(cutoff_rigidity_tm: float):
    """Idealised sharp cutoff: T = 0 below, 1 above (as a two-point curve for the interpolators)."""
    return [cutoff_rigidity_tm * (1 - 1e-6), cutoff_rigidity_tm * (1 + 1e-6)], [0.0, 1.0]


def maarss_crosscheck(phi_gv: float = 0.55) -> list[dict]:
    """Apply the MAARSS proton cutoff energies as sharp rigidity cutoffs (same rigidity for all
    species) to the dose proxy and compare the reduction with MAARSS's HZETRN dose equivalent.
    Differences are expected: MAARSS has 5.1 g/cm2 Al, secondaries and a BON2010 spectrum."""
    out = []
    for label, e_cut_gev, de in MAARSS_CUTOFF_TABLE:
        if de is None:
            continue
        R = rigidity_gv(e_cut_gev) / GV_PER_TM
        Rs, Ts = step_cutoff_curve(R)
        proxy = 1 - dose_weighted_transmission(Rs, Ts, phi_gv)["weighted_transmission"]
        flux = 1 - flux_weighted_transmission(Rs, Ts, phi_gv)["weighted_transmission"]
        out.append({"config": label, "proton_cutoff_gev": e_cut_gev, "cutoff_rigidity_tm": float(R),
                    "maarss_reduction": 1 - de / MAARSS_ZERO_FIELD_MSV, "proxy_dose_reduction": proxy,
                    "proxy_proton_flux_reduction": flux})
    return out


# ---------------------------------------------------------------------------
# SPE spectra as Band functions in rigidity (Tylka & Dietrich 2009 form)
# ---------------------------------------------------------------------------
# Event-integrated omnidirectional integral fluence J(>R) [protons cm^-2], R in GV:
#     J(>R) = J0 R^-g1 exp(-R/R0)                               for R <= (g2 - g1) R0
#     J(>R) = J0 R^-g2 [(g2 - g1) R0]^(g2 - g1) exp(g1 - g2)     above the break
# (continuous in value and first derivative).  Parameters (J0, g1, g2, R0) from
# Raukunen et al. 2018, J. Space Weather Space Clim. 8, A04, Table 2 (Tylka-Dietrich
# analysis of neutron-monitor + GOES data, GLEs 1956-2012); "ESP" rows are the
# energetic-storm-particle (shock) components fitted separately for the largest
# events.  Fits are valid above ~10 MeV (R > 0.137 GV).  See docs/literature/spe_and_passive_inputs.md.
SPE_BAND_EVENTS = {
    "feb1956": {"label": "23 Feb 1956 (GLE 5)", "components": [(1.75e8, 1.76, 5.04, 0.566)]},
    "aug1972": {"label": "4 Aug 1972 (GLE 24)", "components": [(6.47e10, 0.87, 7.95, 0.0713)]},
    "sep1989": {"label": "29 Sep 1989 (GLE 42 + ESP)",
                "components": [(1.80e5, 2.06, 2.63, 3.66), (2.03e10, -0.11, 4.58, 0.0945)]},
    "oct1989": {"label": "19-24 Oct 1989 (GLE 43 + ESP, 44, 45)",
                "components": [(1.22e9, 0.53, 5.81, 0.162), (9.09e9, 0.91, 4.43, 0.0844),
                               (1.09e9, 1.23, 7.25, 0.135), (4.42e7, 2.18, 5.65, 0.385)]},
    "oct2003": {"label": "28 Oct - 2 Nov 2003 (GLE 65 + ESP, 66, 67)",
                "components": [(8.44e9, 0.01, 6.48, 0.0888), (1.12e8, 2.81, 8.92, 0.171),
                               (7.62e7, 2.04, 6.86, 0.206), (2.27e6, 3.50, 7.01, 0.321)]},
    "jan2005": {"label": "20 Jan 2005 (GLE 69)", "components": [(3.80e8, 0.72, 5.78, 0.204)]},
}
SPE_DESIGN_EVENTS = ("aug1972", "oct1989", "oct2003")   # the three used in the shelter study
PROTON_REST_MEV = E0_GEV * 1000.0


def band_integral_fluence(rigidity_gv, j0: float, g1: float, g2: float, r0: float):
    """J(>R) [cm^-2] of one Band component, R in GV."""
    R = np.asarray(rigidity_gv, dtype=float)
    R1 = (g2 - g1) * r0
    low = j0 * R**(-g1) * np.exp(-R / r0)
    high = j0 * R**(-g2) * R1**(g2 - g1) * np.exp(g1 - g2)
    return np.where(R <= R1, low, high)


def band_differential_fluence_per_gv(rigidity_gv, j0: float, g1: float, g2: float, r0: float):
    """-dJ/dR [cm^-2 GV^-1] of one Band component."""
    R = np.asarray(rigidity_gv, dtype=float)
    R1 = (g2 - g1) * r0
    low = j0 * R**(-g1) * np.exp(-R / r0) * (g1 / R + 1.0 / r0)
    high = j0 * R**(-g2) * R1**(g2 - g1) * np.exp(g1 - g2) * g2 / R
    return np.where(R <= R1, low, high)


def proton_rigidity_gv_from_mev(kinetic_energy_mev):
    E = np.asarray(kinetic_energy_mev, dtype=float)
    return np.sqrt(E * (E + 2 * PROTON_REST_MEV)) / 1000.0


def spe_event_integral_fluence(kinetic_energy_mev, event: str):
    """N(>E) [cm^-2] for a named event in SPE_BAND_EVENTS (sum of its components)."""
    R = proton_rigidity_gv_from_mev(kinetic_energy_mev)
    return sum(band_integral_fluence(R, *c) for c in SPE_BAND_EVENTS[event]["components"])


def spe_event_differential_fluence(kinetic_energy_mev, event: str):
    """dN/dE [cm^-2 MeV^-1] for a named event: -dJ/dR * dR/dE, dR/dE = (E + E0) / (1000 sqrt(E (E + 2 E0))) GV/MeV."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    R = proton_rigidity_gv_from_mev(E)
    dR_dE = (E + PROTON_REST_MEV) / (1000.0 * np.sqrt(E * (E + 2 * PROTON_REST_MEV)))
    return sum(band_differential_fluence_per_gv(R, *c) for c in SPE_BAND_EVENTS[event]["components"]) * dR_dE


def spe_differential_fluence(kinetic_energy_mev, spectrum: str = "king1972", **kw):
    """Dispatcher: 'king1972', 'exp_rigidity' (kwargs j0_per_cm2, r0_mv) or any key of SPE_BAND_EVENTS."""
    if spectrum == "king1972":
        return spe_king1972_differential_fluence(kinetic_energy_mev)
    if spectrum == "exp_rigidity":
        return spe_exponential_rigidity_fluence(kinetic_energy_mev, **kw)
    if spectrum in SPE_BAND_EVENTS:
        return spe_event_differential_fluence(kinetic_energy_mev, spectrum)
    raise ValueError(f"unknown SPE spectrum {spectrum!r}; choose king1972, exp_rigidity or one of {sorted(SPE_BAND_EVENTS)}")


def spe_dose_weight(kinetic_energy_mev):
    """LET x Q(L) of a proton at the given energy (thin-target dose-equivalent proxy per particle)."""
    L = let_water_kev_per_um(np.asarray(kinetic_energy_mev, dtype=float) / 1000.0, 1, 1)
    return L * icrp60_quality_factor(L)


def spe_dose_weight_at_depth(kinetic_energy_mev, tissue_depth_g_cm2: float = 0.0, layer_g_cm2: float = 1.0,
                             skin_layer_g_cm2: float = 0.1, n_sub: int = 10):
    """Dose-equivalent proxy per proton at a tissue depth: the energy a proton deposits in a layer of
    water behind `tissue_depth_g_cm2` of water, times Q(L) of its mean LET in that layer; 0 if it
    never reaches the depth.  depth 0 = skin proxy (layer `skin_layer_g_cm2` = 1 mm at the surface),
    depth 5 = BFO-depth proxy (layer `layer_g_cm2` = 1 cm).  The deposit in a finite layer, rather
    than the point LET, keeps the weight bounded and continuous for protons that stop inside or just
    beyond the layer (the point LET diverges there and produced spurious spikes in slab curves);
    for fast protons the deposit is LET x layer, so the proxies scale like the thin-target GCR proxy.
    The layer is split into `n_sub` sub-layers so that Q(L) follows the rising LET of a stopping
    proton (v0.7.0); with n_sub = 1 the v0.6.0 single-layer weight is recovered."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    from simulation import passive          # local import: passive imports gcr
    if tissue_depth_g_cm2 <= 0.0:
        E_d, layer = E, skin_layer_g_cm2
    else:
        E_d, layer = passive.energy_after_slab(E, tissue_depth_g_cm2, "water"), layer_g_cm2
    alive = E_d > 0.0
    E_cur = np.where(alive, E_d, 1.0)
    weighted = np.zeros_like(E_cur)
    sub = layer / n_sub
    for _ in range(n_sub):                                           # Q(L) per sub-layer: the Bragg-peak end
        E_next = passive.energy_after_slab(E_cur, sub, "water")       # of a stopping proton gets its own Q
        deposit = E_cur - E_next                                     # MeV left in the sub-layer
        path = np.where(E_next > 0.0, sub, passive.csda_range(E_cur, "water"))
        mean_let = deposit / np.maximum(path, 1e-12) * 0.1          # MeV cm2/g -> keV/um in water
        weighted = weighted + deposit * icrp60_quality_factor(mean_let)
        E_cur = E_next
    return np.where(alive, weighted, 0.0)


GY_PER_MEV_PER_G = 1.602176634e-10          # 1 MeV/g = 1.602e-10 Gy


def spe_absorbed_weight_at_depth(kinetic_energy_mev, tissue_depth_g_cm2: float = 0.0, layer_g_cm2: float = 1.0,
                                 skin_layer_g_cm2: float = 0.1):
    """Energy [MeV] a proton deposits in the water layer behind `tissue_depth_g_cm2` (no quality factor)."""
    from simulation import passive
    E = np.asarray(kinetic_energy_mev, dtype=float)
    layer = skin_layer_g_cm2 if tissue_depth_g_cm2 <= 0.0 else layer_g_cm2
    E_d = E if tissue_depth_g_cm2 <= 0.0 else passive.energy_after_slab(E, tissue_depth_g_cm2, "water")
    alive = E_d > 0.0
    E_safe = np.where(alive, E_d, 1.0)
    return np.where(alive, E_safe - passive.energy_after_slab(E_safe, layer, "water"), 0.0)


def spe_dose_equivalent_sv(kinetic_energy_mev, differential_fluence, tissue_depth_g_cm2: float = 0.0,
                           layer_g_cm2: float = 1.0, skin_layer_g_cm2: float = 0.1,
                           quality_factor: bool = True) -> float:
    """Absolute dose equivalent [Sv] (or absorbed dose [Gy] with quality_factor=False) deposited by
    a proton fluence spectrum dN/dE [cm^-2 MeV^-1] in the water layer behind `tissue_depth_g_cm2` of
    water, averaged over the layer.  Straight-ahead, isotropic-shell equivalent: for a detector at
    the centre of a spherical shell every ray crosses the same areal density, so this equals the
    normal-incidence slab result used by 1-D transport codes.  Primaries only: no nuclear removal
    (see simulation.nuclear) and no secondaries (simulation.secondaries)."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    J = np.asarray(differential_fluence, dtype=float)
    layer = skin_layer_g_cm2 if tissue_depth_g_cm2 <= 0.0 else layer_g_cm2
    if quality_factor:
        w = spe_dose_weight_at_depth(E, tissue_depth_g_cm2, layer_g_cm2, skin_layer_g_cm2)
    else:
        w = spe_absorbed_weight_at_depth(E, tissue_depth_g_cm2, layer_g_cm2, skin_layer_g_cm2)
    return float(np.trapezoid(J * w, E) / layer * GY_PER_MEV_PER_G)


# ---------------------------------------------------------------------------
# Badhwar-O'Neill 2020 LIS shapes (Z = 1-28) with force-field modulation
# ---------------------------------------------------------------------------
# (j0, gamma, delta) of f_LIS = j0 beta^delta (T + m)^-gamma, NASA/TP-2019-220419 Table B1, copied in
# docs/literature/gcr_bon_model.md section 3a.  The printed j0 does NOT reproduce the stated units
# (off by a species-dependent 1.4-2.4e4, section 2c), so only (gamma, delta) are used, with T and m in
# GeV, and each species is normalised to a measured flux (BON_ANCHORS).  Nothing in BON's own
# Fokker-Planck modulation is reproduced; the heliospheric transport is the force-field closed form.
BON2020_LIS = {
    1: (9.35958e-4, 2.80583, 2.12), 2: (5.31867e-5, 2.78079, -2.04), 3: (1.60292e-7, 3.11530, 1.86), 4: (9.40500e-8, 3.04829, 1.95),
    5: (2.19596e-7, 3.05504, 0.78), 6: (1.65248e-6, 2.72725, -1.40), 7: (3.15343e-7, 2.89393, -1.66), 8: (1.78878e-6, 2.69771, -1.95),
    9: (1.89162e-8, 3.02882, 0.26), 10: (2.47948e-7, 2.73606, -1.25), 11: (4.00947e-8, 2.78163, -1.95), 12: (2.86573e-7, 2.74120, -1.57),
    13: (4.88895e-8, 2.79137, -1.20), 14: (2.71499e-7, 2.65875, -1.80), 15: (7.00114e-9, 3.07083, 1.76), 16: (5.86173e-8, 2.70070, -1.74),
    17: (6.09709e-9, 3.10022, 0.78), 18: (1.32512e-8, 3.00133, 2.75), 19: (8.60410e-9, 3.06630, 0.29), 20: (3.14380e-8, 2.73290, -1.88),
    21: (4.02263e-9, 3.05437, -1.18), 22: (1.26982e-8, 3.03093, -1.10), 23: (6.53956e-9, 3.01542, -1.39), 24: (1.69119e-8, 2.91752, -1.21),
    25: (1.39910e-8, 2.79527, -0.88), 26: (1.91393e-7, 2.61473, -2.68), 27: (9.70709e-10, 2.65139, -2.98), 28: (1.18883e-8, 2.53385, -3.71),
}
# mass number of the dominant isotope, used for rigidity and beta
MASS_NUMBER = {1: 1, 2: 4, 3: 7, 4: 9, 5: 11, 6: 12, 7: 14, 8: 16, 9: 19, 10: 20, 11: 23, 12: 24, 13: 27, 14: 28, 15: 31, 16: 32,
               17: 35, 18: 40, 19: 39, 20: 40, 21: 45, 22: 48, 23: 51, 24: 52, 25: 55, 26: 56, 27: 59, 28: 58}
ELEMENT = {1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 10: "Ne", 11: "Na", 12: "Mg", 13: "Al", 14: "Si",
           15: "P", 16: "S", 17: "Cl", 18: "Ar", 19: "K", 20: "Ca", 21: "Sc", 22: "Ti", 23: "V", 24: "Cr", 25: "Mn", 26: "Fe", 27: "Co", 28: "Ni"}
# AMS-02 differential fluxes per (m^2 sr s GeV/n) near 10 GeV/n, 2011/05-2018/05 (Fe to 2019/10), CRDB
# conversion of the published per-GV tables (gcr_bon_model.md section 5a).  At 10 GeV/n the modulation
# correction is < 5 %, so the anchor fixes the LIS normalisation almost independently of phi.
BON_ANCHORS = {1: (9.644, 21.64), 2: (10.07, 1.231), 6: (10.07, 0.03854), 8: (10.08, 0.03892), 26: (10.13, 0.004241)}
# EFFECTIVE force-field potentials for the BON2020 LIS shapes, fitted by us to the measured low-energy
# fluxes of each period (docs/literature/gcr_bon_model.md section 5; fit table in docs/physics.md 7.6):
# medians over the ACE/CRIS C, O, Si, Mg, Fe points at 0.12-0.46 GeV/n (Lave et al. 2013) for the three
# ACE periods, and over the AMS-02 He/C/O points at 1 GeV/n for the anchor period.  They are NOT
# Usoskin-scale potentials (the BON LIS shapes were fitted with a Fokker-Planck transport, so the
# same phi does not transfer); protons at 1 GeV want a value ~0.15 GV lower (see bon_validation_table).
SOLAR_EPOCHS_PHI_GV = {"min_2009": 0.45, "min_1997": 0.55, "max_2001": 1.10, "ams02_2011_2018": 0.65}
BON_ANCHOR_PHI_GV = SOLAR_EPOCHS_PHI_GV["ams02_2011_2018"]


def bon_lis_shape(kinetic_energy_per_nucleon_gev, Z: int):
    """Unnormalised BON2020 LIS shape beta^delta (T + m)^-gamma with T, m in GeV (per nucleon)."""
    _, g, d = BON2020_LIS[Z]
    T = np.asarray(kinetic_energy_per_nucleon_gev, dtype=float)
    A = MASS_NUMBER[Z]
    beta = beta_from_kinetic_per_nucleon(T, A)
    return beta**d * (T + E0_GEV) ** -g


def _force_field(lis, T, Z, A, phi_gv):
    E0 = E0_GEV if A == 1 else NUCLEON_REST_GEV
    Phi = (Z / A) * phi_gv
    return lis(T + Phi) * T * (T + 2 * E0) / ((T + Phi) * (T + Phi + 2 * E0))


_BON_NORM: dict[int, float] = {}


def _bon_normalisation(Z: int) -> float:
    """Multiplier of bon_lis_shape so that the force-field flux at BON_ANCHOR_PHI_GV matches the AMS-02
    anchor; species without an anchor get the printed j0 times the anchor species' (measured / printed)
    factor interpolated linearly in Z between the neighbouring anchors (an inference, +-30 %)."""
    if not _BON_NORM:
        factor = {}
        for z, (T_a, J_a) in BON_ANCHORS.items():
            model = _force_field(lambda t: bon_lis_shape(t, z), np.array([T_a]), z, MASS_NUMBER[z], BON_ANCHOR_PHI_GV)[0]
            _BON_NORM[z] = J_a / model
            factor[z] = _BON_NORM[z] / BON2020_LIS[z][0]
        zs = np.array(sorted(factor))
        fs = np.array([factor[z] for z in zs])
        for z in BON2020_LIS:
            if z not in _BON_NORM:
                _BON_NORM[z] = BON2020_LIS[z][0] * float(np.interp(z, zs, fs))
    return _BON_NORM[Z]


def bon_species_flux(kinetic_energy_per_nucleon_gev, Z: int, phi_gv: float = 0.45):
    """Force-field modulated flux of element Z per (m^2 s sr GeV/n), BON2020 LIS shape, AMS-02 normalised."""
    T = np.asarray(kinetic_energy_per_nucleon_gev, dtype=float)
    return _bon_normalisation(Z) * _force_field(lambda t: bon_lis_shape(t, Z), T, Z, MASS_NUMBER[Z], phi_gv)


def bon_validation_table() -> list[dict]:
    """Model vs. measured fluxes from docs/literature/gcr_bon_model.md section 5 that are NOT the
    anchors, in particles/(m^2 sr s GeV/n).  ACE/CRIS values are Lave et al. (2013) Tables 4-6 in
    1e-9 (cm^2 s sr MeV/n)^-1 converted with 1e-9 cm^-2 MeV^-1 = 1e-2 m^-2 GeV^-1 (the literature file's
    own conversion line is off by 1e3 and is superseded here).  Epochs use SOLAR_EPOCHS_PHI_GV."""
    rows = [
        ("AMS-02 2011-18", 1, 0.9225, 817.0, "ams02_2011_2018"), ("AMS-02 2011-18", 2, 1.033, 88.37, "ams02_2011_2018"),
        ("AMS-02 2011-18", 6, 1.034, 2.446, "ams02_2011_2018"), ("AMS-02 2011-18", 8, 1.034, 2.298, "ams02_2011_2018"),
        ("AMS-02 2011-19", 26, 1.075, 0.1599, "ams02_2011_2018"),
        ("ACE/CRIS 2009-10", 6, 0.1173, 8.881, "min_2009"), ("ACE/CRIS 2009-10", 8, 0.1384, 9.205, "min_2009"),
        ("ACE/CRIS 2009-10", 8, 0.2308, 9.240, "min_2009"), ("ACE/CRIS 2009-10", 12, 0.1734, 1.852, "min_2009"),
        ("ACE/CRIS 2009-10", 14, 0.1911, 1.372, "min_2009"), ("ACE/CRIS 2009-10", 26, 0.1504, 0.877, "min_2009"),
        ("ACE/CRIS 2009-10", 26, 0.2650, 0.924, "min_2009"), ("ACE/CRIS 2009-10", 26, 0.4559, 0.701, "min_2009"),
        ("ACE/CRIS 1997-98", 6, 0.1173, 7.109, "min_1997"), ("ACE/CRIS 1997-98", 8, 0.1384, 7.457, "min_1997"),
        ("ACE/CRIS 1997-98", 8, 0.2308, 7.544, "min_1997"), ("ACE/CRIS 1997-98", 26, 0.1504, 0.716, "min_1997"),
        ("ACE/CRIS 1997-98", 26, 0.2650, 0.762, "min_1997"), ("ACE/CRIS 1997-98", 26, 0.4559, 0.592, "min_1997"),
        ("ACE/CRIS 2001-03", 8, 0.1384, 1.803, "max_2001"), ("ACE/CRIS 2001-03", 8, 0.2308, 2.205, "max_2001"),
        ("ACE/CRIS 2001-03", 26, 0.1504, 0.212, "max_2001"), ("ACE/CRIS 2001-03", 26, 0.2650, 0.267, "max_2001"),
        ("ACE/CRIS 2001-03", 26, 0.4559, 0.282, "max_2001"),
        ("BESS 1997", 1, 0.926, 1200.0, "min_1997"), ("BESS 1997", 2, 0.926, 123.0, "min_1997"),
    ]
    out = []
    for src, Z, T, J, epoch in rows:
        m = float(bon_species_flux(T, Z, SOLAR_EPOCHS_PHI_GV[epoch]))
        out.append({"source": src, "Z": Z, "element": ELEMENT[Z], "T_gev_n": T, "measured": J, "model": m, "ratio": m / J, "epoch": epoch})
    return out


def _species_za(species: str):
    if species in SPECIES:
        return SPECIES[species][0], SPECIES[species][1]
    Z = next(z for z, name in ELEMENT.items() if name == species)
    return Z, MASS_NUMBER[Z]


ALL_ELEMENTS = tuple(ELEMENT[z] for z in range(1, 29))
