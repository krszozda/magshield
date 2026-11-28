"""Secondary-neutron dose proxy for (a) a passive shell and (b) the coil pack of an active shield.

Scope and honesty
-----------------
* This is an ORDER-OF-MAGNITUDE source-term model, not transport: neutrons are produced where the
  primaries make inelastic collisions, fly in straight lines, are not attenuated or moderated on
  the way, and deposit dose through a fluence-to-dose-equivalent coefficient.  It exists to answer
  one question: can the secondaries change the ordering "passive polyethylene vs magnet" found in
  experiment 10, and does interception by the coil pack deserve the shielding credit it gets in
  the absorbing-conductor runs.
* Yields are published thick-target neutron yields per incident particle (docs/literature/
  secondary_neutron_yields.md).  For a slab thinner than the range the yield is obtained from the
  thick-target curve by the exact identity Y_thick(E0) = Y_slab(E0, t) + P_survive(t) Y_thick(E(t)),
  so no per-collision multiplicity has to be assumed.
* Angular distribution: isotropic emission is the default; a forward-peaked bracket uses the 0-degree
  differential yield when the literature file provides it.
* Dose coefficients: ambient dose equivalent per unit fluence H*(10)/Phi (ICRP 74) at a
  representative neutron energy; the evaporation (~2 MeV) and cascade (~20-50 MeV) values bracket
  the answer and both are reported.
"""

from __future__ import annotations

import numpy as np

from simulation import nuclear, passive

# Thick-target neutron yields, neutrons per incident proton (all neutron energies, 4 pi), stopping
# target: the Tesch (1985) compilation as digitised from NCRP Report 144 Fig. 3.21 (docs/literature/
# secondary_neutron_yields.md section 1.1; +-15 % reading on top of the factor-of-two scatter NCRP
# assigns to the curves).  Below 150 MeV the end slope (~E^1.95) continues the E^2 law NCRP states for
# 50-500 MeV; above 5 GeV the end slope (~E^0.85) matches the PDG rule.  Anchors: Wallace & Sondhaus
# 1962 Al 450/600/850 MeV = 1.3/2.1/3.3 n/p; Lott et al. 1998 197 MeV p on stopping Pb = 1.45 n/p;
# Carpenter's formula 0.1 (A + 20)(E_GeV - 0.12) within ~20 % at 1 GeV.
_TESCH = {
    "carbon": [(150, 0.106), (200, 0.186), (300, 0.40), (500, 0.91), (700, 1.45), (1000, 2.2), (2000, 4.7), (3000, 7.2), (5000, 11.9)],
    "aluminium": [(150, 0.214), (200, 0.36), (300, 0.73), (500, 1.54), (700, 2.35), (1000, 3.6), (2000, 7.4), (3000, 11.1), (5000, 18.2)],
    "copper": [(150, 0.46), (200, 0.80), (300, 1.57), (500, 3.15), (700, 4.7), (1000, 7.1), (2000, 14.8), (3000, 22.3), (5000, 37.0)],
    "lead": [(150, 0.70), (200, 1.25), (300, 2.7), (500, 6.4), (700, 10.9), (1000, 17.9), (2000, 41.0), (3000, 64.0), (5000, 108.0)],
}
# Derived composites [D]: a proton stopping in CH2 meets 0.857 g of carbon per gram and stops in
# (Z/A)_C / (Z/A)_CH2 = 0.876 times the carbon range, so Y_PE ~ 0.75 Y_C; hydrogen adds nothing below
# the pion threshold.  Water: oxygen interpolated in ln A between C and Al (x1.26) times the oxygen
# mass fraction and range ratio (0.889 x 0.90) ~ 1.0 Y_C.  Iron shares the Cu-Fe curve.
THICK_TARGET_YIELD = {
    **_TESCH, "iron": _TESCH["copper"],
    "polyethylene": [(E, 0.75 * y) for E, y in _TESCH["carbon"]],
    "water": [(E, 1.0 * y) for E, y in _TESCH["carbon"]],
}
# Neutron fluence-to-dose conversion: ambient dose equivalent H*(10)/Phi [pSv cm^2] vs E_n [MeV],
# ICRP 74 / ICRU 57 on the IAEA TRS-403 grid (secondary_neutron_yields.md section 3; the exact ICRP 74
# points 425 at 1.2 MeV, 416 at 2.5, 405 at 5.0, 536 at 14.8, 584 at 19 MeV agree within 3 %).  H*(10) is
# a Q(L)-based quantity like our proton weight LET x Q(L); ICRP 116 effective-dose coefficients (AP
# 301-500, ISO 137-426 pSv cm^2 over 1-200 MeV) are listed in the literature file as the alternative.
NEUTRON_DOSE_COEFFICIENT = np.array([[1.0, 427.0], [2.0, 413.0], [5.0, 401.0], [10.0, 491.0], [15.8, 596.0], [25.1, 400.0],
                                     [39.8, 399.0], [63.0, 320.0], [100.0, 259.0], [158.0, 259.0]])


def kurosawa_heavy_ion_yield(energy_mev_per_n, Z_p: int, A_p: int, target: str = "copper"):
    """Kurosawa et al. (PRC 62, 044615) thick-target neutron yield of a heavy ion (> 5 MeV, 0-90 deg),
    Y = 1.5e-6 / N_T^(1/3) E^2 (A_P^(1/3) + A_T^(1/3))^2 N_P A_P / Z_P^2 with E in MeV/n.  Absolute level
    uncertain by ~x2 (secondary_neutron_yields.md section 2.2); stopping-length for the primary ion only."""
    Z_t, A_t = {"carbon": (6, 12), "aluminium": (13, 27), "copper": (29, 64), "iron": (26, 56), "lead": (82, 208),
                "polyethylene": (6, 12), "water": (8, 16)}[target]
    E = np.asarray(energy_mev_per_n, dtype=float)
    N_t, N_p = A_t - Z_t, A_p - Z_p
    return 1.5e-6 / N_t ** (1 / 3) * E**2 * (A_p ** (1 / 3) + A_t ** (1 / 3)) ** 2 * N_p * A_p / Z_p**2


def ion_neutron_yield_bracket(energy_mev_per_n, Z_p: int, A_p: int, target: str = "copper"):
    """(low, high) neutrons per ion stopped in a pack thick for the fragments too: low = Kurosawa
    (primary-ion stopping length, > 5 MeV, forward hemisphere), high = A_P x Y_proton(E/n) (every nucleon
    behaves like a stopped proton).  For protons both ends are the Tesch curve."""
    E = np.asarray(energy_mev_per_n, dtype=float)
    y_p = thick_target_yield(E, target)
    if Z_p == 1:
        return y_p, y_p
    # Kurosawa's E^2 law was fitted at 100-800 MeV/n; above that the yield is continued with the
    # energy dependence of the proton thick-target curve (E^0.85 asymptotically), never above the high end.
    E_k = np.minimum(E, KUROSAWA_MAX_MEV_PER_N)
    low = kurosawa_heavy_ion_yield(E_k, Z_p, A_p, target) * y_p / thick_target_yield(E_k, target)
    high = A_p * y_p
    return np.minimum(low, high), high


KUROSAWA_MAX_MEV_PER_N = 800.0


def thick_target_yield(kinetic_energy_mev, material: str):
    """Neutrons per incident proton for a stopping-length target, log-log interpolated in the
    tabulated range and extrapolated with the end slopes."""
    tab = np.asarray(THICK_TARGET_YIELD[material], dtype=float)
    E = np.asarray(kinetic_energy_mev, dtype=float)
    logE, logY = np.log(tab[:, 0]), np.log(tab[:, 1])
    out = np.interp(np.log(np.maximum(E, 1e-3)), logE, logY)
    lo = np.log(np.maximum(E, 1e-3)) < logE[0]
    hi = np.log(E) > logE[-1]
    slope_lo = (logY[1] - logY[0]) / (logE[1] - logE[0])
    slope_hi = (logY[-1] - logY[-2]) / (logE[-1] - logE[-2])
    out = np.where(lo, logY[0] + slope_lo * (np.log(np.maximum(E, 1e-3)) - logE[0]), out)
    out = np.where(hi, logY[-1] + slope_hi * (np.log(E) - logE[-1]), out)
    return np.exp(out)


def slab_neutron_yield(kinetic_energy_mev, thickness_g_cm2: float, material: str):
    """Neutrons per incident proton produced in a slab: Y_thick(E0) - P(t) Y_thick(E(t)), zero when
    the slab is thicker than the range only in the sense that the second term vanishes (E(t) = 0)."""
    E0 = np.atleast_1d(np.asarray(kinetic_energy_mev, dtype=float))
    E_out = passive.energy_after_slab(E0, thickness_g_cm2, material)
    P = nuclear.survival_through_slab(E0, thickness_g_cm2, material)
    y_rest = np.where(E_out > 0.0, thick_target_yield(np.maximum(E_out, 1e-3), material), 0.0)
    return np.maximum(thick_target_yield(E0, material) - P * y_rest, 0.0)


def shell_center_fluence_factor(forward_peaking: float = 1.0) -> float:
    """Neutron fluence at the centre of a closed shell per neutron emitted per cm^2 of shell.
    For isotropic emission the factor is exactly 1 (every surface element contributes
    S dA / (4 pi r^2) and the shell area is 4 pi r^2, independent of r).  `forward_peaking` =
    4 pi f(0) is the ratio of the inward-normal differential yield to the isotropic one."""
    return float(forward_peaking)


def view_fraction(distance_m, habitat_radius_m: float):
    """Fraction of isotropically emitted neutrons from a point at `distance_m` from the habitat
    centre that enter the habitat sphere: (1 - sqrt(1 - (r/d)^2)) / 2 (= 1/2 on the surface)."""
    d = np.asarray(distance_m, dtype=float)
    ratio = np.clip(habitat_radius_m / np.maximum(d, habitat_radius_m), 0.0, 1.0)
    return 0.5 * (1.0 - np.sqrt(1.0 - ratio**2))


def dose_coefficient_psv_cm2(neutron_energy_mev):
    tab = NEUTRON_DOSE_COEFFICIENT
    return np.interp(np.log(np.asarray(neutron_energy_mev, dtype=float)), np.log(tab[:, 0]), tab[:, 1])


def shell_secondary_dose_sv(kinetic_energy_mev, differential_fluence, thickness_g_cm2: float, material: str,
                            neutron_energy_mev: float = 2.0, forward_peaking: float = 1.0) -> dict:
    """Secondary-neutron dose equivalent [Sv] at the centre of a spherical shell exposed to an
    isotropic proton fluence dN/dE [cm^-2 MeV^-1] (the fluence through a plane at the shell).
    Neutrons produced per cm^2 of shell = integral J(E) Y_slab(E, t) dE; fluence at the centre =
    that times `shell_center_fluence_factor`; dose = fluence x H*(10)/Phi at `neutron_energy_mev`."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    J = np.asarray(differential_fluence, dtype=float)
    y = slab_neutron_yield(E, thickness_g_cm2, material)
    neutrons_per_cm2 = float(np.trapezoid(J * y, E))
    fluence = neutrons_per_cm2 * shell_center_fluence_factor(forward_peaking)
    h = float(dose_coefficient_psv_cm2(neutron_energy_mev)) * 1e-12
    return {"neutrons_per_cm2": neutrons_per_cm2, "neutron_fluence_center_cm2": fluence,
            "neutron_energy_mev": neutron_energy_mev, "dose_coefficient_psv_cm2": h * 1e12,
            "dose_equivalent_sv": fluence * h}


# ----------------------------------------------------------------------------------------------
# Coil pack as a thick target
# ----------------------------------------------------------------------------------------------

def proton_dose_coefficient_psv_cm2(kinetic_energy_mev):
    """Dose equivalent per unit proton fluence in the thin-target sense: LET(water) x Q(L) x 1.602e-10
    Gy per (MeV/g), in pSv cm^2 - the same weight the GCR dose proxy uses, in absolute units."""
    from simulation import gcr
    E = np.asarray(kinetic_energy_mev, dtype=float)
    L = gcr.let_water_kev_per_um(E / 1000.0, 1, 1)                  # keV/um = 10 MeV cm2/g
    return L * 10.0 * gcr.icrp60_quality_factor(L) * gcr.GY_PER_MEV_PER_G * 1e12


def coil_pack_neutron_return(result, habitat_radius_m: float, kinetic_energy_mev: float, material: str = "copper",
                             neutron_energy_mev: float = 2.0) -> dict:
    """For one Störmer run (`result` = stormer.TransmissionResult with end_points): the fraction of the
    habitat's phase-space measure intercepted by the coil pack, and per intercepted proton the
    expected number of neutrons that re-enter the habitat (thick-target yield at the proton energy
    times the solid-angle fraction of the habitat seen from the hit point, isotropic emission).

    The neutron fluence inside the habitat relative to the proton fluence the interception removed
    is the same ratio (both are 4 N / A for a convex body), so
        secondary_dose / removed_dose = neutrons_returned x h_n / h_p
    with h_n, h_p the fluence-to-dose-equivalent coefficients.  `credit_after_secondaries` is
    1 - that ratio: 1 means interception is free shielding, 0 means it is neutral, < 0 a net source."""
    st = np.asarray(result.statuses)
    hit = st == "coil_hit"
    n_hit = int(hit.sum())
    out = {"rigidity_tm": result.rigidity_tm, "kinetic_energy_mev": kinetic_energy_mev, "n_samples": int(len(st)),
           "intercepted_fraction": n_hit / len(st), "material": material, "neutron_energy_mev": neutron_energy_mev}
    if n_hit == 0 or result.end_points is None:
        out.update({"mean_hit_distance_m": float("nan"), "mean_view_fraction": float("nan"), "neutrons_returned_per_proton": 0.0,
                    "dose_ratio_secondary_to_removed": 0.0, "credit_after_secondaries": 1.0})
        return out
    d = np.linalg.norm(result.end_points[hit], axis=1)
    v = view_fraction(d, habitat_radius_m)
    y = float(thick_target_yield(kinetic_energy_mev, material))
    returned = y * float(v.mean())
    h_n = float(dose_coefficient_psv_cm2(neutron_energy_mev))
    h_p = float(proton_dose_coefficient_psv_cm2(kinetic_energy_mev))
    ratio = returned * h_n / h_p
    out.update({"mean_hit_distance_m": float(d.mean()), "mean_view_fraction": float(v.mean()), "thick_target_yield": y,
                "neutrons_returned_per_proton": returned, "h_neutron_psv_cm2": h_n, "h_proton_psv_cm2": h_p,
                "dose_ratio_secondary_to_removed": ratio, "credit_after_secondaries": 1.0 - ratio})
    return out
