"""Experiment 11: material response - nuclear removal, secondary neutrons, transport-code benchmarks.

Three questions, in the order they matter for the shelter verdict of experiment 10:
1. Do our primary-only absolute doses behind polyethylene and aluminium agree with published
   HZETRN/Geant4 results for the same events (docs/literature/transport_benchmarks.md)?  The ratio
   model/benchmark, per depth, is the honest measure of what the straight-ahead Bethe model misses.
2. How much do nuclear removal (helps the shell) and secondary neutrons (hurt it) move the
   polyethylene cost of 25/50/90 % BFO-dose reduction?
3. Is interception by the coil pack free shielding?  Per intercepted proton the pack is a thick
   target; the neutrons it sends back into the habitat are compared with the dose the intercepted
   proton would have delivered.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from simulation import gcr, passive, secondaries as sec


@dataclass
class MaterialResponseConfig:
    events: tuple = ("aug1972", "oct1989")
    materials: tuple = ("polyethylene", "aluminium")
    thicknesses_g_cm2: tuple = (0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0)
    tissue_depths_g_cm2: tuple = (0.0, 5.0)
    neutron_energies_mev: tuple = (2.0, 20.0)         # evaporation / cascade bracket for the dose coefficient
    habitat_radii_m: tuple = (1.0, 2.0, 3.0, 4.0)
    reduction_targets: tuple = (0.25, 0.5, 0.9)
    reference_event: str = "oct1989"
    reference_depth_g_cm2: float = 5.0
    coil_material: str = "copper"
    e_grid: np.ndarray = field(default_factory=lambda: np.logspace(1, 3, 3000))


@dataclass
class DoseDepthPoint:
    event: str
    material: str
    thickness_g_cm2: float
    tissue_depth_g_cm2: float
    unshielded_sv: float
    primary_sv: float                 # Bethe only (experiment-10 physics)
    primary_nuclear_sv: float         # with inelastic removal
    secondary_sv: dict                # {neutron_energy_mev: Sv}
    neutrons_per_cm2: float
    primary_gy: float = float("nan")          # absorbed dose, Bethe only
    primary_nuclear_gy: float = float("nan")  # absorbed dose with inelastic removal

    def total_sv(self, neutron_energy_mev: float) -> float:
        return self.primary_nuclear_sv + self.secondary_sv[neutron_energy_mev]


@dataclass
class MaterialResponseResult:
    config: MaterialResponseConfig
    dose_depth: list[DoseDepthPoint]
    benchmarks: list[dict]            # model vs literature rows
    passive_cost: list[dict]          # equal-reduction masses with/without nuclear physics
    coil_pack: list[dict]             # per geometry: interception credit after secondaries

    def event_label(self, event: str) -> str:
        if event == "king1972":
            return "Aug 1972, King (1974) exponential fit"
        return gcr.SPE_BAND_EVENTS.get(event, {}).get("label", event)

    def series(self, event, material, depth):
        return sorted((p for p in self.dose_depth if p.event == event and p.material == material and p.tissue_depth_g_cm2 == depth),
                      key=lambda p: p.thickness_g_cm2)


def dose_depth_point(E, J, event, material, t, depth, neutron_energies) -> DoseDepthPoint:
    a = passive.slab_transmission(E, J, t, material, depth, nuclear=False)
    b = passive.slab_transmission(E, J, t, material, depth, nuclear=True)
    secondary, n_cm2 = {}, 0.0
    for En in neutron_energies:
        r = sec.shell_secondary_dose_sv(E, J, t, material, neutron_energy_mev=En)
        secondary[En] = r["dose_equivalent_sv"]
        n_cm2 = r["neutrons_per_cm2"]
    return DoseDepthPoint(event, material, float(t), float(depth), a["dose_equivalent_unshielded_sv"], a["dose_equivalent_sv"],
                          b["dose_equivalent_sv"], secondary, n_cm2, a["absorbed_dose_gy"], b["absorbed_dose_gy"])


def run_material_response(cfg: MaterialResponseConfig | None = None, shelter=None, progress=None) -> MaterialResponseResult:
    from simulation import benchmarks as bm
    cfg = cfg or MaterialResponseConfig()
    E = cfg.e_grid
    # 1. dose-depth curves
    points = []
    for ev in cfg.events:
        J = gcr.spe_differential_fluence(E, ev)
        for mat in cfg.materials:
            for d in cfg.tissue_depths_g_cm2:
                points.append(dose_depth_point(E, J, ev, mat, 0.0, d, cfg.neutron_energies_mev))
                for t in cfg.thicknesses_g_cm2:
                    points.append(dose_depth_point(E, J, ev, mat, t, d, cfg.neutron_energies_mev))
        if progress:
            progress(("dose_depth", ev))
    # 2. benchmark comparison: (a) slab/5-cm series (same geometry as the proxy): absolute levels;
    #    (b) phantom series: depth dependence relative to the 5 g/cm2 point of each series
    rows = []
    for b in bm.slab_series():
        J = gcr.spe_differential_fluence(E, b["event"])
        p = dose_depth_point(E, J, b["event"], b["material"], b["thickness_g_cm2"], b["tissue_depth_g_cm2"], cfg.neutron_energies_mev)
        rows.append({**b, "kind": "slab_level", "model_primary_gy": p.primary_gy, "model_primary_nuclear_gy": p.primary_nuclear_gy,
                     "model_primary_sv": p.primary_sv, "model_total_sv": {En: p.total_sv(En) for En in cfg.neutron_energies_mev},
                     "ratio_dose_primary": p.primary_gy / b["value_gy"], "ratio_dose_nuclear": p.primary_nuclear_gy / b["value_gy"],
                     "ratio_h_total_vs_protons": {En: p.total_sv(En) / b["protons_h_sv"] for En in cfg.neutron_energies_mev},
                     "ratio_h_total_vs_total": {En: p.total_sv(En) / b["total_h_sv"] for En in cfg.neutron_energies_mev}})
    for b in bm.phantom_series():
        J = gcr.spe_differential_fluence(E, b["event"])
        ts = b["thickness_g_cm2"]
        i5 = ts.index(5.0)
        pts = [dose_depth_point(E, J, b["event"], b["material"], t, 5.0, cfg.neutron_energies_mev) for t in ts]
        rows.append({"kind": "phantom_shape", "event": b["event"], "material": b["material"], "geometry": b["geometry"], "source": b["source"],
                     "thickness_g_cm2": ts, "bench_bfo_gy": b["bfo_gy"], "bench_rel_to_5": [v / b["bfo_gy"][i5] for v in b["bfo_gy"]],
                     "model_primary_rel_to_5": [p.primary_gy / pts[i5].primary_gy for p in pts],
                     "model_nuclear_rel_to_5": [p.primary_nuclear_gy / pts[i5].primary_nuclear_gy for p in pts],
                     "model_total_rel_to_5": {En: [p.total_sv(En) / pts[i5].total_sv(En) for p in pts] for En in cfg.neutron_energies_mev},
                     "model_bfo_gy_at_5": pts[i5].primary_gy, "bench_bfo_gy_at_5": b["bfo_gy"][i5]})
    # 3. passive cost with and without nuclear physics (reference event, BFO depth)
    cost = []
    ev, d = cfg.reference_event, cfg.reference_depth_g_cm2
    for mat in cfg.materials:
        ser = [p for p in points if p.event == ev and p.material == mat and p.tissue_depth_g_cm2 == d and p.thickness_g_cm2 > 0]
        ref = next(p for p in points if p.event == ev and p.material == mat and p.tissue_depth_g_cm2 == d and p.thickness_g_cm2 == 0)
        for s in cfg.habitat_radii_m:
            masses = [passive.shell_mass_kg(s, p.thickness_g_cm2, mat) for p in ser]
            for target in cfg.reduction_targets:
                row = {"material": mat, "habitat_radius_m": s, "target_reduction": target, "event": ev, "tissue_depth_g_cm2": d}
                row["mass_primary_kg"] = passive.mass_for_reduction(masses, [1 - p.primary_sv / ref.unshielded_sv for p in ser], target)
                row["mass_nuclear_kg"] = passive.mass_for_reduction(masses, [1 - p.primary_nuclear_sv / ref.unshielded_sv for p in ser], target)
                for En in cfg.neutron_energies_mev:
                    row[f"mass_total_{En:g}MeV_kg"] = passive.mass_for_reduction(masses, [1 - p.total_sv(En) / ref.unshielded_sv for p in ser], target)
                cost.append(row)
    # 4. coil pack: interception credit after secondaries, per geometry, on the experiment-10 curves
    coil = []
    if shelter is not None:
        for c in shelter.curves:
            if c.mode != "absorb" or c.coil_hit_distances is None:
                continue
            coil.append(coil_pack_analysis(c, shelter, cfg))
        if progress:
            progress(("coil_pack", len(coil)))
    return MaterialResponseResult(cfg, points, rows, cost, coil)


def coil_pack_analysis(curve, shelter, cfg: MaterialResponseConfig) -> dict:
    """Per reduced rigidity of the absorbing-conductor universal curve: intercepted fraction, mean hit
    distance, view fraction, neutrons returned per intercepted PROTON (Tesch yield for the coil material)
    and the interception credit 1 - returned x h_n / h_p for the two neutron-energy coefficients.
    Then the GCR dose-proxy weighting (reference current, Z = 1-28 BON2020 spectra, solar minimum 1997)
    of three transmission curves: absorbing, transparent, and absorbing + secondaries, the last with the
    low (Kurosawa) and high (A x proton yield) ion-yield brackets."""
    from simulation import constants as const, stormer
    r_p = shelter.config.design.protected_radius
    n = shelter.config.n_samples
    per_rho, f_c, v_mean = [], [], []
    for rho, n_hit, dist in zip(curve.rho_tm, curve.coil_hits, curve.coil_hit_distances):
        E_p = stormer.kinetic_energy_from_rigidity(float(rho), const.PROTON_MASS, const.ELEMENTARY_CHARGE)
        v = sec.view_fraction(dist, r_p) if len(dist) else np.array([])
        vm = float(v.mean()) if len(v) else 0.0
        y = float(sec.thick_target_yield(E_p, cfg.coil_material))
        returned = y * vm
        h_p = float(sec.proton_dose_coefficient_psv_cm2(E_p))
        entry = {"rho_tm": float(rho), "kinetic_energy_mev": E_p, "intercepted_fraction": float(n_hit) / n,
                 "mean_hit_distance_m": float(dist.mean()) if len(dist) else float("nan"), "mean_view_fraction": vm,
                 "thick_target_yield": y, "neutrons_returned_per_proton": returned, "h_proton_psv_cm2": h_p}
        for En in cfg.neutron_energies_mev:
            ratio = returned * float(sec.dose_coefficient_psv_cm2(En)) / h_p
            entry[f"dose_ratio_{En:g}MeV"] = ratio
            entry[f"credit_{En:g}MeV"] = 1.0 - ratio
        per_rho.append(entry)
        f_c.append(float(n_hit) / n)
        v_mean.append(vm)
    f_c, v_mean, rho = np.array(f_c), np.array(v_mean), np.array(curve.rho_tm)
    transparent = shelter.curve(curve.geometry, "transparent") if any(c.mode == "transparent" for c in shelter.curves) else None
    phi = gcr.SOLAR_EPOCHS_PHI_GV["min_1997"]
    T_gev = np.logspace(-2, 2, 1200)
    weighted = {"absorb": 0.0, "transparent": 0.0}
    for En in cfg.neutron_energies_mev:
        for mode in ("low", "high"):
            weighted[f"absorb_plus_secondaries_{En:g}MeV_{mode}"] = 0.0
    total = 0.0
    per_species = {}
    for Z in range(1, 29):
        A = gcr.MASS_NUMBER[Z]
        name = gcr.ELEMENT[Z]
        J = gcr.bon_species_flux(T_gev, Z, phi)
        L = gcr.let_water_kev_per_um(T_gev, Z, A)
        w = J * L * gcr.icrp60_quality_factor(L)
        Rs = gcr.species_rigidity_tm(T_gev, Z, A)
        logR = np.log(Rs)
        T_abs = np.interp(logR, np.log(rho), curve.transmission, left=curve.transmission[0], right=curve.transmission[-1])
        fc = np.interp(logR, np.log(rho), f_c, left=f_c[0], right=f_c[-1])
        vm = np.interp(logR, np.log(rho), v_mean, left=v_mean[0], right=v_mean[-1])
        tot = np.trapezoid(w, T_gev)
        total += tot
        per_species[name] = {"share": tot}
        weighted["absorb"] += np.trapezoid(w * T_abs, T_gev)
        if transparent is not None:
            T_tr = np.interp(logR, np.log(rho), transparent.transmission, left=transparent.transmission[0], right=transparent.transmission[-1])
            weighted["transparent"] += np.trapezoid(w * T_tr, T_gev)
        h_ion = L * 10.0 * gcr.icrp60_quality_factor(L) * gcr.GY_PER_MEV_PER_G * 1e12      # pSv cm^2 per ion
        y_lo, y_hi = sec.ion_neutron_yield_bracket(T_gev * 1000.0, Z, A, cfg.coil_material)
        for En in cfg.neutron_energies_mev:
            h_n = float(sec.dose_coefficient_psv_cm2(En))
            for mode, y in (("low", y_lo), ("high", y_hi)):
                T_eff = T_abs + fc * (y * vm * h_n / h_ion)
                weighted[f"absorb_plus_secondaries_{En:g}MeV_{mode}"] += np.trapezoid(w * T_eff, T_gev)
    for k in weighted:
        weighted[k] = float(weighted[k] / total)
    for name in per_species:
        per_species[name]["share"] = float(per_species[name]["share"] / total)
    return {"geometry": curve.geometry, "material": cfg.coil_material, "per_rho": per_rho, "gcr_dose_weighted": weighted,
            "gcr_phi_gv": phi, "gcr_species_shares": per_species}
