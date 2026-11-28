r"""Experiment 12: the crossover - at what habitat scale does an active shield beat passive mass?

Why the question is non-trivial
-------------------------------
For a static coil system scaled geometrically by s (all lengths, including the protected radius) with
currents scaled by k, the exact scaling law (docs/physics.md 7.5) gives a transmission curve
    T(R; s, k) = U(R / k)
that does NOT depend on s, a stored energy  E = k^2 s E_1  and fields ~ k / s.  Hence a fixed dose
reduction fixes k, and the magnet mass (any mass model proportional to E) grows LINEARLY with the
habitat radius, while a shell of fixed areal density grows QUADRATICALLY.  The two cross at
    s* = M_active(1 m) / M_passive(1 m)   [metres]
for every reduction target that both can reach.  Passive GCR shielding additionally has a FLOOR
(the aluminium dose minimum near 20-45 g/cm2, the polyethylene flattening) that no mass can beat,
whereas a field cutoff keeps rising with k; and an active design has a floor of its own from the
peak conductor field: B_peak = (k / s) B_1 <= B_max  =>  s >= s_min(k) = k B_1 / B_max.

Three estimates bracket the active GCR response at each k (all Z = 1-28, BON2020 LIS shapes,
solar minimum):
  proxy_absorb        1 - dose-weighted T with intercepted particles counted as removed
                      (an upper bound on the field benefit: no material, no fragmentation);
  proxy_secondaries   the same with the coil-pack neutrons returned to the habitat (v0.7.0 model,
                      low/high ion-yield brackets, 2 and 20 MeV coefficients);
  anchored            the HZETRN/Geant3 dose equivalent of MAARSS behind its 5.1 g/cm2 hull as a
                      function of a SHARP cutoff rigidity, evaluated at the equivalent sharp cutoff of
                      our geometry (the rigidity whose step response gives the same dose-weighted T).
The passive GCR response is NOT computed with our primary-only Bethe model (fragmentation and build-up
dominate); it is taken from published transport-code curves (simulation/benchmarks.py, GCR_DEPTH_CURVES).

Nothing here claims a design: it locates the scale at which the question "active or passive?" stops
having the obvious answer.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import time

import numpy as np

from simulation import benchmarks as bm, gcr, inductance as ind, passive, secondaries as sec

KG_PER_M2_PER_G_CM2 = 10.0


@dataclass
class CrossoverConfig:
    habitat_radii_m: tuple = (1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0)
    k_grid: tuple = tuple(np.logspace(-0.5, 2.5, 31))          # current scale relative to the 1e6 A reference (to ~40 T m)
    geometries: tuple = ("loop", "helmholtz", "toroid", "capped_toroid")
    reduction_targets: tuple = (0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.75, 0.9)
    materials: tuple = ("aluminium", "polyethylene")
    passive_quantity: str = "point_dose_equivalent"              # headline curves; every quantity in GCR_DEPTH_CURVES is costed
    gcr_epoch: str = "min_1997"
    neutron_energies_mev: tuple = (2.0, 20.0)
    coil_material: str = "copper"
    peak_field_limit_t: float = ind.CREDIBLE_PEAK_FIELD_T
    magnet_mass_classes: tuple = ("conventional_lts", "tfmc_class_hts", "best_design_hts")
    specific_strength_cfrp: float = 5.0e5
    virial_realism_factor: tuple = (3.0, 8.0)                   # built magnets weigh 3-8x the virial minimum
    anchors: tuple = ("maarss_cutoff_hzetrn", "sr2s_geant4_field_only", "hesse2025_vs_vessel")
    headline_estimate: dict = field(default_factory=lambda: {"coils": "anchored_maarss_cutoff_hzetrn", "toroid": "anchored_sr2s_geant4_field_only"})
    spe_event: str = "oct1989"
    spe_depth_g_cm2: float = 5.0
    # idealised spherical toroids (field only, Stormer-simulated): (shell thickness / habitat radius, polar opening deg)
    toroid_variants: tuple = ((1.0, 20.0), (0.5, 20.0), (2.0, 20.0), (1.0, 10.0), (1.0, 35.0))
    toroid_rho_grid_tm: tuple = tuple(np.logspace(-2, 0.7, 14))
    toroid_reference_ampere_turns: float = 1.0e6
    n_samples: int = 600
    seed: int = 0
    steps_per_period: int = 64
    max_steps: int = 20000
    t_gev: np.ndarray = field(default_factory=lambda: np.logspace(-2, 2, 1200))


def toroid_name(thickness_ratio: float, opening_deg: float) -> str:
    return f"sph_toroid_L{thickness_ratio:g}_open{opening_deg:g}"


class GcrWeights:
    """Per-species arrays of the dose proxy (BON2020, Z = 1-28) cached for repeated weighting."""

    def __init__(self, cfg: CrossoverConfig):
        self.T = cfg.t_gev
        phi = gcr.SOLAR_EPOCHS_PHI_GV[cfg.gcr_epoch]
        self.phi_gv = phi
        self.species = []
        total = 0.0
        for Z in range(1, 29):
            A = gcr.MASS_NUMBER[Z]
            J = gcr.bon_species_flux(self.T, Z, phi)
            L = gcr.let_water_kev_per_um(self.T, Z, A)
            Q = gcr.icrp60_quality_factor(L)
            w = J * L * Q
            Rs = gcr.species_rigidity_tm(self.T, Z, A)
            h_ion = L * 10.0 * Q * gcr.GY_PER_MEV_PER_G * 1e12                    # pSv cm^2 per ion
            y_lo, y_hi = sec.ion_neutron_yield_bracket(self.T * 1000.0, Z, A, cfg.coil_material)
            tot = float(np.trapezoid(w, self.T))
            total += tot
            self.species.append({"Z": Z, "A": A, "name": gcr.ELEMENT[Z], "w": w, "logR": np.log(Rs), "h_ion": h_ion,
                                 "y_lo": y_lo, "y_hi": y_hi, "share": tot})
        self.total = total
        for s in self.species:
            s["share"] /= total

    def weighted(self, log_rho, values, k: float, left=None, right=None) -> float:
        """Dose-weighted mean of a reduced-rigidity function `values(rho)` evaluated at R / k."""
        out = 0.0
        for s in self.species:
            v = np.interp(s["logR"] - np.log(k), log_rho, values, left=values[0] if left is None else left,
                          right=values[-1] if right is None else right)
            out += np.trapezoid(s["w"] * v, self.T)
        return float(out / self.total)

    def step_transmission(self, cutoff_tm: float) -> float:
        """Dose-weighted transmission of an ideal sharp cutoff at `cutoff_tm` (all species, same rigidity)."""
        out = 0.0
        lc = np.log(cutoff_tm)
        for s in self.species:
            out += np.trapezoid(s["w"] * (s["logR"] >= lc), self.T)
        return float(out / self.total)

    def equivalent_cutoff_tm(self, target_T: float, lo: float = 1e-3, hi: float = 1e3) -> float:
        """Sharp cutoff rigidity whose dose-weighted transmission equals `target_T` (bisection in log R)."""
        if target_T >= 1.0 - 1e-9:
            return 0.0
        a, b = np.log(lo), np.log(hi)
        for _ in range(60):
            m = 0.5 * (a + b)
            if self.step_transmission(np.exp(m)) > target_T:
                a = m
            else:
                b = m
        return float(np.exp(0.5 * (a + b)))

    def with_secondaries(self, curve, f_c, v_mean, k: float, neutron_energy_mev: float, mode: str) -> float:
        """Dose-weighted T_eff = T_abs(R/k) + f_c(R/k) * y(E) * v(R/k) * h_n / h_ion  (v0.7.0 coil-pack model)."""
        h_n = float(sec.dose_coefficient_psv_cm2(neutron_energy_mev))
        log_rho = np.log(curve.rho_tm)
        out = 0.0
        for s in self.species:
            x = s["logR"] - np.log(k)
            T_abs = np.interp(x, log_rho, curve.transmission, left=curve.transmission[0], right=curve.transmission[-1])
            fc = np.interp(x, log_rho, f_c, left=f_c[0], right=f_c[-1])
            vm = np.interp(x, log_rho, v_mean, left=v_mean[0], right=v_mean[-1])
            y = s["y_lo"] if mode == "low" else s["y_hi"]
            T_eff = T_abs + fc * (y * vm * h_n / s["h_ion"])
            out += np.trapezoid(s["w"] * T_eff, self.T)
        return float(out / self.total)


# ---------------------------------------------------------------------------
# Anchors: transport-code dose equivalent vs sharp cutoff rigidity
# ---------------------------------------------------------------------------
def anchor_table(name: str) -> tuple[np.ndarray, np.ndarray, str, str]:
    """(abscissa, fractional dose reduction, note, x_type) of a transport-code anchor.  x_type "cutoff_tm": sharp cutoff
    rigidity; "bending_power_tm": the design's bending power as the source defines it."""
    if name == "maarss_cutoff_hzetrn":
        rows = [(e, d) for _, e, d in gcr.MAARSS_CUTOFF_TABLE if d is not None]
        R = np.array([gcr.rigidity_gv(e) / gcr.GV_PER_TM for e, _ in rows])
        red = np.array([1.0 - d / gcr.MAARSS_ZERO_FIELD_MSV for _, d in rows])
        order = np.argsort(R)
        return R[order], red[order], ("MAARSS Phase II Table A.3: HZETRN point dose equivalent behind a sharp proton-energy cutoff (uniform B x L slab, "
                                     "no leakage), BON2010 solar minimum - a cutoff-only transport response, 2-20x more optimistic than full "
                                     "geometries above ~10 T m (docs/literature/active_shield_response.md 7.1)"), "cutoff_tm"
    if name in bm.ACTIVE_ANCHORS:
        a = bm.ACTIVE_ANCHORS[name]
        return np.asarray(a["x"], float), np.asarray(a["reduction"], float), a["source"], a["x_type"]
    raise ValueError(f"unknown anchor {name!r}")


def anchored_reduction(x, name: str = "maarss_cutoff_hzetrn"):
    """Transport-code dose reduction at abscissa `x` (cutoff rigidity or bending power, per the anchor's x_type),
    log-linear interpolation; the first tabulated value below the table, the last above it."""
    X, red, _, _ = anchor_table(name)
    lx = np.log(np.maximum(np.asarray(x, dtype=float), 1e-12))
    return np.interp(lx, np.log(X), red, left=float(red[0]), right=float(red[-1]))


# ---------------------------------------------------------------------------
# Passive GCR response from published curves
# ---------------------------------------------------------------------------
def passive_gcr_reduction(thickness_g_cm2, material: str, quantity: str = "point_dose_equivalent") -> np.ndarray:
    """1 - D(t)/D(0) from the composite transport-code curve of `material` (benchmarks.GCR_DEPTH_CURVES[quantity])."""
    c = bm.GCR_DEPTH_CURVES[quantity][material]
    t = np.asarray(thickness_g_cm2, dtype=float)
    rel = np.interp(t, c["thickness_g_cm2"], c["relative_dose"])
    return 1.0 - rel


def passive_gcr_floor(material: str, quantity: str = "point_dose_equivalent") -> dict:
    c = bm.GCR_DEPTH_CURVES[quantity][material]
    i = int(np.argmin(c["relative_dose"]))
    return {"material": material, "quantity": quantity, "max_reduction": 1.0 - float(c["relative_dose"][i]),
            "at_thickness_g_cm2": float(c["thickness_g_cm2"][i]), "source": c["source"]}


def passive_thickness_for(target: float, material: str, quantity: str = "point_dose_equivalent") -> float:
    """Smallest tabulated-curve thickness reaching `target` (monotone envelope, linear interpolation); nan if never."""
    c = bm.GCR_DEPTH_CURVES[quantity][material]
    t = np.asarray(c["thickness_g_cm2"], float)
    red = 1.0 - np.asarray(c["relative_dose"], float)
    env = np.maximum.accumulate(red)
    if env.max() < target:
        return float("nan")
    i = int(np.argmax(env >= target))
    if i == 0:
        return float(t[0])
    return float(np.interp(target, [env[i - 1], env[i]], [t[i - 1], t[i]]))


def thin_shell_mass_kg(radius_m: float, thickness_g_cm2: float) -> float:
    return 4.0 * np.pi * radius_m**2 * thickness_g_cm2 * KG_PER_M2_PER_G_CM2


# ---------------------------------------------------------------------------
# The study
# ---------------------------------------------------------------------------
@dataclass
class CrossoverResult:
    config: CrossoverConfig
    base: dict                      # geometry -> {energy_j, peak_field_t, habitat_max_t, habitat_center_t} at k = 1, s = 1
    active: list                    # rows per (geometry, k)
    passive: list                   # rows per (material, thickness)
    floors: list
    crossover: list                 # rows per (target, geometry, estimate, mass_class)
    ceilings: list
    spe_crossover: list
    anchors: dict
    gcr_phi_gv: float
    wall_time_s: float
    toroid_curves: dict = field(default_factory=dict)

    def active_series(self, geometry: str) -> list:
        return sorted((r for r in self.active if r["geometry"] == geometry), key=lambda r: r["k"])

    def headline(self, geometry: str) -> str:
        """The estimate used in the headline tables/figures for this design's family."""
        return self.config.headline_estimate[self.base[geometry]["family"]]

    def crossover_row(self, target: float, geometry: str, estimate: str | None = None, quantity: str | None = None):
        estimate = estimate or self.headline(geometry)
        quantity = quantity or self.config.passive_quantity
        return next((r for r in self.crossover if r["quantity"] == quantity and abs(r["target"] - target) < 1e-9
                     and r["geometry"] == geometry and r["estimate"] == estimate), None)


def _reduction_keys(cfg: CrossoverConfig) -> list[str]:
    keys = ["proxy_absorb", "proxy_transparent"]
    for En in cfg.neutron_energies_mev:
        for mode in ("low", "high"):
            keys.append(f"proxy_secondaries_{En:g}MeV_{mode}")
    for a in cfg.anchors:
        keys.append(f"anchored_{a}")
    return keys


def toroid_curves(cfg: CrossoverConfig, progress=None) -> dict:
    """Störmer universal curves U(rho) of the idealised spherical toroids at the reference ampere-turns and
    s = 1 m (field only: no conductors).  Returns name -> {curve, energy_j, peak_field_t, bending_power_tm, opening}."""
    from simulation.experiments import UniversalCurve
    from simulation.integrator import SphericalRegion
    from simulation.magnetic_field import SphericalToroidField
    from simulation import stormer
    out = {}
    region = SphericalRegion((0.0, 0.0, 0.0), 1.0)
    for ratio, opening in cfg.toroid_variants:
        f = SphericalToroidField(cfg.toroid_reference_ampere_turns, 1.0, 1.0 + ratio, opening)
        t0 = time.time()
        res = [stormer.transmission(f, region, rho, n_samples=cfg.n_samples, seed=cfg.seed, steps_per_period=cfg.steps_per_period,
                                    max_steps=cfg.max_steps, conductor_mode="transparent") for rho in cfg.toroid_rho_grid_tm]
        name = toroid_name(ratio, opening)
        c = UniversalCurve(name, "field_only", np.array(cfg.toroid_rho_grid_tm), np.array([r.transmission for r in res]),
                           np.array([r.transmission_ci95 for r in res]), np.zeros(len(res)), time.time() - t0, None)
        # sharp-edge closed form: the 5 % edge smoothing is a device for the pusher, not part of the idealisation
        out[name] = {"curve": c, "energy_j": f.stored_energy_sharp(), "energy_smoothed_j": f.stored_energy(), "peak_field_t": f.peak_field_t(),
                     "bending_power_tm": f.equatorial_bending_power_tm(), "opening_fraction": f.opening_solid_angle_fraction(),
                     "thickness_ratio": ratio, "opening_deg": opening, "habitat_max_t": 0.0, "habitat_center_t": 0.0,
                     "trapped": [r.trapped for r in res]}
        if progress:
            progress(("toroid", c))
    return out


def _rho50(curve) -> float:
    T, lr = curve.transmission, np.log(curve.rho_tm)
    order = np.argsort(T)
    return float(np.exp(np.interp(0.5, T[order], lr[order])))


def _response_rows(name, family, absorb, transparent, base_entry, cfg, weights, f_c=None, v_mean=None):
    rows = []
    log_rho = np.log(transparent.rho_tm)
    for k in cfg.k_grid:
        T_tr = weights.weighted(log_rho, transparent.transmission, k)
        R_eq = weights.equivalent_cutoff_tm(T_tr)
        row = {"geometry": name, "family": family, "k": float(k), "cutoff50_tm": base_entry["rho50_tm"] * k,
               "equivalent_cutoff_tm": R_eq,
               "equivalent_cutoff_proton_gev": float(gcr.kinetic_energy_from_rigidity_gv(R_eq * gcr.GV_PER_TM)) if R_eq > 0 else 0.0,
               "energy_per_metre_j": float(k**2 * base_entry["energy_j"]),        # E = k^2 s E_1 -> this times s
               "peak_field_times_s_t": float(k * base_entry["peak_field_t"]),     # B_peak = this / s
               "habitat_max_field_times_s_t": float(k * base_entry["habitat_max_t"]),
               "s_min_field_m": float(k * base_entry["peak_field_t"] / cfg.peak_field_limit_t),
               "proxy_transparent": 1.0 - T_tr}
        if "bending_power_tm" in base_entry:
            row["bending_power_tm"] = k * base_entry["bending_power_tm"]
            row["cutoff_to_bending_power"] = R_eq / row["bending_power_tm"] if row["bending_power_tm"] > 0 else float("nan")
        if absorb is not None:
            la = np.log(absorb.rho_tm)
            T_abs = weights.weighted(la, absorb.transmission, k)
            row["proxy_absorb"] = 1.0 - T_abs
            row["intercepted_fraction"] = weights.weighted(la, f_c, k)
            for En in cfg.neutron_energies_mev:
                for mode in ("low", "high"):
                    row[f"proxy_secondaries_{En:g}MeV_{mode}"] = 1.0 - weights.with_secondaries(absorb, f_c, v_mean, k, En, mode)
        for a in cfg.anchors:
            x_type = anchor_table(a)[3]
            if x_type == "cutoff_tm":
                row[f"anchored_{a}"] = float(anchored_reduction(R_eq, a)) if R_eq > 0 else 0.0
            elif "bending_power_tm" in row:
                row[f"anchored_{a}"] = float(anchored_reduction(row["bending_power_tm"], a))
        rows.append(row)
    return rows


def active_response(shelter, cfg: CrossoverConfig, weights: GcrWeights, toroids: dict) -> tuple[dict, list]:
    """GCR dose reductions, equivalent cutoffs and scale-free quantities per geometry and current scale k, for
    the simulated coil topologies of the shelter study (family "coils") and the spherical toroids ("toroid")."""
    base, rows = {}, []
    r_p = shelter.config.design.protected_radius
    for name in cfg.geometries:
        absorb = shelter.curve(name, "absorb")
        transparent = shelter.curve(name, "transparent")
        base[name] = {"family": "coils", "energy_j": shelter.base_energy_j[name], "peak_field_t": shelter.base_peak_field_t[name],
                      "habitat_max_t": shelter.base_habitat_field[name]["max_t"],
                      "habitat_center_t": shelter.base_habitat_field[name]["center_t"], "rho50_tm": _rho50(absorb)}
        f_c = np.array(absorb.coil_hits, dtype=float) / shelter.config.n_samples
        v_mean = np.array([float(sec.view_fraction(d, r_p).mean()) if len(d) else 0.0 for d in absorb.coil_hit_distances])
        rows += _response_rows(name, "coils", absorb, transparent, base[name], cfg, weights, f_c, v_mean)
    for name, t in toroids.items():
        base[name] = {"family": "toroid", "energy_j": t["energy_j"], "peak_field_t": t["peak_field_t"], "habitat_max_t": 0.0,
                      "habitat_center_t": 0.0, "rho50_tm": _rho50(t["curve"]), "bending_power_tm": t["bending_power_tm"],
                      "opening_fraction": t["opening_fraction"], "thickness_ratio": t["thickness_ratio"], "opening_deg": t["opening_deg"]}
        rows += _response_rows(name, "toroid", None, t["curve"], base[name], cfg, weights)
    return base, rows


def _k_for_target(series: list, key: str, target: float) -> float:
    """Smallest k whose reduction (monotone envelope over k) reaches `target`; nan if never."""
    k = np.array([r["k"] for r in series])
    red = np.maximum.accumulate(np.array([r[key] for r in series]))
    if red.max() < target:
        return float("nan")
    i = int(np.argmax(red >= target))
    if i == 0:
        return float(k[0])
    return float(np.exp(np.interp(target, [red[i - 1], red[i]], [np.log(k[i - 1]), np.log(k[i])])))


def run_crossover(shelter, cfg: CrossoverConfig | None = None, progress=None) -> CrossoverResult:
    t0 = time.time()
    cfg = cfg or CrossoverConfig()
    weights = GcrWeights(cfg)
    toroids = toroid_curves(cfg, progress)
    base, active = active_response(shelter, cfg, weights, toroids)
    if progress:
        progress(("active", active))
    names = list(base)
    # passive rows
    pas = []
    quantities = list(bm.GCR_DEPTH_CURVES)
    for q in quantities:
        for mat in cfg.materials:
            c = bm.GCR_DEPTH_CURVES[q][mat]
            for t, rel in zip(c["thickness_g_cm2"], c["relative_dose"]):
                pas.append({"quantity": q, "material": mat, "thickness_g_cm2": float(t), "reduction": 1.0 - float(rel),
                            "mass_kg": {f"{s:g}": passive.shell_mass_kg(s, float(t), mat) for s in cfg.habitat_radii_m}})
    floors = [passive_gcr_floor(m, q) for q in quantities for m in cfg.materials]
    # crossover rows
    keys = _reduction_keys(cfg)
    rows = []
    for q in quantities:
        for target in cfg.reduction_targets:
            t_need = {m: passive_thickness_for(target, m, q) for m in cfg.materials}
            m_pas_1m = {m: (thin_shell_mass_kg(1.0, t_need[m]) if np.isfinite(t_need[m]) else float("nan")) for m in cfg.materials}
            for name in names:
                series = sorted((r for r in active if r["geometry"] == name), key=lambda r: r["k"])
                for key in keys:
                    if key not in series[0]:
                        continue
                    k_need = _k_for_target(series, key, target)
                    row = {"quantity": q, "target": target, "geometry": name, "family": base[name]["family"], "estimate": key, "k": k_need,
                           "passive_thickness_g_cm2": t_need, "passive_mass_1m_kg": m_pas_1m}
                    if not np.isfinite(k_need):
                        row.update({"reachable": False})
                        rows.append(row)
                        continue
                    E_per_m = k_need**2 * base[name]["energy_j"]
                    B1 = k_need * base[name]["peak_field_t"]
                    row.update({"reachable": True, "energy_per_metre_j": float(E_per_m), "cutoff50_tm": k_need * base[name]["rho50_tm"],
                                "s_min_field_m": float(B1 / cfg.peak_field_limit_t),
                                "habitat_max_field_times_s_t": float(k_need * base[name]["habitat_max_t"])})
                    masses = {}
                    for cls in cfg.magnet_mass_classes:
                        masses[cls] = E_per_m / (ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T[cls] * 1e6) * 1e3
                    masses["virial_cfrp"] = ind.virial_mass_bound(E_per_m, cfg.specific_strength_cfrp)
                    for f in cfg.virial_realism_factor:
                        masses[f"virial_cfrp_x{f:g}"] = masses["virial_cfrp"] * f
                    row["active_mass_per_metre_kg"] = masses
                    row["crossover_radius_m"] = {cls: {m: (float(mass / m_pas_1m[m]) if np.isfinite(m_pas_1m[m]) else float("inf"))
                                                       for m in cfg.materials} for cls, mass in masses.items()}
                    row["masses_on_grid_kg"] = {f"{s:g}": {"active": {cls: mass * s for cls, mass in masses.items()},
                                                           "passive": {m: (passive.shell_mass_kg(s, t_need[m], m) if np.isfinite(t_need[m]) else float("nan"))
                                                                       for m in cfg.materials},
                                                           "peak_field_t": B1 / s}
                                                for s in cfg.habitat_radii_m}
                    rows.append(row)
    # ceilings: the largest reduction each estimate reaches on the k grid, with the k and the field floor
    ceilings = []
    for name in names:
        series = sorted((r for r in active if r["geometry"] == name), key=lambda r: r["k"])
        for key in keys:
            if key not in series[0]:
                continue
            i = int(np.argmax([r[key] for r in series]))
            ceilings.append({"geometry": name, "family": base[name]["family"], "estimate": key, "max_reduction": series[i][key], "k": series[i]["k"],
                             "cutoff50_tm": series[i]["cutoff50_tm"], "s_min_field_m": series[i]["s_min_field_m"]})
    # SPE crossover from the shelter's equal-reduction table (reference event and depth, 1 m habitat)
    spe_rows = []
    for row in shelter.equal_reduction:
        if row["habitat_radius_m"] != 1.0:
            continue
        for mat, p in row["passive"].items():
            for key, a in row["active"].items():
                if np.isfinite(a.get("energy_j", float("nan"))) and np.isfinite(p["mass_kg"]):
                    E = a["energy_j"]
                    masses = {cls: E / (ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T[cls] * 1e6) * 1e3 for cls in cfg.magnet_mass_classes}
                    masses["virial_cfrp"] = ind.virial_mass_bound(E, cfg.specific_strength_cfrp)
                    spe_rows.append({"target": row["target_reduction"], "event": row["event"], "tissue_depth_g_cm2": row["tissue_depth_g_cm2"],
                                     "material": mat, "geometry_mode": key, "energy_1m_j": E, "passive_mass_1m_kg": p["mass_kg"],
                                     "passive_thickness_g_cm2": p["thickness_g_cm2"], "active_mass_1m_kg": masses,
                                     "crossover_radius_m": {cls: m / p["mass_kg"] for cls, m in masses.items()},
                                     "peak_field_at_1m_t": a.get("peak_conductor_field_t", float("nan")),
                                     "s_min_field_m": a.get("peak_conductor_field_t", float("nan")) / cfg.peak_field_limit_t})
    # SPE crossover for the spherical toroids: dose-weighted transmission of the scaled universal curve, same event and depth
    pe_rows = {r["target_reduction"]: r for r in shelter.equal_reduction if r["habitat_radius_m"] == 1.0}
    Rs = np.logspace(-2, 1.5, 120)
    for name, t in toroids.items():
        c = t["curve"]
        ks = np.array(cfg.k_grid)
        red = np.array([1.0 - gcr.spe_weighted_transmission(Rs, c.at(Rs, k), cfg.spe_event, tissue_depth_g_cm2=cfg.spe_depth_g_cm2)["dose_weighted_transmission"]
                        for k in ks])
        env = np.maximum.accumulate(red)
        for target, row in pe_rows.items():
            if env.max() < target:
                continue
            i = int(np.argmax(env >= target))
            k_need = float(ks[0]) if i == 0 else float(np.exp(np.interp(target, [env[i - 1], env[i]], [np.log(ks[i - 1]), np.log(ks[i])])))
            E = k_need**2 * t["energy_j"]
            masses = {cls: E / (ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T[cls] * 1e6) * 1e3 for cls in cfg.magnet_mass_classes}
            masses["virial_cfrp"] = ind.virial_mass_bound(E, cfg.specific_strength_cfrp)
            for mat, p in row["passive"].items():
                if not np.isfinite(p["mass_kg"]):
                    continue
                spe_rows.append({"target": target, "event": row["event"], "tissue_depth_g_cm2": row["tissue_depth_g_cm2"], "material": mat,
                                 "geometry_mode": f"{name}/field_only", "energy_1m_j": float(E), "passive_mass_1m_kg": p["mass_kg"],
                                 "passive_thickness_g_cm2": p["thickness_g_cm2"], "active_mass_1m_kg": masses,
                                 "crossover_radius_m": {cls: m / p["mass_kg"] for cls, m in masses.items()},
                                 "peak_field_at_1m_t": k_need * t["peak_field_t"], "s_min_field_m": k_need * t["peak_field_t"] / cfg.peak_field_limit_t,
                                 "k": k_need, "bending_power_tm": k_need * t["bending_power_tm"]})
    anchors = {a: {"x": anchor_table(a)[0].tolist(), "x_type": anchor_table(a)[3], "reduction": anchor_table(a)[1].tolist(), "source": anchor_table(a)[2]}
               for a in cfg.anchors}
    return CrossoverResult(cfg, base, active, pas, floors, rows, ceilings, spe_rows, anchors, weights.phi_gv, time.time() - t0, toroids)
