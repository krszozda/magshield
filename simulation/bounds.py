r"""Experiment 13: the energy floor - how much energy must ANY static magnetic shield store?

The question
------------
Experiment 12 compared designs with each other and with literature.  This experiment compares them with a bound
that does not depend on any design.  For a field confined to a spherical shell r_in < r < r_out = r_in + L around
the habitat, require a line-of-sight bending power of at least BL along every radial ray (the shortest path through
the shell, hence the binding one).  Cauchy-Schwarz with the volume weight r^2,

    (int B dr)^2  <=  int B^2 r^2 dr  *  int dr / r^2  =  int B^2 r^2 dr  *  L / (r_in r_out),

gives, after integrating over the covered solid angle 4 pi c (c = coverage fraction),

    E  =  (1 / 2 mu_0) int B^2 dV  >=  c * 2 pi BL^2 r_in r_out / (mu_0 L)          (the floor),

with equality iff |B| = BL r_in r_out / (L r^2) on every covered ray (a 1/r^2 radial profile, the same magnitude in
every direction).  Two consequences shape the whole study:
  * the floor is linear in r_in for a fixed thickness ratio L / r_in, so the crossover radius against a shell
    (mass ~ r^2) exists for every design, including the ideal one - experiment 12's scaling with s is not an
    artefact of the toroid;
  * a tangential field on a closed surface must vanish somewhere (hairy-ball theorem), so c < 1 for every static
    shield: the polar openings of the toroid are topology, not a construction flaw.  The ampere-law toroid pays
    ln cot(theta_min / 2) / cos(theta_min) of energy over the floor for closing the poles to theta_min.
The floor is a bound on bending power, not on dose.  It is converted to a dose target through the equivalent
sharp cutoff of experiment 12 (the ideal step response that gives the same dose-weighted transmission), so the
floor crossover below is the best case for the field side: a design that reached its bending power as a sharp
cutoff on every ray.  Real designs sit above it on both counts (energy per bending power, and cutoff per bending
power: R_eq / BL = 0.5-0.8 for the toroids).

Three toroid profiles (simulation/magnetic_field.py SphericalToroidField) are Stormer-simulated to see whether the
radial grading matters as much as the closed forms say, and how the equivalent cutoff per bending power responds.
"""

from __future__ import annotations

from dataclasses import dataclass
import time

import numpy as np

from simulation import crossover as co, gcr, inductance as ind, passive
from simulation.constants import VACUUM_PERMEABILITY as MU0

MAARSS_LITERATURE_POINT = {"name": "MAARSS 6+1 (literature, cylinder)", "bending_power_tm": 8.0, "cutoff_tm": 5.3, "r_in_m": 3.0,
                           "thickness_m": 8.0, "energy_j": 2.46e9,
                           "source": "MAARSS Phase II: six 1 T x 8 m solenoids around a 3 m habitat, 6 x 410 MJ; proton cutoff 0.915 GeV"}


# ---------------------------------------------------------------------------
# Closed forms
# ---------------------------------------------------------------------------
def radial_energy_floor_j(bending_power_tm, r_in_m, thickness_m, coverage: float = 1.0):
    """Minimum stored energy of any static field giving at least `bending_power_tm` along every covered radial
    ray through the shell r_in .. r_in + L: c * 2 pi BL^2 r_in (r_in + L) / (mu_0 L)."""
    bl = np.asarray(bending_power_tm, dtype=float)
    r, L = float(r_in_m), float(thickness_m)
    return coverage * 2.0 * np.pi * bl**2 * r * (r + L) / (MU0 * L)


def asymptotic_energy_floor_j(bending_power_tm, r_in_m):
    """The floor for an unbounded shell (L -> infinity): 2 pi BL^2 r_in / mu_0."""
    return 2.0 * np.pi * np.asarray(bending_power_tm, dtype=float) ** 2 * float(r_in_m) / MU0


def optimal_ray_profile_t(r_m, bending_power_tm, r_in_m, thickness_m):
    """|B|(r) on a ray that attains the floor: BL r_in r_out / (L r^2)."""
    r = np.asarray(r_m, dtype=float)
    r_in, L = float(r_in_m), float(thickness_m)
    return bending_power_tm * r_in * (r_in + L) / (L * r**2)


def floor_peak_field_t(bending_power_tm, r_in_m, thickness_m):
    """Peak field of the optimal profile (at r_in): BL (1 + r_in / L) / r_in."""
    return float(bending_power_tm) * (1.0 + float(r_in_m) / float(thickness_m)) / float(r_in_m)


def profile_energy_ratio(profile: str, thickness_ratio: float, opening_deg: float) -> float:
    """E / floor(coverage) of the three SphericalToroidField profiles (closed form, sharp edges)."""
    x = float(thickness_ratio)
    th = np.radians(opening_deg)
    cov = np.cos(th)
    lncot = np.log(1.0 / np.tan(0.5 * th))
    if profile == "ampere":
        return float(x**2 * lncot / ((1.0 + x) * np.log(1.0 + x) ** 2 * cov))
    if profile == "graded":
        return float(lncot / cov)
    if profile == "uniform":
        return 1.0
    raise ValueError(profile)


def closing_the_poles_factor(opening_deg) -> np.ndarray:
    """Energy of the ampere-law toroid relative to the uniform-magnitude field of the same coverage and bending
    power: ln cot(theta_min / 2) / cos(theta_min)  (-> infinity as the openings close)."""
    th = np.radians(np.asarray(opening_deg, dtype=float))
    return np.log(1.0 / np.tan(0.5 * th)) / np.cos(th)


def uniform_slab_transmission(rigidity_over_bl, n_zenith: int = 400, n_azimuth: int = 400) -> np.ndarray:
    """Exact transmission of an infinite slab of uniform field (B in the slab plane, thickness L, bending power
    BL) for an isotropic flux, as a function of x = R / BL.  A particle whose momentum makes the angle psi with B
    and whose projected velocity in the bending plane makes the signed angle beta with the normal reaches the depth
    r_c (1 - sin beta) with r_c = (R / B) sin psi, so it crosses iff  x sin(psi) (1 - sin(beta)) > 1.  The cutoff is
    sharp only for normal incidence; oblique rays in the bending plane cross from x = 1/2, rays along B never do.
    This is the softness of the cutoff that no field distribution removes: it sets R_eq / BL for an ideal shield."""
    x = np.atleast_1d(np.asarray(rigidity_over_bl, dtype=float))
    # cosine-weighted hemisphere: u = cos^2(theta) uniform in (0, 1]
    u = (np.arange(n_zenith) + 0.5) / n_zenith
    theta = np.arccos(np.sqrt(u))
    phi = 2 * np.pi * (np.arange(n_azimuth) + 0.5) / n_azimuth
    st = np.sin(theta)[:, None]
    dx, dy = st * np.cos(phi)[None, :], st * np.sin(phi)[None, :]
    sin_psi = np.sqrt(np.maximum(1.0 - dy**2, 1e-300))             # B along y
    sin_beta = dx / sin_psi                                           # projected direction in the (x, z) bending plane
    depth = sin_psi * (1.0 - sin_beta)                                # reach in units of R / B
    return np.array([float(np.mean(xi * depth > 1.0)) for xi in x])


# ---------------------------------------------------------------------------
# The study
# ---------------------------------------------------------------------------
@dataclass
class BoundsConfig:
    profiles: tuple = (("ampere", 20.0), ("graded", 20.0), ("uniform", 20.0), ("uniform", 5.0))   # (profile, polar opening deg)
    thickness_ratio: float = 1.0
    envelope_thickness_ratio: float = 1.0          # L / r_in of the floor applied to every design (toroid shell = 1 r; ring coils at 2 r_p)
    cutoff_points_tm: tuple = (1.0, 2.0, 4.0, 6.0)
    reduction_targets: tuple = (0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.75, 0.9)
    passive_quantity: str = "point_dose_equivalent"
    materials: tuple = ("aluminium", "polyethylene")
    scenarios: tuple = (("transit vehicle", 4.0), ("Mars cycler", 25.0), ("free-flying station", 100.0))
    scenario_targets: tuple = (0.25, 0.5)
    dual_use_credit: tuple = (0.0, 0.5)             # fraction of the magnet mass counted as structure / energy storage the habitat needs anyway
    reference_design: str = "sph_toroid_L1_open20"
    spe_event: str = "oct1989"
    spe_depth_g_cm2: float = 5.0
    spe_targets: tuple = (0.5, 0.9)
    rho_grid_tm: tuple = tuple(np.logspace(-2, 0.7, 14))
    reference_ampere_turns: float = 1.0e6
    n_samples: int = 600
    seed: int = 0
    steps_per_period: int = 64
    max_steps: int = 20000


@dataclass
class BoundsResult:
    config: BoundsConfig
    profiles: dict                 # profile -> {curve, energy_j, bending_power_tm, peak_field_t, coverage, ratio_closed_form, rows, spe}
    slab: dict                     # the ideal uniform slab: x grid, T(x), dose-weighted R_eq / BL at several bending powers
    efficiency: list               # per design and cutoff point: energy, floor, eta
    floor_crossover: list          # per target: ideal-field energy, masses, s* vs shells, reference design for comparison
    scenarios: list
    coverage_rows: list
    wall_time_s: float

    def profile_series(self, profile: str) -> list:
        return self.profiles[profile]["rows"]

    def floor_row(self, target: float):
        return next((r for r in self.floor_crossover if abs(r["target"] - target) < 1e-9), None)


def _energy_at_cutoff(series, R0, key_R="equivalent_cutoff_tm", key_E="energy_per_metre_j"):
    R = np.array([r[key_R] for r in series])
    E = np.array([r[key_E] for r in series])
    ok = R > 0.3
    if ok.sum() < 2 or R[ok].min() > R0 or R[ok].max() < R0:
        return float("nan")
    return float(np.exp(np.interp(np.log(R0), np.log(R[ok]), np.log(E[ok]))))


def _profile_curves(cfg: BoundsConfig, crossover, progress=None) -> dict:
    from simulation.experiments import UniversalCurve
    from simulation.integrator import SphericalRegion
    from simulation.magnetic_field import SphericalToroidField
    from simulation import stormer
    out = {}
    region = SphericalRegion((0.0, 0.0, 0.0), 1.0)
    for prof, opening in cfg.profiles:
        name = profile_name(prof, opening)
        f = SphericalToroidField(cfg.reference_ampere_turns, 1.0, 1.0 + cfg.thickness_ratio, opening, profile=prof)
        reuse = co.toroid_name(cfg.thickness_ratio, opening)
        if prof == "ampere" and reuse in crossover.toroid_curves and np.allclose(crossover.toroid_curves[reuse]["curve"].rho_tm, cfg.rho_grid_tm):
            c = crossover.toroid_curves[reuse]["curve"]
            trapped = crossover.toroid_curves[reuse]["trapped"]
        else:
            t0 = time.time()
            res = [stormer.transmission(f, region, rho, n_samples=cfg.n_samples, seed=cfg.seed, steps_per_period=cfg.steps_per_period,
                                        max_steps=cfg.max_steps, conductor_mode="transparent") for rho in cfg.rho_grid_tm]
            c = UniversalCurve(name, "field_only", np.array(cfg.rho_grid_tm), np.array([r.transmission for r in res]),
                               np.array([r.transmission_ci95 for r in res]), np.zeros(len(res)), time.time() - t0, None)
            trapped = [r.trapped for r in res]
        out[name] = {"profile": prof, "opening_deg": opening, "curve": c, "energy_j": f.stored_energy_sharp(), "energy_smoothed_j": f.stored_energy(),
                     "bending_power_tm": f.equatorial_bending_power_tm(),
                     "peak_field_t": f.peak_field_t(), "coverage": f.coverage(), "trapped": trapped,
                     "ratio_closed_form": profile_energy_ratio(prof, cfg.thickness_ratio, opening),
                     "floor_j": float(radial_energy_floor_j(f.equatorial_bending_power_tm(), 1.0, cfg.thickness_ratio, f.coverage()))}
        if progress:
            progress(("profile", name, c))
    return out


def profile_name(profile: str, opening_deg: float) -> str:
    return f"{profile}_open{opening_deg:g}"


def _masses(energy_j: float, classes, ccfg) -> dict:
    masses = {cls: energy_j / (ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T[cls] * 1e6) * 1e3 for cls in classes}
    masses["virial_cfrp"] = ind.virial_mass_bound(energy_j, ccfg.specific_strength_cfrp)
    for f in ccfg.virial_realism_factor:
        masses[f"virial_cfrp_x{f:g}"] = masses["virial_cfrp"] * f
    return masses


def _crossover_radii(masses: dict, m_pas: dict, cfg: BoundsConfig) -> dict:
    """s* per dual-use credit, mass class and material: (1 - c) M_active(1 m) / M_shell(1 m)."""
    return {f"credit_{c:g}": {cls: {mat: (float((1.0 - c) * mass / m_pas[mat]) if np.isfinite(m_pas[mat]) else float("inf")) for mat in cfg.materials}
                              for cls, mass in masses.items()} for c in cfg.dual_use_credit}


def run_bounds(crossover, cfg: BoundsConfig | None = None, progress=None) -> BoundsResult:
    t0 = time.time()
    cfg = cfg or BoundsConfig()
    ccfg = crossover.config
    weights = co.GcrWeights(ccfg)
    profiles = _profile_curves(cfg, crossover, progress)
    L_env = cfg.envelope_thickness_ratio
    Rs = np.logspace(-2, 1.5, 120)
    # the ideal slab: how soft is a cutoff for isotropic incidence even with a perfect field?
    xs = np.logspace(-1.5, 1.0, 120)
    T_slab = uniform_slab_transmission(xs)
    slab_bl = np.logspace(-0.5, 1.7, 23)
    slab_rows = []
    for bl in slab_bl:
        T_w = weights.weighted(np.log(xs * bl), T_slab, 1.0, left=0.0, right=1.0)
        R_eq = weights.equivalent_cutoff_tm(T_w)
        slab_rows.append({"bending_power_tm": float(bl), "proxy_transparent": 1.0 - T_w, "equivalent_cutoff_tm": R_eq, "cutoff_to_bending_power": R_eq / bl})
    slab = {"x": xs, "transmission": T_slab, "rows": slab_rows,
            "fluence_cutoff_to_bending_power": float(np.trapezoid(1.0 - T_slab, xs) / 1.0)}      # int (1 - T) dx = the equivalent sharp step for a flat spectrum

    def bl_for_cutoff(rows, R_eq: float) -> float:
        """Bending power a tabulated response needs for the dose-equivalent cutoff R_eq (log interpolation; nan outside)."""
        R = np.array([r["equivalent_cutoff_tm"] for r in rows]); B = np.array([r["bending_power_tm"] for r in rows])
        ok = R > 0.3
        if ok.sum() < 2 or not (R[ok].min() <= R_eq <= R[ok].max()):
            return float("nan")
        return float(np.exp(np.interp(np.log(R_eq), np.log(R[ok]), np.log(B[ok]))))
    # per-k rows of the three profiles (same quantities as experiment 12's toroid rows) + SPE
    for name, p in profiles.items():
        c = p["curve"]
        log_rho = np.log(c.rho_tm)
        rows = []
        for k in ccfg.k_grid:
            T_tr = weights.weighted(log_rho, c.transmission, k)
            R_eq = weights.equivalent_cutoff_tm(T_tr)
            bl = k * p["bending_power_tm"]
            rows.append({"profile": name, "k": float(k), "proxy_transparent": 1.0 - T_tr, "equivalent_cutoff_tm": R_eq, "bending_power_tm": bl,
                         "cutoff_to_bending_power": R_eq / bl, "energy_per_metre_j": float(k**2 * p["energy_j"]),
                         "floor_per_metre_j": float(radial_energy_floor_j(bl, 1.0, cfg.thickness_ratio, p["coverage"])),
                         "peak_field_times_s_t": float(k * p["peak_field_t"]), "s_min_field_m": float(k * p["peak_field_t"] / ccfg.peak_field_limit_t),
                         "anchored_sr2s_geant4_field_only": float(co.anchored_reduction(bl, "sr2s_geant4_field_only")),
                         "spe_reduction": float(1.0 - gcr.spe_weighted_transmission(Rs, c.at(Rs, k), cfg.spe_event, tissue_depth_g_cm2=cfg.spe_depth_g_cm2)["dose_weighted_transmission"])})
        p["rows"] = rows
        ks = np.array([r["k"] for r in rows])
        spe = {}
        for target in cfg.spe_targets:
            red = np.maximum.accumulate(np.array([r["spe_reduction"] for r in rows]))
            if red.max() < target:
                spe[f"{target:g}"] = {"reachable": False}
                continue
            i = int(np.argmax(red >= target))
            k_need = float(ks[0]) if i == 0 else float(np.exp(np.interp(target, [red[i - 1], red[i]], [np.log(ks[i - 1]), np.log(ks[i])])))
            spe[f"{target:g}"] = {"reachable": True, "k": k_need, "energy_1m_j": float(k_need**2 * p["energy_j"]), "bending_power_tm": k_need * p["bending_power_tm"]}
        p["spe"] = spe
    # efficiency of every design at fixed equivalent cutoffs
    eff = []
    designs = [(name, crossover.base[name]["family"], crossover.active_series(name)) for name in crossover.base]
    designs += [(name, "toroid_profile", p["rows"]) for name, p in profiles.items()]
    for name, family, series in designs:
        for R0 in cfg.cutoff_points_tm:
            E = _energy_at_cutoff(series, R0)
            floor = float(radial_energy_floor_j(R0, 1.0, L_env, 1.0))
            row = {"geometry": name, "family": family, "cutoff_tm": R0, "energy_per_metre_j": E, "floor_per_metre_j": floor,
                   "eta_cutoff": floor / E if np.isfinite(E) and E > 0 else float("nan")}
            if "bending_power_tm" in series[0]:
                # bending power at the k that gives this cutoff, and the field-geometry efficiency floor(BL) / E
                R = np.array([r["equivalent_cutoff_tm"] for r in series]); ok = R > 0.3
                if ok.sum() >= 2 and R[ok].min() <= R0 <= R[ok].max():
                    bl = float(np.exp(np.interp(np.log(R0), np.log(R[ok]), np.log([r["bending_power_tm"] for r in np.array(series, dtype=object)[ok]]))))
                    cov = 1.0 - crossover.base[name]["opening_fraction"] if name in crossover.base else profiles[name]["coverage"]
                    row.update({"bending_power_tm": bl, "cutoff_to_bending_power": R0 / bl,
                                "eta_bending": float(radial_energy_floor_j(bl, 1.0, L_env, cov)) / E if np.isfinite(E) else float("nan")})
            eff.append(row)
    m = MAARSS_LITERATURE_POINT
    eff.append({"geometry": m["name"], "family": "literature", "cutoff_tm": m["cutoff_tm"], "energy_per_metre_j": m["energy_j"] / m["r_in_m"],
                "floor_per_metre_j": float(radial_energy_floor_j(m["cutoff_tm"], m["r_in_m"], m["thickness_m"], 1.0)) / m["r_in_m"],
                "eta_cutoff": float(radial_energy_floor_j(m["cutoff_tm"], m["r_in_m"], m["thickness_m"], 1.0)) / m["energy_j"],
                "bending_power_tm": m["bending_power_tm"], "cutoff_to_bending_power": m["cutoff_tm"] / m["bending_power_tm"],
                "eta_bending": float(radial_energy_floor_j(m["bending_power_tm"], m["r_in_m"], m["thickness_m"], 1.0)) / m["energy_j"], "source": m["source"]})
    # the floor crossover: an ideal field that realises its bending power as a sharp cutoff on every ray
    classes = list(ccfg.magnet_mass_classes)
    uniform_names = [n for n, p in profiles.items() if p["profile"] == "uniform"]
    best_uniform = min(uniform_names, key=lambda n: profiles[n]["opening_deg"]) if uniform_names else next(iter(profiles))
    fx = []
    for target in cfg.reduction_targets:
        R_eq = weights.equivalent_cutoff_tm(1.0 - target)
        E_floor = float(radial_energy_floor_j(R_eq, 1.0, L_env, 1.0))
        E_asym = float(asymptotic_energy_floor_j(R_eq, 1.0))
        masses = _masses(E_floor, classes, ccfg)
        t_need = {mat: co.passive_thickness_for(target, mat, cfg.passive_quantity) for mat in cfg.materials}
        m_pas = {mat: (co.thin_shell_mass_kg(1.0, t_need[mat]) if np.isfinite(t_need[mat]) else float("nan")) for mat in cfg.materials}
        ref = crossover.crossover_row(target, cfg.reference_design, estimate="proxy_transparent", quantity=cfg.passive_quantity)
        bl_slab = bl_for_cutoff(slab_rows, R_eq)
        bl_sph = bl_for_cutoff(profiles[best_uniform]["rows"], R_eq)
        E_sph = float(k_sph**2 * profiles[best_uniform]["energy_j"]) if np.isfinite(k_sph := bl_sph / profiles[best_uniform]["bending_power_tm"]) else float("nan")
        row = {"target": target, "equivalent_cutoff_tm": R_eq, "equivalent_cutoff_proton_gev": float(gcr.kinetic_energy_from_rigidity_gv(R_eq * gcr.GV_PER_TM)),
               "energy_floor_per_metre_j": E_floor, "energy_floor_asymptotic_per_metre_j": E_asym,
               "slab_bending_power_tm": bl_slab,
               "s_min_field_m": floor_peak_field_t(R_eq, 1.0, L_env) / ccfg.peak_field_limit_t,
               "active_mass_per_metre_kg": masses, "passive_thickness_g_cm2": t_need, "passive_mass_1m_kg": m_pas,
               "crossover_radius_m": _crossover_radii(masses, m_pas, cfg),
               # the nearest realisable ideal: the uniform-magnitude spherical field (Stormer-simulated, field only) at the bending power
               # that gives this equivalent cutoff - it attains the floor in energy per bending power but not in cutoff per bending power
               "spherical": {"design": best_uniform, "bending_power_tm": bl_sph, "cutoff_to_bending_power": R_eq / bl_sph if np.isfinite(bl_sph) else float("nan"),
                             "energy_per_metre_j": E_sph, "ratio_to_floor": E_sph / E_floor if np.isfinite(E_sph) else float("nan"),
                             "s_min_field_m": float(k_sph * profiles[best_uniform]["peak_field_t"] / ccfg.peak_field_limit_t) if np.isfinite(k_sph) else float("nan"),
                             "active_mass_per_metre_kg": (m_sph := _masses(E_sph, classes, ccfg)) if np.isfinite(E_sph) else None,
                             "crossover_radius_m": _crossover_radii(m_sph, m_pas, cfg) if np.isfinite(E_sph) else None},
               "reference_design": cfg.reference_design,
               "reference_energy_per_metre_j": ref["energy_per_metre_j"] if ref and ref["reachable"] else float("nan"),
               "reference_to_floor": (ref["energy_per_metre_j"] / E_floor) if ref and ref["reachable"] else float("nan")}
        fx.append(row)
    # scenarios
    scen = []
    for label, s in cfg.scenarios:
        for target in cfg.scenario_targets:
            fr = next(r for r in fx if abs(r["target"] - target) < 1e-9)
            ref = crossover.crossover_row(target, cfg.reference_design, quantity=cfg.passive_quantity)      # headline estimate
            prox = crossover.crossover_row(target, cfg.reference_design, estimate="proxy_transparent", quantity=cfg.passive_quantity)
            sph = fr["spherical"]
            row = {"scenario": label, "habitat_radius_m": s, "target": target,
                   "floor_mass_kg": {cls: v * s for cls, v in fr["active_mass_per_metre_kg"].items()},
                   "spherical_mass_kg": ({cls: v * s for cls, v in sph["active_mass_per_metre_kg"].items()} if sph["active_mass_per_metre_kg"] else None),
                   "spherical_peak_field_t": sph["s_min_field_m"] * ccfg.peak_field_limit_t / s,
                   "floor_peak_field_t": floor_peak_field_t(fr["equivalent_cutoff_tm"], 1.0, L_env) / s,
                   "passive_mass_kg": {mat: (passive.shell_mass_kg(s, fr["passive_thickness_g_cm2"][mat], mat) if np.isfinite(fr["passive_thickness_g_cm2"][mat]) else float("nan"))
                                       for mat in cfg.materials},
                   "reference_mass_kg": ({cls: v * s for cls, v in ref["active_mass_per_metre_kg"].items()} if ref and ref["reachable"] else None),
                   "reference_estimate": ref["estimate"] if ref else None,
                   "reference_proxy_mass_kg": ({cls: v * s for cls, v in prox["active_mass_per_metre_kg"].items()} if prox and prox["reachable"] else None),
                   "reference_peak_field_t": (ref["s_min_field_m"] * ccfg.peak_field_limit_t / s) if ref and ref["reachable"] else float("nan")}
            scen.append(row)
    # closing the poles: the ampere toroids of experiment 12 with shell 1 r and different openings
    cov_rows = []
    for name, b in crossover.base.items():
        if b["family"] != "toroid" or abs(b.get("thickness_ratio", 0) - 1.0) > 1e-9:
            continue
        series = crossover.active_series(name)
        ceiling = max(r["proxy_transparent"] for r in series)
        cov_rows.append({"geometry": name, "opening_deg": b["opening_deg"], "open_sky_fraction": b["opening_fraction"],
                         "energy_factor_vs_uniform": float(closing_the_poles_factor(b["opening_deg"])),
                         "ratio_to_floor": profile_energy_ratio("ampere", 1.0, b["opening_deg"]),
                         "energy_per_metre_at_4tm_j": _energy_at_cutoff(series, 4.0), "proxy_ceiling": ceiling,
                         "low_rigidity_transmission": float(crossover.toroid_curves[name]["curve"].transmission[0]) if name in crossover.toroid_curves else float("nan")})
    cov_rows.sort(key=lambda r: r["opening_deg"])
    return BoundsResult(cfg, profiles, slab, eff, fx, scen, cov_rows, time.time() - t0)
