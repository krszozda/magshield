r"""Experiment 14: trapped protons - does a small toroidal magnet beat aluminium for a satellite in the belts?

Why this is the one small-scale case worth asking
-------------------------------------------------
Everything in experiments 10-13 says magnets are a large-habitat technology: the energy per metre grows as the square
of the rigidity to be excluded, and GCR needs 3-6 T m.  Trapped protons are different: the inner-belt spectrum is steep
and lies at 10-400 MeV (0.14-0.95 GV, 0.5-3 T m rigidity), the dose behind a thin hull is carried by 20-100 MeV
protons, and a reduction of that dose needs a few tenths of a tesla-metre.  The same exact scaling law applies
(T(R) = U(R / k), E = k^2 s E_1), so the magnet mass grows as the radius and the shell as its square, but now the
constant in front is small enough that the crossover may sit below one metre.  An azimuthal (toroidal) field has no
external dipole moment, so it exerts no torque in the geomagnetic field - the objection that kills dipole shields on
small spacecraft does not apply.

What is compared
----------------
Active: the spherical toroids of experiments 12-13 (field only, Stormer universal curves) scaled to the satellite radius;
dose proxy = proton dose equivalent (LET x Q, water) behind a water-equivalent hull layer, weighted with the orbit's
trapped-proton spectrum.  Passive: an aluminium shell of areal density t added to the same hull, straight-ahead
slowing-down with the inelastic removal of simulation.nuclear (no secondaries: for < 400 MeV protons in < 20 g/cm2 of
aluminium the secondary contribution is a 10-20 % correction, see docs/literature/trapped_protons.md).  Isotropic
incidence on both sides (the trapped flux is pancake-distributed about 90 deg pitch angle; a tumbling or orbiting
satellite averages over it, a fixed attitude does not).  Electrons are not treated: they stop in millimetres of
aluminium and their rigidity (MV) is below anything considered here.

Spectra come from simulation.benchmarks.TRAPPED_PROTON_SPECTRA (AP8/AP9 orbit averages transcribed by the literature
pass) or from a `spectra` dict passed in the config (energy_mev, integral_flux_cm2_s or differential_flux_cm2_s_mev).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import time

import numpy as np

from simulation import benchmarks as bm, gcr, passive


@dataclass
class BeltsConfig:
    orbits: tuple = ()                                   # names in TRAPPED_PROTON_SPECTRA; () = all of them
    spectra: dict | None = None                          # override / supplement the benchmark spectra
    hull_g_cm2: float = 1.0                              # water-equivalent layer the dose is scored behind (both sides)
    e_min_mev: float = 2.0
    e_max_mev: float = 1000.0
    n_e: int = 1500
    al_thicknesses_g_cm2: tuple = (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0)
    nuclear: bool = True
    radii_m: tuple = (0.3, 0.5, 1.0, 2.0, 3.0, 5.0)
    reduction_targets: tuple = (0.25, 0.5, 0.75, 0.9)
    designs: tuple = ("sph_toroid_L1_open20", "sph_toroid_L0.5_open20", "uniform_open5")
    mass_classes: dict = field(default_factory=lambda: {"ams02_class": 2.2, "conventional_lts": 4.0, "best_design_hts": 17.5})
    k_grid: tuple = tuple(np.logspace(-1.5, 2.0, 50))
    peak_field_limit_t: float = 5.0


@dataclass
class BeltsResult:
    config: BeltsConfig
    orbits: dict             # name -> {label, source, E, J, w, unshielded_dose_rate, median_energy_mev, ...}
    passive: list            # rows per orbit and thickness
    active: list             # rows per orbit, design and k
    crossover: list          # rows per orbit, target, design
    benchmarks: list         # dose-vs-Al comparisons where the literature gives them
    curves: dict             # design -> {energy_j, peak_field_t, bending_power_tm, curve}
    wall_time_s: float

    def passive_series(self, orbit: str) -> list:
        return sorted((r for r in self.passive if r["orbit"] == orbit), key=lambda r: r["thickness_g_cm2"])

    def active_series(self, orbit: str, design: str) -> list:
        return sorted((r for r in self.active if r["orbit"] == orbit and r["design"] == design), key=lambda r: r["k"])

    def crossover_row(self, orbit: str, target: float, design: str):
        return next((r for r in self.crossover if r["orbit"] == orbit and abs(r["target"] - target) < 1e-9 and r["design"] == design), None)


def differential_flux(spec: dict, energy_mev) -> np.ndarray:
    """dJ/dE [cm^-2 s^-1 MeV^-1] on `energy_mev` from a tabulated spectrum: either a differential table (log-log
    interpolation, zero outside) or an integral table J(>E) (log-log interpolation, then -d/dE)."""
    E = np.asarray(energy_mev, dtype=float)
    Et = np.asarray(spec["energy_mev"], dtype=float)
    if "differential_flux_cm2_s_mev" in spec:
        Jt = np.asarray(spec["differential_flux_cm2_s_mev"], dtype=float)
        ok = Jt > 0
        out = np.exp(np.interp(np.log(E), np.log(Et[ok]), np.log(Jt[ok]), left=-np.inf, right=-np.inf))
        return np.where((E >= Et[ok].min()) & (E <= Et[ok].max()), out, 0.0)
    from scipy.interpolate import PchipInterpolator
    It = np.asarray(spec["integral_flux_cm2_s"], dtype=float)
    ok = It > 0
    lE, lI = np.log(Et[ok]), np.minimum.accumulate(np.log(It[ok]))      # integral flux is non-increasing
    # shape-preserving (monotone) interpolant in log-log, differentiated analytically: J = -dI/dE = -(d ln I / d ln E) I / E
    f = PchipInterpolator(lE, lI, extrapolate=False)
    x = np.log(np.clip(E, Et[ok].min(), Et[ok].max()))
    J = -f.derivative()(x) * np.exp(f(x)) / np.clip(E, 1e-12, None)
    return np.where((E >= Et[ok].min()) & (E <= Et[ok].max()), np.maximum(J, 0.0), 0.0)


def _spectra(cfg: BeltsConfig) -> dict:
    spectra = dict(getattr(bm, "TRAPPED_PROTON_SPECTRA", {}))
    if cfg.spectra:
        spectra.update(cfg.spectra)
    if cfg.orbits:
        spectra = {k: spectra[k] for k in cfg.orbits}
    return spectra


def _design_curves(crossover, bounds, cfg: BeltsConfig) -> dict:
    out = {}
    for name in cfg.designs:
        if crossover is not None and name in crossover.toroid_curves:
            t = crossover.toroid_curves[name]
            out[name] = {"curve": t["curve"], "energy_j": t["energy_j"], "peak_field_t": t["peak_field_t"], "bending_power_tm": t["bending_power_tm"],
                         "label": f"spherical toroid, shell {crossover.base[name]['thickness_ratio']:g} r, openings {crossover.base[name]['opening_deg']:g} deg"}
        elif bounds is not None and name in bounds.profiles:
            p = bounds.profiles[name]
            out[name] = {"curve": p["curve"], "energy_j": p["energy_j"], "peak_field_t": p["peak_field_t"], "bending_power_tm": p["bending_power_tm"],
                         "label": f"spherical {p['profile']} field, shell {bounds.config.thickness_ratio:g} r, openings {p['opening_deg']:g} deg"}
    if not out:
        raise ValueError("no design curves found for " + ", ".join(cfg.designs))
    return out


def _k_for(ks, red, target):
    env = np.maximum.accumulate(red)
    if env.max() < target:
        return float("nan")
    i = int(np.argmax(env >= target))
    return float(ks[0]) if i == 0 else float(np.exp(np.interp(target, [env[i - 1], env[i]], [np.log(ks[i - 1]), np.log(ks[i])])))


def run_belts(crossover=None, bounds=None, cfg: BeltsConfig | None = None, progress=None) -> BeltsResult:
    t0 = time.time()
    cfg = cfg or BeltsConfig()
    spectra = _spectra(cfg)
    curves = _design_curves(crossover, bounds, cfg)
    E = np.logspace(np.log10(cfg.e_min_mev), np.log10(cfg.e_max_mev), cfg.n_e)
    R_tm = gcr.rigidity_gv(E / 1000.0) / gcr.GV_PER_TM
    w_h = gcr.spe_dose_weight_at_depth(E, cfg.hull_g_cm2)
    d_h = gcr.spe_absorbed_weight_at_depth(E, cfg.hull_g_cm2)
    layer = 0.1 if cfg.hull_g_cm2 <= 0 else 1.0
    orbits, pas, act, cross, bench = {}, [], [], [], []
    for name, spec in spectra.items():
        J = differential_flux(spec, E)
        w = J * w_h
        if not np.any(w > 0):
            continue
        tot = float(np.trapezoid(w, E))
        cum = np.cumsum(w * np.gradient(E))
        orbits[name] = {"label": spec.get("label", name), "source": spec.get("source", ""), "model": spec.get("model", ""),
                        "E_mev": E, "J_cm2_s_mev": J, "dose_weight": w,
                        "integral_flux_above_10mev_cm2_s": float(np.trapezoid(J[E >= 10], E[E >= 10])),
                        "integral_flux_above_100mev_cm2_s": float(np.trapezoid(J[E >= 100], E[E >= 100])),
                        "dose_equivalent_rate_behind_hull_sv_per_day": tot * gcr.GY_PER_MEV_PER_G / layer * 86400.0,
                        "absorbed_dose_rate_behind_hull_gy_per_day": float(np.trapezoid(J * d_h, E)) * gcr.GY_PER_MEV_PER_G / layer * 86400.0,
                        "median_dose_energy_mev": float(E[np.searchsorted(cum, 0.5 * cum[-1])]),
                        "median_dose_rigidity_tm": float(R_tm[np.searchsorted(cum, 0.5 * cum[-1])])}
        # passive: aluminium on top of the hull
        for t in cfg.al_thicknesses_g_cm2:
            s = passive.slab_transmission(E, J, t, "aluminium", cfg.hull_g_cm2, cfg.nuclear)
            pas.append({"orbit": name, "thickness_g_cm2": float(t), "reduction": 1.0 - s["dose_transmission"], "absorbed_reduction": 1.0 - s["absorbed_dose_gy"] / s["absorbed_dose_unshielded_gy"],
                        "fluence_reduction": 1.0 - s["fluence_transmission"], "cutoff_energy_mev": s["cutoff_energy_mev"],
                        "mass_kg": {f"{r:g}": passive.shell_mass_kg(r, float(t), "aluminium") for r in cfg.radii_m}})
        # active: each design, scaled currents
        for dname, d in curves.items():
            c = d["curve"]
            for k in cfg.k_grid:
                T = c.at(R_tm, k)
                red = 1.0 - float(np.trapezoid(w * T, E) / tot)
                red_abs = 1.0 - float(np.trapezoid(J * d_h * T, E) / np.trapezoid(J * d_h, E))
                act.append({"orbit": name, "design": dname, "k": float(k), "reduction": red, "absorbed_reduction": red_abs,
                            "fluence_reduction": 1.0 - float(np.trapezoid(J * T, E) / np.trapezoid(J, E)),
                            "bending_power_tm": float(k * d["bending_power_tm"]), "energy_per_metre_j": float(k**2 * d["energy_j"]),
                            "peak_field_times_s_t": float(k * d["peak_field_t"])})
        # crossover per target
        ps = sorted((r for r in pas if r["orbit"] == name), key=lambda r: r["thickness_g_cm2"])
        t_arr = np.array([r["thickness_g_cm2"] for r in ps]); red_p = np.maximum.accumulate(np.array([r["reduction"] for r in ps]))
        for target in cfg.reduction_targets:
            if red_p.max() < target:
                t_need = float("nan")
            else:
                i = int(np.argmax(red_p >= target))
                t_need = float(t_arr[0]) if i == 0 else float(np.interp(target, [red_p[i - 1], red_p[i]], [t_arr[i - 1], t_arr[i]]))
            m_al_1m = passive.shell_mass_kg(1.0, t_need, "aluminium") if np.isfinite(t_need) else float("nan")
            for dname, d in curves.items():
                ser = sorted((r for r in act if r["orbit"] == name and r["design"] == dname), key=lambda r: r["k"])
                ks = np.array([r["k"] for r in ser]); red = np.array([r["reduction"] for r in ser])
                k_need = _k_for(ks, red, target)
                row = {"orbit": name, "target": target, "design": dname, "al_thickness_g_cm2": t_need, "al_mass_1m_kg": m_al_1m, "k": k_need}
                if not np.isfinite(k_need):
                    row["reachable"] = False
                    cross.append(row)
                    continue
                E1 = k_need**2 * d["energy_j"]
                masses = {cls: E1 / (v * 1e6) * 1e3 for cls, v in cfg.mass_classes.items()}
                row.update({"reachable": True, "energy_per_metre_j": float(E1), "bending_power_tm": float(k_need * d["bending_power_tm"]),
                            "peak_field_times_s_t": float(k_need * d["peak_field_t"]), "s_min_field_m": float(k_need * d["peak_field_t"] / cfg.peak_field_limit_t),
                            "active_mass_per_metre_kg": masses,
                            "crossover_radius_m": {cls: (float(m / m_al_1m) if np.isfinite(m_al_1m) else float("inf")) for cls, m in masses.items()},
                            "masses_on_grid_kg": {f"{r:g}": {"active": {cls: m * r for cls, m in masses.items()},
                                                             "aluminium": passive.shell_mass_kg(r, t_need, "aluminium") if np.isfinite(t_need) else float("nan"),
                                                             "peak_field_t": float(k_need * d["peak_field_t"] / r)} for r in cfg.radii_m}})
                cross.append(row)
        # literature dose behind aluminium for the same environment: absolute absorbed dose at a tissue point (0.1 g/cm2 skin
        # layer, no hull) vs the published sphere-centre dose, and the depth dependence relative to 1 g/cm2
        if "dose_vs_al" in spec:
            dv = spec["dose_vs_al"]
            th = np.asarray(dv["thickness_g_cm2"], float)
            ours = np.array([passive.slab_transmission(E, J, t, "aluminium", 0.0, cfg.nuclear)["absorbed_dose_gy"] for t in th]) * 86400.0 * 365.25
            lit = np.asarray(dv["dose_gy_yr"], float)
            i_ref = int(np.argmin(np.abs(th - 1.0)))
            bench.append({"orbit": name, "thickness_g_cm2": th.tolist(), "literature_gy_yr": lit.tolist(), "ours_gy_yr": ours.tolist(),
                          "ratio_ours_to_literature": (ours / lit).tolist(), "reference_thickness_g_cm2": float(th[i_ref]),
                          "literature_relative": (lit / lit[i_ref]).tolist(), "ours_relative": (ours / ours[i_ref]).tolist(),
                          "quantity": dv.get("quantity", ""), "source": dv.get("source", "")})
        if progress:
            progress(name)
    return BeltsResult(cfg, orbits, pas, act, cross, bench, {n: {k: v for k, v in d.items()} for n, d in curves.items()}, time.time() - t0)
