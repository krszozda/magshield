"""One-call evaluation of an arbitrary coil design, used by the optimiser and by
design-exploration agents so that every proposal is scored the same way.

    from simulation.evaluate_design import evaluate_design
    result = evaluate_design(field, label="my idea")     # field: any MagneticField built from loops

What it does (all at FIXED stored energy, default 100 MJ):
  1. rescales all currents so the stored energy (inductance matrix) equals the target;
  2. checks geometry: every conductor >= `clearance` from the protected sphere, no two
     conductors overlapping (actual minimum centre-line separation >= 2 a + clearance);
  3. peak field on the conductor surfaces (must be <= b_max for feasibility);
  4. time-reversal transmission T(R) at `rigidities` with the conductor ABSORBING and
     again TRANSPARENT (upper bound; pure magnetic effect);
  5. GCR proton-flux and dose-proxy weighted transmission for both;
  6. SPE weighting (August 1972, King fit) for both modes, and the field inside the
     habitat (max / mean / centre; ICNIRP ceiling 2 T);
  7. returns a JSON-serialisable dict.  `magnetic_only_reduction` = 1 - dose-proxy
     transmission with a transparent conductor is the honest figure of merit for
     GCR deflection; `spe_magnetic_only_reduction` the same for the August 1972 event
     at the skin, `spe_bfo_magnetic_only_reduction` for the October 1989 event at
     blood-forming-organ depth (5 g/cm2 of tissue; the SPE limit organ - the skin
     proxy flatters any coil below ~1.3 T m, see docs/physics.md 7.5);
     `absorbing_reduction` includes coil interception (secondaries not modelled).
"""

from __future__ import annotations

import time

import numpy as np

from simulation import gcr, inductance as ind, stormer
from simulation.grid_field import GridField
from simulation.integrator import SphericalRegion

DEFAULT_RIGIDITIES = tuple(np.logspace(-1, 1, 7))


def evaluate_design(field, label: str = "", energy_mj: float = 100.0, protected_radius: float = 1.0,
                    b_max_t: float = 20.0, clearance: float = 0.05, rigidities_tm=DEFAULT_RIGIDITIES,
                    n_samples: int = 300, seed: int = 0, grid_n: int = 61, grid_half_extent: float | None = None,
                    phi_gv: float = 0.55, use_grid: bool = True, max_steps: int = 20000, both_modes: bool = True) -> dict:
    t0 = time.time()
    loops = ind.loops_of(field)
    if not loops:
        raise ValueError("the design must be built from CircularCurrentLoop objects")
    a = max(l.wire_radius for l in loops)
    region = SphericalRegion((0.0, 0.0, 0.0), protected_radius)
    # geometry checks on the unscaled design
    pts = np.vstack([l._seg_points for l in loops])
    sphere_gap = float(np.min(np.linalg.norm(pts, axis=1)) - a - protected_radius)
    sep = ind.min_conductor_separation(field) if len(loops) > 1 else float("inf")
    geometry_ok = sphere_gap >= clearance and sep >= 2 * a + clearance
    scaled = ind.scale_to_energy(field, energy_mj * 1e6)
    peak = ind.peak_conductor_field(scaled)
    extent = grid_half_extent or float(np.max(np.linalg.norm(pts, axis=1)) + 1.0)
    f_eval = GridField(scaled, extent, grid_n) if use_grid else scaled
    hab = ind.habitat_field(scaled, protected_radius)
    out = {
        "label": label, "energy_mj": energy_mj, "n_loops": len(loops), "conductor_radius_m": a,
        "habitat_field_max_t": hab["max_t"], "habitat_field_mean_t": hab["mean_t"], "habitat_field_center_t": hab["center_t"],
        "crew_field_ok": bool(hab["max_t"] <= 2.0),
        "current_scale": float(np.sqrt(energy_mj * 1e6 / ind.stored_energy(field))),
        "currents_A": [float(l.current) for l in ind.loops_of(scaled)],
        "sphere_gap_m": sphere_gap, "min_conductor_separation_m": sep, "geometry_ok": bool(geometry_ok),
        "peak_conductor_field_t": peak, "field_ok": bool(peak <= b_max_t), "feasible": bool(geometry_ok and peak <= b_max_t),
        "virial_mass_cfrp_kg": ind.virial_mass_bound(energy_mj * 1e6, 5e5),
        "magnet_mass_estimate_kg": ind.magnet_mass_estimates_kg(energy_mj * 1e6),
        "field_credible": bool(peak <= ind.CREDIBLE_PEAK_FIELD_T),
        "rigidities_tm": [float(r) for r in rigidities_tm],
    }
    for mode in (("absorb", "transparent") if both_modes else ("absorb",)):
        curve = [stormer.transmission(f_eval, region, R, n_samples=n_samples, seed=seed, max_steps=max_steps,
                                      conductor_mode=mode) for R in rigidities_tm]
        Rs, Ts = [t.rigidity_tm for t in curve], [t.transmission for t in curve]
        out[mode] = {
            "transmission": Ts, "ci95": [list(t.transmission_ci95) for t in curve],
            "coil_hits": [t.forbidden_coil for t in curve], "trapped": [t.trapped for t in curve],
            "flux_weighted_transmission": gcr.flux_weighted_transmission(Rs, Ts, phi_gv)["weighted_transmission"],
            "dose_weighted_transmission": gcr.dose_weighted_transmission(Rs, Ts, phi_gv)["weighted_transmission"],
            "spe_king1972": gcr.spe_weighted_transmission(Rs, Ts, "king1972"),
            "spe_oct1989_skin": gcr.spe_weighted_transmission(Rs, Ts, "oct1989"),
            "spe_oct1989_bfo": gcr.spe_weighted_transmission(Rs, Ts, "oct1989", tissue_depth_g_cm2=5.0),
        }
    out["absorbing_reduction"] = 1 - out["absorb"]["dose_weighted_transmission"]
    out["spe_absorbing_reduction"] = 1 - out["absorb"]["spe_king1972"]["dose_weighted_transmission"]
    if both_modes:
        out["magnetic_only_reduction"] = 1 - out["transparent"]["dose_weighted_transmission"]
        out["spe_magnetic_only_reduction"] = 1 - out["transparent"]["spe_king1972"]["dose_weighted_transmission"]
        out["spe_bfo_magnetic_only_reduction"] = 1 - out["transparent"]["spe_oct1989_bfo"]["dose_weighted_transmission"]
    out["wall_time_s"] = time.time() - t0
    return out
