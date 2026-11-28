#!/usr/bin/env python
"""Topology optimisation: capped toroid at fixed stored energy and bounded peak field.

    python optimize.py                # ~5-10 min, writes results/optimization.json and 13_optimization.png
    python optimize.py --quick        # smaller budget

Design variables (capped toroid around a protected sphere of radius r_p):
    ring_radius      distance of the toroidal coil centres from the axis
    coil_radius      radius of each toroidal coil
    cap_distance     axial position of the two end-cap loops
    cap_ratio        end-cap current / toroidal coil current
    (n_coils fixed)
Fixed: stored energy E (currents rescaled), conductor radius, protected radius.
Objective: dose-proxy-weighted transmission (lower is better), conductor absorbing.
Constraints (penalised): coils clear of the sphere, adjacent coils not overlapping,
caps clear of the ring coils, peak conductor field <= B_max.

Method: Latin-hypercube screening followed by Nelder-Mead from the best point,
with common random numbers (fixed seed) so the Monte-Carlo objective is a
deterministic function of the design.  Each evaluation builds a 61^3 grid of
the field and runs the time-reversal solver at 7 rigidities.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc

from simulation import gcr, inductance as ind, stormer
from simulation.grid_field import GridField
from simulation.integrator import SphericalRegion
from simulation.magnetic_field import capped_toroid


@dataclass
class OptConfig:
    protected_radius: float = 1.0
    energy_mj: float = 100.0
    b_max_t: float = 20.0
    conductor_radius: float = 0.1
    n_coils: int = 8
    bounds: tuple = ((1.8, 3.5), (0.5, 1.6), (1.2, 3.5), (0.0, 2.0))     # ring_radius, coil_radius, cap_distance, cap_ratio
    rigidities_tm: tuple = tuple(np.logspace(-1, 1, 7))
    n_samples: int = 300
    seed: int = 0
    n_screen: int = 16
    n_refine: int = 24
    grid_n: int = 61
    grid_half_extent: float = 5.0
    n_segments: int = 120
    phi_gv: float = 0.55
    objective: str = "gcr_dose"          # "gcr_dose": GCR dose proxy, absorbing conductor (v0.4);
                                         # "spe_bfo": October 1989 BFO-depth dose proxy, TRANSPARENT conductor
                                         #            (deflection only) with a habitat-field penalty above b_habitat_max_t
    spe_event: str = "oct1989"
    tissue_depth_g_cm2: float = 5.0
    b_habitat_max_t: float = 2.0


@dataclass
class Evaluation:
    x: list
    objective: float
    dose_weighted_transmission: float
    flux_weighted_transmission: float
    peak_field_t: float
    penalty: float
    feasible: bool
    curve: list
    wall_time_s: float
    spe_dose_weighted_transmission: float = float("nan")
    habitat_field_max_t: float = float("nan")


def geometry_penalty(x, cfg: OptConfig, base=None) -> float:
    """Quadratic penalties: coils clear of the protected sphere, conductors not
    overlapping (actual minimum centre-line separation of the built loops)."""
    ring_r, coil_r, cap_d, cap_ratio = x
    a = cfg.conductor_radius
    pen = 0.0
    gap_sphere = (ring_r - coil_r - a) - (cfg.protected_radius + 0.05)
    pen += max(0.0, -gap_sphere) ** 2 * 100
    pen += max(0.0, (cfg.protected_radius + a + 0.05) - cap_d) ** 2 * 100          # caps clear of the sphere
    if base is None:
        base = build(x, cfg, scale=False)
    sep = ind.min_conductor_separation(base)
    pen += max(0.0, (2 * a + 0.05) - sep) ** 2 * 100
    return pen


def build(x, cfg: OptConfig, scale: bool = True):
    ring_r, coil_r, cap_d, cap_ratio = x
    cap_r = max(ring_r - coil_r, cfg.protected_radius + 0.2)     # cap radius: close the axial channel
    base = capped_toroid(cfg.n_coils, ring_r, coil_r, 1e6, cap_radius=cap_r, cap_distance=cap_d,
                         cap_current=1e6 * max(cap_ratio, 1e-9), n_segments=cfg.n_segments, wire_radius=cfg.conductor_radius)
    return ind.scale_to_energy(base, cfg.energy_mj * 1e6) if scale else base


def evaluate(x, cfg: OptConfig, cache: dict) -> Evaluation:
    key = tuple(np.round(x, 4))
    if key in cache:
        return cache[key]
    t0 = time.time()
    base = build(x, cfg, scale=False)
    pen = geometry_penalty(x, cfg, base)
    if pen > 1.0:       # grossly infeasible: do not spend a simulation on it
        ev = Evaluation(list(map(float, x)), 2.0 + pen, float("nan"), float("nan"), float("nan"), pen, False, [], 0.0)
        cache[key] = ev
        return ev
    field = ind.scale_to_energy(base, cfg.energy_mj * 1e6)
    peak = ind.peak_conductor_field(field)
    pen += max(0.0, (peak - cfg.b_max_t) / cfg.b_max_t) ** 2 * 10
    grid = GridField(field, cfg.grid_half_extent, cfg.grid_n)
    region = SphericalRegion((0, 0, 0), cfg.protected_radius)
    mode = "transparent" if cfg.objective == "spe_bfo" else "absorb"
    curve = [stormer.transmission(grid, region, R, n_samples=cfg.n_samples, seed=cfg.seed, max_steps=20000, conductor_mode=mode)
             for R in cfg.rigidities_tm]
    Rs = [t.rigidity_tm for t in curve]
    Ts = [t.transmission for t in curve]
    dose = gcr.dose_weighted_transmission(Rs, Ts, cfg.phi_gv)["weighted_transmission"]
    flux = gcr.flux_weighted_transmission(Rs, Ts, cfg.phi_gv)["weighted_transmission"]
    hab = ind.habitat_field(field, cfg.protected_radius)["max_t"]
    spe = float("nan")
    if cfg.objective == "spe_bfo":
        spe = gcr.spe_weighted_transmission(Rs, Ts, cfg.spe_event, tissue_depth_g_cm2=cfg.tissue_depth_g_cm2)["dose_weighted_transmission"]
        pen += max(0.0, (hab - cfg.b_habitat_max_t) / cfg.b_habitat_max_t) ** 2 * 10
        obj = spe + pen
    elif cfg.objective == "gcr_dose":
        obj = dose + pen
    else:
        raise ValueError(f"unknown objective {cfg.objective!r}")
    ev = Evaluation(list(map(float, x)), obj, dose, flux, peak, pen, pen < 1e-6, list(zip(Rs, Ts)), time.time() - t0, spe, hab)
    cache[key] = ev
    return ev


def run(cfg: OptConfig, log=print) -> dict:
    cache: dict = {}
    history: list[Evaluation] = []

    def f(x):
        ev = evaluate(np.asarray(x, dtype=float), cfg, cache)
        if not history or history[-1] is not ev:
            history.append(ev)
        extra = "" if cfg.objective != "spe_bfo" else f"  SPE-BFO-T {ev.spe_dose_weighted_transmission:.3f}  B_hab {ev.habitat_field_max_t:4.2f} T"
        log(f"  x = ({ev.x[0]:.2f}, {ev.x[1]:.2f}, {ev.x[2]:.2f}, {ev.x[3]:.2f})  dose-T {ev.dose_weighted_transmission:.3f}  "
            f"flux-T {ev.flux_weighted_transmission:.3f}{extra}  peak {ev.peak_field_t:5.1f} T  penalty {ev.penalty:.3f}  "
            f"obj {ev.objective:.3f}  ({ev.wall_time_s:.0f} s)")
        return ev.objective

    lo = np.array([b[0] for b in cfg.bounds])
    hi = np.array([b[1] for b in cfg.bounds])
    sampler = qmc.LatinHypercube(d=len(cfg.bounds), seed=cfg.seed)
    X = lo + sampler.random(cfg.n_screen) * (hi - lo)
    # include the hand-designed reference of experiments 7-8 (ring 2.5, coil 1.0, caps at 2.0, ratio 1)
    X = np.vstack([[2.5, 1.0, 2.0, 1.0], X])
    log(f"Screening {len(X)} designs ...")
    vals = [f(x) for x in X]
    best = X[int(np.argmin(vals))]
    log(f"Refining from {best} with Nelder-Mead ({cfg.n_refine} evaluations) ...")
    res = minimize(f, best, method="Nelder-Mead",
                   options={"maxfev": cfg.n_refine, "xatol": 0.02, "fatol": 2e-3, "initial_simplex": None})
    x_best = np.clip(res.x, lo, hi)
    ev_best = evaluate(x_best, cfg, cache)
    ref = evaluate(np.array([2.5, 1.0, 2.0, 1.0]), cfg, cache)
    return {"config": {k: (list(v) if isinstance(v, tuple) else v) for k, v in asdict(cfg).items()},
            "reference": asdict(ref), "best": asdict(ev_best),
            "history": [asdict(e) for e in history], "n_evaluations": len(cache)}


def interception_bracket(result: dict, cfg: OptConfig) -> dict:
    """Transparent-conductor upper bound for the reference and the best design."""
    out = {}
    region = SphericalRegion((0, 0, 0), cfg.protected_radius)
    for key in ("reference", "best"):
        x = result[key]["x"]
        grid = GridField(build(x, cfg), cfg.grid_half_extent, cfg.grid_n)
        curve = [stormer.transmission(grid, region, R, n_samples=cfg.n_samples, seed=cfg.seed, max_steps=20000,
                                      conductor_mode="transparent") for R in cfg.rigidities_tm]
        Rs, Ts = [t.rigidity_tm for t in curve], [t.transmission for t in curve]
        out[key] = {"transmission": list(zip(Rs, Ts)),
                    "dose_weighted_transmission": gcr.dose_weighted_transmission(Rs, Ts, cfg.phi_gv)["weighted_transmission"],
                    "flux_weighted_transmission": gcr.flux_weighted_transmission(Rs, Ts, cfg.phi_gv)["weighted_transmission"]}
    return out


def _save(result, out: Path):
    spe = result["config"].get("objective") == "spe_bfo"
    stem, fig = ("optimization_spe", "16_optimization_spe.png") if spe else ("optimization", "13_optimization.png")
    def _default(o):
        if isinstance(o, np.bool_):
            return bool(o)
        return float(o) if isinstance(o, np.floating) else str(o)
    (out / f"{stem}.json").write_text(json.dumps(result, indent=2, default=_default))
    from visualization.plots import plot_optimization
    plot_optimization(result, out / fig)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--bracket-only", action="store_true", help="only add the transparent-conductor bracket to an existing optimization.json")
    ap.add_argument("--objective", default="gcr_dose", choices=("gcr_dose", "spe_bfo"),
                    help="gcr_dose: GCR dose proxy with absorbing coils (default); spe_bfo: Oct 1989 BFO-depth dose, deflection only, |B| in habitat <= 2 T")
    args = ap.parse_args(argv)
    cfg = OptConfig(objective=args.objective)
    if args.quick:
        cfg.n_screen, cfg.n_refine, cfg.n_samples, cfg.grid_n = 6, 8, 150, 41
        cfg.rigidities_tm = tuple(np.logspace(-1, 1, 5))
    out = Path(args.out)
    out.mkdir(exist_ok=True, parents=True)
    t0 = time.time()
    if args.bracket_only:
        result = json.loads((out / "optimization.json").read_text())
        c = result["config"]
        for k, v in c.items():
            if hasattr(cfg, k):
                setattr(cfg, k, tuple(v) if isinstance(v, list) else v)
    else:
        result = run(cfg)
    if cfg.objective != "spe_bfo":          # the SPE objective already uses a transparent conductor
        result["transparent_bracket"] = interception_bracket(result, cfg)
    _save(result, out)
    b, r = result["best"], result["reference"]
    print(f"\nBest design: ring {b['x'][0]:.2f} m, coil {b['x'][1]:.2f} m, caps at ±{b['x'][2]:.2f} m, cap/coil current {b['x'][3]:.2f}")
    if cfg.objective == "spe_bfo":
        print(f"  Oct 1989 BFO-dose transmission, deflection only: {b['spe_dose_weighted_transmission']:.3f} (reference design "
              f"{r['spe_dose_weighted_transmission']:.3f}); |B| in habitat {b['habitat_field_max_t']:.2f} T (reference {r['habitat_field_max_t']:.2f} T); "
              f"peak field {b['peak_field_t']:.1f} T, feasible {b['feasible']}")
    else:
        tb = result["transparent_bracket"]
        print(f"  dose-proxy transmission {b['dose_weighted_transmission']:.3f} (reference design {r['dose_weighted_transmission']:.3f}), "
              f"peak field {b['peak_field_t']:.1f} T, feasible {b['feasible']}")
        print(f"  transparent-conductor bound: best {tb['best']['dose_weighted_transmission']:.3f}, reference {tb['reference']['dose_weighted_transmission']:.3f}")
    print(f"Done in {time.time() - t0:.0f} s, {result['n_evaluations']} distinct evaluations.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
