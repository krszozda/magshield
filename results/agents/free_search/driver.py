"""free_search: unbiased random search over 3-6 loop designs (see report.md).

Usage (from repo root):
    .venv/bin/python results/agents/free_search/driver.py stage1   # 18 random feasible designs, n_samples=150
    .venv/bin/python results/agents/free_search/driver.py stage2   # best 2 at 300 + local perturbations at 300
Every scored design is appended to designs.json (with its parameters under "params").
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.getcwd())
from simulation import inductance as ind  # noqa: E402
from simulation.evaluate_design import evaluate_design  # noqa: E402
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "designs.json")
SEED = 20261125
MIN_DIST_ORIGIN = 1.0 + 0.1 + 0.05      # sphere + conductor radius + clearance
MIN_SEP = 0.25                           # 2*0.1 + 0.05
RATIOS = (-1.0, -0.5, 0.5, 1.0)
WORKERS = 5


def build(params):
    return SuperposedField([CircularCurrentLoop(l["radius"], l["ratio"], l["center"], l["normal"],
                                                n_segments=120, wire_radius=0.1) for l in params["loops"]])


def geometry_feasible(field):
    pts = np.vstack([l._seg_points for l in ind.loops_of(field)])
    if np.min(np.linalg.norm(pts, axis=1)) < MIN_DIST_ORIGIN:
        return False, "sphere"
    if ind.min_conductor_separation(field) < MIN_SEP:
        return False, "overlap"
    return True, ""


def peak_feasible(field):
    scaled = ind.scale_to_energy(field, 100e6)
    return ind.peak_conductor_field(scaled)


def unit(v):
    return v / np.linalg.norm(v)


def random_design(rng, idx):
    n = int(rng.integers(3, 7))
    normal_mode = ["radial", "tangential", "random"][int(rng.integers(0, 3))]
    loops = []
    for _ in range(n):
        d = unit(rng.normal(size=3))
        shell = float(rng.uniform(2.0, 3.5))
        center = d * shell
        if normal_mode == "radial":
            nrm = d.copy()
        elif normal_mode == "tangential":
            t = rng.normal(size=3)
            nrm = unit(t - np.dot(t, d) * d)
        else:
            nrm = unit(rng.normal(size=3))
        loops.append({"radius": round(float(rng.uniform(0.6, 1.5)), 3),
                      "center": [round(float(x), 3) for x in center],
                      "normal": [round(float(x), 3) for x in nrm],
                      "ratio": float(RATIOS[int(rng.integers(0, 4))])})
    return {"id": f"rand{idx:02d}", "n_loops": n, "normal_mode": normal_mode, "loops": loops}


def perturb(rng, base, idx, tag):
    loops = []
    for l in base["loops"]:
        c = np.asarray(l["center"]) + rng.normal(scale=0.15, size=3)
        nrm = unit(np.asarray(l["normal"]) + rng.normal(scale=0.15, size=3))
        r = float(np.clip(l["radius"] * np.exp(rng.normal(scale=0.08)), 0.6, 1.5))
        loops.append({"radius": round(r, 3), "center": [round(float(x), 3) for x in c],
                      "normal": [round(float(x), 3) for x in nrm], "ratio": l["ratio"]})
    return {"id": f"{tag}_p{idx}", "n_loops": len(loops), "normal_mode": base["normal_mode"],
            "parent": base["id"], "loops": loops}


def sample_feasible(rng, make, n_wanted, rejects):
    out, idx = [], 0
    while len(out) < n_wanted:
        p = make(rng, idx)
        idx += 1
        ok, why = geometry_feasible(build(p))
        if not ok:
            rejects[why] = rejects.get(why, 0) + 1
            continue
        peak = peak_feasible(build(p))
        if peak > 20.0:
            rejects["peak>20T"] = rejects.get("peak>20T", 0) + 1
            continue
        p["prescreen_peak_t"] = round(peak, 2)
        out.append(p)
    rejects["drawn"] = rejects.get("drawn", 0) + idx
    return out


def score(args):
    params, n_samples = args
    res = evaluate_design(build(params), label=f"free_search/{params['id']}", energy_mj=100.0, n_samples=n_samples, seed=0)
    res["params"] = dict(params, n_samples=n_samples)
    return res


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else []


def save(results):
    json.dump(results, open(OUT, "w"), indent=1)


def run(batch, n_samples):
    results = load()
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as ex:
        for res in ex.map(score, [(p, n_samples) for p in batch]):
            results.append(res)
            save(results)
            print(f"{res['label']:28s} feas={res['feasible']!s:5s} peak={res['peak_conductor_field_t']:6.2f} T "
                  f"mag={res['magnetic_only_reduction']:+.3f} abs={res['absorbing_reduction']:+.3f} "
                  f"({res['wall_time_s']:.0f} s)", flush=True)
    print(f"batch wall time {time.time() - t0:.0f} s")


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "stage1":
        rng = np.random.default_rng(SEED)
        rejects = {}
        batch = sample_feasible(rng, random_design, 18, rejects)
        json.dump(rejects, open(os.path.join(HERE, "rejects_stage1.json"), "w"))
        print("rejects:", rejects)
        for p in batch:
            print(p["id"], p["n_loops"], p["normal_mode"], "peak", p["prescreen_peak_t"])
        run(batch, 150)
    elif stage == "stage2":
        results = [r for r in load() if r["params"]["n_samples"] == 150]
        results.sort(key=lambda r: -r["magnetic_only_reduction"])
        best, second = results[0]["params"], results[1]["params"]
        rng = np.random.default_rng(SEED + 1)
        rejects = {}
        pert_best = sample_feasible(rng, lambda g, i: perturb(g, best, i, best["id"]), 3, rejects)
        pert_second = sample_feasible(rng, lambda g, i: perturb(g, second, i, second["id"]), 2, rejects)
        json.dump(rejects, open(os.path.join(HERE, "rejects_stage2.json"), "w"))
        print("rejects:", rejects)
        b300 = dict(best, id=best["id"] + "_re300")
        s300 = dict(second, id=second["id"] + "_re300")
        run([b300, s300] + pert_best + pert_second, 300)
