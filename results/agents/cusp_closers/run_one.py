"""Evaluate one named variant of the cusp_closers family and append to designs.json.
Usage: .venv/bin/python results/agents/cusp_closers/run_one.py <variant> <n_samples>
Run from the repo root.  Geometry definitions live in designs.py."""
import json, sys, os, fcntl, time
sys.path.insert(0, os.getcwd())
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simulation.evaluate_design import evaluate_design
import designs as D

name, n = sys.argv[1], int(sys.argv[2])
use_grid = not (len(sys.argv) > 3 and sys.argv[3] == "exact")
field, params = D.build(name)
res = evaluate_design(field, label=f"cusp_closers/{name}", energy_mj=100.0, n_samples=n, seed=0, use_grid=use_grid)
params["use_grid"] = use_grid
params["n_samples"] = n
res["params"] = params
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "designs.json")
with open(out, "a+") as f:
    fcntl.flock(f, fcntl.LOCK_EX)
    f.seek(0)
    txt = f.read().strip()
    data = json.loads(txt) if txt else []
    data.append(res)
    f.seek(0); f.truncate(); json.dump(data, f, indent=1)
    fcntl.flock(f, fcntl.LOCK_UN)
print(f"{name:28s} n={n:3d} feas={res['feasible']!s:5s} gap={res['sphere_gap_m']:.3f} sep={res['min_conductor_separation_m']:.3f} "
      f"peak={res['peak_conductor_field_t']:5.2f}T  mag={res['magnetic_only_reduction']:+.3f}  abs={res['absorbing_reduction']:+.3f}  "
      f"T_transp={[round(t,2) for t in res['transparent']['transmission']]}  t={res['wall_time_s']:.0f}s")
