"""Usage: run_eval.py <n_samples> <design> [<design> ...]  -- appends results to runs.jsonl"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
import sys, json, time
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from simulation.evaluate_design import evaluate_design
from designs_lib import build, describe
OUT = os.path.join(HERE, "runs.jsonl")
ns = int(sys.argv[1])
for name in sys.argv[2:]:
    field, params = build(name)
    res = evaluate_design(field, label=f"crossed_multipoles/{name}", energy_mj=100.0, n_samples=ns, seed=0)
    res["params"] = dict(params, n_samples=ns, seed=0, loops=describe(field))
    with open(OUT, "a") as fh:
        fh.write(json.dumps(res) + "\n")
    print(f"{name:38s} ns={ns} feas={res['feasible']} peak={res['peak_conductor_field_t']:.2f} "
          f"mag={res['magnetic_only_reduction']:+.3f} abs={res['absorbing_reduction']:+.3f} t={res['wall_time_s']:.0f}s", flush=True)
