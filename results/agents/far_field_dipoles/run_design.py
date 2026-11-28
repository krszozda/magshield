"""Run one far_field_dipoles design: python run_design.py <name> <n_samples> <use_grid 0/1> '<json loops>'
loops: list of {"radius":..,"current":..,"center":[..],"normal":[..]}.  Result -> runs/<name>.json"""
import json, sys, os
sys.path.insert(0, os.getcwd())
from simulation.evaluate_design import evaluate_design
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField

name, n_samples, use_grid, spec = sys.argv[1], int(sys.argv[2]), bool(int(sys.argv[3])), json.loads(sys.argv[4])
field = SuperposedField([CircularCurrentLoop(l["radius"], l["current"], l["center"], l["normal"],
                                             n_segments=120, wire_radius=0.1) for l in spec])
res = evaluate_design(field, label=f"far_field_dipoles/{name}", energy_mj=100.0, n_samples=n_samples, use_grid=use_grid)
res["params"] = {"name": name, "n_samples": n_samples, "use_grid": use_grid, "loops": spec,
                 "n_segments": 120, "wire_radius": 0.1, "seed": 0}
out = os.path.join("results/agents/far_field_dipoles/runs", f"{name}.json")
json.dump(res, open(out, "w"), indent=1)
print(f"{name:28s} feas={res['feasible']!s:5s} peak={res['peak_conductor_field_t']:5.2f}T gap={res['sphere_gap_m']:.2f} "
      f"mag={res['magnetic_only_reduction']:+.3f} abs={res['absorbing_reduction']:+.3f} t={res['wall_time_s']:.0f}s")
