import os
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
import json, sys
D = HERE + "/"
rows = [json.loads(l) for l in open(D + "runs.jsonl")]
json.dump(rows, open(D + "designs.json", "w"), indent=1)
rows.sort(key=lambda r: (-r["params"]["n_samples"], -r["magnetic_only_reduction"]))
print("| variant | n | feasible | peak T | magnetic-only reduction | absorbing reduction |")
print("|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r['label'].split('/')[1]} | {r['params']['n_samples']} | {'yes' if r['feasible'] else 'NO'} | "
          f"{r['peak_conductor_field_t']:.1f} | {r['magnetic_only_reduction']:+.3f} | {r['absorbing_reduction']:+.3f} |")
if "--curves" in sys.argv:
    for r in rows:
        print(r['label'].split('/')[1], r['params']['n_samples'], "T_transparent:", [round(t, 2) for t in r["transparent"]["transmission"]],
              "T_absorb:", [round(t, 2) for t in r["absorb"]["transmission"]])
