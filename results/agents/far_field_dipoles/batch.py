"""python batch.py <spec.tsv> [workers]  — rows: name \t n_samples \t use_grid \t loops-json; one process per design."""
import json, sys, os, subprocess
from concurrent.futures import ThreadPoolExecutor
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
def run(r):
    p = subprocess.run([sys.executable, "results/agents/far_field_dipoles/run_design.py", *r], capture_output=True, text=True)
    return p.stdout.strip() or p.stderr.strip()[-400:]
with ThreadPoolExecutor(workers) as ex:
    for line in ex.map(run, rows):
        print(line, flush=True)
