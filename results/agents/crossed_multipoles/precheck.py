import os
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
import sys, numpy as np
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
from simulation import inductance as ind
from designs_lib import DESIGNS, build
names = sys.argv[1:] or list(DESIGNS)
print(f"{'design':38s} {'gap':>6s} {'sep':>6s} {'peakT':>6s} ok")
for n in names:
    f, _ = build(n)
    loops = ind.loops_of(f)
    pts = np.vstack([l._seg_points for l in loops])
    gap = float(np.min(np.linalg.norm(pts, axis=1)) - 0.1 - 1.0)
    sep = ind.min_conductor_separation(f)
    peak = ind.peak_conductor_field(ind.scale_to_energy(f, 100e6))
    ok = gap >= 0.05 and sep >= 0.25 and peak <= 20
    print(f"{n:38s} {gap:6.2f} {sep:6.2f} {peak:6.2f} {'OK' if ok else 'FAIL'}")
