import sys, os, numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simulation import inductance as ind
import designs as D
names = sys.argv[1:] or list(D.VARIANTS)
print(f"{'variant':24s} {'nL':>3s} {'gap':>6s} {'sep':>6s} {'peakT':>6s} {'Bpole':>6s} {'Bthr':>6s} {'Beq':>6s} ok")
for nme in names:
    f, p = D.build(nme)
    loops = ind.loops_of(f); a = 0.1
    pts = np.vstack([l._seg_points for l in loops])
    gap = float(np.min(np.linalg.norm(pts, axis=1)) - a - 1.0)
    sep = ind.min_conductor_separation(f) if len(loops) > 1 else float("inf")
    sc = ind.scale_to_energy(f, 1e8)
    peak = ind.peak_conductor_field(sc)
    zs = np.linspace(1.0, 4.0, 61); Bz = np.linalg.norm(sc.B(np.c_[np.zeros_like(zs), np.zeros_like(zs), zs]), axis=1)
    Beq = float(np.linalg.norm(sc.B(np.array([[1.0, 0, 0]]))))
    ok = gap >= 0.05 and sep >= 2 * a + 0.05 and peak <= 20
    print(f"{nme:24s} {len(loops):3d} {gap:6.3f} {sep:6.3f} {peak:6.2f} {Bz[0]:6.2f} {Bz.max():6.2f} {Beq:6.2f} {'OK' if ok else 'NO'}")
