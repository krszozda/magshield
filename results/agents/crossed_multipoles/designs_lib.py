"""Design library for the `crossed_multipoles` family: non-axisymmetric loop sets
with no straight field-aligned channel into the 1 m sphere. All loops use
n_segments=120, wire_radius=0.1 as required by the brief."""
import numpy as np
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField, toroidal_ring

NSEG, A = 120, 0.1


def loop(radius, current, center, normal):
    n = np.asarray(normal, float); n = n / np.linalg.norm(n)
    return CircularCurrentLoop(radius, current, np.asarray(center, float), n, n_segments=NSEG, wire_radius=A)


def pair(radius, current, axis):
    """Helmholtz pair along `axis` (loops at +-R/2, both with sense `current`)."""
    n = np.asarray(axis, float); n = n / np.linalg.norm(n)
    return [loop(radius, current, -0.5 * radius * n, n), loop(radius, current, +0.5 * radius * n, n)]


def face_pair(radius, half_side, current_minus, current_plus, axis):
    """Two loops on opposite cube faces at +-half_side along `axis`, normal = +axis,
    with independent signed currents (current_minus on the -face)."""
    n = np.asarray(axis, float); n = n / np.linalg.norm(n)
    return [loop(radius, current_minus, -half_side * n, n), loop(radius, current_plus, +half_side * n, n)]


def tetra_loops(radius, shell_radius, senses):
    verts = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
    # normal points at the centre; sense>0 = moment towards the centre
    return [loop(radius, s, shell_radius * v, -v) for v, s in zip(verts, senses)]


def toroid(n_coils, ring_r, coil_r, current):
    # rebuild with the brief's discretisation
    return [loop(l.radius, l.current, l.center, l.normal)
            for l in toroidal_ring(n_coils, ring_r, coil_r, current).fields]


DESIGNS = {}


def reg(name, **params):
    def deco(fn):
        DESIGNS[name] = (fn, params)
        return fn
    return deco


# ---- (a) two orthogonal Helmholtz pairs, unequal radii -------------------------------
def ortho_pairs(rz, rx, ratio):
    return pair(rz, 1.0, (0, 0, 1)) + pair(rx, ratio, (1, 0, 0))

for rz, rx, ratio in [(2.2, 3.0, 1.0), (2.2, 3.0, -1.0), (2.2, 3.0, 0.5), (2.2, 3.0, -0.5),
                      (2.2, 3.4, -1.0), (2.0, 3.0, -1.0), (2.2, 3.0, -2.0)]:
    reg(f"a_ortho_rz{rz}_rx{rx}_k{ratio:+}", rz=rz, rx=rx, ratio=ratio)(
        lambda rz=rz, rx=rx, ratio=ratio: ortho_pairs(rz, rx, ratio))

# ---- (b) cube of 6 loops ----------------------------------------------------------------
def cube(radius, half_side, senses):
    """senses: dict axis -> (I_minus_face, I_plus_face). Loop normal always = +axis."""
    out = []
    for ax, (im, ip) in zip([(1, 0, 0), (0, 1, 0), (0, 0, 1)], senses):
        out += face_pair(radius, half_side, im, ip, ax)
    return out

# polywell / octupole: every moment points outward (anti-Helmholtz on each axis)
reg("b_cube_polywell_r2.0_h2.4", radius=2.0, half_side=2.4, senses="outward")(
    lambda: cube(2.0, 2.4, [(-1, 1), (-1, 1), (-1, 1)]))
# three Helmholtz-type pairs, alternating pair senses (+x, -y, +z): tilted dipole far field
reg("b_cube_pairs_alt_r2.0_h2.4", radius=2.0, half_side=2.4, senses="(+,-,+)")(
    lambda: cube(2.0, 2.4, [(1, 1), (-1, -1), (1, 1)]))
# all three pairs same sense: dipole along (1,1,1)
reg("b_cube_pairs_same_r2.0_h2.4", radius=2.0, half_side=2.4, senses="(+,+,+)")(
    lambda: cube(2.0, 2.4, [(1, 1), (1, 1), (1, 1)]))
# unequal: strong z pair, weak opposed x/y pairs
reg("b_cube_pairs_z1_x-0.5_y-0.5", radius=2.0, half_side=2.4, senses="(-0.5,-0.5,+1)")(
    lambda: cube(2.0, 2.4, [(-0.5, -0.5), (-0.5, -0.5), (1, 1)]))
# z Helmholtz pair + x,y anti-Helmholtz (quadrupole) pairs: dipole + transverse cusps
reg("b_cube_zpair_xy_quad", radius=2.0, half_side=2.4, senses="z:(+,+) x,y:(-,+)")(
    lambda: cube(2.0, 2.4, [(-1, 1), (-1, 1), (1, 1)]))

# compact variants (loops closer to the sphere, stronger near field)
reg("b_cube_polywell_r1.5_h1.8", radius=1.5, half_side=1.8, senses="outward")(
    lambda: cube(1.5, 1.8, [(-1, 1), (-1, 1), (-1, 1)]))
reg("a_ortho_rz1.6_rx2.4_k-1.0", rz=1.6, rx=2.4, ratio=-1.0)(lambda: ortho_pairs(1.6, 2.4, -1.0))

reg("a_ortho_rz1.8_rx2.6_k-0.5", rz=1.8, rx=2.6, ratio=-0.5)(lambda: ortho_pairs(1.8, 2.6, -0.5))

# ---- (c) tetrahedral 4 loops -------------------------------------------------------------
reg("c_tetra_all_in_r1.8_s2.6", radius=1.8, shell=2.6, senses="(+,+,+,+)")(
    lambda: tetra_loops(1.8, 2.6, [1, 1, 1, 1]))
reg("c_tetra_2in2out_r1.8_s2.6", radius=1.8, shell=2.6, senses="(+,+,-,-)")(
    lambda: tetra_loops(1.8, 2.6, [1, 1, -1, -1]))

# ---- (d) toroidal ring + orthogonal Helmholtz pair --------------------------------------
for n, rp, k in [(8, 3.0, 1.0), (8, 3.0, 2.0), (8, 3.0, 0.5)]:
    reg(f"d_toroid{n}_xpair_r{rp}_k{k}", n_coils=n, ring_r=2.5, coil_r=1.0, pair_r=rp, pair_current_ratio=k)(
        lambda n=n, rp=rp, k=k: toroid(n, 2.5, 1.0, 1.0) + pair(rp, k, (1, 0, 0)))

# ---- reference (for same-noise comparison) ----------------------------------------------
reg("ref_capped_toroid", n_coils=8, ring_r=2.5, coil_r=1.0, cap_r=1.5, cap_z=2.0)(
    lambda: toroid(8, 2.5, 1.0, 1.0) + [loop(1.5, 1.0, (0, 0, -2.0), (0, 0, 1)), loop(1.5, 1.0, (0, 0, 2.0), (0, 0, 1))])


def build(name):
    fn, params = DESIGNS[name]
    return SuperposedField(fn()), params


def describe(field):
    from simulation.inductance import loops_of
    ref = max(abs(l.current) for l in loops_of(field))
    return [{"radius": float(l.radius), "center": [round(float(c), 4) for c in l.center],
             "normal": [round(float(c), 4) for c in l.normal], "current_ratio": round(float(l.current / ref), 4)}
            for l in loops_of(field)]
