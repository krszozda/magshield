"""Geometry definitions for the cusp_closers family.  Every design is a list of
CircularCurrentLoop(radius, current, centre, normal, n_segments=120, wire_radius=0.1).
Currents are ratios only: evaluate_design rescales them to 100 MJ."""
import numpy as np
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField

NSEG, A = 120, 0.1


def loop(radius, current, centre, normal):
    n = np.asarray(normal, float); n = n / np.linalg.norm(n)
    return CircularCurrentLoop(radius, current, np.asarray(centre, float), n, n_segments=NSEG, wire_radius=A)


def tilted_ring(n, rho, rc, z0, tilt_deg, current, phase_deg=0.0):
    """n coils on a circle of radius rho at height z0; each coil's axis is the local
    azimuthal direction rotated by tilt_deg about the local radial axis
    (tilt 0 = toroidal field coil, tilt 90 = all axes along z)."""
    t = np.radians(tilt_deg); out = []
    for k in range(n):
        phi = 2 * np.pi * k / n + np.radians(phase_deg)
        e_phi = np.array([-np.sin(phi), np.cos(phi), 0.0])
        normal = np.cos(t) * e_phi + np.sin(t) * np.array([0, 0, 1.0])
        out.append(loop(rc, current, (rho * np.cos(phi), rho * np.sin(phi), z0), normal))
    return out


def caps(rc, z, cur_top, cur_bot):
    return [loop(rc, cur_top, (0, 0, z), (0, 0, 1)), loop(rc, cur_bot, (0, 0, -z), (0, 0, 1))]


REF = dict(n=8, rho=2.5, rc=1.0, cap_r=1.5, cap_z=2.0)


def ring(cur=1.0, **kw):
    p = {**REF, **kw}
    return tilted_ring(p["n"], p["rho"], p["rc"], 0.0, 0.0, cur)


VARIANTS = {
    # reference (brief: mag 0.002, abs 0.131, peak 5.9 T at n=300)
    "ref": lambda: (ring() + caps(1.5, 2.0, 1, 1), dict(idea="reference", desc="8-coil ring 2.5/1.0 + caps 1.5 m at +-2.0, equal co-directed currents")),
    # (b) end caps with reversed / larger current
    "b_caps_anti": lambda: (ring() + caps(1.5, 2.0, 1, -1), dict(idea="b", desc="caps anti-directed (spindle cusp), |cap|=1x")),
    "b_caps_x3": lambda: (ring() + caps(1.5, 2.0, 3, 3), dict(idea="b", desc="caps co-directed 3x ring current")),
    "b_caps_x6": lambda: (ring() + caps(1.5, 2.0, 6, 6), dict(idea="b", desc="caps co-directed 6x ring current")),
    "b_small_caps_x4": lambda: (ring() + caps(0.8, 2.0, 4, 4), dict(idea="b", desc="small caps 0.8 m at +-2.0, 4x: mirror throat")),
    "b_small_caps_x8": lambda: (ring() + caps(0.8, 2.0, 8, 8), dict(idea="b", desc="small caps 0.8 m at +-2.0, 8x: strong mirror throat")),
    "b_small_caps_anti_x4": lambda: (ring() + caps(0.8, 2.0, 4, -4), dict(idea="b", desc="small caps 0.8 m anti-directed 4x (point cusps at poles)")),
    # (c) Helmholtz-like pairs at the poles (co-directed, high current)
    "c_helm_x3": lambda: (ring() + caps(0.8, 1.7, 3, 3) + caps(0.8, 2.5, 3, 3), dict(idea="c", desc="ring + pole pairs 0.8 m at z=1.7,2.5 (Helmholtz-like), 3x each")),
    "c_helm_x6": lambda: (ring() + caps(0.8, 1.7, 6, 6) + caps(0.8, 2.5, 6, 6), dict(idea="c", desc="ring + pole pairs 0.8 m at z=1.7,2.5, 6x each")),
    "c_mirror_only": lambda: (caps(0.8, 2.0, 1, 1), dict(idea="c", desc="NO ring: just the polar mirror pair 0.8 m at +-2.0 (2 loops, exact field)")),
    "c_mirror_only_far": lambda: (caps(0.7, 2.3, 1, 1), dict(idea="c", desc="NO ring: polar mirror pair 0.7 m at +-2.3 (2 loops, exact field)")),
    # (d) poloidal tilt of a single ring
    "d_tilt30": lambda: (tilted_ring(8, 2.5, 1.0, 0.0, 30, 1.0), dict(idea="d", desc="8-coil ring, coils tilted 30 deg about radial axis, no caps")),
    "d_tilt60": lambda: (tilted_ring(8, 2.5, 1.0, 0.0, 60, 1.0), dict(idea="d", desc="8-coil ring, coils tilted 60 deg, no caps")),
    "d_tilt90": lambda: (tilted_ring(8, 2.5, 0.8, 0.0, 90, 1.0), dict(idea="d", desc="8 loops rc 0.8 on a 2.5 m ring, all axes along z (tilt 90), no caps")),
    "d_tilt45_caps": lambda: (tilted_ring(8, 2.5, 1.0, 0.0, 45, 1.0) + caps(1.5, 2.0, 1, 1), dict(idea="d", desc="tilt 45 + reference caps")),
    # (a) pumpkin: stacked rings of tilted coils
    "a_pump2_dip": lambda: (tilted_ring(8, 2.2, 0.9, 1.1, 45, 1.0) + tilted_ring(8, 2.2, 0.9, -1.1, 45, 1.0, 22.5),
                            dict(idea="a", desc="two rings z=+-1.1, rho 2.2, rc 0.9, both tilted +45 (net z dipole), staggered")),
    "a_pump2_cusp": lambda: (tilted_ring(8, 2.2, 0.9, 1.1, 45, 1.0) + tilted_ring(8, 2.2, 0.9, -1.1, -45, 1.0, 22.5),
                             dict(idea="a", desc="two rings z=+-1.1, tilts +45/-45 (zero net dipole, quadrupole-like), staggered")),
    "a_pump3": lambda: (ring() + tilted_ring(6, 1.5, 0.55, 2.1, 60, 1.0) + tilted_ring(6, 1.5, 0.55, -2.1, 60, 1.0),
                        dict(idea="a", desc="ref ring + two polar rings of 6 small coils rho 1.5 rc 0.55 at z=+-2.1 tilted 60")),
    "a_pump3_x3": lambda: (ring() + tilted_ring(6, 1.5, 0.55, 2.1, 60, 3.0) + tilted_ring(6, 1.5, 0.55, -2.1, 60, 3.0),
                           dict(idea="a", desc="as a_pump3 with polar coils at 3x current")),
    # wave 2 probes
    "c_helm_tight_x6": lambda: (ring() + caps(0.65, 1.6, 6, 6) + caps(0.65, 2.3, 6, 6), dict(idea="c", desc="ring + tighter pole pairs 0.65 m at z=1.6,2.3, 6x each (higher throat field)")),
    "c_helm_only_x1": lambda: (caps(0.8, 1.7, 1, 1) + caps(0.8, 2.5, 1, 1), dict(idea="c", desc="NO ring: only the two polar Helmholtz-like pairs 0.8 m at z=1.7,2.5 (4 loops)")),
    "b_mirror_dominant": lambda: (ring(0.3) + caps(0.8, 2.0, 4, 4), dict(idea="b", desc="ring at 0.3x, small caps 0.8 m at +-2.0 at 4x: most energy in the mirror")),
    "c_mirror_only_exact": lambda: (caps(0.8, 2.0, 1, 1), dict(idea="c", desc="c_mirror_only evaluated with the exact field (use_grid=False) as a grid-artefact check")),
}


def build(name):
    loops, params = VARIANTS[name]()
    params["variant"] = name
    params["loops"] = [dict(radius=float(l.radius), centre=[round(float(x), 4) for x in l.center],
                            normal=[round(float(x), 4) for x in l.normal], current_ratio=float(l.current)) for l in loops]
    return SuperposedField(loops), params
