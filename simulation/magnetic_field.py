r"""Static magnetic field models.

Every field exposes ``B(points)`` where ``points`` has shape (3,) or (N, 3)
in metres and the result has the same shape in tesla.  An optional ``E``
method (default zero) keeps the interface general for later electric fields.

Models
------
UniformField
    B(r) = B_0 (constant vector).  Exact; used for analytical validation.

CircularCurrentLoop
    Field of a thin circular loop of radius R carrying current I, evaluated
    by numerically integrating the Biot-Savart law

        B(r) = (mu_0 I / 4 pi) * \oint  dl' x (r - r') / |r - r'|^3 .      (1)

    The loop is parametrised by the azimuth phi in [0, 2 pi):
        r'(phi) = R (cos phi, sin phi, 0),   dl' = R (-sin phi, cos phi, 0) dphi
    (in the loop's local frame; an arbitrary centre and normal are handled by
    a rigid transformation).  The integral is evaluated with the composite
    midpoint rule on N equal segments.  Because the integrand is smooth and
    2 pi-periodic for every point not on the wire, the midpoint (trapezoidal)
    rule converges *exponentially* in N.  The rate is governed by the distance
    d to the wire: the relative error scales roughly like exp(-N d / R).
    Measured (R = 1 m, thin wire):
        N =  360:  2e-14 at d = 0.10 R,  3e-7 at 0.05 R,  6e-3 at 0.02 R
        N = 1440:  1e-15 at d = 0.10 R,  4e-15 at 0.05 R, 6e-12 at 0.02 R
    Rule of thumb: choose N >~ 25 R / d_min for ~1e-10 accuracy at the closest
    distance d_min of interest.  See `tests/test_magnetic_field.py`.

    Singularity handling.  Eq. (1) diverges as 1/d where d is the distance to
    an infinitely thin wire.  A real conductor has a finite radius a
    (`wire_radius`).  Outside the conductor the field of a uniformly
    distributed current is *identical* to that of the thin wire (Ampere), so
    no smoothing is applied there.  Inside, the kernel is clamped,
        |r - r'|^3  ->  max(|r - r'|, a)^3,                                   (2)
    which keeps the field finite but is not the true internal field.  This
    region never matters for trajectories: the simulators treat the conductor
    as an absorber (status "coil_hit", see ``obstacle_distance``), which is
    the physically sensible outcome for a particle entering a coil pack
    (secondary production is not modelled).

    Validation references implemented in `analytical_field`:
      * on-axis closed form   B_z(z) = mu_0 I R^2 / (2 (R^2 + z^2)^{3/2})
      * exact off-axis solution in terms of complete elliptic integrals
        K(k^2), E(k^2) (Smythe, *Static and Dynamic Electricity*, 1950):
            k^2 = 4 R rho / ((R + rho)^2 + z^2)
            B_z   = mu_0 I / (2 pi sqrt((R+rho)^2+z^2))
                    * [ K + (R^2 - rho^2 - z^2)/((R-rho)^2+z^2) * E ]
            B_rho = mu_0 I z / (2 pi rho sqrt((R+rho)^2+z^2))
                    * [-K + (R^2 + rho^2 + z^2)/((R-rho)^2+z^2) * E ]
      * far-field magnetic dipole  m = I pi R^2 n,
            B = mu_0/(4 pi) (3 (m . rhat) rhat - m) / r^3 .

SuperposedField
    Linear superposition of any number of fields (Maxwell's equations are
    linear in the sources).  Lets later milestones build multi-coil
    configurations without touching the integrator.
"""

from __future__ import annotations

from abc import ABC, abstractmethod

import numpy as np
from scipy.special import ellipe, ellipk

from simulation.constants import VACUUM_PERMEABILITY as MU0


def _as_points(points) -> tuple[np.ndarray, bool]:
    """Return (N,3) array and a flag telling whether the input was a single point."""
    pts = np.asarray(points, dtype=float)
    if pts.ndim == 1:
        if pts.shape != (3,):
            raise ValueError("a point must have 3 components")
        return pts[None, :], True
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError("points must have shape (3,) or (N, 3)")
    return pts, False


class MagneticField(ABC):
    """Interface for static fields."""

    @abstractmethod
    def B(self, points) -> np.ndarray:  # noqa: N802  (physics notation)
        """Magnetic flux density [T] at `points` (shape (3,) or (N,3))."""

    def E(self, points) -> np.ndarray:  # noqa: N802
        """Electric field [V/m]; zero by default (static magnetic problems)."""
        pts, single = _as_points(points)
        out = np.zeros_like(pts)
        return out[0] if single else out

    def magnitude(self, points) -> np.ndarray:
        return np.linalg.norm(self.B(points), axis=-1)

    def obstacle_distance(self, points) -> np.ndarray:
        """Signed distance to the nearest solid part of the field source
        (coil conductor); +inf when the source has no solid parts."""
        pts, single = _as_points(points)
        out = np.full(len(pts), np.inf)
        return out[0] if single else out

    def __add__(self, other: "MagneticField") -> "SuperposedField":
        return SuperposedField([self, other])


class UniformField(MagneticField):
    """Spatially constant field B_0."""

    def __init__(self, b_vector=(0.0, 0.0, 0.0)):
        self.b_vector = np.asarray(b_vector, dtype=float).reshape(3)

    @classmethod
    def along_z(cls, bz: float) -> "UniformField":
        return cls((0.0, 0.0, float(bz)))

    def B(self, points) -> np.ndarray:  # noqa: N802
        pts, single = _as_points(points)
        out = np.broadcast_to(self.b_vector, pts.shape).copy()
        return out[0] if single else out

    def __repr__(self) -> str:
        return f"UniformField(B={self.b_vector} T)"


class CircularCurrentLoop(MagneticField):
    """Thin circular current loop evaluated with the Biot-Savart integral.

    Parameters
    ----------
    radius : float
        Loop radius R [m].
    current : float
        Current I [A] (ampere-turns for a multi-turn coil). Sign sets direction
        (positive = counter-clockwise when viewed from +normal).
    center : (3,) array
        Loop centre [m].
    normal : (3,) array
        Loop axis (unit vector is computed internally).
    n_segments : int
        Number of midpoint-rule segments (default 360).
    wire_radius : float
        Regularisation length a in eq. (2) [m]. Default 1 mm.
    """

    def __init__(self, radius: float, current: float, center=(0.0, 0.0, 0.0),
                 normal=(0.0, 0.0, 1.0), n_segments: int = 360, wire_radius: float = 1e-3):
        if radius <= 0:
            raise ValueError("radius must be positive")
        if n_segments < 8:
            raise ValueError("n_segments must be >= 8")
        if wire_radius <= 0:
            raise ValueError("wire_radius must be positive")
        self.radius = float(radius)
        self.current = float(current)
        self.center = np.asarray(center, dtype=float).reshape(3)
        n = np.asarray(normal, dtype=float).reshape(3)
        if np.linalg.norm(n) == 0:
            raise ValueError("normal must be non-zero")
        self.normal = n / np.linalg.norm(n)
        self.n_segments = int(n_segments)
        self.wire_radius = float(wire_radius)
        self._rotation = self._frame(self.normal)          # columns: local x,y,z in world
        self._build_segments()

    # ----- geometry --------------------------------------------------------
    @staticmethod
    def _frame(nz: np.ndarray) -> np.ndarray:
        """Orthonormal frame whose third column is `nz`."""
        helper = np.array([1.0, 0.0, 0.0]) if abs(nz[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        nx = np.cross(nz, helper)
        nx /= np.linalg.norm(nx)
        ny = np.cross(nz, nx)
        return np.column_stack([nx, ny, nz])

    def _build_segments(self) -> None:
        phi = (np.arange(self.n_segments) + 0.5) * 2.0 * np.pi / self.n_segments  # midpoints
        dphi = 2.0 * np.pi / self.n_segments
        local_pts = self.radius * np.column_stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)])
        local_dl = self.radius * dphi * np.column_stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])
        self._seg_points = local_pts @ self._rotation.T + self.center   # (N,3) world
        self._seg_dl = local_dl @ self._rotation.T                       # (N,3) world

    def to_local(self, points) -> np.ndarray:
        pts, single = _as_points(points)
        loc = (pts - self.center) @ self._rotation
        return loc[0] if single else loc

    # ----- field -----------------------------------------------------------
    def B(self, points) -> np.ndarray:  # noqa: N802
        pts, single = _as_points(points)
        # r - r' for every (point, segment): shape (P, N, 3)
        diff = pts[:, None, :] - self._seg_points[None, :, :]
        d2 = np.maximum(np.einsum("pnk,pnk->pn", diff, diff), self.wire_radius**2)   # clamped inside conductor
        inv_d3 = d2 ** -1.5
        cross = np.cross(self._seg_dl[None, :, :], diff)                   # dl' x (r - r')
        out = (MU0 * self.current / (4.0 * np.pi)) * np.einsum("pn,pnk->pk", inv_d3, cross)
        return out[0] if single else out

    def closest_wire_distance(self, points) -> np.ndarray:
        """Exact distance from `points` to the (infinitely thin) wire circle."""
        loc, single = _as_points(self.to_local(points))
        rho = np.hypot(loc[:, 0], loc[:, 1])
        d = np.hypot(rho - self.radius, loc[:, 2])
        return d[0] if single else d

    def obstacle_distance(self, points) -> np.ndarray:
        """Signed distance to the conductor surface (negative inside the conductor)."""
        return self.closest_wire_distance(points) - self.wire_radius

    # ----- analytical references (for validation) ---------------------------
    def on_axis_field(self, z) -> np.ndarray:
        """B along the axis at distance z from the centre: mu0 I R^2 / (2 (R^2+z^2)^{3/2})."""
        z = np.asarray(z, dtype=float)
        return MU0 * self.current * self.radius**2 / (2.0 * (self.radius**2 + z**2) ** 1.5)

    def analytical_field(self, points) -> np.ndarray:
        """Exact thin-loop field via complete elliptic integrals (see module docstring).

        Valid everywhere except exactly on the wire (where the thin-loop field
        is infinite). Does *not* include the finite-wire regularisation.
        """
        loc, single = _as_points(self.to_local(points))
        x, y, z = loc[:, 0], loc[:, 1], loc[:, 2]
        rho = np.hypot(x, y)
        R, I = self.radius, self.current
        alpha2 = (R - rho) ** 2 + z**2
        beta = np.sqrt((R + rho) ** 2 + z**2)
        with np.errstate(divide="ignore", invalid="ignore"):
            k2 = 4.0 * R * rho / beta**2
            K, Ecomp = ellipk(k2), ellipe(k2)
            pref = MU0 * I / (2.0 * np.pi * beta)
            Bz = pref * (K + (R**2 - rho**2 - z**2) / alpha2 * Ecomp)
            Brho = pref * z / rho * (-K + (R**2 + rho**2 + z**2) / alpha2 * Ecomp)
        on_axis = rho < 1e-12 * R
        Brho = np.where(on_axis, 0.0, Brho)
        Bz = np.where(on_axis, self.on_axis_field(z), Bz)
        bx = np.where(on_axis, 0.0, Brho * x / np.where(on_axis, 1.0, rho))
        by = np.where(on_axis, 0.0, Brho * y / np.where(on_axis, 1.0, rho))
        local = np.column_stack([bx, by, Bz])
        world = local @ self._rotation.T
        return world[0] if single else world

    @property
    def dipole_moment(self) -> np.ndarray:
        """m = I pi R^2 n  [A m^2]."""
        return self.current * np.pi * self.radius**2 * self.normal

    def dipole_field(self, points) -> np.ndarray:
        """Far-field approximation B = mu0/(4pi) (3 (m.r^) r^ - m)/r^3 (r measured from centre)."""
        pts, single = _as_points(points)
        r = pts - self.center
        rn = np.linalg.norm(r, axis=1, keepdims=True)
        rhat = r / rn
        m = self.dipole_moment
        out = MU0 / (4.0 * np.pi) * (3.0 * (rhat @ m)[:, None] * rhat - m) / rn**3
        return out[0] if single else out

    def __repr__(self) -> str:
        return (f"CircularCurrentLoop(R={self.radius} m, I={self.current} A, "
                f"center={self.center}, normal={self.normal}, N={self.n_segments})")


class SuperposedField(MagneticField):
    """Sum of several fields."""

    def __init__(self, fields):
        flat = []
        for f in fields:
            flat.extend(f.fields if isinstance(f, SuperposedField) else [f])
        if not flat:
            raise ValueError("at least one field is required")
        self.fields = flat

    def B(self, points) -> np.ndarray:  # noqa: N802
        return sum(f.B(points) for f in self.fields)

    def E(self, points) -> np.ndarray:  # noqa: N802
        return sum(f.E(points) for f in self.fields)

    def obstacle_distance(self, points) -> np.ndarray:
        return np.min([f.obstacle_distance(points) for f in self.fields], axis=0)

    def __repr__(self) -> str:
        return "SuperposedField(" + ", ".join(repr(f) for f in self.fields) + ")"


# ---------------------------------------------------------------------------
# Coil assemblies built from loops
# ---------------------------------------------------------------------------
def helmholtz_pair(radius: float, current: float, center=(0.0, 0.0, 0.0), normal=(0.0, 0.0, 1.0),
                   n_segments: int = 360, wire_radius: float = 1e-3) -> SuperposedField:
    """Two coaxial loops of radius R separated by R (Helmholtz condition).

    `current` is the current in *each* loop.  At the centre
        B = (4/5)^{3/2} mu_0 I / R
    and the first three derivatives of B_z along the axis vanish (the second
    by symmetry, the third by the R-spacing), giving a uniform central region.
    """
    n = np.asarray(normal, dtype=float)
    n = n / np.linalg.norm(n)
    c = np.asarray(center, dtype=float)
    return SuperposedField([
        CircularCurrentLoop(radius, current, c - 0.5 * radius * n, n, n_segments, wire_radius),
        CircularCurrentLoop(radius, current, c + 0.5 * radius * n, n, n_segments, wire_radius),
    ])


def helmholtz_center_field(radius: float, current: float) -> float:
    """Closed form for the Helmholtz pair centre: (4/5)^{3/2} mu_0 I / R."""
    return (4.0 / 5.0) ** 1.5 * MU0 * current / radius


def solenoid(radius: float, length: float, n_turns: int, current: float, center=(0.0, 0.0, 0.0),
             normal=(0.0, 0.0, 1.0), n_segments: int = 180, wire_radius: float = 1e-3) -> SuperposedField:
    """Finite solenoid modelled as `n_turns` discrete loops spread uniformly over `length`.

    Loops sit at axial positions  z_k = -L/2 + (k + 1/2) L / n_turns  (cell
    centres), so the discrete winding approximates a continuous sheet of
    n = n_turns / L turns per metre with current I.  The continuous-sheet
    on-axis field is
        B_z(z) = (mu_0 n I / 2) [ (z + L/2)/sqrt((z+L/2)^2 + R^2) - (z - L/2)/sqrt((z-L/2)^2 + R^2) ],
    which the discrete model approaches as n_turns grows (O(1/n_turns^2) on
    axis away from the windings).  Use `solenoid_on_axis_field` to compare.
    """
    if n_turns < 1 or length <= 0:
        raise ValueError("n_turns >= 1 and length > 0 required")
    n = np.asarray(normal, dtype=float)
    n = n / np.linalg.norm(n)
    c = np.asarray(center, dtype=float)
    zs = -0.5 * length + (np.arange(n_turns) + 0.5) * length / n_turns
    return SuperposedField([CircularCurrentLoop(radius, current, c + z * n, n, n_segments, wire_radius) for z in zs])


def solenoid_on_axis_field(radius: float, length: float, n_turns: int, current: float, z) -> np.ndarray:
    """Continuous-winding on-axis field of a finite solenoid (see `solenoid`)."""
    z = np.asarray(z, dtype=float)
    n_per_m = n_turns / length
    a, b = z + 0.5 * length, z - 0.5 * length
    return 0.5 * MU0 * n_per_m * current * (a / np.sqrt(a * a + radius**2) - b / np.sqrt(b * b + radius**2))


class DipoleField(MagneticField):
    r"""Ideal point magnetic dipole (exact; used to validate against Stormer theory).

        B(r) = mu_0/(4 pi) (3 (m . r^) r^ - m) / r^3

    Stormer (1955) gives the cutoff rigidity for a particle arriving at radius r,
    magnetic latitude lambda, from zenith angle eps and azimuth phi (measured
    from magnetic east... see `stormer_cutoff_rigidity`).  For vertical arrival
        R_c = (mu_0 M / (4 pi r^2)) cos^4(lambda) / (1 + sqrt(1 + cos^3(lambda)))^2 ,
    e.g. 14.9 GV at the Earth's equator (M = 8.0e22 A m^2, r = 6371 km).
    """

    def __init__(self, moment=(0.0, 0.0, 1.0)):
        self.moment = np.asarray(moment, dtype=float).reshape(3)

    @classmethod
    def along_z(cls, moment_magnitude: float) -> "DipoleField":
        return cls((0.0, 0.0, float(moment_magnitude)))

    def B(self, points) -> np.ndarray:  # noqa: N802
        pts, single = _as_points(points)
        rn = np.linalg.norm(pts, axis=1, keepdims=True)
        rhat = pts / rn
        out = MU0 / (4.0 * np.pi) * (3.0 * (rhat @ self.moment)[:, None] * rhat - self.moment) / rn**3
        return out[0] if single else out

    @property
    def stormer_constant(self) -> float:
        """mu_0 |m| / (4 pi)  [T m^3]."""
        return MU0 * np.linalg.norm(self.moment) / (4.0 * np.pi)

    def stormer_cutoff_rigidity(self, r: float, latitude: float, zenith: float = 0.0, azimuth: float = 0.0) -> float:
        """Stormer cutoff rigidity [T m] for arrival at radius r, magnetic latitude
        `latitude` [rad], from zenith angle `zenith` and azimuth `azimuth` [rad]
        measured from magnetic *west* (particles of positive charge arriving from
        the west have the lowest cutoff):

            R_c = (k / r^2) cos^4(lambda) / (1 + sqrt(1 - sin(eps) sin(xi) cos^3(lambda)))^2

        with xi the azimuth from magnetic west, k = mu_0 M / 4 pi, valid for positive
        charge and a dipole aligned with +z (field points +z at the equator... i.e.
        the "north" of the dipole is -z, Earth convention).  Vertical: eps = 0.
        """
        k = self.stormer_constant
        c = np.cos(latitude)
        return k / r**2 * c**4 / (1.0 + np.sqrt(1.0 - np.sin(zenith) * np.sin(azimuth) * c**3)) ** 2

    def __repr__(self) -> str:
        return f"DipoleField(m={self.moment} A m^2)"


def toroidal_ring(n_coils: int, ring_radius: float, coil_radius: float, current: float, center=(0.0, 0.0, 0.0),
                  n_segments: int = 180, wire_radius: float = 1e-3) -> SuperposedField:
    """n_coils identical loops centred on a circle of radius `ring_radius` in the
    xy-plane, each loop's axis tangent to that circle (tokamak-like toroidal
    field coils).  Inside the torus the field is predominantly azimuthal and
    closed; a protected body at the centre sees only the stray field, but the
    axial channel through the torus hole remains open (polar cusps)."""
    if n_coils < 2:
        raise ValueError("n_coils >= 2")
    c = np.asarray(center, dtype=float)
    loops = []
    for k in range(n_coils):
        phi = 2 * np.pi * k / n_coils
        centre = c + ring_radius * np.array([np.cos(phi), np.sin(phi), 0.0])
        normal = np.array([-np.sin(phi), np.cos(phi), 0.0])
        loops.append(CircularCurrentLoop(coil_radius, current, centre, normal, n_segments, wire_radius))
    return SuperposedField(loops)


def capped_toroid(n_coils: int, ring_radius: float, coil_radius: float, current: float, cap_radius: float,
                  cap_distance: float, cap_current: float, n_segments: int = 180, wire_radius: float = 1e-3) -> SuperposedField:
    """Toroidal ring plus two axial 'end-cap' loops at z = +-cap_distance meant to
    cover the axial channel (the idea behind 'pumpkin'-type configurations)."""
    ring = toroidal_ring(n_coils, ring_radius, coil_radius, current, n_segments=n_segments, wire_radius=wire_radius)
    caps = [CircularCurrentLoop(cap_radius, cap_current, (0, 0, -cap_distance), (0, 0, 1), n_segments, wire_radius),
            CircularCurrentLoop(cap_radius, cap_current, (0, 0, cap_distance), (0, 0, 1), n_segments, wire_radius)]
    return SuperposedField(ring.fields + caps)


class SphericalToroidField(MagneticField):
    r"""Idealised "spherical toroid": an azimuthal field in a spherical shell around the habitat,

        B = K f(r) / sin(theta)  phi_hat     for r_in < r < r_out and theta_min < theta < pi - theta_min,
        B = 0                                 elsewhere (habitat, outside, and the two polar openings),

    with three radial/angular profiles (`profile`):
      "ampere"  (default)  B = mu_0 N I / (2 pi r sin theta): the N -> infinity limit of N meridional coils carrying
                           the same poloidal current (the continuous-toroid / racetrack-array shields of ARSSEM, SR2S
                           and the MAARSS-type annular field, wrapped around a sphere).  Ampere's law forces 1/r and the
                           1/sin(theta) of a purely poloidal winding.
      "graded"             B = mu_0 N I r_in / (2 pi r^2 sin theta): the ampere-turns enclosed decrease outward (nested
                           windings), the radial profile that minimises the energy per bending power on every ray
                           (experiment 13, docs/physics.md 7.8); same peak field as "ampere" at r_in.
      "uniform"            B = mu_0 N I r_in / (2 pi r^2): the same magnitude on every covered ray (no 1/sin theta);
                           needs current with radial components in the shell; attains the energy floor of experiment
                           13 for its solid-angle coverage.
    Conductors are not modelled (no interception, no secondaries from the pack); the radial edges are smoothed over
    `edge_fraction` of the shell thickness so the Boris pusher sees a continuous field.  Exact integrals (sharp edges):
      ampere   E = mu_0 (N I)^2 L / (4 pi) * 2 ln cot(theta_min / 2),   int B dr (equator) = mu_0 N I / (2 pi) ln(r_out / r_in)
      graded   E = mu_0 (N I)^2 r_in^2 (1 / r_in - 1 / r_out) / (4 pi) * 2 ln cot(theta_min / 2),   int B dr = mu_0 N I r_in (1 / r_in - 1 / r_out) / (2 pi)
      uniform  E = mu_0 (N I)^2 r_in^2 (1 / r_in - 1 / r_out) / (4 pi) * 2 cos(theta_min),          int B dr = the same as graded.
    The openings are a fraction  1 - cos(theta_min)  of the solid angle seen from the centre: they are the "end caps"
    problem of every toroidal shield, here as a parameter rather than a design (and, for a tangential field on a
    closed surface, a topological necessity: the hairy-ball theorem)."""

    PROFILES = ("ampere", "graded", "uniform")

    def __init__(self, ampere_turns: float, r_in: float, r_out: float, polar_opening_deg: float = 20.0,
                 edge_fraction: float = 0.05, profile: str = "ampere"):
        if not 0 < r_in < r_out:
            raise ValueError("need 0 < r_in < r_out")
        if not 0 < polar_opening_deg < 90:
            raise ValueError("polar opening must be in (0, 90) degrees")
        if profile not in self.PROFILES:
            raise ValueError(f"profile must be one of {self.PROFILES}")
        self.ampere_turns = float(ampere_turns)
        self.r_in, self.r_out = float(r_in), float(r_out)
        self.theta_min = np.radians(polar_opening_deg)
        self.edge = float(edge_fraction) * (self.r_out - self.r_in)
        self.profile = profile
        self.k = MU0 * self.ampere_turns / (2 * np.pi)          # T m   (field x r at r_in for every profile)

    def _radial_profile(self, r: np.ndarray) -> np.ndarray:
        """1 inside the shell, smooth (cosine) ramps of width `edge` at both faces, 0 outside."""
        e = self.edge
        inner = np.clip((r - self.r_in) / e, 0.0, 1.0)
        outer = np.clip((self.r_out - r) / e, 0.0, 1.0)
        smooth = lambda x: 0.5 - 0.5 * np.cos(np.pi * x)   # noqa: E731
        return smooth(inner) * smooth(outer)

    def _radial_law(self, r: np.ndarray) -> np.ndarray:
        """k * f(r): k / r for "ampere", k r_in / r^2 for the other two (clamped near the origin, where the field is zero anyway)."""
        r = np.maximum(r, 1e-3 * self.r_in)
        return self.k / r if self.profile == "ampere" else self.k * self.r_in / r**2

    def B(self, points) -> np.ndarray:  # noqa: N802
        pts, single = _as_points(points)
        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        rho = np.hypot(x, y)
        r = np.sqrt(rho**2 + z**2)
        with np.errstate(divide="ignore", invalid="ignore"):
            sin_t = np.where(r > 0, rho / np.maximum(r, 1e-300), 0.0)
            theta = np.arccos(np.clip(np.where(r > 0, z / np.maximum(r, 1e-300), 1.0), -1.0, 1.0))
            covered = (sin_t > 0) & (theta >= self.theta_min) & (theta <= np.pi - self.theta_min)
            angular = np.ones_like(sin_t) if self.profile == "uniform" else 1.0 / np.maximum(sin_t, 1e-6)
            mag = np.where(covered, self._radial_law(r) * angular, 0.0) * self._radial_profile(r)
            phi_hat = np.column_stack([-y / np.maximum(rho, 1e-300), x / np.maximum(rho, 1e-300), np.zeros_like(x)])
        out = mag[:, None] * phi_hat
        out[rho == 0] = 0.0
        return out[0] if single else out

    # ----- exact integrals ---------------------------------------------------------------------------
    def opening_solid_angle_fraction(self) -> float:
        return float(1.0 - np.cos(self.theta_min))

    def coverage(self) -> float:
        """Fraction of the solid angle (from the centre) covered by field."""
        return float(np.cos(self.theta_min))

    def equatorial_bending_power_tm(self) -> float:
        if self.profile == "ampere":
            return float(self.k * np.log(self.r_out / self.r_in))
        return float(self.k * self.r_in * (1.0 / self.r_in - 1.0 / self.r_out))

    def peak_field_t(self) -> float:
        """|B| at (r_in, theta_min); for "uniform" at r_in everywhere."""
        s = 1.0 if self.profile == "uniform" else np.sin(self.theta_min)
        return float(self.k / (self.r_in * s))

    def _angular_factor(self) -> float:
        """int over the covered polar range of sin(theta) / sin^2(theta) (1/sin profiles) or sin(theta) (uniform)."""
        if self.profile == "uniform":
            return float(2.0 * np.cos(self.theta_min))
        return float(2.0 * np.log(1.0 / np.tan(0.5 * self.theta_min)))

    def stored_energy(self, n_r: int = 2001) -> float:
        """E = int B^2 / 2 mu_0 dV with the smoothed radial profile (-> the sharp-edge closed form as edge -> 0)."""
        r = np.linspace(self.r_in - self.edge, self.r_out + self.edge, n_r)
        law = self._radial_law(r) * self._radial_profile(r)
        radial = float(np.trapezoid(law**2 * r**2, r))
        return float(2.0 * np.pi / (2.0 * MU0) * radial * self._angular_factor())

    def stored_energy_sharp(self) -> float:
        if self.profile == "ampere":
            radial = self.k**2 * (self.r_out - self.r_in)
        else:
            radial = self.k**2 * self.r_in**2 * (1.0 / self.r_in - 1.0 / self.r_out)
        return float(2.0 * np.pi / (2.0 * MU0) * radial * self._angular_factor())

    def __repr__(self) -> str:
        return (f"SphericalToroidField(NI={self.ampere_turns:.3g} A, r_in={self.r_in:g}, r_out={self.r_out:g}, "
                f"opening={np.degrees(self.theta_min):.0f} deg, profile={self.profile})")
