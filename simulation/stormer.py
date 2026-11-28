r"""Allowed-direction (Stormer) solver by time reversal.

Physics
-------
Liouville's theorem: along any trajectory in a static magnetic field the
phase-space density is conserved.  For an isotropic, homogeneous external
flux of intensity J_inf (particles per m^2 s sr) the directional intensity at
a point P inside the field is therefore

    J(P, d) = J_inf   if the trajectory arriving at P from direction d is
                      connected to infinity ("allowed"),
            = 0       otherwise ("forbidden": the trajectory comes from the
                      protected body itself, from a coil, or is trapped).

The omnidirectional flux through the protected surface is then
J_inf times the *allowed fraction* of the cosine-weighted (point, direction)
measure on that surface.  Computing that fraction needs one trajectory per
sample and no wasted particles, unlike forward Monte-Carlo where ~95 % of the
launched particles miss the target.

Time reversal.  Reversing the velocity does *not* retrace a charged-particle
path in a magnetic field (the force q v x B changes sign).  The reversed path
is followed by a particle of the *opposite charge* with reversed velocity
(equivalently: same charge in the reversed field).  So we launch a particle
with charge -q, the same mass and energy, from the surface *outward* along d;
if it reaches the escape radius, the forward particle of charge q arriving
from -d is allowed.  This is the standard technique for geomagnetic cutoff
calculations (Stormer 1955; Smart & Shea 2005).

Outcomes of the outward trajectory:
    "escaped"    -> allowed
    "hit"        -> forbidden (re-enters the protected body)
    "coil_hit"   -> forbidden (absorbed in a conductor)
    "time_limit" -> forbidden (trapped; counted separately as `trapped`)

Escape radius.  "Infinity" is a sphere where the field can no longer turn the
particle around: we require |B| r < escape_fraction * rigidity on that sphere
(default 2 %), estimated from the field's far-field dipole moment when
available and checked numerically on the sphere.

Validation.  For an ideal dipole the vertical cutoff rigidity is Stormer's
closed form  R_c = (k/r^2) cos^4(lambda) / (1 + sqrt(1 + cos^3(lambda)))^2 ;
`tests/test_stormer.py` checks that the simulated allowed/forbidden
transition reproduces it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from simulation import constants as const
from simulation import metrics
from simulation.integrator import BorisSimulator, SphericalRegion
from simulation.particles import Particle


def momentum_from_rigidity(rigidity_tm: float, charge: float) -> float:
    """|p| = R |q|  (rigidity in T m)."""
    return rigidity_tm * abs(charge)


def rigidity_from_kinetic_energy(kinetic_energy_mev: float, mass: float, charge: float) -> float:
    from simulation import physics

    p = physics.momentum_magnitude_from_kinetic_energy(kinetic_energy_mev * const.MEV_TO_JOULE, mass)
    return float(p / abs(charge))


def kinetic_energy_from_rigidity(rigidity_tm: float, mass: float, charge: float) -> float:
    """Kinetic energy [MeV] of a particle with the given rigidity."""
    from simulation import physics

    return float(physics.kinetic_energy_from_momentum(rigidity_tm * abs(charge), mass) * const.JOULE_TO_MEV)


def escape_radius(field, rigidity_tm: float, region_radius: float, escape_fraction: float = 0.02,
                  r_min_factor: float = 4.0) -> float:
    """Radius at which |B| r <= escape_fraction * rigidity everywhere on the sphere.

    Starts from a dipole estimate (if the field exposes `dipole_moment`) and
    doubles until the numerical check passes.
    """
    m = _total_dipole_moment(field)
    rb = max(r_min_factor * region_radius, 1e-9)
    if m > 0:
        k = const.VACUUM_PERMEABILITY * m / (4 * np.pi)
        rb = max(rb, np.sqrt(2.0 * k / (escape_fraction * rigidity_tm)))   # 2k/r^3 is the polar dipole field
    for _ in range(40):
        pts = _fibonacci_sphere(200) * rb
        if np.max(np.linalg.norm(field.B(pts), axis=1)) * rb <= escape_fraction * rigidity_tm:
            return float(rb)
        rb *= 1.5
    raise RuntimeError("could not find an escape radius; field decays too slowly")


def _total_dipole_moment(field) -> float:
    total = np.zeros(3)
    stack = [field]
    while stack:
        f = stack.pop()
        if hasattr(f, "fields"):
            stack.extend(f.fields)
        elif hasattr(f, "dipole_moment"):
            total += f.dipole_moment
        elif hasattr(f, "moment"):
            total += f.moment
    return float(np.linalg.norm(total))


def _fibonacci_sphere(n: int) -> np.ndarray:
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5**0.5) * i
    return np.column_stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)])


def _frame(n: np.ndarray):
    helper = np.where(np.abs(n[:, :1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    e1 = np.cross(n, helper)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(n, e1)
    return e1, e2


@dataclass
class TransmissionResult:
    rigidity_tm: float
    kinetic_energy_mev: float
    n_samples: int
    allowed: int
    forbidden_reentry: int
    forbidden_coil: int
    trapped: int
    transmission: float              # allowed / n_samples  (cosine-weighted samples)
    transmission_ci95: tuple[float, float]
    escape_radius_m: float
    points: np.ndarray               # (n,3) launch points on the protected sphere
    directions: np.ndarray           # (n,3) outward launch directions (= reversed arrival directions)
    statuses: np.ndarray             # (n,) str
    wall_time_s: float
    end_points: np.ndarray | None = None   # (n,3) where each reversed trajectory ended (coil-hit position for "coil_hit")


def transmission(field, region: SphericalRegion, rigidity_tm: float, n_samples: int = 1000, seed: int = 0,
                 mass: float = const.PROTON_MASS, charge: float = const.ELEMENTARY_CHARGE,
                 steps_per_period: int = 64, max_steps: int = 40_000, t_max_factor: float = 30.0,
                 escape_fraction: float = 0.02, boundary_radius: float | None = None,
                 conductor_mode: str = "absorb") -> TransmissionResult:
    """Allowed fraction of the omnidirectional flux at `region` for particles of the
    given rigidity (SI: T m), mass and charge.  Samples: points uniform on the
    sphere, outward directions cosine-weighted (the flux measure).

    The trajectory of a particle in a static magnetic field depends on position
    and rigidity only (dp_hat/ds = (q/p) p_hat x B), so T(R) computed for protons
    holds for every ion species at the same rigidity; mass and charge only set
    the clock and the energy label.

    conductor_mode "absorb" (coil pack stops particles, lower bound on T) or
    "transparent" (upper bound)."""
    import time

    rng = np.random.default_rng(seed)
    n = n_samples
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    cos_t = np.sqrt(rng.random(n))
    sin_t = np.sqrt(1 - cos_t**2)
    phi = 2 * np.pi * rng.random(n)
    e1, e2 = _frame(u)
    d = cos_t[:, None] * u + sin_t[:, None] * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)
    return _run(field, region, rigidity_tm, u * region.radius * (1 + 1e-9), d, mass, charge, steps_per_period,
                max_steps, t_max_factor, escape_fraction, boundary_radius, time.time(), conductor_mode)


def _run(field, region, rigidity_tm, points, directions, mass, charge, steps_per_period, max_steps,
         t_max_factor, escape_fraction, boundary_radius, t0, conductor_mode="absorb"):
    import time

    p_mag = momentum_from_rigidity(rigidity_tm, charge)
    rb = boundary_radius or escape_radius(field, rigidity_tm, region.radius, escape_fraction)
    # opposite charge: the reversed path of a particle with charge `charge`
    parts = [Particle(mass=mass, charge=-charge, position=points[i], momentum=p_mag * directions[i],
                      particle_id=f"rev{i:05d}") for i in range(len(points))]
    # region slightly shrunk so the launch point itself does not count as a hit
    inner = SphericalRegion(region.center, region.radius * (1 - 1e-6))
    sim = BorisSimulator(field, protected_region=inner, boundary_radius=rb, steps_per_period=steps_per_period,
                         max_steps=max_steps, conductor_mode=conductor_mode)
    speed = parts[0].speed
    trajs = sim.run_many(parts, t_max_factor * rb / speed, store_every=10**9)
    statuses = np.array([t.status for t in trajs])
    allowed = int(np.sum(statuses == "escaped"))
    n = len(trajs)
    return TransmissionResult(
        rigidity_tm=rigidity_tm, kinetic_energy_mev=kinetic_energy_from_rigidity(rigidity_tm, mass, charge),
        n_samples=n, allowed=allowed, forbidden_reentry=int(np.sum(statuses == "hit")),
        forbidden_coil=int(np.sum(statuses == "coil_hit")),
        trapped=int(np.sum((statuses == "time_limit") | (statuses == "failed"))),
        transmission=allowed / n, transmission_ci95=metrics.wilson_interval(allowed, n), escape_radius_m=rb,
        points=points, directions=directions, statuses=statuses, wall_time_s=time.time() - t0,
        end_points=np.array([t.final_position for t in trajs]),
    )


def transmission_curve(field, region: SphericalRegion, rigidities_tm, **kwargs) -> list[TransmissionResult]:
    return [transmission(field, region, R, **kwargs) for R in rigidities_tm]


@dataclass
class DirectionMap:
    point: np.ndarray
    rigidity_tm: float
    zenith_deg: np.ndarray            # (nz,)
    azimuth_deg: np.ndarray           # (na,)
    allowed: np.ndarray               # (nz, na) bool
    statuses: np.ndarray              # (nz, na) str
    east: np.ndarray                  # local east unit vector (azimuth 0)
    north: np.ndarray                 # local north unit vector (azimuth 90)


# Azimuth offset that maps this module's convention (azimuth of the direction a
# particle arrives FROM, measured from local east towards local north, 'north'
# = +axis of the dipole) onto the sin(xi) term of `DipoleField.stormer_cutoff_rigidity`.
# Calibrated numerically and locked by tests/test_stormer.py.  Physics check: for a
# dipole moment along +z the field at the equator points -z (mirror image of the
# Earth, whose moment points south), so positive particles have the *lowest*
# cutoff when arriving from the EAST, the mirror of the terrestrial east-west effect.
STORMER_AZIMUTH_OFFSET = -np.pi / 2


def direction_map(field, region: SphericalRegion, point, rigidity_tm: float, n_zenith: int = 18, n_azimuth: int = 36,
                  mass: float = const.PROTON_MASS, charge: float = const.ELEMENTARY_CHARGE, axis=(0.0, 0.0, 1.0),
                  **kwargs) -> DirectionMap:
    """Allowed/forbidden map of arrival directions at one point of the sphere.

    A direction is the one the particle arrives FROM (cosmic-ray convention:
    "arriving from the west"), parametrised by zenith angle (0 = from
    straight above) and azimuth measured from local east towards local north,
    where 'north' is the field `axis` projected on the tangent plane.  The
    time-reversed launch direction is exactly this "from" direction."""
    import time

    t0 = time.time()
    pt = np.asarray(point, dtype=float)
    up = (pt - region.center) / np.linalg.norm(pt - region.center)
    ax = np.asarray(axis, dtype=float)
    north = ax - np.dot(ax, up) * up
    if np.linalg.norm(north) < 1e-9:
        north = np.array([1.0, 0.0, 0.0]) - up[0] * up
    north /= np.linalg.norm(north)
    east = np.cross(north, up)
    zen = np.linspace(0, 90, n_zenith, endpoint=False) + 90 / (2 * n_zenith)
    azi = np.linspace(0, 360, n_azimuth, endpoint=False) + 360 / (2 * n_azimuth)
    Zg, Ag = np.meshgrid(np.radians(zen), np.radians(azi), indexing="ij")
    # direction the particle comes from = outward launch direction of the reversed trajectory
    origin = (np.cos(Zg)[..., None] * up + np.sin(Zg)[..., None] * (np.cos(Ag)[..., None] * east + np.sin(Ag)[..., None] * north))
    launch = origin.reshape(-1, 3)
    pts = np.tile(pt * (1 + 1e-9), (len(launch), 1))
    res = _run(field, region, rigidity_tm, pts, launch, mass, charge, kwargs.get("steps_per_period", 64),
               kwargs.get("max_steps", 40_000), kwargs.get("t_max_factor", 30.0), kwargs.get("escape_fraction", 0.02),
               kwargs.get("boundary_radius"), t0)
    st = res.statuses.reshape(n_zenith, n_azimuth)
    return DirectionMap(pt, rigidity_tm, zen, azi, st == "escaped", st, east, north)
