"""Reproducible experiment definitions.

Each experiment is a pure function: parameters in, a results dataclass out.
Nothing here plots or writes files; `main.py` orchestrates I/O.

Experiment 1 - proton in a uniform field (section 5 of the specification)
    10 MeV proton, v along +x, B = Bz along +z, E = 0,
    Bz in {0, 0.01, 0.1, 0.5} T.  Integrated for a fixed *path length* so
    that every trajectory has the same arc length and the curvature can be
    compared visually.  Validated against r_L = p/(|q|B).

Experiment 2 - convergence study
    Repeats the uniform-field run with progressively tighter tolerances and
    reports the Larmor-radius error and energy drift.  The error must
    decrease monotonically and saturate near machine precision.

Experiment 4 - isotropic 3D flux, energy sweep
    Protons are launched from a sphere of radius R_launch with positions
    uniform on the sphere and inward directions cosine-weighted about the
    inward normal.  This is the standard way to generate a homogeneous,
    isotropic flux inside the sphere; a concentric protected sphere of
    radius r_p then intercepts exactly the fraction (r_p / R_launch)^2 of
    the launched particles when no field is present (checked in the tests
    and reported as the Monte-Carlo baseline).  The same launch set (same
    seed) is re-used for every kinetic energy, so the energy dependence is a
    paired comparison.  Integrated with the vectorised Boris pusher.

Experiment 5 - coil geometry comparison
    Single loop, Helmholtz pair and short solenoid with the *same total
    ampere-turns* and the same radius, at one energy, with the isotropic
    launch set of experiment 4.

Experiment 3 - Helmholtz pair "shield", planar fan (sections 6, 8, 9)
    A fan of mono-energetic protons is launched in the mid-plane of a
    Helmholtz coil pair towards a protected sphere at the centre.  The
    mid-plane is the only plane in which an axisymmetric coil field keeps the
    motion planar (B is purely axial there) *and* which contains no conductor
    (a single loop's equatorial plane is blocked by its own ring).  Hits,
    coil hits and deflections are counted with and without current.  This is
    a *parametric physics study*, not an engineering design: the current is
    an ampere-turn figure per coil and no structure, mass, cryogenics or
    realistic spectrum is modelled.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import time

import numpy as np

from simulation import metrics
from simulation.integrator import BorisSimulator, LorentzSimulator, SphericalRegion, Trajectory
from simulation.magnetic_field import (CircularCurrentLoop, MagneticField, SuperposedField, UniformField,
                                       helmholtz_pair, solenoid)
from simulation.particles import Particle, proton


# ---------------------------------------------------------------------------
# Experiment 1: uniform field sweep
# ---------------------------------------------------------------------------
@dataclass
class UniformFieldResult:
    b_values: list[float]
    trajectories: list[Trajectory]
    analytical_larmor_radius: list[float]
    simulated_larmor_radius: list[float]
    metrics: list[metrics.TrajectoryMetrics]
    path_length: float
    kinetic_energy_mev: float

    @property
    def larmor_relative_error(self) -> list[float]:
        out = []
        for a, s in zip(self.analytical_larmor_radius, self.simulated_larmor_radius):
            out.append(float("nan") if not np.isfinite(a) else abs(s - a) / a)
        return out


def run_uniform_field_sweep(
    b_values=(0.0, 0.01, 0.1, 0.5),
    kinetic_energy_mev: float = 10.0,
    path_length: float = 10.0,
    rtol: float = 1e-10,
    atol_position: float = 1e-9,
    atol_momentum_rel: float = 1e-10,
) -> UniformFieldResult:
    """Experiment 1. Each proton travels an arc length `path_length` [m]."""
    trajectories, r_analytic, r_sim, mets = [], [], [], []
    for bz in b_values:
        p = proton(kinetic_energy_mev, direction=(1, 0, 0), position=(0, 0, 0), particle_id=f"proton_B{bz:g}T")
        field = UniformField.along_z(bz)
        sim = LorentzSimulator(field, rtol=rtol, atol_position=atol_position, atol_momentum_rel=atol_momentum_rel)
        t_max = path_length / p.speed          # |v| is constant in a pure B field
        traj = sim.run(p, t_max)
        trajectories.append(traj)
        r_analytic.append(metrics.analytical_larmor_radius(traj, field.b_vector))
        r_sim.append(metrics.simulated_larmor_radius(traj, field.b_vector) if bz != 0 else float("inf"))
        mets.append(metrics.trajectory_metrics(traj))
    return UniformFieldResult(list(b_values), trajectories, r_analytic, r_sim, mets, path_length, kinetic_energy_mev)


# ---------------------------------------------------------------------------
# Experiment 2: convergence with tolerance
# ---------------------------------------------------------------------------
@dataclass
class ConvergenceResult:
    rtols: list[float]
    larmor_relative_error: list[float]
    energy_drift: list[float]
    n_rhs_evaluations: list[int]
    bz: float


def convergence_study(bz: float = 0.5, kinetic_energy_mev: float = 10.0, n_periods: float = 1.0,
                      rtols=(1e-4, 1e-6, 1e-8, 1e-10, 1e-12)) -> ConvergenceResult:
    """Tighten rtol (and the momentum atol proportionally) and record the errors."""
    from simulation import physics

    p = proton(kinetic_energy_mev)
    field = UniformField.along_z(bz)
    period = float(physics.cyclotron_period(p.charge, bz, p.gamma, p.mass))
    r_exact = float(physics.larmor_radius(p.momentum_magnitude, p.charge, bz))
    errs, drifts, nfev = [], [], []
    for rtol in rtols:
        sim = LorentzSimulator(field, rtol=rtol, atol_position=rtol * 1e-2, atol_momentum_rel=rtol)
        traj = sim.run(p, n_periods * period)
        r_sim = metrics.simulated_larmor_radius(traj, field.b_vector)
        errs.append(abs(r_sim - r_exact) / r_exact)
        drifts.append(metrics.relative_energy_drift(traj))
        nfev.append(traj.n_rhs_evaluations)
    return ConvergenceResult(list(rtols), errs, drifts, nfev, bz)


# ---------------------------------------------------------------------------
# Experiment 3: coil shielding study
# ---------------------------------------------------------------------------
@dataclass
class CoilShieldingConfig:
    coil_radius: float = 2.0                 # [m] Helmholtz pair: loops at z = +-R/2
    coil_current: float = 1.0e6              # [A-turns] per loop
    protected_radius: float = 0.5            # [m] sphere at the coil centre
    launch_distance: float = 8.0             # [m] launch plane x = -launch_distance
    boundary_radius: float = 10.0            # [m]
    impact_parameters: np.ndarray = field(default_factory=lambda: np.linspace(-2.5, 2.5, 41))
    kinetic_energy_mev: float = 10.0
    conductor_radius: float = 0.05           # [m] coil pack radius; particles entering it are absorbed
    n_segments: int = 360
    rtol: float = 1e-9
    integrator: str = "boris"                # "boris" (fast, vectorised) or "dop853" (reference)
    steps_per_period: int = 128

    def make_particles(self) -> list[Particle]:
        return [
            proton(self.kinetic_energy_mev, direction=(1, 0, 0), position=(-self.launch_distance, b, 0.0),
                   particle_id=f"b={b:+.3f}")
            for b in self.impact_parameters
        ]


@dataclass
class CoilShieldingResult:
    config: CoilShieldingConfig
    field: SuperposedField
    region: SphericalRegion
    trajectories: list[Trajectory]
    baseline: list[Trajectory]
    summary: metrics.ShieldingSummary
    per_particle: list[metrics.TrajectoryMetrics]
    baseline_per_particle: list[metrics.TrajectoryMetrics]


def center_field(field) -> float:
    """|B| at the origin (used for labelling coil experiments)."""
    return float(np.linalg.norm(field.B([0.0, 0.0, 0.0])))


def run_coil_shielding(config: CoilShieldingConfig | None = None) -> CoilShieldingResult:
    """Experiment 3: fan of protons vs. a Helmholtz pair, in its mid-plane z = 0.

    Geometry: coils of radius R at z = +-R/2 (axis = z), protons move in the
    plane z = 0 where B = B_z(x, y) e_z by symmetry, so v x B is in-plane and
    the problem stays exactly 2D.  Inside the pair B_z > 0 bends a proton
    moving +x towards -y; outside, the return flux reverses the sense.
    """
    cfg = config or CoilShieldingConfig()
    region = SphericalRegion((0.0, 0.0, 0.0), cfg.protected_radius)
    loop = helmholtz_pair(cfg.coil_radius, cfg.coil_current, n_segments=cfg.n_segments,
                          wire_radius=cfg.conductor_radius)
    particles = cfg.make_particles()
    # upper bound on flight time: a trajectory that circles inside the boundary
    speed = particles[0].speed
    t_max = 6.0 * cfg.boundary_radius / speed

    if cfg.integrator == "dop853":
        sim_on = LorentzSimulator(loop, protected_region=region, boundary_radius=cfg.boundary_radius, rtol=cfg.rtol)
        sim_off = LorentzSimulator(UniformField((0, 0, 0)), protected_region=region,
                                   boundary_radius=cfg.boundary_radius, rtol=cfg.rtol)
    else:
        sim_on = BorisSimulator(loop, protected_region=region, boundary_radius=cfg.boundary_radius,
                                steps_per_period=cfg.steps_per_period)
        sim_off = BorisSimulator(UniformField((0, 0, 0)), protected_region=region, boundary_radius=cfg.boundary_radius)
    on = sim_on.run_many(particles, t_max)
    off = sim_off.run_many(particles, t_max)
    summary = metrics.shielding_summary(on, baseline=off)
    return CoilShieldingResult(
        cfg, loop, region, on, off, summary,
        [metrics.trajectory_metrics(t, region) for t in on],
        [metrics.trajectory_metrics(t, region) for t in off],
    )


# ---------------------------------------------------------------------------
# Experiment 4/5: isotropic 3D launch
# ---------------------------------------------------------------------------
def isotropic_launch(n: int, launch_radius: float, kinetic_energy_mev: float, seed: int = 0,
                     mass: float | None = None, charge: float | None = None, species: str = "proton") -> list[Particle]:
    """Launch set for a homogeneous isotropic flux through a sphere.

    Positions: uniform on the sphere |r| = launch_radius.
    Directions: cosine-weighted (Lambertian) about the inward normal -r_hat:
        cos(theta) = sqrt(xi_1),  phi = 2 pi xi_2.
    With this weighting the particle flux inside the sphere is uniform and
    isotropic (the "cosine law" of radiometry), and a concentric sphere of
    radius r_p intercepts a fraction (r_p / launch_radius)^2 of the particles.
    """
    from simulation import constants as const

    rng = np.random.default_rng(seed)
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    cos_t = np.sqrt(rng.random(n))
    sin_t = np.sqrt(1.0 - cos_t**2)
    phi = 2.0 * np.pi * rng.random(n)
    helper = np.where(np.abs(u[:, :1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    e1 = np.cross(u, helper)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(u, e1)
    d = -cos_t[:, None] * u + sin_t[:, None] * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)
    mass = const.PROTON_MASS if mass is None else mass
    charge = const.ELEMENTARY_CHARGE if charge is None else charge
    T = kinetic_energy_mev * const.MEV_TO_JOULE
    return [Particle.from_kinetic_energy(mass, charge, T, d[i], launch_radius * u[i], particle_id=f"iso{i:05d}", species=species)
            for i in range(n)]


@dataclass
class IsotropicConfig:
    coil_radius: float = 2.0
    total_ampere_turns: float = 5.0e6        # shared by all geometries; B(centre) = 1.57 T for the single loop
    protected_radius: float = 1.0
    launch_radius: float = 4.0
    boundary_radius: float = 6.0
    n_particles: int = 2000
    seed: int = 0
    conductor_radius: float = 0.1            # [m]; surface field mu0 I/(2 pi a) = 10 T at 5e6 A-turns (see limitations)
    n_segments: int = 360
    steps_per_period: int = 128
    store_every: int = 2
    energies_mev: tuple = (10.0, 30.0, 100.0, 300.0, 1000.0)
    solenoid_turns: int = 8
    solenoid_length: float = 2.0

    @property
    def geometric_hit_fraction(self) -> float:
        """Analytical field-off hit fraction for the isotropic launch: (r_p / R_launch)^2."""
        return (self.protected_radius / self.launch_radius) ** 2

    def make_field(self, geometry: str) -> MagneticField:
        R, I, a, n = self.coil_radius, self.total_ampere_turns, self.conductor_radius, self.n_segments
        if geometry == "loop":
            return CircularCurrentLoop(R, I, n_segments=n, wire_radius=a)
        if geometry == "helmholtz":
            return helmholtz_pair(R, 0.5 * I, n_segments=n, wire_radius=a)
        if geometry == "solenoid":
            return solenoid(R, self.solenoid_length, self.solenoid_turns, I / self.solenoid_turns,
                            n_segments=max(n // 2, 60), wire_radius=a)
        raise ValueError(f"unknown geometry {geometry!r}")


@dataclass
class IsotropicResult:
    geometry: str
    kinetic_energy_mev: float
    rigidity_tm: float
    field: MagneticField | None
    region: SphericalRegion
    trajectories: list[Trajectory]
    summary: metrics.ShieldingSummary
    min_distances: np.ndarray
    statuses: list[str]
    hit_fraction_ci: tuple[float, float]
    coil_hit_fraction_ci: tuple[float, float]
    wall_time_s: float

    @property
    def hit_fraction(self) -> float:
        return self.summary.hits / self.summary.total_particles

    @property
    def coil_hit_fraction(self) -> float:
        return self.summary.coil_hits / self.summary.total_particles


def run_isotropic(cfg: IsotropicConfig, geometry: str | None, kinetic_energy_mev: float,
                  baseline: list[Trajectory] | None = None) -> IsotropicResult:
    """One isotropic run; `geometry=None` means field off (baseline)."""
    import time

    region = SphericalRegion((0.0, 0.0, 0.0), cfg.protected_radius)
    particles = isotropic_launch(cfg.n_particles, cfg.launch_radius, kinetic_energy_mev, seed=cfg.seed)
    field = UniformField((0, 0, 0)) if geometry is None else cfg.make_field(geometry)
    speed = particles[0].speed
    t_max = 8.0 * cfg.boundary_radius / speed
    sim = BorisSimulator(field, protected_region=region, boundary_radius=cfg.boundary_radius,
                         steps_per_period=cfg.steps_per_period)
    t0 = time.time()
    trajs = sim.run_many(particles, t_max, store_every=cfg.store_every)
    wall = time.time() - t0
    summary = metrics.shielding_summary(trajs, baseline=baseline)
    n = len(trajs)
    return IsotropicResult(
        geometry=geometry or "none", kinetic_energy_mev=kinetic_energy_mev, rigidity_tm=particles[0].rigidity,
        field=None if geometry is None else field, region=region, trajectories=trajs, summary=summary,
        min_distances=np.array([t.min_region_distance for t in trajs]), statuses=[t.status for t in trajs],
        hit_fraction_ci=metrics.wilson_interval(summary.hits, n),
        coil_hit_fraction_ci=metrics.wilson_interval(summary.coil_hits, n), wall_time_s=wall,
    )


@dataclass
class EnergySweepResult:
    config: IsotropicConfig
    geometry: str
    baseline: IsotropicResult
    runs: list[IsotropicResult]


def run_energy_sweep(cfg: IsotropicConfig | None = None, geometry: str = "loop") -> EnergySweepResult:
    """Experiment 4: hit fraction vs. kinetic energy for one coil geometry."""
    cfg = cfg or IsotropicConfig()
    base = run_isotropic(cfg, None, cfg.energies_mev[0])
    runs = [run_isotropic(cfg, geometry, T, baseline=base.trajectories) for T in cfg.energies_mev]
    return EnergySweepResult(cfg, geometry, base, runs)


@dataclass
class GeometryComparisonResult:
    config: IsotropicConfig
    kinetic_energy_mev: float
    baseline: IsotropicResult
    runs: list[IsotropicResult]       # one per geometry


def run_geometry_comparison(cfg: IsotropicConfig | None = None, kinetic_energy_mev: float = 100.0,
                            geometries=("loop", "helmholtz", "solenoid")) -> GeometryComparisonResult:
    """Experiment 5: same total ampere-turns and radius, different coil arrangements."""
    cfg = cfg or IsotropicConfig()
    base = run_isotropic(cfg, None, kinetic_energy_mev)
    runs = [run_isotropic(cfg, g, kinetic_energy_mev, baseline=base.trajectories) for g in geometries]
    return GeometryComparisonResult(cfg, kinetic_energy_mev, base, runs)


def hit_latitudes(result: IsotropicResult) -> np.ndarray:
    """Latitude [deg] of the hit points on the protected sphere (axis = coil axis z).
    Shows where particles get through: a single loop / Helmholtz pair leaves
    polar cusps open (field lines enter the sphere along the axis)."""
    pts = np.array([t.final_position for t in result.trajectories if t.status == "hit"])
    if len(pts) == 0:
        return np.array([])
    return np.degrees(np.arcsin(np.clip(pts[:, 2] / np.linalg.norm(pts, axis=1), -1, 1)))


# ---------------------------------------------------------------------------
# Experiment 6: Stormer validation of the time-reversal solver
# ---------------------------------------------------------------------------
@dataclass
class StormerValidationResult:
    latitudes_deg: np.ndarray
    analytic_cutoff_tm: np.ndarray
    simulated_cutoff_tm: np.ndarray
    bracket_rel_width: float
    direction_map: object
    map_rigidity_tm: float
    map_agreement: float
    map_predicted: np.ndarray
    map_violations: int = 0          # cells allowed by the simulation but forbidden by the Stormer cone (must be 0)
    map_penumbra: int = 0            # cells allowed by the cone but shadowed by the body (re-entry)


def run_stormer_validation(latitudes_deg=(0, 15, 30, 45, 60, 75), bisection_iters: int = 7,
                           map_rigidity_factor: float = 2.0, n_zenith: int = 18, n_azimuth: int = 36) -> StormerValidationResult:
    """Earth-like dipole (M = 8e22 A m^2, r = 6371 km): vertical cutoff vs. latitude by
    bisection in rigidity, and the full arrival-direction map at the equator vs. the
    Stormer cone formula."""
    from simulation import constants as const
    from simulation import stormer
    from simulation.magnetic_field import DipoleField

    R_E = 6.371e6
    d = DipoleField.along_z(8.0e22)
    reg = SphericalRegion((0, 0, 0), R_E)
    lats = np.asarray(latitudes_deg, dtype=float)
    analytic = np.array([d.stormer_cutoff_rigidity(R_E, np.radians(l)) for l in lats])
    simulated = []
    for lat, Rc in zip(np.radians(lats), analytic):
        pt = R_E * np.array([np.cos(lat), 0.0, np.sin(lat)])
        lo, hi = 0.5 * Rc, 2.0 * Rc
        for _ in range(bisection_iters):
            mid = np.sqrt(lo * hi)
            res = stormer._run(d, reg, mid, pt[None, :] * (1 + 1e-9), (pt / R_E)[None, :], const.PROTON_MASS,
                               const.ELEMENTARY_CHARGE, 64, 40000, 30.0, 0.02, None, 0.0)
            if res.statuses[0] == "escaped":
                hi = mid
            else:
                lo = mid
        simulated.append(np.sqrt(lo * hi))
    R0 = map_rigidity_factor * analytic[0]
    dm = stormer.direction_map(d, reg, [R_E, 0, 0], R0, n_zenith=n_zenith, n_azimuth=n_azimuth)
    Z, A = np.meshgrid(np.radians(dm.zenith_deg), np.radians(dm.azimuth_deg), indexing="ij")
    pred = R0 > d.stormer_cutoff_rigidity(R_E, 0.0, Z, A + stormer.STORMER_AZIMUTH_OFFSET)
    return StormerValidationResult(lats, analytic, np.array(simulated), (2.0 / 0.5) ** (0.5 ** bisection_iters) - 1,
                                   dm, R0, float(np.mean(pred == dm.allowed)), pred,
                                   int(np.sum(dm.allowed & ~pred)), int(np.sum(~dm.allowed & pred)))


# ---------------------------------------------------------------------------
# Experiments 7-8: coil topologies at equal stored energy
# ---------------------------------------------------------------------------
@dataclass
class DesignStudyConfig:
    protected_radius: float = 1.0
    coil_radius: float = 2.0
    conductor_radius: float = 0.1
    rigidities_tm: tuple = tuple(np.logspace(-1, 1, 9))       # 0.1 ... 10 T m  (T = 1.3 MeV ... 2.1 GeV)
    energies_mj: tuple = (10.0, 30.0, 100.0, 300.0, 1000.0)
    reference_energy_mj: float = 100.0
    n_samples: int = 600
    seed: int = 0
    phi_gv: float = 0.55
    geometries: tuple = ("loop", "helmholtz", "toroid", "capped_toroid")
    grid_half_extent: float = 5.0
    grid_n: int = 81
    n_segments: int = 180
    steps_per_period: int = 64
    max_steps: int = 20000
    specific_strength_steel: float = 1.0e5      # J/kg  (sigma/rho)
    specific_strength_cfrp: float = 5.0e5

    def make_geometry(self, name: str) -> MagneticField:
        """Geometry at a reference current of 1e6 A per loop (scaled to energy later)."""
        from simulation.magnetic_field import capped_toroid, toroidal_ring

        R, a, n, I0 = self.coil_radius, self.conductor_radius, self.n_segments, 1.0e6
        if name == "loop":
            return CircularCurrentLoop(R, I0, n_segments=n, wire_radius=a)
        if name == "helmholtz":
            return helmholtz_pair(R, I0, n_segments=n, wire_radius=a)
        if name == "toroid":
            # 8 coils of radius 1 m on a ring of radius 2.5 m: inner edge at 1.5 m, clear of the 1 m sphere
            return toroidal_ring(8, 1.25 * R, 0.5 * R, I0, n_segments=n, wire_radius=a)
        if name == "capped_toroid":
            return capped_toroid(8, 1.25 * R, 0.5 * R, I0, cap_radius=0.75 * R, cap_distance=R, cap_current=I0,
                                 n_segments=n, wire_radius=a)
        raise ValueError(f"unknown geometry {name!r}")


@dataclass
class DesignPoint:
    geometry: str
    energy_j: float
    scale: float                      # current factor relative to the 1e6 A reference
    peak_conductor_field_t: float
    virial_mass_steel_kg: float
    virial_mass_cfrp_kg: float
    transmission: list                # TransmissionResult per rigidity (conductor absorbing)
    gcr: dict                         # flux_weighted_transmission output (protons)
    dose: dict = field(default_factory=dict)          # dose_weighted_transmission output (H, He, C, O, Fe proxy)
    transparent: dict | None = None   # upper bound with a transparent conductor (reference energy only)
    spe: dict = field(default_factory=dict)           # spe_weighted_transmission (King 1972), absorbing conductor
    habitat_field: dict = field(default_factory=dict) # |B| inside the protected sphere [T]

    @property
    def curve(self) -> tuple[np.ndarray, np.ndarray]:
        return (np.array([t.rigidity_tm for t in self.transmission]),
                np.array([t.transmission for t in self.transmission]))

    @property
    def trapped_fraction(self) -> float:
        return sum(t.trapped for t in self.transmission) / sum(t.n_samples for t in self.transmission)


@dataclass
class DesignStudyResult:
    config: DesignStudyConfig
    points: list[DesignPoint]         # all (geometry, energy) combinations
    base_energy_j: dict               # stored energy of each geometry at the 1e6 A reference
    grid_check: dict                  # transmission with grid vs. exact field for one case

    def reference(self, geometry: str) -> DesignPoint:
        e = self.config.reference_energy_mj * 1e6
        return next(p for p in self.points if p.geometry == geometry and abs(p.energy_j - e) < 1e-6 * e)

    def by_geometry(self, geometry: str) -> list[DesignPoint]:
        return sorted((p for p in self.points if p.geometry == geometry), key=lambda p: p.energy_j)


def run_design_study(cfg: DesignStudyConfig | None = None, progress=None) -> DesignStudyResult:
    """Experiments 7 (transmission curves at the reference energy) and 8 (Pareto over energy).

    For each geometry the field is evaluated once on a grid at the reference
    current; currents are then scaled so that the stored energy (from the
    inductance matrix) equals each target, which only rescales the grid.
    """
    from simulation import gcr, inductance as ind, stormer
    from simulation.grid_field import GridField

    cfg = cfg or DesignStudyConfig()
    region = SphericalRegion((0.0, 0.0, 0.0), cfg.protected_radius)
    points, base_energy = [], {}
    grid_check = {}
    for name in cfg.geometries:
        base = cfg.make_geometry(name)
        e_base = ind.stored_energy(base)
        base_energy[name] = e_base
        grid = GridField(base, cfg.grid_half_extent, cfg.grid_n)
        for e_mj in cfg.energies_mj:
            e_target = e_mj * 1e6
            s = np.sqrt(e_target / e_base)
            field = grid.scaled(s)
            exact = ind.scale_to_energy(base, e_target)
            peak = ind.peak_conductor_field(exact)
            curve = [stormer.transmission(field, region, R, n_samples=cfg.n_samples, seed=cfg.seed,
                                          steps_per_period=cfg.steps_per_period, max_steps=cfg.max_steps)
                     for R in cfg.rigidities_tm]
            Rs, Ts = [t.rigidity_tm for t in curve], [t.transmission for t in curve]
            w = gcr.flux_weighted_transmission(Rs, Ts, cfg.phi_gv)
            dose = gcr.dose_weighted_transmission(Rs, Ts, cfg.phi_gv)
            dose["sensitivity"] = {f"heavy_x{h:g}": gcr.dose_weighted_transmission(Rs, Ts, cfg.phi_gv, heavy_ion_scale=h)["weighted_transmission"]
                                   for h in (0.5, 2.0)}
            dose["sensitivity"].update({f"phi_{ph:g}GV": gcr.dose_weighted_transmission(Rs, Ts, ph)["weighted_transmission"]
                                        for ph in (0.40, 1.0)})
            dp = DesignPoint(name, e_target, s, peak, ind.virial_mass_bound(e_target, cfg.specific_strength_steel),
                             ind.virial_mass_bound(e_target, cfg.specific_strength_cfrp), curve, w, dose,
                             spe=gcr.spe_weighted_transmission(Rs, Ts, "king1972"),
                             habitat_field=ind.habitat_field(exact, cfg.protected_radius))
            if abs(e_mj - cfg.reference_energy_mj) < 1e-9:
                tcurve = [stormer.transmission(field, region, R, n_samples=cfg.n_samples, seed=cfg.seed,
                                               steps_per_period=cfg.steps_per_period, max_steps=cfg.max_steps,
                                               conductor_mode="transparent") for R in cfg.rigidities_tm]
                Tt = [t.transmission for t in tcurve]
                dp.transparent = {"transmission": Tt, "coil_hits_absorbing": [t.forbidden_coil for t in curve],
                                  "flux_weighted_transmission": gcr.flux_weighted_transmission(Rs, Tt, cfg.phi_gv)["weighted_transmission"],
                                  "dose_weighted_transmission": gcr.dose_weighted_transmission(Rs, Tt, cfg.phi_gv)["weighted_transmission"],
                                  "spe_dose_weighted_transmission": gcr.spe_weighted_transmission(Rs, Tt, "king1972")["dose_weighted_transmission"],
                                  "trapped": [t.trapped for t in tcurve]}
            points.append(dp)
            if progress:
                progress(dp)
            if name == cfg.geometries[0] and abs(e_mj - cfg.reference_energy_mj) < 1e-9:
                R_chk = cfg.rigidities_tm[len(cfg.rigidities_tm) // 3]
                t_exact = stormer.transmission(exact, region, R_chk, n_samples=cfg.n_samples, seed=cfg.seed,
                                               steps_per_period=cfg.steps_per_period, max_steps=cfg.max_steps)
                t_grid = next(t for t in curve if abs(t.rigidity_tm - R_chk) < 1e-12)
                grid_check = {"geometry": name, "rigidity_tm": float(R_chk), "transmission_exact": t_exact.transmission,
                              "transmission_grid": t_grid.transmission, "ci_exact": t_exact.transmission_ci95,
                              "same_sample_agreement": float(np.mean(t_exact.statuses == t_grid.statuses))}
    return DesignStudyResult(cfg, points, base_energy, grid_check)


# ---------------------------------------------------------------------------
# Experiment 9: coil radius vs. protected radius (near-field leakage)
# ---------------------------------------------------------------------------
@dataclass
class RadiusScanConfig:
    protected_radius: float = 1.0
    coil_radii: tuple = (1.25, 1.5, 2.0, 3.0, 4.0)
    energy_mj: float = 100.0
    reference_coil_radius: float = 2.0        # the equal-moment series uses the moment of this loop at energy_mj
    rigidities_tm: tuple = tuple(np.logspace(-1, 1, 6))
    n_samples: int = 400
    seed: int = 0
    conductor_radius: float = 0.1
    n_segments: int = 180
    steps_per_period: int = 64
    max_steps: int = 20000
    phi_gv: float = 0.55


@dataclass
class RadiusScanPoint:
    mode: str                     # "equal_energy", "equal_moment" or "ideal_dipole"
    coil_radius: float            # nan for the ideal dipole
    current: float
    dipole_moment: float
    energy_j: float
    peak_conductor_field_t: float
    transmission: list
    gcr: dict

    @property
    def curve(self):
        return (np.array([t.rigidity_tm for t in self.transmission]), np.array([t.transmission for t in self.transmission]))


@dataclass
class RadiusScanResult:
    config: RadiusScanConfig
    points: list[RadiusScanPoint]
    reference_moment: float

    def series(self, mode: str) -> list[RadiusScanPoint]:
        return sorted((p for p in self.points if p.mode == mode), key=lambda p: p.coil_radius)


def run_radius_scan(cfg: RadiusScanConfig | None = None, progress=None) -> RadiusScanResult:
    """Why does a loop leak where a dipole confines?  Scan the coil radius around a
    fixed protected sphere, once at equal stored energy and once at equal dipole
    moment (same far field), and add the ideal point dipole as the limit."""
    from simulation import gcr, inductance as ind, stormer
    from simulation.magnetic_field import DipoleField

    cfg = cfg or RadiusScanConfig()
    region = SphericalRegion((0.0, 0.0, 0.0), cfg.protected_radius)
    e_target = cfg.energy_mj * 1e6
    ref = ind.scale_to_energy(CircularCurrentLoop(cfg.reference_coil_radius, 1e6, n_segments=cfg.n_segments,
                                                  wire_radius=cfg.conductor_radius), e_target)
    m_ref = float(np.linalg.norm(ref.dipole_moment))

    def evaluate(mode, field, radius, current, moment, energy, peak):
        curve = [stormer.transmission(field, region, R, n_samples=cfg.n_samples, seed=cfg.seed,
                                      steps_per_period=cfg.steps_per_period, max_steps=cfg.max_steps)
                 for R in cfg.rigidities_tm]
        w = gcr.flux_weighted_transmission([t.rigidity_tm for t in curve], [t.transmission for t in curve], cfg.phi_gv)
        w["dose_weighted_transmission"] = gcr.dose_weighted_transmission([t.rigidity_tm for t in curve], [t.transmission for t in curve],
                                                                          cfg.phi_gv)["weighted_transmission"]
        pt = RadiusScanPoint(mode, radius, current, moment, energy, peak, curve, w)
        if progress:
            progress(pt)
        return pt

    points = []
    for Rc in cfg.coil_radii:
        base = CircularCurrentLoop(Rc, 1e6, n_segments=cfg.n_segments, wire_radius=cfg.conductor_radius)
        eq_e = ind.scale_to_energy(base, e_target)
        points.append(evaluate("equal_energy", eq_e, Rc, eq_e.current, float(np.linalg.norm(eq_e.dipole_moment)),
                               e_target, ind.peak_conductor_field(eq_e)))
        I_m = m_ref / (np.pi * Rc**2)
        eq_m = CircularCurrentLoop(Rc, I_m, n_segments=cfg.n_segments, wire_radius=cfg.conductor_radius)
        points.append(evaluate("equal_moment", eq_m, Rc, I_m, m_ref, ind.stored_energy(eq_m), ind.peak_conductor_field(eq_m)))
    points.append(evaluate("ideal_dipole", DipoleField.along_z(m_ref), float("nan"), float("nan"), m_ref, float("nan"), float("nan")))
    return RadiusScanResult(cfg, points, m_ref)


# ---------------------------------------------------------------------------
# Experiment 10: the SPE shelter, costed - magnets vs. polyethylene at habitat scale
# ---------------------------------------------------------------------------
# Scaling law used here (exact for static fields, see docs/physics.md 7.5): if a coil
# system is scaled geometrically by s (all lengths, including the protected radius
# and the conductor radius) and its currents by k, the field is B(x) = (k/s) B_1(x/s)
# and a particle of rigidity R follows the similar trajectory of the reference
# particle with rigidity R/k.  The stored energy is E = k^2 s E_1.  Hence every
# geometry has ONE universal transmission curve U(rho), rho = R / k, computed once
# at the reference currents, and
#     T(R; s, E) = U( R * sqrt(s E_1 / E) ).
# Peak and habitat fields scale as (k/s) = sqrt(E / (s^3 E_1)).  The law is
# verified numerically in `run_spe_shelter_study` (scaling_check) and in the tests.
@dataclass
class SpeShelterConfig:
    habitat_radii_m: tuple = (1.0, 2.0, 3.0, 4.0)
    energies_mj: tuple = tuple(np.logspace(1, 4, 13))          # 10 MJ ... 10 GJ
    geometries: tuple = ("loop", "helmholtz", "toroid", "capped_toroid")
    events: tuple = ("aug1972", "oct1989", "oct2003")
    tissue_depths_g_cm2: tuple = (0.0, 5.0)                     # skin proxy, BFO-depth proxy
    reference_event: str = "oct1989"
    reference_depth_g_cm2: float = 5.0
    rho_grid_tm: tuple = tuple(np.logspace(-2, 1.2, 14))       # reduced rigidity R/k at the reference current
    conductor_modes: tuple = ("absorb", "transparent")
    n_samples: int = 600
    seed: int = 0
    grid_half_extent: float = 5.0
    grid_n: int = 81
    steps_per_period: int = 64
    max_steps: int = 20000
    materials: tuple = ("polyethylene", "aluminium")
    thicknesses_g_cm2: tuple = (0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0)
    reduction_targets: tuple = (0.25, 0.5, 0.9)
    magnet_mass_class: str = "best_design_hts"                 # 17.5 MJ/t, the most optimistic built-magnet figure
    specific_strength_steel: float = 1.0e5
    specific_strength_cfrp: float = 5.0e5
    design: DesignStudyConfig = field(default_factory=DesignStudyConfig)   # reference geometry (r_p = 1 m, R_coil = 2 m)
    scaling_check_geometry: str = "helmholtz"
    scaling_check_scale: float = 2.0


@dataclass
class UniversalCurve:
    geometry: str
    mode: str
    rho_tm: np.ndarray
    transmission: np.ndarray
    ci95: np.ndarray                 # (n, 2)
    coil_hits: np.ndarray
    wall_time_s: float
    coil_hit_distances: list | None = None   # per rho: distances [m] of the coil-hit points from the centre (reference scale)

    def at(self, rigidity_tm, k: float):
        """T(R) for currents scaled by k relative to the reference."""
        rho = np.asarray(rigidity_tm, dtype=float) / k
        return np.interp(np.log(rho), np.log(self.rho_tm), self.transmission,
                         left=self.transmission[0], right=self.transmission[-1])


@dataclass
class ActiveShelterPoint:
    geometry: str
    mode: str
    habitat_radius_m: float
    energy_j: float
    current_scale: float             # k
    peak_conductor_field_t: float
    habitat_field_max_t: float
    habitat_field_center_t: float
    virial_mass_steel_kg: float
    virial_mass_cfrp_kg: float
    magnet_mass_kg: dict             # empirical classes
    spe: dict                        # spe[event][f"depth_{d:g}"] = {"dose": T, "fluence": T}


@dataclass
class PassiveShelterPoint:
    material: str
    habitat_radius_m: float
    thickness_g_cm2: float
    mass_kg: float
    cutoff_energy_mev: float
    spe: dict                        # same layout as ActiveShelterPoint.spe


@dataclass
class SpeShelterResult:
    config: SpeShelterConfig
    curves: list[UniversalCurve]
    base_energy_j: dict
    base_peak_field_t: dict
    base_habitat_field: dict
    active: list[ActiveShelterPoint]
    passive: list[PassiveShelterPoint]
    scaling_check: dict
    equal_reduction: list[dict]

    def curve(self, geometry: str, mode: str) -> UniversalCurve:
        return next(c for c in self.curves if c.geometry == geometry and c.mode == mode)

    def active_series(self, geometry: str, radius: float, mode: str) -> list[ActiveShelterPoint]:
        return sorted((p for p in self.active if p.geometry == geometry and p.mode == mode and abs(p.habitat_radius_m - radius) < 1e-9),
                      key=lambda p: p.energy_j)

    def passive_series(self, material: str, radius: float) -> list[PassiveShelterPoint]:
        return sorted((p for p in self.passive if p.material == material and abs(p.habitat_radius_m - radius) < 1e-9),
                      key=lambda p: p.thickness_g_cm2)


def _depth_key(d: float) -> str:
    return f"depth_{d:g}"


def spe_reduction(point, event: str, depth: float) -> float:
    return 1.0 - point.spe[event][_depth_key(depth)]["dose"]


def run_spe_shelter_study(cfg: SpeShelterConfig | None = None, progress=None) -> SpeShelterResult:
    from simulation import gcr, inductance as ind, passive, stormer
    from simulation.grid_field import GridField

    cfg = cfg or SpeShelterConfig()
    region = SphericalRegion((0.0, 0.0, 0.0), cfg.design.protected_radius)
    curves, base_energy, base_peak, base_hab = [], {}, {}, {}
    # 1. universal curves at the reference current
    for name in cfg.geometries:
        base = cfg.design.make_geometry(name)
        base_energy[name] = ind.stored_energy(base)
        base_peak[name] = ind.peak_conductor_field(base)
        base_hab[name] = ind.habitat_field(base, cfg.design.protected_radius)
        grid = GridField(base, cfg.grid_half_extent, cfg.grid_n)
        for mode in cfg.conductor_modes:
            t0 = time.time()
            res = [stormer.transmission(grid, region, rho, n_samples=cfg.n_samples, seed=cfg.seed,
                                        steps_per_period=cfg.steps_per_period, max_steps=cfg.max_steps, conductor_mode=mode)
                   for rho in cfg.rho_grid_tm]
            c = UniversalCurve(name, mode, np.array(cfg.rho_grid_tm), np.array([t.transmission for t in res]),
                               np.array([t.transmission_ci95 for t in res]), np.array([t.forbidden_coil for t in res]),
                               time.time() - t0,
                               [np.linalg.norm(t.end_points[t.statuses == "coil_hit"], axis=1) for t in res])
            curves.append(c)
            if progress:
                progress(("curve", c))
    # 2. active points by the scaling law
    e1 = cfg.design.protected_radius
    active = []
    for name in cfg.geometries:
        for s in cfg.habitat_radii_m:
            for e_mj in cfg.energies_mj:
                E = e_mj * 1e6
                k = float(np.sqrt(E / ((s / e1) * base_energy[name])))
                fscale = k / (s / e1)
                for mode in cfg.conductor_modes:
                    c = next(cc for cc in curves if cc.geometry == name and cc.mode == mode)
                    spe = {}
                    for ev in cfg.events:
                        spe[ev] = {}
                        Rs = np.logspace(-2, 1.5, 120)
                        Ts = c.at(Rs, k)
                        for d in cfg.tissue_depths_g_cm2:
                            w = gcr.spe_weighted_transmission(Rs, Ts, ev, tissue_depth_g_cm2=d)
                            spe[ev][_depth_key(d)] = {"dose": w["dose_weighted_transmission"], "fluence": w["fluence_weighted_transmission"]}
                    active.append(ActiveShelterPoint(name, mode, s, E, k, fscale * base_peak[name],
                                                     fscale * base_hab[name]["max_t"], fscale * base_hab[name]["center_t"],
                                                     ind.virial_mass_bound(E, cfg.specific_strength_steel),
                                                     ind.virial_mass_bound(E, cfg.specific_strength_cfrp),
                                                     ind.magnet_mass_estimates_kg(E), spe))
    # 3. passive points
    E_grid = np.logspace(1, 3, 3000)
    pas = []
    for mat in cfg.materials:
        for s in cfg.habitat_radii_m:
            for t in cfg.thicknesses_g_cm2:
                spe = {}
                for ev in cfg.events:
                    J = gcr.spe_differential_fluence(E_grid, ev)
                    spe[ev] = {}
                    for d in cfg.tissue_depths_g_cm2:
                        r = passive.slab_transmission(E_grid, J, t, mat, d)
                        spe[ev][_depth_key(d)] = {"dose": r["dose_transmission"], "fluence": r["fluence_transmission"]}
                pas.append(PassiveShelterPoint(mat, s, t, passive.shell_mass_kg(s, t, mat),
                                               float(passive.energy_from_range(t, mat)), spe))
    # 4. numerical check of the scaling law with exact fields (no grid), same seed
    chk_geo, sc = cfg.scaling_check_geometry, cfg.scaling_check_scale
    base = cfg.design.make_geometry(chk_geo)
    scaled_cfg = DesignStudyConfig(protected_radius=cfg.design.protected_radius * sc, coil_radius=cfg.design.coil_radius * sc,
                                   conductor_radius=cfg.design.conductor_radius * sc, n_segments=cfg.design.n_segments)
    scaled = scaled_cfg.make_geometry(chk_geo)
    rho_chk = float(cfg.rho_grid_tm[len(cfg.rho_grid_tm) // 2])
    n_chk = min(cfg.n_samples, 300)
    t_ref = stormer.transmission(base, region, rho_chk, n_samples=n_chk, seed=cfg.seed, steps_per_period=cfg.steps_per_period,
                                 max_steps=cfg.max_steps)
    t_sc = stormer.transmission(scaled, SphericalRegion((0.0, 0.0, 0.0), cfg.design.protected_radius * sc), rho_chk,
                                n_samples=n_chk, seed=cfg.seed, steps_per_period=cfg.steps_per_period, max_steps=cfg.max_steps)
    scaling_check = {"geometry": chk_geo, "scale": sc, "rigidity_tm": rho_chk,
                     "energy_ratio": ind.stored_energy(scaled) / ind.stored_energy(base), "energy_ratio_expected": sc,
                     "transmission_reference": t_ref.transmission, "transmission_scaled": t_sc.transmission,
                     "same_sample_agreement": float(np.mean(t_ref.statuses == t_sc.statuses)),
                     "peak_field_ratio": ind.peak_conductor_field(scaled) / ind.peak_conductor_field(base), "peak_field_ratio_expected": 1 / sc}
    # 5. equal-reduction table (reference event, reference depth)
    table = []
    ev, d = cfg.reference_event, cfg.reference_depth_g_cm2
    for s in cfg.habitat_radii_m:
        for target in cfg.reduction_targets:
            row = {"habitat_radius_m": s, "target_reduction": target, "event": ev, "tissue_depth_g_cm2": d, "passive": {}, "active": {}}
            for mat in cfg.materials:
                ser = [p for p in pas if p.material == mat and p.habitat_radius_m == s]
                m = passive.mass_for_reduction([p.mass_kg for p in ser], [spe_reduction(p, ev, d) for p in ser], target)
                t = passive.mass_for_reduction([p.thickness_g_cm2 for p in ser], [spe_reduction(p, ev, d) for p in ser], target)
                row["passive"][mat] = {"mass_kg": m, "thickness_g_cm2": t}
            for name in cfg.geometries:
                for mode in cfg.conductor_modes:
                    ser = [p for p in active if p.geometry == name and p.mode == mode and p.habitat_radius_m == s]
                    red = [spe_reduction(p, ev, d) for p in ser]
                    E_need = passive.mass_for_reduction([p.energy_j for p in ser], red, target)
                    entry = {"energy_j": E_need}
                    if np.isfinite(E_need):
                        k = np.sqrt(E_need / ((s / e1) * base_energy[name]))
                        entry.update({"magnet_mass_kg": ind.magnet_mass_estimates_kg(E_need)[cfg.magnet_mass_class],
                                      "virial_mass_cfrp_kg": ind.virial_mass_bound(E_need, cfg.specific_strength_cfrp),
                                      "habitat_field_max_t": k / (s / e1) * base_hab[name]["max_t"],
                                      "peak_conductor_field_t": k / (s / e1) * base_peak[name]})
                    row["active"][f"{name}/{mode}"] = entry
            table.append(row)
    return SpeShelterResult(cfg, curves, base_energy, base_peak, base_hab, active, pas, scaling_check, table)
