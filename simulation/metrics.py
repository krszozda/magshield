"""Performance metrics for trajectories and shielding runs.

All functions take `Trajectory` objects from `simulation.integrator` and
return plain floats / dataclasses so that results can be serialised to JSON.

Shielding efficiency
--------------------
    efficiency = 1 - hits / total_particles

Limitations of this metric (documented here because they are easy to forget):
  * It depends entirely on the *launch distribution* (impact parameters,
    directions, energies). Adding particles that would never have hit the
    protected region inflates the efficiency without any physics.
    We therefore also report `baseline_hits` from a field-free reference run
    and the *incremental* efficiency  1 - hits / baseline_hits.
  * It is mono-energetic and single-species. Real space radiation is a broad
    spectrum (protons, alphas, heavy ions, electrons) and the hard part of the
    spectrum (GeV protons) is nearly undeflected by metre-scale fields.
  * A "deflected" particle may still hit other parts of a real spacecraft.
    Particles entering the coil conductor are counted separately as
    `coil_hits` (absorbed); the secondary radiation they would generate in
    the coil structure is not modelled.
  * It ignores dose: one 10 MeV proton and one 1 GeV proton count the same.
  * It says nothing about neutral radiation (gamma, X-ray, neutrons), which a
    magnetic field cannot deflect at all.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy.optimize import minimize_scalar

from simulation import physics
from simulation.integrator import Trajectory


# ---------------------------------------------------------------------------
# Single-trajectory metrics
# ---------------------------------------------------------------------------
def deflection_angle(traj: Trajectory) -> float:
    """Angle [rad] between the initial and final momentum vectors."""
    p0, p1 = traj.momenta[0], traj.momenta[-1]
    cosang = np.dot(p0, p1) / (np.linalg.norm(p0) * np.linalg.norm(p1))
    return float(np.arccos(np.clip(cosang, -1.0, 1.0)))


def initial_kinetic_energy(traj: Trajectory) -> float:
    return float(traj.kinetic_energies[0])


def final_kinetic_energy(traj: Trajectory) -> float:
    return float(traj.kinetic_energies[-1])


def relative_energy_drift(traj: Trajectory) -> float:
    """max_t |T(t) - T(0)| / T(0); should be ~ integration tolerance in a pure B field."""
    T = traj.kinetic_energies
    return float(np.max(np.abs(T - T[0])) / T[0])


def relative_momentum_drift(traj: Trajectory) -> float:
    p = traj.momentum_magnitudes
    return float(np.max(np.abs(p - p[0])) / p[0])


def analytical_larmor_radius(traj: Trajectory, b_vector) -> float:
    """r_L = p_perp / (|q| B) using the initial momentum and a *uniform* B vector."""
    B = np.asarray(b_vector, dtype=float)
    Bmag = np.linalg.norm(B)
    if Bmag == 0:
        return float("inf")
    p0 = traj.momenta[0]
    p_par = np.dot(p0, B) / Bmag
    p_perp = np.sqrt(max(np.dot(p0, p0) - p_par**2, 0.0))
    return float(physics.larmor_radius(p_perp, traj.particle.charge, Bmag))


def fit_circle_2d(points: np.ndarray) -> tuple[float, float, float]:
    """Algebraic (Kasa) least-squares circle fit to (N,2) points -> (xc, yc, r).

    Purely geometric: no physics enters, so it is an independent measurement
    of the gyro-radius from the simulated trajectory.
    """
    x, y = points[:, 0], points[:, 1]
    A = np.column_stack([2 * x, 2 * y, np.ones_like(x)])
    b = x * x + y * y
    (xc, yc, cst), *_ = np.linalg.lstsq(A, b, rcond=None)
    r = np.sqrt(cst + xc * xc + yc * yc)
    return float(xc), float(yc), float(r)


def simulated_larmor_radius(traj: Trajectory, b_vector, n_samples: int = 4000) -> float:
    """Gyro-radius measured geometrically from the trajectory projected on the
    plane perpendicular to B (circle fit)."""
    B = np.asarray(b_vector, dtype=float)
    Bmag = np.linalg.norm(B)
    if Bmag == 0:
        return float("inf")
    bhat = B / Bmag
    _, pos, _ = traj.sample(n_samples)
    helper = np.array([1.0, 0.0, 0.0]) if abs(bhat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(bhat, helper)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(bhat, e1)
    proj = np.column_stack([pos @ e1, pos @ e2])
    return fit_circle_2d(proj)[2]


def minimum_distance_to_region(traj: Trajectory, region, n_samples: int = 4000) -> float:
    """Minimum signed distance between the trajectory and the region.

    The dense solution is sampled at `n_samples` times to bracket the minimum,
    then refined with a bounded scalar minimisation (Brent) on the continuous
    interpolant, so the result is not limited by the sampling step.
    Negative or zero means the trajectory entered / touched the region.
    """
    if traj.min_region_distance is not None:
        return float(traj.min_region_distance)
    ts, pos, _ = traj.sample(n_samples)
    d = region.signed_distance(pos)
    i = int(np.argmin(d))
    if traj.dense is None or len(ts) < 3:
        return float(d[i])
    lo, hi = ts[max(i - 1, 0)], ts[min(i + 1, len(ts) - 1)]
    if hi <= lo:
        return float(d[i])
    res = minimize_scalar(lambda t: float(region.signed_distance(traj.dense(t)[:3])), bounds=(lo, hi),
                          method="bounded", options={"xatol": 1e-14 * max(abs(hi), 1.0)})
    return float(min(d[i], res.fun))


def path_length(traj: Trajectory, n_samples: int = 4000) -> float:
    _, pos, _ = traj.sample(n_samples)
    return float(np.sum(np.linalg.norm(np.diff(pos, axis=0), axis=1)))


@dataclass
class TrajectoryMetrics:
    particle_id: str
    status: str
    deflection_angle_deg: float
    initial_kinetic_energy_mev: float
    final_kinetic_energy_mev: float
    relative_energy_drift: float
    relative_momentum_drift: float
    min_distance_to_region_m: float | None
    path_length_m: float
    n_rhs_evaluations: int

    def to_dict(self) -> dict:
        return asdict(self)


def trajectory_metrics(traj: Trajectory, region=None) -> TrajectoryMetrics:
    from simulation.constants import JOULE_TO_MEV

    return TrajectoryMetrics(
        particle_id=traj.particle.particle_id,
        status=traj.status,
        deflection_angle_deg=float(np.degrees(deflection_angle(traj))),
        initial_kinetic_energy_mev=initial_kinetic_energy(traj) * JOULE_TO_MEV,
        final_kinetic_energy_mev=final_kinetic_energy(traj) * JOULE_TO_MEV,
        relative_energy_drift=relative_energy_drift(traj),
        relative_momentum_drift=relative_momentum_drift(traj),
        min_distance_to_region_m=None if region is None else minimum_distance_to_region(traj, region),
        path_length_m=path_length(traj),
        n_rhs_evaluations=traj.n_rhs_evaluations,
    )


# ---------------------------------------------------------------------------
# Ensemble (shielding) metrics
# ---------------------------------------------------------------------------
@dataclass
class ShieldingSummary:
    total_particles: int
    hits: int
    deflected: int           # escaped through the boundary without touching the region
    coil_hits: int           # absorbed by the coil conductor (not counted as deflected)
    unresolved: int          # time limit reached / solver failure
    efficiency: float        # 1 - hits/total
    baseline_hits: int | None = None
    incremental_efficiency: float | None = None   # 1 - hits/baseline_hits
    mean_deflection_angle_deg: float = 0.0
    max_relative_energy_drift: float = 0.0

    def to_dict(self) -> dict:
        return asdict(self)


def shielding_summary(trajectories: list[Trajectory], baseline: list[Trajectory] | None = None) -> ShieldingSummary:
    """Count hits / deflections and compute efficiency = 1 - hits/total.

    `baseline` (optional) is the same launch set integrated without a field;
    it gives the number of particles that would have hit anyway and hence the
    incremental efficiency. See module docstring for the limitations.
    """
    statuses = [t.status for t in trajectories]
    n = len(trajectories)
    hits = statuses.count("hit")
    deflected = statuses.count("escaped")
    coil_hits = statuses.count("coil_hit")
    unresolved = n - hits - deflected - coil_hits
    eff = 1.0 - hits / n if n else float("nan")
    base_hits = None
    inc = None
    if baseline is not None:
        base_hits = sum(1 for t in baseline if t.status == "hit")
        inc = (1.0 - hits / base_hits) if base_hits else float("nan")
    return ShieldingSummary(
        total_particles=n, hits=hits, deflected=deflected, coil_hits=coil_hits, unresolved=unresolved, efficiency=eff,
        baseline_hits=base_hits, incremental_efficiency=inc,
        mean_deflection_angle_deg=float(np.mean([np.degrees(deflection_angle(t)) for t in trajectories])) if n else 0.0,
        max_relative_energy_drift=float(max(relative_energy_drift(t) for t in trajectories)) if n else 0.0,
    )


def wilson_interval(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    """Wilson score 95 % confidence interval for a binomial fraction k/n.

    Used for hit fractions from Monte-Carlo launch sets: the statistical
    uncertainty of a count must be reported with the count.
    """
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))
