r"""Trajectory integration of the relativistic Lorentz-force equation.

State vector  y = (x, y, z, p_x, p_y, p_z)  in SI units.

    dr/dt = p / (gamma(p) m),      gamma = sqrt(1 + |p|^2/(m c)^2)
    dp/dt = q (E(r) + v x B(r))

Integrator choice
-----------------
``scipy.integrate.solve_ivp`` with the explicit Dormand-Prince 8(5,3) method
(``DOP853``).  Justification:
  * The system is smooth and non-stiff (gyro-period >> any other time scale
    for static fields), so an explicit high-order method is appropriate.
  * 8th order with embedded error control reaches ~1e-10 relative accuracy
    with far fewer force evaluations than RK45; each force evaluation of a
    Biot-Savart coil costs O(n_segments), so evaluations are the budget.
  * It supports dense output (for smooth plots and accurate minimum-distance
    estimates) and root-finding *events* (hit / exit detection).
  Trade-off: DOP853 is not symplectic/volume-preserving, so energy is not
  conserved *exactly* in a pure B field; it is conserved to the tolerance.
  For very long integrations (>> 1e4 gyro-periods) a Boris-type pusher would
  be preferable; the energy drift is reported as a validation metric.

Tolerances
----------
Position (~metres) and momentum (~1e-20 kg m/s) differ by ~20 orders of
magnitude, so a single scalar `atol` would be either useless for p or
absurdly tight for r.  We therefore pass a *vector* absolute tolerance:
    atol = [atol_position]*3 + [atol_momentum_rel * |p_0|]*3
with defaults 1e-9 m and 1e-10 relative to the initial momentum, together
with rtol = 1e-10.  All of these can be tightened for convergence studies
(see ``experiments.convergence_study``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy.integrate import solve_ivp

from simulation import physics
from simulation.constants import SPEED_OF_LIGHT as C
from simulation.magnetic_field import MagneticField
from simulation.particles import Particle


# ---------------------------------------------------------------------------
# Protected region & simulation boundary
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SphericalRegion:
    """Protected spacecraft volume: sphere of radius `radius` at `center`."""

    center: np.ndarray
    radius: float

    def __post_init__(self):
        object.__setattr__(self, "center", np.asarray(self.center, dtype=float).reshape(3))
        if self.radius <= 0:
            raise ValueError("radius must be positive")

    def signed_distance(self, points) -> np.ndarray:
        """Distance to the surface; negative inside."""
        pts = np.asarray(points, dtype=float)
        return np.linalg.norm(pts - self.center, axis=-1) - self.radius


@dataclass(frozen=True)
class CylindricalRegion:
    """Protected volume: finite cylinder of radius `radius`, half-length `half_length`
    along `axis` through `center`."""

    center: np.ndarray
    radius: float
    half_length: float
    axis: np.ndarray = field(default_factory=lambda: np.array([0.0, 0.0, 1.0]))

    def __post_init__(self):
        object.__setattr__(self, "center", np.asarray(self.center, dtype=float).reshape(3))
        a = np.asarray(self.axis, dtype=float).reshape(3)
        object.__setattr__(self, "axis", a / np.linalg.norm(a))
        if self.radius <= 0 or self.half_length <= 0:
            raise ValueError("radius and half_length must be positive")

    def signed_distance(self, points) -> np.ndarray:
        pts = np.asarray(points, dtype=float)
        rel = pts - self.center
        axial = rel @ self.axis
        radial = np.linalg.norm(rel - np.outer(axial, self.axis).reshape(rel.shape), axis=-1)
        d_rad = radial - self.radius
        d_ax = np.abs(axial) - self.half_length
        outside = np.hypot(np.maximum(d_rad, 0.0), np.maximum(d_ax, 0.0))
        inside = np.minimum(np.maximum(d_rad, d_ax), 0.0)
        return outside + inside


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------
@dataclass
class Trajectory:
    """Result of integrating one particle."""

    particle: Particle
    t: np.ndarray                 # (M,)   [s]
    positions: np.ndarray         # (M,3)  [m]
    momenta: np.ndarray           # (M,3)  [kg m/s]
    status: str                   # "hit", "coil_hit", "escaped", "time_limit", "failed"
    n_rhs_evaluations: int
    message: str = ""
    dense: Callable | None = None  # solve_ivp dense output (callable t -> y)
    min_region_distance: float | None = None   # tracked at every step by BorisSimulator

    @property
    def kinetic_energies(self) -> np.ndarray:
        return physics.kinetic_energy_from_momentum(self.momenta, self.particle.mass)

    @property
    def momentum_magnitudes(self) -> np.ndarray:
        return np.linalg.norm(self.momenta, axis=1)

    @property
    def final_position(self) -> np.ndarray:
        return self.positions[-1]

    @property
    def final_momentum(self) -> np.ndarray:
        return self.momenta[-1]

    def sample(self, n: int = 2000) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Evaluate the dense solution at `n` uniformly spaced times."""
        if self.dense is None:
            return self.t, self.positions, self.momenta
        ts = np.linspace(self.t[0], self.t[-1], n)
        y = self.dense(ts).T
        return ts, y[:, :3], y[:, 3:]


def _conductor_radius(field) -> float | None:
    """Smallest conductor radius of the field's solid parts, or None."""
    radii = []
    stack = [field]
    while stack:
        f = stack.pop()
        if hasattr(f, "fields"):
            stack.extend(f.fields)
        elif hasattr(f, "wire_radius"):
            radii.append(f.wire_radius)
    return min(radii) if radii else None


def _event_size(region, conductor_radius) -> float:
    """Smallest geometric feature an event must not skip (inf if none)."""
    size = np.inf
    if region is not None:
        size = region.radius
        if hasattr(region, "half_length"):
            size = min(size, region.half_length)
    if conductor_radius is not None:
        size = min(size, conductor_radius)
    return size


# ---------------------------------------------------------------------------
# Simulator
# ---------------------------------------------------------------------------
class LorentzSimulator:
    """Integrates particles independently in a static field.

    Parameters
    ----------
    field : MagneticField
        Field model providing B(r) (and E(r), zero by default).
    protected_region : SphericalRegion | CylindricalRegion | None
        Terminal event when a trajectory touches it ("hit").
    boundary_radius : float | None
        Sphere |r| = boundary_radius around the origin; leaving it is a
        terminal event ("escaped").
    rtol, atol_position, atol_momentum_rel : float
        Tolerances, see module docstring.
    method : str
        Any explicit solve_ivp method; DOP853 by default.
    """

    def __init__(self, field: MagneticField, protected_region=None, boundary_radius: float | None = None,
                 rtol: float = 1e-10, atol_position: float = 1e-9, atol_momentum_rel: float = 1e-10,
                 method: str = "DOP853", max_step: float = np.inf):
        self.field = field
        self.protected_region = protected_region
        self.boundary_radius = boundary_radius
        self.rtol = rtol
        self.atol_position = atol_position
        self.atol_momentum_rel = atol_momentum_rel
        self.method = method
        self.max_step = max_step
        # smallest conductor radius among the sources (None = no solid parts)
        self.conductor_radius = _conductor_radius(field)

    # ----- right-hand side ---------------------------------------------------
    def rhs(self, t: float, y: np.ndarray, charge: float, mass: float) -> np.ndarray:
        r, p = y[:3], y[3:]
        v = physics.velocity_from_momentum(p, mass)
        B = self.field.B(r)
        E = self.field.E(r)
        return np.concatenate([v, physics.lorentz_force(charge, v, E, B)])

    # ----- events --------------------------------------------------------------
    def _events(self):
        events = []
        if self.protected_region is not None:
            region = self.protected_region

            def hit(t, y, *args):
                return region.signed_distance(y[:3])
            hit.terminal, hit.direction = True, -1
            events.append(hit)
        if self.conductor_radius is not None:
            fld = self.field

            def coil_hit(t, y, *args):
                return fld.obstacle_distance(y[:3])
            coil_hit.terminal, coil_hit.direction = True, -1
            events.append(coil_hit)
        if self.boundary_radius is not None:
            rb = self.boundary_radius

            def escape(t, y, *args):
                return np.linalg.norm(y[:3]) - rb
            escape.terminal, escape.direction = True, 1
            events.append(escape)
        return events

    # ----- public API ---------------------------------------------------------
    def run(self, particle: Particle, t_max: float, t_eval=None, dense_output: bool = True) -> Trajectory:
        """Integrate a single particle for `t_max` seconds (or until an event)."""
        y0 = np.concatenate([particle.position, particle.momentum])
        p0 = particle.momentum_magnitude
        atol = np.array([self.atol_position] * 3 + [self.atol_momentum_rel * p0] * 3)
        events = self._events()
        # Event functions are only sampled at step end-points: a step longer than
        # the protected region could jump over it without a sign change (the
        # signed distance dips below zero and comes back within one step).
        # Cap the step so a particle cannot cross more than half the region's
        # smallest dimension per step. |v| <= c, and in a pure B field |v| is
        # constant, so the current speed is a safe reference.
        max_step = self.max_step
        size = _event_size(self.protected_region, self.conductor_radius)
        if np.isfinite(size):
            max_step = min(max_step, 0.5 * size / particle.speed)
        sol = solve_ivp(
            self.rhs, (0.0, t_max), y0, method=self.method, rtol=self.rtol, atol=atol,
            args=(particle.charge, particle.mass), events=events or None, dense_output=dense_output,
            t_eval=t_eval, max_step=max_step,
        )
        status = "failed"
        if sol.status == 0:
            status = "time_limit"
        elif sol.status == 1:
            # which terminal event fired?
            names = []
            if self.protected_region is not None:
                names.append("hit")
            if self.conductor_radius is not None:
                names.append("coil_hit")
            if self.boundary_radius is not None:
                names.append("escaped")
            for name, te in zip(names, sol.t_events):
                if len(te):
                    status = name
        t, y = sol.t, sol.y
        if sol.status == 1 and t_eval is not None:
            # append the exact event point so the trajectory ends on the surface
            ye = np.concatenate([ye for ye in sol.y_events if len(ye)])[-1]
            te = np.concatenate([te for te in sol.t_events if len(te)])[-1]
            t = np.append(t, te)
            y = np.column_stack([y, ye])
        return Trajectory(
            particle=particle, t=t, positions=y[:3].T.copy(), momenta=y[3:].T.copy(), status=status,
            n_rhs_evaluations=int(sol.nfev), message=sol.message, dense=sol.sol if dense_output else None,
        )

    def run_many(self, particles, t_max: float, **kwargs) -> list[Trajectory]:
        """Integrate each particle independently (no inter-particle forces)."""
        return [self.run(p, t_max, **kwargs) for p in particles]


def _bisect_crossing(f, a: np.ndarray, b: np.ndarray, iters: int = 48) -> np.ndarray:
    """Vectorised bisection for the point on each segment a->b where f changes sign
    (f(a) > 0 >= f(b)); returns points with |f| ~ 1e-14 * |b - a|."""
    lo, hi = np.zeros(len(a)), np.ones(len(a))
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        pos = a + mid[:, None] * (b - a)
        fm = f(pos)
        lo = np.where(fm > 0, mid, lo)
        hi = np.where(fm > 0, hi, mid)
    return a + hi[:, None] * (b - a)


def _chord_minimum(f, a: np.ndarray, b: np.ndarray, iters: int = 24) -> np.ndarray:
    """Vectorised golden-section search of min f along each segment a->b
    (f is the signed distance, unimodal along a chord for convex regions)."""
    g = (np.sqrt(5.0) - 1.0) / 2.0
    lo, hi = np.zeros(len(a)), np.ones(len(a))
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1 = f(a + x1[:, None] * (b - a))
    f2 = f(a + x2[:, None] * (b - a))
    for _ in range(iters):
        left = f1 < f2
        hi = np.where(left, x2, hi)
        lo = np.where(left, lo, x1)
        x1n = hi - g * (hi - lo)
        x2n = lo + g * (hi - lo)
        f_new = f(a + np.where(left, x1n, x2n)[:, None] * (b - a))
        f1, f2 = np.where(left, f_new, f2), np.where(left, f1, f_new)
        x1, x2 = x1n, x2n
    return np.minimum(np.minimum(f1, f2), np.minimum(f(a), f(b)))


# ---------------------------------------------------------------------------
# Boris pusher (volume-preserving, vectorised over particles)
# ---------------------------------------------------------------------------
class BorisSimulator:
    r"""Relativistic Boris pusher with per-particle adaptive time step.

    Scheme (one step of length dt, synchronised r and p; Strang splitting of
    the drift and the kick, second order, time-reversible):

        r_half = r + v(p) dt/2
        p_minus = p + q E(r_half) dt/2
        t = q B(r_half) dt / (2 gamma(p_minus) m),  s = 2 t / (1 + |t|^2)
        p_prime = p_minus + p_minus x t
        p_plus  = p_minus + p_prime x s                 (exact rotation of p_minus)
        p_new   = p_plus + q E(r_half) dt/2
        r_new   = r_half + v(p_new) dt/2

    Properties (Boris 1970; Qin et al. 2013):
      * In a pure magnetic field |p| is conserved to round-off at every step,
        for any dt (the kick is a pure rotation), so kinetic energy is exact.
      * Phase-space volume is preserved; no secular energy drift over long
        integrations, unlike adaptive Runge-Kutta.
      * The rotation angle per step is theta = 2 arctan(omega dt / 2) instead
        of omega dt: the gyro-frequency is under-estimated by a relative
        (omega dt)^2 / 12.  Because this drift-kick-drift form displaces the
        particle by (v_old + v_new) dt / 2 = |v| dt cos(theta/2) per step, the
        polygonal orbit has radius |v| dt cos(theta/2) / (2 sin(theta/2)) =
        |v| / omega = r_L *exactly* in a uniform field (verified to 1e-15 in
        the tests; the classical staggered leapfrog form instead has
        r_L sqrt(1 + (omega dt/2)^2)).  In non-uniform fields the error is
        second order in dt; `steps_per_period` trades accuracy for cost.

    Time step: for each particle dt = min(T_c(|B_local|)/steps_per_period,
    step_cap, dt_max) where step_cap limits the distance travelled per step to
    half the protected region size (so hits cannot be skipped) and |B_local|
    is the field at the previous mid-point (first step: at r0).  Since the
    particles are independent, each advances on its own clock.

    Event handling: after each step, signed distance to the protected region
    <= 0 marks a hit (end point linearly interpolated onto the surface) and
    |r| >= boundary_radius marks an escape.  The minimum signed distance is
    tracked at every step and stored in `Trajectory.min_region_distance`.
    """

    def __init__(self, field: MagneticField, protected_region=None, boundary_radius: float | None = None,
                 steps_per_period: int = 64, dt_max: float = np.inf, max_steps: int = 200_000,
                 conductor_mode: str = "absorb"):
        """conductor_mode: "absorb" stops particles at the coil pack surface (status
        "coil_hit"); "transparent" lets them pass (field inside the conductor is the
        clamped kernel, not physical).  The two give lower/upper bounds on the
        transmission when secondary production in the coil is unknown."""
        if conductor_mode not in ("absorb", "transparent"):
            raise ValueError("conductor_mode must be 'absorb' or 'transparent'")
        self.field = field
        self.protected_region = protected_region
        self.boundary_radius = boundary_radius
        self.steps_per_period = int(steps_per_period)
        self.dt_max = float(dt_max)
        self.max_steps = int(max_steps)
        self.conductor_mode = conductor_mode
        self.conductor_radius = _conductor_radius(field) if conductor_mode == "absorb" else None

    # ----- helpers ---------------------------------------------------------
    def _region_size(self) -> float:
        return _event_size(self.protected_region, self.conductor_radius)

    def _time_step(self, b_mag, gamma, speed, q, m, feature_distance) -> np.ndarray:
        """dt = min(T_c / steps_per_period, step cap, dt_max).

        The step cap limits the path per step to half of max(smallest feature
        size, current distance to the nearest feature): a particle can never
        reach a feature (protected region, conductor) within one step, and
        close to a feature the step is at most half the feature size, so
        nothing can be skipped.  Far from everything the gyro criterion rules.
        """
        with np.errstate(divide="ignore"):
            dt_gyro = np.where(b_mag > 0, 2.0 * np.pi * gamma * m / (abs(q) * np.maximum(b_mag, 1e-300)) / self.steps_per_period, np.inf)
        size = self._region_size()
        if np.isfinite(size):
            dt_cap = 0.5 * np.maximum(size, feature_distance) / speed
        else:
            dt_cap = np.inf
        return np.minimum(np.minimum(dt_gyro, dt_cap), self.dt_max)

    def _feature_distance(self, pts) -> np.ndarray:
        d = np.full(len(pts), np.inf)
        if self.protected_region is not None:
            d = np.minimum(d, self.protected_region.signed_distance(pts))
        if self.conductor_radius is not None:
            d = np.minimum(d, self.field.obstacle_distance(pts))
        return np.maximum(d, 0.0)

    # ----- public API ---------------------------------------------------------
    def run(self, particle: Particle, t_max: float, store_every: int = 1) -> Trajectory:
        return self.run_many([particle], t_max, store_every=store_every)[0]

    def run_many(self, particles, t_max: float, store_every: int = 1) -> list[Trajectory]:
        """Integrate all particles simultaneously (vectorised; independent dynamics).

        All particles must share charge and mass (one species per call).
        `store_every` thins the stored history; the final point is always stored.
        """
        particles = list(particles)
        n = len(particles)
        q = particles[0].charge
        m = particles[0].mass
        if any(p.charge != q or p.mass != m for p in particles):
            raise ValueError("run_many requires a single species per call")
        mc = m * C
        r = np.array([p.position for p in particles], dtype=float)
        p = np.array([p.momentum for p in particles], dtype=float)
        t = np.zeros(n)
        active = np.ones(n, dtype=bool)
        status = np.array(["time_limit"] * n, dtype=object)
        region = self.protected_region
        rb = self.boundary_radius

        def gamma_of(pp):
            return np.sqrt(1.0 + np.einsum("ij,ij->i", pp, pp) / (mc * mc))

        b_prev = np.linalg.norm(self.field.B(r), axis=1)
        min_dist = np.full(n, np.inf)
        if region is not None:
            min_dist = region.signed_distance(r)
            inside = min_dist <= 0
            status[inside] = "hit"
            active &= ~inside
        if self.conductor_radius is not None:
            in_coil = self.field.obstacle_distance(r) <= 0
            status[in_coil & active] = "coil_hit"
            active &= ~in_coil
        if rb is not None:
            out = np.linalg.norm(r, axis=1) >= rb
            status[out & active] = "escaped"
            active &= ~out

        snaps_t, snaps_r, snaps_p, snaps_mask = [t.copy()], [r.copy()], [p.copy()], [np.ones(n, dtype=bool)]
        n_eval = 1
        step = 0
        while active.any() and step < self.max_steps:
            step += 1
            idx = np.nonzero(active)[0]
            ra, pa = r[idx], p[idx]
            g = gamma_of(pa)
            v = pa / (g * m)[:, None]
            speed = np.linalg.norm(v, axis=1)
            dt = self._time_step(b_prev[idx], g, speed, q, m, self._feature_distance(ra))
            dt = np.minimum(dt, np.maximum(t_max - t[idx], 0.0))
            dt = np.where(dt <= 0, 0.0, dt)

            r_half = ra + v * (0.5 * dt)[:, None]
            B = self.field.B(r_half)
            E = self.field.E(r_half)
            n_eval += 1
            p_minus = pa + (0.5 * q) * E * dt[:, None]
            g_minus = gamma_of(p_minus)
            tvec = (0.5 * q * dt / (g_minus * m))[:, None] * B
            t2 = np.einsum("ij,ij->i", tvec, tvec)
            svec = tvec * (2.0 / (1.0 + t2))[:, None]
            p_prime = p_minus + np.cross(p_minus, tvec)
            p_plus = p_minus + np.cross(p_prime, svec)
            p_new = p_plus + (0.5 * q) * E * dt[:, None]
            v_new = p_new / (gamma_of(p_new) * m)[:, None]
            r_new = r_half + v_new * (0.5 * dt)[:, None]

            # events (evaluated on the straight chord ra -> r_new of this step;
            # the chord deviates from the true arc by ~ chord^2 / (8 r_L))
            finished = t[idx] + dt >= t_max - 1e-15 * t_max
            if region is not None:
                d_new = region.signed_distance(r_new)
                d_old = region.signed_distance(ra)
                hit = d_new <= 0.0
                # closest approach on the chord for particles that may set a new minimum
                chord = np.linalg.norm(r_new - ra, axis=1)
                cand = ~hit & (np.minimum(d_old, d_new) < min_dist[idx] + chord)
                if cand.any():
                    d_chord = _chord_minimum(region.signed_distance, ra[cand], r_new[cand])
                    min_dist[idx[cand]] = np.minimum(min_dist[idx[cand]], d_chord)
                if hit.any():
                    r_new[hit] = _bisect_crossing(region.signed_distance, ra[hit], r_new[hit])
                    status[idx[hit]] = "hit"
                    min_dist[idx[hit]] = 0.0
            else:
                hit = np.zeros(len(idx), dtype=bool)
            if self.conductor_radius is not None:
                coil = (self.field.obstacle_distance(r_new) <= 0.0) & ~hit
                if coil.any():
                    r_new[coil] = _bisect_crossing(self.field.obstacle_distance, ra[coil], r_new[coil])
                status[idx[coil]] = "coil_hit"
            else:
                coil = np.zeros(len(idx), dtype=bool)
            if rb is not None:
                esc = (np.linalg.norm(r_new, axis=1) >= rb) & ~hit & ~coil
                if esc.any():
                    r_new[esc] = _bisect_crossing(lambda x: rb - np.linalg.norm(x, axis=-1), ra[esc], r_new[esc])
                status[idx[esc]] = "escaped"
            else:
                esc = np.zeros(len(idx), dtype=bool)

            r[idx], p[idx], t[idx] = r_new, p_new, t[idx] + dt
            b_prev[idx] = np.linalg.norm(B, axis=1)
            done = hit | coil | esc | finished
            active[idx[done]] = False

            if step % store_every == 0 or done.any():
                mask = np.zeros(n, dtype=bool)
                mask[idx] = (step % store_every == 0) | done
                snaps_t.append(t.copy()); snaps_r.append(r.copy()); snaps_p.append(p.copy()); snaps_mask.append(mask)

        if active.any():
            status[active] = "failed"
        T = np.array(snaps_t); R = np.array(snaps_r); P = np.array(snaps_p); M = np.array(snaps_mask)
        out = []
        for i, part in enumerate(particles):
            sel = M[:, i]
            out.append(Trajectory(
                particle=part, t=T[sel, i], positions=R[sel, i], momenta=P[sel, i], status=str(status[i]),
                n_rhs_evaluations=n_eval, message=f"Boris, {step} steps (vectorised over {n} particles)",
                dense=None, min_region_distance=None if region is None else float(min_dist[i]),
            ))
        return out
