r"""Relativistic single-particle kinematics and the Lorentz force.

All functions are pure, vectorised with NumPy and use SI units.

Notation
--------
m  rest mass [kg], q charge [C], c speed of light [m/s]
p  momentum vector [kg m/s],  v velocity vector [m/s]
E  electric field [V/m],      B magnetic flux density [T]
T  kinetic energy [J],        gamma Lorentz factor (dimensionless)

Key relations (special relativity)
----------------------------------
    gamma = 1 / sqrt(1 - v^2/c^2)                  (from velocity)
    gamma = sqrt(1 + (p / (m c))^2)                (from momentum)   [1]
    p     = gamma m v           ->   v = p / (gamma m)              [2]
    E_tot = gamma m c^2 = sqrt((p c)^2 + (m c^2)^2)
    T     = E_tot - m c^2 = (gamma - 1) m c^2                        [3]
    p     = sqrt(T^2 + 2 T m c^2) / c              (inverse of [3])  [4]

Equation of motion in momentum form (used by the integrator):
    dr/dt = v = p / (gamma(p) m)
    dp/dt = q (E + v x B)                                            [5]

The momentum form is preferred over the velocity form because gamma is an
explicit, cheap function of |p| (eq. [1]); no implicit solve is required and
|v| < c is guaranteed for any finite p.

Larmor (gyro) radius in a uniform field, perpendicular momentum p_perp:
    r_L = p_perp / (|q| B)                                           [6]
This formula is exact relativistically because p already contains gamma.

Relativistic cyclotron angular frequency:
    omega_c = |q| B / (gamma m)                                      [7]
"""

from __future__ import annotations

import numpy as np

from simulation.constants import SPEED_OF_LIGHT as C

ArrayLike = np.ndarray | float


# ---------------------------------------------------------------------------
# Lorentz factor
# ---------------------------------------------------------------------------
def gamma_from_speed(speed: ArrayLike) -> ArrayLike:
    """gamma = 1/sqrt(1 - v^2/c^2). Raises for |v| >= c."""
    beta2 = np.square(np.asarray(speed, dtype=float) / C)
    if np.any(beta2 >= 1.0):
        raise ValueError("speed must be strictly smaller than c")
    return 1.0 / np.sqrt(1.0 - beta2)


def gamma_from_momentum(momentum: np.ndarray, mass: float) -> ArrayLike:
    """gamma = sqrt(1 + (p/(m c))^2); `momentum` is (3,) or (N, 3) or a scalar |p|."""
    p = np.asarray(momentum, dtype=float)
    if p.ndim >= 1 and p.shape[-1] == 3:
        p_mag2 = np.sum(p * p, axis=-1)
    else:
        p_mag2 = p * p
    return np.sqrt(1.0 + p_mag2 / (mass * C) ** 2)


def gamma_from_kinetic_energy(kinetic_energy: ArrayLike, mass: float) -> ArrayLike:
    """gamma = 1 + T / (m c^2)."""
    return 1.0 + np.asarray(kinetic_energy, dtype=float) / (mass * C**2)


# ---------------------------------------------------------------------------
# Energy <-> momentum
# ---------------------------------------------------------------------------
def momentum_magnitude_from_kinetic_energy(kinetic_energy: ArrayLike, mass: float) -> ArrayLike:
    """|p| = sqrt(T^2 + 2 T m c^2) / c   (eq. [4])."""
    T = np.asarray(kinetic_energy, dtype=float)
    if np.any(T < 0):
        raise ValueError("kinetic energy must be non-negative")
    return np.sqrt(T * T + 2.0 * T * mass * C**2) / C


def kinetic_energy_from_momentum(momentum: np.ndarray, mass: float) -> ArrayLike:
    """T = sqrt((p c)^2 + (m c^2)^2) - m c^2, written to avoid cancellation.

    For p << m c the naive formula loses precision (difference of two nearly
    equal numbers); we use the algebraically identical form
        T = (p c)^2 / (sqrt((p c)^2 + (m c^2)^2) + m c^2).
    """
    p = np.asarray(momentum, dtype=float)
    if p.ndim >= 1 and p.shape[-1] == 3:
        pc2 = np.sum(p * p, axis=-1) * C**2
    else:
        pc2 = p * p * C**2
    mc2 = mass * C**2
    return pc2 / (np.sqrt(pc2 + mc2 * mc2) + mc2)


def total_energy_from_momentum(momentum: np.ndarray, mass: float) -> ArrayLike:
    """E = sqrt((p c)^2 + (m c^2)^2)."""
    return kinetic_energy_from_momentum(momentum, mass) + mass * C**2


# ---------------------------------------------------------------------------
# Velocity <-> momentum
# ---------------------------------------------------------------------------
def velocity_from_momentum(momentum: np.ndarray, mass: float) -> np.ndarray:
    """v = p / (gamma m)  (eq. [2]); works for (3,) and (N, 3)."""
    p = np.asarray(momentum, dtype=float)
    gamma = gamma_from_momentum(p, mass)
    return p / (np.expand_dims(gamma, -1) * mass) if p.ndim > 1 else p / (gamma * mass)


def momentum_from_velocity(velocity: np.ndarray, mass: float) -> np.ndarray:
    """p = gamma m v."""
    v = np.asarray(velocity, dtype=float)
    speed = np.linalg.norm(v, axis=-1)
    gamma = gamma_from_speed(speed)
    return np.expand_dims(gamma, -1) * mass * v if v.ndim > 1 else gamma * mass * v


def speed_from_kinetic_energy(kinetic_energy: ArrayLike, mass: float) -> ArrayLike:
    """|v| = c * sqrt(1 - 1/gamma^2) with gamma = 1 + T/(m c^2)."""
    gamma = gamma_from_kinetic_energy(kinetic_energy, mass)
    return C * np.sqrt(1.0 - 1.0 / (gamma * gamma))


# ---------------------------------------------------------------------------
# Forces and characteristic quantities
# ---------------------------------------------------------------------------
def lorentz_force(charge: float, velocity: np.ndarray, e_field: np.ndarray, b_field: np.ndarray) -> np.ndarray:
    """F = q (E + v x B)."""
    return charge * (np.asarray(e_field, dtype=float) + np.cross(velocity, b_field))


def larmor_radius(p_perp: ArrayLike, charge: float, b_magnitude: ArrayLike) -> ArrayLike:
    """r_L = p_perp / (|q| B)  (eq. [6]). Returns inf for B = 0."""
    B = np.asarray(b_magnitude, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(B == 0.0, np.inf, np.asarray(p_perp, dtype=float) / (abs(charge) * B))


def cyclotron_angular_frequency(charge: float, b_magnitude: ArrayLike, gamma: ArrayLike, mass: float) -> ArrayLike:
    """omega_c = |q| B / (gamma m)  (eq. [7])."""
    return abs(charge) * np.asarray(b_magnitude, dtype=float) / (np.asarray(gamma, dtype=float) * mass)


def cyclotron_period(charge: float, b_magnitude: ArrayLike, gamma: ArrayLike, mass: float) -> ArrayLike:
    """T_c = 2 pi / omega_c (inf for B = 0)."""
    omega = cyclotron_angular_frequency(charge, b_magnitude, gamma, mass)
    with np.errstate(divide="ignore"):
        return np.where(omega == 0.0, np.inf, 2.0 * np.pi / omega)


def magnetic_rigidity(momentum_magnitude: ArrayLike, charge: float) -> ArrayLike:
    """Rigidity R = p / |q|  [T m]; r_L = R / B."""
    return np.asarray(momentum_magnitude, dtype=float) / abs(charge)
