r"""Stored magnetic energy, inductance matrix and the virial mass bound.

Energy of a set of current loops:
    E = 1/2 sum_i L_i I_i^2 + sum_{i<j} M_ij I_i I_j = 1/2 I^T L I .

Self-inductance of a circular loop of radius R, conductor radius a << R with
uniform current density (Grover 1946; Rosa 1908):
    L = mu_0 R [ ln(8R/a) - 7/4 ]                                            (1)
(for current on the conductor skin the constant is -2 instead of -7/4).

Mutual inductance by Neumann's formula, evaluated on the same segment
discretisation as the Biot-Savart field (midpoint rule, exponentially
convergent for separated loops):
    M_ij = mu_0/(4 pi) \oint\oint dl_i . dl_j / |r_i - r_j|                  (2)
Validation: for coaxial loops of radii R1, R2 at distance d the closed form is
    M = mu_0 sqrt(R1 R2) [ (2/k - k) K(k) - (2/k) E(k) ],
    k^2 = 4 R1 R2 / ((R1 + R2)^2 + d^2)                                       (3)
(Maxwell; K, E complete elliptic integrals of modulus k).

Virial theorem bound (Moon 1982, "Magneto-solid mechanics"): a structure
holding a magnetic field of energy E in equilibrium needs a mass
    M_struct >= (rho / sigma) E                                               (4)
for tension-only designs (compression members make it worse).  sigma/rho is
the specific strength: ~1e5 J/kg for steel, ~5e5-1e6 J/kg for carbon
composites.  This is a *lower bound* on structural mass that no coil layout
can beat; conductor, cryostat and quench protection add to it.

Peak conductor field: the maximum |B| on the conductor surface, evaluated
numerically with a fine Biot-Savart discretisation (N >= 25 R / a).  It is the
quantity that must stay below the superconductor's critical field.
"""

from __future__ import annotations

import numpy as np
from scipy.special import ellipe, ellipk

from simulation.constants import VACUUM_PERMEABILITY as MU0
from simulation.magnetic_field import CircularCurrentLoop


def loops_of(field) -> list[CircularCurrentLoop]:
    out, stack = [], [field]
    while stack:
        f = stack.pop()
        if hasattr(f, "fields"):
            stack.extend(reversed(f.fields))
        elif isinstance(f, CircularCurrentLoop):
            out.append(f)
    return out


def self_inductance(radius: float, wire_radius: float) -> float:
    """Eq. (1), uniform current density."""
    if wire_radius >= radius / 2:
        raise ValueError("thin-conductor formula needs a << R")
    return MU0 * radius * (np.log(8 * radius / wire_radius) - 1.75)


def coaxial_mutual_inductance(r1: float, r2: float, distance: float) -> float:
    """Eq. (3), exact for coaxial filamentary loops."""
    k2 = 4 * r1 * r2 / ((r1 + r2) ** 2 + distance**2)
    k = np.sqrt(k2)
    return MU0 * np.sqrt(r1 * r2) * ((2 / k - k) * ellipk(k2) - (2 / k) * ellipe(k2))


def mutual_inductance(a: CircularCurrentLoop, b: CircularCurrentLoop) -> float:
    """Eq. (2) on the loops' segment discretisation."""
    diff = a._seg_points[:, None, :] - b._seg_points[None, :, :]
    inv_d = 1.0 / np.linalg.norm(diff, axis=2)
    dots = a._seg_dl @ b._seg_dl.T
    return float(MU0 / (4 * np.pi) * np.sum(dots * inv_d))


def inductance_matrix(field) -> tuple[np.ndarray, np.ndarray]:
    """(L, I): inductance matrix [H] and current vector [A] of all loops in `field`."""
    loops = loops_of(field)
    n = len(loops)
    L = np.zeros((n, n))
    for i, li in enumerate(loops):
        L[i, i] = self_inductance(li.radius, li.wire_radius)
        for j in range(i + 1, n):
            L[i, j] = L[j, i] = mutual_inductance(li, loops[j])
    return L, np.array([l.current for l in loops])


def stored_energy(field) -> float:
    """E = 1/2 I^T L I  [J]."""
    L, I = inductance_matrix(field)
    return float(0.5 * I @ L @ I)


def virial_mass_bound(energy_j: float, specific_strength_j_per_kg: float) -> float:
    """Eq. (4): minimum structural mass [kg]."""
    return energy_j / specific_strength_j_per_kg


def peak_conductor_field(field, n_azimuth: int = 24, n_poloidal: int = 8) -> float:
    """max |B| [T] on the conductor surfaces of all loops in `field`.

    A fine temporary discretisation (N >= 25 R / a per loop) is used so the
    Biot-Savart sum is accurate at distance a from the wire."""
    loops = loops_of(field)
    fine = [CircularCurrentLoop(l.radius, l.current, l.center, l.normal,
                                n_segments=max(l.n_segments, int(25 * l.radius / l.wire_radius)), wire_radius=l.wire_radius)
            for l in loops]
    peak = 0.0
    for l in loops:
        phi = np.linspace(0, 2 * np.pi, n_azimuth, endpoint=False)
        pol = np.linspace(0, 2 * np.pi, n_poloidal, endpoint=False)
        Phi, Pol = np.meshgrid(phi, pol, indexing="ij")
        rho = l.radius + l.wire_radius * 1.0001 * np.cos(Pol)
        z = l.wire_radius * 1.0001 * np.sin(Pol)
        local = np.column_stack([rho.ravel() * np.cos(Phi.ravel()), rho.ravel() * np.sin(Phi.ravel()), z.ravel()])
        pts = local @ l._rotation.T + l.center
        B = sum(f.B(pts) for f in fine)
        peak = max(peak, float(np.max(np.linalg.norm(B, axis=1))))
    return peak


def scale_to_energy(field, energy_j: float):
    """Return a copy of `field` with all currents scaled so the stored energy equals `energy_j`.

    E scales with I^2, so the factor is sqrt(E_target / E_now)."""
    from simulation.magnetic_field import SuperposedField

    e_now = stored_energy(field)
    s = np.sqrt(energy_j / e_now)
    loops = [CircularCurrentLoop(l.radius, l.current * s, l.center, l.normal, l.n_segments, l.wire_radius)
             for l in loops_of(field)]
    return loops[0] if len(loops) == 1 else SuperposedField(loops)


def min_conductor_separation(field) -> float:
    """Smallest distance between the centre-lines of any two loops in `field` [m].
    Conductors overlap when this is below the sum of their radii."""
    loops = loops_of(field)
    best = np.inf
    for a in range(len(loops)):
        for b in range(a + 1, len(loops)):
            d = np.linalg.norm(loops[a]._seg_points[:, None, :] - loops[b]._seg_points[None, :, :], axis=2).min()
            best = min(best, float(d))
    return best


def habitat_field(field, protected_radius: float, n: int = 15) -> dict:
    """|B| inside the protected sphere: max and volume-average [T] on a Cartesian sample.
    Reference limits for people: ICNIRP (2009) static-field ceilings 2 T occupational
    (8 T controlled), 0.4 T general public; medical MRI routinely 1.5-3 T for hours."""
    ax = np.linspace(-protected_radius, protected_radius, n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    pts = pts[np.linalg.norm(pts, axis=1) <= protected_radius]
    b = np.linalg.norm(field.B(pts), axis=1)
    return {"max_t": float(b.max()), "mean_t": float(b.mean()), "center_t": float(np.linalg.norm(field.B([0.0, 0.0, 0.0])))}


# Empirical specific energies of complete superconducting magnets (conductor + structure, excl.
# cryostat/yoke), from built systems: ordinary LTS systems 1-7 MJ/t, CMS cold mass and the SPARC
# TFMC ~11 MJ/t, SPARC TF design 17.5 MJ/t; the only space-qualified SC magnet (AMS-02) 2.2 MJ/t.
# Real complete magnets weigh 3-8x the virial minimum.  See docs/literature/engineering_limits.md.
MAGNET_SPECIFIC_ENERGY_MJ_PER_T = {"conventional_lts": 4.0, "tfmc_class_hts": 11.0, "best_design_hts": 17.5}
CREDIBLE_PEAK_FIELD_T = 5.0   # multi-metre coils are hoop-stress limited: shield studies converge on 1-4 T


def magnet_mass_estimates_kg(energy_j: float) -> dict:
    """Empirical magnet-system mass for a given stored energy, per specific-energy class [kg]."""
    return {k: energy_j / (v * 1e6) * 1e3 for k, v in MAGNET_SPECIFIC_ENERGY_MJ_PER_T.items()}
