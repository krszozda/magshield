"""Nuclear (inelastic) interactions of primary protons and ions in shielding matter.

Scope and honesty
-----------------
* Only the REMOVAL of primaries by inelastic (reaction) collisions is modelled here, as a
  survival probability along the continuous-slowing-down path through a slab.  What the
  reaction produces (neutrons, fragments, recoils) is the subject of `simulation/secondaries.py`.
* Cross sections are published parametrisations, checked in tests against measured points
  listed in docs/literature/nuclear_cross_sections.md.  Nothing here is fitted by us.
* Elastic scattering is ignored: it changes direction and transfers little energy for
  protons on nuclei heavier than hydrogen; on hydrogen (in CH2 and water) proton-proton
  elastic scattering shares the energy between two protons that both keep going, which is
  not a removal either.  Straight-ahead approximation throughout.
"""

from __future__ import annotations

import numpy as np

from simulation import passive

N_AVOGADRO = 6.02214076e23
MB_TO_CM2 = 1e-27

# Elemental composition per formula unit: (Z, A [g/mol], atoms per unit).
COMPOSITION = {
    "polyethylene": [(1, 1.008, 2), (6, 12.011, 1)],
    "water": [(1, 1.008, 2), (8, 15.999, 1)],
    "aluminium": [(13, 26.982, 1)],
    "copper": [(29, 63.546, 1)],
    "iron": [(26, 55.845, 1)],
}


def letaw_sigma_inel_mb(kinetic_energy_mev, A):
    """Proton-nucleus inelastic cross section [mb], Letaw, Silberberg & Tsao (1983, ApJS 51, 271):
    high-energy value 45 A^0.7 [1 + 0.016 sin(5.3 - 2.63 ln A)] mb times the low-energy factor
    [1 - 0.62 exp(-E/200) sin(10.9 E^-0.28)] with E in MeV (A >= 2).  Constants verified against three
    independent quotations (docs/literature/nuclear_cross_sections.md section 2.1); Letaw's own accuracy
    statement: +-2 % above 2 GeV, < 10 % down to 100 MeV, factor 2 down to 10 MeV."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    A = float(A)
    if A < 2.0:
        raise ValueError("Letaw's formula is for nuclei with A >= 2; use pp_inelastic_mb for hydrogen")
    high = 45.0 * A**0.7 * (1.0 + 0.016 * np.sin(5.3 - 2.63 * np.log(A)))
    low = 1.0 - 0.62 * np.exp(-E / 200.0) * np.sin(10.9 * E**-0.28)
    return high * low


def pp_inelastic_mb(kinetic_energy_mev):
    """Proton-proton inelastic cross section [mb].  Zero below the single-pion production
    threshold (~290 MeV); above it a tabulated curve from docs/literature/nuclear_cross_sections.md."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    return np.interp(E, PP_INELASTIC_TABLE[:, 0], PP_INELASTIC_TABLE[:, 1], left=0.0, right=PP_INELASTIC_TABLE[-1, 1])


# (E_kin [MeV], sigma_inel [mb]) = PDG RPP 2022 pp total minus elastic (docs/literature/
# nuclear_cross_sections.md section 4); zero below the pi0 production threshold 279.7 MeV.
PP_INELASTIC_TABLE = np.array([[279.7, 0.0], [410.0, 2.3], [500.0, 5.4], [600.0, 13.7], [770.0, 21.7], [990.0, 23.3],
                               [2000.0, 25.8], [2850.0, 26.8], [4700.0, 28.9], [9100.0, 30.9]])


def sigma_inel_mb(kinetic_energy_mev, A):
    return pp_inelastic_mb(kinetic_energy_mev) if float(A) < 2.0 else letaw_sigma_inel_mb(kinetic_energy_mev, A)


def macroscopic_cross_section(kinetic_energy_mev, material: str = "polyethylene"):
    """Sigma(E) [cm^2/g]: inelastic interactions per g/cm^2 of material for a proton of energy E."""
    comp = COMPOSITION[material]
    molar = sum(n * A for _, A, n in comp)
    E = np.asarray(kinetic_energy_mev, dtype=float)
    total = np.zeros_like(E)
    for _, A, n in comp:
        total = total + n * sigma_inel_mb(E, A) * MB_TO_CM2
    return total * N_AVOGADRO / molar


def nuclear_mfp_g_cm2(kinetic_energy_mev, material: str = "polyethylene"):
    return 1.0 / macroscopic_cross_section(kinetic_energy_mev, material)


def slab_path(kinetic_energy_mev, thickness_g_cm2: float, material: str = "polyethylene", n_steps: int = 64):
    """Depth grid x [g/cm^2] (nE, n_steps) and the proton energy E(x) along the slowing-down path,
    clipped at the CSDA range (E = 0 beyond it)."""
    E0 = np.atleast_1d(np.asarray(kinetic_energy_mev, dtype=float))
    R0 = passive.csda_range(E0, material)
    x_end = np.minimum(R0, thickness_g_cm2)
    u = np.linspace(0.0, 1.0, n_steps)
    x = x_end[:, None] * u[None, :]
    Ex = passive.energy_from_range(np.maximum(R0[:, None] - x, 0.0), material)
    return x, Ex


def survival_through_slab(kinetic_energy_mev, thickness_g_cm2: float, material: str = "polyethylene", n_steps: int = 64):
    """Probability that a proton of incident energy E crosses (or stops inside) the slab without an
    inelastic collision: exp(-integral Sigma(E(x)) dx) along its own slowing-down path."""
    x, Ex = slab_path(kinetic_energy_mev, thickness_g_cm2, material, n_steps)
    sig = macroscopic_cross_section(np.maximum(Ex, 1.0), material) * (Ex > 0.0)
    integral = np.trapezoid(sig, x, axis=1)
    return np.exp(-integral)


def interaction_profile(kinetic_energy_mev, thickness_g_cm2: float, material: str = "polyethylene", n_steps: int = 64):
    """For each incident energy: x grid, E(x), and the interaction density dP/dx = Sigma(E(x)) P(x)
    [per g/cm^2], i.e. where (and at what proton energy) the inelastic collisions happen."""
    x, Ex = slab_path(kinetic_energy_mev, thickness_g_cm2, material, n_steps)
    sig = macroscopic_cross_section(np.maximum(Ex, 1.0), material) * (Ex > 0.0)
    cumulative = np.concatenate([np.zeros((x.shape[0], 1)), np.cumsum(0.5 * (sig[:, 1:] + sig[:, :-1]) * np.diff(x, axis=1), axis=1)], axis=1)
    P = np.exp(-cumulative)
    return x, Ex, sig * P
