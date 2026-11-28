"""Passive (material) shelter model for the SPE comparison: Bethe stopping power,
CSDA range, residual energy behind a slab, and the mass of a spherical shell.

Scope and honesty
-----------------
* Protons only, electronic stopping from the Bethe formula WITHOUT shell, density
  or Barkas corrections.  Checked against NIST PSTAR (docs/literature/
  spe_and_passive_inputs.md): stopping power within 2 % and CSDA range within
  2 % for 10-1000 MeV in polyethylene, water and aluminium.  Not valid below
  ~2 MeV (irrelevant here: the range below 2 MeV is < 0.01 g/cm2).
* "Slab" = normal incidence through the quoted areal density.  Oblique paths
  through a shell are longer, so a real shell attenuates MORE than this model;
  the passive side is therefore under-estimated, which is the conservative
  direction for the question "does a magnet beat polyethylene".
* Nuclear interactions are OFF by default (like-with-like against the magnetic
  model, which has none).  `nuclear=True` removes primaries by inelastic
  collisions (simulation.nuclear, mean free path ~ 100 g/cm2 in CH2 and Al);
  secondary neutrons/fragments are the subject of simulation.secondaries and of
  experiment 11, where both are confronted with transport-code benchmarks.
* The dose proxy is the same as for the magnetic case: LET(E) x Q(L) of each
  proton at the point where it enters the protected volume, so a proton slowed
  by the slab counts MORE than it did outside (Bragg rise).  This is the right
  sign and is why thin slabs can raise the proxy before lowering it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from simulation import gcr

M_E_C2_EV = 510_998.95
PROTON_REST_MEV = 938.27208816
BETHE_K = 0.307075                 # MeV cm^2 / g  (4 pi N_A r_e^2 m_e c^2)


@dataclass(frozen=True)
class Material:
    name: str
    z_over_a: float               # electrons per nucleon (mean Z/A by weight)
    mean_excitation_ev: float     # I
    density_g_cm3: float
    nuclear_mfp_g_cm2: float      # inelastic mean free path of ~100 MeV protons (informative only)


# Compositions and I from NIST PSTAR (compos.pl); Z/A = sum w_i Z_i / A_i.
MATERIALS = {
    "polyethylene": Material("polyethylene (CH2)n", 0.57034, 57.4, 0.94, 80.0),
    "water": Material("water", 0.55508, 75.0, 1.00, 85.0),
    "aluminium": Material("aluminium", 0.48181, 166.0, 2.699, 105.0),
}


def _beta2_gamma2(kinetic_energy_mev):
    E = np.asarray(kinetic_energy_mev, dtype=float)
    gamma = 1.0 + E / PROTON_REST_MEV
    beta2 = 1.0 - 1.0 / gamma**2
    return beta2, gamma**2


def electronic_stopping_power(kinetic_energy_mev, material: str = "polyethylene"):
    """Bethe mass electronic stopping power of a proton [MeV cm^2 / g]."""
    m = MATERIALS[material]
    beta2, gamma2 = _beta2_gamma2(kinetic_energy_mev)
    bracket = np.log(2 * M_E_C2_EV * beta2 * gamma2 / m.mean_excitation_ev) - beta2
    return BETHE_K * m.z_over_a / beta2 * np.maximum(bracket, 0.5)


_RANGE_CACHE: dict[str, tuple[np.ndarray, np.ndarray]] = {}


def _range_table(material: str) -> tuple[np.ndarray, np.ndarray]:
    """(E [MeV], CSDA range [g/cm2]) on a dense grid; the integral of 1/S from 0.2 MeV."""
    if material not in _RANGE_CACHE:
        E = np.logspace(np.log10(0.2), np.log10(20_000.0), 4000)
        inv_s = 1.0 / electronic_stopping_power(E, material)
        R = np.concatenate([[0.0], np.cumsum(0.5 * (inv_s[1:] + inv_s[:-1]) * np.diff(E))])
        _RANGE_CACHE[material] = (E, R)
    return _RANGE_CACHE[material]


def csda_range(kinetic_energy_mev, material: str = "polyethylene"):
    """CSDA range [g/cm2] (continuous slowing down, Bethe electronic stopping only)."""
    E, R = _range_table(material)
    x = np.asarray(kinetic_energy_mev, dtype=float)
    return np.interp(np.log(np.maximum(x, E[0])), np.log(E), R)


def energy_from_range(range_g_cm2, material: str = "polyethylene"):
    """Inverse of csda_range: the kinetic energy [MeV] whose CSDA range is the given value (0 for <= 0)."""
    E, R = _range_table(material)
    r = np.asarray(range_g_cm2, dtype=float)
    out = np.exp(np.interp(r, R, np.log(E)))
    return np.where(r <= 0.0, 0.0, out)


def energy_after_slab(kinetic_energy_mev, thickness_g_cm2: float, material: str = "polyethylene"):
    """Residual kinetic energy [MeV] after a slab at normal incidence; 0 when stopped."""
    residual = csda_range(kinetic_energy_mev, material) - thickness_g_cm2
    return energy_from_range(residual, material)


def slab_transmission(kinetic_energy_mev, differential_fluence, thickness_g_cm2: float,
                      material: str = "polyethylene", tissue_depth_g_cm2: float = 0.0,
                      nuclear: bool = False) -> dict:
    """Fraction of a proton fluence and of its dose proxy that passes a slab.  The dose proxy is
    the layer deposit x Q evaluated after the slab AND after `tissue_depth_g_cm2` of water (0 = skin,
    5 = BFO depth), normalised to the same depth without the slab.  `differential_fluence` is dN/dE
    on the `kinetic_energy_mev` grid.  With `nuclear=True` the primaries that make an inelastic
    collision in the slab are removed (simulation.nuclear); what they produce is NOT added here."""
    E = np.asarray(kinetic_energy_mev, dtype=float)
    J = np.asarray(differential_fluence, dtype=float)
    E_out = energy_after_slab(E, thickness_g_cm2, material)
    passed = E_out > 0.0
    if nuclear:
        from simulation import nuclear as nuc
        survive = nuc.survival_through_slab(E, thickness_g_cm2, material)
    else:
        survive = np.ones_like(E)
    w_in = gcr.spe_dose_weight_at_depth(E, tissue_depth_g_cm2)
    w_out = np.where(passed, gcr.spe_dose_weight_at_depth(np.where(passed, E_out, 1.0), tissue_depth_g_cm2), 0.0)
    fluence = np.trapezoid(J * passed * survive, E) / np.trapezoid(J, E)
    dose = np.trapezoid(J * w_out * survive, E) / np.trapezoid(J * w_in, E)
    layer = 0.1 if tissue_depth_g_cm2 <= 0.0 else 1.0
    d_in = gcr.spe_absorbed_weight_at_depth(E, tissue_depth_g_cm2)
    d_out = np.where(passed, gcr.spe_absorbed_weight_at_depth(np.where(passed, E_out, 1.0), tissue_depth_g_cm2), 0.0)
    to_gy = gcr.GY_PER_MEV_PER_G / layer
    return {"thickness_g_cm2": float(thickness_g_cm2), "material": material, "tissue_depth_g_cm2": float(tissue_depth_g_cm2),
            "fluence_transmission": float(fluence), "dose_transmission": float(dose),
            "cutoff_energy_mev": float(energy_from_range(thickness_g_cm2, material)), "nuclear": bool(nuclear),
            "dose_equivalent_sv": float(np.trapezoid(J * w_out * survive, E) * to_gy),
            "dose_equivalent_unshielded_sv": float(np.trapezoid(J * w_in, E) * to_gy),
            "absorbed_dose_gy": float(np.trapezoid(J * d_out * survive, E) * to_gy),
            "absorbed_dose_unshielded_gy": float(np.trapezoid(J * d_in, E) * to_gy)}


def spe_slab_curve(event: str, thicknesses_g_cm2, material: str = "polyethylene", tissue_depth_g_cm2: float = 0.0,
                   e_min_mev: float = 10.0, e_max_mev: float = 1000.0, n: int = 3000, nuclear: bool = False) -> list[dict]:
    """slab_transmission for one SPE spectrum (any name accepted by gcr.spe_differential_fluence)
    over a list of areal densities."""
    E = np.logspace(np.log10(e_min_mev), np.log10(e_max_mev), n)
    J = gcr.spe_differential_fluence(E, event)
    return [slab_transmission(E, J, t, material, tissue_depth_g_cm2, nuclear) for t in thicknesses_g_cm2]


def shell_mass_kg(inner_radius_m: float, thickness_g_cm2: float, material: str = "polyethylene") -> float:
    """Mass of a closed spherical shell of the given areal density around a sphere of `inner_radius_m`."""
    rho = MATERIALS[material].density_g_cm3
    t_m = thickness_g_cm2 / rho / 100.0
    return float(4.0 / 3.0 * np.pi * rho * 1000.0 * ((inner_radius_m + t_m) ** 3 - inner_radius_m**3))


def mass_for_reduction(masses_kg, reductions, target: float) -> float:
    """Smallest mass on a monotone (mass, reduction) curve reaching `target` (linear interpolation in
    log mass); nan when the curve never reaches it."""
    m = np.asarray(masses_kg, dtype=float)
    r = np.asarray(reductions, dtype=float)
    order = np.argsort(m)
    m, r = m[order], r[order]
    r = np.maximum.accumulate(r)                    # monotone envelope: only the best-so-far counts
    if r.max() < target:
        return float("nan")
    i = int(np.argmax(r >= target))
    if i == 0:
        return float(m[0])
    f = (target - r[i - 1]) / (r[i] - r[i - 1])
    return float(np.exp(np.log(m[i - 1]) + f * (np.log(m[i]) - np.log(m[i - 1]))))
