"""Experiment 10: the scaling law behind the habitat-size study and a tiny end-to-end run."""
import numpy as np
import pytest

from simulation import experiments as ex, inductance as ind, stormer
from simulation.integrator import SphericalRegion


def test_scaling_law_energy_and_field():
    # geometry x2, same current: energy x2, peak and centre fields x1/2
    base = ex.DesignStudyConfig().make_geometry("helmholtz")
    big = ex.DesignStudyConfig(protected_radius=2.0, coil_radius=4.0, conductor_radius=0.2).make_geometry("helmholtz")
    assert ind.stored_energy(big) / ind.stored_energy(base) == pytest.approx(2.0, rel=1e-6)
    assert np.linalg.norm(big.B([0, 0, 0])) / np.linalg.norm(base.B([0, 0, 0])) == pytest.approx(0.5, rel=1e-9)
    assert ind.peak_conductor_field(big) / ind.peak_conductor_field(base) == pytest.approx(0.5, rel=2e-3)


def test_scaling_law_transmission_same_samples():
    # similar trajectories: a particle of rigidity R around the x2 system behaves like one of rigidity R
    # around the reference system (k = 1), sample by sample (same seed, directions and scaled positions)
    base = ex.DesignStudyConfig(n_segments=90).make_geometry("loop")
    big = ex.DesignStudyConfig(protected_radius=2.0, coil_radius=4.0, conductor_radius=0.2, n_segments=90).make_geometry("loop")
    r_ref = stormer.transmission(base, SphericalRegion((0, 0, 0), 1.0), 0.3, n_samples=60, seed=3, max_steps=8000)
    r_big = stormer.transmission(big, SphericalRegion((0, 0, 0), 2.0), 0.3, n_samples=60, seed=3, max_steps=8000)
    assert np.mean(r_ref.statuses == r_big.statuses) >= 0.95
    assert abs(r_ref.transmission - r_big.transmission) <= 2 / 60 + 1e-12


def test_universal_curve_interpolation():
    c = ex.UniversalCurve("g", "absorb", np.array([0.1, 1.0, 10.0]), np.array([0.2, 0.5, 1.0]), np.zeros((3, 2)), np.zeros(3), 0.0)
    assert c.at(1.0, 1.0) == pytest.approx(0.5)
    assert c.at(2.0, 2.0) == pytest.approx(0.5)             # doubling current at double rigidity: same transmission
    assert c.at(0.001, 1.0) == pytest.approx(0.2) and c.at(100.0, 1.0) == pytest.approx(1.0)


def test_spe_shelter_tiny_pipeline():
    cfg = ex.SpeShelterConfig(habitat_radii_m=(1.0, 3.0), energies_mj=(30.0, 300.0, 3000.0), geometries=("helmholtz",),
                              rho_grid_tm=(0.05, 0.3, 2.0), conductor_modes=("transparent",), n_samples=30, grid_n=21,
                              materials=("polyethylene",), thicknesses_g_cm2=(1.0, 5.0, 20.0), events=("oct1989",),
                              design=ex.DesignStudyConfig(n_segments=60), max_steps=6000)
    res = ex.run_spe_shelter_study(cfg)
    assert len(res.curves) == 1 and len(res.active) == 2 * 3 and len(res.passive) == 2 * 3
    chk = res.scaling_check
    assert chk["energy_ratio"] == pytest.approx(chk["energy_ratio_expected"], rel=1e-6)
    assert chk["same_sample_agreement"] >= 0.9
    # same energy, bigger habitat: weaker field, less reduction; bigger habitat, same thickness: heavier shell
    a1 = res.active_series("helmholtz", 1.0, "transparent")
    a3 = res.active_series("helmholtz", 3.0, "transparent")
    assert all(p3.habitat_field_max_t < p1.habitat_field_max_t for p1, p3 in zip(a1, a3))
    assert all(p3.current_scale == pytest.approx(p1.current_scale / np.sqrt(3.0)) for p1, p3 in zip(a1, a3))
    p1 = res.passive_series("polyethylene", 1.0)
    p3 = res.passive_series("polyethylene", 3.0)
    assert all(q3.mass_kg > q1.mass_kg for q1, q3 in zip(p1, p3))
    assert all(q1.spe["oct1989"]["depth_5"]["dose"] == pytest.approx(q3.spe["oct1989"]["depth_5"]["dose"]) for q1, q3 in zip(p1, p3))
    for row in res.equal_reduction:
        assert set(row["passive"]) == {"polyethylene"} and "helmholtz/transparent" in row["active"]
