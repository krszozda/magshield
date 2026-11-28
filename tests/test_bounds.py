"""Experiment 13 (bounds): the Cauchy-Schwarz energy floor, the three toroid profiles, the ideal slab, and the floor crossover."""
from types import SimpleNamespace

import numpy as np
import pytest

from simulation import bounds as bd, crossover as co
from simulation.constants import VACUUM_PERMEABILITY as MU0
from simulation.experiments import UniversalCurve
from simulation.magnetic_field import SphericalToroidField


def test_floor_is_a_lower_bound_for_random_radial_profiles():
    """Any profile with the same int B dr over r_in..r_out stores at least the floor; the 1/r^2 profile attains it."""
    rng = np.random.default_rng(3)
    r_in, L = 1.0, 1.0
    r = np.linspace(r_in, r_in + L, 4001)
    bl = 1.0
    floor = bd.radial_energy_floor_j(bl, r_in, L) / (2 * np.pi / MU0)       # per unit solid angle, times mu0 ... compare int B^2 r^2 dr
    for _ in range(50):
        B = np.exp(rng.normal(size=r.size).cumsum() * 0.02) * (1 + rng.random() * r ** rng.uniform(-3, 1))
        B *= bl / np.trapezoid(B, r)
        assert np.trapezoid(B**2 * r**2, r) >= floor * (1 - 1e-6)
    Bopt = bd.optimal_ray_profile_t(r, bl, r_in, L)
    assert np.trapezoid(Bopt, r) == pytest.approx(bl, rel=1e-6)
    assert np.trapezoid(Bopt**2 * r**2, r) == pytest.approx(floor, rel=1e-6)


def test_floor_closed_forms():
    assert bd.radial_energy_floor_j(2.0, 1.0, 1.0) == pytest.approx(2 * np.pi * 4 * 2 / MU0)
    assert bd.radial_energy_floor_j(2.0, 1.0, 1e9) == pytest.approx(bd.asymptotic_energy_floor_j(2.0, 1.0), rel=1e-6)
    # linear in r_in at fixed thickness ratio; quadratic in bending power; coverage scales it
    assert bd.radial_energy_floor_j(1.0, 3.0, 3.0) == pytest.approx(3 * bd.radial_energy_floor_j(1.0, 1.0, 1.0))
    assert bd.radial_energy_floor_j(3.0, 1.0, 1.0) == pytest.approx(9 * bd.radial_energy_floor_j(1.0, 1.0, 1.0))
    assert bd.radial_energy_floor_j(1.0, 1.0, 1.0, coverage=0.5) == pytest.approx(0.5 * bd.radial_energy_floor_j(1.0, 1.0, 1.0))
    assert bd.floor_peak_field_t(1.0, 1.0, 1.0) == pytest.approx(2.0)


@pytest.mark.parametrize("profile", SphericalToroidField.PROFILES)
def test_profile_energy_ratio_matches_field_integrals(profile):
    """E / floor(coverage) of each profile from the closed form equals the sharp-edge energy of the field class, and
    the smoothed numerical energy approaches it; the uniform profile attains the floor exactly."""
    f = SphericalToroidField(1e6, 1.0, 2.0, 20.0, profile=profile, edge_fraction=0.01)
    floor = bd.radial_energy_floor_j(f.equatorial_bending_power_tm(), 1.0, 1.0, f.coverage())
    assert f.stored_energy_sharp() / floor == pytest.approx(bd.profile_energy_ratio(profile, 1.0, 20.0), rel=1e-9)
    assert f.stored_energy() == pytest.approx(f.stored_energy_sharp(), rel=0.03)
    if profile == "uniform":
        assert bd.profile_energy_ratio(profile, 1.0, 20.0) == 1.0
    else:
        assert bd.profile_energy_ratio(profile, 1.0, 20.0) > 1.0
    # grid integral of |B|^2 agrees with the closed form
    n = 101
    ax = np.linspace(-2.2, 2.2, n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    grid = np.sum(f.B(pts) ** 2) * (ax[1] - ax[0]) ** 3 / (2 * MU0)
    assert grid == pytest.approx(f.stored_energy(), rel=0.05)


def test_profiles_share_peak_field_and_direction():
    a = SphericalToroidField(1e6, 1.0, 2.0, 20.0, profile="ampere")
    g = SphericalToroidField(1e6, 1.0, 2.0, 20.0, profile="graded")
    u = SphericalToroidField(1e6, 1.0, 2.0, 20.0, profile="uniform")
    assert a.peak_field_t() == pytest.approx(g.peak_field_t())
    assert u.peak_field_t() == pytest.approx(a.peak_field_t() * np.sin(np.radians(20)))
    p = [1.5 * np.sin(np.radians(60)), 0.0, 1.5 * np.cos(np.radians(60))]
    Ba, Bg, Bu = a.B(p), g.B(p), u.B(p)
    for B in (Ba, Bg, Bu):
        assert B[0] == pytest.approx(0.0) and B[2] == pytest.approx(0.0)
    assert Bg[1] / Ba[1] == pytest.approx(1.0 / 1.5, rel=1e-6)                   # 1/r^2 vs 1/r
    assert Bu[1] / Bg[1] == pytest.approx(np.sin(np.radians(60)), rel=1e-6)    # no 1/sin theta
    assert bd.closing_the_poles_factor(20.0) == pytest.approx(np.log(1 / np.tan(np.radians(10))) / np.cos(np.radians(20)))
    with pytest.raises(ValueError):
        SphericalToroidField(1e6, 1.0, 2.0, 20.0, profile="hairy")


def test_uniform_slab_transmission_limits_and_softness():
    x = np.array([0.1, 0.49, 0.6, 1.0, 2.0, 50.0])
    T = bd.uniform_slab_transmission(x, n_zenith=200, n_azimuth=200)
    assert T[0] == 0.0 and T[1] == pytest.approx(0.0, abs=2e-3)          # nothing below BL / 2 (reach <= 2 r_c)
    assert np.all(np.diff(T) >= -1e-12)
    assert 0.3 < T[3] < 0.5                                               # at R = BL only the rays tilted against the bend pass
    assert T[-1] > 0.95 and T[-1] < 1.0                                   # rays along B never cross, but their flux weight -> 0


def _fake_crossover():
    rho = np.logspace(-2, 0.7, 14)
    T = 1 / (1 + (0.1 / rho) ** 2)
    curve = UniversalCurve("sph_toroid_L1_open20", "field_only", rho, T, np.column_stack([T, T]), np.zeros(14), 0.0, None)
    f = SphericalToroidField(1e6, 1.0, 2.0, 20.0)
    cfg = co.CrossoverConfig(geometries=(), toroid_variants=((1.0, 20.0),), k_grid=tuple(np.logspace(0, 2.5, 6)))
    rows = co._response_rows("sph_toroid_L1_open20", "toroid", None, curve, {"family": "toroid", "energy_j": f.stored_energy_sharp(), "peak_field_t": f.peak_field_t(),
                                                                             "habitat_max_t": 0.0, "habitat_center_t": 0.0, "rho50_tm": 0.1,
                                                                             "bending_power_tm": f.equatorial_bending_power_tm()}, cfg, co.GcrWeights(cfg))
    base = {"sph_toroid_L1_open20": {"family": "toroid", "energy_j": f.stored_energy_sharp(), "peak_field_t": f.peak_field_t(), "habitat_max_t": 0.0,
                                     "habitat_center_t": 0.0, "rho50_tm": 0.1, "bending_power_tm": f.equatorial_bending_power_tm(),
                                     "opening_fraction": f.opening_solid_angle_fraction(), "thickness_ratio": 1.0, "opening_deg": 20.0}}
    res = SimpleNamespace(config=cfg, base=base, active=rows, crossover=[], floors=[], toroid_curves={"sph_toroid_L1_open20": {"curve": curve, "trapped": [0] * 14}})
    res.active_series = lambda g: sorted((r for r in rows if r["geometry"] == g), key=lambda r: r["k"])
    res.crossover_row = lambda *a, **k: None
    res.headline = lambda g: "anchored_sr2s_geant4_field_only"
    return res


@pytest.fixture(scope="module")
def result():
    cfg = bd.BoundsConfig(profiles=(("ampere", 20.0), ("uniform", 20.0)), n_samples=120, reduction_targets=(0.25, 0.5),
                          scenarios=(("transit vehicle", 4.0),), cutoff_points_tm=(1.0, 2.0))
    return bd.run_bounds(_fake_crossover(), cfg)


def test_run_bounds_structure_and_inequalities(result):
    assert set(result.profiles) == {"ampere_open20", "uniform_open20"}
    for name, p in result.profiles.items():
        assert p["energy_j"] >= p["floor_j"] * (1 - 1e-9)
        assert p["energy_j"] / p["floor_j"] == pytest.approx(p["ratio_closed_form"], rel=1e-9)
        for row in p["rows"]:
            assert row["energy_per_metre_j"] >= row["floor_per_metre_j"] * (1 - 1e-9)
            assert 0.0 <= row["proxy_transparent"] <= 1.0
    for row in result.efficiency:
        if np.isfinite(row.get("eta_bending", float("nan"))):
            assert row["eta_bending"] <= 1.0 + 1e-9
        if np.isfinite(row["eta_cutoff"]):
            assert 0 < row["eta_cutoff"]
    uni = [r for r in result.efficiency if r["geometry"] == "uniform_open20" and r["cutoff_tm"] == 1.0][0]
    assert uni["eta_bending"] == pytest.approx(1.0, rel=1e-6)
    maarss = [r for r in result.efficiency if r["family"] == "literature"][0]
    assert 0.2 < maarss["eta_cutoff"] < 0.3 and 0.5 < maarss["eta_bending"] < 0.6


def test_floor_crossover_scaling_and_credit(result):
    for row in result.floor_crossover:
        R = row["equivalent_cutoff_tm"]
        assert row["energy_floor_per_metre_j"] == pytest.approx(bd.radial_energy_floor_j(R, 1.0, 1.0), rel=1e-9)
        assert row["energy_floor_asymptotic_per_metre_j"] == pytest.approx(0.5 * row["energy_floor_per_metre_j"], rel=1e-9)
        m = row["active_mass_per_metre_kg"]
        assert m["best_design_hts"] == pytest.approx(row["energy_floor_per_metre_j"] / 17.5e6 * 1e3)
        c0 = row["crossover_radius_m"]["credit_0"]["best_design_hts"]["polyethylene"]
        c5 = row["crossover_radius_m"]["credit_0.5"]["best_design_hts"]["polyethylene"]
        assert c5 == pytest.approx(0.5 * c0)
        assert c0 == pytest.approx(m["best_design_hts"] / row["passive_mass_1m_kg"]["polyethylene"])
        sph = row["spherical"]
        if np.isfinite(sph["energy_per_metre_j"]):
            assert sph["energy_per_metre_j"] >= row["energy_floor_per_metre_j"] * sph["design"].count("uniform") * 0.9
            assert sph["ratio_to_floor"] >= 1.0
    r25, r50 = result.floor_row(0.25), result.floor_row(0.5)
    assert r50["equivalent_cutoff_tm"] > r25["equivalent_cutoff_tm"]
    assert r50["energy_floor_per_metre_j"] > r25["energy_floor_per_metre_j"]


def test_scenarios_scale_with_radius(result):
    row = result.scenarios[0]
    fr = result.floor_row(row["target"])
    assert row["floor_mass_kg"]["best_design_hts"] == pytest.approx(fr["active_mass_per_metre_kg"]["best_design_hts"] * row["habitat_radius_m"])
    assert row["passive_mass_kg"]["polyethylene"] > fr["passive_mass_1m_kg"]["polyethylene"] * row["habitat_radius_m"] ** 2 * 0.99
    assert row["floor_peak_field_t"] == pytest.approx(bd.floor_peak_field_t(fr["equivalent_cutoff_tm"], 1.0, 1.0) / row["habitat_radius_m"])
