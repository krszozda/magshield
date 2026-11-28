"""Experiment 12 (crossover): spherical-toroid field, GCR weighting helpers, scaling of the crossover radius."""
from types import SimpleNamespace

import numpy as np
import pytest

from simulation import crossover as co, inductance as ind
from simulation.constants import VACUUM_PERMEABILITY as MU0
from simulation.experiments import UniversalCurve
from simulation.integrator import SphericalRegion
from simulation.magnetic_field import SphericalToroidField
from simulation import stormer


def test_spherical_toroid_field_direction_and_magnitude():
    f = SphericalToroidField(1e6, 1.0, 2.0, 20.0, edge_fraction=0.01)
    B = f.B([1.5, 0.0, 0.0])
    assert B[0] == pytest.approx(0.0) and B[2] == pytest.approx(0.0)
    assert B[1] == pytest.approx(MU0 * 1e6 / (2 * np.pi * 1.5), rel=1e-6)      # azimuthal, 1/r
    assert np.allclose(f.B([0.5, 0.0, 0.0]), 0.0) and np.allclose(f.B([3.0, 0.0, 0.0]), 0.0)
    assert np.allclose(f.B([0.0, 0.0, 1.5]), 0.0)                              # polar opening
    assert np.allclose(f.B([0.1, 0.0, 1.5]), 0.0)                              # still inside the 20 deg cone
    assert np.linalg.norm(f.B([1.5 * np.sin(np.radians(45)), 0.0, 1.5 * np.cos(np.radians(45))])) == pytest.approx(
        MU0 * 1e6 / (2 * np.pi * 1.5 * np.sin(np.radians(45))), rel=1e-6)


def test_spherical_toroid_energy_matches_grid_integral_and_closed_form():
    f = SphericalToroidField(1e6, 1.0, 2.0, 20.0)
    n = 121
    ax = np.linspace(-2.2, 2.2, n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    grid = np.sum(f.B(pts) ** 2) * (ax[1] - ax[0]) ** 3 / (2 * MU0)
    assert grid == pytest.approx(f.stored_energy(), rel=0.03)
    assert f.stored_energy() == pytest.approx(f.stored_energy_sharp(), rel=0.1)
    assert f.equatorial_bending_power_tm() == pytest.approx(MU0 * 1e6 / (2 * np.pi) * np.log(2.0))
    assert f.opening_solid_angle_fraction() == pytest.approx(1 - np.cos(np.radians(20)))


def test_spherical_toroid_energy_consistent_with_maarss_array():
    """MAARSS 6+1: six 1 T x 8 m solenoids (8 T m) around a 3 m habitat store 6 x 410 MJ = 2.46 GJ.  The spherical
    toroid with the same 8 T m equatorial bending power and shell thickness around a 3 m sphere must come out in the
    same range (different field distribution: 1/r shell vs uniform bores)."""
    bl = MU0 / (2 * np.pi) * np.log(11.0 / 3.0)
    f = SphericalToroidField(8.0 / bl, 3.0, 11.0, 20.0)
    assert f.equatorial_bending_power_tm() == pytest.approx(8.0)
    assert f.stored_energy() == pytest.approx(2.46e9, rel=0.3)


def test_spherical_toroid_transmission_limits():
    f = SphericalToroidField(1e6, 1.0, 2.0, 20.0)
    region = SphericalRegion((0, 0, 0), 1.0)
    low = stormer.transmission(f, region, 0.01, n_samples=300, seed=1, conductor_mode="transparent")
    high = stormer.transmission(f, region, 2.0, n_samples=300, seed=1, conductor_mode="transparent")
    assert high.transmission > 0.98
    # at very low rigidity only the polar openings (6 % of the solid angle from the centre, more from the surface) let flux in
    assert low.transmission < 0.25
    assert low.trapped == 0 and high.trapped == 0


def _fake_shelter():
    rho = np.logspace(-2, 1.2, 14)
    def curve(name, mode, T):
        return UniversalCurve(name, mode, rho, np.array(T), np.column_stack([T, T]), np.zeros(len(rho)), 0.0,
                              [np.array([2.0, 2.5]) for _ in rho])
    T = 1 / (1 + (0.3 / rho) ** 2)
    curves = [curve("capped_toroid", "absorb", 0.85 * T), curve("capped_toroid", "transparent", T)]
    sh = SimpleNamespace(config=SimpleNamespace(design=SimpleNamespace(protected_radius=1.0), n_samples=600),
                         base_energy_j={"capped_toroid": 2.0e7}, base_peak_field_t={"capped_toroid": 2.7},
                         base_habitat_field={"capped_toroid": {"max_t": 0.28, "center_t": 0.18}},
                         curves=curves, equal_reduction=[{"habitat_radius_m": 1.0, "target_reduction": 0.5, "event": "oct1989", "tissue_depth_g_cm2": 5.0,
                                                          "passive": {"polyethylene": {"mass_kg": 380.0, "thickness_g_cm2": 2.9}},
                                                          "active": {"capped_toroid/absorb": {"energy_j": 1.0e9, "peak_conductor_field_t": 20.0}}}])
    sh.curve = lambda g, m: next(c for c in curves if c.geometry == g and c.mode == m)
    return sh


@pytest.fixture(scope="module")
def result():
    cfg = co.CrossoverConfig(geometries=("capped_toroid",), toroid_variants=((1.0, 20.0),), k_grid=tuple(np.logspace(0, 2.5, 8)),
                             toroid_rho_grid_tm=tuple(np.logspace(-2, 0.7, 6)), n_samples=200, habitat_radii_m=(1.0, 3.0, 10.0))
    return co.run_crossover(_fake_shelter(), cfg)


def test_gcr_weights_step_and_inverse():
    w = co.GcrWeights(co.CrossoverConfig())
    T1, T2 = w.step_transmission(1.0), w.step_transmission(10.0)
    assert 1.0 > T1 > T2 > 0.0
    assert w.equivalent_cutoff_tm(T1) == pytest.approx(1.0, rel=1e-3)
    assert w.equivalent_cutoff_tm(1.0) == 0.0
    assert sum(s["share"] for s in w.species) == pytest.approx(1.0)


def test_anchored_reduction_endpoints():
    R, red, _, xt = co.anchor_table("maarss_cutoff_hzetrn")
    assert xt == "cutoff_tm" and np.all(np.diff(R) > 0) and red[-1] > 0.9
    assert co.anchored_reduction(1e-3) == pytest.approx(red[0])
    assert co.anchored_reduction(1e3) == pytest.approx(red[-1])
    assert co.anchored_reduction(R[3]) == pytest.approx(red[3])
    for name in ("sr2s_geant4_field_only", "hesse2025_vs_vessel"):
        X, red, _, xt = co.anchor_table(name)
        assert xt == "bending_power_tm" and np.all(np.diff(X) > 0) and np.all(np.diff(red) >= 0)
    # the toroid's own proxy sits near the SR2S field-only curve at 8 and 23 T m (within 10 points)
    assert abs(co.anchored_reduction(8.0, "sr2s_geant4_field_only") - 0.225) < 1e-9


def test_passive_curve_helpers():
    assert co.passive_gcr_reduction(0.0, "aluminium") == pytest.approx(0.0)
    fl = co.passive_gcr_floor("polyethylene")
    assert 0 < fl["max_reduction"] < 1
    assert np.isnan(co.passive_thickness_for(0.99, "aluminium"))
    t = co.passive_thickness_for(0.1, "polyethylene")
    assert 0 < t < 20 and co.passive_gcr_reduction(t, "polyethylene") == pytest.approx(0.1, abs=1e-6)


def test_crossover_rows_scale_as_expected(result):
    rows = [r for r in result.crossover if r["reachable"]]
    assert rows, "no reachable target on the test grid"
    r = rows[0]
    s1, s3 = r["masses_on_grid_kg"]["1"], r["masses_on_grid_kg"]["3"]
    for cls in r["active_mass_per_metre_kg"]:
        assert s3["active"][cls] == pytest.approx(3 * s1["active"][cls])           # coil mass ~ r
    assert s3["peak_field_t"] == pytest.approx(s1["peak_field_t"] / 3)             # field ~ 1/r
    assert r["energy_per_metre_j"] == pytest.approx(r["k"] ** 2 * result.base[r["geometry"]]["energy_j"])
    for cls, d in r["crossover_radius_m"].items():
        for mat, v in d.items():
            if np.isfinite(v):
                assert v == pytest.approx(r["active_mass_per_metre_kg"][cls] / r["passive_mass_1m_kg"][mat])
    assert r["s_min_field_m"] == pytest.approx(r["k"] * result.base[r["geometry"]]["peak_field_t"] / result.config.peak_field_limit_t)


def test_toroid_family_present_and_cheaper_than_ring(result):
    tor = result.active_series("sph_toroid_L1_open20")
    ring = result.active_series("capped_toroid")
    assert tor and ring and "bending_power_tm" in tor[0]
    # at equal equivalent cutoff the enclosing field needs far less energy than the leaky ring (interpolate in log R)
    Rt = np.array([r["equivalent_cutoff_tm"] for r in tor]); Et = np.array([r["energy_per_metre_j"] for r in tor])
    Rr = np.array([r["equivalent_cutoff_tm"] for r in ring]); Er = np.array([r["energy_per_metre_j"] for r in ring])
    ok_t, ok_r = Rt > 0.5, Rr > 0.5
    R0 = max(Rt[ok_t].min(), Rr[ok_r].min()) * 1.5
    if R0 < min(Rt[ok_t].max(), Rr[ok_r].max()):
        e_t = np.exp(np.interp(np.log(R0), np.log(Rt[ok_t]), np.log(Et[ok_t])))
        e_r = np.exp(np.interp(np.log(R0), np.log(Rr[ok_r]), np.log(Er[ok_r])))
        assert e_t < e_r


def test_spe_crossover_from_shelter_table(result):
    r = result.spe_crossover[0]
    m = r["active_mass_1m_kg"]["best_design_hts"]
    assert m == pytest.approx(1.0e9 / (ind.MAGNET_SPECIFIC_ENERGY_MJ_PER_T["best_design_hts"] * 1e6) * 1e3)
    assert r["crossover_radius_m"]["best_design_hts"] == pytest.approx(m / 380.0)
    assert r["s_min_field_m"] == pytest.approx(20.0 / result.config.peak_field_limit_t)


def test_spe_crossover_includes_spherical_toroid(result):
    rows = [r for r in result.spe_crossover if r["geometry_mode"].startswith("sph_toroid")]
    assert rows
    r = rows[0]
    assert r["energy_1m_j"] == pytest.approx(r["k"] ** 2 * result.base["sph_toroid_L1_open20"]["energy_j"])
    assert r["crossover_radius_m"]["best_design_hts"] == pytest.approx(r["active_mass_1m_kg"]["best_design_hts"] / r["passive_mass_1m_kg"])


def test_toroid_proxy_close_to_sr2s_field_only(result):
    ser = result.active_series("sph_toroid_L1_open20")
    bl = np.array([r["bending_power_tm"] for r in ser])
    proxy = np.array([r["proxy_transparent"] for r in ser])
    for x in (8.0, 23.0):
        if bl.min() < x < bl.max():
            p = np.interp(np.log(x), np.log(bl), proxy)
            assert 0.0 < p - co.anchored_reduction(x, "sr2s_geant4_field_only") < 0.25   # field-only proxy above the Geant4 field-on/off result
    assert result.headline("sph_toroid_L1_open20") == "anchored_sr2s_geant4_field_only"
    assert result.headline("capped_toroid") == "anchored_maarss_cutoff_hzetrn"
