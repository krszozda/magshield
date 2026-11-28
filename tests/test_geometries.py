"""Helmholtz pair, solenoid, isotropic launch sampler."""

import numpy as np
import pytest

from simulation import experiments as ex
from simulation.constants import VACUUM_PERMEABILITY as MU0
from simulation.integrator import SphericalRegion
from simulation.magnetic_field import (CircularCurrentLoop, helmholtz_center_field, helmholtz_pair, solenoid,
                                       solenoid_on_axis_field)

R, I = 1.5, 2000.0


def test_helmholtz_centre_and_uniformity():
    hp = helmholtz_pair(R, I, n_segments=360, wire_radius=1e-9)
    b0 = hp.B([0, 0, 0])
    assert b0[2] == pytest.approx(helmholtz_center_field(R, I), rel=1e-10)
    assert b0[2] == pytest.approx((4 / 5) ** 1.5 * MU0 * I / R, rel=1e-12)
    # 4th-order flatness: at z = 0.1 R the deviation is ~ (144/125)(z/R)^4 * ... < 1e-4
    bz = hp.B(np.array([[0, 0, 0.1 * R], [0.1 * R, 0, 0]]))[:, 2]
    assert np.all(np.abs(bz / b0[2] - 1) < 2e-4)
    # single loop at the same distance deviates far more (-> the pair is doing something)
    single = CircularCurrentLoop(R, I, n_segments=360, wire_radius=1e-9)
    assert abs(single.B([0, 0, 0.1 * R])[2] / single.B([0, 0, 0])[2] - 1) > 1e-2
    # mid-plane field is purely axial (symmetry) -> planar motion possible there
    bmid = hp.B(np.array([[0.7, 0.3, 0.0], [-1.2, 0.4, 0.0]]))
    assert np.max(np.abs(bmid[:, :2])) < 1e-12 * abs(b0[2])
    assert hp.obstacle_distance([R, 0, 0.5 * R]) == pytest.approx(-1e-9)
    assert hp.obstacle_distance([R, 0, 0.0]) == pytest.approx(0.5 * R - 1e-9)


def test_solenoid_approaches_continuous_winding():
    L, n_turns = 3.0, 60
    sol = solenoid(R, L, n_turns, I / n_turns, n_segments=90, wire_radius=1e-9)
    zs = np.array([0.0, 0.3, -0.9, 1.1])
    bz = sol.B(np.column_stack([np.zeros(4), np.zeros(4), zs]))[:, 2]
    ref = solenoid_on_axis_field(R, L, n_turns, I / n_turns, zs)
    assert np.max(np.abs(bz / ref - 1)) < 5e-3
    # long-solenoid limit: B -> mu0 n I at the centre
    long = solenoid(R, 60.0, 600, I, n_segments=60, wire_radius=1e-9)
    assert long.B([0, 0, 0])[2] == pytest.approx(MU0 * 10.0 * I, rel=2e-3)
    assert len(sol.fields) == n_turns


def test_isotropic_launch_statistics():
    n, Rl = 4000, 4.0
    ps = ex.isotropic_launch(n, Rl, 10.0, seed=3)
    pos = np.array([p.position for p in ps])
    d = np.array([p.momentum / p.momentum_magnitude for p in ps])
    np.testing.assert_allclose(np.linalg.norm(pos, axis=1), Rl, rtol=1e-12)
    inward = -np.einsum("ij,ij->i", d, pos / Rl)
    assert np.all(inward > 0)
    assert np.mean(inward) == pytest.approx(2.0 / 3.0, abs=0.02)           # E[cos] for cosine-weighted
    assert np.mean(pos, axis=0) == pytest.approx(np.zeros(3), abs=0.15)      # uniform on sphere
    # analytic hit fraction of a concentric sphere: (r_p / R_launch)^2  (straight lines)
    for rp in (1.0, 2.0):
        reg = SphericalRegion((0, 0, 0), rp)
        s = np.einsum("ij,ij->i", pos, d)
        closest = np.linalg.norm(pos - s[:, None] * d, axis=1)
        frac = np.mean((closest <= rp) & (s < 0))
        assert frac == pytest.approx((rp / Rl) ** 2, abs=3 * np.sqrt((rp / Rl) ** 2 / n) + 1e-3)
        assert reg.signed_distance(pos[0]) > 0
    assert ps[0].kinetic_energy_mev == pytest.approx(10.0)
    assert ps[0].particle_id != ps[1].particle_id


def test_isotropic_run_baseline_matches_geometry():
    cfg = ex.IsotropicConfig(n_particles=600, seed=1, steps_per_period=32)
    base = ex.run_isotropic(cfg, None, 10.0)
    f = base.hit_fraction
    lo, hi = base.hit_fraction_ci
    assert lo <= cfg.geometric_hit_fraction <= hi
    assert abs(f - cfg.geometric_hit_fraction) < 0.03
    assert base.summary.coil_hits == 0 and base.summary.unresolved == 0
    assert set(base.statuses) <= {"hit", "escaped"}


def test_geometry_fields_share_ampere_turns():
    cfg = ex.IsotropicConfig()
    for g in ("loop", "helmholtz", "solenoid"):
        f = cfg.make_field(g)
        loops = f.fields if hasattr(f, "fields") else [f]
        assert sum(l.current for l in loops) == pytest.approx(cfg.total_ampere_turns)
        assert all(l.radius == cfg.coil_radius for l in loops)
    with pytest.raises(ValueError):
        cfg.make_field("torus")


def test_design_study_tiny_pipeline():
    cfg = ex.DesignStudyConfig(geometries=("loop",), energies_mj=(30.0, 100.0), reference_energy_mj=100.0,
                               rigidities_tm=(0.3, 1.0, 3.0), n_samples=40, grid_n=21, grid_half_extent=4.0, n_segments=60)
    st = ex.run_design_study(cfg)
    assert len(st.points) == 2
    ref = st.reference("loop")
    assert ref.transparent is not None and st.points[0].transparent is None
    assert 0 <= ref.dose["weighted_transmission"] <= 1 and "sensitivity" in ref.dose
    assert ref.transparent["flux_weighted_transmission"] >= ref.gcr["weighted_transmission"] - 1e-9
    assert st.grid_check["same_sample_agreement"] >= 0.9
    assert ref.peak_conductor_field_t > st.points[0].peak_conductor_field_t
