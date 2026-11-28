import numpy as np
import pytest

from simulation import experiments as ex
from simulation import metrics
from simulation.integrator import SphericalRegion, Trajectory
from simulation.particles import proton


def _fake_traj(status, p_final_dir=(1, 0, 0)):
    p = proton(10.0)
    pf = p.momentum_magnitude * np.asarray(p_final_dir, float)
    return Trajectory(particle=p, t=np.array([0.0, 1.0]), positions=np.array([[0.0, 0, 0], [1.0, 0, 0]]),
                      momenta=np.array([p.momentum, pf]), status=status, n_rhs_evaluations=1)


def test_deflection_angle():
    assert metrics.deflection_angle(_fake_traj("escaped", (0, 1, 0))) == pytest.approx(np.pi / 2)
    assert metrics.deflection_angle(_fake_traj("escaped", (-1, 0, 0))) == pytest.approx(np.pi)
    assert metrics.deflection_angle(_fake_traj("escaped")) == 0.0


def test_fit_circle_exact():
    th = np.linspace(0, 1.5, 50)
    pts = np.column_stack([2.0 + 3.5 * np.cos(th), -1.0 + 3.5 * np.sin(th)])
    xc, yc, r = metrics.fit_circle_2d(pts)
    assert (xc, yc, r) == pytest.approx((2.0, -1.0, 3.5), rel=1e-10)


def test_shielding_summary_counts_and_limitation_baseline():
    on = [_fake_traj("hit")] * 2 + [_fake_traj("escaped")] * 7 + [_fake_traj("time_limit")]
    off = [_fake_traj("hit")] * 4 + [_fake_traj("escaped")] * 6
    s = metrics.shielding_summary(on, baseline=off)
    assert (s.total_particles, s.hits, s.deflected, s.coil_hits, s.unresolved) == (10, 2, 7, 0, 1)
    assert metrics.shielding_summary([_fake_traj("coil_hit")]).coil_hits == 1
    assert s.efficiency == pytest.approx(0.8)
    assert s.baseline_hits == 4 and s.incremental_efficiency == pytest.approx(0.5)
    assert metrics.shielding_summary([]).total_particles == 0


def test_min_distance_uses_dense_output():
    sim_res = ex.run_uniform_field_sweep(b_values=(0.0,), path_length=10.0)
    traj = sim_res.trajectories[0]
    region = SphericalRegion((5.0, 0.3, 0.0), 0.1)
    # straight line along x passes 0.3 m from the centre -> signed distance 0.2
    assert metrics.minimum_distance_to_region(traj, region) == pytest.approx(0.2, abs=1e-6)


def test_experiment_1_pipeline():
    r = ex.run_uniform_field_sweep()
    assert r.b_values == [0.0, 0.01, 0.1, 0.5]
    assert np.isinf(r.analytical_larmor_radius[0])
    assert all(e < 1e-8 for e in r.larmor_relative_error[1:])
    assert all(m.relative_energy_drift < 1e-9 for m in r.metrics)
    assert r.metrics[0].deflection_angle_deg == 0.0
    # arc length s = r_L * theta -> theta = s / r_L (in degrees), modulo full turns
    for bz, m, rl in list(zip(r.b_values, r.metrics, r.analytical_larmor_radius))[1:]:
        theta = np.degrees(r.path_length / rl) % 360.0
        expected = theta if theta <= 180 else 360 - theta
        assert m.deflection_angle_deg == pytest.approx(expected, abs=1e-6)


@pytest.mark.parametrize("integrator", ["boris", "dop853"])
def test_coil_shielding_smoke(integrator):
    cfg = ex.CoilShieldingConfig(coil_current=0.0, impact_parameters=np.array([-0.25, 0.0, 1.5]), n_segments=36,
                                 integrator=integrator)
    r = ex.run_coil_shielding(cfg)
    assert r.summary.hits == 2 and r.summary.baseline_hits == 2 and r.summary.deflected == 1
    assert r.summary.coil_hits == 0
    assert r.summary.incremental_efficiency == pytest.approx(0.0)


def test_helmholtz_midplane_motion_stays_planar():
    cfg = ex.CoilShieldingConfig(coil_current=5e5, impact_parameters=np.array([-1.0, 0.4, 1.8]), n_segments=90)
    r = ex.run_coil_shielding(cfg)
    for tr in r.trajectories:
        assert np.max(np.abs(tr.positions[:, 2])) < 1e-9
    assert ex.center_field(r.field) == pytest.approx((0.8) ** 1.5 * 1.25663706212e-6 * 5e5 / 2.0, rel=1e-6)
