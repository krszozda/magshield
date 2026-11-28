"""Trajectory integration against analytical uniform-field solutions (section 10)."""

import numpy as np
import pytest

from simulation import constants as c
from simulation import metrics, physics
from simulation.integrator import CylindricalRegion, LorentzSimulator, SphericalRegion
from simulation.magnetic_field import UniformField
from simulation.particles import Particle, proton


def _run(bz, t_factor=1.0, rtol=1e-10, **kw):
    p = proton(10.0)
    field = UniformField.along_z(bz)
    sim = LorentzSimulator(field, rtol=rtol, **kw)
    period = float(physics.cyclotron_period(p.charge, bz, p.gamma, p.mass)) if bz else 10.0 / p.speed
    return p, field, sim.run(p, t_factor * period)


def test_zero_field_straight_line():
    p, _, traj = _run(0.0)
    assert traj.status == "time_limit"
    np.testing.assert_allclose(traj.positions[:, 1:], 0.0, atol=1e-12)
    np.testing.assert_allclose(traj.momenta, np.tile(p.momentum, (len(traj.t), 1)), rtol=1e-14)
    np.testing.assert_allclose(traj.positions[-1, 0], p.speed * traj.t[-1], rtol=1e-12)
    assert metrics.deflection_angle(traj) == 0.0


@pytest.mark.parametrize("bz", [0.01, 0.1, 0.5])
def test_energy_and_momentum_conserved(bz):
    _, _, traj = _run(bz, t_factor=2.0)
    assert metrics.relative_energy_drift(traj) < 1e-9
    assert metrics.relative_momentum_drift(traj) < 1e-9


@pytest.mark.parametrize("bz", [0.01, 0.1, 0.5])
def test_larmor_radius_matches_analytical(bz):
    p, field, traj = _run(bz)
    r_exact = physics.larmor_radius(p.momentum_magnitude, p.charge, bz)
    r_sim = metrics.simulated_larmor_radius(traj, field.b_vector)
    assert abs(r_sim - r_exact) / r_exact < 1e-8
    # the gyro-centre is at (0, -r_L): positive charge, v +x, B +z rotates clockwise
    xc, yc, _ = metrics.fit_circle_2d(traj.sample(2000)[1][:, :2])
    assert xc == pytest.approx(0.0, abs=1e-8 * r_exact)
    assert yc == pytest.approx(-r_exact, rel=1e-8)


def test_larmor_radius_decreases_with_field():
    radii = [metrics.simulated_larmor_radius(_run(b)[2], (0, 0, b)) for b in (0.01, 0.1, 0.5)]
    assert radii[0] > radii[1] > radii[2]
    assert radii[0] / radii[1] == pytest.approx(10.0, rel=1e-7)


def test_returns_to_start_after_one_period():
    p, _, traj = _run(0.5, t_factor=1.0)
    np.testing.assert_allclose(traj.positions[-1], p.position, atol=1e-8)
    np.testing.assert_allclose(traj.momenta[-1], p.momentum, rtol=0, atol=1e-9 * p.momentum_magnitude)


def test_opposite_charge_rotates_opposite_way():
    e = Particle.from_kinetic_energy(c.ELECTRON_MASS, -c.ELEMENTARY_CHARGE, 1.0 * c.MEV_TO_JOULE, (1, 0, 0),
                                     species="electron")
    period = float(physics.cyclotron_period(e.charge, 0.01, e.gamma, e.mass))
    traj = LorentzSimulator(UniformField.along_z(0.01)).run(e, 0.25 * period)
    assert traj.positions[-1, 1] > 0          # electron bends towards +y, proton towards -y
    assert metrics.relative_energy_drift(traj) < 1e-9


def test_convergence_with_tolerance():
    p = proton(10.0)
    r_exact = physics.larmor_radius(p.momentum_magnitude, p.charge, 0.5)
    errs = []
    for rtol in (1e-4, 1e-6, 1e-8, 1e-10):
        sim = LorentzSimulator(UniformField.along_z(0.5), rtol=rtol, atol_position=rtol * 1e-2, atol_momentum_rel=rtol)
        traj = sim.run(p, float(physics.cyclotron_period(p.charge, 0.5, p.gamma, p.mass)))
        errs.append(abs(metrics.simulated_larmor_radius(traj, (0, 0, 0.5)) - r_exact) / r_exact)
    assert all(a > b for a, b in zip(errs[:-1], errs[1:]))
    assert errs[-1] < 1e-9


def test_hit_event_detected_even_for_straight_fast_track():
    region = SphericalRegion((0, 0, 0), 0.5)
    sim = LorentzSimulator(UniformField((0, 0, 0)), protected_region=region, boundary_radius=10.0)
    p = proton(10.0, position=(-8.0, 0.3, 0.0))
    traj = sim.run(p, 100.0 / p.speed)
    assert traj.status == "hit"
    assert region.signed_distance(traj.positions[-1]) == pytest.approx(0.0, abs=1e-6)
    miss = sim.run(proton(10.0, position=(-8.0, 0.7, 0.0)), 100.0 / p.speed)
    assert miss.status == "escaped"
    assert np.linalg.norm(miss.positions[-1]) == pytest.approx(10.0, abs=1e-6)


def test_regions_signed_distance():
    s = SphericalRegion((1, 0, 0), 2.0)
    assert s.signed_distance([1, 0, 0]) == -2.0
    assert s.signed_distance([4, 0, 0]) == 1.0
    cyl = CylindricalRegion((0, 0, 0), radius=1.0, half_length=2.0)
    assert cyl.signed_distance([0, 0, 0]) == -1.0           # nearest surface is the side wall
    assert cyl.signed_distance([0, 0, 3.0]) == 1.0          # above the top cap
    assert cyl.signed_distance([2.0, 0, 3.0]) == pytest.approx(np.sqrt(2))
    assert cyl.signed_distance([0.5, 0, 1.9]) == pytest.approx(-0.1)


def test_run_many_is_independent():
    sim = LorentzSimulator(UniformField.along_z(0.1))
    ps = [proton(10.0, position=(0, k, 0), particle_id=f"k{k}") for k in range(3)]
    trajs = sim.run_many(ps, 1e-8)
    assert [t.particle.particle_id for t in trajs] == ["k0", "k1", "k2"]
    for k, t in enumerate(trajs):
        assert t.positions[0, 1] == k
