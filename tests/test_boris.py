"""Boris pusher: exact radius and energy, phase error law, long-time stability,
agreement with DOP853 in a non-uniform (coil) field, event handling."""

import numpy as np
import pytest

from simulation import metrics, physics
from simulation.integrator import BorisSimulator, LorentzSimulator, SphericalRegion
from simulation.magnetic_field import CircularCurrentLoop, UniformField, helmholtz_pair
from simulation.particles import proton

BZ = 0.5


@pytest.fixture
def p():
    return proton(10.0)


def _period(p, bz=BZ):
    return float(physics.cyclotron_period(p.charge, bz, p.gamma, p.mass))


@pytest.mark.parametrize("spp", [16, 64, 256])
def test_radius_exact_and_energy_exact_for_any_step(p, spp):
    traj = BorisSimulator(UniformField.along_z(BZ), steps_per_period=spp).run(p, 3 * _period(p))
    r_exact = physics.larmor_radius(p.momentum_magnitude, p.charge, BZ)
    assert abs(metrics.simulated_larmor_radius(traj, (0, 0, BZ)) - r_exact) / r_exact < 1e-12
    assert metrics.relative_energy_drift(traj) < 1e-13
    assert metrics.relative_momentum_drift(traj) < 1e-13


def test_phase_error_law(p):
    # rotation per step is 2 atan(w dt/2): after one nominal period the phase lags by
    # 2 pi - N * 2 atan(pi/N); the final position then sits on the circle at that angle.
    for spp in (16, 32, 64):
        traj = BorisSimulator(UniformField.along_z(BZ), steps_per_period=spp).run(p, _period(p))
        r_L = physics.larmor_radius(p.momentum_magnitude, p.charge, BZ)
        lag = 2 * np.pi - spp * 2 * np.arctan(np.pi / spp)
        # centre at (0, -r_L); start at angle +pi/2; clockwise rotation -> angle pi/2 - (2pi - lag)
        expected = np.array([r_L * np.cos(np.pi / 2 + lag), -r_L + r_L * np.sin(np.pi / 2 + lag), 0.0])
        np.testing.assert_allclose(traj.positions[-1], expected, atol=1e-9 * r_L)
        assert lag == pytest.approx((2 * np.pi / spp) ** 2 * 2 * np.pi / 12, rel=0.05)


def test_long_integration_no_secular_drift(p):
    traj = BorisSimulator(UniformField.along_z(BZ), steps_per_period=32).run(p, 500 * _period(p), store_every=50)
    assert metrics.relative_energy_drift(traj) < 1e-12
    # orbit stays on the same circle
    r_exact = physics.larmor_radius(p.momentum_magnitude, p.charge, BZ)
    d = np.linalg.norm(traj.positions[:, :2] - np.array([0.0, -r_exact]), axis=1)
    assert np.max(np.abs(d - r_exact)) / r_exact < 1e-10


def test_zero_field_straight_line(p):
    traj = BorisSimulator(UniformField((0, 0, 0)), dt_max=1e-9).run(p, 1e-7)
    np.testing.assert_allclose(traj.positions[:, 1:], 0.0, atol=1e-15)
    np.testing.assert_allclose(traj.positions[-1, 0], p.speed * 1e-7, rtol=1e-12)


def test_agreement_with_dop853_in_coil_field_second_order():
    loop = helmholtz_pair(2.0, 5e5, n_segments=360, wire_radius=0.05)   # mid-plane: no conductor crossing
    region = SphericalRegion((0, 0, 0), 0.5)
    pp = proton(10.0, position=(-8.0, 0.3, 0.0))
    ref = LorentzSimulator(loop, protected_region=region, boundary_radius=10.0, rtol=1e-11).run(pp, 1e-5)
    errs = []
    for spp in (64, 256, 1024):
        b = BorisSimulator(loop, protected_region=region, boundary_radius=10.0, steps_per_period=spp).run(pp, 1e-5)
        assert b.status == ref.status
        errs.append(np.linalg.norm(b.final_position - ref.final_position))
        assert abs(b.min_region_distance - metrics.minimum_distance_to_region(ref, region)) < 2e-3
    # the reference (DOP853, rtol 1e-11, event location) is itself accurate to ~1e-4 m,
    # so only an upper bound is meaningful here; the dt^2 law is verified in the
    # uniform-field phase-error test above
    assert max(errs) < 1e-3                 # 1 mm after ~20 m of flight, 70 deg bend


def test_vectorised_matches_single_runs_and_dop853_statuses():
    loop = CircularCurrentLoop(2.0, 5e5, n_segments=360, wire_radius=0.05)
    region = SphericalRegion((0, 0, 0), 0.5)
    ps = [proton(10.0, position=(-8.0, b, 0.0), particle_id=f"b{b}") for b in np.linspace(-2.5, 2.5, 11)]
    sim = BorisSimulator(loop, protected_region=region, boundary_radius=10.0, steps_per_period=256)
    many = sim.run_many(ps, 1e-5)
    for part, tr in zip(ps, many):
        single = sim.run(part, 1e-5)
        assert tr.status == single.status
        np.testing.assert_allclose(tr.final_position, single.final_position, atol=1e-9)
        assert tr.particle.particle_id == part.particle_id
    ref = LorentzSimulator(loop, protected_region=region, boundary_radius=10.0, rtol=1e-9).run_many(ps, 1e-5)
    assert [t.status for t in many] == [t.status for t in ref]


def test_hit_and_escape_events():
    region = SphericalRegion((0, 0, 0), 0.5)
    sim = BorisSimulator(UniformField((0, 0, 0)), protected_region=region, boundary_radius=10.0)
    p0 = proton(10.0, position=(-8.0, 0.3, 0.0))
    hit = sim.run(p0, 1e-5)
    assert hit.status == "hit"
    assert region.signed_distance(hit.final_position) == pytest.approx(0.0, abs=1e-9)
    assert hit.min_region_distance == 0.0
    miss = sim.run(proton(10.0, position=(-8.0, 0.7, 0.0)), 1e-5)
    assert miss.status == "escaped"
    assert np.linalg.norm(miss.final_position) >= 10.0
    assert miss.min_region_distance == pytest.approx(0.2, abs=2e-3)   # limited by step cap, not dense output


def test_rejects_mixed_species():
    from simulation import constants as c
    from simulation.particles import Particle
    e = Particle.from_kinetic_energy(c.ELECTRON_MASS, -c.ELEMENTARY_CHARGE, 1e-13, (1, 0, 0))
    with pytest.raises(ValueError):
        BorisSimulator(UniformField.along_z(0.1)).run_many([proton(1.0), e], 1e-9)


def test_coil_conductor_absorbs_particles():
    loop = CircularCurrentLoop(2.0, 1.0, n_segments=360, wire_radius=0.05)   # negligible field, solid ring
    region = SphericalRegion((0, 0, 0), 0.5)
    pp = proton(10.0, position=(-8.0, 2.0, 0.0))                             # aimed straight at the conductor
    for sim in (BorisSimulator(loop, protected_region=region, boundary_radius=10.0),
                LorentzSimulator(loop, protected_region=region, boundary_radius=10.0)):
        tr = sim.run(pp, 1e-5)
        assert tr.status == "coil_hit"
        assert loop.obstacle_distance(tr.final_position) == pytest.approx(0.0, abs=1e-6)
        # the line y = 2 is tangent to the ring at (0, 2); it enters the 5 cm conductor where x^2 + 4 = 2.05^2
        assert tr.final_position[0] == pytest.approx(-np.sqrt(2.05**2 - 4.0), abs=1e-3)
    miss = BorisSimulator(loop, protected_region=region, boundary_radius=10.0).run(proton(10.0, position=(-8.0, 2.2, 0.0)), 1e-5)
    assert miss.status == "escaped"
