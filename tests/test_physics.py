"""Relativistic kinematics: closed-form checks and limits."""

import numpy as np
import pytest

from simulation import constants as c
from simulation import physics

MP, E = c.PROTON_MASS, c.ELEMENTARY_CHARGE
T10 = 10.0 * c.MEV_TO_JOULE


def test_10mev_proton_reference_values():
    # independent arithmetic: pc = sqrt(T^2 + 2 T m c^2), gamma = 1 + T/mc^2
    mc2 = MP * c.SPEED_OF_LIGHT**2
    pc_expected = np.sqrt(T10**2 + 2 * T10 * mc2)
    p = physics.momentum_magnitude_from_kinetic_energy(T10, MP)
    assert p * c.SPEED_OF_LIGHT == pytest.approx(pc_expected, rel=1e-14)
    assert pc_expected * c.JOULE_TO_MEV == pytest.approx(137.3515, abs=1e-3)   # textbook value for 10 MeV proton
    gamma = physics.gamma_from_momentum(p, MP)
    assert gamma == pytest.approx(1.0 + T10 / mc2, rel=1e-14)
    assert gamma == pytest.approx(1.010658, abs=1e-6)
    beta = physics.speed_from_kinetic_energy(T10, MP) / c.SPEED_OF_LIGHT
    assert beta == pytest.approx(np.sqrt(1 - 1 / gamma**2), rel=1e-14)
    assert beta == pytest.approx(0.14484, abs=1e-5)


def test_energy_momentum_roundtrip():
    for T in [1e-3, 1.0, 10.0, 1e3, 1e5]:
        TJ = T * c.MEV_TO_JOULE
        p = physics.momentum_magnitude_from_kinetic_energy(TJ, MP)
        assert physics.kinetic_energy_from_momentum(p, MP) == pytest.approx(TJ, rel=1e-12)
        pvec = np.array([0.0, p, 0.0])
        assert physics.kinetic_energy_from_momentum(pvec, MP) == pytest.approx(TJ, rel=1e-12)


def test_kinetic_energy_no_cancellation_at_low_momentum():
    # 1 eV proton: naive sqrt(...)-mc^2 would lose ~9 digits; our form must not.
    TJ = 1.0 * c.EV_TO_JOULE
    p = physics.momentum_magnitude_from_kinetic_energy(TJ, MP)
    assert physics.kinetic_energy_from_momentum(p, MP) == pytest.approx(TJ, rel=1e-10)


def test_non_relativistic_limit():
    TJ = 1e3 * c.EV_TO_JOULE               # 1 keV proton, beta ~ 1.5e-3
    p = physics.momentum_magnitude_from_kinetic_energy(TJ, MP)
    assert p == pytest.approx(np.sqrt(2 * MP * TJ), rel=1e-6)     # correction is T/(2mc^2) ~ 5e-7
    v = physics.velocity_from_momentum(np.array([p, 0, 0]), MP)
    assert v[0] == pytest.approx(p / MP, rel=1e-5)


def test_velocity_momentum_inverse_and_subluminal():
    for T in [10.0, 1e4, 1e6]:
        p = physics.momentum_magnitude_from_kinetic_energy(T * c.MEV_TO_JOULE, MP) * np.array([0.6, 0.0, 0.8])
        v = physics.velocity_from_momentum(p, MP)
        assert np.linalg.norm(v) < c.SPEED_OF_LIGHT
        np.testing.assert_allclose(physics.momentum_from_velocity(v, MP), p, rtol=1e-10)


def test_vectorised_shapes():
    p = np.tile([1e-20, 2e-20, 0.0], (5, 1))
    assert physics.gamma_from_momentum(p, MP).shape == (5,)
    assert physics.velocity_from_momentum(p, MP).shape == (5, 3)
    assert physics.kinetic_energy_from_momentum(p, MP).shape == (5,)


def test_gamma_from_speed_rejects_superluminal():
    with pytest.raises(ValueError):
        physics.gamma_from_speed(c.SPEED_OF_LIGHT)
    assert physics.gamma_from_speed(0.0) == 1.0


def test_lorentz_force_direction_and_magnitude():
    v = np.array([1e6, 0.0, 0.0])
    B = np.array([0.0, 0.0, 2.0])
    F = physics.lorentz_force(E, v, np.zeros(3), B)
    # positive charge, v along +x, B along +z -> v x B along -y
    np.testing.assert_allclose(F, [0.0, -E * 1e6 * 2.0, 0.0])
    F_e = physics.lorentz_force(E, v, np.array([0.0, 0.0, 5.0]), np.zeros(3))
    np.testing.assert_allclose(F_e, [0.0, 0.0, 5.0 * E])
    # F perpendicular to v for pure magnetic force
    assert np.dot(F, v) == 0.0


def test_larmor_radius_and_cyclotron_frequency():
    p = physics.momentum_magnitude_from_kinetic_energy(T10, MP)
    r = physics.larmor_radius(p, E, 0.5)
    assert r == pytest.approx(p / (E * 0.5))
    assert r == pytest.approx(0.9163, abs=5e-4)
    assert np.isinf(physics.larmor_radius(p, E, 0.0))
    gamma = physics.gamma_from_momentum(p, MP)
    omega = physics.cyclotron_angular_frequency(E, 0.5, gamma, MP)
    v = physics.velocity_from_momentum(np.array([p, 0, 0]), MP)[0]
    assert omega * r == pytest.approx(v, rel=1e-12)            # v_perp = omega r
    assert physics.cyclotron_period(E, 0.5, gamma, MP) == pytest.approx(2 * np.pi / omega)
    assert physics.magnetic_rigidity(p, E) == pytest.approx(p / E)
