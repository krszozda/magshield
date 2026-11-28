import numpy as np
import pytest

from simulation import constants as c
from simulation.particles import Particle, proton


def test_proton_factory_10mev():
    p = proton(10.0)
    assert p.species == "proton"
    assert p.charge == c.ELEMENTARY_CHARGE
    assert p.mass == c.PROTON_MASS
    assert p.kinetic_energy_mev == pytest.approx(10.0, rel=1e-12)
    assert p.momentum_magnitude * c.SPEED_OF_LIGHT * c.JOULE_TO_MEV == pytest.approx(137.3515, abs=1e-3)
    np.testing.assert_allclose(p.position, [0, 0, 0])
    assert p.momentum[1] == 0 and p.momentum[2] == 0 and p.momentum[0] > 0
    assert p.gamma == pytest.approx(1.010658, abs=1e-6)
    assert p.speed < c.SPEED_OF_LIGHT


def test_direction_is_normalised():
    p = Particle.from_kinetic_energy(c.PROTON_MASS, c.ELEMENTARY_CHARGE, 1e-12, direction=(3, 4, 0))
    np.testing.assert_allclose(p.momentum / p.momentum_magnitude, [0.6, 0.8, 0.0], atol=1e-15)


def test_ids_unique_and_custom():
    a, b = proton(1.0), proton(1.0)
    assert a.particle_id != b.particle_id
    assert proton(1.0, particle_id="x").particle_id == "x"


def test_immutability():
    p = proton(1.0)
    with pytest.raises((AttributeError, TypeError)):
        p.mass = 2.0
    with pytest.raises(ValueError):
        p.momentum[0] = 0.0


def test_invalid_inputs():
    with pytest.raises(ValueError):
        Particle(mass=-1.0, charge=1.0, position=(0, 0, 0), momentum=(1, 0, 0))
    with pytest.raises(ValueError):
        Particle(mass=1.0, charge=1.0, position=(0, 0), momentum=(1, 0, 0))
    with pytest.raises(ValueError):
        Particle.from_kinetic_energy(1.0, 1.0, 1.0, direction=(0, 0, 0))
    with pytest.raises(ValueError):
        Particle.from_kinetic_energy(1.0, 1.0, -1.0, direction=(1, 0, 0))


def test_with_state_keeps_species():
    p = proton(10.0)
    q = p.with_state(position=(1, 2, 3), momentum=p.momentum * 2, particle_id="moved")
    assert q.species == "proton" and q.particle_id == "moved"
    np.testing.assert_allclose(q.position, [1, 2, 3])
    assert q.kinetic_energy > p.kinetic_energy
