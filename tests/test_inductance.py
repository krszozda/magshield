import numpy as np
import pytest

from simulation import inductance as ind
from simulation.constants import VACUUM_PERMEABILITY as MU0
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField, helmholtz_pair


def test_mutual_inductance_matches_coaxial_closed_form():
    for r1, r2, dist in ((2.0, 1.5, 1.2), (1.0, 1.0, 0.5), (3.0, 0.5, 4.0)):
        a = CircularCurrentLoop(r1, 1.0, (0, 0, 0), (0, 0, 1), 360, 0.01)
        b = CircularCurrentLoop(r2, 1.0, (0, 0, dist), (0, 0, 1), 360, 0.01)
        assert ind.mutual_inductance(a, b) == pytest.approx(ind.coaxial_mutual_inductance(r1, r2, dist), rel=1e-9)
        assert ind.mutual_inductance(a, b) == pytest.approx(ind.mutual_inductance(b, a), rel=1e-12)


def test_self_inductance_formula():
    assert ind.self_inductance(2.0, 0.1) == pytest.approx(MU0 * 2.0 * (np.log(160.0) - 1.75))
    with pytest.raises(ValueError):
        ind.self_inductance(1.0, 0.6)


def test_energy_quadratic_in_current_and_scaling():
    hp = helmholtz_pair(2.0, 1e5, n_segments=180, wire_radius=0.1)
    e1 = ind.stored_energy(hp)
    e2 = ind.stored_energy(helmholtz_pair(2.0, 2e5, n_segments=180, wire_radius=0.1))
    assert e2 == pytest.approx(4 * e1, rel=1e-12)
    L, I = ind.inductance_matrix(hp)
    assert L.shape == (2, 2) and L[0, 1] > 0 and np.all(np.linalg.eigvalsh(L) > 0)
    scaled = ind.scale_to_energy(hp, 1.0e6)
    assert ind.stored_energy(scaled) == pytest.approx(1.0e6, rel=1e-9)
    assert isinstance(scaled, SuperposedField)
    assert ind.virial_mass_bound(1.0e9, 1.0e5) == pytest.approx(1.0e4)


def test_peak_conductor_field_close_to_own_wire_field():
    loop = CircularCurrentLoop(2.0, 5e6, n_segments=360, wire_radius=0.1)
    peak = ind.peak_conductor_field(loop)
    own = MU0 * 5e6 / (2 * np.pi * 0.1)
    assert own < peak < 1.3 * own          # curvature adds ~10 % on the inner side


def test_habitat_field_metric():
    loop = CircularCurrentLoop(2.0, 1e6, n_segments=180, wire_radius=0.1)
    hab = ind.habitat_field(loop, 1.0)
    assert hab["center_t"] == pytest.approx(MU0 * 1e6 / 4.0, rel=1e-6)
    assert hab["max_t"] >= hab["mean_t"] >= 0.5 * hab["center_t"]
    from simulation.magnetic_field import toroidal_ring
    tor = toroidal_ring(8, 2.5, 1.0, 1e6, n_segments=90, wire_radius=0.1)
    assert ind.habitat_field(tor, 1.0)["max_t"] < 0.25 * hab["max_t"]      # toroid: only stray field at the sphere edge
    assert ind.habitat_field(tor, 1.0)["center_t"] < 1e-3 * hab["center_t"]
