"""Time-reversal allowed-direction solver vs. Stormer's closed form (ideal dipole)."""

import numpy as np
import pytest

from simulation import constants as c
from simulation import stormer
from simulation.integrator import SphericalRegion
from simulation.magnetic_field import DipoleField, UniformField, toroidal_ring, capped_toroid

R_E = 6.371e6


@pytest.fixture
def earth():
    return DipoleField.along_z(8.0e22), SphericalRegion((0, 0, 0), R_E)


def _vertical_status(d, reg, lat, rigidity):
    pt = R_E * np.array([np.cos(lat), 0.0, np.sin(lat)])
    res = stormer._run(d, reg, rigidity, pt[None, :] * (1 + 1e-9), (pt / R_E)[None, :], c.PROTON_MASS,
                       c.ELEMENTARY_CHARGE, 64, 40000, 30.0, 0.02, None, 0.0)
    return res.statuses[0]


def test_dipole_field_values():
    d = DipoleField.along_z(8.0e22)
    assert np.linalg.norm(d.B([R_E, 0, 0])) == pytest.approx(3.09e-5, rel=0.01)
    assert np.linalg.norm(d.B([0, 0, R_E])) == pytest.approx(2 * 3.09e-5, rel=0.01)
    assert d.stormer_cutoff_rigidity(R_E, 0.0) * 0.299792458 == pytest.approx(14.8, abs=0.3)   # GV


@pytest.mark.parametrize("lat_deg", [0.0, 30.0, 60.0])
def test_vertical_cutoff_matches_stormer(earth, lat_deg):
    # The Stormer cone is a strict lower bound on the cutoff: below it nothing is
    # allowed.  Above it a penumbra of Earth-shadowed directions may remain, so the
    # upper check uses a margin.
    d, reg = earth
    lat = np.radians(lat_deg)
    Rc = d.stormer_cutoff_rigidity(R_E, lat)
    assert _vertical_status(d, reg, lat, 0.93 * Rc) != "escaped"
    assert _vertical_status(d, reg, lat, 1.4 * Rc) == "escaped"
    if lat_deg == 0.0:
        assert _vertical_status(d, reg, lat, 1.07 * Rc) == "escaped"     # no penumbra at the equator, vertical


def test_zero_field_everything_allowed():
    reg = SphericalRegion((0, 0, 0), 1.0)
    res = stormer.transmission(UniformField((0, 0, 0)), reg, 1.0, n_samples=200)
    assert res.allowed == 200 and res.transmission == 1.0 and res.trapped == 0


def test_direction_map_matches_stormer_cone(earth):
    d, reg = earth
    Rc = d.stormer_cutoff_rigidity(R_E, 0.0)
    R0 = 2.0 * Rc                                   # cone covers part of the sky: structure to compare
    dm = stormer.direction_map(d, reg, [R_E, 0, 0], R0, n_zenith=9, n_azimuth=12)
    Z, A = np.meshgrid(np.radians(dm.zenith_deg), np.radians(dm.azimuth_deg), indexing="ij")
    pred = R0 > d.stormer_cutoff_rigidity(R_E, 0.0, Z, A + stormer.STORMER_AZIMUTH_OFFSET)
    # strict: never allowed where the Stormer cone forbids
    assert np.sum(dm.allowed & ~pred) == 0
    # penumbra (Stormer allows, Earth shadow forbids) exists but is a minority, all re-entries
    pen = ~dm.allowed & pred
    assert 0 < np.mean(pen) < 0.2
    assert set(dm.statuses[pen]) == {"hit"}
    assert dm.allowed.any() and (~dm.allowed).any()
    # east-west effect, mirrored: moment +z -> field -z at the equator -> positive particles
    # favoured from the EAST (azimuth 0), disfavoured from the west (azimuth 180)
    per_az = dm.allowed.sum(axis=0)
    i_e, i_w = np.argmin(np.abs(dm.azimuth_deg - 0)), np.argmin(np.abs(dm.azimuth_deg - 180))
    assert per_az[i_e] > per_az[i_w]


def test_rigidity_energy_roundtrip():
    R = stormer.rigidity_from_kinetic_energy(10.0, c.PROTON_MASS, c.ELEMENTARY_CHARGE)
    assert R == pytest.approx(0.4582, abs=1e-3)
    assert stormer.kinetic_energy_from_rigidity(R, c.PROTON_MASS, c.ELEMENTARY_CHARGE) == pytest.approx(10.0, rel=1e-10)


def test_topology_builders():
    tor = toroidal_ring(8, 2.5, 1.0, 1e5, n_segments=60, wire_radius=0.05)
    assert len(tor.fields) == 8
    b = tor.B([2.5, 0.0, 0.0])
    assert abs(b[1]) > 100 * (abs(b[0]) + abs(b[2]))                  # azimuthal field inside the torus
    assert np.linalg.norm(tor.B([0, 0, 0])) < 1e-6 * abs(b[1])         # ~no field at the centre
    # rotational symmetry by 2 pi / 8
    th = 2 * np.pi / 8
    rot = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    p = np.array([1.8, 0.4, 0.3])
    np.testing.assert_allclose(tor.B(rot @ p), rot @ tor.B(p), atol=1e-12)
    cap = capped_toroid(8, 2.5, 1.0, 1e5, cap_radius=1.5, cap_distance=1.5, cap_current=5e4, n_segments=60, wire_radius=0.05)
    assert len(cap.fields) == 10
    assert stormer._total_dipole_moment(cap) == pytest.approx(2 * 5e4 * np.pi * 1.5**2, rel=1e-9)
    with pytest.raises(ValueError):
        toroidal_ring(1, 2.0, 1.0, 1.0)


def test_pure_dipole_transmission_bounded_by_stormer_cone():
    # loop-sized dipole around a 1 m sphere: the cone gives an upper bound on the
    # allowed fraction; the solver must sit at or below it (penumbra), not above
    m = 1.55e7 * np.pi * 4.0
    d = DipoleField.along_z(m)
    reg = SphericalRegion((0, 0, 0), 1.0)
    rng = np.random.default_rng(1)
    n = 100000
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    lat = np.arcsin(u[:, 2]); zen = np.arccos(np.sqrt(rng.random(n))); az = 2 * np.pi * rng.random(n)
    for R in (0.1, 1.0):
        bound = np.mean(R > d.stormer_cutoff_rigidity(1.0, lat, zen, az))
        res = stormer.transmission(d, reg, R, n_samples=300, seed=0, max_steps=20000)
        assert res.transmission <= bound + 0.03
        assert res.transmission > 0.5 * bound


def test_transparent_conductor_is_an_upper_bound():
    from simulation.magnetic_field import toroidal_ring
    tor = toroidal_ring(8, 2.5, 1.0, 2.6e6, n_segments=90, wire_radius=0.1)
    reg = SphericalRegion((0, 0, 0), 1.0)
    a = stormer.transmission(tor, reg, 1.0, n_samples=200, conductor_mode="absorb", max_steps=20000)
    t = stormer.transmission(tor, reg, 1.0, n_samples=200, conductor_mode="transparent", max_steps=20000)
    assert a.forbidden_coil > 0 and t.forbidden_coil == 0
    assert t.transmission >= a.transmission
    # every sample absorbed in the coil can only become allowed or forbidden-by-other-means
    assert t.allowed - a.allowed <= a.forbidden_coil + a.trapped + 2
    with pytest.raises(ValueError):
        stormer.transmission(tor, reg, 1.0, n_samples=10, conductor_mode="ghost")
