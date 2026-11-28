"""Biot-Savart loop vs. closed-form references; uniform field; superposition."""

import numpy as np
import pytest

from simulation.constants import VACUUM_PERMEABILITY as MU0
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField, UniformField

R, I = 1.0, 1000.0


@pytest.fixture
def loop():
    # tiny wire radius so regularisation does not mask discretisation error
    return CircularCurrentLoop(R, I, n_segments=360, wire_radius=1e-9)


def test_uniform_field_values_and_shapes():
    f = UniformField.along_z(0.3)
    np.testing.assert_allclose(f.B([1.0, 2.0, 3.0]), [0, 0, 0.3])
    out = f.B(np.random.default_rng(0).normal(size=(7, 3)))
    assert out.shape == (7, 3)
    np.testing.assert_allclose(out[:, 2], 0.3)
    assert f.E([0, 0, 0]).shape == (3,) and np.all(f.E([0, 0, 0]) == 0)


def test_loop_centre_and_on_axis(loop):
    np.testing.assert_allclose(loop.B([0, 0, 0]), [0, 0, MU0 * I / (2 * R)], rtol=1e-10, atol=1e-20)
    for z in [0.1, 0.5, 1.0, 3.0]:
        exact = MU0 * I * R**2 / (2 * (R**2 + z**2) ** 1.5)
        b = loop.B([0, 0, z])
        assert b[2] == pytest.approx(exact, rel=1e-10)
        assert abs(b[0]) < 1e-12 * exact and abs(b[1]) < 1e-12 * exact


def test_loop_off_axis_matches_elliptic_solution(loop):
    rng = np.random.default_rng(1)
    pts = rng.uniform(-2.5, 2.5, size=(200, 3))
    d = loop.closest_wire_distance(pts)
    pts = pts[d > 0.1 * R]                    # stay > 0.1 R from the wire
    num, ana = loop.B(pts), loop.analytical_field(pts)
    rel = np.linalg.norm(num - ana, axis=1) / np.linalg.norm(ana, axis=1)
    assert np.max(rel) < 1e-8


def test_loop_near_wire_accuracy_degrades_gracefully(loop):
    # error ~ exp(-N d/R): at 2% of R from the wire 360 segments give ~1e-2,
    # 1440 segments recover ~1e-11 (documented rule of thumb N >~ 25 R/d)
    pt = np.array([R + 0.02 * R, 0.0, 0.0])
    ref = loop.analytical_field(pt)
    rel360 = np.linalg.norm(loop.B(pt) - ref) / np.linalg.norm(ref)
    fine = CircularCurrentLoop(R, I, n_segments=1440, wire_radius=1e-9)
    rel1440 = np.linalg.norm(fine.B(pt) - ref) / np.linalg.norm(ref)
    assert rel360 < 2e-2
    assert rel1440 < 1e-9


def test_loop_segment_convergence():
    pt = np.array([0.6, 0.3, 0.4])
    ref = CircularCurrentLoop(R, I, n_segments=16, wire_radius=1e-9).analytical_field(pt)
    errs = [np.linalg.norm(CircularCurrentLoop(R, I, n_segments=n, wire_radius=1e-9).B(pt) - ref) / np.linalg.norm(ref)
            for n in (16, 32, 64, 128)]
    assert all(a > b for a, b in zip(errs[:-1], errs[1:]))   # monotone decrease
    assert errs[-1] < 1e-9                                      # exponential convergence


def test_loop_far_field_is_dipole(loop):
    pts = 40.0 * R * np.array([[0, 0, 1.0], [1.0, 0, 0], [0.6, 0.0, 0.8], [0.3, 0.5, -0.8]])
    num, dip = loop.B(pts), loop.dipole_field(pts)
    rel = np.linalg.norm(num - dip, axis=1) / np.linalg.norm(dip, axis=1)
    assert np.max(rel) < 2e-3        # O((R/r)^2) ~ 6e-4 correction expected


def test_loop_symmetries_and_sign(loop):
    up, down = loop.B([0.4, 0.2, 0.7]), loop.B([0.4, 0.2, -0.7])
    assert up[2] == pytest.approx(down[2], rel=1e-10)               # B_z even in z
    assert up[0] == pytest.approx(-down[0], rel=1e-10)              # B_rho odd in z
    rev = CircularCurrentLoop(R, -I, n_segments=360, wire_radius=1e-9)
    np.testing.assert_allclose(rev.B([0.4, 0.2, 0.7]), -up, rtol=1e-12)


def test_loop_divergence_free(loop):
    h = 1e-4
    r0 = np.array([0.5, 0.2, 0.3])
    div = 0.0
    for k in range(3):
        e = np.zeros(3)
        e[k] = h
        div += (loop.B(r0 + e)[k] - loop.B(r0 - e)[k]) / (2 * h)
    assert abs(div) < 1e-6 * np.linalg.norm(loop.B(r0)) / R


def test_loop_arbitrary_centre_and_normal():
    centre = np.array([1.0, -2.0, 0.5])
    normal = np.array([1.0, 1.0, 0.0]) / np.sqrt(2)
    tilted = CircularCurrentLoop(R, I, center=centre, normal=normal, n_segments=360, wire_radius=1e-9)
    ref = CircularCurrentLoop(R, I, n_segments=360, wire_radius=1e-9)
    # field along the tilted axis equals the on-axis formula, pointing along the normal
    b = tilted.B(centre + 0.7 * normal)
    np.testing.assert_allclose(b, ref.on_axis_field(0.7) * normal, rtol=1e-10, atol=1e-18)
    # general point: numeric and analytic agree in the tilted frame too
    pt = centre + np.array([0.3, -0.4, 0.9])
    np.testing.assert_allclose(tilted.B(pt), tilted.analytical_field(pt), rtol=1e-8)


def test_conductor_clamp_and_obstacle_distance():
    thick = CircularCurrentLoop(R, I, n_segments=360, wire_radius=0.05)
    b = thick.B([R, 0.0, 0.0])
    assert np.all(np.isfinite(b))
    # outside the conductor the thin-wire field is exact (Ampere): no smoothing applied
    pt = np.array([0.5, 0.1, 0.2])
    rel = np.linalg.norm(thick.B(pt) - thick.analytical_field(pt)) / np.linalg.norm(thick.analytical_field(pt))
    assert rel < 1e-10
    assert thick.obstacle_distance([R + 0.1, 0.0, 0.0]) == pytest.approx(0.05)
    assert thick.obstacle_distance([R, 0.0, 0.0]) == pytest.approx(-0.05)
    assert np.isinf(UniformField().obstacle_distance([0, 0, 0]))
    assert (thick + UniformField()).obstacle_distance([R + 0.1, 0.0, 0.0]) == pytest.approx(0.05)


def test_superposition():
    u = UniformField.along_z(0.1)
    loop = CircularCurrentLoop(R, I)
    s = u + loop
    assert isinstance(s, SuperposedField)
    pt = np.array([0.2, 0.3, 0.4])
    np.testing.assert_allclose(s.B(pt), u.B(pt) + loop.B(pt))
    two_loops = SuperposedField([loop, loop])
    np.testing.assert_allclose(two_loops.B(pt), 2 * loop.B(pt))


def test_invalid_parameters():
    with pytest.raises(ValueError):
        CircularCurrentLoop(-1.0, 1.0)
    with pytest.raises(ValueError):
        CircularCurrentLoop(1.0, 1.0, n_segments=4)
    with pytest.raises(ValueError):
        UniformField().B([[1, 2], [3, 4]])
