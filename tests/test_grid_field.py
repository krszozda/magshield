import numpy as np
import pytest

from simulation.grid_field import GridField
from simulation.magnetic_field import CircularCurrentLoop, helmholtz_pair, toroidal_ring


def test_grid_matches_exact_away_from_conductor():
    loop = CircularCurrentLoop(2.0, 1e6, n_segments=180, wire_radius=0.1)
    g = GridField(loop, half_extent=4.0, n=65)          # h = 0.125 m
    rng = np.random.default_rng(0)
    pts = rng.uniform(-3.5, 3.5, size=(400, 3))
    far = loop.closest_wire_distance(pts) > 0.5
    pts = pts[far]
    rel = np.linalg.norm(g.B(pts) - loop.B(pts), axis=1) / np.linalg.norm(loop.B(pts), axis=1)
    assert np.median(rel) < 5e-3
    assert np.max(rel) < 5e-2
    # exact at grid nodes
    np.testing.assert_allclose(g.B([0.0, 0.0, 0.0]), loop.B([0.0, 0.0, 0.0]), rtol=1e-12)
    # outside the grid: exact field
    np.testing.assert_allclose(g.B([10.0, 1.0, 2.0]), loop.B([10.0, 1.0, 2.0]), rtol=1e-12)


def test_grid_scaling_and_delegation():
    hp = helmholtz_pair(2.0, 1.0, n_segments=90, wire_radius=0.05)
    g = GridField(hp, half_extent=3.0, n=31)
    g2 = g.scaled(2.5)
    pt = np.array([0.3, -0.2, 0.4])
    np.testing.assert_allclose(g2.B(pt), 2.5 * g.B(pt))
    assert g2.obstacle_distance([2.0, 0.0, 1.0]) == pytest.approx(-0.05)
    assert sum(l.current for l in g2.fields) == pytest.approx(5.0)
    assert g2.values is g.values   # no recomputation


def test_grid_toroid_symmetry():
    tor = toroidal_ring(6, 2.5, 1.0, 1e5, n_segments=60, wire_radius=0.05)
    g = GridField(tor, half_extent=4.0, n=33)
    b_in = g.B([2.5, 0.0, 0.0])
    assert abs(b_in[1]) > 10 * (abs(b_in[0]) + abs(b_in[2]))      # azimuthal inside the torus
    assert np.linalg.norm(g.B([0.0, 0.0, 0.0])) < 1e-3 * abs(b_in[1])
