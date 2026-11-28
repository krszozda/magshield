import numpy as np
import pytest

from simulation import secondaries as sec


def test_view_fraction_limits():
    assert sec.view_fraction(1.0, 1.0) == pytest.approx(0.5)
    d = 100.0
    assert sec.view_fraction(d, 1.0) == pytest.approx(1.0 / (4 * d**2), rel=1e-3)
    assert np.all(np.diff(sec.view_fraction(np.linspace(1.0, 10.0, 20), 1.0)) < 0)


def test_isotropic_shell_factor_is_one():
    assert sec.shell_center_fluence_factor() == 1.0


def test_thick_target_yields_reproduce_independent_anchors():
    # Wallace & Sondhaus 1962, Al: 450/600/850 MeV -> 1.3/2.1/3.3 n/p; Lott et al. 1998, Pb 197 MeV -> 1.45 n/p
    for E, y in ((450, 1.3), (600, 2.1), (850, 3.3)):
        assert float(sec.thick_target_yield(E, "aluminium")) == pytest.approx(y, rel=0.3)
    assert float(sec.thick_target_yield(197, "lead")) == pytest.approx(1.45, rel=0.3)
    # Carpenter 0.1 (A + 20)(E_GeV - 0.12) at 1 GeV: Fe 6.7, Al 4.1, C 2.8 (within the factor-of-two scatter)
    for mat, A in (("iron", 56), ("aluminium", 27), ("carbon", 12)):
        assert float(sec.thick_target_yield(1000, mat)) == pytest.approx(0.1 * (A + 20) * 0.88, rel=0.4)


def test_yield_extrapolation_follows_e_squared_and_pdg_slope():
    y50, y100 = sec.thick_target_yield(50.0, "carbon"), sec.thick_target_yield(100.0, "carbon")
    assert 1.8 < np.log(y100 / y50) / np.log(2.0) < 2.1
    y5, y10 = sec.thick_target_yield(5000.0, "copper"), sec.thick_target_yield(10000.0, "copper")
    assert 0.7 < np.log(y10 / y5) / np.log(2.0) < 1.0


def test_slab_yield_identity_and_limits():
    E = np.array([100.0, 300.0, 1000.0])
    thin = sec.slab_neutron_yield(E, 0.01, "polyethylene")
    assert np.all(thin >= 0) and np.all(thin < 0.01 * sec.thick_target_yield(E, "polyethylene"))
    thick = sec.slab_neutron_yield(E, 1000.0, "polyethylene")          # thicker than any range: whole thick-target yield
    assert np.allclose(thick, sec.thick_target_yield(E, "polyethylene"))
    # monotone in thickness
    ys = [sec.slab_neutron_yield(300.0, t, "aluminium")[0] for t in (1, 3, 10, 30, 100)]
    assert all(b >= a for a, b in zip(ys, ys[1:]))


def test_kurosawa_values_from_literature_table():
    # Fe 400 MeV/n on Cu 11.2 n/ion; C 400 on C 5.5; He 800 on Al 16.8 (derived table, section 2.2)
    assert float(sec.kurosawa_heavy_ion_yield(400, 26, 56, "copper")) == pytest.approx(11.2, rel=0.05)
    assert float(sec.kurosawa_heavy_ion_yield(400, 6, 12, "carbon")) == pytest.approx(5.5, rel=0.05)
    assert float(sec.kurosawa_heavy_ion_yield(800, 2, 4, "aluminium")) == pytest.approx(16.8, rel=0.05)
    lo, hi = sec.ion_neutron_yield_bracket(400, 26, 56, "copper")
    assert lo < hi and hi == pytest.approx(56 * float(sec.thick_target_yield(400, "copper")))


def test_dose_coefficient_table_spans_icrp74_points():
    assert float(sec.dose_coefficient_psv_cm2(2.5)) == pytest.approx(416, rel=0.03)
    assert float(sec.dose_coefficient_psv_cm2(14.8)) == pytest.approx(536, rel=0.1)
