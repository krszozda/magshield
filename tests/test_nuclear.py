"""Structural tests of simulation.nuclear (data comparisons against measured cross sections live in
test_nuclear_data.py once docs/literature/nuclear_cross_sections.md is in place)."""
import numpy as np
import pytest

from simulation import nuclear as nu, passive


def test_letaw_rejects_hydrogen():
    with pytest.raises(ValueError):
        nu.letaw_sigma_inel_mb(100.0, 1)


def test_letaw_high_energy_limit_is_geometric_like():
    # at 10 GeV the low-energy factor is 1 within 1e-6 and sigma grows like A^0.7
    s12, s56 = nu.letaw_sigma_inel_mb(1e4, 12), nu.letaw_sigma_inel_mb(1e4, 56)
    assert abs(s56 / s12 / (56 / 12) ** 0.7 - 1.0) < 0.03


def test_macroscopic_cross_section_additive_and_mfp_range():
    for mat in ("polyethylene", "water", "aluminium", "copper", "iron"):
        mfp = nu.nuclear_mfp_g_cm2(200.0, mat)
        assert 50.0 < mfp < 250.0, (mat, mfp)
    # CH2: carbon only below the pp threshold
    sig = nu.macroscopic_cross_section(200.0, "polyethylene")
    expected = nu.letaw_sigma_inel_mb(200.0, 12.011) * nu.MB_TO_CM2 * nu.N_AVOGADRO / (12.011 + 2 * 1.008)
    assert sig == pytest.approx(expected, rel=1e-9)


def test_survival_is_probability_and_monotone_in_thickness():
    E = np.array([30.0, 100.0, 300.0, 1000.0])
    prev = np.ones(4)
    for t in (0.5, 2.0, 5.0, 10.0, 20.0, 40.0):
        s = nu.survival_through_slab(E, t)
        assert np.all(s <= 1.0 + 1e-12) and np.all(s > 0.0)
        assert np.all(s <= prev + 1e-12)
        prev = s


def test_survival_matches_constant_sigma_for_fast_proton_and_thin_slab():
    # 2 GeV proton loses ~2 % of its energy in 10 g/cm2 of Al: Sigma is constant along the path
    E, t = 2000.0, 10.0
    s = nu.survival_through_slab(E, t, "aluminium")[0]
    assert s == pytest.approx(np.exp(-nu.macroscopic_cross_section(E, "aluminium") * t), rel=2e-3)


def test_stopped_proton_integrates_only_over_its_range():
    # a 60 MeV proton stops after ~3.1 g/cm2 of CH2: survival is the same for any thicker slab
    s10 = nu.survival_through_slab(60.0, 10.0)[0]
    s40 = nu.survival_through_slab(60.0, 40.0)[0]
    assert s10 == pytest.approx(s40, rel=1e-9)
    assert passive.csda_range(60.0) < 10.0


def test_interaction_profile_integrates_to_one_minus_survival():
    E = np.array([150.0, 500.0])
    x, Ex, dpdx = nu.interaction_profile(E, 15.0, "polyethylene", n_steps=400)
    P_int = np.trapezoid(dpdx, x, axis=1)
    assert np.allclose(P_int, 1.0 - nu.survival_through_slab(E, 15.0, n_steps=400), rtol=2e-3)
    assert np.all(np.diff(Ex, axis=1) <= 1e-9)        # energy falls along the path
