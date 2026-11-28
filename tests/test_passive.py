"""Passive shelter model: Bethe stopping power and CSDA range against NIST PSTAR, slab
inverse consistency, shell mass, SPE spectra (Band fits) and the skin/BFO weighting."""
import numpy as np
import pytest

from simulation import gcr, passive

# NIST PSTAR (physics.nist.gov, retrieved 2026-11-25): E [MeV], electronic S [MeV cm2/g], CSDA range [g/cm2]
PSTAR = {
    "polyethylene": [(10, 49.23, 0.1132), (30, 20.05, 0.8243), (100, 7.743, 7.242), (300, 3.726, 48.49), (1000, 2.319, 308.3)],
    "water": [(10, 45.64, 0.1230), (30, 18.75, 0.8853), (100, 7.286, 7.718), (300, 3.519, 51.45), (1000, 2.211, 325.4)],
    "aluminium": [(10, 33.75, 0.1705), (30, 14.30, 1.180), (100, 5.676, 10.01), (300, 2.772, 65.72), (1000, 1.749, 412.4)],
}


@pytest.mark.parametrize("material", list(PSTAR))
def test_bethe_against_pstar(material):
    tol = 0.03 if material == "aluminium" else 0.02      # no shell correction: Al at 10 MeV is 1.6 % high in S
    for E, S, R in PSTAR[material]:
        assert passive.electronic_stopping_power(E, material) == pytest.approx(S, rel=tol)
        assert passive.csda_range(E, material) == pytest.approx(R, rel=tol)


def test_range_inverse_and_slab():
    E = np.array([10.0, 50.0, 100.0, 300.0])
    assert passive.energy_from_range(passive.csda_range(E)) == pytest.approx(E, rel=1e-3)
    assert np.all(passive.energy_after_slab(E, 0.0) == pytest.approx(E, rel=1e-6))
    # 10 g/cm2 of polyethylene stops protons below ~120 MeV (PSTAR: R(120 MeV) = 10.0 g/cm2)
    assert passive.energy_from_range(10.0) == pytest.approx(120.0, rel=0.02)
    out = passive.energy_after_slab(E, 10.0)
    assert out[0] == out[1] == out[2] == 0.0 and 0 < out[3] < 300
    # residual range is conserved: R(E_out) = R(E_in) - t
    assert passive.csda_range(out[3]) == pytest.approx(passive.csda_range(300.0) - 10.0, rel=1e-3)


def test_shell_mass_thin_limit():
    thin = passive.shell_mass_kg(10.0, 1.0)                 # 1 g/cm2 = 10 kg/m2 on a 10 m sphere
    assert thin == pytest.approx(4 * np.pi * 100 * 10, rel=2e-3)
    assert passive.shell_mass_kg(1.0, 15.0) > 4 * np.pi * 150   # thick shell: outer radius matters


def test_band_1972_matches_king_at_30_mev():
    # King (1974) fit: N(>30 MeV) = 7.9e9 cm^-2; Tylka-Dietrich Band fit of the same event (GLE 24)
    assert gcr.spe_event_integral_fluence(30.0, "aug1972") == pytest.approx(7.9e9, rel=0.02)
    # October 1989 design-reference sum: N(>30) ~ 4e9, N(>100) ~ 4-5e8 (Shea & Smart compilations)
    assert 3e9 < gcr.spe_event_integral_fluence(30.0, "oct1989") < 5e9
    assert 3e8 < gcr.spe_event_integral_fluence(100.0, "oct1989") < 6e8


def test_band_function_continuity_and_differential():
    j0, g1, g2, r0 = 1.22e9, 0.53, 5.81, 0.162
    R1 = (g2 - g1) * r0
    lo, hi = gcr.band_integral_fluence([R1 * (1 - 1e-7), R1 * (1 + 1e-7)], j0, g1, g2, r0)
    assert lo == pytest.approx(hi, rel=1e-5)
    dlo, dhi = gcr.band_differential_fluence_per_gv([R1 * (1 - 1e-7), R1 * (1 + 1e-7)], j0, g1, g2, r0)
    assert dlo == pytest.approx(dhi, rel=1e-4)              # first derivative continuous too
    E = np.logspace(1, 3, 5000)
    for ev in gcr.SPE_BAND_EVENTS:
        J = gcr.spe_event_differential_fluence(E, ev)
        assert np.all(J > 0)
        n_int = gcr.spe_event_integral_fluence(10.0, ev) - gcr.spe_event_integral_fluence(1000.0, ev)
        assert np.trapezoid(J, E) == pytest.approx(n_int, rel=2e-3)


def test_spe_weighting_accepts_events_and_depth():
    # a sharp magnetic cutoff at 1.0 T m removes protons below 47 MeV: everything at the skin, NOTHING at
    # BFO depth, because 5 g/cm2 of tissue already stops protons below 81 MeV
    Rs, Ts = gcr.step_cutoff_curve(1.0)
    assert gcr.spe_weighted_transmission(Rs, Ts, "oct1989")["dose_weighted_transmission"] < 0.05
    assert gcr.spe_weighted_transmission(Rs, Ts, "oct1989", tissue_depth_g_cm2=5.0)["dose_weighted_transmission"] == pytest.approx(1.0)
    Rs, Ts = gcr.step_cutoff_curve(1.5)                      # 1.5 T m = 103 MeV cutoff
    skin = gcr.spe_weighted_transmission(Rs, Ts, "oct1989")["dose_weighted_transmission"]
    bfo = gcr.spe_weighted_transmission(Rs, Ts, "oct1989", tissue_depth_g_cm2=5.0)["dose_weighted_transmission"]
    assert 0 < skin < bfo < 1
    with pytest.raises(ValueError):
        gcr.spe_weighted_transmission(Rs, Ts, "nosuchevent")


def test_slab_curve_monotone_and_depth_consistent():
    ts = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 15.0, 20.0]
    for depth, mat in ((0.0, "polyethylene"), (5.0, "polyethylene"), (5.0, "aluminium")):
        c = passive.spe_slab_curve("oct1989", ts, mat, depth)
        d = [x["dose_transmission"] for x in c]
        assert d[0] == pytest.approx(1.0)
        assert all(a >= b for a, b in zip(d[:-1], d[1:]))   # thicker never worse (soft spectrum)
        f = [x["fluence_transmission"] for x in c]
        assert all(a >= b for a, b in zip(f[:-1], f[1:]))
    # 5 g/cm2 of water as "slab" with skin weighting == no slab with 5 g/cm2 tissue depth, in fluence terms
    E = np.logspace(1, 3, 2000)
    J = gcr.spe_differential_fluence(E, "oct1989")
    a = passive.slab_transmission(E, J, 5.0, "water", 0.0)
    assert a["cutoff_energy_mev"] == pytest.approx(passive.energy_from_range(5.0, "water"))


def test_mass_for_reduction_interpolation():
    m = [100, 200, 400, 800]
    r = [0.1, 0.5, 0.7, 0.9]
    assert passive.mass_for_reduction(m, r, 0.5) == pytest.approx(200)
    assert 200 < passive.mass_for_reduction(m, r, 0.6) < 400
    assert np.isnan(passive.mass_for_reduction(m, r, 0.95))
