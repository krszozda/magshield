"""Experiment 14 (belts): spectrum handling, dose weighting and the small-radius crossover on a synthetic spectrum."""
import numpy as np
import pytest

from simulation import belts as bl, passive
from simulation.experiments import UniversalCurve
from types import SimpleNamespace


def _integral_spectrum(E0=30.0, J0=1e4):
    E = np.array([2, 5, 10, 20, 30, 50, 70, 100, 150, 200, 300, 400], float)
    return {"label": "synthetic", "energy_mev": E.tolist(), "integral_flux_cm2_s": (J0 * np.exp(-E / E0)).tolist(), "source": "test"}


def test_differential_from_integral_matches_analytic():
    spec = _integral_spectrum()
    E = np.linspace(8, 250, 50)                                           # inside the table (edges of a PCHIP are one-sided)
    J = bl.differential_flux(spec, E)
    assert np.allclose(J, 1e4 / 30.0 * np.exp(-E / 30.0), rtol=0.05)
    spec_d = {"energy_mev": [10, 100], "differential_flux_cm2_s_mev": [1.0, 0.01]}
    assert bl.differential_flux(spec_d, [31.6227766])[0] == pytest.approx(0.1, rel=1e-6)   # log-log interpolation
    assert bl.differential_flux(spec_d, [5.0])[0] == 0.0 and bl.differential_flux(spec_d, [200.0])[0] == 0.0


def _fake_inputs():
    rho = np.logspace(-2, 0.7, 14)
    T = 1 / (1 + (0.5 / rho) ** 3)
    curve = UniversalCurve("sph_toroid_L1_open20", "field_only", rho, T, np.column_stack([T, T]), np.zeros(14), 0.0, None)
    cross = SimpleNamespace(toroid_curves={"sph_toroid_L1_open20": {"curve": curve, "energy_j": 3.47e5, "peak_field_t": 0.585, "bending_power_tm": 0.1386}},
                            base={"sph_toroid_L1_open20": {"thickness_ratio": 1.0, "opening_deg": 20.0}})
    return cross


@pytest.fixture(scope="module")
def result():
    cfg = bl.BeltsConfig(spectra={"synthetic": _integral_spectrum()}, orbits=("synthetic",), designs=("sph_toroid_L1_open20",),
                         al_thicknesses_g_cm2=(0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0), k_grid=tuple(np.logspace(-1, 1.5, 25)), radii_m=(0.5, 1.0, 2.0))
    return bl.run_belts(cross=None, bounds=None, cfg=cfg) if False else bl.run_belts(_fake_inputs(), None, cfg)


def test_passive_monotone_and_zero_thickness_is_zero(result):
    ps = result.passive_series("synthetic")
    assert ps[0]["thickness_g_cm2"] == 0.0 and ps[0]["reduction"] == pytest.approx(0.0, abs=1e-12)
    red = [r["reduction"] for r in ps]
    assert all(b >= a - 1e-9 for a, b in zip(red, red[1:]))
    assert red[-1] > 0.9                                                   # 20 g/cm2 of Al stops protons below ~130 MeV
    assert ps[1]["mass_kg"]["2"] == pytest.approx(passive.shell_mass_kg(2.0, 0.5, "aluminium"))


def test_active_scaling_and_crossover(result):
    ser = result.active_series("synthetic", "sph_toroid_L1_open20")
    red = [r["reduction"] for r in ser]
    assert all(b >= a - 1e-9 for a, b in zip(red, red[1:])) and red[-1] > 0.9
    assert ser[5]["energy_per_metre_j"] == pytest.approx(ser[5]["k"] ** 2 * 3.47e5)
    row = result.crossover_row("synthetic", 0.5, "sph_toroid_L1_open20")
    assert row["reachable"]
    m = row["active_mass_per_metre_kg"]
    assert row["crossover_radius_m"]["best_design_hts"] == pytest.approx(m["best_design_hts"] / row["al_mass_1m_kg"])
    assert row["masses_on_grid_kg"]["2"]["active"]["best_design_hts"] == pytest.approx(2 * m["best_design_hts"])
    assert row["masses_on_grid_kg"]["2"]["peak_field_t"] == pytest.approx(row["peak_field_times_s_t"] / 2)
    # the steep 30 MeV spectrum behind 1 g/cm2 is dominated by ~0.5 T m protons: sub-GJ energies at 1 m
    assert row["energy_per_metre_j"] < 5e8
    orb = result.orbits["synthetic"]
    assert 20 < orb["median_dose_energy_mev"] < 120
    assert orb["dose_equivalent_rate_behind_hull_sv_per_day"] > 0
