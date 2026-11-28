"""Letaw (1983) and the pp table against measured reaction cross sections listed in
docs/literature/nuclear_cross_sections.md section 3 (EXFOR table values; Dietrich points are digitised)."""
import pytest

from simulation import nuclear as nu

MEASURED = [  # (target A, E MeV, sigma mb, tolerance)  tolerance 10 % for 100 MeV-10 GeV table values, 25 % below 100 MeV
    (12.011, 231, 215.2, 0.10), (12.011, 345, 218.8, 0.10), (12.011, 464, 228.5, 0.10), (12.011, 552, 229.2, 0.10),   # Renberg 1972
    (12.011, 3660, 250.0, 0.10),                                                                                       # Bobchenko 1979
    (12.011, 99.1, 245.0, 0.10), (12.011, 141, 222.0, 0.10), (12.011, 180, 211.0, 0.10),                                # Kirkby & Link, Auce 2005
    (12.011, 40.0, 371.0, 0.25), (12.011, 60.8, 310.0, 0.25),                                                           # Menet 1971
    (15.999, 231, 295.0, 0.10), (15.999, 552, 290.0, 0.10),                                                             # Renberg (water - 2H)
    (26.982, 99.7, 430.0, 0.10), (26.982, 234, 400.8, 0.10), (26.982, 348, 401.8, 0.10), (26.982, 554, 424.8, 0.10),    # Kirkby, Renberg
    (55.845, 98.7, 747.0, 0.10), (55.845, 230, 683.0, 0.10), (55.845, 552, 702.0, 0.10),                                # Kirkby, Renberg
    (63.546, 99, 835.0, 0.10), (63.546, 225, 761.0, 0.10), (63.546, 548, 777.0, 0.10),                                  # Kirkby, Renberg
]
DIETRICH = [(12.011, 1101, 274.0), (26.982, 1075, 472.0), (63.546, 1090, 863.0), (12.011, 3508, 272.0), (63.546, 3560, 862.0)]


@pytest.mark.parametrize("A,E,sigma,tol", MEASURED)
def test_letaw_against_exfor_table_values(A, E, sigma, tol):
    assert float(nu.letaw_sigma_inel_mb(E, A)) == pytest.approx(sigma, rel=tol)


@pytest.mark.parametrize("A,E,sigma", DIETRICH)
def test_letaw_against_dietrich_digitised_points(A, E, sigma):
    assert float(nu.letaw_sigma_inel_mb(E, A)) == pytest.approx(sigma, rel=0.12)


def test_pp_inelastic_threshold_and_pdg_values():
    assert float(nu.pp_inelastic_mb(200.0)) == 0.0 and float(nu.pp_inelastic_mb(279.0)) == 0.0
    assert float(nu.pp_inelastic_mb(990.0)) == pytest.approx(23.3)
    assert float(nu.pp_inelastic_mb(50000.0)) == pytest.approx(30.9)      # clamped at the last PDG point


def test_interaction_lengths_against_pdg_table():
    """PDG nuclear interaction lengths (200 GeV/c): CH2 78.5, water 83.3, Al 107.2, Fe 132.1, Cu 137.3 g/cm2;
    our 10 GeV values should sit within 15 % (Letaw's asymptote, pp at its last tabulated value)."""
    for mat, lam in (("polyethylene", 78.5), ("water", 83.3), ("aluminium", 107.2), ("iron", 132.1), ("copper", 137.3)):
        assert float(nu.nuclear_mfp_g_cm2(10_000.0, mat)) == pytest.approx(lam, rel=0.15), mat
