import numpy as np
import pytest

from simulation import gcr


def test_spectrum_values_and_modulation():
    # LIS at 1 GeV: 1.9e4 * P^-2.78 / (1 + 0.4866 P^-2.51), P = sqrt(1*(1+1.876)) GV
    P = np.sqrt(1 * (1 + 2 * gcr.E0_GEV))
    assert gcr.lis_proton_flux(1.0) == pytest.approx(1.9e4 * P**-2.78 / (1 + 0.4866 * P**-2.51))
    T = np.logspace(-2, 2, 50)
    assert np.all(gcr.modulated_proton_flux(T, 0.55) < gcr.lis_proton_flux(T))
    assert np.all(gcr.modulated_proton_flux(T, 1.0) < gcr.modulated_proton_flux(T, 0.4))
    assert gcr.modulated_proton_flux(1.0, 0.55) == pytest.approx(950, rel=0.1)   # ~1e3 m^-2 s^-1 sr^-1 GeV^-1 textbook
    assert gcr.rigidity_gv(1.0) == pytest.approx(1.696, abs=1e-3)


def test_weighted_transmission_bounds():
    R = [0.1, 1.0, 10.0]
    assert gcr.flux_weighted_transmission(R, [1, 1, 1])["weighted_transmission"] == pytest.approx(1.0)
    assert gcr.flux_weighted_transmission(R, [0, 0, 0])["weighted_transmission"] == pytest.approx(0.0)
    w = gcr.flux_weighted_transmission(R, [0.0, 0.5, 1.0])
    assert 0.5 < w["weighted_transmission"] < 1.0
    assert 0.3 < w["peak_energy_gev"] < 3.0
    # a cutoff at 1 T m (0.3 GV) removes little of the proton flux; at 10 T m most of it
    low = gcr.flux_weighted_transmission([0.99, 1.01], [0.0, 1.0])["weighted_transmission"]
    high = gcr.flux_weighted_transmission([9.9, 10.1], [0.0, 1.0])["weighted_transmission"]
    assert low > 0.95 and 0.1 < high < 0.5     # computed: 0.996 and 0.31 (phi = 0.55 GV)


def test_species_rigidity_and_let():
    # He at the same T per nucleon has ~2x the rigidity of a proton; Fe ~2.15x
    assert gcr.species_rigidity_tm(1.0, 2, 4) / gcr.species_rigidity_tm(1.0, 1, 1) == pytest.approx(2.0, rel=0.01)
    assert gcr.species_rigidity_tm(1.0, 26, 56) / gcr.species_rigidity_tm(1.0, 1, 1) == pytest.approx(56 / 26, rel=0.01)
    assert gcr.species_rigidity_tm(0.01, 1, 1) == pytest.approx(0.4582, abs=2e-3)          # 10 MeV proton
    # Bethe LET: 10 MeV proton ~4 keV/um (NIST 4.6), minimum ionising ~0.2 keV/um, Fe ~ Z^2 x proton
    assert gcr.let_water_kev_per_um(0.01, 1, 1) == pytest.approx(4.6, rel=0.05)      # NIST PSTAR: 4.57 keV/um
    assert gcr.let_water_kev_per_um(2.0, 1, 1) == pytest.approx(0.22, rel=0.15)
    assert gcr.let_water_kev_per_um(1.0, 26, 56) / gcr.let_water_kev_per_um(1.0, 1, 1) == pytest.approx(26**2, rel=0.05)


def test_icrp60_quality_factor_continuous():
    assert gcr.icrp60_quality_factor(5.0) == 1.0
    assert gcr.icrp60_quality_factor(10.0) == pytest.approx(1.0, abs=0.01)
    assert gcr.icrp60_quality_factor(100.0) == pytest.approx(29.8, abs=0.01)
    assert gcr.icrp60_quality_factor(100.0 + 1e-9) == pytest.approx(30.0, abs=0.01)
    assert gcr.icrp60_quality_factor(400.0) == pytest.approx(15.0)


def test_dose_weighted_transmission():
    R = [0.1, 1.0, 10.0]
    assert gcr.dose_weighted_transmission(R, [1, 1, 1])["weighted_transmission"] == pytest.approx(1.0)
    assert gcr.dose_weighted_transmission(R, [0, 0, 0])["weighted_transmission"] == pytest.approx(0.0)
    d = gcr.dose_weighted_transmission([0.99, 1.01], [0.0, 1.0])
    f = gcr.flux_weighted_transmission([0.99, 1.01], [0.0, 1.0])
    # heavier ions carry more rigidity per nucleon and dominate the dose proxy -> a low cutoff
    # removes an even smaller share of dose than of proton flux
    assert d["weighted_transmission"] >= f["weighted_transmission"] - 0.02
    shares = {s: v["unshielded_share"] for s, v in d["species"].items()}
    assert sum(shares.values()) == pytest.approx(1.0)
    assert shares["Fe"] > shares["H"]                   # Fe is 2e-4 by number but Z^2 = 676 per particle
    d2 = gcr.dose_weighted_transmission([0.99, 1.01], [0.0, 1.0], heavy_ion_scale=2.0)
    assert d2["weighted_transmission"] != d["weighted_transmission"]


def test_spe_spectrum_and_weighting():
    # King 1974: N(>30 MeV) = 7.9e9 cm^-2; integral of the differential from 30 to inf equals that
    E = np.linspace(30, 2000, 200000)
    assert np.trapezoid(gcr.spe_king1972_differential_fluence(E), E) == pytest.approx(7.9e9, rel=1e-3)
    R = [0.1, 1.0, 10.0]
    assert gcr.spe_weighted_transmission(R, [1, 1, 1])["fluence_weighted_transmission"] == pytest.approx(1.0)
    # a cutoff at 1 T m (~ 47 MeV... R=1 T m is 46.7 MeV) removes most of a soft SPE but little GCR
    spe = gcr.spe_weighted_transmission([0.99, 1.01], [0.0, 1.0])
    gcr_f = gcr.flux_weighted_transmission([0.99, 1.01], [0.0, 1.0])["weighted_transmission"]
    assert spe["fluence_weighted_transmission"] < 0.3 < gcr_f
    assert spe["dose_weighted_transmission"] < spe["fluence_weighted_transmission"] + 0.2
    assert 10 < spe["median_energy_mev"] < 60
    exp_r = gcr.spe_weighted_transmission(R, [0.5, 0.5, 0.5], "exp_rigidity", r0_mv=100.0)
    assert exp_r["fluence_weighted_transmission"] == pytest.approx(0.5)
    with pytest.raises(ValueError):
        gcr.spe_weighted_transmission(R, [1, 1, 1], "unknown")


def test_dose_proxy_shares_against_nasa_tp2003():
    # free-space dose-equivalent shares by charge group, NASA/TP-2003-210792 Table 4a (ICRP 60 Q):
    # H 7.8 %, He 3.4 %, Z=3-10 19 %, Z=11-20 35 %, Z=21-28 35 % (Fe 22 %).  Our proxy lacks N, S, Ca,
    # Ni (~15 % of the total) and uses Bethe LET, so agreement within a factor ~1.6 per group is the test.
    g = gcr.dose_proxy_group_shares(phi_gv=0.43)
    ref = gcr.TP2003_FREE_SPACE_SHARES
    for key in ("H", "He", "Z3_10", "Z11_20", "Fe"):
        assert 0.6 < g[key] / ref[key] < 1.7, (key, g[key], ref[key])
    assert g["Fe"] > g["H"] > g["He"]


def test_maarss_crosscheck_is_monotonic_and_in_range():
    rows = gcr.maarss_crosscheck()
    red = [r["proxy_dose_reduction"] for r in rows]
    assert all(b >= a for a, b in zip(red[:-1], red[1:]))
    # sharp cutoff on a free-space thin-target proxy vs HZETRN behind 5.1 g/cm2 Al: same order, same trend
    for r in rows:
        assert abs(r["proxy_dose_reduction"] - r["maarss_reduction"]) < 0.3, r
    assert rows[-1]["proxy_dose_reduction"] > 0.85          # 18 GeV proton cutoff removes almost everything


# --- Badhwar-O'Neill 2020 LIS shapes with force-field modulation (v0.7.0) -------------------------

def test_bon_anchors_reproduce_ams02_at_10_gev_n():
    for Z, (T, J) in gcr.BON_ANCHORS.items():
        assert float(gcr.bon_species_flux(T, Z, gcr.BON_ANCHOR_PHI_GV)) == pytest.approx(J, rel=1e-9)


def test_bon_validation_against_ace_cris_and_ams02():
    """Low-energy heavy ions (the dose carriers) within 30 % at all three ACE/CRIS epochs; He/C/O at
    1 GeV/n within 10 %.  Known misses are asserted as such: protons at 1 GeV come out 20-35 % low and
    iron 1.1-1.6x high (the BON LIS shapes were fitted with a Fokker-Planck transport, see docs)."""
    rows = gcr.bon_validation_table()
    for r in rows:
        if r["element"] == "H":
            assert 0.6 < r["ratio"] < 1.0, r
        elif r["element"] == "Fe":
            assert 0.9 < r["ratio"] < 1.65, r
        elif r["source"].startswith("AMS"):
            assert 0.9 < r["ratio"] < 1.1, r
        else:
            assert 0.7 < r["ratio"] < 1.3, r


def test_bon_epoch_ordering_and_2009_vs_1997_ratio():
    """Mewaldt et al. 2010: C-Fe 20-26 % higher in 2009-10 than in 1997-98 at 70-450 MeV/n."""
    for Z in (6, 8, 26):
        r = gcr.bon_species_flux(0.2, Z, gcr.SOLAR_EPOCHS_PHI_GV["min_2009"]) / gcr.bon_species_flux(0.2, Z, gcr.SOLAR_EPOCHS_PHI_GV["min_1997"])
        assert 1.15 < r < 1.45, (Z, r)
    assert gcr.bon_species_flux(0.2, 8, gcr.SOLAR_EPOCHS_PHI_GV["max_2001"]) < 0.4 * gcr.bon_species_flux(0.2, 8, gcr.SOLAR_EPOCHS_PHI_GV["min_1997"])


def test_dose_weighting_insensitive_to_spectrum_model():
    """A sharp 1 T m cutoff: the proxy transmission with BON2020 (8 or 28 elements) and with the
    abundance-scaled Burger spectrum agree within 0.005 - the conclusions of experiments 7-10 do not
    hinge on the GCR model."""
    R = np.logspace(-2, 1.5, 100)
    T = (R > 1.0).astype(float)
    a = gcr.dose_weighted_transmission(R, T, phi_gv=0.55)["weighted_transmission"]
    b = gcr.dose_weighted_transmission(R, T, phi_gv=0.55, model="bon2020")["weighted_transmission"]
    c = gcr.dose_weighted_transmission(R, T, phi_gv=0.55, model="bon2020", species="all")["weighted_transmission"]
    assert abs(a - b) < 0.005 and abs(a - c) < 0.005
    shares = gcr.dose_weighted_transmission(R, T, phi_gv=0.45, model="bon2020", species="all")["species"]
    assert len(shares) == 28
    assert 0.25 < shares["Fe"]["unshielded_share"] < 0.45           # TP-2003: Fe 22 %, Z 21-28 35 % of free-space H
