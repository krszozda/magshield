import numpy as np

from simulation import material_response as mr


def _small_cfg():
    return mr.MaterialResponseConfig(events=("oct1989",), thicknesses_g_cm2=(1.0, 5.0, 10.0, 20.0), habitat_radii_m=(1.0,),
                                     e_grid=np.logspace(1, 3, 600))


def test_material_response_structure_and_signs():
    res = mr.run_material_response(_small_cfg())
    for p in res.dose_depth:
        if p.thickness_g_cm2 > 0:
            assert p.primary_nuclear_sv <= p.primary_sv                     # removal only lowers the primary dose
            for En, v in p.secondary_sv.items():
                assert v >= 0.0 and p.total_sv(En) >= p.primary_nuclear_sv
    ser = res.series("oct1989", "polyethylene", 5.0)
    prim = [p.primary_sv for p in ser]
    assert all(b < a for a, b in zip(prim, prim[1:]))                       # monotone with thickness
    kinds = {r["kind"] for r in res.benchmarks}
    assert kinds == {"slab_level", "phantom_shape"} or kinds == {"phantom_shape"}   # king1972 slab rows need that event


def test_nuclear_physics_barely_moves_the_50_percent_cost():
    res = mr.run_material_response(_small_cfg())
    row = next(r for r in res.passive_cost if r["material"] == "polyethylene" and r["target_reduction"] == 0.5)
    assert abs(row["mass_nuclear_kg"] / row["mass_primary_kg"] - 1.0) < 0.1
    for En in (2.0, 20.0):
        assert abs(row[f"mass_total_{En:g}MeV_kg"] / row["mass_primary_kg"] - 1.0) < 0.1


def test_benchmark_shapes_bracketed_up_to_20_g_cm2():
    """Within 1-20 g/cm2 the OLTARIS/BRYNTRN depth dependence (relative to 5 g/cm2) lies between the
    primary+nuclear curve and the primary+nuclear+neutron curve, or within 25 % of either."""
    cfg = mr.MaterialResponseConfig(events=("oct1989", "king1972"), thicknesses_g_cm2=(1.0, 5.0, 10.0, 20.0), habitat_radii_m=(1.0,),
                                    e_grid=np.logspace(1, 3, 800))
    res = mr.run_material_response(cfg)
    for r in res.benchmarks:
        if r["kind"] != "phantom_shape":
            continue
        for t, b, lo, hi in zip(r["thickness_g_cm2"], r["bench_rel_to_5"], r["model_nuclear_rel_to_5"], r["model_total_rel_to_5"][20.0]):
            if t > 20.0:
                continue
            low, high = min(lo, hi), max(lo, hi)
            assert 0.75 * low <= b <= 1.25 * high, (r["event"], r["material"], t, b, lo, hi)
