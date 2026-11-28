import numpy as np

import optimize as opt


def test_optimizer_smoke(tmp_path):
    cfg = opt.OptConfig(n_screen=2, n_refine=3, n_samples=20, grid_n=15, grid_half_extent=4.0, n_segments=40,
                        rigidities_tm=(0.3, 3.0))
    res = opt.run(cfg, log=lambda *_: None)
    assert res["n_evaluations"] >= 3
    assert 0 <= res["best"]["objective"] <= res["reference"]["objective"] + 1e-9
    assert res["best"]["feasible"]
    assert res["best"]["peak_field_t"] > 0
    # penalties: a toroid touching the sphere is infeasible, the reference is feasible
    assert opt.geometry_penalty(np.array([2.0, 1.0, 2.0, 1.0]), cfg) > 1.0
    assert opt.geometry_penalty(np.array([2.5, 1.0, 2.0, 1.0]), cfg) == 0.0
