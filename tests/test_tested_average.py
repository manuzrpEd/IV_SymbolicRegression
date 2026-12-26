"""`symiv.tested_average`: the procedure of the paper in one call, against the experiment script of the calibrated study."""

import os
import sys
from pathlib import Path

import numpy as np
import pytest

from symiv.dgp.multi_designs import simulate_design
from symiv.formula_cf import fit_formula
from symiv import tested_average as TA  # by module: pytest would collect a function named tested_average
from test_lackfit import make

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
FRONT = [["1.5*log(x0) + 0.3", "0.3 + 1.5*log(x0) + 0.1*x0", "0.3 + 1.5*log(x0) + 0.1*log(x0)**2"]]


def sample(n=500, index=0):
    return simulate_design(make("1.0 + 2.0*log(x0)", 1), n, index, "base", tag="test-tested-average")


def test_states_weights_and_interval():
    s = sample()
    r = TA.fit_tested_average(s.X, s.y, s.Z, fronts=FRONT, n_boot=19, seed=1)
    assert r.state in ("average", "spline") and (r.k > 0) == (r.state == "average")
    assert len(r.forms) <= 5 and all(f.weight == 0 for f in r.forms if not f.passed)
    if r.k:
        assert abs(sum(f.weight for f in r.forms) - 1) < 1e-12
    assert r.lower.shape == r.estimate.shape and np.all(r.lower <= r.upper) and 0 <= r.fell <= 1
    assert np.all(r.richer_lower <= r.richer_upper) and {"J", "df", "p"} <= set(r.check)
    assert np.allclose(r(s.X[:5]), r._g(s.X[:5])) and r.shape["rows"] > 0.9 * len(s.y)
    assert "control-function check" in r.summary()


def test_a_seed_repeats_the_interval_and_no_resamples_gives_none():
    s = sample()
    fit = fit_formula(s.X, s.y, s.Z, seed=1, fronts=FRONT)
    a, b = (TA.tested_average(fit, s.X, s.y, s.Z, n_boot=9, seed=5) for _ in range(2))
    assert np.array_equal(a.lower, b.lower) and np.array_equal(a.upper, b.upper)
    c = TA.tested_average(fit, s.X, s.y, s.Z, n_boot=0)
    assert c.lower is None and c.fell is None and np.array_equal(c.estimate, a.estimate)


def test_clusters_are_resampled_whole():
    s = sample(300)
    cl = np.arange(len(s.y)) // 6
    r = TA.fit_tested_average(s.X, s.y, s.Z, fronts=FRONT, cluster=cl, n_boot=9, seed=2)
    assert r.defined >= 8 and np.all(np.isfinite(r.estimate))


@pytest.mark.parametrize("s, tr", [("BDP", "wl"), ("SHIW", "quad")])  # SHIW: clustered
def test_equals_the_estimator_and_interval_of_the_calibrated_study(s, tr):
    """D (`G5_u2`) and I (`B5_u2`) of `experiments/phase41.py` on one replication of its design (a trial replication number),
    with 19 resamples. Skipped if the household samples are not in `data/`."""
    sys.path.insert(0, str(EXPERIMENTS))
    try:
        import phase41 as P41

        c = P41.calibration(s, tr, "base")
    except Exception as ex:  # the data of the application are not committed
        pytest.skip(f"the samples of the calibrated study are not available: {str(ex)[:100]}")
    old = dict(P41.SET)
    P41.SET.update(reps=19)
    try:
        va, r = "base", P41.TRIAL_FROM + 7
        X, y, Z = c["cal"].draw(np.random.default_rng(P41.seed(s, tr, va, r, "draw")))
        cl = c["cl"]
        F, errs = P41.make_functional(c["q"], c["inn"]), P41.make_errors(c["f0"], X)
        ws = P41.seed(s, tr, va, r, "work")
        sd = dict(boot=P41.seed(s, tr, va, r, "boot"), pairs=P41.seed(s, tr, va, r, "pairs"))
        base = P41.first_and_library(X, y, Z, cl, ws)
        with np.errstate(all="ignore"):
            fit = fit_formula(X, y, Z, seed=ws, fronts=[], library=base["library"], cluster=cl)
            ref = P41.estimators(X, y, Z, cl, fit, F, errs, sd, True)
            got = TA.tested_average(fit, X, y, Z, F, cluster=cl, n_boot=19, seed=sd["pairs"])
    finally:
        P41.SET.clear()
        P41.SET.update(old)
    d, i, u = ref["est"]["G5_u2"], ref["ci"]["B5_u2"], ref["ci"]["cf_u2"]
    assert got.k == d["k"] and (got.state == "average") == bool(d.get("rep", False))
    assert np.allclose(got.estimate, np.array(d["f"], dtype=float), rtol=1e-10, atol=1e-12)
    assert np.allclose(got.lower, np.array(i["lo"], dtype=float), rtol=1e-10, atol=1e-12)
    assert np.allclose(got.upper, np.array(i["hi"], dtype=float), rtol=1e-10, atol=1e-12)
    assert got.fell == i["fell"] and got.defined == i["defined"]
    assert np.allclose(got.richer_estimate, np.array(ref["est"]["cf_u2"]["f"], dtype=float), rtol=1e-10, atol=1e-12)
    assert np.allclose(got.richer_lower, np.array(u["lo"], dtype=float), rtol=1e-10, atol=1e-12)
    assert abs(got.check["p"] - ref["check"]["p"]) < 1e-12
