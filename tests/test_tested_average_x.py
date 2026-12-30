"""`symiv.tested_average_x`: the procedure of the paper in one call with exogenous regressors, against the experiment
script of the study with two regressors and against `symiv.tested_average`."""

import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from symiv import tested_average as TA  # by module: pytest would collect a function named tested_average
from symiv import tested_average_x as TAX
from symiv.dgp.multi_designs import simulate_design
from symiv.formula_cf import fit_formula
from test_formula_exog_cluster import draw  # x0 endogenous, x1 exogenous and its own instrument; law: additive in the logs
from test_lackfit import make

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
EXO = (1,)
N, REPS = 400, 9


@pytest.fixture(scope="module")
def fitted():
    X, y, Z, _ = draw(N, 3)
    with np.errstate(all="ignore"):
        return X, y, Z, fit_formula(X, y, Z, seed=11, fronts=[], exogenous=EXO)


def test_states_weights_interval_and_one_call(fitted):
    X, y, Z, fit = fitted
    r = TAX.tested_average_x(fit, X, y, Z, exogenous=EXO, n_boot=REPS, seed=5)
    assert r.exogenous == EXO and r.state in ("average", "spline") and (r.k > 0) == (r.state == "average")
    assert len(r.forms) <= 5 and all(f.weight == 0 for f in r.forms if not f.passed)
    if r.k:
        assert abs(sum(f.weight for f in r.forms) - 1) < 1e-12
    assert r.estimate.shape == (3,) and r.lower.shape == (3,) and np.all(r.lower <= r.upper) and 0 <= r.fell <= 1  # value, two derivatives
    assert np.all(r.richer_lower <= r.richer_upper) and np.all(r.spline_lower <= r.spline_upper) and {"J", "df", "p"} <= set(r.check)
    assert r.defined >= REPS - 1 and r.instrument_r2[1] > 0.99 and r.shape["rows"] > 0.9 * N
    assert np.allclose(r(X[:5]), r._g(X[:5])) and "exogenous regressors: x1" in r.summary()
    again = TAX.tested_average_x(fit, X, y, Z, exogenous=EXO, n_boot=REPS, seed=5)
    assert np.array_equal(r.lower, again.lower) and np.array_equal(r.upper, again.upper)
    none = TAX.tested_average_x(fit, X, y, Z, exogenous=EXO, n_boot=0)
    assert none.lower is None and none.fell is None and none.spline_lower is None and np.array_equal(none.estimate, r.estimate)
    one = TAX.fit_tested_average_x(X, y, Z, exogenous=[1], n_boot=0, seed=11)  # no search by default: the lists alone
    assert one.fit.fronts == [] and np.array_equal(one.estimate, r.estimate) and [f.expr for f in one.forms] == [f.expr for f in r.forms]


def test_falls_back_on_the_spline_when_no_form_passes(fitted):
    """A level above one: no p-value reaches it, so no form passes in the sample or in any resample."""
    X, y, Z, fit = fitted
    r = TAX.tested_average_x(fit, X, y, Z, exogenous=EXO, n_boot=REPS, seed=5, alpha=1.01)
    assert r.state == "spline" and r.k == 0 and all(f.weight == 0 and not f.passed for f in r.forms) and r.fell == 1.0
    assert np.array_equal(r.estimate, r.spline_estimate) and np.allclose(r(X[:7]), r.spline(X[:7]))
    assert np.array_equal(r.lower, r.spline_lower) and np.array_equal(r.upper, r.spline_upper)  # every draw is the spline of the resample
    assert "first-step spline" in r.summary()


def test_no_exogenous_regressor_is_the_module_with_all_endogenous():
    s = simulate_design(make("1.0 + 2.0*log(x0)", 1), 400, 0, "base", tag="test-tested-average")
    front = [["1.5*log(x0) + 0.3", "0.3 + 1.5*log(x0) + 0.1*x0"]]
    a = TA.fit_tested_average(s.X, s.y, s.Z, fronts=front, n_boot=REPS, seed=1)
    b = TAX.fit_tested_average_x(s.X, s.y, s.Z, fronts=front, n_boot=REPS, seed=1)
    assert b.exogenous == () and a.state == b.state and a.k == b.k and a.fell == b.fell and a.defined == b.defined
    for u, v in ((a.estimate, b.estimate), (a.lower, b.lower), (a.upper, b.upper), (a.richer_lower, b.richer_lower), (a.richer_upper, b.richer_upper)):
        assert np.array_equal(u, v)


def test_inputs_are_checked(fitted):
    X, y, Z, fit = fitted
    with pytest.raises(ValueError, match="leave one endogenous"):
        TAX.fit_tested_average_x(X, y, Z, exogenous=(0, 1), n_boot=0)
    with pytest.raises(ValueError, match="positive"):
        TAX.fit_tested_average_x(np.column_stack([X[:, 0], X[:, 1] - X[:, 1].max()]), y, Z, exogenous=EXO, n_boot=0)
    with pytest.raises(ValueError, match="was computed with exogenous"):
        TAX.tested_average_x(fit, X, y, Z, exogenous=(), n_boot=0)
    with np.errstate(all="ignore"):
        lone = fit_formula(X, y, Z[:, [0]], seed=11, fronts=[], library=fit.library, exogenous=EXO)
    with pytest.warns(UserWarning, match="declared exogenous must be among the columns of Z"):
        TAX.tested_average_x(lone, X, y, Z[:, [0]], exogenous=EXO, n_boot=0)  # x1 is not among the instruments


@pytest.mark.parametrize("per", [1, 4])  # 4: clusters of four rows, resampled whole
def test_equals_the_estimator_and_interval_of_the_study_with_two_regressors(per):
    """D (`G5_u2`) and I (`B5_u2`) of `estimators` in `experiments/phase42.py` (regressors exogenous as that script passes them)
    on a simulated sample with one endogenous and one exogenous regressor, 9 resamples. No data file is read."""
    sys.path.insert(0, str(EXPERIMENTS))
    try:
        import phase42 as P42
    except Exception as ex:  # the experiment scripts are not part of the installed package
        pytest.skip(f"the experiment script cannot be imported: {str(ex)[:100]}")
    X, y, Z, cl = draw(N, 3 + per, per)
    cl = None if per == 1 else cl
    F = TA.default_functional(X)
    nothing = lambda g: dict(error=None, elast_rms=None, size_rms=None)  # noqa: E731  (no truth is scored here)
    ws, sd = 2024, dict(work=2024, pairs=77)
    old = dict(P42.SET)
    P42.SET.update(reps=REPS)
    try:
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            base = P42.first_and_library(X, y, Z, cl, ws, EXO)
            fit = fit_formula(X, y, Z, seed=ws, fronts=[], library=base["library"], exogenous=EXO, cluster=cl)
            ref = P42.estimators(X, y, Z, cl, fit, F, nothing, sd, True, EXO, lite=True)
            got = TAX.tested_average_x(fit, X, y, Z, F, exogenous=EXO, cluster=cl, n_boot=REPS, seed=sd["pairs"])
            one = TAX.fit_tested_average_x(X, y, Z, F, exogenous=EXO, cluster=cl, n_boot=REPS, seed=ws, boot_seed=sd["pairs"])  # its own library
    finally:
        P42.SET.clear()
        P42.SET.update(old)
    arr = lambda v: np.array(v, dtype=float)  # noqa: E731
    d, i, u, h = ref["est"]["G5_u2"], ref["ci"]["B5_u2"], ref["ci"]["cf_u2"], ref["ci"]["cf_held"]
    for r in (got, one):
        assert r.k == d["k"] and (r.state == "average") == bool(d.get("rep", False))
        assert [f.expr for f in r.forms if f.passed] == d["forms"]
        assert np.allclose(r.estimate, arr(d["f"]), rtol=1e-10, atol=1e-12)
        assert np.allclose(r.lower, arr(i["lo"]), rtol=1e-10, atol=1e-12) and np.allclose(r.upper, arr(i["hi"]), rtol=1e-10, atol=1e-12)
        assert r.fell == i["fell"] and r.defined == i["defined"]
        assert np.allclose(r.richer_estimate, arr(ref["est"]["cf_u2"]["f"]), rtol=1e-10, atol=1e-12)
        assert np.allclose(r.richer_lower, arr(u["lo"]), rtol=1e-10, atol=1e-12) and np.allclose(r.richer_upper, arr(u["hi"]), rtol=1e-10, atol=1e-12)
        assert np.allclose(r.spline_estimate, arr(ref["est"]["cf"]["f"]), rtol=1e-10, atol=1e-12)
        assert np.allclose(r.spline_lower, arr(h["lo"]), rtol=1e-10, atol=1e-12) and np.allclose(r.spline_upper, arr(h["hi"]), rtol=1e-10, atol=1e-12)
        assert abs(r.check["p"] - ref["check"]["p"]) < 1e-12 and list(r.tuning) == ref["tuning"]


@pytest.mark.julia
def test_deterministic_searches_repeat_their_fronts():
    X, y, Z, _ = draw(N, 3)
    a, b = (TAX.search_fronts_x(X, y, Z, exogenous=EXO, seed=4, n_searches=1) for _ in range(2))
    assert len(a) == 1 and len(a[0]) > 0 and a == b
    r = TAX.fit_tested_average_x(X, y, Z, exogenous=EXO, fronts=a, n_boot=0, seed=4)
    assert r.fit.fronts == a and any("search1" in c.sources for c in r.fit.candidates)
