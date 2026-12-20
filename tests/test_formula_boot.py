"""The bootstrap intervals of `symiv.formula_boot`."""

import numpy as np

from symiv.dgp.multi_designs import simulate_design
from symiv.formula_boot import ReselectionDraws, distinct_forms, reselection_draws
from symiv.formula_cf import fit_formula
from symiv.metrics_multi import log_gradient
from test_lackfit import make

POINT = np.array([[1.0]])


def slope(g):
    return log_gradient(g, POINT)[0]


def fitted(n=500, index=0):
    s = simulate_design(make("1.0 + 2.0*log(x0)", 1), n, index, "base", tag="test-boot")
    return s, fit_formula(s.X, s.y, s.Z, seed=1, fronts=[["1.5*log(x0) + 0.3", "0.3 + 1.5*log(x0) + 0.1*x0"]])


def test_draws_centre_on_the_estimate_and_agree_with_the_delta_method():
    s, r = fitted()
    d = reselection_draws(r, s.X, s.y, s.Z, slope, reps=99, seed=3)
    est, lo, hi = r.interval(slope)
    assert np.allclose(d.estimate, est) and d.picks.min() >= 0 and len(d.forms) == 5
    assert abs(np.median(d.fixed) - est[0]) < 0.5 * (hi - lo)[0]
    assert 0.6 < d.fixed.std(ddof=1) * 2 * 1.96 / (hi - lo)[0] < 1.6
    same = d.picks == 0
    assert np.array_equal(d.fixed[same], d.reselected[same])


def test_a_seed_repeats_the_draws():
    s, r = fitted()
    a, b = (reselection_draws(r, s.X, s.y, s.Z, slope, reps=5, seed=4) for _ in range(2))
    assert np.array_equal(a.reselected, b.reselected) and np.array_equal(a.picks, b.picks)


def test_distinct_forms_drop_the_same_function():
    s, r = fitted()
    f = distinct_forms(list(r.candidates) + [r.candidate], s.X, float(s.y.std()), top=6)
    v = [form(s.X, th) for _, form, th in f]
    assert f[0][0].expr == r.candidate.expr
    assert all(np.sqrt(np.mean((v[i] - v[j]) ** 2)) > 1e-4 * s.y.std() or abs(f[i][0].rss / f[j][0].rss - 1) > 1e-6 for i in range(len(v)) for j in range(i))


def test_whole_clusters_are_drawn():
    """Every row four times in one cluster: the spread with clusters is about twice the spread without."""
    s, r = fitted(400)
    X, y, Z = (np.repeat(np.asarray(a).reshape(400, -1), 4, axis=0) for a in (s.X, s.y, s.Z))
    q = fit_formula(X, y[:, 0], Z, seed=1, fronts=r.fronts, library=r.library)
    a = reselection_draws(q, X, y[:, 0], Z, slope, reps=99, seed=5)
    b = reselection_draws(q, X, y[:, 0], Z, slope, reps=99, seed=5, cluster=np.repeat(np.arange(400), 4))
    assert 1.5 < b.fixed.std() / a.fixed.std() < 2.7


def test_the_interval_uses_order_statistics_and_needs_defined_draws():
    v = np.arange(1.0, 200.0)[:, None]
    d = ReselectionDraws(np.zeros(1), v, v, np.zeros(199), ["f"])
    assert [float(x[0]) for x in d.interval()] == [5.0, 195.0] and [float(x[0]) for x in d.interval(0.90)] == [10.0, 190.0]
    v = v.copy()
    v[:20] = np.nan
    assert np.isnan(ReselectionDraws(np.zeros(1), v, v, np.zeros(199), ["f"]).interval()[0][0])
