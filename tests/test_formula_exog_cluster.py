"""Exogenous regressors and clusters in `symiv.formula_cf`, `symiv.pcf` and `symiv.lackfit`."""

import numpy as np
import pytest

from symiv import pcf
from symiv.baselines import multi as B
from symiv.criteria import clustered
from symiv.criteria.multi import multi_criterion
from symiv.expressions import parametrize
from symiv.formula_cf import fit_formula
from symiv.lackfit import formula_tests

LAW = "1.0 + 0.8*log(x0) + 0.5*log(x1)"


def draw(n, seed, per=1, dup=False):
    """x0 endogenous, x1 exogenous and its own instrument. `per` > 1: u has a part common to groups of that many rows, as has
    the instrument of x0. `dup`: every observation repeated `per` times."""
    g = np.random.default_rng([9137, seed])
    m = n // per
    common = lambda v, w: np.sqrt(w) * np.repeat(g.standard_normal(m), per) + np.sqrt(1 - w) * v  # noqa: E731
    z, e = g.standard_normal(n), g.standard_normal(n)
    if per > 1:
        z, e = common(z, 0.8), common(e, 0.9)
    v, t1 = g.standard_normal(n), 0.5 * g.standard_normal(n)
    t0 = 0.5 * (0.8 * z + 0.3 * t1 + 0.6 * v)
    X = np.exp(np.column_stack([t0, t1]))
    y = 1.0 + 0.8 * t0 + 0.5 * t1 + 0.3 * v + 0.5 * e
    Z = np.column_stack([z, t1])
    if dup:
        X, y, Z = (np.repeat(a, per, axis=0) for a in (X, y, Z))
        return X, y, Z, np.repeat(np.arange(n), per)
    return X, y, Z, np.repeat(np.arange(m), per)


def estimate(X, y, Z, cluster=None):
    crit = multi_criterion(Z)
    crit = crit if cluster is None else clustered(crit, cluster)
    ctrl = pcf.control(X, crit, exogenous=(1,))
    form = parametrize(LAW, 2)
    fit = pcf.fit_pcf(form, X, y, ctrl)
    return formula_tests(form, fit.theta, X, y, ctrl, crit, B._Basis.fit(np.log(X), 4, 1)(np.log(X))), ctrl, fit


def test_one_control_spline_per_endogenous_regressor():
    X, y, Z, _ = draw(800, 0)
    _, ctrl, _ = estimate(X, y, Z)
    assert ctrl.V.shape[1] == 1 and ctrl.k == B.CF_JV - 1
    with pytest.raises(ValueError):
        pcf.control(X, multi_criterion(Z), exogenous=(0, 1))


def test_singleton_clusters_change_nothing():
    X, y, Z, _ = draw(800, 1)
    a, b = estimate(X, y, Z)[0], estimate(X, y, Z, np.random.default_rng(0).permutation(800))[0]
    assert a.lof_df == b.lof_df and a.J_df == b.J_df
    assert np.allclose([a.lof, a.J], [b.lof, b.J], rtol=1e-8) and np.allclose(a.theta_cov, b.theta_cov, rtol=1e-8)


def test_repeated_rows_in_one_cluster_add_no_information():
    """Each row four times: without clusters the variance of the constants is a quarter of what it is with them."""
    X, y, Z, c = draw(500, 2, per=4, dup=True)
    a, b = estimate(X, y, Z)[0], estimate(X, y, Z, c)[0]
    assert np.allclose(b.theta_cov, 4 * a.theta_cov, rtol=1e-8)


def test_size_with_an_exogenous_regressor_and_clusters():
    r, hit, plain, true = [], [], [], np.asarray(parametrize(LAW, 2).values)
    for i in range(200):
        X, y, Z, c = draw(2000, 100 + i, per=10)
        t, _, fit = estimate(X, y, Z, c)
        r.append(t)
        hit.append(np.abs(fit.theta - true) <= 1.96 * np.sqrt(np.diag(t.theta_cov)))
        plain.append(estimate(X, y, Z)[0].J_p < 0.05)
    assert np.mean([x.lof_p < 0.05 for x in r]) <= 0.10
    assert np.mean([x.J_p < 0.05 for x in r]) <= 0.10 < np.mean(plain)
    assert np.all((np.mean(hit, axis=0) >= 0.90) & (np.mean(hit, axis=0) <= 0.99))  # each of the three constants


def test_the_procedure_with_an_exogenous_regressor_and_clusters():
    X, y, Z, c = draw(2000, 3, per=5)
    r = fit_formula(X, y, Z, seed=1, fronts=[], exogenous=(1,), cluster=c)
    f0 = 1.0 + np.log(X) @ [0.8, 0.5]
    assert np.sqrt(np.mean((r.selected(X) - f0) ** 2)) / f0.std() < 0.1
    assert r.first_step.info["exogenous"] == [1]
    with pytest.raises(ValueError):
        fit_formula(X, y, Z, fronts=[], exogenous=(0, 1))
