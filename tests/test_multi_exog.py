"""Tests of symiv.baselines.multi_exog: the control-function spline with residual splines for the endogenous
regressors only."""

import numpy as np
import pytest

from symiv.baselines.multi import CF_JV, fit_control_function
from symiv.baselines.multi_exog import fit_control_function_exog
from symiv.criteria.multi import multi_criterion
from symiv.dgp.laws import Law
from symiv.dgp.multi import simulate_multi
from symiv.expressions import parametrize

INDEX = 1_990_500  # a trial index


def law(d: int, expr: str) -> Law:
    f = parametrize(expr, d)
    return Law("t", d, f.form, f.params, tuple(float(v) for v in f.values))


@pytest.mark.parametrize("d,expr", [(1, "1.0 + 2.0*log(x0)"), (2, "1.5*x0**0.3*x1**0.5")])
def test_no_exogenous_regressor_gives_the_original_fit(d, expr):
    s = simulate_multi(law(d, expr), 400, INDEX)
    crit = multi_criterion(s.Z)
    a = fit_control_function(s.X, s.y, crit, seed=11)
    b = fit_control_function_exog(s.X, s.y, crit, [], seed=11)
    assert (a.info["J"], a.info["q"], a.info["columns"]) == (b.info["J"], b.info["q"], b.info["columns"])
    assert b.info["v_columns"] == d * (CF_JV - 1)
    assert np.array_equal(a.beta, b.beta)
    X_new = simulate_multi(law(d, expr), 200, INDEX, purpose="fresh").X
    assert np.array_equal(a(s.X), b(s.X)) and np.array_equal(a(X_new), b(X_new))


def exogenous_sample(n: int, seed: int):
    """Two regressors: x0 endogenous, x1 exogenous and itself an instrument (the second column of Z is log x1), with
    a discrete x1 like household size. E[u | X, Z] = 0.6 v: a control function in the first-stage shock of log x0."""
    rng = np.random.default_rng(seed)
    z = rng.standard_normal(n)
    x1 = rng.choice([2.0, 3.0, 4.0, 5.0, 6.0, 7.0], p=[0.15, 0.25, 0.3, 0.18, 0.08, 0.04], size=n)
    v = 0.5 * rng.standard_normal(n)
    x0 = np.exp(0.7 * z - 0.4 * np.log(x1) + v)
    f0 = 0.4 - 0.5 * np.log(x0) + 0.3 * np.log(x1) + 0.1 * np.log(x0) * np.log(x1)
    y = f0 + 0.6 * v + 0.03 * rng.standard_normal(n)
    return np.column_stack([x0, x1]), y, np.column_stack([z, np.log(x1)]), f0


def test_recovers_a_law_with_one_endogenous_and_one_exogenous_regressor():
    X, y, Z, f0 = exogenous_sample(3000, 7)
    crit = multi_criterion(Z)
    T = np.log(X)
    assert np.abs(T[:, 1] - crit.A @ (crit.A.T @ T[:, 1])).max() < 1e-8  # log x1 is in the instrument span: its residual is rounding
    g = fit_control_function_exog(X, y, crit, [1], seed=3)
    assert g.info["exogenous"] == [1] and g.info["v_columns"] == CF_JV - 1
    assert np.sqrt(np.mean((g(X) - f0) ** 2)) / f0.std() < 0.1
    # least squares of y on the same basis in t, without the control function, is biased by the endogeneity of x0
    ols = fit_control_function_exog(X, y, crit, [0, 1], seed=3)
    assert ols.info["v_columns"] == 0
    assert np.sqrt(np.mean((ols(X) - f0) ** 2)) / f0.std() > 0.3


def test_exogenous_indices_are_checked():
    X, y, Z, _ = exogenous_sample(300, 1)
    with pytest.raises(ValueError):
        fit_control_function_exog(X, y, multi_criterion(Z), [2])
