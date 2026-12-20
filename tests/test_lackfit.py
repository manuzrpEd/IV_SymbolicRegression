"""The two tests of `symiv.lackfit`: their size with a true formula, their power, and the role of the estimated first stage."""

import numpy as np
import pytest

from symiv import pcf
from symiv.baselines import multi as B
from symiv.criteria.multi import multi_criterion
from symiv.dgp.laws import Law
from symiv.dgp.multi_designs import simulate_design
from symiv.expressions import parametrize
from symiv.lackfit import formula_tests


def make(expr: str, d: int) -> Law:
    f = parametrize(expr, d)
    return Law("t", d, f.form, f.params, tuple(f.values))


def one(law: str, formula: str, d: int, n: int, index: int, design: str = "base", J: int = 4, q: int = 1):
    """The test with the basis (J, q) held fixed, so that the choice of the basis plays no part."""
    s = simulate_design(make(law, d), n, index, design, tag="test-lackfit")
    crit = multi_criterion(s.Z)
    ctrl = pcf.control(s.X, crit)
    T = np.log(B.as_2d(s.X))
    basis = B._Basis.fit(T, J, q if d > 1 else 0)(T)
    form = parametrize(formula, d)
    fit = pcf.fit_pcf(form, s.X, s.y, ctrl)
    return formula_tests(form, fit.theta, s.X, s.y, ctrl, crit, basis)


def test_size_with_the_true_formula():
    r = [one("1.3 + 0.8*log(x0) + 0.5*log(x1)", "1.1 + 0.9*log(x0) + 0.4*log(x1)", 2, 1000, i) for i in range(200)]
    assert np.mean([x.lof_p < 0.05 for x in r]) <= 0.09
    assert np.mean([x.naive_p < 0.05 for x in r]) > np.mean([x.lof_p < 0.05 for x in r])
    assert 0.01 <= np.mean([x.J_p < 0.05 for x in r]) <= 0.10
    assert {x.J_df for x in r} == {15}  # K = 16 moments, one of them the constant
    assert {x.lof_df for x in r} == {1 + 2 * 3 + 1 - 3}


def test_power_against_a_wrong_formula():
    r = [one("2*log(x0)*log(x1) + log(x0)", "1.1 + 0.9*log(x0) + 0.4*log(x1)", 2, 1000, i) for i in range(20)]
    assert all(x.lof_p < 0.01 for x in r)


def test_size_without_an_intercept():
    """2 x^0.6: the constant is not in the span of the derivatives, so the centring of the controls matters."""
    r = [one("2.0*x0**0.6", "2.0*x0**0.6", 1, 1000, i) for i in range(200)]
    assert np.mean([x.lof_p < 0.05 for x in r]) <= 0.10
    assert np.mean([x.J_p < 0.05 for x in r]) <= 0.10


def test_size_in_the_skewed_design():
    r = [one("1.3 + 0.8*log(x0)", "1.1 + 0.9*log(x0)", 1, 1000, i, "skew") for i in range(200)]
    assert np.mean([x.lof_p < 0.05 for x in r]) <= 0.10


def test_no_direction_left():
    """A formula that contains the basis (linear in log x with J = 1) leaves nothing to test."""
    r = one("1.3 + 0.8*log(x0)", "1.1 + 0.9*log(x0)", 1, 500, 0, J=1)
    assert (r.lof_df, r.lof, r.lof_p) == (0, 0.0, 1.0)


@pytest.mark.parametrize("d", [1, 2])
def test_invariant_to_the_parametrisation(d):
    law = "1.3 + 0.8*log(x0)" + (" + 0.5*log(x1)" if d == 2 else "")
    a = one(law, law, d, 500, 1)
    s = simulate_design(make(law, d), 500, 1, "base", tag="test-lackfit")
    crit = multi_criterion(s.Z)
    ctrl = pcf.control(s.X, crit)
    T = np.log(B.as_2d(s.X))
    basis = B._Basis.fit(T, 4, 1 if d > 1 else 0)(T)
    rot = basis @ np.random.default_rng(0).standard_normal((basis.shape[1], basis.shape[1]))
    form = parametrize(law, d)
    b = formula_tests(form, pcf.fit_pcf(form, s.X, s.y, ctrl).theta, s.X, s.y, ctrl, crit, rot)
    assert a.lof_df == b.lof_df and abs(a.lof - b.lof) < 1e-6 * max(1.0, a.lof) and a.J == b.J
