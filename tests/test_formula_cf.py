"""The procedure `symiv.formula_cf.fit_formula` without searches and with given fronts."""

import numpy as np
import pytest

from symiv.dgp.multi_designs import simulate_design
from symiv.formula_cf import decide, fit_formula
from symiv.metrics_multi import log_gradient
from test_lackfit import make


def test_listed_law_is_found_and_reported():
    s = simulate_design(make("1.0 + 2.0*log(x0)", 1), 1000, 0, "base", tag="test-formula")
    r = fit_formula(s.X, s.y, s.Z, seed=1, n_searches=0)
    f0 = s.law(s.X)
    assert np.sqrt(np.mean((r.selected(s.X) - f0) ** 2)) / f0.std() < 0.1
    assert r.reported == decide(r.tests.lof_p, r.tests.J_p) and r.candidate.bic == min(c.bic for c in r.candidates)
    assert np.allclose(r(s.X), r.selected(s.X) if r.reported else r.first_step(s.X))


def test_front_formulas_are_candidates_and_a_fit_repeats():
    s = simulate_design(make("2.0*log(x0)*log(x1) + log(x0)", 2), 500, 0, "base", tag="test-formula")
    front = [["1.5*log(x0)*log(x1) + 0.9*log(x0)", "x0"]]
    a = fit_formula(s.X, s.y, s.Z, seed=1, fronts=front)
    b = fit_formula(s.X, s.y, s.Z, seed=1, fronts=a.fronts, library=a.library)
    assert any(c.sources == ("search1",) for c in a.candidates)
    assert a.selected.expr == b.selected.expr and a.tests.lof == b.tests.lof and len(a.candidates) == len(b.candidates)


def test_a_law_outside_the_lists_gives_the_first_step():
    s = simulate_design(make("3.0*exp(-4*(log(x0))**2)", 1), 2000, 0, "base", tag="test-formula")
    r = fit_formula(s.X, s.y, s.Z, seed=1, fronts=[["1.0 + log(x0)"]])
    if not r.reported:
        assert r.formula is None and np.allclose(r(s.X), r.first_step(s.X))


@pytest.mark.parametrize("design", ["base", "skew"])
def test_interval_coverage_with_the_true_form(design):
    """The elasticity of a saturating law at x = 1, the form given: nominal 95%."""
    from symiv import pcf
    from symiv.baselines.multi import fit_control_function
    from symiv.criteria.multi import multi_criterion
    from symiv.expressions import parametrize
    from symiv.formula_cf import FormulaCandidate, FormulaFit
    from symiv.lackfit import formula_tests

    law = "3.0*x0/(1.5 + x0)"
    point = np.array([[1.0]])
    el = lambda g: log_gradient(g, point)[0] / g(point)  # noqa: E731
    hit = []
    for i in range(150):
        s = simulate_design(make(law, 1), 1000, i, design, tag="test-formula")
        crit = multi_criterion(s.Z)
        ctrl = pcf.control(s.X, crit)
        form = parametrize(law, 1)
        fit = pcf.fit_pcf(form, s.X, s.y, ctrl)
        cf = fit_control_function(s.X, s.y, crit, seed=0) if i == 0 else cf  # noqa: F821  (only the tests need the basis)
        t = formula_tests(form, fit.theta, s.X, s.y, ctrl, crit, np.ones((1000, 1)))
        r = FormulaFit(1, 1000, 0, None, FormulaCandidate(law, (), 0, form.n_constants, fit.rss, fit.bic, fit.theta), t, True, None, [], [], [])
        _, lo, hi = r.interval(el)
        hit.append(lo[0] <= el(s.law)[0] <= hi[0])
    assert 0.88 <= np.mean(hit) <= 0.99
