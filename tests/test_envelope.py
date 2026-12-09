import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from symiv.criteria import gmm_criterion
from symiv.dgp import simulate
from symiv.envelope import (accepted_starts, ar_objective, derivative_at, distance_to, elasticity_at, form_range, functional_range,
                            report_guards, trimmed_rms, value_at)
from symiv.expressions import parametrize
from symiv.gmm import fit_gmm
from symiv.identification import s_statistic


def _quadratic_case(n: int = 1000, seed: int = 0):
    """A form linear in its constants and a statistic with a FIXED weight: the accepted set is an ellipsoid."""
    s = simulate("D1", "log", n=n, seed=seed)
    crit = gmm_criterion(s.Z)
    form = parametrize("0.5 + 0.5*log(x0)", 1)
    # moments g(theta) = g0 - G theta; the constants of the form in the order of its parameters
    D = np.column_stack([(form(s.X, np.eye(2)[j]) - form(s.X, np.zeros(2))) for j in range(2)])
    g0, G = crit.moments(s.y - form(s.X, np.zeros(2))), crit.A.T @ D
    theta_ls = np.linalg.lstsq(G, g0, rcond=None)[0]
    W = np.linalg.inv(crit.variance(s.y - form(s.X, theta_ls)))
    H = G.T @ W @ G
    theta_hat = np.linalg.solve(H, G.T @ W @ g0)

    def stat(theta):
        m = g0 - G @ np.asarray(theta, dtype=float)
        return float(m @ W @ m)

    return s, crit, form, stat, theta_hat, H


def _closed_form(a, theta_hat, H, slack):
    half = np.sqrt(slack * a @ np.linalg.solve(H, a))
    return a @ theta_hat - half, a @ theta_hat + half


def test_range_of_a_linear_functional_over_an_ellipsoid():
    s, crit, form, stat, theta_hat, H = _quadratic_case()
    c = float(chi2.ppf(0.95, crit.K))
    slack = c - stat(theta_hat)
    assert slack > 0
    starts = accepted_starts(stat, theta_hat, c, bound=10.0, seed=1)
    assert not starts.empty and abs(starts.stat_min - stat(theta_hat)) < 1e-6
    for x0 in (0.5, 1.0, 3.0):
        g = value_at(form, x0)
        a = np.array([g(np.eye(2)[j]) - g(np.zeros(2)) for j in range(2)])  # the functional is a'theta
        lo, hi = _closed_form(a, theta_hat, H, slack)
        r = functional_range(stat, g, starts)
        assert not r.empty and not r.at_bound and not r.uncertain, r
        assert abs(r.lo - lo) < 2e-3 * (hi - lo) and abs(r.hi - hi) < 2e-3 * (hi - lo), (r.lo, lo, r.hi, hi)
        assert r.lo <= r.value_at_min <= r.hi
        assert stat(r.theta_lo) <= c + 1e-9 and stat(r.theta_hi) <= c + 1e-9  # the ends are accepted points
        assert abs(r.lo_by["multistart"] - r.lo_by["continuation"]) < 0.05 * (hi - lo)
    # the derivative of c0 + c1 log x at x0 is c1 / x0: also linear in the constants
    g = derivative_at(form, 2.0)
    lo, hi = _closed_form(np.array([0.0, 0.5]), theta_hat, H, slack)
    r = functional_range(stat, g, starts)
    assert abs(r.lo - lo) < 2e-3 * (hi - lo) and abs(r.hi - hi) < 2e-3 * (hi - lo)


def test_empty_set_and_cube_boundary_are_reported():
    s, crit, form, stat, theta_hat, H = _quadratic_case()
    c = float(chi2.ppf(0.95, crit.K))
    g = value_at(form, 3.0)
    empty = functional_range(stat, g, accepted_starts(stat, theta_hat, 0.5 * stat(theta_hat), seed=1))
    assert empty.empty and np.isnan(empty.lo) and np.isnan(empty.hi)
    # a cube that cuts the ellipsoid: the end is on a face of the cube and inside the unrestricted range
    a = np.array([1.0, np.log(3.0)])
    lo, hi = _closed_form(a, theta_hat, H, c - stat(theta_hat))
    bound = float(np.max(np.abs(theta_hat))) * 1.005
    r = functional_range(stat, g, accepted_starts(stat, theta_hat, c, bound=bound, seed=1))
    assert not r.empty and r.at_bound
    assert lo - 1e-9 <= r.lo and r.hi <= hi + 1e-9 and (r.hi < hi - 1e-6 or r.lo > lo + 1e-6)
    assert np.max(np.abs(r.theta_hi)) <= bound + 1e-12 and np.max(np.abs(r.theta_lo)) <= bound + 1e-12


def test_disagreement_between_starts_is_flagged():
    # Two accepted intervals of one constant, far apart: |t| in [1, 2]. The minimizer is in the right one; the
    # continuation cannot cross the gap, and a random start reaches the left one.
    def stat(theta):
        return float((abs(theta[0]) - 1.5) ** 2) * 40 + (0.0 if theta[0] > 0 else 1e-3)

    starts = accepted_starts(stat, [1.5], critical=10.0, bound=10.0, n_random=40, seed=0)
    assert set(starts.kinds) >= {"min", "random"}
    r = functional_range(stat, lambda th: float(th[0]), starts)
    assert abs(r.hi - 2.0) < 1e-3 and abs(r.lo + 2.0) < 1e-3
    assert r.lo_uncertain and not r.hi_uncertain
    assert r.lo_by["continuation"] > 0.9 and r.lo_by["multistart"] < -1.9


def test_elasticity_is_that_of_phase17_enigh():
    sys.path.insert(0, str(Path(__file__).parent.parent / "experiments"))
    import phase17_enigh as E

    form = parametrize("0.9 - 0.12*x0 + 0.004*x0**2", 1)
    q = np.array([4.0, 5.0, 6.5])
    ref = E.functionals(E.of_form(form, form.values), q)
    for name, t in (("elast_q25", q[0]), ("elast_q50", q[1]), ("elast_q75", q[2])):
        assert abs(elasticity_at(form, t, "share")(form.values) - ref[name]) < 1e-12
    assert abs(value_at(form, q[1])(form.values) - ref["share_q50"]) < 1e-12
    power = parametrize("2.0*x0**0.7", 1)
    assert abs(elasticity_at(power, 1.7, "level")(power.values) - 0.7) < 1e-6
    assert abs(elasticity_at(power, 1.7, "loglevel")(power.values) - 0.7 * 2.0 * 1.7 ** 0.7) < 1e-6
    assert abs(elasticity_at(power, 1.7, "loglog")(power.values) - derivative_at(power, 1.7)(power.values)) < 1e-12


def test_distance_over_the_accepted_set_of_the_report_statistic():
    s = simulate("D1", "power", n=1000, seed=3)
    crit = gmm_criterion(s.Z)
    form = parametrize("2.0*x0**0.7", 1)
    fit = fit_gmm(form, s.X, s.y, crit, seed=3)
    f_hat = form(s.X, fit.theta)
    guards = report_guards(s.y, s.y - f_hat)
    c = float(chi2.ppf(0.95, crit.K))
    S, theta_s = s_statistic(form, s.X, s.y, crit, fit.theta, seed=3, **guards)
    assert S <= c
    g = distance_to(form, s.X, f_hat, float(f_hat.std()))
    assert abs(g(fit.theta)) < 1e-12
    assert abs(trimmed_rms(f_hat + 1.0, f_hat, 950) - 1.0) < 1e-12
    r = form_range(form, s.X, s.y, crit, g, theta_s, c, seed=3, sides=("hi",), **guards)
    stat = ar_objective(form, s.X, s.y, crit, **guards)
    assert not r.empty and r.hi >= r.value_at_min and r.hi > 0.01
    assert stat(r.theta_hi) <= c + 1e-9
    assert abs(r.stat_min - S) < 1e-3
    # a wider critical value cannot give a smaller diameter (the sets are nested), up to the search's tolerance
    r2 = form_range(form, s.X, s.y, crit, g, theta_s, c + 10.0, seed=3, sides=("hi",), **guards)
    assert r2.hi >= r.hi * 0.98
