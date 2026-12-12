"""Tests of the code for several regressors: symiv.dgp.multi, criteria.multi, templates_multi, baselines.multi,
reduced_form_multi, metrics_multi."""

import numpy as np
import pytest

from symiv.baselines import mliv
from symiv.baselines import multi as B
from symiv.criteria import gmm_criterion
from symiv.criteria.multi import multi_criterion, n_moments
from symiv.dgp.laws import Law
from symiv.dgp.multi import hashed_seed, simulate_multi
from symiv.expressions import parametrize
from symiv.metrics_multi import log_gradient, multi_errors, substitution_elasticity
from symiv.reduced_form_multi import control_function_deviation_multi
from symiv.reduced_form_stable import control_function_deviation_stable
from symiv.templates import TEMPLATES
from symiv.templates_multi import templates_for

INDEX = 1_990_500  # a trial index


def law(d: int, expr: str, name: str = "t") -> Law:
    f = parametrize(expr, d)
    return Law(name, d, f.form, f.params, tuple(float(v) for v in f.values))


CD2 = "1.5*x0**0.3*x1**0.5"
LOG3 = "1.0 + 0.8*log(x0) + 1.2*log(x1) + 0.6*log(x2)"


def test_hashed_seed_is_deterministic_and_separates_samples():
    a, text = hashed_seed("phase25", "ces", "hom", 2, 250, 7)
    assert a == hashed_seed("phase25", "ces", "hom", 2, 250, 7)[0] and text == "phase25|ces|hom|2|250|7|sample"
    others = {hashed_seed("phase25", *k)[0] for k in [("ces", "hom", 2, 250, 8), ("ces", "het", 2, 250, 7), ("ces", "hom", 3, 250, 7),
                                                       ("ces", "hom", 2, 500, 7), ("cd", "hom", 2, 250, 7), ("ces", "hom", 2, 250, 7, "fresh")]}
    assert len(others) == 6 and a not in others


def test_draws_are_reproducible_and_fresh_differs():
    s1, s2 = simulate_multi(law(2, CD2), 300, INDEX), simulate_multi(law(2, CD2), 300, INDEX)
    assert np.array_equal(s1.y, s2.y) and np.array_equal(s1.Z, s2.Z)
    assert not np.allclose(s1.X, simulate_multi(law(2, CD2), 300, INDEX, purpose="fresh").X)
    assert s1.params["seed_text"].endswith("|sample") and s1.X.shape == (300, 2) and s1.Z.shape == (300, 2)


@pytest.mark.parametrize("d,k", [(1, 1), (2, 1), (3, 1), (2, 2)])
def test_design_moments(d, k):
    expr = " + ".join(f"0.5*log(x{j})" for j in range(d))
    s = simulate_multi(law(d, expr), 200_000, INDEX, k=k)
    t, v, u = np.log(s.X), s.hidden["v"], s.hidden["u"]
    assert s.Z.shape == (200_000, d * k)
    assert np.allclose(t.var(axis=0), 2.0, atol=0.03)  # pi^2 + 1 for every d and k
    assert abs(u.var() - (0.8**2 + 0.5**2)) < 0.02
    conf = v.sum(axis=1)
    assert abs(np.corrcoef(u, conf)[0, 1] - 0.8 / np.sqrt(0.89)) < 0.01  # the same endogeneity for every d
    assert np.all(np.abs(s.Z.T @ u / len(u)) < 0.01)  # exogenous instruments
    if d > 1:
        assert abs(np.corrcoef(s.Z.T)[0, 1] - 0.3) < 0.01 and abs(np.corrcoef(v.T)[0, 1] - 0.3) < 0.01


def test_heteroskedastic_cell_keeps_the_moment_condition_and_the_variance():
    s = simulate_multi(law(2, CD2), 400_000, INDEX, cell="het")
    u, zbar = s.hidden["u"], s.Z.sum(axis=1)
    assert abs(u.var() - 0.89) < 0.03
    assert np.all(np.abs(s.Z.T @ u / len(u)) < 0.01)
    hi, lo = u[zbar > 1.0].var(), u[zbar < -1.0].var()
    assert hi > 2.0 * lo  # the variance of the error grows with z


def test_one_regressor_is_the_design_D1_in_distribution():
    from symiv.dgp import simulate

    l1 = law(1, "1.0 + 2.0*log(x0)")
    a, b = simulate_multi(l1, 200_000, INDEX), simulate("D1", l1, n=200_000, seed=12345)
    for f in (lambda s: np.log(s.X[:, 0]).var(), lambda s: s.hidden["u"].var(), lambda s: np.cov(np.log(s.X[:, 0]), s.hidden["u"])[0, 1],
              lambda s: np.cov(s.Z[:, 0], np.log(s.X[:, 0]))[0, 1]):
        assert abs(f(a) - f(b)) < 0.03


@pytest.mark.parametrize("d", [1, 2, 3])
@pytest.mark.parametrize("n", [250, 500, 1000, 2000, 4000])
def test_number_of_moments(d, n):
    s = simulate_multi(law(d, " + ".join(f"0.5*log(x{j})" for j in range(d))), n, INDEX)
    crit = multi_criterion(s.Z)
    assert crit.K == n_moments(n, d)
    assert np.allclose(crit.A.T @ crit.A, np.eye(crit.K), atol=1e-8)
    if d == 1:
        g = gmm_criterion(s.Z).A
        assert np.allclose(crit.A @ crit.A.T, g @ g.T)


def test_templates():
    assert templates_for(1) == TEMPLATES
    counts = {2: dict(linear=3, addlog=3, cobb_douglas=3, addpower=5, ces=5, quadlog=5, translog_cross=4, translog=6),
              3: dict(linear=4, addlog=4, cobb_douglas=4, addpower=7, ces=7, quadlog=7, translog_cross=7, translog=10)}
    X = np.exp(np.random.default_rng(0).standard_normal((50, 3)))
    for d in (2, 3):
        t = templates_for(d)
        assert {k: parametrize(e, d).n_constants for k, e in t.items()} == counts[d]
        for e in t.values():
            f = parametrize(e, d)
            assert {s.name for s in f.form.free_symbols if s.name.startswith("x")} == {f"x{j}" for j in range(d)}
            assert np.all(np.isfinite(f(X[:, :d])))


def test_parametric_2sls_recovers_a_law_that_is_linear_in_logs():
    s = simulate_multi(law(3, LOG3), 20_000, INDEX)
    crit = multi_criterion(s.Z)
    fit = B.fit_2sls_loglinear(s.X, s.y, crit)
    assert np.allclose(fit.beta, [1.0, 0.8, 1.2, 0.6], atol=0.05)
    ols = np.linalg.lstsq(B.LinearInLogs.design(s.X, False), s.y, rcond=None)[0]
    assert np.abs(ols[1:] - [0.8, 1.2, 0.6]).min() > 0.1  # least squares is biased in this design
    tl = B.fit_2sls_translog(s.X, s.y, crit)
    assert len(tl.beta) == 1 + 3 + 6 and np.sqrt(np.mean((tl(s.X) - s.f0) ** 2)) / s.f0.std() < 0.1


def test_sieves_estimate_a_smooth_law_with_two_regressors():
    l2 = law(2, "1.0 + 0.8*log(x0) + 0.6*log(x1) + 0.25*log(x0)*log(x1)")
    s = simulate_multi(l2, 8000, INDEX)
    crit = multi_criterion(s.Z)
    rel = lambda g: float(np.sqrt(np.mean((g(s.X) - s.f0) ** 2)) / s.f0.std())  # noqa: E731
    add, ten = B.fit_sieve_additive(s.X, s.y, crit), B.fit_sieve_tensor(s.X, s.y, crit)
    assert add.info["q"] == 0 and ten.info["q"] >= 1 and ten.info["columns"] <= crit.K
    assert rel(ten) < 0.25 and rel(ten) < rel(add)  # the law has an interaction: the additive sieve cannot reach it
    for kind in ("additive", "tensor"):
        pen = B.fit_sieve_penalized(s.X, s.y, crit, kind)
        assert np.all(np.isfinite(pen(s.X))) and pen.info["lam"] in B.PEN_LAMS and pen.info["J"] == B.penalized_J(crit.K, 2)
    assert rel(B.fit_sieve_penalized(s.X, s.y, crit, "tensor")) < 0.3
    assert rel(B.fit_control_function(s.X, s.y, crit)) < 0.2  # the control-function condition holds in this cell


def test_basis_columns_and_penalty():
    T = np.random.default_rng(1).standard_normal((400, 3))
    for J, q in [(1, 0), (4, 0), (6, 1), (8, 2), (10, 2)]:
        b = B._Basis.fit(T, J, q)
        M = b(T)
        assert M.shape[1] == b.n_columns == B.n_basis_columns(3, J, q)
        assert np.linalg.matrix_rank(M) == M.shape[1]
        P = b.penalty()
        lin = np.linalg.lstsq(M, 1.0 + T @ [1.0, -2.0, 0.5], rcond=None)[0]
        resid = M @ lin - (1.0 + T @ [1.0, -2.0, 0.5])
        assert np.abs(resid).max() < 1e-6  # every basis spans the functions that are linear in t
        bu = B._Basis.fit(T, J, q, knots="uniform", scale_inter=True)
        Mu = bu(T)
        lu = np.linalg.lstsq(Mu, 1.0 + T @ [1.0, -2.0, 0.5], rcond=None)[0]
        assert Mu.shape == M.shape and lu @ bu.penalty() @ lu < 1e-12 * (lu @ lu)  # P-spline: no penalty on a linear function
        if q:
            assert np.allclose(Mu[:, bu.inter[0]:bu.inter[1]].std(axis=0), 1.0)


def test_kernel_estimators_with_one_regressor_are_those_of_mliv():
    s = simulate_multi(law(1, "1.0 + 2.0*log(x0)"), 400, INDEX)
    G = np.exp(np.linspace(-2, 2, 30))[:, None]
    assert np.allclose(B.fit_kiv_tuned_multi(s.X, s.y, s.Z, seed=3, landmarks=300)(G), mliv.fit_kiv_tuned(s.X, s.y, s.Z, seed=3)(G))
    assert np.allclose(B.fit_rkhs_minimax_multi(s.X, s.y, s.Z, seed=3, landmarks=300)(G), mliv.fit_rkhs_minimax(s.X, s.y, s.Z, seed=3)(G))
    assert B.default_landmarks(1) == 300


def test_kernel_estimators_run_with_three_regressors():
    s = simulate_multi(law(3, LOG3), 600, INDEX)
    for fit in (B.fit_kiv_tuned_multi, B.fit_rkhs_minimax_multi):
        g = fit(s.X, s.y, s.Z, seed=1)
        assert np.sqrt(np.mean((g(s.X) - s.f0) ** 2)) / s.f0.std() < 0.6


def test_reduced_form_check_with_one_regressor_is_the_stable_check():
    s = simulate_multi(law(1, "2.0*x0**0.7"), 1500, INDEX)
    for expr in ("2.0*x0**0.7", "0.5 + 0.5*log(x0)"):
        f = parametrize(expr, 1)
        a, b = control_function_deviation_multi(f, s.X, s.y, s.Z), control_function_deviation_stable(f, s.X, s.y, s.Z)
        assert a["df"] == b["df"] and np.isclose(a["dev"], b["dev"], atol=1e-10) and np.isclose(a["stat"], b["stat"], rtol=1e-8)


def test_reduced_form_check_with_two_regressors_separates_a_wrong_form():
    s = simulate_multi(law(2, CD2), 4000, INDEX)
    right = control_function_deviation_multi(parametrize(CD2, 2), s.X, s.y, s.Z)
    wrong = control_function_deviation_multi(parametrize("0.5 + 0.9*log(x0) + 1.5*log(x1)", 2), s.X, s.y, s.Z)
    assert right["dev"] < 0.10 < wrong["dev"] and wrong["p"] < 1e-6


def test_elasticities_and_substitution():
    cd, ces = parametrize(CD2, 2), parametrize("(0.6*x0**0.5 + 0.4*x1**0.5)**1.6", 2)
    x = np.array([1.3, 0.7])
    g = log_gradient(cd, x[None, :])[0]
    assert np.allclose(g / cd(x[None, :])[0], [0.3, 0.5], atol=1e-6)
    assert np.isclose(substitution_elasticity(cd, x, "level")[0], 1.0, atol=1e-3)
    assert np.isclose(substitution_elasticity(ces, x, "level")[0], 2.0, atol=1e-2)  # 1 / (1 - 0.5)
    logcd = parametrize("0.4 + 0.3*log(x0) + 0.5*log(x1)", 2)
    assert np.isclose(substitution_elasticity(logcd, x, "log")[0], 1.0, atol=1e-3)
    lin = parametrize("0.5*x0 + 0.8*x1", 2)
    assert abs(substitution_elasticity(lin, x, "level")[1]) < 1e-3  # perfect substitutes: 1 / sigma = 0


def test_multi_errors_are_zero_for_the_law_and_see_a_wrong_estimate():
    l2 = law(2, CD2)
    s, fresh = simulate_multi(l2, 2000, INDEX), simulate_multi(l2, 2000, INDEX, purpose="fresh")
    e = multi_errors(l2, l2, s.X, fresh.X, "level")
    assert all(abs(e[k]) < 1e-6 for k in ("error", "fresh", "deriv", "elast_rms", "elast_avg", "elast_med", "rts_rms", "rts_med", "inv_sigma_err"))
    assert np.isclose(e["rts_med_true"], 0.8) and np.isclose(e["sigma0"], 1.0, atol=1e-3)
    w = multi_errors(parametrize("1.5*x0**0.4*x1**0.5", 2), l2, s.X, fresh.X, "level")
    assert w["error"] > 0.05 and np.isclose(w["elast_med"], 0.05, atol=1e-4) and np.isclose(w["rts_med"], 0.1, atol=1e-4)
    assert np.isclose(w["deriv_j"][1], 0.0, atol=0.2) and w["deriv_j"][0] > 0.2
    bad = multi_errors(lambda X: np.full(len(X), np.nan), l2, s.X, fresh.X, "level")
    assert bad["error"] == float("inf") and bad["deriv"] == float("inf")
