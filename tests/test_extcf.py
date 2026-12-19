"""Tests of symiv.extcf: the test LM2 of the control-function condition, the extended control function x2 and the
reported estimate R3. The samples are trial draws of the project's design (`symiv.dgp.multi`); the candidates are
made by hand with the keys of `symiv.selection2`."""

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

from symiv import extcf
from symiv.baselines import multi as B
from symiv.criteria.multi import multi_criterion
from symiv.dgp.laws import Law
from symiv.dgp.multi import simulate_multi
from symiv.expressions import parametrize
from symiv.selection2 import TAU, j_critical, select2, verdict2

INDEX = 1_990_500  # a trial index
CD2 = "1.5*x0**0.3*x1**0.5"
N, K = 1000, 20  # K: the number of moments the hand-made candidates are judged with


def law(d: int, expr: str) -> Law:
    f = parametrize(expr, d)
    return Law("t", d, f.form, f.params, tuple(float(v) for v in f.values))


def fitted(cell: str, d: int = 2, expr: str = CD2, n: int = N, seed: int = 5, **params):
    s = simulate_multi(law(d, expr), n, INDEX, cell, **params)
    return s, extcf.fit_extended(s.X, s.y, s.Z, multi_criterion(s.Z), seed=seed)


def rel_distance(g, s) -> float:
    f0 = np.asarray(s.law(s.X), dtype=float)
    return float(np.sqrt(np.mean((np.asarray(g(s.X), dtype=float) - f0) ** 2)) / f0.std())


def cand(J: float, dist_cf: float, p: int = 3, score: float = -10.0, name: str = "f") -> dict:
    return dict(expr=name, fitted=name, src=["t"], p=p, nodes=7, J=J, score=score, dist_cf=dist_cf)


FAR = [cand(J=5.0, dist_cf=3 * TAU)]  # J passes, too far from the spline: V2 not positive
REJECTED = [cand(J=10 * j_critical(K, 3), dist_cf=0.5 * TAU)]  # near the spline, J rejects: V2 not positive
GOOD = [cand(J=5.0, dist_cf=0.5 * TAU)]  # J passes and near the spline: V2 positive


def test_hand_made_candidates_have_the_verdicts_they_are_named_for():
    assert not verdict2(select2(FAR, N), K) and not verdict2(select2(REJECTED, N), K) and verdict2(select2(GOOD, N), K)


def test_homoskedastic_sample_lm2_is_small_and_r3_reports_the_spline():
    s, e = fitted("hom")
    assert e.info["first_step_reproduced"]
    assert e.lm2 < chi2.ppf(0.999, e.df)  # far below the rejection threshold of the rule
    assert not e.rejects and e.pvalue > extcf.LEVEL_LM and not extcf.rejects(e.lm2, e.df)
    for cands in (FAR, REJECTED, []):
        assert extcf.report3(cands, N, K, e.rejects) == ("spline", None)


def test_heteroskedastic_sample_lm2_rejects_and_r3_reports_x2():
    s, e = fitted("het", het=0.5)
    assert e.info["first_step_reproduced"]
    assert e.rejects and e.pvalue < extcf.LEVEL_LM and extcf.rejects(e.lm2, e.df)
    for cands in (FAR, REJECTED, []):
        assert extcf.report3(cands, N, K, e.rejects) == ("xcf", None)
    assert e.xcf.info["extended"] and not np.allclose(e.xcf.beta, e.cf.beta)
    assert rel_distance(e.xcf, s) < rel_distance(e.cf, s)  # on this draw x2 is the closer estimate of the law


@pytest.mark.parametrize("lm2_rejects", [False, True])
def test_r3_reports_the_formula_where_v2_is_positive_whatever_lm2_says(lm2_rejects):
    kind, c = extcf.report3(GOOD, N, K, lm2_rejects)
    assert kind == "formula" and c is GOOD[0]
    # with several candidates the formula is the one S2 selects
    cands = [cand(J=5.0, dist_cf=3 * TAU, score=-12.0, name="far"), cand(J=5.0, dist_cf=0.2 * TAU, score=-11.0, name="near")]
    kind, c = extcf.report3(cands, N, K, lm2_rejects)
    assert kind == "formula" and c is select2(cands, N) and c["fitted"] == "near"


@pytest.mark.parametrize("d,expr,k", [(1, "1.0 + 2.0*log(x0)", 1), (2, CD2, 1), (2, CD2, 2), (3, "0.5*log(x0) + 0.5*log(x1) + 0.5*log(x2)", 1)])
def test_degrees_of_freedom_are_two_d_q(d, expr, k):
    s, e = fitted("hom", d=d, expr=expr, n=600, k=k)
    q = s.Z.shape[1]
    assert q == d * k and e.df == 2 * d * q
    T = np.log(s.X)
    A = multi_criterion(s.Z).A
    P = extcf.products(T - A @ (A.T @ T), s.Z)
    assert P.shape == (600, 2 * d * q)
    assert e.pvalue == pytest.approx(chi2.sf(e.lm2, 2 * d * q))


def test_products_are_scaled_residuals_times_standardised_instruments():
    rng = np.random.default_rng(0)
    V, Z = rng.standard_normal((50, 2)) * [1.0, 3.0], rng.standard_normal((50, 3)) * 2.0 + 1.0
    P = extcf.products(V, Z)
    Zc, Vc = (Z - Z.mean(axis=0)) / Z.std(axis=0), V / V.std(axis=0)
    assert P.shape == (50, 12)
    assert np.allclose(P[:, 4], Vc[:, 1] * Zc[:, 1])  # v_1 z_1: column j q + k of the first block
    assert np.allclose(P[:, 6 + 2], Vc[:, 0] * (Zc[:, 2] ** 2 - 1.0))  # v_0 (z_2^2 - 1): second block


def test_fit_is_deterministic_and_accepts_the_first_step():
    s, a = fitted("het", het=0.5)
    _, b = fitted("het", het=0.5)
    assert (a.lm2, a.df, a.pvalue) == (b.lm2, b.df, b.pvalue)
    assert np.array_equal(a.xcf.beta, b.xcf.beta) and np.array_equal(a.cf.beta, b.cf.beta)
    crit = multi_criterion(s.Z)
    c = extcf.fit_extended(s.X, s.y, s.Z, crit, seed=5, cf=B.fit_control_function(s.X, s.y, crit, seed=5))
    assert c.lm2 == a.lm2 and np.array_equal(c.xcf.beta, a.xcf.beta) and c.info["first_step_reproduced"]


def test_adapted_function_of_phase35_equals_the_frozen_one_when_every_regressor_is_endogenous():
    """`experiments/phase35_enigh2_extcf.fit_extended_exog` (the adaptation for an exogenous regressor) is the frozen
    computation when no regressor is exogenous."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
    try:
        P35 = pytest.importorskip("phase35_enigh2_extcf")
    finally:
        sys.path.pop(0)
    s, a = fitted("het", het=0.5)
    b, aux = P35.fit_extended_exog(s.X, s.y, s.Z, multi_criterion(s.Z), a.cf, [0, 1])
    assert (b.lm2, b.df, b.pvalue) == (a.lm2, a.df, a.pvalue) and np.array_equal(b.xcf.beta, a.xcf.beta)
    assert b.info["first_step_reproduced"] and aux["rank_W"] == a.df
