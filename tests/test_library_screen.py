"""Tests of the parametrized pre-screen of the compositional library (symiv.library_screen)."""

import numpy as np

from symiv import library_compose as L
from symiv import library_screen as S


def sample(d: int, n: int, seed: int) -> np.ndarray:
    return np.exp(np.sqrt(2.0) * np.random.default_rng(seed).standard_normal((n, d)))


def test_default_constants_reproduce_library_prescreen():
    X = sample(2, 400, 1)
    target = 3.0 * X[:, 0] / (1.2 + X[:, 0]) * X[:, 1] ** 0.4 + 0.05 * np.random.default_rng(2).standard_normal(400)
    a = L.prescreen(2, X, target, top=10, seed=4)
    b = S.prescreen_staged(2, X, target, top=10, seed=4)
    assert [r["name"] for r in a] == [r["name"] for r in b]
    assert np.allclose([r["rss"] for r in a], [r["rss"] for r in b])


def test_staged_path_with_small_library_threshold_matches_its_definition():
    # forcing stage 1 on the library of d = 2 (stage_from below 245) exercises the staged branch quickly
    X = sample(2, 300, 3)
    target = 1.0 + 0.8 * np.log(X[:, 0]) + 1.2 * np.log(X[:, 1])
    rows = S.prescreen_staged(2, X, target, top=3, seed=0, stage_from=100, stage_keep=30, stage_points=100, stage_nfev=10)
    assert rows[0]["name"] == "sum(log,log)" and rows[0]["rss"] < 1e-10 * len(X)
    assert len(rows) == 3 and rows[0]["ic"] <= rows[1]["ic"] <= rows[2]["ic"]


def test_fast_rule_changes_nothing_below_three_regressors():
    X = sample(2, 300, 5)
    target = 1.5 * X[:, 0] ** 0.3 * X[:, 1] ** 0.5
    assert [r["name"] for r in S.prescreen_fast(2, X, target, top=5, seed=1)] == [r["name"] for r in L.prescreen(2, X, target, top=5, seed=1)]


def test_fast_rule_keeps_the_listed_laws_of_three_regressors():
    """Two listed laws of the evaluation for d = 3 (the CES and the Leontief in logs, whose kink a short fit handles
    worst), with noise of a tenth of their sd added to the target: a form of the library that has the law's form is
    among the 40 that the rule returns. (The Cobb-Douglas and saturation times powers were checked the same way when
    the rule was chosen; they are left out to keep the test short.)"""
    X = sample(3, 600, 7)
    t = np.log(X)
    rng = np.random.default_rng(8)
    laws = {
        "ces": (0.5 * X[:, 0] ** 0.5 + 0.3 * X[:, 1] ** 0.5 + 0.2 * X[:, 2] ** 0.5) ** 1.6,
        "min": 1.0 + 1.2 * np.minimum(np.minimum(t[:, 0], t[:, 1] + 0.4), t[:, 2] + 0.2),
    }
    expected = {"ces": {"ces(pow,pow,pow)"}, "min": {"min(log,log,log)"}}
    for name, f in laws.items():
        target = f + 0.1 * f.std() * rng.standard_normal(len(f))
        names = {r["name"] for r in S.prescreen_fast(3, X, target, top=40, seed=2)}
        assert names & expected[name], (name, sorted(names)[:10])
