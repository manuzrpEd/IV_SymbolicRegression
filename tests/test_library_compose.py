"""Tests of the compositional library of candidate forms (symiv.library_compose)."""

import numpy as np
import sympy as sp

from symiv import library_compose as L
from symiv.expressions import parametrize


def sample(d: int, n: int = 600, seed: int = 0) -> np.ndarray:
    return np.exp(np.sqrt(2.0) * np.random.default_rng(seed).standard_normal((n, d)))


def test_counts_and_names():
    assert len(L.forms(2)) == 7**2 * 5 and len(L.forms(3)) == 7**3 * 5
    one = L.forms(1)
    assert 40 < len(one) < 120
    assert "one0(slog)" in one and "sum(lin,pow)" in one and "comp(exp,spow)" in one
    assert "comp(log,pow)" not in one  # log(x^b) is b log x: its constants are not identified
    assert "prod(sat,pow)" in L.forms(2) and "min(log,log)" in L.forms(2) and "ces(pow,pow,pow)" in L.forms(3)


def test_every_form_uses_every_regressor_and_evaluates():
    for d in (1, 2):
        X = sample(d, 50)
        for name, e in L.forms(d).items():
            f = parametrize(e, d)
            assert {s.name for s in f.form.free_symbols if s.name.startswith("x")} == {f"x{j}" for j in range(d)}, name
            if name.split("(")[0] not in ("ces", "comp"):  # a power of a sum with a logarithm is not defined everywhere at the placeholder constants
                assert np.all(np.isfinite(f(X))), name
            assert f.n_constants >= 1


def test_one_regressor_forms_are_identified_and_distinct():
    X = sample(1, 400, 3)
    forms = L.forms(1)
    assert all(L.identified(e, 1, X) for e in forms.values())
    assert len({str(sp.sympify(e)) for e in forms.values()}) == len(forms)
    assert not L.identified("0.5 + 0.7*log(x0**0.5)", 1, X)


def test_constants_of_the_aggregators():
    n = {k: parametrize(e, 2).n_constants for k, e in L.forms(2).items()}
    assert n["sum(lin,lin)"] == 3 and n["prod(pow,pow)"] == 3 and n["ces(pow,pow)"] == 5 and n["max(log,log)"] == 4 and n["min(log,log)"] == 4
    assert n["prod(sat,pow)"] == 3 and n["sum(slog,spow)"] == 6


def test_min_form_is_a_minimum():
    f = parametrize(L.forms(2)["min(log,log)"], 2)
    X = sample(2, 200, 5)
    t = np.log(X)
    assert np.allclose(f(X), 0.5 + 0.7 * np.minimum(t[:, 0], 0.7 * t[:, 1] + 0.3))


def test_prescreen_finds_a_contained_law_and_ranks_the_short_form_first():
    X = sample(2, 800, 1)
    target = 3.0 * X[:, 0] / (1.2 + X[:, 0]) * X[:, 1] ** 0.4
    top = L.prescreen(2, X, target, top=5)
    assert top[0]["name"] == "prod(sat,pow)" and top[0]["rss"] < 1e-10 * len(X) and top[0]["p"] == 3
    fitted = parametrize(top[0]["expr"], 2)
    assert np.allclose(fitted(X), target, rtol=1e-6)
    X1 = sample(1, 800, 2)
    top1 = L.prescreen(1, X1, 2.0 * np.log(1 + 1.5 * X1[:, 0]), top=3)
    assert top1[0]["name"] == "one0(slog)"
    leo = 1.0 + 1.2 * np.minimum(np.log(X[:, 0]), np.log(X[:, 1]) + 0.4)
    assert L.prescreen(2, X, leo, top=3, starts=4)[0]["name"] in ("min(log,log)", "max(log,log)")


def test_prescreen_ignores_rows_without_a_target_and_limits_rows():
    X = sample(2, 1500, 4)
    target = 1.0 + 0.8 * np.log(X[:, 0]) + 1.2 * np.log(X[:, 1])
    target[:10] = np.nan
    top = L.prescreen(2, X, target, top=2, max_points=300)
    assert top[0]["name"] == "sum(log,log)" and len(top) == 2
