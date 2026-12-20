"""The adaptive sieve NPIV estimator: 2SLS algebra, the grid of dimensions and the accuracy on known functions."""

import numpy as np
import pytest

from symiv.baselines import adaptive_npiv as A
from symiv.dgp.laws import Law
from symiv.dgp.multi import simulate_multi
from symiv.expressions import parametrize


def sample(expr: str, d: int, n: int, index: int = 0):
    f = parametrize(expr, d)
    return simulate_multi(Law("t", d, f.form, f.params, tuple(f.values)), n, index, tag="test-adaptive")


def rel(g, s) -> float:
    f0 = s.law(s.X)
    return float(np.sqrt(np.mean((g(s.X) - f0) ** 2)) / f0.std())


def test_coefficients_are_2sls():
    s = sample("1.0 + 2.0*log(x0)", 1, 800)
    T, W = np.log(s.X), s.Z.reshape(-1, 1)
    basis, beta, infl = A._fit(T, W, s.y, 2)
    P, B = basis(T), A._Tensor(W, A.DEGREE_W, 8)(W)
    Ph = B @ np.linalg.lstsq(B, P, rcond=None)[0]
    assert np.allclose(P @ beta, P @ np.linalg.lstsq(Ph, s.y, rcond=None)[0], atol=1e-5)
    assert infl.shape == (P.shape[1], 800)


def test_partition_of_unity_and_dimension():
    T = np.random.default_rng(0).standard_normal((300, 2))
    P = A._Tensor(T, 3, 2)(T)
    assert P.shape == (300, 25) and np.allclose(P.sum(axis=1), 1.0)


def test_strength_is_one_for_the_same_space_and_small_for_noise():
    rng = np.random.default_rng(1)
    T = rng.standard_normal((2000, 1))
    P = A._Tensor(T, 3, 1)(T)
    assert A.strength(P, A._Tensor(T, 4, 4)(T)) == pytest.approx(1.0, abs=0.02)
    assert A.strength(P, A._Tensor(rng.standard_normal((2000, 1)), 4, 4)(rng.standard_normal((2000, 1)))) < 0.2


@pytest.mark.parametrize("d,bound", [(1, 0.35), (2, 0.6)])
def test_accuracy(d, bound):
    law = "1.0 + 2.0*log(x0)" + (" + 1.0*log(x1)" if d == 2 else "")
    errs = []
    for i in range(6):
        s = sample(law, d, 2000, i)
        g = A.fit_adaptive_npiv(s.X, s.y, s.Z, seed=i)
        assert g.info["segments"] in g.info["grid"]
        errs.append(rel(g, s))
    assert np.median(errs) < bound


def test_deterministic_given_the_seed():
    s = sample("1.0 + 2.0*log(x0)", 1, 500)
    a, b = (A.fit_adaptive_npiv(s.X, s.y, s.Z, seed=3) for _ in range(2))
    assert a.info == b.info and np.array_equal(a.beta, b.beta)
