"""Tests of `symiv.cfcheck.moments_j`, the test of the moments alone."""
import numpy as np

from symiv.cfcheck import moments_j
from symiv.criteria.multi import multi_criterion


def _sample(n: int, seed: int, curve: float):
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    v = rng.normal(size=n)
    t = 0.8 * z + v  # log x, endogenous through v
    u = 0.6 * v + rng.normal(scale=0.5, size=n)
    y = 1.0 + 0.5 * t + curve * t**2 + u
    return t, y, multi_criterion(z[:, None])


def test_degrees_of_freedom_and_no_rejection_with_the_right_basis():
    t, y, crit = _sample(4000, 1, 0.0)
    r = moments_j(np.column_stack([np.ones_like(t), t]), y, crit)
    assert r.df == crit.K - 2 and r.columns == 2
    assert r.p > 0.01


def test_rejects_when_no_function_of_the_basis_satisfies_the_moments():
    t, y, crit = _sample(4000, 2, 0.4)
    r = moments_j(np.column_stack([np.ones_like(t), t]), y, crit)  # the quadratic term is missing
    assert r.p < 1e-6


def test_no_degree_of_freedom_gives_nan():
    t, y, crit = _sample(500, 3, 0.0)
    Bt = np.column_stack([t**k for k in range(crit.K)])
    r = moments_j(Bt, y, crit)
    assert r.df <= 0 and np.isnan(r.J) and np.isnan(r.p)
