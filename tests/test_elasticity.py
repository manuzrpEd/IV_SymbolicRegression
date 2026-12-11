import numpy as np
import pytest

from symiv.elasticity import elasticity
from symiv.expressions import parametrize


def test_power_law_has_constant_elasticity():
    e = elasticity(lambda X: 2.0 * X[:, 0] ** 0.7, [0.3, 1.0, 5.0])
    assert np.allclose(e, 0.7, atol=1e-10)


def test_matches_the_analytic_elasticity():
    x = np.array([0.5, 1.0, 2.0, 4.0])
    e = elasticity(lambda X: 3.0 * X[:, 0] / (1.0 + X[:, 0]), x)  # saturation: elasticity 1 / (1 + x)
    assert np.allclose(e, 1.0 / (1.0 + x), atol=1e-4)
    e = elasticity(lambda X: 1.0 + 2.0 * np.log(X[:, 0]), np.array([2.0, 5.0]))  # log law: 2 / (1 + 2 log x)
    assert np.allclose(e, 2.0 / (1.0 + 2.0 * np.log([2.0, 5.0])), atol=1e-4)


def test_undefined_where_not_positive_or_not_finite():
    e = elasticity(lambda X: 1.0 + 2.0 * np.log(X[:, 0]), [0.5, 0.606, 1.0])  # negative at 0.5; changes sign inside the window at 0.606
    assert np.isnan(e[0]) and np.isnan(e[1]) and np.isfinite(e[2])
    e = elasticity(lambda X: np.where(X[:, 0] > 1.0, np.nan, 1.0), [0.5, 2.0])
    assert e[0] == 0.0 and np.isnan(e[1])


def test_floor_on_the_level():
    g = lambda X: X[:, 0]  # noqa: E731
    assert np.isfinite(elasticity(g, [0.05])[0])
    assert np.isnan(elasticity(g, [0.05], floor=0.1)[0])
    assert np.isclose(elasticity(g, [0.5], floor=0.1)[0], 1.0)


def test_a_fitted_formula_and_a_constant():
    f = parametrize("1.5*x0**0.4 + 0.2", 1)
    x = np.array([1.0, 3.0])
    assert np.allclose(elasticity(f, x), 0.6 * x**0.4 / (1.5 * x**0.4 + 0.2), atol=1e-4)
    assert np.allclose(elasticity(lambda X: 2.0, [1.0, 2.0]), 0.0)  # a scalar is broadcast


def test_arguments():
    with pytest.raises(ValueError):
        elasticity(lambda X: X[:, 0], [-1.0])
    with pytest.raises(ValueError):
        elasticity(lambda X: X[:, 0], [1.0], h=0.0)
