import numpy as np

from symiv.expressions import parametrize
from symiv.reduced_form import control_function_deviation
from symiv.reduced_form_weighted import weighted_control_function_deviation


def _data(n=3000, seed=0):
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    v = rng.normal(size=n)
    x = np.exp(0.6 * z + 0.4 * v)
    y = 1 + 2 * np.log(x) + 0.5 * v + 0.3 * rng.normal(size=n)
    return x[:, None], y, z[:, None]


def test_unit_weights_reproduce_the_unweighted_check():
    X, y, Z = _data()
    for e in ("1.0 + 2.0*log(x0)", "0.5 + 1.2*x0"):
        f = parametrize(e, 1)
        a, b = control_function_deviation(f, X, y, Z), weighted_control_function_deviation(f, X, y, Z, np.full(len(y), 2.0))
        assert abs(a["dev"] - b["dev"]) < 1e-8 and abs(a["stat"] - b["stat"]) < 1e-6 * max(1.0, a["stat"]) and a["df"] == b["df"]


def test_integer_weights_equal_replication():
    X, y, Z = _data(1500)
    y = y + 1.5 * np.log(X[:, 0]) ** 2  # a law that the line and its gradient do not span
    k = np.random.default_rng(1).integers(1, 4, len(y))
    f = parametrize("0.5 + 1.2*x0", 1)
    idx = np.repeat(np.arange(len(y)), k)
    # replication changes the quantile knots of the splines, so the two are close and not equal
    a = weighted_control_function_deviation(f, X, y, Z, k.astype(float))
    b = control_function_deviation(f, X[idx], y[idx], Z[idx])
    assert abs(a["dev"] - b["dev"]) < 0.05 and a["dev"] > 0.1 and b["dev"] > 0.1


def test_true_form_passes_and_clusters_accepted():
    X, y, Z = _data()
    w = np.exp(np.random.default_rng(2).normal(size=len(y)))
    f = parametrize("1.0 + 2.0*log(x0)", 1)
    out = weighted_control_function_deviation(f, X, y, Z, w, clusters=np.arange(len(y)) // 5)
    assert out["dev"] < 0.10 and np.isfinite(out["stat"])
