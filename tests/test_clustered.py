import numpy as np

from symiv.criteria import MomentCriterion, clustered


def test_clustered_variance():
    """Singleton clusters reproduce the independent estimate; one cluster per pair sums the pair's contributions."""
    rng = np.random.default_rng(0)
    A, r = rng.normal(size=(40, 3)), rng.normal(size=40)
    crit = MomentCriterion(A, "gmm")
    assert crit.cluster_sum is None
    assert np.allclose(clustered(crit, np.arange(40)).variance(r), crit.variance(r))
    pairs = np.repeat(np.arange(20), 2)
    g = (A * r[:, None]).reshape(20, 2, 3).sum(axis=1)
    assert np.allclose(clustered(crit, pairs).variance(r), g.T @ g)
