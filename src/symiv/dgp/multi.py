"""A design with d endogenous regressors, for the curves over the number of regressors and the sample size.

    log X_j = pi * S_j + v_j,   S_j = (Z_j1 + ... + Z_jk) / sqrt(k (1 + (k - 1) corr_z)),   j = 1..d
    u       = rho * (v_1 + ... + v_d) / sqrt(d (1 + (d - 1) corr_v)) + sigma * eps
    y       = f0(X) + u * exp(het * zbar - het^2)           (the last factor is 1 when het = 0)

Z (n x d k) is standard normal with the same correlation `corr_z` between any two of its columns; v (n x d) is
standard normal with correlation `corr_v` between any two columns; eps is standard normal; zbar is the sum of the
columns of Z divided by its standard deviation. Each regressor has its own k instruments (k = 1 by default, as in
D1), S_j has unit variance, so log X_j has variance pi^2 + 1 for every d and k and the first-stage R^2 of each
regressor on its own instruments is pi^2 / (pi^2 + 1). The confounder has unit variance for every d, so the error has
the variance rho^2 + sigma^2 and its correlation with the sum of the first-stage shocks is the same for every d. With
het > 0 the conditional variance of the error grows with zbar, E[u | Z] = 0 still holds and the unconditional
variance of u is unchanged; E[u | X, Z] is then not a function of v alone, so the control-function condition fails.

d = 1, k = 1: log X = pi Z + v, u = rho v + sigma eps, times exp(het Z - het^2): the design D1 of
`symiv.dgp.designs`, with the same defaults (pi = 1, rho = 0.8, sigma = 0.5). What differs from `simulate("D1", ...)`:
(1) the seed of the generator is a hash, not the seed index itself, so the draws are other draws of the same
distribution; (2) for d > 1, D1 draws independent instruments and independent shocks, here they are correlated
(`corr_z` = `corr_v` = 0.3 by default: inputs of a production function move together), and the confounder is scaled
to unit variance (in D1 it is too, because the shocks are independent there).

Seeds. Every sample has its own generator, seeded with the first 8 bytes of the SHA-256 of the text
`tag|law|cell|d|n|index|purpose` (`hashed_seed`). Two samples that differ in the law, the cell, d, n, the seed index
or the purpose ("sample" or "fresh") are independent draws; the text and the integer are recorded in `Sample.params`.
"""

from __future__ import annotations

import hashlib

import numpy as np

from symiv.dgp.designs import Sample
from symiv.dgp.laws import Law

MULTI_DEFAULTS = dict(pi=1.0, rho=0.8, sigma=0.5, het=0.0, k=1, corr_z=0.3, corr_v=0.3)
CELLS = {"hom": dict(het=0.0), "het": dict(het=0.5)}


def hashed_seed(tag: str, law: str, cell: str, d: int, n: int, index: int, purpose: str = "sample") -> tuple[int, str]:
    """(seed, text): the seed is the first 8 bytes of SHA-256(text), as an unsigned integer."""
    text = f"{tag}|{law}|{cell}|{d}|{n}|{index}|{purpose}"
    return int.from_bytes(hashlib.sha256(text.encode("utf-8")).digest()[:8], "big"), text


def _equicorrelated(rng: np.random.Generator, n: int, m: int, corr: float) -> np.ndarray:
    """n x m standard normal columns with pairwise correlation `corr` (0 <= corr < 1): a common factor."""
    e = rng.standard_normal((n, m))
    if m == 1 or corr == 0.0:
        return e
    return np.sqrt(corr) * rng.standard_normal((n, 1)) + np.sqrt(1.0 - corr) * e


def simulate_multi(law: Law, n: int, index: int, cell: str = "hom", purpose: str = "sample", tag: str = "phase25",
                   **params: float) -> Sample:
    """n observations of the design of the module docstring with the structural law `law` (law.dim regressors).
    `cell` names an entry of CELLS; `params` overrides MULTI_DEFAULTS; `index` is the seed index of the sample."""
    unknown = set(params) - set(MULTI_DEFAULTS)
    if unknown:
        raise ValueError(f"the design has parameters {sorted(MULTI_DEFAULTS)}, not {sorted(unknown)}")
    p = {**MULTI_DEFAULTS, **CELLS[cell], **params}
    d, k = law.dim, int(p["k"])
    seed, text = hashed_seed(tag, law.name, cell, d, n, index, purpose)
    rng = np.random.default_rng(seed)
    Z = _equicorrelated(rng, n, d * k, p["corr_z"])
    v = _equicorrelated(rng, n, d, p["corr_v"])
    eps = rng.standard_normal(n)
    S = Z.reshape(n, d, k).sum(axis=2) / np.sqrt(k * (1.0 + (k - 1) * p["corr_z"]))
    X = np.exp(p["pi"] * S + v)
    conf = v.sum(axis=1) / np.sqrt(d * (1.0 + (d - 1) * p["corr_v"]))
    u = p["rho"] * conf + p["sigma"] * eps
    if p["het"]:
        m = d * k
        zbar = Z.sum(axis=1) / np.sqrt(m * (1.0 + (m - 1) * p["corr_z"]))
        u = u * np.exp(p["het"] * zbar - p["het"] ** 2)
    y = law(X) + u
    return Sample(y=y, X=X, Z=Z, law=law, design=f"M{d}", params=dict(p, cell=cell, index=index, seed=seed, seed_text=text),
                  hidden={"v": v, "u": u})
