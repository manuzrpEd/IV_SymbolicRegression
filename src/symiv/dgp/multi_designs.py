"""Designs with d endogenous regressors that differ from `symiv.dgp.multi` in the distributions, the first stage and the
way in which the control-function condition holds or fails. One instrument per regressor.

    base   the design of `symiv.dgp.multi`, called as it is (normal variables, linear first stage in logs, the
           confounder linear in the first-stage shocks). The control-function condition holds.

    skew   z_j      a gamma(4) variable centred and scaled to unit variance (skewness 1), correlation by a normal copula
           log X_j  = pi h(z_j) + v_j,  h(z) = atan(1.5 z) centred and scaled to unit variance (a first stage that
                    saturates)
           v_j      Student t with 8 degrees of freedom scaled to unit variance, correlation by a normal copula
           u        = rho sum_j c_j / sd(sum_j c_j) + sigma eps,  c_j = v_j + 0.4 (v_j^2 - 1),  eps Student t(6) scaled
                    to unit variance, independent of the rest
           E[u | X, Z] is an additive function of the shocks v_j, nonlinear in each: the control-function condition holds.

    hfs    z, nu, eps normal as in `base`;  log X_j = pi z_j + v_j,  v_j = nu_j exp(a z_j - a^2), a = 0.35
           u        = rho sum_j nu_j / sd(sum_j nu_j) + sigma eps
           The first stage is heteroskedastic, E[v_j | Z] = 0 and v_j has unit variance. E[u | Z] = 0, so the instruments
           are valid, but E[u | X, Z] depends on v_j exp(-a z_j + a^2) and not on v_j alone: the condition fails.

In all three the instruments are valid (u has mean zero given Z), log X_j has variance pi^2 + 1 and u has variance
rho^2 + sigma^2. In `skew` the first-stage R^2 of log X_j on a flexible function of z_j is pi^2 / (pi^2 + 1); on z_j
linearly it is smaller. The centring and scaling constants of h and the variance of the sum of the c_j are computed by
quadrature and, for the correlations after the copula, from a fixed auxiliary sample (`_constants`), so they do not depend
on the sample.

Seeds: as in `symiv.dgp.multi`, the text `tag|law|design|d|n|index|purpose` hashed by SHA-256.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy import stats

from symiv.dgp.designs import Sample
from symiv.dgp.laws import Law
from symiv.dgp.multi import MULTI_DEFAULTS, _equicorrelated, hashed_seed, simulate_multi

DESIGNS = ("base", "skew", "hfs")
GAMMA_SHAPE, T_V, T_EPS = 4.0, 8.0, 6.0
H_SLOPE, CONF_CURV, HFS_A = 1.5, 0.4, 0.35


def _gamma(g: np.ndarray) -> np.ndarray:
    """Standard normal -> centred gamma(GAMMA_SHAPE) with unit variance, by the normal copula."""
    return (stats.gamma.ppf(stats.norm.cdf(g), GAMMA_SHAPE) - GAMMA_SHAPE) / np.sqrt(GAMMA_SHAPE)


def _student(g: np.ndarray, df: float) -> np.ndarray:
    return stats.t.ppf(stats.norm.cdf(g), df) / np.sqrt(df / (df - 2.0))


def _conf_term(v: np.ndarray) -> np.ndarray:
    return v + CONF_CURV * (v**2 - 1.0)


@lru_cache(maxsize=None)
def _h_moments() -> tuple[float, float]:
    p = (np.arange(200_000) + 0.5) / 200_000
    z = (stats.gamma.ppf(p, GAMMA_SHAPE) - GAMMA_SHAPE) / np.sqrt(GAMMA_SHAPE)
    h = np.arctan(H_SLOPE * z)
    return float(h.mean()), float(h.std())


@lru_cache(maxsize=None)
def _conf_sd(d: int, corr_v: float) -> float:
    """sd of sum_j c_j: the variance of one term by quadrature, the covariance of two from 2,000,000 fixed draws."""
    p = (np.arange(200_000) + 0.5) / 200_000
    var = float(np.var(_conf_term(stats.t.ppf(p, T_V) / np.sqrt(T_V / (T_V - 2.0)))))
    if d == 1:
        return float(np.sqrt(var))
    g = _equicorrelated(np.random.default_rng(20261220), 2_000_000, 2, corr_v)
    c = _conf_term(_student(g, T_V))
    cov = float(np.cov(c.T)[0, 1])
    return float(np.sqrt(d * var + d * (d - 1) * cov))


def simulate_design(law: Law, n: int, index: int, design: str = "base", purpose: str = "sample", tag: str = "phase37", **params: float) -> Sample:
    """n observations of the design named `design` (module docstring) with the structural law `law`."""
    if design not in DESIGNS:
        raise ValueError(f"design must be one of {DESIGNS}, not {design!r}")
    if design == "base":
        return simulate_multi(law, n, index, "hom", purpose, tag, **params)
    allowed = {"pi", "rho", "sigma", "corr_z", "corr_v"}
    if set(params) - allowed:
        raise ValueError(f"the design has parameters {sorted(allowed)}, not {sorted(set(params) - allowed)}")
    p = {k: MULTI_DEFAULTS[k] for k in allowed} | params
    d = law.dim
    seed, text = hashed_seed(tag, law.name, design, d, n, index, purpose)
    rng = np.random.default_rng(seed)
    gz = _equicorrelated(rng, n, d, p["corr_z"])
    gv = _equicorrelated(rng, n, d, p["corr_v"])
    ge = rng.standard_normal(n)
    if design == "skew":
        Z, v = _gamma(gz), _student(gv, T_V)
        m, s = _h_moments()
        X = np.exp(p["pi"] * (np.arctan(H_SLOPE * Z) - m) / s + v)
        conf = _conf_term(v).sum(axis=1) / _conf_sd(d, p["corr_v"])
        u = p["rho"] * conf + p["sigma"] * _student(ge, T_EPS)
    else:
        Z = gz
        v = gv * np.exp(HFS_A * Z - HFS_A**2)
        X = np.exp(p["pi"] * Z + v)
        conf = gv.sum(axis=1) / np.sqrt(d * (1.0 + (d - 1) * p["corr_v"]))
        u = p["rho"] * conf + p["sigma"] * ge
    y = law(X) + u
    return Sample(y=y, X=X, Z=Z, law=law, design=f"{design}{d}", params=dict(p, cell=design, index=index, seed=seed, seed_text=text), hidden={"v": v, "u": u})


__all__ = ["DESIGNS", "simulate_design"]
