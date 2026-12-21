"""Designs with d endogenous regressors in which the control-function condition holds or fails in graded and in new ways.
One instrument per regressor. In every design the instruments are valid (E[u | Z] = 0), log X_j has variance pi^2 + 1 and
the confounder `conf` has unit variance, so u has variance rho^2 + sigma^2.

    base   `symiv.dgp.multi` called as it is (normal variables, log X_j = pi z_j + v_j, conf = the scaled sum of the v_j);
           `pi` and `sigma` can be changed. The condition holds.
    hfs    as in `symiv.dgp.multi_designs` with the strength `a` a parameter: v_j = nu_j exp(a z_j - a^2), log X_j = pi z_j + v_j,
           conf = the scaled sum of the nu_j. E[u | X, Z] depends on v_j exp(-a z_j + a^2): the condition fails, the more
           the larger a (a = 0 is `base`; `multi_designs` uses a = 0.35).
    zdep   v_j normal, log X_j = pi z_j + v_j, conf = sum_j v_j s(z_j) / sd with s(z) = 1 + b sin(2 z): the confounding of a
           regressor varies with its instrument, and not monotonically. E[u | Z] = 0 because E[v_j | Z] = 0. E[u | X, Z] is not a
           function of v alone: the condition fails. Its products v_j z_k and v_j (z_k^2 - 1), which the test LM2 of
           `symiv.extcf` looks for, explain little of it (the correlation of sin(2z) with z is 0.27, with z^2 - 1 zero).
    inter  (d >= 2) v_j normal, log X_j = pi z_j + v_j, conf = (sum_j v_j + b (v_1 v_2 - corr_v)) / sd: the shocks of the first
           two regressors interact in the confounder. E[u | X, Z] = E[u | v] is a function of v, but not an additive one, so
           the control-function condition of the procedure (additive in the v_j) fails; a control function in (v_1, v_2)
           jointly would hold.

z and v are standard normal with correlations `corr_z` and `corr_v` between any two columns, eps standard normal and independent.
The standard deviations of the confounders of zdep and inter are exact for inter (the cross moments of normal variables) and,
for zdep, computed from a fixed auxiliary sample of 2,000,000 draws (`_zdep_sd`), so they do not depend on the sample.

Seeds: as in `symiv.dgp.multi`, the text `tag|law|design|d|n|index|purpose` hashed by SHA-256 (`hashed_seed`).
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from symiv.dgp.designs import Sample
from symiv.dgp.laws import Law
from symiv.dgp.multi import MULTI_DEFAULTS, _equicorrelated, hashed_seed, simulate_multi

DESIGNS = ("base", "hfs", "zdep", "inter")
DEFAULTS = dict(pi=MULTI_DEFAULTS["pi"], rho=MULTI_DEFAULTS["rho"], sigma=MULTI_DEFAULTS["sigma"], corr_z=MULTI_DEFAULTS["corr_z"],
                corr_v=MULTI_DEFAULTS["corr_v"], a=0.35, b=None)
B_DEFAULT = {"zdep": 0.8, "inter": 1.0}


def s_of(z: np.ndarray, b: float) -> np.ndarray:
    return 1.0 + b * np.sin(2.0 * z)


@lru_cache(maxsize=None)
def _zdep_sd(d: int, b: float, corr_z: float, corr_v: float) -> float:
    """sd of sum_j v_j s(z_j): v independent of z, so the variance is sum_jk corr(v_j, v_k) E[s(z_j) s(z_k)]."""
    g = _equicorrelated(np.random.default_rng(20261221), 2_000_000, 2, corr_z)
    s = s_of(g, b)
    ss, sc = float(np.mean(s[:, 0] ** 2)), float(np.mean(s[:, 0] * s[:, 1]))
    return float(np.sqrt(d * ss + d * (d - 1) * corr_v * sc))


def simulate38(law: Law, n: int, index: int, design: str = "base", purpose: str = "sample", tag: str = "phase38", **params: float) -> Sample:
    """n observations of the design named `design` (module docstring) with the structural law `law`."""
    if design not in DESIGNS:
        raise ValueError(f"design must be one of {DESIGNS}, not {design!r}")
    if set(params) - set(DEFAULTS):
        raise ValueError(f"the designs have parameters {sorted(DEFAULTS)}, not {sorted(set(params) - set(DEFAULTS))}")
    d = law.dim
    if design == "base":
        if set(params) - {"pi", "sigma"}:
            raise ValueError("base takes pi and sigma only")
        return simulate_multi(law, n, index, "hom", purpose, tag, **params)
    if design == "inter" and d < 2:
        raise ValueError("inter needs at least two regressors")
    p = dict(DEFAULTS) | params
    if p["b"] is None:
        p["b"] = B_DEFAULT.get(design)
    seed, text = hashed_seed(tag, law.name, design, d, n, index, purpose)
    rng = np.random.default_rng(seed)
    Z = _equicorrelated(rng, n, d, p["corr_z"])
    g = _equicorrelated(rng, n, d, p["corr_v"])
    eps = rng.standard_normal(n)
    base_sd = np.sqrt(d * (1.0 + (d - 1) * p["corr_v"]))
    if design == "hfs":
        a = p["a"]
        v = g * np.exp(a * Z - a**2)
        conf = g.sum(axis=1) / base_sd
    elif design == "zdep":
        v = g
        conf = (v * s_of(Z, p["b"])).sum(axis=1) / _zdep_sd(d, float(p["b"]), float(p["corr_z"]), float(p["corr_v"]))
    else:
        v = g
        c = p["corr_v"]
        conf = (v.sum(axis=1) + p["b"] * (v[:, 0] * v[:, 1] - c)) / np.sqrt(base_sd**2 + p["b"] ** 2 * (1.0 + c**2))
    X = np.exp(p["pi"] * Z + v)
    u = p["rho"] * conf + p["sigma"] * eps
    y = law(X) + u
    return Sample(y=y, X=X, Z=Z, law=law, design=f"{design}{d}", params=dict(p, cell=design, index=index, seed=seed, seed_text=text), hidden={"v": v, "u": u})


__all__ = ["DESIGNS", "DEFAULTS", "simulate38", "s_of"]
