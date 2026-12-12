"""A compositional library of candidate forms, built without a search.

Every form is an aggregator applied to one univariate block per regressor, f = A(g_1(x_1), ..., g_d(x_d)); every
numeric constant is a float, so `symiv.expressions.parametrize` makes each one free, as it does for a formula of
the search. The forms are candidates like any other: they are refitted by GMM and compete under the same criterion.

Blocks g(x) (shape only; a scale is supplied by the aggregator):
    lin    x                 pow    x^b               log    log(x)           slog   log(x + c)
    sat    x / (x + c)       exp    exp(b x)          spow   (x + c)^b
Aggregators, d >= 2:
    sum    a0 + sum_j a_j g_j                        prod   a prod_j g_j
    ces    (sum_j a_j g_j)^s                         max    a0 + a Max(g_1, k_2 g_2 + e_2, ...)
    min    a0 - a Max(-g_1, -k_2 g_2 - e_2, ...)     (= a0 + a min(g_1, k_2 g_2 + e_2, ...))
  7^d choices of blocks times 5 aggregators: 245 forms for d = 2, 1,715 for d = 3.
One regressor (`forms(1)`):
    one block      a g(x) and a0 + a g(x)
    two blocks     a0 + a_1 g(x) + a_2 h(x) and a g(x) h(x), g and h different blocks
    compositions   a0 + a G(h(x)), with the outer block G one of pow, log, slog, sat, exp, spow applied to the inner
                   block h in place of x
  Forms whose constants are not locally identified on a reference sample (log(x^b) is b log x; the product of two
  powers is a power) are dropped by `identified`, which the library applies when it is built for one regressor.

What the library contains by construction is decided by its definition, not by a claim: `phase25_generation.py
--part contain` tests every law of its test bed against every form.

`prescreen` ranks the forms by a nonlinear least-squares fit to a target (a first-step nonparametric IV estimate of
the function, or the outcome) and returns the best with their fitted constants, which are then the starting values
of the GMM refit. The criterion of the ranking is n log(RSS / n) + p log n.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import combinations, product

import numpy as np
import sympy as sp

from symiv._lsq import robust_least_squares
from symiv.expressions import ParametricForm, parametrize

BLOCKS = {
    "lin": "{x}",
    "pow": "{x}**0.5",
    "log": "log({x})",
    "slog": "log({x} + 1.5)",
    "sat": "{x}/({x} + 1.5)",
    "exp": "exp(0.1*{x})",
    "spow": "({x} + 1.5)**0.5",
}
OUTER = ("pow", "log", "slog", "sat", "exp", "spow")
AGGREGATORS = ("sum", "prod", "ces", "max", "min")


def block(name: str, x: str) -> str:
    return BLOCKS[name].format(x=x)


def aggregate(agg: str, parts: list[str]) -> str:
    if agg == "sum":
        return "0.5 + " + " + ".join(f"0.7*{p}" for p in parts)
    if agg == "prod":
        return "1.5*" + "*".join(f"({p})" for p in parts)
    if agg == "ces":
        return "(" + " + ".join(f"0.7*{p}" for p in parts) + ")**1.2"
    rest = [f"0.7*{p} + 0.3" for p in parts[1:]]
    if agg == "max":
        return f"0.5 + 0.7*Max({parts[0]}, " + ", ".join(rest) + ")"
    if agg == "min":
        return f"0.5 - 0.7*Max(-({parts[0]}), " + ", ".join(f"-({r})" for r in rest) + ")"
    raise ValueError(agg)


def identified(expr: str, d: int, X: np.ndarray, tol: float = 1e-4) -> bool:
    """The constants of the form are locally identified at their placeholder values on the rows of X: the Jacobian
    with unit columns has a smallest singular value above `tol` times the largest."""
    f = parametrize(expr, d)
    p = f.n_constants
    if p == 0:
        return True
    h = 1e-5
    with np.errstate(all="ignore"):
        J = np.column_stack([(f(X, f.values + h * np.eye(p)[j]) - f(X, f.values - h * np.eye(p)[j])) / (2 * h) for j in range(p)])
    if not np.all(np.isfinite(J)):
        return False
    norm = np.linalg.norm(J, axis=0)
    if np.any(norm == 0):
        return False
    sv = np.linalg.svd(J / norm, compute_uv=False)
    return bool(sv[-1] > tol * sv[0])


@lru_cache(maxsize=None)
def forms(d: int) -> dict[str, str]:
    """Name -> formula in x0..x{d-1}. Names: `sum(pow,log)`, `comp(exp,spow)`, `one(sat)`, `one0(sat)`."""
    out: dict[str, str] = {}
    if d >= 2:
        for names in product(BLOCKS, repeat=d):
            parts = [block(b, f"x{j}") for j, b in enumerate(names)]
            for agg in AGGREGATORS:
                out[f"{agg}({','.join(names)})"] = aggregate(agg, parts)
        return out
    x = "x0"
    for b in BLOCKS:
        out[f"one({b})"] = f"1.5*{block(b, x)}"
        out[f"one0({b})"] = f"0.5 + 0.7*{block(b, x)}"
    for g, h in combinations(BLOCKS, 2):
        out[f"sum({g},{h})"] = f"0.5 + 0.7*{block(g, x)} + 0.4*{block(h, x)}"
        out[f"prod({g},{h})"] = f"1.5*({block(g, x)})*({block(h, x)})"
    for g in OUTER:
        for h in BLOCKS:
            if h != "lin":
                out[f"comp({g},{h})"] = f"0.5 + 0.7*{block(g, '(' + block(h, x) + ')')}"
    rng = np.random.default_rng(20270103)
    X = np.exp(np.sqrt(2.0) * rng.standard_normal((400, 1)))
    keep: dict[str, str] = {}
    seen: set[str] = set()
    for name, e in out.items():
        key = str(sp.sympify(e))
        if key not in seen and identified(e, 1, X):
            keep[name] = e
            seen.add(key)
    return keep


@lru_cache(maxsize=None)
def parametric_forms(d: int) -> dict[str, ParametricForm]:
    return {name: parametrize(e, d) for name, e in forms(d).items()}


def fit_least_squares(f: ParametricForm, X: np.ndarray, target: np.ndarray, starts: int = 2, seed: int = 0, bound: float = 10.0,
                      max_nfev: int = 60) -> tuple[np.ndarray, float]:
    """(constants, RSS) of the least-squares fit of the form to `target`, constants within +-bound; the first start is
    the placeholder constants, the others perturb them. RSS is infinite if no start gives a finite fit."""
    rng = np.random.default_rng(seed)
    p = f.n_constants

    def resid(theta):
        r = f(X, theta) - target
        return np.where(np.isfinite(r), r, 1e6)

    best, best_rss = np.asarray(f.values, dtype=float), np.inf
    for k in range(starts):
        x0 = f.values if k == 0 else f.values * (1 + 0.5 * rng.standard_normal(p)) + 0.3 * rng.standard_normal(p)
        fit = robust_least_squares(resid, np.clip(x0, -bound + 1e-6, bound - 1e-6), bounds=(-bound, bound), max_nfev=max_nfev)
        if fit is None:
            continue
        rss = float(2 * fit.cost)
        if np.all(np.isfinite(f(X, fit.x))) and rss < best_rss:
            best, best_rss = fit.x, rss
    return best, best_rss


STAGE_FROM, STAGE_KEEP, STAGE_POINTS, STAGE_NFEV = 400, 250, 300, 20


def prescreen(d: int, X: np.ndarray, target: np.ndarray, top: int = 40, starts: int = 2, seed: int = 0, max_points: int = 1000) -> list[dict]:
    """The `top` forms of the library by n log(RSS / n) + p log n of a least-squares fit to `target`, best first:
    dict(name, expr with the fitted constants, rss, p, ic). At most `max_points` rows are used (a random subset).
    A library of more than STAGE_FROM forms (d = 3) is first ranked by a short fit (one start, STAGE_NFEV function
    evaluations, STAGE_POINTS rows), and only its best STAGE_KEEP forms get the full fit, started at the constants
    of the short fit and at the placeholder constants."""
    X, target = np.asarray(X, dtype=float), np.asarray(target, dtype=float)
    ok = np.isfinite(target)
    X, target = X[ok], target[ok]
    if len(target) > max_points:
        idx = np.random.default_rng(seed).choice(len(target), size=max_points, replace=False)
        X, target = X[idx], target[idx]
    n = len(target)
    floor = 1e-12 * float(np.sum((target - target.mean()) ** 2)) + 1e-300  # fits that are exact to rounding tie, and the fewer constants win
    lib = parametric_forms(d)
    names, warm = list(lib), {}
    if len(lib) > STAGE_FROM:
        sub = np.random.default_rng(seed + 1).choice(n, size=min(n, STAGE_POINTS), replace=False)
        m = len(sub)
        short = []
        for name, f in lib.items():
            theta, rss = fit_least_squares(f, X[sub], target[sub], 1, seed, max_nfev=STAGE_NFEV)
            if np.isfinite(rss):
                short.append((m * np.log(max(rss, floor) / m) + f.n_constants * np.log(m), name))
                warm[name] = theta
        names = [name for _, name in sorted(short)[:STAGE_KEEP]]
    rows = []
    for name in names:
        f = lib[name]
        theta, rss = fit_least_squares(f, X, target, starts, seed)
        if name in warm:
            f2 = ParametricForm(f.form, f.params, warm[name], f.variables)
            theta2, rss2 = fit_least_squares(f2, X, target, 1, seed)
            if rss2 < rss:
                theta, rss = theta2, rss2
        if not np.isfinite(rss):
            continue
        ic = n * np.log(max(rss, floor) / n) + f.n_constants * np.log(n)
        rows.append(dict(name=name, expr=str(f.expr(theta)), rss=rss, p=f.n_constants, ic=float(ic)))
    rows.sort(key=lambda r: r["ic"])
    return rows[:top]
