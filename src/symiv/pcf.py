"""A parametric control function: a candidate form estimated under the control-function condition. EXPLORATORY.

P's first step is the regression of y on a basis in t = log x and, per regressor, a spline in the first-stage residual
v_j of t_j on the instruments (`symiv.baselines.multi.fit_control_function`). Here the basis in t is replaced by a
candidate formula f(x; theta):

    y = f(X; theta) + sum_j g_j(v_j) + e,        g_j: the spline of P's first step in v_j (CF_JV - 1 = 4 columns per
                                                 regressor, quantile knots, linear outside the data), each column
                                                 centred in the sample; no intercept beside the formula's own

estimated by nonlinear least squares. For fixed theta the control part is linear, so it is projected out (variable
projection): with Q an orthonormal basis of the centred control columns and M = I - QQ', the estimate minimises
|M (y - f(X; theta))|^2 over |theta_j| <= bound (P's bound, 10), from each of the given starts; the lowest RSS is kept.
A theta at which the formula is not finite at some sample point has the residual 1e6 at every point (as `symiv.gmm`).

    BIC  = n ln(RSS / n) + p ln n                 (p: the constants of the formula; the control columns are the same
                                                  for every candidate and are left out)
    BICn = BIC + 0.5 nodes ln(9 + d)              (P's node term, `symiv.selection.structure_term`)

It is consistent only if E[u | X, Z] is an additive function of the residuals v_j, the condition of P's first step.
`extended=True` adds to the controls the products of `symiv.extcf.products` (v_j z_k and v_j (z_k^2 - 1)), centred.

No sample is trimmed (P trims none); the first-stage residuals are those of P's first step, V = T - A A'T with A the
orthonormal instrument matrix of the moment criterion.

Regressors listed in `exogenous` get no control spline: each is its own instrument, so its residual is rounding noise
(as in `symiv.baselines.multi_exog`).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from symiv._lsq import robust_least_squares
from symiv.baselines import multi as B
from symiv.criteria import MomentCriterion
from symiv.expressions import ParametricForm

INVALID = 1e6


@dataclass
class Control:
    Q: np.ndarray  # n x k, orthonormal columns spanning the centred control columns
    C: np.ndarray  # the centred control columns
    V: np.ndarray  # first-stage residuals of log x on the instruments, one column per endogenous regressor

    @property
    def k(self) -> int:
        return self.Q.shape[1]

    def M(self, v: np.ndarray) -> np.ndarray:
        return v - self.Q @ (self.Q.T @ v)


def control(X: np.ndarray, crit: MomentCriterion, Z: np.ndarray | None = None, extended: bool = False, exogenous=()) -> Control:
    """The control columns of the module docstring for the sample (X, Z) and the instrument matrix of `crit`."""
    T = np.log(B.as_2d(X))
    if len(exogenous):
        T = T[:, [j for j in range(T.shape[1]) if j not in set(exogenous)]]
        if not T.shape[1]:
            raise ValueError("at least one regressor must be endogenous")
    A = crit.A
    V = T - A @ (A.T @ T)
    Bv = B._v_basis(V, B.CF_JV)(V)
    C = Bv - Bv.mean(axis=0)
    if extended:
        from symiv.extcf import products

        P = products(V, B.as_2d(Z))
        C = np.hstack([C, P - P.mean(axis=0)])
    U, s, _ = np.linalg.svd(C, full_matrices=False)
    return Control(U[:, s > 1e-10 * s[0]], C, V)


@dataclass
class PCFFit:
    theta: np.ndarray
    rss: float
    p: int
    n: int
    start: int = -1  # index of the start that gave the estimate
    rss_starts: list = field(default_factory=list)
    nfev: int = 0
    capped: bool = False  # the start that gave the estimate stopped at `max_nfev`, not at a tolerance

    @property
    def ok(self) -> bool:
        return bool(np.isfinite(self.rss))

    @property
    def bic(self) -> float:
        return bic(self.rss, self.n, self.p)


def bic(rss: float, n: int, p: int) -> float:
    return float(n * np.log(rss / n) + p * np.log(n)) if np.isfinite(rss) and rss > 0 else float("inf")


def node_term(nodes: int, d: int) -> float:
    return 0.5 * nodes * float(np.log(9 + d))


def fit_pcf(form: ParametricForm, X: np.ndarray, y: np.ndarray, ctrl: Control, starts=None, bound: float = 10.0,
            max_nfev: int | None = None) -> PCFFit:
    """The estimate of the module docstring. `starts`: a list of constant vectors (default: the form's own).
    `max_nfev`: the largest number of function evaluations of a start (None: SciPy's default, 100 per constant); a start
    that stops there keeps the RSS it reached, which is then an upper bound of the minimum."""
    n, p = len(y), form.n_constants
    Q = ctrl.Q
    My = ctrl.M(y)

    def resid(theta):
        f = form(X, theta)
        if not np.all(np.isfinite(f)):
            return np.full(n, INVALID)
        return My - f + Q @ (Q.T @ f)

    def rss_at(theta):
        f = form(X, theta)
        if not np.all(np.isfinite(f)):
            return float("inf")
        r = My - f + Q @ (Q.T @ f)
        return float(r @ r)

    if p == 0:
        return PCFFit(np.empty(0), rss_at(np.empty(0)), 0, n, 0, [])
    starts = [form.values] if starts is None else list(starts)
    eps = 1e-9 * bound
    best = PCFFit(np.asarray(starts[0], float), float("inf"), p, n)
    for i, s in enumerate(starts):
        s = np.clip(np.where(np.isfinite(np.asarray(s, float)), np.asarray(s, float), 1.0), -bound + eps, bound - eps)
        res = robust_least_squares(resid, s, bounds=(-bound, bound), max_nfev=max_nfev)
        v = rss_at(res.x) if res is not None else float("inf")
        best.rss_starts.append(v)
        if res is not None:
            best.nfev += int(res.nfev)
        if v < best.rss:
            best.theta, best.rss, best.start, best.capped = res.x, v, i, bool(res.status == 0)
    return best


__all__ = ["Control", "PCFFit", "control", "fit_pcf", "bic", "node_term", "INVALID"]
