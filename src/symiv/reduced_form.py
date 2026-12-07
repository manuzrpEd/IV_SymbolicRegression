"""A reduced-form check of a selected formula, under a control-function condition.

The identification report compares candidate formulas with one another, so it cannot see a feature of the law
that every candidate misses. The conditional mean of the outcome given the regressor can: it is estimated at the
rate of a regression, not at the rate of an ill-posed inverse problem. Under the control-function condition
E[u | X, Z] = h(V), with V the residual of a first-stage regression of log X on Z (Newey, Powell and Vella 1999),
the residual of the true structural function satisfies E[y - f0(X) | X, Z] = h(V): given V, nothing in X is left.

`control_function_deviation` regresses the residual of a fitted formula on a spline in log X after partialling
out (i) the first-stage basis in Z, (ii) a spline in the first-stage residual and (iii) the gradient of the
formula in its constants, which absorbs the estimation error of the constants. It returns the size of what the
spline in log X still explains, as a root mean square in standard deviations of the fitted function and corrected
for the noise of its own coefficients, and a heteroskedasticity-robust Wald statistic that it is zero.

The condition is stronger than the conditional moment restriction that the instruments give. Where it fails the
check can find a deviation that is not there; it is a diagnostic that withholds a verdict, and no estimate is
built on it.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import chi2
from sklearn.preprocessing import SplineTransformer

from .expressions import ParametricForm


def _spline(x: np.ndarray, columns: int) -> np.ndarray:
    return SplineTransformer(n_knots=columns - 2, degree=3, knots="quantile", extrapolation="linear",
                             include_bias=False).fit_transform(x.reshape(-1, 1))


def _residual(M: np.ndarray, B: np.ndarray) -> np.ndarray:
    return M - B @ np.linalg.lstsq(B, M, rcond=None)[0]


def _gradient(f: ParametricForm, X: np.ndarray, theta: np.ndarray) -> np.ndarray | None:
    cols = []
    for j in range(len(theta)):
        h = 1e-5 * max(1.0, abs(theta[j]))
        up, down = theta.copy(), theta.copy()
        up[j] += h
        down[j] -= h
        cols.append((f(X, up) - f(X, down)) / (2 * h))
    return np.column_stack(cols) if cols else None


def control_function_deviation(f: ParametricForm, X: np.ndarray, y: np.ndarray, Z: np.ndarray, theta: np.ndarray | None = None,
                               columns_x: int = 6, columns_v: int = 6, columns_z: int = 8) -> dict:
    """The part of y - f(X) that a spline in log X explains beyond the first stage, the control function and the
    gradient of f. One regressor. Returns dict(dev, stat, df, p): `dev` in standard deviations of f over the sample."""
    X = np.asarray(X, dtype=float).reshape(len(y), -1)
    if X.shape[1] != 1:
        raise ValueError("the check is defined for one regressor")
    theta = np.asarray(f.values if theta is None else theta, dtype=float)
    fx = f(X, theta)
    if not np.all(np.isfinite(fx)) or fx.std() == 0:
        return dict(dev=float("inf"), stat=float("inf"), df=0, p=0.0)
    n, t, u = len(y), np.log(X[:, 0]), y - fx
    Z = np.asarray(Z, dtype=float).reshape(n, -1)
    Bz = np.column_stack([np.ones(n)] + [_spline(Z[:, j], columns_z) for j in range(Z.shape[1])])
    v = _residual(t, Bz)
    nuisance = [Bz, _spline(v, columns_v)]
    grad = _gradient(f, X, theta)
    if grad is not None:
        nuisance.append(grad[:, np.isfinite(grad).all(axis=0)])
    N = np.column_stack(nuisance)
    U, s, _ = np.linalg.svd(_residual(_spline(t, columns_x), N), full_matrices=False)
    keep = s > 1e-6 * s[0]
    W = U[:, keep] * s[keep]  # the directions of the spline in log X that the nuisance terms do not span
    uN = _residual(u, N)
    b = np.linalg.lstsq(W, uN, rcond=None)[0]
    e = uN - W @ b
    G = np.linalg.inv(W.T @ W)
    V = G @ ((W * e[:, None] ** 2).T @ W) @ G
    stat, df = float(b @ np.linalg.solve(V, b)), int(keep.sum())
    dev2 = float(np.mean((W @ b) ** 2) - np.trace(V @ (W.T @ W)) / n)
    return dict(dev=float(np.sqrt(max(dev2, 0.0)) / fx.std()), stat=stat, df=df, p=float(chi2.sf(stat, df)))
