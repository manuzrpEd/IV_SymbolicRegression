"""The reduced-form check of `symiv.reduced_form` with observation weights (survey expansion factors).

`control_function_deviation` of `reduced_form.py` is a chain of least-squares projections and a root mean square
over the sample. Here every projection is a weighted least-squares projection and every sample mean a weighted
mean, with weights w normalized to mean one:

- the first stage of log X on the spline basis of Z is weighted, and so is its residual v;
- the nuisance space (first-stage basis, spline in v, gradient of the formula in its constants) is partialled out
  of the spline in log X and of the residual y - f(X) by weighted projections;
- the deviation is sqrt(weighted mean of (W b)^2 minus the noise correction) over the weighted standard deviation
  of the fitted function, the population analogue of the unweighted quantity for the population that the weights
  represent;
- the Wald statistic uses the sandwich variance of the weighted regression, heteroskedasticity-robust, or
  cluster-robust when `clusters` is given (sums of the weighted scores within a cluster).

Implementation: all columns and the residual are multiplied by sqrt(w) and the unweighted algebra is applied; the
weighted mean of (W b)^2 is then the plain mean of the squared scaled fitted values. The knots of the three
spline bases are unweighted sample quantiles, as in the unweighted check (they define the bases, not the
estimand). With w constant and no clusters the function returns what `control_function_deviation` returns.
The threshold of 0.10 used by the amended verdict was set for the unweighted check; no simulation has examined
the weighted one.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import chi2

from .expressions import ParametricForm
from .reduced_form import _gradient, _residual, _spline


def weighted_control_function_deviation(f: ParametricForm, X: np.ndarray, y: np.ndarray, Z: np.ndarray, w: np.ndarray | None = None,
                                        theta: np.ndarray | None = None, clusters: np.ndarray | None = None, columns_x: int = 6,
                                        columns_v: int = 6, columns_z: int = 8) -> dict:
    """Weighted version of `control_function_deviation` (module docstring). Returns dict(dev, stat, df, p)."""
    X = np.asarray(X, dtype=float).reshape(len(y), -1)
    if X.shape[1] != 1:
        raise ValueError("the check is defined for one regressor")
    n = len(y)
    w = np.ones(n) if w is None else np.asarray(w, dtype=float) / np.mean(w)
    if np.any(w <= 0):
        raise ValueError("weights must be positive")
    sw = np.sqrt(w)
    theta = np.asarray(f.values if theta is None else theta, dtype=float)
    fx = f(X, theta)
    mean_f = np.average(fx, weights=w) if np.all(np.isfinite(fx)) else np.nan
    sd_f = float(np.sqrt(np.average((fx - mean_f) ** 2, weights=w))) if np.isfinite(mean_f) else 0.0
    if not np.all(np.isfinite(fx)) or sd_f == 0:
        return dict(dev=float("inf"), stat=float("inf"), df=0, p=0.0)
    t, u = np.log(X[:, 0]), y - fx
    Z = np.asarray(Z, dtype=float).reshape(n, -1)
    Bz = np.column_stack([np.ones(n)] + [_spline(Z[:, j], columns_z) for j in range(Z.shape[1])])
    v = _residual(sw * t, sw[:, None] * Bz) / sw  # the weighted first-stage residual, in the original units
    nuisance = [Bz, _spline(v, columns_v)]
    grad = _gradient(f, X, theta)
    if grad is not None:
        nuisance.append(grad[:, np.isfinite(grad).all(axis=0)])
    N = sw[:, None] * np.column_stack(nuisance)
    U, s, _ = np.linalg.svd(_residual(sw[:, None] * _spline(t, columns_x), N), full_matrices=False)
    keep = s > 1e-6 * s[0]
    W = U[:, keep] * s[keep]
    uN = _residual(sw * u, N)
    b = np.linalg.lstsq(W, uN, rcond=None)[0]
    e = uN - W @ b
    G = np.linalg.inv(W.T @ W)
    if clusters is None:
        meat = (W * e[:, None] ** 2).T @ W
    else:
        _, codes = np.unique(np.asarray(clusters), return_inverse=True)
        S = np.zeros((codes.max() + 1, W.shape[1]))
        np.add.at(S, codes, W * e[:, None])
        meat = S.T @ S
    V = G @ meat @ G
    stat, df = float(b @ np.linalg.solve(V, b)), int(keep.sum())
    dev2 = float(np.mean((W @ b) ** 2) - np.trace(V @ (W.T @ W)) / n)
    return dict(dev=float(np.sqrt(max(dev2, 0.0)) / sd_f), stat=stat, df=df, p=float(chi2.sf(stat, df)))
