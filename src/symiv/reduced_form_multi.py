"""The reduced-form check of `symiv.reduced_form_stable` for d >= 1 regressors.

The condition. E[u | X, Z] = h_1(V_1) + ... + h_d(V_d), with V_j the residual of a first-stage regression of
log X_j on the instruments: an ADDITIVE control function. For d = 1 this is the condition of the one-regressor check.
For d > 1 it is stronger than the condition of Newey, Powell and Vella (1999), E[u | X, Z] = h(V_1, ..., V_d) with h
unrestricted: a spline in d residuals jointly is not affordable at the sample sizes of interest. It holds in a design
where the error is a linear combination of the first-stage shocks plus noise (the homoskedastic cell of
`symiv.dgp.multi`); it fails under heteroskedasticity in z, as the one-regressor condition does.

The computation is that of `control_function_deviation_stable`, with
  nuisance   an intercept and a spline in each instrument column (`columns_z`), a spline in each residual V_j
             (`columns_v`), and the gradient of the formula in its constants;
  test       a spline in each log X_j (`columns_x`) and, for d > 1, the products log X_i log X_j (i < j) of the
             centred logs: what the residual of the formula still has in X beyond the nuisance terms.
For d = 1 the function returns the value of `control_function_deviation_stable` (tests/test_multi.py).

Status. The threshold 0.10 of the amended verdict was chosen and evaluated with one regressor only. For d > 1 the
check runs, but its size and power have not been studied, and the number of nuisance and test columns (about
8 d + 6 d + p and 5 d + d (d - 1) / 2) is large at n = 250. It is a diagnostic to be recorded, not a rule to be relied on.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
from scipy.stats import chi2

from .expressions import ParametricForm
from .reduced_form import _gradient, _residual, _spline
from .reduced_form_stable import CONSTANT_GUARD, SPLINE_CUT, _nuisance_basis, _project_out


def control_function_deviation_multi(f: ParametricForm, X: np.ndarray, y: np.ndarray, Z: np.ndarray, theta: np.ndarray | None = None,
                                     columns_x: int = 6, columns_v: int = 6, columns_z: int = 8) -> dict:
    """Returns dict(dev, stat, df, p): `dev` in standard deviations of f over the sample (module docstring)."""
    y = np.asarray(y, dtype=float)
    n = len(y)
    X = np.asarray(X, dtype=float).reshape(n, -1)
    d = X.shape[1]
    theta = np.asarray(f.values if theta is None else theta, dtype=float)
    fx = np.asarray(f(X, theta), dtype=float)
    degenerate = dict(dev=float("inf"), stat=float("inf"), df=0, p=0.0)
    if fx.shape != (n,) or not np.all(np.isfinite(fx)) or float(fx.std()) <= CONSTANT_GUARD * float(y.std()):
        return degenerate
    T, u = np.log(X), y - fx
    Z = np.asarray(Z, dtype=float).reshape(n, -1)
    Bz = np.column_stack([np.ones(n)] + [_spline(Z[:, j], columns_z) for j in range(Z.shape[1])])
    V = np.column_stack([_residual(T[:, j], Bz) for j in range(d)])
    nuisance = [Bz] + [_spline(V[:, j], columns_v) for j in range(d)]
    grad = _gradient(f, X, theta)
    if grad is not None:
        nuisance.append(grad[:, np.isfinite(grad).all(axis=0)])
    test = [_spline(T[:, j], columns_x) for j in range(d)]
    Tc = T - T.mean(axis=0)
    test += [(Tc[:, i] * Tc[:, j])[:, None] for i, j in combinations(range(d), 2)]
    Q = _nuisance_basis(np.column_stack(nuisance))
    U, s, _ = np.linalg.svd(_project_out(np.column_stack(test), Q), full_matrices=False)
    U = U[:, s > SPLINE_CUT * s[0]]
    uN = _project_out(u, Q)
    a = U.T @ uN
    e = uN - U @ a
    M = (U * e[:, None] ** 2).T @ U
    df = int(U.shape[1])
    try:
        stat = float(a @ np.linalg.solve(M, a))
    except np.linalg.LinAlgError:
        stat = float("nan")
    dev2 = float(a @ a / n - np.trace(M) / n)
    return dict(dev=float(np.sqrt(max(dev2, 0.0)) / float(fx.std())), stat=stat, df=df, p=float(chi2.sf(stat, df)))
