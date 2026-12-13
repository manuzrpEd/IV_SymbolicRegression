"""The control-function spline of `symiv.baselines.multi.fit_control_function` when some regressors are exogenous.

`fit_control_function` puts a spline in the first-stage residual V_j = t_j - A A' t_j of every regressor (t = log x,
A the orthonormal instrument matrix of the criterion). A regressor that is exogenous and is itself an instrument (or
lies in the span of the instrument basis) has V_j = 0 up to rounding (about 1e-14), and its spline, whose knots are
quantiles of that rounding noise, is a set of meaningless columns that the regression is free to use.

`fit_control_function_exog` keeps the residual splines of the endogenous regressors only. Everything else is that of
`fit_control_function`: the basis in t (all regressors, exogenous ones included), its grid of (J, q) and the rule that
chooses it (squared prediction error on 5 held-out folds), the folds, the 5-column spline in each residual, its
centring, and the estimate (the part in t). The grid keeps the (J, q) whose basis plus residual-spline columns are at
most n / 4, counting the residual splines of the endogenous regressors only. With `exogenous` empty the function
performs the computation of `fit_control_function` step by step and returns the same fit (tests/test_multi_exog.py).

The control-function condition is then E[u | X, Z] = sum over the endogenous j of h_j(V_j): an exogenous regressor
carries no control function. With every regressor exogenous the fit is a cross-validated spline regression of y on t.
"""

from __future__ import annotations

import numpy as np

from symiv.baselines.multi import CF_J_GRID, CF_JV, ControlFunctionFit, _Basis, _folds, _v_basis, n_basis_columns
from symiv.criteria import MomentCriterion
from symiv.criteria.instruments import as_2d


def fit_control_function_exog(X: np.ndarray, y: np.ndarray, crit: MomentCriterion, exogenous, folds: int = 5,
                              seed: int = 0) -> ControlFunctionFit:
    """The control-function regression of `symiv.baselines.multi.fit_control_function` with residual splines for the
    regressors not listed in `exogenous` (column indices of X) only (module docstring)."""
    T = np.log(as_2d(X))
    d = T.shape[1]
    exo = sorted({int(j) for j in exogenous})
    if any(j < 0 or j >= d for j in exo):
        raise ValueError(f"exogenous column indices must be in 0..{d - 1}, not {list(exogenous)}")
    endo = [j for j in range(d) if j not in exo]
    A = crit.A
    Te = T if not exo else T[:, endo]  # with no exogenous regressor, the very array of the original
    V = Te - A @ (A.T @ Te)
    fold = _folds(len(y), folds, seed)
    grid = [(J, q) for J in CF_J_GRID for q in ((0, 1, 2) if d > 1 else (0,))]
    grid = [g for g in grid if n_basis_columns(d, *g) + len(endo) * (CF_JV - 1) <= len(y) // 4]

    def v_basis(Vs):
        if not endo:
            return lambda Vn: np.empty((len(Vn), 0))
        return _v_basis(Vs, CF_JV)

    def design(basis, vb, idx):
        Bv = vb(V[idx])
        return basis(T[idx]), Bv

    def loss(g):
        total = 0.0
        for k in range(folds):
            tr, va = fold != k, fold == k
            basis, vb = _Basis.fit(T[tr], *g), v_basis(V[tr])
            Bt, Bv = design(basis, vb, tr)
            beta = np.linalg.lstsq(np.hstack([Bt, Bv]), y[tr], rcond=None)[0]
            Bt2, Bv2 = design(basis, vb, va)
            total += float(np.sum((y[va] - np.hstack([Bt2, Bv2]) @ beta) ** 2))
        return total

    losses = {g: loss(g) for g in grid}
    J, q = min(grid, key=losses.get)
    basis, vb = _Basis.fit(T, J, q), v_basis(V)
    Bt, Bv = basis(T), vb(V)
    mean_v = Bv.mean(axis=0)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - mean_v]), y, rcond=None)[0]
    return ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1], exogenous=exo, v_columns=int(Bv.shape[1])))
