"""Two tests of a formula estimated by the parametric control function (`symiv.pcf`), with the estimation of the first stage
and of the constants in their variances: the lack of fit against the control-function spline, and the J test.

The model is y = f(X; theta) + g(v) + e, g(v) = sum_j g_j(v_j), E[e | X, Z] = 0, E g(v) = 0. The fit uses the estimated
first-stage residuals v_hat_j = v_j - A A' v_j (A: the orthonormal instrument matrix), and C, the control columns in them,
centred in the sample. Notation: raw = y - f(X; theta_hat); delta the coefficients of raw on C and g_hat = C delta;
e_hat = raw - g_hat; M_C the projection off C; G the derivatives of f in theta at the estimate (constants at the bound and
non-finite columns left out) and Gt = M_C G; D_j = diag(g_j'(v_hat_j)), from the fitted control spline.

Both statistics are s' V^- s for a vector s that is a sum of one term per observation to first order. The estimated controls
leave in the residual the term sum_j D_j A A' v_j (a function of the instruments), less its mean, and the mean of g(v),
because the columns are centred in the sample. So for any fixed matrix H with M_C H = H,

    H' e  ->  sum_i q_i(H),   q_i(H) = H_i e_i + sum_j (Hc' D_j A) A_i v_ij + (H'1 / n) g(v_i),     Hc = H - its column means.

  lack of fit   s = U' e_hat, U an orthonormal basis of the residuals of B(t) on [G, C]; B(t) is the basis in t = log x that
                the nonparametric first step selected for the sample. The summands are q_i(U); the estimated constants do not
                enter to first order because U is orthogonal to G. The null is that the formula leaves nothing that the spline
                of the first step can find. Treating v_hat as data instead rejects true formulas too often (`naive`).
  J             s = A' raw, the sample moments of the instruments, which are valid whether or not the control-function
                condition holds. The summands are A_i raw_i - A'G (Gt'Gt)^{-1} q_i(Gt): the constants come from the
                control-function fit and not from these moments, so the degrees of freedom are the rank of V, at most K.

V is the sum of the outer products of the summands at the estimates (it allows heteroskedasticity); directions in which it
is zero to rounding (the constant, when the formula has an intercept) are dropped from V and from the count. Against chi2.
With a clustered criterion (`symiv.criteria.clustered`) the summands are first added up within each cluster, here and in the
variance of the constants.

A rejection by the first test says that the formula and the spline differ by more than sampling error UNDER the
control-function condition; it can also mean that the condition fails, since the two fits are then biased differently. A
rejection by the second says that the formula violates the moments of the instruments at constants estimated under that
condition. With no column left (a formula with as many free directions as the basis) the first test is not defined:
statistic 0, df 0, p 1.

The same summands give the variance of the constants, with the estimation of the first stage in it:
(Gt'Gt)^{-1} [sum_i q_i(Gt)' q_i(Gt)] (Gt'Gt)^{-1} (`theta_cov`; constants at the bound have the variance 0).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

from symiv.baselines import multi as B
from symiv.criteria import MomentCriterion
from symiv.expressions import ParametricForm
from symiv.pcf import Control

SV_TOL = 1e-8
RANK_TOL = 1e-10


@dataclass
class FormulaTests:
    lof: float
    lof_df: int
    lof_p: float
    J: float
    J_df: int
    J_p: float
    naive: float  # the lack-of-fit statistic that takes the first-stage residuals as data
    naive_p: float
    theta_cov: np.ndarray  # p x p


def gradient(form: ParametricForm, theta: np.ndarray, X: np.ndarray, bound: float = 10.0) -> tuple[np.ndarray, list[int]]:
    """d f / d theta by central differences and the constants they belong to; constants at the bound and non-finite columns are
    left out (n x 0 possible)."""
    cols, free = [], []
    for j in range(len(theta)):
        if abs(theta[j]) >= bound - 1e-6:
            continue
        h = np.zeros(len(theta))
        h[j] = 1e-6 * (1.0 + abs(theta[j]))
        g = (form(X, theta + h) - form(X, theta - h)) / (2 * h[j])
        if np.all(np.isfinite(g)):
            cols.append(g)
            free.append(j)
    return (np.column_stack(cols) if cols else np.empty((len(X), 0))), free


def _quadratic(s: np.ndarray, M: np.ndarray) -> tuple[float, int, float]:
    """s' (M'M)^- s, the rank used, and the chi-squared p-value."""
    if not len(s):
        return 0.0, 0, 1.0
    w, v = np.linalg.eigh(M.T @ M)
    keep = w > RANK_TOL * max(w[-1], 1e-300)
    z = v[:, keep].T @ s
    stat, df = float(np.sum(z**2 / w[keep])), int(keep.sum())
    return stat, df, float(stats.chi2.sf(stat, df))


def formula_tests(form: ParametricForm, theta: np.ndarray, X: np.ndarray, y: np.ndarray, ctrl: Control, crit: MomentCriterion,
                  basis: np.ndarray, bound: float = 10.0) -> FormulaTests:
    """The two tests of the module docstring. `ctrl` is `symiv.pcf.control(X, crit)`; `basis` is the matrix B(t) of the first
    step at the sample, its intercept included: `cf.basis(np.log(X))` for the `ControlFunctionFit` cf."""
    theta = np.asarray(theta, dtype=float)
    n, V, A = len(y), ctrl.V, crit.A
    raw = y - form(X, theta)
    e = ctrl.M(raw)
    delta = np.linalg.lstsq(ctrl.C, raw, rcond=None)[0]
    g_hat = raw - e
    spline = B._v_basis(V, B.CF_JV)
    slopes = []
    for j in range(V.shape[1]):
        h = np.zeros(V.shape[1])
        h[j] = 1e-5 * V[:, j].std()
        slopes.append((spline(V + h) - spline(V - h)) @ delta / (2 * h[j]))

    def q(H: np.ndarray) -> np.ndarray:
        Hc = H - H.mean(axis=0)
        M = e[:, None] * H + g_hat[:, None] * H.mean(axis=0)
        for j, slope in enumerate(slopes):
            M += (A * V[:, [j]]) @ ((Hc * slope[:, None]).T @ A).T
        return M

    G, free = gradient(form, theta, X, bound)
    D = np.hstack([G, ctrl.C])
    U, sv, _ = np.linalg.svd(basis - D @ np.linalg.lstsq(D, basis, rcond=None)[0], full_matrices=False)
    U = U[:, sv > SV_TOL * np.linalg.svd(basis, compute_uv=False)[0]]
    group = (lambda M: M) if crit.cluster_sum is None else (lambda M: np.asarray(crit.cluster_sum @ M))
    s = U.T @ e
    lof, lof_df, lof_p = _quadratic(s, group(q(U)))
    naive, _, naive_p = _quadratic(s, group(e[:, None] * U))
    M = A * raw[:, None]
    cov = np.zeros((len(theta), len(theta)))
    if G.shape[1]:
        Gt = np.column_stack([ctrl.M(g) for g in G.T])
        infl = q(Gt) @ np.linalg.pinv(Gt.T @ Gt, rcond=1e-12)  # n x p: the influence of each observation on the constants
        M = M - infl @ (G.T @ A)
        total = group(infl)
        cov[np.ix_(free, free)] = total.T @ total
    J, J_df, J_p = _quadratic(A.T @ raw, group(M))
    return FormulaTests(lof, lof_df, lof_p, J, J_df, J_p, naive, naive_p, cov)


__all__ = ["FormulaTests", "formula_tests", "gradient"]
