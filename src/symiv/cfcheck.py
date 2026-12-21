"""A check of the control-function condition: the J test of the instruments' moments at the control-function spline.

The first step of `symiv.formula_cf.fit_formula` is the least-squares regression of y on a basis B(t) in t = log x and the
centred control columns C (`symiv.pcf.control`: the spline in the first-stage residuals). Its part in t, B(t) beta, is a formula
that is linear in its constants beta, estimated exactly as `symiv.pcf.fit_pcf` estimates a candidate. If the control-function
condition holds and the basis is correct, it satisfies the moments of the instruments, E[a(Z)(y - B(t) beta)] = 0, which hold
whether or not the condition does. The J test of `symiv.lackfit.formula_tests` then applies with the gradient G = B(t):

    score     A'(y - B(t) beta_hat)
    summands  m_i = a_i u_i - A'B (B~'B~)^+ q_i(B~),  B~ the columns of B after projecting out C, q_i the summand of
              `symiv.lackfit` (the regression error, the estimation of the first stage, the centring of C)
    J         the quadratic form of the score in the sample variance of the m_i (pseudo-inverse); chi-square with the rank

A rejection says that the spline violates moments that hold without the condition: the condition fails, or the basis is too
small to approximate f0. Unlike LM2 (`symiv.extcf`), the check does not look for one way in which the condition fails.

The computation is that of `symiv.lackfit.formula_tests`, step for step, with the linear form in place of a candidate; that
module is not changed. `naive` is the same quadratic form with m_i = a_i u_i (the first stage taken as known).

`moments_j` tests the moments alone, without the condition: Hansen's J of the linear sieve y = B(t) beta + u with E[A u] = 0,
estimated by two-step efficient GMM (2SLS, then the weight of its residuals, updated once; clusters allowed), chi-square with
K less the rank of A'B. With the same basis as the check it separates two reasons for a rejection by the check: if the
moments admit a function of the basis (`moments_j` does not reject) and the spline is not one (the check rejects), the
condition fails; if `moments_j` rejects too, no function of the basis satisfies the moments, and the check says nothing about
the condition in particular.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from symiv.baselines import multi as B
from symiv.criteria import MomentCriterion
from symiv.lackfit import _quadratic
from symiv.pcf import Control

__all__ = ["MomentsJ", "SplineJ", "moments_j", "spline_j"]


@dataclass
class MomentsJ:
    J: float
    df: int
    p: float
    columns: int
    beta: list  # the coefficients of the basis at the efficient estimate (empty when df <= 0)


def moments_j(Bt: np.ndarray, y: np.ndarray, crit: MomentCriterion, steps: int = 2) -> MomentsJ:
    """Hansen's J of the module docstring for the basis matrix `Bt` (n x columns, intercept included) at the sample.
    J and p are nan when the basis leaves no degree of freedom."""
    from scipy.stats import chi2

    A, y = crit.A, np.asarray(y, dtype=float)
    M, Ay = A.T @ Bt, A.T @ y
    df = int(crit.K - np.linalg.matrix_rank(M))
    if df <= 0:
        return MomentsJ(float("nan"), df, float("nan"), int(Bt.shape[1]), [])
    beta = np.linalg.lstsq(M, Ay, rcond=None)[0]
    for _ in range(steps):
        W = np.linalg.pinv(crit.variance(y - Bt @ beta), rcond=1e-12)
        beta = np.linalg.lstsq(M.T @ W @ M, M.T @ W @ Ay, rcond=None)[0]
    u = y - Bt @ beta
    g = A.T @ u
    J = float(g @ np.linalg.pinv(crit.variance(u), rcond=1e-12) @ g)
    return MomentsJ(J, df, float(chi2.sf(J, df)), int(Bt.shape[1]), [float(b) for b in beta])


@dataclass
class SplineJ:
    J: float
    df: int
    p: float
    naive: float
    naive_p: float


def spline_j(X: np.ndarray, y: np.ndarray, cf: B.ControlFunctionFit, ctrl: Control, crit: MomentCriterion) -> SplineJ:
    """The J test of the module docstring for the first step `cf` (`fit_control_function(X, y, crit, ...)`), with `ctrl` the
    control columns `symiv.pcf.control(X, crit)` of the same sample and `crit` its moment criterion (clusters allowed)."""
    y = np.asarray(y, dtype=float)
    Bt = cf.basis(np.log(B.as_2d(X)))
    V, A = ctrl.V, crit.A
    beta = np.linalg.lstsq(np.column_stack([ctrl.M(b) for b in Bt.T]), ctrl.M(y), rcond=None)[0]
    raw = y - Bt @ beta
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

    group = (lambda M: M) if crit.cluster_sum is None else (lambda M: np.asarray(crit.cluster_sum @ M))
    Gt = np.column_stack([ctrl.M(g) for g in Bt.T])
    infl = q(Gt) @ np.linalg.pinv(Gt.T @ Gt, rcond=1e-12)
    M = A * raw[:, None] - infl @ (Bt.T @ A)
    J, df, p = _quadratic(A.T @ raw, group(M))
    naive, _, naive_p = _quadratic(A.T @ raw, group(A * raw[:, None]))
    return SplineJ(float(J), int(df), float(p), float(naive), float(naive_p))
