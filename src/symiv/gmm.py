"""GMM refit of a formula's constants, with Hansen's J statistic (README §6.3).

Two weights: one given by the caller and shared by every candidate formula (`pilot_weight`; the selection
statistic), or the efficient weight from the formula's own first-step residuals (two-step GMM; estimation and
inference for one formula).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from symiv._lsq import robust_least_squares
from symiv.criteria import MomentCriterion
from symiv.expressions import ParametricForm

_INVALID = 1e6  # residual used where a formula is undefined (log of a negative, overflow)


@dataclass
class GMMFit:
    theta: np.ndarray  # second-step estimate: the minimizer of J
    Q: float  # first-step criterion ||A'r||^2 / n, minimized
    J: float  # ||W A'r||^2 at theta, with W the given weight or the efficient weight from first-step residuals
    K: int  # number of moments
    p: int  # number of free constants

    @property
    def df(self) -> int:
        return self.K - self.p


def inverse_sqrt(S: np.ndarray, rtol: float = 1e-10) -> np.ndarray:
    """Symmetric S^{-1/2}, treating directions with tiny eigenvalues as absent."""
    w, V = np.linalg.eigh(S)
    keep = w > rtol * max(w.max(), 0.0)
    return (V[:, keep] / np.sqrt(w[keep])) @ V[:, keep].T


def efficient_weight_sqrt(crit: MomentCriterion, residuals: np.ndarray) -> np.ndarray:
    """S^{-1/2} for moments g_i = sqrt(n) A_i r_i, where S = (1/n) sum g_i g_i' = A' diag(r^2) A."""
    return inverse_sqrt((crit.A * residuals[:, None] ** 2).T @ crit.A)


def hansen_j(crit: MomentCriterion, residuals: np.ndarray, W_sqrt: np.ndarray) -> float:
    """J = n g' S^{-1} g with g = A'r / sqrt(n), i.e. ||S^{-1/2} A'r||^2."""
    m = W_sqrt @ crit.moments(residuals)
    return float(m @ m)


def fit_gmm(
    form: ParametricForm,
    X: np.ndarray,
    y: np.ndarray,
    crit: MomentCriterion,
    bound: float = 10.0,
    theta0: np.ndarray | None = None,
    n_starts: int = 4,
    seed: int = 0,
    weight: np.ndarray | None = None,
) -> GMMFit:
    """Refit the constants of `form` by GMM with |theta_j| <= bound.

    Step 1 minimizes Q_n (the criterion PySR searched with) from `theta0`
    (default: the form's own constants) and n_starts - 1 perturbed starts.
    Step 2 minimizes J = ||W A'r||^2. With `weight` = None, W is the efficient weight
    from step-1 residuals (two-step GMM) and the minimization starts at the step-1
    constants. With `weight` given (a K x K matrix W, e.g. from `pilot_weight`), the
    same W scores every formula, and the minimization starts at the step-1 constants
    and at `theta0`; the lower J is kept.
    """
    n, p = len(y), form.n_constants
    lo, hi = -bound, bound

    def residuals(theta):
        r = y - form(X, theta)
        return r if np.all(np.isfinite(r)) else None

    def scaled_moments(theta, W_sqrt):
        r = residuals(theta)
        if r is None:
            return np.full(W_sqrt.shape[0], _INVALID)
        return W_sqrt @ crit.moments(r)

    if p == 0:
        theta = np.empty(0)
        r = residuals(theta)
        if r is None:
            return GMMFit(theta, np.inf, np.inf, crit.K, 0)
        W_sqrt = efficient_weight_sqrt(crit, r) if weight is None else weight
        return GMMFit(theta, crit.value(r), hansen_j(crit, r, W_sqrt), crit.K, 0)

    rng = np.random.default_rng(seed)
    start = np.asarray(form.values if theta0 is None else theta0, dtype=float)
    starts = [start] + [start * (1 + 0.5 * rng.standard_normal(p)) + 0.1 * rng.standard_normal(p) for _ in range(n_starts - 1)]
    eps = 1e-9 * bound
    starts = [np.clip(s, lo + eps, hi - eps) for s in starts]

    identity = np.eye(crit.K) / np.sqrt(n)  # step 1: ||A'r / sqrt(n)||^2 = Q_n
    fits = [robust_least_squares(scaled_moments, s, args=(identity,), bounds=(lo, hi)) for s in starts]
    fits = [f for f in fits if f is not None]
    if not fits:
        return GMMFit(starts[0], np.inf, np.inf, crit.K, p)
    step1 = min(fits, key=lambda res: res.cost)
    r1 = residuals(step1.x)
    if r1 is None:
        return GMMFit(step1.x, np.inf, np.inf, crit.K, p)

    W_sqrt = efficient_weight_sqrt(crit, r1) if weight is None else weight
    best_theta, best_j = step1.x, hansen_j(crit, r1, W_sqrt)  # the first-step estimate, with J evaluated there
    for s in [step1.x] if weight is None else [step1.x, starts[0]]:
        step2 = robust_least_squares(scaled_moments, np.clip(s, lo + eps, hi - eps), args=(W_sqrt,), bounds=(lo, hi))
        if step2 is not None and (weight is None or 2 * step2.cost < best_j):
            best_theta, best_j = step2.x, 2 * step2.cost
    return GMMFit(best_theta, 2 * step1.cost, float(best_j), crit.K, p)


def pilot_weight(X: np.ndarray, y: np.ndarray, crit: MomentCriterion, kind: str = "robust", seed: int = 0) -> np.ndarray:
    """A weight W for `fit_gmm(..., weight=W)` that does not depend on the candidate formula.

    The residuals r of a sieve-2SLS fit of y on X (symiv.baselines.fit_sieve_iv) with the criterion's instruments
    stand in for the errors. kind = "robust": W = (A' diag(r^2) A)^{-1/2}, the heteroskedasticity-robust efficient
    weight. kind = "scalar": W = (sigma_hat^2 A'A)^{-1/2} with sigma_hat^2 the mean of r^2, the efficient weight under
    homoskedasticity; for orthonormal instruments it is I / sigma_hat and J = n Q_n / sigma_hat^2, one common scale.
    """
    from symiv.baselines.npiv import fit_sieve_iv  # here, not at the top: symiv.baselines imports symiv.selection

    r = y - fit_sieve_iv(X, y, crit, seed=seed)(X)
    if kind == "robust":
        return efficient_weight_sqrt(crit, r)
    if kind == "scalar":
        return inverse_sqrt(crit.A.T @ crit.A) / np.sqrt(np.mean(r ** 2))
    raise ValueError(f"kind must be 'robust' or 'scalar', not {kind!r}")
