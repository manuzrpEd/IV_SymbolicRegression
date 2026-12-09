"""The reduced-form check of `symiv.reduced_form`, computed stably.

`reduced_form.control_function_deviation` is left as it was coded, because five evaluations were run with it. Its
estimand is not changed here; its arithmetic is. What was found (experiments/phase22_checks/defect_a_*): the
nuisance matrix N of the check holds the first-stage basis in Z, a spline in the first-stage residual and the
finite-difference gradient of the formula in its constants. A gradient column often repeats a direction that N
already has (the gradient in an additive constant is the vector of ones, which the first-stage basis contains), but
it repeats it only up to the error of the finite difference, about 1e-11 relative. N then has, besides its true
directions, directions made of that rounding error, with singular values 1e-11 to 1e-7 of the largest. The original
projects on N by `numpy.linalg.lstsq` on the raw columns, whose cut on the singular values (machine epsilon times
the dimension, relative to the largest RAW singular value) keeps or drops those directions depending on the scale
of the columns and on the rounding of the run, and whose residuals are then wrong at 1e-7 to 1e-5 relative. That is
enough for the residualized spline in log X to keep a direction just above its own cut of 1e-6, and the deviation
moves: by up to 0.003 when the rows of the sample are merely put in another order, and across the threshold 0.10
of the amended verdict in a few runs.

What differs in `control_function_deviation_stable`:

1. The projection on the nuisance space. The columns of N are scaled to unit norm (a column that is zero on the
   sample, such as the gradient in a constant of an inactive branch of a Max, is dropped), an orthonormal basis Q of
   them is taken from the singular value decomposition, and the left singular vectors with a singular value at most
   1e-8 of the largest are dropped: these are the rounding-error directions of the finite difference, which carry
   no information about the nuisance space. The residual is M - Q Q'M, applied twice for orthogonality to rounding.
   The result does not depend on the scale of a column of N and is stable to the order of the rows.
2. The guard for a formula that is constant on the sample: sd(f) <= 1e-8 sd(y) in place of sd(f) == 0. A formula
   that is constant up to rounding has sd(f) of about 1e-16, not zero, and the original then returns a deviation of
   about 1e15; here it returns infinity, as for an exactly constant formula.
3. The last step is done in the orthonormal coordinates U of the residualized spline in log X (the directions with
   a singular value above 1e-6 of the largest, the cut of the original): a = U'e0, variance M = U' diag(e^2) U,
   statistic a'M^{-1}a, squared deviation (a'a - trace M)/n. These are the quantities of the original (W = U S,
   b = S^{-1} a) without the inversion of W'W, whose condition number is the square of that of the spline.

Not changed: the finite-difference gradient itself and its step, the three spline bases and their knots, the
first-stage regression of log X on the basis in Z (a well-conditioned regression, by `lstsq` as in the original),
the cut 1e-6 on the residualized spline, the noise correction and the definition of the deviation. Where N has no
rounding-error direction the function returns the value of the original to rounding.

Weights. With `weights` (survey expansion factors) every projection is a weighted least-squares projection and
every sample mean a weighted mean, by the construction of `symiv.reduced_form_weighted`: weights normalized to mean
one, all columns and the residual multiplied by sqrt(w), the unweighted algebra applied; the first-stage residual
is the weighted one; the deviation is in weighted standard deviations of the fitted function. `clusters` replaces
the heteroskedasticity-robust variance of the Wald statistic by the cluster-robust one (it enters the deviation
only through the noise correction, as in the weighted module). With `weights=None, clusters=None` the function is
the unweighted stable check.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import chi2

from .expressions import ParametricForm
from .reduced_form import _gradient, _residual, _spline

NUISANCE_CUT = 1e-8  # relative singular value below which a direction of the unit-norm nuisance columns is rounding error
SPLINE_CUT = 1e-6  # the cut of the original on the residualized spline in log X
CONSTANT_GUARD = 1e-8  # sd(f) <= CONSTANT_GUARD * sd(y): the formula is constant on the sample


def _nuisance_basis(N: np.ndarray, cut: float = NUISANCE_CUT) -> np.ndarray:
    """An orthonormal basis of the columns of N, each scaled to unit norm, without the directions whose singular
    value is at most `cut` times the largest."""
    norm = np.linalg.norm(N, axis=0)
    Ns = N[:, norm > 0] / norm[norm > 0]
    Q, sv, _ = np.linalg.svd(Ns, full_matrices=False)
    return Q[:, sv > cut * sv[0]]


def _project_out(M: np.ndarray, Q: np.ndarray) -> np.ndarray:
    R = M - Q @ (Q.T @ M)
    return R - Q @ (Q.T @ R)


def control_function_deviation_stable(f: ParametricForm, X: np.ndarray, y: np.ndarray, Z: np.ndarray, theta: np.ndarray | None = None,
                                      columns_x: int = 6, columns_v: int = 6, columns_z: int = 8, *, weights: np.ndarray | None = None,
                                      clusters: np.ndarray | None = None) -> dict:
    """`reduced_form.control_function_deviation` with a stable projection on the nuisance space (module docstring).
    One regressor. Returns dict(dev, stat, df, p): `dev` in standard deviations of f over the sample."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float).reshape(len(y), -1)
    if X.shape[1] != 1:
        raise ValueError("the check is defined for one regressor")
    n = len(y)
    theta = np.asarray(f.values if theta is None else theta, dtype=float)
    fx = np.asarray(f(X, theta), dtype=float)
    degenerate = dict(dev=float("inf"), stat=float("inf"), df=0, p=0.0)
    if fx.shape != (n,) or not np.all(np.isfinite(fx)):
        return degenerate
    if weights is None:
        sw = None
        sd_f, sd_y = float(fx.std()), float(y.std())
    else:
        w = np.asarray(weights, dtype=float) / np.mean(weights)
        if np.any(w <= 0):
            raise ValueError("weights must be positive")
        sw = np.sqrt(w)
        sd_f = float(np.sqrt(np.average((fx - np.average(fx, weights=w)) ** 2, weights=w)))
        sd_y = float(np.sqrt(np.average((y - np.average(y, weights=w)) ** 2, weights=w)))
    if sd_f <= CONSTANT_GUARD * sd_y:
        return degenerate
    t, u = np.log(X[:, 0]), y - fx
    Z = np.asarray(Z, dtype=float).reshape(n, -1)
    Bz = np.column_stack([np.ones(n)] + [_spline(Z[:, j], columns_z) for j in range(Z.shape[1])])
    v = _residual(t, Bz) if sw is None else _residual(sw * t, sw[:, None] * Bz) / sw  # the first-stage residual
    nuisance = [Bz, _spline(v, columns_v)]
    grad = _gradient(f, X, theta)
    if grad is not None:
        nuisance.append(grad[:, np.isfinite(grad).all(axis=0)])
    N, T = np.column_stack(nuisance), _spline(t, columns_x)
    if sw is not None:
        N, T, u = sw[:, None] * N, sw[:, None] * T, sw * u
    Q = _nuisance_basis(N)
    U, s, _ = np.linalg.svd(_project_out(T, Q), full_matrices=False)
    U = U[:, s > SPLINE_CUT * s[0]]  # the directions of the spline in log X that the nuisance terms do not span
    uN = _project_out(u, Q)
    a = U.T @ uN  # the fitted part is U a
    e = uN - U @ a
    if clusters is None:
        M = (U * e[:, None] ** 2).T @ U  # the variance of a (U'U = I)
    else:
        _, codes = np.unique(np.asarray(clusters), return_inverse=True)
        S = np.zeros((codes.max() + 1, U.shape[1]))
        np.add.at(S, codes, U * e[:, None])
        M = S.T @ S
    df = int(U.shape[1])
    try:
        stat = float(a @ np.linalg.solve(M, a))
    except np.linalg.LinAlgError:
        stat = float("nan")
    dev2 = float(a @ a / n - np.trace(M) / n)
    return dict(dev=float(np.sqrt(max(dev2, 0.0)) / sd_f), stat=stat, df=df, p=float(chi2.sf(stat, df)))
