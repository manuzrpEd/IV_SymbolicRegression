"""Errors of an estimate of f0 with d >= 1 positive regressors: the function, its partial derivatives, elasticities,
returns to scale and the elasticity of substitution.

Everything is computed from values of the estimate, so a formula, a spline and a kernel fit are measured alike.
With t = log x and g(t) = f(exp t), the derivatives g_j = d f / d log x_j and g_ij are central differences with the
steps `h1` (first) and `h2` (second) in t. A non-finite value of the estimate makes the affected error infinite.

`kind` of the law says what its elasticities are:
  "level"  y is a quantity in levels: the elasticity of f in x_j is g_j / f. Defined where f0 > 0: the interior
           points where f0 is not above 5% of the sample sd of f0 are left out. An estimate has no elasticity where
           it is not above that floor either; those points are left out for that estimate and their share is
           recorded (`elast_undefined`); if they are more than half, the errors over the interior are infinite. At
           the median point an estimate that is not above the floor has an infinite error.
  "log"    y is the logarithm of a quantity F = exp(f): the elasticity of F in x_j is g_j itself.
Returns to scale: the sum of the elasticities. Elasticity of substitution between x_i and x_j (two regressors; with
more, the others held fixed), for the quantity F (f itself, or exp(f) for "log"):

    sigma = - G_i G_j (G_i + G_j) / [ (G_ii - G_i) G_j^2 - 2 G_ij G_i G_j + (G_jj - G_j) G_i^2 ],  G = derivatives of F in t

(the textbook formula with F_i = G_i / x_i, F_ii = (G_ii - G_i) / x_i^2, F_ij = G_ij / (x_i x_j)). A Cobb-Douglas has
sigma = 1, a CES with exponent r has 1 / (1 - r), a linear function has an infinite sigma (denominator 0), so the
recorded quantity is also 1 / sigma, which is finite there.

Points. "Interior": the observations whose every regressor is between its 5th and 95th sample percentile (for d = 1
the range of the grid on which the earlier evaluations measured the derivative). "Median": the vector of the sample
medians of the regressors.
"""

from __future__ import annotations

import numpy as np


def _vals(g, X) -> np.ndarray:
    with np.errstate(all="ignore"):
        return np.asarray(g(X), dtype=float)


def log_gradient(g, X: np.ndarray, h: float = 1e-3) -> np.ndarray:
    """(n, d): d g / d log x_j at the rows of X."""
    out = np.empty(X.shape)
    for j in range(X.shape[1]):
        up, dn = X.copy(), X.copy()
        up[:, j] *= np.exp(h)
        dn[:, j] *= np.exp(-h)
        out[:, j] = (_vals(g, up) - _vals(g, dn)) / (2 * h)
    return out


def log_hessian(g, x: np.ndarray, h: float = 1e-2) -> np.ndarray:
    """(d, d) second derivatives in log x at one point x (d,)."""
    d = len(x)
    t = np.log(x)
    H = np.empty((d, d))
    f = lambda tt: float(_vals(g, np.exp(tt)[None, :])[0])  # noqa: E731
    f0 = f(t)
    e = np.eye(d) * h
    for i in range(d):
        H[i, i] = (f(t + e[i]) - 2 * f0 + f(t - e[i])) / h**2
        for j in range(i + 1, d):
            H[i, j] = H[j, i] = (f(t + e[i] + e[j]) - f(t + e[i] - e[j]) - f(t - e[i] + e[j]) + f(t - e[i] - e[j])) / (4 * h**2)
    return H


def substitution_elasticity(g, x: np.ndarray, kind: str, i: int = 0, j: int = 1, h1: float = 1e-3, h2: float = 1e-2) -> tuple[float, float]:
    """(sigma, 1 / sigma) at the point x for the quantity F (module docstring)."""
    grad = log_gradient(g, x[None, :], h1)[0]
    H = log_hessian(g, x, h2)
    if kind == "log":  # F = exp(f): G_i = F f_i, G_ij = F (f_ij + f_i f_j); F cancels
        Gi, Gj = grad[i], grad[j]
        Gii, Gjj, Gij = H[i, i] + grad[i] ** 2, H[j, j] + grad[j] ** 2, H[i, j] + grad[i] * grad[j]
    else:
        Gi, Gj, Gii, Gjj, Gij = grad[i], grad[j], H[i, i], H[j, j], H[i, j]
    num = -Gi * Gj * (Gi + Gj)
    den = (Gii - Gi) * Gj**2 - 2 * Gij * Gi * Gj + (Gjj - Gj) * Gi**2
    with np.errstate(all="ignore"):
        return float(np.float64(num) / np.float64(den)), float(np.float64(den) / np.float64(num))


def _rms(v, ref, scale) -> float:
    if not np.all(np.isfinite(v)):
        return float("inf")
    return float(np.sqrt(np.mean((v - ref) ** 2)) / scale)


def multi_errors(g, law, X: np.ndarray, X_fresh: np.ndarray, kind: str, h1: float = 1e-3, h2: float = 1e-2) -> dict:
    """Errors of the estimate g (a function of X) against the law (a function of X).

    error, fresh          RMS(g - f0) / sd(f0) on the sample and on the fresh sample (each with its own sd)
    deriv                 pooled over j: sqrt(sum_j mean (g_j - f0_j)^2 / sum_j mean f0_j^2) on the interior points
    deriv_j               per regressor: RMS(g_j - f0_j) / RMS(f0_j) on the interior points
    elast_rms             RMS over the interior points and over j of the error of the elasticity (absolute units)
    elast_avg             mean over j of |average elasticity of g - that of f0|, averages over the interior points
    elast_med             mean over j of |elasticity of g - that of f0| at the median point
    rts_rms, rts_med      returns to scale: RMS error over the interior points, absolute error at the median point
    sigma, sigma0, inv_sigma, inv_sigma0   (d >= 2) elasticity of substitution between the first two regressors at
                          the median point, of g and of f0, and their reciprocals; inv_sigma_err = |difference|
    """
    f0, f0f = law(X), law(X_fresh)
    sd = float(f0.std())
    out = dict(error=_rms(_vals(g, X), f0, sd), fresh=_rms(_vals(g, X_fresh), f0f, float(f0f.std())))
    lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
    inner = np.all((X >= lo) & (X <= hi), axis=1)
    Xi = X[inner]
    d = X.shape[1]
    D0, D = log_gradient(law, Xi, h1), log_gradient(g, Xi, h1)
    ms0 = np.mean(D0**2, axis=0)
    fin = np.all(np.isfinite(D))
    out["n_interior"] = int(inner.sum())
    out["deriv"] = float(np.sqrt(np.mean((D - D0) ** 2, axis=0).sum() / ms0.sum())) if fin else float("inf")
    out["deriv_j"] = [(_rms(D[:, j], D0[:, j], float(np.sqrt(ms0[j]))) if ms0[j] > 0 else None) for j in range(d)]
    med = np.median(X, axis=0)
    Dm0, Dm = log_gradient(law, med[None, :], h1)[0], log_gradient(g, med[None, :], h1)[0]
    if kind == "level":
        keep0 = f0[inner] > 0.05 * sd
        gv = _vals(g, Xi)
        with np.errstate(all="ignore"):
            keep = keep0 & np.isfinite(gv) & (gv > 0.05 * sd) & np.all(np.isfinite(D), axis=1)
            E0, E = D0[keep] / f0[inner][keep, None], D[keep] / gv[keep, None]
            ok = bool(keep0.any() and keep.sum() >= 0.5 * keep0.sum())
            fm0, fm = float(law(med[None, :])[0]), float(_vals(g, med[None, :])[0])
            Em0, Em = Dm0 / fm0, Dm / fm
            ok_med = fm0 > 0.05 * sd and np.isfinite(fm) and fm > 0.05 * sd
        out["n_elast"] = int(keep0.sum())
        out["elast_undefined"] = float(1.0 - keep.sum() / keep0.sum()) if keep0.any() else None
    else:
        E0, E, ok, Em0, Em, ok_med = D0, D, fin, Dm0, Dm, True
        out["n_elast"] = int(inner.sum())
    defined = kind != "level" or out["n_elast"] > 0
    if defined:
        out["elast_rms"] = float(np.sqrt(np.mean((E - E0) ** 2))) if ok else float("inf")
        out["elast_avg"] = float(np.mean(np.abs(E.mean(axis=0) - E0.mean(axis=0)))) if ok else float("inf")
        out["rts_rms"] = float(np.sqrt(np.mean((E.sum(axis=1) - E0.sum(axis=1)) ** 2))) if ok else float("inf")
    if kind != "level" or float(law(med[None, :])[0]) > 0.05 * sd:
        good = ok_med and np.all(np.isfinite(Em))
        out["elast_med"] = float(np.mean(np.abs(Em - Em0))) if good else float("inf")
        out["rts_med"] = float(abs(Em.sum() - Em0.sum())) if good else float("inf")
        out["rts_med_true"] = float(Em0.sum())
        if d >= 2:
            s0, i0 = substitution_elasticity(law, med, kind, h1=h1, h2=h2)
            s1, i1 = substitution_elasticity(g, med, kind, h1=h1, h2=h2)
            out.update(sigma0=s0, inv_sigma0=i0, sigma=s1, inv_sigma=i1,
                       inv_sigma_err=float(abs(i1 - i0)) if np.isfinite(i1) and np.isfinite(i0) else float("inf"))
    return out
