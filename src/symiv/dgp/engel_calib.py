"""Samples simulated from a real sample with one endogenous regressor: its instrument, its first stage and its errors kept,
the structural function chosen.

Given a sample (x, y, z) with x > 0, a function f0 and, optionally, cluster labels and a covariate matrix W:

  first stage   t = log x is projected on the instrument functions A of the criterion (`crit.A`, orthonormal columns, the
                same that the procedure of `symiv.formula_cf` uses): t = m + v. The instruments of a simulated sample are
                those of the sample, row by row, so m is kept, and with it the first-stage R-squared and F.
  errors        r = y - f0(x) - W gamma is split into g = the projection of r on the centred control columns of the
                procedure (`symiv.pcf.control`: a spline in v) and e = r - g; g is kept as a function of v (the spline
                coefficients), e as a vector.
  a draw        without clusters: row indices j_i drawn with replacement; v*_i = v_{j_i}, e*_i = e_{j_i} (the pair is drawn
                jointly, so the dependence of e on v beyond its mean g(v) is kept), t*_i = m_i + v*_i, x* = exp(t*),
                y*_i = f0(x*_i) + W_i gamma + g(v*_i) + e*_i.
                with clusters: v and e are split into cluster means and deviations from them; cluster indices c'(c) are
                drawn with replacement for the clusters and row indices j_i for the rows; v*_i = vbar_{c'(c_i)} + vdev_{j_i},
                e*_i = ebar_{c'(c_i)} + edev_{j_i}, so both levels keep their joint distribution and rows of a cluster stay
                dependent. v* is clipped to the range of v before g is evaluated.
                `round_to`: x* is rounded to a multiple of `round_to` (in the units of x; at least one multiple), as in a
                file that records expenditure rounded.

By construction v* is independent of the instruments, so the control-function condition holds in the simulated samples
whatever it does in the data; `hetero=True` instead scales v* by a function of the instruments estimated on the sample (the
exponential of the projection of log v^2 on A, normalised), which keeps the heteroskedasticity of the first stage and with
it a failure of the condition of the kind of the data, if there is one.

Nothing here reads a file or knows a sample by name.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from symiv import pcf
from symiv.baselines import multi as B

__all__ = ["Calibration", "calibrate"]


@dataclass
class Calibration:
    f0: object  # callable on an (m, 1) array
    Z: np.ndarray
    W: np.ndarray | None
    gamma: np.ndarray
    m: np.ndarray  # first-stage fitted values of log x
    v: np.ndarray
    e: np.ndarray
    g: np.ndarray  # g(v) at the rows of the sample
    g_at: object  # callable v -> g(v)
    scale_v: np.ndarray | None  # hetero: the factor of each row
    codes: np.ndarray | None  # cluster codes 0..G-1
    round_to: float | None
    info: dict

    def draw(self, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(X*, y*, Z): one simulated sample, with the instruments (and the covariates and clusters) of the sample."""
        n = len(self.v)
        j = rng.integers(0, n, n)
        u = self.v if self.scale_v is None else self.v / self.scale_v
        if self.codes is None:
            v, e = u[j], self.e[j]
        else:
            G = int(self.codes.max()) + 1
            cnt = np.bincount(self.codes, minlength=G)
            ub, eb = np.bincount(self.codes, u, G) / cnt, np.bincount(self.codes, self.e, G) / cnt
            c = rng.integers(0, G, G)[self.codes]
            v, e = ub[c] + (u - ub[self.codes])[j], eb[c] + (self.e - eb[self.codes])[j]
        if self.scale_v is not None:
            v = v * self.scale_v
        x = np.exp(self.m + v)
        if self.round_to:
            x = np.maximum(np.round(x / self.round_to), 1.0) * self.round_to
        X = x[:, None]
        y = np.asarray(self.f0(X), dtype=float).reshape(-1) + self.g_at(np.clip(v, self.v.min(), self.v.max())) + e
        if self.W is not None:
            y = y + self.W @ self.gamma
        return X, y, self.Z


def calibrate(X, y, Z, crit, f0, *, cluster=None, W=None, gamma=None, round_to: float | None = None, hetero: bool = False) -> Calibration:
    """The calibration of the module docstring. `crit`: the moment criterion of the sample (for its instrument functions);
    `f0`: the structural function, a callable on an (m, 1) array; `W`, `gamma`: covariates that enter additively with the
    coefficients gamma (the caller estimates them); `round_to`: in the units of X."""
    X = B.as_2d(np.asarray(X, dtype=float))
    y = np.asarray(y, dtype=float).reshape(-1)
    t = np.log(X[:, 0])
    A = crit.A
    m = A @ (A.T @ t)
    v = t - m
    ctrl = pcf.control(X, crit)
    assert np.allclose(ctrl.V[:, 0], v), "the first-stage residuals are not those of the procedure"
    vb = B._v_basis(ctrl.V, B.CF_JV)
    Bv = vb(ctrl.V)
    mean = Bv.mean(axis=0)
    f = np.asarray(f0(X), dtype=float).reshape(-1)
    r = y - f - (0.0 if W is None else np.asarray(W, float) @ np.asarray(gamma, float))
    delta = np.linalg.lstsq(Bv - mean, r, rcond=None)[0]
    g = (Bv - mean) @ delta
    e = r - g
    g_at = lambda vn: (vb(np.asarray(vn, dtype=float).reshape(-1, 1)) - mean) @ delta  # noqa: E731
    scale = None
    if hetero:
        lv = np.log(np.maximum(v**2, 1e-12))
        s = np.exp(0.5 * (A @ (A.T @ lv)))
        scale = s / np.sqrt(np.mean(s**2))  # mean square one: u = v / scale has about the variance of v
    codes = None if cluster is None else np.unique(np.asarray(cluster).reshape(-1), return_inverse=True)[1]
    info = dict(n=len(y), K=int(A.shape[1]), first_stage_r2=float(1 - v.var() / t.var()), sd_log_x=float(t.std()), sd_v=float(v.std()),
                sd_f0=float(f.std()), sd_g=float(g.std()), sd_e=float(e.std()), sd_y=float(y.std()), mean_e=float(e.mean()),
                snr=float(f.std() / np.sqrt(g.var() + e.var())), snr_e=float(f.std() / e.std()), r2_g_in_r=float(g.var() / max(r.var(), 1e-300)),
                clusters=None if codes is None else int(codes.max()) + 1)
    return Calibration(f0, B.as_2d(np.asarray(Z, dtype=float)), None if W is None else np.asarray(W, float), np.zeros(0) if gamma is None else np.asarray(gamma, float),
                       m, v, e, g, g_at, scale, codes, round_to, info)
