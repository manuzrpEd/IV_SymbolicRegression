"""Adaptive sieve NPIV: the estimator of Chen, Christensen and Kankanala, "Adaptive Estimation and Uniform Confidence Bands
for Nonparametric Structural Functions and Elasticities" (Review of Economic Studies), whose sieve dimension is chosen from
the data by a bootstrap version of Lepski's method.

Written from the description in that paper and the rules of the authors' R package `npiv` (version 0.1.4, functions
`npiv_Jhat_max`, `npivJ`, `npiv_choose_J`), with its defaults; no code is copied. On t = log x:

  bases      tensor products of B-splines with uniform knots over the range of each column: degree 3 with j segments for
             the function (J = (j + 3)^d columns), degree 4 with 4 j segments for the instruments (K = (4 j + 4)^d).
  2SLS       beta_j = (P' Pi_B P)^- P' Pi_B y, generalized inverses with a relative cutoff of 1.5e-8 on the eigenvalues.
  grid       j in {1, 2, 4, ...}, up to 2^L, L = max(floor(log_{2d} n), 3), cut at the last j before the first one with
             J sqrt(ln J) max{(0.1 ln n)^4, 1 / s_j} > 10 sqrt(n), s_j the smallest singular value of
             (P'P)^{-1/2} P'B (B'B)^{-1/2}.
  choice     for each pair j < j' the sup over a grid of points of |h_j - h_j'| / se(h_j - h_j'); its bootstrap
             distribution with normal multipliers on the residuals (99 draws); theta* the quantile of the maximum over
             the pairs at level 1 - min{0.5, sqrt(ln J_max / J_max)}; the smallest j that no larger j' rejects at
             1.1 theta*, and at most the second largest j of the grid.
Departures, all for d > 1, where the package says that its defaults are made for one regressor:
  - the sup is over at most 200 points of the sample (drawn with the seed), not over the diagonal of the cube of the ranges;
  - where the cut leaves one dimension, or none, the smallest one (j = 1) is used; the package stops with an error when one
    is left;
  - outside the range of the estimation sample the function continues linearly (the package evaluates inside the range).
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from sklearn.preprocessing import SplineTransformer

from symiv.criteria.instruments import as_2d

DEGREE_X, DEGREE_W, SMOOTH_W = 3, 4, 2
BOOT, GRID, GRID_MULTI = 99, 50, 200
CUT = np.sqrt(np.finfo(float).eps)


class _Tensor:
    """Tensor product of B-spline bases with `segments` equal segments over the range of each column."""

    def __init__(self, T: np.ndarray, degree: int, segments: int):
        self.s = [SplineTransformer(n_knots=segments + 1, degree=degree, knots="uniform", extrapolation="linear", include_bias=True).fit(T[:, [j]])
                  for j in range(T.shape[1])]

    def __call__(self, T: np.ndarray) -> np.ndarray:
        out = self.s[0].transform(T[:, [0]])
        for j in range(1, T.shape[1]):
            b = self.s[j].transform(T[:, [j]])
            out = (out[:, :, None] * b[:, None, :]).reshape(len(T), -1)
        return out


def _spectrum(G: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    w, v = np.linalg.eigh((G + G.T) / 2)
    keep = w > CUT * np.abs(w).max()
    return v[:, keep], w[keep]


def _half(G: np.ndarray) -> np.ndarray:
    """H with H H' the generalized inverse of G."""
    v, w = _spectrum(G)
    return v / np.sqrt(w)


def strength(P: np.ndarray, Bw: np.ndarray) -> float:
    """The smallest singular value of (P'P)^{-1/2} P'B (B'B)^{-1/2}; 0 when a basis has too low a rank."""
    k = min(P.shape[1], Bw.shape[1])
    if k > len(P):
        return 0.0
    Hp, Hb = _half(P.T @ P), _half(Bw.T @ Bw)
    if Hp.shape[1] < k or Hb.shape[1] < k:
        return 0.0
    return float(np.linalg.svd(Hp.T @ (P.T @ Bw) @ Hb, compute_uv=False).min())


def candidate_segments(T: np.ndarray, W: np.ndarray) -> list[int]:
    n, d = T.shape
    L = max(int(np.floor(np.log(n) / np.log(2 * d) + 1e-12)), 3)
    floor_term, limit = (0.1 * np.log(n)) ** 4, 10 * np.sqrt(n)
    kept: list[int] = []
    for l in range(L + 1):
        j = 2**l
        J = (j + DEGREE_X) ** d
        scale = J * np.sqrt(np.log(J))
        if scale * floor_term > limit:
            break
        s = strength(_Tensor(T, DEGREE_X, j)(T), _Tensor(W, DEGREE_W, j * 2**SMOOTH_W)(W))
        if s <= 0 or scale * max(floor_term, 1 / s) > limit:
            break
        kept.append(j)
    return kept or [1]


@dataclass
class AdaptiveFit:
    basis: _Tensor
    beta: np.ndarray
    info: dict

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return self.basis(np.log(as_2d(X))) @ self.beta


def _fit(T, W, y, j: int):
    basis = _Tensor(T, DEGREE_X, j)
    P, Bw = basis(T), _Tensor(W, DEGREE_W, j * 2**SMOOTH_W)(W)
    R = (P.T @ Bw) @ _half(Bw.T @ Bw)  # J x rank(B): P' Pi_B P = R R'
    H = _half(R @ R.T)
    M = H @ (H.T @ R) @ (Bw @ _half(Bw.T @ Bw)).T  # J x n: beta = M y
    beta = M @ y
    return basis, beta, M * (y - P @ beta)  # the influence of each observation on beta


def fit_adaptive_npiv(X: np.ndarray, y: np.ndarray, Z: np.ndarray, seed: int = 0, boot: int = BOOT) -> AdaptiveFit:
    T, W = np.log(as_2d(X)), as_2d(Z)
    n, d = T.shape
    rng = np.random.default_rng(seed)
    js = candidate_segments(T, W)
    fits = {j: _fit(T, W, y, j) for j in js}
    chosen, theta = js[0], None
    if len(js) > 1:
        grid = np.linspace(T.min(axis=0), T.max(axis=0), GRID) if d == 1 else T[rng.choice(n, size=min(n, GRID_MULTI), replace=False)]
        G = {j: f[0](grid) for j, f in fits.items()}
        h = {j: G[j] @ f[1] for j, f in fits.items()}
        S = {j: G[j] @ f[2] for j, f in fits.items()}  # grid x n: the influence on h_j at the points of the grid
        omega = rng.standard_normal((n, boot))
        draws = {j: S[j] @ omega for j in js}
        observed, sup = {}, np.zeros(boot)
        for a, b in combinations(js, 2):
            se = np.maximum(np.sqrt(((S[a] - S[b]) ** 2).sum(axis=1)), np.finfo(float).eps)
            observed[a, b] = float(np.max(np.abs(h[a] - h[b]) / se))
            sup = np.maximum(sup, np.max(np.abs(draws[a] - draws[b]) / se[:, None], axis=0))
        Jmax = (js[-1] + DEGREE_X) ** d
        alpha = min(0.5, float(np.sqrt(np.log(Jmax) / Jmax)))
        theta = float(np.quantile(sup, 1 - alpha, method="hazen"))
        ok = [j for j in js if not any(v > 1.1 * theta for (a, _), v in observed.items() if a == j)]
        chosen = min(min(ok), js[-2])
    basis, beta, _ = fits[chosen]
    return AdaptiveFit(basis, beta, dict(segments=chosen, J=len(beta), grid=js, theta=theta))


__all__ = ["AdaptiveFit", "fit_adaptive_npiv", "candidate_segments", "strength"]
