"""Machine-learning IV baselines for one positive regressor: a tuned kernel IV, an RKHS minimax (maximum moment
restriction) estimator, and DeepIV under the same signature.

Every function has the signature `fit_xxx(X, y, Z, seed=0, **kw)` and returns a callable f(Xnew), with X of shape
(n, 1) and strictly positive, and Z of shape (n, k). None returns a formula.

Every default below (kernels, grids, criteria, number of folds, number of landmarks) was chosen on 2026-12-09 on
trial data only: samples drawn with `symiv.dgp.simulate` on the seeds 900, 901 and 902, in the cells `strong` (D1)
and `het` (D1 with het = 0.5) of Phase 17 at n = 2,000, with three textbook laws (log, kink, saturation) and five
laws of `experiments/phase17/laws.json` (wave_100a, wave_150a, step_3, level_5, bump_7): 48 samples. The seeds
500-504 of Phase 17 and the real seeds of every other evaluation were not used. The defaults are frozen as of that
date; an evaluation that uses this module should call the functions without keyword arguments.

What those 48 samples showed about `symiv.baselines.npiv.fit_kiv` (kernel IV as coded for Phase 17), and what each
choice here answers. Error is the root mean squared distance to the law in standard deviations of the law. Kernel
IV as coded: median error 0.46, within 0.2 in 4 of 48. Its penalties were at an end of their grid in 0 of 96
choices, so the grid is not the cause. A comparison on other trial seeds is in
`experiments/phase18/trial/baselines.md`.

1. The Gaussian kernel alone on log x cannot carry a trend. Most laws of the evaluations have a linear trend in
   log x, a ridge penalty in a Gaussian RKHS shrinks such a trend, and the fitted function returns to zero beyond
   the data. Here the kernel on standardized log x is the Gaussian kernel plus `linear` * (1 + t t'), which is
   again a kernel, so the estimator is still kernel IV; the constant and the slope are penalized like the rest
   (they are not fitted by least squares, which would not be an IV estimate). y is centred first.
2. The second-stage penalty xi. Algorithm 2 of Singh, Sahani and Gretton (2019, appendix A.5.2) chooses xi by the
   squared error of y on h(x) over the first-stage observations (y_i, x_i), an observational loss. `fit_kiv` uses
   another loss, the squared error of y on the embedded h given z, on the same observations. Both are available
   here (`criterion="paper"` and `criterion="projected"`). On the 48 samples, with nothing else changed, the
   paper's loss gave a median error of 0.37 (within 0.2 in 10 of 48) against 0.46 (4 of 48); with the three other
   changes of this list, 0.23 (23 of 48) against 0.29 (16 of 48). The default is the paper's loss. It measures the
   fit of y given x, which is not the target under endogeneity, so a penalty chosen by it leans towards the
   conditional mean; it is used here because it is the published procedure and did better.
3. The sample split halves the data of each stage. With `crossfit=True` the two halves exchange roles and the two
   fitted functions are averaged; every observation is then used once in each stage. This is not in the paper.
4. The bandwidth of the kernel on log x is the median distance times a factor chosen with xi by the same loss,
   over `hx_scales`; the paper uses the median distance alone (factor 1).
With the linear term alone (projected loss) the median error was 0.31 (10 of 48); adding the exchange of halves,
0.29 (14 of 48); adding the bandwidth factor, 0.29 (16 of 48).

Computation. Both kernel estimators are computed in feature form: a Nystrom feature map Phi with Phi Phi' close to
the kernel matrix, from `landmarks` rows drawn at random (all rows when n is smaller). With all rows as landmarks
the feature form is the dual form of the papers up to rounding; `tests/test_mliv.py` checks this against `fit_kiv`
with the penalties held fixed. For one regressor and one instrument a Gaussian kernel matrix has a numerical rank
of a few dozen, so the approximation error with 300 landmarks is small next to the sampling error, and a fit costs
about the same at n = 8,000 as at n = 2,000. This is a departure from the exact solves of both papers.

`fit_rkhs_minimax` is MMR-IV (RKHS) of Zhang, Imaizumi, Scholkopf and Muandet, "Instrumental variable regression
via kernel maximum moment loss" (arXiv:2010.07684; Journal of Causal Inference 2023), their equation (8) with the
V-statistic: h minimizes (1/n^2) (y - h(X))' K_Z (y - h(X)) + lam ||h||^2 over the RKHS of the kernel on x, with
the closed form alpha = (L W L + lam L)^{-1} L W y, W = K_Z / n^2. The inner maximization of the moment over the
unit ball of the RKHS on z is what gives the quadratic form in K_Z, so this is a minimax estimator with an RKHS
adversary, the same family as the RKHS estimator of Dikkala, Lewis, Mackey and Syrgkanis (2020), which differs by a
penalty on the adversary; that estimator is not implemented here. Departures from Zhang et al.: (a) feature form
with Nystrom features for both kernels (they approximate K_Z only, by Nystrom with the Woodbury formula); (b) lam
and the bandwidth factor are chosen by held-out risk over `folds` folds computed directly (their procedure is
leave-M-out cross-validation, with an analytical formula and M = 2 in their experiments; folds = 5 is leave-M-out
with M = n/5); the held-out risk is the V-statistic, as theirs (the U-statistic over pairs i != j is available as
`statistic="U"`; on the 48 samples it chose the smallest penalty of the grid in 20 of 48 fits and gave a median
error of 0.37 against 0.18); (c) the kernel on x is the Gaussian kernel plus the linear term of point 1 above
(without it the median error was 0.22 against 0.18). The kernel on z is, as in their experiments, the mean of three
Gaussian kernels with bandwidths 0.1, 1 and 10 times the median distance (with the median distance alone: 0.24).
With these defaults the estimator was within 0.2 in 26 of 48 samples.

What is not verified: that these implementations reproduce the numbers of either paper on the papers' own designs.
No such run was made.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from symiv.criteria.instruments import as_2d, median_bandwidth

LAMBDAS = np.logspace(-10, 1, 23)  # stage-1 penalties of kernel IV
XIS = np.logspace(-10, 1, 23)  # stage-2 penalties of kernel IV
MMR_LAMS = np.logspace(-12, 0, 25)  # penalties of the RKHS minimax estimator (on the risk scaled by 1/n^2)
HX_SCALES = (0.5, 1.0, 2.0)  # factors of the median distance for the kernel on standardized log x
Z_SCALES = (0.1, 1.0, 10.0)  # Zhang et al.: mean of Gaussian kernels on z at these factors of the median distance


# ----------------------------------------------------------------- features


def gaussian_kernel(S1: np.ndarray, S2: np.ndarray, bandwidth: float) -> np.ndarray:
    """exp(-|s1 - s2|^2 / (2 h^2)), as `symiv.criteria.instruments.gaussian_kernel`, without the n x m x d array."""
    sq = (S1**2).sum(1)[:, None] + (S2**2).sum(1)[None, :] - 2.0 * S1 @ S2.T
    return np.exp(-np.clip(sq, 0.0, None) / (2.0 * bandwidth**2))


@dataclass
class _Features:
    """phi(s) with phi(s)'phi(s') close to mean_j exp(-|s - s'|^2 / (2 h_j^2)) + linear * (1 + s's')."""

    landmarks: np.ndarray
    bandwidths: tuple[float, ...]
    maps: list[np.ndarray] = field(default_factory=list)  # one per bandwidth: V / sqrt(w), scaled
    linear: float = 0.0

    @classmethod
    def fit(cls, S: np.ndarray, bandwidths, n_landmarks: int, rng: np.random.Generator, linear: float = 0.0, rtol: float = 1e-10):
        idx = rng.choice(len(S), size=min(n_landmarks, len(S)), replace=False)
        C = np.unique(S[idx], axis=0)  # repeated rows (a discrete instrument) add nothing
        out = cls(C, tuple(float(h) for h in bandwidths), [], float(linear))
        for h in out.bandwidths:
            w, V = np.linalg.eigh(gaussian_kernel(C, C, h))
            keep = w > rtol * w.max()
            out.maps.append(V[:, keep] / np.sqrt(w[keep] * len(out.bandwidths)))
        return out

    def __call__(self, S: np.ndarray) -> np.ndarray:
        blocks = [gaussian_kernel(S, self.landmarks, h) @ M for h, M in zip(self.bandwidths, self.maps)]
        if self.linear:
            blocks.append(np.sqrt(self.linear) * np.column_stack([np.ones(len(S)), S]))
        return np.hstack(blocks)


@dataclass
class _Scaler:
    mean: np.ndarray
    sd: np.ndarray

    @classmethod
    def fit(cls, S: np.ndarray):
        sd = S.std(axis=0)
        return cls(S.mean(axis=0), np.where(sd > 0, sd, 1.0))

    def __call__(self, S: np.ndarray) -> np.ndarray:
        return (S - self.mean) / self.sd


def _log_x(X: np.ndarray) -> np.ndarray:
    X = as_2d(X)
    if X.shape[1] != 1:
        raise ValueError("these baselines take one regressor")
    return np.log(X)


@dataclass
class KernelFit:
    """A fitted function of X: the mean of `parts`, each a feature map on standardized log x with coefficients."""

    scaler: _Scaler
    parts: list  # [(features, beta)]
    y_mean: float
    info: dict

    def __call__(self, X: np.ndarray) -> np.ndarray:
        t = self.scaler(_log_x(X))
        return self.y_mean + np.mean([phi(t) @ beta for phi, beta in self.parts], axis=0)


# ----------------------------------------------------------------- kernel IV


def _kiv_half(Fx1, Fx2, Fz1, Fz2, y1, y2, lambdas, xis, criterion):
    """Kernel IV with stage 1 on sample 1 and stage 2 on sample 2, in feature form. Returns (beta, lam, xi, loss)
    with the penalties chosen as in Algorithm 2 (lam) and by `criterion` (xi); loss is the smallest stage-2 loss.

    Dual form (Algorithm 1): W = K_XX (K_ZZ + n lam I)^{-1} K_Z2, alpha = (W W' + m xi K_XX)^{-1} W y2. With
    K = F F' this is B = (Fz1'Fz1 + n lam I)^{-1} Fz1'Fx1, M = Fz2 B, beta = (M'M + m xi I)^{-1} M'y2, h = fx'beta."""
    n, m = len(y1), len(y2)
    e, Q = np.linalg.eigh(Fz1.T @ Fz1)
    e = np.clip(e, 0.0, None)
    QtC = Q.T @ (Fz1.T @ Fx1)
    P2 = Fz2 @ Q

    def B(lam):
        return Q @ (QtC / (e + n * lam)[:, None])

    def stage1_loss(lam):  # mean squared distance in the RKHS between phi(x2) and its predicted embedding
        return np.sum((Fx2 - P2 @ (QtC / (e + n * lam)[:, None])) ** 2) / m

    lam = lambdas[0] if len(lambdas) == 1 else min(lambdas, key=stage1_loss)
    Bl = B(lam)
    U, s, Vt = np.linalg.svd(Fz2 @ Bl, full_matrices=False)
    Uy = U.T @ y2
    held = Fx1 if criterion == "paper" else Fz1 @ Bl  # y1 on h(x1), or y1 on the embedded h given z1
    HV = held @ Vt.T

    def beta(xi):
        return Vt.T @ (s / (s**2 + m * xi) * Uy)

    def stage2_loss(xi):
        return float(np.mean((y1 - HV @ (s / (s**2 + m * xi) * Uy)) ** 2))

    losses = [stage2_loss(xi) for xi in xis]
    j = int(np.argmin(losses))
    return beta(xis[j]), float(lam), float(xis[j]), losses[j]


def fit_kiv_tuned(
    X: np.ndarray,
    y: np.ndarray,
    Z: np.ndarray,
    seed: int = 0,
    lambdas=LAMBDAS,
    xis=XIS,
    hx_scales=HX_SCALES,
    linear: float = 1.0,
    criterion: str = "paper",
    crossfit: bool = True,
    landmarks: int = 300,
    center: bool = True,
) -> KernelFit:
    """Kernel IV (Singh, Sahani and Gretton 2019, Algorithm 1) with the choices of the module docstring.

    Kernels: on standardized log x, Gaussian plus `linear` * (1 + t t'); on standardized z, Gaussian with the median
    distance as bandwidth (as in the paper). The sample is split in two halves at random. lam is chosen by the
    paper's stage-1 loss (Algorithm 2). xi and the bandwidth factor on log x are chosen together by the stage-2
    loss on the first-stage half: `criterion="paper"` is the squared error of y on h(x) (Algorithm 2 as printed),
    `criterion="projected"` the squared error of y on the embedded h given z (the loss of `fit_kiv`). With `crossfit` the halves exchange
    roles and the two functions are averaged, each with its own penalties.

    `fit_kiv_tuned(X, y, Z, seed, lambdas=[l], xis=[x], hx_scales=(1.0,), linear=0.0, crossfit=False, center=False,
    landmarks=n)` is `fit_kiv` with the penalties held at (l, x); with `criterion="projected"` and the grids of
    `fit_kiv` in place of [l] and [x] it is `fit_kiv` with its tuning."""
    if criterion not in ("projected", "paper"):
        raise ValueError("criterion is 'projected' or 'paper'")
    y = np.asarray(y, dtype=float)
    t_raw, z_raw = _log_x(X), as_2d(Z)
    sx, sz = _Scaler.fit(t_raw), _Scaler.fit(z_raw)
    t, z = sx(t_raw), sz(z_raw)
    y_mean = float(y.mean()) if center else 0.0
    yc = y - y_mean

    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(y))
    one, two = perm[: len(y) // 2], perm[len(y) // 2 :]
    hx, hz = median_bandwidth(t, rng), median_bandwidth(z, rng)
    Fz = _Features.fit(z, (hz,), landmarks, rng)(z)
    lambdas, xis = np.asarray(lambdas, dtype=float), np.asarray(xis, dtype=float)

    parts, info = [], dict(hx=hx, hz=hz, halves=[])
    for a, b in ((one, two), (two, one)) if crossfit else ((one, two),):
        best = None
        for c in hx_scales:
            phi = _Features.fit(t[a], (c * hx,), landmarks, rng, linear=linear)  # the dual form has its centres in sample 1
            Fx = phi(t)
            beta, lam, xi, loss = _kiv_half(Fx[a], Fx[b], Fz[a], Fz[b], yc[a], yc[b], lambdas, xis, criterion)
            if best is None or loss < best[0]:
                best = (loss, phi, beta, dict(lam=lam, xi=xi, hx_scale=c))
        parts.append((best[1], best[2]))
        h = best[3]
        h["lam_at_edge"] = len(lambdas) > 1 and h["lam"] in (lambdas[0], lambdas[-1])
        h["xi_at_edge"] = len(xis) > 1 and h["xi"] in (xis[0], xis[-1])
        info["halves"].append(h)
    return KernelFit(sx, parts, y_mean, info)


# ----------------------------------------------------------------- RKHS minimax (MMR-IV)


def _mmr_path(Fx, Fz, y, lams):
    """beta(lam) = argmin (1/n^2) |Fz'(y - Fx beta)|^2 + lam |beta|^2, for every lam: columns of the result."""
    n = len(y)
    U, s, Vt = np.linalg.svd(Fz.T @ Fx / n, full_matrices=False)
    Ug = U.T @ (Fz.T @ y / n)
    return Vt.T @ (s[:, None] / (s[:, None] ** 2 + np.asarray(lams)[None, :]) * Ug[:, None])


def _heldout_risk(Fz, R, statistic):
    """The moment risk of each column of residuals R on a held-out fold: V-statistic, or U-statistic (i != j)."""
    n = len(R)
    G = Fz.T @ R
    total = np.sum(G**2, axis=0)
    if statistic == "V":
        return total / n**2
    diag = np.sum(Fz**2, axis=1)  # k(z_i, z_i) in feature form
    return (total - diag @ R**2) / (n * (n - 1))


def fit_rkhs_minimax(
    X: np.ndarray,
    y: np.ndarray,
    Z: np.ndarray,
    seed: int = 0,
    lams=MMR_LAMS,
    hx_scales=HX_SCALES,
    z_scales=Z_SCALES,
    linear: float = 1.0,
    folds: int = 5,
    statistic: str = "V",
    landmarks: int = 300,
) -> KernelFit:
    """MMR-IV (RKHS) of Zhang, Imaizumi, Scholkopf and Muandet, V-statistic closed form, in feature form; see the
    module docstring for the reference and the departures. The whole sample is used (no split). lam and the
    bandwidth factor of the kernel on log x are chosen by the moment risk on held-out folds."""
    if statistic not in ("U", "V"):
        raise ValueError("statistic is 'U' or 'V'")
    y = np.asarray(y, dtype=float)
    t_raw, z_raw = _log_x(X), as_2d(Z)
    sx, sz = _Scaler.fit(t_raw), _Scaler.fit(z_raw)
    t, z = sx(t_raw), sz(z_raw)
    y_mean = float(y.mean())
    yc = y - y_mean
    rng = np.random.default_rng(seed)
    hx, hz = median_bandwidth(t, rng), median_bandwidth(z, rng)
    Fz = _Features.fit(z, tuple(c * hz for c in z_scales), landmarks, rng)(z)
    fold = rng.permutation(len(y)) % folds
    lams = np.asarray(lams, dtype=float)

    best = None
    for c in hx_scales:
        phi = _Features.fit(t, (c * hx,), landmarks, rng, linear=linear)
        Fx = phi(t)
        if len(lams) == 1 and len(hx_scales) == 1:
            risk = np.zeros(1)
        else:
            risk = np.zeros(len(lams))
            for k in range(folds):
                tr, va = fold != k, fold == k
                betas = _mmr_path(Fx[tr], Fz[tr], yc[tr], lams)
                risk += _heldout_risk(Fz[va], yc[va][:, None] - Fx[va] @ betas, statistic) / folds
        j = int(np.argmin(risk))
        if best is None or risk[j] < best[0]:
            best = (float(risk[j]), phi, Fx, j, c)
    _, phi, Fx, j, c = best
    beta = _mmr_path(Fx, Fz, yc, lams[[j]])[:, 0]
    info = dict(lam=float(lams[j]), hx_scale=c, hx=hx, hz=hz, lam_at_edge=len(lams) > 1 and j in (0, len(lams) - 1))
    return KernelFit(sx, [(phi, beta)], y_mean, info)


# ----------------------------------------------------------------- DeepIV


def fit_deepiv_timed(X: np.ndarray, y: np.ndarray, Z: np.ndarray, seed: int = 0, threads: int = 1, **kw):
    """`symiv.baselines.deepiv.fit_deepiv` with its defaults, on one thread by default so that several worker
    processes do not compete for the cores. Nothing else is changed; DeepIV is not tuned here."""
    from symiv.baselines.deepiv import fit_deepiv

    return fit_deepiv(as_2d(X), np.asarray(y, dtype=float), as_2d(Z), seed=seed, threads=threads, **kw)
