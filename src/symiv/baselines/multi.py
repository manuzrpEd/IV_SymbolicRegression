"""Baselines for d >= 1 positive regressors: nonparametric IV estimators and the parametric 2SLS regressions of
applied work. Each returns a callable f_hat(X); none returns a formula. Every tuning rule below is a function of the
sample alone and is the same rule at every (d, n); nothing is tuned by d or n by hand.

All work on t = log x, standardized column by column on the estimation sample ("t" below). `crit` is the moment
criterion whose orthonormal instrument matrix A the estimator uses (the instruments of the procedure:
`symiv.criteria.multi.multi_criterion`), so the sieve estimators see the same moments as the formulas.

Sieve 2SLS, beta = argmin |A'(y - Psi beta)|^2, with three bases Psi:
  additive   an intercept and, per regressor, the columns of a cubic B-spline basis in t_j with quantile knots,
             continued linearly outside the data (J columns per regressor before the intercepts are merged; J = 1 is
             t_j itself). `fit_sieve_additive`: J from {1, 4, 5, 6, 7, 8} among those with no more columns than
             moments, by the moment criterion on 5 held-out folds (the rule of `symiv.baselines.npiv.fit_sieve_iv`).
  tensor     the additive basis and interaction columns of order q: for each pair i < j the products
             t_i^a t_j^b with 1 <= a, b <= q, and for each triple the product t_i t_j t_l. `fit_sieve_tensor`: (J, q)
             from {1, 4, 5, 6, 7, 8} x {1, 2} among those with no more columns than moments, by the same rule.
             (A full tensor product of B-splines has J^d columns: 64 at J = 4, d = 3, more than the moments.)
  polynomial `symiv.baselines.npiv.fit_sieve_iv` as it is: all monomials of t up to a total degree 1..4, chosen by the
             same rule; it is the pilot fit of the procedure's weight matrix, and is listed as a baseline too.
Penalized sieve (`fit_sieve_penalized`, kind "additive" or "tensor"): a P-spline (Eilers and Marx) per regressor.
  The basis is the additive basis with EQUALLY SPACED knots over the range of t_j and J = min(10, max(4,
  1 + (K - 1) // d)) columns per regressor, so that the additive part has no more columns than moments; for "tensor",
  also the interactions of order 2, each divided by its sample sd. The penalty is lam * tr(M'M)/cols * P with
  M = A'Psi and P the sum of the squared second differences of the spline coefficients of each regressor (zero for a
  function linear in t_j, which needs equally spaced knots) plus the squared interaction coefficients; lam from
  10^-6 .. 10^6 in half decades by the moment criterion on 5 held-out folds. The penalized sieve of
  `experiments/phase14.py` (one regressor) differs: quantile knots, on which second differences are not zero for a
  linear function, J = min(K, 12) and lam from 10^-4 .. 10^3 in decades.
Kernel IV and the RKHS minimax estimator (`fit_kiv_tuned_multi`, `fit_rkhs_minimax_multi`): the estimators of
  `symiv.baselines.mliv` (their docstring has the references, the choices and the departures), with the same grids,
  criteria, folds and split, on the d columns of t: the kernel on t is the Gaussian kernel of the Euclidean distance
  with the median distance times a factor chosen as there, plus the linear kernel 1 + t't; the kernel on z likewise
  on all instrument columns. For d = 1 and `landmarks=300` they are those functions (tests/test_multi.py). The
  number of Nystrom landmarks is 300 for d = 1 and 500 for d > 1 (all rows when n is smaller): a Gaussian kernel
  matrix in three dimensions has a higher numerical rank than in one.
Control function (`fit_control_function`): y on an intercept, a basis in t and, per regressor, a spline with 5
  columns in the residual v_j of t_j on the instruments A, each centred; the estimate is the part in t. The basis in t
  is the tensor basis above with (J, q) from {1, 4, 6, 8} x {0, 1, 2} (q = 0: additive) by the squared prediction
  error on 5 held-out folds, which is a valid criterion here because the control-function regression is a regression.
  It is consistent only if E[u | X, Z] is an additive function of the residuals v_j; where the errors are
  heteroskedastic in z it is not.
Parametric (`fit_2sls_loglinear`, `fit_2sls_translog`): 2SLS of y on (1, log x_j), and on (1, log x_j,
  log x_i log x_j for i <= j), with the instruments A. These are the Cobb-Douglas and translog regressions when y is
  the log of output; no tuning.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from sklearn.preprocessing import SplineTransformer

from symiv.baselines.mliv import HX_SCALES, LAMBDAS, MMR_LAMS, XIS, Z_SCALES, _Features, _heldout_risk, _kiv_half, _mmr_path, _Scaler
from symiv.baselines.npiv import fit_sieve_iv  # noqa: F401  (the polynomial sieve, re-exported)
from symiv.criteria import MomentCriterion
from symiv.criteria.instruments import as_2d, median_bandwidth

J_GRID = (1, 4, 5, 6, 7, 8)
PEN_J_MAX = 10
PEN_LAMS = tuple(10.0 ** (k / 2) for k in range(-12, 13))
CF_J_GRID = (1, 4, 6, 8)
CF_JV = 5


# ----------------------------------------------------------------- bases in t = standardized log x


@dataclass
class _Basis:
    """Intercept, additive block (J columns per regressor, the first B-spline column dropped; J = 1: t_j), and
    interaction columns of order q. `blocks` lists the column ranges of the additive blocks, `inter` that of the
    interactions."""

    scaler: _Scaler
    J: int
    q: int
    splines: list
    blocks: list
    inter: tuple
    inter_sd: np.ndarray | None = None  # with `scale_inter`: the interaction columns are divided by their sample sd

    @classmethod
    def fit(cls, T_raw: np.ndarray, J: int, q: int, knots: str = "quantile", scale_inter: bool = False):
        sc = _Scaler.fit(T_raw)
        T = sc(T_raw)
        d = T.shape[1]
        splines = []
        if J > 1:
            for j in range(d):
                splines.append(SplineTransformer(n_knots=J - 2, degree=3, knots=knots, extrapolation="linear",
                                                 include_bias=True).fit(T[:, [j]]))
        per = 1 if J == 1 else J - 1
        blocks = [(1 + j * per, 1 + (j + 1) * per) for j in range(d)]
        n_inter = (len(list(combinations(range(d), 2))) * q * q + len(list(combinations(range(d), 3)))) if q else 0
        out = cls(sc, J, q, splines, blocks, (1 + d * per, 1 + d * per + n_inter))
        if scale_inter and n_inter:
            sd = out(T_raw)[:, out.inter[0]:out.inter[1]].std(axis=0)
            out.inter_sd = np.where(sd > 0, sd, 1.0)
        return out

    @property
    def n_columns(self) -> int:
        return self.inter[1]

    def __call__(self, T_raw: np.ndarray) -> np.ndarray:
        T = self.scaler(T_raw)
        d = T.shape[1]
        cols = [np.ones((len(T), 1))]
        for j in range(d):
            cols.append(T[:, [j]] if self.J == 1 else self.splines[j].transform(T[:, [j]])[:, 1:])
        if self.q:
            for i, j in combinations(range(d), 2):
                cols += [(T[:, i] ** a * T[:, j] ** b)[:, None] for a in range(1, self.q + 1) for b in range(1, self.q + 1)]
            for i, j, l in combinations(range(d), 3):
                cols.append((T[:, i] * T[:, j] * T[:, l])[:, None])
        M = np.hstack(cols)
        if self.inter_sd is not None:
            M[:, self.inter[0]:self.inter[1]] /= self.inter_sd
        return M

    def penalty(self) -> np.ndarray:
        """Squared second differences of the spline coefficients of each regressor (the dropped first coefficient
        counted as zero), and the squared interaction coefficients."""
        P = np.zeros((self.n_columns, self.n_columns))
        if self.J > 2:
            D2 = np.diff(np.eye(self.J), n=2, axis=0)[:, 1:]
            for a, b in self.blocks:
                P[a:b, a:b] = D2.T @ D2
        a, b = self.inter
        P[a:b, a:b] = np.eye(b - a)
        return P


def n_basis_columns(d: int, J: int, q: int) -> int:
    per = 1 if J == 1 else J - 1
    return 1 + d * per + ((d * (d - 1) // 2) * q * q + d * (d - 1) * (d - 2) // 6 if q else 0)


@dataclass
class SieveFit:
    basis: _Basis
    beta: np.ndarray
    info: dict

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return self.basis(np.log(as_2d(X))) @ self.beta


def _folds(n: int, folds: int, seed: int) -> np.ndarray:
    return np.random.default_rng(seed).permutation(n) % folds


def _solve(Psi, y, A, lam=0.0, P=None):
    M = A.T @ Psi
    if not lam:
        return np.linalg.lstsq(M, A.T @ y, rcond=None)[0]
    G = M.T @ M
    return np.linalg.solve(G + lam * np.trace(G) / G.shape[0] * P + 1e-12 * np.trace(G) / G.shape[0] * np.eye(G.shape[0]), M.T @ (A.T @ y))


def _cv_moment(T, y, A, J, q, fold, lam=0.0, **kw) -> float:
    total = 0.0
    for k in range(int(fold.max()) + 1):
        tr, va = fold != k, fold == k
        basis = _Basis.fit(T[tr], J, q, **kw)
        beta = _solve(basis(T[tr]), y[tr], A[tr], lam, basis.penalty() if lam else None)
        g = A[va].T @ (y[va] - basis(T[va]) @ beta)
        total += float(g @ g) / va.sum()
    return total


def _fit_sieve_cv(X, y, crit, grid, folds, seed) -> SieveFit:
    T = np.log(as_2d(X))
    d = T.shape[1]
    grid = [(J, q) for J, q in grid if n_basis_columns(d, J, q) <= crit.K]
    fold = _folds(len(y), folds, seed)
    losses = {g: _cv_moment(T, y, crit.A, g[0], g[1], fold) for g in grid}
    J, q = min(grid, key=losses.get)
    basis = _Basis.fit(T, J, q)
    return SieveFit(basis, _solve(basis(T), y, crit.A), dict(J=J, q=q, columns=basis.n_columns, grid=len(grid)))


def fit_sieve_additive(X: np.ndarray, y: np.ndarray, crit: MomentCriterion, folds: int = 5, seed: int = 0) -> SieveFit:
    """Sieve 2SLS with the additive spline basis; J by the held-out moment criterion (module docstring)."""
    return _fit_sieve_cv(X, y, crit, [(J, 0) for J in J_GRID], folds, seed)


def fit_sieve_tensor(X: np.ndarray, y: np.ndarray, crit: MomentCriterion, folds: int = 5, seed: int = 0) -> SieveFit:
    """Sieve 2SLS with the additive basis and interactions of order 1 or 2; (J, q) by the held-out moment
    criterion. With one regressor there is no interaction and this is `fit_sieve_additive`."""
    d = as_2d(X).shape[1]
    return _fit_sieve_cv(X, y, crit, [(J, q) for J in J_GRID for q in ((1, 2) if d > 1 else (0,))], folds, seed)


def penalized_J(K: int, d: int) -> int:
    """Columns per regressor of the penalized sieve: as many as the moments allow for the additive part, between 4 and 10."""
    return int(min(PEN_J_MAX, max(4, 1 + (K - 1) // d)))


def fit_sieve_penalized(X: np.ndarray, y: np.ndarray, crit: MomentCriterion, kind: str = "additive", folds: int = 5,
                        seed: int = 0) -> SieveFit:
    """Penalized sieve 2SLS (a P-spline per regressor); the penalty weight by the held-out moment criterion
    (module docstring)."""
    if kind not in ("additive", "tensor"):
        raise ValueError("kind is 'additive' or 'tensor'")
    T = np.log(as_2d(X))
    d = T.shape[1]
    q = 2 if kind == "tensor" and d > 1 else 0
    J = penalized_J(crit.K, d)
    kw = dict(knots="uniform", scale_inter=True)
    fold = _folds(len(y), folds, seed)
    losses = {lam: _cv_moment(T, y, crit.A, J, q, fold, lam, **kw) for lam in PEN_LAMS}
    lam = min(PEN_LAMS, key=losses.get)
    basis = _Basis.fit(T, J, q, **kw)
    beta = _solve(basis(T), y, crit.A, lam, basis.penalty())
    return SieveFit(basis, beta, dict(J=J, q=q, columns=basis.n_columns, lam=lam, lam_at_edge=lam in (PEN_LAMS[0], PEN_LAMS[-1])))


# ----------------------------------------------------------------- control function


@dataclass
class ControlFunctionFit:
    basis: _Basis
    beta: np.ndarray  # intercept and the coefficients of the basis in t
    info: dict

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return self.basis(np.log(as_2d(X))) @ self.beta


def _v_basis(V: np.ndarray, Jv: int):
    sp_ = [SplineTransformer(n_knots=Jv - 2, degree=3, knots="quantile", extrapolation="linear", include_bias=False).fit(V[:, [j]])
           for j in range(V.shape[1])]
    return lambda Vn: np.hstack([s.transform(Vn[:, [j]]) for j, s in enumerate(sp_)])


def fit_control_function(X: np.ndarray, y: np.ndarray, crit: MomentCriterion, folds: int = 5, seed: int = 0) -> ControlFunctionFit:
    """The control-function regression of the module docstring. The first-stage residuals are those of the whole
    sample in every fold (they are regressors, not outcomes)."""
    T = np.log(as_2d(X))
    d = T.shape[1]
    A = crit.A
    V = T - A @ (A.T @ T)
    fold = _folds(len(y), folds, seed)
    grid = [(J, q) for J in CF_J_GRID for q in ((0, 1, 2) if d > 1 else (0,))]
    grid = [g for g in grid if n_basis_columns(d, *g) + d * (CF_JV - 1) <= len(y) // 4]

    def design(basis, vb, idx):
        Bv = vb(V[idx])
        return basis(T[idx]), Bv

    def loss(g):
        total = 0.0
        for k in range(folds):
            tr, va = fold != k, fold == k
            basis, vb = _Basis.fit(T[tr], *g), _v_basis(V[tr], CF_JV)
            Bt, Bv = design(basis, vb, tr)
            beta = np.linalg.lstsq(np.hstack([Bt, Bv]), y[tr], rcond=None)[0]
            Bt2, Bv2 = design(basis, vb, va)
            total += float(np.sum((y[va] - np.hstack([Bt2, Bv2]) @ beta) ** 2))
        return total

    losses = {g: loss(g) for g in grid}
    J, q = min(grid, key=losses.get)
    basis, vb = _Basis.fit(T, J, q), _v_basis(V, CF_JV)
    Bt, Bv = basis(T), vb(V)
    mean_v = Bv.mean(axis=0)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - mean_v]), y, rcond=None)[0]
    return ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


# ----------------------------------------------------------------- parametric 2SLS


@dataclass
class LinearInLogs:
    beta: np.ndarray
    translog: bool

    @staticmethod
    def design(X: np.ndarray, translog: bool) -> np.ndarray:
        T = np.log(as_2d(X))
        cols = [np.ones(len(T))] + [T[:, j] for j in range(T.shape[1])]
        if translog:
            cols += [T[:, i] * T[:, j] for i in range(T.shape[1]) for j in range(i, T.shape[1])]
        return np.column_stack(cols)

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return self.design(X, self.translog) @ self.beta


def fit_2sls_loglinear(X: np.ndarray, y: np.ndarray, crit: MomentCriterion) -> LinearInLogs:
    """2SLS of y on (1, log x_j): the Cobb-Douglas regression when y is the log of output."""
    return LinearInLogs(np.linalg.lstsq(crit.A.T @ LinearInLogs.design(X, False), crit.A.T @ y, rcond=None)[0], False)


def fit_2sls_translog(X: np.ndarray, y: np.ndarray, crit: MomentCriterion) -> LinearInLogs:
    """2SLS of y on (1, log x_j, log x_i log x_j for i <= j): the translog regression."""
    return LinearInLogs(np.linalg.lstsq(crit.A.T @ LinearInLogs.design(X, True), crit.A.T @ y, rcond=None)[0], True)


# ----------------------------------------------------------------- kernel estimators on d columns


@dataclass
class KernelFitMulti:
    """As `symiv.baselines.mliv.KernelFit`, for any number of regressors."""

    scaler: _Scaler
    parts: list
    y_mean: float
    info: dict

    def __call__(self, X: np.ndarray) -> np.ndarray:
        t = self.scaler(np.log(as_2d(X)))
        return self.y_mean + np.mean([phi(t) @ beta for phi, beta in self.parts], axis=0)


def default_landmarks(d: int) -> int:
    return 300 if d == 1 else 500


def fit_kiv_tuned_multi(X: np.ndarray, y: np.ndarray, Z: np.ndarray, seed: int = 0, lambdas=LAMBDAS, xis=XIS, hx_scales=HX_SCALES,
                        linear: float = 1.0, criterion: str = "paper", crossfit: bool = True, landmarks: int | None = None,
                        center: bool = True) -> KernelFitMulti:
    """`symiv.baselines.mliv.fit_kiv_tuned`, line by line, on the d columns of log x (module docstring)."""
    y = np.asarray(y, dtype=float)
    t_raw, z_raw = np.log(as_2d(X)), as_2d(Z)
    landmarks = default_landmarks(t_raw.shape[1]) if landmarks is None else landmarks
    sx, sz = _Scaler.fit(t_raw), _Scaler.fit(z_raw)
    t, z = sx(t_raw), sz(z_raw)
    y_mean = float(y.mean()) if center else 0.0
    yc = y - y_mean
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(y))
    one, two = perm[: len(y) // 2], perm[len(y) // 2:]
    hx, hz = median_bandwidth(t, rng), median_bandwidth(z, rng)
    Fz = _Features.fit(z, (hz,), landmarks, rng)(z)
    lambdas, xis = np.asarray(lambdas, dtype=float), np.asarray(xis, dtype=float)
    parts, info = [], dict(hx=hx, hz=hz, halves=[])
    for a, b in ((one, two), (two, one)) if crossfit else ((one, two),):
        best = None
        for c in hx_scales:
            phi = _Features.fit(t[a], (c * hx,), landmarks, rng, linear=linear)
            Fx = phi(t)
            beta, lam, xi, loss = _kiv_half(Fx[a], Fx[b], Fz[a], Fz[b], yc[a], yc[b], lambdas, xis, criterion)
            if best is None or loss < best[0]:
                best = (loss, phi, beta, dict(lam=lam, xi=xi, hx_scale=c))
        parts.append((best[1], best[2]))
        h = best[3]
        h["lam_at_edge"] = bool(len(lambdas) > 1 and h["lam"] in (lambdas[0], lambdas[-1]))
        h["xi_at_edge"] = bool(len(xis) > 1 and h["xi"] in (xis[0], xis[-1]))
        info["halves"].append(h)
    return KernelFitMulti(sx, parts, y_mean, info)


def fit_rkhs_minimax_multi(X: np.ndarray, y: np.ndarray, Z: np.ndarray, seed: int = 0, lams=MMR_LAMS, hx_scales=HX_SCALES,
                           z_scales=Z_SCALES, linear: float = 1.0, folds: int = 5, statistic: str = "V",
                           landmarks: int | None = None) -> KernelFitMulti:
    """`symiv.baselines.mliv.fit_rkhs_minimax`, line by line, on the d columns of log x (module docstring)."""
    y = np.asarray(y, dtype=float)
    t_raw, z_raw = np.log(as_2d(X)), as_2d(Z)
    landmarks = default_landmarks(t_raw.shape[1]) if landmarks is None else landmarks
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
    info = dict(lam=float(lams[j]), hx_scale=c, hx=hx, hz=hz, lam_at_edge=bool(len(lams) > 1 and j in (0, len(lams) - 1)))
    return KernelFitMulti(sx, [(phi, beta)], y_mean, info)
