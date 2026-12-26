"""The procedure of the paper in one call: the average of the tested closed forms, with the interval that repeats the tests.

    from symiv.tested_average import fit_tested_average
    r = fit_tested_average(X, y, Z, functional=F, n_boot=99, seed=1)
    r.state            # "average" (of r.k formulas) or "spline"
    r(Xnew)            # the reported estimate of f
    r.estimate, r.lower, r.upper   # functional(g) at the reported estimate, and its interval
    r.check            # the check of the control-function condition (J, df, p)

The model is y = f(x) + g(v) + e with v the residuals of the first stage of log x on the instruments (the control-function
condition); every regressor is endogenous and has its instruments in Z (no exogenous regressors here).

Steps. (1) `symiv.formula_cf.fit_formula` gives the first step (the control-function spline, tuned by cross-validation) and
the candidates (library, templates, search fronts) estimated by nonlinear least squares with the control spline, with their
BIC. (2) The `top` (five) distinct candidates with the smallest BIC are put to two tests at the level `alpha` (5%), both
allowing for the estimated first stage (`symiv.gated`): lack of fit against the basis of a richer spline (the basis of the
first step raised by two sizes of the grid `GRID`), and the J test of the instruments' moments. (3) Those that pass both are
averaged with weights proportional to exp(-BIC/2) (weights below `FLOOR_W` dropped); if none passes, the first-step spline is
reported. (4) The interval: pairs (or whole clusters) are resampled; in every resample the same `top` forms are estimated
again from their constants of the sample, the two tests are repeated (richer basis: that of the sample, at the resampled
rows; clusters of the resample), and the draw is the functional of the average of the forms that pass in the resample, or, if
none passes, of the spline of the resample with the tuning of the sample. The interval is the percentile interval of the
draws; `fell` is the share of the resamples in which no form passed. The statistics of a resample are not recentred, so the
tests reject more often in the resamples than in the sample and the interval is in good part that of the spline: it is a
device whose coverage is measured by simulation, not a theorem.

What is reported beside it: the check of the control-function condition (`symiv.cfcheck.spline_j`; a rejection says the
condition is doubtful, and then nothing here should be relied on); the richer spline and its interval (the estimate to
compare with when the law may be outside the class of the candidates, where the interval of the average covers too rarely);
and a shape diagnostic over the central 98% of the sample (range of the fitted values, the share of rows outside bounds if
given, the direction of the fitted function in every regressor). None of these enters the selection.

This module repeats, without changing them, the computations of the experiment script of the calibrated study (estimator
`G5_u2`, interval `B5_u2`); `tests/test_tested_average.py` checks that the numbers agree.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence

import numpy as np

from symiv import pcf
from symiv.baselines import multi as B
from symiv.cfcheck import spline_j
from symiv.criteria import clustered
from symiv.criteria.multi import multi_criterion
from symiv.formula_boot import distinct_forms
from symiv.formula_cf import BOUND, MAX_NFEV, FormulaFit, fit_formula
from symiv.gated import Tester, form_tests
from symiv.metrics_multi import log_gradient

__all__ = ["TestedAverage", "fit_tested_average", "tested_average", "GRID", "TOP", "ALPHA", "FLOOR_W", "RAISE"]

GRID = (1, 4, 6, 8, 10, 12)  # sizes of the spline basis: the grid of the first step, continued
RAISE = 2  # the richer basis: the size of the first step raised by this many steps of GRID
TOP = 5  # the forms that are tested
ALPHA = 0.05  # level of each of the two tests
FLOOR_W = 1e-6  # weights below this are dropped from the average of the sample
MIN_DEFINED = 0.95  # an interval is given if at least this share of the resamples gave a draw
GATE = "u2"  # name of the richer basis in the records


def raised(J: int, steps: int = RAISE) -> int:
    return GRID[min(GRID.index(J) + steps, len(GRID) - 1)]


def cf_fixed(X: np.ndarray, y: np.ndarray, Z: np.ndarray, J: int, q: int) -> B.ControlFunctionFit:
    """The last step of `fit_control_function` with the tuning (J, q) given: no cross-validation."""
    crit = multi_criterion(Z)
    T = np.log(B.as_2d(X))
    A = crit.A
    V = T - A @ (A.T @ T)
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


class Average:
    """A weighted average of formulas at their constants: parts (weight, form, constants)."""

    def __init__(self, parts):
        self.parts = parts

    def __call__(self, X) -> np.ndarray:
        X = B.as_2d(np.asarray(X, dtype=float))
        return sum(w * form(X, th) for w, form, th in self.parts)


def bic_weights(bics) -> np.ndarray:
    b = np.asarray(bics, dtype=float)
    w = np.exp(-(b - b.min()) / 2)
    return w / w.sum()


def percentile_interval(D: np.ndarray, level: float = 0.95) -> tuple[np.ndarray, np.ndarray]:
    lo, hi = np.full(D.shape[1], np.nan), np.full(D.shape[1], np.nan)
    for j in range(D.shape[1]):
        v = np.sort(D[np.isfinite(D[:, j]), j])
        if len(v) and len(v) >= MIN_DEFINED * len(D):
            k = max(1, int(np.floor((len(v) + 1) * (1 - level) / 2 + 1e-9)))
            lo[j], hi[j] = v[k - 1], v[len(v) - k]
    return lo, hi


def resampler(cluster, n: int):
    """rng -> (rows, cluster labels of the rows or None). With clusters, whole clusters are drawn and a cluster drawn twice
    is two clusters of the resample."""
    if cluster is None:
        return lambda rng: (rng.integers(0, n, n), None)
    codes = np.unique(cluster, return_inverse=True)[1]
    rows = np.split(np.argsort(codes, kind="stable"), np.cumsum(np.bincount(codes))[:-1])

    def draw(rng):
        gs = rng.integers(0, len(rows), len(rows))
        return np.concatenate([rows[g] for g in gs]), np.concatenate([np.full(len(rows[g]), j) for j, g in enumerate(gs)])

    return draw


def _criterion(Z, cluster):
    crit = multi_criterion(Z)
    return crit if cluster is None else clustered(crit, cluster)


def _passes(t: dict, alpha: float) -> bool:
    return bool(t[GATE][2] >= alpha and t["J"][2] >= alpha)


def default_functional(X: np.ndarray, step: float = 1e-3) -> Callable:
    """g -> (g at the vector of medians of X, d g / d log x_j there, j = 1..d)."""
    P = np.median(B.as_2d(X), axis=0)[None, :]

    def F(g) -> np.ndarray:
        with np.errstate(all="ignore"):
            return np.r_[np.asarray(g(P), dtype=float).reshape(-1), log_gradient(g, P, step)[0]]

    return F


@dataclass
class TestedForm:
    __test__ = False  # not a test class (pytest)

    expr: str  # the formula at its estimated constants
    found: str  # as proposed, with its constants free
    sources: list[str]
    n_constants: int
    bic: float
    lack_of_fit: tuple[float, int, float]  # statistic, degrees of freedom, p-value (richer basis)
    J: tuple[float, int, float]
    passed: bool
    weight: float  # in the reported average (0 if not in it)


@dataclass
class TestedAverage:
    __test__ = False

    state: str  # "average" or "spline"
    k: int  # number of formulas averaged (0: the spline)
    forms: list[TestedForm]  # the tested forms, by BIC
    check: dict  # the check of the control-function condition: J, df, p
    tuning: tuple[int, int]  # (J, q) of the first step; the richer basis has J raised
    estimate: np.ndarray  # functional at the reported estimate
    lower: np.ndarray | None
    upper: np.ndarray | None
    fell: float | None  # share of the resamples in which no form passed
    defined: int | None  # resamples that gave a draw
    richer_estimate: np.ndarray  # functional at the richer spline, and its interval (tuning held)
    richer_lower: np.ndarray | None
    richer_upper: np.ndarray | None
    shape: dict
    fit: FormulaFit = field(repr=False)
    _g: Callable = field(repr=False, default=None)
    _spline: Callable = field(repr=False, default=None)
    _richer: Callable = field(repr=False, default=None)

    def __call__(self, X) -> np.ndarray:
        """The reported estimate of f."""
        return np.asarray(self._g(B.as_2d(np.asarray(X, dtype=float))), dtype=float).reshape(-1)

    def spline(self, X) -> np.ndarray:
        """The first-step spline (tuned by cross-validation)."""
        return np.asarray(self._spline(B.as_2d(np.asarray(X, dtype=float))), dtype=float).reshape(-1)

    def richer_spline(self, X) -> np.ndarray:
        return np.asarray(self._richer(B.as_2d(np.asarray(X, dtype=float))), dtype=float).reshape(-1)

    def summary(self) -> str:
        head = (f"control-function check: J = {self.check['J']:.2f}, df = {self.check['df']}, p = {self.check['p']:.3f}"
                + ("  (REJECTED at 5%: the condition is doubtful)" if self.check["p"] < ALPHA else ""))
        if self.state == "average":
            body = [f"reported: the average of {self.k} formula(s)"] + [f"  {f.weight:.3f}  {f.expr}" for f in self.forms if f.weight > 0]
        else:
            body = ["reported: the first-step spline (no tested form passed both tests)"]
        return "\n".join([head, *body])


def shape_diagnostic(g: Callable, X: np.ndarray, bounds: tuple[float, float] | None = None, step: float = 1e-3) -> dict:
    """Over the rows of X with every regressor between its 1st and 99th percentile: the range of g, the share of those rows
    with g outside `bounds`, and for each regressor the shares of rows where g increases and decreases in it."""
    X = B.as_2d(np.asarray(X, dtype=float))
    lo, hi = np.quantile(X, [0.01, 0.99], axis=0)
    Xi = X[np.all((X >= lo) & (X <= hi), axis=1)]
    with np.errstate(all="ignore"):
        v = np.asarray(g(Xi), dtype=float).reshape(-1)
        G = log_gradient(g, Xi, step)
    out = dict(rows=int(len(Xi)), min=float(np.nanmin(v)), max=float(np.nanmax(v)),
               increasing=[float(np.mean(G[:, j] > 0)) for j in range(X.shape[1])], decreasing=[float(np.mean(G[:, j] < 0)) for j in range(X.shape[1])])
    out["monotone"] = [bool(a == 1.0 or b == 1.0) for a, b in zip(out["increasing"], out["decreasing"])]
    if bounds is not None:
        out["outside_bounds"] = float(np.mean((v < bounds[0]) | (v > bounds[1])))
    return out


def tested_average(fit: FormulaFit, X, y, Z, functional: Callable | None = None, *, cluster=None, n_boot: int = 99, seed: int = 0,
                   level: float = 0.95, alpha: float = ALPHA, top: int = TOP, bounds: tuple[float, float] | None = None) -> TestedAverage:
    """Steps (2) to (4) of the module docstring from a fit of `fit_formula` on the same sample (X, y, Z, cluster).
    `functional(g)`: a number or a vector, g a callable on an (m, d) array (default: `default_functional`). `n_boot=0`: no
    interval. `seed`: of the resamples."""
    X, Z = B.as_2d(np.asarray(X, dtype=float)), B.as_2d(np.asarray(Z, dtype=float))
    y = np.asarray(y, dtype=float).reshape(-1)
    cl = None if cluster is None else np.asarray(cluster).reshape(-1)
    n = len(y)
    raw_F = functional if functional is not None else default_functional(X)
    F = lambda g: np.atleast_1d(np.asarray(raw_F(g), dtype=float))  # noqa: E731
    with np.errstate(all="ignore"):
        crit = _criterion(Z, cl)
        ctrl = pcf.control(X, crit)
        J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
        Ju = raised(J)
        cfu = cf_fixed(X, y, Z, Ju, q)
        T = np.log(X)
        tester = Tester(ctrl, crit, {GATE: cfu.basis(T)})
        forms = distinct_forms(fit.candidates, X, float(y.std()), top=top)
        tests = [form_tests(tester, form, th, X, y, BOUND) for _, form, th in forms]
        ok = [_passes(t, alpha) for t in tests]
        keep_idx = [k for k in range(len(forms)) if ok[k]]
        weight = [0.0] * len(forms)
        if keep_idx:
            w = bic_weights([forms[k][0].bic for k in keep_idx])
            kept = [(wi, k) for wi, k in zip(w, keep_idx) if wi > FLOOR_W]
            tot = sum(wi for wi, _ in kept)
            for wi, k in kept:
                weight[k] = float(wi / tot)
            g = Average([(weight[k], forms[k][1], forms[k][2]) for _, k in kept])
            state, k_rep = "average", len(kept)
        else:
            g, state, k_rep = fit.first_step, "spline", 0
        sj = spline_j(X, y, fit.first_step, ctrl, crit)
        est, est_u = F(g), F(cfu)
        trip = lambda t: (float(t[0]), int(t[1]), float(t[2]))  # noqa: E731
        listed = [TestedForm(expr=str(form.expr(th)), found=c.expr, sources=list(c.sources), n_constants=int(c.n_constants), bic=float(c.bic),
                             lack_of_fit=trip(t[GATE]), J=trip(t["J"]), passed=p, weight=wt)
                  for (c, form, th), t, p, wt in zip(forms, tests, ok, weight)]
        lower = upper = lower_u = upper_u = None
        fell = defined = None
        if n_boot > 0:
            m = len(est)
            draws, draws_u = np.full((n_boot, m), np.nan), np.full((n_boot, m), np.nan)
            n_fell = 0
            rng, draw = np.random.default_rng(seed), resampler(cl, n)
            basis_u = cfu.basis
            for b in range(n_boot):
                idx, clb = draw(rng)
                try:
                    Xb, yb, Zb = X[idx], y[idx], Z[idx]
                    ctb = pcf.control(Xb, multi_criterion(Zb))
                    draws_u[b] = F(cf_fixed(Xb, yb, Zb, Ju, q))
                    tb = Tester(ctb, _criterion(Zb, clb), {GATE: basis_u(np.log(Xb))})
                    fb = {}
                    for k, (_, form, th) in enumerate(forms):
                        try:
                            gb = pcf.fit_pcf(form, Xb, yb, ctb, [th], bound=BOUND, max_nfev=MAX_NFEV)
                            if np.isfinite(gb.bic):
                                thb = np.asarray(gb.theta, dtype=float)
                                fb[k] = (float(gb.bic), form, thb, _passes(form_tests(tb, form, thb, Xb, yb, BOUND), alpha))
                        except Exception:
                            pass
                    ks = [k for k in range(len(forms)) if k in fb and fb[k][3]]
                    if ks:
                        wb = bic_weights([fb[k][0] for k in ks])
                        draws[b] = F(Average([(wi, fb[k][1], fb[k][2]) for wi, k in zip(wb, ks)]))
                    else:
                        draws[b] = F(cf_fixed(Xb, yb, Zb, J, q))
                        n_fell += 1
                except Exception:
                    continue
            lower, upper = percentile_interval(draws, level)
            lower_u, upper_u = percentile_interval(draws_u, level)
            fell, defined = n_fell / n_boot, int(np.all(np.isfinite(draws), axis=1).sum())
        shape = shape_diagnostic(g, X, bounds)
    return TestedAverage(state=state, k=k_rep, forms=listed, check=dict(J=float(sj.J), df=int(sj.df), p=float(sj.p)), tuning=(J, q), estimate=est,
                         lower=lower, upper=upper, fell=fell, defined=defined, richer_estimate=est_u, richer_lower=lower_u, richer_upper=upper_u,
                         shape=shape, fit=fit, _g=g, _spline=fit.first_step, _richer=cfu)


def fit_tested_average(X, y, Z, functional: Callable | None = None, *, fronts: Sequence[Sequence[str]] | None = None, n_searches: int | None = None,
                       library: Sequence[str] | None = None, cluster=None, n_boot: int = 99, seed: int = 0, boot_seed: int | None = None,
                       level: float = 0.95, alpha: float = ALPHA, top: int = TOP, bounds: tuple[float, float] | None = None) -> TestedAverage:
    """The procedure in one call. `fronts`: saved search fronts (lists of formula strings; `[]` for the lists alone, no
    search); with `fronts=None` the searches are run (they need PySR and Julia), `n_searches` of them (default: that of
    `fit_formula`). `library`: the library forms of an earlier fit of the same sample. `cluster`: labels, for clustered
    variances and resampling of whole clusters. `seed`: of the first step, the library ranking and the searches;
    `boot_seed`: of the resamples (default: `seed`). The other arguments: `tested_average`."""
    kw = {} if n_searches is None else dict(n_searches=n_searches)
    with np.errstate(all="ignore"):
        fit = fit_formula(X, y, Z, seed=seed, fronts=fronts, library=library, cluster=cluster, **kw)
    return tested_average(fit, X, y, Z, functional, cluster=cluster, n_boot=n_boot, seed=seed if boot_seed is None else boot_seed, level=level,
                          alpha=alpha, top=top, bounds=bounds)
