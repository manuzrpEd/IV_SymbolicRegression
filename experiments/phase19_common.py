"""Phase 19, shared code: the audit subset, the report of `symiv.identification` taken apart, the audited
minimizations and the calibrated critical value. Used by phase19_audit.py, phase19_stat.py and phase19_fullset.py.

Nothing here changes the method. `prepare` and `verdict_of` repeat the steps of
`symiv.identification.identification_report` with its own functions (`fit_gmm`, `s_statistic`, `ar_interval`,
`wald_se`), so that the S statistic of each candidate, its minimizer and its guards can be read and replaced;
`reproduces` checks on every run that the copy returns what the original returns.

The audit subset (fixed before anything was computed on it; the records had been seen, see phase19_audit.py):
the runs of Phase 17 in the cells `strong`, `het` and `D8`, seeds 500 and 501, all 36 laws, first search only
(grids `out` and `in`): 3 x 2 x 36 = 216 runs. The samples are drawn again from the seeds as `phase12.compute`
draws them. Candidate set (c): the plain front and the eleven templates.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json  # noqa: E402
import time  # noqa: E402
from dataclasses import dataclass, field  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.integrate import quad  # noqa: E402
from scipy.linalg import eigh  # noqa: E402
from scipy.optimize import brentq, differential_evolution, minimize  # noqa: E402
from scipy.stats import chi2, qmc  # noqa: E402

import phase17  # noqa: E402  (registers the laws, also in the worker processes)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, read  # noqa: E402

from symiv._lsq import robust_least_squares  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.envelope import report_guards, trimmed_rms  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import _INVALID, fit_gmm  # noqa: E402
import symiv.identification as _identification  # noqa: E402
from symiv.identification import ar_interval, s_statistic, wald_se  # noqa: E402

# `identification.ar_statistic` falls back on a pseudo-inverse when the weight matrix cannot be solved, and the
# pseudo-inverse itself raises LinAlgError ("SVD did not converge") when the matrix holds non-finite entries. With
# the envelope the values of a formula are bounded and this does not happen; without it (the conventional
# statistic) a search over the cube reaches such constants and the report would stop. In the processes of
# Phase 19 the statistic is wrapped so that such a point has an infinite statistic, which is what the function
# returns for every other undefined point. Where the original returns a value the wrapper returns the same value.
_ar_original = _identification.ar_statistic


def ar_statistic(*args, **kwargs) -> float:
    try:
        return _ar_original(*args, **kwargs)
    except (np.linalg.LinAlgError, ValueError):
        return np.inf


_identification.ar_statistic = ar_statistic

OUT_DIR = Path(__file__).parent / "phase19"
CELLS = ("strong", "het", "D8")
SEEDS = (500, 501)
ARM = "c"
BOUND, LEVEL, TAU, SD_FLOOR = 10.0, 0.95, 0.2, 0.1
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}
N_STARTS = 40  # starts of an audited minimization, spread over the cube by a Latin hypercube
DE_POP, DE_ITER = 15, 100  # differential evolution: 15 p members, at most 100 generations
BIG = 1e8
IDS = ("grid", "setting", "law", "n", "seed")


def out_dir(trial: bool) -> Path:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d


def key(r: dict) -> tuple:
    return tuple(r[k] for k in IDS)


def family(law: str) -> str:
    return law.split("_")[1] if law.startswith("p17_") else "textbook"


def subset(trial: bool) -> list[dict]:
    """The scored runs of the audit subset, or with `trial` the trial runs of Phase 17 at n = 2,000 (seeds 900 and
    above, never part of an evaluation), on which the scripts are tested."""
    arms, _ = arms_and_analysis(trial)
    if trial:
        rows = [r for r in arms if r["n"] == 2000]
    else:
        rows = [r for r in arms if r["grid"] in ("out", "in") and r["setting"] in CELLS and r["seed"] in SEEDS]
    return sorted({key(r): r for r in rows}.values(), key=key)


def arms_and_analysis(trial: bool):
    _, ARMS, ANALYSIS = phase17.files(trial)
    arms = [r for r in read(ARMS) if "error" not in r and r["d"] == 1 and r["diagnostic"]["arm"] == ARM]
    analysis = {key(r): r for r in read(ANALYSIS) if "exception" not in r}
    return arms, analysis


def sample_of(rec: dict):
    s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
    return s, default_criterion(s)


def pool_of(rec: dict) -> list[dict]:
    return [c for c in rec["candidates"] if ARM_SETS[ARM] & set(c["sets"])]


def error_to_law(values: np.ndarray, f0: np.ndarray) -> float:
    return float(np.sqrt(np.mean((values - f0) ** 2)) / f0.std()) if np.all(np.isfinite(values)) else float("inf")


def done_keys(path: Path, bad: str = "exception") -> set:
    return {key(r) for r in read(path) if bad not in r} if path.exists() else set()


# ------------------------------------------------------------------ the report, taken apart


@dataclass
class Item:
    """One form of the report: the selected one (role "selected") or a candidate with another form."""

    expr: str
    role: str
    form: object
    theta_gmm: np.ndarray  # its two-step GMM fit, from which the cap is computed and the S search starts
    guards: dict  # envelope and cap, as keyword arguments of ar_statistic ({} without guards)
    n_starts: int
    S: float = float("nan")  # as the report computes it
    theta_s: np.ndarray | None = None


@dataclass
class Prep:
    X: np.ndarray
    y: np.ndarray
    crit: object
    seed: int
    c: float  # the chi-square critical value of the report
    items: list[Item]  # items[0] is the selected form
    f_hat: np.ndarray  # the reference function: the two-step fit of the selected form
    sd: float
    se: np.ndarray
    keep: int
    interval_cache: dict = field(default_factory=dict)

    @property
    def selected(self) -> Item:
        return self.items[0]

    def stat(self, it: Item):
        return lambda theta: ar_statistic(it.form, self.X, self.y, self.crit, np.asarray(theta, dtype=float), **it.guards)

    def distance(self, values: np.ndarray) -> float:
        return trimmed_rms(values, self.f_hat, self.keep) / self.sd if np.all(np.isfinite(values)) else float("inf")


def prepare(selected_expr: str, pool: list[str], X, y, crit, seed: int, guarded: bool = True, with_S: bool = True) -> Prep:
    """The steps of `identification_report` up to and including the S statistics, with its defaults.
    guarded = False: no envelope and no cap (the conventional statistic)."""
    d = X.shape[1]

    def guards(res):
        return report_guards(y, res) if guarded else {}

    form = parametrize(selected_expr, d)
    fit = fit_gmm(form, X, y, crit, bound=BOUND, seed=seed)
    f_hat = form(X, fit.theta)
    finite = bool(np.all(np.isfinite(f_hat)))
    sd = max(float(f_hat.std()) if finite else 0.0, SD_FLOOR * float(np.std(y)))
    items = [Item(str(selected_expr), "selected", form, fit.theta, guards(y - f_hat if finite else y - y.mean()), 3)]
    sel_form = str(form.form)
    for e in pool:
        try:
            cf = parametrize(e, d)
        except Exception:
            continue
        if str(cf.form) == sel_form:
            continue
        cfit = fit_gmm(cf, X, y, crit, bound=BOUND, n_starts=2, seed=seed)
        r_c = y - cf(X, cfit.theta)
        if not np.all(np.isfinite(r_c)):
            continue
        items.append(Item(str(e), "candidate", cf, cfit.theta, guards(r_c), 2))
    prep = Prep(X, y, crit, seed, float(chi2.ppf(LEVEL, crit.K)), items, f_hat, sd, wald_se(form, X, y, crit, fit.theta),
                int(np.ceil(0.95 * len(y))))
    if with_S:
        for it in items:
            it.S, it.theta_s = s_statistic(it.form, X, y, crit, it.theta_gmm, BOUND, n_starts=it.n_starts, seed=seed, **it.guards)
            it.S = float(it.S)
    return prep


def verdict_of(prep: Prep, S: list[tuple[float, np.ndarray]] | None = None, critical: list[float] | None = None) -> dict:
    """The verdict of the report from the S statistic and minimizer of each item (default: as the report computes
    them) and a critical value for each (default: the chi-square one). With another critical value for the
    selected form its AR intervals are computed at the level of chi-square(K) that has this critical value."""
    S = S or [(it.S, it.theta_s) for it in prep.items]
    critical = critical or [prep.c] * len(prep.items)
    sel, (S_sel, th_sel), c_sel = prep.selected, S[0], critical[0]
    bounded = []
    if S_sel <= c_sel:
        ck = (np.asarray(th_sel, dtype=float).tobytes(), round(float(c_sel), 10))
        if ck not in prep.interval_cache:
            level = float(chi2.cdf(c_sel, prep.crit.K)) if abs(c_sel - prep.c) > 1e-12 else LEVEL
            b = []
            for j in range(sel.form.n_constants):
                step = float(prep.se[j]) if np.isfinite(prep.se[j]) and prep.se[j] > 0 else 0.05 * max(1.0, abs(th_sel[j]))
                lo, hi, lb, hb = ar_interval(sel.form, prep.X, prep.y, prep.crit, th_sel, j, step, BOUND, level, **sel.guards)
                b.append(bool(lb and hb))
            prep.interval_cache[ck] = b
        bounded = prep.interval_cache[ck]
    dist, in_set = [0.0], [bool(S_sel <= c_sel)]
    for it, (s, th), c in zip(prep.items[1:], S[1:], critical[1:]):
        dist.append(prep.distance(it.form(prep.X, th)))
        in_set.append(bool(s <= c))
    others = [dist[i] for i in range(1, len(dist)) if in_set[i]]
    far = any(dv > TAU for dv in others)
    verdict = "rejected" if S_sel > c_sel else ("weakly identified" if far or not all(bounded) else "identified")
    return dict(verdict=verdict, S_selected=float(S_sel), in_set=in_set, distance=dist, n_in_set=len(others),
                max_distance=float(max(others, default=0.0)), intervals_bounded=bool(all(bounded)))


def reproduces(v: dict, diagnostic: dict, tol: float = 1e-6) -> dict:
    """Does the copy of the report return the saved diagnostic of the run?"""
    dS = abs(v["S_selected"] - diagnostic["S_selected"])
    dD = abs(v["max_distance"] - diagnostic["max_distance"])
    ok = (v["verdict"] == diagnostic["verdict"] and v["n_in_set"] == diagnostic["n_in_set"]
          and dS <= tol * max(1.0, abs(diagnostic["S_selected"])) and dD <= tol * max(1.0, abs(diagnostic["max_distance"])))
    return dict(ok=bool(ok), dS=float(dS), d_distance=float(dD), verdict_saved=diagnostic["verdict"], n_in_set_saved=diagnostic["n_in_set"])


# ------------------------------------------------------------------ audited minimizations


def _finite(obj):
    def f(t):
        v = obj(t)
        return float(v) if np.isfinite(v) else BIG

    return f


def _moment_fit(form, X, y, crit, W_sqrt, start):
    """A bounded least-squares fit of the moments scaled by W_sqrt, as the steps of `fit_gmm`."""
    def scaled(theta):
        r = y - form(X, theta)
        return W_sqrt @ crit.moments(r) if np.all(np.isfinite(r)) else np.full(W_sqrt.shape[0], _INVALID)

    eps = 1e-9 * BOUND
    res = robust_least_squares(scaled, np.clip(start, -BOUND + eps, BOUND - eps), bounds=(-BOUND, BOUND))
    return (None, np.inf) if res is None else (res.x, float(2 * res.cost))


def audit_J(form, X, y, crit, W_sqrt, known: list[np.ndarray], seed: int) -> dict:
    """The minimum over the cube of J(theta) = ||W A'r(theta)||^2, the statistic of the selection: bounded least
    squares from N_STARTS Latin-hypercube starts and from the known points, and differential evolution over the
    cube followed by a least-squares polish."""
    p = form.n_constants
    t0 = time.time()

    def J(theta):
        r = y - form(X, theta)
        if not np.all(np.isfinite(r)):
            return BIG * BIG
        m = W_sqrt @ crit.moments(r)
        return float(m @ m)

    starts = list(qmc.scale(qmc.LatinHypercube(d=p, seed=seed).random(N_STARTS), -BOUND, BOUND)) + [np.asarray(k, dtype=float) for k in known]
    best_x, best_v, vals = None, np.inf, []
    for s in starts:
        x, v = _moment_fit(form, X, y, crit, W_sqrt, s)
        vals.append(v)
        if v < best_v:
            best_x, best_v = x, v
    de = differential_evolution(J, [(-BOUND, BOUND)] * p, seed=seed, popsize=DE_POP, maxiter=DE_ITER, tol=1e-8, polish=False, init="latinhypercube")
    x, v = _moment_fit(form, X, y, crit, W_sqrt, de.x)
    de_v = min(float(de.fun), v)
    if de_v < best_v:
        best_x, best_v = (x if v <= de.fun else de.x), de_v
    return dict(value=float(best_v), theta=None if best_x is None else [float(t) for t in best_x], de=float(de_v),
                starts=len(starts), secs=time.time() - t0)


def audit_S(form, X, y, crit, guards: dict, known: list[np.ndarray], seed: int) -> dict:
    """The minimum over the cube of the Anderson-Rubin statistic with the guards given (the cap fixed at the value
    the report computed). From each of N_STARTS Latin-hypercube starts: (a) a bounded least-squares fit of the
    unweighted moments and then L-BFGS-B on the statistic from where it ends, skipped when that point was already
    searched from; (b) L-BFGS-B on the statistic from the start itself when the statistic is finite there.
    The known points (the report's minimizer and its GMM fit) are searched from as well. The three lowest results
    are polished by Nelder-Mead with the report's tolerances. Then differential evolution over the cube, polished
    the same way. Where the statistic is infinite (outside the envelope, or not defined) it is set to 1e8."""
    p = form.n_constants
    t0 = time.time()
    box = [(-BOUND, BOUND)] * p
    n_eval = [0]

    def raw(theta):
        n_eval[0] += 1
        return ar_statistic(form, X, y, crit, np.clip(theta, -BOUND, BOUND), **guards)

    obj = _finite(raw)
    eye = np.eye(crit.K) / np.sqrt(len(y))

    def local(x0):
        res = minimize(obj, np.clip(x0, -BOUND, BOUND), method="L-BFGS-B", bounds=box, options=dict(maxiter=200))
        return np.clip(res.x, -BOUND, BOUND), float(res.fun)

    results, seen, n_inf = [], [], 0
    lhs = list(qmc.scale(qmc.LatinHypercube(d=p, seed=seed + 1).random(N_STARTS), -BOUND, BOUND))
    for s in lhs + [np.asarray(k, dtype=float) for k in known]:
        x1, _ = _moment_fit(form, X, y, crit, eye, s)
        if x1 is not None and all(np.max(np.abs(x1 - q)) > 1e-5 for q in seen):
            seen.append(x1)
            results.append(local(x1))
        if np.isfinite(raw(s)):
            results.append(local(s))
        else:
            n_inf += 1
    results.sort(key=lambda r: r[1])

    def polish(x, v):
        res = minimize(obj, x, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-6, maxfev=300 * p))
        return (np.clip(res.x, -BOUND, BOUND), float(res.fun)) if res.fun < v else (x, v)

    top = [polish(x, v) for x, v in results[:3]]
    best_x, best_v = min(top, key=lambda r: r[1]) if top else (None, np.inf)
    de = differential_evolution(obj, box, seed=seed, popsize=DE_POP, maxiter=DE_ITER, tol=1e-8, polish=False, init="latinhypercube")
    dx, dv = polish(*local(de.x)) if de.fun < BIG else (de.x, float(de.fun))
    if dv < best_v:
        best_x, best_v = dx, dv
    # distinct local minima below the best plus 1 found by the starts: a measure of how many basins there are
    near = [x for x, v in results if v <= best_v + 1.0]
    distinct = []
    for x in near:
        if all(np.max(np.abs(x - q)) > 1e-3 * BOUND for q in distinct):
            distinct.append(x)
    return dict(value=float(best_v) if best_v < BIG else float("inf"), theta=None if best_x is None else [float(t) for t in best_x],
                de=float(dv) if dv < BIG else float("inf"), starts=len(lhs) + len(known), starts_infinite=n_inf, searched=len(results),
                basins_within_1=len(distinct), evals=n_eval[0], secs=time.time() - t0)


# ------------------------------------------------------------------ the calibrated critical value


def cap_eigenvalues(form, X, y, crit, theta, cap: float | None) -> np.ndarray:
    """lambda: the eigenvalues of Omega_w^{-1/2} Sigma_hat Omega_w^{-1/2} at theta, with Sigma_hat the estimated
    variance of the moments from the residuals as they are and Omega_w the one from the residuals winsorized at
    the cap. Every lambda is at least one; all are one when no residual exceeds the cap."""
    r = y - form(X, np.asarray(theta, dtype=float))
    K = crit.K
    if cap is None or not np.all(np.isfinite(r)) or np.max(np.abs(r)) <= cap:
        return np.ones(K)
    try:
        lam = eigh(crit.variance(r), crit.variance(np.clip(r, -cap, cap)), eigvals_only=True)
    except (np.linalg.LinAlgError, ValueError):
        return np.ones(K)
    return np.clip(lam, 1.0, None)


_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)


def imhof_sf(x: float, lam: np.ndarray, eps: float = 1e-9) -> float:
    """P(sum_j lam_j chi2_1 > x) by Imhof's (1961) inversion formula,

        1/2 + (1/pi) int_0^inf sin(theta(u)) / (u rho(u)) du,
        theta(u) = (1/2) sum_j atan(lam_j u) - x u / 2,   rho(u) = prod_j (1 + lam_j^2 u^2)^(1/4).

    The integral is cut at U with (2 / (pi K)) U^(-K/2) prod_j lam_j^(-1/2) <= eps, Imhof's bound on the tail, and
    computed by a 16-point Gauss-Legendre rule on panels of width pi / max(x, sum lam) (at least four panels for
    each oscillation of the integrand). With too many panels (K of one or two) scipy's adaptive rule is used."""
    lam = np.asarray(lam, dtype=float)
    K = len(lam)
    U = (2.0 / (np.pi * K * eps) * float(np.prod(lam ** -0.5))) ** (2.0 / K)
    panels = int(np.ceil(U * max(float(x), float(lam.sum())) / np.pi)) + 8
    if panels > 40000:
        def integrand(u):
            if u == 0.0:
                return 0.5 * (lam.sum() - x)
            return np.sin(0.5 * np.sum(np.arctan(lam * u)) - 0.5 * x * u) / (u * np.exp(0.25 * np.sum(np.log1p((lam * u) ** 2))))

        val, _ = quad(integrand, 0.0, np.inf, limit=400, epsabs=1e-9, epsrel=1e-7)
        return 0.5 + val / np.pi
    h = U / panels
    u = (h * (np.arange(panels)[:, None] + 0.5 * (_GL_X[None, :] + 1.0))).ravel()
    lu = lam[None, :] * u[:, None]
    f = np.sin(0.5 * np.arctan(lu).sum(axis=1) - 0.5 * x * u) / (u * np.exp(0.25 * np.log1p(lu ** 2).sum(axis=1)))
    return 0.5 + float(f @ np.tile(_GL_W, panels)) * 0.5 * h / np.pi


_DRAWS: dict[int, np.ndarray] = {}
FALLBACKS = [0]  # calls of `calibrated_critical` in this process that fell back on the simulated quantile


def simulated_quantile(lam: np.ndarray, level: float = LEVEL, draws: int = 20000, seed: int = 20261219) -> float:
    """The same quantile from 20,000 simulated draws with a fixed seed (the fallback, and a check of Imhof)."""
    K = len(lam)
    if K not in _DRAWS:
        _DRAWS[K] = np.random.default_rng([seed, K]).chisquare(1.0, size=(draws, K))
    return float(np.quantile(_DRAWS[K] @ np.asarray(lam, dtype=float), level))


def calibrated_critical(lam: np.ndarray, level: float = LEVEL) -> float:
    """The `level` quantile of sum_j lam_j chi2_1. Imhof's formula inverted by Brent's method; the chi-square
    quantile itself when every lambda is one; the simulated quantile if the numerical integration fails."""
    lam = np.asarray(lam, dtype=float)
    K = len(lam)
    base = float(chi2.ppf(level, K))
    if np.max(np.abs(lam - 1.0)) < 1e-10:
        return base
    sim = simulated_quantile(lam, level)
    try:
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            h = lambda x: imhof_sf(x, lam) - (1 - level)  # noqa: E731
            lo, hi = 0.97 * sim, 1.03 * sim  # the simulated quantile brackets the root closely; if not, the sure bracket
            if not (h(lo) > 0 > h(hi)):
                lo, hi = base * lam.min() * 0.999, base * lam.max() * 1.001
            q = brentq(h, lo, hi, xtol=1e-5 * base, rtol=1e-8)
        return float(q)
    except Exception:
        FALLBACKS[0] += 1
        return sim


def pct(k: int, n: int) -> str:
    return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"


def write_jsonl(fo, rec: dict) -> None:
    fo.write(json.dumps(rec, default=float) + "\n")
    fo.flush()
