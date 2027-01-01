"""Phase 45 (the specification: the commit that sets SPECIFIED = True, made before any wave other than 2022 is read;
the trials used the 2022 wave only, which the project had already analysed): the bias of the consumer price index read from the drift of the food
Engel curve, Mexico 2016 to 2024, with and without the assumption that the curve is linear in log expenditure.

    python experiments/fetch_waves.py                                        # the five waves and the price indices -> data/
    python experiments/phase45.py --part count                               # the units and the seeds; reads no wave
    python experiments/phase45.py --part trial --unit placebo --rows 4000 --reps 20 [--search]   # 2022 only, pseudo-waves
    python experiments/phase45.py --part trial --unit wave:2022 --rows 4000
    python experiments/phase45.py --part trial --check --rows 2000           # D of this file = D of phase42.estimators when W is empty
    python experiments/phase45.py --part run --workers 3                     # the design (jobs/phase45_chain.cmd)
    python experiments/phase45.py --part report [--trial]                    # -> phase45/report.md (records only)

STATUS. The specification. Up to this commit no wave other than 2022 has been read beyond its column names and row counts (`fetch_waves.py
--structure`); no share, mean, regression or plot of them exists. The trials use the 2022 wave only.

THE QUESTION. Hamilton (2001) and Costa (2001) read the drift over time of the food Engel curve, at fixed real
expenditure and relative prices, as the bias of the price index that deflates expenditure. The method assumes the food
share linear in log real expenditure (Working-Leser). Does the estimated bias change when the form is tested and, where
it is rejected, replaced by the procedure of the paper?

DATA. Five waves of ENIGH (new series): 2016, 2018, 2020, 2022, 2024; the household summary table; sample, variables
and sampling units of the paper's application (`phase10_enigh.load`: nuclear households, head aged 25 to 55, positive
wages and positive monetary expenditure; weights not used). Prices: INEGI's consumer price index by city, general and
food, averaged in logs over the cities of a state and over August to November of the wave's year (`fetch_waves.py`).
  y    the share of food at home in monetary expenditure (`ali_dentro / gasto_mon`)
  x0   real per-capita monetary expenditure, in tens of thousands of pesos of 2022 of the household's state: nominal
       expenditure times P_s,2022 / P_s,t, P the general index of state s (endogenous)
  x1   household size (exogenous)
  Z    log real per-capita wages (same deflator), log household size
  W    additive exogenous terms: a dummy for each wave after the first (their coefficients are the DRIFT), the log of
       the food index relative to the general index of the state in the wave, and state dummies (the indices are 100 in
       every city in July 2018, so price levels across states are not in them; the dummies take them)
  clusters: the primary sampling units of each wave.

MODEL. y = f(x0, x1) + W delta + g(v) + e: f the Engel curve, common to the waves; v the residual of log x0 on the
instrument functions of Z AND on W (W is its own instrument: the instrument matrix is that of
`symiv.criteria.multi.multi_criterion(Z)` with the columns of W added); g the control spline of the paper.
How the frozen procedure takes W. Nothing of `symiv` or of Phases 41 to 44 is changed. W delta is linear, so it is
projected out together with the control columns: the candidates are estimated by `symiv.pcf.fit_pcf` with a `Control`
whose projection is off [control columns, W] (the joint nonlinear least squares in theta and delta); the rivals that are
linear in their coefficients by `phase42`'s functions with the same projection; the first-step spline by least squares
on [basis, control columns, W], its tuning by the five-fold rule of the paper with W among the columns. The two tests
are those of `symiv.gated.Tester`, with the columns of W among the derivatives of the estimate (W delta is part of the
estimated function, linear in delta), so their variances include the estimation of delta and of the first stage.
`--check` verifies that with W empty the lines below give the D of `phase42.estimators` on the same sample.
D = G5_u2: among the five distinct candidates (library and templates; arm s: with the three searches) with the smallest
BIC, those that pass at 5% the lack of fit against the richer basis u2 and the J test, averaged with BIC weights, f and
delta alike; the first-step spline with its delta if none passes. I = B5_u2: 199 resamples of whole sampling units
within each wave; in each, the first stage, the control columns, the five forms, the two tests and the average are
computed again, and the spline of the resample with the tuning of the sample when no form passes.

THE BIAS. With measured prices P_m = P_true exp(b_t), real expenditure is understated by b_t and the curve shifts by
delta_t = f'(.) b_t to first order, f' the derivative of f in log x0. So at an evaluation point
    cumulative bias of wave t  = 1 - exp(-delta_t / f'),     annual bias = 1 - exp(-delta_T / (f' (T - 2016))), T = 2024,
which is Hamilton's formula when f is linear (f' = beta). When f is not linear the horizontal shift is not constant;
the first-order shift at the point is reported, at three points fixed before the outcomes are seen: the lower
quartile, the median and the upper quartile of x0 in the 2016 wave, household size at its 2016 median.
Identification of the drift when f is not linear: the wave effects are additive (a vertical shift common to all
expenditure levels), f is common to the waves, and relative prices enter linearly, as in Hamilton.

ESTIMATORS, on the same sample (all with W):
  H_iv    Hamilton: the linear form by 2SLS (instrument functions of Z and W)            <- the published method
  H_ols   the linear form by least squares;   H_cf  the linear form with the control columns
  Q_iv, Q_cf   the quadratic in log x0 (2SLS; control columns);   TL_cf  the translog with the control columns
  D       the procedure (above);  cf  the first-step spline (cross-validated);  cf_u2  the richer spline
  pli     the polynomial in the two logs with products, degree 1 to 3 by BIC;   lasso  post-lasso (as Phase 42)
Intervals (95%, percentile, the same 199 resamples) for every estimator, the choices repeated in every resample; W5_u2
(the tests of the sample held) beside I; and the interval of the paired difference H_iv - D (the two computed in the
same resample), recorded beside the rule: in the trial placebo the two estimates move together with the coefficient of
the relative price, so the difference is far better determined than either; the rule is on the difference.
Tests: the lack of fit against u2 and against the first-step basis, and J, for the linear, quadratic and translog
forms with the control columns and for the five forms of D; the check of the control-function condition (the J
statistic of the first-step spline, W among its columns).

UNITS. pooled:ns (five waves; D without searches), pooled:s (with the three searches, run on a random subsample of
32,000 rows of the pooled sample, the forms then estimated on every row), no2020:ns (without the pandemic wave),
placebo:ns (the 2022 wave alone, its sampling units dealt at random into five pseudo-waves that take the relative
prices of the real waves: the true drift is zero), and wave:Y:ns for each wave (W: state dummies; no resamples: the
tests of the forms and the check wave by wave). Resamples are checkpointed, so an interruption costs ten resamples.

DECISION RULE (fixed here; scored by `phase45_expect.py`). On pooled:ns, annual bias at the median point: the
conclusion CHANGES only if the 95% interval of the paired difference H_iv - D (the two computed in the same resample)
excludes zero AND |H_iv - D| > 0.25 percentage points a year. Otherwise the paper says: the form is rejected (if it
is) and the bias estimate is robust to it.
Why the difference and not "H_iv outside I of D": each estimate carries the uncertainty of the relative-price
coefficient that both share (in the placebo trial on the 2022 wave, 4,000 rows and 20 resamples, the sd over resamples
of the annual bias was 2.9 points for either and 0.4 points for their difference), so a rule on I of D alone could
almost never say that the conclusion changes whatever the forms did. This was settled on the 2022 wave, before any
other wave was read. `phase45_expect.py` prints the other reading beside the rule; it is not the rule.
EXPECTATIONS. X1: the linear form with the control columns is rejected (lack of fit against u2 or J, 5%) in every one
of the five waves. X2: the conclusion does not change by the rule. X3 (a check of the method, not a finding): the
placebo's I of D for the annual bias at the median contains zero.

LIMITS, known before any wave is read.
  - The drift may be a change of preferences or the pandemic (the 2020 wave was collected in it), not price-index bias.
  - Relative food prices move almost together across states (the sd across states of the log relative price is 0.005
    to 0.017 in a wave, against a rise of 0.14 between 2016 and 2024 in the mean), so its coefficient is weakly
    identified once wave and state effects are in, and the drift carries that uncertainty.
  - The check rejects the control-function condition on the whole 2022 wave (Phase 42); it is reported here for each
    unit. H_iv does not need the condition; D does.
  - Non-homothetic price effects (the critique of Almas, Beatty and Crossley) are not addressed.
  - The first-order shift delta / f' is not the exact horizontal shift when f is curved.
  - City indices: 46 cities with a series from 2016 (nine cities of the present index begin in July 2018); the state
    index is the mean over its cities, unweighted.
  - The searches of arm s see 32,000 rows; I holds the five forms of the sample fixed in the resamples, as in the paper.
  - Known from Phase 44 (finished before this commit; its records are committed): at n = 32,000 the lack of fit against
    u2 rejects a true form in 12.5 to 15% of samples at a nominal 5% (J in 3 to 5%), and nothing is known at the pooled n
    of about 150,000. So a rejection of the linear form at 5% in one wave is weak evidence; the p-values of every wave
    are reported, and X1 is read with this.
  - The procedure is the one of the paper, unchanged by Phase 44: I = B5_u2 (its recentred variant gained nothing
    there: 89.9 against 89.5% over all truths). The rule is on arm ns, whose lines were checked against the frozen
    procedure and which records the paired difference; arm s (the searches) is reported beside it.
Seeds: SHA-256 of `phase45|...|purpose`.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase42 as P42  # noqa: E402  (first: it sets the thread variables through phase41; imported, not changed)

import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria import MomentCriterion, clustered  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_boot import distinct_forms  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, FormulaCandidate  # noqa: E402
from symiv.gated import Tester, passes  # noqa: E402
from symiv.lackfit import gradient  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402
from symiv.procedure import LIBRARY, TEMPLATE, canon  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

P41, P39, D40, P26, SCI, C = P42.P41, P42.P39, P42.D40, P42.P26, P42.SCI, P42.C
num = P42.num

SPECIFIED = True  # the commit that sets this to True is the specification; until then only --part trial and count run
OUT = Path(__file__).parent / "phase45"
DATA = Path(__file__).parent.parent / "data"
TAG = "phase45"
WAVES = (2016, 2018, 2020, 2022, 2024)
SEEN = 2022  # the only wave a trial may read
COLUMN = "ali_dentro"  # food at home
EXO = (1,)
PESOS = 10_000.0
REAL_YEAR = 2022
QUARTILES = (0.25, 0.5, 0.75)
REPS = 199
LEVEL = 0.95
THRESHOLD = 0.0025  # 0.25 percentage points a year
SEARCH_ROWS = 32_000
CHECKPOINT = 10
FILE = "app.jsonl"
SET = dict(niterations=P26.NITERATIONS)
LINEAR = {"H": [(1, 0), (0, 1)], "Q": [(1, 0), (2, 0), (0, 1)], "TL": [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]}  # powers of (log x0, log x1)
BOOT = ("B5_u2", "W5_u2", "cf", "cf_u2", "H_iv", "H_ols", "H_cf", "Q_iv", "Q_cf", "TL_cf", "pli", "lasso")


def seed(*parts) -> int:
    return int.from_bytes(hashlib.sha256("|".join([TAG, *map(str, parts)]).encode()).digest()[:4], "big")


def out_dir(trial: bool) -> Path:
    return OUT / "trial" if trial else OUT


# ------------------------------------------------------------------ the data


def prices() -> dict:
    with (DATA / "inpc_state_wave.csv").open(encoding="utf-8") as f:
        return {(r["state"], int(r["wave"])): (float(r["log_general"]), float(r["log_food"])) for r in csv.DictReader(f)}


def load_wave(year: int, trial: bool):
    """The sample of `phase10_enigh.load` for one wave (its filters, line for line)."""
    import pandas as pd

    if trial and year != SEEN:
        raise SystemExit(f"a trial reads the {SEEN} wave only")
    if not trial and not SPECIFIED:
        raise SystemExit("SPECIFIED is False: the waves of the design are not read")
    df = pd.read_csv(DATA / f"enigh{year}.csv", dtype={"folioviv": str, "upm": str, "est_dis": str})
    return df[(df["clase_hog"] == 2) & df["edad_jefe"].between(25, 55) & (df["sueldos"] > 0) & (df["gasto_mon"] > 0)].reset_index(drop=True)


def sample(u: dict) -> dict:
    """The arrays of a unit. W: wave dummies (their coefficients are the drift), the log relative price, state dummies."""
    P = prices()
    trial, placebo = bool(u.get("trial")), u["unit"] == "placebo"
    years = (SEEN,) if placebo else tuple(u["waves"])
    X, y, Z, wave, state, cl = [], [], [], [], [], []
    for yr in years:
        d = load_wave(yr, trial)
        st = d["folioviv"].str[:2].to_numpy()
        size = d["tot_integ"].to_numpy(float)
        real = np.exp(np.array([P[(s, REAL_YEAR)][0] - P[(s, yr)][0] for s in st]))
        X.append(np.column_stack([d["gasto_mon"].to_numpy(float) / size / PESOS * real, size]))
        Z.append(np.column_stack([np.log(d["sueldos"].to_numpy(float) / size / PESOS * real), np.log(size)]))
        y.append(d[COLUMN].to_numpy(float) / d["gasto_mon"].to_numpy(float))
        wave.append(np.full(len(d), yr))
        state.append(st)
        cl.append(np.array([f"{yr}-{p}" for p in d["upm"].to_numpy()]))
    X, y, Z, wave, state, cl = np.vstack(X), np.concatenate(y), np.vstack(Z), np.concatenate(wave), np.concatenate(state), np.concatenate(cl)
    if placebo:  # whole sampling units dealt at random into pseudo-waves; real expenditure is that of 2022, the relative price that of the pseudo-wave
        units = np.unique(cl)
        deal = dict(zip(units, np.array(WAVES)[np.random.default_rng(seed("placebo", "deal")).permutation(len(units)) % len(WAVES)]))
        wave = np.array([deal[c] for c in cl])
    if u.get("rows"):
        idx = np.sort(np.random.default_rng(seed("rows", u["unit"], u["rows"])).choice(len(y), u["rows"], replace=False))
        X, y, Z, wave, state, cl = X[idx], y[idx], Z[idx], wave[idx], state[idx], cl[idx]
    ws, sts = sorted(set(wave.tolist())), sorted(set(state.tolist()))
    cols, names = [], []
    for w in ws[1:]:
        cols.append((wave == w).astype(float))
        names.append(f"wave{w}")
    if len(ws) > 1:
        cols.append(np.array([P[(s, int(w))][1] - P[(s, int(w))][0] for s, w in zip(state, wave)]))
        names.append("price")
    for s in sts[1:]:
        cols.append((state == s).astype(float))
        names.append(f"state{s}")
    W = np.column_stack(cols) if cols else np.empty((len(y), 0))
    base = wave == ws[0]
    q = np.quantile(X[base, 0], QUARTILES)
    pts = np.column_stack([q, np.full(3, np.median(X[base, 1]))])
    return dict(X=X, y=y, Z=Z, W=W, names=names, wave=wave, cl=cl, pts=pts, waves=ws, n_drift=len(ws) - 1, span=float(ws[-1] - ws[0]))


# ------------------------------------------------------------------ the functional


def make_F(pts: np.ndarray, n_drift: int, span: float):
    """(g, delta) -> [annual bias at the three points | cumulative bias, wave by wave, at the three points | f' at the
    points | the elasticity at the points | the drifts | the coefficient of the relative price]."""

    def F(g, delta) -> np.ndarray:
        with np.errstate(all="ignore"):
            w = np.asarray(g(pts), dtype=float).reshape(-1)
            s = log_gradient(g, pts, P42.H)[:, 0]
            d = np.asarray(delta, dtype=float)[:n_drift]
            if not n_drift:
                return np.r_[s, 1 + s / w]
            cum = 1 - np.exp(-d[:, None] / s[None, :])
            return np.r_[1 - np.exp(-d[-1] / (span * s)), cum.ravel(), s, 1 + s / w, d, delta[n_drift]]

    return F


def layout(n_drift: int) -> dict:
    if not n_drift:
        return dict(slope=slice(0, 3), elasticity=slice(3, 6))
    a = 3 + 3 * n_drift
    return dict(annual=slice(0, 3), cumulative=slice(3, a), slope=slice(a, a + 3), elasticity=slice(a + 3, a + 6), drift=slice(a + 6, a + 6 + n_drift), price=a + 6 + n_drift)


# ------------------------------------------------------------------ the pieces with W


def centred(W: np.ndarray) -> np.ndarray:
    return W - W.mean(axis=0) if W.shape[1] else W


def span_of(M: np.ndarray) -> np.ndarray:
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    return U[:, s > 1e-10 * s[0]]


def crit_w(Z, Wc, cl) -> MomentCriterion:
    """The criterion of the paper with the columns of W added to the instrument functions (W empty: the criterion itself)."""
    crit = multi_criterion(Z)
    if Wc.shape[1]:
        crit = MomentCriterion(span_of(np.hstack([crit.A, Wc])), "gmm")
    return crit if cl is None else clustered(crit, cl)


def controls(X, crit, Wc) -> tuple[pcf.Control, pcf.Control]:
    """(the control columns of the paper, the same with W in the projection)."""
    ctrl = pcf.control(X, crit, exogenous=EXO)
    return ctrl, (pcf.Control(span_of(np.hstack([ctrl.C, Wc])), ctrl.C, ctrl.V) if Wc.shape[1] else ctrl)


def delta_of(resid: np.ndarray, ctrl: pcf.Control, Wc: np.ndarray) -> np.ndarray:
    """The coefficients of W in the regression of y - f on [control columns, W]."""
    k = ctrl.C.shape[1]
    return np.linalg.lstsq(np.hstack([ctrl.C, Wc]), resid, rcond=None)[0][k:] if Wc.shape[1] else np.empty(0)


def cf_w(X, y, ctrl, Wc, J: int, q: int):
    """`phase42.cf_fixed` with W among the columns: (the spline in t, delta)."""
    T = np.log(X)
    basis = B._Basis.fit(T, J, q)
    Bt = basis(T)
    beta = np.linalg.lstsq(np.hstack([Bt, ctrl.C, Wc]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1])), beta[Bt.shape[1] + ctrl.C.shape[1]:]


def tune_w(X, y, A, W, cv_seed: int, folds: int = 5) -> tuple[int, int]:
    """`phase42.cf_tuning` (the rule of `fit_control_function_exog`: same folds, same loss, same grid) with W among the columns."""
    T, Te = np.log(X), P42.endo_logs(X, EXO)
    d, n = T.shape[1], len(y)
    V = Te - A @ (A.T @ Te)
    fold = B._folds(n, folds, cv_seed)
    grid = [(J, q) for J in B.CF_J_GRID for q in ((0, 1, 2) if d > 1 else (0,))]
    grid = [g for g in grid if B.n_basis_columns(d, *g) + Te.shape[1] * (B.CF_JV - 1) <= n // 4]
    losses = {}
    for g in grid:
        total = 0.0
        for k in range(folds):
            tr, va = fold != k, fold == k
            basis, vb = B._Basis.fit(T[tr], *g), B._v_basis(V[tr], B.CF_JV)
            beta = np.linalg.lstsq(np.hstack([basis(T[tr]), vb(V[tr]), W[tr]]), y[tr], rcond=None)[0]
            total += float(np.sum((y[va] - np.hstack([basis(T[va]), vb(V[va]), W[va]]) @ beta) ** 2))
        losses[g] = total
    return min(grid, key=losses.get)


def candidates(X, y, ctp: pcf.Control, target, ws: int, fronts) -> list[FormulaCandidate]:
    """Steps 2 and 3 of `symiv.formula_cf.fit_formula` (its lines), the estimation with the projection off [controls, W]."""
    d = X.shape[1]
    lib = list(dict.fromkeys(C.canon(r["expr"]) for r in P26.library(d, X, target, ws)))
    sources: dict[str, set] = {}
    for i, f in enumerate(fronts, 1):
        for e in f:
            sources.setdefault(canon(str(e)), set()).add(f"search{i}")
    for e in lib:
        sources.setdefault(canon(str(e)), set()).add(LIBRARY)
    for e in templates_for(d).values():
        sources.setdefault(canon(e), set()).add(TEMPLATE)
    cands = []
    for e, src in sources.items():
        c = FormulaCandidate(e, tuple(sorted(src)), n_nodes(e), -1, float("inf"), float("inf"), None)
        try:
            form = parametrize(e, d)
            fit = pcf.fit_pcf(form, X, y, ctp, [form.values], bound=BOUND, max_nfev=MAX_NFEV)
            if fit.ok:
                c.n_constants, c.rss, c.bic, c.theta, c.capped = form.n_constants, fit.rss, fit.bic, np.asarray(fit.theta, dtype=float), fit.capped
        except Exception:
            pass
        cands.append(c)
    return cands


def triple(t: dict) -> dict:
    return {k: [float(v[0]), int(v[1]), float(v[2])] for k, v in t.items()}


def lin_cols(name: str):
    return P42.poly_cols(LINEAR[name])


def linear_estimates(X, y, A, cl, ctrl, ctp, Wc, tester=None) -> dict:
    """The forms that are linear in their coefficients: name -> (g, delta[, tests])."""
    out, n = {}, len(y)
    My, M = ctp.M(y), ctp.M
    for name in LINEAR:
        cols = lin_cols(name)
        Dm = cols(X)
        beta, _ = D40.ls(Dm, My, M)
        g = D40.Lin(cols, beta, len(beta), name)
        dl = delta_of(y - Dm @ beta, ctrl, Wc)
        out[f"{name}_cf"] = (g, dl) + ((triple(tester(y - Dm @ beta - Wc @ dl, np.hstack([Dm, Wc]))),) if tester is not None else ())
        if name != "TL":
            DW = np.hstack([Dm, Wc])
            for pre, Ai in (("iv", A), ("ols", None)):
                if pre == "ols" and name != "H":
                    continue
                b, _ = P42.linear_fit(DW, y, Ai, cl)
                out[f"{name}_{pre}"] = (D40.Lin(cols, b[: Dm.shape[1]], Dm.shape[1], pre), b[Dm.shape[1]:])
    for name, fit in (("pli", P42.fit_pli), ("lasso", P42.fit_lasso)):
        r = fit(X, My, M, n)
        out[name] = (r, delta_of(y - r.cols(X) @ r.beta, ctrl, Wc), r.label)
    return out


def strat_draw(cl: np.ndarray, wave: np.ndarray):
    """Whole sampling units with replacement within each wave; a unit drawn twice is two clusters of the resample."""
    groups = []
    for w in np.unique(wave):
        rows = np.flatnonzero(wave == w)
        codes = np.unique(cl[rows], return_inverse=True)[1]
        groups.append(np.split(rows[np.argsort(codes, kind="stable")], np.cumsum(np.bincount(codes))[:-1]))

    def draw(rng):
        idx, lab, j = [], [], 0
        for rows in groups:
            for g in rng.integers(0, len(rows), len(rows)):
                idx.append(rows[g])
                lab.append(np.full(len(rows[g]), j))
                j += 1
        return np.concatenate(idx), np.concatenate(lab)

    return draw


# ------------------------------------------------------------------ the procedure on one sample


def point(X, y, Z, W, cl, F, ws: int, fronts) -> dict:
    """D, the rivals and the tests on the sample; what the resamples need is under the key `keep`."""
    Wc = centred(W)
    crit = crit_w(Z, Wc, cl)
    ctrl, ctp = controls(X, crit, Wc)
    J, q = tune_w(X, y, crit.A, W, ws)
    Ju = SCI.raised(J, 2)
    cf, d_cf = cf_w(X, y, ctrl, Wc, J, q)
    cfu, d_cfu = cf_w(X, y, ctrl, Wc, Ju, q)
    T = np.log(X)
    tester = Tester(ctrl, crit, {"cv": cf.basis(T), "u2": cfu.basis(T)})
    forms = distinct_forms(candidates(X, y, ctp, cf(X), ws, fronts), X, float(y.std()), top=5)
    rec_forms, parts = [], []
    for c, form, th in forms:
        dl = delta_of(y - form(X, th), ctrl, Wc)
        t = tester(y - form(X, th) - Wc @ dl, np.hstack([gradient(form, th, X, BOUND)[0], Wc]))
        ok = passes(t, "u2")
        rec_forms.append(dict(expr=str(form.expr(th)), p=int(c.n_constants), src=list(c.sources), bic=float(c.bic), t=triple(t), ok=ok, f=num(F(lambda Xn, form=form, th=th: form(B.as_2d(np.asarray(Xn, dtype=float)), th), dl))))
        if ok:
            parts.append((c.bic, form, th, dl))
    est = {"cf": dict(f=num(F(cf, d_cf)), tuning=[J, q]), "cf_u2": dict(f=num(F(cfu, d_cfu)), J=Ju)}
    if parts:
        w = D40.weights([b for b, _, _, _ in parts])
        kept = [(wi, p) for wi, p in zip(w, parts) if wi > D40.FLOOR_W]
        tot = sum(wi for wi, _ in kept)
        g = D40.Average([(wi / tot, form, th) for wi, (_, form, th, _) in kept])
        est["G5_u2"] = dict(f=num(F(g, sum(wi / tot * dl for wi, (_, _, _, dl) in kept))), rep=True, k=len(kept), top=float(max(wi for wi, _ in kept) / tot))
    else:
        est["G5_u2"] = dict(f=est["cf"]["f"], rep=False, k=0)
    Bt = cf.basis(T)
    check = triple(tester(y - Bt @ cf.beta - Wc @ d_cf, np.hstack([Bt, Wc])))["J"]
    for name, v in linear_estimates(X, y, crit.A, cl, ctrl, ctp, Wc, tester).items():
        est[name] = dict(f=num(F(v[0], v[1]))) | ({"t": v[2]} if name.endswith("_cf") else {}) | ({"label": v[2]} if name in ("pli", "lasso") else {})
    return dict(est=est, forms=rec_forms, check=check, K=int(crit.A.shape[1]), tuning=[J, q], keep=dict(forms=forms, ok=[r["ok"] for r in rec_forms], J=J, Ju=Ju, q=q, basis_u2=cfu.basis))


def resample(X, y, Z, W, cl, F, keep: dict, m: int) -> dict:
    """One resample (the rows are already drawn): the lines of `phase42.estimators` for I and W, with W."""
    out = {k: np.full(m, np.nan) for k in BOOT}
    Wc = centred(W)
    crit = crit_w(Z, Wc, None)
    ctrl, ctp = controls(X, crit, Wc)
    for name, v in linear_estimates(X, y, crit.A, None, ctrl, ctp, Wc).items():
        out[name] = F(v[0], v[1])
    cf, d_cf = cf_w(X, y, ctrl, Wc, keep["J"], keep["q"])
    cfu, d_cfu = cf_w(X, y, ctrl, Wc, keep["Ju"], keep["q"])
    spl = F(cf, d_cf)
    out["cf"], out["cf_u2"] = spl, F(cfu, d_cfu)
    tb = Tester(ctrl, clustered(crit, cl), {"u2": keep["basis_u2"](np.log(X))})
    fb = {}
    for k, (_, form, th) in enumerate(keep["forms"]):
        try:
            g = pcf.fit_pcf(form, X, y, ctp, [th], bound=BOUND, max_nfev=MAX_NFEV)
            if np.isfinite(g.bic):
                thb = np.asarray(g.theta, dtype=float)
                dl = delta_of(y - form(X, thb), ctrl, Wc)
                t = tb(y - form(X, thb) - Wc @ dl, np.hstack([gradient(form, thb, X, BOUND)[0], Wc]))
                fb[k] = (float(g.bic), form, thb, dl, passes(t, "u2"))
        except Exception:
            pass

    def avg(ks):
        w = D40.weights([fb[k][0] for k in ks])
        return F(D40.Average([(wi, fb[k][1], fb[k][2]) for wi, k in zip(w, ks)]), sum(wi * fb[k][3] for wi, k in zip(w, ks)))

    okS = [k for k, ok in enumerate(keep["ok"]) if ok]
    if not okS:
        out["W5_u2"] = spl
    else:
        ks = [k for k in okS if k in fb]
        if ks:
            out["W5_u2"] = avg(ks)
    ks = [k for k in fb if fb[k][4]]
    out["B5_u2"] = avg(ks) if ks else spl
    out["fell"] = 0.0 if ks else 1.0
    return out


def app_task(u: dict, settings: dict) -> dict:
    SET.update(settings)
    P42.SET.update(niterations=SET["niterations"])
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        s = sample(u)
        X, y, Z, W, cl, wave = s["X"], s["y"], s["Z"], s["W"], s["cl"], s["wave"]
        F = make_F(s["pts"], s["n_drift"], s["span"])
        tag = (u["unit"], u["arm"], u.get("rows"))
        ws = seed(*tag, "work")
        fronts, secs = [], {}
        with np.errstate(all="ignore"):
            if u["arm"] == "s":
                t = time.time()
                Wc = centred(W)
                crit = crit_w(Z, Wc, None)
                ctrl, _ = controls(X, crit, Wc)
                cf, _ = cf_w(X, y, ctrl, Wc, *tune_w(X, y, crit.A, W, ws))
                rows = np.arange(len(y)) if len(y) <= SEARCH_ROWS else np.sort(np.random.default_rng(seed(*tag, "search rows")).choice(len(y), SEARCH_ROWS, replace=False))
                fronts, _ = P42.searches(X[rows], cf(X[rows]), [seed(*tag, g) for g in P26.SRC_C], out_dir(u["trial"]) / "search_cache" / ("_".join(map(str, tag)) + ".jsonl"))
                secs["searches"] = time.time() - t
            t = time.time()
            p = point(X, y, Z, W, cl, F, ws, fronts)
            keep = p.pop("keep")
            secs["point"] = time.time() - t
            out.update(n=len(y), clusters=int(len(np.unique(cl))), waves=[int(w) for w in s["waves"]], rows_by_wave={int(w): int((wave == w).sum()) for w in s["waves"]},
                       points=s["pts"].tolist(), names=s["names"][: s["n_drift"] + 1], layout={k: ([v.start, v.stop] if isinstance(v, slice) else v) for k, v in layout(s["n_drift"]).items()},
                       fronts=fronts, settings=dict(SET), **p)
            reps = u["reps"]
            if reps:
                t = time.time()
                m = len(p["est"]["cf"]["f"])
                ck = out_dir(u["trial"]) / "ckpt" / ("_".join(map(str, tag)) + f"_{reps}.npz")
                ck.parent.mkdir(parents=True, exist_ok=True)
                names = (*BOOT, "fell")
                draws = {k: np.full((reps, m if k != "fell" else 1), np.nan) for k in names}
                done = np.zeros(reps, bool)
                if ck.exists():
                    z = np.load(ck)
                    done = z["done"]
                    draws = {k: z[k] for k in names}
                draw = strat_draw(cl, wave)
                for b in range(reps):
                    if done[b]:
                        continue
                    idx, clb = draw(np.random.default_rng(seed(*tag, "boot", b)))
                    try:
                        r = resample(X[idx], y[idx], Z[idx], W[idx], clb, F, keep, m)
                        for k in names:
                            draws[k][b] = r[k]
                    except Exception:
                        pass
                    done[b] = True
                    if (b + 1) % CHECKPOINT == 0 or b + 1 == reps:
                        np.savez(ck, done=done, **draws)
                ci = {}
                for k in BOOT:
                    lo, hi = D40.interval(draws[k], LEVEL)
                    ci[k] = dict(lo=num(lo), hi=num(hi), defined=int(np.all(np.isfinite(draws[k]), axis=1).sum()))
                ci["B5_u2"]["fell"] = float(np.nanmean(draws["fell"]))
                lo, hi = D40.interval(draws["H_iv"] - draws["B5_u2"], LEVEL)  # paired: the same resamples for both
                ci["H_iv-B5_u2"] = dict(lo=num(lo), hi=num(hi), defined=int(np.all(np.isfinite(draws["H_iv"] - draws["B5_u2"]), axis=1).sum()))
                out["ci"] = ci
                secs["resamples"] = time.time() - t
        secs["total"] = time.time() - t0
        out["secs"] = secs
    except SystemExit as ex:
        out["error"] = str(ex)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


# ------------------------------------------------------------------ the check against the frozen function


def same_as_phase42(rows: int) -> dict:
    """With W empty, D of this file against G5_u2 of `phase42.estimators` on a subsample of the 2022 wave: the same forms,
    the same tests, the same function at the points."""
    u = dict(unit="wave", waves=(SEEN,), rows=rows, trial=True)
    s = sample(u)
    X, y, Z, cl = s["X"], s["y"], s["Z"], s["cl"]
    W0 = np.empty((len(y), 0))
    F = make_F(s["pts"], 0, 1.0)
    ws = seed("check", rows)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mine = point(X, y, Z, W0, cl, F, ws, [])
        base = P42.first_and_library(X, y, Z, cl, ws, EXO)
        fit = P42.fit_formula(X, y, Z, seed=ws, fronts=[], library=base["library"], exogenous=EXO, cluster=cl)
        nothing = lambda g: dict(error=None, elast_rms=None, size_rms=None)  # noqa: E731
        ref = P42.estimators(X, y, Z, cl, fit, lambda g: F(g, np.empty(0)), nothing, dict(work=ws, pairs=seed("check", "pairs")), False, EXO, lite=True)
    a, b = np.array(mine["est"]["G5_u2"]["f"], float), np.array(ref["est"]["G5_u2"]["f"], float)
    return dict(same_D=bool(np.allclose(a, b, rtol=1e-8, atol=1e-10, equal_nan=True)), same_tuning=mine["tuning"] == ref["tuning"], k=[mine["est"]["G5_u2"]["k"], ref["est"]["G5_u2"]["k"]],
                same_spline=bool(np.allclose(np.array(mine["est"]["cf"]["f"], float), np.array(ref["est"]["cf"]["f"], float), rtol=1e-8, atol=1e-10)),
                same_check=[mine["check"], [ref["check"].get("J"), ref["check"].get("df"), ref["check"].get("p")]], D=[a.tolist(), b.tolist()])


# ------------------------------------------------------------------ units, the runner


def units() -> list[dict]:
    us = [dict(kind="app", unit="pooled", arm="ns", waves=WAVES, reps=REPS), dict(kind="app", unit="pooled", arm="s", waves=WAVES, reps=REPS),
          dict(kind="app", unit="no2020", arm="ns", waves=tuple(w for w in WAVES if w != 2020), reps=REPS), dict(kind="app", unit="placebo", arm="ns", waves=(SEEN,), reps=REPS)]
    us += [dict(kind="app", unit=f"wave:{w}", arm="ns", waves=(w,), reps=0) for w in WAVES]
    return [u | dict(rows=None, trial=False) for u in us]


def key(u: dict) -> tuple:
    return (u["unit"], u["arm"], u.get("rows"), u["reps"])


def run(us: list[dict], workers: int, trial: bool) -> int:
    od = out_dir(trial)
    od.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in P26.read(od / FILE) if "error" not in r}
    todo = [u for u in us if key(u) not in done]
    total, n_done, n_fail, retries, pending, t0, crashed = len(todo), 0, 0, {}, {}, time.time(), False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} units to do ({len(us) - total} done), {workers} workers, settings {SET}", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(app_task, u, dict(SET))] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with (od / FILE).open("a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                label = " ".join(map(str, key(u)))
                if "error" in r:
                    retries[key(u)] = retries.get(key(u), 0) + 1
                    if retries[key(u)] < 2:
                        todo.append(u)
                    else:
                        n_fail += 1
                    print(f"[{n_done}/{total}] {label} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                print(f"[{n_done}/{total}] {label} n={r['n']} {json.dumps({k: round(v) for k, v in r['secs'].items()})}  {time.time() - t0:.0f}s elapsed", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


def count() -> None:
    us = units()
    print(f"SPECIFIED = {SPECIFIED}")
    print(f"units {len(us)}:")
    for u in us:
        tag = (u["unit"], u["arm"], u.get("rows"))
        print(f"  {u['unit']:12s} arm {u['arm']:2s} waves {list(u['waves'])} resamples {u['reps']}  work seed {seed(*tag, 'work')}")
    seeds = [seed(u["unit"], u["arm"], u.get("rows"), "boot", b) for u in us for b in range(u["reps"])] + [seed(u["unit"], u["arm"], u.get("rows"), "work") for u in us]
    print(f"seeds {len(seeds)}, repeated {len(seeds) - len(set(seeds))}")
    print(f"prices: {len(prices())} state-waves in {DATA / 'inpc_state_wave.csv'}")
    print("decision rule: on pooled:ns, annual bias at the median point: CHANGES iff the 95% interval of the paired difference H_iv - D excludes zero and |H_iv - D| > "
          f"{100 * THRESHOLD:.2f} percentage points a year")


# ------------------------------------------------------------------ the report (records only)


def pc(v) -> str:
    return "  n/a " if v is None else f"{100 * v:6.2f}"


def report(trial: bool) -> None:
    od = out_dir(trial)
    rs = {}
    for r in P26.read(od / FILE):
        if "error" not in r:
            rs[key(r)] = r
    L = [f"# Phase 45{' (TRIAL: the 2022 wave only; a test of the code, not evidence)' if trial else ''}: the bias of the price index from the drift of the food Engel curve", ""]
    for k, r in rs.items():
        lay = r["layout"]
        L += [f"## {r['unit']}, arm {r['arm']}: n = {r['n']}, {r['clusters']} sampling units, waves {r['waves']}, K = {r['K']}, tuning {r['tuning']}, resamples {r['reps']}", ""]
        L += [f"Rows by wave: {r['rows_by_wave']}. Points (x0, size): {[[round(a, 3), b] for a, b in r['points']]}. Check of the control-function condition: J = {r['check'][0]:.1f} on {r['check'][1]} df, p = {r['check'][2]:.4f}.", ""]
        L += ["| form | lack of fit u2 (stat, df, p) | lack of fit cv | J |", "|---|---|---|---|"]
        for name in ("H_cf", "Q_cf", "TL_cf"):
            t = r["est"][name]["t"]
            L.append(f"| {name} | " + " | ".join(f"{t[g][0]:.1f}, {t[g][1]}, {t[g][2]:.4f}" for g in ("u2", "cv", "J")) + " |")
        for f in r["forms"]:
            L.append(f"| `{f['expr'][:90]}` ({'+'.join(f['src'])}; passes: {f['ok']}) | " + " | ".join(f"{f['t'][g][0]:.1f}, {f['t'][g][1]}, {f['t'][g][2]:.4f}" for g in ("u2", "cv", "J")) + " |")
        L.append("")
        D = r["est"]["G5_u2"]
        L += [f"D: {'the average of ' + str(D['k']) + ' forms' if D.get('rep') else 'the first-step spline (no form passes)'}." + (f" No form passed in {100 * r['ci']['B5_u2']['fell']:.0f}% of the resamples." if "ci" in r else ""), ""]
        if "annual" not in lay:
            L += ["| estimator | f' at q25, median, q75 | elasticity |", "|---|---|---|"]
            for name, e in r["est"].items():
                L.append(f"| {name} | " + ", ".join(f"{v:.4f}" if v is not None else "n/a" for v in e["f"][slice(*lay['slope'])]) + " | " + ", ".join(f"{v:.3f}" if v is not None else "n/a" for v in e["f"][slice(*lay['elasticity'])]) + " |")
            L.append("")
            continue
        ci_of = {"G5_u2": "B5_u2"}
        L += ["Annual bias, percent a year [95% interval], at the lower quartile, the median and the upper quartile of 2016 real expenditure:", "",
              "| estimator | q25 | median | q75 | drift of the last wave | f' at the median |", "|---|---|---|---|---|---|"]
        for name, e in r["est"].items():
            c = r.get("ci", {}).get(ci_of.get(name, name))
            cells = []
            for j in range(3):
                i = lay["annual"][0] + j
                cells.append(pc(e["f"][i]) + (f" [{pc(c['lo'][i])}, {pc(c['hi'][i])}]" if c else ""))
            dr, sl = e["f"][lay["drift"][1] - 1], e["f"][lay["slope"][0] + 1]
            L.append(f"| {name} | " + " | ".join(cells) + f" | {dr:.5f} | {sl:.4f} |" if dr is not None and sl is not None else f"| {name} | " + " | ".join(cells) + " | n/a | n/a |")
        L.append("")
        L += ["Cumulative bias at the median point, percent, wave by wave (" + ", ".join(r["names"][:-1]) + "):", "", "| estimator | " + " | ".join(r["names"][:-1]) + " | relative price |", "|---|" + "---|" * len(r["names"])]
        nd = len(r["names"]) - 1
        for name, e in r["est"].items():
            c = r.get("ci", {}).get(ci_of.get(name, name))
            cells = []
            for t in range(nd):
                i = lay["cumulative"][0] + 3 * t + 1
                cells.append(pc(e["f"][i]) + (f" [{pc(c['lo'][i])}, {pc(c['hi'][i])}]" if c else ""))
            g = e["f"][lay["price"]]
            L.append(f"| {name} | " + " | ".join(cells) + f" | {g:.4f} |" if g is not None else f"| {name} | " + " | ".join(cells) + " | n/a |")
        L.append("")
        L.append(f"Seconds: {json.dumps({a: round(b) for a, b in r['secs'].items()})}")
        L.append("")
    (od / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {od / 'report.md'}: {len(rs)} units")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["count", "trial", "run", "report"])
    parser.add_argument("--unit", default="placebo")
    parser.add_argument("--rows", type=int, default=4000)
    parser.add_argument("--reps", type=int, default=20)
    parser.add_argument("--search", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--fast", action="store_true", help="trial: searches of 4 iterations")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--trial", action="store_true")
    args = parser.parse_args()
    if args.part == "count":
        count()
    elif args.part == "trial":
        if args.fast:
            SET.update(niterations=4)
        if args.check:
            print(json.dumps(same_as_phase42(args.rows), indent=1))
            return
        if args.unit not in ("placebo", f"wave:{SEEN}"):
            raise SystemExit(f"a trial runs the unit placebo or wave:{SEEN}: no other wave is read before the specification")
        rows = None if args.rows <= 0 else args.rows
        u = dict(kind="app", unit=args.unit, arm="s" if args.search else "ns", waves=(SEEN,), reps=0 if args.unit.startswith("wave") else args.reps, rows=rows, trial=True)
        sys.exit(run([u], 1, True))
    elif args.part == "run":
        if not SPECIFIED:
            raise SystemExit("SPECIFIED is False: this file is a draft, not the specification; nothing of the design is run")
        sys.exit(run(units(), args.workers, False))
    else:
        report(args.trial)


if __name__ == "__main__":
    main()
