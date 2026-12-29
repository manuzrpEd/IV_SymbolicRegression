"""Phase 44 (the specification; committed with SPECIFIED = True before any replication of the design): the procedure as defined, with
its searches, against fair rivals, on truths away from the additive form and on designs that keep the dependence of the
survey. The frozen procedure of Phases 41 and 42 is not changed; `phase42.py` is imported, not edited.

    python experiments/phase44.py --part calib                    # the new truths -> phase44/calibration.json, calibration.md
    python experiments/phase44.py --part count                    # the cells, the units, the seeds, the checks; fits one sample
    python experiments/phase44.py --part trial --block mc --cell bump50:2000:base --reps 2 [--fast] [--no-search] [--no-boot]
    python experiments/phase44.py --part trial --block survey|ctrl|b399|size --cell ... --reps 2 [--fast]
    python experiments/phase44.py --part trial --block app --cell enigh:3000:clothing --reps 1      # a random subsample of 3,000 rows
    python experiments/phase44.py --part run --workers 3          # -> phase44/mc.jsonl, survey.jsonl, ctrl.jsonl, b399.jsonl, size.jsonl, app.jsonl
    python experiments/phase44.py --part report [--trial]         # -> phase44/report.md (records only)

STATUS. Before this commit: trials only (replication numbers from 900000 and, for APP, random subsamples; records in
`phase44/trial/`). Nothing of the design was run.

WHY. The study of Phase 42 ran the searches in 40 replications a cell and reported its central tables for the procedure
without them; its polynomial rival chose its degree by BIC only; its truths were all within 0.06 sd of a listed form; its
design made the control-function condition and the control spline of the procedure exact; its intervals used 99
resamples; and the size of the tests was not measured at the n and K of the application. This study measures each.

THE PROCEDURE: D = G5_u2 and I = B5_u2 of `phase42.estimators`, unchanged. Point estimates come from that function. The
resamples are drawn here (`boot`), by the lines of `phase42.estimators` for I, W5_u2, cf_held, cf_u2, T, pli and lasso (the
same generator, so the same rows: `--part count` checks that these intervals equal those of the frozen function), with the
draws kept so that intervals with 99, 199 and 399 resamples are nested, and with the arms below added.

BLOCKS (the Monte Carlo of Phase 42: the Mexican survey, food at home, per-capita expenditure endogenous, household size
exogenous; errors (g, e) of a new truth are those of the additive truth of Phase 42, so that only f0 changes).

MC. Both arms on every replication: ns (library and templates) and s (with the three searches, serial and deterministic,
seeds recorded), each with intervals (99 resamples). Cells at n = 2,000 (base): the seven truths of Phase 42 and eight
new ones; at n = 8,000 (base): translog, pli3, rbf, sr and bump50.
  New truths (`phase44/calibration.json`, written by `--part calib` before any replication):
    srx_*     the first-ranked formula that the searches of Phase 42 found on ANOTHER budget share of the survey (the two
              shares whose formula has the fewest constants; ties by name), its constants estimated again on food at home:
              in the class of the searches, not produced by them on this outcome
    bump25, bump50   the additive truth plus the nine Gaussian bumps of the truth rbf, scaled so that the part of the
              truth outside the additive form has sd 0.25 (0.50) of the sd of the additive truth
    inter35   the same with the product log x0 * log x1 (a translog term: listed), at 0.35
    kink35    with max(log x0 - median, 0), at 0.35
    logis35   with a logistic saturation 1 / (1 + exp(-3 (log x0 - median))), at 0.35: a closed form of the demand
              literature's kind (a share that levels off), not a polynomial
    sizex35   with log x0 / x1 (the expenditure effect falls with household size), at 0.35; the cubic in the two logs
              comes within 0.01 sd of it (`calibration.md`), so it is a truth for the polynomial rivals
  `calibration.md` gives for each new truth its distance to the additive form, to the cubic in the two logs, and to the
  nearest form that the lists of the procedure (library and templates) reach on a near-noiseless sample: the check of
  whether a truth is "listed".
  Estimators added to those of Phase 42 (all with the four control columns): the polynomial in the two logs with products
  with its degree (1 to 3) by AIC (pli_aic) and by five-fold cross-validation (pli_cv), the cubic (cubic), the average over
  the three degrees with BIC weights (pli_bma) and with Mallows weights (pli_mma), the degree that BIC chooses recorded; the
  first-ranked formula without tests (F1); the BIC average of the five first forms without tests (A5); three pretest
  rivals: the additive form if it passes the two tests, else the spline (PT_add); the translog likewise (PT_tl); the
  additive form, else the translog, else the spline (PT_seq). Intervals for each, the choice repeated in every resample; the
  intervals of OLS and 2SLS by the delta method as in Phase 42.
  Interval arms for D, recorded only: Br5_u2 (the two statistics of a form that passed in the sample are recentred in
  the resamples: a score bootstrap of the statistics about their sample value, so that such a form is tested under the
  null in the resamples; forms that failed in the sample are tested as in I) and, in the first R_TUNE replications of a
  cell, Bc5_u2 and cf_rep (the tuning of the spline chosen again in every resample).
  A candidate check, recorded only: LFv, the lack of fit of the first step (and of the polynomial) against a richer
  spline in the first-stage residual (8 columns against 4), with a robust variance that ignores the estimated first
  stage; its size is read from the base cells and its power from the cells of CTRL.

SURVEY. Samples that keep the dependence of the survey: n households drawn without replacement with everything they
have (hh), or whole sampling units until n households are reached (psu; estimators and resamples clustered). The outcome
is the observed share, so whatever failure of the condition the survey holds is in the sample. There is no known truth:
errors and coverage are against benchmarks, the truths of Phase 42 fitted on the whole survey (translog, pli3, rbf, sr),
each recorded; a benchmark fitted with the control function favours estimators with the same control function and its own
family, which is why four are recorded: the report gives the four side by side and none is the reference of the text.
Arm ns only. Cells: hh at 2,000 and 8,000, psu at 2,000.

CTRL. The failure of Phase 42 when the control function is a sine (cfout), on translog and rbf: the whole procedure and
the rivals with 3, 4, 6 and 8 control columns and with the number chosen by cross-validation (jvcv), points only; and a
new variant cfz, in which the confounding is not additive: 3 g(v) (1 + z), z the standardised first-stage fitted value,
with intervals.

B399. Two cells (translog and sr at n = 2,000), 250 replications each: D (arm ns), pli, lasso, T and the spline with 399
resamples, the intervals with the first 99 and 199 recorded beside them.

SIZE. The two tests and the check at fixed forms that are true: the additive form and the translog fitted with the
control columns under the truths addlog and translog, at n = 2,000, 8,000 and 32,000 (K = 19, 26, 36), rows independent
(iid) and with the errors of whole sampling units kept together (blk: the sampling units keep their instruments, and
each takes the pairs (v, e) of another unit of the same size, so the condition holds and the errors are dependent within
units; tests clustered). Recorded: the lack of fit against the first-step basis and against u2 and the J test, with the
variance of the paper and with the variance that ignores the estimated first stage; the check; LFv.

APP. The eight budget shares of the Mexican survey (all households; sampling units as clusters) and the three Engel
samples of Phase 41 (E95, BDP, SHIW; SHIW clustered), no search and no formula: (i) beside the check of the paper (the
first-step spline with the tuning recorded in `phase42/app.jsonl`), the overidentification test of the moment conditions
alone, without the control-function condition (Hansen's J in the form valid for 2SLS, robust or clustered: the K moments
of the residual of a sieve 2SLS, the estimation of the sieve projected out, K - p degrees of freedom), for the additive
form and the translog in logs and for every spline sieve of `symiv.baselines.multi` (J in its grid, interactions of
order 0, 1, 2) with fewer columns than moments; the sieve is held fixed in the test; (ii) the post-lasso estimate of
Phase 42 and the polynomial by BIC with intervals (the choice repeated in every resample); (iii) the moments-only
nonparametric estimate npiv of Phase 42 (tensor sieve 2SLS, its dimension by the held-out moment criterion) with a
delta-method interval (robust or clustered, the dimension held) and a percentile interval from the same resamples (the
dimension of the sample, the knots of the resample). 199 resamples of rows (of whole sampling units where clustered).
Records: `phase44/app.jsonl`, with the check, the tuning and the intervals of `phase42/app.jsonl` copied beside.

LIMITS OF THIS DESIGN, known before it is run.
  - sizex35 is within the reach of the cubic in the two logs (0.007 sd): it is a truth of the polynomial rivals' family,
    not one outside every list. inter35 is the translog, a listed template. There is no Box-Cox truth.
  - The two srx truths are in the class of the searches; srx_public_transport is 0.17 sd from the additive form.
  - SURVEY has no known truth. Errors and coverage there are against four benchmarks fitted on the whole survey, three
    of them (translog, pli3, rbf) with the control columns of the procedure, which favours control-function estimators;
    the four are reported side by side and no one of them is the reference.
  - Br5_u2 is a compromise without theory: the statistics are recentred only for the forms that passed in the sample.
    It is not the recentring of Hall and Horowitz for an overidentified model, and it is recorded only.
  - LFv ignores the estimated first stage in its variance. It is a candidate, recorded only; its size is measured here.
  - The sieve J of APP treats a sieve chosen from the data as fixed, and with a sieve too small it rejects for the
    approximation error of the function, not only for invalid instruments.
  - New truths take the errors of the additive truth; samples are new (tag phase44), not those of Phase 42.

NUMBERS. MC: 200 replications of each of the 15 truths at n = 2,000 and 120 of each of the five at n = 8,000, all with
both arms and intervals (a coverage near 95% has a standard error of 1.5 and 2.0 points), the tuning chosen again in the
first 60 and 30; SURVEY: 200 (hh, psu at 2,000) and 100 (hh at 8,000); CTRL: 200 a truth for the sine and 200 for cfz;
B399: 250 a cell; SIZE: 1,000 a cell (a rate near 5% has a standard error of 0.7 points); APP: 11 units. `--part count` prints the units
and the worker-hours from the seconds of the trials.

THE REPORT gives, beside medians: the mean, the root mean square and the 90th percentile of the function error, and the
ratio of the median errors of two estimators with a paired percentile interval (2,000 resamples of the replications, the
same rows for both; seed fixed here).

OUTCOMES: as Phase 42 (function error, elasticity and size-effect errors over the interior, the 13 functionals with
their truths: the share and the elasticity at the median household and at the quartiles, the mean elasticity over 50
interior households, the size effects), so coverage is recorded at every point, not at the median alone; seconds per arm.
Seeds: SHA-256 of `phase44|...|purpose`.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase42 as P42  # noqa: E402  (first: it sets the thread variables through phase41; imported, not changed)

import argparse  # noqa: E402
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
from symiv.baselines import multi_exog as BX  # noqa: E402
from symiv.baselines.multi_exog import fit_control_function_exog  # noqa: E402
from symiv.cfcheck import spline_j  # noqa: E402
from symiv.criteria import clustered  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_boot import distinct_forms  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, fit_formula  # noqa: E402
from symiv.gated import Tester, form_tests, passes  # noqa: E402
from symiv.lackfit import SV_TOL, _quadratic, gradient  # noqa: E402
from symiv.procedure import TEMPLATE  # noqa: E402

P41, P39, D40, P26, SCI, C = P42.P41, P42.P39, P42.D40, P42.P26, P42.SCI, P42.C
num, EXO, SHARE, LEVEL = P42.num, P42.EXO, P42.SHARE, P42.LEVEL

SPECIFIED = True  # the commit that sets this to True is the specification
OUT = Path(__file__).parent / "phase44"
TAG = "phase44"
OLD = P42.TRUTHS
DEPART = {"bump25": ("bump", 0.25), "bump50": ("bump", 0.50), "inter35": ("inter", 0.35), "kink35": ("kink", 0.35), "logis35": ("logis", 0.35),
          "sizex35": ("sizex", 0.35)}
N_SRX, LOGIS_K = 2, 3.0
REF = "addlog"  # the errors (g, e) of the new truths
ENDO = P42.ENDO
MC_CELLS = {2000: None, 8000: ("translog", "pli3", "rbf", "sr", "bump50")}  # None: the seven old truths and every new one
R_MC_OLD, R_MC_NEW, R_MC_8000 = 200, 200, 120
R_TUNE = {2000: 60, 8000: 30}
SURVEY_CELLS, R_SURVEY = (("hh", 2000), ("psu", 2000), ("hh", 8000)), {2000: 200, 8000: 100}
BENCH = ("rbf", "translog", "pli3", "sr")  # reported side by side; the first is only the one whose errors are stored at the top of a record
CTRL_TRUTHS, R_CTRL, JV = ("translog", "rbf"), 200, {"jv4": 4, "jv5": 5, "jv7": 7, "jv9": 9}  # columns of the control spline: 3, 4 (the procedure), 6, 8
B399_CELLS, R_399, NEST = (("translog", 2000, "base"), ("sr", 2000, "base")), 250, (99, 199, 399)
SIZE_TRUTHS, SIZE_N, SIZE_DESIGNS, R_SIZE = ("addlog", "translog"), (2000, 8000, 32000), ("iid", "blk"), {2000: 1000, 8000: 1000, 32000: 1000}
LFV_JV = 9
SET = dict(niterations=P26.NITERATIONS, reps=99)
TRIAL_FROM = 900000
WIDE = ("draw", "boot", "pairs")
FILE = {"mc": "mc.jsonl", "survey": "survey.jsonl", "ctrl": "ctrl.jsonl", "b399": "b399.jsonl", "size": "size.jsonl", "app": "app.jsonl"}
APP_REPS = 199
NB_PAIRED, SEED_PAIRED = 2000, 20261229

EXPECTATIONS = """EXPECTATIONS (fixed by this commit). Each is one statement with the direction that matters for
what the paper says, and what follows if it is not met. "D with searches": arm s. Pooled: over the replications of the
cells named. Elasticity: at the median household.
  H1  The searches cost under listed truths: pooled over addlog, translog, quaids and lib at n = 2,000, the median over
      replications of (error of D with searches) / (error of D without) is above 1.
      If not met: the cost seen in Phase 42 on 40 replications a cell was noise.
  H2  The searches help under truths that are closed forms on no list and not found by the engine on this outcome: pooled
      over the srx truths, logis35, sizex35 and kink35 at n = 2,000, D with searches is closer than D without in more
      than half of the replications in which the two differ.
      If not met: there is no evidence that the search helps outside formulas of its own making.
  H3  The interval of the procedure as defined: pooled over the four listed truths at n = 2,000, I of arm s covers the
      elasticity in at least 90%.
      If not met: the interval under-covers on the procedure's own lists once the searches are among the candidates.
  H4  The polynomial is not short of coverage by nature: pooled over the seven truths of Phase 42 at n = 2,000, the
      interval of the polynomial with its degree by AIC covers the elasticity in at least 90%.
      If not met: the polynomial's interval under-covers whatever chooses its degree, and the comparison of Phase 42 stands.
  H5  Against the simplest rule: pooled over all the cells of MC at n = 2,000, D with searches is closer than the BIC
      choice among the templates in more than half of the replications.
      If not met: the library, the tests and the searches add nothing to a choice among eight textbook forms.
  H6  The tests matter for accuracy: pooled over bump50, inter35, kink35, logis35 and sizex35 at n = 2,000, D (arm ns) is
      closer than the BIC average of the five first forms without tests in more than half of the replications in which
      they differ.
      If not met: at this noise the tests do not change the estimate for the better; they are a diagnostic only.
  H7  Away from the additive form: under bump50 at n = 2,000 and at n = 8,000 the median error of D with searches is
      below that of the polynomial by BIC.
      If not met: the procedure does not gain where the truth is far from every polynomial of low degree either.
  H8  With the dependence of the survey: in the design hh at n = 2,000 the median error of D against the benchmark rbf is
      at most 1.10 times that of the polynomial by BIC, and I covers the benchmark's elasticity in at least 85%.
      (Two numbers, one question: is the procedure usable on samples of the survey as they are. The same two numbers
      are given against the other three benchmarks beside it; the paper reports the four.)
      If not met: the results of the designs that impose the condition do not carry to the survey.
  H9  The failure under the sine is one of the control spline's size: in the cells cfout the median error of D with 8
      control columns is below 0.7 of that with 4.
      If not met: the failure is not repaired by a richer control spline and its mechanism is elsewhere.
  H10 A check that sees it: LFv rejects at 5% in at least half of the samples of the cells cfout and in at most 10% of the
      samples of the base cells translog and rbf at n = 2,000.
      If not met: the paper has no check for a control function outside its spline.
  H11 Resamples: over the samples of B399, I with 399 resamples covers the elasticity within 3 points of I with 99, and
      its median length is at least 0.95 of that with 99.
      If not met: the coverage reported with 99 resamples overstates that of the interval a user computes.
  H12 Size at the n of the application: the true additive form under addlog and the true translog under translog are
      rejected at 5% by the lack of fit against u2 in at most 8% of the samples, and by J in at most 8%, in every cell of
      SIZE (n = 2,000, 8,000, 32,000; iid and blk).
      If not met: the rejections on the whole survey cannot be told from size distortion at that n and K.
  H13 The correction matters against the richer basis too: in the cells of SIZE at n = 2,000 (iid) the lack of fit against
      u2 with the variance that ignores the first stage rejects the true form in more than 8%.
      If not met: the first-stage correction is not what keeps the level of the test against the richer basis."""


def seed(*parts) -> int:
    return int.from_bytes(hashlib.sha256("|".join([TAG, *map(str, parts)]).encode()).digest()[: 8 if parts[-1] in WIDE else 4], "big")


def out_dir(trial: bool) -> Path:
    return OUT / "trial" if trial else OUT


# ------------------------------------------------------------------ the truths


_NEW: dict = {}


def new_specs() -> dict:
    if not _NEW:
        p = OUT / "calibration.json"
        _NEW.update(json.loads(p.read_text(encoding="utf-8"))["truths"] if p.exists() else {})
    return _NEW


def h_fun(kind: str, par: dict):
    if kind == "inter":
        return lambda X: np.log(X[:, 0]) * np.log(X[:, 1])
    if kind == "kink":
        return lambda X: np.maximum(np.log(X[:, 0]) - par["mu"], 0.0)
    if kind == "logis":
        return lambda X: 1.0 / (1.0 + np.exp(-LOGIS_K * (np.log(X[:, 0]) - par["mu"])))
    if kind == "sizex":
        return lambda X: np.log(X[:, 0]) / X[:, 1]
    if kind == "bump":
        cols = P42.rbf_cols(*(np.asarray(par[k], dtype=float) for k in ("centre", "scale", "knots")))
        b = np.asarray(par["beta"], dtype=float)
        return lambda X: cols(X)[:, 3:] @ b[3:]
    raise ValueError(kind)


class Dep:
    """a + b log x0 + c log x1 + d h(x)."""

    def __init__(self, spec: dict):
        self.beta, self.h = np.asarray(spec["beta"], dtype=float), h_fun(spec["kind"], spec["par"])

    def __call__(self, X) -> np.ndarray:
        X = B.as_2d(np.asarray(X, dtype=float))
        with np.errstate(all="ignore"):
            return self.beta[0] + self.beta[1] * np.log(X[:, 0]) + self.beta[2] * np.log(X[:, 1]) + self.beta[3] * self.h(X)


def truth(name: str):
    """(f0, the truth whose errors (g, e) the design draws)."""
    if name in OLD:
        return P42.cal(SHARE).truth(name)["f0"], name
    spec = new_specs()[name]
    return (P42.Truth(name, spec) if "expr" in spec else Dep(spec)), REF


def new_truths() -> tuple:
    return tuple(new_specs())


def calib() -> None:
    c = P42.cal(SHARE)
    X, y = c.X, c.y
    ctrl = pcf.control(X, c.crit, exogenous=EXO)
    My, M = ctrl.M(y), ctrl.M
    T = np.log(X)
    L = np.column_stack([np.ones(len(X)), T])
    a = np.asarray(c.specs["addlog"]["beta"], dtype=float)
    sd_add = float((L @ a).std())
    par0 = dict(mu=float(np.median(T[:, 0])))
    rbf = {k: c.specs["rbf"][k] for k in ("centre", "scale", "knots", "beta")}
    truths, rows = {}, []
    apps = [r for r in P26.read(P42.OUT / "app.jsonl") if "error" not in r and r["data"] == "enigh" and r["unit"] != SHARE]
    found = sorted(((r["arms"]["s"]["est"]["F_sel"]["p"], r["unit"], r["arms"]["s"]["est"]["F_sel"]["expr"], r["arms"]["s"]["est"]["F_sel"]["src"]) for r in apps))
    for p, unit, expr, src in found:
        if sum(k.startswith("srx_") for k in truths) >= N_SRX or not any(s.startswith("search") for s in src):
            continue
        form = parametrize(expr, 2)
        g = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=400)
        v = form(X, np.asarray(g.theta, dtype=float))
        if g.ok and np.all(np.isfinite(v)) and v.std() > 0.3 * sd_add:
            truths[f"srx_{unit}"] = dict(expr=str(form.expr(np.asarray(g.theta, dtype=float))), found_on=unit, found=expr, bic=float(g.bic))
    for name, (kind, dep) in DEPART.items():
        par = dict(rbf) if kind == "bump" else dict(par0)
        h = h_fun(kind, par)(X)
        gam = np.linalg.lstsq(L, h, rcond=None)[0]
        hp = h - L @ gam
        dhat = D40.ls(np.column_stack([L, h]), My, M)[0][3]
        d = float(np.sign(dhat) if dhat != 0 else 1.0) * dep * sd_add / float(hp.std())
        truths[name] = dict(kind=kind, par=par, depart=dep, beta=num(np.r_[a - d * gam, d]), survey_d=float(dhat))
    _NEW.clear()
    _NEW.update(truths)
    rng = np.random.default_rng(seed("calib", "rows"))
    idx = np.sort(rng.choice(len(y), 4000, replace=False))
    Xs, Zs = X[idx], c.Z[idx]
    cubic = P42.poly_cols(P42.monomials(3))
    for name in truths:
        f0, _ = truth(name)
        v = f0(X)
        sd = float(v.std())
        d_add = float(np.std(v - L @ np.linalg.lstsq(L, v, rcond=None)[0]) / sd)
        Dc = cubic(X)
        d_cub = float(np.std(v - Dc @ np.linalg.lstsq(Dc, v, rcond=None)[0]) / sd)
        vs = f0(Xs)
        ys = vs + 0.05 * vs.std() * np.random.default_rng(seed("calib", name, "noise")).standard_normal(len(vs))
        ws = seed("calib", name, "work")
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            base = P42.first_and_library(Xs, ys, Zs, None, ws, EXO)
            fit = fit_formula(Xs, ys, Zs, seed=ws, fronts=[], library=base["library"], exogenous=EXO)
            forms = distinct_forms(fit.candidates, Xs, float(ys.std()), top=10**6)
            dist = [(float(np.sqrt(np.mean((form(Xs, th) - vs) ** 2)) / vs.std()), TEMPLATE in cand.sources, str(form.expr(th))) for cand, form, th in forms]
        dist = [t for t in dist if np.isfinite(t[0])]
        best, tb = min(dist), min((t for t in dist if t[1]), default=(None, True, ""))
        truths[name].update(sd=sd, share_outside=float(np.mean((v < 0) | (v > 1))), dist_additive=d_add, dist_cubic=d_cub, dist_lists=best[0], nearest=best[2][:200],
                            nearest_is_template=bool(best[1]), dist_templates=tb[0])
        rows.append(f"| {name} | {sd:.3f} | {d_add:.3f} | {d_cub:.3f} | {best[0]:.3f} | {'-' if tb[0] is None else format(tb[0], '.3f')} | `{best[2][:90]}` |")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "calibration.json").write_text(json.dumps(dict(truths=truths, sd_additive=sd_add), indent=1), encoding="utf-8")
    Lm = ["# Phase 44: the new truths", "", "Written by `experiments/phase44.py --part calib` from the whole survey (no replication of the design).",
          f"The additive truth of Phase 42 has sd {sd_add:.3f}. Distances are root mean squares over the 32,007 households divided by the sd of the truth; "
          "the distance to the lists is that of the nearest candidate (library or template) fitted by the procedure's first two steps on 4,000 households "
          "with noise of 0.05 sd.", "",
          "| truth | sd | to the additive form | to the cubic in the two logs | to the lists | to the templates | nearest listed form |", "|---|---:|---:|---:|---:|---:|---|", *rows, ""]
    for k, s in truths.items():
        if "expr" in s:
            Lm.append(f"- `{k}`: found on {s['found_on']} as `{s['found']}`; on food at home `{s['expr']}`")
    (OUT / "calibration.md").write_text("\n".join(Lm) + "\n", encoding="utf-8")
    print("\n".join(Lm))


# ------------------------------------------------------------------ the samples


def draw(c, rng, n: int, f0, ref: str, variant: str):
    """`phase42.Cal.draw` with any truth f0 and the errors of the truth `ref` (the same use of the generator), and the variant cfz."""
    t = c.truth(ref)
    N = len(c.v)
    i, j = rng.choice(N, n, replace=False), rng.integers(0, N, n)
    v, e = c.v[j], t["e"][j]
    X = np.column_stack([np.exp(c.m[i] + v), c.X[i, 1]])
    g = (c.vb(v[:, None]) - c.mean) @ t["delta"]
    if variant == "endo":
        g = ENDO * g
    elif variant == "cfout":
        g = c.g_out(v, ENDO * t["sd_g"])
    elif variant == "cfz":
        g = ENDO * g * (1.0 + (c.m[i] - c.m.mean()) / c.m.std())
    return X, f0(X) + g + e, c.Z[i], None


_PSU: dict = {}


def psu_rows():
    if not _PSU:
        psu = np.asarray(P42.enigh(SHARE)[3])
        codes = np.unique(psu, return_inverse=True)[1]
        _PSU["rows"] = np.split(np.argsort(codes, kind="stable"), np.cumsum(np.bincount(codes))[:-1])
        _PSU["size"] = np.array([len(r) for r in _PSU["rows"]])
    return _PSU["rows"], _PSU["size"]


def take_units(rng, n: int) -> list[int]:
    rows, size = psu_rows()
    perm = rng.permutation(len(rows))
    k = int(np.searchsorted(np.cumsum(size[perm]), n)) + 1
    return [int(p) for p in perm[: min(k, len(perm))]]


def draw_survey(c, rng, n: int, design: str):
    """Households (hh) or whole sampling units (psu) of the survey with their observed share."""
    if design == "hh":
        i = np.sort(rng.choice(len(c.y), n, replace=False))
        return c.X[i], c.y[i], c.Z[i], None
    rows, _ = psu_rows()
    us = take_units(rng, n)
    i = np.concatenate([rows[p] for p in us])
    return c.X[i], c.y[i], c.Z[i], np.concatenate([np.full(len(rows[p]), k) for k, p in enumerate(us)])


def draw_blocks(c, rng, n: int, f0, ref: str):
    """Sampling units with their instruments; each takes the pairs (v, e) of another unit of the same size."""
    t = c.truth(ref)
    rows, size = psu_rows()
    us = take_units(rng, n)
    by = {s: np.flatnonzero(size == s) for s in np.unique(size)}
    i = np.concatenate([rows[p] for p in us])
    j = np.concatenate([rows[int(rng.choice(by[size[p]]))] for p in us])
    v, e = c.v[j], t["e"][j]
    X = np.column_stack([np.exp(c.m[i] + v), c.X[i, 1]])
    g = (c.vb(v[:, None]) - c.mean) @ t["delta"]
    return X, f0(X) + g + e, c.Z[i], np.concatenate([np.full(len(rows[p]), k) for k, p in enumerate(us)])


def make_errs(f0s: dict, X):
    fs = {b: P42.make_errors2(f, X) for b, f in f0s.items()}
    first = next(iter(fs))

    def errs(g) -> dict:
        out = fs[first](g)
        if len(fs) > 1:
            out = out | dict(by={b: fs[b](g) for b in fs if b != first})
        return out

    return errs


# ------------------------------------------------------------------ rivals added here


class WAvg:
    def __init__(self, parts):
        self.parts = [(w, g) for w, g in parts if w > 0]

    def __call__(self, X) -> np.ndarray:
        return sum(w * g(X) for w, g in self.parts)


_SIMPLEX = np.array([(i, j, 20 - i - j) for i in range(21) for j in range(21 - i)], dtype=float) / 20


def poly_family(X, My, M, n: int, cv_seed: int | None, k_ctrl: int) -> tuple[dict, dict]:
    """The polynomials in the logs with all products of total degree 1 to 3 (control columns partialled out on the whole
    sample): the choices by BIC, AIC and five-fold cross-validation, the cubic, and the averages with BIC and Mallows weights."""
    d = X.shape[1]
    lins, res, ps, Dcs = [], [], [], []
    for m in (1, 2, 3):
        cols = P42.poly_cols(P42.monomials(m, d))
        Dm = cols(X)
        beta, rss = D40.ls(Dm, My, M)
        Dc = np.column_stack([M(col) for col in Dm.T])
        lins.append(D40.Lin(cols, beta, Dm.shape[1], f"pli{m}"))
        res.append(My - Dc @ beta)
        ps.append(Dm.shape[1])
        Dcs.append(Dc)
    rss = np.array([float(r @ r) for r in res])
    bic = np.array([D40.bic(r, n, p) for r, p in zip(rss, ps)])
    aic = n * np.log(np.maximum(rss, 1e-300) / n) + 2 * np.array(ps)
    out = {"pli": lins[int(np.argmin(bic))], "pli_aic": lins[int(np.argmin(aic))], "cubic": lins[2]}
    info = dict(bic=int(np.argmin(bic)) + 1, aic=int(np.argmin(aic)) + 1)
    if cv_seed is not None:
        fold = B._folds(len(My), 5, cv_seed)  # a resample of whole sampling units has its own number of rows
        loss = []
        for Dc in Dcs:
            sc = np.maximum(np.abs(Dc).max(axis=0), 1e-300)
            tot = 0.0
            for k in range(5):
                tr = fold != k
                b = np.linalg.lstsq(Dc[tr] / sc, My[tr], rcond=None)[0]
                tot += float(np.sum((My[~tr] - (Dc[~tr] / sc) @ b) ** 2))
            loss.append(tot)
        out["pli_cv"] = lins[int(np.argmin(loss))]
        info["cv"] = int(np.argmin(loss)) + 1
    w = D40.weights(bic)
    out["pli_bma"] = WAvg(list(zip(w, lins)))
    R = np.column_stack(res)
    s2 = rss[2] / max(n - ps[2] - k_ctrl, 1)
    crit = np.einsum("ij,jk,ik->i", _SIMPLEX, R.T @ R, _SIMPLEX) + 2 * s2 * (_SIMPLEX @ np.array(ps, dtype=float))
    wm = _SIMPLEX[int(np.argmin(crit))]
    out["pli_mma"] = WAvg(list(zip(wm, lins)))
    info.update(w_bma=num(w), w_mma=num(wm))
    return out, info


def pretests(X, y, My, M, n: int, tester, spline) -> tuple[dict, dict]:
    """The additive form and the translog with the control columns, each kept if it passes the two tests (gate u2)."""
    fits, ok = {}, {}
    for name in ("addlog", "translog"):
        r = P42.RIVALS[name](X, My, M, n)
        Dm = r.cols(X)
        fits[name], ok[name] = r, passes(tester(y - Dm @ r.beta, Dm), "u2")
    out = {"PT_add": fits["addlog"] if ok["addlog"] else spline, "PT_tl": fits["translog"] if ok["translog"] else spline,
           "PT_seq": fits["addlog"] if ok["addlog"] else (fits["translog"] if ok["translog"] else spline)}
    return out, {k: bool(v) for k, v in ok.items()}


def test_parts(tester: Tester, raw: np.ndarray, G: np.ndarray, name: str) -> dict:
    """The vectors and the rows of `Tester.__call__` (its lines) for the basis `name` and for J, and the statistics with the
    variance that ignores the estimated first stage (`naive`)."""
    ctrl, A, V = tester.ctrl, tester.crit.A, tester.ctrl.V
    e = ctrl.M(raw)
    delta = np.linalg.lstsq(ctrl.C, raw, rcond=None)[0]
    g_hat = raw - e
    slopes = [S @ delta for S in tester.dS]

    def q(Hm: np.ndarray) -> np.ndarray:
        Hc = Hm - Hm.mean(axis=0)
        Mm = e[:, None] * Hm + g_hat[:, None] * Hm.mean(axis=0)
        for j, slope in enumerate(slopes):
            Mm += (A * V[:, [j]]) @ ((Hc * slope[:, None]).T @ A).T
        return Mm

    Dm = np.hstack([G, ctrl.C])
    basis = tester.bases[name]
    U, sv, _ = np.linalg.svd(basis - Dm @ np.linalg.lstsq(Dm, basis, rcond=None)[0], full_matrices=False)
    U = U[:, sv > SV_TOL * tester.sv0[name]]
    Mj = A * raw[:, None]
    if G.shape[1]:
        Gt = np.column_stack([ctrl.M(g) for g in G.T])
        Mj = Mj - (q(Gt) @ np.linalg.pinv(Gt.T @ Gt, rcond=1e-12)) @ (G.T @ A)
    return dict(lf=(U.T @ e, q(U)), J=(A.T @ raw, Mj), naive_lf=_quadratic(U.T @ e, tester.group(e[:, None] * U)), naive_J=_quadratic(A.T @ raw, tester.group(A * raw[:, None])))


def lfv(X, y, crit, exo, Bt: np.ndarray, cl) -> list:
    """LFv: the residual of y on [Bt, the control columns] against a richer spline in the first-stage residual; robust
    (clustered) variance, the estimated first stage ignored. A candidate, not a test of the paper."""
    A = crit.A
    Te = P42.endo_logs(X, exo)
    V = Te - A @ (A.T @ Te)
    C0, C1 = B._v_basis(V, B.CF_JV)(V), B._v_basis(V, LFV_JV)(V)
    Dm = np.hstack([Bt, C0 - C0.mean(axis=0)])
    e = y - Dm @ np.linalg.lstsq(Dm, y, rcond=None)[0]
    R = C1 - C1.mean(axis=0)
    U, sv, _ = np.linalg.svd(R - Dm @ np.linalg.lstsq(Dm, R, rcond=None)[0], full_matrices=False)
    U = U[:, sv > 1e-6 * np.linalg.svd(R, compute_uv=False)[0]]
    rows = e[:, None] * U
    if cl is not None:
        codes = np.unique(cl, return_inverse=True)[1]
        rows = np.column_stack([np.bincount(codes, rows[:, k]) for k in range(rows.shape[1])])
    s, df, p = _quadratic(U.T @ e, rows)
    return [float(s), int(df), float(p)]


def sums(rows: np.ndarray, clb) -> np.ndarray:
    if clb is None:
        return rows
    return np.column_stack([np.bincount(clb, rows[:, k]) for k in range(rows.shape[1])])


# ------------------------------------------------------------------ the estimators added and the resamples


def extras(X, y, Z, cl, fit, F, errs, sd: dict, exo, full: bool, reps: int, retune: bool = False) -> dict:
    """What this phase adds to `phase42.estimators` on one sample: `est` (points), `ci` (intervals from `reps` resamples; the
    lines marked P42 are those of the frozen function for the same arm), `nest` (the intervals from the first resamples)."""
    n, d = X.shape
    crit = P39.criterion(Z, cl)  # P42
    ctrl = pcf.control(X, crit, exogenous=exo)  # P42
    J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])  # P42
    Ju = SCI.raised(J, 2)  # P42
    cfu = P42.cf_fixed(X, y, Z, Ju, q, exo)  # P42
    T = np.log(X)
    tester = Tester(ctrl, crit, {"u2": cfu.basis(T)})
    forms = distinct_forms(fit.candidates, X, float(y.std()), top=10**6)  # P42
    top5 = list(range(min(5, len(forms))))
    templ = [k for k, (c, _, _) in enumerate(forms) if TEMPLATE in c.sources]
    tests = {k: form_tests(tester, forms[k][1], forms[k][2], X, y, BOUND) for k in top5}
    okS = [k for k in top5 if passes(tests[k], "u2")]  # P42
    parts = {}
    for k in okS:
        _, form, th = forms[k]
        parts[k] = test_parts(tester, y - form(X, th), gradient(form, th, X, BOUND)[0], "u2")
    fn = lambda k: (lambda Xn, k=k: forms[k][1](B.as_2d(np.asarray(Xn, dtype=float)), forms[k][2]))  # noqa: E731
    w5 = D40.weights([forms[k][0].bic for k in top5])
    a5 = D40.Average([(wi, forms[k][1], forms[k][2]) for wi, k in zip(w5, top5)])
    est: dict = {"A5": dict(E=errs(a5), f=num(F(a5))), "F1": dict(E=errs(fn(0)), f=num(F(fn(0))))}
    info: dict = dict(passed=okS, n_templates=len(templ))
    My, M = ctrl.M(y), ctrl.M
    A = crit.A
    ci: dict = {}
    if full:
        fam, finfo = poly_family(X, My, M, n, sd["work"], ctrl.k)
        for name in ("pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma"):
            est[name] = dict(E=errs(fam[name]), f=num(F(fam[name])))
        pt, ptok = pretests(X, y, My, M, n, tester, fit.first_step)
        for name, g in pt.items():
            est[name] = dict(E=errs(g), f=num(F(g)))
        info.update(degree=finfo, pretest=ptok)
        for name, tl in P42.LIN_FORMS.items():
            cols = lambda Xn, tl=tl: B.LinearInLogs.design(Xn, tl)  # noqa: E731
            Dm = cols(X)
            for pre, Ai in (("ols", None), ("iv", A)):
                beta, Vb = P42.linear_fit(Dm, y, Ai, cl)
                _, lo, hi = P42.delta_lin(cols, beta, Vb, F)
                ci[f"{pre}_{name}"] = dict(lo=num(lo), hi=num(hi))
        try:
            info["lfv"] = dict(cf=lfv(X, y, crit, exo, fit.first_step.basis(T), cl), pli=lfv(X, y, crit, exo, fam["pli"].cols(X), cl))
        except Exception as ex:
            info["lfv"] = dict(error=str(ex)[:200])
    out = dict(est=est, x=info)
    if not reps:
        return out
    U = sorted(set(top5) | (set(templ) if full else set()))
    names = ["W5_u2", "B5_u2", "Br5_u2", "A5", "F1", "cf_held", "cf_u2"]
    if full:
        names += ["T", "addlog", "translog", "pli", "lasso", "pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma", "PT_add", "PT_tl", "PT_seq"] + (["Bc5_u2", "cf_rep"] if retune else [])
    m = len(F(fit.first_step))
    draws = {k: np.full((reps, m), np.nan) for k in names}
    fell = np.zeros(reps, dtype=bool)
    fell_r = np.zeros(reps, dtype=bool)
    rng, drw = np.random.default_rng(sd["pairs"]), P41.resample_labelled(cl, n)  # P42
    basis_u2 = cfu.basis  # P42
    centre = {k: {s: p[s][1].sum(axis=0) / n for s in ("lf", "J")} for k, p in parts.items()}
    for b in range(reps):
        idx, clb = drw(rng)  # P42
        try:
            Xb, yb, Zb = X[idx], y[idx], Z[idx]  # P42
            critb = multi_criterion(Zb)
            ctb = pcf.control(Xb, critb, exogenous=exo)  # P42
            Myb, Mb = ctb.M(yb), ctb.M
            spl_g, splcv_g = P42.cf_fixed(Xb, yb, Zb, Ju, q, exo), P42.cf_fixed(Xb, yb, Zb, J, q, exo)  # P42
            spl, spl_cv = F(spl_g), F(splcv_g)
            draws["cf_u2"][b], draws["cf_held"][b] = spl, spl_cv
            tb = Tester(ctb, critb if clb is None else clustered(critb, clb), {"u2": basis_u2(np.log(Xb))})  # P42
            if full:
                for name in ("addlog", "translog", "lasso"):
                    try:
                        draws[name][b] = F(P42.RIVALS[name](Xb, Myb, Mb, n))  # P42
                    except Exception:
                        pass
                try:
                    famb, _ = poly_family(Xb, Myb, Mb, n, seed(sd["work"], "cvpoly", b), ctb.k)
                    for name in ("pli", "pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma"):
                        draws[name][b] = F(famb[name])
                    ptb, _ = pretests(Xb, yb, Myb, Mb, n, tb, splcv_g)
                    for name, g in ptb.items():
                        draws[name][b] = F(g)
                except Exception:
                    pass
            fb = {}
            for k in U:  # P42
                _, form, th = forms[k]
                try:
                    g = pcf.fit_pcf(form, Xb, yb, ctb, [th], bound=BOUND, max_nfev=MAX_NFEV)
                    if np.isfinite(g.bic):
                        thb = np.asarray(g.theta, dtype=float)
                        fb[k] = (float(g.bic), form, thb, passes(form_tests(tb, form, thb, Xb, yb, BOUND), "u2") if k in top5 else None)
                except Exception:
                    pass

            def avg(ks):  # P42
                w = D40.weights([fb[k][0] for k in ks])
                return F(D40.Average([(wi, fb[k][1], fb[k][2]) for wi, k in zip(w, ks)]))

            if not okS:  # P42: the tests of the sample held
                draws["W5_u2"][b] = spl
            else:
                ks = [k for k in okS if k in fb]
                if ks:
                    draws["W5_u2"][b] = avg(ks)
            ks = [k for k in top5 if k in fb]
            if ks:
                draws["A5"][b] = avg(ks)
            if 0 in fb:
                draws["F1"][b] = F(lambda Xn: fb[0][1](B.as_2d(np.asarray(Xn, dtype=float)), fb[0][2]))
            spl_rep = None
            if full:
                tk = [k for k in templ if k in fb]
                if tk:  # P42
                    kb = min(tk, key=lambda k: fb[k][0])
                    draws["T"][b] = F(lambda Xn, kb=kb: fb[kb][1](B.as_2d(np.asarray(Xn, dtype=float)), fb[kb][2]))
                if retune:
                    Jr, qr = P42.cf_tuning(Xb, yb, critb.A, exo, seed(sd["work"], "cvrep", b))
                    spl_rep = spl_cv if (Jr, qr) == (J, q) else F(P42.cf_fixed(Xb, yb, Zb, Jr, qr, exo))
                    draws["cf_rep"][b] = spl_rep
            ks = [k for k in top5 if k in fb and fb[k][3]]  # P42: the tests repeated
            if ks:
                draws["B5_u2"][b] = avg(ks)
                if spl_rep is not None:
                    draws["Bc5_u2"][b] = draws["B5_u2"][b]
            else:
                draws["B5_u2"][b] = spl_cv  # P42
                fell[b] = True
                if spl_rep is not None:
                    draws["Bc5_u2"][b] = spl_rep
            kr = []
            for k in top5:  # Br: forms that passed in the sample are tested with their statistics recentred
                if k not in fb:
                    continue
                if k not in parts:
                    if fb[k][3]:
                        kr.append(k)
                    continue
                p_ok = True
                for s in ("lf", "J"):
                    rows = parts[k][s][1][idx]
                    if _quadratic(rows.sum(axis=0) - len(idx) * centre[k][s], sums(rows, clb))[2] < 0.05:
                        p_ok = False
                if p_ok:
                    kr.append(k)
            if kr:
                draws["Br5_u2"][b] = avg(kr)
            else:
                draws["Br5_u2"][b] = spl_cv
                fell_r[b] = True
        except Exception:
            continue

    def intervals(mm: int) -> dict:
        res = {}
        for k in names:
            lo, hi = D40.interval(draws[k][:mm], LEVEL)  # P42
            res[k] = dict(lo=num(lo), hi=num(hi), defined=int(np.all(np.isfinite(draws[k][:mm]), axis=1).sum()))
        res["B5_u2"]["fell"] = float(fell[:mm].mean())
        res["Br5_u2"]["fell"] = float(fell_r[:mm].mean())
        return res

    ci.update(intervals(reps))
    out["ci"] = ci
    nest = {str(mm): intervals(mm) for mm in NEST if mm < reps}
    if nest:
        out["nest"] = nest
    return out


def arm(X, y, Z, cl, fit, F, errs, sd, full: bool, reps: int, retune: bool = False) -> dict:
    t = time.time()
    with np.errstate(all="ignore"):
        a = P42.estimators(X, y, Z, cl, fit, F, errs, sd, False, EXO, lite=not full)
        t1 = time.time()
        x = extras(X, y, Z, cl, fit, F, errs, sd, EXO, full, reps, retune)
    a["est"].update(x["est"])
    a.update({k: x[k] for k in ("x", "ci", "nest") if k in x})
    a["secs"] = dict(points=t1 - t, added=time.time() - t1)
    return a


# ------------------------------------------------------------------ the tasks


def sample(u: dict):
    c = P42.cal(SHARE)
    key_ = key(u)
    rng = np.random.default_rng(seed(*key_, "draw"))
    if u["kind"] == "survey":
        X, y, Z, cl = draw_survey(c, rng, u["n"], u["variant"])
        f0s = {b: c.truth(b)["f0"] for b in BENCH}
    else:
        f0, ref = truth(u["truth"])
        X, y, Z, cl = draw_blocks(c, rng, u["n"], f0, ref) if u["variant"] == "blk" else draw(c, rng, u["n"], f0, ref, u["variant"])
        f0s = {u["truth"]: f0}
    ws = seed(*key_, "work")
    return c, X, y, Z, cl, f0s, ws, dict(work=ws, pairs=seed(*key_, "pairs"))


def fit_of(X, y, Z, cl, ws, fronts, library):
    with np.errstate(all="ignore"):
        return fit_formula(X, y, Z, seed=ws, fronts=fronts, library=library, exogenous=EXO, cluster=cl)


def mc_task(u: dict, settings: dict) -> dict:
    """One replication of MC, SURVEY or B399."""
    SET.update(settings)
    P42.SET.update(niterations=SET["niterations"])
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        c, X, y, Z, cl, f0s, ws, sd = sample(u)
        F, errs = P42.make_functional2(c.pts), make_errs(f0s, X)
        base = P42.first_and_library(X, y, Z, cl, ws, EXO)
        first = next(iter(f0s))
        out.update(n_rows=len(y), K=int(multi_criterion(Z).A.shape[1]), truth_f=num(F(f0s[first])), settings=dict(SET), arms={}, secs={})
        if len(f0s) > 1:
            out["truth_by"] = {b: num(F(f)) for b, f in f0s.items()}
        reps = SET["reps"] if u["boot"] else 0
        out["arms"]["ns"] = arm(X, y, Z, cl, fit_of(X, y, Z, cl, ws, [], base["library"]), F, errs, sd, True, reps, bool(u.get("retune")))
        out["secs"]["ns"] = time.time() - t0
        if u.get("search"):
            t = time.time()
            fronts, ss = P42.searches(X, base["target"], [seed(*key(u), g) for g in P26.SRC_C], None)
            out["secs"]["searches"] = ss
            out["arms"]["s"] = arm(X, y, Z, cl, fit_of(X, y, Z, cl, ws, fronts, base["library"]), F, errs, sd, False, reps) | dict(fronts=fronts)
            out["secs"]["s"] = time.time() - t
        out["secs"]["total"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def cv_jv(X, y, A, exo, cv_seed: int, J: int, q: int) -> str:
    """The number of control columns that five-fold cross-validation of the first step (its tuning held) chooses."""
    T, Te = np.log(B.as_2d(X)), P42.endo_logs(X, exo)
    V = Te - A @ (A.T @ Te)
    fold = B._folds(len(y), 5, cv_seed)
    loss = {}
    for name, jv in JV.items():
        tot = 0.0
        for k in range(5):
            tr, va = fold != k, fold == k
            basis, vb = B._Basis.fit(T[tr], J, q), B._v_basis(V[tr], jv)
            beta = np.linalg.lstsq(np.hstack([basis(T[tr]), vb(V[tr])]), y[tr], rcond=None)[0]
            tot += float(np.sum((y[va] - np.hstack([basis(T[va]), vb(V[va])]) @ beta) ** 2))
        loss[name] = tot
    return min(loss, key=loss.get)


def ctrl_task(u: dict, settings: dict) -> dict:
    """One replication of a cell cfout with the control spline at each size (points only)."""
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    jv0 = B.CF_JV
    try:
        t0 = time.time()
        c, X, y, Z, cl, f0s, ws, sd = sample(u)
        F, errs = P42.make_functional2(c.pts), make_errs(f0s, X)
        out.update(truth_f=num(F(f0s[u["truth"]])), arms={}, secs={})
        chosen = None
        for name in ("jv5", "jv4", "jv7", "jv9"):
            t = time.time()
            B.CF_JV = BX.CF_JV = JV[name]
            base = P42.first_and_library(X, y, Z, cl, ws, EXO)
            fit = fit_of(X, y, Z, cl, ws, [], base["library"])
            out["arms"][name] = arm(X, y, Z, cl, fit, F, errs, sd, True, 0)
            if name == "jv5":
                chosen = cv_jv(X, y, multi_criterion(Z).A, EXO, ws, int(fit.first_step.info["J"]), int(fit.first_step.info["q"]))
            out["secs"][name] = time.time() - t
        out["jvcv"] = chosen
        out["secs"]["total"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    finally:
        B.CF_JV = BX.CF_JV = jv0
    return out


def size_task(u: dict, settings: dict) -> dict:
    """The tests at the fixed forms (additive, translog) on one sample of a truth that is one of them."""
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        c, X, y, Z, cl, f0s, ws, sd = sample(u)
        n = len(y)
        with np.errstate(all="ignore"):
            crit = P39.criterion(Z, cl)
            ctrl = pcf.control(X, crit, exogenous=EXO)
            cf = fit_control_function_exog(X, y, crit, EXO, seed=ws)
            J, q = int(cf.info["J"]), int(cf.info["q"])
            T = np.log(X)
            tester = Tester(ctrl, crit, {"cv": cf.basis(T), "u2": P42.cf_fixed(X, y, Z, SCI.raised(J, 2), q, EXO).basis(T)})
            My, M = ctrl.M(y), ctrl.M
            out.update(n_rows=n, K=int(crit.A.shape[1]), tuning=[J, q], clusters=None if cl is None else int(len(np.unique(cl))), forms={})
            for name in ("addlog", "translog"):
                r = P42.RIVALS[name](X, My, M, n)
                Dm = r.cols(X)
                raw = y - Dm @ r.beta
                t = tester(raw, Dm)
                rec = {k: [float(t[k][0]), int(t[k][1]), float(t[k][2])] for k in ("cv", "u2", "J")}
                for g in ("cv", "u2"):
                    p = test_parts(tester, raw, Dm, g)
                    rec[f"naive_{g}"] = [float(v) for v in p["naive_lf"]]
                    rec["naive_J"] = [float(v) for v in p["naive_J"]]
                rec["lfv"] = lfv(X, y, crit, EXO, Dm, cl)
                out["forms"][name] = rec
            sj = spline_j(X, y, cf, ctrl, crit)
            out["check"] = dict(J=float(sj.J), df=int(sj.df), p=float(sj.p))
            out["lfv_cf"] = lfv(X, y, crit, EXO, cf.basis(T), cl)
        out["secs"] = dict(total=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


# ------------------------------------------------------------------ APP: the moments alone on the data


def app_data(u: dict):
    """(X, y, Z, cl, exo, F, the record of Phase 42 or None) of an application; `n` rows at random when n > 0 (trials)."""
    data, unit = u["truth"], u["variant"]
    if data == "enigh":
        import phase42_shares as PS  # the points of a share by the lines of `phase42.Cal.__init__` (imported, not changed)

        X, y, Z, cl = P42.enigh(unit)
        exo, F = EXO, P42.make_functional2(PS.points(unit))
    else:
        d, X, y, Z, cl, _ = P41.sample_arrays(unit)
        q = np.quantile(d["x"], P39.QUARTILES)[:, None]
        inn = np.exp(np.linspace(*np.quantile(np.log(d["x"]), [0.05, 0.95]), P41.N_INTERIOR))[:, None]
        exo, F = (), P41.make_functional(q, inn)
    r42 = None
    if u["n"]:
        idx = np.sort(np.random.default_rng(seed(*key(u), "draw")).choice(len(y), u["n"], replace=False))
        X, y, Z, cl = X[idx], y[idx], Z[idx], (None if cl is None else cl[idx])
    else:
        r42 = next((r for r in P26.read(P42.OUT / "app.jsonl") if "error" not in r and (r["data"], r["unit"], r.get("rows")) == (data, unit, None)), None)
    return X, y, Z, cl, exo, F, r42


def sieve_j(Psi: np.ndarray, y: np.ndarray, crit) -> list:
    """The overidentification test of 2SLS of y on the columns Psi with the instrument functions of `crit`: the K moments
    of the residual, with the estimation projected out of their rows; robust, clustered where `crit` is. [J, df, p, columns]."""
    A = crit.A
    G = A.T @ Psi
    u = y - Psi @ np.linalg.lstsq(G, A.T @ y, rcond=None)[0]
    rows = (A * u[:, None]) @ (np.eye(G.shape[0]) - G @ np.linalg.pinv(G))
    if crit.cluster_sum is not None:
        rows = np.asarray(crit.cluster_sum @ rows)
    J, df, pv = _quadratic(A.T @ u, rows)
    return [float(J), int(df), float(pv), int(Psi.shape[1])]


def app_task(u: dict, settings: dict) -> dict:
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        X, y, Z, cl, exo, F, r42 = app_data(u)
        n, d = X.shape
        T = np.log(X)
        ws, reps = seed(*key(u), "work"), SET["reps"]
        with np.errstate(all="ignore"):
            crit = P39.criterion(Z, cl)
            ctrl = pcf.control(X, crit, exogenous=exo)
            A, K = crit.A, int(crit.A.shape[1])
            if r42 is not None:
                Jc, qc = map(int, r42["arms"]["s"]["tuning"])
            else:
                Jc, qc = P42.cf_tuning(X, y, A, exo, ws)
            cf = P42.cf_fixed(X, y, Z, Jc, qc, exo)
            sj = spline_j(X, y, cf, ctrl, crit)
            out.update(n=n, d=d, K=K, clusters=None if cl is None else int(len(np.unique(cl))), settings=dict(SET), tuning=[int(Jc), int(qc)],
                       check=dict(J=float(sj.J), df=int(sj.df), p=float(sj.p)))
            jt = {name: sieve_j(B.LinearInLogs.design(X, tl), y, crit) for name, tl in P42.LIN_FORMS.items()}
            for J in B.J_GRID:
                for q in ((0, 1, 2) if d > 1 else (0,)):
                    if B.n_basis_columns(d, J, q) < K:
                        try:
                            jt[f"sieve {J},{q}"] = sieve_j(B._Basis.fit(T, J, q)(T), y, crit)
                        except Exception as ex:
                            jt[f"sieve {J},{q}"] = dict(error=str(ex)[:200])
            est, ci = {}, {}
            sv = B.fit_sieve_tensor(X, y, crit, seed=ws)
            Js, qs = int(sv.info["J"]), int(sv.info["q"])
            jt["npiv"] = sieve_j(sv.basis(T), y, crit)
            cols = lambda Xn: sv.basis(np.log(B.as_2d(np.asarray(Xn, dtype=float))))  # noqa: E731
            beta, V = P42.linear_fit(cols(X), y, A, cl)
            f, lo, hi = P42.delta_lin(cols, beta, V, F)
            est["npiv"] = dict(f=num(F(sv)), tuning=[Js, qs], columns=int(sv.info["columns"]))
            ci["npiv_delta"] = dict(lo=num(lo), hi=num(hi))
            My, M = ctrl.M(y), ctrl.M
            for name in ("lasso", "pli"):
                r = P42.RIVALS[name](X, My, M, n)
                est[name] = dict(f=num(F(r)), label=r.label, p=r.p)
            out.update(J=jt, est=est, secs=dict(point=time.time() - t0))
            draws = {k: np.full((reps, len(f)), np.nan) for k in ("npiv", "lasso", "pli")}
            draw_rows, rng = P41.resample_labelled(cl, n), np.random.default_rng(seed(*key(u), "pairs"))
            for b in range(reps):
                idx, clb = draw_rows(rng)
                Xb, yb, Zb = X[idx], y[idx], Z[idx]
                critb = P39.criterion(Zb, clb)
                try:
                    Tb = np.log(Xb)
                    basis = B._Basis.fit(Tb, Js, qs)
                    draws["npiv"][b] = F(B.SieveFit(basis, B._solve(basis(Tb), yb, critb.A), {}))
                except Exception:
                    pass
                try:
                    ctb = pcf.control(Xb, critb, exogenous=exo)
                    Myb = ctb.M(yb)
                    for name in ("lasso", "pli"):
                        draws[name][b] = F(P42.RIVALS[name](Xb, Myb, ctb.M, n))
                except Exception:
                    pass
            for k, D in draws.items():
                lo, hi = D40.interval(D, LEVEL)
                ci[k] = dict(lo=num(lo), hi=num(hi), defined=int(np.isfinite(D[:, J_EL]).sum()))
            out["ci"] = ci
        if r42 is not None:
            a = r42["arms"]["s"]
            out["p42"] = dict(check=a["check"], D=dict(f=a["est"]["G5_u2"]["f"], rep=bool(a["est"]["G5_u2"].get("rep")), k=a["est"]["G5_u2"].get("k", 0)),
                              ci={k: dict(lo=a["ci"][k]["lo"], hi=a["ci"][k]["hi"]) for k in ("B5_u2", "lasso", "pli", "cf_rep", "iv_translog") if k in a["ci"]},
                              est={k: a["est"][k]["f"] for k in ("lasso", "pli", "npiv", "cf", "iv_translog") if "f" in a["est"].get(k, {})},
                              same_check=bool(np.isclose(a["check"].get("J", np.nan), sj.J, rtol=1e-6)))
        out["secs"]["total"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out



TASK = {"mc": mc_task, "survey": mc_task, "b399": mc_task, "ctrl": ctrl_task, "size": size_task, "app": app_task}


# ------------------------------------------------------------------ units, the runner


def mc_cells() -> list[tuple]:
    new = new_truths()
    return [(t, 2000, "base") for t in (*OLD, *new)] + [(t, 8000, "base") for t in MC_CELLS[8000]]


def units() -> list[dict]:
    us = []
    for t, n, v in mc_cells():
        R = R_MC_8000 if n == 8000 else (R_MC_OLD if t in OLD else R_MC_NEW)
        us += [dict(kind="mc", truth=t, n=n, variant=v, r=r, search=True, boot=True, retune=r < R_TUNE[n], trial=False) for r in range(R)]
    for v, n in SURVEY_CELLS:
        us += [dict(kind="survey", truth="survey", n=n, variant=v, r=r, search=False, boot=True, retune=False, trial=False) for r in range(R_SURVEY[n])]
    for t in CTRL_TRUTHS:
        us += [dict(kind="ctrl", truth=t, n=2000, variant="cfout", r=r, trial=False) for r in range(R_CTRL)]
        us += [dict(kind="mc", truth=t, n=2000, variant="cfz", r=r, search=False, boot=True, retune=False, trial=False) for r in range(R_CTRL)]
    for t, n, v in B399_CELLS:
        us += [dict(kind="b399", truth=t, n=n, variant=v, r=r, search=False, boot=True, retune=False, trial=False) for r in range(R_399)]
    for t in SIZE_TRUTHS:
        for n in SIZE_N:
            for v in SIZE_DESIGNS:
                us += [dict(kind="size", truth=t, n=n, variant=v, r=r, trial=False) for r in range(R_SIZE[n])]
    us.sort(key=lambda u: u["r"])  # every cell advances together
    us += app_units()  # last
    return us


def app_units() -> list[dict]:
    """truth: the data; variant: the share or the sample; n = 0: every row."""
    import phase28_enigh2 as P28

    return [dict(kind="app", truth="enigh", n=0, variant=s_, r=0, trial=False) for s_ in P28.SHARES] + [dict(kind="app", truth="engel", n=0, variant=s_, r=0, trial=False) for s_ in P42.ENGEL]


def key(u: dict) -> tuple:
    return (u["kind"], u["truth"], u["n"], u["variant"], u["r"])


def settings_of(u: dict) -> dict:
    return dict(SET) | (dict(reps=NEST[-1]) if u["kind"] == "b399" and not u["trial"] else {}) | (dict(reps=APP_REPS) if u["kind"] == "app" and not u["trial"] else {})


def run(us: list[dict], workers: int, trial: bool) -> int:
    od = out_dir(trial)
    od.mkdir(parents=True, exist_ok=True)
    done = {key(r) for f in FILE.values() for r in P26.read(od / f) if "error" not in r}
    todo = [u for u in us if key(u) not in done]
    total, n_done, n_fail, retries, pending, t0, crashed = len(todo), 0, 0, {}, {}, time.time(), False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} units to do ({len(us) - total} done), {workers} workers, settings {SET}", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(TASK[u["kind"]], u, settings_of(u))] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with (od / FILE[u["kind"]]).open("a", encoding="utf-8") as f:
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
                el = time.time() - t0
                print(f"[{n_done}/{total}] {label} {r['secs']['total']:.0f}s  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 60:.0f} min left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


# ------------------------------------------------------------------ the checks of --part count

APP_SECS = 150.0  # a unit of APP on every row: from the trial on 8,000 rows of the survey (13 seconds with the 199 resamples; `trial/t_app_enigh.log`), times four for the rows and three for margin
SECS = {("mc", 2000): 190.0, ("mc", 8000): 330.0, ("survey", 2000): 70.0, ("survey", 8000): 110.0, ("ctrl", 2000): 85.0, ("b399", 2000): 175.0,
        ("size", 2000): 3.0, ("size", 8000): 4.0, ("size", 32000): 6.0, ("app", 0): APP_SECS}  # seconds of one worker a unit, the largest seen in the trials (`trial/trial.log`, `t_*.log`: one to
# three units of each kind, three processes at a time; a unit of MC at n = 2,000 took 117-196, most of the spread the first search of a process, which compiles)


def same_as_phase42() -> tuple[bool, bool]:
    """On one trial sample: the intervals that `boot` shares with `phase42.estimators` equal those of the frozen function,
    and the statistics rebuilt from `test_parts` equal those of `Tester`."""
    k42 = dict(P42.SET)
    try:
        P42.SET.update(reps=19)
        u = dict(kind="mc", truth="translog", n=2000, variant="base", r=TRIAL_FROM + 3)
        c, X, y, Z, cl, f0s, ws, sd = sample(u)
        F, errs = P42.make_functional2(c.pts), make_errs(f0s, X)
        base = P42.first_and_library(X, y, Z, cl, ws, EXO)
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = fit_of(X, y, Z, cl, ws, [], base["library"])
            a = P42.estimators(X, y, Z, cl, fit, F, errs, sd, True, EXO, lite=False, retune=False)
            b = extras(X, y, Z, cl, fit, F, errs, sd, EXO, True, 19)
            eq = lambda p, r: np.allclose(np.array(p, float), np.array(r, float), atol=1e-10, equal_nan=True)  # noqa: E731
            same = all(eq(a["ci"][k][e], b["ci"][k][e]) for k in ("B5_u2", "W5_u2", "cf_held", "cf_u2", "T", "pli", "lasso", "addlog", "translog", "ols_translog", "iv_translog")
                       for e in ("lo", "hi")) and a["ci"]["B5_u2"]["fell"] == b["ci"]["B5_u2"]["fell"]
            crit = P39.criterion(Z, cl)
            ctrl = pcf.control(X, crit, exogenous=EXO)
            J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
            tester = Tester(ctrl, crit, {"u2": P42.cf_fixed(X, y, Z, SCI.raised(J, 2), q, EXO).basis(np.log(X))})
            _, form, th = distinct_forms(fit.candidates, X, float(y.std()), top=1)[0]
            raw, G = y - form(X, th), gradient(form, th, X, BOUND)[0]
            t, p = tester(raw, G), test_parts(tester, raw, G, "u2")
            parts_ok = eq(t["u2"], _quadratic(p["lf"][0], tester.group(p["lf"][1]))) and eq(t["J"], _quadratic(p["J"][0], tester.group(p["J"][1])))
        return bool(same), bool(parts_ok)
    finally:
        P42.SET.update(k42)


def count(check: bool = True) -> None:
    if not (OUT / "calibration.json").exists():
        raise SystemExit("phase44/calibration.json is missing: run --part calib")
    us = units()
    by = {}
    for u in us:
        by.setdefault((u["kind"], u["n"]), []).append(u)
    cells = sorted({(u["kind"], u["truth"], u["n"], u["variant"]) for u in us})
    print(f"cells {len(cells)}; units {len(us)}: " + "; ".join(f"{k} n={n}: {len(v)}" for (k, n), v in sorted(by.items())))
    print(f"new truths: {', '.join(new_truths())}")
    s = [seed(*key(u), p) for u in us for p in ("draw", "pairs")] + [seed(*key(u), g) for u in us if u.get("search") for g in P26.SRC_C]
    w = [seed(*key(u), "work") for u in us]
    print(f"seeds of the draws, the resamples and the searches {len(s)}, distinct {len(set(s)) == len(s)}; work seeds {len(w)}, repeated {len(w) - len(set(w))}")
    if len(set(s)) != len(s):
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    hours = {k: len(v) * SECS[k] / 3600 for k, v in by.items()}
    print("worker-hours (seconds a unit from SECS): " + "; ".join(f"{k} n={n}: {h:.0f}" for (k, n), h in sorted(hours.items())) + f"; sum {sum(hours.values()):.0f}"
          f" = {sum(hours.values()) / 3 / 24:.1f} days with three workers")
    if check:
        same, parts_ok = same_as_phase42()
        print(f"the intervals shared with phase42.estimators equal those of the frozen function on a trial sample: {same}; the statistics rebuilt from their parts equal those of Tester: {parts_ok}")
        if not (same and parts_ok):
            raise SystemExit("THE RESAMPLES OF THIS FILE ARE NOT THOSE OF PHASE 42")
    print(f"SPECIFIED = {SPECIFIED}")
    print(EXPECTATIONS)


# ------------------------------------------------------------------ the report (records only)

J_EL, POINTS = 4, {"median": 4, "lower quartile": 3, "upper quartile": 5, "interior mean": 11}
SHOW_EST = ("G5_u2", "F1", "A5", "cf", "cf_u2", "T", "pli", "pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma", "lasso", "PT_add", "PT_tl", "PT_seq", "addlog", "translog",
            "ols_translog", "iv_translog", "npiv")
SHOW_CI = {"G5_u2": "B5_u2", "G5_u2 (tests held)": "W5_u2", "G5_u2 (recentred)": "Br5_u2", "G5_u2 (tuning again)": "Bc5_u2", "A5": "A5", "F1": "F1", "cf": "cf_held", "cf_u2": "cf_u2", "T": "T",
           "pli": "pli", "pli_aic": "pli_aic", "pli_cv": "pli_cv", "cubic": "cubic", "pli_bma": "pli_bma", "pli_mma": "pli_mma", "lasso": "lasso", "PT_add": "PT_add", "PT_tl": "PT_tl",
           "PT_seq": "PT_seq", "addlog": "addlog", "translog": "translog", "ols_translog": "ols_translog", "iv_translog": "iv_translog"}


def records(od: Path, kind: str) -> list[dict]:
    return [r for r in P26.read(od / FILE[kind]) if "error" not in r]


def err_of(r: dict, a: str, e: str, bench: str | None = None):
    E = r["arms"].get(a, {}).get("est", {}).get(e, {}).get("E")
    if E and bench and "by" in E and bench in E["by"]:
        E = E["by"][bench]
    return None if not E else E.get("error")


def cover(rs: list[dict], a: str, ci_name: str, j: int, nest: str | None = None, bench: str | None = None) -> tuple[list, list]:
    hits, lens = [], []
    for r in rs:
        A = r["arms"].get(a, {})
        ci = (A.get("nest", {}).get(nest, {}) if nest else A.get("ci", {})).get(ci_name)
        tf = r["truth_by"][bench] if bench else r["truth_f"]
        if ci and ci.get("lo") and ci["lo"][j] is not None and ci["hi"][j] is not None and tf[j] is not None:
            hits.append(ci["lo"][j] <= tf[j] <= ci["hi"][j])
            lens.append(ci["hi"][j] - ci["lo"][j])
    return hits, lens


pct, med = P42.pct, P42.med


def ratio_ci(x: list, y: list) -> str:
    """The ratio of the medians of two paired lists with a percentile interval over resamples of the pairs."""
    pair = np.array([(a, b) for a, b in zip(x, y) if a is not None and b is not None and np.isfinite(a) and np.isfinite(b)], float)
    if len(pair) < 2 or not np.median(pair[:, 1]) > 0:
        return "-"
    idx = np.random.default_rng(SEED_PAIRED).integers(0, len(pair), (NB_PAIRED, len(pair)))
    with np.errstate(all="ignore"):
        dr = np.median(pair[idx, 0], axis=1) / np.median(pair[idx, 1], axis=1)
    dr = dr[np.isfinite(dr)]
    return f"{np.median(pair[:, 0]) / np.median(pair[:, 1]):.2f} [{np.quantile(dr, 0.025):.2f}, {np.quantile(dr, 0.975):.2f}]"


def risk(v: list) -> str:
    v = np.array([x for x in v if x is not None and np.isfinite(x)], float)
    return "- | - | -" if not len(v) else f"{v.mean():.3f} | {np.sqrt((v ** 2).mean()):.3f} | {np.quantile(v, 0.9):.3f}"


RATIO_TO = ("pli", "pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma", "lasso", "cf", "cf_u2", "T", "F1", "A5", "PT_seq", "translog", "iv_translog", "npiv")
RISK_OF = (("ns", "G5_u2"), ("s", "G5_u2"), ("ns", "pli"), ("ns", "pli_aic"), ("ns", "pli_bma"), ("ns", "lasso"), ("ns", "cf"), ("ns", "T"), ("ns", "A5"))


def app_report(od: Path) -> list[str]:
    Ra = records(od, "app")
    if not Ra:
        return []
    L = ["## app: the moments alone on the data", "", "The check: of the control-function condition (the paper's). J: the overidentification test of the moments with the form named, no control-function "
         "condition; statistic (degrees of freedom) p. Elasticity at the median household with 95% intervals.", "",
         "| data | unit | rows | K | check p | J additive | J translog | J npiv sieve | smallest sieve not rejected at 5% | npiv | delta | resamples | post-lasso | interval | polynomial BIC | interval | D (Phase 42) | I (Phase 42) |",
         "|---|---|---:|---:|---:|---|---|---|---|---:|---|---|---:|---|---:|---|---:|---|"]
    jf = lambda t: "-" if not isinstance(t, list) else f"{t[0]:.1f} ({t[1]}) {t[2]:.3f}"  # noqa: E731
    for r in Ra:
        j = J_EL  # also the elasticity at the median of `phase41.make_functional` (three shares, three elasticities, the mean)
        iv = lambda c: "-" if not c or c["lo"][j] is None else f"[{c['lo'][j]:.3f}, {c['hi'][j]:.3f}]"  # noqa: E731
        v = lambda e: "-" if e is None or e[j] is None else f"{e[j]:.3f}"  # noqa: E731
        ok = sorted((t[3], k) for k, t in r["J"].items() if k.startswith("sieve") and isinstance(t, list) and t[2] >= 0.05)
        p42 = r.get("p42", {})
        L.append(f"| {r['truth']} | {r['variant']} | {r['n']} | {r['K']} | {r['check']['p']:.3f} | {jf(r['J'].get('addlog'))} | {jf(r['J'].get('translog'))} | {jf(r['J'].get('npiv'))} | "
                 f"{'none' if not ok else f'{ok[0][1]} ({ok[0][0]} columns)'} | {v(r['est']['npiv']['f'])} | {iv(r['ci'].get('npiv_delta'))} | {iv(r['ci'].get('npiv'))} | {v(r['est']['lasso']['f'])} | "
                 f"{iv(r['ci'].get('lasso'))} | {v(r['est']['pli']['f'])} | {iv(r['ci'].get('pli'))} | {v(p42.get('D', {}).get('f'))} | {iv(p42.get('ci', {}).get('B5_u2'))} |")
    L += ["", "Every sieve: " + "; ".join(f"{r['variant']}: " + ", ".join(f"{k[6:]} p {t[2]:.3f}" for k, t in r["J"].items() if k.startswith("sieve") and isinstance(t, list)) for r in Ra), ""]
    return L


def report(trial: bool) -> None:
    od = out_dir(trial)
    L = ["# Phase 44", "", f"Written by `experiments/phase44.py --part report` from the records in `{od.name}/`. Coverage in percent (Monte Carlo standard error; intervals). "
         "Elasticity at the median household unless a point is named.", ""]
    R = records(od, "mc") + records(od, "survey") + records(od, "b399")
    cells = sorted({(r["kind"], r["truth"], r["n"], r["variant"]) for r in R})
    for (kind, t, n, v), bench in [(c_, b_) for c_ in cells for b_ in (BENCH if c_[0] == "survey" else (None,))]:
        rs = [r for r in R if (r["kind"], r["truth"], r["n"], r["variant"]) == (kind, t, n, v)]
        L += [f"## {kind}: {t}, n = {n}, {v} ({len(rs)} replications)" + (f", against the benchmark {bench}" if bench else ""), "",
              "| estimator | arm | function error | closer than pli (%) | coverage | length | lower quartile | upper quartile | interior mean |", "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
        for a in ("ns", "s"):
            for e in SHOW_EST:
                ev = [err_of(r, a, e, bench) for r in rs]
                if all(x is None for x in ev):
                    continue
                pair = [(err_of(r, a, e, bench), err_of(r, "ns", "pli", bench)) for r in rs]
                pair = [(x, p) for x, p in pair if x is not None and p is not None]
                closer = "-" if not pair else f"{100 * np.mean([x < p for x, p in pair]):.0f}"
                cn = SHOW_CI.get(e)
                h, ln = cover(rs, a, cn, J_EL, bench=bench) if cn else ([], [])
                others = [pct(cover(rs, a, cn, j, bench=bench)[0]) if cn else "-" for j in (3, 5, 11)]
                L.append(f"| {e} | {a} | {med(ev)} | {closer} | {pct(h)} | {med(ln)} | " + " | ".join(others) + " |")
            for lab, cn in SHOW_CI.items():
                if "(" in lab:
                    h, ln = cover(rs, a, cn, J_EL, bench=bench)
                    if h:
                        L.append(f"| {lab} | {a} | - | - | {pct(h)} | {med(ln)} | " + " | ".join(pct(cover(rs, a, cn, j, bench=bench)[0]) for j in (3, 5, 11)) + " |")
        aD = "s" if any(err_of(r, "s", "G5_u2") is not None for r in rs) else "ns"
        E_ = lambda a_, e_: [err_of(r, a_, e_, bench) for r in rs]  # noqa: E731
        L += ["", f"Ratio of median function errors, D (arm {aD}) over each (paired 95% interval over the replications): "
              + "; ".join(f"{e} {ratio_ci(E_(aD, 'G5_u2'), E_('ns', e))}" for e in RATIO_TO if any(x is not None for x in E_("ns", e)))
              + (f"; D without the searches {ratio_ci(E_('s', 'G5_u2'), E_('ns', 'G5_u2'))}" if aD == "s" else ""), "",
              "| estimator | arm | mean | root mean square | 90th percentile |", "|---|---|---:|---:|---:|"]
        L += [f"| {e} | {a_} | {risk(E_(a_, e))} |" for a_, e in RISK_OF if any(x is not None for x in E_(a_, e))]
        both = [(err_of(r, "s", "G5_u2"), err_of(r, "ns", "G5_u2")) for r in rs]
        both = [(a_, b_) for a_, b_ in both if a_ is not None and b_ is not None and b_ > 0]
        if both:
            diff = [(a_, b_) for a_, b_ in both if abs(a_ - b_) > 1e-9]
            L += ["", f"D with the searches over D without: median ratio {np.median([a_ / b_ for a_, b_ in both]):.3f} ({len(both)} replications); closer with the searches in "
                  f"{sum(a_ < b_ for a_, b_ in diff)} of the {len(diff)} in which they differ."]
        deg = [r["arms"]["ns"]["x"]["degree"] for r in rs if "degree" in r["arms"].get("ns", {}).get("x", {})]
        if deg:
            L.append("Degree chosen (share of replications with 1, 2, 3): " + "; ".join(f"{k} " + "/".join(f"{np.mean([g[k] == m for g in deg if k in g]):.2f}" for m in (1, 2, 3)) for k in ("bic", "aic", "cv")))
        lf = [r["arms"]["ns"]["x"]["lfv"] for r in rs if "cf" in r["arms"].get("ns", {}).get("x", {}).get("lfv", {})]
        if lf:
            L.append(f"LFv rejects at 5%: first step {np.mean([x['cf'][2] < 0.05 for x in lf]):.3f}, polynomial {np.mean([x['pli'][2] < 0.05 for x in lf]):.3f}; "
                     f"the check {np.mean([r['arms']['ns']['check'].get('p', 1) < 0.05 for r in rs]):.3f}")
        if kind == "survey":
            L.append("Median function error against each benchmark: " + "; ".join(f"{b}: D {med([err_of(r, 'ns', 'G5_u2', b) for r in rs])}, pli {med([err_of(r, 'ns', 'pli', b) for r in rs])}"
                                                                                     for b in BENCH))
        if kind == "b399":
            for cn in ("B5_u2", "pli", "lasso", "cf_held", "T"):
                L.append(f"{cn}: " + "; ".join(f"{m} resamples {pct(cover(rs, 'ns', cn, J_EL, nest=str(m) if m != NEST[-1] else None)[0])}, length "
                                                f"{med(cover(rs, 'ns', cn, J_EL, nest=str(m) if m != NEST[-1] else None)[1])}" for m in NEST))
        L.append("")
    Rc = records(od, "ctrl")
    for t in sorted({r["truth"] for r in Rc}):
        rs = [r for r in Rc if r["truth"] == t]
        L += [f"## ctrl: {t}, n = 2000, cfout ({len(rs)} replications): median function error by the columns of the control spline", "", "| columns | D | spline | pli | lasso | T | D reports an average | LFv rejects |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
        for name in ("jv4", "jv5", "jv7", "jv9", "jvcv"):
            pick = lambda r, name=name: r["arms"][r["jvcv"] if name == "jvcv" else name]  # noqa: E731
            L.append(f"| {name} | " + " | ".join(med([pick(r)["est"].get(e, {}).get("E", {}).get("error") for r in rs]) for e in ("G5_u2", "cf", "pli", "lasso", "T"))
                     + f" | {np.mean([bool(pick(r)['est']['G5_u2'].get('rep')) for r in rs]):.2f} | {np.mean([pick(r)['x'].get('lfv', {}).get('cf', [0, 0, 1])[2] < 0.05 for r in rs]):.2f} |")
        L.append("")
    Rs = records(od, "size")
    if Rs:
        L += ["## size: rejection rates at 5% of forms that are true", "", "| truth | n | design | K | form | LF cv | LF u2 | J | LF u2, first stage ignored | J, first stage ignored | LFv | check | replications |", "|---|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
        rate = lambda v: "-" if not len(v) else f"{np.mean(v):.3f}"  # noqa: E731
        for t, n, v in sorted({(r["truth"], r["n"], r["variant"]) for r in Rs}):
            rs = [r for r in Rs if (r["truth"], r["n"], r["variant"]) == (t, n, v)]
            for form in ("addlog", "translog"):
                if form == "addlog" and t != "addlog":
                    continue
                f = [r["forms"][form] for r in rs]
                L.append(f"| {t} | {n} | {v} | {rs[0]['K']} | {form} | {rate([x['cv'][2] < .05 for x in f if x['cv'][1] > 0])} | {rate([x['u2'][2] < .05 for x in f])} | {rate([x['J'][2] < .05 for x in f])} | "
                         f"{rate([x['naive_u2'][2] < .05 for x in f])} | {rate([x['naive_J'][2] < .05 for x in f])} | {rate([x['lfv'][2] < .05 for x in f])} | {rate([r['check']['p'] < .05 for r in rs])} | {len(rs)} |")
        L.append("")
    L += app_report(od)
    (od / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[:60]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("count", "calib", "trial", "run", "report"), required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--block", choices=tuple(FILE), default="mc")
    ap.add_argument("--cell", default="translog:2000:base")
    ap.add_argument("--reps", type=int, default=2)
    ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--no-search", action="store_true")
    ap.add_argument("--no-boot", action="store_true")
    ap.add_argument("--retune", action="store_true")
    ap.add_argument("--fast", action="store_true", help="trial only: searches of 2 iterations, 19 resamples")
    ap.add_argument("--trial", action="store_true", help="report: the trial records")
    ap.add_argument("--no-check", action="store_true")
    a = ap.parse_args()
    if a.part == "count":
        count(not a.no_check)
    elif a.part == "calib":
        calib()
    elif a.part == "report":
        report(a.trial)
    elif a.part == "trial":
        if a.fast:
            SET.update(niterations=2, reps=19)
        if a.block == "b399":
            SET.update(reps=39 if a.fast else NEST[-1])
        if a.block == "app":
            SET.update(reps=19 if a.fast else APP_REPS)
        t, n, v = a.cell.split(":")
        mc = a.block in ("mc", "survey", "b399")
        us = [dict(kind=a.block, truth=t, n=int(n), variant=v, r=TRIAL_FROM + a.first + k, trial=True) | (dict(search=a.block == "mc" and not a.no_search, boot=not a.no_boot, retune=a.retune) if mc else {})
              for k in range(a.reps)]
        code = run(us, a.workers, True)
        report(True)
        sys.exit(code)
    else:
        if not SPECIFIED:
            raise SystemExit("SPECIFIED is False: nothing of the design is run.")
        sys.exit(run(units(), a.workers, False))
