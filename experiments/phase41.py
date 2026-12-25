"""Phase 41 (SPECIFICATION, committed before any replication of the design and before any unit of the application was run):
a Monte Carlo calibrated to the three Engel samples of Phase 39, and the application run again with rivals, other units of x
and a covariate.

    python experiments/phase41.py --part count                       # the cells, the units, the seeds; fits nothing
    python experiments/phase41.py --part calib                       # fits the truths on the samples -> phase41/trial/calibration.md
    python experiments/phase41.py --part trial --cell E95:wl:base --reps-ns 3 --reps-s 1 [--fast]   # -> phase41/trial/
    python experiments/phase41.py --part app --workers 3             # -> phase41/app.jsonl
    python experiments/phase41.py --part run --workers 3             # -> phase41/mc.jsonl
    python experiments/phase41.py --part report [--trial]            # -> phase41/report.md (records only)

STATUS. The design, the deliverable and the expectations below were fixed after the development run of Phase 40
(`phase40/dev/report.md`, post hoc, on the samples of Phases 37 and 38) and after trials of this script (`phase41/trial/`:
a handful of replications with numbers from 900000, which are not in the design, in the cells E95 wl base, E95 kink base, BDP wl cov,
SHIW quad cov and SHIW lib base, and one unit of the application on the development sample GAS, which is not one of the three samples). Nothing else of
this design had been run when this file was committed with SPECIFIED = True. What the trials showed is said where an
expectation leans on it.

A. The Monte Carlo. For each sample S in {E95, BDP, SHIW} (the food share on all rows; `phase39.data`, with x divided by its
median) and each truth, `symiv.dgp.engel_calib.calibrate` keeps the instruments of the sample row by row, its first-stage
fitted values, and resamples the first-stage residuals v and the errors e of the fit of the truth jointly (for SHIW: cluster
means over the 83 clusters and deviations from them, each level drawn jointly); the outcome is f0(x*) + g(v*) + e*, g the
control function estimated with the truth. For BDP x* is rounded to 10 pounds, as in its file. The first-stage R-squared and F,
the sample size, the instrument and the noise are therefore those of the sample (`phase41/trial/calibration.md`: first-stage
R-squared 0.29, 0.27 and 0.18, where the simulations of Phases 37 and 38 have 0.5; sd(f0) / sd(noise) 0.34, 0.56 and 1.0).
Truths f0, fixed by rule:
  wl      Working-Leser, a + b log x, estimated on the sample with the control function (`pcf.fit_pcf`);
  quad    the quadratic in log x, estimated the same way;
  spline  the control-function spline of the sample with less smoothing (two steps up the grid of columns: "u2"), held
          constant outside the range of x of the sample: a truth on no list;
  lib     a library form that is not a polynomial in logs, estimated on the sample: a/(x + b) for E95 and BDP, (a x^b)^x
          for SHIW (the forms that Phase 39 selected on E95 and SHIW);
  kink    Working-Leser with a change of slope at the median: wl + c max(log x, 0), c of the sign opposite to b and of the
          size that puts the truth at 0.2 sd of wl from its best Working-Leser approximation on the sample (root mean
          square over the rows); its noise is that of wl. Near the class: the pretest question.
Variants: base; cov (truths wl and quad): one covariate W enters additively (E95: children; BDP: two children; SHIW: more
than one child), in the first stage (the instruments are (z, W)) and in the outcome (W gamma, gamma estimated on the sample);
every estimator then works on y minus W gamma-hat, gamma-hat from the regression of y on a cubic in log x, W and the control
columns (`partial_out`), with the instruments (z, W); the resamples of the intervals hold gamma-hat (a shortcut whose cost in
coverage expectation E11 measures); hetero (truth wl): the first-stage residual keeps its heteroskedasticity in the
instruments, so the control-function condition can fail as in the data.
Cells: 3 x 5 base + 3 x 2 cov + 3 hetero = 24. "In-class cells": the 9 base cells with the truths wl, quad and lib.

Arms. "ns": no search: the library forms and the templates (`fit_formula` with no fronts); every replication. "s": with the
three searches of the procedure on the first step (40 iterations, as Phase 39), on the first R_S replications of each base cell.

Estimators (`estimators`), each from the candidates of the arm:
  cf, cf_u2        the control-function spline (cross-validated) and the spline with less smoothing;
  F_cv, F_u2       the formula with the smallest BIC if the two tests pass (the lack of fit against the basis cv of the
                   first step: the procedure of Phase 39 without its check; or against the richer basis u2), else cf;
                   F_sel: the formula whatever the tests; L_*: the same among the listed candidates;
  G5_g, G10_g, Gall_g, GL5_g, GL10_g
                   the gated averages of `phase40_dev.py` (BIC weights among the candidates that pass gate g; cf if none);
                   A5: the average of the five best, not gated;
  wl, quad         Working-Leser and the quadratic in log x with the control columns of the procedure (least squares);
  pl, fp, sw       the polynomial in logs of degree chosen by BIC, the fractional polynomial and the forward selection
                   from the dictionary of `phase40_dev.py`, with the control columns; `*_g`: the rival if it passes gate g;
  tests            for the selected formula, wl and quad: the p-values of the lack of fit against cv and u2 and of J; the
                   check `symiv.cfcheck.spline_j`.
Intervals (95%, percentile, 99 resamples of the rows or of the clusters), on the first R_BOOT replications of each cell in
arm ns and on all of arm s:
  F                the bootstrap of the procedure of Phase 39 (`reselection_draws`, the selection repeated among five forms);
  wl, quad         the delta method with the covariance of `symiv.lackfit.formula_tests` (first stage accounted for), and
                   the pairs bootstrap (the first stage, the control columns and the fit repeated);
  pl, fp           the pairs bootstrap with the choice repeated;
  cf_u2            the percentile interval of the spline with less smoothing, tuning held (the "u2" of Phase 38);
  B5_u2, BL5_u2    the gated average of the five best (of the five best listed) computed again in every resample: the forms
                   estimated again, the two tests computed again (the basis u2 of the sample at the resampled rows; clusters
                   of the resample), the weights computed again; if no candidate passes in the resample, the spline of the
                   resample with the tuning of cross-validation (as the estimator does). `fell`: the share of resamples in
                   which none passed. Bu5_u2: the same with the spline with less smoothing in those resamples.
  W5_u2, WL5_u2    the gate of the sample held and the weights repeated (the spline u2 of the resample if no candidate
                   passes in the sample).
Outcomes per replication and estimator: the function error RMS(f_hat - f0) / sd(f0) over the rows; the root mean square,
over the rows with x between its 5th and 95th percentiles, of the error of the expenditure elasticity 1 + (dw/dlog x)/w
("elasticity error"); the functional (indices 0-2: the share at the quartiles of x of the sample; 3-5: the elasticity at
them; 6: the mean elasticity over 25 points between the 5th and 95th percentiles of x of the sample) with its truth; whether
a formula is reported; the intervals.

B. The application again (`--part app`), on the food share of the three samples, all rows:
  units    x divided by its median (Phase 39), x as in the file (pounds, euros), x divided by its mean, x of the file
           divided by 10: the procedure of Phase 39 (`phase39.procedure`: verdict, tests, the textbook forms, intervals)
           with its own searches (seeds recorded, fronts saved in phase41/app_cache), and the estimators above with their
           intervals; the functional is at the same households (the quartiles of x in the units of the run).
  cov      x divided by its median, with the covariate of the variant cov partialled out and in the instruments.
  The intervals of wl and quad (delta method and pairs bootstrap) are the user's counterfactual for the interval of the
  formula and of the deliverable.

DELIVERABLE (chosen from `phase40/dev/report.md`, before this design was run). The estimator D = G5_u2 of arm s: among the
five distinct candidates with the smallest BIC (library, templates and the three searches), those that pass both tests at 5%
(the lack of fit against the basis u2, which always has degrees of freedom, and J) are averaged with BIC weights; if none
passes, the control-function spline. Its interval I = B5_u2. The output has three states: "the control-function condition is
rejected" (the check `spline_j` at 5%; the estimate is then given with that warning; here D is scored whatever the check says,
and the rejections of the check are recorded), "an average of k formulas" (the formula when k = 1), "the spline". Why this one:
on the samples of Phases 37 and 38 the gated average was closer to the truth than the single formula in 157 against 104
samples (listed laws), 123 against 72 (unlisted) in Phase 37 and 68 against 33, 51 against 32 in Phase 38, with the same
medians; gate u2 because the lack of fit against cv has no degrees of freedom when cross-validation takes one column; the
interval B because it alone covered near the level (95% and 92% over the listed and unlisted laws of Phases 37 and 38, where
the bootstrap of the procedure covered 80% and 80% and the gate held 85% and 80%), at two to three times the length. The rivals pl,
fp and sw had 1.4 to 6 times the median error of D there (two or three regressors mostly); the listed candidates alone (GL5)
were as good as D on listed laws and close to the spline on unlisted ones. In arm ns no search enters, so G5_u2 there is
the average over listed candidates (D-ns); the expectations name the arm.

EXPECTATIONS (predictions of the author, written before the run; "met" as defined; medians over the replications of a cell;
arm ns unless said; an expectation that predicts no gain or a loss is met when the loss occurs). To be scored by
`experiments/phase41_expect.py`, written after this commit, from the records only, with these definitions.
  E1  Size of the tests at the noise of the application. In the 6 base cells (S, wl) and (S, quad) the true form fitted as
      the fixed rival (wl in the wl cells, quad in the quad cells) is rejected at 5% by the lack of fit against u2 in
      between 2% and 9% of the 400 replications, and by J in between 2% and 10%. Met: at least 5 of the 6 cells, for each test.
  E2  The test of the earlier procedure is often not a test. In the cells (E95, wl, base) and (BDP, wl, base) the lack of
      fit against cv has no degrees of freedom (`lof_df.cv == 0`) in more than 40% of the replications; the lack of fit
      against u2 has degrees of freedom in every replication of every cell. Met: both.
  E3  Against the spline with less smoothing. In the 9 in-class cells D-ns (G5_u2 of arm ns) has a smaller median function
      error than cf_u2 and a smaller median elasticity error. Met: at least 16 of the 18 comparisons.
  E4  Against the cross-validated spline: no general gain is predicted (on the two British samples cross-validation often
      takes one column in log x, and the spline is then Working-Leser). (a) The median function error of D-ns is at most 1.3
      times that of cf in at least 8 of the 9 in-class cells. (b) It is smaller than that of cf in at least 2 of the 3
      in-class cells of SHIW. (c) A predicted loss: it is larger than that of cf in the cells (E95, wl) and (BDP, wl).
  E5  Against the textbook form. (a) Where Working-Leser is true (3 cells) the median function error of D-ns is at most 1.75
      times that of the fixed rival wl. (b) Where it is false and the sample can tell, (SHIW, quad) and (SHIW, lib), it is
      smaller than that of wl. Met: (a) in all three cells; (b) in both.
  E6  Against the polynomial in logs chosen by BIC (pl): neither dominates with one regressor and forms this close to
      polynomials in logs. Pooled over the 9 in-class cells (3,600 replications), D-ns is closer to the truth (function
      error) than pl in between 35% and 65% of the replications in which they differ. Met: inside the band.
  E7  Coverage of I. For each of the truths wl, quad and lib, pooled over the three samples (360 intervals of arm ns), I
      covers the true elasticity at the median (index 4) in at least 90%. Met: the three truths. Also recorded per cell
      (prediction: at least 85% in at least 8 of the 9 cells).
  E8  The gate held is not enough. Pooled over the 9 in-class cells, W5_u2 covers the elasticity at the median less often
      than I, and in less than 92%. Met: both.
  E9  Length. (a) The median length of I (index 4) is smaller than that of the interval cf_u2 in at least 8 of the 9
      in-class cells. (b) The price of not assuming the form: in at least 2 of the 3 cells with truth wl it is at least the
      median length of the pairs interval of wl.
  E10 The interval of a wrong textbook form. In the cells (SHIW, quad) and (SHIW, lib) the pairs interval of wl covers the
      true elasticity, averaged over the three quartile points (indices 3 to 5), in less than 85%, and I in at least 88%.
      Met: both cells. (The trial does not support the first half: in two replications of (SHIW, lib) the interval of wl
      covered at the median both times. The prediction rests on the rejection of Working-Leser on SHIW in Phase 39.)
  E11 The covariate. In the 6 cells of the variant cov, pooled per truth (360), I covers the elasticity at the median in at
      least 88%, although the resamples hold gamma-hat. Met: both truths.
  E12 Off the class. In the 6 base cells with the truths spline and kink the median function error of D-ns is at most 1.25
      times that of cf (met: at least 5 of 6), and I covers the true elasticity (spline: at the median; kink: averaged over
      the first and third quartiles, indices 3 and 5, the kink being at the median) in at least 80%, pooled per truth (met:
      both truths). Predicted and recorded: below 90% under kink (the cost of the pretest); how often an average is reported.
  E13 The check. In the 15 base cells, where the control-function condition holds by construction, the check rejects at 5%
      in between 2% and 10% of the replications. Met: at least 12 of the 15 cells. The cells hetero: recorded, no expectation.
  E14 The searches. On the 40 replications with searches of each in-class cell (360), the ratio of the function error of
      G5_u2 in arm s to that in arm ns has a median between 0.9 and 1.1: with one regressor and a listed truth the searches
      neither help nor hurt. Met: inside the band. The cells spline and kink: recorded, no expectation.
  Application:
  A1  Units. With x divided by its mean in place of its median, the verdict of the rule of Phase 39 is the same on the
      three samples and the elasticity of D at the median household (index 4) moves by less than 0.05. With x as in the file
      or the file divided by 10 the result is predicted NOT to be invariant (the constants are bounded by 10 and the library
      forms are not scale invariant; the trial on GAS in file units took a quadratic with a constant at the bound): on at
      least one sample the elasticity of D moves by more than 0.05 or its state changes. Met: both halves. (The procedure
      divides x by its median; this is why.)
  A2  The covariate. On at least 2 of the 3 samples the elasticity of D at the median household with the covariate lies
      inside the interval I of the run without it.
  A3  The fair comparison of intervals (median units, index 4). On E95 and BDP the length of I is between 0.8 and 2.0 times
      that of the pairs interval of wl; on the three samples it is smaller than that of the interval cf_u2. Met: all five.
  A4  D reports an average or a formula (not the spline) on the three samples in median units.

Numbers: R_NS = 400 replications per cell, intervals on the first R_BOOT = 120, searches on the first R_S = 40 of the base
cells, 99 resamples. Times measured in the trials (one process beside other jobs): a replication of arm ns with the intervals
36 to 57 s, without them about 10 s; the three searches 36 to 55 s each after the first of a process, and arm s about 50 s
more: about 95 worker-hours, 32 hours with three workers.
Seeds: SHA-256 of `phase41|sample|truth|variant|replication|purpose`, first four bytes (eight for the draws and the bootstraps).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase39 as P39  # noqa: E402  (first: through phase38 and phase26 it sets the thread variables; imported, not changed)

os.environ["PHASE40_DESIGN"] = "38"
import phase40_dev as D40  # noqa: E402  (imported, not changed: the rivals, the averages and the functionals' helpers)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.cfcheck import spline_j  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.engel_calib import calibrate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_boot import distinct_forms, reselection_draws  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, fit_formula  # noqa: E402
from symiv.gated import Tester, form_tests, passes  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402

SPECIFIED = True  # the commit that sets this is the specification
DELIVERABLE = "G5_u2"  # the estimator; its interval: INTERVAL
INTERVAL = "B5_u2"

P26, DEV, SCI, C = P39.P26, P39.DEV, P39.SCI, P39.C
OUT = Path(__file__).parent / "phase41"
TAG = "phase41"
SAMPLES = ("E95", "BDP", "SHIW")
TRUTHS = ("wl", "quad", "spline", "lib", "kink")
WL, QUAD = P39.TEXTBOOK["working_leser"], P39.TEXTBOOK["quadratic_log"]
LIB_FORM = {"E95": "0.667/(x0 + 2.17)", "BDP": "0.962/(x0 + 1.64)", "SHIW": "(0.296*x0**0.357)**x0"}
ROUND = {"BDP": 10.0}  # pounds, in the units of the file
COVARIATE = {"E95": "kids1", "BDP": "nk2", "SHIW": "morekids"}  # groups of `phase39.data`
KINK = 0.2
CELLS = ([(s, t, "base") for s in SAMPLES for t in TRUTHS] + [(s, t, "cov") for s in SAMPLES for t in ("wl", "quad")]
         + [(s, "wl", "hetero") for s in SAMPLES])
R_NS, R_BOOT, R_S = 400, 120, 40  # R_S: the base cells only
SET = dict(niterations=P26.NITERATIONS, reps=99, spline_reps=99)
GATES = D40.GATES
LEVEL, H_STEP, N_INTERIOR = 0.95, 1e-3, 25
UNITS_X = ("median", "file", "mean", "file10")
TRIAL_FROM = 900000


WIDE = ("draw", "boot", "pairs")  # purposes whose seed goes to numpy's Generator only: eight bytes


def seed(*parts) -> int:
    """Four bytes of the digest (what the first step, the library ranking and the searches take as a seed), eight for the
    purposes WIDE: with 12,000 replications four-byte seeds of the draws would repeat by chance."""
    return int.from_bytes(hashlib.sha256("|".join([TAG, *map(str, parts)]).encode()).digest()[: 8 if parts[-1] in WIDE else 4], "big")


def num(v) -> list:
    return [float(x) if np.isfinite(x) else None for x in np.asarray(v, dtype=float).reshape(-1)]


# ------------------------------------------------------------------ the samples, the truths, the calibration


def sample_arrays(sample: str):
    d = P39.data(sample)
    food = P39.ALL[sample][0]
    X, y, Z, cl = P39.arrays(sample, food, np.arange(len(d["x"])))
    W = d["groups"][COVARIATE[sample]].astype(float)[:, None] if sample in COVARIATE else np.zeros((len(y), 1))  # GAS (trial): no covariate
    return d, X, y, Z, cl, W - W.mean(axis=0)


def instruments(Z: np.ndarray, W: np.ndarray | None) -> np.ndarray:
    return Z if W is None else np.hstack([Z, W])


def partial_out(X, y, Zw, W) -> tuple[np.ndarray, np.ndarray]:
    """(y - W gamma_hat, gamma_hat): gamma_hat from y on a cubic in log x, W and the control columns of the instruments Zw."""
    ctrl = pcf.control(X, multi_criterion(Zw))
    t = np.log(X[:, 0])
    D = np.column_stack([np.ones(len(t)), t, t**2, t**3, W, ctrl.C])
    beta = np.linalg.lstsq(D, y, rcond=None)[0]
    gamma = beta[4: 4 + W.shape[1]]
    return y - W @ gamma, gamma


class Truth:
    def __init__(self, g, label: str, lo: float | None = None, hi: float | None = None):
        self.g, self.label, self.lo, self.hi = g, label, lo, hi

    def __call__(self, X) -> np.ndarray:
        X = B.as_2d(np.asarray(X, dtype=float))
        if self.lo is not None:
            X = np.clip(X, self.lo, self.hi)
        return np.asarray(self.g(X), dtype=float).reshape(-1)


def make_truth(sample: str, name: str, X, y, Zi, ctrl) -> tuple[Truth, np.ndarray]:
    """(the truth, the outcome whose residual is the noise of the cell)."""

    def parametric(expr: str):
        form = parametrize(expr, 1)
        g = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=400)
        th = np.asarray(g.theta, dtype=float)
        return form, th

    if name in ("wl", "quad", "lib"):
        form, th = parametric({"wl": WL, "quad": QUAD, "lib": LIB_FORM[sample]}[name])
        return Truth(lambda Xn: form(Xn, th), str(form.expr(th))), y
    if name == "spline":
        first = B.fit_control_function(X, y, multi_criterion(Zi), seed=seed(sample, "truth-spline"))
        J, q = int(first.info["J"]), int(first.info["q"])
        cfu = DEV.cf_fixed(X, y, Zi, SCI.raised(J, 2), q)
        return Truth(cfu, f"cf spline J={SCI.raised(J, 2)} (cv {J}), q={q}", float(X.min()), float(X.max())), y
    form, th = parametric(WL)
    t = np.log(X[:, 0])
    k = np.maximum(t, 0.0)
    D = np.column_stack([np.ones(len(t)), t])
    res = k - D @ np.linalg.lstsq(D, k, rcond=None)[0]
    wl = form(X, th)
    slope = float(log_gradient(lambda Xn: form(Xn, th), X[:1], H_STEP)[0, 0])
    c = -np.sign(slope) * KINK * float(wl.std()) / float(np.sqrt(np.mean(res**2)))
    kink = lambda Xn: form(Xn, th) + c * np.maximum(np.log(Xn[:, 0]), 0.0)  # noqa: E731
    return Truth(kink, f"{form.expr(th)} + {c:.6g}*Max(log(x0), 0)"), y + (kink(X) - wl)


_CAL: dict = {}


def calibration(sample: str, truth: str, variant: str):
    """The calibration of a cell (kept per process), and what a replication needs beside it."""
    k = (sample, truth, variant)
    if k not in _CAL:
        d, X, y, Z, cl, W = sample_arrays(sample)
        Wc = W if variant == "cov" else None
        Zi = instruments(Z, Wc)
        crit = multi_criterion(Zi)
        gamma = None
        yt = y
        if Wc is not None:
            yt, gamma = partial_out(X, y, Zi, Wc)
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f0, ynoise = make_truth(sample, truth, X, yt, Zi, pcf.control(X, crit))
            if Wc is not None:
                ynoise = ynoise + Wc @ gamma
            cal = calibrate(X, ynoise, Zi, crit, f0, cluster=cl, W=Wc, gamma=gamma, round_to=None if sample not in ROUND else ROUND[sample] / d["scale"],
                            hetero=variant == "hetero")
        q = np.quantile(d["x"], P39.QUARTILES)[:, None]
        inn = np.exp(np.linspace(*np.quantile(np.log(d["x"]), [0.05, 0.95]), N_INTERIOR))[:, None]
        cal.info.update(truth=f0.label, gamma=None if gamma is None else num(gamma), first_stage_F=P39.first_stage_F(X, Z, cl),
                        x_distinct=int(len(np.unique(X))), z_distinct=int(len(np.unique(Z))))
        _CAL[k] = dict(cal=cal, f0=f0, cl=cl, W=Wc, q=q, inn=inn)
    return _CAL[k]


# ------------------------------------------------------------------ functionals, errors, intervals


def make_functional(q: np.ndarray, inn: np.ndarray):
    """g -> (the share at the points q, the expenditure elasticity at them, its mean over the points inn)."""
    P, m = np.vstack([q, inn]), len(q)

    def F(g) -> np.ndarray:
        with np.errstate(all="ignore"):
            w = np.asarray(g(P), dtype=float).reshape(-1)
            el = 1 + log_gradient(g, P, H_STEP)[:, 0] / w
            return np.r_[w[:m], el[:m], el[m:].mean()]

    return F


def make_errors(f0, X: np.ndarray):
    lo, hi = np.quantile(X[:, 0], [0.05, 0.95])
    Xin = X[(X[:, 0] >= lo) & (X[:, 0] <= hi)]
    with np.errstate(all="ignore"):
        v0, sd0 = f0(X), float(np.std(f0(X)))
        e0 = 1 + log_gradient(f0, Xin, H_STEP)[:, 0] / f0(Xin)

    def errs(g) -> dict:
        with np.errstate(all="ignore"):
            v = np.asarray(g(X), dtype=float).reshape(-1)
            e = 1 + log_gradient(g, Xin, H_STEP)[:, 0] / np.asarray(g(Xin), dtype=float).reshape(-1)
            a, b = float(np.sqrt(np.mean((v - v0) ** 2)) / sd0), float(np.sqrt(np.mean((e - e0) ** 2)))
        return dict(error=a if np.isfinite(a) else None, elast_rms=b if np.isfinite(b) else None)

    return errs


def delta_interval(form, th: np.ndarray, V: np.ndarray, F) -> tuple[np.ndarray, np.ndarray]:
    """As `FormulaFit.interval` for a form at its constants with their covariance."""
    at = lambda t: np.atleast_1d(np.asarray(F(lambda Xn: form(Xn, t)), dtype=float))  # noqa: E731
    est = at(th)
    D = np.zeros((len(est), len(th)))
    for j in np.flatnonzero(np.diag(V) > 0):
        h = np.zeros(len(th))
        h[j] = 1e-5 * (1.0 + abs(th[j]))
        D[:, j] = (at(th + h) - at(th - h)) / (2 * h[j])
    half = stats.norm.ppf(0.5 + LEVEL / 2) * np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", D, V, D), 0.0))
    return est - half, est + half


def resample_labelled(cl, n: int):
    """As `phase39.resample_rows` (the same use of the generator, so the same rows), with the cluster label of every drawn row:
    a cluster drawn twice is two clusters of the resample."""
    if cl is None:
        return lambda rng: (rng.integers(0, n, n), None)
    codes = np.unique(cl, return_inverse=True)[1]
    rows = np.split(np.argsort(codes, kind="stable"), np.cumsum(np.bincount(codes))[:-1])

    def draw(rng):
        gs = rng.integers(0, len(rows), len(rows))
        return np.concatenate([rows[g] for g in gs]), np.concatenate([np.full(len(rows[g]), j) for j, g in enumerate(gs)])

    return draw


FIXED = {"wl": (1, 2), "quad": (2, 3)}  # the fixed rivals: degree in log x, columns


def fixed_rival(name: str, X, My, M) -> D40.Lin:
    m, p = FIXED[name]
    cols = D40.polylog_cols(m)
    beta, _ = D40.ls(cols(X), My, M)
    return D40.Lin(cols, beta, p, name)


def rival(name: str, X, My, M, n) -> D40.Lin:
    return fixed_rival(name, X, My, M) if name in FIXED else D40.RIVALS[name](X, My, M, n)


RIVAL_NAMES = ("wl", "quad", "pl", "fp", "sw")
BOOT_RIVALS = ("wl", "quad", "pl", "fp")


# ------------------------------------------------------------------ the estimators of one sample


def estimators(X, y, Z, cl, fit, F, errs, sd: dict, boot: bool) -> dict:
    """The estimators of the module docstring from the candidates of `fit` (the instruments Z may include the covariate)."""
    n = len(y)
    crit = P39.criterion(Z, cl)
    ctrl = pcf.control(X, crit)
    J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
    Ju = SCI.raised(J, 2)
    cfu = DEV.cf_fixed(X, y, Z, Ju, q)
    T = np.log(X)
    tester = Tester(ctrl, crit, {"cv": fit.first_step.basis(T), "u2": cfu.basis(T)})
    triple = lambda t: {k: [float(t[k][0]), int(t[k][1]), float(t[k][2])] for k in (*GATES, "J")}  # noqa: E731
    forms = distinct_forms(fit.candidates, X, float(y.std()), top=10**6)
    tests = [form_tests(tester, form, th, X, y, BOUND) for _, form, th in forms]
    ok = {g: [passes(t, g) for t in tests] for g in GATES}
    fn = [lambda Xn, form=form, th=th: form(B.as_2d(np.asarray(Xn, dtype=float)), th) for _, form, th in forms]
    cf_rec = dict(E=errs(fit.first_step), f=num(F(fit.first_step)), rep=False)
    est: dict = {"cf": cf_rec, "cf_u2": dict(E=errs(cfu), f=num(F(cfu)), J=Ju)}
    listed = [k for k, (c, _, _) in enumerate(forms) if c.listed]
    sets = {"5": list(range(min(5, len(forms)))), "10": list(range(min(10, len(forms)))), "all": list(range(len(forms))), "L5": listed[:5], "L10": listed[:10]}

    def average(idx: list[int]) -> dict:
        w = D40.weights([forms[k][0].bic for k in idx])
        keep = [(wi, k) for wi, k in zip(w, idx) if wi > D40.FLOOR_W]
        tot = sum(wi for wi, _ in keep)
        g = D40.Average([(wi / tot, forms[k][1], forms[k][2]) for wi, k in keep])
        return dict(E=errs(g), f=num(F(g)), k=len(keep), top=float(max(wi for wi, _ in keep) / tot))

    for name, k in (("F", 0), ("L", listed[0] if listed else None)):
        if k is None:
            continue
        c = forms[k][0]
        e, f = errs(fn[k]), num(F(fn[k]))
        est[f"{name}_sel"] = dict(E=e, f=f, expr=str(forms[k][1].expr(forms[k][2])), found=c.expr, p=int(c.n_constants), src=list(c.sources), t=triple(tests[k]))
        for g in GATES:
            est[f"{name}_{g}"] = dict(E=e, f=f, rep=True) if ok[g][k] else cf_rec
    for name, idx in sets.items():
        for g in GATES:
            keep = [k for k in idx if ok[g][k]]
            est[f"G{name}_{g}"] = (average(keep) | dict(rep=True)) if keep else (cf_rec | dict(k=0))
    est["A5"] = average(sets["5"])
    My, M = ctrl.M(y), ctrl.M
    for name in RIVAL_NAMES:
        r = rival(name, X, My, M, n)
        D = r.cols(X)
        tt = tester(y - D @ r.beta, D)
        e, f = errs(r), num(F(r))
        est[name] = dict(E=e, f=f, label=r.label, p=r.p, t=triple(tt))
        for g in GATES:
            est[f"{name}_{g}"] = dict(E=e, f=f, rep=True) if passes(tt, g) else cf_rec
    sj = spline_j(X, y, fit.first_step, ctrl, crit)
    out = dict(est=est, tuning=[J, q], n_forms=len(forms), n_candidates=len(fit.candidates), reported=bool(fit.reported), check=dict(J=float(sj.J), df=int(sj.df), p=float(sj.p)),
               passing={g: int(sum(ok[g])) for g in GATES}, lof_df={g: int(tests[0][g][1]) for g in GATES})
    if not boot:
        return out
    ci: dict = {}
    # the bootstrap of the procedure
    try:
        dr = reselection_draws(fit, X, y, Z, F, reps=SET["reps"], seed=sd["boot"], cluster=cl)
        lo, hi = dr.interval(LEVEL)
        ci["F"] = dict(lo=num(lo), hi=num(hi), other=float(np.mean(dr.picks > 0)))
    except Exception as ex:
        ci["F"] = dict(error=str(ex)[:200])
    # the delta method for the two fixed forms
    basis = fit.first_step.basis(T)
    for name, expr in (("wl", WL), ("quad", QUAD)):
        form = parametrize(expr, 1)
        g = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=400)
        th = np.asarray(g.theta, dtype=float)
        V = formula_tests(form, th, X, y, ctrl, crit, basis, BOUND).theta_cov
        lo, hi = delta_interval(form, th, V, F)
        ci[f"{name}_delta"] = dict(lo=num(lo), hi=num(hi))
    # the pairs bootstrap
    AV = ("5", "L5")  # the averages with intervals: of the five best, of the five best listed; gate u2
    okS = {a: [k for k in sets[a] if ok["u2"][k]] for a in AV}
    U = sorted({k for a in AV for k in sets[a]})
    names = [*BOOT_RIVALS, "cf_u2"] + [f"{h}{a}_u2" for a in AV for h in ("W", "B", "Bu")]
    m = len(F(fit.first_step))
    draws = {k: np.full((SET["reps"], m), np.nan) for k in names}
    fell = {f"B{a}_u2": 0 for a in AV}
    rng, draw = np.random.default_rng(sd["pairs"]), resample_labelled(cl, n)
    basis_u2 = cfu.basis
    for b in range(SET["reps"]):
        idx, clb = draw(rng)
        try:
            Xb, yb, Zb = X[idx], y[idx], Z[idx]
            ctb = pcf.control(Xb, multi_criterion(Zb))
            Myb, Mb = ctb.M(yb), ctb.M
            for name in BOOT_RIVALS:
                try:
                    draws[name][b] = F(rival(name, Xb, Myb, Mb, n))
                except Exception:
                    pass
            spl = F(DEV.cf_fixed(Xb, yb, Zb, Ju, q))
            draws["cf_u2"][b] = spl
            tb = Tester(ctb, P39.criterion(Zb, clb), {"u2": basis_u2(np.log(Xb))})
            fb = {}
            for k in U:
                _, form, th = forms[k]
                try:
                    g = pcf.fit_pcf(form, Xb, yb, ctb, [th], bound=BOUND, max_nfev=MAX_NFEV)
                    if np.isfinite(g.bic):
                        thb = np.asarray(g.theta, dtype=float)
                        fb[k] = (float(g.bic), form, thb, passes(form_tests(tb, form, thb, Xb, yb, BOUND), "u2"))
                except Exception:
                    pass
            spl_cv = []

            def cv_spline():
                if not spl_cv:
                    spl_cv.append(F(DEV.cf_fixed(Xb, yb, Zb, J, q)))
                return spl_cv[0]

            def avg(ks):
                w = D40.weights([fb[k][0] for k in ks])
                return F(D40.Average([(wi, fb[k][1], fb[k][2]) for wi, k in zip(w, ks)]))

            for a in AV:
                # W: the gate of the sample held
                if not okS[a]:
                    draws[f"W{a}_u2"][b] = spl
                else:
                    ks = [k for k in okS[a] if k in fb]
                    if ks:
                        draws[f"W{a}_u2"][b] = avg(ks)
                # B, Bu: the gate repeated in the resample; if no candidate passes, the spline of the resample
                # (B: with the tuning of cross-validation, as the estimator; Bu: with less smoothing)
                ks = [k for k in sets[a] if k in fb and fb[k][3]]
                if ks:
                    draws[f"B{a}_u2"][b] = draws[f"Bu{a}_u2"][b] = avg(ks)
                else:
                    draws[f"B{a}_u2"][b], draws[f"Bu{a}_u2"][b] = cv_spline(), spl
                    fell[f"B{a}_u2"] += 1
        except Exception:
            continue
    for k in names:
        lo, hi = D40.interval(draws[k], LEVEL)
        ci[k] = dict(lo=num(lo), hi=num(hi), defined=int(np.all(np.isfinite(draws[k]), axis=1).sum())) | ({"fell": fell[k] / SET["reps"]} if k in fell else {})
    out["ci"] = ci
    return out


# ------------------------------------------------------------------ candidates and one replication


def first_and_library(X, y, Z, cl, ws: int) -> dict:
    with np.errstate(all="ignore"):
        cf = B.fit_control_function(X, y, P39.criterion(Z, cl), seed=ws)
        target = cf(X)
        lib = list(dict.fromkeys(C.canon(r["expr"]) for r in P26.library(1, X, target, ws)))
    return dict(library=lib, target=target)


def searches(X, target, seeds: list[int], cfile: Path | None) -> tuple[list[list[str]], list[float]]:
    done = {}
    if cfile is not None and cfile.exists():
        done = {r["name"]: r for r in P26.read(cfile) if "error" not in r and r.get("niterations") == SET["niterations"] and r.get("n") == len(target)}
    for g, s in zip(P26.SRC_C, seeds):
        if g not in done:
            t = time.time()
            rec = dict(name=g, random_state=int(s), niterations=SET["niterations"], n=len(target))
            rec.update(C.search_front(X, target, P26.MAXSIZE, SET["niterations"], random_state=int(s)))
            rec["secs"] = time.time() - t
            if cfile is not None:
                cfile.parent.mkdir(parents=True, exist_ok=True)
                with cfile.open("a") as f:
                    f.write(json.dumps(rec) + "\n")
            done[g] = rec
    return [done[g]["exprs"] for g in P26.SRC_C], [done[g]["secs"] for g in P26.SRC_C]


def mc_task(u: dict, settings: dict) -> dict:
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        s, tr, va, r = u["sample"], u["truth"], u["variant"], u["r"]
        c = calibration(s, tr, va)
        X, y, Zi = c["cal"].draw(np.random.default_rng(seed(s, tr, va, r, "draw")))
        cl, f0 = c["cl"], c["f0"]
        gamma_hat = None
        if c["W"] is not None:
            y, gamma_hat = partial_out(X, y, Zi, c["W"])
        F, errs = make_functional(c["q"], c["inn"]), make_errors(f0, X)
        ws = seed(s, tr, va, r, "work")
        sd = dict(boot=seed(s, tr, va, r, "boot"), pairs=seed(s, tr, va, r, "pairs"))
        base = first_and_library(X, y, Zi, cl, ws)
        out.update(n=len(y), truth_f=num(F(f0)), share_outside=float(np.mean((y < 0) | (y > 1))), x_range=num([X.min(), X.max()]), x_distinct=int(len(np.unique(X))),
                   first_stage_F=P39.first_stage_F(X, Zi[:, :1], cl), gamma_hat=None if gamma_hat is None else num(gamma_hat), settings=dict(SET), arms={}, secs={})
        t = time.time()
        with np.errstate(all="ignore"):
            fit = fit_formula(X, y, Zi, seed=ws, fronts=[], library=base["library"], cluster=cl)
            out["arms"]["ns"] = estimators(X, y, Zi, cl, fit, F, errs, sd, bool(u["boot"]))
        out["secs"]["ns"] = time.time() - t
        if u["search"]:
            t = time.time()
            fronts, ss = searches(X, base["target"], [seed(s, tr, va, r, g) for g in P26.SRC_C], None)
            out["secs"]["searches"] = ss
            with np.errstate(all="ignore"):
                fit = fit_formula(X, y, Zi, seed=ws, fronts=fronts, library=base["library"], cluster=cl)
                out["arms"]["s"] = estimators(X, y, Zi, cl, fit, F, errs, sd, True) | dict(fronts=fronts)
            out["secs"]["s"] = time.time() - t
        out["secs"]["total"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def app_task(u: dict, settings: dict) -> dict:
    SET.update(settings)
    P39.SET.update(niterations=SET["niterations"], reps=SET["reps"], spline_reps=SET["spline_reps"])
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        s, ux, cov = u["sample"], u["units"], u["cov"]
        d, X, y, Z, cl, W = sample_arrays(s)
        factor = {"median": 1.0, "file": d["scale"], "mean": 1.0 / float(d["x"].mean()), "file10": d["scale"] / 10.0}[ux]
        X = X * factor
        Zi = instruments(Z, W if cov else None)
        gamma_hat = None
        if cov:
            y, gamma_hat = partial_out(X, y, Zi, W)
        q = np.quantile(d["x"], P39.QUARTILES)[:, None] * factor
        inn = np.exp(np.linspace(*np.quantile(np.log(d["x"]), [0.05, 0.95]), N_INTERIOR))[:, None] * factor
        F = make_functional(q, inn)
        name = f"{s}_{ux}{'_cov' if cov else ''}"
        ws = seed(s, ux, cov, "work")
        sd = dict(work=ws, boot=seed(s, ux, cov, "boot"), spline=seed(s, ux, cov, "spline"), pairs=seed(s, ux, cov, "pairs"))
        base = first_and_library(X, y, Zi, cl, ws)
        fronts, ss = searches(X, base["target"], [seed(s, ux, cov, g) for g in P26.SRC_C], out_dir(u["trial"]) / "app_cache" / f"{name}.jsonl")
        cand = dict(library=base["library"], fronts=fronts)
        rec39, _ = P39.procedure(X, y, Zi, cl, cand, q, sd, True)
        nothing = lambda g: dict(error=None, elast_rms=None)  # noqa: E731  (no truth)
        out.update(n=len(y), factor=factor, points=num(q), gamma_hat=None if gamma_hat is None else num(gamma_hat), search_secs=ss, phase39=rec39, arms={}, settings=dict(SET))
        with np.errstate(all="ignore"):
            for arm, fr in (("s", fronts), ("ns", [])):
                fit = fit_formula(X, y, Zi, seed=ws, fronts=fr, library=base["library"], cluster=cl)
                out["arms"][arm] = estimators(X, y, Zi, cl, fit, F, nothing, sd, True)
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


# ------------------------------------------------------------------ units, the runner


def out_dir(trial: bool) -> Path:
    return OUT / "trial" if trial else OUT


def mc_units() -> list[dict]:
    return [dict(kind="mc", sample=s, truth=t, variant=v, r=r, search=r < R_S and v == "base", boot=r < R_BOOT, trial=False) for r in range(R_NS) for s, t, v in CELLS]


def app_units(trial: bool = False) -> list[dict]:
    return ([dict(kind="app", sample=s, units=ux, cov=False, trial=trial) for s in SAMPLES for ux in UNITS_X]
            + [dict(kind="app", sample=s, units="median", cov=True, trial=trial) for s in SAMPLES])


def key(u: dict) -> tuple:
    return (u["sample"], u["truth"], u["variant"], u["r"]) if u["kind"] == "mc" else (u["sample"], u["units"], u["cov"])


FILE = {"mc": "mc.jsonl", "app": "app.jsonl"}


def run(units: list[dict], workers: int, trial: bool) -> int:
    od = out_dir(trial)
    od.mkdir(parents=True, exist_ok=True)
    done = {(r["kind"], key(r)) for f in FILE.values() for r in P26.read(od / f) if "error" not in r}
    todo = [u for u in units if (u["kind"], key(u)) not in done]
    total, n_done, n_fail, retries, pending, t0, crashed = len(todo), 0, 0, {}, {}, time.time(), False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} units to do ({len(units) - total} done), {workers} workers, settings {SET}", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(mc_task if u["kind"] == "mc" else app_task, u, dict(SET))] = u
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
                secs = r["secs"]["total"] if u["kind"] == "mc" else r["secs"]
                print(f"[{n_done}/{total}] {label} {secs:.0f}s  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 60:.0f} min left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


def count() -> None:
    us = mc_units()
    print(f"cells {len(CELLS)}; replications {len(us)} (per cell {R_NS}: with intervals {R_BOOT}, with searches {R_S} in the base cells); searches {3 * sum(u['search'] for u in us)}; "
          f"units of the application {len(app_units())}")
    s = [seed(u["sample"], u["truth"], u["variant"], u["r"], p) for u in us for p in WIDE]
    s += [seed(u["sample"], u["truth"], u["variant"], u["r"], g) for u in us if u["search"] for g in P26.SRC_C]
    w = [seed(u["sample"], u["truth"], u["variant"], u["r"], "work") for u in us]
    print(f"seeds of the draws, the bootstraps and the searches {len(s)}, distinct {len(set(s)) == len(s)}; work seeds (four bytes: folds and starts) {len(w)}, repeated {len(w) - len(set(w))}")
    if len(set(s)) != len(s):
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    print(f"SPECIFIED = {SPECIFIED}; DELIVERABLE = {DELIVERABLE}; INTERVAL = {INTERVAL}")


def calib() -> None:
    """The calibration of every cell -> phase41/trial/calibration.md (fits the truths on the samples; draws one sample per cell
    with a trial seed to report the shares outside [0, 1])."""
    L = ["# Phase 41 (draft): the calibration of the cells", "",
         "Written by `experiments/phase41.py --part calib`. sd in units of the share. snr = sd(f0) / sd(g + e); snr_e = sd(f0) / sd(e). "
         "'outside': the fraction of simulated shares below 0 or above 1 in one draw (a trial seed).", "",
         "| sample | truth | variant | n | K | first-stage R2 | first-stage F | sd f0 | sd g | sd e | snr | snr_e | outside | x range of a draw | truth |", "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|"]
    for s, t, v in CELLS:
        c = calibration(s, t, v)
        i = c["cal"].info
        X, y, _ = c["cal"].draw(np.random.default_rng(seed(s, t, v, TRIAL_FROM, "draw")))
        L.append(f"| {s} | {t} | {v} | {i['n']} | {i['K']} | {i['first_stage_r2']:.3f} | {i['first_stage_F']:.1f} | {i['sd_f0']:.4f} | {i['sd_g']:.4f} | {i['sd_e']:.4f} | "
                 f"{i['snr']:.3f} | {i['snr_e']:.3f} | {np.mean((y < 0) | (y > 1)):.4f} | {X.min():.3f} to {X.max():.3f} | `{i['truth']}`{'' if i['gamma'] is None else f'; gamma {i['gamma'][0]:.4f}'} |")
    od = out_dir(True)
    od.mkdir(parents=True, exist_ok=True)
    (od / "calibration.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


# ------------------------------------------------------------------ the report (records only)

SHOW = ("cf", "cf_u2", "F_cv", "F_u2", "G5_u2", "GL5_u2", "G10_u2", "A5", "wl", "quad", "pl", "fp", "sw")
CI_OF = {"F_cv": "F", "wl": "wl", "quad": "quad", "pl": "pl", "fp": "fp", "cf_u2": "cf_u2", "G5_u2": "B5_u2", "GL5_u2": "BL5_u2"}
MORE_CI = ("W5_u2", "Bu5_u2", "WL5_u2", "wl_delta", "quad_delta")  # intervals shown beside those of CI_OF


def report(trial: bool) -> None:
    od = out_dir(trial)
    R = [r for r in P26.read(od / FILE["mc"]) if "error" not in r]
    med = lambda v: "-" if not len(v) else f"{np.median(v):.3f}"  # noqa: E731
    L = ["# Phase 41: the Monte Carlo calibrated to the Engel samples", "", f"Written by `experiments/phase41.py --part report` from {len(R)} replications"
         + (" of the TRIAL (replication numbers outside the design; a test of the code)." if trial else "."), ""]
    for arm in ("ns", "s"):
        cells = sorted({(r["sample"], r["truth"], r["variant"]) for r in R if arm in r["arms"]})
        if not cells:
            continue
        L += [f"## Arm {arm}: median function error | median elasticity error | reported | coverage of the elasticity at the median (intervals) | median length", ""]
        for cell in cells:
            rs = [r for r in R if (r["sample"], r["truth"], r["variant"]) == cell and arm in r["arms"]]
            L += [f"### {' '.join(cell)} ({len(rs)} replications)", "", "| estimator | function | elasticity | reported | coverage | length |", "|---|---:|---:|---:|---:|---:|"]
            for name in (*SHOW, *MORE_CI):
                ci_name = CI_OF.get(name, name if name in MORE_CI else None)
                es = [r["arms"][arm]["est"][name] for r in rs if name in r["arms"][arm]["est"]]
                if not es and name not in MORE_CI:
                    continue
                fe, ee = [e["E"]["error"] for e in es if e["E"]["error"] is not None], [e["E"]["elast_rms"] for e in es if e["E"]["elast_rms"] is not None]
                rep = [e.get("rep") for e in es if e.get("rep") is not None]
                hits, lens = [], []
                if ci_name:
                    for r in rs:
                        ci = r["arms"][arm].get("ci", {}).get(ci_name)
                        if ci and "lo" in ci:
                            j = 4  # the elasticity at the median point: (3 shares, 3 elasticities, the mean elasticity)
                            lo, hi, tr = ci["lo"][j], ci["hi"][j], r["truth_f"][j]
                            if lo is not None and hi is not None:
                                hits.append(lo <= tr <= hi)
                                lens.append(hi - lo)
                L.append(f"| {name if es else 'interval ' + name} | {med(fe)} | {med(ee)} | {'-' if not rep else f'{np.mean(rep):.2f}'} | {'-' if not hits else f'{np.mean(hits):.2f} ({len(hits)})'} | {med(lens)} |")
            t5 = [np.mean([r["arms"][arm]["est"][k]["t"][g][2] < 0.05 for r in rs if k in r["arms"][arm]["est"]]) for k in ("F_sel", "wl", "quad") for g in ("cv", "u2", "J")]
            L += ["", "Rejection at 5% (cv, u2, J): selected formula " + ", ".join(f"{x:.2f}" for x in t5[:3]) + "; wl " + ", ".join(f"{x:.2f}" for x in t5[3:6])
                  + "; quad " + ", ".join(f"{x:.2f}" for x in t5[6:]) + f"; check {np.mean([r['arms'][arm]['check']['p'] < 0.05 for r in rs]):.2f}; "
                  f"lack of fit against cv without degrees of freedom {np.mean([r['arms'][arm]['lof_df']['cv'] == 0 for r in rs]):.2f}", ""]
    A = [r for r in P26.read(od / FILE["app"]) if "error" not in r]
    if A:
        L += ["## The application again", "", "| sample | units | cov | verdict (Phase 39 rule) | selected | elasticity at the median: formula [bootstrap] | wl [delta] [pairs] | quad [pairs] | G5_u2 [B5_u2] | cf_u2 [interval] |", "|---|---|---|---|---|---|---|---|---|---|"]
        iv = lambda c, j: "-" if not c or "lo" not in c or c["lo"][j] is None else f"[{c['lo'][j]:.3f}, {c['hi'][j]:.3f}]"  # noqa: E731
        for r in A:
            a, j = r["arms"]["s"], 4
            e, ci = a["est"], a["ci"]
            L.append(f"| {r['sample']} | {r['units']} | {r['cov']} | {r['phase39']['verdict']} | `{r['phase39']['selected']['expr'][:50]}` | {e['F_sel']['f'][j]:.3f} {iv(ci.get('F'), j)} | "
                     f"{e['wl']['f'][j]:.3f} {iv(ci.get('wl_delta'), j)} {iv(ci.get('wl'), j)} | {e['quad']['f'][j]:.3f} {iv(ci.get('quad'), j)} | {e['G5_u2']['f'][j]:.3f} {iv(ci.get('B5_u2'), j)} | {e['cf_u2']['f'][j]:.3f} {iv(ci.get('cf_u2'), j)} |")
        L.append("")
    (od / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("count", "calib", "trial", "run", "app", "report"), required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--cell", default="E95:wl:base")
    ap.add_argument("--reps-ns", type=int, default=3)
    ap.add_argument("--reps-s", type=int, default=0)
    ap.add_argument("--no-boot", action="store_true")
    ap.add_argument("--app", default="", help="trial only: a unit of the application on the development sample, e.g. GAS:file (GAS only; no covariate)")
    ap.add_argument("--fast", action="store_true", help="trial only: searches of 2 iterations, 19 resamples")
    ap.add_argument("--trial", action="store_true", help="report: the trial records")
    a = ap.parse_args()
    if a.part == "count":
        count()
    elif a.part == "calib":
        calib()
    elif a.part == "report":
        report(a.trial)
    elif a.part == "trial":
        if a.fast:
            SET.update(niterations=2, reps=19, spline_reps=19)
        s, t, v = a.cell.split(":")
        if a.app:
            gs, ux = a.app.split(":")
            if gs != "GAS":
                raise SystemExit("the trial of the application runs on the development sample GAS only")
            us = [dict(kind="app", sample=gs, units=ux, cov=False, trial=True)]
        else:
            us = [dict(kind="mc", sample=s, truth=t, variant=v, r=TRIAL_FROM + k, search=k < a.reps_s, boot=not a.no_boot, trial=True) for k in range(max(a.reps_ns, a.reps_s))]
        code = run(us, a.workers, True)
        report(True)
        sys.exit(code)
    else:
        if not SPECIFIED:
            raise SystemExit("SPECIFIED is False: nothing of the design is run.")
        sys.exit(run(mc_units() if a.part == "run" else app_units(), a.workers, False))
