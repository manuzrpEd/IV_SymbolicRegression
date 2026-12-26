"""Phase 42 (the specification: committed with SPECIFIED = True before any replication of the design): the procedure of
Phase 41, unchanged, with two regressors on fresh ground: a Monte Carlo calibrated to the Mexican household survey, the
procedure on that survey, and the three Engel samples again with 999 resamples.

    python experiments/phase42.py --part count                                   # the cells, the units, the seeds; fits nothing
    python experiments/phase42.py --part calib                                   # fits the truths -> phase42/calibration.json, phase42/trial/calibration.md
    python experiments/phase42.py --part trial --cell translog:2000:base --reps 2 [--reps-s 1] [--fast] [--no-boot]
    python experiments/phase42.py --part trial --sens jv7 | --b399 | --app enigh:food_home:3000 | --app engel:GAS
    python experiments/phase42.py --part timing --share food_home                # seconds of one resample on the whole survey; records nothing
    python experiments/phase42.py --part run --workers 3                         # -> phase42/mc.jsonl, sens.jsonl, b399.jsonl
    python experiments/phase42.py --part app --workers 3                         # -> phase42/app.jsonl
    python experiments/phase42.py --part report [--trial]                        # -> phase42/report.md (records only)

STATUS. The specification. When it was committed nothing of the design had been run: only the trials (`phase42/trial/`),
which use replication numbers from 900000, not in the design, a random subsample of 3,000 households of the survey for
the application, and the development sample GAS for the Engel part.

THE PROCEDURE is that of Phase 41 and is not changed: D = G5_u2 (among the five distinct candidates with the smallest BIC,
those that pass at 5% the lack of fit against the richer basis u2 and the J test, averaged with BIC weights; the
control-function spline of cross-validation if none passes) and its interval I = B5_u2 (the average computed again in every
resample, the two tests repeated, the spline of the resample with the tuning of the sample when none passes). The code
below repeats `phase41.estimators` line for line for D and I, with two additions that the frozen function does not have:
regressors that are exogenous (`exogenous`, as `symiv.formula_cf.fit_formula` takes them: no control spline for them) and
functionals of two regressors. `--part count` checks on a sample with one regressor that D and I of this file equal those
of `phase41.estimators` (same seeds, same resamples).
One difference of means, not of procedure: the searches of arm s are run serially with PySR's `deterministic=True`, so a
front can be reproduced from its seed (measured: the same front twice in one process and in two processes; about 20 s a
search after the first, against 36 s multithreaded). The class, the operators, the sizes and the iterations are those of
Phase 41. Arm ns (no search) is recorded everywhere, as in Phase 41.

A. THE MONTE CARLO. The survey: ENIGH 2022 as `phase28_enigh2.sample` (32,007 households, 9,003 sampling units): the
budget share of food at home as a function of x0, per-capita expenditure (endogenous; instrument: per-capita wages), and x1,
household size (exogenous, 2 to 12, its own instrument). What the data allow and what they do not: ONE endogenous
regressor with a continuous instrument, and a second regressor that is exogenous and discrete. There is no second
endogenous regressor and no third continuous regressor in the survey as used (the age of the head, 25 to 55 in years, would
be a third discrete exogenous one; not used).
A simulated sample of size n: n households drawn without replacement keep their instruments, their household size and
their first-stage fitted value m of log x0 (first stage of the whole survey); the first-stage residual v and the error e of
the truth are drawn jointly, with replacement, from the 32,007 pairs; x0* = exp(m + v*), y* = f0(x0*, x1) + g(v*) + e*, g
the control function estimated with the truth on the survey (the four columns of the procedure). Rows are independent by
construction (the estimators are not clustered in the Monte Carlo) and v* is independent of the instruments.
Variants: base; endo: g multiplied by ENDO = 3 (the endogeneity of the survey is small: `calibration.md`); cfout: g
replaced by a function that the four columns cannot represent, sd(3 g) * sin(3 v / sd(v)) standardised (the control-function
condition holds, the control spline of the procedure is misspecified); cfout1: the same function with the sd of g of
the survey itself (one cell; no trial of it was run).
Truths f0 (fixed by `phase42/calibration.json`, written by `--part calib` from the whole survey with the control columns;
"listed": the form is a template or a library form):
  addlog    a + b log x0 + c log x1                           Working-Leser with a size shift          listed (template)
  translog  the quadratic in the two logs with the product                                              listed (template)
  quaids    a + b log x0 + c (log x0)^2 + d log x1            the quadratic Engel curve of Banks, Blundell and Lewbel
                                                              (1997) at fixed prices, with a size shift  listed (the library
                                                              holds the form: `calibration.md`; the abstract of the paper
                                                              confirms shares quadratic in log expenditure, the equation
                                                              with its price terms was not read for this draft)
  pli3      the polynomial of total degree 3 in the two logs  the family of the rival pli               not listed
  rbf       a + b log x0 + c log x1 + nine Gaussian bumps     smooth, with interactions, in no competitor's family
  lib       the library form with the smallest BIC on the survey                                         listed (library)
  sr        the formula that the searches of Phase 36 found on the survey and BIC ranked first, estimated again: in the
            class of the searches, on no list; a fit to the data, not a draw from the grammar
There is no CES truth: with one endogenous regressor and a discrete exogenous one a CES aggregate of the two has no
reading as a demand form. What the survey says about these truths (`calibration.md`): the signal is small (sd of f0 0.11
against 0.14 of the error) and every truth is close to the additive form in logs, so that at n = 2,000 a simulated sample
can hardly tell the truths apart; the larger samples are in the design for that reason.
Cells: the seven truths at n = 2,000 (base); translog, pli3, rbf and sr at n = 8,000 (base); translog and rbf at n = 2,000
in the variants endo and cfout; translog at n = 2,000 in the variant cfout1; translog, rbf and sr at n = 32,000 (base;
estimates only, no interval): 19 cells. The bed is taken as the survey gives it: the curvature of the truths is not scaled
up, and at n = 2,000 the fitted truths are near the additive form in logs.
The searches (arm s, beside arm ns) are run in the first 40 replications of the base cells at n = 2,000 and of the cell sr
at n = 8,000; nowhere at n = 32,000.

Estimators, on the same samples (all with the control columns of the procedure unless said):
  D (G5_u2), also G3_u2, G10_u2 and D at the levels 1% and 10%; F_u2 (the first-ranked formula if it passes, else the
  spline); cf (the spline of cross-validation, the first step); cf_u2 (two steps up the grid); cf_big (the spline with the
  tuning chosen by cross-validation over a larger grid that grows with n: J up to the cube root of n, at most 16, products
  up to order 3); T (the BIC choice among the textbook templates alone); addlog, translog (fixed forms); pl (additive
  polynomial in logs, degree 1 to 4 by BIC), pli (polynomial in the logs WITH all products, total degree 1 to 3 by BIC), fp,
  sw (as Phase 40); lasso (post-lasso: LARS lasso with the BIC over the tensor dictionary log^a x0 log^b x1, a, b <= 4, then
  least squares on the support); ols_addlog, ols_translog (no control columns); iv_addlog, iv_translog (2SLS with the
  instrument functions of the procedure: moments only, no control-function condition); npiv (the tensor sieve 2SLS of
  `symiv.baselines.multi.fit_sieve_tensor`, cross-validated: moments only).
Intervals (95%; percentile intervals from the same 99 resamples of the rows, in which the first stage and the control
columns are computed again):
  I = B5_u2; W5_u2 (the tests of the sample held); Bu5_u2 (the spline u2 in the resamples where none passes); Bc5_u2 (the
  spline with its tuning chosen again by cross-validation in the resample); Bs5_u2 (the spline with the tuning that five
  fold seeds choose most often); `fell`: the share of resamples in which no form passed;
  cf_held (the spline, tuning of the sample), cf_rep (the spline, tuning chosen again in every resample), cf_u2, cf_big
  (tuning of the sample); T, pl, pli, lasso (the choice repeated in every resample); addlog, translog (pairs);
  ols_*, iv_* (delta method, heteroskedasticity-robust; clustered in the application).
  The intervals are computed in the first R_BOOT replications of a cell; those that choose the tuning again in every
  resample (cf_rep, Bc5_u2, Bs5_u2), which cost as much as all the others together, in the first R_TUNE of them. fp, sw and
  npiv are point estimates only.
Outcomes: the function error RMS(f_hat - f0) / sd(f0) over the rows; the root mean square over the interior rows (both
regressors between their 5th and 95th percentiles) of the error of the expenditure elasticity 1 + (dw/dlog x0)/w and of
the size effect dw/dlog x1; the functional of 13 numbers at points of the survey (0-2 the share at the median household
and at the quartiles of x0; 3-5 the elasticity at the quartiles of x0, size at its median; 6-7 the elasticity at the
quartiles of size; 8-10 the size effect at the median household and at the quartiles of size; 11-12 the mean elasticity and
the mean size effect over 50 interior households) with its truth; the tests; the check.
Blocks: SENS (one cell, no intervals): the number of forms tested (3, 5, 10), the level (1, 5, 10%), the offset of the
richer basis (1, 2, 3 steps), in every replication of the cell; the columns of the control spline (3 and 6 in place of 4)
and five starts in place of one, on the same samples. B399: the intervals of D with 399 resamples on the same samples as
the first replications of one cell.

B. THE APPLICATIONS. (i) The eight shares of the survey, all households, resamples of whole sampling units: D and I
with the searches (deterministic, seeds recorded), every rival and interval above with 999 resamples for food at home
and 399 for the other seven shares, the check, the shape
of D (share within [0, 1], elasticity range over the interior); D without the searches as an estimate, with no interval. (ii) The three Engel samples of Phase 41 in median units, with the fronts of
Phase 41 (read, not changed; D is then the D of Phase 41, checked), and 999 resamples for every interval.

EXPECTATIONS: see EXPECTATIONS below (a constant of this file, printed by `--part count`), scored by `phase42_expect.py`.
Numbers and times: see BUDGET.
Seeds: SHA-256 of `phase42|...|purpose`, as Phase 41.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase41 as P41  # noqa: E402  (first: through phase39 it sets the thread variables; imported, not changed)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import Counter  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from itertools import product  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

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
from symiv.metrics_multi import log_gradient  # noqa: E402
from symiv.procedure import TEMPLATE  # noqa: E402

P39, D40 = P41.P39, P41.D40
P26, SCI, C = P39.P26, P39.SCI, P39.C

SPECIFIED = True  # the commit that sets this to True is the specification
DELIVERABLE, INTERVAL = P41.DELIVERABLE, P41.INTERVAL  # "G5_u2", "B5_u2": not changed

OUT = Path(__file__).parent / "phase42"
TAG = "phase42"
SHARE = "food_home"  # the outcome of the Monte Carlo
EXO = (1,)  # household size
TRUTHS = ("addlog", "translog", "quaids", "pli3", "rbf", "lib", "sr")
LISTED = ("addlog", "translog", "quaids", "lib")  # the form is a template or a library form (`calibration.md`)
SR_EXPR = "1/(x1**0.455101321757145*(x0 + (x0 + x1 - 0.875283941374923)**(-0.337490168780027)))"  # phase36/enigh/runs.jsonl, food_home, full
ENDO, OMEGA = 3.0, 3.0
CELLS = ([(t, 2000, "base") for t in TRUTHS] + [(t, 8000, "base") for t in ("translog", "pli3", "rbf", "sr")]
         + [(t, 2000, v) for v in ("endo", "cfout") for t in ("translog", "rbf")] + [("translog", 2000, "cfout1")] + [(t, 32000, "base") for t in ("translog", "rbf", "sr")])
R_NS = {2000: 250, 8000: 120, 32000: 60}  # replications per cell
R_BOOT = {("base", 2000): 200, ("base", 8000): 60, ("endo", 2000): 100, ("cfout", 2000): 100, ("cfout1", 2000): 100, ("base", 32000): 0}  # with intervals (the first of the cell)
R_TUNE = {2000: 60, 8000: 30, 32000: 0}  # with the tuning of the spline chosen again in every resample (the first of the cell)
R_S = {2000: 40, 8000: 0, 32000: 0}  # with the searches (base cells)
SENS_CELL, R_SENS, SENS = ("sr", 2000, "base"), 100, ("jv4", "jv7", "starts5")
B399_CELL, R_399 = ("translog", 2000, "base"), 60
SET = dict(niterations=P26.NITERATIONS, reps=99)
APP_REPS, APP_REPS_OTHER = 999, 399  # food at home and the Engel samples; the other seven shares
R_SX = {("sr", 8000, "base"): 40}  # with the searches, beside R_S
GATES = ("cv", "u2")
LEVEL, H, N_INN = 0.95, 1e-3, 50
SIZE_Q = (0.25, 0.9)  # the points of household size beside its median (the 75th percentile is the median, 4)
TRIAL_FROM = 900000
ENGEL = P41.SAMPLES
WIDE = ("draw", "boot", "pairs")
BIG_J, BIG_Q = (1, 4, 6, 8, 10, 12, 16), (0, 1, 2, 3)
LASSO_DEG = 4

BUDGET = """Numbers. Replications per cell: 250 at n = 2,000, 120 at n = 8,000, 60 at n = 32,000. With intervals (99 resamples), the
first 200 of a base cell at n = 2,000 (a coverage rate near 95% then has a standard error of 1.5 points; the seven truths
pooled 0.6), the first 100 of a cell endo, cfout or cfout1, the first 60 at n = 8,000, none at n = 32,000; with the tuning chosen
again in every resample, the first 60 (n = 2,000) and 30 (n = 8,000); with the searches, the first 40 of a base cell at
n = 2,000 and of the cell sr at n = 8,000. SENS: 100 replications x 3 variants; B399: 60 replications. The applications:
999 resamples for food at home and the Engel samples, 399 for the other seven shares.
Times, measured in the trials on this machine with three workers (seconds of one worker, `trial/trial.log`): a replication
at n = 2,000 without intervals 35-40 (30 of them the first pass over the 245 library forms), with intervals about 115, with
the tuning chosen again 125-170, with the searches and both arms 200-260 after the first compilation; at n = 8,000 about 250
with intervals and 330-350 with the tuning chosen again; at n = 32,000 110-125 without intervals; a sensitivity unit 30-60; a
unit with 399 resamples 70. On the whole survey one resample costs 10-12 (`trial/timing.log`), so a share with 999
resamples takes about 3 hours of one worker and one with 399 about 1.2. The searches at n = 8,000 were not timed (taken
as 250 a replication). Sum: the Monte Carlo about 123 worker-hours, the applications about 13; with three workers about 45
hours of wall time if the three run at the speed of the trials (the trials ran three at a time beside the
other work of the machine)."""

EXPECTATIONS = """EXPECTATIONS (fixed by this commit). Written from the trials alone (replication numbers
from 900000, 3 to 15 per cell and one to three with intervals: `trial/`), so several rest on very few replications; the
bands are narrow on purpose and losses are predicted where the trials show them. "Error": the median over the replications
of a cell of the function error; "ratio": the error of D over that of the rival; arm ns and n = 2,000 (base) unless said;
pli: the polynomial in the two logs with products, degree by BIC; I: the interval of D for the elasticity at the median
household unless said. Scored by `phase42_expect.py`.
Resting on fewer than ten trial replications of the quantity predicted: E1 at n = 8,000, E2, E4 for lib, E6 at n = 8,000,
E8-E11 and E16 (one to six replications with intervals a truth; none under addlog, quaids and lib), E12, E13, E14 (three
replications with searches, under sr at n = 2,000 only), E15 for the control columns and the starts, E17 (three a truth),
A1-A5 (one subsample of 3,000 households; nothing on the Engel samples with 999 resamples). E18 and the part of E14 at
n = 8,000 rest on no trial at all.
  E1  Size of the tests: the true textbook form (addlog under addlog; translog under translog at n = 2,000 and 8,000) is
      rejected at 5% by the lack-of-fit test against u2 in 2-8% of the replications and by the J test in 2-8%.
  E2  A predicted LOSS where the simplest forms are true: under addlog D is closer than pli in at most 40% of the
      replications and the ratio is 1.05-1.35; under quaids at most 45% and 1.00-1.15.
  E3  A tie with pli under translog and rbf: D closer in 40-62%, ratio 0.94-1.06 (both). Under pli3 (the family of pli):
      D closer in at least 50%, ratio 0.92-1.04.
  E4  A gain under lib and sr: D closer than pli in at least 58%, ratio at most 0.97 (both).
  E5  Against the splines: pooled over the seven truths D is closer than the spline of cross-validation (cf) in at least
      55%; the ratio to cf is at most 1.00 in at least 5 truths of 7, and the ratio to the spline of the larger grid (cf_big)
      in at least 6 of 7.
  E6  A predicted LOSS against the true form fitted directly: under translog D is closer than the fixed translog in less
      than 45% at n = 2,000 and at n = 8,000.
  E7  Least squares and 2SLS: the error of OLS translog is at least 2.5 times that of D under every truth; that of 2SLS
      translog at least 1.1 times in at least 5 truths of 7.
  E8  Coverage of I under the listed truths (addlog, translog, quaids, lib): 91-98% for the elasticity and for the size
      effect, each truth.
  E9  A predicted SHORTFALL on no list: under each of sr, pli3 and rbf I covers the elasticity in 84-94%.
  E10 Lengths under the listed truths (medians): I over the interval of pli 0.90-1.15; I over the spline with the tuning
      of the sample held 0.95-1.10; I over the spline with its tuning chosen again in every resample at most 0.6 in at
      least 3 truths of 4.
  E11 What I is: in the median replication of each listed truth no form passes in at least 60% of the resamples (I is
      then mostly the interval of the spline with its tuning held); the interval with the tests of the sample held covers,
      pooled over the listed truths, within 3 points of I.
  E12 n = 8,000. (a) sr: D closer than pli in at least 70%, ratio at most 0.75. (b) translog, pli3, rbf: ratio to pli
      0.85-1.02 (pli keeps the additive form). (c) A predicted LOSS against the spline of cross-validation: ratio to cf at
      least 1.10 under translog and under pli3 (D still reports an average close to the additive form). (d) I covers the
      elasticity in at least 90% under translog and under sr. (e) A predicted FAILURE: under rbf I covers the size effect
      in less than 90%.
  E13 endo: I covers in at least 90% (translog and rbf pooled), the usual interval of OLS translog in at most 10%, ratio
      to pli 0.95-1.12 (both). cfout, a predicted LOSS: ratio to pli at least 1.5 under both truths (cross-validation gives
      the spline many pieces and the fallback is far off), and the check rejects in at most 25% (it does not warn).
  E14 The searches (the 40 replications with them): under the listed truths the error with the searches over the error
      without has a median of 0.97-1.03; under sr D with the searches is closer than without in at least 55% of the
      replications in which the two differ, at n = 2,000 and (no trial) at n = 8,000.
  E15 The constants (cell sr, n = 2,000): with 3 or 10 forms, the level 1% or 10%, the offset 1 or 3, 3 or 6 columns of the
      control spline, or five starts, the error is within 8% of that of the procedure, each.
  E16 Resamples: on the same samples I with 399 resamples covers within 5 points of I with 99, and its median length is
      0.95-1.10 of that with 99.
  E17 n = 32,000 (the arm without searches: there is no other at this n; no intervals; three trial replications a truth): under translog the error of D is at most
      1.15 times that of the fixed translog; under rbf at most 0.90 of that of pli; under sr, a predicted LOSS, at least
      1.05 times that of pli (without the searches no form of the lists passes and the spline is reported, while pli
      takes a higher degree); under each of the three at most 1.05 times that of cf.
  E18 cfout1 (the control function outside the control spline, at the sd of the survey; no trial): the ratio to pli is
      0.92-1.20 and the error of D at most 1.3 times that in the base cell of translog (the loss of cfout is one of scale);
      I covers in at least 88%; the check rejects in at most 15%.
  A1  The survey: D reports an average for at most 3 of the 8 shares and the check rejects for at least 5.
  A2  Food at home: the elasticity of D at the median household is in 0.41-0.47 and within 0.03 of that of the spline.
  A3  The Engel samples: D is that of Phase 41 in the three; the length of I with 999 resamples is within 15% of that with
      99 in Phase 41 (20% for SHIW).
  A4  Food at home: the share of D is outside [0, 1] for at most 0.5% of the households and its elasticity is negative for
      at most 1% of the interior households.
  A5  Food at home: the length of I is 0.8-1.3 of that of pli, and the interval of the spline with its tuning chosen
      again is at least twice as long as I."""


def seed(*parts) -> int:
    return int.from_bytes(hashlib.sha256("|".join([TAG, *map(str, parts)]).encode()).digest()[: 8 if parts[-1] in WIDE else 4], "big")


num = P41.num


# ------------------------------------------------------------------ the survey, the truths, the calibration


_ENIGH: dict = {}


def enigh(share: str):
    import phase28_enigh2 as P28  # here: it reads the survey

    if "s" not in _ENIGH:
        _ENIGH["s"] = P28.sample(None)
    s = _ENIGH["s"]
    return s["X"], s["Y"][share], s["Z"], s["psu"]


def monomials(deg: int, d: int = 2) -> list[tuple]:
    return [a for a in product(range(deg + 1), repeat=d) if 0 < sum(a) <= deg]


def poly_cols(powers: list[tuple]):
    return lambda X: np.column_stack([np.ones(len(X))] + [np.prod(np.log(X) ** np.asarray(a), axis=1) for a in powers])


def rbf_cols(centre: np.ndarray, scale: np.ndarray, knots: np.ndarray):
    def cols(X):
        U = (np.log(X) - centre) / scale
        return np.column_stack([np.ones(len(X)), U] + [np.exp(-0.5 * ((U - k) ** 2).sum(axis=1)) for k in knots])

    return cols


LINEAR = {"addlog": lambda: poly_cols([(1, 0), (0, 1)]), "translog": lambda: D40.translog_cols,
          "quaids": lambda: poly_cols([(1, 0), (2, 0), (0, 1)]), "pli3": lambda: poly_cols(monomials(3))}


class Truth:
    def __init__(self, name: str, spec: dict):
        self.name, self.spec = name, spec
        if "expr" in spec:
            form = parametrize(spec["expr"], 2)
            th = np.asarray(form.values, dtype=float)
            self.g = lambda X: form(X, th)
        else:
            cols = rbf_cols(*(np.asarray(spec[k], dtype=float) for k in ("centre", "scale", "knots"))) if name == "rbf" else LINEAR[name]()
            beta = np.asarray(spec["beta"], dtype=float)
            self.g = lambda X: cols(X) @ beta

    def __call__(self, X) -> np.ndarray:
        with np.errstate(all="ignore"):
            return np.asarray(self.g(B.as_2d(np.asarray(X, dtype=float))), dtype=float).reshape(-1)


def fit_truths(X, y, crit) -> dict:
    """The truths of the module docstring on the survey: {name: spec}."""
    ctrl = pcf.control(X, crit, exogenous=EXO)
    My, M = ctrl.M(y), ctrl.M
    out = {}
    for name, mk in LINEAR.items():
        beta, _ = D40.ls(mk()(X), My, M)
        out[name] = dict(beta=num(beta))
    T = np.log(X)
    centre, scale = T.mean(axis=0), T.std(axis=0)
    U = (T - centre) / scale
    knots = np.array([[a, b] for a in np.quantile(U[:, 0], [0.1, 0.5, 0.9]) for b in np.quantile(U[:, 1], [0.1, 0.5, 0.9])])
    beta, _ = D40.ls(rbf_cols(centre, scale, knots)(X), My, M)
    out["rbf"] = dict(beta=num(beta), centre=num(centre), scale=num(scale), knots=knots.tolist())

    def parametric(expr: str):
        form = parametrize(expr, 2)
        g = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=400)
        return g, str(form.expr(np.asarray(g.theta, dtype=float)))

    g, e = parametric(SR_EXPR)
    out["sr"] = dict(expr=e, bic=g.bic)
    first = fit_control_function_exog(X, y, crit, EXO, seed=seed("calib", "work"))
    best = None
    for r in P26.library(2, X, first(X), seed("calib", "work")):
        try:
            g, e = parametric(C.canon(r["expr"]))
            if g.ok and (best is None or g.bic < best[0]):
                best = (g.bic, e, r["expr"])
        except Exception:
            pass
    out["lib"] = dict(expr=best[1], bic=best[0], form=str(best[2]))
    return out


class Cal:
    """The calibration of the survey for one share: what a draw needs."""

    def __init__(self, share: str):
        X, y, Z, _ = enigh(share)
        crit = multi_criterion(Z)
        A = crit.A
        t0 = np.log(X[:, 0])
        self.X, self.y, self.Z, self.m = X, y, Z, A @ (A.T @ t0)
        self.v = t0 - self.m
        ctrl = pcf.control(X, crit, exogenous=EXO)
        assert np.allclose(ctrl.V[:, 0], self.v), "the first-stage residuals are not those of the procedure"
        vb = B._v_basis(ctrl.V, B.CF_JV)
        Bv = vb(ctrl.V)
        self.vb, self.mean, self.Bc, self.crit, self.K = vb, Bv.mean(axis=0), Bv - Bv.mean(axis=0), crit, int(A.shape[1])
        s = np.sin(OMEGA * self.v / self.v.std())
        self.sin_mean, self.sin_sd = float(s.mean()), float(s.std())
        path = OUT / "calibration.json"
        self.specs = json.loads(path.read_text(encoding="utf-8"))[share] if path.exists() else None
        self._t: dict = {}
        med = np.median(X, axis=0)
        q0, q1 = np.quantile(X[:, 0], [0.25, 0.5, 0.75]), np.quantile(X[:, 1], SIZE_Q)
        lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
        inner = np.flatnonzero(np.all((X >= lo) & (X <= hi), axis=1))
        inn = X[np.sort(np.random.default_rng(seed(share, "interior")).choice(inner, N_INN, replace=False))]
        self.pts = dict(med=med, q0=q0, q1=q1, inn=inn)

    def truth(self, name: str) -> dict:
        if name not in self._t:
            f0 = Truth(name, self.specs[name])
            r = self.y - f0(self.X)
            delta = np.linalg.lstsq(self.Bc, r, rcond=None)[0]
            g = self.Bc @ delta
            self._t[name] = dict(f0=f0, delta=delta, e=r - g, sd_g=float(g.std()), sd_e=float((r - g).std()), sd_f0=float(f0(self.X).std()))
        return self._t[name]

    def g_out(self, v: np.ndarray, sd: float) -> np.ndarray:
        return sd * (np.sin(OMEGA * v / self.v.std()) - self.sin_mean) / self.sin_sd

    def draw(self, rng: np.random.Generator, n: int, name: str, variant: str):
        t = self.truth(name)
        N = len(self.v)
        i, j = rng.choice(N, n, replace=False), rng.integers(0, N, n)
        v, e = self.v[j], t["e"][j]
        X = np.column_stack([np.exp(self.m[i] + v), self.X[i, 1]])
        g = (self.vb(v[:, None]) - self.mean) @ t["delta"]
        if variant == "endo":
            g = ENDO * g
        elif variant in ("cfout", "cfout1"):
            g = self.g_out(v, (ENDO if variant == "cfout" else 1.0) * t["sd_g"])
        return X, t["f0"](X) + g + e, self.Z[i]


_CAL: dict = {}


def cal(share: str) -> Cal:
    if share not in _CAL:
        _CAL[share] = Cal(share)
    return _CAL[share]


# ------------------------------------------------------------------ functionals and errors with two regressors


def make_functional2(pts: dict):
    med, q0, q1, inn = pts["med"], pts["q0"], pts["q1"], pts["inn"]
    P = np.vstack([[q0[0], med[1]], [q0[1], med[1]], [q0[2], med[1]], [med[0], q1[0]], [med[0], q1[1]], inn])

    def F(g) -> np.ndarray:
        with np.errstate(all="ignore"):
            w = np.asarray(g(P), dtype=float).reshape(-1)
            D = log_gradient(g, P, H)
            el, sz = 1 + D[:, 0] / w, D[:, 1]
            return np.r_[w[1], w[0], w[2], el[0], el[1], el[2], el[3], el[4], sz[1], sz[3], sz[4], el[5:].mean(), sz[5:].mean()]

    return F


def make_errors2(f0, X: np.ndarray):
    lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
    Xin = X[np.all((X >= lo) & (X <= hi), axis=1)]
    with np.errstate(all="ignore"):
        v0, sd0 = f0(X), float(np.std(f0(X)))
        G0 = log_gradient(f0, Xin, H)
        e0, s0 = 1 + G0[:, 0] / f0(Xin), G0[:, 1]

    def errs(g) -> dict:
        with np.errstate(all="ignore"):
            v = np.asarray(g(X), dtype=float).reshape(-1)
            G = log_gradient(g, Xin, H)
            e = 1 + G[:, 0] / np.asarray(g(Xin), dtype=float).reshape(-1)
            a, b, c = float(np.sqrt(np.mean((v - v0) ** 2)) / sd0), float(np.sqrt(np.mean((e - e0) ** 2))), float(np.sqrt(np.mean((G[:, 1] - s0) ** 2)))
        return dict(error=a if np.isfinite(a) else None, elast_rms=b if np.isfinite(b) else None, size_rms=c if np.isfinite(c) else None)

    return errs


# ------------------------------------------------------------------ splines and rivals


def endo_logs(X, exo) -> np.ndarray:
    T = np.log(B.as_2d(X))
    return T if not len(exo) else T[:, [j for j in range(T.shape[1]) if j not in set(exo)]]


def cf_fixed(X, y, Z, J: int, q: int, exo=()) -> B.ControlFunctionFit:
    """`phase37_cfdev.cf_fixed` (the last step of the first step with the tuning given) with exogenous regressors: no
    residual spline for them. With `exo` empty the computation is that of `cf_fixed`."""
    A = multi_criterion(Z).A
    T, Te = np.log(B.as_2d(X)), endo_logs(X, exo)
    V = Te - A @ (A.T @ Te)
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


def cf_tuning(X, y, A, exo, cv_seed: int, grid=None, folds: int = 5) -> tuple[int, int]:
    """The (J, q) that `fit_control_function_exog` chooses (same folds, same loss) over `grid` (default: its own grid)."""
    T, Te = np.log(B.as_2d(X)), endo_logs(X, exo)
    d, n = T.shape[1], len(y)
    V = Te - A @ (A.T @ Te)
    fold = B._folds(n, folds, cv_seed)
    if grid is None:
        grid = [(J, q) for J in B.CF_J_GRID for q in ((0, 1, 2) if d > 1 else (0,))]
    grid = [g for g in grid if B.n_basis_columns(d, *g) + Te.shape[1] * (B.CF_JV - 1) <= n // 4]
    losses = {}
    for g in grid:
        total = 0.0
        for k in range(folds):
            tr, va = fold != k, fold == k
            basis, vb = B._Basis.fit(T[tr], *g), B._v_basis(V[tr], B.CF_JV)
            beta = np.linalg.lstsq(np.hstack([basis(T[tr]), vb(V[tr])]), y[tr], rcond=None)[0]
            total += float(np.sum((y[va] - np.hstack([basis(T[va]), vb(V[va])]) @ beta) ** 2))
        losses[g] = total
    return min(grid, key=losses.get)


def big_grid(n: int, d: int) -> list[tuple]:
    return [(J, q) for J in BIG_J if J <= max(4.0, n ** (1 / 3)) for q in (BIG_Q if d > 1 else (0,))]


def fit_pli(X, My, M, n) -> D40.Lin:
    """A polynomial in the logs with all products, total degree 1 to 3 by BIC (one regressor: degree 1 to 3)."""
    best = None
    for m in (1, 2, 3):
        cols = poly_cols(monomials(m, X.shape[1]))
        Dm = cols(X)
        beta, rss = D40.ls(Dm, My, M)
        b = D40.bic(rss, n, Dm.shape[1])
        if np.isfinite(b) and (best is None or b < best[0]):
            best = (b, D40.Lin(cols, beta, Dm.shape[1], f"pli{m}"))
    return best[1]


def fit_lasso(X, My, M, n) -> D40.Lin:
    """Post-lasso: the LARS path with the BIC over the tensor dictionary of the logs, then least squares on the support."""
    from sklearn.linear_model import LassoLarsIC

    d = X.shape[1]
    powers = [a for a in product(range(LASSO_DEG + 1), repeat=d) if sum(a) > 0] if d > 1 else [(k,) for k in range(1, 7)]
    Dm = poly_cols(powers)(X)[:, 1:]
    Dc = np.column_stack([M(c) for c in Dm.T])
    Dc = Dc - Dc.mean(axis=0)
    sd = Dc.std(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = LassoLarsIC(criterion="bic", fit_intercept=False).fit(Dc / sd, My - My.mean())
    keep = [powers[k] for k in np.flatnonzero(fit.coef_ != 0)]
    cols = poly_cols(keep) if keep else (lambda X: np.ones((len(X), 1)))
    beta, _ = D40.ls(cols(X), My, M)
    return D40.Lin(cols, beta, 1 + len(keep), f"lasso {len(keep)}")


def fixed(powers_of):
    def fit(X, My, M, n):
        cols = powers_of(X.shape[1])
        beta, _ = D40.ls(cols(X), My, M)
        return D40.Lin(cols, beta, len(beta), "fixed")

    return fit


RIVALS = {"addlog": fixed(lambda d: poly_cols([tuple(int(i == j) for i in range(d)) for j in range(d)])), "translog": fixed(lambda d: D40.translog_cols),
          "pl": D40.RIVALS["pl"], "pli": fit_pli, "fp": D40.RIVALS["fp"], "sw": D40.RIVALS["sw"], "lasso": fit_lasso}
BOOT_RIVALS = ("addlog", "translog", "pl", "pli", "lasso")
LIN_FORMS = {"addlog": False, "translog": True}  # `LinearInLogs.design(X, translog)`


def linear_fit(Dm: np.ndarray, y: np.ndarray, A: np.ndarray | None, cl) -> tuple[np.ndarray, np.ndarray]:
    """Least squares (A None) or 2SLS with the instrument functions A; (coefficients, robust covariance; clustered with cl)."""
    Dh = Dm if A is None else A @ (A.T @ Dm)
    G = np.linalg.pinv(Dh.T @ Dh)
    beta = G @ (Dh.T @ y)
    S = Dh * (y - Dm @ beta)[:, None]
    if cl is not None:
        codes = np.unique(cl, return_inverse=True)[1]
        S = np.column_stack([np.bincount(codes, S[:, k]) for k in range(S.shape[1])])
    return beta, G @ (S.T @ S) @ G


def delta_lin(cols, beta, V, F) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    at = lambda b: np.asarray(F(lambda Xn: cols(B.as_2d(np.asarray(Xn, dtype=float))) @ b), dtype=float)  # noqa: E731
    est = at(beta)
    Dg = np.zeros((len(est), len(beta)))
    for j in range(len(beta)):
        h = np.zeros(len(beta))
        h[j] = 1e-5 * (1.0 + abs(beta[j]))
        Dg[:, j] = (at(beta + h) - at(beta - h)) / (2 * h[j])
    half = stats.norm.ppf(0.5 + LEVEL / 2) * np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", Dg, V, Dg), 0.0))
    return est, est - half, est + half


# ------------------------------------------------------------------ the estimators of one sample


def gate(t: dict, g: str, alpha: float = 0.05) -> bool:
    return passes(t, g, alpha)


def estimators(X, y, Z, cl, fit, F, errs, sd: dict, boot: bool, exo=(), lite: bool = False, offsets=(2,), retune: bool = True) -> dict:
    """D and I as `phase41.estimators` computes them (the lines marked P41 are its lines, with `exogenous` passed where the
    frozen function has no such argument), and the rivals and intervals of the module docstring. `lite`: D and its intervals
    only. `offsets`: the offsets of the richer basis for which D is computed (the procedure: 2). `retune`: whether the intervals that choose
    the tuning of the spline again in every resample (cf_rep, Bc5_u2) are computed."""
    n, d = X.shape
    crit = P39.criterion(Z, cl)  # P41
    ctrl = pcf.control(X, crit, exogenous=exo)  # P41 (+ exogenous)
    J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])  # P41
    Ju = SCI.raised(J, 2)  # P41
    cfu = cf_fixed(X, y, Z, Ju, q, exo)  # P41 (+ exogenous)
    T = np.log(X)
    bases = {"cv": fit.first_step.basis(T), "u2": cfu.basis(T)}
    for o in offsets:
        if o != 2:
            bases[f"u{o}"] = cf_fixed(X, y, Z, SCI.raised(J, o), q, exo).basis(T)
    tester = Tester(ctrl, crit, bases)  # P41
    gates = tuple(bases)
    triple = lambda t: {k: [float(t[k][0]), int(t[k][1]), float(t[k][2])] for k in (*gates, "J")}  # noqa: E731
    forms = distinct_forms(fit.candidates, X, float(y.std()), top=10**6)  # P41
    tests = [form_tests(tester, form, th, X, y, BOUND) for _, form, th in forms]  # P41
    ok = {g: [passes(t, g) for t in tests] for g in gates}  # P41
    fn = [lambda Xn, form=form, th=th: form(B.as_2d(np.asarray(Xn, dtype=float)), th) for _, form, th in forms]
    cf_rec = dict(E=errs(fit.first_step), f=num(F(fit.first_step)), rep=False)
    est: dict = {"cf": cf_rec, "cf_u2": dict(E=errs(cfu), f=num(F(cfu)), J=Ju)}
    listed = [k for k, (c, _, _) in enumerate(forms) if c.listed]
    templ = [k for k, (c, _, _) in enumerate(forms) if TEMPLATE in c.sources]
    sets = {"3": list(range(min(3, len(forms)))), "5": list(range(min(5, len(forms)))), "10": list(range(min(10, len(forms)))), "L5": listed[:5]}

    def average(idx: list[int]) -> dict:  # P41
        w = D40.weights([forms[k][0].bic for k in idx])
        keep = [(wi, k) for wi, k in zip(w, idx) if wi > D40.FLOOR_W]
        tot = sum(wi for wi, _ in keep)
        g = D40.Average([(wi / tot, forms[k][1], forms[k][2]) for wi, k in keep])
        return dict(E=errs(g), f=num(F(g)), k=len(keep), top=float(max(wi for wi, _ in keep) / tot))

    c0 = forms[0][0]
    e0, f0_ = errs(fn[0]), num(F(fn[0]))
    est["F_sel"] = dict(E=e0, f=f0_, expr=str(forms[0][1].expr(forms[0][2])), p=int(c0.n_constants), src=list(c0.sources), t=triple(tests[0]))
    est["F_u2"] = dict(E=e0, f=f0_, rep=True) if ok["u2"][0] else cf_rec
    for name, idx in sets.items():
        for g in gates:
            if g == "cv" and name != "5":
                continue
            keep = [k for k in idx if ok[g][k]]  # P41
            est[f"G{name}_{g}"] = (average(keep) | dict(rep=True)) if keep else (cf_rec | dict(k=0))  # P41
    for a in (0.01, 0.10):
        keep = [k for k in sets["5"] if passes(tests[k], "u2", a)]
        est[f"G5_u2@{a:g}"] = (average(keep) | dict(rep=True)) if keep else (cf_rec | dict(k=0))
    keepD = [k for k in sets["5"] if ok["u2"][k]]
    est["G5_u2"]["forms"] = [str(forms[k][1].expr(forms[k][2])) for k in keepD]
    out = dict(est=est, tuning=[J, q], n_forms=len(forms), n_candidates=len(fit.candidates), passing={g: int(sum(ok[g])) for g in gates},
               lof_df={g: int(tests[0][g][1]) for g in gates})
    try:
        sj = spline_j(X, y, fit.first_step, ctrl, crit)
        out["check"] = dict(J=float(sj.J), df=int(sj.df), p=float(sj.p))
    except Exception as ex:
        out["check"] = dict(error=str(ex)[:200])
    My, M = ctrl.M(y), ctrl.M
    A = crit.A
    Jb = qb = Js = qs = None
    if not lite:
        if templ:
            k = templ[0]
            est["T"] = dict(E=errs(fn[k]), f=num(F(fn[k])), expr=forms[k][0].expr, t=triple(tests[k]))
        for name, fr in RIVALS.items():
            try:
                r = fr(X, My, M, n)
                Dm = r.cols(X)
                est[name] = dict(E=errs(r), f=num(F(r)), label=r.label, p=r.p, t=triple(tester(y - Dm @ r.beta, Dm)))
            except Exception as ex:
                est[name] = dict(error=str(ex)[:200])
        Jb, qb = cf_tuning(X, y, A, exo, sd["work"], big_grid(n, d))
        cfb = cf_fixed(X, y, Z, Jb, qb, exo)
        est["cf_big"] = dict(E=errs(cfb), f=num(F(cfb)), tuning=[Jb, qb])
        try:
            sv = B.fit_sieve_tensor(X, y, crit, seed=sd["work"])
            est["npiv"] = dict(E=errs(sv), f=num(F(sv)), tuning=[int(sv.info["J"]), int(sv.info["q"])])
        except Exception as ex:
            est["npiv"] = dict(error=str(ex)[:200])
        ci_lin = {}
        for name, tl in LIN_FORMS.items():
            cols = lambda Xn, tl=tl: B.LinearInLogs.design(Xn, tl)  # noqa: E731
            Dm = cols(X)
            for pre, Ai in (("ols", None), ("iv", A)):
                beta, V = linear_fit(Dm, y, Ai, cl)
                g = D40.Lin(cols, beta, len(beta), pre)
                _, lo, hi = delta_lin(cols, beta, V, F)
                est[f"{pre}_{name}"] = dict(E=errs(g), f=num(F(g)))
                ci_lin[f"{pre}_{name}"] = dict(lo=num(lo), hi=num(hi))
        seeds5 = [sd["work"]] + [seed(sd["work"], "fold", k) for k in range(1, 5)]
        tun = [(J, q)] + [cf_tuning(X, y, A, exo, s) for s in seeds5[1:]]
        (Js, qs), cnt = Counter(tun).most_common(1)[0]
        cfs = cf_fixed(X, y, Z, Js, qs, exo)
        est["cf_s"] = dict(E=errs(cfs), f=num(F(cfs)), tuning=[Js, qs], agree=cnt, tunings=[list(t) for t in tun])
        keep = [k for k in sets["5"] if ok["u2"][k]]
        est["Gs5_u2"] = est["G5_u2"] if keep else dict(E=est["cf_s"]["E"], f=est["cf_s"]["f"], rep=False, k=0)
    if not boot:
        return out
    ci: dict = {} if lite else dict(ci_lin)
    reps = SET["reps"]
    okS = [k for k in sets["5"] if ok["u2"][k]]  # P41
    U = sorted(set(sets["5"]) | (set() if lite else set(templ)))
    names = ["W5_u2", "B5_u2", "Bu5_u2", "cf_held", "cf_u2"] + ([] if lite else ["Bs5_u2", "cf_big", "T", *BOOT_RIVALS]) + (["Bc5_u2", "cf_rep"] if retune and not lite else [])
    m = len(F(fit.first_step))
    draws = {k: np.full((reps, m), np.nan) for k in names}
    fell = 0
    rng, draw = np.random.default_rng(sd["pairs"]), P41.resample_labelled(cl, n)  # P41
    basis_u2 = cfu.basis  # P41
    for b in range(reps):
        idx, clb = draw(rng)  # P41
        try:
            Xb, yb, Zb = X[idx], y[idx], Z[idx]  # P41
            critb = multi_criterion(Zb)
            ctb = pcf.control(Xb, critb, exogenous=exo)  # P41 (+ exogenous)
            Myb, Mb = ctb.M(yb), ctb.M
            if not lite:
                for name in BOOT_RIVALS:
                    try:
                        draws[name][b] = F(RIVALS[name](Xb, Myb, Mb, n))
                    except Exception:
                        pass
            spl = F(cf_fixed(Xb, yb, Zb, Ju, q, exo))  # P41 (+ exogenous)
            draws["cf_u2"][b] = spl
            spl_cv = F(cf_fixed(Xb, yb, Zb, J, q, exo))  # P41: the spline of the resample with the tuning of cross-validation
            draws["cf_held"][b] = spl_cv
            tb = Tester(ctb, critb if clb is None else clustered(critb, clb), {"u2": basis_u2(np.log(Xb))})  # P41
            fb = {}
            for k in U:  # P41
                _, form, th = forms[k]
                try:
                    g = pcf.fit_pcf(form, Xb, yb, ctb, [th], bound=BOUND, max_nfev=MAX_NFEV)
                    if np.isfinite(g.bic):
                        thb = np.asarray(g.theta, dtype=float)
                        fb[k] = (float(g.bic), form, thb, passes(form_tests(tb, form, thb, Xb, yb, BOUND), "u2") if k in sets["5"] else None)
                except Exception:
                    pass

            def avg(ks):  # P41
                w = D40.weights([fb[k][0] for k in ks])
                return F(D40.Average([(wi, fb[k][1], fb[k][2]) for wi, k in zip(w, ks)]))

            if not okS:  # P41: W, the gate of the sample held
                draws["W5_u2"][b] = spl
            else:
                ks = [k for k in okS if k in fb]
                if ks:
                    draws["W5_u2"][b] = avg(ks)
            ks = [k for k in sets["5"] if k in fb and fb[k][3]]  # P41: B, the gate repeated
            if not lite:
                if retune:
                    Jr, qr = cf_tuning(Xb, yb, critb.A, exo, seed(sd["work"], "cvrep", b))
                    spl_rep = spl_cv if (Jr, qr) == (J, q) else F(cf_fixed(Xb, yb, Zb, Jr, qr, exo))
                    draws["cf_rep"][b] = spl_rep
                draws["cf_big"][b] = F(cf_fixed(Xb, yb, Zb, Jb, qb, exo))
                tk = [k for k in templ if k in fb]
                if tk:
                    kb = min(tk, key=lambda k: fb[k][0])
                    draws["T"][b] = F(lambda Xn, kb=kb: fb[kb][1](B.as_2d(np.asarray(Xn, dtype=float)), fb[kb][2]))
            if ks:
                a = avg(ks)
                for k in names[:3] + [k for k in ("Bc5_u2", "Bs5_u2") if k in names]:
                    if k != "W5_u2":
                        draws[k][b] = a
            else:
                draws["B5_u2"][b], draws["Bu5_u2"][b] = spl_cv, spl  # P41
                fell += 1
                if not lite:
                    if retune:
                        draws["Bc5_u2"][b] = spl_rep
                    draws["Bs5_u2"][b] = spl_cv if (Js, qs) == (J, q) else F(cf_fixed(Xb, yb, Zb, Js, qs, exo))
        except Exception:
            continue
    for k in names:
        lo, hi = D40.interval(draws[k], LEVEL)  # P41
        ci[k] = dict(lo=num(lo), hi=num(hi), defined=int(np.all(np.isfinite(draws[k]), axis=1).sum())) | ({"fell": fell / reps} if k == "B5_u2" else {})
    out["ci"] = ci
    return out


# ------------------------------------------------------------------ candidates and the tasks


def first_and_library(X, y, Z, cl, ws: int, exo=()) -> dict:
    with np.errstate(all="ignore"):
        crit = P39.criterion(Z, cl)
        cf = fit_control_function_exog(X, y, crit, exo, seed=ws) if len(exo) else B.fit_control_function(X, y, crit, seed=ws)
        target = cf(X)
        lib = list(dict.fromkeys(C.canon(r["expr"]) for r in P26.library(X.shape[1], X, target, ws)))
    return dict(library=lib, target=target)


def searches(X, target, seeds: list[int], cfile: Path | None) -> tuple[list[list[str]], list[float]]:
    """As `phase41.searches`, serial and deterministic (module docstring)."""
    done = {}
    if cfile is not None and cfile.exists():
        done = {r["name"]: r for r in P26.read(cfile) if "error" not in r and r.get("niterations") == SET["niterations"] and r.get("n") == len(target)}
    for g, s in zip(P26.SRC_C, seeds):
        if g not in done:
            t = time.time()
            rec = dict(name=g, random_state=int(s), niterations=SET["niterations"], n=len(target), deterministic=True)
            rec.update(C.search_front(X, target, P26.MAXSIZE, SET["niterations"], random_state=int(s), deterministic=True, parallelism="serial"))
            rec["secs"] = time.time() - t
            if cfile is not None:
                cfile.parent.mkdir(parents=True, exist_ok=True)
                with cfile.open("a") as f:
                    f.write(json.dumps(rec) + "\n")
            done[g] = rec
    return [done[g]["exprs"] for g in P26.SRC_C], [done[g]["secs"] for g in P26.SRC_C]


def mc_sample(u: dict):
    c = cal(SHARE)
    t, n, va, r = u["truth"], u["n"], u["variant"], u["r"]
    X, y, Z = c.draw(np.random.default_rng(seed(t, n, va, r, "draw")), n, t, va)
    f0 = c.truth(t)["f0"]
    ws = seed(t, n, va, r, "work")
    sd = dict(work=ws, pairs=seed(t, n, va, r, "pairs"))
    return c, X, y, Z, f0, ws, sd


def mc_task(u: dict, settings: dict) -> dict:
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        c, X, y, Z, f0, ws, sd = mc_sample(u)
        F, errs = make_functional2(c.pts), make_errors2(f0, X)
        base = first_and_library(X, y, Z, None, ws, EXO)
        out.update(K=int(multi_criterion(Z).A.shape[1]), truth_f=num(F(f0)), share_outside=float(np.mean((y < 0) | (y > 1))), settings=dict(SET), arms={}, secs={})
        lite = u["kind"] == "b399"
        t = time.time()
        with np.errstate(all="ignore"):
            fit = fit_formula(X, y, Z, seed=ws, fronts=[], library=base["library"], exogenous=EXO)
            out["arms"]["ns"] = estimators(X, y, Z, None, fit, F, errs, sd, bool(u["boot"]), EXO, lite=lite, offsets=(1, 2, 3) if u.get("offsets") else (2,), retune=bool(u.get("retune")))
        out["secs"]["ns"] = time.time() - t
        if u.get("search"):
            t = time.time()
            fronts, ss = searches(X, base["target"], [seed(u["truth"], u["n"], u["variant"], u["r"], g) for g in P26.SRC_C], None)
            out["secs"]["searches"] = ss
            with np.errstate(all="ignore"):
                fit = fit_formula(X, y, Z, seed=ws, fronts=fronts, library=base["library"], exogenous=EXO)
                out["arms"]["s"] = estimators(X, y, Z, None, fit, F, errs, sd, bool(u["boot"]), EXO, lite=True) | dict(fronts=fronts)
            out["secs"]["s"] = time.time() - t
        out["secs"]["total"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def more_starts(fit, X, y, Z, ws: int, k: int = 5):
    """The candidates estimated again from `k` starts (the proposed constants and k - 1 perturbations of them); the better
    estimate is kept. Returns a copy of `fit` with those candidates."""
    import copy

    ctrl = pcf.control(X, multi_criterion(Z), exogenous=EXO)
    rng = np.random.default_rng(seed(ws, "starts"))
    cands = []
    for c in fit.candidates:
        c = copy.copy(c)
        try:
            form = parametrize(c.expr, X.shape[1])
            v0 = np.asarray(form.values, dtype=float)
            starts = [v0] + [v0 * (1 + 0.5 * rng.standard_normal(len(v0))) + 0.1 * rng.standard_normal(len(v0)) for _ in range(k - 1)]
            g = pcf.fit_pcf(form, X, y, ctrl, starts, bound=BOUND, max_nfev=MAX_NFEV)
            if g.ok and g.rss < c.rss:
                c.n_constants, c.rss, c.bic, c.theta, c.capped = form.n_constants, g.rss, g.bic, np.asarray(g.theta, dtype=float), g.capped
        except Exception:
            pass
        cands.append(c)
    out = copy.copy(fit)
    out.candidates = cands
    return out


def sens_task(u: dict, settings: dict) -> dict:
    """One replication of the cell SENS_CELL (the sample of the Monte Carlo) with one constant of the procedure changed."""
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    jv0 = B.CF_JV
    try:
        t0 = time.time()
        c, X, y, Z, f0, ws, sd = mc_sample(u)  # the calibration and the sample: with the control spline of the procedure
        F, errs = make_functional2(c.pts), make_errors2(f0, X)
        if u["sens"] in ("jv4", "jv7"):
            B.CF_JV = BX.CF_JV = int(u["sens"][2:])
        base = first_and_library(X, y, Z, None, ws, EXO)
        with np.errstate(all="ignore"):
            fit = fit_formula(X, y, Z, seed=ws, fronts=[], library=base["library"], exogenous=EXO)
            if u["sens"] == "starts5":
                fit = more_starts(fit, X, y, Z, ws)
            out.update(truth_f=num(F(f0)), arms={"ns": estimators(X, y, Z, None, fit, F, errs, sd, False, EXO, lite=True)}, secs=dict(total=time.time() - t0))
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    finally:
        B.CF_JV = BX.CF_JV = jv0
    return out


def shape(g, X: np.ndarray, d: int) -> dict:
    lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
    Xin = X[np.all((X >= lo) & (X <= hi), axis=1)]
    with np.errstate(all="ignore"):
        w, wi = np.asarray(g(X), dtype=float).reshape(-1), np.asarray(g(Xin), dtype=float).reshape(-1)
        el = 1 + log_gradient(g, Xin, H)[:, 0] / wi
    return dict(share_min=float(np.nanmin(w)), share_max=float(np.nanmax(w)), outside=float(np.mean((w < 0) | (w > 1))), elast_min=float(np.nanmin(el)),
                elast_max=float(np.nanmax(el)), elast_negative=float(np.mean(el < 0)), elast_above_one=float(np.mean(el > 1)))


def app_task(u: dict, settings: dict) -> dict:
    SET.update(settings)
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        nothing = lambda g: dict(error=None, elast_rms=None, size_rms=None)  # noqa: E731
        if u["data"] == "enigh":
            share = u["unit"]
            X, y, Z, cl = enigh(share)
            pts = cal(share).pts
            if u.get("rows"):
                idx = np.sort(np.random.default_rng(seed("rows", u["rows"])).choice(len(y), u["rows"], replace=False))
                X, y, Z, cl = X[idx], y[idx], Z[idx], cl[idx]
            exo, F = EXO, make_functional2(pts)
            ws = seed("enigh", share, u.get("rows"), "work")
            sd = dict(work=ws, pairs=seed("enigh", share, u.get("rows"), "pairs"))
            base = first_and_library(X, y, Z, cl, ws, exo)
            fronts, ss = searches(X, base["target"], [seed("enigh", share, u.get("rows"), g) for g in P26.SRC_C],
                                  out_dir(u["trial"]) / "app_cache" / f"enigh_{share}{'' if not u.get('rows') else '_' + str(u['rows'])}.jsonl")
            out.update(search_secs=ss)
        else:
            s = u["unit"]
            d, X, y, Z, cl, _ = P41.sample_arrays(s)
            q = np.quantile(d["x"], P39.QUARTILES)[:, None]
            inn = np.exp(np.linspace(*np.quantile(np.log(d["x"]), [0.05, 0.95]), P41.N_INTERIOR))[:, None]
            if s not in ENGEL:  # the development sample of the trial: its fronts were found in the units of the file
                X, q, inn = X * d["scale"], q * d["scale"], inn * d["scale"]
            exo, F = (), P41.make_functional(q, inn)
            ws = P41.seed(s, "median", False, "work") if s in ENGEL else P41.seed(s, "file", False, "work")
            sd = dict(work=ws, pairs=seed("engel", s, "pairs"))
            base = first_and_library(X, y, Z, cl, ws, exo)
            cfile = (P41.OUT / "app_cache" / f"{s}_median.jsonl") if s in ENGEL else (P41.OUT / "trial" / "app_cache" / f"{s}_file.jsonl")
            fronts = [r["exprs"] for g in P26.SRC_C for r in P26.read(cfile) if r.get("name") == g][:3]
            if len(fronts) != 3:
                raise RuntimeError(f"the fronts of Phase 41 for {s} are not on disk")
        out.update(n=len(y), d=X.shape[1], clusters=None if cl is None else int(len(np.unique(cl))), arms={}, settings=dict(SET))
        with np.errstate(all="ignore"):
            for arm, fr in (("s", fronts), ("ns", [])):
                fit = fit_formula(X, y, Z, seed=ws, fronts=fr, library=base["library"], exogenous=exo, cluster=cl)
                a = estimators(X, y, Z, cl, fit, F, nothing, sd, arm == "s", exo, lite=arm == "ns")
                keep = a["est"]["G5_u2"]
                forms = distinct_forms(fit.candidates, X, float(y.std()), top=5)
                if keep.get("rep"):
                    by = {str(f.expr(th)): (c, f, th) for c, f, th in forms}
                    parts = [by[e] for e in keep["forms"]]
                    w = D40.weights([c.bic for c, _, _ in parts])
                    a["shape"] = shape(D40.Average([(wi, f, th) for wi, (_, f, th) in zip(w, parts)]), X, X.shape[1])
                else:
                    a["shape"] = shape(fit.first_step, X, X.shape[1])
                out["arms"][arm] = a | dict(fronts=fr)
        if u["data"] == "engel" and u["unit"] in ENGEL:
            r41 = next((r for r in P26.read(P41.OUT / "app.jsonl") if "error" not in r and (r["sample"], r["units"], r["cov"]) == (u["unit"], "median", False)), None)
            if r41 is not None:
                out["same_D"] = bool(np.allclose(np.array(r41["arms"]["s"]["est"]["G5_u2"]["f"], float), np.array(out["arms"]["s"]["est"]["G5_u2"]["f"], float), atol=1e-9, equal_nan=True))
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


# ------------------------------------------------------------------ units, the runner


def out_dir(trial: bool) -> Path:
    return OUT / "trial" if trial else OUT


def mc_units() -> list[dict]:
    us = [dict(kind="mc", truth=t, n=n, variant=v, r=r, search=(r < R_S[n] and v == "base") or r < R_SX.get((t, n, v), 0), boot=r < R_BOOT[(v, n)], retune=r < R_TUNE[n], offsets=(t, n, v) == SENS_CELL, trial=False)
          for r in range(max(R_NS.values())) for t, n, v in CELLS if r < R_NS[n]]
    t, n, v = SENS_CELL
    us += [dict(kind="sens", truth=t, n=n, variant=v, r=r, sens=s, trial=False) for r in range(R_SENS) for s in SENS]
    t, n, v = B399_CELL
    us += [dict(kind="b399", truth=t, n=n, variant=v, r=r, boot=True, trial=False) for r in range(R_399)]
    return us


def app_units() -> list[dict]:
    import phase28_enigh2 as P28

    return [dict(kind="app", data="engel", unit=s, trial=False) for s in ENGEL] + [dict(kind="app", data="enigh", unit=s, rows=None, trial=False) for s in P28.SHARES]


def key(u: dict) -> tuple:
    if u["kind"] == "app":
        return (u["data"], u["unit"], u.get("rows"))
    return (u["truth"], u["n"], u["variant"], u["r"]) + ((u["sens"],) if u["kind"] == "sens" else ())


FILE = {"mc": "mc.jsonl", "sens": "sens.jsonl", "b399": "b399.jsonl", "app": "app.jsonl"}
TASK = {"mc": mc_task, "b399": mc_task, "sens": sens_task, "app": app_task}


def settings_of(u: dict) -> dict:
    return dict(SET) | (dict(reps=399) if u["kind"] == "b399" and not u["trial"] else {}) | (dict(reps=APP_REPS if u["data"] == "engel" or u["unit"] == SHARE else APP_REPS_OTHER) if u["kind"] == "app" and not u["trial"] else {})


def run(units: list[dict], workers: int, trial: bool) -> int:
    od = out_dir(trial)
    od.mkdir(parents=True, exist_ok=True)
    done = {(k, key(r)) for k, f in FILE.items() for r in P26.read(od / f) if "error" not in r}
    todo = [u for u in units if (u["kind"], key(u)) not in done]
    total, n_done, n_fail, retries, pending, t0, crashed = len(todo), 0, 0, {}, {}, time.time(), False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} units to do ({len(units) - total} done), {workers} workers, settings {SET}", flush=True)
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
                label = u["kind"] + " " + " ".join(map(str, key(u)))
                if "error" in r:
                    retries[(u["kind"], key(u))] = retries.get((u["kind"], key(u)), 0) + 1
                    if retries[(u["kind"], key(u))] < 2:
                        todo.append(u)
                    else:
                        n_fail += 1
                    print(f"[{n_done}/{total}] {label} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                el = time.time() - t0
                secs = r["secs"]["total"] if isinstance(r["secs"], dict) else r["secs"]
                print(f"[{n_done}/{total}] {label} {secs:.0f}s  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 60:.0f} min left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


def same_as_phase41() -> bool:
    """On one simulated sample of Phase 41 (one regressor, a trial replication number): D and I of this file equal those of
    `phase41.estimators` (the same resamples)."""
    SETk, P41k = dict(SET), dict(P41.SET)
    try:
        SET.update(reps=19)
        P41.SET.update(reps=19, spline_reps=19)
        s, tr, va, r = "E95", "wl", "base", TRIAL_FROM + 7
        c = P41.calibration(s, tr, va)
        X, y, Zi = c["cal"].draw(np.random.default_rng(P41.seed(s, tr, va, r, "draw")))
        F, errs = P41.make_functional(c["q"], c["inn"]), P41.make_errors(c["f0"], X)
        ws = P41.seed(s, tr, va, r, "work")
        sd = dict(work=ws, boot=P41.seed(s, tr, va, r, "boot"), pairs=P41.seed(s, tr, va, r, "pairs"))
        base = P41.first_and_library(X, y, Zi, None, ws)
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = fit_formula(X, y, Zi, seed=ws, fronts=[], library=base["library"])
            a = P41.estimators(X, y, Zi, None, fit, F, errs, sd, True)
            b = estimators(X, y, Zi, None, fit, F, lambda g: errs(g) | dict(size_rms=None), sd, True, (), lite=True)
        eq = lambda u, v: np.allclose(np.array(u, float), np.array(v, float), atol=1e-10, equal_nan=True)  # noqa: E731
        return bool(eq(a["est"]["G5_u2"]["f"], b["est"]["G5_u2"]["f"]) and all(eq(a["ci"][k][e], b["ci"][k][e]) for k in ("B5_u2", "W5_u2", "Bu5_u2", "cf_u2") for e in ("lo", "hi"))
                    and a["ci"]["B5_u2"]["fell"] == b["ci"]["B5_u2"]["fell"])
    finally:
        SET.update(SETk)
        P41.SET.update(P41k)


def count(check: bool = True) -> None:
    us = mc_units()
    mc = [u for u in us if u["kind"] == "mc"]
    print(f"cells {len(CELLS)}; replications {len(mc)}, with intervals {sum(u['boot'] for u in mc)}, with searches {sum(u['search'] for u in mc)}; "
          f"sensitivity units {sum(u['kind'] == 'sens' for u in us)}; units with 399 resamples {sum(u['kind'] == 'b399' for u in us)}; units of the application {len(app_units())}")
    s = [seed(u["truth"], u["n"], u["variant"], u["r"], p) for u in mc for p in ("draw", "pairs")]
    s += [seed(u["truth"], u["n"], u["variant"], u["r"], g) for u in mc if u["search"] for g in P26.SRC_C]
    w = [seed(u["truth"], u["n"], u["variant"], u["r"], "work") for u in mc]
    print(f"seeds of the draws, the resamples and the searches {len(s)}, distinct {len(set(s)) == len(s)}; work seeds {len(w)}, repeated {len(w) - len(set(w))}")
    if len(set(s)) != len(s):
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    if not (OUT / "calibration.json").exists():
        raise SystemExit("phase42/calibration.json is missing: run --part calib")
    if check:
        ok = same_as_phase41()
        print(f"D and I of this file equal those of phase41.estimators on a sample of Phase 41: {ok}")
        if not ok:
            raise SystemExit("THE PROCEDURE OF THIS FILE IS NOT THAT OF PHASE 41")
    print(f"SPECIFIED = {SPECIFIED}; DELIVERABLE = {DELIVERABLE}; INTERVAL = {INTERVAL}")
    print(EXPECTATIONS)


def calib() -> None:
    """The truths on the survey -> phase42/calibration.json (if absent; never overwritten), and trial/calibration.md."""
    path = OUT / "calibration.json"
    OUT.mkdir(parents=True, exist_ok=True)
    X, y, Z, psu = enigh(SHARE)
    crit = multi_criterion(Z)
    if not path.exists():
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            path.write_text(json.dumps({SHARE: fit_truths(X, y, crit)}, indent=1), encoding="utf-8")
    c = cal(SHARE)
    t0 = np.log(X[:, 0])
    ctrl0 = pcf.Control(np.zeros((4000, 0)), np.zeros((4000, 0)), np.zeros((4000, 1)))
    sub = np.sort(np.random.default_rng(seed("calib", "rows")).choice(len(y), 4000, replace=False))
    from symiv.templates_multi import templates_for

    L = ["# Phase 42 (draft): the calibration to the survey", "",
         f"Written by `experiments/phase42.py --part calib`. Share: {SHARE}; n = {len(y)}; K = {c.K} instrument functions; first-stage R-squared of log x0 "
         f"{1 - c.v.var() / t0.var():.3f}; sd of log x0 {t0.std():.3f}, of the first-stage residual {c.v.std():.3f}; household size: quartiles {num(np.quantile(X[:, 1], [0.25, 0.5, 0.75]))}; "
         f"median point {num(c.pts['med'])}; quartiles of x0 {num(c.pts['q0'])}.",
         "", "sd in units of the share. snr = sd(f0) / sd(g + e). 'nearest listed': the smallest distance, RMS / sd(f0) on 4,000 households, from the truth to a template "
         "or to one of the 40 library forms that fit it best, each fitted to the truth by least squares (0: the truth is listed).", "",
         "| truth | sd f0 | sd g | sd e | snr | R2 of the truth in y | nearest listed | elasticity at the median, size effect | form |", "|---|---:|---:|---:|---:|---:|---:|---|---|"]
    F = make_functional2(c.pts)
    for name in TRUTHS:
        t = c.truth(name)
        f0 = t["f0"]
        target = f0(X[sub])
        cands = list(templates_for(2).values()) + [r["expr"] for r in P26.library(2, X[sub], target, seed("calib", name))]
        best = np.inf
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for e in cands:
                try:
                    form = parametrize(C.canon(e), 2)
                    g = pcf.fit_pcf(form, X[sub], target, ctrl0, [form.values], bound=BOUND, max_nfev=400)
                    if g.ok:
                        best = min(best, float(np.sqrt(g.rss / len(sub)) / target.std()))
                except Exception:
                    pass
        f = F(f0)
        spec = c.specs[name]
        L.append(f"| {name} | {t['sd_f0']:.4f} | {t['sd_g']:.4f} | {t['sd_e']:.4f} | {t['sd_f0'] / np.hypot(t['sd_g'], t['sd_e']):.3f} | {1 - (t['sd_g'] ** 2 + t['sd_e'] ** 2) / y.var():.3f} | "
                 f"{best:.4f} | {f[4]:.3f}, {f[8]:.3f} | `{spec.get('expr', 'linear in ' + str(len(spec.get('beta', []))) + ' columns')[:110]}` |")
    t = c.truth("translog")
    go = c.g_out(c.v, ENDO * t["sd_g"])
    r2 = 1 - np.var(go - c.Bc @ np.linalg.lstsq(c.Bc, go, rcond=None)[0]) / np.var(go)
    L += ["", f"Variant endo: sd of the control function {ENDO:g} times that of the survey ({ENDO * t['sd_g']:.4f} with the truth translog). Variant cfout: the same sd; "
          f"the four columns of the control spline explain {r2:.3f} of its variance.", ""]
    L += ["| n | K of a draw | share of simulated shares outside [0, 1] |", "|---:|---:|---:|"]
    for n in sorted(R_NS):
        Xd, yd, Zd = c.draw(np.random.default_rng(seed("translog", n, "base", TRIAL_FROM, "draw")), n, "translog", "base")
        L.append(f"| {n} | {multi_criterion(Zd).A.shape[1]} | {np.mean((yd < 0) | (yd > 1)):.4f} |")
    od = out_dir(True)
    od.mkdir(parents=True, exist_ok=True)
    (od / "calibration.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def timing(share: str) -> None:
    """Seconds of the pieces of one resample of the application on the whole survey (records nothing)."""
    X, y, Z, cl = enigh(share)
    ws = seed("timing")
    t = time.time()
    crit = P39.criterion(Z, cl)
    cf = fit_control_function_exog(X, y, crit, EXO, seed=ws)
    print(f"first step {time.time() - t:.1f}s  tuning {cf.info['J']}, {cf.info['q']}", flush=True)
    t = time.time()
    ctrl = pcf.control(X, crit, exogenous=EXO)
    J, q = int(cf.info["J"]), int(cf.info["q"])
    cfu = cf_fixed(X, y, Z, SCI.raised(J, 2), q, EXO)
    tester = Tester(ctrl, crit, {"u2": cfu.basis(np.log(X))})
    form = parametrize(SR_EXPR, 2)
    g = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=MAX_NFEV)
    form_tests(tester, form, np.asarray(g.theta, float), X, y, BOUND)
    print(f"control columns, the spline u2, one form estimated and tested {time.time() - t:.1f}s", flush=True)
    t = time.time()
    cf_tuning(X, y, crit.A, EXO, ws)
    print(f"the tuning chosen again {time.time() - t:.1f}s", flush=True)
    t = time.time()
    My, M = ctrl.M(y), ctrl.M
    for name in BOOT_RIVALS:
        RIVALS[name](X, My, M, len(y))
    print(f"the rivals with intervals {time.time() - t:.1f}s", flush=True)


# ------------------------------------------------------------------ the report (records only)

SHOW = ("G5_u2", "F_u2", "cf", "cf_u2", "cf_big", "cf_s", "T", "addlog", "translog", "pl", "pli", "fp", "sw", "lasso", "ols_addlog", "ols_translog", "iv_addlog", "iv_translog", "npiv")
CI_OF = {"G5_u2": "B5_u2", "cf": "cf_rep", "cf_u2": "cf_u2", "cf_big": "cf_big", "T": "T", "addlog": "addlog", "translog": "translog", "pl": "pl", "pli": "pli", "lasso": "lasso",
         "ols_addlog": "ols_addlog", "ols_translog": "ols_translog", "iv_addlog": "iv_addlog", "iv_translog": "iv_translog"}
MORE_CI = ("W5_u2", "Bu5_u2", "Bc5_u2", "Bs5_u2", "cf_held")
J_EL, J_SZ, J_MEL = 4, 8, 11  # the elasticity at the median household, the size effect there, the mean elasticity


def records(od: Path, kind: str) -> list[dict]:
    return [r for r in P26.read(od / FILE[kind]) if "error" not in r]


def cover(rs: list[dict], arm: str, ci_name: str, j: int) -> tuple[list, list]:
    hits, lens = [], []
    for r in rs:
        ci = r["arms"].get(arm, {}).get("ci", {}).get(ci_name)
        if ci and "lo" in ci and ci["lo"][j] is not None and ci["hi"][j] is not None and r["truth_f"][j] is not None:
            hits.append(ci["lo"][j] <= r["truth_f"][j] <= ci["hi"][j])
            lens.append(ci["hi"][j] - ci["lo"][j])
    return hits, lens


def pct(hits: list) -> str:
    if not hits:
        return "-"
    p = float(np.mean(hits))
    return f"{100 * p:.1f} ({100 * np.sqrt(max(p * (1 - p), 0) / len(hits)):.1f}; {len(hits)})"


def med(v) -> str:
    v = [x for x in v if x is not None]
    return "-" if not len(v) else f"{np.median(v):.3f}"


def report(trial: bool) -> None:
    od = out_dir(trial)
    R = records(od, "mc")
    L = ["# Phase 42: the Monte Carlo calibrated to the Mexican survey, two regressors", "", f"Written by `experiments/phase42.py --part report` from {len(R)} replications"
         + (" of the TRIAL (replication numbers outside the design; a test of the code)." if trial else ".")
         + " Coverage in percent with (Monte Carlo standard error; number of intervals). Elasticity: at the median household; size effect: dw/dlog x1 there.", ""]
    cells = sorted({(r["truth"], r["n"], r["variant"]) for r in R}, key=lambda c: (c[1], c[2], TRUTHS.index(c[0])))
    for cell in cells:
        rs = [r for r in R if (r["truth"], r["n"], r["variant"]) == cell]
        L += [f"## {cell[0]}, n = {cell[1]}, {cell[2]} ({len(rs)} replications; K = {med([r['K'] for r in rs])})", "",
              "| estimator | function error | elasticity error | size-effect error | reported | coverage: elasticity | length | coverage: size effect | length | coverage: mean elasticity | length |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for arm in ("ns", "s"):
            for name in (*SHOW, *MORE_CI):
                ci_name = CI_OF.get(name, name if name in MORE_CI else None)
                es = [r["arms"][arm]["est"][name] for r in rs if arm in r["arms"] and name in r["arms"][arm]["est"] and "E" in r["arms"][arm]["est"][name]]
                if not es and (name not in MORE_CI or arm == "s"):
                    continue
                rep = [e.get("rep") for e in es if e.get("rep") is not None]
                row = [("" if arm == "ns" else "arm s: ") + (name if es else "interval " + name), med([e["E"]["error"] for e in es]), med([e["E"]["elast_rms"] for e in es]),
                       med([e["E"].get("size_rms") for e in es]), "-" if not rep else f"{np.mean(rep):.2f}"]
                for j in (J_EL, J_SZ, J_MEL):
                    hits, lens = cover(rs, arm, ci_name, j) if ci_name else ([], [])
                    row += [pct(hits), med(lens)]
                L.append("| " + " | ".join(row) + " |")
        fs = [r["arms"]["ns"]["est"]["F_sel"]["t"] for r in rs]
        fell = [r["arms"]["ns"]["ci"]["B5_u2"]["fell"] for r in rs if "ci" in r["arms"]["ns"]]
        ch = [r["arms"]["ns"]["check"]["p"] < 0.05 for r in rs if "p" in r["arms"]["ns"]["check"]]
        L += ["", f"First-ranked formula rejected at 5%: lack of fit u2 {np.mean([t['u2'][2] < 0.05 for t in fs]):.2f}, J {np.mean([t['J'][2] < 0.05 for t in fs]):.2f}; "
              f"check {np.mean(ch) if ch else float('nan'):.2f}; forms averaged (median) {med([r['arms']['ns']['est']['G5_u2'].get('k', 0) for r in rs])}; "
              f"resamples in which no form passed (median share) {med(fell)}; seconds per replication (median) {med([r['secs']['total'] for r in rs])}", ""]
    S = records(od, "sens")
    if S or any(r.get("offsets") for r in R):
        L += ["## Sensitivity (one cell, no intervals): median function error | elasticity error | reported", ""]
        base = [r for r in R if (r["truth"], r["n"], r["variant"]) == SENS_CELL and (trial or r["r"] < R_SENS)]
        L += ["| variant | function error | elasticity error | reported | replications |", "|---|---:|---:|---:|---:|"]

        def line(label, rs, name):
            es = [r["arms"]["ns"]["est"][name] for r in rs if name in r["arms"]["ns"]["est"]]
            if es:
                L.append(f"| {label} | {med([e['E']['error'] for e in es])} | {med([e['E']['elast_rms'] for e in es])} | {np.mean([bool(e.get('rep')) for e in es]):.2f} | {len(es)} |")

        for label, name in (("the procedure (5 forms, 5%, offset 2)", "G5_u2"), ("3 forms", "G3_u2"), ("10 forms", "G10_u2"), ("level 1%", "G5_u2@0.01"), ("level 10%", "G5_u2@0.1"),
                            ("offset 1", "G5_u1"), ("offset 3", "G5_u3"), ("first-step spline", "cf")):
            line(label, base, name)
        for s in SENS:
            line({"jv4": "control spline with 3 columns", "jv7": "control spline with 6 columns", "starts5": "five starts"}[s], [r for r in S if r["sens"] == s], "G5_u2")
        L.append("")
    Bq = records(od, "b399")
    if Bq:
        keys = {key(r) for r in Bq}
        same = [r for r in R if key(r) in keys]
        L += ["## 399 resamples against 99 on the same samples", "", "| resamples | coverage: elasticity | length | coverage: size effect | length |", "|---|---:|---:|---:|---:|"]
        for label, rs in (("99", same), ("399", Bq)):
            row = [label]
            for j in (J_EL, J_SZ):
                hits, lens = cover(rs, "ns", "B5_u2", j)
                row += [pct(hits), med(lens)]
            L.append("| " + " | ".join(row) + " |")
        L.append("")
    A = records(od, "app")
    if A:
        iv = lambda c, j: "-" if not c or "lo" not in c or c["lo"][j] is None else f"[{c['lo'][j]:.3f}, {c['hi'][j]:.3f}]"  # noqa: E731
        L += ["## The applications: the elasticity at the median household", "", "| data | unit | n | D reports | forms | D [I] | fell | spline cv [tuning repeated] | richer spline | translog, control function | pli | 2SLS translog | OLS translog | check p | shape of D: share outside, elasticity range |", "|" + "---|" * 15]
        for r in A:
            a = r["arms"]["s"]
            e, ci, j = a["est"], a["ci"], J_EL
            v = lambda k: "-" if k not in e or "f" not in e[k] or e[k]["f"][j] is None else f"{e[k]['f'][j]:.3f}"  # noqa: E731
            sh = a["shape"]
            L.append(f"| {r['data']} | {r['unit']}{'' if not r.get('rows') else ' (' + str(r['rows']) + ' rows)'} | {r['n']} | {bool(e['G5_u2'].get('rep'))} | {e['G5_u2'].get('k', 0)} | {v('G5_u2')} {iv(ci.get('B5_u2'), j)} | "
                     f"{ci['B5_u2'].get('fell', float('nan')):.2f} | {v('cf')} {iv(ci.get('cf_rep'), j)} | {v('cf_u2')} {iv(ci.get('cf_u2'), j)} | {v('translog')} {iv(ci.get('translog'), j)} | {v('pli')} {iv(ci.get('pli'), j)} | "
                     f"{v('iv_translog')} {iv(ci.get('iv_translog'), j)} | {v('ols_translog')} {iv(ci.get('ols_translog'), j)} | {a['check'].get('p', float('nan')):.3f} | {sh['outside']:.3f}, {sh['elast_min']:.2f} to {sh['elast_max']:.2f} |")
        L.append("")
        E2 = [r for r in A if r["d"] == 2]
        if E2:
            L += ["### The survey: the size effect dw/dlog x1 at the median household", "", "| share | D [I] | spline cv [tuning repeated] | translog, control function | 2SLS translog |", "|---|---|---|---|---|"]
            for r in E2:
                a = r["arms"]["s"]
                e, ci, j = a["est"], a["ci"], J_SZ
                L.append(f"| {r['unit']} | {e['G5_u2']['f'][j]:.4f} {iv(ci.get('B5_u2'), j)} | {e['cf']['f'][j]:.4f} {iv(ci.get('cf_rep'), j)} | {e['translog']['f'][j]:.4f} {iv(ci.get('translog'), j)} | {e['iv_translog']['f'][j]:.4f} {iv(ci.get('iv_translog'), j)} |")
            L.append("")
    (od / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("count", "calib", "trial", "timing", "run", "app", "report"), required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--cell", default="translog:2000:base")
    ap.add_argument("--reps", type=int, default=2)
    ap.add_argument("--reps-s", type=int, default=0)
    ap.add_argument("--no-boot", action="store_true")
    ap.add_argument("--no-retune", action="store_true", help="trial only: without the intervals that choose the tuning again in every resample")
    ap.add_argument("--first", type=int, default=0, help="trial only: the first trial replication number, from 900000")
    ap.add_argument("--sens", default="", help="trial only: a sensitivity variant (jv4, jv7, starts5) on the trial replications of the cell")
    ap.add_argument("--b399", action="store_true", help="trial only: the unit with more resamples (19 x 2 in a trial)")
    ap.add_argument("--app", default="", help="trial only: enigh:SHARE:ROWS (a random subsample) or engel:GAS")
    ap.add_argument("--share", default=SHARE)
    ap.add_argument("--fast", action="store_true", help="trial only: searches of 2 iterations, 19 resamples")
    ap.add_argument("--trial", action="store_true", help="report: the trial records")
    ap.add_argument("--no-check", action="store_true", help="count: without the comparison with phase41.estimators")
    a = ap.parse_args()
    if a.part == "count":
        count(not a.no_check)
    elif a.part == "calib":
        calib()
    elif a.part == "timing":
        timing(a.share)
    elif a.part == "report":
        report(a.trial)
    elif a.part == "trial":
        if a.fast:
            SET.update(niterations=2, reps=19)
        t, n, v = a.cell.split(":")
        n = int(n)
        if a.app:
            p = a.app.split(":")
            if p[0] == "engel" and p[1] != "GAS":
                raise SystemExit("the trial of the Engel part runs on the development sample GAS only")
            if p[0] == "enigh" and len(p) < 3:
                raise SystemExit("the trial of the survey runs on a random subsample: enigh:SHARE:ROWS")
            us = [dict(kind="app", data=p[0], unit=p[1], rows=int(p[2]) if len(p) > 2 else None, trial=True)]
        elif a.sens:
            us = [dict(kind="sens", truth=t, n=n, variant=v, r=TRIAL_FROM + k, sens=a.sens, trial=True) for k in range(a.reps)]
        elif a.b399:
            SET.update(reps=2 * SET["reps"])
            us = [dict(kind="b399", truth=t, n=n, variant=v, r=TRIAL_FROM + k, boot=True, trial=True) for k in range(a.reps)]
        else:
            us = [dict(kind="mc", truth=t, n=n, variant=v, r=TRIAL_FROM + a.first + k, search=k < a.reps_s, boot=not a.no_boot, retune=not a.no_retune, offsets=True, trial=True) for k in range(max(a.reps, a.reps_s))]
        code = run(us, a.workers, True)
        report(True)
        sys.exit(code)
    else:
        if not SPECIFIED:
            raise SystemExit("SPECIFIED is False: nothing of the design is run.")
        sys.exit(run(mc_units() if a.part == "run" else app_units(), a.workers, False))
