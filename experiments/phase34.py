"""Phase 34: the extended control function reported behind a test of the control-function condition (the rule R3 of
`symiv.extcf`), on new samples. Phase 33 explored, on samples that had been used, which estimate to report when the
distance verdict V2 of Phase 30 is not positive, and found that no rule choosing among the estimates then at hand
worked, while a different first step under a pre-test did. That was exploration and is no evidence. This phase
draws samples that no earlier phase drew and scores expectations whose thresholds are written here, before any of
them is drawn.

    python experiments/phase34.py --part count                  # prints the design and compares its seeds with those of every earlier design, trial and exploratory draw; draws nothing
    python experiments/phase34.py --part exploratory            # the functions that score this phase on samples that are NOT new -> phase34/exploratory.md, exploratory_N.jsonl
    python experiments/phase34.py --part check                  # the draws: no sample shares an array with another or with an earlier one; the error of each form -> phase34/draws_check.md
    python experiments/phase34.py --part runN --workers 3       # Part N, first step only, no search; resumable -> phase34/partN.jsonl
    python experiments/phase34.py --part run --workers 3        # Part F, per sample: run, analysis, candidates with `ext`; resumable -> phase34/{runs,analysis,candidates}.jsonl
    python experiments/phase34.py --part analysis               # -> phase34/summary.md and phase34/expectations.md
    add --trial to count, check, runN, run, analysis: the trial units on a trial seed index, written to phase34/trial/ (never read by the analysis)

THE RULE UNDER TEST (code: `symiv.extcf`; constant LEVEL_LM = 1e-4; `symiv.selection2` unchanged: LAMBDA = 50,
TAU = 0.1, LEVEL = 0.05)
-------------------------------------------------------------------------------------------------------------
P's first step is the control-function spline: the regression of y on a spline basis in t = log x, at the (J, q)
chosen by cross-validation, and on spline columns in the first-stage residuals v; its estimate is the part in t.
Call D the design matrix of that regression and r its residual.
  the products    for each regressor j and instrument k: v_j z_k and v_j (z_k^2 - 1), with v_j divided by its
                  standard deviation and z_k standardised, each product centred (2 d q columns, W)
  LM2             n times the R^2 of r on W residualised on D; reference chi2 with 2 d q degrees of freedom; it
                  "rejects" iff its p-value is below 1e-4 (0.01%)
  x2              the extended control function: the same regression with W among its controls; the part in t
  R3              the reported estimate: the S2 formula if V2 is positive (as in R2 of Phase 30); otherwise x2 if
                  LM2 rejects; otherwise the control-function spline
R3 is ONE rule (Q3 of Phase 33) and every constant is fixed: the level 1e-4, the products above, and the constants
of the distance rule. Where V2 is positive R3 is R2. R3 changes which nonparametric estimate is reported; it reports
no formula that V2 does not report and changes no verdict on a formula. The searches of P remain on the fitted
values of the UNEXTENDED control-function first step, exactly as in every earlier phase.
In Part N, which has no formulas, "the gated estimate" is x2 where LM2 rejects and the spline elsewhere.
Recorded and reported, NOT the rule under test: Q4 (`extcf.report4`): where LM2 rejects, the distance rule applied
with x2 in the place of the spline (S2 and V2 computed from dist_x2, same constants); elsewhere R2. One expectation
below (F5) is about Q4 and is marked secondary.

WHERE THE RULE COMES FROM, AND ITS LIMITS
-------------------------------------------------------------------------------------------------------------
- The extended regression has the very form by which the heteroskedastic cell of this project breaks the
  control-function condition: there the error is u exp(het zbar - het^2), so E[u | v, Z] is a function of v times
  a function of the instruments, and products of v and z are what the extension adds. The extension and the test
  were found in Phase 33 AFTER the heteroskedastic results of Phases 26 and 31 had been read. A confirmation on new
  draws of the same design shows that the finding was not an accident of those samples; it does not show that the
  rule helps under a failure of another form.
- The only other forms of failure in this phase are "even" and "sign" (below), both written by the author of the
  rule and both of the kind "a function of v times a function of Z". No failure of the control-function condition
  that is not of this kind is tested (for example an instrument that enters the structural error additively
  breaks the moments of P as well and is outside this project's designs).
- Inference after the pre-test is not addressed: no standard error, band or test is given for the estimate
  reported after LM2 has been consulted, and LM2 uses a chi-square reference with no account of the first stage
  being estimated or of the choice of (J, q) by cross-validation. Its level 1e-4 is a threshold of a rule, not a
  size.
- Mild heteroskedasticity is a KNOWN UNTESTED GAP, not an expectation: het = 0.1 is not in the design. In the
  exploration (phase33/nonpar.jsonl, n = 1,000, 108 draws) LM2 rejected at het = 0.1 in 14 draws (13%) and the gated
  estimate was farther from the law than the spline in 12 and closer in 2. At het = 0.25 and n = 500 (the
  exploratory draws of this phase, 54) LM2 rejected in 67% and the gated estimate was closer in 18 and farther in
  18. The rule is not expected to help there, and the expectations N2 and N3 are stated accordingly.
- The exploratory samples are used: the thresholds below were set with them in view.

BACKGROUND (exploration; not evidence). Three sources, all read before this file was written:
-------------------------------------------------------------------------------------------------------------
  [P33]  `phase33/nonpar.jsonl`: 108 draws per form at n = 1,000 (first step only), tag "phase33-explore".
  [X34]  `--part exploratory` of this file: 810 draws, every form x n in {500, 1,000, 2,000} x d x 27 laws x seed
         indices 0 and 1, under the tags "phase34-exploratory-<form>" (first step only) -> exploratory_N.jsonl.
  [USED] the candidate records of the design samples of Phases 26, 30 and 31 at n = 1,000 and first-stage
         coefficient 1: 540 heteroskedastic (het = 0.5) and 540 homoskedastic, with LM2 and x2 from
         `phase33/diag.jsonl` and `lm2.jsonl`. No sample with formulas exists at het = 0.25.
`--part exploratory` reproduces the values of [X34] and [USED] quoted below with the code that scores this phase
(phase34/exploratory.md).

EXPECTATIONS - written before this file was committed and before any sample of the design was drawn
-------------------------------------------------------------------------------------------------------------
"Error": function error in the sample, RMS(f_hat - f0)/sd(f0). "Within 0.2": error at most 0.2. "Closer",
"farther": by more than 1e-9; "no farther": not farther. "The spline": the control-function spline. "The original
selection": the formula P selects and reports. "Median": over the samples named. Shares are of samples.
Groups: A listed laws, B laws of the class on no list, C laws outside the class.

Part N (first step only; 648 samples per form, 216 per form and n):
  N1  hom: LM2 rejects in at most 6% of the samples.
        Seen: [X34] 8 of 162 (5%; 4%, 7%, 4% at n = 500, 1,000, 2,000); [P33] 2 of 108; [USED] 18 of 540 (3%).
  N2  het50, four parts: (a) at n in {1,000, 2,000} LM2 rejects in at least 95%; (b) at n in {1,000, 2,000} the
      gated estimate is closer than the spline in at least 90%; (c) at n = 500 LM2 rejects in at least 75%;
      (d) over all n the median error of the gated estimate is at most 0.80 times the spline's.
        Seen: [X34] (a) 108 of 108, (c) 49 of 54 (91%), closer in 156 and farther in 1 of 162, medians 0.151
        against 0.221 (ratio 0.68); [P33] rejects 108 of 108, closer 107, 0.142 against 0.213.
  N3  het25, at n in {1,000, 2,000}: (a) LM2 rejects in at least 75%; (b) the gated estimate is closer than the
      spline in at least 70%. Nothing is expected at n = 500 (reported, see the gap above).
        Seen: [X34] (a) 99 of 108 (92%; 87% at n = 1,000, 96% at 2,000), (b) 95 of 108 (88%); [P33] rejects 99 of
        108, closer 92, farther 7.
  N4  hom: the gated estimate is no farther than the spline in at least 94%. (The gated estimate differs from the
      spline only where LM2 rejects, so N4 follows from N1 if N1 is met; it can hold when N1 fails.)
        Seen: [X34] 154 of 162 (95%); [P33] 106 of 108.
  N5  even: the median error of the gated estimate is at most the spline's. A WEAK expectation that may fail: the
      margin seen was thin and at d = 3 with n <= 1,000 x2 was worse than the spline.
        Seen: [X34] 0.156 against 0.162, closer 125, farther 31 of 162, LM2 rejects in 96%; [P33] 0.158 against
        0.173, closer 87, farther 20 of 108.
  N6  sign: the gated estimate is closer than the spline in at least 90%.
        Seen: [X34] 162 of 162 (0.151 against 0.375); [P33] 108 of 108 (0.146 against 0.374).

Part F (the full procedure P; n = 1,000; 216 samples per cell, 72 per cell and group):
  F1  het50: R3 is closer than the spline in at least 90% of the samples.
        Seen: [USED] 535 of 540.
  F2  het50, group A, two parts: (a) the median error of R3 is at most 0.75 times the spline's; (b) R3 recovers at
      least half of the distance between the spline and the original selection: median(spline) - median(R3) >=
      0.5 x (median(spline) - median(original selection)).
        Seen: [USED] R3 0.095 (0.100 with x1 in Phase 33's Q1), spline 0.163, original selection 0.077: ratio
        0.58, recovery 0.79.
  F3  het50, group C, two parts: (a) R3 is a formula farther than 0.2 from the law in at most 5% of the samples;
      (b) the median error of R3 is at most the spline's.
        Seen: [USED] (a) 0 of 180, (b) 0.142 against 0.204.
  F4  hom, three parts: (a) LM2 rejects in at most 8% (the rate of N1 with the allowance 216 samples need);
      (b) the median error of R3 is at most that of R2, the same rule without the test, plus 0.005; (c) the median
      error of R3 is at most the spline's plus 0.02. (R3 is not expected to match the spline here: R2 already
      differs from it, in both directions, where V2 is positive; (b) is the statement about the test.)
        Seen: [USED] (a) 18 of 540 (3%); (b), (c) R3 0.102, R2 0.102, spline 0.094; R3 closer than the spline in
        93 and farther in 74, R2 closer in 93 and farther in 60.
  F5  SECONDARY, about Q4 and not about the rule under test. het50, the samples in which LM2 rejects and Q4
      reports a formula: at least 90% of those formulas are within 0.2. Not scored with fewer than 5.
        Seen: [USED] 111 of 112 (A 90 of 90, B 17 of 17, C 4 of 5).
  F6  A STATED SHORTFALL of the rule. het50, group A: R3 is farther from the law than the original selection in
      at least as many samples as it is closer. "MET" for F6 means that the SHORTFALL OCCURRED: a reader who
      believes the law to be on a list and doubts the control-function condition still does better with the
      formula P selects. "NOT MET" means that R3 did better than expected. F6 is not a success criterion of R3.
        Seen: [USED] closer 59, farther 97 of 180.
  F7  het25, group A: the median error of R3 is at most the spline's. A WEAK expectation on THIN ground: no sample
      with formulas at het = 0.25 had been seen; the only basis is the first step alone.
        Seen: [X34] het25, group A, gated 0.083 against 0.104 over all n; [P33] 0.081 against 0.095 at n = 1,000.

Each is a function of the records, coded in `N1` ... `F7` below with its threshold as a named constant, and written
by `--part analysis`; no reading is left open. An expectation with several parts is met iff every part is. They are
scored on the samples of the design that have a record; the number without one is reported. A part with no samples
has no verdict, and so has its expectation. Summary.md reports besides, not as expectations: every quantity above
by form or cell, n, d and group; x2 reported in every sample (no test); Q4 beside R3; R2 and the original selection.
-------------------------------------------------------------------------------------------------------------

WHAT IS FIXED (this file, `src/symiv/extcf.py` and the job files are committed before the first sample of the
design is drawn; `--part count` draws nothing; `--part exploratory` draws only its own 810 samples under the tags
"phase34-exploratory-<form>"; the trial uses the seed index 1,990,534, is written to phase34/trial/ and is not
read by the analysis):

The forms of the error (Part N; `draw_form`). zbar is the standardised sum of the instruments, u the homoskedastic
  structural error of `symiv.dgp.multi`, correlated with the first-stage shocks v.
    hom     e = u                                   (the cell "hom")
    het25   e = u exp(0.25 zbar - 0.0625)           (the cell "het" with het = 0.25)
    het50   e = u exp(0.5 zbar - 0.25)              (the cell "het" of Phases 26 and 31)
    even    e = u sqrt((1 + 2 zbar^2)/3)            (a variance even in zbar: the products v z alone miss it)
    sign    e = u tanh(2 zbar)/sqrt(mean(tanh(2 zbar)^2))   (the confounding changes sign with zbar)
  In all of them E[e | Z] = 0, so the moments of P are valid; in all but hom E[e | X, Z] is not a function of v
  alone. Every other parameter of the generator is at its default (first-stage coefficient 1).
Part N: 5 forms x n in {500, 1,000, 2,000} x d in {1, 2, 3} x 9 laws x 8 seed indices = 3,240 samples. Per sample
  (`n_task`): the draw, `extcf.fit_extended` (P's first step by `fit_control_function` with the work seed, LM2, x2),
  the two function errors. No formula and no search.
Part F: n = 1,000, the cells het50, het25 and hom x d in {1, 2, 3} x 9 laws x 8 seed indices = 648 samples and 1,944
  searches. Per sample: Phase 30's `sample_task` unchanged (Phase 26's run and analysis, Phase 29's candidate
  records with their `reproduced` checks), then `ext_record`: the sample is drawn again from its seed, the first
  step is refitted from the recorded work seed and checked against the record (`cf_ok`), LM2 and x2 are computed,
  the errors of x2 by the metrics of Phase 26, and every candidate's dist_x2. The candidate record carries these
  as `ext`; a sample is done when its candidate record has no error. P itself is that of Phase 26, as in Phases 30
  and 31: control-function spline first step, compositional library, three PySR searches on the first step's
  fitted values (40 iterations, maxsize 15), templates, GMM refits, the original rule, the identification report.
The laws: the 27 laws of `phase26/laws.json`, nine for each d (groups A, B, C: three each).
Samples: seed indices 28 .. 35 (Phases 26 and 27 used 0 .. 11, Phase 30 12 .. 19, Phase 31 20 .. 27) and tags no
  earlier phase used: "phase34-N-<form>" in Part N and "phase34-F-<cell>" in Part F. The generator of a sample is
  seeded by SHA-256 of "tag|law|cell|d|n|index|sample" (the fresh sample of Part F: "...|fresh"), with cell "hom"
  or "het" as the generator names it; the forms even and sign are homoskedastic draws under their own tags, so no
  two forms or cells share a draw. Refits, folds and splits use `derived_seed("phase34/work", index, law, cell, d,
  n)` in Part F and `derived_seed("phase34N/work", index, law, tag, d, n)` in Part N; the searches
  `derived_seed("phase34/search", index, law, cell, d, n, name)`. `--part count` verifies, without drawing, that
  the hashed and the derived seeds of both parts, of the trial and of the exploratory draws are distinct from one
  another and from those of every design and trial unit of Phases 26, 27, 30 and 31 and of the draws of
  `phase33_explore.py`. `--part check` draws every sample and verifies in addition that no two share their
  regressors, instruments, first-stage shocks or errors, none with a design sample of Phases 26, 27, 30, 31 or an
  exploratory draw of Phases 33 and 34, that instruments and errors of different samples are uncorrelated (bound
  7/sqrt(n); Phase 31 used 6/sqrt(n) on far fewer pairs), and that the error of each form is what the form says.
Code that is imported and not edited: `experiments/phase31.py` and through it `phase30.py`, `phase26.py`,
  `phase27.py`, `phase29_candidates.py`; `phase33_explore.py` (its constants and the readers of its records, for
  `count`, `check` and `exploratory` only); `src/symiv/selection2.py`. As Phases 30 and 31 do, this script replaces
  at run time the functions of the Phase 26 module that say which samples exist and how they are drawn (`units`,
  `key`, `draw`, `work_seed`, `search_seed`, `cache_file`) and its output folder, and in the Phase 30 module the
  list of samples and `sample_task`.
What differs from Phase 31: the rule scored (R3; S2, V2, R2 and the original rule are computed as before and
  reported); Part N; three cells in Part F in place of one; `ext` in the candidate records; the expectations.
Metrics: those of Phase 26 (`symiv.metrics_multi.multi_errors`) in Part F; the function error in Part N.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase31 as P31  # noqa: E402  (first: it imports phase30 -> phase26 -> phase25_common, which sets the thread variables)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase25_common as C  # noqa: E402
import phase33_explore as P33  # noqa: E402  (imported, not run: its constants and the readers of its records)
from symiv import extcf  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.multi import MULTI_DEFAULTS, hashed_seed, simulate_multi  # noqa: E402
from symiv.extcf import LEVEL_LM  # noqa: E402
from symiv.selection2 import LAMBDA, LEVEL, TAU  # noqa: E402

P30 = P31.P30
P26, P27, P29 = P30.P26, P30.P27, P30.P29

OUT_DIR = Path(__file__).parent / "phase34"
TAG = "phase34"  # the seed tags are "phase34-N-<form>" (Part N) and "phase34-F-<cell>" (Part F)
EXPLORE_TAG = "phase34-exploratory"  # the draws of `--part exploratory`: "phase34-exploratory-<form>"; never a design sample
DS = (1, 2, 3)
N_NS = (500, 1000, 2000)  # Part N
F_N = 1000  # Part F
FORMS = ("hom", "het25", "het50", "even", "sign")  # Part N
F_CELLS = ("het50", "het25", "hom")  # Part F
HET = {"hom": 0.0, "het25": 0.25, "het50": 0.5}
INDICES = tuple(range(28, 36))  # Phases 26 and 27 used 0 .. 11, Phase 30 12 .. 19, Phase 31 20 .. 27
EXPLORE_INDICES = (0, 1)
TRIAL_INDEX = P26.TRIAL_INDEX0 + 34  # 1,990,534; earlier trials used 1,990,500, 1,990,530 and 1,990,531
WITHIN, TIE = P30.WITHIN, P26.TIE
GROUPS = P26.GROUPS
INF = float("inf")

# The thresholds of the expectations (docstring). Shares are of samples; ratios are of medians of the function error.
N1_MAX_FIRE = 0.06        # hom: LM2 rejects in at most this share
N2_NS = (1000, 2000)      # het50: the sample sizes of the first two parts of N2
N2_MIN_FIRE = 0.95        # het50, n in N2_NS: LM2 rejects in at least this share
N2_MIN_CLOSER = 0.90      # het50, n in N2_NS: the gated estimate closer than the spline in at least this share
N2_MIN_FIRE_500 = 0.75    # het50, n = 500: LM2 rejects in at least this share
N2_MAX_RATIO = 0.80       # het50, all n: median of the gated estimate at most this times the spline's
N3_NS = (1000, 2000)      # het25: the sample sizes of N3
N3_MIN_FIRE = 0.75        # het25, n in N3_NS: LM2 rejects in at least this share
N3_MIN_CLOSER = 0.70      # het25, n in N3_NS: gated closer than the spline in at least this share
N4_MIN_NOFARTHER = 0.94   # hom: gated no farther than the spline in at least this share
N5_MAX_RATIO = 1.00       # even: median of the gated estimate at most this times the spline's
N6_MIN_CLOSER = 0.90      # sign: gated closer than the spline in at least this share
F1_MIN_CLOSER = 0.90      # het50: R3 closer than the spline in at least this share
F2_MAX_RATIO = 0.75       # het50, group A: median of R3 at most this times the spline's
F2_MIN_RECOVERY = 0.50    # het50, group A: R3 recovers at least this share of (median spline - median original selection)
F3_MAX_FAR = 0.05         # het50, group C: R3 is a formula farther than 0.2 in at most this share
F3_MAX_RATIO = 1.00       # het50, group C: median of R3 at most this times the spline's
F4_MAX_FIRE = 0.08        # hom: LM2 rejects in at most this share (216 samples; N1 has the same rate on 648 with 0.06)
F4_TOL_R2 = 0.005         # hom: median of R3 at most the median of R2 (the rule without the test) plus this
F4_TOL = 0.02             # hom: median of R3 at most the spline's plus this
F5_MIN_WITHIN = 0.90      # het50 (secondary, Q4): of the formulas Q4 reports where LM2 rejects, at least this share within 0.2
F5_MIN_POSITIVES = 5      # F5 is scored with at least this many such formulas
F7_MAX_RATIO = 1.00       # het25, group A: median of R3 at most this times the spline's

key = P30.key  # (d, law, n, cell, index, pi), with pi = None here: the samples of Part F
med, closer, fmt, pct = P30.med, P30.closer, P30.fmt, P30.pct
_result, _atleast = P30._result, P30._atleast


# ------------------------------------------------------------------ the design


def tag_n(form: str, explore: bool = False) -> str:
    return f"{EXPLORE_TAG}-{form}" if explore else f"{TAG}-N-{form}"


def tag_f(cell: str) -> str:
    return f"{TAG}-F-{cell}"


def unit_n(form: str, d: int, l: dict, n: int, index: int, explore: bool = False) -> dict:
    return dict(part="N", form=form, d=d, law=l["name"], group=l["group"], n=n, index=index, tag=tag_n(form, explore))


def key_n(u: dict) -> tuple:
    return (u["form"], u["d"], u["law"], u["n"], u["index"])


def units_n(trial: bool = False) -> list[dict]:
    """Part N. Seed indices are the outer loop. The trial, on the trial seed index: every form at every d, the first
    law of a group and a sample size that change from one to the next (15 samples)."""
    laws = {d: P26.laws(d) for d in DS}
    if trial:
        first = {d: {g: next(l for l in laws[d] if l["group"] == g) for g in GROUPS} for d in DS}
        return [unit_n(f, d, first[d][GROUPS[(i + j) % 3]], N_NS[(i + 2 * j) % 3], TRIAL_INDEX) for i, f in enumerate(FORMS) for j, d in enumerate(DS)]
    return [unit_n(f, d, l, n, i) for i in INDICES for f in FORMS for n in N_NS for d in DS for l in laws[d]]


def units_explore() -> list[dict]:
    """The draws of `--part exploratory`: every form, n, d and law on the seed indices 0 and 1, under their own tag."""
    return [unit_n(f, d, l, n, i, True) for i in EXPLORE_INDICES for f in FORMS for n in N_NS for d in DS for l in P26.laws(d)]


def unit(cell: str, d: int, l: dict, index: int) -> dict:
    return dict(d=d, law=l["name"], group=l["group"], n=F_N, cell=cell, index=index, original=False)


def units(trial: bool = False) -> list[dict]:
    """Part F. Seed indices are the outer loop, so an interrupted job leaves the cells, d and the laws balanced. The
    trial, on the trial seed index: in each cell the first law of a group at two values of d (6 samples)."""
    laws = {d: P26.laws(d) for d in DS}
    if trial:
        first = {d: {g: next(l for l in laws[d] if l["group"] == g) for g in GROUPS} for d in DS}
        return [unit(c, DS[(i + j) % 3], first[DS[(i + j) % 3]][GROUPS[(i + 2 * j) % 3]], TRIAL_INDEX) for i, c in enumerate(F_CELLS) for j in (0, 1)]
    return [unit(c, d, l, i) for i in INDICES for c in F_CELLS for d in DS for l in laws[d]]


def zbar_of(Z: np.ndarray) -> np.ndarray:
    """The standardised sum of the instruments, as `symiv.dgp.multi` defines it (k = 1 instrument per regressor)."""
    m = Z.shape[1]
    return Z.sum(axis=1) / np.sqrt(m * (1.0 + (m - 1) * MULTI_DEFAULTS["corr_z"]))


def scale_of(form: str, zbar: np.ndarray) -> np.ndarray:
    """The factor of the homoskedastic error in the forms `even` and `sign` (a function of the instruments alone)."""
    if form == "even":
        return np.sqrt((1.0 + 2.0 * zbar ** 2) / 3.0)
    if form == "sign":
        t = np.tanh(2.0 * zbar)
        return t / np.sqrt(np.mean(t ** 2))
    raise ValueError(form)


def draw_form(tag: str, law, n: int, index: int, form: str, purpose: str = "sample") -> dict:
    """One sample of a form: X, y, Z, the first-stage shocks v, the structural error e and f0 = law(X).
    hom, het25, het50: `simulate_multi` in its cells "hom" and "het" (het = 0.25 or 0.5): e = u exp(het zbar - het^2).
    even, sign: the homoskedastic draw of `simulate_multi` with its error u multiplied by `scale_of`."""
    if form in HET:
        s = simulate_multi(law, n, index, "hom", purpose=purpose, tag=tag) if form == "hom" else \
            simulate_multi(law, n, index, "het", purpose=purpose, tag=tag, het=HET[form])
        return dict(X=s.X, y=s.y, Z=s.Z, v=s.hidden["v"], e=s.hidden["u"], f0=np.asarray(law(s.X), float), seed_text=s.params["seed_text"], het=s.params["het"])
    s = simulate_multi(law, n, index, "hom", purpose=purpose, tag=tag)
    e = s.hidden["u"] * scale_of(form, zbar_of(s.Z))
    f0 = np.asarray(law(s.X), float)
    return dict(X=s.X, y=f0 + e, Z=s.Z, v=s.hidden["v"], e=e, f0=f0, seed_text=s.params["seed_text"], het=0.0)


def draw_n(u: dict) -> dict:
    law, _ = P26.get_law(u["d"], u["law"])
    return draw_form(u["tag"], law, u["n"], u["index"], u["form"])


def draw(u: dict):
    """Part F: the sample and the fresh sample of a unit, as `simulate_multi` objects (the form of Phase 26's `draw`)."""
    law, _ = P26.get_law(u["d"], u["law"])
    c = u["cell"]
    kw = dict(tag=tag_f(c)) if c == "hom" else dict(tag=tag_f(c), het=HET[c])
    dgp = "hom" if c == "hom" else "het"
    return simulate_multi(law, u["n"], u["index"], dgp, **kw), simulate_multi(law, u["n"], u["index"], dgp, purpose="fresh", **kw)


def work_seed(u: dict) -> int:
    return derived_seed("phase34/work", u["index"], u["law"], u["cell"], u["d"], u["n"])


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase34/search", u["index"], u["law"], u["cell"], u["d"], u["n"], name)


def work_seed_n(u: dict) -> int:
    return derived_seed("phase34N/work", u["index"], u["law"], u["tag"], u["d"], u["n"])


def cache_file(u: dict, trial: bool) -> Path:
    p = P26.out_dir(trial) / "search_cache"
    p.mkdir(exist_ok=True)
    return p / f"d{u['d']}_{u['law']}_n{u['n']}_{u['cell']}_{u['index']}.jsonl"


# ------------------------------------------------------------------ one sample of Part N


def n_task(u: dict) -> dict:
    """The first step alone: P's control-function spline, LM2 and the extended control function x2 (`symiv.extcf`),
    with their function errors RMS(f_hat - f0)/sd(f0) in the sample. No formula, no search."""
    warnings.filterwarnings("ignore")
    out = dict(u)
    try:
        t0 = time.time()
        s = draw_n(u)
        ws = work_seed_n(u)
        crit = multi_criterion(s["Z"])
        f = extcf.fit_extended(s["X"], s["y"], s["Z"], crit, seed=ws)
        f0 = s["f0"]
        sd0 = float(f0.std())
        v_cf, v_x = np.asarray(f.cf(s["X"]), float), np.asarray(f.xcf(s["X"]), float)
        out.update(seed_text=s["seed_text"], work_seed=ws, K=int(crit.A.shape[1]), lm2=f.lm2, df=f.df, pvalue=f.pvalue, rejects=f.rejects,
                   err_cf=float(np.sqrt(np.mean((v_cf - f0) ** 2)) / sd0), err_x2=float(np.sqrt(np.mean((v_x - f0) ** 2)) / sd0),
                   sd_cf=float(v_cf.std()), sd_x2=float(v_x.std()), sd_f0=sd0, cf_J=int(f.info["J"]), cf_q=int(f.info["q"]),
                   first_step_reproduced=bool(f.info["first_step_reproduced"]), secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run_n(us: list[dict], path: Path, workers: int, limit: int | None) -> int:
    """Resumable: the samples with a record without error are skipped. Returns 1 if a sample has no record at the end."""
    path.parent.mkdir(parents=True, exist_ok=True)
    done = {key_n(r) for r in P29.read(path) if "error" not in r}
    todo = [u for u in us if key_n(u) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  Part N: {len(todo)} samples to do ({len(done)} done), {workers} workers -> {path}", flush=True)
    t0, bad = time.time(), 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, fu in enumerate(as_completed([ex.submit(n_task, u) for u in todo]), 1):
            r = fu.result()
            P29.append(path, r)
            bad += "error" in r
            if "error" in r:
                print(f"  ERROR {key_n(r)}: {r['error'].strip().splitlines()[-1]}", flush=True)
            if i % 200 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  Part N pass done: {len(todo) - bad} written, {bad} with an error", flush=True)
    return 1 if bad else 0


def load_n(path: Path, us: list[dict]) -> list[dict]:
    want = {key_n(u) for u in us}
    recs = {key_n(r): r for r in P29.read(path) if "error" not in r}
    return [r for k, r in recs.items() if k in want]


# ------------------------------------------------------------------ one sample of Part F

_P30_sample_task = P31._P30["sample_task"]  # Phase 30's own (Phase 31 keeps it): Phase 26's run and analysis, Phase 29's candidate records


def ext_record(u: dict, c: dict) -> dict:
    """LM2 and x2 on the sample of a candidate record `c` (the sample is drawn again from its seed), the errors of x2
    by the metrics of Phase 26, and every candidate's dist_x2 (written into the candidates of `c`). Checks that the
    first step fitted here is that of the record (its sd over the sample and its function error, 1e-9 relative)."""
    t0 = time.time()
    d = u["d"]
    law, meta = P26.get_law(d, u["law"])
    s, fresh = draw(u)
    X, y = s.X, s.y
    f = extcf.fit_extended(X, y, s.Z, multi_criterion(s.Z), seed=c["work_seed"])
    v_cf, v_x = np.asarray(f.cf(X), float), np.asarray(f.xcf(X), float)
    sd_x = float(v_x.std())
    e_cf, e_x = P29.errors_of(f.cf, law, X, fresh.X, meta["kind"]), P29.errors_of(f.xcf, law, X, fresh.X, meta["kind"])
    for q in c["cands"]:
        if q.get("fitted") is not None and q.get("dist_cf") is not None:
            try:
                with np.errstate(all="ignore"):
                    v = np.broadcast_to(np.asarray(C.formula_function(q["fitted"], d)(X), dtype=float).reshape(-1), (len(X),))
                q["dist_x2"] = P29.dist(v, v_x, sd_x)
            except Exception:
                q["dist_x2_error"] = traceback.format_exc().strip().splitlines()[-1][:300]
    cf_ok = bool(P29.close(float(v_cf.std()), c["sd_cf"], P29.REL_ERR) and P29.close(e_cf.get("error"), c["cf"].get("error"), P29.REL_ERR)
                 and f.info["first_step_reproduced"] and s.params["seed_text"] == c.get("seed_text", s.params["seed_text"]))
    return dict(lm2=f.lm2, df=f.df, pvalue=f.pvalue, rejects=f.rejects, x2=e_x, sd_x2=sd_x, dist_cf_x2=P29.dist(v_x, v_cf, float(v_cf.std())),
                cf_ok=cf_ok, het=s.params["het"], seed_text=s.params["seed_text"], secs=time.time() - t0)


def sample_task(u: dict, trial: bool, r: dict | None, a: dict | None) -> dict:
    """Phase 30's `sample_task` (Phase 26's run and analysis, Phase 29's candidate records), then `ext_record`; the
    candidate record is labelled 34 and carries `ext`. If `ext_record` fails the candidate record carries the error,
    so that the sample is not counted as done."""
    out = _P30_sample_task(u, trial, r, a)
    c = out.get("cands")
    if c is not None:
        c["phase"] = 34
        if "error" not in c:
            try:
                c["ext"] = ext_record(u, c)
            except Exception:
                c["error"] = traceback.format_exc()
    return out


def configure() -> None:
    """Points Phase 26's functions at Part F of this design, and Phase 30's loop at its samples. Called at import when
    this file is the main program, so that the worker processes (spawned: they import the main program before they
    receive a task) are configured too."""
    P26.OUT_DIR = OUT_DIR
    P26.TAG = None  # Phase 26's `draw` is replaced; any other use of its tag would be an error
    P26.units = units
    P26.key = key
    P26.draw = draw
    P26.work_seed = work_seed
    P26.search_seed = search_seed
    P26.cache_file = cache_file
    P30.OUT_DIR = OUT_DIR
    P30.units = units  # read by Phase 30's `run_all` and `load`
    P30.sample_task = sample_task  # submitted by Phase 30's `run_all`


if __name__ in ("__main__", "__mp_main__"):
    configure()


# ------------------------------------------------------------------ count and check


def earlier_units() -> list[tuple[str, dict, tuple, tuple]]:
    """(tag, unit, work seed, search seeds) of every design and trial unit of Phases 26, 27, 30 and 31, by their own code."""
    out = list(P31.earlier_units())  # Phases 26, 27 and 30
    for trial in (False, True):
        for u in P31.units(trial):
            out.append((P31.TAG, u, P31.work_seed(u), tuple(P31.search_seed(u, g) for g in P26.SRC_C)))
    return out


def phase33_draws() -> list[tuple[str, dict]]:
    """(tag, unit) of the 108 homoskedastic draws under the 756 exploratory samples of `phase33_explore.py --part nonpar`."""
    return [(P33.NONPAR_TAG, dict(d=d, law=l["name"], cell="hom", n=1000, index=i)) for i in P33.NONPAR_SEEDS for d in DS for l in P26.laws(d)]


def _hashed(t: str, u: dict, p: str, cell: str | None = None) -> tuple[int, str]:
    return hashed_seed(t, u["law"], cell or u["cell"], u["d"], u["n"], u["index"], p)


def dgp_cell(name: str) -> str:
    """The cell name `simulate_multi` is called with, which is part of the seed text."""
    return "het" if name in ("het25", "het50") else "hom"


def own_seeds(trial: bool) -> tuple[list[tuple[int, str]], list[int]]:
    """(hashed seed, text) and derived seeds of this phase: the trial alone, or the design, the trial and the exploratory draws."""
    un = units_n(True) if trial else units_n(False) + units_n(True) + units_explore()
    uf = units(True) if trial else units(False) + units(True)
    hs = [_hashed(u["tag"], u, "sample", dgp_cell(u["form"])) for u in un]
    hs += [_hashed(tag_f(u["cell"]), u, p, dgp_cell(u["cell"])) for u in uf for p in ("sample", "fresh")]
    ds = [work_seed_n(u) for u in un] + [s for u in uf for s in (work_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    return hs, ds


def compare_seeds(trial: bool) -> tuple[bool, list[str]]:
    """No drawing: the hashed seeds and the derived seeds of this phase (the design of both parts, the trial and the
    exploratory draws together when the design is checked) against one another, against every design and trial unit
    of Phases 26, 27, 30 and 31, and against the exploratory draws of Phase 33."""
    hs, ds = own_seeds(trial)
    old = earlier_units()
    p33 = phase33_draws()
    hs_old = [_hashed(t, u, p) for t, u, _, _ in old for p in ("sample", "fresh")] + [_hashed(t, u, "sample") for t, u in p33]
    ds_old = [s for _, _, w, ss in old for s in (w, *ss)]
    texts, texts_old = {t for _, t in hs}, {t for _, t in hs_old}
    ok_h = all_distinct([h for h, _ in hs] + [h for h, _ in hs_old]) and len(texts) == len(hs)
    ok_d, ok_t = all_distinct(ds + ds_old), not (texts & texts_old)
    design_old = sorted({u["index"] for _, u, _, _ in old if u["index"] < P26.TRIAL_INDEX0})
    mine = sorted({u["index"] for u in units_n(False) + units(False)})
    lines = [f"- Hashed seeds: {len(hs)} of this phase" + ("" if trial else " (the design of Parts N and F, the trial and the exploratory draws)") +
             f" and {len(hs_old)} of the design and trial units of Phases 26, 27, 30 and 31 and of the exploratory draws of Phase 33 ({len(p33)}); "
             f"all distinct: **{ok_h}**; seed texts in common: {len(texts & texts_old)}.",
             f"- Derived seeds (work and searches): {len(ds)} of this phase and {len(ds_old)} of Phases 26, 27, 30 and 31; all distinct: **{ok_d}**. "
             f"(The exploratory draws of Phase 33 used the work seeds 330000 + index, which are not derived seeds: every derived seed is at least 10,000,000.)",
             f"- Seed indices of this phase's design: {mine}; of the designs of Phases 26, 27, 30 and 31: {design_old}; of their trials: "
             f"{sorted({u['index'] for _, u, _, _ in old if u['index'] >= P26.TRIAL_INDEX0})}; of this phase's trial: {sorted({u['index'] for u in units(True) + units_n(True)})}; "
             f"of this phase's exploratory draws: {sorted(set(EXPLORE_INDICES))} (tag `{EXPLORE_TAG}-<form>`); of Phase 33's: {sorted(set(P33.NONPAR_SEEDS))} (tag `{P33.NONPAR_TAG}`)."]
    ok_i = not (set(design_old) & set(mine)) and TRIAL_INDEX not in {u["index"] for _, u, _, _ in old}
    lines.append(f"- No seed index of this phase's design was used by the design of an earlier phase, and its trial index by no earlier trial: **{ok_i}**.")
    return ok_h and ok_d and ok_t and ok_i, lines


def count(trial: bool) -> None:
    un, uf = units_n(trial), units(trial)
    what = "trial" if trial else "design"
    print(f"Part N ({what}): {len(un)} samples, first step only, no search; forms {list(FORMS)}; n in {sorted({u['n'] for u in un})}; "
          f"laws per d: {[len(P26.laws(d)) for d in DS]}; seed indices: {sorted({u['index'] for u in un})}")
    for f in FORMS:
        print(f"  {f}:", {n: {d: sum(u["form"] == f and u["n"] == n and u["d"] == d for u in un) for d in DS} for n in N_NS})
    print(f"Part F ({what}): {len(uf)} samples, the procedure P with its searches; cells {list(F_CELLS)} (het = {[HET[c] for c in F_CELLS]}), n = {F_N:,}; "
          f"seed indices: {sorted({u['index'] for u in uf})}")
    for c in F_CELLS:
        print(f"  {c}:", {d: {g: sum(u["cell"] == c and u["d"] == d and u["group"] == g for u in uf) for g in GROUPS} for d in DS})
    print("searches:", 3 * len(uf))
    ok, lines = compare_seeds(trial)
    print("\n".join(lines))
    if not ok:
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    print("seeds distinct")


def _slope(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.polyfit(x, y, 1)[0])


def check_draws(trial: bool) -> None:
    """Draws every sample of both parts (and the fresh samples of Part F), every design sample of Phases 26, 27, 30 and
    31, the exploratory draws of Phase 33 and those of this phase; verifies that the seeds are distinct, that no two
    samples of this phase share an array and none with those earlier samples, that instruments and errors of different
    samples are not correlated, that the first-stage R^2 is near 1/2, and that the error of every form is what the
    form says. Raises if a check fails."""
    un, uf = units_n(trial), units(trial)
    what = "trial" if trial else "design"
    lines = [f"# Phase 34: the draws of the {what}", "",
             "Written by `experiments/phase34.py --part check`. No search and no estimate: the samples are drawn and compared, together with the "
             "design samples of Phases 26, 27, 30 and 31 and the exploratory draws of Phases 33 and 34.", ""]
    ok_seeds, sl = compare_seeds(trial)
    lines += sl
    h = lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    sig = {k: set() for k in ("X", "Z", "v", "u")}
    first: dict[int, dict[str, list]] = {}
    fs_r2: list[float] = []
    stats: dict[str, dict[str, list]] = {}
    m = 0
    ok_cell = True

    def take(form: str, X, Z, v, e, n: int, het: float) -> None:
        nonlocal m, ok_cell
        m += 1
        ok_cell &= len(e) == n and het == HET.get(form, 0.0)
        for k, a in (("X", X), ("Z", Z), ("v", v), ("u", e)):
            sig[k].add(h(a))
        g = first.setdefault(n, {"Z": [], "u": []})
        g["Z"].append(Z[:, 0])
        g["u"].append(e)
        lx = np.log(X[:, 0])
        Zc = np.column_stack([np.ones(len(lx)), Z[:, 0]])
        res = lx - Zc @ np.linalg.lstsq(Zc, lx, rcond=None)[0]
        fs_r2.append(1.0 - res.var() / lx.var())
        zb = zbar_of(Z)
        st = stats.setdefault(form, {"slope_z": [], "slope_g": [], "corr_z": [], "conf": []})
        le = np.log(np.abs(e))
        st["slope_z"].append(_slope(zb, le))
        st["corr_z"].append(float(np.corrcoef(zb, e)[0, 1]))
        if form in ("even", "sign"):
            st["slope_g"].append(_slope(np.log(np.abs(scale_of(form, zb))), le))
        if form == "sign":
            st["conf"].append(float(np.corrcoef(e * np.sign(zb), v.sum(axis=1))[0, 1]))

    for u in un:
        s = draw_n(u)
        take(u["form"], s["X"], s["Z"], s["v"], s["e"], u["n"], s["het"])
    for u in uf:
        for s in draw(u):
            take(u["cell"], s.X, s.Z, s.hidden["v"], s.hidden["u"], u["n"], s.params["het"])
    ok_arrays = all(len(v) == m for v in sig.values())
    lines.append(f"- Every sample has the size and the heteroskedasticity parameter of its unit ({len(un)} of Part N, {2 * len(uf)} samples and fresh "
                 f"samples of Part F): **{ok_cell}**.")
    for k, lab in (("X", "regressors X"), ("Z", "instruments Z"), ("v", "first-stage shocks v"), ("u", "structural errors")):
        lines.append(f"- {lab}: {len(sig[k])} distinct arrays among {m} samples of this phase: **{len(sig[k]) == m}**.")
    old_sig = {k: set() for k in sig}
    m_old: dict[str, int] = {}

    def old(name: str, X, Z, v, e) -> None:
        m_old[name] = m_old.get(name, 0) + 1
        for k, a in (("X", X), ("Z", Z), ("v", v), ("u", e)):
            old_sig[k].add(h(a))

    for t, u, _, _ in earlier_units():
        if u["index"] >= P26.TRIAL_INDEX0:
            continue
        law, _ = P26.get_law(u["d"], u["law"])
        par = {} if u.get("pi") is None else {"pi": u["pi"]}
        for p in ("sample", "fresh"):
            s = simulate_multi(law, u["n"], u["index"], u["cell"], purpose=p, tag=t, **par)
            old(t[:7], s.X, s.Z, s.hidden["v"], s.hidden["u"])
    for t, u in phase33_draws():
        law, _ = P26.get_law(u["d"], u["law"])
        s = simulate_multi(law, u["n"], u["index"], "hom", tag=t)
        old("phase33", s.X, s.Z, s.hidden["v"], s.hidden["u"])
    if not trial:
        for u in units_explore():
            s = draw_n(u)
            old("phase34 exploratory", s["X"], s["Z"], s["v"], s["e"])
    common = {k: len(sig[k] & old_sig[k]) for k in sig}
    ok_old = not any(common.values()) and {"phase26", "phase27", "phase30", "phase31", "phase33"} <= set(m_old)
    lines.append(f"- Arrays in common with the {sum(m_old.values())} earlier samples regenerated here ("
                 + ", ".join(f"{v} of {k}" for k, v in sorted(m_old.items())) +
                 f"): X {common['X']}, Z {common['Z']}, v {common['v']}, errors {common['u']}: **{ok_old}**.")
    ok_corr = True
    for n in sorted(first):
        k = len(first[n]["Z"])
        if k < 2:
            continue
        off = ~np.eye(k, dtype=bool)
        mz, mu = (float(np.abs(np.corrcoef(np.array(first[n][a]))[off]).max()) for a in ("Z", "u"))
        bound = 7.0 / np.sqrt(n)
        ok = mz < bound and mu < bound
        ok_corr &= ok
        lines.append(f"- n = {n:,}: {k} samples; largest absolute correlation between the first instruments of two samples {mz:.3f}, between their "
                     f"errors {mu:.3f} (bound 7/sqrt(n) = {bound:.3f}): **{ok}**.")
    ok_r2 = abs(float(np.mean(fs_r2)) - P27.r2(1.0)) < (0.02 if len(fs_r2) >= 50 else 0.08)
    lines.append(f"- First-stage R^2 of log x0 on its instrument, mean over {len(fs_r2)} draws {np.mean(fs_r2):.4f} "
                 f"(min {min(fs_r2):.4f}, max {max(fs_r2):.4f}); pi^2/(pi^2+1) = {P27.r2(1.0):.4f}: **{ok_r2}**.")
    ok_form = True
    for form in FORMS:
        st = stats.get(form)
        if not st:
            continue
        k = len(st["slope_z"])
        wide = k < 50
        sz, cz = float(np.mean(st["slope_z"])), float(np.mean(st["corr_z"]))
        if form in HET:
            ok = abs(sz - HET[form]) < (0.15 if wide else 0.03) and abs(cz) < (0.15 if wide else 0.03)
            lines.append(f"- `{form}` ({k} draws): slope of ln|e| on zbar, mean {sz:.4f} (het = {HET[form]:g}); correlation of e with zbar, mean {cz:+.4f}: **{ok}**.")
        else:
            sg = float(np.mean(st["slope_g"]))
            ok = abs(sg - 1.0) < (0.4 if wide else 0.1) and abs(cz) < (0.15 if wide else 0.03)
            txt = f"- `{form}` ({k} draws): slope of ln|e| on the log of the factor of the form, mean {sg:.4f} (1 by construction); correlation of e with zbar, mean {cz:+.4f}"
            if form == "even":
                ok &= abs(sz) < (0.15 if wide else 0.03)
                txt += f"; slope of ln|e| on zbar, mean {sz:+.4f} (0: the variance is even in zbar)"
            else:
                cc = float(np.mean(st["conf"]))
                ok &= cc > 0.5
                txt += f"; correlation of e sign(zbar) with the sum of the first-stage shocks, mean {cc:.4f} (the confounding changes sign with zbar)"
            lines.append(txt + f": **{ok}**.")
        ok_form &= ok
    P26.out_dir(trial).joinpath("draws_check.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if not (ok_seeds and ok_cell and ok_arrays and ok_old and ok_corr and ok_r2 and ok_form):
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")
    print("check passed")


# ------------------------------------------------------------------ R3 and Q4 on the candidate records of Part F


def evaluate(r: dict) -> dict:
    """One candidate record of Part F -> Phase 30's `evaluate` (S2, V2, R2 and the errors), the verdict of P, and with
    the record's `ext`: whether LM2 rejects, the error of x2, R3 and Q4 by `symiv.extcf`."""
    e = P30.evaluate(r)
    x = r["ext"]
    e["cell"] = r["cell"]
    e["p_pos"] = bool((r.get("verdict") or {}).get("positive"))
    e["rejects"] = extcf.rejects(x["lm2"], x["df"])
    e["x2"] = P30._e(x["x2"])
    kind, c = extcf.report3(r["cands"], r["n"], r["K"], e["rejects"])
    e["r3_kind"] = kind
    e["r3"] = P30._e(c) if kind == "formula" else (e["x2"] if kind == "xcf" else e["cf"])
    kind4, c4 = extcf.report4(r["cands"], r["n"], r["K"], e["rejects"])
    e["q4_kind"] = kind4
    e["q4"] = P30._e(c4) if kind4 == "formula" else (e["x2"] if kind4 == "xcf" else e["cf"])
    e["ext_ok"] = bool(x.get("cf_ok", True))
    return e


def sub(E: list[dict], cell: str | None = None, group: str | None = None, d: int | None = None) -> list[dict]:
    return [e for e in E if (cell is None or e["cell"] == cell) and (group is None or e["group"] in group) and (d is None or e["d"] == d)]


def subn(R: list[dict], form: str | None = None, n=None, d: int | None = None, group: str | None = None) -> list[dict]:
    ns = None if n is None else (n if isinstance(n, tuple) else (n,))
    return [r for r in R if (form is None or r["form"] == form) and (ns is None or r["n"] in ns) and (d is None or r["d"] == d)
            and (group is None or r["group"] in group)]


def gated(r: dict) -> float:
    """Part N: x2 where LM2 rejects, the spline elsewhere (R3 without formulas)."""
    return r["err_x2"] if r["rejects"] else r["err_cf"]


def _med(v) -> float:
    v = list(v)
    return statistics.median(v) if v else float("nan")


# ------------------------------------------------------------------ the expectations


def _share(k: int, n: int, at_most: float):
    return None if n == 0 else k <= at_most * n


def _ratio(a: float, b: float, at_most: float, plus: float = 0.0):
    return None if (a != a or b != b) else a <= at_most * b + plus


def N1(R, E):
    rs = subn(R, "hom")
    k = sum(r["rejects"] for r in rs)
    notes = [f"n = {n:,}: {pct(sum(r['rejects'] for r in subn(R, 'hom', n)), len(subn(R, 'hom', n)))}" for n in N_NS]
    return _result([(f"Part N, hom: LM2 rejects in <= {N1_MAX_FIRE:.0%}: {pct(k, len(rs))}", _share(k, len(rs), N1_MAX_FIRE))], notes)


def N2(R, E):
    rs, al = subn(R, "het50", N2_NS), subn(R, "het50")
    k, c = sum(r["rejects"] for r in rs), sum(closer(gated(r), r["err_cf"]) for r in rs)
    a, b = _med(gated(r) for r in al), _med(r["err_cf"] for r in al)
    r5 = subn(R, "het50", 500)
    k5 = sum(r["rejects"] for r in r5)
    notes = [f"n = {n:,}: LM2 rejects in {pct(sum(r['rejects'] for r in subn(R, 'het50', n)), len(subn(R, 'het50', n)))}; gated closer than the spline in "
             f"{pct(sum(closer(gated(r), r['err_cf']) for r in subn(R, 'het50', n)), len(subn(R, 'het50', n)))}; medians "
             f"{fmt(_med(gated(r) for r in subn(R, 'het50', n)))} against {fmt(_med(r['err_cf'] for r in subn(R, 'het50', n)))}" for n in N_NS]
    return _result([(f"Part N, het50, n in {N2_NS}: LM2 rejects in >= {N2_MIN_FIRE:.0%}: {pct(k, len(rs))}", _atleast(k, len(rs), N2_MIN_FIRE)),
                    (f"Part N, het50, n in {N2_NS}: gated closer than the spline in >= {N2_MIN_CLOSER:.0%}: {pct(c, len(rs))}", _atleast(c, len(rs), N2_MIN_CLOSER)),
                    (f"Part N, het50, n = 500: LM2 rejects in >= {N2_MIN_FIRE_500:.0%}: {pct(k5, len(r5))}", _atleast(k5, len(r5), N2_MIN_FIRE_500)),
                    (f"Part N, het50, all n: median gated {fmt(a)} <= {N2_MAX_RATIO:g} x median spline {fmt(b)}", _ratio(a, b, N2_MAX_RATIO))], notes)


def N3(R, E):
    rs = subn(R, "het25", N3_NS)
    k, c = sum(r["rejects"] for r in rs), sum(closer(gated(r), r["err_cf"]) for r in rs)
    notes = [f"n = {n:,}: LM2 rejects in {pct(sum(r['rejects'] for r in subn(R, 'het25', n)), len(subn(R, 'het25', n)))}; gated closer than the spline in "
             f"{pct(sum(closer(gated(r), r['err_cf']) for r in subn(R, 'het25', n)), len(subn(R, 'het25', n)))}; medians "
             f"{fmt(_med(gated(r) for r in subn(R, 'het25', n)))} against {fmt(_med(r['err_cf'] for r in subn(R, 'het25', n)))}" for n in N_NS]
    return _result([(f"Part N, het25, n in {N3_NS}: LM2 rejects in >= {N3_MIN_FIRE:.0%}: {pct(k, len(rs))}", _atleast(k, len(rs), N3_MIN_FIRE)),
                    (f"Part N, het25, n in {N3_NS}: gated closer than the spline in >= {N3_MIN_CLOSER:.0%}: {pct(c, len(rs))}", _atleast(c, len(rs), N3_MIN_CLOSER))], notes)


def N4(R, E):
    rs = subn(R, "hom")
    k = sum(not closer(r["err_cf"], gated(r)) for r in rs)
    notes = [f"medians: gated {fmt(_med(gated(r) for r in rs))}, spline {fmt(_med(r['err_cf'] for r in rs))}, x2 in every sample {fmt(_med(r['err_x2'] for r in rs))}"]
    return _result([(f"Part N, hom: gated no farther than the spline in >= {N4_MIN_NOFARTHER:.0%}: {pct(k, len(rs))}", _atleast(k, len(rs), N4_MIN_NOFARTHER))], notes)


def N5(R, E):
    rs = subn(R, "even")
    a, b = _med(gated(r) for r in rs), _med(r["err_cf"] for r in rs)
    notes = [f"LM2 rejects in {pct(sum(r['rejects'] for r in rs), len(rs))}; gated closer than the spline in {sum(closer(gated(r), r['err_cf']) for r in rs)}, "
             f"farther in {sum(closer(r['err_cf'], gated(r)) for r in rs)}",
             "a weak expectation: the margin in the exploration was thin"]
    return _result([(f"Part N, even: median gated {fmt(a)} <= {N5_MAX_RATIO:g} x median spline {fmt(b)}", _ratio(a, b, N5_MAX_RATIO))], notes)


def N6(R, E):
    rs = subn(R, "sign")
    c = sum(closer(gated(r), r["err_cf"]) for r in rs)
    notes = [f"LM2 rejects in {pct(sum(r['rejects'] for r in rs), len(rs))}; medians: gated {fmt(_med(gated(r) for r in rs))}, spline {fmt(_med(r['err_cf'] for r in rs))}"]
    return _result([(f"Part N, sign: gated closer than the spline in >= {N6_MIN_CLOSER:.0%}: {pct(c, len(rs))}", _atleast(c, len(rs), N6_MIN_CLOSER))], notes)


def F1(R, E):
    es = sub(E, "het50")
    c = sum(closer(e["r3"], e["cf"]) for e in es)
    notes = [f"group {g}: {pct(sum(closer(e['r3'], e['cf']) for e in sub(E, 'het50', g)), len(sub(E, 'het50', g)))}" for g in GROUPS]
    notes.append(f"LM2 rejects in {pct(sum(e['rejects'] for e in es), len(es))}")
    return _result([(f"Part F, het50: R3 closer than the spline in >= {F1_MIN_CLOSER:.0%}: {pct(c, len(es))}", _atleast(c, len(es), F1_MIN_CLOSER))], notes)


def F2(R, E):
    es = sub(E, "het50", "A")
    a, b, p = _med(e["r3"] for e in es), _med(e["cf"] for e in es), _med(e["orig"] for e in es)
    rec = None if not es else (b - a) >= F2_MIN_RECOVERY * (b - p)
    return _result([(f"Part F, het50, group A: median R3 {fmt(a)} <= {F2_MAX_RATIO:g} x median spline {fmt(b)}", _ratio(a, b, F2_MAX_RATIO)),
                    (f"Part F, het50, group A: median spline - median R3 >= {F2_MIN_RECOVERY:g} x (median spline - median original selection {fmt(p)})", rec)])


def F3(R, E):
    es = sub(E, "het50", "C")
    k = sum(e["r3_kind"] == "formula" and e["r3"] > WITHIN for e in es)
    a, b = _med(e["r3"] for e in es), _med(e["cf"] for e in es)
    return _result([(f"Part F, het50, group C: R3 a formula farther than 0.2 in <= {F3_MAX_FAR:.0%}: {pct(k, len(es))}", _share(k, len(es), F3_MAX_FAR)),
                    (f"Part F, het50, group C: median R3 {fmt(a)} <= {F3_MAX_RATIO:g} x median spline {fmt(b)}", _ratio(a, b, F3_MAX_RATIO))])


def F4(R, E):
    es = sub(E, "hom")
    k = sum(e["rejects"] for e in es)
    a, b, r2 = _med(e["r3"] for e in es), _med(e["cf"] for e in es), _med(e["r2"] for e in es)
    notes = [f"R3 closer than the spline in {sum(closer(e['r3'], e['cf']) for e in es)}, farther in {sum(closer(e['cf'], e['r3']) for e in es)}; "
             f"R2 (the rule without the gate): median {fmt(_med(e['r2'] for e in es))}, closer in {sum(closer(e['r2'], e['cf']) for e in es)}, farther in "
             f"{sum(closer(e['cf'], e['r2']) for e in es)}"]
    return _result([(f"Part F, hom: LM2 rejects in <= {F4_MAX_FIRE:.0%}: {pct(k, len(es))}", _share(k, len(es), F4_MAX_FIRE)),
                    (f"Part F, hom: median R3 {fmt(a)} <= median R2 {fmt(r2)} + {F4_TOL_R2:g}", _ratio(a, r2, 1.0, F4_TOL_R2)),
                    (f"Part F, hom: median R3 {fmt(a)} <= median spline {fmt(b)} + {F4_TOL:g}", _ratio(a, b, 1.0, F4_TOL))], notes)


def F5(R, E):
    pos = [e for e in sub(E, "het50") if e["rejects"] and e["q4_kind"] == "formula"]
    k = sum(e["q4"] <= WITHIN for e in pos)
    few = len(pos) < F5_MIN_POSITIVES
    notes = ["SECONDARY: about Q4 (the distance rule on x2 where LM2 rejects), which is recorded and is not the rule under test"]
    notes += [f"group {g}: {sum(e['q4'] <= WITHIN for e in pos if e['group'] == g)} of {sum(e['group'] == g for e in pos)} within 0.2" for g in GROUPS]
    return _result([(f"Part F, het50, LM2 rejects: formulas reported by Q4 within 0.2 in >= {F5_MIN_WITHIN:.0%}: {pct(k, len(pos))}"
                     + (f"; fewer than {F5_MIN_POSITIVES} such formulas" if few else ""), None if few else _atleast(k, len(pos), F5_MIN_WITHIN))], notes)


def F6(R, E):
    es = sub(E, "het50", "A")
    c, f = sum(closer(e["r3"], e["orig"]) for e in es), sum(closer(e["orig"], e["r3"]) for e in es)
    notes = ["A STATED SHORTFALL of the rule: MET means that the shortfall occurred (R3 was farther from the law than the formula P selects at least as "
             "often as it was closer); NOT MET means that R3 did better than expected",
             f"medians: R3 {fmt(_med(e['r3'] for e in es))}, original selection {fmt(_med(e['orig'] for e in es))}, spline {fmt(_med(e['cf'] for e in es))}"]
    return _result([(f"Part F, het50, group A ({len(es)} samples): R3 closer than the original selection in {c}, farther in {f}; farther >= closer",
                     None if not es else f >= c)], notes)


def F7(R, E):
    es = sub(E, "het25", "A")
    a, b = _med(e["r3"] for e in es), _med(e["cf"] for e in es)
    notes = [f"LM2 rejects in {pct(sum(e['rejects'] for e in es), len(es))}; R3 closer than the spline in {sum(closer(e['r3'], e['cf']) for e in es)}, farther in "
             f"{sum(closer(e['cf'], e['r3']) for e in es)}; median original selection {fmt(_med(e['orig'] for e in es))}",
             "a weak expectation: no sample with formulas at het = 0.25 had been seen when it was written"]
    return _result([(f"Part F, het25, group A: median R3 {fmt(a)} <= {F7_MAX_RATIO:g} x median spline {fmt(b)}", _ratio(a, b, F7_MAX_RATIO))], notes)


EXPECTATIONS = (N1, N2, N3, N4, N5, N6, F1, F2, F3, F4, F5, F6, F7)


def expectation_lines(R: list[dict], E: list[dict], only: str = "NF") -> list[str]:
    L = []
    for f in EXPECTATIONS:
        if f.__name__[0] not in only:
            continue
        r = f(R, E)
        L.append(f"## {f.__name__}: {'MET' if r['met'] else ('NOT MET' if r['met'] is False else 'no verdict')}")
        L += [f"- {s}: {'yes' if ok else ('no' if ok is False else 'not scored')}" for s, ok in r["parts"]] + [f"- {x}" for x in r["notes"]] + [""]
    return L


# ------------------------------------------------------------------ the tables (not expectations)


def n_table(R: list[dict]) -> list[str]:
    L = ["| form | n | d | samples | LM2 rejects | median error: spline | x2 | gated | gated closer / farther than spline | x2 closer / farther than spline |", "|" + "---|" * 10]

    def line(name, n, d, rs):
        if rs:
            L.append(f"| {name} | {n} | {d} | {len(rs)} | {pct(sum(r['rejects'] for r in rs), len(rs))} | {fmt(_med(r['err_cf'] for r in rs))} | "
                     f"{fmt(_med(r['err_x2'] for r in rs))} | {fmt(_med(gated(r) for r in rs))} | "
                     f"{sum(closer(gated(r), r['err_cf']) for r in rs)} / {sum(closer(r['err_cf'], gated(r)) for r in rs)} | "
                     f"{sum(closer(r['err_x2'], r['err_cf']) for r in rs)} / {sum(closer(r['err_cf'], r['err_x2']) for r in rs)} |")

    for f in FORMS:
        for n in N_NS:
            for d in DS:
                line(f, f"{n:,}", d, subn(R, f, n, d))
            line(f, f"{n:,}", "all", subn(R, f, n))
        for g in GROUPS:
            line(f"{f}, group {g}", "all", "all", subn(R, f, group=g))
        line(f"**{f}**", "all", "all", subn(R, f))
    return L if len(L) > 2 else ["(no samples)"]


def f_table(E: list[dict]) -> list[str]:
    L = ["| samples of | samples | V2 positive | of which within 0.2 | LM2 rejects | R3: formula / x2 / spline | median error: R3 | R2 | spline | x2 | original selection | S2 "
         "| R3 closer / farther than spline | R3 closer / farther than original | R3 a formula beyond 0.2 |", "|" + "---|" * 15]

    def line(name, es):
        if es:
            pos = [e for e in es if e["pos"]]
            L.append(f"| {name} | {len(es)} | {pct(len(pos), len(es))} | {pct(sum(e['s2'] <= WITHIN for e in pos), len(pos))} | {pct(sum(e['rejects'] for e in es), len(es))} | "
                     f"{sum(e['r3_kind'] == 'formula' for e in es)} / {sum(e['r3_kind'] == 'xcf' for e in es)} / {sum(e['r3_kind'] == 'spline' for e in es)} | "
                     f"{fmt(_med(e['r3'] for e in es))} | {fmt(_med(e['r2'] for e in es))} | {fmt(_med(e['cf'] for e in es))} | {fmt(_med(e['x2'] for e in es))} | "
                     f"{fmt(_med(e['orig'] for e in es))} | {fmt(_med(e['s2'] for e in es))} | "
                     f"{sum(closer(e['r3'], e['cf']) for e in es)} / {sum(closer(e['cf'], e['r3']) for e in es)} | "
                     f"{sum(closer(e['r3'], e['orig']) for e in es)} / {sum(closer(e['orig'], e['r3']) for e in es)} | "
                     f"{sum(e['r3_kind'] == 'formula' and e['r3'] > WITHIN for e in es)} |")

    for c in F_CELLS:
        for g in GROUPS:
            for d in DS:
                line(f"{c}, group {g}, d = {d}", sub(E, c, g, d))
            line(f"{c}, group {g}", sub(E, c, g))
        line(f"**{c}, all groups**", sub(E, c))
    return L if len(L) > 2 else ["(no samples)"]


def q4_table(E: list[dict]) -> list[str]:
    L = ["| samples of | samples | LM2 rejects | Q4: formula / x2 / spline | formulas where LM2 rejects | of which within 0.2 | median error: Q4 | R3 | spline "
         "| Q4 closer / farther than spline | Q4 closer / farther than R3 |", "|" + "---|" * 11]
    for c in F_CELLS:
        for name, es in [(f"{c}, group {g}", sub(E, c, g)) for g in GROUPS] + [(f"**{c}, all groups**", sub(E, c))]:
            if es:
                pos = [e for e in es if e["rejects"] and e["q4_kind"] == "formula"]
                L.append(f"| {name} | {len(es)} | {pct(sum(e['rejects'] for e in es), len(es))} | "
                         f"{sum(e['q4_kind'] == 'formula' for e in es)} / {sum(e['q4_kind'] == 'xcf' for e in es)} / {sum(e['q4_kind'] == 'spline' for e in es)} | "
                         f"{len(pos)} | {pct(sum(e['q4'] <= WITHIN for e in pos), len(pos))} | {fmt(_med(e['q4'] for e in es))} | {fmt(_med(e['r3'] for e in es))} | "
                         f"{fmt(_med(e['cf'] for e in es))} | {sum(closer(e['q4'], e['cf']) for e in es)} / {sum(closer(e['cf'], e['q4']) for e in es)} | "
                         f"{sum(closer(e['q4'], e['r3']) for e in es)} / {sum(closer(e['r3'], e['q4']) for e in es)} |")
    return L if len(L) > 2 else ["(no samples)"]


LEGEND = ("Errors: function error RMS(f_hat - f0)/sd(f0) in the sample. Spline: the control-function spline, P's first step. x2: the extended control "
          f"function. LM2 rejects: its chi-square p-value is below {LEVEL_LM:g}. Gated (Part N): x2 where LM2 rejects, the spline elsewhere. S2, V2, R2: the "
          "distance rule of `symiv.selection2` (R2: the S2 formula if V2 is positive, otherwise the spline). R3, the rule under test: the S2 formula if V2 is "
          "positive, otherwise x2 if LM2 rejects and the spline if not. Q4 (recorded, not the rule under test): R2 where LM2 does not reject; where it rejects, "
          "the distance rule with x2 as the first step. Original selection: the formula P selects. Closer and farther: by more than 1e-9.")


def analysis(trial: bool) -> None:
    od = P26.out_dir(trial)
    R = load_n(od / "partN.jsonl", units_n(trial))
    rows = [r for r in P30.load(trial) if "ext" in r]
    E = [evaluate(r) for r in rows]
    nn, nf = len(units_n(trial)), len(units(trial))
    what = "trial" if trial else "design"
    mark = " — TRIAL seeds, not evidence" if trial else ""
    state = (f"Part N: {len(R)} of the {nn} samples of the {what} have a record. Part F: {len(E)} of the {nf} samples of the {what} have a candidate record."
             + ("" if (len(R) == nn and len(E) == nf) else f" **{nn - len(R)} samples of Part N and {nf - len(E)} of Part F have none: the records are incomplete.**"))
    cmd = f"`experiments/phase34.py --part analysis{' --trial' if trial else ''}`"
    X = [f"# Phase 34: the expectations{mark}", "", f"Scored by {cmd}. {state}",
         f"The rule under test: R3 of `symiv.extcf` (LEVEL_LM = {LEVEL_LM:g}) on the distance rule of `symiv.selection2` (LAMBDA = {LAMBDA:g}, TAU = {TAU:g}, "
         f"LEVEL = {LEVEL:g}). F5 is secondary and about Q4. F6 is a stated shortfall: MET means that the shortfall occurred.", ""] + expectation_lines(R, E)
    (od / "expectations.md").write_text("\n".join(X) + "\n", encoding="utf-8")
    runs_all, ana_all, cands_all, n_all = (P29.read(od / f) for f in ("runs.jsonl", "analysis.jsonl", "candidates.jsonl", "partN.jsonl"))
    S = [f"# Phase 34: the extended control function behind a test of the control-function condition, on new samples{mark}", "", f"Written by {cmd}. {state}",
         LEGEND + " The expectations are in expectations.md; the tables below are not expectations.", "",
         "## Part N: the first step alone (no formula, no search)", ""] + n_table(R) + ["",
         "## Part F: the procedure P with its searches, the distance rule and R3", ""] + f_table(E) + ["",
         "## Part F: Q4, recorded and not the rule under test (F5, secondary, is about its formulas where LM2 rejects in het50)", ""] + q4_table(E) + ["",
         "## Part F: the distance rule and the verdict of P on the same samples (the tables of Phase 31, by cell)", ""]
    for c in F_CELLS:
        es = sub(E, c)
        if es:
            blocks = [(f"{c}, group {g}", sub(E, c, g)) for g in GROUPS] + [(f"{c}, all groups", es)]
            S += [f"### {c}", ""] + P30.table(blocks) + [""] + P31.p_table(blocks) + [""]
    S += ["## Records", "",
          f"- Part N: records with an error: {sum('error' in r for r in n_all)} of {len(n_all)}; samples of the {what} without a record: {nn - len(R)}; "
          f"records in which the regression of `symiv.extcf` reproduces the first step: {sum(bool(r['first_step_reproduced']) for r in R)} of {len(R)}",
          f"- Part F: run records with an error: {sum('error' in r for r in runs_all)} of {len(runs_all)}; analysis records with an exception: "
          f"{sum('exception' in r for r in ana_all)} of {len(ana_all)}; candidate records with an error: {sum('error' in r for r in cands_all)} of {len(cands_all)}",
          f"- Part F: samples of the {what} without a candidate record: {nf - len(E)}",
          f"- Part F: candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula "
          f"and of the first step against the analysis record): {sum(bool(e['reproduced']) for e in E)} of {len(E)}; records in which the first step fitted "
          f"for LM2 and x2 is that of the record: {sum(e['ext_ok'] for e in E)} of {len(E)}",
          f"- Part F: samples without an S2 selection: {sum(not e['has_s2'] for e in E)}", ""]
    if trial:
        if R:
            S += ["### Seconds per sample in the trial, Part N (as recorded)", "", "| form | d | n | law | seconds |", "|---|---|---|---|---|"]
            S += [f"| {r['form']} | {r['d']} | {r['n']:,} | {r['law']} | {r['secs']:.2f} |" for r in R] + [""]
        if runs_all:
            S += ["### Seconds per sample in the trial, Part F (run + analysis + candidate records + LM2 and x2, as recorded)", "",
                  "| cell | d | law | run | of which searches | analysis | candidates | LM2 and x2 |", "|---|---|---|---|---|---|---|---|"]
            ana = {key(a): a for a in ana_all if "exception" not in a}
            cnd = {key(c): c for c in cands_all if "error" not in c}
            for r in runs_all:
                if "error" not in r:
                    k = key(r)
                    S.append(f"| {r['cell']} | {r['d']} | {r['law']} | {r['run_secs']:.0f} | {sum(x['secs'] for x in r['searches'].values()):.0f} | "
                             f"{ana.get(k, {}).get('analysis_secs', float('nan')):.0f} | {cnd.get(k, {}).get('secs', float('nan')):.0f} | "
                             f"{cnd.get(k, {}).get('ext', {}).get('secs', float('nan')):.1f} |")
            S.append("")
    (od / "summary.md").write_text("\n".join(S) + "\n", encoding="utf-8")
    print("\n".join(X))
    print(f"{len(S)} lines -> {od / 'summary.md'}")


# ------------------------------------------------------------------ exploratory (used samples and exploratory draws; not a test)


def used_rows() -> list[dict]:
    """The candidate records of earlier phases that correspond to the cells of Part F (n = 1,000, first-stage
    coefficient 1), with `ext` and `dist_x2` taken from the records of `phase33_explore.py` (diag.jsonl, lm2.jsonl):
    heteroskedastic samples of Phases 26 and 31 as `het50`, homoskedastic samples of Phases 26 and 30 as `hom`."""
    diag, lm2 = P33.read_diag(), P33.read_lm2()
    out = []
    for ph, path in P33.SOURCES.items():
        with P33.open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r or r["n"] != F_N or r.get("pi") is not None:
                    continue
                k = P33.key(r)
                if k not in diag or k not in lm2:
                    continue
                g = diag[k]
                r["cell"] = "het50" if r["cell"] == "het" else "hom"
                r["ext"] = dict(lm2=lm2[k]["LM2"], df=lm2[k]["df2"], x2=dict(error=g["err_x2"]))
                for q, dx in zip(r["cands"], g["dist"]["x2"]):
                    if dx is not None:
                        q["dist_x2"] = dx
                out.append(r)
    return out


def exploratory(workers: int) -> None:
    """The functions that score the expectations and the tables of `--part analysis`, on samples that are NOT new:
    Part F's on the used candidate records of Phases 26, 30 and 31 (no sample at het = 0.25 exists there), Part N's on
    810 draws made for this purpose under the tag `phase34-exploratory-<form>` (seed indices 0 and 1)."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    us = units_explore()
    path = OUT_DIR / "exploratory_N.jsonl"
    run_n(us, path, workers, None)
    R = load_n(path, us)
    E = [evaluate(r) for r in used_rows()]
    L = ["# Phase 34: the expectation functions on USED samples and on exploratory draws — not evidence", "",
         "Written by `experiments/phase34.py --part exploratory`. Nothing below tests the rule. The thresholds of the expectations were set with these values "
         "in view. The functions and the tables are those of `--part analysis`.", "",
         f"Part N: {len(R)} draws made for this purpose (tag `{EXPLORE_TAG}-<form>`, seed indices {list(EXPLORE_INDICES)}, the five forms, n = 500, 1,000, 2,000, "
         "the 27 laws); they are not samples of the design and `--part count` and `--part check` verify that the design shares no seed and no array with them. "
         f"Part F: {len(E)} used candidate records at n = 1,000 with the first-stage coefficient 1: the heteroskedastic samples of Phases 26 and 31 as `het50` "
         f"({len(sub(E, 'het50'))}), the homoskedastic samples of Phases 26 and 30 as `hom` ({len(sub(E, 'hom'))}); LM2, the error of x2 and each candidate's "
         "distance from x2 are those of `experiments/phase33/diag.jsonl` and `lm2.jsonl`. There is no used sample with formulas at het = 0.25, so F7 has no "
         "value here.", "", LEGEND, "",
         "## Part N on the exploratory draws", ""] + n_table(R) + ["", "## Part F on the used samples", ""] + f_table(E) + ["", "### Q4 on the used samples", ""] + q4_table(E) + [
         "", "## The expectation functions (the values that the thresholds were set against)", ""] + expectation_lines(R, E)
    (OUT_DIR / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "exploratory", "check", "runN", "run", "analysis"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="the trial units on the trial seed index, written to phase34/trial/")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "count":
        count(a.trial)
    elif a.part == "exploratory":
        exploratory(a.workers)
    elif a.part == "check":
        check_draws(a.trial)
    elif a.part == "analysis":
        analysis(a.trial)
    elif a.part == "runN":
        code = run_n(units_n(a.trial), P26.out_dir(a.trial) / "partN.jsonl", a.workers, a.limit)
        sys.exit(code)
    else:
        code = P30.run_all(a.workers, a.limit, a.trial)
        sys.stdout.flush()
        os._exit(code)
