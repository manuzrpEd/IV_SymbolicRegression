"""Phase 46 (the specification: the commit that sets SPECIFIED = True, made before anything of the design is run): diagnostics and fairer
rivals for the study of Phase 44 and the application of Phase 45. `phase44.py`, `phase45.py` and everything they import
are imported, not edited.

    python experiments/phase46.py --part count                      # cells, units, seeds, worker-hours, the checks, the design fact
    python experiments/phase46.py --part trial --block size  --cell addlog:2000:pair --reps 2
    python experiments/phase46.py --part trial --block poly|b399|rank|ngrid --cell translog:2000:base --reps 1 [--nboot 19]
    python experiments/phase46.py --part trial --block survs --cell survey:2000:hh --reps 1 [--fast]
    python experiments/phase46.py --part trial --block tune  --cell p45:8000:fold --reps 2    # a subsample of the 2022 wave
    python experiments/phase46.py --part trial --block tune  --cell enigh:clothing:8000:all   # a subsample of the survey
    python experiments/phase46.py --part run --workers 3            # the design (jobs/phase46_chain.cmd)
    python experiments/phase46.py --part report [--trial]           # -> phase46/report.md, facts.json (records only)

STATUS. Trials only (replication numbers from 900000, small samples; records in `phase46/trial/`).

WHY. Seven things the study of Phase 44 and the application of Phase 45 left open, each of which needs computation.

BLOCKS.

SIZE. Why the lack-of-fit test against the richer basis rejects a true form in 12.5 to 15.1% of samples at n = 32,000
(Phase 44), and the residual check LFv in 76 to 80%. New samples at n = 8,000, 16,000 and 32,000 under the additive and
the translog truth, the additive form and the translog tested (under the additive truth both are true), rows
independent. Crossed:
  (i) the errors (one cell each):
        pair    as Phase 44: the pairs (v, e) drawn jointly from the residuals of the survey. There e is orthogonal to the
                four control columns and to nothing else in v, so E[e | v] need not be zero outside them
        indep   e drawn independently of v (and of the instruments): E[e | v] = 0; the control function is the spline of
                Phase 44 (knots of the survey, not of the sample)
        lin     as indep, with the control function linear in v (same standard deviation): exactly in the four control
                columns of any sample
        exact   as lin, with the first stage linear in the instruments: exactly in the instrument functions of any sample.
                Everything the fitted model assumes holds exactly
      pair and exact at every n and both truths; indep and lin at n = 32,000 under the additive truth (they separate the
      three differences between pair and exact);
  (ii) on the same sample, K as the paper's rule and K held at its value for n = 2,000, each with the tuning of the
      spline (which fixes the richer basis) by cross-validation and held at (1, 0), the modal choice at n = 2,000: four
      rules, named gc (the paper), gh, hc, hh;
  (iii) the variance of the statistic uncentred (the paper) and centred;
  (iv) the rank: the tolerance of the paper (1e-10 of the largest eigenvalue), a tolerance of 1e-6, and the p-value with
      the nominal number of columns as degrees of freedom;
  (v) in the first 200 replications of a cell, rule gc: a multiplier-bootstrap p-value (499 Gaussian multipliers on the
      centred rows of the statistic, the variance recomputed with the multipliers, so that the statistic is
      self-normalised in every draw).
  Recorded for each: the lack of fit, J, either, LFv, and for rule gc the check of the first-step spline.

POLY. On the samples of Phase 44's MC cells (regenerated from its seeds: every record carries the AIC polynomial with
degrees 1 to 3 and the post-lasso of Phase 44 recomputed, point and interval, and the report compares them with the
committed records), the polynomial in the two logs with all products with maximal degree five: the degree by AIC
(aic5), by BIC (bic5), by five-fold cross-validation (cv5), the Mallows average over the five degrees (mma5), and the
post-lasso with its tensor dictionary raised from power four to power five in each log (lasso5); intervals from the
same 99 resamples as Phase 44 (the same generator and seed, so the same rows), the choice repeated in each. The
comparison with the committed estimates of the procedure (with and without the searches) is paired.

B399. All fifteen truths at n = 2,000, the first R_399 samples of each Phase 44 cell: the procedure without the
searches, the rivals of POLY and those of Phase 44, with 399 resamples; the intervals from the first 99 and 199 beside
them. Order statistics of the percentile interval: 2nd and 98th of 99 (nominal 96%), 5th and 195th of 199, 10th and
390th of 399 (95%).

NGRID. New samples (seeds of this phase) at n = 4,000 under the fifteen truths and at n = 8,000 under the ten truths
that Phase 44 did not run there: the procedure without the searches with its interval, the first-step spline, and the
rivals of POLY with intervals (99 resamples). n = 1,000 is not run (budget).

RANK. Variants of the rule that picks the forms to test, points only, on Phase 44 samples (n = 2,000: translog, pli3,
rbf, sr, addlog, bump50, logis35; n = 8,000: the five truths of Phase 44) and on every sample of NGRID and SURVS:
  until5   forms tested in BIC order until five pass (at most CAP_TESTED tested)
  templ    the five first forms and every template tested
  aic      the five first forms by AIC (BIC - p (log n - 2), p the number of constants), weights as in D
  ut       until5 with every template tested as well
each averaged over the forms that pass with BIC weights, the first-step spline if none (as D).

SURVS. The survey-as-is samples of Phase 44 (households, n = 8,000: the first R_SURVS) with the three searches: D with
its interval, against the committed no-search records of the same samples. n = 2,000 is not run (budget).

TUNE. (a) Phase 45, pooled sample: the tuning that five-fold cross-validation of the first-step spline chooses under 20
fold seeds and under the two seeds Phase 45 used (its fold seed is `seed(unit, arm, rows, "work")`: it depends on the
arm, so the two arms cross-validated on different folds of the same data and chose (8, 2) and (4, 2)); and the point
estimates of the annual bias (spline, D, linear 2SLS) and their difference at every tuning of the grid, candidates and
tests as Phase 45's no-search arm. Points only: no resamples. (b) Two budget shares of the 2022 survey (food at home,
clothing): the tuning under the same 20 seeds and the elasticity at the median household from the spline at every tuning.

NOT IN THIS STUDY (limits).
  - A second data source for an application; truths from another symbolic-regression engine.
  - A design in which the control-function condition fails by the amount of the survey with known truths: the amount is
    not identified from the survey (its overidentification check measures a projection of it), so such a design needs a
    model of the failure; Phase 44's cfz cells are the nearest existing evidence. The cell `pair` of SIZE is a design in
    which the four control columns are not the whole control function, with known truths, for the tests only.
  - n = 1,000, and the searches anywhere but SURVS. Intervals for the variants of RANK. Resamples in TUNE.
  - The multiplier bootstrap of SIZE holds the first stage and the forms fixed (it resamples the rows of the statistic).

NUMBERS. SIZE: 1,000 replications a cell, 14 cells (a rate near 5% has a standard error of 0.7 points). POLY: every
sample of Phase 44's MC cells (200 a truth at n = 2,000, 120 at n = 8,000). B399: 40 samples a truth, 600 in all (a
pooled coverage near 90% has a standard error of 1.2 points; the comparison of 99 with 399 resamples is paired). NGRID:
40 replications a cell (600 at n = 4,000, 400 at n = 8,000; per truth the ratios are imprecise and the expectations
count truths). RANK: the first 100 samples of a cell. SURVS: 100. TUNE: 36 units. `--part count` prints the units and
the worker-hours from the seconds of the trials (about 100 worker-hours, a day and a half with three workers).

OUTCOMES as Phase 44. Seeds: SHA-256 of `phase46|...|purpose` (the samples of POLY, B399, RANK and SURVS are those of
Phase 44, by its seeds; the searches of SURVS take seeds of this phase).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase44 as P44  # noqa: E402  (first: it sets the thread variables through phase42 and phase41; imported, not changed)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from itertools import product  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.baselines.multi_exog import fit_control_function_exog  # noqa: E402
from symiv.cfcheck import spline_j  # noqa: E402
from symiv.criteria.criterion import MomentCriterion  # noqa: E402
from symiv.criteria.instruments import as_2d, orthonormalize, spline_basis  # noqa: E402
from symiv.criteria.multi import CUBIC_FROM, columns_per_instrument, interaction_columns, multi_criterion  # noqa: E402
from symiv.formula_boot import distinct_forms  # noqa: E402
from symiv.formula_cf import BOUND  # noqa: E402
from symiv.gated import Tester, form_tests, passes  # noqa: E402
from symiv.lackfit import RANK_TOL, gradient  # noqa: E402
from symiv.procedure import TEMPLATE  # noqa: E402

P42, P41, P39, D40, P26, SCI = P44.P42, P44.P41, P44.P39, P44.D40, P44.P26, P44.SCI
num, EXO, SHARE, LEVEL = P44.num, P44.EXO, P44.SHARE, P44.LEVEL

SPECIFIED = True  # The commit that sets this to True is the specification; until then only --part trial, count, report --trial
OUT = Path(__file__).parent / "phase46"
TAG = "phase46"
TRIAL_FROM = P44.TRIAL_FROM
WIDE = ("draw", "boot", "pairs", "mult")
SET = dict(niterations=P26.NITERATIONS)
FILE = {"size": "size.jsonl", "poly": "poly.jsonl", "b399": "b399.jsonl", "ngrid": "ngrid.jsonl", "rank": "rank.jsonl", "survs": "survs.jsonl", "tune": "tune.jsonl"}
ORDER = ("size", "tune", "poly", "rank", "survs", "b399", "ngrid")  # the order of the run

# SIZE
SIZE_N, SIZE_TRUTHS, FORMS, R_SIZE = (8000, 16000, 32000), ("addlog", "translog"), ("addlog", "translog"), 1000
ERRS_ALL, ERRS_MID = ("pair", "exact"), ("indep", "lin")  # ERRS_MID: n = 32,000, the additive truth
N_REF, TUNE_REF = 2000, (1, 0)
RULES = {"gc": "K and tuning as the paper", "gh": "K as the paper, tuning held", "hc": "K held, tuning by cross-validation", "hh": "K and tuning held"}
R_MULT, B_MULT, TOL_LOOSE = 200, 499, 1e-6
# POLY
CAP = 5
NEW_RIVALS = ("aic5", "bic5", "cv5", "mma5", "lasso5")
OLD_RIVALS = ("pli_aic", "pli_mma", "lasso")  # of Phase 44, recomputed (the first and the last are the check against its records)
REPS = 99
# B399
R_399, NEST = 40, P44.NEST
# NGRID
NGRID_N, R_NGRID = (4000, 8000), {4000: 40, 8000: 40}
# RANK
RANK_CELLS = {2000: ("translog", "pli3", "rbf", "sr", "addlog", "bump50", "logis35"), 8000: P44.MC_CELLS[8000]}
R_RANK, CAP_TESTED = 100, 20
VARIANTS = ("until5", "templ", "aic", "ut")
# SURVS
SURVS_CELLS, R_SURVS = (("hh", 8000),), 100
# TUNE
N_FOLD_SEEDS, P45_ARMS, TUNE_SHARES = 20, ("ns", "s"), (SHARE, "clothing")

J_EL = P44.J_EL
NB_PAIRED, SEED_PAIRED = 2000, 20270102

EXPECTATIONS = """EXPECTATIONS (fixed by the commit that sets SPECIFIED = True). A rate is "at the level" when it is at most 8%
(nominal 5%; 1,000 replications: standard error 0.7 points). "True form": the additive form and the translog under the
additive truth, the translog under the translog truth. Rule gc unless said.

SIZE
S1  exact errors, n = 32,000: the lack of fit rejects each of the three true forms at the level.
    If not met: the loss of level is in the test (its variance, its first-stage term or its degrees of freedom), not in
    the design of the simulation; the paper then limits the test to the n at which its level was measured and says so.
S2  pair errors, n = 32,000: the lack of fit rejects each true form in more than 10% (Phase 44: 12.5 to 15.1%).
    If not met: the excess of Phase 44 does not reproduce on new samples; the paper reports both.
S3  indep errors, n = 32,000, additive truth: the lack of fit rejects each of the two true forms at the level.
    If S1 and S2 are met and S3 is: the excess under pair errors is E[e | v] outside the four control columns, a feature
    of the design (the simulated null is not inside the fitted model), and the paper says so in place of "size loss".
    If S3 is not met and S1 is: the excess comes from the knots of the control spline or from the first stage (lin tells).
S4  The residual check LFv at the additive form under the additive truth, n = 32,000: at the level under exact and
    indep errors, above 50% under pair errors.
    If met: LFv is not oversized; in Phase 44 it detected that the four control columns were not the whole control
    function of the design, which is what it is for.
S5  pair errors, n = 32,000: with K and the tuning held (rule hh) the lack of fit still rejects each true form in more
    than 8%. If not met: the growth of K or of the richer basis is part of the excess; the report says which (gh, hc).
S6  Centring the variance, the looser rank tolerance and the nominal degrees of freedom each move the rejection rate of
    the lack of fit by less than 1 point in every cell (rule gc). If not met: the variant that moves it is reported and
    the paper states which one it uses.
S7  The multiplier-bootstrap p-value rejects within 2.5 points of the chi-squared p-value in every cell (200
    replications a cell, paired). If not met: the chi-squared approximation is part of the story.

POLY (Phase 44's samples; its committed procedure; "below": the paired interval of the ratio of median errors is below 1)
P1  n = 2,000: the procedure with the searches is below the AIC polynomial with cap five in at least 8 of the 15 truths
    (with cap three: 11) and above it (interval above 1) in at most 3 (cap three: 2).
    If not met: the advantage over the polynomial was an artefact of the cap, and the paper's headline changes.
P2  n = 2,000: the interval of the AIC polynomial with cap five covers the elasticity at the median in at least 80%
    over the eight new truths pooled (cap three: 69.2%).
    If met: the coverage failure of the polynomial at the new truths was the cap, and the paper withdraws that contrast.
P3  n = 2,000: the procedure with the searches is below the Mallows average with cap five in at least 6 of the 15 truths.
    If not met: the Mallows average is the rival to beat and the paper says it is not beaten.
P4  n = 8,000, translog truth: the procedure with the searches stays above the AIC polynomial with cap five (ratio > 1.10).

B399
B1  Over the fifteen truths pooled, the coverage of I with 399 resamples is within 2.5 points of that with 99 (paired
    samples), and its fall is not larger than that of the post-lasso by more than 1.5 points.
    If not met: the paper reports the 399 numbers as the headline and says the 99 numbers flattered.
B2  Over the fifteen truths pooled, the coverage of I with 399 resamples is at least 85%.

NGRID (no searches)
N1  n = 4,000: the median error of the procedure is at most that of the AIC polynomial with cap five in at least 8 of the 15 truths.
N2  n = 8,000, the ten truths: the same in at least 5 of the 10.
N3  n = 4,000: the procedure is above the post-lasso (interval above 1) in at most 2 truths.
N4  The coverage of I over all truths pooled is at least 85% at n = 4,000 and at n = 8,000.
    If N1 or N2 is not met: the claim of the paper is limited to n = 2,000 and the curve over n is shown as it is.

RANK (points)
R1  translog truth, n = 8,000: testing in BIC order until five pass (until5) brings the ratio of the median error of
    the no-search procedure to that of Phase 44's AIC polynomial to at most 1.10.
R2  the same for always testing the templates (templ).
R3  Neither variant raises the median error of the procedure by more than 5% in any other cell of RANK.
    If R1 or R2 is met with R3: the variant is reported as a repair found after the fact, on samples already seen, and is
    not made the procedure of the paper without a fresh study. If neither: the loss under the translog stands.

SURVS
V1  Survey as is, n = 8,000: with the searches the procedure still has a larger median error than Phase 44's AIC
    polynomial against at least three of the four benchmarks. If not met: the searches repair the loss; reported.

TUNE
T1  Phase 45, pooled: the 20 fold seeds choose at least two tunings, and the point difference (linear 2SLS minus D)
    of the annual bias ranges over at least 0.10 points a year across the tunings chosen.
    If met: the 0.12 points between the arms of Phase 45 are fold noise, not the searches, and the paper says so.
T2  At every tuning chosen by any seed the absolute difference stays below the threshold of Phase 45 (0.25 points).
    If not met: the verdict of Phase 45 depends on the fold seed and is reported as not robust.

CHECKS (not expectations): the regenerated Phase 44 samples reproduce its committed AIC polynomial and post-lasso
(points and intervals); the interval of I from the first 99 of 399 resamples equals the committed one; the statistics
rebuilt here equal those of the tester; the criterion with the reference n equals the paper's when the reference is n.
"""


def seed(*parts) -> int:
    return int.from_bytes(hashlib.sha256("|".join([TAG, *map(str, parts)]).encode()).digest()[: 8 if parts[-1] in WIDE else 4], "big")


def out_dir(trial: bool) -> Path:
    return OUT / "trial" if trial else OUT


def key(u: dict) -> tuple:
    return (u["kind"], u["truth"], u["n"], u["variant"], u["r"])


def trip(t) -> list:
    return [float(t[0]), int(t[1]), float(t[2])]


# ------------------------------------------------------------------ SIZE


def crit_at(Z, n_ref: int) -> MomentCriterion:
    """`multi_criterion` (its lines) with the numbers of columns of a sample of `n_ref` rows."""
    Z = as_2d(Z)
    q = Z.shape[1]
    Bm = np.hstack([spline_basis(Z, q * columns_per_instrument(n_ref, q)), interaction_columns(Z, n_ref >= CUBIC_FROM)])
    return MomentCriterion(orthonormalize(Bm), "gmm")


_LIN: dict = {}


def lin_parts(c, ref: str) -> dict:
    """The slope of the linear control function (the standard deviation of the spline one, the sign of its regression on v)
    and the first stage linear in the instruments, both from the survey."""
    if ref not in _LIN:
        t = c.truth(ref)
        g = (c.vb(c.v[:, None]) - c.mean) @ t["delta"]
        D = np.column_stack([np.ones(len(c.v)), c.Z])
        t0 = c.m + c.v
        _LIN[ref] = dict(gamma=float(np.sign(g @ c.v) * t["sd_g"] / c.v.std()), m=D @ np.linalg.lstsq(D, t0, rcond=None)[0])
    return _LIN[ref]


def draw_size(c, rng, n: int, f0, ref: str, err: str):
    """`phase44.draw` (the same first uses of the generator) with the errors of the module docstring."""
    t = c.truth(ref)
    N = len(c.v)
    i, j = rng.choice(N, n, replace=False), rng.integers(0, N, n)
    v = c.v[j]
    e = t["e"][j] if err == "pair" else t["e"][rng.integers(0, N, n)]
    lp = lin_parts(c, ref) if err in ("lin", "exact") else None
    g = lp["gamma"] * v if lp else (c.vb(v[:, None]) - c.mean) @ t["delta"]
    m = lp["m"][i] if err == "exact" else c.m[i]
    X = np.column_stack([np.exp(m + v), c.X[i, 1]])
    return X, f0(X) + g + e, c.Z[i]


def quad(s: np.ndarray, M: np.ndarray, centred: bool = False, tol: float = RANK_TOL) -> list:
    """`lackfit._quadratic` with the variance centred or another rank tolerance."""
    if not len(s):
        return [0.0, 0, 1.0]
    if centred:
        M = M - M.mean(axis=0)
    w, v = np.linalg.eigh(M.T @ M)
    keep = w > tol * max(w[-1], 1e-300)
    z = v[:, keep].T @ s
    st, df = float(np.sum(z**2 / w[keep])), int(keep.sum())
    return [st, df, float(stats.chi2.sf(st, df))]


def mult_p(s: np.ndarray, M: np.ndarray, rng, draws: int) -> float:
    """The multiplier-bootstrap p-value of s'(M'M)^- s: Gaussian multipliers on the centred rows, the variance recomputed."""
    Mc = M - M.mean(axis=0)
    s0 = quad(s, M)[0]
    hit = 0
    for _ in range(draws):
        Mb = Mc * rng.standard_normal(len(Mc))[:, None]
        hit += quad(Mb.sum(axis=0), Mb)[0] >= s0
    return float((1 + hit) / (draws + 1))


def size_task(u: dict, settings: dict) -> dict:
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        c = P42.cal(SHARE)
        f0, ref = P44.truth(u["truth"])
        X, y, Z = draw_size(c, np.random.default_rng(seed(*key(u), "draw")), u["n"], f0, ref, u["variant"])
        ws, n, T = seed(*key(u), "work"), len(y), np.log(X)
        rng_m = np.random.default_rng(seed(*key(u), "mult"))
        out.update(n_rows=n, rules={})
        with np.errstate(all="ignore"):
            for kn, crit in (("g", multi_criterion(Z)), ("h", crit_at(Z, N_REF))):
                ctrl = pcf.control(X, crit, exogenous=EXO)
                My, M = ctrl.M(y), ctrl.M
                cf = fit_control_function_exog(X, y, crit, EXO, seed=ws)
                cv = (int(cf.info["J"]), int(cf.info["q"]))
                fits = {name: P42.RIVALS[name](X, My, M, n) for name in FORMS}
                lfv = {name: P44.lfv(X, y, crit, EXO, r.cols(X), None) for name, r in fits.items()}
                for tn, (J, q) in (("c", cv), ("h", TUNE_REF)):
                    if tn == "h" and cv == TUNE_REF:
                        out["rules"][kn + tn] = out["rules"][kn + "c"]
                        continue
                    tester = Tester(ctrl, crit, {"u2": B._Basis.fit(T, SCI.raised(J, 2), q)(T)})
                    rec = dict(K=int(crit.A.shape[1]), tuning=[J, q], forms={})
                    for name, r in fits.items():
                        Dm = r.cols(X)
                        raw = y - Dm @ r.beta
                        t, p = tester(raw, Dm), P44.test_parts(tester, raw, Dm, "u2")
                        fr = dict(lf=trip(t["u2"]), J=trip(t["J"]), lfv=lfv[name])
                        same = True
                        for s_, ref_ in (("lf", "u2"), ("J", "J")):
                            vec, rows = p[s_]
                            same = same and bool(np.allclose(quad(vec, rows), trip(t[ref_]), rtol=1e-8, atol=1e-10))
                            fr[f"{s_}_c"], fr[f"{s_}_t6"], fr[f"{s_}_m"] = quad(vec, rows, centred=True), quad(vec, rows, tol=TOL_LOOSE), int(len(vec))
                            if u.get("mult") and kn + tn == "gc":
                                fr[f"{s_}_mult"] = mult_p(vec, rows, rng_m, u["mult"])
                        fr["same"] = same
                        rec["forms"][name] = fr
                    if tn == "c":
                        sj = spline_j(X, y, cf, ctrl, crit)
                        rec["check"] = [float(sj.J), int(sj.df), float(sj.p)]
                        rec["lfv_cf"] = P44.lfv(X, y, crit, EXO, cf.basis(T), None)
                    out["rules"][kn + tn] = rec
        out["secs"] = dict(total=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def design_fact() -> list[str]:
    """Not a replication: on the survey, how much of the error e of the additive truth a richer spline in the first-stage
    residual v explains beyond the four control columns, and what that implies for LFv (4 extra columns) at each n."""
    c = P42.cal(SHARE)
    L = []
    for ref in SIZE_TRUTHS:
        e = c.truth(ref)["e"]
        V = c.v[:, None]
        C0 = B._v_basis(V, B.CF_JV)(V)
        D0 = np.column_stack([np.ones(len(e)), C0])
        r0 = e - D0 @ np.linalg.lstsq(D0, e, rcond=None)[0]
        for jv in (P44.LFV_JV, 13):
            C1 = B._v_basis(V, jv)(V)
            D1 = np.column_stack([D0, C1])
            r1 = e - D1 @ np.linalg.lstsq(D1, e, rcond=None)[0]
            r2 = 1 - float(r1 @ r1) / float(r0 @ r0)
            df = np.linalg.matrix_rank(D1) - np.linalg.matrix_rank(D0)
            pw = [float(stats.ncx2.sf(stats.chi2.ppf(0.95, df), df, n * r2)) for n in (2000, 8000, 32000)]
            L.append(f"errors of {ref}: a spline in v with {jv - 1} columns explains {100 * r2:.3f}% of the variance of e left by the four control columns "
                     f"({df} more columns; homoskedastic approximation of the power of a 5% test at n = 2,000, 8,000, 32,000: " + ", ".join(f"{100 * p:.0f}%" for p in pw) + ")")
    return L


# ------------------------------------------------------------------ POLY: the rivals with cap five


def _simplex(m: int, steps: int = 20) -> np.ndarray:
    return np.array([a for a in product(range(steps + 1), repeat=m) if sum(a) == steps], dtype=float) / steps


_SIMPLEX = _simplex(CAP)


def poly_cap(X, My, M, n: int, cv_seed: int, k_ctrl: int) -> tuple[dict, dict]:
    """`phase44.poly_family` (its lines) with degrees 1 to CAP: the choices by AIC, BIC and five-fold cross-validation and
    the Mallows average (the variance from the largest degree; weights on a grid of step 1/20)."""
    d = X.shape[1]
    lins, res, ps, Dcs = [], [], [], []
    for m in range(1, CAP + 1):
        cols = P42.poly_cols(P42.monomials(m, d))
        Dm = cols(X)
        beta, _ = D40.ls(Dm, My, M)
        Dc = np.column_stack([M(col) for col in Dm.T])
        lins.append(D40.Lin(cols, beta, Dm.shape[1], f"pli{m}"))
        res.append(My - Dc @ beta)
        ps.append(Dm.shape[1])
        Dcs.append(Dc)
    rss = np.array([float(r @ r) for r in res])
    bic = np.array([D40.bic(r, n, p) for r, p in zip(rss, ps)])
    aic = n * np.log(np.maximum(rss, 1e-300) / n) + 2 * np.array(ps)
    fold = B._folds(len(My), 5, cv_seed)
    loss = []
    for Dc in Dcs:
        sc = np.maximum(np.abs(Dc).max(axis=0), 1e-300)
        tot = 0.0
        for k in range(5):
            tr = fold != k
            b = np.linalg.lstsq(Dc[tr] / sc, My[tr], rcond=None)[0]
            tot += float(np.sum((My[~tr] - (Dc[~tr] / sc) @ b) ** 2))
        loss.append(tot)
    R = np.column_stack(res)
    s2 = rss[-1] / max(n - ps[-1] - k_ctrl, 1)
    crit = np.einsum("ij,jk,ik->i", _SIMPLEX, R.T @ R, _SIMPLEX) + 2 * s2 * (_SIMPLEX @ np.array(ps, dtype=float))
    wm = _SIMPLEX[int(np.argmin(crit))]
    out = {"aic5": lins[int(np.argmin(aic))], "bic5": lins[int(np.argmin(bic))], "cv5": lins[int(np.argmin(loss))], "mma5": P44.WAvg(list(zip(wm, lins)))}
    return out, dict(aic=int(np.argmin(aic)) + 1, bic=int(np.argmin(bic)) + 1, cv=int(np.argmin(loss)) + 1, w_mma=num(wm))


def fit_lasso_deg(X, My, M, n, deg: int) -> D40.Lin:
    """`phase42.fit_lasso` (its lines, two regressors) with the powers of each log up to `deg`."""
    from sklearn.linear_model import LassoLarsIC

    d = X.shape[1]
    powers = [a for a in product(range(deg + 1), repeat=d) if sum(a) > 0]
    Dm = P42.poly_cols(powers)(X)[:, 1:]
    Dc = np.column_stack([M(c) for c in Dm.T])
    Dc = Dc - Dc.mean(axis=0)
    sd = Dc.std(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = LassoLarsIC(criterion="bic", fit_intercept=False).fit(Dc / sd, My - My.mean())
    keep = [powers[k] for k in np.flatnonzero(fit.coef_ != 0)]
    cols = P42.poly_cols(keep) if keep else (lambda X: np.ones((len(X), 1)))
    beta, _ = D40.ls(cols(X), My, M)
    return D40.Lin(cols, beta, 1 + len(keep), f"lasso{deg} {len(keep)}")


def rival_fits(X, My, M, n: int, cv_seed: int, k_ctrl: int) -> tuple[dict, dict]:
    out, info = poly_cap(X, My, M, n, cv_seed, k_ctrl)
    fam3, i3 = P44.poly_family(X, My, M, n, None, k_ctrl)
    out.update(pli_aic=fam3["pli_aic"], pli_mma=fam3["pli_mma"])
    info["aic3"] = i3["aic"]
    for name, f in (("lasso", lambda: P42.fit_lasso(X, My, M, n)), ("lasso5", lambda: fit_lasso_deg(X, My, M, n, CAP))):
        try:
            out[name] = f()
            info[name] = out[name].p
        except Exception as ex:
            info[name] = str(ex)[:100]
    return out, info


def rivals(X, y, Z, cl, sd: dict, F, errs, reps: int) -> dict:
    """The rivals on one sample: points, and intervals from the resamples of `phase44.extras` (its generator, its seed: the
    same rows), the choices repeated in every resample."""
    n = len(y)
    crit = P39.criterion(Z, cl)
    ctrl = pcf.control(X, crit, exogenous=EXO)
    fits, info = rival_fits(X, ctrl.M(y), ctrl.M, n, sd["work"], ctrl.k)
    names = [k for k in (*NEW_RIVALS, *OLD_RIVALS) if k in fits]
    out = dict(est={k: dict(E=errs(fits[k]), f=num(F(fits[k]))) for k in names}, x=info)
    if not reps:
        return out
    m = len(F(fits["aic5"]))
    draws = {k: np.full((reps, m), np.nan) for k in names}
    rng, drw = np.random.default_rng(sd["pairs"]), P41.resample_labelled(cl, n)
    for b in range(reps):
        idx, _ = drw(rng)
        try:
            Xb, yb = X[idx], y[idx]
            ctb = pcf.control(Xb, multi_criterion(Z[idx]), exogenous=EXO)
            fb, _ = rival_fits(Xb, ctb.M(yb), ctb.M, n, seed(sd["work"], "cv5", b), ctb.k)
            for k in names:
                if k in fb:
                    draws[k][b] = F(fb[k])
        except Exception:
            continue

    def intervals(mm: int) -> dict:
        res = {}
        for k in names:
            lo, hi = D40.interval(draws[k][:mm], LEVEL)
            res[k] = dict(lo=num(lo), hi=num(hi), defined=int(np.all(np.isfinite(draws[k][:mm]), axis=1).sum()))
        return res

    out["ci"] = intervals(reps)
    nest = {str(mm): intervals(mm) for mm in NEST if mm < reps}
    if nest:
        out["nest"] = nest
    return out


# ------------------------------------------------------------------ RANK: the variants of the rule


def rank_variants(X, y, Z, cl, fit, F, errs) -> dict:
    """D and the variants of the module docstring on one sample (points). The lines that build the tester and the average
    are those of `phase42.estimators`."""
    n = len(y)
    crit = P39.criterion(Z, cl)
    ctrl = pcf.control(X, crit, exogenous=EXO)
    J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
    tester = Tester(ctrl, crit, {"u2": P42.cf_fixed(X, y, Z, SCI.raised(J, 2), q, EXO).basis(np.log(X))})
    forms = distinct_forms(fit.candidates, X, float(y.std()), top=10**6)
    memo: dict = {}

    def ok(k: int) -> bool:
        if k not in memo:
            memo[k] = bool(passes(form_tests(tester, forms[k][1], forms[k][2], X, y, BOUND), "u2"))
        return memo[k]

    spline = dict(E=errs(fit.first_step), f=num(F(fit.first_step)), k=0)

    def average(keep: list[int]) -> dict:
        if not keep:
            return dict(spline)
        w = D40.weights([forms[k][0].bic for k in keep])
        kept = [(wi, k) for wi, k in zip(w, keep) if wi > D40.FLOOR_W]
        tot = sum(wi for wi, _ in kept)
        g = D40.Average([(wi / tot, forms[k][1], forms[k][2]) for wi, k in kept])
        return dict(E=errs(g), f=num(F(g)), k=len(kept), templ=int(sum(TEMPLATE in forms[k][0].sources for _, k in kept)))

    top5 = list(range(min(5, len(forms))))
    templ = [k for k, (c, _, _) in enumerate(forms) if TEMPLATE in c.sources]
    until = []
    for k in range(min(CAP_TESTED, len(forms))):
        if ok(k):
            until.append(k)
        if len(until) == 5:
            break
    by_aic = sorted(range(len(forms)), key=lambda k: forms[k][0].bic - forms[k][0].n_constants * (np.log(n) - 2))[:5]
    out = {"D": average([k for k in top5 if ok(k)]), "until5": average(until), "templ": average([k for k in sorted(set(top5) | set(templ)) if ok(k)]),
           "aic": average([k for k in sorted(by_aic) if ok(k)]), "ut": average(sorted(set(until) | {k for k in templ if ok(k)}))}
    out["x"] = dict(n_forms=len(forms), tested=len(memo), templates=templ[:20], top5_pass=[k for k in top5 if ok(k)], until=until, aic5=[int(k) for k in by_aic])
    return out


# ------------------------------------------------------------------ the tasks on samples


def u44(u: dict) -> dict:
    """The unit of Phase 44 whose sample this unit takes."""
    return dict(kind="survey" if u["kind"] == "survs" else "mc", truth=u["truth"], n=u["n"], variant=u["variant"], r=u["r"])


def sample_new(u: dict):
    """A sample of this phase, by the lines of `phase44.sample`."""
    c = P42.cal(SHARE)
    f0, ref = P44.truth(u["truth"])
    X, y, Z, cl = P44.draw(c, np.random.default_rng(seed(*key(u), "draw")), u["n"], f0, ref, u["variant"])
    ws = seed(*key(u), "work")
    return c, X, y, Z, cl, {u["truth"]: f0}, ws, dict(work=ws, pairs=seed(*key(u), "pairs"))


def proc_task(u: dict, settings: dict) -> dict:
    """One sample of POLY, B399, NGRID, RANK or SURVS."""
    SET.update(settings)
    P42.SET.update(niterations=SET["niterations"])
    out = dict(u)
    warnings.filterwarnings("ignore")
    kind = u["kind"]
    try:
        t0 = time.time()
        c, X, y, Z, cl, f0s, ws, sd = sample_new(u) if kind == "ngrid" else P44.sample(u44(u))
        F, errs = P42.make_functional2(c.pts), P44.make_errs(f0s, X)
        first = next(iter(f0s))
        out.update(n_rows=len(y), truth_f=num(F(f0s[first])), secs={})
        if len(f0s) > 1:
            out["truth_by"] = {b: num(F(f)) for b, f in f0s.items()}
        if kind != "poly":
            base = P42.first_and_library(X, y, Z, cl, ws, EXO)
            fronts = []
            if kind == "survs":
                fronts, out["secs"]["searches"] = P42.searches(X, base["target"], [seed(*key(u), g) for g in P26.SRC_C], None)
                out["fronts"] = fronts
            fit = P44.fit_of(X, y, Z, cl, ws, fronts, base["library"])
            out["secs"]["fit"] = time.time() - t0
            if kind != "rank":
                out["arm"] = P44.arm(X, y, Z, cl, fit, F, errs, sd, False, u["reps"])
            if kind != "b399":
                with np.errstate(all="ignore"):
                    out["rank"] = rank_variants(X, y, Z, cl, fit, F, errs)
        if kind != "survs":
            t = time.time()
            with np.errstate(all="ignore"):
                out["riv"] = rivals(X, y, Z, cl, sd, F, errs, 0 if kind == "rank" else u["reps"])
            out["secs"]["rivals"] = time.time() - t
        out["secs"]["total"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


# ------------------------------------------------------------------ TUNE


def fold_seed(r: int) -> int:
    """r < N_FOLD_SEEDS: a seed of this phase; 100 + k: the fold seed of Phase 45 for the arm P45_ARMS[k] of its pooled unit."""
    if r >= 100:
        import phase45 as P45

        return P45.seed("pooled", P45_ARMS[r - 100], None, "work")
    return seed("tune", "fold", r)


def grid() -> list[tuple]:
    return [(J, q) for J in B.CF_J_GRID for q in (0, 1, 2)]


def p45_sample(u: dict) -> dict:
    import phase45 as P45

    if u["trial"]:
        return P45.sample(dict(unit="wave", waves=(P45.SEEN,), rows=u["n"], trial=True))
    return P45.sample(dict(unit="pooled", waves=P45.WAVES, rows=None, trial=False))


def p45_at(s: dict, J: int, q: int, ws: int) -> dict:
    """`phase45.point` (its lines) with the tuning given instead of cross-validated; no search."""
    import phase45 as P45

    X, y, Z, W, cl = s["X"], s["y"], s["Z"], s["W"], s["cl"]
    F = P45.make_F(s["pts"], s["n_drift"], s["span"])
    Wc = P45.centred(W)
    crit = P45.crit_w(Z, Wc, cl)
    ctrl, ctp = P45.controls(X, crit, Wc)
    Ju = SCI.raised(J, 2)
    cf, d_cf = P45.cf_w(X, y, ctrl, Wc, J, q)
    cfu, _ = P45.cf_w(X, y, ctrl, Wc, Ju, q)
    T = np.log(X)
    tester = Tester(ctrl, crit, {"cv": cf.basis(T), "u2": cfu.basis(T)})
    forms = distinct_forms(P45.candidates(X, y, ctp, cf(X), ws, []), X, float(y.std()), top=5)
    parts, oks = [], []
    for c_, form, th in forms:
        dl = P45.delta_of(y - form(X, th), ctrl, Wc)
        t = tester(y - form(X, th) - Wc @ dl, np.hstack([gradient(form, th, X, BOUND)[0], Wc]))
        oks.append(bool(passes(t, "u2")))
        if oks[-1]:
            parts.append((c_.bic, form, th, dl))
    est = {"cf": num(F(cf, d_cf))}
    if parts:
        w = D40.weights([b for b, _, _, _ in parts])
        kept = [(wi, p) for wi, p in zip(w, parts) if wi > D40.FLOOR_W]
        tot = sum(wi for wi, _ in kept)
        g = D40.Average([(wi / tot, form, th) for wi, (_, form, th, _) in kept])
        est["G5_u2"] = num(F(g, sum(wi / tot * dl for wi, (_, _, _, dl) in kept)))
    else:
        est["G5_u2"] = est["cf"]
    lin = P45.linear_estimates(X, y, crit.A, cl, ctrl, ctp, Wc, None)
    est["H_iv"] = num(F(lin["H_iv"][0], lin["H_iv"][1]))
    lay = P45.layout(s["n_drift"])
    return dict(est=est, ok=oks, K=int(crit.A.shape[1]), layout={k: ([v.start, v.stop] if isinstance(v, slice) else v) for k, v in lay.items()})


def tune_task(u: dict, settings: dict) -> dict:
    """truth p45: variant fold (r: the fold seed -> the tuning chosen) or at (r: the index of a tuning in the grid -> the
    estimates). truth enigh:<share>, variant all: the tunings under every seed and the spline at every tuning."""
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        with np.errstate(all="ignore"):
            if u["truth"] == "p45":
                import phase45 as P45

                s = p45_sample(u)
                out["n_rows"] = int(len(s["y"]))
                if u["variant"] == "fold":
                    Wc = P45.centred(s["W"])
                    crit = P45.crit_w(s["Z"], Wc, s["cl"])
                    out.update(fold_seed=fold_seed(u["r"]), tuning=[int(v) for v in P45.tune_w(s["X"], s["y"], crit.A, s["W"], fold_seed(u["r"]))])
                else:
                    J, q = grid()[u["r"]]
                    out.update(tuning=[J, q], **p45_at(s, J, q, P45.seed("pooled", "ns", None, "work")))
            else:
                share = u["truth"].split(":")[1]
                X, y, Z, psu = P42.enigh(share)
                if u["trial"]:
                    i = np.sort(np.random.default_rng(seed("tune", "rows", share, u["n"])).choice(len(y), u["n"], replace=False))
                    X, y, Z, psu = X[i], y[i], Z[i], np.asarray(psu)[i]
                if share == SHARE:
                    pts = P42.cal(SHARE).pts
                else:
                    import phase42_shares as PS

                    pts = PS.points(share)
                F = P42.make_functional2(pts)
                A = P39.criterion(Z, psu).A
                out.update(n_rows=int(len(y)), folds={str(r): [int(v) for v in P42.cf_tuning(X, y, A, EXO, fold_seed(r))] for r in range(N_FOLD_SEEDS)},
                           at={f"{J},{q}": num(F(P42.cf_fixed(X, y, Z, J, q, EXO))) for J, q in grid()})
        out["secs"] = dict(total=time.time() - t0)
    except SystemExit as ex:
        out["error"] = str(ex)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


TASK = {"size": size_task, "poly": proc_task, "b399": proc_task, "ngrid": proc_task, "rank": proc_task, "survs": proc_task, "tune": tune_task}


# ------------------------------------------------------------------ units, the runner


def truths15() -> tuple:
    return (*P44.OLD, *P44.new_truths())


def units() -> list[dict]:
    us = []
    for t in SIZE_TRUTHS:
        for n in SIZE_N:
            for e in ERRS_ALL + (ERRS_MID if (n == SIZE_N[-1] and t == "addlog") else ()):
                us += [dict(kind="size", truth=t, n=n, variant=e, r=r, mult=B_MULT if r < R_MULT else 0) for r in range(R_SIZE)]
    for t, n, v in P44.mc_cells():
        R = P44.R_MC_8000 if n == 8000 else P44.R_MC_OLD
        us += [dict(kind="poly", truth=t, n=n, variant=v, r=r, reps=REPS) for r in range(R)]
    for t in truths15():
        us += [dict(kind="b399", truth=t, n=2000, variant="base", r=r, reps=NEST[-1]) for r in range(R_399)]
    for n in NGRID_N:
        for t in truths15():
            if n == 8000 and t in P44.MC_CELLS[8000]:
                continue
            us += [dict(kind="ngrid", truth=t, n=n, variant="base", r=r, reps=REPS) for r in range(R_NGRID[n])]
    for n, ts in RANK_CELLS.items():
        for t in ts:
            us += [dict(kind="rank", truth=t, n=n, variant="base", r=r, reps=0) for r in range(R_RANK)]
    for v, n in SURVS_CELLS:
        us += [dict(kind="survs", truth="survey", n=n, variant=v, r=r, reps=REPS) for r in range(R_SURVS)]
    us += [dict(kind="tune", truth="p45", n=0, variant="fold", r=r) for r in (*range(N_FOLD_SEEDS), *(100 + k for k in range(len(P45_ARMS))))]
    us += [dict(kind="tune", truth="p45", n=0, variant="at", r=r) for r in range(len(grid()))]
    us += [dict(kind="tune", truth=f"enigh:{s}", n=0, variant="all", r=0) for s in TUNE_SHARES]
    us = [u | dict(trial=False) for u in us]
    us.sort(key=lambda u: (ORDER.index(u["kind"]), u["r"]))  # the blocks in order; within a block every cell advances together
    return us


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
                pending[pool.submit(TASK[u["kind"]], u, dict(SET))] = u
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
                print(f"[{n_done}/{total}] {label} {r['secs']['total']:.0f}s  {time.time() - t0:.0f}s elapsed", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


# Seconds of one worker a unit: the trials of this file (`phase46/trial/t_*.log`, one process at a time, 2 January 2027) times 1.25
# for three processes at once. Measured: size 1-3 / 2-8 / 4-13 (without / with the multiplier draws, a fifth of the units) at
# n = 8,000 / 16,000 / 32,000; poly 9 and 25; rank 18 and 20; ngrid 68 and 84; b399 111; survs 190. TUNE was measured on 8,000 rows
# of one wave (fold 1, at 20); on the pooled sample a point took 500 seconds in Phase 45's record and a fold unit is taken as 60:
# the average over its 36 units is entered.
SECS = {("size", 8000): 2.5, ("size", 16000): 4.0, ("size", 32000): 8.0, ("poly", 2000): 11.0, ("poly", 8000): 31.0, ("b399", 2000): 140.0, ("ngrid", 4000): 85.0,
        ("ngrid", 8000): 105.0, ("rank", 2000): 24.0, ("rank", 8000): 25.0, ("survs", 8000): 240.0, ("tune", 0): 260.0}
SECS_NOTE = "trials of 2 January 2027, times 1.25"


def checks() -> list[str]:
    """On trial samples of Phase 44 and on its committed records."""
    L = []
    u = dict(kind="mc", truth="translog", n=2000, variant="base", r=TRIAL_FROM + 3)
    c, X, y, Z, cl, f0s, ws, sd = P44.sample(u)
    A0, A1 = multi_criterion(Z).A, crit_at(Z, len(y)).A
    L.append(f"the criterion with the reference n equals the paper's when the reference is n: {bool(np.allclose(A0, A1))}; columns at the reference {N_REF}: {crit_at(Z, N_REF).A.shape[1]}")
    crit = P39.criterion(Z, cl)
    ctrl = pcf.control(X, crit, exogenous=EXO)
    My, M = ctrl.M(y), ctrl.M
    F = P42.make_functional2(c.pts)
    a, b = F(P42.fit_lasso(X, My, M, len(y))), F(fit_lasso_deg(X, My, M, len(y), P42.LASSO_DEG))
    L.append(f"the post-lasso of this file at power {P42.LASSO_DEG} equals that of Phase 42: {bool(np.allclose(a, b, equal_nan=True))}")
    T = np.log(X)
    L.append(f"the richer basis built here equals that of `phase42.cf_fixed`: {bool(np.allclose(B._Basis.fit(T, 6, 1)(T), P42.cf_fixed(X, y, Z, 6, 1, EXO).basis(T)))}")
    lp = lin_parts(c, "addlog")
    Vs = c.v[:, None]
    C0 = np.column_stack([np.ones(len(c.v)), B._v_basis(Vs, B.CF_JV)(Vs)])
    r1 = c.v - C0 @ np.linalg.lstsq(C0, c.v, rcond=None)[0]
    r2 = lp["m"] - c.crit.A @ (c.crit.A.T @ lp["m"])
    L.append(f"a function linear in v is in the control columns (residual sd / sd {r1.std() / c.v.std():.1e}); the linear first stage is in the instrument functions ({r2.std() / lp['m'].std():.1e})")
    recs = {}
    with (P44.OUT / "mc.jsonl").open(encoding="utf-8") as f:
        for line in f:
            if '"truth": "translog", "n": 2000' in line[:120]:
                r = json.loads(line)
                if r["r"] < 2 and r["variant"] == "base" and "error" not in r:
                    recs[r["r"]] = r
            if len(recs) == 2:
                break
    ok = []
    for r_, rec in sorted(recs.items()):
        c, X, y, Z, cl, f0s, ws, sd = P44.sample(dict(kind="mc", truth="translog", n=2000, variant="base", r=r_))
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rv = rivals(X, y, Z, cl, sd, F, P44.make_errs(f0s, X), REPS)
        old = rec["arms"]["ns"]
        eq = lambda p, q_: bool(np.allclose(np.array(p, float), np.array(q_, float), rtol=1e-8, atol=1e-10, equal_nan=True))  # noqa: E731
        ok.append(all(eq(rv["est"][k]["f"], old["est"][k]["f"]) and eq(rv["ci"][k]["lo"], old["ci"][k]["lo"]) and eq(rv["ci"][k]["hi"], old["ci"][k]["hi"]) for k in ("pli_aic", "pli_mma", "lasso")))
    L.append(f"regenerated Phase 44 samples (translog, n = 2,000, r = {sorted(recs)}) reproduce the committed AIC polynomial, Mallows average and post-lasso, points and intervals: {ok}")
    return L


def count(check: bool = True) -> None:
    us = units()
    by = {}
    for u in us:
        by.setdefault((u["kind"], u["n"]), []).append(u)
    cells = sorted({(u["kind"], u["truth"], u["n"], u["variant"]) for u in us}, key=str)
    print(f"cells {len(cells)}; units {len(us)}: " + "; ".join(f"{k} n={n}: {len(v)}" for (k, n), v in sorted(by.items())))
    own = [u for u in us if u["kind"] in ("size", "ngrid")]
    s = [seed(*key(u), p) for u in own for p in ("draw", "pairs")] + [seed(*key(u), g) for u in us if u["kind"] == "survs" for g in P26.SRC_C]
    print(f"seeds of the draws, the resamples and the searches of this phase {len(s)}, distinct {len(set(s)) == len(s)}; keys distinct {len({key(u) for u in us}) == len(us)}")
    if len(set(s)) != len(s) or len({key(u) for u in us}) != len(us):
        raise SystemExit("THE SEEDS OR THE KEYS ARE NOT DISTINCT")
    hours = {k: len(v) * SECS[k] / 3600 for k, v in by.items()}
    blocks = {}
    for (k, _), h in hours.items():
        blocks[k] = blocks.get(k, 0) + h
    print(f"worker-hours (seconds a unit from SECS; {SECS_NOTE}): " + "; ".join(f"{k} n={n}: {h:.1f}" for (k, n), h in sorted(hours.items())))
    print("by block: " + "; ".join(f"{k} {blocks[k]:.1f}" for k in ORDER) + f"; sum {sum(hours.values()):.0f} worker-hours = {sum(hours.values()) / 3:.0f} hours with three workers")
    print("design fact (the survey, not a replication):")
    for line in design_fact():
        print("  " + line)
    if check:
        for line in checks():
            print("check: " + line)
            if "False" in line:
                raise SystemExit("A CHECK FAILED")
    print(f"SPECIFIED = {SPECIFIED}")
    print(EXPECTATIONS)


# ------------------------------------------------------------------ the facts and the report (records only)


def records(od: Path, kind: str) -> list[dict]:
    seen, out = set(), []
    for r in P26.read(od / FILE[kind]):
        if "error" not in r and key(r) not in seen:
            seen.add(key(r))
            out.append(r)
    return out


def wilson(k: int, n: int) -> tuple[float, float]:
    if not n:
        return (float("nan"), float("nan"))
    z, p = 1.959964, k / n
    c, h = (p + z * z / (2 * n)) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (100 * (c - h), 100 * (c + h))


def rate(flags: list) -> dict:
    k, n = int(sum(flags)), len(flags)
    lo, hi = wilson(k, n)
    return dict(rate=100 * k / n if n else None, lo=lo, hi=hi, n=n)


def show(x: dict) -> str:
    return "-" if not x["n"] else f"{x['rate']:.1f} [{x['lo']:.1f}, {x['hi']:.1f}]"


def ratio(x: list, y: list) -> dict:
    """The ratio of the medians of two paired lists with a percentile interval over resamples of the pairs (as Phase 44)."""
    pair = np.array([(a, b) for a, b in zip(x, y) if a is not None and b is not None and np.isfinite(a) and np.isfinite(b)], float)
    if len(pair) < 2 or not np.median(pair[:, 1]) > 0:
        return dict(ratio=None, lo=None, hi=None, n=len(pair))
    idx = np.random.default_rng(SEED_PAIRED).integers(0, len(pair), (NB_PAIRED, len(pair)))
    with np.errstate(all="ignore"):
        dr = np.median(pair[idx, 0], axis=1) / np.median(pair[idx, 1], axis=1)
    dr = dr[np.isfinite(dr)]
    return dict(ratio=float(np.median(pair[:, 0]) / np.median(pair[:, 1])), lo=float(np.quantile(dr, 0.025)), hi=float(np.quantile(dr, 0.975)), n=len(pair))


def rshow(x: dict) -> str:
    return "-" if x["ratio"] is None else f"{x['ratio']:.2f} [{x['lo']:.2f}, {x['hi']:.2f}]"


def hit(ci: dict | None, tf: list, j: int = J_EL):
    if not ci or not ci.get("lo") or ci["lo"][j] is None or ci["hi"][j] is None or tf[j] is None:
        return None
    return bool(ci["lo"][j] <= tf[j] <= ci["hi"][j])


def p44_index(trial: bool) -> dict:
    """What the comparisons need from the committed records of Phase 44: (kind, truth, n, variant, r) -> a small dict."""
    out = {}
    od = P44.out_dir(trial)
    for kind in ("mc", "survey"):
        path = od / P44.FILE[kind]
        if not path.exists():
            continue
        with path.open(encoding="utf-8") as f:
            for line in f:
                if not line.strip():
                    continue
                r = json.loads(line)
                if "error" in r or "arms" not in r:
                    continue
                d = dict(truth_f=r["truth_f"], truth_by=r.get("truth_by"))
                for a in ("ns", "s"):
                    A = r["arms"].get(a)
                    if A:
                        d[a] = dict(E=A["est"]["G5_u2"]["E"], ci=A.get("ci", {}).get("B5_u2"))
                ns = r["arms"]["ns"]
                for k in ("pli_aic", "pli_mma", "lasso", "cf"):
                    if k in ns["est"] and "E" in ns["est"][k]:
                        d[k] = dict(E=ns["est"][k]["E"], f=ns["est"][k]["f"], ci=ns.get("ci", {}).get("cf_held" if k == "cf" else k))
                out[(kind, r["truth"], r["n"], r["variant"], r["r"])] = d
    return out


def err(E: dict | None, bench: str | None = None):
    if E and bench and "by" in E and bench in E["by"]:
        E = E["by"][bench]
    return None if not E else E.get("error")


def group_of(t: str) -> str:
    return "earlier" if t in P44.OLD else "new"


def facts(trial: bool) -> dict:
    od = out_dir(trial)
    Fx: dict = dict(size={}, poly={}, b399={}, ngrid={}, rank={}, survs={}, tune={}, checks={})
    old = p44_index(trial)
    eq = lambda p, q_: bool(np.allclose(np.array(p, float), np.array(q_, float), rtol=1e-8, atol=1e-10, equal_nan=True))  # noqa: E731

    # SIZE
    R = records(od, "size")
    same = []
    for cell in sorted({(r["truth"], r["n"], r["variant"]) for r in R}):
        rs = [r for r in R if (r["truth"], r["n"], r["variant"]) == cell]
        c = dict(n=len(rs), rules={})
        for rule in RULES:
            rr = [r["rules"][rule] for r in rs if rule in r["rules"]]
            c["rules"][rule] = dict(K=sorted({x["K"] for x in rr}), forms={})
            for form in FORMS:
                fr = [x["forms"][form] for x in rr]
                same += [x["same"] for x in fr]
                d = dict(lf=rate([x["lf"][2] < 0.05 for x in fr]), J=rate([x["J"][2] < 0.05 for x in fr]), either=rate([x["lf"][2] < 0.05 or x["J"][2] < 0.05 for x in fr]),
                         lfv=rate([x["lfv"][2] < 0.05 for x in fr]), lf_c=rate([x["lf_c"][2] < 0.05 for x in fr]), J_c=rate([x["J_c"][2] < 0.05 for x in fr]),
                         lf_t6=rate([x["lf_t6"][2] < 0.05 for x in fr]), lf_nom=rate([stats.chi2.sf(x["lf"][0], x["lf_m"]) < 0.05 for x in fr]),
                         J_nom=rate([stats.chi2.sf(x["J"][0], x["J_m"]) < 0.05 for x in fr]), rank_short=rate([x["lf"][1] < x["lf_m"] for x in fr]),
                         df=float(np.mean([x["lf"][1] for x in fr])) if fr else None)
                mu = [x for x in fr if "lf_mult" in x]
                d.update(lf_mult=rate([x["lf_mult"] < 0.05 for x in mu]), lf_chi_sub=rate([x["lf"][2] < 0.05 for x in mu]), J_mult=rate([x["J_mult"] < 0.05 for x in mu]),
                         J_chi_sub=rate([x["J"][2] < 0.05 for x in mu]))
                c["rules"][rule]["forms"][form] = d
            if rule == "gc":
                c["check"] = rate([x["check"][2] < 0.05 for x in rr])
                c["lfv_cf"] = rate([x["lfv_cf"][2] < 0.05 for x in rr])
                tun = {}
                for x in rr:
                    tun[str(tuple(x["tuning"]))] = tun.get(str(tuple(x["tuning"])), 0) + 1
                c["tunings"] = dict(sorted(tun.items(), key=lambda kv: -kv[1])[:4])
        Fx["size"]["|".join(map(str, cell))] = c
    Fx["checks"]["size_same"] = rate(same)

    # POLY
    R = records(od, "poly")
    chk = []
    for cell in sorted({(r["truth"], r["n"]) for r in R}, key=lambda c: (c[1], c[0])):
        rs = [(r, old.get(("mc", r["truth"], r["n"], r["variant"], r["r"]))) for r in R if (r["truth"], r["n"]) == cell]
        rs = [(r, o) for r, o in rs if o]
        c = dict(n=len(rs), ratio={}, cover={}, med={}, degree={})
        for r, o in rs:
            chk.append(all(k in o and eq(r["riv"]["est"][k]["f"], o[k]["f"]) and o[k]["ci"] and eq(r["riv"]["ci"][k]["lo"], o[k]["ci"]["lo"]) for k in ("pli_aic", "lasso")))
        for a in ("s", "ns"):
            for k in (*NEW_RIVALS, *OLD_RIVALS):
                c["ratio"][f"{a}/{k}"] = ratio([err(o.get(a, {}).get("E")) for r, o in rs], [err(r["riv"]["est"].get(k, {}).get("E")) for r, o in rs])
            c["cover"][a] = rate([h for h in (hit(o.get(a, {}).get("ci"), o["truth_f"]) for r, o in rs) if h is not None])
            c["med"][a] = float(np.median([e for e in (err(o.get(a, {}).get("E")) for r, o in rs) if e is not None])) if rs else None
        for k in (*NEW_RIVALS, *OLD_RIVALS):
            c["cover"][k] = rate([h for h in (hit(r["riv"].get("ci", {}).get(k), r["truth_f"]) for r, o in rs) if h is not None])
            v = [e for e in (err(r["riv"]["est"].get(k, {}).get("E")) for r, o in rs) if e is not None]
            c["med"][k] = float(np.median(v)) if v else None
        for d in range(1, CAP + 1):
            c["degree"][str(d)] = int(sum(r["riv"]["x"]["aic"] == d for r, o in rs))
        Fx["poly"][f"{cell[0]}|{cell[1]}"] = c
    for g in ("earlier", "new", "all"):
        rs = [(r, old.get(("mc", r["truth"], r["n"], r["variant"], r["r"]))) for r in R if r["n"] == 2000 and (g == "all" or group_of(r["truth"]) == g)]
        rs = [(r, o) for r, o in rs if o]
        Fx["poly"][f"cover2000|{g}"] = {k: rate([h for h in (hit(r["riv"].get("ci", {}).get(k), r["truth_f"]) for r, o in rs) if h is not None]) for k in (*NEW_RIVALS, *OLD_RIVALS)} | {
            a: rate([h for h in (hit(o.get(a, {}).get("ci"), o["truth_f"]) for r, o in rs) if h is not None]) for a in ("s", "ns")}
    Fx["checks"]["poly_same_as_phase44"] = rate(chk)

    # B399
    R = records(od, "b399")
    chk = []
    for r in R:
        o = old.get(("mc", r["truth"], r["n"], r["variant"], r["r"]))
        if o and o.get("ns", {}).get("ci") and "nest" in r["arm"]:
            chk.append(eq(r["arm"]["nest"]["99"]["B5_u2"]["lo"], o["ns"]["ci"]["lo"]) and eq(r["arm"]["nest"]["99"]["B5_u2"]["hi"], o["ns"]["ci"]["hi"]))
    Fx["checks"]["b399_first99_same_as_phase44"] = rate(chk)
    for g in ("earlier", "new", "all"):
        rs = [r for r in R if g == "all" or group_of(r["truth"]) == g]
        c = {}
        for mm in map(str, NEST):
            def ci_of(r, where, k, mm=mm):
                A = r[where]
                return (A.get("ci", {}) if int(mm) == r["reps"] else A.get("nest", {}).get(mm, {})).get(k)
            c[mm] = {"I": rate([h for h in (hit(ci_of(r, "arm", "B5_u2"), r["truth_f"]) for r in rs) if h is not None]),
                     "cf": rate([h for h in (hit(ci_of(r, "arm", "cf_held"), r["truth_f"]) for r in rs) if h is not None])} | {
                k: rate([h for h in (hit(ci_of(r, "riv", k), r["truth_f"]) for r in rs) if h is not None]) for k in (*NEW_RIVALS, *OLD_RIVALS)}
        Fx["b399"][g] = c | dict(n=len(rs))

    # NGRID and RANK
    def arm_err(r, k="G5_u2"):
        return err(r["arm"]["est"][k]["E"])

    R = records(od, "ngrid")
    for n in sorted({r["n"] for r in R}):
        per = {}
        for t in sorted({r["truth"] for r in R if r["n"] == n}):
            rs = [r for r in R if r["n"] == n and r["truth"] == t]
            per[t] = dict(n=len(rs), med=float(np.median([e for e in map(arm_err, rs) if e is not None])),
                          ratio={k: ratio([arm_err(r) for r in rs], [err(r["riv"]["est"].get(k, {}).get("E")) for r in rs]) for k in (*NEW_RIVALS, *OLD_RIVALS)} | {
                              "cf": ratio([arm_err(r) for r in rs], [arm_err(r, "cf") for r in rs])},
                          variants={v: ratio([err(r["rank"][v]["E"]) for r in rs], [arm_err(r) for r in rs]) for v in VARIANTS})
        rs = [r for r in R if r["n"] == n]
        cov = {"I": rate([h for h in (hit(r["arm"]["ci"].get("B5_u2"), r["truth_f"]) for r in rs) if h is not None]),
               "cf": rate([h for h in (hit(r["arm"]["ci"].get("cf_held"), r["truth_f"]) for r in rs) if h is not None])} | {
            k: rate([h for h in (hit(r["riv"]["ci"].get(k), r["truth_f"]) for r in rs) if h is not None]) for k in (*NEW_RIVALS, *OLD_RIVALS)}
        Fx["ngrid"][str(n)] = dict(truths=per, cover=cov)
    R = records(od, "rank")
    for cell in sorted({(r["truth"], r["n"]) for r in R}, key=lambda c: (c[1], c[0])):
        rs = [(r, old.get(("mc", r["truth"], r["n"], r["variant"], r["r"]))) for r in R if (r["truth"], r["n"]) == cell]
        c = dict(n=len(rs), same_D=rate([abs(err(r["rank"]["D"]["E"]) - err(o["ns"]["E"])) < 1e-8 for r, o in rs if o and err(o["ns"]["E"]) is not None and err(r["rank"]["D"]["E"]) is not None]))
        for v in ("D", *VARIANTS):
            mine = [err(r["rank"][v]["E"]) for r, o in rs]
            c[v] = dict(med=float(np.median([e for e in mine if e is not None])), to_D=ratio(mine, [err(r["rank"]["D"]["E"]) for r, o in rs]),
                        to_aic3=ratio(mine, [err(r["riv"]["est"]["pli_aic"]["E"]) for r, o in rs]), to_aic5=ratio(mine, [err(r["riv"]["est"]["aic5"]["E"]) for r, o in rs]),
                        spline=rate([r["rank"][v]["k"] == 0 for r, o in rs]))
        Fx["rank"][f"{cell[0]}|{cell[1]}"] = c

    # SURVS
    R = records(od, "survs")
    for cell in sorted({(r["variant"], r["n"]) for r in R}):
        rs = [(r, old.get(("survey", "survey", r["n"], r["variant"], r["r"]))) for r in R if (r["variant"], r["n"]) == cell]
        rs = [(r, o) for r, o in rs if o]
        c = dict(n=len(rs), bench={})
        for b in P44.BENCH:
            c["bench"][b] = dict(s_to_aic=ratio([err(r["arm"]["est"]["G5_u2"]["E"], b) for r, o in rs], [err(o["pli_aic"]["E"], b) for r, o in rs]),
                                 ns_to_aic=ratio([err(o["ns"]["E"], b) for r, o in rs], [err(o["pli_aic"]["E"], b) for r, o in rs]),
                                 s_to_ns=ratio([err(r["arm"]["est"]["G5_u2"]["E"], b) for r, o in rs], [err(o["ns"]["E"], b) for r, o in rs]),
                                 cover_s=rate([h for h in (hit(r["arm"]["ci"].get("B5_u2"), r["truth_by"][b]) for r, o in rs) if h is not None]),
                                 cover_ns=rate([h for h in (hit(o["ns"]["ci"], o["truth_by"][b]) for r, o in rs) if h is not None]))
        Fx["survs"][f"{cell[0]}|{cell[1]}"] = c

    # TUNE
    R = records(od, "tune")
    folds = {r["r"]: tuple(r["tuning"]) for r in R if r["truth"] == "p45" and r["variant"] == "fold"}
    at = {tuple(r["tuning"]): r for r in R if r["truth"] == "p45" and r["variant"] == "at"}
    rows = {}
    for tu, r in sorted(at.items()):
        a = r["layout"].get("annual") or r["layout"]["slope"]
        f = {k: [100 * x if x is not None else None for x in r["est"][k][a[0]: a[1]]] for k in ("cf", "G5_u2", "H_iv")}
        mean = {k: float(np.mean(v)) if all(x is not None for x in v) else None for k, v in f.items()}
        rows[f"{tu[0]},{tu[1]}"] = dict(mean=mean, diff=None if mean["H_iv"] is None or mean["G5_u2"] is None else mean["H_iv"] - mean["G5_u2"], passed=int(sum(r["ok"])),
                                        seeds=int(sum(v == tu for k, v in folds.items() if k < 100)))
    chosen = sorted({v for k, v in folds.items() if k < 100})
    diffs = [rows[f"{t[0]},{t[1]}"]["diff"] for t in chosen if f"{t[0]},{t[1]}" in rows and rows[f"{t[0]},{t[1]}"]["diff"] is not None]
    Fx["tune"]["p45"] = dict(at=rows, chosen=[list(t) for t in chosen], n_seeds=len([k for k in folds if k < 100]), phase45={P45_ARMS[k - 100]: list(v) for k, v in folds.items() if k >= 100},
                             range=(max(diffs) - min(diffs)) if diffs else None, max_abs=max(map(abs, diffs)) if diffs else None)
    for r in R:
        if r["truth"].startswith("enigh:"):
            cnt = {}
            for v in r["folds"].values():
                cnt[f"{v[0]},{v[1]}"] = cnt.get(f"{v[0]},{v[1]}", 0) + 1
            el = {k: v[J_EL] for k, v in r["at"].items()}
            ch = [el[k] for k in cnt if el.get(k) is not None]
            Fx["tune"][r["truth"]] = dict(chosen=cnt, elasticity=el, range=(max(ch) - min(ch)) if ch else None)
    return Fx


def report(trial: bool) -> None:
    od = out_dir(trial)
    Fx = facts(trial)
    (od / "facts.json").write_text(json.dumps(Fx, indent=1), encoding="utf-8")
    L = ["# Phase 46: diagnostics of the tests, rivals with cap five, more resamples, more n, the ranking rule, the tuning", "",
         f"Written by `experiments/phase46.py --part report{' --trial' if trial else ''}` from the records. Rates in percent with 95% Wilson intervals; ratios of median errors with paired percentile intervals.", "",
         "## Checks", ""] + [f"- {k}: {show(v)} of {v['n']}" for k, v in Fx["checks"].items()]
    L += ["", "## SIZE: rejection at 5% of forms (the additive form under the translog truth is false: power)", ""]
    for rule, what in RULES.items():
        L += [f"### Rule {rule}: {what}", "", "| truth | n | errors | form | K | lack of fit | J | either | LFv | centred | tol 1e-6 | nominal df | mean df |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for cell, c in Fx["size"].items():
            t, n, e = cell.split("|")
            for form, d in c["rules"][rule]["forms"].items():
                L.append(f"| {t} | {n} | {e} | {form} | {c['rules'][rule]['K']} | {show(d['lf'])} | {show(d['J'])} | {show(d['either'])} | {show(d['lfv'])} | {show(d['lf_c'])} | {show(d['lf_t6'])} | {show(d['lf_nom'])} | {d['df']:.1f} |")
        L.append("")
    L += ["### Rule gc: the multiplier bootstrap (the first replications), the check of the spline, the tunings", "",
          "| truth | n | errors | form | lack of fit, chi-squared | multiplier | J, chi-squared | multiplier | check of the spline | LFv of the spline | tunings |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for cell, c in Fx["size"].items():
        t, n, e = cell.split("|")
        for form, d in c["rules"]["gc"]["forms"].items():
            L.append(f"| {t} | {n} | {e} | {form} | {show(d['lf_chi_sub'])} | {show(d['lf_mult'])} | {show(d['J_chi_sub'])} | {show(d['J_mult'])} | {show(c['check'])} | {show(c['lfv_cf'])} | {c['tunings']} |")
    L += ["", "## POLY: the committed procedure of Phase 44 against the rivals with cap five (same samples)", "",
          "| truth | n | reps | D with searches / aic5 | / mma5 | / cv5 | / lasso5 | / aic (cap 3) | D no search / aic5 | degrees chosen by AIC (1..5) |", "|---|---|---|---|---|---|---|---|---|---|"]
    for cell, c in Fx["poly"].items():
        if cell.startswith("cover"):
            continue
        t, n = cell.split("|")
        L.append(f"| {t} | {n} | {c['n']} | " + " | ".join(rshow(c["ratio"][k]) for k in ("s/aic5", "s/mma5", "s/cv5", "s/lasso5", "s/pli_aic", "ns/aic5")) + f" | {list(c['degree'].values())} |")
    L += ["", "Coverage of the elasticity at the median, n = 2,000:", "", "| truths | I with searches | I no search | " + " | ".join((*NEW_RIVALS, *OLD_RIVALS)) + " |", "|---|" + "---|" * (2 + len(NEW_RIVALS) + len(OLD_RIVALS))]
    for g in ("earlier", "new", "all"):
        c = Fx["poly"].get(f"cover2000|{g}")
        if c:
            L.append(f"| {g} | {show(c['s'])} | {show(c['ns'])} | " + " | ".join(show(c[k]) for k in (*NEW_RIVALS, *OLD_RIVALS)) + " |")
    L += ["", "## B399: coverage by the number of resamples (no search)", "", "| truths | resamples | I | spline | " + " | ".join((*NEW_RIVALS, *OLD_RIVALS)) + " |", "|---|---|---|---|" + "---|" * (len(NEW_RIVALS) + len(OLD_RIVALS))]
    for g, c in Fx["b399"].items():
        for mm in map(str, NEST):
            L.append(f"| {g} ({c['n']}) | {mm} | {show(c[mm]['I'])} | {show(c[mm]['cf'])} | " + " | ".join(show(c[mm][k]) for k in (*NEW_RIVALS, *OLD_RIVALS)) + " |")
    L += ["", "## NGRID: the procedure without searches on new samples", ""]
    for n, c in Fx["ngrid"].items():
        L += [f"### n = {n}", "", "| truth | reps | median error | / aic5 | / mma5 | / lasso | / lasso5 | / spline | until5 / D | templ / D |", "|---|---|---|---|---|---|---|---|---|---|"]
        for t, d in c["truths"].items():
            L.append(f"| {t} | {d['n']} | {d['med']:.3f} | " + " | ".join(rshow(d["ratio"][k]) for k in ("aic5", "mma5", "lasso", "lasso5", "cf")) + f" | {rshow(d['variants']['until5'])} | {rshow(d['variants']['templ'])} |")
        L += ["", "Coverage, all truths: " + "; ".join(f"{k} {show(v)}" for k, v in c["cover"].items()), ""]
    L += ["## RANK: variants of the rule (points; Phase 44 samples)", "", "| truth | n | reps | variant | median error | / D | / aic (cap 3) | / aic5 | spline used |", "|---|---|---|---|---|---|---|---|---|"]
    for cell, c in Fx["rank"].items():
        t, n = cell.split("|")
        for v in ("D", *VARIANTS):
            L.append(f"| {t} | {n} | {c['n']} | {v} | {c[v]['med']:.3f} | {rshow(c[v]['to_D'])} | {rshow(c[v]['to_aic3'])} | {rshow(c[v]['to_aic5'])} | {show(c[v]['spline'])} |")
    L += ["", "## SURVS: the survey as it is, with the searches", "", "| design | n | reps | benchmark | with searches / aic | no search / aic | with / no search | coverage with | coverage no search |", "|---|---|---|---|---|---|---|---|---|"]
    for cell, c in Fx["survs"].items():
        v, n = cell.split("|")
        for b, d in c["bench"].items():
            L.append(f"| {v} | {n} | {c['n']} | {b} | {rshow(d['s_to_aic'])} | {rshow(d['ns_to_aic'])} | {rshow(d['s_to_ns'])} | {show(d['cover_s'])} | {show(d['cover_ns'])} |")
    T = Fx["tune"]
    L += ["", "## TUNE", ""]
    if T.get("p45", {}).get("at"):
        p = T["p45"]
        L += [f"Phase 45, pooled: tunings chosen by the {p['n_seeds']} fold seeds: {p['chosen']}; by the fold seeds of Phase 45's arms: {p['phase45']}. Annual bias (percent a year, mean of the three points):", "",
              "| tuning | seeds | spline | D | linear 2SLS | difference | forms passing |", "|---|---|---|---|---|---|---|"]
        f2 = lambda x: "-" if x is None else f"{x:.2f}"  # noqa: E731
        for tu, d in p["at"].items():
            L.append(f"| ({tu}) | {d['seeds']} | {f2(d['mean']['cf'])} | {f2(d['mean']['G5_u2'])} | {f2(d['mean']['H_iv'])} | {f2(d['diff'])} | {d['passed']} |")
        L += ["", f"Range of the difference over the tunings chosen: {f2(p['range'])}; largest absolute difference: {f2(p['max_abs'])}.", ""]
    for k, d in T.items():
        if k.startswith("enigh:"):
            L += [f"{k}: tunings chosen (count over {N_FOLD_SEEDS} seeds) {d['chosen']}; elasticity at the median from the spline at each tuning: " + ", ".join(f"({a}) {b:.3f}" for a, b in d["elasticity"].items() if b is not None)
                  + f"; range over the tunings chosen {d['range']:.3f}." if d["range"] is not None else f"{k}: no record", ""]
    (od / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {od / 'report.md'} and facts.json")


# ------------------------------------------------------------------ main


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=("count", "trial", "run", "report"))
    ap.add_argument("--block", choices=tuple(FILE))
    ap.add_argument("--cell", help="truth:n:variant")
    ap.add_argument("--reps", type=int, default=1)
    ap.add_argument("--nboot", type=int, default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--no-check", action="store_true")
    ap.add_argument("--trial", action="store_true")
    a = ap.parse_args()
    if a.part == "count":
        count(not a.no_check)
    elif a.part == "trial":
        if a.fast:
            SET.update(niterations=4)
        t, n, v = a.cell.rsplit(":", 2)  # the truth may hold a colon (enigh:clothing:8000:all)
        base = dict(kind=a.block, truth=t, n=int(n), variant=v, trial=True)
        if a.block == "size":
            us = [base | dict(r=TRIAL_FROM + r, mult=(a.nboot if a.nboot is not None else B_MULT) if r == 0 else 0) for r in range(a.reps)]
        elif a.block == "tune":
            us = [base | dict(r=r) for r in range(a.reps)]
        else:
            nb = a.nboot if a.nboot is not None else (NEST[-1] if a.block == "b399" else REPS)
            us = [base | dict(r=TRIAL_FROM + r, reps=0 if a.block == "rank" else nb) for r in range(a.reps)]
        raise SystemExit(run(us, a.workers, True))
    elif a.part == "run":
        if not SPECIFIED:
            raise SystemExit("SPECIFIED is False: this is a draft; only --part trial, count and report --trial run")
        raise SystemExit(run(units(), a.workers, False))
    else:
        if not a.trial and not SPECIFIED:
            raise SystemExit("SPECIFIED is False: only report --trial")
        report(a.trial)


if __name__ == "__main__":
    main()
