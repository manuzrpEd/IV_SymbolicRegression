"""Phase 39: the procedure with the check of its condition on three public samples of household budgets (Engel curves).

This file is the specification. It is committed before any model is fitted on the three samples: when it was written, only
the counts, the numbers of distinct values and the ranges of their columns had been read. The code was tested on another
data set (the trial, below), which is not part of the design.

    python experiments/phase39.py --part count                # the units and their seeds; fits nothing
    python experiments/phase39.py --part run --workers 3      # resumable -> phase39/{runs,splits}.jsonl
    python experiments/phase39.py --part analysis             # -> phase39/expectations.md, phase39/summary.md (records only)
    python experiments/phase39.py --part trial [--trial-fast] # the whole program on the development sample -> phase39/trial/
    --trial-fast (refused by --part run): every fourth row, searches of 2 iterations, 19 resamples; a test of the code only

Data. In data/candidates/ (not in the repository; every folder has a SOURCE.txt with the source, the DOI and the citation;
the files are downloaded by hand from there, and the program stops with a message that names SOURCE.txt if one is missing):

  E95   engel95_bck2007/engel95.csv. British Family Expenditure Survey 1995, 1,655 couples (Blundell, Chen and Kristensen
        2007). Shares: food, catering, alcohol, fuel, motor, fares, leisure. x: total expenditure, exp(logexp). Instrument:
        logwages (log earnings of the head). Children: nkids = 0 (628) or > 0 (1,027).
        NOT A FRESH SAMPLE: this project analysed it before with its earlier procedure (README section 12.5,
        experiments/phase6_engel.py): the seven shares on all couples, on those without and on those with children (21
        runs) by the GMM selection with the identification report, with the S tests of the Working-Leser and quadratic
        forms. Those results were read (the food share compatible with Working-Leser in the three samples, the motor share
        needing a quadratic term, one run of 21 "identified"). The procedure used here did not exist then.
  BDP   engel_bdp1998/bdp-data.asc. British Family Expenditure Surveys 1980-82, 1,519 households with one or two children
        (Blundell, Duncan and Pendakur 1998). Shares: wfood, wfuel, wcloth, walc, wtrans, wother. x: totexp. Instrument:
        log(income). Both are rounded to 10 pounds in the file (33 and 43 distinct values); income is positive in every row
        (20 to 1,110), so no row is dropped. Children: nk = 1 (594) or 2 (925). Not analysed in this project before.
  SHIW  engel_shiw_bn2015/bn-data.csv. Italian Survey on Household Income and Wealth 2010, 2,311 households (Battistin and
        De Nadai 2015). Share: w (food). x: exp(lx), non-durable consumption. Instrument: lz, the log of the average male
        wage of the region and population area (83 distinct values); every variance is clustered by the value of lz and
        every resampling and split is of those 83 groups. Children: nokids (345), onekid (709), morekids (1,257). Not
        analysed in this project before.
  Development sample, not in the design: gasoline_hv2018/gasoline_demand.csv (4,812 households of the 2001 NHTS): log_q on
        the price exp(log_p), instrument distance_oil, clustered by state_fips. Used freely to test this program.

In every sample x is divided by the median of x over all its rows, so the median household has x = 1 (the constants of the
candidates are bounded by 10 in absolute value); the share is in units (0 to 1). One regressor, one instrument, no covariate:
the children groups are separate samples, and the region dummies of SHIW are not used. Zero shares are kept.

The procedure, on a sample (X, y, Z), is that of a sample with one regressor of Phase 38 (experiments/phase38.py, whose
constants are imported): the control-function spline; the 40 library forms that fit it best, the templates and three
searches on its fitted values (40 iterations, maximum size 15); `symiv.formula_cf.fit_formula` (estimation of every candidate
with the control spline, the smallest BIC, the lack-of-fit test and the J test at 5%); the check
`symiv.cfcheck.spline_j`; P, the GMM selection among the same candidates (`symiv.selection.score` with the pilot weight, as
`phase26.run_task`), and its own J test. The rule F3 of Phase 38 gives the verdict: the formula if neither test rejects
it; otherwise P ("moments") if the check rejects at ALPHA_S = 0.05 and P's J test does not reject at ALPHA_P = 0.25;
otherwise the spline. With clusters, the criterion is `symiv.criteria.clustered` everywhere.

Units.
  Primary: the food share on all the rows of each sample (3 units).
  Secondary (a): every other share of E95 (6) and of BDP (5) on all rows (11 units).
  Secondary (b): the food share by children group: E95 nkids = 0, > 0; BDP nk = 1, 2; SHIW nokids, onekid, morekids (7 units).
            Their functionals are at the quartiles of x of the whole sample, in the units of the whole sample.
  Secondary (c), stability: for each primary unit, 5 random splits in two halves "a" and "b" (rows; for SHIW the 83 groups
            of lz, so the halves are of groups). On each split: the whole procedure on each half (its own first step,
            library ranking and searches), and the split procedure H of Phase 38 in both directions: "ab" has its
            candidates (library forms and search fronts) from half a and everything else on half b (first step,
            estimation, selection, the two tests, the intervals); "ba" the reverse. The candidates of H from a half are
            those of the whole procedure on that half, so H runs no search of its own. H's verdict is that of Phase 38:
            its formula if neither test rejects, otherwise the spline of its second half.
Seeds: SHA-256 of the text `phase39|sample|share|unit|purpose`, its first four bytes as an integer; purposes: work, c1, c2,
c3 (the searches), boot, spline, split.

Recorded per unit: n, the distinct values of x and of the instrument, the groups, the first-stage F (the squared t ratio
of the instrument in the linear regression of log x on it, robust or clustered); the selected formula, its constants, the
two tests, the check, P and its J test, the verdict; the two tests for Working-Leser (a + b log x) and for the quadratic
in log x, each estimated as a candidate whether or not selected, and for the five candidates with the smallest BIC; at
the quartiles of x of the whole sample, the share w, dw/dlog x and the expenditure elasticity 1 + (dw/dlog x)/w: for the
selected formula with its delta-method interval and with the bootstrap interval of `symiv.formula_boot.reselection_draws`
(199 resamples, the selection repeated among the five best forms), for the spline, with the interval "u2" of Phase 38 (the
percentile interval of 199 resamples of the spline with two more steps of its grid of columns, centred at that spline),
and for P (no interval: Phase 38 has none for it); the reported estimate is the formula with its bootstrap interval, the
spline with the interval u2, or P without interval, by the verdict; whether the selected formula and the reported estimate
decrease over 200 points equally spaced in log x between the 5th and the 95th percentile of x in the unit; times. For the
halves: the same without the bootstraps, and the Anderson-Rubin statistic of the reported estimate of each half on the
other half (`symiv.identification.ar_statistic`, as experiments/phase36_enigh_formula.py), against the 95% point of
chi-squared with K degrees of freedom. For H: its formula, tests, verdict, and both intervals.

Expectations (functions A1 to A7; "reports a formula" is the verdict of the rule; "the median" is x = 1):
  A1  food: the rule reports a formula on at least 2 of the 3 samples.
  A2  food, on every sample where a formula is reported: the formula decreases over the interior (above) and its
      elasticity at the median is in (0, 1).
  A3  food, stability: on at least 2 of the 3 samples, the whole procedure on a half selects a formula of the same form as
      the formula selected on all rows in at least 5 of the 10 halves. Same form: each of the two forms, its constants
      fitted again (`phase25_generation.exact_form`, 8 starts), reproduces the other formula at its estimated constants
      within 1e-4 of its sd on 400 points equally spaced in log x between the 1st and 99th percentiles of x of the sample.
      (The selected formula, whatever the verdict. Reported too, without an expectation: the count when one direction is
      enough, which also counts a form that nests the other.)
  A4  food, hold-out: the estimate reported on a half is not rejected at 5% by the Anderson-Rubin test on the other half in
      at least 80% of the 30 halves.
  A5  food, intervals: on every sample where a formula is reported, the bootstrap interval of its elasticity at the median
      is shorter than the spline's interval u2 there, and the two intervals overlap.
  A6  food: the elasticity at the median of the estimate reported on all rows differs from that of H by less than half the
      length of H's interval (the bootstrap interval if H reports a formula, u2 on its second half otherwise) in at least
      80% of the 30 fits of H (3 samples x 5 splits x 2 directions); an H without a defined interval counts against.
  A7  the other shares of E95 and BDP (11 units): a formula is reported for at least 6.
Reported without an expectation: whether Working-Leser and the quadratic pass the two tests on each unit; the children
groups; everything of E95 apart, since it is not a fresh sample.

The trial runs the same program on the development sample with the unit names of the design (one unit on all rows, one
split) and scores the expectations on it, to test the code; its results say nothing about the design.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase38 as P38  # noqa: E402  (first: through phase26 it sets the thread variables; imported, not changed)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from symiv import pcf, selection  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.cfcheck import spline_j  # noqa: E402
from symiv.criteria import clustered  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_boot import REPS, reselection_draws  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, decide, fit_formula  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import ar_statistic  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402
from symiv.procedure import Formula  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

P26, DEV, SCI = P38.P26, P38.DEV, P38.SCI
C = P26.C
ALPHA_S, ALPHA_P, FALLBACK, SPLINE_CI = P38.ALPHA_S, P38.ALPHA_P, P38.FALLBACK, P38.SPLINE_CI
assert FALLBACK == "P" and SPLINE_CI == "u2", "this program implements the rule of Phase 38 as it was frozen"

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "candidates"
OUT_DIR = Path(__file__).parent / "phase39"
TAG = "phase39"
SPLITS = 5
N_SPLITS = {False: SPLITS, True: 1}  # the trial has one split
_NS = [SPLITS]  # the number of splits of the records being analysed
QUARTILES = (0.25, 0.50, 0.75)
NQ = len(QUARTILES)
I_SHARE, I_ELAST = 1, 2 * NQ + 1  # the share and the elasticity at the median, in the vector of `functional`
H_STEP = 1e-3  # step of the central differences in log x
LEVEL = 0.95
GRID_POINTS, FORM_POINTS, FORM_RTOL = 200, 400, 1e-4
TOP = 5
TEXTBOOK = {"working_leser": "0.2 - 0.05*log(x0)", "quadratic_log": "0.2 - 0.05*log(x0) + 0.01*log(x0)**2"}
# what a run uses; --trial-fast changes it (never in the design)
SET = dict(niterations=P26.NITERATIONS, reps=REPS, spline_reps=DEV.SPLINE_REPS, every=1)

FILES = {"E95": ("engel95_bck2007", "engel95.csv"), "BDP": ("engel_bdp1998", "bdp-data.asc"), "SHIW": ("engel_shiw_bn2015", "bn-data.csv"),
         "GAS": ("gasoline_hv2018", "gasoline_demand.csv")}
BDP_COLUMNS = "wfood wfuel wcloth walc wtrans wother totexp income age nk".split()
# sample -> (the food share, the other shares, the children groups)
DESIGN = {"E95": ("food", ("catering", "alcohol", "fuel", "motor", "fares", "leisure"), ("kids0", "kids1")),
          "BDP": ("wfood", ("wfuel", "wcloth", "walc", "wtrans", "wother"), ("nk1", "nk2")),
          "SHIW": ("w", (), ("nokids", "onekid", "morekids"))}
TRIAL = {"GAS": ("log_q", (), ())}


# ------------------------------------------------------------------ the data


def read_table(sample: str) -> dict:
    """The columns of the file of `sample`, as arrays by name."""
    folder, name = FILES[sample]
    path = DATA / folder / name
    if not path.exists():
        raise SystemExit(f"{path} is missing: download it as {DATA / folder / 'SOURCE.txt'} says (the data are not in the repository)")
    if sample == "BDP":
        a = np.loadtxt(path)
        if a.shape[1] != len(BDP_COLUMNS):
            raise SystemExit(f"{path}: {a.shape[1]} columns, not {len(BDP_COLUMNS)}")
        return {c: a[:, j] for j, c in enumerate(BDP_COLUMNS)}
    with path.open(encoding="utf-8") as f:
        head = [h.strip().strip('"') for h in f.readline().strip().split(",")]
    a = np.genfromtxt(path, delimiter=",", skip_header=1)
    return {c: a[:, j] for j, c in enumerate(head) if c}


_DATA: dict = {}


def data(sample: str) -> dict:
    """x (divided by its median over all rows), the instrument, the cluster labels (or None), the outcomes and the groups."""
    if sample in _DATA:
        return _DATA[sample]
    t = read_table(sample)
    if sample == "E95":
        x, z, cl = np.exp(t["logexp"]), t["logwages"], None
        groups = {"kids0": t["nkids"] == 0, "kids1": t["nkids"] > 0}
    elif sample == "BDP":
        if not np.all(t["income"] > 0):
            raise SystemExit("BDP: a row with income <= 0; the specification assumed none")
        x, z, cl = t["totexp"], np.log(t["income"]), None
        groups = {"nk1": t["nk"] == 1, "nk2": t["nk"] == 2}
    elif sample == "SHIW":
        x, z = np.exp(t["lx"]), t["lz"]
        cl = np.unique(z, return_inverse=True)[1]
        groups = {k: t[k] == 1 for k in ("nokids", "onekid", "morekids")}
    else:
        x, z, cl, groups = np.exp(t["log_p"]), t["distance_oil"], t["state_fips"].astype(int), {}
    y = {s: t[s] for s in (ALL[sample][0], *ALL[sample][1])}
    keep = np.isfinite(x) & np.isfinite(z) & np.all([np.isfinite(v) for v in y.values()], axis=0)
    if sample == "GAS":
        keep &= np.arange(len(x)) % SET["every"] == 0
    elif not keep.all():
        raise SystemExit(f"{sample}: {int((~keep).sum())} rows with a missing value; the specification assumed none")
    scale = float(np.median(x[keep]))
    groups["all"] = np.ones(len(x), dtype=bool)
    _DATA[sample] = dict(x=x[keep] / scale, z=z[keep], cl=None if cl is None else cl[keep], y={s: v[keep] for s, v in y.items()},
                         groups={g: m[keep] for g, m in groups.items()}, scale=scale)
    return _DATA[sample]


ALL = DESIGN | TRIAL


# ------------------------------------------------------------------ the units and the seeds


def units(trial: bool = False) -> list[dict]:
    """The primary units first, then the other shares, the children groups and the splits."""
    D = TRIAL if trial else DESIGN
    us = [dict(sample=s, share=food, unit="all", kind="full", role="primary") for s, (food, _, _) in D.items()]
    us += [dict(sample=s, share=o, unit="all", kind="full", role="other") for s, (_, others, _) in D.items() for o in others]
    us += [dict(sample=s, share=food, unit=g, kind="full", role="children") for s, (food, _, gs) in D.items() for g in gs]
    us += [dict(sample=s, share=food, unit=f"split{k}", kind="split", role="split") for k in range(1, N_SPLITS[trial] + 1) for s, (food, _, _) in D.items()]
    return us


def key(u: dict) -> tuple:
    return (u["sample"], u["share"], u["unit"])


def seed(sample: str, share: str, unit: str, purpose: str) -> int:
    return int.from_bytes(hashlib.sha256(f"{TAG}|{sample}|{share}|{unit}|{purpose}".encode()).digest()[:4], "big")


PURPOSES = ("work", *P26.SRC_C, "boot", "spline")


def all_seeds(trial: bool) -> list[int]:
    out = []
    for u in units(trial):
        if u["kind"] == "full":
            out += [seed(*key(u), p) for p in PURPOSES]
        else:
            out.append(seed(*key(u), "split"))
            for h in ("a", "b"):
                out += [seed(u["sample"], u["share"], u["unit"] + h, p) for p in ("work", *P26.SRC_C)]
            for d in ("ab", "ba"):
                out += [seed(u["sample"], u["share"], u["unit"] + d, p) for p in ("work", "boot", "spline")]
    return out


def out_dir(trial: bool) -> Path:
    return OUT_DIR / "trial" if trial else OUT_DIR


def count() -> None:
    for trial in (False, True):
        us = units(trial)
        full, split = [u for u in us if u["kind"] == "full"], [u for u in us if u["kind"] == "split"]
        print(f"{'trial' if trial else 'design'}: {len(full)} units on a whole sample or group ({', '.join(f'{r} {sum(u['role'] == r for u in full)}' for r in ('primary', 'other', 'children'))}), "
              f"{len(split)} splits; procedures with searches {len(full) + 2 * len(split)}, searches {3 * (len(full) + 2 * len(split))}, fits of H {2 * len(split)}")
    s = all_seeds(False) + all_seeds(True)
    print(f"seeds {len(s)}, distinct {len(set(s)) == len(s)}")
    if len(set(s)) != len(s):
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    for sample in ALL:
        folder, name = FILES[sample]
        print(f"  {sample}: {DATA / folder / name} {'present' if (DATA / folder / name).exists() else 'MISSING'}")


# ------------------------------------------------------------------ pieces


def num(v) -> list:
    return [float(x) if np.isfinite(x) else None for x in np.asarray(v, dtype=float).reshape(-1)]


def criterion(Z: np.ndarray, cl):
    crit = multi_criterion(Z)
    return crit if cl is None else clustered(crit, cl)


def first_stage_F(X: np.ndarray, Z: np.ndarray, cl) -> float:
    """The squared t ratio of the instrument in the regression of log x on a constant and the instrument (robust; clustered)."""
    t, D = np.log(X[:, 0]), np.column_stack([np.ones(len(X)), Z[:, 0]])
    G = np.linalg.inv(D.T @ D)
    b = G @ D.T @ t
    S = D * (t - D @ b)[:, None]
    if cl is not None:
        codes = np.unique(cl, return_inverse=True)[1]
        S = np.array([S[codes == g].sum(axis=0) for g in range(codes.max() + 1)])
    V = G @ S.T @ S @ G
    return float(b[1] ** 2 / V[1, 1])


def functional(pts: np.ndarray):
    """g -> (w, dw/dlog x, 1 + (dw/dlog x)/w) at the rows of `pts`, 3 x len(pts) numbers."""

    def f(g) -> np.ndarray:
        with np.errstate(all="ignore"):
            w = np.asarray(g(pts), dtype=float).reshape(-1)
            D = log_gradient(g, pts, H_STEP)[:, 0]
            return np.r_[w, D, 1 + D / w]

    return f


def decreasing(g, X: np.ndarray) -> bool | None:
    lo, hi = np.quantile(np.log(X[:, 0]), [0.05, 0.95])
    with np.errstate(all="ignore"):
        v = np.asarray(g(np.exp(np.linspace(lo, hi, GRID_POINTS))[:, None]), dtype=float).reshape(-1)
    return bool(np.all(np.diff(v) < 0)) if np.all(np.isfinite(v)) else None


def resample_rows(cl, n: int):
    """A function rng -> row indices of one resample: of the rows, or of the clusters."""
    if cl is None:
        return lambda rng: rng.integers(0, n, n)
    codes = np.unique(cl, return_inverse=True)[1]
    rows = np.split(np.argsort(codes, kind="stable"), np.cumsum(np.bincount(codes))[:-1])
    return lambda rng: np.concatenate([rows[g] for g in rng.integers(0, len(rows), len(rows))])


def spline_u2(X, y, Z, cl, first, F, sd: int) -> dict:
    """The interval u2 of Phase 38 (`phase37_splineci.task`): the spline with two more steps of its grid of columns, the
    tuning q held, and the percentile interval of its resamples (of the clusters, with clusters)."""
    J, q = int(first.info["J"]), int(first.info["q"])
    Ju = SCI.raised(J, SCI.VARIANTS["u2"])
    with np.errstate(all="ignore"):
        est = F(DEV.cf_fixed(X, y, Z, Ju, q))
        rng, draw = np.random.default_rng(sd), resample_rows(cl, len(y))
        draws = np.full((SET["spline_reps"], len(est)), np.nan)
        for r in range(len(draws)):
            idx = draw(rng)
            try:
                v = F(DEV.cf_fixed(X[idx], y[idx], Z[idx], Ju, q))
                if np.all(np.isfinite(v)):
                    draws[r] = v
            except Exception:
                pass
    good = np.all(np.isfinite(draws), axis=1)
    if good.mean() >= DEV.MIN_DEFINED:
        lo, hi = np.quantile(draws[good], (1 - LEVEL) / 2, axis=0), np.quantile(draws[good], (1 + LEVEL) / 2, axis=0)
    else:
        lo = hi = np.full(len(est), np.nan)
    return dict(J_cv=J, J=Ju, q=q, est=num(est), lo=num(lo), hi=num(hi), defined=int(good.sum()))


def tests_dict(t) -> dict:
    return dict(lof=float(t.lof), lof_df=int(t.lof_df), lof_p=float(t.lof_p), J=float(t.J), J_df=int(t.J_df), J_p=float(t.J_p), passes=decide(t.lof_p, t.J_p))


def cache_file(trial: bool, sample: str, share: str, unit: str) -> Path:
    p = out_dir(trial) / "search_cache"
    p.mkdir(parents=True, exist_ok=True)
    return p / f"{sample}_{share}_{unit}.jsonl"


def candidates(X, y, Z, cl, sample: str, share: str, unit: str, trial: bool) -> dict:
    """The first step of a sample, the library forms that fit it best and the fronts of the three searches (saved)."""
    ws = seed(sample, share, unit, "work")
    with np.errstate(all="ignore"):
        cf = B.fit_control_function(X, y, criterion(Z, cl), seed=ws)
        target = cf(X)
        lib = list(dict.fromkeys(C.canon(r["expr"]) for r in P26.library(1, X, target, ws)))
    cfile = cache_file(trial, sample, share, unit)
    done = {r["name"]: r for r in P26.read(cfile) if "error" not in r and r.get("niterations") == SET["niterations"] and r.get("n") == len(y)}
    for g in P26.SRC_C:
        if g not in done:
            t = time.time()
            rec = dict(name=g, random_state=seed(sample, share, unit, g), niterations=SET["niterations"], n=len(y))
            rec.update(C.search_front(X, target, P26.MAXSIZE, SET["niterations"], random_state=rec["random_state"]))
            rec["secs"] = time.time() - t
            with cfile.open("a") as f:
                f.write(json.dumps(rec) + "\n")
            done[g] = rec
    return dict(library=lib, fronts=[done[g]["exprs"] for g in P26.SRC_C], search_secs=[done[g]["secs"] for g in P26.SRC_C], work_seed=ws)


def gmm_selection(X, y, crit, cand: dict, ws: int) -> dict:
    """P: the GMM selection among the candidates, as `phase26.run_task` (pilot weight, four starts, the structure penalty)."""
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    exprs = dict.fromkeys([C.canon(e) for f in cand["fronts"] for e in f] + list(cand["library"]) + [C.canon(e) for e in templates_for(1).values()])
    best = None
    for e in exprs:
        try:
            sc = score(e, X, y, crit, n_starts=4, seed=ws, weight=W, structure=selection.STRUCTURE)
            c = (float(sc.mmsc), int(sc.n_constants), n_nodes(e), e, str(sc.fitted_expr), float(sc.fit.J))
        except Exception:
            continue
        if np.isfinite(c[0]) and (best is None or c[:3] < best[:3]):
            best = c
    if best is None:
        raise RuntimeError("P: no candidate could be scored")
    return dict(found=best[3], expr=best[4], p=best[1], J=best[5], score=best[0], K=int(crit.K), J_p=float(chi2.sf(best[5], max(crit.K - best[1], 1))), n_candidates=len(exprs))


class Fitted:
    """A fitted function as a form without constants, for `ar_statistic`."""

    def __init__(self, g):
        self.g = g

    def __call__(self, X, theta=None):
        return np.asarray(self.g(X), dtype=float).reshape(-1)


def procedure(X, y, Z, cl, cand: dict, pts: np.ndarray, sd: dict, full: bool) -> tuple[dict, object]:
    """The procedure of the module docstring with the candidates `cand`. Returns the record and the reported estimate (a
    callable). `sd`: the seeds work, boot, spline; `full`: with the intervals and the tests of other forms (not for a half)."""
    t0 = time.time()
    crit = criterion(Z, cl)
    with np.errstate(all="ignore"):
        fit = fit_formula(X, y, Z, seed=sd["work"], fronts=cand["fronts"], library=cand["library"], cluster=cl)
        ctrl, basis = pcf.control(X, crit), fit.first_step.basis(np.log(X))
        sj = spline_j(X, y, fit.first_step, ctrl, crit)
        P = gmm_selection(X, y, crit, cand, sd["work"])
    gP = Formula(P["expr"], 1)
    fallback = bool((not fit.reported) and sj.p < ALPHA_S and P["J_p"] >= ALPHA_P)
    verdict = "formula" if fit.reported else ("moments" if fallback else "spline")
    reported = {"formula": fit.selected, "moments": gP, "spline": fit.first_step}[verdict]
    c, F = fit.candidate, functional(pts)
    est, lo, hi = fit.interval(F)
    out = dict(n=len(y), x_distinct=int(len(np.unique(X))), z_distinct=int(len(np.unique(Z))), clusters=None if cl is None else int(len(np.unique(cl))),
               first_stage_F=first_stage_F(X, Z, cl), K=int(crit.K), n_candidates=len(fit.candidates), cf_info=dict(J=int(fit.first_step.info["J"]), q=int(fit.first_step.info["q"])),
               selected=dict(expr=fit.selected.expr, found=c.expr, sources=list(c.sources), p=int(c.n_constants), nodes=int(c.nodes), bic=float(c.bic), capped=bool(c.capped),
                             theta=num(c.theta), se=num(np.sqrt(np.maximum(np.diag(fit.tests.theta_cov), 0)))) | tests_dict(fit.tests),
               reported_formula=bool(fit.reported), check=dict(J=sj.J, df=sj.df, p=sj.p), P=P, fallback=fallback, verdict=verdict,
               formula=dict(est=num(est), lo=num(lo), hi=num(hi)), spline=dict(est=num(F(fit.first_step))), moments=dict(est=num(F(gP))),
               decreasing=dict(formula=decreasing(fit.selected, X), reported=decreasing(reported, X)))
    if full:
        def tested(expr: str, theta=None) -> dict:
            form = parametrize(expr, 1)
            if theta is None:
                g = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=MAX_NFEV)
                if not g.ok:
                    return dict(found=expr, failed=True)
                theta, bic = np.asarray(g.theta, dtype=float), float(g.bic)
            else:
                bic = None
            return dict(found=expr, expr=str(form.expr(theta)), p=int(form.n_constants), bic=bic) | tests_dict(formula_tests(form, theta, X, y, ctrl, crit, basis, BOUND))

        with np.errstate(all="ignore"):
            ok = sorted((x for x in fit.candidates if x.theta is not None and np.isfinite(x.bic)), key=lambda x: (x.bic, x.n_constants, x.nodes))
            out["top"] = [tested(x.expr, x.theta) | dict(bic=float(x.bic), sources=list(x.sources)) for x in ok[:TOP]]
            out["textbook"] = {k: tested(e) for k, e in TEXTBOOK.items()}
    out["secs_procedure"] = time.time() - t0
    rep_est = {"formula": est, "spline": F(fit.first_step), "moments": F(gP)}[verdict]
    if full:
        out |= intervals(fit, X, y, Z, cl, F, sd, verdict, rep_est)
    else:
        out["reported"] = dict(est=num(rep_est))
    return out, reported


def intervals(fit, X, y, Z, cl, F, sd: dict, verdict: str, est) -> dict:
    """The bootstrap interval of the formula, the interval u2 of the spline, and the reported estimate `est` with its interval."""
    t0 = time.time()
    with np.errstate(all="ignore"):
        dr = reselection_draws(fit, X, y, Z, F, reps=SET["reps"], seed=sd["boot"], cluster=cl)
        lo, hi = dr.interval(LEVEL)
        u2 = spline_u2(X, y, Z, cl, fit.first_step, F, sd["spline"])
    boot = dict(lo=num(lo), hi=num(hi), other=float(np.mean(dr.picks > 0)), forms=len(dr.forms))
    rep = dict(est=num(est)) | ({"lo": boot["lo"], "hi": boot["hi"]} if verdict == "formula" else {"lo": u2["lo"], "hi": u2["hi"]} if verdict == "spline" else {"lo": None, "hi": None})
    return dict(boot=boot, u2=u2, reported=rep, secs_intervals=time.time() - t0)


# ------------------------------------------------------------------ the tasks


def arrays(sample: str, share: str, rows: np.ndarray):
    d = data(sample)
    return d["x"][rows][:, None], d["y"][share][rows], d["z"][rows][:, None], None if d["cl"] is None else d["cl"][rows]


def quartile_points(sample: str) -> np.ndarray:
    return np.quantile(data(sample)["x"], QUARTILES)[:, None]


def full_task(u: dict, trial: bool) -> dict:
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        d = data(u["sample"])
        X, y, Z, cl = arrays(u["sample"], u["share"], np.flatnonzero(d["groups"][u["unit"]]))
        cand = candidates(X, y, Z, cl, *key(u), trial)
        sd = {p: seed(*key(u), p) for p in ("work", "boot", "spline")}
        rec, _ = procedure(X, y, Z, cl, cand, quartile_points(u["sample"]), sd, True)
        out.update(rec, scale=d["scale"], points=num(quartile_points(u["sample"])), x_range=num(np.quantile(d["x"], [0.01, 0.99])), search_secs=cand["search_secs"],
                   y_mean=float(y.mean()), y_sd=float(y.std()), zeros=int((y == 0).sum()), settings=dict(SET), secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def halves(sample: str, split_seed: int) -> tuple[np.ndarray, np.ndarray]:
    """The rows of the halves a and b: a random half of the rows, or of the clusters."""
    d = data(sample)
    n, rng = len(d["x"]), np.random.default_rng(split_seed)
    if d["cl"] is None:
        perm = rng.permutation(n)
        return np.sort(perm[: n // 2]), np.sort(perm[n // 2:])
    labels = np.unique(d["cl"])
    first = labels[rng.permutation(len(labels))[: len(labels) // 2]]
    in_a = np.isin(d["cl"], first)
    return np.flatnonzero(in_a), np.flatnonzero(~in_a)


def split_task(u: dict, trial: bool) -> dict:
    out = dict(u)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        s, share, name = key(u)
        rows = dict(zip("ab", halves(s, seed(s, share, name, "split"))))
        pts = quartile_points(s)
        A = {h: arrays(s, share, rows[h]) for h in "ab"}
        cand = {h: candidates(*A[h], s, share, name + h, trial) for h in "ab"}
        out.update(sizes={h: len(rows[h]) for h in "ab"}, halves={}, ar={}, H={}, search_secs={h: cand[h]["search_secs"] for h in "ab"}, settings=dict(SET))
        for h, other in (("a", "b"), ("b", "a")):
            X, y, Z, cl = A[h]
            rec, g = procedure(X, y, Z, cl, cand[h], pts, {"work": cand[h]["work_seed"]}, False)
            out["halves"][h] = rec
            Xo, yo, Zo, clo = A[other]
            co = criterion(Zo, clo)
            with np.errstate(all="ignore"):
                stat = float(ar_statistic(Fitted(g), Xo, yo, co, np.empty(0)))
            crit_value = float(chi2.ppf(LEVEL, co.K))
            out["ar"][h] = dict(stat=stat if np.isfinite(stat) else None, critical=crit_value, K=int(co.K), rejected=bool(not stat <= crit_value))
        for h, other in (("a", "b"), ("b", "a")):  # H: the candidates of half h, the rest on the other half
            X, y, Z, cl = A[other]
            sd = {p: seed(s, share, name + h + other, p) for p in ("work", "boot", "spline")}
            with np.errstate(all="ignore"):
                fit = fit_formula(X, y, Z, seed=sd["work"], fronts=cand[h]["fronts"], library=cand[h]["library"], cluster=cl)
                F = functional(pts)
                est, lo, hi = fit.interval(F)
                c = fit.candidate
                verdict = "formula" if fit.reported else "spline"
                rec = dict(n=len(y), selected=dict(expr=fit.selected.expr, found=c.expr, sources=list(c.sources), p=int(c.n_constants)) | tests_dict(fit.tests), verdict=verdict,
                           formula=dict(est=num(est), lo=num(lo), hi=num(hi)), spline=dict(est=num(F(fit.first_step))),
                           decreasing=dict(formula=decreasing(fit.selected, X), reported=decreasing(fit.selected if fit.reported else fit.first_step, X)))
            out["H"][h + other] = rec | intervals(fit, X, y, Z, cl, F, sd, verdict, est if fit.reported else F(fit.first_step))
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def task(u: dict, trial: bool, settings: dict) -> dict:
    SET.update(settings)  # the spawned workers do not inherit a change of --trial-fast
    return full_task(u, trial) if u["kind"] == "full" else split_task(u, trial)


FILE = {"full": "runs.jsonl", "split": "splits.jsonl"}


def read_records(trial: bool) -> dict:
    return {key(r): r for f in FILE.values() for r in P26.read(out_dir(trial) / f) if "error" not in r}


def run_all(workers: int, trial: bool, only: list[str] | None, limit: int | None) -> int:
    od = out_dir(trial)
    od.mkdir(parents=True, exist_ok=True)
    done = read_records(trial)
    todo = [u for u in units(trial) if key(u) not in done and (not only or u["unit"] in only or u["kind"] in only)][:limit]
    total, n_done, n_fail, crashed, retries, pending, t0 = len(todo), 0, 0, False, defaultdict(int), {}, time.time()
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} units to do ({len(done)} done), {workers} workers, settings {SET}", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(task, u, trial, dict(SET))] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with (od / FILE[u["kind"]]).open("a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                label = " ".join(key(u))
                if "error" in r:
                    retries[key(u)] += 1
                    if retries[key(u)] < 2:
                        todo.append(u)
                    else:
                        n_fail += 1
                    print(f"[{n_done}/{total}] {label} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                el = time.time() - t0
                what = f"{r['verdict']} check p={r['check']['p']:.3g}  {r['selected']['expr'][:60]}" if u["kind"] == "full" else \
                    "halves " + ", ".join(f"{h}: {r['halves'][h]['verdict']}" for h in "ab") + "; H " + ", ".join(f"{k}: {v['verdict']}" for k, v in r["H"].items())
                print(f"[{n_done}/{total}] {label} {r['secs']:.0f}s {what}  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 60:.0f} min left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


# ------------------------------------------------------------------ the expectations (from the records only)


def pct(k: int, n: int) -> str:
    return f"{k} of {n}" + (f" ({100 * k / n:.0f}%)" if n else "")


def food_units(R: dict, D: dict) -> dict:
    return {s: R.get((s, food, "all")) for s, (food, _, _) in D.items()}


def split_units(R: dict, D: dict) -> dict:
    return {s: [r for k in range(1, _NS[0] + 1) if (r := R.get((s, food, f"split{k}"))) is not None] for s, (food, _, _) in D.items()}


def same_form(a: dict, b: dict, x_range: list) -> tuple[bool, bool]:
    """(each form reproduces the other formula, at least one does), for two records `selected`, on the grid of the docstring."""
    from phase25_generation import exact_form

    X = np.exp(np.linspace(np.log(x_range[0]), np.log(x_range[1]), FORM_POINTS))[:, None]
    hit = []
    for form, law in ((a, b), (b, a)):
        try:
            with np.errstate(all="ignore"):
                hit.append(bool(exact_form(form["found"], C.make_law("law", 1, law["expr"]), X, rtol=FORM_RTOL)[0]))
        except Exception:
            hit.append(False)
    return all(hit), any(hit)


def need(n_have: int, n_all: int) -> str:
    return "" if n_have == n_all else f" [{n_have} of {n_all} records]"


def A1(R, D):
    F = food_units(R, D)
    k = sum(r is not None and r["verdict"] == "formula" for r in F.values())
    have = sum(r is not None for r in F.values())
    return (f"food: a formula reported on at least 2 of the {len(F)} samples: {k}" + need(have, len(F)) + " (" + ", ".join(f"{s}: {r['verdict'] if r else 'no record'}" for s, r in F.items()) + ")",
            None if have < len(F) else k >= min(2, len(F)))


def A2(R, D):
    rs = {s: r for s, r in food_units(R, D).items() if r is not None and r["verdict"] == "formula"}
    parts, ok = [], True
    for s, r in rs.items():
        e, dec = r["formula"]["est"][I_ELAST], r["decreasing"]["formula"]
        good = bool(dec) and e is not None and 0 < e < 1
        ok &= good
        parts.append(f"{s}: {'decreasing' if dec else 'not decreasing'}, elasticity {e:.3f}" if e is not None else f"{s}: elasticity undefined")
    return "food, where a formula is reported: decreasing over the interior and elasticity at the median in (0, 1): " + ("; ".join(parts) or "no formula reported"), (ok if rs else None)


def A3(R, D):
    F, S = food_units(R, D), split_units(R, D)
    parts, good, complete = [], 0, True
    for s, r in F.items():
        hs = [sp["halves"][h] for sp in S[s] for h in "ab"]
        if r is None or len(hs) < 2 * _NS[0]:
            complete = False
        if r is None:
            parts.append(f"{s}: no record")
            continue
        both = [same_form(r["selected"], h["selected"], r["x_range"]) for h in hs]
        k, k1 = sum(b[0] for b in both), sum(b[1] for b in both)
        good += bool(hs) and 2 * k >= len(hs)
        parts.append(f"{s}: same form in {pct(k, len(hs))} of the halves (one direction enough: {k1})")
    return f"food: the half selects the form of the whole sample in at least half of the halves, on at least 2 of the {len(F)} samples: {good} (" + "; ".join(parts) + ")", (good >= min(2, len(F)) if complete else None)


def A4(R, D):
    S = split_units(R, D)
    v = [sp["ar"][h]["rejected"] for sps in S.values() for sp in sps for h in "ab"]
    k, n_all = sum(not x for x in v), 2 * _NS[0] * len(D)
    return f"food: the reported estimate of a half not rejected by the Anderson-Rubin test on the other half in >= 80%: {pct(k, len(v))}" + need(len(v), n_all), (k >= 0.8 * len(v) if len(v) == n_all else None)


def overlap(a_lo, a_hi, b_lo, b_hi) -> bool:
    return max(a_lo, b_lo) <= min(a_hi, b_hi)


def A5(R, D):
    rs = {s: r for s, r in food_units(R, D).items() if r is not None and r["verdict"] == "formula"}
    parts, ok = [], True
    for s, r in rs.items():
        b, u = (r["boot"]["lo"][I_ELAST], r["boot"]["hi"][I_ELAST]), (r["u2"]["lo"][I_ELAST], r["u2"]["hi"][I_ELAST])
        good = None not in b + u and (b[1] - b[0]) < (u[1] - u[0]) and overlap(*b, *u)
        ok &= bool(good)
        parts.append(f"{s}: formula {fi(b)}, spline {fi(u)}")
    return "food, where a formula is reported: the bootstrap interval of the elasticity at the median shorter than the spline's and overlapping it: " + ("; ".join(parts) or "no formula reported"), (ok if rs else None)


def h_interval(h: dict) -> tuple:
    q = h["boot"] if h["verdict"] == "formula" else h["u2"]
    return h["reported"]["est"][I_ELAST], q["lo"][I_ELAST], q["hi"][I_ELAST]


def A6(R, D):
    F, S = food_units(R, D), split_units(R, D)
    k = n = 0
    for s, r in F.items():
        if r is None:
            continue
        e = r["reported"]["est"][I_ELAST]
        for sp in S[s]:
            for h in sp["H"].values():
                eh, lo, hi = h_interval(h)
                n += 1
                k += None not in (e, eh, lo, hi) and abs(e - eh) < (hi - lo) / 2
    n_all = 2 * _NS[0] * len(D)
    return f"food: the elasticity at the median reported on all rows within half the length of H's interval of H's in >= 80% of the fits of H: {pct(k, n)}" + need(n, n_all), (k >= 0.8 * n if n == n_all else None)


def A7(R, D):
    us = [(s, o) for s, (_, others, _) in D.items() for o in others]
    rs = [R[(s, o, "all")] for s, o in us if (s, o, "all") in R]
    k = sum(r["verdict"] == "formula" for r in rs)
    return f"the other shares: a formula reported for at least 6 of {len(us)}: {k}" + need(len(rs), len(us)), (k >= 6 if us and len(rs) == len(us) else None)


EXPECTATIONS = (A1, A2, A3, A4, A5, A6, A7)


def fi(v) -> str:
    return "[–]" if None in v else f"[{v[0]:.3f}, {v[1]:.3f}]"


def fx(v, k: int = 3) -> str:
    return "–" if v is None else f"{v:.{k}f}"


def short(e: str, k: int = 90) -> str:
    try:
        import sympy as sp

        e = str(sp.sympify(e).xreplace({a: sp.Float(a, 3) for a in sp.sympify(e).atoms(sp.Float)}))
    except Exception:
        pass
    return e if len(e) <= k else e[: k - 1] + "…"


def analysis(trial: bool) -> None:
    D, R, od = (TRIAL if trial else DESIGN), read_records(trial), out_dir(trial)
    _NS[0] = N_SPLITS[trial]
    od.mkdir(parents=True, exist_ok=True)
    total = len(units(trial))
    head = f"Written by `experiments/phase39.py --part {'trial' if trial else 'analysis'}` from {len(R)} of {total} units" + (" of the TRIAL on the development sample: a test of the code" if trial else "") + "."
    L = ["# Phase 39: the expectations" + (" (trial)" if trial else ""), "", head, "", "| | expectation | holds |", "|---|---|---|"]
    for f in EXPECTATIONS:
        text, ok = f(R, D)
        L.append(f"| {f.__name__} | {text} | {'not evaluated' if ok is None else 'yes' if ok else 'NO'} |")
    (od / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    t2 = lambda s: f"{fx(s['lof_p'])} / {fx(s['J_p'])}"  # noqa: E731
    ci = lambda q, i: f"{fx(q['est'][i])} {fi((q['lo'][i], q['hi'][i])) if q.get('lo') else ''}"  # noqa: E731
    M = ["# Phase 39: the units" + (" (trial)" if trial else ""), "", head + " x is total expenditure divided by its median over the sample; the median point is x = 1.", "",
         "## Whole samples and groups", "", "| sample | share | rows | n | first-stage F | selected formula | constants | p: lack of fit / J | check p | P's J p | verdict |", "|" + "---|" * 11]
    full = [r for u in units(trial) if u["kind"] == "full" and (r := R.get(key(u))) is not None]
    for r in full:
        s = r["selected"]
        M.append(f"| {r['sample']} | {r['share']} | {r['unit']} | {r['n']} | {r['first_stage_F']:.1f} | {short(s['expr'])} | {s['p']} | {t2(s)} | {fx(r['check']['p'])} | {fx(r['P']['J_p'])} | {r['verdict']} |")
    M += ["", "## The elasticity at the median: the selected formula [delta method] [bootstrap], the spline [u2, centred at the spline with less smoothing], P, and the reported estimate", "",
          "| sample | share | rows | formula | bootstrap | spline | u2 | P | reported |", "|" + "---|" * 9]
    for r in full:
        i = I_ELAST
        M.append(f"| {r['sample']} | {r['share']} | {r['unit']} | {ci(r['formula'], i)} | {fi((r['boot']['lo'][i], r['boot']['hi'][i]))} | {fx(r['spline']['est'][i])} | {ci(r['u2'], i)} | {fx(r['moments']['est'][i])} | {ci(r['reported'], i)} |")
    M += ["", "## The share and the elasticity of the reported estimate at the quartiles of x", "", "| sample | share | rows | verdict | share at 25% | 50% | 75% | elasticity at 25% | 50% | 75% |", "|" + "---|" * 10]
    for r in full:
        M.append(f"| {r['sample']} | {r['share']} | {r['unit']} | {r['verdict']} | " + " | ".join(ci(r["reported"], j) for j in (*range(NQ), *range(2 * NQ, 3 * NQ))) + " |")
    M += ["", "## The textbook forms and the five candidates with the smallest BIC (p values: lack of fit / J; 'passes': neither rejects at 5%)", "",
          "| sample | share | rows | Working-Leser | passes | quadratic in logs | passes | of the five best, pass |", "|" + "---|" * 8]
    for r in full:
        tb = r["textbook"]
        cell = lambda q: ("failed | –" if q.get("failed") else f"{t2(q)} | {'yes' if q['passes'] else 'no'}")  # noqa: E731
        M.append(f"| {r['sample']} | {r['share']} | {r['unit']} | {cell(tb['working_leser'])} | {cell(tb['quadratic_log'])} | {sum(q['passes'] for q in r['top'])} of {len(r['top'])} |")
    M += ["", "## The splits", "", "| sample | split | half | n | selected formula | verdict | elasticity at the median, reported | Anderson-Rubin on the other half (critical) | H with the candidates of this half: formula | verdict | elasticity [interval] |", "|" + "---|" * 11]
    for u in units(trial):
        r = R.get(key(u))
        if u["kind"] != "split" or r is None:
            continue
        for h, other in (("a", "b"), ("b", "a")):
            q, a, hh = r["halves"][h], r["ar"][h], r["H"][h + other]
            eh, lo, hi = h_interval(hh)
            M.append(f"| {r['sample']} | {r['unit']} | {h} | {q['n']} | {short(q['selected']['expr'], 60)} | {q['verdict']} | {fx(q['reported']['est'][I_ELAST])} | {fx(a['stat'], 1)} ({a['critical']:.1f}){' rejected' if a['rejected'] else ''} | "
                     f"{short(hh['selected']['expr'], 60)} | {hh['verdict']} | {fx(eh)} {fi((lo, hi))} |")
    (od / "summary.md").write_text("\n".join(M) + "\n", encoding="utf-8")
    print("\n".join(M))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "run", "analysis", "trial"])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--trial-fast", action="store_true", help="the trial only: every fourth row, searches of 2 iterations, 19 resamples")
    ap.add_argument("--only", nargs="+", help="only the units with these names (all, split1, ...) or kinds (full, split)")
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.trial_fast and a.part != "trial":
        raise SystemExit("--trial-fast is for --part trial only")
    if a.part == "count":
        count()
    elif a.part == "analysis":
        analysis(False)
    elif a.part == "run":
        sys.exit(run_all(a.workers, False, a.only, a.limit))
    else:
        if a.trial_fast:
            SET.update(niterations=2, reps=19, spline_reps=19, every=4)
        code = run_all(a.workers, True, a.only, a.limit)
        analysis(True)
        sys.exit(code)
