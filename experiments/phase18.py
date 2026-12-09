"""Phase 18: a sixth evaluation, specified before any of its data were drawn. The final procedure (three searches
pooled, with the templates) against its simpler competitors, on new laws and new seeds.

    python experiments/phase18.py --part laws                 # draws the 28 laws once (73 minutes with 3 workers) -> phase18/laws.json (seeded)
    python experiments/phase18.py --part count                # prints the design and the number of searches; writes nothing
    python experiments/phase18.py --part run --workers 3      # SEARCH and scoring; resumable -> runs.jsonl, arms.jsonl
    python experiments/phase18.py --part analyse --workers 3  # no search; resumable -> analysis.jsonl
    python experiments/phase18.py --part report               # -> phase18/summary.md

Why. Three referee reports on the version with five evaluations (review/responses/round4/) say that the paper has not
shown (1) what the symbolic search adds over a choice among the eleven templates by GMM, or over the compression of a
nonparametric IV or control-function estimate into a formula; (2) how the procedure that the paper recommends (repeat
the search) performs, since every evaluation ran one search per sample; (3) where the failures come from: the
generation of candidates, the estimation of their constants or the selection; (4) the selective risk of the verdict
by law; (5) the confidence set with and without its guards, side by side; (6) the dependence of the output on the
units of the data. This evaluation is that test, of a final procedure and of its simpler competitors.

EXPECTATIONS (written by the lead before the commit)

Written on 2026-12-09, before the commit of this file and before any search of the design. They rest on Phases 12 to
17 and on the re-analysis of their records (phase21/summary.md, not pre-specified). Nothing of this evaluation had
been seen other than three trial samples of seed 900. "Error" is the error in the sample, "closer" compares two
estimates on the same run, "outside" and "inside" refer to the class of the laws, and a count is over the runs of the
four cells unless a cell is named. Each primary expectation fails if its threshold is missed, and is reported as
failed.

Primary.
P1  The search adds accuracy to the templates outside the class. p3 is closer to the law than b in more runs than
    it is farther in at least 12 of the 20 laws outside, and the median error of p3 over those runs is below that of
    b. (Phase 17, one search: 18 of 32 laws; medians 0.197 and 0.264.)
P2  The amended verdict of p3 outside the class. Where it is positive the formula is within 0.2 in at least 80% of
    the runs, and the mean over the laws with a positive verdict of the share within 0.2 is at least 65%. I do not
    expect 90% and 85%, the thresholds that Phase 17 missed (it gave 87% and 72%).
P3  The fallback rule. Outside the class, h_pen has a lower median error than p3 and than the penalized sieve, and
    more runs within 0.2 than either. (On the records of Phase 17, where the rule was first looked at: 0.176 against
    0.197 and 0.197; 638 against 566 and 570 of 1,120.)

Secondary, with the direction I expect.
S1  Inside the class. On the four textbook laws p3 and b do not differ: their median errors are within 0.01 and b is
    closer at least as often as p3. On the eight random laws p3 has the lower median error in at least 6.
S2  Pooling three searches adds little accuracy: outside the class the median error of p3 is within 10% of that of
    c1, on either side. On the random laws the true form is selected more often from p3 than from c1, by fewer than
    10 points.
S3  The control function. Outside the class, in strong, D9 and strong8, the control-function spline is closer than
    p3 in at least 85% of the runs. In strong, the formula that compresses that spline (dc, no instruments in its
    search, no refit) has a lower median error than p3: where the condition holds I expect the compression of the
    control-function estimate to beat the method. In het the median error of dc is above that of p3 or within 10%
    of it.
S4  The compression of the sieve (ds) is not more accurate than p3: its median error outside the class is above
    that of p3 in both cells.
S5  The search on the moment loss adds nothing: the median error of the set m is within 10% of that of c1 in both
    cells, and m is closer than c1 in fewer than 55% of the runs in which they differ.
S6  Where recovery fails it is the search that fails, not the selection. On the eight random laws, with the true
    form inserted (o) the selected formula has the true form in at least 80% of the runs; from p3, in fewer than
    60%.
S7  Units. With x and y multiplied by 100 the method is worse: the median error of u100 is at least 1.5 times that
    of c1 on the same samples, and its verdict is positive less often. With the normalized variables (unorm) the
    median error is within 15% of that of c1.
S8  The family xwave is the hardest: p3 is within 0.2 in fewer than 30% of its runs and the amended verdict is
    positive in fewer than 15%.
S9  Stability. The runs in which the three amended verdicts of c1, c2 and c3 are positive and the largest pairwise
    distance is at most 0.2 are within 0.2 more often than the runs with a positive amended verdict of p3.
S10 The guards. With the guards removed the report of p3 is positive in fewer runs than with them.
S11 The new baselines, outside the class at n = 2,000: the RKHS minimax estimator is closer than p3 in 40% to 65%
    of the runs, and the control-function spline is closer than it in most runs of strong and D9.
S12 The gain of h_pen over p3 in median error is largest in strong8.

Set after the trial, from its measured times, before the commit: kernel IV as coded in Phase 17 (`fit_kiv`) is
computed at n = 2,000 only (it took 485 s per sample at n = 8,000); the tuned kernel IV and the RKHS estimator of
`symiv.baselines.mliv` are computed in every cell. DeepIV is not run: untuned, its error on trial samples was above
that of every other baseline, and a tuned version is not part of this evaluation.

What is fixed (this file and phase18/laws.json were committed before the first search of the design was run, and
nothing below was changed afterwards; trial runs use seeds of 900 and above, are written to phase18/trial/ and are
not used):

- The refit, the selection, the report and the check: those of Phases 12 to 17, unchanged (`phase12.compute`:
  GMM refit with the pilot robust weight, 4 starts, the run's seed; J + BIC + structure term with w = 0.5; the
  identification report with tau = 0.2; `symiv.reduced_form.control_function_deviation` with its defaults and the
  threshold 0.10). Every candidate set below is scored by that code. The refit of a candidate and the S statistic of
  a candidate are deterministic functions of the sample, the candidate and the seed, so they are computed once per
  sample and reused across the candidate sets (`Memo`); the numbers are those of a separate computation per set.
- The seeds: 600-603, four per cell. No earlier experiment used a seed between 600 and 699. The fresh sample of a
  run has the seed + 100000, as in Phases 14 to 17.
- The cells:
    strong   D1, n = 2,000                   the control-function condition holds
    D9       nonlinear confounding, 2,000    it holds with a nonlinear control function
    het      D1 with het = 0.5, 2,000        it fails
    strong8  D1, n = 8,000
- The laws: 32. Twenty outside the class and eight inside it are drawn once by `--part laws` (generator seeds
  20261222 and 20261223; no screening other than the admissibility screen that the generator of the random laws
  already had); four are the textbook laws.
    outside the class (20), four from each family, with t = log x:
      wave    a t + sum_{k=1..3} lam b_k sin(0.8 k t + phi_k), one law for each lam in {0.25, 0.5, 1, 1.5}
      step    a t + b_1 atan(s_1 (t - c_1)) + b_2 atan(s_2 (t - c_2))
      level   a sqrt(x) + b atan(s (x - c))
      bump    a t + b cos(w t + phi) / (1 + (t - c)^2)
              (the four families of Phase 17, the same lines of code and the same ranges, new draws)
      xwave   a sqrt(x) + b sin(w x + phi)                      NEW: periodic in x, not in log x
              a ~ U(0.3, 1.0) and b = +-U(0.5, 1.5), the ranges of `level`; w ~ U(0.65, 2.5); phi ~ U(0, 2 pi).
              The range of w was computed from the design alone: in D1 log x is N(0, 2), so the central 90% of x
              runs from 0.098 to 10.2 and w (10.2 - 0.098) / (2 pi) lies between 1.0 and 4.0 periods. The sd of
              a sqrt(x) in D1 is 1.03 a (0.31 to 1.03) and that of the sine is |b| / sqrt(2) (0.35 to 1.06), so the
              oscillation is of the size of the trend, as in the other families. No estimate was looked at.
    inside the class (12): the four textbook laws (log, power, kink, saturation), and eight random laws of the
      grammar drawn by the generator and the screen of the thirty random laws of Phase 14 (`phase12._tree`,
      `phase12._admissible`, with the reference sample of Phase 14): the first four kept with two constants and the
      first four with three, a tree being rejected also if it has the form of a random law of Phase 12 or 14, of a
      law already kept, or of one of the eleven templates.
  32 laws x 4 cells x 4 seeds = 512 samples.
- The searches on each sample. The search is unseeded, so repetitions are independent given the sample.
    s1, s2, s3   three squared-error searches, exactly the search of `phase4.run` (generator `plain`), every cell
    m            the moment-loss search (`phase4.run`, generator `onestep`: `symiv.search.fit_symbolic_iv`, same
                 budget), cells strong and het
    e            the search that distils the cross-validated sieve curve (`phase4.run`, generator `distill`), cells
                 strong and het
    f            the same on the control-function spline curve (`phase17.fit_cf_spline`), cells strong and het
    u100, unorm  the units arm, cell strong: one squared-error search on the sample with x and y multiplied by 100,
                 and one on the sample with x divided by its median and y standardized
  Each front is saved, with the formula that PySR itself picks (its default rule, with its constants, no refit).
- The candidate sets. Each is refitted, selected from, reported and checked by the same code.
    c1      s1 + templates                      the method as evaluated in Phases 12 to 17
    p3      s1 + s2 + s3 + templates            THE FINAL PROCEDURE; its verdict is the amended verdict on this set
    c2, c3  s2 + templates, s3 + templates      for the stability measure only
    b       the templates alone
    s1only  s1 without the templates;  s3only  s1 + s2 + s3 without the templates
    m, e, f the front of that search + templates;  a  the six fronts + templates   (cells strong and het)
    o       p3 and the true form, written with the law's constants (laws inside the class)
  Pooling is that of `phase13_union.py`: the fronts are concatenated and identical strings are dropped;
  `phase12.compute` then merges the expressions that SymPy prints alike. Two candidates with the same form and
  different constants both stay.
  Standalone estimators, with no refit and no criterion: `ds`, `dc`, the formula that PySR picks in the search e and
  in the search f; and `sr`, the formula that PySR picks in s1 (symbolic regression without instruments).
  Hybrids, computed in the report: `h_pen` is the formula of p3 where its amended verdict is positive and the
  penalized sieve elsewhere; `h_cf` the same with the control-function spline.
- The baselines, on the sample of each run: the cross-validated sieve, the penalized sieve of Phase 14, kernel IV
  and the control-function spline, as in Phase 17; and those of `EXTRA_BASELINES` below when their module exists.
- What is recorded, per estimator and run: the error in the sample, RMS(f_hat - f0)/sd(f0), as in Phase 17; the
  same on a fresh sample; the error of the derivative with respect to log x as in Phase 17; the error over the
  observations with x between its 10th and 90th sample percentiles, divided by the same sd(f0) of the whole sample;
  nodes and constants; the wall time of each stage.
  Per candidate set: the selected formula and where it comes from; whether a candidate has the true form
  (`symiv.recovery.form_recovered`, with and without the bound on the number of constants) and whether the selected
  one has; the report with its guards and with the guards removed (`envelope_factor = cap_factor = 1e9`, as
  `phase13_conditions.py`); whether the set of forms not rejected holds the selected form alone; the
  control-function deviation and the amended verdict; whether a constant of the selected formula is at the bound;
  for p3 and c1, where the report is concordant, the verdict over the whole accepted set (`phase13_fullset.work`);
  the Jacobian diagnostics and the domain flags defined at `jacobian_diagnostics` and `domain_flags`.
  The stability measure: the functions selected from c1, c2 and c3, the largest of their three pairwise distances
  RMS(f_a - f_b)/sd(f0), and whether their three amended verdicts agree.
  The units arm: the formula selected on the rescaled data is carried back to the original units before its errors
  are computed; its report and check are computed on the rescaled data.
  Failures: every search that fails, candidate whose refit has no finite J, S statistic that is not finite, pilot
  weight that is rank deficient, candidate set, baseline or diagnostic that raises, and estimate that is not finite
  on the sample, is counted per run and tabulated.
- The report (`--part report`) is the function `report` below; its tables are fixed here. Intervals are 95%
  percentile intervals of a bootstrap that resamples LAWS (2,000 resamples, seed 20261225).

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import dataclasses  # noqa: E402
import importlib  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import deque  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait  # noqa: E402
from itertools import combinations  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

import phase12  # noqa: E402
import phase14  # noqa: E402
import phase17  # noqa: E402  (registers the laws of Phase 17; `fit_cf_spline`)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ID_KEYS, law_from, read  # noqa: E402
from phase14 import sign_test  # noqa: E402
from phase17 import fit_cf_spline  # noqa: E402

import symiv.identification as identification  # noqa: E402
from symiv import selection  # noqa: E402
from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.npiv import fit_kiv  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.expressions import parametrize, variables  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.reduced_form import control_function_deviation  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase18"
LAWS_FILE = OUT_DIR / "laws.json"
SEED0, SEEDS = 600, 4
TRIAL_SEED = 900
OUT_LAW_SEED, IN_LAW_SEED = 20261222, 20261223
BOOT_SEED, BOOT = 20261225, 2000
THRESHOLD = 0.10
BOUND = 10.0
FRESH_OFFSET = phase14.FRESH_OFFSET
CELLS = {"strong": ("D1", {}, 2000), "D9": ("D9", {}, 2000), "het": ("D1", {"het": 0.5}, 2000), "strong8": ("D1", {}, 8000)}
EXTRA_CELLS = ("strong", "het")  # the cells with the searches m, e and f
UNITS_CELL = "strong"
FAMILIES_OUT = ("wave", "step", "level", "bump", "xwave")
FAMILIES_IN = ("textbook", "random")
LAMS = (0.25, 0.5, 1.0, 1.5)
IN_LAWS = ("log", "power", "kink", "saturation")
N_RANDOM_PER_COUNT = 4
SEARCH_KIND = {"s1": "plain", "s2": "plain", "s3": "plain", "m": "onestep", "e": "distill", "f": "cf", "u100": "u100", "unorm": "unorm"}
PLAIN, EXTRA, UNITS = ("s1", "s2", "s3"), ("m", "e", "f"), ("u100", "unorm")
SETS = ("c1", "p3", "c2", "c3", "b", "s1only", "s3only", "m", "e", "f", "a", "o")  # the order of scoring; c1 first, so that its times are its own
PICKS = {"sr": "s1", "ds": "e", "dc": "f"}
BASELINES = ("sieve", "pen", "kiv", "cf")
# HOOK. Further baselines, name -> (module, function). The function is called as fit(X, y, Z, seed=seed) and returns a
# function of X. An entry whose module or function does not exist is skipped and listed in the report. The two names
# below are placeholders for the lead to set before the specification is committed.
EXTRA_BASELINES = {"kiv_tuned": ("symiv.baselines.mliv", "fit_kiv_tuned"), "rkhs": ("symiv.baselines.mliv", "fit_rkhs_minimax")}
FIELDS = (("error", "in the sample"), ("fresh", "on a fresh sample"), ("deriv", "derivative"), ("central", "central 80% of x"))
X0 = variables(1)[0]


def files(trial: bool) -> tuple[Path, Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "runs.jsonl", d / "arms.jsonl", d / "analysis.jsonl"


# ------------------------------------------------------------------ the laws


def out_laws() -> list[dict]:
    """The four families of `phase17.write_laws`, with its lines and its ranges, four laws each; and `xwave`."""
    rng = np.random.default_rng(OUT_LAW_SEED)
    sign = lambda: float(rng.choice([-1.0, 1.0]))  # noqa: E731
    out = []
    for lam in LAMS:
        a = float(rng.uniform(0.5, 1.5))
        b = rng.standard_normal(3) / np.arange(1, 4)
        phi = rng.uniform(0.0, 2 * np.pi, 3)
        terms = " + ".join(f"{lam * b[k]:.3f}*sin({0.8 * (k + 1):.1f}*log(x0) + {phi[k]:.3f})" for k in range(3))
        out.append(dict(name=f"wave_{int(100 * lam):03d}", family="wave", expr=f"{a:.3f}*log(x0) + {terms}", lam=lam, group="out"))
    for i in range(4):
        a = float(rng.uniform(0.3, 1.2))
        terms = " + ".join(f"{sign() * rng.uniform(0.4, 1.2):.3f}*atan({rng.uniform(1.5, 5.0):.3f}*(log(x0) - {rng.uniform(-1.5, 1.5):.3f}))"
                           for _ in range(2))
        out.append(dict(name=f"step_{i + 1}", family="step", expr=f"{a:.3f}*log(x0) + {terms}", lam=None, group="out"))
    for i in range(4):
        a, b = float(rng.uniform(0.3, 1.0)), sign() * float(rng.uniform(0.5, 1.5))
        s, c = float(rng.uniform(0.8, 3.0)), float(rng.uniform(0.5, 3.0))
        out.append(dict(name=f"level_{i + 1}", family="level", expr=f"{a:.3f}*sqrt(x0) + {b:.3f}*atan({s:.3f}*(x0 - {c:.3f}))", lam=None, group="out"))
    for i in range(4):
        a, b = float(rng.uniform(0.5, 1.5)), sign() * float(rng.uniform(0.5, 1.5))
        w_, phi, c = float(rng.uniform(1.0, 4.0)), float(rng.uniform(0.0, 2 * np.pi)), float(rng.uniform(-1.0, 1.0))
        out.append(dict(name=f"bump_{i + 1}", family="bump",
                        expr=f"{a:.3f}*log(x0) + {b:.3f}*cos({w_:.3f}*log(x0) + {phi:.3f})/(1 + (log(x0) - {c:.3f})**2)", lam=None, group="out"))
    for i in range(4):
        a, b = float(rng.uniform(0.3, 1.0)), sign() * float(rng.uniform(0.5, 1.5))
        w_, phi = float(rng.uniform(0.65, 2.5)), float(rng.uniform(0.0, 2 * np.pi))
        out.append(dict(name=f"xwave_{i + 1}", family="xwave", expr=f"{a:.3f}*sqrt(x0) + {b:.3f}*sin({w_:.3f}*x0 + {phi:.3f})", lam=None, group="out", w=w_))
    return out


def write_laws(workers: int = 3, chunk: int = 400) -> None:
    """The laws outside the class, then the random laws inside it by the loop of `phase14.draw_laws`: trees are drawn
    in sequence from one generator; a tree is kept if the quota of its number of constants is not full, it passes
    `phase12._admissible`, and it has the form of no law of the list `kept`. The checks that do not depend on the
    kept laws run in parallel (`phase14._tree_check_open`), and the trees are then taken in their order of drawing."""
    if LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} exists; the laws are drawn once")
    warnings.filterwarnings("ignore")
    X = phase14._reference_X()
    lo, hi = np.quantile(X[:, 0], (0.05, 0.95))
    laws_ = out_laws()
    for l in laws_:
        v = law_from(l["name"], l["expr"])(X)
        l.update(sd=float(v.std()), finite=bool(np.all(np.isfinite(v))))
        if l["family"] == "xwave":
            l["periods_central90"] = float(l["w"] * (hi - lo) / (2 * np.pi))
    rng = np.random.default_rng(IN_LAW_SEED)
    kept = ([dict(name=l["name"], expr=l["expr"]) for l in phase12.random_laws()]
            + [dict(name=l["name"], expr=l["expr"]) for l in phase14.laws() if l["group"] == "new"]
            + [dict(name=f"template {k}", expr=t) for k, t in TEMPLATES.items()])  # not to be drawn again
    n0, counts, reasons, tried, new = len(kept), {2: 0, 3: 0}, {}, 0, []

    def note(why):
        reasons[why] = reasons.get(why, 0) + 1

    with ProcessPoolExecutor(max_workers=workers) as pool:
        while min(counts.values()) < N_RANDOM_PER_COUNT:
            texts = [phase12._tree(rng, 3) for _ in range(chunk)]
            open_at_start = {p for p in counts if counts[p] < N_RANDOM_PER_COUNT}
            checks = list(pool.map(phase14._tree_check_open, [(t, tuple(sorted(open_at_start))) for t in texts], chunksize=10))
            for text, (p, ok, why) in zip(texts, checks):
                tried += 1
                if p in counts and counts[p] >= N_RANDOM_PER_COUNT:
                    note(f"quota of {p} constants full")
                    continue
                if p not in counts:
                    note("constants or not parsed")
                    continue
                if ok:
                    e = sp.sympify(text)
                    for k in kept:
                        if phase12._same_form(str(e), law_from(k["name"], k["expr"]), X[:2000]):
                            ok, why = False, f"form of {k['name']}"
                            break
                note(why)
                if not ok:
                    continue
                e = str(sp.sympify(text))
                counts[p] += 1
                name = f"g{len(kept) - n0 + 1:02d}"
                kept.append(dict(name=name, expr=e))
                new.append(dict(name=name, family="random", expr=e, lam=None, group="in", drawn=text, constants=p, nodes=n_nodes(e),
                                sd=float(law_from(name, e)(X).std()), finite=True, draw=tried))
                print(new[-1], flush=True)
                if min(counts.values()) >= N_RANDOM_PER_COUNT:
                    break
            print(f"# {tried} trees, {counts}", flush=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LAWS_FILE.write_text(json.dumps(dict(out_seed=OUT_LAW_SEED, in_seed=IN_LAW_SEED, tried=tried, reasons=reasons, laws=laws_ + new), indent=1))
    print(f"{len(laws_)} laws outside the class and {len(new)} inside it written; {tried} trees drawn; {reasons}")


def laws() -> list[dict]:
    drawn = json.loads(LAWS_FILE.read_text())["laws"] if LAWS_FILE.exists() else []
    return drawn + [dict(name=k, family="textbook", expr=None, lam=None, group="in") for k in IN_LAWS]


def law_key(l: dict) -> str:
    """The name under which the law is registered: the drawn laws carry a prefix."""
    return "p18_" + l["name"] if l["expr"] else l["name"]


for _l in laws():  # registered at import, so that `simulate` and the worker processes know them by name
    if _l["expr"]:
        LAWS[law_key(_l)] = law_from(law_key(_l), _l["expr"])


# ------------------------------------------------------------------ the design


def key(r: dict) -> tuple:
    return (r["setting"], r["law"], r["n"], r["seed"])


def searches_for(setting: str) -> list[str]:
    return list(PLAIN) + (list(EXTRA) if setting in EXTRA_CELLS else []) + (list(UNITS) if setting == UNITS_CELL else [])


def units(trial: bool = False):
    """Seeds are the outer loop, so an interrupted job leaves the cells balanced. The trial is one seed that the
    design does not use, the first random law and the first `xwave` law, in the cells strong and strong8."""
    ls = laws()
    if trial:
        ls = [next(l for l in ls if l["family"] == "random"), next(l for l in ls if l["family"] == "xwave")]
    for seed in ([TRIAL_SEED] if trial else [SEED0 + i for i in range(SEEDS)]):
        for l in ls:
            for setting, (design, params, n) in CELLS.items():
                if trial and setting not in ("strong", "strong8"):
                    continue
                yield dict(grid=l["group"], design=design, law=law_key(l), n=n, seed=seed, setting=setting, params=dict(params),
                           ops="default", searches=searches_for(setting))


# ------------------------------------------------------------------ the units arm


def variant_sample(s, variant: str):
    """The sample in other units, with the law in those units, and (a, b, c) such that a function g of the new
    regressor is f(x) = a + b g(c x) in the original ones. `u100`: x and y multiplied by 100. `unorm`: x divided by
    its sample median, y standardized."""
    if variant == "u100":
        a, b, c = 0.0, 0.01, 100.0
    else:
        a, b, c = float(s.y.mean()), float(s.y.std()), 1.0 / float(np.median(s.X[:, 0]))
    law_t = law_from(f"{s.law.name}_{variant}", (s.law.expr.xreplace({X0: X0 / c}) - a) / b)
    Xt, yt = s.X * c, (s.y - a) / b
    f0 = s.law(s.X)
    assert np.allclose(law_t(Xt), (f0 - a) / b, rtol=1e-8, atol=1e-8 * (1 + np.abs(f0).max() / b)), "the law in the new units"
    return dataclasses.replace(s, X=Xt, y=yt, law=law_t), (a, b, c)


def back_expr(expr: str, a: float, b: float, c: float) -> str:
    return str(a + b * sp.sympify(expr).xreplace({X0: c * X0}))


# ------------------------------------------------------------------ the searches


def search_task(job: dict) -> dict:
    """One search of one sample: one line of runs.jsonl. `plain`, `onestep` and `distill` are `phase4.run` with that
    generator alone; `cf` is the distillation of `phase4.run` with the control-function spline as the curve; the
    units arm is the plain generator of `phase4.run` on the rescaled sample."""
    warnings.filterwarnings("ignore")
    import phase4

    u, name = job["unit"], job["search"]
    kind = SEARCH_KIND[name]
    out = {k: u[k] for k in ID_KEYS} | dict(search=name, kind=kind)
    t0 = time.time()
    try:
        if kind in ("plain", "onestep", "distill"):
            rec = phase4.run(dict(u, gens=[kind]))
            gen = kind
        elif kind == "cf":
            from symiv.search import plain_regressor

            s = simulate(u["design"], u["law"], n=u["n"], seed=u["seed"], **u["params"])
            curve = fit_cf_spline(s.X, s.y, default_criterion(s))
            idx = np.random.default_rng(u["seed"]).choice(len(s.y), size=min(len(s.y), phase4.DISTILL_POINTS), replace=False)
            model = plain_regressor(**phase4.SEARCH)
            model.fit(s.X[idx], curve(s.X[idx]))
            rec, gen = dict(fronts={"cf": phase4.front(model)}, errors={}), "cf"
        else:
            s_t, _ = variant_sample(simulate(u["design"], u["law"], n=u["n"], seed=u["seed"], **u["params"]), kind)
            orig = phase4.simulate
            phase4.simulate = lambda *a, **k: s_t
            try:
                rec = phase4.run(dict(u, gens=["plain"]))
            finally:
                phase4.simulate = orig
            gen = "plain"
        if rec["errors"]:
            out["error"] = list(rec["errors"].values())[0]
        else:
            out["front"] = rec["fronts"][gen]
            if rec.get("sieve"):
                out["sieve"] = rec["sieve"]
    except Exception:
        out["error"] = traceback.format_exc()
    out["secs"] = time.time() - t0
    return out


# ------------------------------------------------------------------ the scoring


class Memo:
    """The refit of a candidate (`phase12.score`), its test of form (`phase12.form_recovered`), and the two-step fit
    and the S statistic of a candidate inside the report (`symiv.identification.fit_gmm`, `s_statistic`) are
    deterministic given the sample, the candidate, the seed and their other arguments. While installed, each is
    computed once per distinct call and its value reused; `saved` holds the time that the reuse saved, by stage, so
    that the time of a candidate set scored alone can be reported. Failures are counted."""

    def __init__(self):
        self.cache: dict = {}
        self.saved = dict(score=0.0, report=0.0)
        self.counts = dict(refits=0, refit_not_finite=0, report_fits=0, report_fit_not_finite=0, S=0, S_not_finite=0)
        self.fitted: dict[str, str] = {}
        self.refit_secs: dict[str, float] = {}

    def _call(self, stage, k, fn):
        if k in self.cache:
            val, secs = self.cache[k]
            self.saved[stage] += secs
            return val, False
        t = time.time()
        val = fn()
        self.cache[k] = (val, time.time() - t)
        return val, True

    @staticmethod
    def _k(v):
        return v.tobytes() if isinstance(v, np.ndarray) else repr(v)

    def install(self):
        self._orig = (phase12.score, phase12.form_recovered, identification.fit_gmm, identification.s_statistic)
        o_score, o_rec, o_gmm, o_S = self._orig

        def score(expr, *a, **k):
            cand, new = self._call("score", ("score", str(expr)), lambda: o_score(expr, *a, **k))
            if new:
                self.counts["refits"] += 1
                self.counts["refit_not_finite"] += not np.isfinite(cand.fit.J)
                self.fitted[str(expr)] = str(cand.fitted_expr)
                self.refit_secs[str(expr)] = self.cache[("score", str(expr))][1]
            return cand

        def form_recovered(expr, *a, **k):
            return self._call("score", ("rec", str(expr)), lambda: o_rec(expr, *a, **k))[0]

        def fit_gmm(form, X, y, crit, **k):
            kk = ("gmm", str(form.form), form.values.tobytes(), tuple(sorted((n, self._k(v)) for n, v in k.items())))
            fit, new = self._call("report", kk, lambda: o_gmm(form, X, y, crit, **k))
            if new:
                self.counts["report_fits"] += 1
                self.counts["report_fit_not_finite"] += not np.isfinite(fit.J)
            return fit

        def s_statistic(form, X, y, crit, theta0, *a, **k):
            kk = ("S", str(form.form), form.values.tobytes(), np.asarray(theta0, dtype=float).tobytes(), tuple(self._k(v) for v in a),
                  tuple(sorted((n, self._k(v)) for n, v in k.items())))
            val, new = self._call("report", kk, lambda: o_S(form, X, y, crit, theta0, *a, **k))
            if new:
                self.counts["S"] += 1
                self.counts["S_not_finite"] += not np.isfinite(val[0])
            return val

        phase12.score, phase12.form_recovered, identification.fit_gmm, identification.s_statistic = score, form_recovered, fit_gmm, s_statistic

    def remove(self):
        phase12.score, phase12.form_recovered, identification.fit_gmm, identification.s_statistic = self._orig


def canon(e) -> str:
    return str(sp.sympify(e))  # the key under which `phase12.compute` merges candidates


def at_bound(expr: str) -> bool:
    v = parametrize(expr, 1).values
    return bool(len(v) and np.any(np.abs(v) >= BOUND - 1e-6))


def one_set(rec: dict, exprs: list[str], templates: bool, s, crit, memo: Memo, allc: dict) -> dict:
    """`phase12.compute` on one candidate set (the call of `phase13_union.task`: the set as the plain front, an empty
    distilled front and an empty library path), then the report without its guards and the check. With
    `templates` the set is arm c of that function (the front and the templates); without, arm p (the front alone),
    which the function then reports on."""
    arm = "c" if templates else "p"
    phase12.PRIMARY = arm
    saved0 = dict(memo.saved)
    out = phase12.compute({k: rec[k] for k in ID_KEYS} | dict(fronts={"plain": {"exprs": list(exprs)}, "distill": {"exprs": []}}))
    sel, dg = out["arms"][arm], out["diagnostic"]
    assert dg["arm"] == arm
    pool = [c for c in out["candidates"] if ARM_SETS[arm] & set(c["sets"])]
    for c in pool:
        allc.setdefault(c["expr"], {k: c[k] for k in ("expr", "p", "nodes", "J", "score", "recovered", "exact")})
    secs = dict(score=out["secs"]["score"] + memo.saved["score"] - saved0["score"], report=out["secs"]["S"] + memo.saved["report"] - saved0["report"])
    t = time.time()
    saved1 = memo.saved["report"]
    rep = identification.identification_report(sel["expr"], [c["expr"] for c in pool], s.X, s.y, crit, seed=rec["seed"],
                                               envelope_factor=1e9, cap_factor=1e9)
    secs["report_unguarded"] = time.time() - t + memo.saved["report"] - saved1
    t = time.time()
    check = control_function_deviation(parametrize(sel["expr"], 1), s.X, s.y, s.Z)
    secs["check"] = time.time() - t
    n_u = sum(ch.in_set for ch in rep.candidates)
    return dict(n_candidates=sel["n_candidates"], coverage=bool(sel["coverage"]), coverage_exact=bool(sel["coverage_exact"]),
                recovered=bool(sel["recovered"]), exact=bool(sel["exact"]), found=sel["found"], expr=sel["expr"], origin=sel["sets"],
                p=sel["p"], nodes=allc[sel["found"]]["nodes"], J=sel["J"], score=sel["score"], rel_error=sel["rel_error"],
                verdict=dg["verdict"], S_selected=dg["S_selected"], critical=dg["critical"], max_distance=dg["max_distance"],
                n_in_set=dg["n_in_set"], truth_in_set=dg["truth_in_set"], first_stage_F=dg["first_stage_F"],
                verdict_u=rep.verdict, S_selected_u=rep.S_selected, max_distance_u=rep.max_distance, n_in_set_u=int(n_u),
                check=check, at_bound=at_bound(sel["expr"]), members=[c["expr"] for c in pool], secs=secs)


def score_task(rec: dict) -> dict:
    """Every candidate set of one sample: one line of arms.jsonl. A set that raises is recorded with its error and
    the others are still scored."""
    warnings.filterwarnings("ignore")
    ids = {k: rec[k] for k in ID_KEYS}
    saved = (phase12.simulate, phase12.library_path_candidates, phase12.PRIMARY)
    memo = None
    try:
        t0 = time.time()
        s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
        crit = default_criterion(s)
        W = pilot_weight(s.X, s.y, crit, kind=selection.WEIGHT)
        fr = {k: list(v["exprs"]) for k, v in rec["fronts"].items()}
        pool3 = list(dict.fromkeys(e for g in PLAIN for e in fr[g]))
        defs = {"c1": (fr["s1"], True), "p3": (pool3, True), "c2": (fr["s2"], True), "c3": (fr["s3"], True), "b": ([], True),
                "s1only": (fr["s1"], False), "s3only": (pool3, False)}
        for g in EXTRA:
            if g in fr:
                defs[g] = (fr[g], True)
        if all(g in fr for g in EXTRA):
            defs["a"] = (list(dict.fromkeys(e for g in PLAIN + EXTRA for e in fr[g])), True)
        if rec["grid"] == "in":
            defs["o"] = (pool3 + [str(s.law.expr)], True)
        canon_fr = {g: {canon(e) for e in ex} for g, ex in fr.items() if g not in UNITS}
        out = ids | dict(K=crit.K, weight_rank=int(np.linalg.matrix_rank(W)), sets={}, units={}, set_errors={},
                         searches={g: dict(n_exprs=len(v["exprs"]), pick=v["pick"], secs=rec["search_secs"][g]) for g, v in rec["fronts"].items()},
                         search_errors=rec.get("search_errors", []))
        phase12.library_path_candidates = lambda *a, **k: []
        phase12.simulate = lambda *a, **k: s
        memo, allc = Memo(), {}
        memo.install()
        for name in SETS:
            if name not in defs:
                continue
            try:
                st = one_set(rec, defs[name][0], defs[name][1], s, crit, memo, allc)
                st["sources"] = [g for g, cs in canon_fr.items() if st["found"] in cs] + (["templates"] if "templates" in st["origin"] else [])
                out["sets"][name] = st
            except Exception:
                out["set_errors"][name] = traceback.format_exc()
        memo.remove()
        index = {e: i for i, e in enumerate(allc)}
        out["cands"] = [dict(c, fitted=memo.fitted.get(e), secs=memo.refit_secs.get(e)) for e, c in allc.items()]
        for st in out["sets"].values():
            st["members"] = [index[e] for e in st["members"]]
        counts = dict(memo.counts)
        for variant in UNITS:  # the units arm: the same scoring on the sample in other units
            if variant not in fr:
                continue
            try:
                s_t, (a, b, c) = variant_sample(s, variant)
                phase12.simulate = lambda *a_, _s=s_t, **k: _s
                memo = Memo()
                memo.install()
                st = one_set(rec, fr[variant], True, s_t, default_criterion(s_t), memo, {})
                memo.remove()
                del st["members"]
                st.update(expr_back=back_expr(st["expr"], a, b, c), transform=[a, b, c])
                out["units"][variant] = st
                counts = {k: counts[k] + memo.counts[k] for k in counts}
            except Exception:
                out["set_errors"][variant] = traceback.format_exc()
        out.update(counts=counts, secs=time.time() - t0)
        return out
    except Exception:
        return ids | {"error": traceback.format_exc()}
    finally:
        if memo is not None:
            memo.remove()
        phase12.simulate, phase12.library_path_candidates, phase12.PRIMARY = saved


def finish(pool: ProcessPoolExecutor, marker: str) -> None:
    """Every record is on disk when this is called, so the pool is not waited for (see `phase16.finish`)."""
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {marker}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    """A sample is scored when each of its searches has a record and s1, s2 and s3 have a front. A failed search
    m, e, f, u100 or unorm leaves its candidate sets out of that sample (counted in the report); a failed s1, s2 or
    s3 is searched again when the job is run again."""
    RUNS, ARMS, _ = files(trial)
    todo_units = list(units(trial))
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo_units)} samples {'in the trial' if trial else 'in the design'}", flush=True)
    have: dict[tuple, dict] = {}
    for r in read(RUNS):
        d = have.setdefault(key(r), {})
        if "front" in r or r["search"] not in d or "front" not in d[r["search"]]:
            d[r["search"]] = r
    scored = {key(r) for r in read(ARMS) if "error" not in r}
    jobs = {key(u): u for u in todo_units if key(u) not in scored}
    jobs = dict(list(jobs.items())[:limit])

    def needed(u):
        d = have.get(key(u), {})
        return [g for g in u["searches"] if g not in d or (g in PLAIN and "front" not in d[g])]

    def score_rec(u):
        d = have[key(u)]
        return {k: u[k] for k in ID_KEYS} | dict(fronts={g: d[g]["front"] for g in u["searches"] if "front" in d[g]},
                                                 search_secs={g: d[g]["secs"] for g in u["searches"]},
                                                 search_errors=[g for g in u["searches"] if "front" not in d[g]])

    to_search = deque(dict(unit=u, search=g) for u in jobs.values() for g in needed(u))
    to_score = deque(score_rec(u) for u in jobs.values() if not needed(u))
    waiting = {k: set(needed(u)) for k, u in jobs.items() if needed(u)}
    print(f"{len(to_search)} searches and {len(jobs)} scorings to do ({len(scored)} scored)", flush=True)
    t0, n_done, pending = time.time(), 0, {}
    pool = ProcessPoolExecutor(max_workers=workers)
    with RUNS.open("a") as fs, ARMS.open("a") as fa:
        while to_search or to_score or pending:
            while len(pending) < workers and (to_score or to_search):
                if to_score:
                    pending[pool.submit(score_task, to_score.popleft())] = "score"
                else:
                    pending[pool.submit(search_task, to_search.popleft())] = "search"
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                kind, out = pending.pop(fut), fut.result()
                tag = f"{out['setting']:7s} {out['law']:14s} seed={out['seed']}"
                if kind == "search":
                    fs.write(json.dumps(out) + "\n")
                    fs.flush()
                    k, g = key(out), out["search"]
                    have.setdefault(k, {})[g] = out
                    if "error" in out:
                        print(f"search  {tag} {g} ERROR {out['error'].strip().splitlines()[-1]}", flush=True)
                    else:
                        print(f"search  {tag} {g:6s} {out['secs']:5.0f}s  {len(out['front']['exprs'])} formulas", flush=True)
                    waiting[k].discard(g)
                    if not waiting[k]:
                        if needed(jobs[k]):
                            print(f"        {tag} not scored: a squared-error search failed", flush=True)
                        else:
                            to_score.append(score_rec(jobs[k]))
                else:
                    fa.write(json.dumps(out) + "\n")
                    fa.flush()
                    n_done += 1
                    el = time.time() - t0
                    if "error" in out:
                        msg = "ERROR " + out["error"].strip().splitlines()[-1]
                    else:
                        p3 = out["sets"].get("p3", {})
                        msg = f"p3 {p3.get('verdict', 'missing'):17s} err {p3.get('rel_error', float('nan')):.3f}  scoring {out['secs']:.0f}s" + (
                            f"  SET ERRORS {sorted(out['set_errors'])}" if out["set_errors"] else "")
                    print(f"[{n_done}/{len(jobs)}] {tag} {msg}  {el:6.0f}s elapsed", flush=True)
    finish(pool, "run done")


# ------------------------------------------------------------------ the analysis


def jacobian_diagnostics(f, X, y, crit, W) -> dict | None:
    """The Jacobian of the standardized moments at the selected formula. With D the n x p matrix of derivatives of
    the formula in its constants at their estimates (central differences, `symiv.identification._jacobian`), A the
    n x K orthonormal instrument matrix of the criterion and W the K x K pilot weight of the selection (the inverse
    square root of A' diag(r^2) A with r the residuals of the sieve fit), G = W A' D / sqrt(n) is K x p. Because the
    columns of A have unit norm, A' D is of order sqrt(n), so G does not grow with n. Returned: the smallest singular
    value of G (`sv_min_raw`); and, after each column of G is scaled to unit norm, the smallest singular value
    (`sv_min`, between 0 and 1: near 0 when the constants are nearly collinear in the moments) and the ratio of
    the largest to the smallest (`cond`). None for a formula without constants."""
    theta = np.asarray(f.values, dtype=float)
    if len(theta) == 0:
        return None
    D = identification._jacobian(f, X, theta)
    G = W @ (crit.A.T @ D) / np.sqrt(len(y))
    if not np.all(np.isfinite(G)):
        return dict(finite=False)
    norms = np.linalg.norm(G, axis=0)
    raw = np.linalg.svd(G, compute_uv=False)
    sv = np.linalg.svd(G / np.clip(norms, 1e-300, None), compute_uv=False)
    return dict(finite=True, sv_min_raw=float(raw[-1]), sv_min=float(sv[-1]), cond=float(sv[0] / sv[-1]) if sv[-1] > 0 else float("inf"))


def domain_flags(expr: str, X: np.ndarray) -> dict:
    """A numerical check of the domain of a formula between the sample minimum and maximum of x, on 2,000 points
    equally spaced in x and 2,000 equally spaced in log x. `finite`: the formula is finite at every point.
    `den_sign_change`: the denominator of the formula, as `sympy.together` and `sympy.fraction` give it, takes
    both signs on the grid or is not finite somewhere on it. The check misses a pole whose denominator touches zero
    without changing sign, two sign changes between neighbouring points, a quotient inside a function (the
    denominator is taken at the top level only), a singularity that is not a zero of a denominator and falls
    between grid points (a logarithm or a fractional power of a quantity that turns negative there shows in
    `finite` only if a grid point lies in that region), and anything outside the range of the sample."""
    lo, hi = float(X.min()), float(X.max())
    G = np.concatenate([np.linspace(lo, hi, 2000), np.exp(np.linspace(np.log(lo), np.log(hi), 2000))])[:, None]
    out = dict(finite=bool(np.all(np.isfinite(parametrize(expr, 1)(G)))), den_sign_change=False)
    try:
        den = sp.fraction(sp.together(sp.sympify(expr)))[1]
        if den.free_symbols:
            d = parametrize(den, 1)(G)
            out["den_sign_change"] = bool(not np.all(np.isfinite(d)) or (d.min() < 0 < d.max()))
    except Exception:
        out["den_error"] = True
    return out


def baseline_fits() -> tuple[dict, list[str]]:
    """Name -> fit(X, y, Z, crit, seed), each returning a function of X; and the extra baselines that are absent."""
    fits = {"sieve": lambda X, y, Z, crit, seed: fit_sieve_iv(X, y, crit),
            "pen": lambda X, y, Z, crit, seed: phase14.fit_penalized_sieve(X, y, crit)[0],
            "kiv": lambda X, y, Z, crit, seed: fit_kiv(X, y, Z, seed=seed),
            "cf": lambda X, y, Z, crit, seed: fit_cf_spline(X, y, crit)}
    absent = []
    for name, (module, fn) in EXTRA_BASELINES.items():
        try:
            g = getattr(importlib.import_module(module), fn)
            fits[name] = lambda X, y, Z, crit, seed, g=g: g(X, y, Z, seed=seed)
        except (ImportError, AttributeError):
            absent.append(name)
    return fits, absent


def analyse_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    ids = {k: r[k] for k in ID_KEYS}
    try:
        t0 = time.time()
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        fresh = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"] + FRESH_OFFSET, **r["params"])
        X, y = s.X, s.y
        crit = default_criterion(s)
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        f0, f0f = s.law(X), fresh.law(fresh.X)
        sd = f0.std()
        tg = np.linspace(*np.log(np.quantile(X[:, 0], (0.05, 0.95))), 200)
        G = np.exp(tg)[:, None]
        d0 = np.gradient(s.law(G), tg)
        q10, q90 = np.quantile(X[:, 0], (0.10, 0.90))
        mid = (X[:, 0] >= q10) & (X[:, 0] <= q90)

        def rms(v, ref, scale):
            return float(np.sqrt(np.mean((v - ref) ** 2)) / scale) if np.all(np.isfinite(v)) else float("inf")

        def errors(g):
            v, vg = g(X), g(G)
            return dict(error=rms(v, f0, sd), fresh=rms(g(fresh.X), f0f, f0f.std()), central=rms(v[mid], f0[mid], sd),
                        deriv=rms(np.gradient(vg, tg), d0, np.sqrt(np.mean(d0**2))) if np.all(np.isfinite(vg)) else float("inf"))

        est, sets, times, fail = {}, {}, {}, dict(baseline_errors={}, estimator_errors={}, fullset_errors={})
        formulas = {name: st["expr"] for name, st in r["sets"].items()} | {name: st["expr_back"] for name, st in r["units"].items()}
        counts = {name: (st["p"], st["nodes"]) for name, st in list(r["sets"].items()) + list(r["units"].items())}
        for name, g in PICKS.items():
            if g in r["searches"]:
                formulas[name] = r["searches"][g]["pick"]
        funcs = {}
        for name, expr in formulas.items():
            try:
                funcs[name] = parametrize(expr, 1)
                p, nodes = counts.get(name) or (funcs[name].n_constants, n_nodes(expr))
                est[name] = errors(funcs[name]) | dict(p=p, nodes=nodes, domain=domain_flags(expr, X))
            except Exception:
                fail["estimator_errors"][name] = traceback.format_exc().strip().splitlines()[-1]
        fits, absent = baseline_fits()
        for name, fit in fits.items():
            if name == "kiv" and r["n"] > 2000:
                continue  # `fit_kiv` as coded costs minutes per sample at n = 8,000; see the docstring
            t = time.time()
            try:
                est[name] = errors(fit(X, y, s.Z, crit, r["seed"]))
            except Exception:
                fail["baseline_errors"][name] = traceback.format_exc().strip().splitlines()[-1]
            times[name] = time.time() - t

        cand_err: dict[int, float] = {}

        def oracle(members):
            best = float("inf")
            for i in members:
                if i not in cand_err:
                    try:
                        cand_err[i] = rms(parametrize(r["cands"][i]["fitted"], 1)(X), f0, sd)
                    except Exception:
                        cand_err[i] = float("inf")
                best = min(best, cand_err[i])
            return best

        keep = ("verdict", "verdict_u", "n_in_set", "n_in_set_u", "max_distance", "max_distance_u", "S_selected", "S_selected_u", "critical",
                "n_candidates", "coverage", "coverage_exact", "recovered", "exact", "origin", "sources", "at_bound", "expr", "truth_in_set")
        for name, st in list(r["sets"].items()) + list(r["units"].items()):
            sets[name] = {k: st[k] for k in keep if k in st} | dict(dev=st["check"]["dev"], check_p=st["check"]["p"])
            if "members" in st:
                sets[name]["oracle"] = oracle(st["members"])
                try:
                    sets[name]["jacobian"] = jacobian_diagnostics(funcs[name], X, y, crit, W)
                except Exception:
                    sets[name]["jacobian"] = dict(finite=False, error=traceback.format_exc().strip().splitlines()[-1])

        stab = None
        if all(k in funcs for k in ("c1", "c2", "c3")):  # the three single searches against one another
            v = {k: funcs[k](X) for k in ("c1", "c2", "c3")}
            d = [rms(v[a], v[b], sd) for a, b in combinations(v, 2)]
            am = [r["sets"][k]["verdict"] == "identified" and r["sets"][k]["check"]["dev"] <= THRESHOLD for k in v]
            stab = dict(distances=d, max_distance=max(d), forms=len({str(funcs[k].form) for k in v}), amended=am,
                        verdicts=[r["sets"][k]["verdict"] for k in v])

        fullset = {}
        for name in ("p3", "c1"):  # the verdict over the whole accepted set, where the report is concordant
            st = r["sets"].get(name)
            if st and st["verdict"] == "identified":
                t = time.time()
                try:
                    import phase13_fullset

                    rr = ids | dict(arms={"c": dict(expr=st["expr"], coverage=st["coverage"], recovered=st["recovered"], rel_error=st["rel_error"])},
                                    candidates=[dict(expr=r["cands"][i]["expr"], sets=["plain"]) for i in st["members"]],
                                    diagnostic=dict(verdict=st["verdict"]))
                    fs = phase13_fullset.work(rr, False)
                    fullset[name] = dict(verdict=fs["verdict_fullset"], diameter=fs["diameter"], n_forms=fs["n_forms"], at_bound=bool(fs["at_bound"]))
                except Exception:
                    fail["fullset_errors"][name] = traceback.format_exc().strip().splitlines()[-1]
                times["fullset_" + name] = time.time() - t

        fam = next(l for l in laws() if law_key(l) == r["law"])
        out = ids | dict(family=fam["family"], lam=fam.get("lam"), est=est, sets=sets, stability=stab, fullset=fullset,
                         first_stage_F=r["sets"]["c1"]["first_stage_F"] if "c1" in r["sets"] else None,
                         absent_baselines=absent, times=times, failures=fail, secs=time.time() - t0)
        return out
    except Exception:
        return ids | {"exception": traceback.format_exc()}


def analyse_all(workers: int, limit: int | None, trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    arms = {key(r): r for r in read(ARMS) if "error" not in r}
    done = {key(r) for r in read(ANALYSIS) if "exception" not in r}
    todo = [r for k, r in arms.items() if k not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} samples to analyse ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    with ANALYSIS.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(analyse_task, r) for r in todo]), 1):
            out = fut.result()
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if "exception" in out:
                print(f"[{i}/{len(todo)}] ERROR {out['exception'].strip().splitlines()[-1]}", flush=True)
            elif i % 10 == 0 or i == len(todo):
                print(f"[{i}/{len(todo)}] {time.strftime('%H:%M:%S')}", flush=True)
    finish(pool, "analysis done")


# ------------------------------------------------------------------ the report


def report(trial: bool) -> None:
    RUNS, ARMS, ANALYSIS = files(trial)
    searches, arms_all, an_all = read(RUNS), read(ARMS), read(ANALYSIS)
    arms = {key(r): r for r in arms_all if "error" not in r}
    rows = list({key(r): r for r in an_all if "exception" not in r}.values())
    out: list[str] = []
    w = out.append
    ls = laws()
    law_names = [law_key(l) for l in ls]

    def pct(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    def q(v, p):
        v = sorted(v)
        return v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")

    def f3(x):
        return "–" if x is None or (isinstance(x, float) and np.isnan(x)) else ("inf" if np.isinf(x) else f"{x:.3f}")

    def med(v):
        v = list(v)
        return f3(statistics.median(v)) if v else "–"

    # -- verdicts and errors
    def positive(r, name, rule):
        """rule: `report`, `amended`, `report_u`, `amended_u` (the last two with the guards removed)."""
        st = r["sets"].get(name)
        if st is None:
            return None
        v = st["verdict_u" if rule.endswith("_u") else "verdict"] == "identified"
        return bool(v and (not rule.startswith("amended") or st["dev"] <= THRESHOLD))

    def val(r, name, field="error"):
        if name in ("h_pen", "h_cf"):
            pos = positive(r, "p3", "amended")
            if pos is None:
                return None
            name = "p3" if pos else {"h_pen": "pen", "h_cf": "cf"}[name]
        e = r["est"].get(name)
        return None if e is None else e[field]

    def having(rs, *names, field="error"):
        return [r for r in rs if all(val(r, n, field) is not None for n in names)]

    # -- the bootstrap over laws
    def boot_idx(L):
        return np.random.default_rng(BOOT_SEED).integers(0, L, (BOOT, L))

    def ci_share(rs, num, den=lambda r: True):
        """95% interval of sum(num and den) / sum(den), laws resampled; a law with no run in the denominator stays
        in the resampling."""
        by: dict[str, list] = {}
        for r in rs:
            a = by.setdefault(r["law"], [0, 0])
            if den(r):
                a[1] += 1
                a[0] += bool(num(r))
        arr = np.array(list(by.values()), dtype=float)
        if len(arr) < 2 or arr[:, 1].sum() == 0:
            return ""
        idx = boot_idx(len(arr))
        k, n = arr[idx, 0].sum(axis=1), arr[idx, 1].sum(axis=1)
        v = k[n > 0] / n[n > 0]
        return f" [{100 * np.quantile(v, 0.025):.0f}–{100 * np.quantile(v, 0.975):.0f}%]"

    def ci_median(rs, fn):
        by: dict[str, list] = {}
        for r in rs:
            by.setdefault(r["law"], []).append(fn(r))
        arrs = [np.array(v, dtype=float) for v in by.values()]
        if len(arrs) < 2:
            return ""
        with np.errstate(invalid="ignore"):
            v = np.array([np.median(np.concatenate([arrs[i] for i in row])) for row in boot_idx(len(arrs))])
        v = v[np.isfinite(v)]
        return f" [{np.quantile(v, 0.025):.3f}–{np.quantile(v, 0.975):.3f}]" if len(v) else ""

    # -- groups
    o = [r for r in rows if r["grid"] == "out"]
    i_ = [r for r in rows if r["grid"] == "in"]
    cells = lambda rs: [(f"cell {c}", [r for r in rs if r["setting"] == c]) for c in CELLS]  # noqa: E731
    fams = lambda rs: [(f"family {f_}", [r for r in rs if r["family"] == f_]) for f_ in FAMILIES_OUT + FAMILIES_IN]  # noqa: E731
    by_law = lambda rs: [(n_, [r for r in rs if r["law"] == n_]) for n_ in law_names]  # noqa: E731
    classes = [("outside the class", o), ("inside the class", i_)]
    main_groups = classes + [(f"{cn}, {gn}", g) for cn, rs in classes for gn, g in cells(rs)] + fams(rows)
    main_groups = [(n_, g) for n_, g in main_groups if g]
    LABEL = {"c1": "c1: one search + templates", "p3": "p3: three searches + templates (final)", "b": "b: templates alone",
             "s1only": "s1only: one search, no templates", "s3only": "s3only: three searches, no templates", "m": "m: moment-loss search + templates",
             "e": "e: distilled sieve + templates", "f": "f: distilled CF spline + templates", "a": "a: six fronts + templates",
             "o": "o: p3 + the true form", "ds": "ds: PySR's pick, distilled sieve", "dc": "dc: PySR's pick, distilled CF spline",
             "sr": "sr: PySR's pick, squared error", "sieve": "cross-validated sieve", "pen": "penalized sieve", "kiv": "kernel IV",
             "cf": "control-function spline (assumes the condition)", "h_pen": "h_pen: p3 if amended positive, else penalized sieve",
             "h_cf": "h_cf: p3 if amended positive, else CF spline", "u100": "u100: x and y times 100", "unorm": "unorm: x / median, y standardized",
             "c2": "c2", "c3": "c3"} | {k: k for k in EXTRA_BASELINES}
    COMPETITORS = ("b", "s1only", "s3only", "m", "e", "f", "a", "o", "ds", "dc", "sr")
    all_baselines = BASELINES + tuple(k for k in EXTRA_BASELINES if any(k in r["est"] for r in rows))

    def paired(rs, main, others, field="error", head="Competitor"):
        w(f"| Runs | {head} | N | {main} closer | Sign test over runs, p | {head} closer | Equal | Laws with {main} closer in a majority of runs | "
          f"Median: {main} | {head.lower()} | 90th percentile: {main} | {head.lower()} |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for gname, g in rs:
            for b in others:
                if b == main:
                    continue
                gb = having(g, main, b, field=field)
                if not gb:
                    continue
                k = sum(val(r, main, field) < val(r, b, field) - 1e-9 for r in gb)
                k2 = sum(val(r, b, field) < val(r, main, field) - 1e-9 for r in gb)
                law_ = {}
                for r in gb:
                    law_.setdefault(r["law"], []).append(val(r, main, field) < val(r, b, field) - 1e-9)
                maj = sum(sum(v) > len(v) / 2 for v in law_.values())
                w(f"| {gname} | {LABEL[b]} | {len(gb)} | {pct(k, len(gb))}{ci_share(gb, lambda r: val(r, main, field) < val(r, b, field) - 1e-9)} | "
                  f"{sign_test(k, k + k2):.3g} | {pct(k2, len(gb))} | {len(gb) - k - k2} | {maj} of {len(law_)} | "
                  f"{med(val(r, main, field) for r in gb)} | {med(val(r, b, field) for r in gb)} | "
                  f"{f3(q([val(r, main, field) for r in gb], .9))} | {f3(q([val(r, b, field) for r in gb], .9))} |")
        w("")

    def levels(rs, names):
        w("| Runs | Estimator | N | " + " | ".join(f"Median, {lab} | 90th pct" for _, lab in FIELDS) + " | Within 0.1 | Within 0.2 | Median nodes | constants |")
        w("|---|---|---|" + "---|---|" * len(FIELDS) + "---|---|---|---|")
        for gname, g in rs:
            for n_ in names:
                gb = having(g, n_)
                if not gb:
                    continue
                cols = " | ".join(f"{med(val(r, n_, f_) for r in gb)}{ci_median(gb, lambda r: val(r, n_, f_)) if f_ == 'error' else ''} | "
                                  f"{f3(q([val(r, n_, f_) for r in gb], .9))}" for f_, _ in FIELDS)
                size = [r["est"][n_] for r in gb if n_ in r["est"] and "nodes" in r["est"][n_]]
                w(f"| {gname} | {LABEL[n_]} | {len(gb)} | {cols} | {pct(sum(val(r, n_) <= .1 for r in gb), len(gb))} | "
                  f"{pct(sum(val(r, n_) <= .2 for r in gb), len(gb))}{ci_share(gb, lambda r: val(r, n_) <= .2)} | "
                  f"{statistics.median(e['nodes'] for e in size) if size else '–'} | {statistics.median(e['p'] for e in size) if size else '–'} |")
        w("")

    n_design = len(list(units(trial)))
    w("# Phase 18: the final procedure (three searches pooled) against its simpler competitors\n")
    w(f"{len(rows)} samples analysed of {n_design} in the {'trial' if trial else 'design'}. Written by `experiments/phase18.py --part report`; the "
      "specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample, the derivative or the "
      f"central 80% of x is named. The amended verdict is positive when the report is concordant and the control-function deviation is at most {THRESHOLD}. "
      f"Intervals in brackets are 95% percentile intervals of a bootstrap over laws ({BOOT} resamples). \"Equal\" counts errors that differ by less than 1e-9 "
      "(the same formula selected); the sign test leaves them out.\n")
    if trial:
        w("THIS IS A TRIAL on a seed outside the design. Its numbers test the code and are not results.\n")
    absent = sorted({b for r in rows for b in r.get("absent_baselines", [])})
    if absent:
        w(f"Extra baselines not found when the analysis ran, and left out: {', '.join(absent)}.\n")

    # ---------------- 1
    w("## 1. Attribution: what each source of candidates adds\n")
    w("### 1.1 Errors of every estimator\n")
    levels(main_groups, ("p3", "c1") + COMPETITORS)
    for main in ("p3", "c1"):
        w(f"### 1.2 {main} against each competitor, error in the sample\n" if main == "p3" else f"### 1.3 {main} against each competitor, error in the sample\n")
        paired(main_groups, main, (("c1",) if main == "p3" else ()) + COMPETITORS)
    w("### 1.4 p3 against each competitor, the other errors (by class of law)\n")
    for field, lab in FIELDS[1:]:
        w(f"Error, {lab}:\n")
        paired(classes, "p3", ("c1",) + COMPETITORS, field=field)
    w("### 1.5 Where the selected formula comes from, and whether a candidate has the true form\n")
    w("| Runs | Set | N | Selected from a search and not a template | Selected formula in s1 | s2 | s3 | Median candidates | Smallest error among the candidates: median | within 0.2 | "
      "Selected: within 0.2 |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in main_groups:
        for name in ("p3", "c1", "a"):
            gb = [r for r in g if name in r["sets"]]
            if gb:
                st = [r["sets"][name] for r in gb]
                src = lambda k: pct(sum(k in s_["sources"] for s_ in st), len(st))  # noqa: E731
                w(f"| {gname} | {name} | {len(gb)} | {pct(sum('templates' not in s_['origin'] for s_ in st), len(st))} | {src('s1')} | {src('s2')} | {src('s3')} | "
                  f"{med(s_['n_candidates'] for s_ in st)} | {med(s_['oracle'] for s_ in st)} | {pct(sum(s_['oracle'] <= .2 for s_ in st), len(st))} | "
                  f"{pct(sum(val(r, name) <= .2 for r in gb), len(gb))} |")
    w("")
    w("Laws inside the class. \"True form\" is the test of `symiv.recovery.form_recovered` without the bound on the number of constants; \"with the bound\" "
      "adds that the candidate has no more constants than the law. Set o holds the true form by construction, so its row measures estimation and selection "
      "alone; the textbook laws are on the menu of templates, so every set with templates holds their form.\n")
    w("| Runs | Set | N | A candidate has the true form | with the bound | The selected formula has the true form | with the bound | Selected within 0.1 | within 0.2 |")
    w("|---|---|---|---|---|---|---|---|---|")
    for gname, g in [("inside the class", i_)] + [(f"family {f_}", [r for r in i_ if r["family"] == f_]) for f_ in FAMILIES_IN] + [
            (f"inside, {gn}", gg) for gn, gg in cells(i_)]:
        for name in SETS:
            gb = [r for r in g if name in r["sets"]]
            if gb:
                st = [r["sets"][name] for r in gb]
                w(f"| {gname} | {name} | {len(gb)} | {pct(sum(s_['coverage_exact'] for s_ in st), len(st))}{ci_share(gb, lambda r: r['sets'][name]['coverage_exact'])} | "
                  f"{pct(sum(s_['coverage'] for s_ in st), len(st))} | {pct(sum(s_['exact'] for s_ in st), len(st))} | {pct(sum(s_['recovered'] for s_ in st), len(st))} | "
                  f"{pct(sum(val(r, name) <= .1 for r in gb), len(gb))} | {pct(sum(val(r, name) <= .2 for r in gb), len(gb))} |")
    w("")
    w("### 1.6 By law: median error in the sample\n")
    cols = ("p3", "c1") + COMPETITORS
    w("| Law | Family | N | " + " | ".join(cols) + " | p3 closer than b | p3 closer than c1 |")
    w("|---|---|---|" + "---|" * len(cols) + "---|---|")
    for name, g in by_law(rows):
        if g:
            pb, pc = having(g, "p3", "b"), having(g, "p3", "c1")
            w(f"| {name} | {g[0]['family']} | {len(g)} | " + " | ".join(med(val(r, c) for r in having(g, c)) for c in cols) +
              f" | {pct(sum(val(r, 'p3') < val(r, 'b') - 1e-9 for r in pb), len(pb))} | {pct(sum(val(r, 'p3') < val(r, 'c1') - 1e-9 for r in pc), len(pc))} |")
    w("")

    # ---------------- 2
    w("## 2. The final procedure against one search\n")
    w("Errors: the rows of c1 in section 1.2. Verdicts and stability:\n")
    w("| Runs | N | Amended positive: p3 | c1 | both | p3 only | c1 only | Same form selected by p3 and c1 | Three single searches: one form | "
      "Largest pairwise distance: median | 90th pct | at most 0.1 | at most 0.2 | Three amended verdicts agree | Three report verdicts agree | "
      "c1 amended positive | of which positive in all three | of which p3 positive |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in main_groups:
        gb = [r for r in g if r.get("stability") and "p3" in r["sets"]]
        if not gb:
            continue
        P, C = (lambda r: positive(r, "p3", "amended")), (lambda r: positive(r, "c1", "amended"))
        st = [r["stability"] for r in gb]
        c_pos = [r for r in gb if C(r)]
        same = sum(str(parametrize(r["sets"]["p3"]["expr"], 1).form) == str(parametrize(r["sets"]["c1"]["expr"], 1).form) for r in gb)
        w(f"| {gname} | {len(gb)} | {pct(sum(P(r) for r in gb), len(gb))} | {pct(sum(C(r) for r in gb), len(gb))} | {sum(P(r) and C(r) for r in gb)} | "
          f"{sum(P(r) and not C(r) for r in gb)} | {sum(C(r) and not P(r) for r in gb)} | {pct(same, len(gb))} | {pct(sum(s_['forms'] == 1 for s_ in st), len(st))} | "
          f"{med(s_['max_distance'] for s_ in st)}{ci_median(gb, lambda r: r['stability']['max_distance'])} | {f3(q([s_['max_distance'] for s_ in st], .9))} | "
          f"{pct(sum(s_['max_distance'] <= .1 for s_ in st), len(st))} | {pct(sum(s_['max_distance'] <= .2 for s_ in st), len(st))}"
          f"{ci_share(gb, lambda r: r['stability']['max_distance'] <= .2)} | {pct(sum(len(set(s_['amended'])) == 1 for s_ in st), len(st))} | "
          f"{pct(sum(len(set(s_['verdicts'])) == 1 for s_ in st), len(st))} | {len(c_pos)} | {pct(sum(all(r['stability']['amended']) for r in c_pos), len(c_pos))} | "
          f"{pct(sum(P(r) for r in c_pos), len(c_pos))} |")
    w("")

    # ---------------- 3
    w("## 3. The verdict as a selective prediction\n")
    RULES = (("report", "report alone, guarded"), ("amended", "amended, guarded"), ("report_u", "report alone, unguarded"), ("amended_u", "amended, unguarded"))

    def selective(groups, names=("p3", "c1"), rules=RULES):
        w("| Runs | Set | Verdict | N | Positive | of which within 0.1 | within 0.2 (pooled over runs) | Laws with a positive verdict | "
          "Mean over those laws of the share within 0.2 | Laws with a positive verdict farther than 0.2 | Runs within 0.2 | of which the verdict is withheld |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for gname, g in groups:
            for name in names:
                gb = having([r for r in g if name in r["sets"]], name)
                if not gb:
                    continue
                for rule, rlab in rules:
                    pos = [r for r in gb if positive(r, name, rule)]
                    per: dict[str, list] = {}
                    for r in pos:
                        per.setdefault(r["law"], []).append(val(r, name) <= .2)
                    n_laws = len({r["law"] for r in gb})
                    good = [r for r in gb if val(r, name) <= .2]
                    w(f"| {gname} | {name} | {rlab} | {len(gb)} | {pct(len(pos), len(gb))}{ci_share(gb, lambda r: positive(r, name, rule))} | "
                      f"{pct(sum(val(r, name) <= .1 for r in pos), len(pos))} | {pct(sum(val(r, name) <= .2 for r in pos), len(pos))}"
                      f"{ci_share(gb, lambda r: val(r, name) <= .2, lambda r: positive(r, name, rule))} | {len(per)} of {n_laws} ({n_laws - len(per)} with none) | "
                      f"{f'{100 * statistics.mean(sum(v) / len(v) for v in per.values()):.1f}%' if per else '–'} | {sum(not all(v) for v in per.values())} | "
                      f"{len(good)} | {pct(sum(not positive(r, name, rule) for r in good), len(good))} |")
        w("")

    w("### 3.1 By class of law, by cell and by family\n")
    selective(main_groups)
    w("### 3.2 By law (p3, amended, guarded; and c1)\n")
    selective([(n_, g) for n_, g in by_law(rows) if g], rules=RULES[1:2])
    w("### 3.3 Verdicts against errors\n")
    for name in ("p3", "c1"):
        for guard, suffix in (("guarded", ""), ("unguarded", "_u")):
            for cname, g in classes:
                gb = having([r for r in g if name in r["sets"]], name)
                if not gb:
                    continue
                V = lambda r: r["sets"][name]["verdict" + suffix]  # noqa: E731
                A = lambda r: positive(r, name, "amended" + suffix)  # noqa: E731
                single = lambda r: r["sets"][name]["n_in_set" + suffix] == 0  # noqa: E731
                cats = [("Amended positive", A), ("  of which the selected form alone is not rejected", lambda r: A(r) and single(r)),
                        ("  of which other forms are not rejected", lambda r: A(r) and not single(r)),
                        ("Positive, withheld by the check", lambda r: V(r) == "identified" and not A(r)),
                        ("  of which the selected form alone is not rejected", lambda r: V(r) == "identified" and not A(r) and single(r)),
                        ("Discordant", lambda r: V(r) == "weakly identified"), ("Rejected", lambda r: V(r) == "rejected"), ("All", lambda r: True)]
                w(f"{name}, {guard} report, laws {cname}:\n")
                w("| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |")
                w("|---|---|---|---|---|")
                for cn, fn in cats:
                    gg = [r for r in gb if fn(r)]
                    k1, k2 = sum(val(r, name) <= .1 for r in gg), sum(val(r, name) <= .2 for r in gg)
                    w(f"| {cn} | {pct(len(gg), len(gb))} | {k1} | {k2 - k1} | {len(gg) - k2} |")
                w("")
    w("### 3.4 The guards, side by side\n")
    w("| Runs | Set | N | Concordant: guarded | unguarded | both | Rejected: guarded | unguarded | Median forms not rejected besides the selected: guarded | unguarded | "
      "Only the selected form not rejected: guarded | unguarded |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in main_groups:
        for name in ("p3", "c1"):
            st = [r["sets"][name] for r in g if name in r["sets"]]
            if st:
                cg, cu = [s_["verdict"] == "identified" for s_ in st], [s_["verdict_u"] == "identified" for s_ in st]
                w(f"| {gname} | {name} | {len(st)} | {pct(sum(cg), len(st))} | {pct(sum(cu), len(st))} | {sum(a and b for a, b in zip(cg, cu))} | "
                  f"{sum(s_['verdict'] == 'rejected' for s_ in st)} | {sum(s_['verdict_u'] == 'rejected' for s_ in st)} | {med(s_['n_in_set'] for s_ in st)} | "
                  f"{med(s_['n_in_set_u'] for s_ in st)} | {pct(sum(s_['n_in_set'] == 0 and s_['verdict'] != 'rejected' for s_ in st), len(st))} | "
                  f"{pct(sum(s_['n_in_set_u'] == 0 and s_['verdict_u'] != 'rejected' for s_ in st), len(st))} |")
    w("")
    w("### 3.5 The verdict over the whole accepted set (computed where the report is concordant)\n")
    w("| Runs | Set | Report concordant | Whole set computed | Whole set concordant | of which within 0.2 | Whole set concordant and the check passed | of which within 0.2 |")
    w("|---|---|---|---|---|---|---|---|")
    for gname, g in classes:
        for name in ("p3", "c1"):
            conc = [r for r in g if positive(r, name, "report")]
            fs = [r for r in conc if name in r["fullset"]]
            pos = [r for r in fs if r["fullset"][name]["verdict"] == "identified"]
            am = [r for r in pos if positive(r, name, "amended")]
            w(f"| {gname} | {name} | {len(conc)} | {len(fs)} | {len(pos)} | {pct(sum(val(r, name) <= .2 for r in pos), len(pos))} | {len(am)} | "
              f"{pct(sum(val(r, name) <= .2 for r in am), len(am))} |")
    w("")

    # ---------------- 4
    w("## 4. Hybrids: the formula where the amended verdict is positive, a nonparametric estimate elsewhere\n")
    levels(main_groups, ("p3", "h_pen", "pen", "h_cf", "cf"))
    paired(classes + [(f"outside, {gn}", g) for gn, g in cells(o)], "h_pen", ("pen", "p3"), head="Other")
    paired(classes + [(f"outside, {gn}", g) for gn, g in cells(o)], "h_cf", ("cf", "p3"), head="Other")

    # ---------------- 5
    w("## 5. The baselines against p3\n")
    n2 = lambda rs: [r for r in rs if r["n"] == 2000]  # noqa: E731
    bgroups = [(f"{cn}, n = 2,000, three cells", n2(rs)) for cn, rs in classes] + [(f"{cn}, {gn}", g) for cn, rs in classes for gn, g in cells(rs)]
    bgroups = [(n_, g) for n_, g in bgroups if g]
    for field, lab in FIELDS:
        w(f"Error, {lab}:\n")
        paired(bgroups, "p3", all_baselines, field=field, head="Baseline")
    levels([(n_, g) for n_, g in bgroups], all_baselines)

    # ---------------- 6
    w("## 6. Units\n")
    w(f"Cell {UNITS_CELL}. The same sample searched and scored with x and y multiplied by 100 (u100) and with x divided by its median and y standardized "
      "(unorm); the selected formula is carried back to the original units before its error is computed. c1 is the single search in the original units; "
      "c2 is a second search in the original units, so the row of c2 shows what a repetition of the search alone changes.\n")
    ug = [(cn, [r for r in rs if r["setting"] == UNITS_CELL]) for cn, rs in classes]
    levels(ug, ("c1", "c2", "u100", "unorm"))
    paired(ug, "c1", ("c2", "u100", "unorm"), head="Variant")
    w("| Runs | Variant | N | Report concordant: c1 | variant | Same report verdict | Amended positive: c1 | variant | Same amended verdict | "
      "Amended positive within 0.2: c1 | variant | A constant at the bound: c1 | variant | Variant not finite on the sample |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in ug:
        for v_ in ("c2", "u100", "unorm"):
            gb = having([r for r in g if v_ in r["sets"] and "c1" in r["sets"]], "c1", v_)
            if gb:
                R, A = (lambda r, n_: positive(r, n_, "report")), (lambda r, n_: positive(r, n_, "amended"))
                a1, av = [r for r in gb if A(r, "c1")], [r for r in gb if A(r, v_)]
                w(f"| {gname} | {v_} | {len(gb)} | {sum(R(r, 'c1') for r in gb)} | {sum(R(r, v_) for r in gb)} | "
                  f"{pct(sum(r['sets']['c1']['verdict'] == r['sets'][v_]['verdict'] for r in gb), len(gb))} | {len(a1)} | {len(av)} | "
                  f"{pct(sum(A(r, 'c1') == A(r, v_) for r in gb), len(gb))} | {pct(sum(val(r, 'c1') <= .2 for r in a1), len(a1))} | "
                  f"{pct(sum(val(r, v_) <= .2 for r in av), len(av))} | {pct(sum(r['sets']['c1']['at_bound'] for r in gb), len(gb))} | "
                  f"{pct(sum(r['sets'][v_]['at_bound'] for r in gb), len(gb))} | {sum(np.isinf(val(r, v_)) for r in gb)} |")
    w("")

    # ---------------- 7
    w("## 7. Jacobian diagnostics and domain flags\n")
    w("Terciles of the smallest singular value of the standardized moment Jacobian of the selected formula (`jacobian_diagnostics`), within each group of runs; "
      "formulas without constants or with a Jacobian that is not finite are counted apart.\n")
    w("| Runs | Set | Diagnostic | Tercile | N | Range | Median error | Within 0.2 | Amended positive | of which within 0.2 |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in classes:
        for name in ("p3", "c1"):
            gb = having([r for r in g if name in r["sets"]], name)
            ok = [r for r in gb if (r["sets"][name].get("jacobian") or {}).get("finite")]
            for diag, dlab in (("sv_min", "columns scaled"), ("sv_min_raw", "unscaled"), ("cond", "condition number, columns scaled")):
                srt = sorted(ok, key=lambda r: r["sets"][name]["jacobian"][diag])
                for t_ in range(3):
                    gg = srt[t_ * len(srt) // 3:(t_ + 1) * len(srt) // 3]
                    if gg:
                        am = [r for r in gg if positive(r, name, "amended")]
                        w(f"| {gname} | {name} | {dlab} | {('lowest', 'middle', 'highest')[t_]} | {len(gg)} | "
                          f"{gg[0]['sets'][name]['jacobian'][diag]:.3g} to {gg[-1]['sets'][name]['jacobian'][diag]:.3g} | {med(val(r, name) for r in gg)} | "
                          f"{pct(sum(val(r, name) <= .2 for r in gg), len(gg))} | {len(am)} | {pct(sum(val(r, name) <= .2 for r in am), len(am))} |")
            rest = [r for r in gb if r not in ok]
            if rest:
                w(f"| {gname} | {name} | no constants, or not finite | – | {len(rest)} | – | {med(val(r, name) for r in rest)} | "
                  f"{pct(sum(val(r, name) <= .2 for r in rest), len(rest))} | {sum(positive(r, name, 'amended') for r in rest)} | – |")
    w("")
    w("Domain flags of the selected or picked formula between the sample minimum and maximum of x (`domain_flags`):\n")
    w("| Estimator | N | Not finite somewhere on the grid | Denominator changes sign on the grid | Either, among amended positive verdicts | Not finite on the sample |")
    w("|---|---|---|---|---|---|")
    for name in ("p3", "c1") + COMPETITORS + UNITS:
        gb = [r for r in rows if name in r["est"] and "domain" in r["est"][name]]
        if gb:
            d = [r["est"][name]["domain"] for r in gb]
            am = [r for r in gb if name in r["sets"] and positive(r, name, "amended")]
            bad = lambda r: (not r["est"][name]["domain"]["finite"]) or r["est"][name]["domain"]["den_sign_change"]  # noqa: E731
            w(f"| {LABEL[name]} | {len(gb)} | {pct(sum(not x["finite"] for x in d), len(d))} | {pct(sum(x["den_sign_change"] for x in d), len(d))} | "
              f"{pct(sum(bad(r) for r in am), len(am)) if name in SETS + UNITS else '–'} | {sum(np.isinf(val(r, name)) for r in gb)} |")
    w("")

    # ---------------- 8
    w("## 8. Failures and wall times\n")
    w("| Failure | Count | Out of |")
    w("|---|---|---|")
    n_s = len(searches)
    for kind in dict.fromkeys(SEARCH_KIND.values()):
        ss = [r for r in searches if r["kind"] == kind]
        if ss:
            w(f"| Search `{kind}` failed (records with an error; a failed squared-error search is repeated) | {sum('error' in r for r in ss)} | {len(ss)} searches |")
    w(f"| Sample whose scoring raised | {sum('error' in r for r in arms_all)} | {len(arms_all)} scoring records |")
    A = list(arms.values())
    tot = lambda k: sum(r["counts"][k] for r in A)  # noqa: E731
    w(f"| Candidate set that raised | {sum(len(r['set_errors']) for r in A)} | {sum(len(r['sets']) + len(r['units']) + len(r['set_errors']) for r in A)} sets |")
    for name in SETS + UNITS:
        k = sum(name in r["set_errors"] for r in A)
        if k:
            w(f"| – of which set {name} | {k} | |")
    w(f"| Refit without a finite J | {tot('refit_not_finite') if A else 0} | {tot('refits') if A else 0} refits |")
    w(f"| Two-step fit inside the report without a finite J | {tot('report_fit_not_finite') if A else 0} | {tot('report_fits') if A else 0} fits |")
    w(f"| S statistic not finite | {tot('S_not_finite') if A else 0} | {tot('S') if A else 0} S statistics (guarded and unguarded) |")
    w(f"| Pilot weight rank deficient | {sum(r['weight_rank'] < r['K'] for r in A)} | {len(A)} samples |")
    w(f"| Samples with a search m, e, f, u100 or unorm missing | {sum(bool(r['search_errors']) for r in A)} | {len(A)} samples |")
    w(f"| Sample whose analysis raised | {sum('exception' in r for r in an_all)} | {len(an_all)} analysis records |")
    for kind, lab in (("baseline_errors", "Baseline that raised"), ("estimator_errors", "Formula that could not be evaluated"), ("fullset_errors", "Whole-set verdict that raised")):
        names = sorted({n_ for r in rows for n_ in r["failures"][kind]})
        w(f"| {lab} | {sum(len(r['failures'][kind]) for r in rows)}{' (' + ', '.join(names) + ')' if names else ''} | {len(rows)} samples |")
    for name in ("p3", "c1") + COMPETITORS + UNITS + all_baselines:
        gb = having(rows, name)
        bad = {f_: sum(np.isinf(val(r, name, f_)) for r in gb) for f_, _ in FIELDS}
        if any(bad.values()):
            w(f"| Estimate not finite, {LABEL[name]}: " + ", ".join(f"{lab} {k}" for (f_, lab), k in zip(FIELDS, bad.values())) + f" | {sum(bad.values())} | {len(gb)} runs |")
    w(f"| Check not computable (deviation infinite) | {sum(np.isinf(s_['dev']) for r in rows for s_ in r['sets'].values())} | {sum(len(r['sets']) for r in rows)} sets |")
    w("")
    w("Wall times in seconds, per sample. The time of a candidate set is that of the set scored alone (the time saved by reusing refits and S statistics "
      "across sets is added back). The machine ran other jobs.\n")
    w("| Stage | n | N | Median | 90th percentile |")
    w("|---|---|---|---|---|")
    stages: dict[tuple, list] = {}
    for r in A:
        for g, sv in r["searches"].items():
            stages.setdefault((f"search {g} ({SEARCH_KIND[g]})", r["n"]), []).append(sv["secs"])
        for name, st in list(r["sets"].items()) + list(r["units"].items()):
            if name in ("c1", "p3", "b", "a", "u100"):
                for k, lab in (("score", "refit and selection"), ("report", "report"), ("report_unguarded", "report, unguarded"), ("check", "check")):
                    stages.setdefault((f"{name}: {lab}", r["n"]), []).append(st["secs"][k])
        stages.setdefault(("scoring of all sets of a sample, as run", r["n"]), []).append(r["secs"])
    for r in rows:
        for k, v in r["times"].items():
            stages.setdefault((f"analysis: {k}", r["n"]), []).append(v)
        stages.setdefault(("analysis of a sample, as run", r["n"]), []).append(r["secs"])
    for (stage, n_), v in stages.items():
        w(f"| {stage} | {n_} | {len(v)} | {statistics.median(v):.1f} | {q(v, .9):.1f} |")
    w("")
    w("## 9. The laws and the first stage\n")
    w("| Name | Class | Family | Formula | sd over the reference regressor of D1 |")
    w("|---|---|---|---|---|")
    for l in ls:
        w(f"| {law_key(l)} | {l['group']} | {l['family']} | `{l['expr'] or str(LAWS[l['name']].expr)}` | {f3(l.get('sd'))} |")
    w("")
    w("| Cell | N | Median first-stage F |")
    w("|---|---|---|")
    for name, g in cells(rows):
        g = [r for r in g if r.get("first_stage_F")]
        if g:
            w(f"| {name} | {len(g)} | {statistics.median(r['first_stage_F'][0] for r in g):.0f} |")
    (OUT_DIR / ("trial/summary.md" if trial else "summary.md")).write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"{len(out)} lines written to {OUT_DIR / ('trial/summary.md' if trial else 'summary.md')}")


def count(trial: bool) -> None:
    us = list(units(trial))
    by = {g: sum(g in u["searches"] for u in us) for g in SEARCH_KIND}
    kinds: dict[tuple, int] = {}
    for u in us:
        for g in u["searches"]:
            kinds[(SEARCH_KIND[g], u["n"])] = kinds.get((SEARCH_KIND[g], u["n"]), 0) + 1
    print(f"{len(us)} samples: {len({u['law'] for u in us})} laws x {len({u['setting'] for u in us})} cells x {len({u['seed'] for u in us})} seeds")
    print("by class:", {g: sum(u["grid"] == g for u in us) for g in ("out", "in")}, " by cell:", {c: sum(u["setting"] == c for u in us) for c in CELLS})
    print("searches by name:", by, " total:", sum(by.values()))
    print("searches by kind and n:", {f"{k} n={n}": v for (k, n), v in sorted(kinds.items())})
    print("candidate sets scored:", sum(7 + (4 if u["setting"] in EXTRA_CELLS else 0) + (u["grid"] == "in") + (2 if u["setting"] == UNITS_CELL else 0) for u in us))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["laws", "run", "analyse", "report", "count"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="write to phase18/trial/ (test runs, not used)")
    a = ap.parse_args()
    if a.part == "laws":
        write_laws(a.workers)
    elif a.part == "count":
        count(a.trial)
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    else:
        report(a.trial)
