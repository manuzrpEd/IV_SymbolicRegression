"""Phase 26: GMM selection among a library of economic functional forms, extended by a symbolic search — accuracy
against the number of regressors d = 1, 2, 3 and against the sample size n, for the function, its partial
derivatives and its elasticities, against nonparametric IV and parametric 2SLS. Specified before any of its data
were drawn.

    python experiments/phase26.py --part laws                   # draws the random laws once -> phase26/laws.json (before the commit)
    python experiments/phase26.py --part count                  # prints the design; writes nothing
    python experiments/phase26.py --part check                  # the draws: no two samples share an array -> phase26/draws_check.md
    python experiments/phase26.py --part run --workers 2        # searches, library, scoring, report; resumable -> phase26/runs.jsonl
    python experiments/phase26.py --part analyse --workers 2    # errors and baselines, no search; resumable -> phase26/analysis.jsonl
    python experiments/phase26.py --part report                 # -> phase26/summary.md
    python experiments/phase26.py --part figures                # -> phase26/figures/*.pdf
    python experiments/phase26.py --part expectations           # -> phase26/expectations.md
    add --trial to any part: the trial units on trial seed indices, written to phase26/trial/ (never read by the analysis)

Why. The development trials of Phase 25 (trial seeds; `phase25/trial/*.md`) found that on laws that are on a list —
the template list or the compositional library of univariate blocks combined by sum, product, CES, min or max — the
procedure finds the true form and is far more accurate than nonparametric IV, more so for derivatives; and that on
laws inside the class that are on no list, no generator of candidates (squared-error search on y, search on a
distilled nonparametric fit, the library) reliably produces the true form. This evaluation measures both sides on
new samples, as curves over d and n, with the procedure defined by the generation study's recommendation.

EXPECTATIONS — written before the specification was committed and before any sample of the design was drawn
-------------------------------------------------------------------------------------------------------------
Notation. "NP" are the nonparametric baselines sieve (the tensor sieve for d >= 2, the additive one for d = 1), pen,
kiv, rkhs, cf, and at d = 1 also pen_paper. "Best NP" in a set of samples is the NP baseline with the smallest median
there. "P closer than b" is the paired count of the report (ties within 1e-9 count against P). Unless stated, the
homoskedastic cells. Group A has 3 laws x 12 seeds = 36 samples per (d, n) cell. "Positive" is the verdict P reports
(d = 1: the amended verdict; d > 1: "identified").
  E1  Listed laws, function, d >= 2. In group A at d = 2 and 3, all five n (360 samples), P is closer than each of
      sieve, pen, kiv, rkhs, cf, loglin and translog in at least 70% of the samples (every one of the seven).
  E2  Listed laws, derivatives. In group A, pooled over the five n of each d: the median derivative error of P is
      below half the median of the best NP at d = 2 and at d = 3, and below the median of the best NP at d = 1.
  E3  Listed laws, elasticities, d >= 2. In at least 9 of the 10 (d, n) cells of group A with d >= 2, the median
      elasticity error of P (RMS over the interior points) is below the median of each of sieve, pen, kiv, rkhs, cf
      and translog.
  E4  The curve over n, listed laws. In group A, for every d, the median function error of P at n = 4,000 is at most
      half its median at n = 250; and at d = 3 the median of P at n = 250 is below the median of the best NP at
      n = 4,000.
  E5  The curve over d, listed laws, and the original procedure. In group A at n = 1,000: the ratio (median of the
      best NP) / (median of P) is larger at d = 2 than at d = 1 and larger at d = 3 than at d = 1; and, pooled over
      d, the median function error of P is at most that of O, both in group A and in group B.
  E6  Off the lists the procedure does not beat its own first step (an expected failure, stated as such):
      (a) in group B, all d and n (540 samples), cf is closer than P in at least 60%;
      (b) P selects the true form (`exact`) in fewer than 25% of the group-B samples (all cells);
      (c) in group C at n = 4,000 (108 samples), cf is closer than P in at least 75%.
  E7  Where the control-function condition fails. In the heteroskedastic cell (n = 1,000), group A: P is closer than
      cf in at least 60% of the 108 samples; and at d >= 2 (72 samples) P is closer than each of sieve, pen, kiv and
      rkhs in at least 70%.
  E8  The verdict. (a) Of all samples (every group and cell) in which P is positive, at least 90% have function error
      at most 0.2. (b) In group A at n = 2,000 and 4,000 (216 samples), P is positive in at least 50%.
Each is a boolean function of the analysis records, coded in the functions `E1` ... `E8` below and evaluated by
`--part expectations`; no reading is left open. A part with no samples makes its expectation undecidable (met = None).
-------------------------------------------------------------------------------------------------------------

WHAT IS FIXED (this file is committed before the first sample of the design is drawn; the trial uses seed indices of
1,990,500 and above, is written to phase26/trial/ and is not read by the analysis):

The procedure P, for every d and n:
  first step  the control-function spline `symiv.baselines.multi.fit_control_function` (its own tuning rule), whose
              fitted values at the sample points are the target of the library and of the searches.
  library     the compositional library `symiv.library_compose` fitted by least squares to that target; the 40 best
              forms by n log(RSS/n) + p log n, with their fitted constants as starting values. d = 1, 2: the ranking of
              `library_compose.prescreen` (73 and 245 forms). d = 3 (1,715 forms): the pre-screen rule
              `symiv.library_screen.FAST` (stage 1: every form, one start, 12 evaluations on 150 rows; stage 2: the
              best 100 fully fitted), because the ranking of `library_compose.prescreen` costs about 180 worker-seconds
              per sample at d = 3 and pushed a sample of P above ten worker-minutes at n = 1,000 (measured on trial
              draws; `symiv/library_screen.py` documents the rule and tests that it keeps the listed laws of d = 3).
  searches    three squared-error PySR searches on (X, target) (`symiv.search.plain_regressor`, 40 iterations,
              maxsize 15, the operators + - * / ^ max log exp, 2 Julia threads per process), each with
              `random_state = derived_seed("phase26/search", index, law, cell, d, n, name)`, recorded. PySR runs
              multithreaded, so a search is not reproducible from its seed; the seed only fixes its start.
  candidates  the templates (`symiv.templates_multi.templates_for(d)`: the multi-regressor list for d >= 2, the
              one-regressor list for d = 1) + the 40 library forms + the three fronts; identical SymPy strings merged.
  selection   every candidate refitted once by `symiv.selection.score` (GMM, pilot robust weight, 4 starts, bound 10,
              instruments `symiv.criteria.multi.multi_criterion`); the selected formula minimises J + BIC +
              0.5 nodes ln(9 + d) (ties: fewer constants, then fewer nodes).
  verdict     `symiv.identification.identification_report` (defaults) on the selected formula and all candidates.
              d = 1: the amended verdict — report "identified" and the control-function deviation of
              `symiv.reduced_form_multi.control_function_deviation_multi` (for d = 1 the stable one-regressor check)
              at most 0.10. d > 1: the report alone; the multi-regressor check is computed and recorded only.
Arms computed on the same sample (their candidates are scored once, in the same refit as P):
  T       the templates alone                              LT   library + templates (no search)
  ST      the three searches + templates (no library)      oracle  the true form with estimated constants (A, B)
  O       the paper's original procedure: three squared-error searches on y + templates, with its report and
          check — only in the cells at n = 1,000 (homoskedastic and heteroskedastic), to keep the cost down.
Baselines (each with its own tuning rule, fixed in `symiv.baselines.multi`, the same rule at every (d, n)):
  sieve_add      cross-validated additive spline sieve 2SLS        sieve_tensor  cross-validated tensor sieve (d >= 2)
  pen            the penalized P-spline sieve, kind "tensor" (the version kept by the trial `phase25/trial/pensieve.md`;
                 at d = 1 it is the additive P-spline)
  pen_paper      d = 1 only: the paper's penalized sieve (`phase14.fit_penalized_sieve`)
  kiv, rkhs      tuned kernel IV and RKHS minimax on d columns     cf  the control-function spline (P's first step)
  loglin         2SLS of y on (1, log x_j): Cobb-Douglas           translog  2SLS translog
  At d = 1 `fit_sieve_tensor` is `fit_sieve_additive`, so sieve_tensor is not computed and the curves use sieve_add.
Laws: `phase26/laws.json`, written once by `--part laws` before the commit (code: `draw_laws`). For each d, nine:
  A  listed (on the template list or in the library, verified by `containment`): d = 1 log, power, saturation;
     d >= 2 Cobb-Douglas, CES, Leontief in logs (log of min of the inputs times constants; written with Max).
     Saturation x power, also named in the plan, is left out to keep three laws per group at every d.
  B  inside the class, on no list (verified): one hand-chosen economic form — d = 1 a generalised hump
     2 x^0.6 exp(-0.3 x^0.8) (the template `hump` has exponent 1 on both); d >= 2 the log of a linear aggregate —
     and the first two random laws of `phase25_common.draw_random_laws(d, ., seed=RANDOM_SEED)` that the library
     and the templates do not reproduce and that do not have the form of a random law of Phase 18 or of the
     Phase 25 trials. RANDOM_SEED is new.
  C  outside the class, from `phase25_common.out_laws(d, seed=OUT_SEED)` (a new seed), scaled to sd 2 on a
     reference sample: d = 1 additive wave, step, bump; d >= 2 additive wave, additive step and the interaction
     `xstep` (a product of two arctangent steps).
  "kind" (how elasticities are defined, `symiv.metrics_multi`): "level" for positive laws in levels, "log" otherwise.
Cells: d in {1, 2, 3} x n in {250, 500, 1,000, 2,000, 4,000}, homoskedastic (`symiv.dgp.multi`, the defaults);
  and the heteroskedastic cell (het = 0.5) at n = 1,000 for every d, where the control-function condition fails.
Samples: seed indices 0 .. SEEDS - 1 for every law and cell (SEEDS below). Every sample is `simulate_multi` with
  tag "phase26": its generator is seeded by SHA-256 of "phase26|law|cell|d|n|index|sample", the fresh sample by the
  same text ending in "fresh", so every sample is an independent draw. The refits, folds and splits of a sample use
  `derived_seed("phase26/work", index, law, cell, d, n)`. `--part check` draws every sample and verifies that the
  seeds are distinct and that no two samples share their regressors, instruments, first-stage shocks or errors.
Metrics (`symiv.metrics_multi.multi_errors`, per estimator and sample): the function error RMS(f_hat - f0)/sd(f0)
  in the sample and on the fresh sample; the derivative error in log x, pooled and per regressor (interior points);
  the elasticity error at the median point and RMS over the interior points; returns to scale at the median
  (d >= 2); the share of samples within 0.2 (function error); whether the true form is among the candidates of an
  arm and whether it is selected (`phase25_generation.exact_form` with 3 starts on at most 1,000 rows, applied to
  the candidates with a finite score: the form refitted to the law is within 1e-4 of its sd);
  verdict rates; worker-seconds per arm (generation + refits of its candidates + its report) and per baseline.
Report: `report` (summary.md: the curves as tables of medians by d at n = 1,000 and by n for each d, per law group,
  P against each baseline with paired win counts, ties within 1e-9 not counted), `figures`, `score_expectations`.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from functools import lru_cache  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase25_common as C  # noqa: E402  (sets the thread variables before NumPy and Julia load)
from phase25_generation import exact_form  # noqa: E402
from symiv import library_compose as LIB  # noqa: E402
from symiv import selection  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.multi import hashed_seed, simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.library_screen import prescreen_fast  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.reduced_form_multi import control_function_deviation_multi  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase26"
LAWS_FILE = OUT_DIR / "laws.json"
TAG = "phase26"
RANDOM_SEED, OUT_SEED = 20261211, 20261212
DS = (1, 2, 3)
NS = (250, 500, 1000, 2000, 4000)
CELLS = [(n, "hom") for n in NS] + [(1000, "het")]
ORIGINAL_N = 1000  # the arm O is run in the cells at this n
SEEDS = 12  # seed indices per law and cell (the arithmetic is in the commit message of the specification)
TRIAL_INDEX0 = 1_990_500
MAXSIZE, NITERATIONS, LIB_TOP = 15, 40, 40
THRESHOLD = 0.10
TIE = 1e-9
EXACT_STARTS, EXACT_POINTS = 3, 1000  # the test of the true form: starts and rows of `exact_form` (evaluation only, not part of P)
GROUPS = ("A", "B", "C")
GROUP_LABEL = {"A": "A: listed", "B": "B: in the class, on no list", "C": "C: outside the class"}
SRC_C, SRC_Y = ("c1", "c2", "c3"), ("y1", "y2", "y3")
SETS = {"P": set(SRC_C) | {"lib", "T"}, "T": {"T"}, "LT": {"lib", "T"}, "ST": set(SRC_C) | {"T"}, "O": set(SRC_Y) | {"T"}}
REPORT_SETS = ("P", "O")
FORMULAS = ("P", "T", "LT", "ST", "O", "oracle")
BASELINES = ("sieve_add", "sieve_tensor", "pen", "pen_paper", "kiv", "rkhs", "cf", "loglin", "translog")
METRICS = (("error", "function error in the sample"), ("fresh", "function error on a fresh sample"), ("deriv", "derivative error in log x, pooled"),
           ("elast_med", "elasticity error at the median point"), ("elast_rms", "elasticity error, RMS over the interior points"),
           ("rts_med", "returns-to-scale error at the median point (d >= 2)"))
LABEL = {"P": "P: library + 3 searches on the CF fit + templates", "T": "T: templates", "LT": "LT: library + templates", "ST": "ST: 3 searches on the CF fit + templates",
         "O": "O: 3 searches on y + templates (the paper's original)", "oracle": "true form, estimated constants", "best": "best candidate of P",
         "sieve_add": "additive sieve (CV)", "sieve_tensor": "tensor sieve (CV)", "sieve": "sieve (CV; tensor for d >= 2)", "pen": "penalized P-spline sieve",
         "pen_paper": "the paper's penalized sieve (d = 1)", "kiv": "kernel IV (tuned)", "rkhs": "RKHS minimax", "cf": "control-function spline",
         "loglin": "Cobb-Douglas 2SLS", "translog": "translog 2SLS"}


def out_dir(trial: bool) -> Path:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


# ------------------------------------------------------------------ the laws


def reference_X(d: int, n: int = 20000) -> np.ndarray:
    dummy = C.make_law("reference", d, " + ".join(f"1.5*x{j}" for j in range(d)))
    return simulate_multi(dummy, n, 0, tag="phase26-reference").X


def fixed_laws(d: int) -> list[dict]:
    """Groups A and the hand-chosen law of B."""
    if d == 1:
        return [dict(name="log", group="A", family="semilog", expr="1.0 + 2.0*log(x0)", kind="log"),
                dict(name="power", group="A", family="power", expr="2.0*x0**0.7", kind="level"),
                dict(name="saturation", group="A", family="saturation", expr="3.0*x0/(1.0 + x0)", kind="level"),
                dict(name="ghump", group="B", family="generalised hump", expr="2.0*x0**0.6*exp(-0.3*x0**0.8)", kind="level")]
    third = d == 3
    return [dict(name="cobb_douglas", group="A", family="Cobb-Douglas", expr="1.5*x0**0.3*x1**0.5" + ("*x2**0.2" if third else ""), kind="level"),
            dict(name="ces", group="A", family="CES", kind="level",
                 expr="(0.5*x0**0.5 + 0.3*x1**0.5 + 0.2*x2**0.5)**1.6" if third else "(0.6*x0**0.5 + 0.4*x1**0.5)**1.6"),
            dict(name="leontief", group="A", family="Leontief in logs", kind="log",
                 expr="1.0 - 1.2*Max(-log(x0), -log(x1) - 0.4" + (", -log(x2) - 0.2)" if third else ")")),
            dict(name="loglin", group="B", family="log of a linear aggregate", kind="level",
                 expr="2.0*log(1 + 1.5*x0 + 0.8*x1" + (" + 0.5*x2)" if third else ")"))]


def containment(d: int, expr: str, X: np.ndarray) -> dict:
    """The library forms and the templates that reproduce the law (refitted to it, within 1e-4 of its sd): the test of
    `phase25_generation.contain` with the five best library forms by least squares to the law tested."""
    law = C.make_law("tmp", d, expr)
    top = LIB.prescreen(d, X, law(X), top=5, starts=4, seed=1)
    return dict(library=[r["name"] for r in top if exact_form(r["expr"], law, X)[0]],
                templates=[k for k, e in templates_for(d).items() if exact_form(e, law, X)[0]])


def earlier_random_laws(d: int) -> list[str]:
    out = []
    p18 = Path(__file__).parent / "phase18" / "laws.json"
    if d == 1 and p18.exists():
        out += [l["expr"] for l in json.loads(p18.read_text())["laws"] if l["group"] == "in" and l["expr"]]
    p25 = Path(__file__).parent / "phase25" / "trial" / "random_laws.json"
    if p25.exists():
        out += [l["expr"] for l in json.loads(p25.read_text()).get(str(d), {}).get("laws", [])]
    return out


def same_form(a: str, b: str, d: int, X: np.ndarray) -> bool:
    la, lb = C.make_law("a", d, a), C.make_law("b", d, b)
    try:
        return exact_form(a, lb, X)[0] or exact_form(b, la, X)[0]
    except Exception:
        return False


def draw_laws() -> None:
    if LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} exists; the laws are drawn once")
    warnings.filterwarnings("ignore")
    out = dict(random_seed=RANDOM_SEED, out_seed=OUT_SEED, laws={}, random_draws={})
    for d in DS:
        t0 = time.time()
        X = reference_X(d)[:1000]
        laws = []
        for l in fixed_laws(d):
            c = containment(d, l["expr"], X)
            listed = bool(c["library"] or c["templates"])
            if listed != (l["group"] == "A"):
                raise SystemExit(f"d={d} {l['name']}: group {l['group']} but containment {c}")
            laws.append(dict(l, origin="fixed", contained=c))
            print(d, l["name"], c, f"{time.time() - t0:.0f}s", flush=True)
        old = earlier_random_laws(d)
        kept, count, tested = [], 6, 0
        while len(kept) < 2:
            cands, stats = C.draw_random_laws(d, count, seed=RANDOM_SEED)
            for r in cands[tested:]:
                tested += 1
                if any(same_form(r["expr"], o, d, X) for o in old):
                    print(d, "random", r["expr"], "has the form of an earlier law", flush=True)
                    continue
                c = containment(d, r["expr"], X)
                print(d, "random", r["expr"], c, f"{time.time() - t0:.0f}s", flush=True)
                if c["library"] or c["templates"]:
                    continue
                kept.append(dict(name=f"rand{len(kept) + 1}", group="B", family="random", expr=r["expr"], kind="log", origin="random",
                                 drawn=r["drawn"], draw=r["draw"], contained=c))
                if len(kept) == 2:
                    break
            if len(cands) < count:
                raise SystemExit(f"d={d}: the generator gave {len(cands)} laws after {stats['tried']} tries")
            count *= 2
        out["random_draws"][str(d)] = dict(tested=tested, **{k: v for k, v in stats.items()})
        laws += kept
        outs = {l["name"]: l for l in C.out_laws(d, seed=OUT_SEED)}
        pick = ("wave_1", "step_1", "bump_1") if d == 1 else ("wave_1", "step_1", "xstep_1")
        for name in pick:
            l = outs[name]
            laws.append(dict(name=name.split("_")[0], group="C", family=l["family"], expr=l["expr"], kind="log", origin="outside",
                             raw_sd=l["raw_sd"], contained="outside the class: not tested"))
        for l in laws:
            law = C.make_law(l["name"], d, l["expr"])
            v = law(reference_X(d))
            l.update(nodes=n_nodes(l["expr"]), constants=law.n_constants, sd_ref=float(v.std()), min_ref=float(v.min()))
        out["laws"][str(d)] = laws
        print(d, f"{time.time() - t0:.0f}s", flush=True)
    LAWS_FILE.parent.mkdir(parents=True, exist_ok=True)
    LAWS_FILE.write_text(json.dumps(out, indent=1))
    print(f"-> {LAWS_FILE}")


@lru_cache(maxsize=None)
def laws_spec() -> dict:
    if not LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} does not exist: run --part laws first")
    return json.loads(LAWS_FILE.read_text())


def laws(d: int) -> list[dict]:
    return laws_spec()["laws"][str(d)]


@lru_cache(maxsize=None)
def get_law(d: int, name: str):
    meta = next(l for l in laws(d) if l["name"] == name)
    return C.make_law(name, d, meta["expr"]), meta


# ------------------------------------------------------------------ the design


def unit(d: int, l: dict, n: int, cell: str, index: int) -> dict:
    return dict(d=d, law=l["name"], group=l["group"], n=n, cell=cell, index=index, original=n == ORIGINAL_N)


def units(trial: bool = False) -> list[dict]:
    """Seed indices are the outer loop, so an interrupted job leaves d, n, the cells and the laws balanced. The trial:
    the first law of each group at d = 1, 2, 3 and n = 250 and 4,000 (18 samples), and the hand-chosen law of B at
    n = 1,000 for every d with the arm O (3 samples), all on the trial seed index 1,990,500."""
    if trial:
        out = []
        for d in DS:
            first = {g: next(l for l in laws(d) if l["group"] == g) for g in GROUPS}
            out += [unit(d, first[g], n, "hom", TRIAL_INDEX0) for n in (250, 4000) for g in GROUPS]
            out.append(unit(d, first["B"], 1000, "hom", TRIAL_INDEX0))
        return out
    return [unit(d, l, n, cell, i) for i in range(SEEDS) for d in DS for n, cell in CELLS for l in laws(d)]


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["n"], u["cell"], u["index"])


def work_seed(u: dict) -> int:
    return derived_seed("phase26/work", u["index"], u["law"], u["cell"], u["d"], u["n"])


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase26/search", u["index"], u["law"], u["cell"], u["d"], u["n"], name)


def draw(u: dict):
    law, _ = get_law(u["d"], u["law"])
    return (simulate_multi(law, u["n"], u["index"], u["cell"], tag=TAG),
            simulate_multi(law, u["n"], u["index"], u["cell"], purpose="fresh", tag=TAG))


def count(trial: bool) -> None:
    us = units(trial)
    print(f"{len(us)} samples ({'trial' if trial else 'design'}); laws per d: {[len(laws(d)) for d in DS]}; cells: {CELLS}; seed indices: {len({u['index'] for u in us})}")
    for d in DS:
        print(f"  d = {d}:", {f"{n}{'' if c == 'hom' else ' het'}": sum(u["d"] == d and u["n"] == n and u["cell"] == c for u in us) for n, c in CELLS})
    print("by group:", {g: sum(u["group"] == g for u in us) for g in GROUPS})
    print("searches:", sum(3 + 3 * u["original"] for u in us), f"({sum(u['original'] for u in us)} samples with the arm O)")
    seeds = [s for u in us for s in (work_seed(u), *(search_seed(u, g) for g in SRC_C + SRC_Y))]
    print(f"derived seeds: {len(seeds)}, distinct: {all_distinct(seeds)}")


def check_draws(trial: bool) -> None:
    """Draws every sample and its fresh sample; verifies that the hashed seeds and the derived seeds are distinct and
    that no two samples share an array or have correlated instruments or errors. Raises if a check fails."""
    us = units(trial)
    lines = [f"# Phase 26: the draws of the {'trial' if trial else 'design'}", "",
             "Written by `experiments/phase26.py --part check`. No search and no estimate: the samples are drawn and compared.", ""]
    hs = [hashed_seed(TAG, u["law"], u["cell"], u["d"], u["n"], u["index"], p)[0] for u in us for p in ("sample", "fresh")]
    ds = [s for u in us for s in (work_seed(u), *(search_seed(u, g) for g in SRC_C + SRC_Y))]
    ok_seeds = all_distinct(hs) and all_distinct(ds)
    lines.append(f"- Hashed seeds of the samples and fresh samples: {len(hs)}, distinct: {all_distinct(hs)}. Derived seeds (work and searches): {len(ds)}, "
                 f"distinct: {all_distinct(ds)}: **{ok_seeds}**.")
    h = lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    sig = {k: set() for k in ("X", "Z", "v", "u")}
    first: dict[int, dict[str, list]] = {}
    m = 0
    for u in us:
        for s in draw(u):
            m += 1
            for k, a in (("X", s.X), ("Z", s.Z), ("v", s.hidden["v"]), ("u", s.hidden["u"])):
                sig[k].add(h(a))
            g = first.setdefault(u["n"], {"Z": [], "u": []})
            g["Z"].append(s.Z[:, 0])
            g["u"].append(s.hidden["u"])
    ok_arrays = all(len(v) == m for v in sig.values())
    for k, lab in (("X", "regressors X"), ("Z", "instruments Z"), ("v", "first-stage shocks v"), ("u", "structural errors u")):
        lines.append(f"- {lab}: {len(sig[k])} distinct arrays among {m} samples (samples and fresh samples): **{len(sig[k]) == m}**.")
    ok_corr = True
    for n, g in sorted(first.items()):
        k = len(g["Z"])
        if k < 2:
            continue
        off = ~np.eye(k, dtype=bool)
        mz, mu = (float(np.abs(np.corrcoef(np.array(g[a]))[off]).max()) for a in ("Z", "u"))
        bound = 6.0 / np.sqrt(n)
        ok_corr &= mz < bound and mu < bound
        lines.append(f"- n = {n:,}: {k} samples; largest absolute correlation between the first instruments of two samples {mz:.3f}, between their "
                     f"errors {mu:.3f} (bound 6/sqrt(n) = {bound:.3f}): **{mz < bound and mu < bound}**.")
    (out_dir(trial) / "draws_check.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if not (ok_seeds and ok_arrays and ok_corr):
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")
    print("check passed")


# ------------------------------------------------------------------ one sample: searches, library, scoring, report

_FIRST = True  # the first search of a process compiles Julia's code; its time is recorded as such


def library(d: int, X: np.ndarray, target: np.ndarray, seed: int) -> list[dict]:
    if len(LIB.forms(d)) > LIB.STAGE_FROM:
        return prescreen_fast(d, X, target, top=LIB_TOP, seed=seed)
    return LIB.prescreen(d, X, target, top=LIB_TOP, seed=seed)


def cache_file(u: dict, trial: bool) -> Path:
    p = out_dir(trial) / "search_cache"
    p.mkdir(exist_ok=True)
    return p / f"d{u['d']}_{u['law']}_n{u['n']}_{u['cell']}_{u['index']}.jsonl"


def run_task(u: dict, trial: bool) -> dict:
    global _FIRST
    warnings.filterwarnings("ignore")
    assert (u["index"] >= TRIAL_INDEX0) == trial, "trial seed indices in the trial only"
    out = dict(u, pid=os.getpid())
    try:
        t0 = time.time()
        d = u["d"]
        law, meta = get_law(d, u["law"])
        s, _ = draw(u)
        X, y = s.X, s.y
        ws = work_seed(u)
        inclass = meta["group"] in ("A", "B")
        secs = {}
        t = time.time()
        crit = multi_criterion(s.Z)
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        secs["pilot"] = time.time() - t
        t = time.time()
        cf = B.fit_control_function(X, y, crit, seed=ws)
        target = cf(X)
        secs["cf"] = time.time() - t
        t = time.time()
        lib = library(d, X, target, ws)
        secs["library"] = time.time() - t
        cfile = cache_file(u, trial)
        done = {r["name"]: r for r in read(cfile) if "error" not in r}
        plan = [(g, "c") for g in SRC_C] + ([(g, "y") for g in SRC_Y] if u["original"] else [])
        searches = {}
        for name, kind in plan:
            if name not in done:
                t = time.time()
                rec = dict(name=name, kind=kind, random_state=search_seed(u, name), first_in_process=_FIRST)
                try:
                    rec.update(C.search_front(X, target if kind == "c" else y, MAXSIZE, NITERATIONS, random_state=rec["random_state"]))
                except Exception:
                    rec.update(exprs=[], error=traceback.format_exc())
                _FIRST = False
                rec["secs"] = time.time() - t
                with cfile.open("a") as f:
                    f.write(json.dumps(rec) + "\n")
                done[name] = rec
            searches[name] = done[name]
        failed = [g for g in searches if "error" in searches[g]]
        if failed:
            raise RuntimeError(f"searches failed: {failed}: " + searches[failed[0]]["error"].strip().splitlines()[-1])
        sources: dict[str, set] = {}
        for name, r in searches.items():
            for e in r["exprs"]:
                sources.setdefault(C.canon(e), set()).add(name)
        for r in lib:
            sources.setdefault(C.canon(r["expr"]), set()).add("lib")
        for e in templates_for(d).values():
            sources.setdefault(C.canon(e), set()).add("T")
        cands = []
        for expr, src in sources.items():
            c = dict(expr=expr, src=sorted(src), nodes=n_nodes(expr))
            t = time.time()
            try:
                sc = score(expr, X, y, crit, n_starts=4, seed=ws, weight=W, structure=selection.STRUCTURE)
                c.update(p=sc.n_constants, J=float(sc.fit.J), score=float(sc.mmsc), structure=float(sc.structure), fitted=str(sc.fitted_expr))
            except Exception as ex:
                c.update(p=-1, J=float("inf"), score=float("inf"), structure=0.0, fitted=None, failed=repr(ex)[:300])
            c["refit_secs"] = time.time() - t
            if inclass:
                t = time.time()
                c["exact"] = False
                if np.isfinite(c["score"]):
                    try:
                        c["exact"] = bool(exact_form(expr, law, X, n_starts=EXACT_STARTS, max_points=EXACT_POINTS)[0])
                    except Exception:
                        pass
                secs["exact"] = secs.get("exact", 0.0) + time.time() - t
            cands.append(c)
        sets = {}
        for name, members in SETS.items():
            if name == "O" and not u["original"]:
                continue
            pool = [c for c in cands if members & set(c["src"])]
            fin = [c for c in pool if np.isfinite(c["score"]) and c["fitted"] is not None]
            st = dict(n_candidates=len(pool), n_finite=len(fin))
            arm = secs["pilot"] + sum(c["refit_secs"] for c in pool)
            if members & ({"lib"} | set(SRC_C)):
                arm += secs["cf"]
            if "lib" in members:
                arm += secs["library"]
            arm += sum(searches[g]["secs"] for g in members if g in searches)
            if fin:
                ranked = sorted(fin, key=lambda c: (c["score"], c["p"], c["nodes"]))
                sel = ranked[0]
                st.update(found=sel["expr"], expr=sel["fitted"], origin=sel["src"], p=sel["p"], nodes=sel["nodes"], J=sel["J"], score=sel["score"])
                if inclass:
                    true = [i for i, c in enumerate(ranked) if c.get("exact")]
                    st.update(coverage=any(c.get("exact") for c in pool), exact=bool(sel.get("exact")), true_rank=(true[0] + 1) if true else None)
                if name in REPORT_SETS:
                    t = time.time()
                    try:
                        rep = identification_report(sel["fitted"], [c["expr"] for c in pool], X, y, crit, seed=ws)
                        st.update(verdict=rep.verdict, S_selected=float(rep.S_selected), critical=float(rep.critical), max_distance=float(rep.max_distance),
                                  n_in_set=sum(ch.in_set for ch in rep.candidates), first_stage_F=[float(f) for f in np.atleast_1d(rep.first_stage.F)])
                    except Exception:
                        st["report_error"] = traceback.format_exc()[-2000:]
                    st["report_secs"] = time.time() - t
                    t = time.time()
                    try:
                        chk = control_function_deviation_multi(parametrize(sel["fitted"], d), X, y, s.Z)
                        st["check"] = {k: float(v) for k, v in chk.items()}
                    except Exception:
                        st["check_error"] = traceback.format_exc()[-2000:]
                    st["check_secs"] = time.time() - t
                    st["amended"] = bool(st.get("verdict") == "identified" and st.get("check", {}).get("dev", np.inf) <= THRESHOLD)
                    st["positive"] = st["amended"] if d == 1 else st.get("verdict") == "identified"
                    arm += st["report_secs"] + st["check_secs"]
            st["worker_secs"] = arm
            if name == "O":  # what O costs beyond P: its searches, the refits of the candidates only it has, its report and check
                st["extra_secs"] = (sum(searches[g]["secs"] for g in SRC_Y) + sum(c["refit_secs"] for c in pool if set(c["src"]) <= set(SRC_Y))
                                    + st.get("report_secs", 0.0) + st.get("check_secs", 0.0))
            sets[name] = st
        if inclass:
            t = time.time()
            try:
                o = score(str(law.expr), X, y, crit, n_starts=4, seed=ws, weight=W, structure=selection.STRUCTURE)
                out["oracle"] = dict(expr=str(o.fitted_expr), J=float(o.fit.J), score=float(o.mmsc), p=o.n_constants, nodes=n_nodes(str(law.expr)))
            except Exception:
                out["oracle"] = dict(expr=None, error=traceback.format_exc()[-2000:])
            secs["oracle"] = time.time() - t
        out.update(seed_text=s.params["seed_text"], work_seed=ws, kind=meta["kind"], K=crit.K, weight_rank=int(np.linalg.matrix_rank(W)),
                   searches={g: dict(secs=r["secs"], n=len(r["exprs"]), random_state=r["random_state"], first_in_process=r["first_in_process"],
                                     pick=r.get("pick")) for g, r in searches.items()},
                   lib_top=[r["name"] for r in lib[:10]], secs=secs, n_candidates=len(cands), n_not_finite=sum(not np.isfinite(c["score"]) for c in cands),
                   sets=sets, cands=[{k: v for k, v in c.items() if k != "structure"} for c in cands], run_secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    runs = out_dir(trial) / "runs.jsonl"
    done = {key(r) for r in read(runs) if "error" not in r}
    todo = [u for u in units(trial) if key(u) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} samples to run ({len(done)} done), {workers} workers", flush=True)
    retries: dict[tuple, int] = {}
    t0, pending, n_done = time.time(), {}, 0
    pool = ProcessPoolExecutor(max_workers=workers)
    with runs.open("a") as f:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(run_task, u, trial)] = u
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                u = pending.pop(fut)
                out = fut.result()
                f.write(json.dumps(out) + "\n")
                f.flush()
                n_done += 1
                tag = f"d={u['d']} n={u['n']:5d} {u['cell']} {u['law']:12s} index={u['index']}"
                if "error" in out:
                    retries[key(u)] = retries.get(key(u), 0) + 1
                    if retries[key(u)] <= 1:
                        todo.append(u)  # one more try in this pass; the next pass tries again
                    print(f"[{n_done}] {tag} ERROR {out['error'].strip().splitlines()[-1]}", flush=True)
                else:
                    p = out["sets"]["P"]
                    print(f"[{n_done}] {tag} {out['run_secs']:5.0f}s  P {p.get('found', '-')[:60]} {p.get('verdict', '')}  {time.time() - t0:6.0f}s elapsed", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  run done", flush=True)
    for p in list((pool._processes or {}).values()):  # every record is on disk; Julia can hang at exit
        p.kill()
    os._exit(0)


# ------------------------------------------------------------------ the analysis: errors and baselines


def baseline_fits(d: int) -> dict:
    fits = {
        "sieve_add": lambda X, y, Z, crit, seed: B.fit_sieve_additive(X, y, crit, seed=seed),
        "pen": lambda X, y, Z, crit, seed: B.fit_sieve_penalized(X, y, crit, "tensor", seed=seed),
        "kiv": lambda X, y, Z, crit, seed: B.fit_kiv_tuned_multi(X, y, Z, seed=seed),
        "rkhs": lambda X, y, Z, crit, seed: B.fit_rkhs_minimax_multi(X, y, Z, seed=seed),
        "cf": lambda X, y, Z, crit, seed: B.fit_control_function(X, y, crit, seed=seed),
        "loglin": lambda X, y, Z, crit, seed: B.fit_2sls_loglinear(X, y, crit),
        "translog": lambda X, y, Z, crit, seed: B.fit_2sls_translog(X, y, crit),
    }
    if d > 1:
        fits["sieve_tensor"] = lambda X, y, Z, crit, seed: B.fit_sieve_tensor(X, y, crit, seed=seed)
    else:
        def pen_paper(X, y, Z, crit, seed):
            import phase14

            return phase14.fit_penalized_sieve(X, y, crit, seed=seed)[0]

        fits["pen_paper"] = pen_paper
    return fits


def clean(m: dict) -> dict:
    return {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in m.items()}


def analyse_task(r: dict, trial: bool) -> dict:
    warnings.filterwarnings("ignore")
    ids = {k: r[k] for k in ("d", "law", "group", "n", "cell", "index", "original")}
    try:
        t0 = time.time()
        d = r["d"]
        law, meta = get_law(d, r["law"])
        s, fresh = draw(r)
        X, y = s.X, s.y
        crit = multi_criterion(s.Z)
        ws = r["work_seed"]
        est, times, fail = {}, {}, {}
        formulas = {name: st["expr"] for name, st in r["sets"].items() if st.get("expr")}
        if r.get("oracle", {}).get("expr"):
            formulas["oracle"] = r["oracle"]["expr"]
        for name, expr in formulas.items():
            try:
                est[name] = clean(multi_errors(C.formula_function(expr, d), law, X, fresh.X, meta["kind"]))
            except Exception:
                fail[name] = traceback.format_exc().strip().splitlines()[-1]
        for name, fit in baseline_fits(d).items():
            t = time.time()
            try:
                g = fit(X, y, s.Z, crit, ws)
                times[name] = time.time() - t
                est[name] = clean(multi_errors(g, law, X, fresh.X, meta["kind"]))
            except Exception:
                times[name] = time.time() - t
                fail[name] = traceback.format_exc().strip().splitlines()[-1]
        f0 = law(X)
        sd = float(f0.std())
        best = float("inf")
        for c in r["cands"]:
            if c["fitted"] is None or "P" not in [n for n, m in SETS.items() if m & set(c["src"])]:
                continue
            try:
                v = parametrize(c["fitted"], d)(X)
                if np.all(np.isfinite(v)):
                    best = min(best, float(np.sqrt(np.mean((v - f0) ** 2)) / sd))
            except Exception:
                pass
        return ids | dict(kind=meta["kind"], est=est, best_candidate_error=best, baseline_secs=times, failures=fail,
                          sets={k: {f: st.get(f) for f in ("verdict", "amended", "positive", "coverage", "exact", "true_rank", "worker_secs", "extra_secs", "n_candidates", "origin",
                                                             "p", "nodes", "found")} | dict(dev=st.get("check", {}).get("dev")) for k, st in r["sets"].items()},
                          run_secs=r["run_secs"], search_secs={g: x["secs"] for g, x in r["searches"].items()},
                          first_search={g: x["first_in_process"] for g, x in r["searches"].items()}, gen_secs=r["secs"], analysis_secs=time.time() - t0)
    except Exception:
        return ids | {"exception": traceback.format_exc()}


def analyse_all(workers: int, limit: int | None, trial: bool) -> None:
    runs = {key(r): r for r in read(out_dir(trial) / "runs.jsonl") if "error" not in r}
    path = out_dir(trial) / "analysis.jsonl"
    done = {key(r) for r in read(path) if "exception" not in r}
    todo = [r for k, r in runs.items() if k not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} samples to analyse ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool, path.open("a") as f:
        futs = [pool.submit(analyse_task, r, trial) for r in todo]
        for i, fut in enumerate(futs, 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if "exception" in out:
                print(f"[{i}/{len(todo)}] ERROR {out['exception'].strip().splitlines()[-1]}", flush=True)
            elif i % 20 == 0 or i == len(todo):
                print(f"[{i}/{len(todo)}] {time.strftime('%H:%M:%S')}", flush=True)
    print("analysis done", flush=True)


# ------------------------------------------------------------------ what the report, the figures and the expectations share


def load(trial: bool) -> list[dict]:
    return list({key(r): r for r in read(out_dir(trial) / "analysis.jsonl") if "exception" not in r}.values())


def resolve(r: dict, name: str) -> str | None:
    """`sieve`: the tensor sieve for d >= 2, the additive one for d = 1 (they are the same estimator there)."""
    if name == "sieve":
        name = "sieve_tensor" if r["d"] > 1 else "sieve_add"
    return name if name in r["est"] else None


def val(r: dict, name: str, field: str = "error"):
    if name == "best":
        return r["best_candidate_error"] if field == "error" else None
    n_ = resolve(r, name)
    if n_ is None:
        return None
    v = r["est"][n_].get(field)
    return None if v is None else float(v)


def having(rs, *names, field="error"):
    return [r for r in rs if all(val(r, n, field) is not None for n in names)]


def closer(r, a, b, field="error") -> bool:
    return val(r, a, field) < val(r, b, field) - TIE


def median(v) -> float:
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else float("nan")


def fmt(x) -> str:
    if x is None or x != x:
        return "–"
    return "inf" if x > 1e6 else f"{x:.3f}"


def select(rows, d=None, n=None, cell="hom", group=None):
    return [r for r in rows if (d is None or r["d"] == d) and (n is None or r["n"] == n) and (cell is None or r["cell"] == cell)
            and (group is None or r["group"] == group)]


CURVE_BASELINES = ("sieve_add", "sieve", "pen", "pen_paper", "kiv", "rkhs", "cf", "loglin", "translog")
FIG_BASELINES = ("sieve", "pen", "kiv", "rkhs", "cf", "loglin", "translog")


def curve_table(rows_by_x: list[tuple[str, list[dict]]], field: str, group: str) -> list[str]:
    """One line per value of x: samples, median of P (and of the oracle in A and B), and for every baseline its median
    and the paired count `P closer / samples with both`."""
    cols = list(CURVE_BASELINES)
    L = ["| x | samples | P | " + ("oracle | " if group != "C" else "") + " | ".join(f"{c}: median (P closer)" for c in cols) + " |",
         "|" + "---|" * (3 + (group != "C") + len(cols))]
    for x, rs in rows_by_x:
        g = having(rs, "P", field=field)
        if not g:
            continue
        cells = []
        for c in cols:
            gb = having(g, c, field=field)
            cells.append(f"{fmt(median(val(r, c, field) for r in gb))} ({sum(closer(r, 'P', c, field) for r in gb)}/{len(gb)})" if gb else "–")
        orc = f"{fmt(median(val(r, 'oracle', field) for r in having(g, 'oracle', field=field)))} | " if group != "C" else ""
        L.append(f"| {x} | {len(g)} | {fmt(median(val(r, 'P', field) for r in g))} | {orc}" + " | ".join(cells) + " |")
    return L if len(L) > 2 else ["(no samples)"]


def pct(k, n) -> str:
    return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"


# ------------------------------------------------------------------ the report


def report(trial: bool) -> None:
    rows = load(trial)
    od = out_dir(trial)
    runs_all = read(od / "runs.jsonl")
    an_all = read(od / "analysis.jsonl")
    L = []
    w = L.append
    w(f"# Phase 26: accuracy against d and n{' — TRIAL seeds, not evidence' if trial else ''}\n")
    w(f"Written by `experiments/phase26.py --part report{' --trial' if trial else ''}` from {len(rows)} analysed samples "
      f"({len(units(trial))} in the {'trial' if trial else 'design'}). Errors: function RMS(f_hat - f0)/sd(f0); derivatives in log x, pooled, relative; "
      "elasticities in absolute units. \"P closer\": samples in which P's error is below the baseline's by more than 1e-9, out of the samples with both. "
      "The estimators are defined in the docstring of the script.\n")
    w("## 0. The laws\n")
    w("| d | law | group | family | formula | kind | library forms that reproduce it | templates |")
    w("|---|---|---|---|---|---|---|---|")
    for d in DS:
        for l in laws(d):
            c = l["contained"]
            lib_, tpl = (", ".join(c["library"]) or "none", ", ".join(c["templates"]) or "none") if isinstance(c, dict) else ("–", "–")
            w(f"| {d} | {l['name']} | {l['group']} | {l['family']} | `{l['expr']}` | {l['kind']} | {lib_} | {tpl} |")
    w("")
    sec = 1
    for field, title in METRICS:
        w(f"## {sec}. {title[0].upper() + title[1:]}\n")
        for group in GROUPS:
            w(f"### {GROUP_LABEL[group]}: curve over d (n = 1,000, homoskedastic)\n")
            L += curve_table([(f"d = {d}", select(rows, d, 1000, "hom", group)) for d in DS], field, group)
            w("")
            for d in DS:
                if field == "rts_med" and d == 1:
                    continue
                w(f"### {GROUP_LABEL[group]}: curve over n, d = {d} (homoskedastic)\n")
                L += curve_table([(f"{n:,}", select(rows, d, n, "hom", group)) for n in NS], field, group)
                w("")
            w(f"### {GROUP_LABEL[group]}: the heteroskedastic cell (n = 1,000)\n")
            L += curve_table([(f"d = {d}", select(rows, d, 1000, "het", group)) for d in DS], field, group)
            w("")
        sec += 1
    w(f"## {sec}. Share within 0.2 (function error in the sample)\n")
    names = ("P", "T", "LT", "ST", "O", "oracle") + CURVE_BASELINES
    w("| d | n | cell | group | samples | " + " | ".join(names) + " |")
    w("|" + "---|" * (5 + len(names)))
    for d in DS:
        for n, cell in CELLS:
            for group in GROUPS:
                rs = select(rows, d, n, cell, group)
                if rs:
                    w(f"| {d} | {n:,} | {cell} | {group} | {len(rs)} | " + " | ".join(
                        (pct(sum(val(r, c) <= 0.2 for r in having(rs, c)), len(having(rs, c))) if having(rs, c) else "–") for c in names) + " |")
    w("")
    sec += 1
    w(f"## {sec}. The arms: median function error and median derivative error\n")
    w("best: the smallest error in the sample among P's candidates (not an estimator: what P could select).\n")
    arms = ("P", "T", "LT", "ST", "O", "oracle", "best")
    w("| d | n | cell | group | samples | " + " | ".join(arms) + " | derivative: " + " | ".join(arms[:-1]) + " |")
    w("|" + "---|" * (5 + 2 * len(arms) - 1))
    for d in DS:
        for n, cell in CELLS:
            for group in GROUPS:
                rs = select(rows, d, n, cell, group)
                if rs:
                    w(f"| {d} | {n:,} | {cell} | {group} | {len(rs)} | " + " | ".join(fmt(median(val(r, a) for r in rs)) for a in arms) + " | " +
                      " | ".join(fmt(median(val(r, a, "deriv") for r in rs)) for a in arms[:-1]) + " |")
    w("")
    sec += 1
    w(f"## {sec}. The true form: among the candidates of an arm / selected by it (groups A and B)\n")
    w("| d | n | cell | group | samples | " + " | ".join(f"{a}: among / selected" for a in ("P", "T", "LT", "ST", "O")) + " |")
    w("|" + "---|" * 10)
    for d in DS:
        for n, cell in CELLS:
            for group in ("A", "B"):
                rs = select(rows, d, n, cell, group)
                if rs:
                    cells = []
                    for a in ("P", "T", "LT", "ST", "O"):
                        g = [r for r in rs if a in r["sets"] and r["sets"][a].get("coverage") is not None]
                        cells.append(f"{sum(r['sets'][a]['coverage'] for r in g)} / {sum(bool(r['sets'][a]['exact']) for r in g)} of {len(g)}" if g else "–")
                    w(f"| {d} | {n:,} | {cell} | {group} | {len(rs)} | " + " | ".join(cells) + " |")
    w("")
    sec += 1
    w(f"## {sec}. Verdicts of P (and of O at n = 1,000)\n")
    w("positive: for d = 1 the amended verdict (report identified and check deviation <= 0.10); for d > 1 the report identified. "
      "The check of d > 1 is recorded (amended) but is not part of the verdict.\n")
    w("| d | n | cell | group | arm | samples | identified (report) | amended | positive | positive and within 0.2 | not positive and within 0.2 |")
    w("|" + "---|" * 11)
    for d in DS:
        for n, cell in CELLS:
            for group in GROUPS:
                for a in REPORT_SETS:
                    rs = [r for r in select(rows, d, n, cell, group) if a in r["sets"] and a in r["est"]]
                    if rs:
                        pos = [r for r in rs if r["sets"][a]["positive"]]
                        neg = [r for r in rs if not r["sets"][a]["positive"]]
                        w(f"| {d} | {n:,} | {cell} | {group} | {a} | {len(rs)} | {sum(r['sets'][a]['verdict'] == 'identified' for r in rs)} | "
                          f"{sum(bool(r['sets'][a]['amended']) for r in rs)} | {len(pos)} | {pct(sum(val(r, a) <= 0.2 for r in pos), len(pos))} | "
                          f"{pct(sum(val(r, a) <= 0.2 for r in neg), len(neg))} |")
    w("")
    sec += 1
    w(f"## {sec}. Derivative error per regressor (median), n = 1,000, homoskedastic\n")
    w("| d | group | regressor | samples | P | " + " | ".join(FIG_BASELINES) + " |")
    w("|" + "---|" * (5 + len(FIG_BASELINES)))
    for d in (2, 3):
        for group in GROUPS:
            rs = select(rows, d, 1000, "hom", group)
            for j in range(d):
                if rs:
                    def dj(r, c):
                        n_ = resolve(r, c) if c != "P" else "P"
                        v = r["est"].get(n_, {}).get("deriv_j") if n_ else None
                        return v[j] if v else None
                    w(f"| {d} | {group} | x{j} | {len(rs)} | {fmt(median(dj(r, 'P') for r in rs))} | " + " | ".join(fmt(median(dj(r, c) for r in rs)) for c in FIG_BASELINES) + " |")
    w("")
    sec += 1
    w(f"## {sec}. Worker-seconds per sample (medians)\n")
    w("Generation and scoring per arm, as recorded by the run (an arm is charged its first step, library, searches, the refits of its candidates and "
      "its report and check); the first search of each worker process includes Julia's compilation. Baselines: their fit in the analysis. "
      "all: run + analysis of a sample.\n")
    w("| d | n | cell | samples | " + " | ".join(f"{a}" for a in ("P", "T", "LT", "ST", "O")) + " | library | one search (not first) | " +
      " | ".join(CURVE_BASELINES[:1] + ("sieve_tensor",) + CURVE_BASELINES[2:]) + " | run | analysis | all |")
    bnames = CURVE_BASELINES[:1] + ("sieve_tensor",) + CURVE_BASELINES[2:]
    w("|" + "---|" * (4 + 5 + 2 + len(bnames) + 3))
    for d in DS:
        for n, cell in CELLS:
            rs = select(rows, d, n, cell)
            if not rs:
                continue
            arm = lambda a: fmt(median(r["sets"][a]["worker_secs"] for r in rs if a in r["sets"]))  # noqa: E731
            one = median(s_ for r in rs for g, s_ in r["search_secs"].items() if not r["first_search"][g])
            w(f"| {d} | {n:,} | {cell} | {len(rs)} | " + " | ".join(arm(a) for a in ("P", "T", "LT", "ST", "O")) + f" | {fmt(median(r['gen_secs']['library'] for r in rs))} | "
              f"{fmt(one)} | " + " | ".join(fmt(median(r["baseline_secs"].get(b) for r in rs)) for b in bnames) +
              f" | {fmt(median(r['run_secs'] for r in rs))} | {fmt(median(r['analysis_secs'] for r in rs))} | {fmt(median(r['run_secs'] + r['analysis_secs'] for r in rs))} |")
    w("")
    sec += 1
    w(f"## {sec}. Failures\n")
    w(f"- run records with an error: {sum('error' in r for r in runs_all)} of {len(runs_all)} "
      f"(samples never run successfully: {len({key(u) for u in units(trial)} - {key(r) for r in runs_all if 'error' not in r})})")
    w(f"- analysis records with an exception: {sum('exception' in r for r in an_all)} of {len(an_all)}")
    fails: dict[str, int] = {}
    for r in rows:
        for k in r["failures"]:
            fails[k] = fails.get(k, 0) + 1
    w(f"- estimators that raised: {fails or 'none'}")
    inf = {}
    for r in rows:
        for k, m in r["est"].items():
            if m.get("error") is not None and not np.isfinite(m["error"]):
                inf[k] = inf.get(k, 0) + 1
    w(f"- estimates not finite on the sample: {inf or 'none'}")
    w("")
    if trial:
        L += estimate_lines(rows)
    path = od / "summary.md"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(L)} lines -> {path}")


def estimate_lines(rows: list[dict]) -> list[str]:
    """The full-run estimate from trial records: worker-seconds of a sample by (d, n) = the median run + analysis time
    of the trial samples of that (d, n) without the arm O, with each first search of a process replaced by the median
    search of that (d, n) that was not first; n = 500 and n = 2,000 interpolated on log n between the measured sample
    sizes; the arm O adds its own searches and refits, measured at n = 1,000."""
    def cost(r):
        ss = r["search_secs"]
        normal = [s for g, s in ss.items() if not r["first_search"][g]]
        rep = statistics.median(normal) if normal else None
        tot = r["run_secs"] + r["analysis_secs"]
        if rep is not None:
            tot -= sum(s - rep for g, s in ss.items() if r["first_search"][g])
        extra = 0.0
        if "O" in r["sets"]:
            extra = r["sets"]["O"]["extra_secs"]
            tot -= extra
        return tot, extra

    by: dict[tuple, list] = {}
    ext: dict[int, list] = {}
    for r in rows:
        if r["cell"] != "hom":
            continue
        t, e = cost(r)
        by.setdefault((r["d"], r["n"]), []).append(t)
        if e:
            ext.setdefault(r["d"], []).append(e)
    med = {k: statistics.median(v) for k, v in by.items()}
    L = ["## Full-run estimate from the trial (worker-seconds)", "",
         "Per sample: median of run + analysis over the trial samples of (d, n), first searches replaced by the median later search; "
         "missing n interpolated linearly on log n. The heteroskedastic cell is charged as the homoskedastic cell at n = 1,000.", "",
         "| d | n | worker-seconds per sample | source |", "|---|---|---|---|"]
    est = {}
    for d in DS:
        have = sorted(n for (dd, n) in med if dd == d)
        for n in NS:
            if (d, n) in med:
                est[(d, n)], src = med[(d, n)], "measured"
            elif have:
                lo = max([m for m in have if m < n], default=None)
                hi = min([m for m in have if m > n], default=None)
                if lo and hi:
                    a = (np.log(n) - np.log(lo)) / (np.log(hi) - np.log(lo))
                    est[(d, n)], src = (1 - a) * med[(d, lo)] + a * med[(d, hi)], f"interpolated between {lo} and {hi}"
                else:
                    est[(d, n)], src = med[(d, lo or hi)], f"as at {lo or hi}"
            else:
                continue
            L.append(f"| {d} | {n:,} | {est[(d, n)]:.0f} | {src} |")
    L += ["", "| d | arm O, extra worker-seconds per sample at n = 1,000 |", "|---|---|"]
    for d in DS:
        L.append(f"| {d} | {fmt(median(ext.get(d, [])))} |")
    L.append("")
    if len(est) == len(DS) * len(NS):
        for S in (20, 16, 12):
            tot = 0.0
            for d in DS:
                k = len(laws(d))
                tot += S * k * (sum(est[(d, n)] for n in NS) + est[(d, 1000)])
                tot += S * k * 2 * median(ext.get(d, [])) if ext.get(d) else 0.0
            L.append(f"- {S} seeds per law and cell: {S * sum(len(laws(d)) for d in DS) * len(CELLS):,} samples, {tot / 3600:.0f} worker-hours; "
                     f"wall time {tot / 3600 / 2:.0f} h with 2 workers, {tot / 3600 / 3:.0f} h with 3 (if 3 workers ran as fast as 2, which they do not on this machine).")
    return L + [""]


# ------------------------------------------------------------------ the figures


def figures(trial: bool) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, NullLocator

    rows = load(trial)
    fd = out_dir(trial) / "figures"
    fd.mkdir(exist_ok=True)
    # a fixed order of hues (validated for colour-vision deficiency), one marker per estimator as a second encoding
    colours = dict(zip(FIG_BASELINES, ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2")))
    markers = dict(zip(FIG_BASELINES, ("s", "^", "D", "v", "P", "X", "*")))
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5",
                         "grid.linewidth": 0.5, "legend.frameon": False, "pdf.fonttype": 42})

    def draw_lines(ax, xs, groups_rows, field, group):
        series = [("P", dict(color="black", lw=2.0, marker="o", ms=4, zorder=5))]
        if group != "C":
            series.append(("oracle", dict(color="#7a7a7a", lw=1.2, ls="--", marker="", zorder=4)))
        series += [(b, dict(color=colours[b], lw=1.2, marker=markers[b], ms=4)) for b in FIG_BASELINES]
        for name, style in series:
            ys = [median(val(r, name, field) for r in rs) for rs in groups_rows]
            ys = [y if (y == y and y < 1e6) else np.nan for y in ys]
            if not all(np.isnan(ys)):
                ax.plot(xs, ys, label=LABEL.get(name, name), **style)
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if f"{v:.1g}"[0] in "25" else ""))

    def legend(fig, axes, **kw):
        seen = {}
        for ax in np.ravel(axes):
            for h, lab in zip(*ax.get_legend_handles_labels()):
                seen.setdefault(lab, h)
        fig.legend(list(seen.values()), list(seen), loc="lower center", ncol=3, fontsize=6.5, **kw)

    for field, title in (("error", "function error"), ("deriv", "derivative error")):
        fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True)
        for ax, group in zip(axes, GROUPS):
            draw_lines(ax, list(DS), [select(rows, d, 1000, "hom", group) for d in DS], field, group)
            ax.set_xticks(list(DS))
            ax.set_xlabel("number of regressors d")
            ax.set_title(GROUP_LABEL[group], fontsize=8)
        axes[0].set_ylabel(f"median {title}")
        legend(fig, axes, bbox_to_anchor=(0.5, -0.12))
        fig.tight_layout()
        fig.savefig(fd / f"curve_d_{field}.pdf", bbox_inches="tight")
        plt.close(fig)
        fig, axes = plt.subplots(3, 3, figsize=(7.0, 6.5), sharey="row", sharex=True)
        for i, group in enumerate(GROUPS):
            for j, d in enumerate(DS):
                ax = axes[i, j]
                draw_lines(ax, list(NS), [select(rows, d, n, "hom", group) for n in NS], field, group)
                ax.set_xscale("log")
                ax.set_xticks(list(NS))
                ax.set_xticklabels([f"{n:,}" for n in NS], fontsize=6)
                ax.xaxis.set_minor_locator(NullLocator())
                if i == 0:
                    ax.set_title(f"d = {d}", fontsize=8)
                if j == 0:
                    ax.set_ylabel(f"{GROUP_LABEL[group]}\nmedian {title}", fontsize=7)
                if i == 2:
                    ax.set_xlabel("sample size n")
        legend(fig, axes, bbox_to_anchor=(0.5, -0.05))
        fig.tight_layout()
        fig.savefig(fd / f"curve_n_{field}.pdf", bbox_inches="tight")
        plt.close(fig)
    print(f"figures -> {fd}")


# ------------------------------------------------------------------ the expectations (to be written before the commit)


NP = ("sieve", "pen", "kiv", "rkhs", "cf", "pen_paper")  # pen_paper exists at d = 1 only; `val` gives None elsewhere


def _share(rs, a, b, field="error"):
    """(count of samples with a closer than b, samples with both)."""
    g = having(rs, a, b, field=field)
    return sum(closer(r, a, b, field) for r in g), len(g)


def _med(rs, name, field="error"):
    return median(val(r, name, field) for r in having(rs, name, field=field))


def _best_np(rs, field="error"):
    meds = {b: _med(rs, b, field) for b in NP}
    meds = {b: m for b, m in meds.items() if m == m}
    if not meds:
        return None, float("nan")
    b = min(meds, key=meds.get)
    return b, meds[b]


def _result(parts, lines):
    met = None if any(ok is None for _, ok in parts) or not parts else all(ok for _, ok in parts)
    return dict(parts=[(s, bool(ok)) for s, ok in parts if ok is not None] + [(s + " (no samples)", False) for s, ok in parts if ok is None],
                lines=lines, met=met)


def _atleast(k, n, frac):
    return None if n == 0 else k >= frac * n


def E1(rows):
    rs = [r for r in select(rows, group="A") if r["d"] >= 2]
    parts, lines = [], []
    for b in ("sieve", "pen", "kiv", "rkhs", "cf", "loglin", "translog"):
        k, n = _share(rs, "P", b)
        parts.append((f"P closer than {b} in >= 70%: {pct(k, n)}", _atleast(k, n, 0.70)))
    return _result(parts, lines)


def E2(rows):
    parts, lines = [], []
    for d in DS:
        rs = select(rows, d=d, group="A")
        p = _med(rs, "P", "deriv")
        b, m = _best_np(rs, "deriv")
        bound = m / 2 if d >= 2 else m
        ok = None if (p != p or m != m) else p < bound
        parts.append((f"d = {d}: median derivative error of P {fmt(p)} below {'half ' if d >= 2 else ''}the best NP ({b}, {fmt(m)})", ok))
    return _result(parts, lines)


def E3(rows):
    cells, lines = [], []
    for d in (2, 3):
        for n in NS:
            rs = select(rows, d=d, n=n, group="A")
            p = _med(rs, "P", "elast_rms")
            meds = {b: _med(rs, b, "elast_rms") for b in ("sieve", "pen", "kiv", "rkhs", "cf", "translog")}
            if p != p or any(m != m for m in meds.values()):
                lines.append(f"d = {d}, n = {n:,}: no samples")
                continue
            ok = all(p < m for m in meds.values())
            cells.append(ok)
            lines.append(f"d = {d}, n = {n:,}: P {fmt(p)}; " + ", ".join(f"{b} {fmt(m)}" for b, m in meds.items()) + f": {'yes' if ok else 'no'}")
    good = None if len(cells) < 10 else sum(cells) >= 9
    return _result([(f"P's median below every listed baseline in >= 9 of 10 cells: {sum(cells)} of {len(cells)}", good)], lines)


def E4(rows):
    parts = []
    for d in DS:
        a, b = _med(select(rows, d=d, n=250, group="A"), "P"), _med(select(rows, d=d, n=4000, group="A"), "P")
        parts.append((f"d = {d}: median of P at n = 4,000 ({fmt(b)}) at most half that at n = 250 ({fmt(a)})", None if a != a or b != b else b <= a / 2))
    p250 = _med(select(rows, d=3, n=250, group="A"), "P")
    bn, m4000 = _best_np(select(rows, d=3, n=4000, group="A"))
    parts.append((f"d = 3: median of P at n = 250 ({fmt(p250)}) below the best NP at n = 4,000 ({bn}, {fmt(m4000)})",
                  None if p250 != p250 or m4000 != m4000 else p250 < m4000))
    return _result(parts, [])


def E5(rows):
    ratio, lines = {}, []
    for d in DS:
        rs = select(rows, d=d, n=ORIGINAL_N, group="A")
        p = _med(rs, "P")
        b, m = _best_np(rs)
        ratio[d] = m / p if (p == p and m == m and p > 0) else float("nan")
        lines.append(f"d = {d}: best NP {b} {fmt(m)}, P {fmt(p)}, ratio {fmt(ratio[d])}")
    ok2 = None if ratio[1] != ratio[1] or ratio[2] != ratio[2] else ratio[2] > ratio[1]
    ok3 = None if ratio[1] != ratio[1] or ratio[3] != ratio[3] else ratio[3] > ratio[1]
    parts = [("ratio larger at d = 2 than at d = 1", ok2), ("ratio larger at d = 3 than at d = 1", ok3)]
    for g in ("A", "B"):
        rs = having(select(rows, n=ORIGINAL_N, group=g), "P", "O")
        p, o = _med(rs, "P"), _med(rs, "O")
        parts.append((f"group {g}, n = 1,000, pooled over d: median of P ({fmt(p)}) at most that of O ({fmt(o)}), {len(rs)} samples",
                      None if not rs else p <= o))
    return _result(parts, lines)


def E6(rows):
    k, n = _share(select(rows, group="B"), "cf", "P")
    rb = [r for r in rows if r["group"] == "B" and r["sets"].get("P", {}).get("exact") is not None]
    ex = sum(bool(r["sets"]["P"]["exact"]) for r in rb)
    kc, nc = _share(select(rows, n=4000, group="C"), "cf", "P")
    return _result([(f"(a) group B: cf closer than P in >= 60%: {pct(k, n)}", _atleast(k, n, 0.60)),
                    (f"(b) group B: P selects the true form in < 25%: {pct(ex, len(rb))}", None if not rb else ex < 0.25 * len(rb)),
                    (f"(c) group C, n = 4,000: cf closer than P in >= 75%: {pct(kc, nc)}", _atleast(kc, nc, 0.75))], [])


def E7(rows):
    rs = select(rows, n=ORIGINAL_N, cell="het", group="A")
    k, n = _share(rs, "P", "cf")
    parts = [(f"het, group A: P closer than cf in >= 60%: {pct(k, n)}", _atleast(k, n, 0.60))]
    r2 = [r for r in rs if r["d"] >= 2]
    for b in ("sieve", "pen", "kiv", "rkhs"):
        k, n = _share(r2, "P", b)
        parts.append((f"het, group A, d >= 2: P closer than {b} in >= 70%: {pct(k, n)}", _atleast(k, n, 0.70)))
    return _result(parts, [])


def E8(rows):
    pos = [r for r in rows if r["sets"].get("P", {}).get("positive") and val(r, "P") is not None]
    good = sum(val(r, "P") <= 0.2 for r in pos)
    ra = [r for r in rows if r["group"] == "A" and r["cell"] == "hom" and r["n"] in (2000, 4000)]
    npos = sum(bool(r["sets"].get("P", {}).get("positive")) for r in ra)
    by = [f"group {g}: {sum(val(r, 'P') <= 0.2 for r in pos if r['group'] == g)} of {sum(r['group'] == g for r in pos)} positive samples within 0.2" for g in GROUPS]
    return _result([(f"(a) positive samples within 0.2 in >= 90%: {pct(good, len(pos))}", None if not pos else good >= 0.9 * len(pos)),
                    (f"(b) group A, n = 2,000 and 4,000: P positive in >= 50%: {pct(npos, len(ra))}", _atleast(npos, len(ra), 0.50))], by)


EXPECTATIONS = (E1, E2, E3, E4, E5, E6, E7, E8)


def score_expectations(rows: list[dict]) -> dict:
    return {f.__name__: f(rows) for f in EXPECTATIONS}


def write_expectations(trial: bool) -> None:
    rows = load(trial)
    res = score_expectations(rows)
    L = [f"# Phase 26: the expectations{' — TRIAL, not evidence' if trial else ''}", "", f"Scored by `experiments/phase26.py --part expectations` on {len(rows)} samples.", ""]
    for name, r in res.items():
        L.append(f"## {name}: {'MET' if r['met'] else ('NOT MET' if r['met'] is False else 'no verdict')}")
        L += [f"- {s}: {'yes' if ok else 'no'}" for s, ok in r["parts"]] + [f"- {x}" for x in r["lines"]] + [""]
    (out_dir(trial) / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["laws", "count", "check", "run", "analyse", "report", "figures", "expectations"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="the trial units on trial seed indices, written to phase26/trial/")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "laws":
        draw_laws()
    elif a.part == "count":
        count(a.trial)
    elif a.part == "check":
        check_draws(a.trial)
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    elif a.part == "report":
        report(a.trial)
    elif a.part == "figures":
        figures(a.trial)
    else:
        write_expectations(a.trial)
