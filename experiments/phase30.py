"""Phase 30: a selection rule and a verdict for the procedure P that use the distance from the control-function first
step, tested on new samples. The rule and its constants were found by exploration on the samples of Phases 26 and 27;
this phase draws samples that no earlier phase drew and scores expectations whose thresholds are written here, before
any of them is drawn.

    python experiments/phase30.py --part count                  # prints the design and compares its seeds with those of Phases 26 and 27; draws nothing
    python experiments/phase30.py --part exploratory            # the tables of this phase on the USED samples of Phases 26 and 27 -> phase30/exploratory.md
    python experiments/phase30.py --part check                  # the draws: no sample shares an array with another or with Phases 26, 27 -> phase30/draws_check.md
    python experiments/phase30.py --part run --workers 3        # per sample: run, analysis, candidates; resumable -> phase30/{runs,analysis,candidates}.jsonl
    python experiments/phase30.py --part analysis               # -> phase30/summary.md and phase30/expectations.md
    add --trial to count, check, run, analysis: the trial units on trial seed indices, written to phase30/trial/ (never read by the analysis)

THE RULE (code: `symiv.selection2`, constants LAMBDA = 50, TAU = 0.1, LEVEL = 0.05)
-------------------------------------------------------------------------------------------------------------
In a sample of n observations with d regressors and K moments, a candidate c of P has its GMM statistic J, p
constants, `nodes` nodes and dist_cf: the root mean square over the sample of (the fitted formula minus the fit of the
control-function spline that is P's first step), divided by the standard deviation of that fit.
  original rule   minimise J + p ln n + 0.5 nodes ln(9 + d)                       (Phases 26 and 27)
  S2              minimise J + p ln n + 0.5 nodes ln(9 + d) + 50 ln(n) dist_cf^2
  V2              the verdict on the S2 selection: positive iff J <= the 0.95 quantile of chi2(K - p) (passed when
                  K - p <= 0) and dist_cf <= 0.1
  R2              the reported estimate: the S2 formula if V2 is positive, otherwise the control-function spline
Ties as in the original rule: fewer constants, then fewer nodes. S2 and V2 need no computation beyond P's: the first
step and the refitted candidates are those of P, and the identification report of P is not used by V2.

WHERE THE RULE COMES FROM (exploration on used samples; not evidence)
-------------------------------------------------------------------------------------------------------------
Phases 26 and 27 found that the control-function spline, P's own first step, is closer to the law than the formula P
selects in most samples, and that P's verdict is positive with a function farther than 0.2 too often. Phase 29 wrote
every candidate of P in those runs with its errors and its distance from the first step. S2, V2 and their three
constants were chosen by looking at those records, so the values below describe samples that were used to choose the
rule. They are reproduced by `--part exploratory` (phase30/exploratory.md), with the code that scores this phase.
On the 972 samples of the homoskedastic cells of Phase 26 with n = 500, 1,000, 2,000:
  V2 is positive in 274, of which 264 are within 0.2 of the law (function error at most 0.2); in groups A and B
  245 of 248; in group C 19 of 26 at d = 1 and no positive in 216 samples at d >= 2. On listed laws (group A) V2 is
  positive in 97 of 108 samples at d = 1 and in 74 of 216 at d >= 2; in those 74 the formula is closer than the spline
  in 61, with a median error of 0.027 against 0.064 for the spline in the same samples. S2 is closer than the original
  selection in 314 samples and farther in 34 (the same formula in the others). R2 is no farther than the spline in
  858 samples (88%).
On the 216 samples of Phase 27 at pi = 0.4 and 0.6: the median error of S2 is 0.158 and 0.128 in group A and 0.204 and
  0.166 in group B, against 0.238, 0.174, 0.354 and 0.284 for the original selection; V2 is positive in 39 samples, all
  within 0.2.

EXPECTATIONS — written before this file was committed and before any sample of the design was drawn
-------------------------------------------------------------------------------------------------------------
"Main cells": d in {1, 2, 3} x n in {500, 1,000, 2,000}, homoskedastic, 648 samples. "Weak cells": d = 2, n = 1,000,
pi in {0.4, 0.6}, 144 samples. "Within 0.2": function error in the sample, RMS(f_hat - f0)/sd(f0), at most 0.2.
"Closer" and "farther": by more than 1e-9; "no farther": not farther. "The spline": the control-function spline.
  C1  Verdict precision. Of all samples of the main cells in which V2 is positive, at least 90% are within 0.2; of
      those in groups A and B, at least 95%.
  C2  Outside the class. In group C at d >= 2 (main cells, 144 samples) V2 is positive in at most 5% of the samples.
  C3  Value when positive. In group A at d >= 2 (main cells), among the samples in which V2 is positive: the S2 formula
      is closer than the spline in at least 70%, and its median error is at most 0.6 times the median error of the
      spline in the same samples.
  C4  Power. In group A (main cells) V2 is positive in at least 25% of the samples at d >= 2 (144 samples) and in at
      least 75% at d = 1 (72 samples).
  C5  Selection. Over the main cells, the S2 formula is closer than the formula of the original rule in at least twice
      as many samples as it is farther; and in group A at d >= 2 the median error of S2 is lower than that of the
      original rule.
  C6  Weak instruments. In the weak cells, the median error of S2 is lower than that of the original rule in group A
      and in group B at pi = 0.4 and at pi = 0.6 (four comparisons); and at least 90% of the samples of the weak cells
      in which V2 is positive are within 0.2. If V2 is positive in no sample of the weak cells, that part is reported
      as not scored and C6 is decided by the four comparisons.
  C7  Reported estimate. R2 is no farther than the spline in at least 85% of the samples of the main cells.
Each is a function of the candidate records, coded in `C1` ... `C7` below and written by `--part analysis`; no reading
is left open. They are scored on the samples of the design that have a record; the number without one is reported. A
part with no samples has no verdict, and so has its expectation (except the part of C6 named above).
-------------------------------------------------------------------------------------------------------------

WHAT IS FIXED (this file, `src/symiv/selection2.py` and the job files are committed before the first sample of the
design is drawn; `--part count` and `--part exploratory` draw no sample of the design; the trial uses the seed
indices 1,990,530 and above, is written to phase30/trial/ and is not read by the analysis):

The procedure, the arms and the baselines: those of Phase 26, run by its own code. This script imports
  `experiments/phase26.py`, `phase27.py` and `phase29_candidates.py`, which are not edited, and calls `run_task` and
  `analyse_task` of Phase 26 and `records_task` of Phase 29 unchanged. As Phase 27 does, it replaces at run time only
  the functions of the Phase 26 module that say which samples exist and how they are drawn (`units`, `key`, `draw`,
  `work_seed`, `search_seed`, `cache_file`) and its output folder. So in every sample P is: the control-function
  spline first step; the compositional library (the 40 best forms); three squared-error PySR searches on the first
  step's fitted values (40 iterations, maxsize 15); the templates; every candidate refitted by GMM; the formula
  selected by the original rule; the identification report and, at d = 1, the check. The arms T, LT, ST and the oracle
  are computed on the same sample and the baselines of Phase 26 in its analysis (additive and tensor sieve, penalized
  sieve, kernel IV, RKHS minimax, control function, Cobb-Douglas and translog 2SLS; at d = 1 the paper's penalized
  sieve). Then `records_task` adds, for every candidate of P, its errors against the law and dist_cf, and the errors
  of the first step, the sieve and the oracle. S2, V2 and R2 are computed from those records by `symiv.selection2`.
What differs from Phases 26 and 27:
  - the samples (below);
  - the arm O (the one-regressor procedure, which Phase 26 runs at n = 1,000) is not run: no expectation uses it;
  - the cells: n = 500, 1,000, 2,000 only, no heteroskedastic cell; of the levels of Phase 27, pi = 0.4 and 0.6;
  - 8 seed indices per law and cell, not 12;
  - the three stages of a sample (run, analysis, candidate records) are done one after the other by the same worker.
The laws: the 27 laws of `phase26/laws.json`, nine for each d (group A: three listed laws; group B: three laws of
  the class on no list; group C: three laws outside the class). The weak cells use the nine laws of d = 2.
The cells: main, d in {1, 2, 3} x n in {500, 1,000, 2,000}, `symiv.dgp.multi` with its defaults (pi = 1,
  homoskedastic): 9 cells x 9 laws x 8 indices = 648 samples. Weak, d = 2, n = 1,000, pi in {0.4, 0.6}, every other
  parameter at its default: 2 x 9 x 8 = 144 samples. In all 792 samples and 2,376 searches.
Samples: seed indices 12 .. 19 (Phases 26 and 27 used 0 .. 11) and a new tag. The generator of a main-cell sample is
  seeded by SHA-256 of "phase30|law|hom|d|n|index|sample" (the fresh sample: "...|fresh"), that of a weak-cell sample by
  "phase30-pi<pi>|law|hom|2|1000|index|sample". No earlier phase used this tag, so every sample is a draw that no
  earlier phase made. Refits, folds and splits use `derived_seed("phase30/work", index, law, "hom", d, n)` and the
  searches `derived_seed("phase30/search", index, law, "hom", d, n, name)`, with pi as text ("0.4") before the name in
  the weak cells. `--part count` verifies, without drawing, that the hashed seeds and the derived seeds of the design
  are distinct from one another and from those of every design and trial unit of Phases 26 and 27; `--part check`
  draws every sample and verifies in addition that no two samples share their regressors, instruments, first-stage
  shocks or errors, and none with a design sample of Phase 26 or 27.
Metrics: those of Phase 26 (`symiv.metrics_multi.multi_errors`): the function error RMS(f_hat - f0)/sd(f0) in the
  sample and on a fresh sample, the derivative error in log x (pooled), the elasticity error (RMS over the interior
  points); whether a formula has the true form (`exact`, groups A and B).
Report (`--part analysis`, summary.md): besides the expectations, and not as expectations, by group and d, by n and
  by pi: the count of V2 positives and of those within 0.2; the counts of samples in which the true form is selected
  under each rule; the median errors of S2, the original selection, the spline, the sieve, R2 and the oracle; S2
  against the original selection and R2 against the spline, as paired counts; and, in the samples in which V2 is
  positive, the function, derivative and elasticity errors of the formula beside those of the spline.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase26 as P26  # noqa: E402  (first: it imports phase25_common, which sets the thread variables)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase27 as P27  # noqa: E402  (imported, not run: it does not reconfigure phase26)
import phase29_candidates as P29  # noqa: E402
from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.multi import hashed_seed, simulate_multi  # noqa: E402
from symiv.selection2 import LAMBDA, LEVEL, TAU, select2, select_original, verdict2  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase30"
TAG = "phase30"
DS = (1, 2, 3)
NS = (500, 1000, 2000)
PIS = (0.4, 0.6)
WEAK_D, WEAK_N, CELL = 2, 1000, "hom"
INDICES = tuple(range(12, 20))  # Phases 26 and 27 used 0 .. 11
TRIAL_INDEX = P26.TRIAL_INDEX0 + 30  # 1,990,530; the trials of Phases 26 and 27 used 1,990,500
WITHIN, TIE = 0.2, P26.TIE
GROUPS = P26.GROUPS
INF = float("inf")
pi_text = P27.pi_text

# Phase 26's and Phase 27's own definitions, kept before `configure` replaces the names in the Phase 26 module.
_P26 = dict(units=P26.units, work_seed=P26.work_seed, search_seed=P26.search_seed, run_task=P26.run_task, analyse_task=P26.analyse_task)


# ------------------------------------------------------------------ the design (what replaces Phase 26's)


def tag(u: dict) -> str:
    return TAG if u.get("pi") is None else f"{TAG}-pi{pi_text(u['pi'])}"


def unit(d: int, l: dict, n: int, index: int, pi: float | None = None) -> dict:
    u = dict(d=d, law=l["name"], group=l["group"], n=n, cell=CELL, index=index, original=False)
    if pi is not None:
        u["pi"] = pi
    return u


def units(trial: bool = False) -> list[dict]:
    """Seed indices are the outer loop (the main cells of an index, then its weak cells), so an interrupted job leaves
    d, n, the levels and the laws balanced. The trial, on the trial seed index: one law in every main cell, the group
    changing from cell to cell, and one law at each weak level (11 samples)."""
    laws = {d: P26.laws(d) for d in DS}
    if trial:
        first = {d: {g: next(l for l in laws[d] if l["group"] == g) for g in GROUPS} for d in DS}
        out = [unit(d, first[d][GROUPS[(i + j) % 3]], n, TRIAL_INDEX) for i, d in enumerate(DS) for j, n in enumerate(NS)]
        return out + [unit(WEAK_D, first[WEAK_D]["A"], WEAK_N, TRIAL_INDEX, PIS[0]), unit(WEAK_D, first[WEAK_D]["C"], WEAK_N, TRIAL_INDEX, PIS[1])]
    out = []
    for i in INDICES:
        out += [unit(d, l, n, i) for d in DS for n in NS for l in laws[d]]
        out += [unit(WEAK_D, l, WEAK_N, i, pi) for pi in PIS for l in laws[WEAK_D]]
    return out


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["n"], u["cell"], u["index"], u.get("pi"))


def _params(u: dict) -> dict:
    return {} if u.get("pi") is None else {"pi": u["pi"]}


def draw(u: dict):
    law, _ = P26.get_law(u["d"], u["law"])
    return (simulate_multi(law, u["n"], u["index"], u["cell"], tag=tag(u), **_params(u)),
            simulate_multi(law, u["n"], u["index"], u["cell"], purpose="fresh", tag=tag(u), **_params(u)))


def _extra(u: dict) -> tuple:
    return () if u.get("pi") is None else (pi_text(u["pi"]),)


def work_seed(u: dict) -> int:
    return derived_seed("phase30/work", u["index"], u["law"], u["cell"], u["d"], u["n"], *_extra(u))


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase30/search", u["index"], u["law"], u["cell"], u["d"], u["n"], *_extra(u), name)


def cache_file(u: dict, trial: bool) -> Path:
    p = P26.out_dir(trial) / "search_cache"
    p.mkdir(exist_ok=True)
    lvl = "" if u.get("pi") is None else f"_pi{pi_text(u['pi'])}"
    return p / f"d{u['d']}_{u['law']}_n{u['n']}_{u['cell']}{lvl}_{u['index']}.jsonl"


def configure() -> None:
    """Points Phase 26's functions at this design. Called at import when this file is the main program, so that the
    worker processes (spawned: they import the main program before they receive a task) are configured too."""
    P26.OUT_DIR = OUT_DIR
    P26.TAG = None  # Phase 26's `draw` is replaced; any other use of its tag would be an error
    P26.units = units
    P26.key = key
    P26.draw = draw
    P26.work_seed = work_seed
    P26.search_seed = search_seed
    P26.cache_file = cache_file


if __name__ in ("__main__", "__mp_main__"):
    configure()


# ------------------------------------------------------------------ count and check


def earlier_units() -> list[tuple[str, dict, tuple, tuple]]:
    """(tag, unit, work seed, search seeds) of every design and trial unit of Phases 26 and 27, by their own code."""
    out = []
    for trial in (False, True):
        for u in _P26["units"](trial):
            out.append(("phase26", u, _P26["work_seed"](u), tuple(_P26["search_seed"](u, g) for g in P26.SRC_C + P26.SRC_Y)))
        for u in P27.units(trial):
            out.append((P27.tag(u["pi"]), u, P27.work_seed(u), tuple(P27.search_seed(u, g) for g in P26.SRC_C)))
    return out


def seeds_of(us: list[dict]) -> tuple[list[int], list[int]]:
    hs = [hashed_seed(tag(u), u["law"], u["cell"], u["d"], u["n"], u["index"], p)[0] for u in us for p in ("sample", "fresh")]
    ds = [s for u in us for s in (work_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    return hs, ds


def compare_seeds(trial: bool) -> tuple[bool, list[str]]:
    """No drawing: the hashed seeds and the derived seeds of this phase's units (the design and the trial together when
    the design is checked) against one another and against every unit of Phases 26 and 27."""
    us = units(trial) if trial else units(False) + units(True)
    hs, ds = seeds_of(us)
    old = earlier_units()
    hs_old = [hashed_seed(t, u["law"], u["cell"], u["d"], u["n"], u["index"], p)[0] for t, u, _, _ in old for p in ("sample", "fresh")]
    ds_old = [s for _, _, w, ss in old for s in (w, *ss)]
    texts = {hashed_seed(tag(u), u["law"], u["cell"], u["d"], u["n"], u["index"], p)[1] for u in us for p in ("sample", "fresh")}
    texts_old = {hashed_seed(t, u["law"], u["cell"], u["d"], u["n"], u["index"], p)[1] for t, u, _, _ in old for p in ("sample", "fresh")}
    ok_h, ok_d, ok_t = all_distinct(hs + hs_old), all_distinct(ds + ds_old), not (texts & texts_old)
    lines = [f"- Hashed seeds of the samples and fresh samples: {len(hs)} of this phase" + ("" if trial else " (design and trial)") +
             f" and {len(hs_old)} of the design and trial units of Phases 26 and 27; all distinct: **{ok_h}**; seed texts in common: {len(texts & texts_old)}.",
             f"- Derived seeds (work and searches): {len(ds)} of this phase and {len(ds_old)} of Phases 26 and 27; all distinct: **{ok_d}**.",
             f"- Seed indices of this phase's design: {sorted({u['index'] for u in units(False)})}; of the designs of Phases 26 and 27: "
             f"{sorted({u['index'] for _, u, _, _ in old if u['index'] < P26.TRIAL_INDEX0})}; of their trials: "
             f"{sorted({u['index'] for _, u, _, _ in old if u['index'] >= P26.TRIAL_INDEX0})}; of this phase's trial: {sorted({u['index'] for u in units(True)})}."]
    return ok_h and ok_d and ok_t, lines


def count(trial: bool) -> None:
    us = units(trial)
    main, weak = [u for u in us if u.get("pi") is None], [u for u in us if u.get("pi") is not None]
    print(f"{len(us)} samples ({'trial' if trial else 'design'}): {len(main)} in the main cells, {len(weak)} in the weak cells; "
          f"laws per d: {[len(P26.laws(d)) for d in DS]}; seed indices: {sorted({u['index'] for u in us})}")
    for d in DS:
        print(f"  d = {d}:", {n: {g: sum(u["d"] == d and u["n"] == n and u["group"] == g for u in main) for g in GROUPS} for n in NS})
    for pi in PIS:
        print(f"  pi = {pi:g} (d = {WEAK_D}, n = {WEAK_N}):", {g: sum(u["pi"] == pi and u["group"] == g for u in weak) for g in GROUPS})
    print("searches:", 3 * len(us))
    ok, lines = compare_seeds(trial)
    print("\n".join(lines))
    if not ok:
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    print("seeds distinct")


def check_draws(trial: bool) -> None:
    """Draws every sample and its fresh sample, and every design sample of Phases 26 and 27; verifies that the seeds
    are distinct, that no two samples of this phase share an array and none with a sample of those phases, that
    instruments and errors of different samples of this phase are not correlated, and that the first-stage R^2 of each
    level is near pi^2 / (pi^2 + 1). Raises if a check fails."""
    us = units(trial)
    lines = [f"# Phase 30: the draws of the {'trial' if trial else 'design'}", "",
             "Written by `experiments/phase30.py --part check`. No search and no estimate: the samples are drawn and compared, "
             "together with the design samples of Phases 26 and 27.", ""]
    ok_seeds, sl = compare_seeds(trial)
    lines += sl
    h = lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    arrays = lambda s: (("X", s.X), ("Z", s.Z), ("v", s.hidden["v"]), ("u", s.hidden["u"]))  # noqa: E731
    sig = {k: set() for k in ("X", "Z", "v", "u")}
    first: dict[int, dict[str, list]] = {}
    fs_r2: dict[float, list] = {}
    m = 0
    for u in us:
        for s in draw(u):
            m += 1
            for k, a in arrays(s):
                sig[k].add(h(a))
            g = first.setdefault(u["n"], {"Z": [], "u": []})
            g["Z"].append(s.Z[:, 0])
            g["u"].append(s.hidden["u"])
            lx = np.log(s.X[:, 0])
            Zc = np.column_stack([np.ones(len(lx)), s.Z[:, 0]])
            res = lx - Zc @ np.linalg.lstsq(Zc, lx, rcond=None)[0]
            fs_r2.setdefault(u.get("pi") or 1.0, []).append(1.0 - res.var() / lx.var())
    ok_arrays = all(len(v) == m for v in sig.values())
    for k, lab in (("X", "regressors X"), ("Z", "instruments Z"), ("v", "first-stage shocks v"), ("u", "structural errors u")):
        lines.append(f"- {lab}: {len(sig[k])} distinct arrays among {m} samples of this phase (samples and fresh samples): **{len(sig[k]) == m}**.")
    old_sig = {k: set() for k in sig}
    m_old = 0
    for t, u, _, _ in earlier_units():
        if u["index"] >= P26.TRIAL_INDEX0:
            continue
        law, _ = P26.get_law(u["d"], u["law"])
        par = {} if u.get("pi") is None else {"pi": u["pi"]}
        for p in ("sample", "fresh"):
            s = simulate_multi(law, u["n"], u["index"], u["cell"], purpose=p, tag=t, **par)
            m_old += 1
            for k, a in arrays(s):
                old_sig[k].add(h(a))
    common = {k: len(sig[k] & old_sig[k]) for k in sig}
    ok_old = not any(common.values())
    lines.append(f"- Arrays in common with the {m_old} design samples and fresh samples of Phases 26 and 27 (regenerated here): "
                 f"X {common['X']}, Z {common['Z']}, v {common['v']}, u {common['u']}: **{ok_old}**.")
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
    ok_r2 = True
    for pi in sorted(fs_r2):
        v = fs_r2[pi]
        ok = abs(float(np.mean(v)) - P27.r2(pi)) < (0.02 if len(v) >= 50 else 0.08)
        ok_r2 &= ok
        lines.append(f"- pi = {pi:g}: first-stage R^2 of log x0 on its instrument, mean over {len(v)} draws {np.mean(v):.4f} "
                     f"(min {min(v):.4f}, max {max(v):.4f}); pi^2/(pi^2+1) = {P27.r2(pi):.4f}: **{ok}**.")
    P26.out_dir(trial).joinpath("draws_check.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if not (ok_seeds and ok_arrays and ok_old and ok_corr and ok_r2):
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")
    print("check passed")


# ------------------------------------------------------------------ one sample: run, analysis, candidate records


def sample_task(u: dict, trial: bool, r: dict | None, a: dict | None) -> dict:
    """The stages of one sample that are not on disk yet: Phase 26's run (searches, library, refits, selection, report),
    Phase 26's analysis (errors and baselines) and Phase 29's candidate records (errors and dist_cf of every candidate
    of P). Returns the new records; a stage that fails ends the task."""
    out: dict = {}
    if r is None:
        r = out["run"] = _P26["run_task"](u, trial)
        if "error" in r:
            return out
    if a is None:
        a = out["analysis"] = _P26["analyse_task"](r, trial)
        if "pi" in r:
            a["pi"] = r["pi"]
        if "exception" in a:
            return out
    c = P29.records_task(26, r, a)  # 26: it then draws with the Phase 26 module's `draw`, which is this file's
    c["phase"] = 30
    out["cands"] = c
    return out


def run_all(workers: int, limit: int | None, trial: bool) -> int:
    od = P26.out_dir(trial)
    p_runs, p_ana, p_cands = od / "runs.jsonl", od / "analysis.jsonl", od / "candidates.jsonl"
    done = {key(r) for r in P29.read(p_cands) if "error" not in r}
    todo = [u for u in units(trial) if key(u) not in done][:limit]
    want = {key(u) for u in todo}
    runs = {key(r): r for r in P29.read(p_runs) if "error" not in r and key(r) in want}
    ana = {key(r): r for r in P29.read(p_ana) if "exception" not in r and key(r) in want}
    total = len(todo)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do ({len(done)} done; of those to do, {len(runs)} have a run record), "
          f"{workers} workers", flush=True)
    retries: dict[tuple, int] = {}
    t0, pending, n_done, n_fail, crashed = time.time(), {}, 0, 0, False
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(sample_task, u, trial, runs.pop(key(u), None), ana.pop(key(u), None))] = u
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                u = pending.pop(fut)
                out = fut.result()  # raises if a worker died: the pass ends and the next one resumes
                for name, path in (("run", p_runs), ("analysis", p_ana), ("cands", p_cands)):
                    if name in out:
                        P29.append(path, out[name])
                label = f"d={u['d']} n={u['n']:5d} {u['law']:12s} index={u['index']}" + (f" pi={u['pi']:g}" if "pi" in u else "")
                err = (out.get("run", {}).get("error") or out.get("analysis", {}).get("exception") or out.get("cands", {}).get("error")
                       or (None if "cands" in out else "no candidate record"))
                if err:
                    retries[key(u)] = retries.get(key(u), 0) + 1
                    if retries[key(u)] <= 1:
                        todo.append(u)  # one more try in this pass; the next pass tries again
                    else:
                        n_fail += 1
                    print(f"[{n_done}/{total}] {label} ERROR {err.strip().splitlines()[-1]}", flush=True)
                    continue
                n_done += 1
                c = out["cands"]
                s2 = select2(c["cands"], c["n"])
                el = time.time() - t0
                print(f"[{n_done}/{total}] {label} run {out['run']['run_secs'] if 'run' in out else 0:5.0f}s cands {c['secs']:4.1f}s "
                      f"reproduced={c['reproduced']} V2={'+' if verdict2(s2, c['K']) else '-'} S2 {(s2 or {}).get('fitted', '-')!s:.50}  "
                      f"{el:6.0f}s elapsed, about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} samples written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):  # every record is on disk; Julia can hang at exit
        p.kill()
    return 1 if (crashed or n_fail) else 0


# ------------------------------------------------------------------ S2, V2, R2 on the candidate records


def _e(c: dict | None, field: str = "error"):
    """A metric of a candidate or of a baseline's error record; for the function error a missing value is infinite."""
    v = None if c is None else c.get(field)
    if v is None:
        return INF if field == "error" else None
    return float(v)


def evaluate(r: dict) -> dict:
    """One candidate record (the format of `phase29_candidates.records_task`) -> the selections, the verdict and the
    errors that the tables and the expectations use."""
    s2, o = select2(r["cands"], r["n"]), select_original(r["cands"])
    pos = verdict2(s2, r["K"])
    cf = r["cf"]
    orc = (r.get("oracle") or {}).get("errors")
    return dict(d=r["d"], n=r["n"], group=r["group"], law=r["law"], index=r["index"], pi=r.get("pi"), has_s2=s2 is not None, pos=pos,
                s2=_e(s2), orig=_e(o), cf=_e(cf), sieve=_e(r["sieve"]), r2=_e(s2) if pos else _e(cf), oracle=None if orc is None else _e(orc),
                same=s2 is o, s2_exact=None if s2 is None else s2.get("exact"), orig_exact=None if o is None else o.get("exact"),
                s2_deriv=_e(s2, "deriv"), cf_deriv=_e(cf, "deriv"), s2_elast=_e(s2, "elast_rms"), cf_elast=_e(cf, "elast_rms"),
                dist_cf=None if s2 is None else s2.get("dist_cf"), reproduced=r.get("reproduced"))


def med(v) -> float:
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else float("nan")


fmt, pct = P26.fmt, P26.pct


def sub(E, d=None, n=None, group=None, pi=None, weak=False):
    """Main cells by default (no level); weak=True: the weak cells."""
    return [e for e in E if (e["pi"] is not None) == weak and (d is None or (e["d"] in d if isinstance(d, tuple) else e["d"] == d))
            and (n is None or e["n"] == n) and (group is None or e["group"] in group) and (pi is None or e["pi"] == pi)]


def closer(a: float, b: float) -> bool:
    return a < b - TIE


def table(blocks: list[tuple[str, list[dict]]]) -> list[str]:
    """One line per set of samples."""
    L = ["| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle "
         "| S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |", "|" + "---|" * 14]
    for name, es in blocks:
        if not es:
            continue
        pos = [e for e in es if e["pos"]]
        ex = [e for e in es if e["orig_exact"] is not None]
        L.append(f"| {name} | {len(es)} | {pct(len(pos), len(es))} | {pct(sum(e['s2'] <= WITHIN for e in pos), len(pos))} | "
                 + (f"{sum(bool(e['s2_exact']) for e in ex)} / {sum(bool(e['orig_exact']) for e in ex)}" if ex else "–")
                 + f" | {fmt(med(e['s2'] for e in es))} | {fmt(med(e['orig'] for e in es))} | {fmt(med(e['cf'] for e in es))} | {fmt(med(e['sieve'] for e in es))} | "
                 f"{fmt(med(e['r2'] for e in es))} | {fmt(med(e['oracle'] for e in es))} | "
                 f"{sum(closer(e['s2'], e['orig']) for e in es)} / {sum(closer(e['orig'], e['s2']) for e in es)} | "
                 f"{sum(closer(e['r2'], e['cf']) for e in es)} / {sum(closer(e['cf'], e['r2']) for e in es)} | "
                 f"{pct(sum(not closer(e['cf'], e['r2']) for e in es), len(es))} |")
    return L if len(L) > 2 else ["(no samples)"]


def positive_table(blocks: list[tuple[str, list[dict]]]) -> list[str]:
    """The samples in which V2 is positive: the S2 formula beside the spline."""
    L = ["| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline "
         "| median elasticity error (RMS): formula | spline |", "|" + "---|" * 9]
    for name, es in blocks:
        pos = [e for e in es if e["pos"]]
        if not pos:
            continue
        L.append(f"| {name} | {len(pos)} | {pct(sum(closer(e['s2'], e['cf']) for e in pos), len(pos))} | {fmt(med(e['s2'] for e in pos))} | {fmt(med(e['cf'] for e in pos))} | "
                 f"{fmt(med(e['s2_deriv'] for e in pos))} | {fmt(med(e['cf_deriv'] for e in pos))} | {fmt(med(e['s2_elast'] for e in pos))} | "
                 f"{fmt(med(e['cf_elast'] for e in pos))} |")
    return L if len(L) > 2 else ["(no sample with a positive verdict)"]


def tables(E: list[dict]) -> list[str]:
    L: list[str] = []
    w = L.append
    by_gd = [(f"group {g}, d = {d}", sub(E, d=d, group=g)) for g in GROUPS for d in DS]
    by_g2 = [(f"group {g}, d >= 2", sub(E, d=(2, 3), group=g)) for g in GROUPS]
    by_n = [(f"group {g}, n = {n:,}", sub(E, n=n, group=g)) for g in GROUPS for n in NS]
    by_dn = [(f"d = {d}, n = {n:,}", sub(E, d=d, n=n)) for d in DS for n in NS]
    by_pi = [(f"pi = {pi:g}, group {g}", sub(E, group=g, pi=pi, weak=True)) for pi in PIS for g in GROUPS]
    w("### Main cells, by group and d\n")
    L += table(by_gd + by_g2 + [("groups A and B", sub(E, group="AB")), ("all main cells", sub(E))])
    w("\n### Main cells, by group and n\n")
    L += table(by_n)
    w("\n### Main cells, by d and n (all groups)\n")
    L += table(by_dn)
    w("\n### Weak cells (d = 2, n = 1,000), by pi and group\n")
    L += table(by_pi + [(f"pi = {pi:g}, all groups", sub(E, pi=pi, weak=True)) for pi in PIS] + [("all weak cells", sub(E, weak=True))])
    w("\n### Where V2 is positive: the formula beside the spline\n")
    L += positive_table(by_gd + by_g2 + [("all main cells", sub(E))] + by_pi + [("all weak cells", sub(E, weak=True))])
    w("")
    return L


# ------------------------------------------------------------------ the expectations


def _atleast(k: int, n: int, frac: float):
    return None if n == 0 else k >= frac * n


def _result(parts: list[tuple[str, bool | None]], notes: list[str] | None = None, optional: tuple[int, ...] = ()) -> dict:
    """met: None if a part that is not optional has no samples; else whether every scored part holds."""
    required = [ok for i, (_, ok) in enumerate(parts) if not (i in optional and ok is None)]
    met = None if (not required or any(ok is None for ok in required)) else all(required)
    return dict(parts=parts, notes=notes or [], met=met)


def C1(E):
    pos = [e for e in sub(E) if e["pos"]]
    ab = [e for e in pos if e["group"] in "AB"]
    k, kab = sum(e["s2"] <= WITHIN for e in pos), sum(e["s2"] <= WITHIN for e in ab)
    notes = [f"group {g}: {sum(e['s2'] <= WITHIN for e in pos if e['group'] == g)} of {sum(e['group'] == g for e in pos)} positive samples within 0.2" for g in GROUPS]
    return _result([(f"main cells: V2 positives within 0.2 in >= 90%: {pct(k, len(pos))}", _atleast(k, len(pos), 0.90)),
                    (f"groups A and B: V2 positives within 0.2 in >= 95%: {pct(kab, len(ab))}", _atleast(kab, len(ab), 0.95))], notes)


def C2(E):
    es = sub(E, d=(2, 3), group="C")
    k = sum(e["pos"] for e in es)
    return _result([(f"group C, d >= 2: V2 positive in <= 5%: {pct(k, len(es))}", None if not es else k <= 0.05 * len(es))])


def C3(E):
    pos = [e for e in sub(E, d=(2, 3), group="A") if e["pos"]]
    k = sum(closer(e["s2"], e["cf"]) for e in pos)
    ms, mc = med(e["s2"] for e in pos), med(e["cf"] for e in pos)
    return _result([(f"group A, d >= 2, V2 positive: formula closer than the spline in >= 70%: {pct(k, len(pos))}", _atleast(k, len(pos), 0.70)),
                    (f"same samples: median error of the formula {fmt(ms)} at most 0.6 x that of the spline {fmt(mc)} (= {fmt(0.6 * mc)})",
                     None if not pos else ms <= 0.6 * mc)])


def C4(E):
    hi, lo = sub(E, d=(2, 3), group="A"), sub(E, d=1, group="A")
    kh, kl = sum(e["pos"] for e in hi), sum(e["pos"] for e in lo)
    return _result([(f"group A, d >= 2: V2 positive in >= 25%: {pct(kh, len(hi))}", _atleast(kh, len(hi), 0.25)),
                    (f"group A, d = 1: V2 positive in >= 75%: {pct(kl, len(lo))}", _atleast(kl, len(lo), 0.75))])


def C5(E):
    es = sub(E)
    a, b = sum(closer(e["s2"], e["orig"]) for e in es), sum(closer(e["orig"], e["s2"]) for e in es)
    g = sub(E, d=(2, 3), group="A")
    ms, mo = med(e["s2"] for e in g), med(e["orig"] for e in g)
    return _result([(f"main cells ({len(es)} samples): S2 closer than the original selection in {a}, farther in {b}; closer >= 2 x farther",
                     None if not es else a >= 2 * b),
                    (f"group A, d >= 2 ({len(g)} samples): median error of S2 {fmt(ms)} lower than that of the original selection {fmt(mo)}",
                     None if not g else ms < mo)])


def C6(E):
    parts = []
    for pi in PIS:
        for g in ("A", "B"):
            es = sub(E, group=g, pi=pi, weak=True)
            ms, mo = med(e["s2"] for e in es), med(e["orig"] for e in es)
            parts.append((f"pi = {pi:g}, group {g} ({len(es)} samples): median error of S2 {fmt(ms)} lower than that of the original selection {fmt(mo)}",
                          None if not es else ms < mo))
    pos = [e for e in sub(E, weak=True) if e["pos"]]
    k = sum(e["s2"] <= WITHIN for e in pos)
    parts.append((f"weak cells: V2 positives within 0.2 in >= 90%: {pct(k, len(pos))}" + ("" if pos else " no positive verdict: not scored"),
                  _atleast(k, len(pos), 0.90)))
    return _result(parts, optional=(len(parts) - 1,))


def C7(E):
    es = sub(E)
    k = sum(not closer(e["cf"], e["r2"]) for e in es)
    return _result([(f"main cells: R2 no farther than the spline in >= 85%: {pct(k, len(es))}", _atleast(k, len(es), 0.85))])


EXPECTATIONS = (C1, C2, C3, C4, C5, C6, C7)


def expectation_lines(E: list[dict]) -> list[str]:
    L = []
    for f in EXPECTATIONS:
        r = f(E)
        L.append(f"## {f.__name__}: {'MET' if r['met'] else ('NOT MET' if r['met'] is False else 'no verdict')}")
        L += [f"- {s}: {'yes' if ok else ('no' if ok is False else 'not scored')}" for s, ok in r["parts"]] + [f"- {x}" for x in r["notes"]] + [""]
    return L


# ------------------------------------------------------------------ the reports


def load(trial: bool) -> list[dict]:
    """The last successful candidate record of every sample of the design (or of the trial)."""
    want = {key(u) for u in units(trial)}
    recs = {key(r): r for r in P29.read(P26.out_dir(trial) / "candidates.jsonl") if "error" not in r}
    return [r for k, r in recs.items() if k in want]


def analysis(trial: bool) -> None:
    od = P26.out_dir(trial)
    rows = load(trial)
    E = [evaluate(r) for r in rows]
    n_units = len(units(trial))
    mark = " — TRIAL seeds, not evidence" if trial else ""
    state = (f"{len(rows)} of the {n_units} samples of the {'trial' if trial else 'design'} have a candidate record"
             + ("." if len(rows) == n_units else f"; **{n_units - len(rows)} have none: the records are incomplete.**"))
    X = [f"# Phase 30: the expectations{mark}", "", f"Scored by `experiments/phase30.py --part analysis{' --trial' if trial else ''}`. {state}",
         f"The rule: `symiv.selection2` with LAMBDA = {LAMBDA:g}, TAU = {TAU:g}, LEVEL = {LEVEL:g}.", ""] + expectation_lines(E)
    (od / "expectations.md").write_text("\n".join(X) + "\n", encoding="utf-8")
    runs_all, ana_all, cands_all = (P29.read(od / f) for f in ("runs.jsonl", "analysis.jsonl", "candidates.jsonl"))
    S = [f"# Phase 30: S2, V2 and R2 on new samples{mark}", "",
         f"Written by `experiments/phase30.py --part analysis{' --trial' if trial else ''}`. {state}",
         "Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. "
         "S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27; spline: the "
         "control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 is "
         "positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. "
         "True form selected: groups A and B only. The expectations are in expectations.md; the tables below are not expectations.", ""]
    S += tables(E)
    S += ["### Records", "",
          f"- run records with an error: {sum('error' in r for r in runs_all)} of {len(runs_all)}; analysis records with an exception: "
          f"{sum('exception' in r for r in ana_all)} of {len(ana_all)}; candidate records with an error: {sum('error' in r for r in cands_all)} of {len(cands_all)}",
          f"- samples of the {'trial' if trial else 'design'} without a candidate record: {n_units - len(rows)}",
          f"- candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula "
          f"and of the first step against the analysis record): {sum(bool(e['reproduced']) for e in E)} of {len(E)}",
          f"- samples without an S2 selection (no candidate with a finite score and a finite distance): {sum(not e['has_s2'] for e in E)}",
          f"- samples in which S2 and the original rule select the same candidate: {sum(e['same'] for e in E)} of {len(E)}", ""]
    if trial and runs_all:
        S += ["### Seconds per sample in the trial (run + analysis + candidate records, as recorded)", "", "| d | n | pi | law | run | of which searches | analysis | candidates |",
              "|---|---|---|---|---|---|---|---|"]
        ana = {key(a): a for a in ana_all if "exception" not in a}
        cnd = {key(c): c for c in cands_all if "error" not in c}
        for r in runs_all:
            if "error" not in r:
                k = key(r)
                S.append(f"| {r['d']} | {r['n']:,} | {r.get('pi', 1)} | {r['law']} | {r['run_secs']:.0f} | {sum(x['secs'] for x in r['searches'].values()):.0f} | "
                         f"{ana.get(k, {}).get('analysis_secs', float('nan')):.0f} | {cnd.get(k, {}).get('secs', float('nan')):.0f} |")
        S.append("")
    (od / "summary.md").write_text("\n".join(S) + "\n", encoding="utf-8")
    print("\n".join(X))
    print(f"{len(S)} lines -> {od / 'summary.md'}")


def exploratory() -> None:
    """The tables and the expectation functions of this phase on the USED samples: the candidate records of Phase 29
    for the homoskedastic cells of Phase 26 with n in NS and for Phase 27 at the levels PIS. This is the exploration
    the rule comes from, reproduced; it draws nothing and is not a test."""
    path = P29.OUT_DIR / "candidates.jsonl"
    recs = [r for r in P29.read(path) if "error" not in r]
    rows = [r for r in recs if (r["phase"] == 26 and r["cell"] == "hom" and r["n"] in NS) or (r["phase"] == 27 and r["pi"] in PIS)]
    E = [evaluate(r) for r in rows]
    L = ["# Phase 30: the exploration the rule comes from — USED samples, not evidence", "",
         f"Written by `experiments/phase30.py --part exploratory` from `{path.relative_to(Path(__file__).parent).as_posix()}`: the {len(sub(E))} samples of the "
         f"homoskedastic cells of Phase 26 with n = 500, 1,000, 2,000 (12 seed indices) and the {len(sub(E, weak=True))} samples of Phase 27 at pi = 0.4 and 0.6. "
         f"S2, V2 and the constants LAMBDA = {LAMBDA:g}, TAU = {TAU:g}, LEVEL = {LEVEL:g} were chosen on these samples, so nothing below tests the rule. "
         "The tables and the functions that score the expectations are those of `--part analysis`.", ""]
    L += tables(E)
    L += ["## The expectation functions on the used samples (the values that the thresholds were set against)", ""] + expectation_lines(E)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "exploratory", "check", "run", "analysis"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="the trial units on trial seed indices, written to phase30/trial/")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "count":
        count(a.trial)
    elif a.part == "exploratory":
        exploratory()
    elif a.part == "check":
        check_draws(a.trial)
    elif a.part == "analysis":
        analysis(a.trial)
    else:
        code = run_all(a.workers, a.limit, a.trial)
        sys.stdout.flush()
        os._exit(code)
