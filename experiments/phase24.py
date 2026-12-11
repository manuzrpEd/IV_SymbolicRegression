"""Phase 24: a replication of the sixth evaluation (Phase 18) with independent draws and more seeds, specified before
any of its data were drawn.

    python experiments/phase24.py --part count                  # prints the design; writes nothing
    python experiments/phase24.py --part check                  # the draws: derived seeds distinct, no two samples share an array -> phase24/draws_check.md
    python experiments/phase24.py --part run --workers 2        # SEARCH and scoring; resumable -> runs.jsonl, arms.jsonl
    python experiments/phase24.py --part analyse --workers 2    # no search; resumable -> analysis.jsonl
    python experiments/phase24.py --part report                 # -> phase24/summary.md
    python experiments/phase24.py --part expectations           # -> phase24/expectations.md
    python experiments/phase24.py --part known                  # the scoring below applied to the records of Phase 18; reads nothing of Phase 24

Why. In every evaluation so far `symiv.dgp.simulate` seeded its generator with the seed alone, so for a given seed
every law and every cell of a design received the same draws of the instrument and of the shocks: the 512 samples of
the sixth evaluation hold four independent sets of draws per design. This evaluation repeats the sixth one on samples
that share nothing, with twelve seed indices in place of four. THE LAWS ARE NOT NEW: they are the 32 laws of
`phase18/laws.json` and of the textbook list, and their results in the sixth evaluation were known when this file was
written. The replication tests the draws and the seeds, not new laws.

EXPECTATIONS (written by the lead before the commit of this file and before any search of the design)

They are forecasts of what the sixth evaluation showed and is expected to show again. Each is a boolean function of
the records, coded in `score` below before the run; `--part expectations` evaluates that function and writes the
result, so no reading is left open. Definitions used by all of them:
  error       RMS(f_hat - f0)/sd(f0) over the sample (`error` of the records); an estimate that is not finite on the
              sample has an infinite error.
  closer      A is closer than B in a run when error(A) < error(B) - 1e-9; a smaller difference is a tie.
  within 0.2  error <= 0.2.
  amended positive (coded check)  the guarded report of the set is `identified` and the control-function deviation
              of `symiv.reduced_form.control_function_deviation` (the check as coded) is at most 0.10.
  outside, inside   the 20 laws outside the class (720 runs) and the 12 inside it (432 runs); the random laws are the
              8 drawn laws inside the class (288 runs).
  runs        the runs with a record of every estimate that the expectation names. Shares are compared as integers
              (k * 100 against threshold * n); medians are `statistics.median`. A part whose denominator is zero is
              not met.

R1  Outside the class, the final procedure p3 is closer to the law than the templates alone (b) in more runs than it
    is farther (ties excluded) for at least 14 of the 20 laws, and has the lower median error over the 720 runs.
    Mechanically: for each law, k_c = runs with p3 closer than b and k_f = runs with b closer than p3; the law
    counts if k_c > k_f; the count is at least 14 AND median(error p3) < median(error b) over the runs outside.
R2  Outside the class, the share of amended positive verdicts of p3 (coded check) whose selected function is within
    0.2 is between 65% and 85% pooled over runs (both ends included); and the penalized sieve is closer than p3 in at
    least 60% of the 720 runs.
R3  Outside the class, the fallback rule h_pen (the formula of p3 where its amended verdict, coded check, is
    positive; the penalized sieve elsewhere) does NOT have a lower median error than the penalized sieve:
    median(error h_pen) >= median(error pen).
R4  Inside the class, p3 is closer than the penalized sieve in at least 70% of the 432 runs, and at least 95% of the
    amended positive verdicts of p3 (coded check) are within 0.2.
R5  Inside the class, the median derivative error of p3 is below half that of the penalized sieve, and the
    derivative error of p3 is the smaller of the two (by more than 1e-9) in at least 65% of the runs.
R6  Inside the class on the 8 random laws, the true form (`symiv.recovery.form_recovered` without the bound on the
    number of constants: `exact` and `coverage_exact` of the records) is selected by p3 in fewer than 30% of the runs
    and is among the candidates of p3 in fewer than 45%; with the true form inserted (set o) it is selected in between
    40% and 65% of the runs (both ends included).
R7  Dispersion. The standard deviation across the 12 seed indices (divisor 11) of the per-seed share of runs of p3
    within 0.2 outside the class (60 runs per seed index) is reported. No expectation.

Known in advance: the corresponding numbers of the sixth evaluation, computed by `--part known` (the function
`score` on `phase18/analysis.jsonl`), first on its three cells at n = 2,000 that this design repeats (240 runs
outside, 144 inside, 96 on the random laws) and then on its four cells (320, 192, 128):
  R1  laws 14 of 20, medians p3 0.3004 and b 0.5151            | four cells: 15 of 20, 0.2948 and 0.5123
  R2  within 0.2: 29/37 (78.4%); pen closer 159/240 (66.2%)    | four cells: 43/56 (76.8%); 209/320 (65.3%)
  R3  medians h_pen 0.2720, pen 0.2673                         | four cells: 0.2596, 0.2506
  R4  p3 closer 116/144 (80.6%); positive within 0.2 56/56     | four cells: 152/192 (79.2%); 82/83 (98.8%)
  R5  median derivative error p3 0.0998, pen 0.5689 (ratio 0.175); p3 smaller in 123/144 (85.4%)
                                                               | four cells: 0.0789, 0.5465 (0.144); 161/192 (83.9%)
  R6  selected by p3 18/96 (18.8%), among its candidates 31/96 (32.3%), selected from o 43/96 (44.8%)
                                                               | four cells: 22/128 (17.2%), 39/128 (30.5%), 64/128 (50.0%)
  R7  per-seed shares 20/60, 16/60, 17/60, 21/60 (four seeds, whose samples share their draws within a design):
      sd 4.0 points                                            | four cells: 27/80, 25/80, 27/80, 29/80; sd 2.0 points
On those records every one of R1 to R6 holds, on the three cells and on the four, as it must: the expectations were
written from them. Two hold there with little to spare: R1 on the three cells (14 laws against a threshold of 14)
and the last part of R6 (44.8% against a lower end of 40%).

What is fixed (this file was committed before the first search of the design was run and nothing below was changed
afterwards; trial runs use seed indices of 1,990,000 and above, are written to phase24/trial/ and are not read by
the analysis of the design):

- The laws: the 32 of Phase 18 (`phase18.laws()`), 20 outside the class and 12 inside it, registered under the same
  names.
- The cells, all at n = 2,000: strong (D1), D9 (nonlinear confounding), het (D1 with het = 0.5). Not strong8.
- The seed indices: 700 to 711, twelve. No earlier experiment used a seed index between 700 and 711.
  32 laws x 3 cells x 12 seed indices = 1,152 samples.
- Independent draws. The sample of (seed index i, law, cell) is `symiv.dgp.simulate` (unchanged) called with the
  integer seed `symiv.derived_seeds.derived_seed("phase24/sample", i, law, cell)`: the SHA-256 digest of the labels
  is the entropy of a `numpy.random.SeedSequence`, reduced to an integer between 10,000,000 and 2^31 - 1. The fresh
  sample of a run has the seed derived from ("phase24/fresh", i, law, cell), not the sample's seed plus a constant.
  The derived seed is the field `seed` of every record, because the code of Phases 4, 12 and 18 that this file
  calls draws the sample from that field; it also seeds the starting values of the refit and the split of the tuned
  baselines, as the seed did in Phase 18. The seed index is the field `seed_index`. `--part check` verifies that the
  3 x 1,152 derived seeds are distinct and that no two samples (fresh samples included) share their regressor,
  instrument, first-stage shock or structural error.
- The searches: s1, s2, s3 on each sample, the squared-error search of `phase4.run` (generator `plain`), through
  `phase18.search_task`. Each search is given `random_state = derived_seed("phase24/search", i, law, cell, name)`,
  which is recorded. PySR runs multithreaded, as in every earlier evaluation, so a search is NOT reproducible from
  its seed (PySR says so); the seed fixes the starting state of its generators and makes the three searches of a
  sample start differently by construction. Nothing else of the search is changed.
- The candidate sets, scored by `phase18.score_task` with `phase18.SETS` restricted to these five (refit, selection,
  report and check are those of Phases 12 to 18, unchanged):
    p3      s1 + s2 + s3 + templates     THE FINAL PROCEDURE
    c1      s1 + templates
    b       the templates alone
    s3only  s1 + s2 + s3 without the templates
    o       p3 and the true form, written with the law's constants (laws inside the class)
  Standalone: `sr`, the formula that PySR picks in s1. No sets c2, c3, s1only, m, e, f, a; no ds, dc; no units arm.
- The baselines on the sample of each run, by `phase18.baseline_fits`: `sieve` (cross-validated), `pen` (the
  penalized sieve), `kiv_tuned`, `rkhs`, `cf` (the control-function spline). No untuned kernel IV.
- Hybrids, computed in the report: `h_pen` is the formula of p3 where its amended verdict (coded check) is positive
  and the penalized sieve elsewhere; `h_cf` the same with the control-function spline. `h_pen_st` and `h_cf_st` use
  the stable check and are reported beside them.
- Verdicts of each set: the guarded report alone; amended with the check as coded (the verdict of the procedure and
  of the expectations); and amended with the stable check
  (`symiv.reduced_form_stable.control_function_deviation_stable`, defaults, threshold 0.10), computed in the
  analysis on the same sample and formula. Both deviations are recorded. `phase18.score_task` also computes the
  report without its guards; it is recorded and not tabulated.
- The errors, per estimator and run, as in Phase 18: in the sample; on the fresh sample; of the derivative with
  respect to log x (200 points between the 5th and 95th percentiles); over the central 80% of x.
- NEW, the elasticity. At each of the three sample quartiles of x (25%, 50%, 75%) the elasticity d log f / d log x
  is computed by `symiv.elasticity.elasticity`: the central difference of log f in log x with step 0.01, the same
  for the law and for every estimate. A point is SKIPPED FOR THE LAW, for every estimator, when the law is not
  positive at x e^-0.01, x or x e^0.01, or when f0(x) <= 0.1 sd(f0) (sd over the sample): the elasticity diverges at
  a zero of the law. Where the law's elasticity is defined, an estimate is SKIPPED when it is not finite or not
  positive at one of the three points (no floor on its level). The error is |e_hat - e_0|, in units of elasticity.
  It is tabulated at the median and at the three points pooled, for p3, the other sets, the hybrids and every
  baseline, with the two counts of skips. A paired comparison uses the points at which both estimates are defined.
  There is no expectation on it.
- What else is recorded: per candidate set what `phase18.score_task` records; the smallest error among the
  candidates of a set; the domain flags of `phase18.domain_flags`; failures (a search that fails, a set, baseline,
  check or formula that raises, an estimate that is not finite), counted and tabulated; wall times.
- Not computed: the verdict over the whole accepted set, the Jacobian diagnostics, the stability measure across
  single searches, and the bootstrap intervals over laws of Phase 18's report.
- The report (`--part report`) and the scoring of the expectations (`--part expectations`) are the functions
  `report` and `score` below.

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
from collections import deque  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase18 as P  # noqa: E402  (registers the laws of Phase 18 under their names; nothing of it is changed on disk)
from phase4 import default_criterion  # noqa: E402
from phase12 import ID_KEYS, read  # noqa: E402
from phase14 import sign_test  # noqa: E402

from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.elasticity import STEP, elasticity  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.reduced_form_stable import control_function_deviation_stable  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase24"
SEED0, SEEDS = 700, 12
TRIAL_SEED0 = 1_990_000
THRESHOLD = P.THRESHOLD
CELLS = {k: P.CELLS[k] for k in ("strong", "D9", "het")}
PLAIN = P.PLAIN
SETS = ("c1", "p3", "b", "s3only", "o")  # the order of scoring; c1 first, as in Phase 18
BASELINES = ("sieve", "pen", "kiv_tuned", "rkhs", "cf")
HYBRIDS = {"h_pen": ("pen", "amended"), "h_cf": ("cf", "amended"), "h_pen_st": ("pen", "amended_stable"), "h_cf_st": ("cf", "amended_stable")}
FIELDS = P.FIELDS
QUARTILES = (0.25, 0.50, 0.75)
LEVEL_FLOOR = 0.1  # the law's elasticity is skipped where f0(x) <= LEVEL_FLOOR * sd(f0)
TIE = 1e-9
N_DESIGN = 32 * len(CELLS) * SEEDS
LABEL = {"p3": "p3: three searches + templates (final)", "c1": "c1: one search + templates", "b": "b: templates alone",
         "s3only": "s3only: three searches, no templates", "o": "o: p3 + the true form", "sr": "sr: PySR's pick, squared error",
         "sieve": "cross-validated sieve", "pen": "penalized sieve", "kiv_tuned": "kernel IV, tuned", "rkhs": "RKHS minimax",
         "cf": "control-function spline (assumes the condition)", "h_pen": "h_pen: p3 if amended positive (coded), else penalized sieve",
         "h_cf": "h_cf: p3 if amended positive (coded), else CF spline", "h_pen_st": "h_pen_st: the same with the stable check",
         "h_cf_st": "h_cf_st: the same with the stable check"}


def files(trial: bool) -> tuple[Path, Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "runs.jsonl", d / "arms.jsonl", d / "analysis.jsonl"


# ------------------------------------------------------------------ the design


def sample_seed(i: int, law: str, cell: str) -> int:
    return derived_seed("phase24/sample", i, law, cell)


def fresh_seed(i: int, law: str, cell: str) -> int:
    return derived_seed("phase24/fresh", i, law, cell)


def search_seed(i: int, law: str, cell: str, name: str) -> int:
    return derived_seed("phase24/search", i, law, cell, name)


def unit(l: dict, setting: str, i: int) -> dict:
    design, params, n = CELLS[setting]
    name = P.law_key(l)
    return dict(grid=l["group"], design=design, law=name, n=n, seed=sample_seed(i, name, setting), setting=setting, params=dict(params),
                ops="default", searches=list(PLAIN), seed_index=i, fresh_seed=fresh_seed(i, name, setting),
                search_seeds={g: search_seed(i, name, setting, g) for g in PLAIN})


def units(trial: bool = False):
    """Seed indices are the outer loop, so an interrupted job leaves the laws and the cells balanced. The trial is
    three samples on seed indices that the design does not use: a random law in strong, an `xwave` law in het and a
    `wave` law in D9."""
    ls = P.laws()
    if trial:
        pick = lambda fam: next(l for l in ls if l["family"] == fam)  # noqa: E731
        yield unit(pick("random"), "strong", TRIAL_SEED0)
        yield unit(pick("xwave"), "het", TRIAL_SEED0 + 1)
        yield unit(pick("wave"), "D9", TRIAL_SEED0 + 2)
        return
    for i in range(SEED0, SEED0 + SEEDS):
        for l in ls:
            for setting in CELLS:
                yield unit(l, setting, i)


key = P.key  # (setting, law, n, seed), with the derived seed


def count(trial: bool) -> None:
    us = list(units(trial))
    print(f"{len(us)} samples: {len({u['law'] for u in us})} laws x {len({u['setting'] for u in us})} cells x {len({u['seed_index'] for u in us})} seed indices")
    print("by class:", {g: sum(u["grid"] == g for u in us) for g in ("out", "in")}, " by cell:", {c: sum(u["setting"] == c for u in us) for c in CELLS})
    print("searches:", sum(len(u["searches"]) for u in us), " candidate sets scored:", sum(4 + (u["grid"] == "in") for u in us))
    seeds = [u["seed"] for u in us] + [u["fresh_seed"] for u in us] + [s for u in us for s in u["search_seeds"].values()]
    print(f"derived seeds: {len(seeds)}, distinct: {all_distinct(seeds)}, range {min(seeds)} to {max(seeds)}")


# ------------------------------------------------------------------ the check of the draws


def check_draws(trial: bool) -> None:
    """Draws every sample and every fresh sample of the design and verifies that the derived seeds are distinct and
    that no two samples share an array. Raises if a check fails; writes phase24/draws_check.md."""
    us = list(units(trial))
    lines = [f"# Phase 24: the draws of the {'trial' if trial else 'design'}\n",
             "Written by `experiments/phase24.py --part check`. No search and no estimate: the samples are drawn and compared.\n"]
    sample_seeds, fresh_seeds = [u["seed"] for u in us], [u["fresh_seed"] for u in us]
    s_seeds = [s for u in us for s in u["search_seeds"].values()]
    ok_seeds = all_distinct(sample_seeds + fresh_seeds + s_seeds)
    lines.append(f"- Derived seeds: {len(sample_seeds)} of samples, {len(fresh_seeds)} of fresh samples, {len(s_seeds)} of searches; "
                 f"all {len(sample_seeds) + len(fresh_seeds) + len(s_seeds)} distinct: **{ok_seeds}**. Smallest {min(sample_seeds + fresh_seeds + s_seeds)} "
                 "(every seed of an earlier experiment is below 2,000,000).")
    h = lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    sig: dict[str, list[str]] = {k: [] for k in ("X", "Z", "v", "u", "xz")}
    Zs, Us = [], []
    for u in us:
        for seed in (u["seed"], u["fresh_seed"]):
            s = simulate(u["design"], u["law"], n=u["n"], seed=seed, **u["params"])
            sig["X"].append(h(s.X))
            sig["Z"].append(h(s.Z))
            sig["v"].append(h(s.hidden["v"]))
            sig["u"].append(h(s.hidden["u"]))
            sig["xz"].append(h(np.column_stack([s.X, s.Z])))
            if seed == u["seed"]:
                Zs.append(s.Z[:, 0])
                Us.append(s.hidden["u"])
    n_arr = 2 * len(us)
    ok_arrays = True
    for k, lab in (("xz", "(x, z) pair"), ("X", "regressor x"), ("Z", "instrument z"), ("v", "first-stage shock v"), ("u", "structural error u")):
        d = len(set(sig[k]))
        ok_arrays &= d == n_arr
        lines.append(f"- {lab}: {d} distinct arrays among {n_arr} samples ({len(us)} samples and their fresh samples): **{d == n_arr}**.")
    # distinct arrays could still be shifted or partly shared copies of one stream: their correlations would show it
    cz, cu = np.corrcoef(np.array(Zs)), np.corrcoef(np.array(Us))
    off = ~np.eye(len(us), dtype=bool)
    mz, mu = (float(np.abs(c[off]).max()) if len(us) > 1 else 0.0 for c in (cz, cu))
    n = us[0]["n"]
    bound = 6.0 / np.sqrt(n)  # six standard errors of a correlation of independent arrays; with 663,000 pairs the largest is near 5.2 / sqrt(n)
    ok_corr = mz < bound and mu < bound
    lines.append(f"- Largest absolute correlation between the instruments of two samples: {mz:.3f}; between their structural errors: {mu:.3f} "
                 f"({len(us) * (len(us) - 1) // 2} pairs; samples that shared their draws would give 1; the bound of the check is 6/sqrt(n) = {bound:.3f}): **{ok_corr}**.")
    by_index: dict[int, int] = {}
    for u in us:
        by_index[u["seed_index"]] = by_index.get(u["seed_index"], 0) + 1
    lines.append(f"- Samples per seed index: {sorted(set(by_index.values()))}; seed indices {min(by_index)} to {max(by_index)} ({len(by_index)}).")
    ref = simulate("D1", "log", n=n, seed=us[0]["seed_index"])
    lines.append(f"- For comparison, `simulate` with the seed index itself gives the same instrument for two laws: "
                 f"{bool(np.array_equal(ref.Z, simulate('D1', 'power', n=n, seed=us[0]['seed_index']).Z))} (the defect that this design removes).")
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    (d / "draws_check.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if not (ok_seeds and ok_arrays and ok_corr):
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")
    print("check passed")


# ------------------------------------------------------------------ the searches and the scoring


def search_task(job: dict) -> dict:
    """`phase18.search_task` (the squared-error search of `phase4.run`) with the derived `random_state`."""
    import phase4

    u, g = job["unit"], job["search"]
    saved = phase4.SEARCH
    phase4.SEARCH = dict(saved, random_state=u["search_seeds"][g])
    try:
        out = P.search_task(job)
    finally:
        phase4.SEARCH = saved
    out.update(seed_index=u["seed_index"], search_seed=u["search_seeds"][g])
    return out


def score_task(rec: dict) -> dict:
    """`phase18.score_task` on the candidate sets of this design."""
    saved = P.SETS
    P.SETS = SETS
    try:
        out = P.score_task(rec)
    finally:
        P.SETS = saved
    out.update(seed_index=rec["seed_index"], fresh_seed=rec["fresh_seed"], search_seeds=rec["search_seeds"])
    return out


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    """The loop of `phase18.run_all`: a sample is scored when s1, s2 and s3 have a front; a failed search is searched
    again when the job is run again."""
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
        return [g for g in u["searches"] if g not in d or "front" not in d[g]]

    def score_rec(u):
        d = have[key(u)]
        return {k: u[k] for k in ID_KEYS} | dict(fronts={g: d[g]["front"] for g in u["searches"]}, search_secs={g: d[g]["secs"] for g in u["searches"]},
                                                 search_errors=[], seed_index=u["seed_index"], fresh_seed=u["fresh_seed"], search_seeds=u["search_seeds"])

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
                tag = f"{out['setting']:6s} {out['law']:14s} index={out['seed_index']}"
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
                            print(f"        {tag} not scored: a search failed", flush=True)
                        else:
                            to_score.append(score_rec(jobs[k]))
                else:
                    fa.write(json.dumps(out) + "\n")
                    fa.flush()
                    n_done += 1
                    if "error" in out:
                        msg = "ERROR " + out["error"].strip().splitlines()[-1]
                    else:
                        p3 = out["sets"].get("p3", {})
                        msg = f"p3 {p3.get('verdict', 'missing'):17s} err {p3.get('rel_error', float('nan')):.3f}  scoring {out['secs']:.0f}s" + (
                            f"  SET ERRORS {sorted(out['set_errors'])}" if out["set_errors"] else "")
                    print(f"[{n_done}/{len(jobs)}] {tag} {msg}  {time.time() - t0:6.0f}s elapsed", flush=True)
    P.finish(pool, "run done")


# ------------------------------------------------------------------ the analysis


def analyse_task(r: dict) -> dict:
    """One sample: the errors of Phase 18's analysis (same formulas), the elasticity, the baselines, and the stable
    check beside the coded one."""
    warnings.filterwarnings("ignore")
    ids = {k: r[k] for k in ID_KEYS} | dict(seed_index=r["seed_index"])
    try:
        t0 = time.time()
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        fresh = simulate(r["design"], r["law"], n=r["n"], seed=r["fresh_seed"], **r["params"])
        X, y = s.X, s.y
        crit = default_criterion(s)
        f0, f0f = s.law(X), fresh.law(fresh.X)
        sd = f0.std()
        tg = np.linspace(*np.log(np.quantile(X[:, 0], (0.05, 0.95))), 200)
        G = np.exp(tg)[:, None]
        d0 = np.gradient(s.law(G), tg)
        q10, q90 = np.quantile(X[:, 0], (0.10, 0.90))
        mid = (X[:, 0] >= q10) & (X[:, 0] <= q90)
        xq = np.quantile(X[:, 0], QUARTILES)
        e0 = elasticity(s.law, xq, floor=LEVEL_FLOOR * sd)

        def opt(v):
            return [float(a) if np.isfinite(a) else None for a in v]

        def rms(v, ref, scale):
            return float(np.sqrt(np.mean((v - ref) ** 2)) / scale) if np.all(np.isfinite(v)) else float("inf")

        def errors(g):
            v, vg = g(X), g(G)
            return dict(error=rms(v, f0, sd), fresh=rms(g(fresh.X), f0f, f0f.std()), central=rms(v[mid], f0[mid], sd),
                        deriv=rms(np.gradient(vg, tg), d0, np.sqrt(np.mean(d0**2))) if np.all(np.isfinite(vg)) else float("inf"),
                        elast=opt(elasticity(g, xq)))

        est, sets, times, fail = {}, {}, {}, dict(baseline_errors={}, estimator_errors={}, check_errors={})
        formulas = {name: st["expr"] for name, st in r["sets"].items()}
        counts = {name: (st["p"], st["nodes"]) for name, st in r["sets"].items()}
        if "s1" in r["searches"]:
            formulas["sr"] = r["searches"]["s1"]["pick"]
        funcs = {}
        for name, expr in formulas.items():
            try:
                funcs[name] = parametrize(expr, 1)
                p, nodes = counts.get(name) or (funcs[name].n_constants, n_nodes(expr))
                est[name] = errors(funcs[name]) | dict(p=p, nodes=nodes, domain=P.domain_flags(expr, X))
            except Exception:
                fail["estimator_errors"][name] = traceback.format_exc().strip().splitlines()[-1]
        fits, absent = P.baseline_fits()
        for name in BASELINES:
            if name not in fits:
                continue
            t = time.time()
            try:
                est[name] = errors(fits[name](X, y, s.Z, crit, r["seed"]))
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

        keep = ("verdict", "verdict_u", "n_in_set", "max_distance", "S_selected", "critical", "n_candidates", "coverage", "coverage_exact",
                "recovered", "exact", "origin", "sources", "at_bound", "expr", "truth_in_set")
        t = time.time()
        for name, st in r["sets"].items():
            sets[name] = {k: st[k] for k in keep if k in st} | dict(dev=st["check"]["dev"], check_p=st["check"]["p"], oracle=oracle(st["members"]))
            try:
                stable = control_function_deviation_stable(funcs[name], X, y, s.Z)
                sets[name].update(dev_stable=float(stable["dev"]), stable_p=float(stable["p"]))
            except Exception:
                sets[name].update(dev_stable=None, stable_p=None)
                fail["check_errors"][name] = traceback.format_exc().strip().splitlines()[-1]
        times["stable_check"] = time.time() - t

        fam = next(l for l in P.laws() if P.law_key(l) == r["law"])
        return ids | dict(family=fam["family"], lam=fam.get("lam"), fresh_seed=r["fresh_seed"], est=est, sets=sets,
                          elast=dict(x=[float(a) for a in xq], f0=[float(a) for a in s.law(xq[:, None])], sd=float(sd), e0=opt(e0)),
                          first_stage_F=r["sets"]["c1"]["first_stage_F"] if "c1" in r["sets"] else None,
                          absent_baselines=[b for b in BASELINES if b not in fits], times=times, failures=fail,
                          secs=time.time() - t0, secs_search=sum(v["secs"] for v in r["searches"].values()), secs_scoring=r["secs"])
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
    P.finish(pool, "analysis done")


# ------------------------------------------------------------------ what the report and the scoring share


def positive(r: dict, name: str, rule: str):
    """rule: `report` (the guarded report alone), `amended` (and the check as coded), `amended_stable` (and the
    stable check). None if the set has no record."""
    st = r["sets"].get(name)
    if st is None:
        return None
    if st["verdict"] != "identified":
        return False
    if rule == "report":
        return True
    dev = st["dev"] if rule == "amended" else st.get("dev_stable")
    return bool(dev is not None and dev <= THRESHOLD)


def resolve(r: dict, name: str):
    """The estimator behind a name: a hybrid is p3 or its fallback."""
    if name in HYBRIDS:
        other, rule = HYBRIDS[name]
        pos = positive(r, "p3", rule)
        if pos is None:
            return None
        name = "p3" if pos else other
    return name if name in r["est"] else None


def val(r: dict, name: str, field: str = "error"):
    n_ = resolve(r, name)
    return None if n_ is None else r["est"][n_][field]


def having(rs, *names, field="error"):
    return [r for r in rs if all(val(r, n, field) is not None for n in names)]


def closer(r, a, b, field="error") -> bool:
    return val(r, a, field) < val(r, b, field) - TIE


def elast_err(r: dict, name: str, j: int):
    """|e_hat - e_0| at quartile j; `law` if the point is skipped for the law, `est` if for the estimate, None if
    the estimator has no record."""
    n_ = resolve(r, name)
    if n_ is None or "elast" not in r["est"][n_] or "elast" not in r:
        return None
    e0 = r["elast"]["e0"][j]
    if e0 is None:
        return "law"
    e = r["est"][n_]["elast"][j]
    return "est" if e is None else abs(e - e0)


def pct(k, n):
    return f"{k}/{n} ({100 * k / n:.1f}%)" if n else "0/0 (–)"


def load(trial: bool) -> list[dict]:
    return list({key(r): r for r in read(files(trial)[2]) if "exception" not in r}.values())


# ------------------------------------------------------------------ the expectations


def score(rows: list[dict]) -> dict:
    """R1 to R7 as functions of the analysis records. Returns name -> dict(parts=[(statement, bool)], lines=[text],
    met=bool or None); `met` is the conjunction of the parts (None for R7, which has none). Written before the run."""
    o = [r for r in rows if r["grid"] == "out"]
    i_ = [r for r in rows if r["grid"] == "in"]
    rnd = [r for r in i_ if r["family"] == "random"]
    med = lambda rs, name, field="error": statistics.median(val(r, name, field) for r in rs) if rs else float("nan")  # noqa: E731
    share_ge = lambda k, n, t: n > 0 and 100 * k >= t * n  # noqa: E731
    share_le = lambda k, n, t: n > 0 and 100 * k <= t * n  # noqa: E731
    share_lt = lambda k, n, t: n > 0 and 100 * k < t * n  # noqa: E731
    out: dict[str, dict] = {}

    # R1
    g = having(o, "p3", "b")
    per: dict[str, list[int]] = {}
    for r in g:
        a = per.setdefault(r["law"], [0, 0, 0])
        a[0] += closer(r, "p3", "b")
        a[1] += closer(r, "b", "p3")
        a[2] += 1
    n_laws = sum(a[0] > a[1] for a in per.values())
    m_p3, m_b = med(g, "p3"), med(g, "b")
    out["R1"] = dict(parts=[("p3 closer than b in more runs than farther in at least 14 of the 20 laws outside", n_laws >= 14),
                            ("median error of p3 below that of b over the runs outside", bool(m_p3 < m_b))],
                     lines=[f"laws with p3 closer in more runs than farther: {n_laws} of {len(per)} (threshold 14)",
                            f"median error over {len(g)} runs: p3 {m_p3:.4f}, b {m_b:.4f}",
                            f"runs: p3 closer {pct(sum(a[0] for a in per.values()), len(g))}, b closer {pct(sum(a[1] for a in per.values()), len(g))}"],
                     table=[("Law", "Runs", "p3 closer", "b closer", "Ties", "Counts")] + [
                         (law, a[2], a[0], a[1], a[2] - a[0] - a[1], "yes" if a[0] > a[1] else "no") for law, a in per.items()])

    # R2
    g = having(o, "p3")
    pos = [r for r in g if positive(r, "p3", "amended")]
    k = sum(val(r, "p3") <= 0.2 for r in pos)
    gp = having(o, "p3", "pen")
    kp = sum(closer(r, "pen", "p3") for r in gp)
    pos_s = [r for r in g if positive(r, "p3", "amended_stable")]
    out["R2"] = dict(parts=[("share of amended positive verdicts (coded check) within 0.2 between 65% and 85%", share_ge(k, len(pos), 65) and share_le(k, len(pos), 85)),
                            ("penalized sieve closer than p3 in at least 60% of the runs outside", share_ge(kp, len(gp), 60))],
                     lines=[f"amended positive (coded check): {pct(len(pos), len(g))}; of which within 0.2: {pct(k, len(pos))} (expected 65% to 85%)",
                            f"penalized sieve closer than p3: {pct(kp, len(gp))} (threshold 60%)",
                            f"not part of the expectation, with the stable check: positive {pct(len(pos_s), len(g))}; of which within 0.2: "
                            f"{pct(sum(val(r, 'p3') <= 0.2 for r in pos_s), len(pos_s))}"])

    # R3
    g = having(o, "h_pen", "pen")
    m_h, m_pen = med(g, "h_pen"), med(g, "pen")
    gs = having(o, "h_pen_st", "pen")
    out["R3"] = dict(parts=[("median error of h_pen not below that of the penalized sieve, outside", bool(m_h >= m_pen))],
                     lines=[f"median error over {len(g)} runs: h_pen {m_h:.4f}, penalized sieve {m_pen:.4f}",
                            f"h_pen is the formula of p3 in {sum(bool(positive(r, 'p3', 'amended')) for r in g)} runs",
                            f"not part of the expectation, with the stable check: h_pen_st {med(gs, 'h_pen_st'):.4f}, penalized sieve {med(gs, 'pen'):.4f} ({len(gs)} runs)"])

    # R4
    g = having(i_, "p3", "pen")
    k = sum(closer(r, "p3", "pen") for r in g)
    g3 = having(i_, "p3")
    pos = [r for r in g3 if positive(r, "p3", "amended")]
    kw = sum(val(r, "p3") <= 0.2 for r in pos)
    pos_s = [r for r in g3 if positive(r, "p3", "amended_stable")]
    out["R4"] = dict(parts=[("p3 closer than the penalized sieve in at least 70% of the runs inside", share_ge(k, len(g), 70)),
                            ("at least 95% of the amended positive verdicts (coded check) within 0.2, inside", share_ge(kw, len(pos), 95))],
                     lines=[f"p3 closer than the penalized sieve: {pct(k, len(g))} (threshold 70%)",
                            f"amended positive (coded check): {pct(len(pos), len(g3))}; of which within 0.2: {pct(kw, len(pos))} (threshold 95%)",
                            f"not part of the expectation, with the stable check: positive {pct(len(pos_s), len(g3))}; of which within 0.2: "
                            f"{pct(sum(val(r, 'p3') <= 0.2 for r in pos_s), len(pos_s))}"])

    # R5
    g = having(i_, "p3", "pen", field="deriv")
    m_p3, m_pen = med(g, "p3", "deriv"), med(g, "pen", "deriv")
    k = sum(closer(r, "p3", "pen", "deriv") for r in g)
    out["R5"] = dict(parts=[("median derivative error of p3 below half that of the penalized sieve, inside", bool(m_p3 < 0.5 * m_pen)),
                            ("derivative error of p3 the smaller in at least 65% of the runs inside", share_ge(k, len(g), 65))],
                     lines=[f"median derivative error over {len(g)} runs: p3 {m_p3:.4f}, penalized sieve {m_pen:.4f} (ratio {m_p3 / m_pen if m_pen else float('nan'):.3f}, threshold 0.5)",
                            f"derivative error of p3 the smaller: {pct(k, len(g))} (threshold 65%)"])

    # R6
    g = [r for r in rnd if "p3" in r["sets"]]
    go = [r for r in rnd if "o" in r["sets"]]
    k_sel, k_cov, k_o = sum(r["sets"]["p3"]["exact"] for r in g), sum(r["sets"]["p3"]["coverage_exact"] for r in g), sum(r["sets"]["o"]["exact"] for r in go)
    out["R6"] = dict(parts=[("true form selected by p3 in fewer than 30% of the runs on the random laws", share_lt(k_sel, len(g), 30)),
                            ("true form among the candidates of p3 in fewer than 45%", share_lt(k_cov, len(g), 45)),
                            ("with the true form inserted (o), selected in between 40% and 65%", share_ge(k_o, len(go), 40) and share_le(k_o, len(go), 65))],
                     lines=[f"true form selected by p3: {pct(k_sel, len(g))} (threshold below 30%)", f"true form among the candidates of p3: {pct(k_cov, len(g))} (threshold below 45%)",
                            f"true form selected from o: {pct(k_o, len(go))} (expected 40% to 65%)"])

    # R7
    g = having(o, "p3")
    by: dict[int, list[int]] = {}
    for r in g:
        a = by.setdefault(r["seed_index"], [0, 0])
        a[0] += val(r, "p3") <= 0.2
        a[1] += 1
    shares = [a[0] / a[1] for _, a in sorted(by.items())]
    sd = statistics.stdev(shares) if len(shares) > 1 else float("nan")
    out["R7"] = dict(parts=[], lines=[f"per-seed share of runs of p3 within 0.2 outside the class: " + ", ".join(f"{i}: {a[0]}/{a[1]}" for i, a in sorted(by.items())),
                                      f"standard deviation across {len(shares)} seed indices: {100 * sd:.1f} points; pooled share {pct(sum(a[0] for a in by.values()), len(g))}",
                                      f"binomial standard deviation of a share of {statistics.mean(a[1] for a in by.values()) if by else 0:.0f} independent runs at the pooled share: "
                                      f"{100 * np.sqrt(np.mean(shares) * (1 - np.mean(shares)) / statistics.mean(a[1] for a in by.values())) if by else float('nan'):.1f} points "
                                      "(runs on one law are not exchangeable with runs on another, so this is a reference and not a test)"])
    for e in out.values():
        e["met"] = all(ok for _, ok in e["parts"]) if e["parts"] else None
    return out


def spec_text() -> dict[str, str]:
    """The expectations as written in the docstring, by name."""
    text, out, cur = __doc__.split("EXPECTATIONS", 1)[1].split("Known in advance", 1)[0], {}, None
    for line in text.splitlines():
        if line[:2] in ("R1", "R2", "R3", "R4", "R5", "R6", "R7") and line[2:4] == "  ":
            cur = line[:2]
            out[cur] = line[4:].strip()
        elif cur and line.startswith("    "):
            out[cur] += " " + line.strip()
        elif not line.strip():
            cur = None
    return out


def expectations_md(rows: list[dict], source: str, n_design: int | None) -> str:
    sc, spec = score(rows), spec_text()
    w_: list[str] = []
    w = w_.append
    w("# Phase 24: the expectations of the specification, evaluated on the records\n")
    w(f"Written by `experiments/phase24.py` from {source}. Each expectation is the boolean function `score` of that file, written before the run; "
      "the text of each is quoted from its docstring. \"Closer\" is an error smaller by more than 1e-9; \"within 0.2\" is error <= 0.2; shares are "
      "compared as integers.\n")
    if n_design is not None:
        w(f"{len(rows)} samples analysed of {n_design}." + ("" if len(rows) == n_design else " **THE RECORDS ARE INCOMPLETE: the results below are provisional.**") + "\n")
    w("| | Result | Parts |")
    w("|---|---|---|")
    for name, e in sc.items():
        res = "reported, no expectation" if e["met"] is None else ("**MET**" if e["met"] else "**NOT MET**")
        w(f"| {name} | {res} | " + "; ".join(f"{t}: {'holds' if ok else 'fails'}" for t, ok in e["parts"]) + " |")
    met = [e["met"] for e in sc.values() if e["met"] is not None]
    w(f"\nMet: {sum(met)} of {len(met)}.\n")
    for name, e in sc.items():
        w(f"## {name}\n")
        w(f"> {spec.get(name, '')}\n")
        for line in e["lines"]:
            w(f"- {line}")
        w("")
        if e.get("table"):
            head, *body = e["table"]
            w("| " + " | ".join(head) + " |")
            w("|" + "---|" * len(head))
            for row in body:
                w("| " + " | ".join(str(c) for c in row) + " |")
            w("")
        for t, ok in e["parts"]:
            w(f"- {t}: **{'holds' if ok else 'fails'}**.")
        if e["parts"]:
            w(f"\n**{name}: {'MET' if e['met'] else 'NOT MET'}**.\n")
    return "\n".join(w_) + "\n"


def write_expectations(trial: bool) -> None:
    rows = load(trial)
    path = (OUT_DIR / "trial" if trial else OUT_DIR) / "expectations.md"
    text = expectations_md(rows, "`experiments/phase24/" + ("trial/" if trial else "") + "analysis.jsonl`", len(list(units(trial))))
    if trial:
        text = text.replace("\n", "\nTHIS IS A TRIAL on seed indices outside the design. Its numbers test the code and are not results.\n", 1)
    path.write_text(text, encoding="utf-8")
    print(f"written to {path}")
    for name, e in score(rows).items():
        print(name, "no expectation" if e["met"] is None else ("MET" if e["met"] else "NOT MET"))


def known() -> None:
    """The scoring applied to the records of Phase 18 (its three cells at n = 2,000, then its four): the numbers
    quoted in the docstring as known in advance. Reads nothing of Phase 24."""
    rows = [r for r in read(P.OUT_DIR / "analysis.jsonl") if "exception" not in r]
    stable = {tuple(r["key"]): r for r in read(P.OUT_DIR / "stable_check.jsonl") if "exception" not in r}
    for r in rows:
        r["seed_index"] = r["seed"]
        for name, st in r["sets"].items():
            rec = stable.get(key(r), {}).get("sets", {}).get(name)
            st["dev_stable"] = rec["stable"]["dev"] if rec else None
    for lab, rs in (("the three cells at n = 2,000", [r for r in rows if r["setting"] in CELLS]), ("the four cells", rows)):
        print(f"=== Phase 18, {lab}: {len(rs)} samples")
        for name, e in score(rs).items():
            print(name, "no expectation" if e["met"] is None else ("MET" if e["met"] else "NOT MET"))
            for line in e["lines"]:
                print("   ", line)


# ------------------------------------------------------------------ the report


def report(trial: bool) -> None:
    RUNS, ARMS, _ = files(trial)
    searches, arms_all, an_all = read(RUNS), read(ARMS), read(files(trial)[2])
    arms = {key(r): r for r in arms_all if "error" not in r}
    rows = load(trial)
    out: list[str] = []
    w = out.append
    n_design = len(list(units(trial)))
    law_names = [P.law_key(l) for l in P.laws()]

    def q(v, p):
        v = sorted(v)
        return v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")

    def f3(x):
        return "–" if x is None or (isinstance(x, float) and np.isnan(x)) else ("inf" if np.isinf(x) else f"{x:.3f}")

    def med(v):
        v = list(v)
        return f3(statistics.median(v)) if v else "–"

    def p0(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    o = [r for r in rows if r["grid"] == "out"]
    i_ = [r for r in rows if r["grid"] == "in"]
    classes = [("outside the class", o), ("inside the class", i_)]
    cells = lambda rs: [(f"cell {c}", [r for r in rs if r["setting"] == c]) for c in CELLS]  # noqa: E731
    fams = [(f"family {f_}", [r for r in rows if r["family"] == f_]) for f_ in P.FAMILIES_OUT + P.FAMILIES_IN]
    groups = [(n_, g) for n_, g in classes + [(f"{cn}, {gn}", g) for cn, rs in classes for gn, g in cells(rs)] + fams if g]
    class_cells = [(n_, g) for n_, g in classes + [(f"{cn}, {gn}", g) for cn, rs in classes for gn, g in cells(rs)] if g]
    set_names = ("p3", "c1", "b", "s3only", "o", "sr")
    hyb = tuple(HYBRIDS)
    everything = set_names + hyb + BASELINES

    def levels(gs, names):
        w("| Runs | Estimator | N | " + " | ".join(f"Median, {lab} | 90th pct" for _, lab in FIELDS) + " | Within 0.1 | Within 0.2 | Median nodes | constants |")
        w("|---|---|---|" + "---|---|" * len(FIELDS) + "---|---|---|---|")
        for gname, g in gs:
            for n_ in names:
                gb = having(g, n_)
                if not gb:
                    continue
                cols = " | ".join(f"{med(val(r, n_, f_) for r in gb)} | {f3(q([val(r, n_, f_) for r in gb], .9))}" for f_, _ in FIELDS)
                size = [r["est"][n_] for r in gb if n_ in r["est"] and "nodes" in r["est"][n_]]
                w(f"| {gname} | {LABEL[n_]} | {len(gb)} | {cols} | {p0(sum(val(r, n_) <= .1 for r in gb), len(gb))} | {p0(sum(val(r, n_) <= .2 for r in gb), len(gb))} | "
                  f"{statistics.median(e['nodes'] for e in size) if size else '–'} | {statistics.median(e['p'] for e in size) if size else '–'} |")
        w("")

    def paired(gs, main, others, field="error"):
        w(f"| Runs | Other | N | {main} closer | Sign test over runs, p | Other closer | Equal | Laws with {main} closer in more runs than farther | "
          f"Median: {main} | other | 90th percentile: {main} | other |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for gname, g in gs:
            for b in others:
                gb = having(g, main, b, field=field)
                if b == main or not gb:
                    continue
                k, k2 = sum(closer(r, main, b, field) for r in gb), sum(closer(r, b, main, field) for r in gb)
                law_: dict[str, list[int]] = {}
                for r in gb:
                    a = law_.setdefault(r["law"], [0, 0])
                    a[0] += closer(r, main, b, field)
                    a[1] += closer(r, b, main, field)
                w(f"| {gname} | {LABEL[b]} | {len(gb)} | {p0(k, len(gb))} | {sign_test(k, k + k2):.3g} | {p0(k2, len(gb))} | {len(gb) - k - k2} | "
                  f"{sum(a[0] > a[1] for a in law_.values())} of {len(law_)} | {med(val(r, main, field) for r in gb)} | {med(val(r, b, field) for r in gb)} | "
                  f"{f3(q([val(r, main, field) for r in gb], .9))} | {f3(q([val(r, b, field) for r in gb], .9))} |")
        w("")

    w("# Phase 24: a replication of the sixth evaluation with independent draws and twelve seed indices\n")
    w(f"{len(rows)} samples analysed of {n_design} in the {'trial' if trial else 'design'}. Written by `experiments/phase24.py --part report`; the specification "
      "is the docstring of that file, and its expectations are evaluated in `expectations.md`. The laws are those of Phase 18; every sample has its own "
      "draws (a seed derived from the seed index, the law and the cell). Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample, the "
      f"derivative or the central 80% of x is named. The amended verdict is positive when the guarded report is concordant and the control-function deviation "
      f"is at most {THRESHOLD}: with the check as coded (the verdict of the procedure) or with the stable check, as named. \"Equal\" counts errors that differ "
      "by less than 1e-9; the sign test leaves them out. No intervals are given.\n")
    if trial:
        w("THIS IS A TRIAL on seed indices outside the design. Its numbers test the code and are not results.\n")
    absent = sorted({b for r in rows for b in r.get("absent_baselines", [])})
    if absent:
        w(f"Baselines not found when the analysis ran, and left out: {', '.join(absent)}.\n")

    w("## 1. Errors of every estimator\n")
    levels(groups, everything)

    w("## 2. The final procedure against each other estimator\n")
    for field, lab in FIELDS:
        w(f"### 2.{[f_ for f_, _ in FIELDS].index(field) + 1} Error, {lab}\n")
        paired(class_cells if field == "error" else classes, "p3", tuple(n_ for n_ in everything if n_ != "p3"), field=field)
    w("### 2.5 The fallback rule against its two parts, error in the sample\n")
    paired(class_cells, "h_pen", ("pen", "p3"))
    paired(class_cells, "h_cf", ("cf", "p3"))

    w("## 3. By law\n")
    w("| Law | Family | N | Median error: p3 | b | penalized sieve | p3 closer than b | b closer | Ties | p3 closer than the penalized sieve | "
      "Amended positive (coded) | of which within 0.2 | Amended positive (stable) | of which within 0.2 |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name in law_names:
        g = having([r for r in rows if r["law"] == name], "p3", "b")
        if not g:
            continue
        gp = having(g, "pen")
        k, k2 = sum(closer(r, "p3", "b") for r in g), sum(closer(r, "b", "p3") for r in g)
        pc_, ps_ = [r for r in g if positive(r, "p3", "amended")], [r for r in g if positive(r, "p3", "amended_stable")]
        w(f"| {name} | {g[0]['family']} | {len(g)} | {med(val(r, 'p3') for r in g)} | {med(val(r, 'b') for r in g)} | {med(val(r, 'pen') for r in gp)} | {k} | {k2} | "
          f"{len(g) - k - k2} | {p0(sum(closer(r, 'p3', 'pen') for r in gp), len(gp))} | {len(pc_)} | {p0(sum(val(r, 'p3') <= .2 for r in pc_), len(pc_))} | "
          f"{len(ps_)} | {p0(sum(val(r, 'p3') <= .2 for r in ps_), len(ps_))} |")
    w("")

    w("## 4. The verdict as a selective prediction\n")
    RULES = (("report", "report alone"), ("amended", "amended, check as coded"), ("amended_stable", "amended, stable check"))
    w("| Runs | Set | Verdict | N | Positive | of which within 0.1 | within 0.2 (pooled over runs) | Laws with a positive verdict | "
      "Mean over those laws of the share within 0.2 | Runs within 0.2 | of which the verdict is withheld |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in groups:
        for name in ("p3", "c1"):
            gb = having([r for r in g if name in r["sets"]], name)
            for rule, rlab in RULES:
                if not gb:
                    continue
                pos = [r for r in gb if positive(r, name, rule)]
                per: dict[str, list] = {}
                for r in pos:
                    per.setdefault(r["law"], []).append(val(r, name) <= .2)
                good = [r for r in gb if val(r, name) <= .2]
                w(f"| {gname} | {name} | {rlab} | {len(gb)} | {p0(len(pos), len(gb))} | {p0(sum(val(r, name) <= .1 for r in pos), len(pos))} | "
                  f"{p0(sum(val(r, name) <= .2 for r in pos), len(pos))} | {len(per)} of {len({r['law'] for r in gb})} | "
                  f"{f'{100 * statistics.mean(sum(v) / len(v) for v in per.values()):.1f}%' if per else '–'} | {len(good)} | "
                  f"{p0(sum(not positive(r, name, rule) for r in good), len(good))} |")
    w("")
    w("The check as coded against the stable check, on the runs with a concordant guarded report:\n")
    w("| Runs | Set | Report concordant | Passed by both | by the coded check only | by the stable check only | by neither | Stable check not computed | "
      "Largest absolute difference of the two deviations (finite ones) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for gname, g in classes:
        for name in SETS:
            conc = [r for r in g if positive(r, name, "report")]
            if not conc:
                continue
            a = [(positive(r, name, "amended"), positive(r, name, "amended_stable")) for r in conc]
            diff = [abs(r["sets"][name]["dev"] - r["sets"][name]["dev_stable"]) for r in g if name in r["sets"] and r["sets"][name].get("dev_stable") is not None
                    and np.isfinite(r["sets"][name]["dev"]) and np.isfinite(r["sets"][name]["dev_stable"])]
            w(f"| {gname} | {name} | {len(conc)} | {sum(x and y_ for x, y_ in a)} | {sum(x and not y_ for x, y_ in a)} | {sum(y_ and not x for x, y_ in a)} | "
              f"{sum(not x and not y_ for x, y_ in a)} | {sum(r['sets'][name].get('dev_stable') is None for r in conc)} | {f3(max(diff)) if diff else '–'} |")
    w("")

    w("## 5. Laws inside the class: the true form\n")
    w("\"True form\" is the test of `symiv.recovery.form_recovered` without the bound on the number of constants; \"with the bound\" adds that the candidate "
      "has no more constants than the law. Set o holds the true form by construction; the textbook laws are on the menu of templates.\n")
    w("| Runs | Set | N | A candidate has the true form | with the bound | The selected formula has the true form | with the bound | Selected within 0.1 | within 0.2 | "
      "Smallest error among the candidates: median |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in [("inside the class", i_)] + [(f"family {f_}", [r for r in i_ if r["family"] == f_]) for f_ in P.FAMILIES_IN] + [
            (f"random laws, {gn}", gg) for gn, gg in cells([r for r in i_ if r["family"] == "random"])]:
        for name in SETS:
            gb = [r for r in g if name in r["sets"] and name in r["est"]]
            if gb:
                st = [r["sets"][name] for r in gb]
                w(f"| {gname} | {name} | {len(gb)} | {p0(sum(s_['coverage_exact'] for s_ in st), len(st))} | {p0(sum(s_['coverage'] for s_ in st), len(st))} | "
                  f"{p0(sum(s_['exact'] for s_ in st), len(st))} | {p0(sum(s_['recovered'] for s_ in st), len(st))} | {p0(sum(val(r, name) <= .1 for r in gb), len(gb))} | "
                  f"{p0(sum(val(r, name) <= .2 for r in gb), len(gb))} | {med(s_['oracle'] for s_ in st)} |")
    w("")
    w("Where the selected formula of p3 comes from:\n")
    w("| Runs | N | Selected from a search and not a template | Selected formula in s1 | s2 | s3 | Median candidates |")
    w("|---|---|---|---|---|---|---|")
    for gname, g in classes:
        st = [r["sets"]["p3"] for r in g if "p3" in r["sets"]]
        if st:
            w(f"| {gname} | {len(st)} | {p0(sum('templates' not in s_['origin'] for s_ in st), len(st))} | " +
              " | ".join(p0(sum(k_ in s_["sources"] for s_ in st), len(st)) for k_ in PLAIN) + f" | {med(s_['n_candidates'] for s_ in st)} |")
    w("")

    w("## 6. The elasticity\n")
    w(f"The elasticity d log f / d log x by a central difference of log f in log x with step {STEP}, at the sample quartiles of x. A point is skipped for the law "
      f"where the law is not positive on the window or f0(x) <= {LEVEL_FLOOR} sd(f0); where the law's elasticity is defined, an estimate is skipped where it is "
      "not finite or not positive on the window. The error is the absolute difference of the two elasticities. A hybrid is the estimate it selects.\n")
    w("| Runs | Point | Runs with a record | Skipped for the law | Law's elasticity defined: N | median of its absolute value |")
    w("|---|---|---|---|---|---|")
    points = [(f"{int(100 * p)}% of x", [j]) for j, p in enumerate(QUARTILES)] + [("three points pooled", list(range(len(QUARTILES))))]
    for gname, g in class_cells:
        ge = [r for r in g if "elast" in r]
        for plab, js in points:
            e0 = [r["elast"]["e0"][j] for r in ge for j in js]
            d = [abs(e) for e in e0 if e is not None]
            w(f"| {gname} | {plab} | {len(ge)} | {p0(len(e0) - len(d), len(e0))} | {len(d)} | {med(d)} |")
    w("")
    w("| Runs | Point | Estimator | Points with the law's elasticity defined | Estimate skipped | N | Median absolute error | 90th pct | Within 0.1 | Within 0.25 |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in classes:
        for plab, js in (points[1], points[3]):
            for name in everything:
                e = [x for x in (elast_err(r, name, j) for r in g for j in js) if x is not None and x != "law"]
                if not e:
                    continue
                d = [x for x in e if x != "est"]
                w(f"| {gname} | {plab} | {LABEL[name]} | {len(e)} | {p0(len(e) - len(d), len(e))} | {len(d)} | {med(d)} | {f3(q(d, .9))} | "
                  f"{p0(sum(x <= .1 for x in d), len(d))} | {p0(sum(x <= .25 for x in d), len(d))} |")
    w("")
    w("p3 against each other estimator, at the points where both elasticities are defined:\n")
    w("| Runs | Point | Other | N | p3 closer | Sign test, p | Other closer | Equal | Median absolute error: p3 | other |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for gname, g in classes:
        for plab, js in (points[1], points[3]):
            for name in everything:
                if name == "p3":
                    continue
                pr = [(a, b) for a, b in ((elast_err(r, "p3", j), elast_err(r, name, j)) for r in g for j in js) if isinstance(a, float) and isinstance(b, float)]
                if pr:
                    k, k2 = sum(a < b - TIE for a, b in pr), sum(b < a - TIE for a, b in pr)
                    w(f"| {gname} | {plab} | {LABEL[name]} | {len(pr)} | {p0(k, len(pr))} | {sign_test(k, k + k2):.3g} | {p0(k2, len(pr))} | {len(pr) - k - k2} | "
                      f"{med(a for a, _ in pr)} | {med(b for _, b in pr)} |")
    w("")

    w("## 7. By seed index\n")
    w("Each seed index has one run per law and cell: 60 outside the class and 36 inside it. The samples of a seed index share nothing.\n")
    idx = sorted({r["seed_index"] for r in rows})
    w("| Seed index | Runs outside | p3 within 0.2 | Median error p3 | b | penalized sieve | h_pen | p3 closer than b | Penalized sieve closer than p3 | "
      "Amended positive (coded) | of which within 0.2 | Runs inside | p3 closer than the penalized sieve | Amended positive (coded) | of which within 0.2 |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for i in idx + ["all"]:
        go = having([r for r in o if i == "all" or r["seed_index"] == i], "p3", "b", "pen")
        gi = having([r for r in i_ if i == "all" or r["seed_index"] == i], "p3", "pen")
        po, pi = [r for r in go if positive(r, "p3", "amended")], [r for r in gi if positive(r, "p3", "amended")]
        w(f"| {i} | {len(go)} | {p0(sum(val(r, 'p3') <= .2 for r in go), len(go))} | {med(val(r, 'p3') for r in go)} | {med(val(r, 'b') for r in go)} | "
          f"{med(val(r, 'pen') for r in go)} | {med(val(r, 'h_pen') for r in go)} | {p0(sum(closer(r, 'p3', 'b') for r in go), len(go))} | "
          f"{p0(sum(closer(r, 'pen', 'p3') for r in go), len(go))} | {len(po)} | {p0(sum(val(r, 'p3') <= .2 for r in po), len(po))} | {len(gi)} | "
          f"{p0(sum(closer(r, 'p3', 'pen') for r in gi), len(gi))} | {len(pi)} | {p0(sum(val(r, 'p3') <= .2 for r in pi), len(pi))} |")
    w("")
    for line in score(rows)["R7"]["lines"]:
        w(f"- {line}")
    w("")

    w("## 8. Failures and wall times\n")
    w("| Failure | Count | Out of |")
    w("|---|---|---|")
    w(f"| Search failed (records with an error; a failed search is repeated) | {sum('error' in r for r in searches)} | {len(searches)} searches |")
    w(f"| Sample whose scoring raised | {sum('error' in r for r in arms_all)} | {len(arms_all)} scoring records |")
    A = list(arms.values())
    tot = lambda k: sum(r["counts"][k] for r in A)  # noqa: E731
    w(f"| Candidate set that raised | {sum(len(r['set_errors']) for r in A)} | {sum(len(r['sets']) + len(r['set_errors']) for r in A)} sets |")
    w(f"| Refit without a finite J | {tot('refit_not_finite')} | {tot('refits')} refits |")
    w(f"| Two-step fit inside the report without a finite J | {tot('report_fit_not_finite')} | {tot('report_fits')} fits |")
    w(f"| S statistic not finite | {tot('S_not_finite')} | {tot('S')} S statistics (guarded and unguarded) |")
    w(f"| Pilot weight rank deficient | {sum(r['weight_rank'] < r['K'] for r in A)} | {len(A)} samples |")
    w(f"| Sample whose analysis raised | {sum('exception' in r for r in an_all)} | {len(an_all)} analysis records |")
    for kind, lab in (("baseline_errors", "Baseline that raised"), ("estimator_errors", "Formula that could not be evaluated"), ("check_errors", "Stable check that raised")):
        names = sorted({n_ for r in rows for n_ in r["failures"][kind]})
        w(f"| {lab} | {sum(len(r['failures'][kind]) for r in rows)}{' (' + ', '.join(names) + ')' if names else ''} | {len(rows)} samples |")
    for name in set_names + BASELINES:
        gb = having(rows, name)
        bad = {f_: sum(np.isinf(val(r, name, f_)) for r in gb) for f_, _ in FIELDS}
        if any(bad.values()):
            w(f"| Estimate not finite, {LABEL[name]}: " + ", ".join(f"{lab} {k}" for (f_, lab), k in zip(FIELDS, bad.values())) + f" | {sum(bad.values())} | {len(gb)} runs |")
    w(f"| Coded check not computable (deviation infinite) | {sum(np.isinf(s_['dev']) for r in rows for s_ in r['sets'].values())} | {sum(len(r['sets']) for r in rows)} sets |")
    w(f"| Stable check infinite | {sum(s_.get('dev_stable') is not None and np.isinf(s_['dev_stable']) for r in rows for s_ in r['sets'].values())} | "
      f"{sum(len(r['sets']) for r in rows)} sets |")
    w("")
    w("Wall times in seconds per sample, as run (the machine ran other jobs; a search is multithreaded, so its wall time is not its processor time).\n")
    w("| Stage | N | Median | 90th percentile | Sum |")
    w("|---|---|---|---|---|")
    stages: dict[str, list] = {}
    for r in A:
        for g_, sv in r["searches"].items():
            stages.setdefault(f"search {g_}", []).append(sv["secs"])
        for name, st in r["sets"].items():
            for k, lab in (("score", "refit and selection"), ("report", "report"), ("report_unguarded", "report, unguarded"), ("check", "check")):
                stages.setdefault(f"{name}: {lab} (the set scored alone)", []).append(st["secs"][k])
        stages.setdefault("scoring of all sets of a sample, as run", []).append(r["secs"])
    for r in rows:
        for k, v in r["times"].items():
            stages.setdefault(f"analysis: {k}", []).append(v)
        stages.setdefault("analysis of a sample, as run", []).append(r["secs"])
        stages.setdefault("ALL: searches + scoring + analysis of a sample (worker-seconds)", []).append(r["secs_search"] + r["secs_scoring"] + r["secs"])
    for stage, v in stages.items():
        w(f"| {stage} | {len(v)} | {statistics.median(v):.1f} | {q(v, .9):.1f} | {sum(v):.0f} |")
    w("")
    w("## 9. The laws and the first stage\n")
    w("| Name | Class | Family | Formula |")
    w("|---|---|---|---|")
    for l in P.laws():
        w(f"| {P.law_key(l)} | {l['group']} | {l['family']} | `{l['expr'] or str(LAWS[l['name']].expr)}` |")
    w("")
    w("| Cell | N | Median first-stage F |")
    w("|---|---|---|")
    for name, g in cells(rows):
        g = [r for r in g if r.get("first_stage_F")]
        if g:
            w(f"| {name} | {len(g)} | {statistics.median(r['first_stage_F'][0] for r in g):.0f} |")
    path = (OUT_DIR / "trial" if trial else OUT_DIR) / "summary.md"
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"{len(out)} lines written to {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["count", "check", "run", "analyse", "report", "expectations", "known"], required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="three samples on seed indices outside the design, written to phase24/trial/ (not used)")
    a = ap.parse_args()
    if a.part == "count":
        count(a.trial)
    elif a.part == "check":
        check_draws(a.trial)
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    elif a.part == "report":
        report(a.trial)
    elif a.part == "expectations":
        write_expectations(a.trial)
    else:
        known()
