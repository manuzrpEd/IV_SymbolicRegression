"""Phase 16: a fourth evaluation, specified before any of its data were drawn. The amended verdict at a second
sample size and with an instrument of intermediate strength.

    python experiments/phase16.py --part count                # prints the design; writes nothing
    python experiments/phase16.py --part run --workers 3      # SEARCH and scoring; resumable -> runs.jsonl, arms.jsonl
    python experiments/phase16.py --part analyse --workers 3  # no search; resumable -> analysis.jsonl
    python experiments/phase16.py --part report               # -> phase16/summary.md

Why. Phase 15 tested the amended verdict (the report concordant AND a control-function deviation of at most 0.10)
at one sample size, n = 2,000, with a strong instrument. It left three questions: whether the rule holds with four
times the sample, whether the cost under a heteroskedastic error (26 of 33 right verdicts withheld) falls with the
sample, and what the amended verdict does with an instrument of intermediate strength.

What is fixed (this file was committed before the first search was run, and nothing below was changed afterwards;
trial runs use seeds of 900 and above, are written to phase16/trial/ and are not used):

- The method, the check and the rule: those of Phase 15, unchanged, threshold 0.10 included
  (`phase14.search_task`, `phase14.score_task`, `symiv.reduced_form.control_function_deviation` with its defaults,
  `phase15.analyse_task`).
- The laws: the sixteen of Phase 15 (`phase15/laws.json`: twelve outside the class, four textbook laws). They are
  not new; the samples are. No law is added or dropped.
- The cells, on seeds 400-405, which no earlier experiment used:
    strong8   D1, n = 8,000
    het8      D1 with het = 0.5, n = 8,000 (the control-function condition fails)
    medium2   D1 with pi = 0.3, n = 2,000 (the intermediate instrument of Phase 14; the condition holds)
    medium8   D1 with pi = 0.3, n = 8,000
  16 laws x 4 cells x 6 seeds = 384 runs (288 on the laws outside the class, 96 on the textbook laws).
- The outcomes, for the laws outside the class and by cell. PRIMARY: among the runs concordant under the amended
  verdict, the share whose selected function is within 0.2 sd of the law, pooled over the four cells, next to the
  same share under the report alone. SECONDARY: the same by cell and for the textbook laws; the cost (runs concordant
  under the report alone and within 0.2 that the amended verdict withholds) by cell; the number of runs in which the
  amended verdict is given, by cell; the method against the cross-validated sieve.
- Expectations written down beforehand.
    (1) Pooled over the four cells, at least 95% of the runs concordant under the amended verdict are within 0.2 sd.
    (2) strong8: the amended verdict keeps at least 80% of the report's concordant runs that are within 0.2
        (Phase 15 at n = 2,000: 38 of 41).
    (3) het8: the cost does not go away with the sample, since the deviation that the failed condition produces is
        not sampling noise: the amended verdict keeps fewer than half of the report's concordant runs within 0.2.
    (4) medium2: the report is seldom concordant (Phase 14: 4 of 110 runs), so the amended verdict is given in
        fewer than 10% of runs. medium8: it is given more often than in medium2. We do not predict its accuracy in
        these two cells beyond (1).
    (5) Textbook laws: the amended verdict keeps at least 90% of the report's concordant runs in strong8 and fewer
        in het8.
- The report (`--part report`) is the function `report` below; its tables are fixed here.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
from collections import deque  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import phase14  # noqa: E402
import phase15  # noqa: E402  (registers the laws of Phase 15 by name, also in the worker processes)
from phase12 import read  # noqa: E402
from phase14 import sign_test  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase16"
SEED0, SEEDS = 400, 6
THRESHOLD = phase15.THRESHOLD
CELLS = {"strong8": ("D1", {}, 8000), "het8": ("D1", {"het": 0.5}, 8000), "medium2": ("D1", {"pi": 0.3}, 2000),
         "medium8": ("D1", {"pi": 0.3}, 8000)}


def files(trial: bool) -> tuple[Path, Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "runs.jsonl", d / "arms.jsonl", d / "analysis.jsonl"


def key(r: dict) -> tuple:
    return (r["grid"], r["setting"], r["law"], r["n"], r["seed"])


def units():
    """Seeds are the outer loop, so an interrupted job leaves the cells balanced."""
    for i in range(SEEDS):
        for l in phase15.laws():
            for setting, (design, params, n) in CELLS.items():
                yield dict(grid=l["group"], design=design, law=l["name"], n=n, seed=SEED0 + i, setting=setting,
                           params=dict(params), ops="default", gens=["plain"])


def search_task(u: dict) -> dict:  # defined here so that a worker process imports this file and, with it, the laws
    return phase14.search_task(u)


def score_task(rec: dict) -> dict:
    return phase14.score_task(rec)


def analyse_task(r: dict) -> dict:
    return phase15.analyse_task(r)


def finish(pool: ProcessPoolExecutor, marker: str) -> None:
    """In Phase 15 a worker did not stop when the pool was closed and the script never returned. Every record is
    on disk when this is called, so the pool is not waited for."""
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {marker}", flush=True)
    for p in list((pool._processes or {}).values()):  # the workers are idle; an idle worker that is left alive keeps
        p.kill()                                      # the log open and a chain of commands waiting
    os._exit(0)


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    RUNS, ARMS, _ = files(trial)
    todo_units = list(units())
    if trial:  # every 47th run of the design, on a seed that the design does not use (900 and above)
        todo_units = [dict(u, seed=u["seed"] + 500) for u in todo_units[::47]]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo_units)} runs {'in the trial' if trial else 'in the design'}", flush=True)
    fronts = {key(r): r for r in read(RUNS) if not r["errors"]}
    scored = {key(r) for r in read(ARMS) if "error" not in r}
    jobs = [u for u in todo_units if key(u) not in scored][:limit]
    to_search = deque(u for u in jobs if key(u) not in fronts)
    to_score = deque(fronts[key(u)] for u in jobs if key(u) in fronts)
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
                tag = f"{out['grid']:3s} {out['setting']:7s} {out['law']:12s} seed={out['seed']}"
                if kind == "search":
                    fs.write(json.dumps(out) + "\n")
                    fs.flush()
                    if out["errors"]:
                        print(f"search  {tag} ERROR {out['errors']['plain'].strip().splitlines()[-1]}", flush=True)
                    else:
                        to_score.append(out)
                else:
                    fa.write(json.dumps(out) + "\n")
                    fa.flush()
                    n_done += 1
                    el = time.time() - t0
                    msg = "ERROR " + out["error"].strip().splitlines()[-1] if "error" in out else f"{out['diagnostic']['verdict']:17s} err {out['arms']['c']['rel_error']:.3f}"
                    print(f"[{n_done}/{len(jobs)}] {tag} {msg}  {el:6.0f}s, about {el / n_done * (len(jobs) - n_done) / 60:.0f} min left", flush=True)
    finish(pool, "run done")


def analyse_all(workers: int, limit: int | None, trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    arms = {key(r): r for r in read(ARMS) if "error" not in r}
    done = {key(r) for r in read(ANALYSIS) if "exception" not in r}
    todo = [r for k, r in arms.items() if k not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to analyse ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    with ANALYSIS.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(analyse_task, r) for r in todo]), 1):
            out = fut.result()
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if "exception" in out:
                print(f"[{i}/{len(todo)}] ERROR {out['exception'].strip().splitlines()[-1]}", flush=True)
    finish(pool, "analysis done")


def report(trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    rows = list({key(r): r for r in read(ANALYSIS) if "exception" not in r}.values())
    n_err = sum("exception" in r for r in read(ANALYSIS)) + sum("error" in r for r in read(ARMS))
    out: list[str] = []
    w = out.append

    def pct(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    def within(rs, t):
        return sum(r["error"]["method"] <= t for r in rs)

    def table(groups):
        w("| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | "
          "Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for name, rs in groups:
            if not rs:
                continue
            c = [r for r in rs if r["verdict"] == "identified"]
            a = [r for r in c if r["check"]["dev"] <= THRESHOLD]
            w(f"| {name} | {len(rs)} | {len(c)} | {pct(within(c, .1), len(c))} | {pct(within(c, .2), len(c))} | {len(a)} | "
              f"{pct(within(a, .1), len(a))} | {pct(within(a, .2), len(a))} | {within(c, .2) - within(a, .2)} | "
              f"{(len(c) - within(c, .2)) - (len(a) - within(a, .2))} |")
        w("")

    o = [r for r in rows if r["grid"] == "out"]
    i_ = [r for r in rows if r["grid"] == "in"]
    by_cell = lambda rs: [(f"Cell {c}", [r for r in rs if r["setting"] == c]) for c in CELLS]  # noqa: E731
    names = [l["name"] for l in phase15.laws()]
    w("# Phase 16: the amended verdict at a second sample size and with an intermediate instrument\n")
    w(f"{len(rows)} runs analysed of {len(list(units()))} in the design ({n_err} records with an error). Written by `experiments/phase16.py --part report`; "
      "the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample. The amended verdict is concordant when "
      f"the report is concordant and the control-function deviation of the selected formula is at most {THRESHOLD}.\n")
    w("## 1. Laws outside the class\n")
    table([("All", o)] + by_cell(o))
    table([(n_, [r for r in o if r["law"] == n_]) for n_ in names])
    w("## 2. The textbook laws\n")
    table([("All", i_)] + by_cell(i_))
    w("## 3. First-stage F and the method against the sieve, laws outside the class\n")
    w("| Cell | N | Median first-stage F | Method closer than sieve | Sign test over runs, p | Median error: method | sieve |")
    w("|---|---|---|---|---|---|---|")
    for name, rs in [("All", o)] + by_cell(o):
        if rs:
            k = sum(r["error"]["method"] < r["error"]["sieve"] for r in rs)
            w(f"| {name} | {len(rs)} | {statistics.median(r['first_stage_F'][0] for r in rs):.0f} | {pct(k, len(rs))} | {sign_test(k, len(rs)):.3g} | "
              f"{statistics.median(r['error']['method'] for r in rs):.3f} | {statistics.median(r['error']['sieve'] for r in rs):.3f} |")
    (OUT_DIR / ("trial/summary.md" if trial else "summary.md")).write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["run", "analyse", "report", "count"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true", help="write to phase16/trial/ (test runs, not used)")
    a = ap.parse_args()
    if a.part == "count":
        us = list(units())
        print(len(us), {g: sum(u["grid"] == g for u in us) for g in ("out", "in")}, {c: sum(u["setting"] == c for u in us) for c in CELLS})
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    else:
        report(a.trial)
