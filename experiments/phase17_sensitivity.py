"""Phase 17: the output of the method when one tuning constant is changed, on the saved searches of Phase 17.

    python experiments/phase17_sensitivity.py --part run --workers 3    # no search; resumable -> phase17/sensitivity.jsonl
    python experiments/phase17_sensitivity.py --part report             # -> phase17/sensitivity.md

Why. The number of instruments K, the weight w of the structure term, and the bound C on the constants were set in
the development experiments. A referee asked how the output of the evaluations changes with them. Here the saved
fronts of Phase 17 are scored again with one constant changed at a time; nothing is searched.

What is fixed (committed before the searches of Phase 17 had finished, and before any of its results were read):

- The runs: those of Phase 17 on the laws outside the class in the cells `strong` and `D9` (320 runs), with their
  saved plain fronts (`phase17/runs.jsonl`). Candidate set (c): the plain front and the eleven templates.
- The variants. The default is K = the rule of the method (13 at n = 2,000), w = 0.5, C = 10. Each variant changes
  one constant: K in {7, 26}; w in {0, 0.25, 1}; C in {5, 20}. The default is computed again by this script, so
  that every variant is compared with the same code path.
- For each run and variant: the pilot weight, the refit and score of every candidate, the selection, the report
  and the reduced-form check, as in the method (`pilot_weight`, `selection.score`, `identification_report`,
  `control_function_deviation`), with the changed constant passed to each. The error of the selected function is
  RMS(f_hat - f0)/sd(f0) over the sample.
- Outcomes by variant: the median error; the share of runs within 0.2 and within 0.1; the number of amended
  positive verdicts and how many are within 0.2; the same for the report alone; and the share of runs in which the
  selected function is within 0.1 sd (of the law) of the function selected under the default.
- No expectation is written down. This is a description of sensitivity, not a test.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

import phase17  # noqa: E402  (registers the laws, also in the worker processes)
from phase12 import read  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.criteria.criterion import gmm_criterion  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.reduced_form import control_function_deviation  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

OUT = phase17.OUT_DIR / "sensitivity.jsonl"
REPORT = phase17.OUT_DIR / "sensitivity.md"
CELLS = ("strong", "D9")
DEFAULT = dict(K=None, w=0.5, C=10.0)
VARIANTS = {"default": {}, "K = 7": dict(K=7), "K = 26": dict(K=26), "w = 0": dict(w=0.0), "w = 0.25": dict(w=0.25), "w = 1": dict(w=1.0),
            "C = 5": dict(C=5.0), "C = 20": dict(C=20.0)}
THRESHOLD = phase17.THRESHOLD


def work(rec: dict, variant: str) -> dict:
    warnings.filterwarnings("ignore")
    ids = dict(setting=rec["setting"], law=rec["law"], seed=rec["seed"], variant=variant)
    try:
        t0 = time.time()
        v = DEFAULT | VARIANTS[variant]
        s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
        X, y = s.X, s.y
        crit = gmm_criterion(s.Z, K=v["K"])
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        exprs = list(dict.fromkeys(str(sp.sympify(e)) for e in list(rec["fronts"]["plain"]["exprs"]) + list(TEMPLATES.values())))
        cands = []
        for e in exprs:
            try:
                c = score(e, X, y, crit, n_starts=4, seed=rec["seed"], weight=W, structure=v["w"], bound=v["C"])
                cands.append((float(c.mmsc), c.n_constants, n_nodes(e), str(c.fitted_expr)))
            except Exception:
                continue
        sel = min(cands)[3]
        f = parametrize(sel, 1)
        val, f0 = f(X), s.f0
        rep = identification_report(sel, exprs, X, y, crit, bound=v["C"], seed=rec["seed"])
        return ids | dict(K=int(crit.K), expr=sel, error=float(np.sqrt(np.mean((val - f0) ** 2)) / f0.std()) if np.all(np.isfinite(val)) else float("inf"),
                          verdict=rep.verdict, dev=float(control_function_deviation(f, X, y, s.Z)["dev"]), secs=time.time() - t0)
    except Exception:
        return ids | dict(exception=traceback.format_exc())


def run(workers: int, limit: int | None) -> None:
    runs = [r for r in read(phase17.files(False)[0]) if not r["errors"] and r["grid"] == "out" and r["setting"] in CELLS]
    done = {(r["setting"], r["law"], r["seed"], r["variant"]) for r in read(OUT) if "exception" not in r} if OUT.exists() else set()
    todo = [(r, v) for r in runs for v in VARIANTS if (r["setting"], r["law"], r["seed"], v) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} to do ({len(done)} done; {len(runs)} runs with a saved front)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    t0 = time.time()
    with OUT.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(work, r, v) for r, v in todo]), 1):
            out = fut.result()
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if "exception" in out:
                print("ERROR", out["law"], out["variant"], out["exception"].strip().splitlines()[-1], flush=True)
            elif i % 50 == 0:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:.0f}s, about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


def report() -> None:
    rows = [r for r in read(OUT) if "exception" not in r]
    base = {(r["setting"], r["law"], r["seed"]): r for r in rows if r["variant"] == "default"}
    L = ["# Phase 17: sensitivity of the output to K, w and C\n",
         "The saved plain fronts of the cells strong and D9 (laws outside the class) scored again with one constant changed at a time. "
         "Written by `experiments/phase17_sensitivity.py --part report`; the design is in the docstring of that file.\n",
         "| Variant | Runs | K | Median error | Within 0.2 | Within 0.1 | Report positive | of which within 0.2 | Amended positive | of which within 0.2 | "
         "Selected function within 0.1 of the default's |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for v in VARIANTS:
        rs = [r for r in rows if r["variant"] == v]
        if not rs:
            continue
        n = len(rs)
        pos = [r for r in rs if r["verdict"] == "identified"]
        am = [r for r in pos if r["dev"] <= THRESHOLD]
        near = 0
        for r in rs:
            b = base.get((r["setting"], r["law"], r["seed"]))
            if b is None:
                continue
            s = simulate(*phase17.CELLS[r["setting"]][:1], r["law"], n=phase17.CELLS[r["setting"]][2], seed=r["seed"], **phase17.CELLS[r["setting"]][1])
            a_, b_ = parametrize(r["expr"], 1)(s.X), parametrize(b["expr"], 1)(s.X)
            near += bool(np.all(np.isfinite(a_)) and np.all(np.isfinite(b_)) and np.sqrt(np.mean((a_ - b_) ** 2)) / s.f0.std() <= 0.1)
        w2 = lambda g: sum(r["error"] <= 0.2 for r in g)  # noqa: E731
        L.append(f"| {v} | {n} | {rs[0]['K']} | {statistics.median(r['error'] for r in rs):.3f} | {w2(rs)} | {sum(r['error'] <= 0.1 for r in rs)} | "
                 f"{len(pos)} | {w2(pos)} | {len(am)} | {w2(am)} | {near} |")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["run", "report"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    run(a.workers, a.limit) if a.part == "run" else report()
