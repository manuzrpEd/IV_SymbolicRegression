"""Phase 37, POST HOC: sensitivity of the procedure to three of its fixed choices, on samples of Phase 37.

    python experiments/phase37_sens.py --part run --workers 3    # resumable -> phase37/sens/records.jsonl
    python experiments/phase37_sens.py --part report             # -> phase37/sens/report.md

The procedure fixes, among other things, the number of library forms that enter as candidates (40, the best by the library
ranking on the first step), the largest formula a search may return (15 nodes) and the number of forms among which the
bootstrap repeats the selection (5). Here each is changed with the rest as in Phase 37, on the samples of the two cells
base1000 and weak (n = 1,000; pi = 1 and 0.4), all laws and seed indices: 324 samples.

  lib20, lib80   the library ranking of the run (`phase26.library`: the same first step, target and seed) computed for the
                 best 80 forms; the procedure with the best 20 or 80 in the place of the 40 of the run, the same fronts.
                 `lib40_overlap`: how many of the best 40 of this ranking are among the library forms of the run record.
  size10         the procedure with the formulas of the saved fronts that have at most 10 nodes. A search run with a limit
                 of 10 nodes would not return exactly these (its course would differ), so this shows what the larger
                 formulas of the fronts contribute, not what a smaller search would find.
  top3, top10    the bootstrap of the procedure (`symiv.formula_boot.reselection_draws`, 199 resamples, the seed of Phase 37)
                 with the selection repeated among the best 3 or 10 forms instead of 5, at the fit of the record.
  base           the procedure as in Phase 37, refitted: `same` checks that it selects the formula of the record; "top5"
                 copies the bootstrap of the record (5 forms) for the comparison.

Per variant: whether a formula is reported, the formula, and the errors of the formula and of what is reported (the formula,
or else the spline). Per bootstrap: the 95% intervals for the 2d elasticities and their hits of the truth. Computed after the
results of Phase 37 had been read.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables)

P37.configure()
P26, I = P37.P26, P37.I

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import numpy as np  # noqa: E402

from symiv import library_compose as LIB  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.formula_boot import reselection_draws  # noqa: E402
from symiv.formula_cf import fit_formula  # noqa: E402
from symiv.library_screen import prescreen_fast  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.procedure import canon  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402

OUT = P37.OUT_DIR / "sens"
REC = OUT / "records.jsonl"
CELLS = ("base1000", "weak")
LIBS, SIZE, TOPS = (20, 80), 10, (3, 10)
KEYS = ("d", "law", "group", "n", "cell", "index")


def read(path) -> list[dict]:
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            pass
    return out


def key(r: dict) -> tuple:
    return tuple(r[k] for k in ("d", "law", "n", "cell", "index"))


def task(u: dict, run: dict, record: dict) -> dict:
    out = {k: u[k] for k in KEYS}
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        d = u["d"]
        law, meta = P26.get_law(d, u["law"])
        s, fresh = P37.draw(u)
        X, y, Z = B.as_2d(s.X), np.asarray(s.y, dtype=float), B.as_2d(s.Z)
        errs = lambda g: {k: v for k, v in P26.clean(multi_errors(g, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in P37.METRICS}  # noqa: E731
        cache = {c["name"]: c for c in P26.read(P37.cache_file(u, False)) if "error" not in c}
        fronts = [cache[g]["exprs"] for g in P26.SRC_C]
        ws = P37.work_seed(u)
        library = [c["expr"] for c in run["cands"] if "lib" in c["src"]]
        pts = I.make_points(law, meta["kind"], s.X)
        truth = I.functionals(law, pts)[0]
        out.update(truth=[float(x) for x in truth], med_defined=bool(pts["med_defined"]))

        def summary(fit) -> dict:
            return dict(reported=bool(fit.reported), expr=fit.selected.expr, sel=errs(fit.selected), F=errs(fit.selected) if fit.reported else errs(fit.first_step))

        with np.errstate(all="ignore"):
            base = fit_formula(s.X, s.y, s.Z, seed=ws, fronts=fronts, library=library)
            out["base"] = summary(base) | dict(same=base.candidate.expr == record["F"]["found"])
            crit = multi_criterion(s.Z)
            target = B.fit_control_function(s.X, s.y, crit, seed=ws)(s.X)
            rank = prescreen_fast if len(LIB.forms(d)) > LIB.STAGE_FROM else LIB.prescreen
            lib80 = [canon(r["expr"]) for r in rank(d, s.X, target, top=max(LIBS), seed=ws)]
            out["lib40_overlap"] = len(set(lib80[:40]) & set(library))
            for k in LIBS:
                out[f"lib{k}"] = summary(fit_formula(s.X, s.y, s.Z, seed=ws, fronts=fronts, library=lib80[:k]))
            small = [[e for e in f if n_nodes(e) <= SIZE] for f in fronts]
            out[f"size{SIZE}"] = summary(fit_formula(s.X, s.y, s.Z, seed=ws, fronts=small, library=library)) | dict(kept=[len(f) for f in small], of=[len(f) for f in fronts])
            fn = lambda g: np.full(2 * d, np.nan) if I.nonpositive(g, pts) else I.functionals(g, pts)[0]  # noqa: E731
            for k in TOPS:
                dr = reselection_draws(base, s.X, s.y, s.Z, fn, seed=P37.boot_seed(u), top=k)
                lo, hi = dr.interval()
                out[f"top{k}"] = dict(lo=[float(x) for x in lo], hi=[float(x) for x in hi], forms=len(dr.forms), other=float(np.mean(dr.picks > 0)),
                                     undefined=not np.all(np.isfinite(np.r_[lo, hi])))
            q = record["B"]
            out["top5"] = dict(lo=q["lo"], hi=q["hi"], forms=q["forms"], other=q["other"], undefined=q["undefined"])
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def part_run(workers: int, limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    od = P26.out_dir(False)
    formula = {P37.key(r): r for r in P26.read(od / "formula.jsonl") if "error" not in r}
    runs = {P37.key(r): r for r in P26.read(od / "runs.jsonl") if "error" not in r}
    done = {key(r) for r in read(REC) if "error" not in r}
    todo = [u for u in P37.units(False) if u["cell"] in CELLS and P37.key(u) in formula and P37.key(u) not in done][:limit]
    total, n_done, n_fail, t0, pending, crashed = len(todo), 0, 0, time.time(), {}, False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do ({len(done)} done), {workers} workers", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                k = P37.key(u)
                pending[pool.submit(task, u, runs[k], formula[k])] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with open(REC, "a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                label = f"d={u['d']} {u['law']} {u['cell']} index={u['index']}"
                if "error" in r:
                    n_fail += 1
                    print(f"{label} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                el = time.time() - t0
                print(f"[{n_done}/{total}] {label} {r['secs']:.0f}s same={r['base']['same']} overlap={r['lib40_overlap']}  {el:.0f}s elapsed, "
                      f"about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


def report() -> None:
    R = [r for r in read(REC) if "error" not in r]
    variants = ["base"] + [f"lib{k}" for k in LIBS] + [f"size{SIZE}"]
    med = lambda v: "-" if not v else f"{np.median(v):.3f}"  # noqa: E731
    L = ["# Phase 37, post hoc: sensitivity of the procedure to three of its fixed choices", "",
         f"Written by `experiments/phase37_sens.py --part report` on {len(R)} samples (cells {', '.join(CELLS)}). The refit selects the formula "
         f"of the record in {sum(r['base']['same'] for r in R)}; of the best 40 forms of the recomputed library ranking, the median number among "
         f"the library forms of the run is {med([r['lib40_overlap'] for r in R])}.", "",
         "## Candidates: formulas reported, within 0.2, and median errors of what is reported (function; elasticity)", "",
         "| variant | group | samples | reported | reported within 0.2 | function | elasticity |", "|---|---|---:|---:|---:|---:|---:|"]
    for v in variants:
        for g in "ABC":
            rs = [r for r in R if r["group"] == g]
            rep = [r for r in rs if r[v]["reported"]]
            L.append(f"| {v} | {g} | {len(rs)} | {len(rep)} | {sum(r[v]['sel']['error'] <= P37.WITHIN for r in rep)} | "
                     f"{med([r[v]['F']['error'] for r in rs])} | {med([r[v]['F']['elast_rms'] for r in rs if r[v]['F'].get('elast_rms') is not None])} |")
    L += ["", "Paired against the procedure as in Phase 37 (function error of what is reported): closer / farther, by more than 1e-9.", "",
          "| variant | A | B | C |", "|---|---|---|---|"]
    for v in variants[1:]:
        cells = []
        for g in "ABC":
            rs = [r for r in R if r["group"] == g]
            a = sum(r[v]["F"]["error"] < r["base"]["F"]["error"] - 1e-9 for r in rs)
            b = sum(r[v]["F"]["error"] > r["base"]["F"]["error"] + 1e-9 for r in rs)
            cells.append(f"{a} / {b}")
        L.append(f"| {v} | " + " | ".join(cells) + " |")
    L += ["", "## The bootstrap: coverage of the 95% intervals for the elasticities at the median point, samples with a reported formula", "",
          "| forms | group | intervals | coverage | median length |", "|---|---|---:|---:|---:|"]
    for k in sorted(TOPS + (5,)):
        for g in "AB":
            hits, lens = [], []
            for r in R:
                q = r[f"top{k}"]
                if r["group"] != g or not r["base"]["reported"] or q["undefined"] or not r["med_defined"]:
                    continue
                d = r["d"]
                hits += [bool(lo <= t <= hi) for t, lo, hi in zip(r["truth"][:d], q["lo"][:d], q["hi"][:d])]
                lens.append(float(np.mean(np.subtract(q["hi"][:d], q["lo"][:d]))))
            L.append(f"| {k} | {g} | {len(hits)} | {np.mean(hits):.0%} | {med(lens)} |" if hits else f"| {k} | {g} | 0 | - | - |")
    secs = [r["secs"] for r in R]
    L += ["", f"Compute: {sum(secs) / 3600:.1f} worker-hours, median {np.median(secs):.0f} s per sample." if secs else "", ""]
    (OUT / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("run", "report"), required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(part_run(a.workers, a.limit))
    report()
