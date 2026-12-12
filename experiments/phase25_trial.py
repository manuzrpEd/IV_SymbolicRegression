"""Phase 25, trial runs: the procedure and the baselines with d = 1, 2, 3 regressors at n = 250, 1,000, 4,000, on
TRIAL seed indices (1,990,000 and above). NOT an evaluation, not pre-specified, not evidence: the runs exist to see
that everything runs, to measure the time of each component and to choose a design.

    python experiments/phase25_trial.py --part count --job grid        # prints the units of a job; writes nothing
    python experiments/phase25_trial.py --part run --job grid --workers 2 --minutes 25   # resumable; stops submitting after --minutes
    python experiments/phase25_trial.py --part laws                    # a preview of the random-law generator for d = 2, 3
    python experiments/phase25_trial.py --part report                  # -> phase25/trial/summary.md

One unit is one sample: three searches, the scoring of the candidate sets, the report and the check of the
procedure, the baselines and the errors; one line of phase25/trial/samples.jsonl. Jobs:
  grid      d x n x (two laws inside the class, one of them not on the template list, and one law outside), the
            homoskedastic cell, the paper's search (40 iterations, maxsize 15)
  grid2     the same cells with other laws (a second seed index)
  het       the heteroskedastic cell at n = 1,000
  size      d = 2, 3 at n = 1,000 with maxsize 20 and 25 (laws whose tree needs more than 15 nodes)
  iters     d = 3 at n = 1,000 with 80 and 160 iterations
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
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import phase25_common as C  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase25" / "trial"
SAMPLES = OUT_DIR / "samples.jsonl"
NS = (250, 1000, 4000)
GRID_LAWS = {1: ("power", "log1p", "wave_1"), 2: ("cobb_douglas", "satpower", "xstep_1"), 3: ("cobb_douglas", "satpower", "xstep_1")}
GRID2_LAWS = {1: ("saturation", "shiftpower", "step_1"), 2: ("ces", "leontief", "wave_1"), 3: ("ces", "loglin", "iwave_1")}


def unit(job, d, law, n, cell="hom", index=C.TRIAL_INDEX0, maxsize=None, niterations=C.NITERATIONS) -> dict:
    return dict(job=job, d=d, law=law, n=n, cell=cell, index=index, maxsize=maxsize or C.MAXSIZE[d], niterations=niterations)


def units(job: str) -> list[dict]:
    if job == "grid":  # small n first, so that an interrupted job has every d
        return [unit(job, d, law, n) for n in NS for d in (1, 2, 3) for law in GRID_LAWS[d]]
    if job == "grid2":
        return [unit(job, d, law, n, index=C.TRIAL_INDEX0 + 1) for n in NS for d in (1, 2, 3) for law in GRID2_LAWS[d]]
    if job == "het":
        return [unit(job, d, law, 1000, cell="het", index=C.TRIAL_INDEX0 + 2) for d in (1, 2, 3) for law in GRID_LAWS[d]]
    if job == "size":
        return [unit(job, d, law, 1000, index=C.TRIAL_INDEX0 + 3, maxsize=m) for m in (20, 25) for d, law in ((2, "ces"), (3, "ces"), (3, "satpower"), (2, "leontief"))]
    if job == "iters":
        return [unit(job, 3, law, 1000, index=C.TRIAL_INDEX0 + 4, niterations=it) for it in (80, 160) for law in ("ces", "satpower")]
    if job == "rest":  # the units of `grid` that are left, the informative ones first, then two of `size`
        order = [(2, 1000, "satpower"), (3, 1000, "satpower"), (1, 4000, "log1p"), (2, 4000, "satpower"), (3, 4000, "satpower"), (2, 1000, "xstep_1"),
                 (3, 1000, "xstep_1"), (3, 4000, "xstep_1"), (2, 4000, "xstep_1"), (1, 4000, "wave_1"), (2, 1000, "cobb_douglas"), (3, 1000, "cobb_douglas"),
                 (1, 1000, "log1p"), (1, 4000, "power"), (2, 4000, "cobb_douglas"), (3, 4000, "cobb_douglas")]
        return [unit("grid", d, law, n) for d, n, law in order] + [u for u in units("size") if u["maxsize"] == 25 and u["law"] == "ces"]
    raise SystemExit(f"unknown job {job}")


def key(u: dict) -> tuple:
    return (u["job"], u["d"], u["law"], u["n"], u["cell"], u["index"], u["maxsize"], u["niterations"])


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


_FIRST = True  # the first search of a process compiles the Julia code: its time is recorded apart


def task(u: dict) -> dict:
    global _FIRST
    warnings.filterwarnings("ignore")
    assert u["index"] >= C.TRIAL_INDEX0, "trial seed indices only"
    out = dict(u, pid=os.getpid())
    try:
        t0 = time.time()
        law, meta = C.get_law(u["d"], u["law"])
        s, fresh = C.draw(law, u["n"], u["index"], u["cell"])
        out.update(group=meta["group"], listed=bool(meta.get("listed")), kind=meta["kind"], seed_text=s.params["seed_text"], sd_f0=float(s.f0.std()))
        fronts, secs, errs = [], [], []
        for g in range(3):
            t = time.time()
            try:
                fronts.append(C.search_front(s.X, s.y, u["maxsize"], u["niterations"]))
            except Exception:
                errs.append(traceback.format_exc())
            secs.append(dict(secs=time.time() - t, first_in_process=_FIRST))
            _FIRST = False
        out.update(search=secs, search_errors=errs, fronts=fronts)
        if not fronts:
            raise RuntimeError("no search succeeded")
        t = time.time()
        scored = C.score_sample(s, [f["exprs"] for f in fronts], u["index"], recovery=meta["group"] == "in")
        out.update(scored=scored, scoring_secs=time.time() - t)
        t = time.time()
        out.update(C.analyse_sample(s, fresh, scored, meta["kind"], u["index"], picks={"sr": fronts[0]["pick"]}))
        out.update(analysis_secs=time.time() - t, secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run(job: str, workers: int, minutes: float, limit: int | None) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in read(SAMPLES) if "error" not in r}
    todo = [u for u in units(job) if key(u) not in done][:limit]
    print(f"{time.strftime('%H:%M:%S')}  job {job}: {len(todo)} units to do ({len(units(job)) - len(todo)} done), {workers} workers, stop submitting after {minutes} min", flush=True)
    t0, pending, n_done = time.time(), {}, 0
    pool = ProcessPoolExecutor(max_workers=workers)
    with SAMPLES.open("a") as f:
        while todo or pending:
            while todo and len(pending) < workers and time.time() - t0 < 60 * minutes:
                u = todo.pop(0)
                pending[pool.submit(task, u)] = u
            if not pending:
                break
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                pending.pop(fut)
                out = fut.result()
                f.write(json.dumps(out) + "\n")
                f.flush()
                n_done += 1
                if "error" in out:
                    msg = "ERROR " + out["error"].strip().splitlines()[-1]
                else:
                    p3 = out["scored"]["sets"]["p3"]
                    e = out["est"]
                    msg = (f"search {sum(x['secs'] for x in out['search']):4.0f}s score {out['scoring_secs']:4.0f}s base {out['analysis_secs']:4.0f}s | "
                           f"p3 {e.get('p3', {}).get('error', float('nan')):.3f} pen_add {e.get('pen_add', {}).get('error', float('nan')):.3f} {p3.get('verdict')}")
                print(f"[{n_done}] d={out['d']} n={out['n']:5d} {out['law']:13s} {msg}  {time.time() - t0:5.0f}s elapsed", flush=True)
    print(f"{time.strftime('%H:%M:%S')}  job {job}: stopped with {len(todo)} units left", flush=True)
    for p in list((pool._processes or {}).values()):  # every record is on disk; Julia can hang at exit
        p.kill()
    os._exit(0)


# ------------------------------------------------------------------ the report


def med(v):
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else float("nan")


def fmt(x, nd=3):
    if x is None or x != x:
        return "–"
    if x == float("inf") or x > 1e6:
        return "inf"
    return f"{x:.{nd}f}"


BASE = ("sieve_add", "sieve_tensor", "sieve_poly", "pen_add", "pen_tensor", "kiv", "rkhs", "cf", "loglin", "translog", "sieve_p14", "pen_p14")
EST = ("p3", "c1", "b", "s3", "sr", "oracle") + BASE


def report() -> None:
    rows = [r for r in read(SAMPLES) if "error" not in r]
    bad = [r for r in read(SAMPLES) if "error" in r]
    L = ["# Phase 25 trial: several regressors and small samples — trial seeds, not evidence", "",
         f"Written by `experiments/phase25_trial.py --part report` from `phase25/trial/samples.jsonl` ({len(rows)} samples, {len(bad)} failed units). "
         "**Every number here comes from trial seed indices (1,990,000 and above), one or two samples per cell; nothing here is a result.** "
         "Times were measured on a laptop on which other jobs were running, with 2 worker processes of 2 Julia threads each.", ""]
    L += ["## 1. Seconds per sample by component (medians over the samples of the jobs `grid` and `grid2`)", "",
          "search: one search, not the first of its process (the first compiles; its median is in the next column). refit: all candidates of the three "
          "fronts and the templates, once each. recovery: the test of form of every candidate (laws inside the class only). report: the identification "
          "report of the set p3. total: the whole unit (three searches, scoring, report, baselines, errors).", "",
          "| d | n | samples | K | search | first search | candidates | refit | recovery | report | check | " + " | ".join(BASE) + " | total |",
          "|" + "---|" * (12 + len(BASE))]
    main = [r for r in rows if r["job"] in ("grid", "grid2")]
    for d in (1, 2, 3):
        for n in NS:
            rs = [r for r in main if r["d"] == d and r["n"] == n]
            if not rs:
                continue
            se = [x["secs"] for r in rs for x in r["search"] if not x["first_in_process"]]
            fi = [x["secs"] for r in rs for x in r["search"] if x["first_in_process"]]
            sc = [r["scored"] for r in rs]
            cells = [str(d), f"{n:,}", str(len(rs)), fmt(med([s["K"] for s in sc]), 0), fmt(med(se), 0), fmt(med(fi), 0), fmt(med([s["n_candidates"] for s in sc]), 0),
                     fmt(med([s["secs"]["refit"] for s in sc]), 0), fmt(med([s["secs"]["recovery"] for s in sc if s["secs"]["recovery"] > 0]), 0),
                     fmt(med([s["sets"]["p3"].get("report_secs") for s in sc]), 0), fmt(med([s["sets"]["p3"].get("check_secs") for s in sc]), 2)]
            cells += [fmt(med([r["baseline_secs"].get(b) for r in rs]), 1) for b in BASE]
            L.append("| " + " | ".join(cells + [fmt(med([r["secs"] for r in rs]), 0)]) + " |")
    for field, title in (("error", "error of the function in the sample, RMS / sd of the law"), ("fresh", "the same on a fresh sample"),
                         ("deriv", "error of the partial derivatives in log x, pooled, relative"), ("elast_med", "absolute error of the elasticities at the median point (mean over regressors)"),
                         ("elast_rms", "RMS error of the elasticities over the interior points"), ("rts_med", "absolute error of the returns to scale at the median point"),
                         ("inv_sigma_err", "absolute error of 1 / (elasticity of substitution) at the median point")):
        L += ["", f"## Trial impressions: {title}", "", "One line per trial sample. p3 is the procedure; b the templates alone; s3 the three fronts without templates; "
              "sr the formula PySR picks without instruments; oracle the true form with estimated constants.", "",
              "| job | d | n | cell | law | class | maxsize, iterations | " + " | ".join(EST) + " |", "|" + "---|" * (7 + len(EST))]
        for r in sorted(rows, key=lambda r: (r["job"], r["d"], r["n"], r["law"])):
            cls = ("in, listed" if r["listed"] else "in, not listed") if r["group"] == "in" else "out"
            L.append(f"| {r['job']} | {r['d']} | {r['n']:,} | {r['cell']} | {r['law']} | {cls} | {r['maxsize']}, {r['niterations']} | "
                     + " | ".join(fmt(r["est"].get(e, {}).get(field)) for e in EST) + " |")
    L += ["", "## The procedure on each trial sample", "",
          "| job | d | n | cell | law | maxsize, iterations | candidates | true form among them | selected has the true form | selected from | constants, nodes | report | check deviation | first-stage F | selected formula |",
          "|" + "---|" * 15]
    for r in sorted(rows, key=lambda r: (r["job"], r["d"], r["n"], r["law"])):
        p3 = r["scored"]["sets"]["p3"]
        L.append(f"| {r['job']} | {r['d']} | {r['n']:,} | {r['cell']} | {r['law']} | {r['maxsize']}, {r['niterations']} | {p3['n_candidates']} | "
                 f"{p3.get('coverage', '–')} | {p3.get('exact', '–')} | {'+'.join(p3['origin'])} | {p3['p']}, {p3['nodes']} | {p3.get('verdict', 'ERROR')} | "
                 f"{fmt(p3.get('check', {}).get('dev'))} | {', '.join(fmt(x, 0) for x in p3.get('first_stage_F', []))} | `{p3['expr']}` |")
    if bad:
        L += ["", "## Failed units", ""] + [f"- {r['job']} d={r['d']} n={r['n']} {r['law']}: `{r['error'].strip().splitlines()[-1]}`" for r in bad]
    errs = [(r, k, v) for r in rows for k, v in r.get("estimator_errors", {}).items()]
    if errs:
        L += ["", "## Estimators that raised", ""] + [f"- {r['job']} d={r['d']} n={r['n']} {r['law']} {k}: `{v.strip().splitlines()[-1]}`" for r, k, v in errs]
    (OUT_DIR / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(rows)} samples -> {OUT_DIR / 'summary.md'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "run", "report", "laws"])
    ap.add_argument("--job", default="grid")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--minutes", type=float, default=25.0)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "count":
        us = units(a.job)
        for u in us:
            print(u)
        print(f"{len(us)} units, {3 * len(us)} searches")
    elif a.part == "run":
        if a.workers > 2:
            raise SystemExit("at most 2 workers for the trial")
        run(a.job, a.workers, a.minutes, a.limit)
    elif a.part == "laws":
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        out = {}
        for d in (2, 3):
            t = time.time()
            laws, stats = C.draw_random_laws(d, 6, seed=20270102)
            out[d] = dict(laws=laws, **stats, secs=time.time() - t)
            print(d, stats, f"{time.time() - t:.0f}s")
            for l in laws:
                print("  ", l)
        (OUT_DIR / "random_laws_preview.json").write_text(json.dumps(out, indent=1))
    else:
        report()


if __name__ == "__main__":
    main()
