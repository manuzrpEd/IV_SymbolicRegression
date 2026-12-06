"""Phase 13: the search repeated on the same data. How much do the selected formula and the verdict vary?

    python experiments/phase13_reruns.py --check              # the scoring reproduces arm c of Phase 12 on 3 runs
    python experiments/phase13_reruns.py --workers 2          # searches and scoring; resumable
    python experiments/phase13_reruns.py --report             # -> phase13/reruns.md

Phase 12 ran one plain PySR search per run, and the search is stochastic (no random_state). Here a subset of the
Phase 12 runs, fixed by rule before any result was read, is searched three more times on the same data.

The subset: the one-regressor runs with the lowest seeds of each cell (grid, design, law) of Phase 12: 4 seeds
(100-103) per cell in the grids `fresh` and `held`, 3 seeds (100-102) per cell in the grid `random`.

For each run and each repetition r = 1, 2, 3:
- the data are those of Phase 12 (`simulate` with the run's seed);
- the plain search is `phase4.run` with gens = ["plain"]: the call Phase 12 made, without the distilled search
  (same operators, niterations, maxsize; no random_state). The record goes to phase13/reruns.jsonl;
- the front is scored as arm c of Phase 12 (plain front + templates) by `phase12.compute` itself, called with an
  empty distilled front and an empty library path: the candidates of arm c are then the only ones scored, each
  with the same refit (`score`, 4 starts, the run's seed, the pilot weight), the same criterion and the same
  identification report. `--check` verifies on three runs that, given the front of Phase 12, this reproduces the
  record of arm c and its report in phase12/arms.jsonl exactly. The record goes to phase13/reruns_arms.jsonl.

Repetition 0 in the report is the search of Phase 12 (phase12/arms.jsonl).

The number of Julia threads is not a setting of the search; it is set to 2 per worker process here (two workers),
where Phase 12 ran one process with PySR's default.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHON_JULIACALL_THREADS", "2")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import Counter, deque  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from itertools import combinations  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402
from phase12 import ARMS_FILE, ID_KEYS, RUNS, key, read  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
RERUNS = OUT_DIR / "reruns.jsonl"
RERUN_ARMS = OUT_DIR / "reruns_arms.jsonl"
REPORT = OUT_DIR / "reruns.md"
REPS = (1, 2, 3)
SEEDS_PER_CELL = {"fresh": 4, "held": 4, "random": 3}
WEAK_DESIGN = "D5"
VERDICTS = ("identified", "weakly identified", "rejected")


def subset() -> list[dict]:
    """One-regressor runs, the lowest seeds of each cell; in the order of Phase 12 (seeds outermost)."""
    return [u for u in phase12.units()
            if u["law"] != "cobb_douglas" and u["seed"] < phase12.SEED0 + SEEDS_PER_CELL[u["grid"]]]


def rkey(r: dict) -> tuple:
    return key(r) + (r["r"],)


# ------------------------------------------------------------------ the two tasks (run in worker processes)


def search_task(u: dict, r: int) -> dict:
    """The plain search of Phase 12 on the data of the run: `phase4.run` with the plain generator only."""
    warnings.filterwarnings("ignore")
    from phase4 import run

    return run(dict(u, gens=["plain"])) | {"r": r}


def score_c(rec: dict) -> dict:
    """Arm c of `phase12.compute` on the plain front of `rec`: the same code with the other sources empty."""
    phase12.library_path_candidates = lambda *a, **k: []
    return phase12.compute(dict(rec, fronts={"plain": rec["fronts"]["plain"], "distill": {"exprs": []}}))


def score_task(rec: dict) -> dict:
    ids = {k: rec[k] for k in ID_KEYS} | {"r": rec["r"]}
    try:
        out = score_c(rec)
        c = out["arms"]["c"]
        assert out["diagnostic"]["arm"] == "c"
        source = "front" if "plain" in c["sets"] else "template"
        return ids | dict(K=out["K"], found=c["found"], expr=c["expr"], recovered=c["recovered"], rel_error=c["rel_error"],
                          verdict=out["diagnostic"]["verdict"], source=source, c=c, diagnostic=out["diagnostic"],
                          n_front=len(rec["fronts"]["plain"]["exprs"]), secs=out["secs"])
    except Exception:
        return ids | {"error": traceback.format_exc()}


# ------------------------------------------------------------------ the job


def run_all(workers: int, limit: int | None) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    units = subset()
    print(f"subset: {len(units)} runs; {len(units) * len(REPS)} searches", flush=True)
    fronts = {rkey(r): r for r in read(RERUNS) if not r["errors"]}
    scored = {rkey(r) for r in read(RERUN_ARMS) if "error" not in r}
    jobs = [(u, r) for r in REPS for u in units if key(u) + (r,) not in scored][:limit]
    to_search = deque((u, r) for u, r in jobs if key(u) + (r,) not in fronts)
    to_score = deque(fronts[key(u) + (r,)] for u, r in jobs if key(u) + (r,) in fronts)
    print(f"{len(to_search)} searches and {len(jobs)} scorings to do ({len(fronts)} searched, {len(scored)} scored)", flush=True)
    t0, n_done, pending = time.time(), 0, {}
    with ProcessPoolExecutor(max_workers=workers) as pool, RERUNS.open("a") as fs, RERUN_ARMS.open("a") as fa:
        while to_search or to_score or pending:
            while len(pending) < workers and (to_score or to_search):
                if to_score:  # scoring first, so the two files advance together
                    pending[pool.submit(score_task, to_score.popleft())] = "score"
                else:
                    pending[pool.submit(search_task, *to_search.popleft())] = "search"
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                kind, out = pending.pop(fut), fut.result()
                tag = f"{out['grid']:6s} {out['design']} {out['law']:12s} seed={out['seed']:3d} r={out['r']}"
                if kind == "search":
                    fs.write(json.dumps(out) + "\n")
                    fs.flush()
                    if out["errors"]:
                        print(f"search  {tag} ERROR {out['errors']['plain'].strip().splitlines()[-1]}", flush=True)
                    else:
                        to_score.append(out)
                        print(f"search  {tag} {out['times']['plain']:5.0f}s", flush=True)
                else:
                    fa.write(json.dumps(out) + "\n")
                    fa.flush()
                    n_done += 1
                    if "error" in out:
                        print(f"scoring {tag} ERROR {out['error'].strip().splitlines()[-1]}", flush=True)
                    else:
                        print(f"scoring {tag} {out['secs']['score'] + out['secs']['S']:5.0f}s  {out['verdict']:17s} {out['source']:8s} "
                              f"[{n_done}/{len(jobs)}] {time.time() - t0:6.0f}s", flush=True)
    print("all done", flush=True)


def check() -> None:
    """Given the front of Phase 12, the scoring reproduces arm c and its report in arms.jsonl (first run of each grid)."""
    warnings.filterwarnings("ignore")
    runs = {key(r): r for r in read(RUNS) if not r["errors"]}
    arms = {key(r): r for r in read(ARMS_FILE) if "error" not in r}
    firsts = {}
    for u in subset():
        firsts.setdefault(u["grid"], u)
    ok = True
    for u in firsts.values():
        t = time.time()
        new = score_c(runs[key(u)])
        old = arms[key(u)]
        same_c = json.dumps(new["arms"]["c"], sort_keys=True) == json.dumps(old["arms"]["c"], sort_keys=True)
        same_d = json.dumps(new["diagnostic"], sort_keys=True) == json.dumps(old["diagnostic"], sort_keys=True)
        ok &= same_c and same_d
        print(f"{key(u)}: arm c {'identical' if same_c else 'DIFFERENT'}; report {'identical' if same_d else 'DIFFERENT'} "
              f"({time.time() - t:.0f}s; {new['arms']['c']['n_candidates']} candidates)", flush=True)
        if not (same_c and same_d):
            print("  new:", json.dumps(new["arms"]["c"]), json.dumps(new["diagnostic"]))
            print("  old:", json.dumps(old["arms"]["c"]), json.dumps(old["diagnostic"]))
    print("CHECK PASSED" if ok else "CHECK FAILED", flush=True)


# ------------------------------------------------------------------ report


def pct(k: int, n: int) -> str:
    return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"


def pattern(labels: list) -> str:
    return "+".join(str(c) for c in sorted(Counter(labels).values(), reverse=True))


PATTERNS = ("4", "3+1", "2+2", "2+1+1", "1+1+1+1")
PATTERN_LABEL = {"4": "All four the same", "3+1": "Three of four", "2+2": "Two and two", "2+1+1": "Two the same, two others",
                 "1+1+1+1": "All different"}


def report() -> None:
    from phase12_apps import same_form
    from symiv.dgp import simulate
    from symiv.expressions import parametrize

    warnings.filterwarnings("ignore")
    units = subset()
    arms0 = {key(r): r for r in read(ARMS_FILE) if "error" not in r}
    reruns = {rkey(r): r for r in read(RERUN_ARMS) if "error" not in r}
    n_err = sum("error" in r for r in read(RERUN_ARMS))

    def rep0(u):
        a = arms0[key(u)]
        c, d = a["arms"]["c"], a["diagnostic"]
        assert d["arm"] == "c"
        return dict(found=c["found"], expr=c["expr"], recovered=c["recovered"], rel_error=c["rel_error"], verdict=d["verdict"],
                    source="front" if "plain" in c["sets"] else "template")

    templates = list(phase12.TEMPLATES.values())
    rows = []
    for u in units:
        if key(u) not in arms0 or any(key(u) + (r,) not in reruns for r in REPS):
            continue
        reps = [rep0(u)] + [reruns[key(u) + (r,)] for r in REPS]
        forms: list[int] = []  # index of the first repetition with the same form (phase12_apps.same_form)
        for i, a in enumerate(reps):
            forms.append(next((j for j in range(i) if same_form(a["found"], reps[j]["found"])), i))
        s = simulate(u["design"], u["law"], n=u["n"], seed=u["seed"], **u["params"])
        vals = [parametrize(a["expr"], 1)(s.X) for a in reps]
        d = [float(np.sqrt(np.mean((a - b) ** 2))) if np.all(np.isfinite(a)) and np.all(np.isfinite(b)) else np.inf
             for a, b in combinations(vals, 2)]
        sd0 = float(np.std(vals[0])) if np.all(np.isfinite(vals[0])) else 0.0
        rows.append(dict(u, reps=reps, forms=forms, dist_y=max(d) / float(np.std(s.y)),
                         dist_f=max(d) / max(sd0, 0.1 * float(np.std(s.y))),
                         on_menu=[any(same_form(a["found"], t) for t in templates) for a in reps]))

    out: list[str] = []
    w = out.append
    w("# Phase 13: the search repeated on the same data\n")
    w(f"Subset, fixed by rule before any result was read: the one-regressor runs of Phase 12 with the lowest seeds of each cell "
      f"(grid, design, law): seeds 100–103 in the grids `fresh` (laws of the menu; designs D1, D2, D3, D5) and `held` (held-out "
      f"laws; D1), seeds 100–102 in the grid `random` (random laws; D1, D9). {len(units)} runs.\n")
    w(f"Runs with the four searches scored: {len(rows)} of {len(units)}"
      + (f" ({n_err} scoring records with an error, not used)" if n_err else "") + ".\n")
    w("What is computed. Repetition 0 is the search of Phase 12; repetitions 1–3 are three further plain PySR searches on the same "
      "data (same seed of the data, same search settings, no random_state), each scored as arm (c) of Phase 12: plain front plus "
      "the eleven templates, refit by GMM with the same starts, selected by the criterion, with the identification report. "
      "For each run, over its four searches:\n")
    w("- form: whether the selected formulas have the same form, by `phase12_apps.same_form` (the formulas with their constants "
      "replaced by parameters, `symiv.expressions.parametrize`, are the same expression). Two algebraically equivalent ways of "
      "writing a function count as different forms, so agreement in form is understated; the distance below does not have this limit;")
    w("- recovery of the form (`symiv.recovery.form_recovered`, the primary outcome of Phase 12) and the verdict of the report "
      "(code names: `identified`, `weakly identified`, `rejected`);")
    w("- distance: the largest of the six pairwise RMS distances between the four selected functions (after the refit) over the "
      "sample x, divided by sd(y); and the same divided by the scale the identification report uses for its own distances, taken "
      "at repetition 0 (the sd of the selected function over the sample, not below 0.1 sd(y));")
    w("- source: whether the selected candidate is a formula of the front or a template. A template is the same candidate whatever "
      "the search returns; that it is the one selected still depends on no formula of the front having a lower criterion.\n")
    w("Strong and weak instruments: design D5 is the weak one; every other design counts as strong.\n")

    def groups(rs):
        return [("All", rs), ("fresh", [r for r in rs if r["grid"] == "fresh"]), ("held", [r for r in rs if r["grid"] == "held"]),
                ("random", [r for r in rs if r["grid"] == "random"]),
                ("Strong instruments (not D5)", [r for r in rs if r["design"] != WEAK_DESIGN]),
                ("Weak instruments (D5)", [r for r in rs if r["design"] == WEAK_DESIGN])]

    def q(xs, p):
        v = float(np.percentile(np.where(np.isfinite(xs), xs, 1e9), p)) if len(xs) else None
        return "–" if v is None else "inf" if v >= 1e8 else f"{v:.3f}"

    def section(title: str, rs: list[dict]) -> None:
        gs = [(name, g) for name, g in groups(rs) if g]
        w(f"## {title}\n")
        if not gs:
            w("No runs.\n")
            return
        w("### Form of the selected formula across the four searches\n")
        w("| Runs | n | " + " | ".join(PATTERN_LABEL[p] for p in PATTERNS) + " |")
        w("|---|---|" + "---|" * len(PATTERNS))
        for name, g in gs:
            cnt = Counter(pattern(r["forms"]) for r in g)
            w(f"| {name} | {len(g)} | " + " | ".join(pct(cnt[p], len(g)) for p in PATTERNS) + " |")
        w("")
        w("### Recovery of the form\n")
        w("| Runs | n | Same in all four | Recovered in all four | In none | Rate, repetition 0 | Repetition 1 | Repetition 2 | Repetition 3 |")
        w("|---|---|---|---|---|---|---|---|---|")
        for name, g in gs:
            k = [sum(bool(a["recovered"]) for a in r["reps"]) for r in g]
            w(f"| {name} | {len(g)} | {pct(sum(x in (0, 4) for x in k), len(g))} | {pct(sum(x == 4 for x in k), len(g))} | "
              f"{pct(sum(x == 0 for x in k), len(g))} | "
              + " | ".join(pct(sum(bool(r["reps"][i]["recovered"]) for r in g), len(g)) for i in range(4)) + " |")
        w("")
        w("### Verdict\n")
        w("| Runs | n | Same in all four | Three of four | Fewer |")
        w("|---|---|---|---|---|")
        for name, g in gs:
            m = [max(Counter(a["verdict"] for a in r["reps"]).values()) for r in g]
            w(f"| {name} | {len(g)} | {pct(sum(x == 4 for x in m), len(g))} | {pct(sum(x == 3 for x in m), len(g))} | {pct(sum(x < 3 for x in m), len(g))} |")
        w("")
        w("Verdict in repetition 0 (rows) against the verdicts of repetitions 1–3 pooled (columns; three per run; percentages of the row):\n")
        w("| Repetition 0 | Runs | " + " | ".join(VERDICTS) + " |")
        w("|---|---|---|---|---|")
        for v0 in VERDICTS:
            sub = [r for r in rs if r["reps"][0]["verdict"] == v0]
            later = [a["verdict"] for r in sub for a in r["reps"][1:]]
            w(f"| {v0} | {len(sub)} | " + " | ".join(pct(sum(x == v for x in later), len(later)) for v in VERDICTS) + " |")
        w("")
        w("### Distance between the selected functions\n")
        for field, label in (("dist_y", "sd(y)"), ("dist_f", "the scale of the identification report at repetition 0")):
            w(f"Largest pairwise RMS distance among the four selected functions over the sample x, divided by {label}:\n")
            w("| Runs | n | Median | 75th pct | 90th pct | Maximum | All four within 0.1 | Within 0.2 |")
            w("|---|---|---|---|---|---|---|---|")
            for name, g in gs:
                x = np.array([r[field] for r in g])
                w(f"| {name} | {len(g)} | {q(x, 50)} | {q(x, 75)} | {q(x, 90)} | {q(x, 100)} | {pct(int(sum(x <= 0.1)), len(g))} | {pct(int(sum(x <= 0.2)), len(g))} |")
            w("")
        w("### Source of the selected candidate\n")
        w("| Runs | n | Selections (4 per run) that are templates | Runs with a template in all four | Runs with a front formula in all four | "
          "Selections whose form is that of a template |")
        w("|---|---|---|---|---|---|")
        for name, g in gs:
            k = [sum(a["source"] == "template" for a in r["reps"]) for r in g]
            w(f"| {name} | {len(g)} | {pct(sum(k), 4 * len(g))} | {pct(sum(x == 4 for x in k), len(g))} | {pct(sum(x == 0 for x in k), len(g))} | "
              f"{pct(sum(sum(r['on_menu']) for r in g), 4 * len(g))} |")
        w("")

    section("1. All runs of the subset", rows)
    section("2. Runs whose repetition-0 verdict is `identified`", [r for r in rows if r["reps"][0]["verdict"] == "identified"])

    t = [r["secs"]["score"] + r["secs"]["S"] for r in reruns.values()]
    ts = [r["times"]["plain"] for r in read(RERUNS) if not r["errors"]]
    if t and ts:
        w("## 3. Compute\n")
        w(f"Median seconds per search {np.median(ts):.0f}, per scoring (refits and report) {np.median(t):.0f}; two worker processes on "
          f"a shared four-core laptop.\n")
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} of {len(units)} runs complete)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--count", action="store_true", help="print the number of runs in the subset and exit")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--limit", type=int, default=None, help="at most this many (run, repetition) pairs")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    if args.count:
        us = subset()
        print(len(us), dict(Counter(u["grid"] for u in us)))
    elif args.check:
        check()
    elif args.report:
        report()
    else:
        run_all(min(args.workers, 2), args.limit)


if __name__ == "__main__":
    main()
