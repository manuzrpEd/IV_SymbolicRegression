"""Phase 13: the identification report of Phase 12 with the distance between formulas computed without trimming.

    python experiments/phase13_untrimmed.py --check 5         # the report of 5 runs against `diagnostic` of arms.jsonl
    python experiments/phase13_untrimmed.py --workers 2       # resumable -> phase13/untrimmed.jsonl
    python experiments/phase13_untrimmed.py --report          # -> phase13/untrimmed.md

`symiv.identification.identification_report` measures how far each formula of the confidence set is from the
selected one twice: with the 5% largest squared differences dropped (`distance`, the one the verdict uses) and over
the whole sample (`distance_full`). Phase 12 saved the verdict only. Here the report of the primary method (arm c)
is computed again for every one-regressor run, by the call of `phase12.compute`: the data drawn again from the
run's seed, the selected formula of arm c with its fitted constants, and as candidates the formulas of the plain
front and of the templates in the order and the canonical spelling in which `phase12.compute` passed them (they are
stored in that order in `phase12/arms.jsonl`, so the candidates are read from there and not scored again; scoring
does not enter the report). The verdict is then formed a second time with `distance_full` in place of `distance`
(tau = 0.2, everything else unchanged).
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ARMS_FILE, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.identification import identification_report  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "untrimmed.jsonl"
REPORT = OUT_DIR / "untrimmed.md"
ARM = "c"
TAU = 0.2  # the default of identification_report, which Phase 12 used
IDS = ("grid", "design", "law", "n", "seed")
VERDICTS = ("identified", "weakly identified", "rejected")
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def verdict_of(S: float, critical: float, ar_bound: bool, max_dist: float) -> str:
    """The rule of `identification_report`: rejected; else discordant if a constant's AR interval reaches the bound
    or a formula of the confidence set is more than tau away; else concordant."""
    if S > critical:
        return "rejected"
    return "weakly identified" if ar_bound or max_dist > TAU else "identified"


def work(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    crit = default_criterion(s)
    pool = [c for c in r["candidates"] if ARM_SETS[ARM] & set(c["sets"])]
    sel = r["arms"][ARM]
    rep = identification_report(sel["expr"], [c["expr"] for c in pool], s.X, s.y, crit, seed=r["seed"])
    in_set = [ch for ch in rep.candidates if ch.in_set]
    ar_bound = bool(any(not b for b in rep.ar_bounded))
    max_trim = max((ch.distance for ch in in_set), default=0.0)
    max_full = max((ch.distance_full for ch in in_set), default=0.0)
    out = {k: r[k] for k in IDS}
    out.update(verdict=rep.verdict, S_selected=rep.S_selected, critical=rep.critical, ar_reaches_bound=ar_bound,
               n_in_set=len(in_set), n_checked=len(rep.candidates), max_distance=rep.max_distance,
               max_trimmed=float(max_trim), max_untrimmed=float(max_full),
               n_far_trimmed=sum(ch.distance > TAU for ch in in_set), n_far_untrimmed=sum(ch.distance_full > TAU for ch in in_set),
               verdict_trimmed=verdict_of(rep.S_selected, rep.critical, ar_bound, max_trim),
               verdict_untrimmed=verdict_of(rep.S_selected, rep.critical, ar_bound, max_full),
               in_set=[[ch.expr, ch.S, ch.distance, ch.distance_full] for ch in in_set],
               phase12=dict(verdict=r["diagnostic"]["verdict"], S_selected=r["diagnostic"]["S_selected"],
                            max_distance=r["diagnostic"]["max_distance"], n_in_set=r["diagnostic"]["n_in_set"]),
               secs=time.time() - t0)
    return out


def _safe(r: dict) -> dict:
    try:
        return work(r)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and ARM in r["arms"] and r["diagnostic"]["arm"] == ARM]
    return list({key(r): r for r in rows}.values())


def same(o: dict) -> bool:
    p = o["phase12"]
    close = lambda a, b: (a == b) or abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))  # noqa: E731
    return bool(o["verdict"] == p["verdict"] and o["n_in_set"] == p["n_in_set"] and close(o["S_selected"], p["S_selected"])
                and close(o["max_distance"], p["max_distance"]))


def check(k: int) -> None:
    rows = rows_in()
    ok = True
    for r in rows[:: max(1, len(rows) // k)][:k]:
        o = work(r)
        p = o["phase12"]
        ok &= same(o)
        print(f"{r['grid']:6s} {r['design']} {r['law']:11s} seed={r['seed']}  {o['secs']:5.1f}s  {'same' if same(o) else 'DIFFERENT'}\n"
              f"    now      verdict {o['verdict']!r} S {o['S_selected']!r} max_distance {o['max_distance']!r} n_in_set {o['n_in_set']}\n"
              f"    phase 12 verdict {p['verdict']!r} S {p['S_selected']!r} max_distance {p['max_distance']!r} n_in_set {p['n_in_set']}\n"
              f"    max untrimmed {o['max_untrimmed']:.4f}  AR reaches bound {o['ar_reaches_bound']}  untrimmed verdict {o['verdict_untrimmed']!r}", flush=True)
    print("all reproduced" if ok else "NOT reproduced", flush=True)


def run(workers: int, limit: int | None) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in rows_in() if key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 20 == 0 or i == len(todo) or "error" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s  about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  untrimmed done", flush=True)


# ------------------------------------------------------------------ report


def cnt(xs) -> str:
    xs = [bool(x) for x in xs]
    return f"{sum(xs)}/{len(xs)} ({100 * sum(xs) / len(xs):.1f}%)" if xs else "–"


def report() -> None:
    arms = {key(r): r for r in rows_in()}
    allrows = read(OUT)
    errors = [r for r in allrows if "error" in r]
    rows = list({key(r): r for r in allrows if "error" not in r}.values())
    for r in rows:
        a = arms[key(r)]["arms"][ARM]
        r.update(recovered=bool(a["recovered"]), rel_error=a["rel_error"], coverage=bool(a["coverage"]))
    out: list[str] = []
    w = out.append
    w("# Phase 13: the verdict of the identification report with the distance not trimmed\n")
    w(f"{len(rows)} of the {len(arms)} one-regressor runs of Phase 12 ({len(errors)} errors). Written by `experiments/phase13_untrimmed.py --report` from `phase13/untrimmed.jsonl`.\n")
    w("## What was computed\n")
    w("- For each run the data were drawn again from the run's seed and `identification_report` was called as in `phase12.compute` for arm c: "
      "the selected formula with its fitted constants, the candidates of the plain front and the templates (read from `phase12/arms.jsonl` in the stored order and spelling), "
      "the run's criterion, seed = the run's seed, defaults otherwise (level 0.95, tau = 0.2, bound 10).")
    n_same = sum(same(r) for r in rows)
    w(f"- Reproduction of Phase 12: verdict, n_in_set, S_selected and max_distance (the last two to a relative 1e-9) equal those stored in `diagnostic` in {n_same}/{len(rows)} runs; "
      f"the verdict alone in {sum(r['verdict'] == r['phase12']['verdict'] for r in rows)}/{len(rows)}.")
    w("- Trimmed distance: RMS over the sample of (candidate − selected formula), the 5% largest squared differences dropped, divided by the sd of the selected formula "
      "(floored at 0.1 sd(y)). Untrimmed: the same over the whole sample. Each is taken at the candidate's S minimiser; the maximum is over the candidates the S test does not reject.")
    w(f"- Verdict (both definitions): rejected if S of the selected formula exceeds the critical value; otherwise discordant if the AR interval of a constant reaches the bound "
      f"or a formula of the confidence set is more than tau = {TAU} away; otherwise concordant. Only the distance differs between the two definitions, "
      "so the rejected runs are the same and a run can only move from concordant to discordant.")
    w("- Form recovered, the error (`rel_error`: RMS(f_hat − f0)/sd(f0) on the sample) and \"true form among the candidates\" (`coverage`) are those of arm c in `phase12/arms.jsonl`.\n")

    w("## 1. The two verdicts\n")
    w("| Trimmed (Phase 12) \\ Untrimmed | " + " | ".join(LABEL[v] for v in VERDICTS) + " | Total |")
    w("|---|---|---|---|---|")
    for a in VERDICTS:
        sub = [r for r in rows if r["verdict_trimmed"] == a]
        w(f"| {LABEL[a]} | " + " | ".join(str(sum(r["verdict_untrimmed"] == b for r in sub)) for b in VERDICTS) + f" | {len(sub)} |")
    w("| Total | " + " | ".join(str(sum(r["verdict_untrimmed"] == b for r in rows)) for b in VERDICTS) + f" | {len(rows)} |")
    w("")

    def table(field, groups):
        w("| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |")
        w("|---|---|---|---|---|---|---|")
        for name, rs in groups:
            for v in VERDICTS:
                sub = [r for r in rs if r[field] == v]
                if sub:
                    w(f"| {name} | {LABEL[v]} | {len(sub)} | {cnt(r['recovered'] for r in sub)} | {cnt(r['rel_error'] < 0.1 for r in sub)} | "
                      f"{cnt(r['rel_error'] < 0.2 for r in sub)} | {cnt(r['coverage'] for r in sub)} |")
        w("")

    groups = [("All one-regressor runs", rows)]
    more = [("Laws of the menu (fresh)", [r for r in rows if r["grid"] == "fresh"]),
            ("Laws off the menu (held + random)", [r for r in rows if r["grid"] != "fresh"]),
            ("Strong instruments (all but D5)", [r for r in rows if r["design"] != "D5"])]
    w("## 2. Verdict with the trimmed distance (the definition of Phase 12)\n")
    table("verdict_trimmed", groups)
    w("## 3. Verdict with the untrimmed distance\n")
    table("verdict_untrimmed", groups)
    moved = [r for r in rows if r["verdict_trimmed"] != r["verdict_untrimmed"]]
    w("## 4. The runs whose verdict changes\n")
    w(f"{len(moved)} runs. Form recovered {cnt(r['recovered'] for r in moved)}; within 0.1 sd {cnt(r['rel_error'] < 0.1 for r in moved)}; "
      f"within 0.2 sd {cnt(r['rel_error'] < 0.2 for r in moved)}; true form among the candidates {cnt(r['coverage'] for r in moved)}.\n")
    if moved:
        w("| Grid | Design | n | Form recovered | Within 0.2 sd of f0 |")
        w("|---|---|---|---|---|")
        for g, d in sorted({(r["grid"], r["design"]) for r in moved}):
            sub = [r for r in moved if (r["grid"], r["design"]) == (g, d)]
            w(f"| {g} | {d} | {len(sub)} | {cnt(r['recovered'] for r in sub)} | {cnt(r['rel_error'] < 0.2 for r in sub)} |")
        w("")
    w("## 5. Both definitions by group\n")
    w("### Trimmed\n")
    table("verdict_trimmed", more)
    w("### Untrimmed\n")
    table("verdict_untrimmed", more)
    w("## 6. The parts of the verdict\n")
    acc = [r for r in rows if r["verdict"] != "rejected"]
    w(f"Runs not rejected: {len(acc)}. An AR interval reaches the bound in {cnt(r['ar_reaches_bound'] for r in acc)}; a formula of the confidence set is more than {TAU} away "
      f"by the trimmed distance in {cnt(r['max_trimmed'] > TAU for r in acc)} and by the untrimmed distance in {cnt(r['max_untrimmed'] > TAU for r in acc)}. "
      f"Median of the maximum distance over the confidence set: trimmed {float(np.median([r['max_trimmed'] for r in acc])):.3f}, "
      f"untrimmed {float(np.median([min(r['max_untrimmed'], 1e9) for r in acc])):.3f}.\n")
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} runs)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--check", type=int, default=0)
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    if args.report:
        report()
    elif args.check:
        check(args.check)
    else:
        run(args.workers, args.limit)
