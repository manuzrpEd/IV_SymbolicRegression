"""Phase 13: the identification report for the pool on the one-regressor runs of Phase 12.

Phase 12 computed the report for the method's candidate set only (arm c: squared-error front plus templates). The
verdict depends on the candidate set, since more candidates leave more competitors in the confidence set. This script
computes the report for the pool of four sources (arm a) on the same 688 runs, from the candidates stored in
`phase12/arms.jsonl` and the data drawn again from each run's seed. No search is run.

    python experiments/phase13_poolreport.py --workers 2     # about two hours; resumable
    python experiments/phase13_poolreport.py --report        # writes experiments/phase13/poolreport.md
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ARMS_FILE, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.identification import identification_report  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "poolreport.jsonl"
REPORT = OUT_DIR / "poolreport.md"
ARM = "a"
TAU = 0.2
IDS = ("grid", "design", "law", "n", "seed")
VERDICTS = ("identified", "weakly identified", "rejected")
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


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
    max_full = max((ch.distance_full for ch in in_set), default=0.0)
    untrimmed = "rejected" if rep.S_selected > rep.critical else ("weakly identified" if ar_bound or max_full > TAU else "identified")
    out = {k: r[k] for k in IDS}
    out.update(verdict=rep.verdict, verdict_untrimmed=untrimmed, S_selected=rep.S_selected, critical=rep.critical,
               n_in_set=len(in_set), n_candidates=len(pool), max_distance=rep.max_distance, max_untrimmed=float(max_full),
               recovered=bool(sel["recovered"]), rel_error=sel["rel_error"], coverage=bool(sel["coverage"]),
               verdict_method=r["diagnostic"]["verdict"], same_selection=bool(sel["expr"] == r["arms"]["c"]["expr"]),
               secs=time.time() - t0)
    return out


def _safe(r: dict) -> dict:
    try:
        return work(r)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and ARM in r["arms"] and r["diagnostic"]["arm"] == "c"]
    return list({key(r): r for r in rows}.values())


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
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  poolreport done", flush=True)


def cnt(xs) -> str:
    xs = [bool(x) for x in xs]
    return f"{sum(xs)}/{len(xs)} ({100 * sum(xs) / len(xs):.0f}%)" if xs else "–"


def report() -> None:
    allrows = read(OUT)
    rows = list({key(r): r for r in allrows if "error" not in r}.values())
    out: list[str] = []
    w = out.append
    w("# Phase 13: the identification report for the pool (four sources) on the one-regressor runs of Phase 12\n")
    w(f"{len(rows)} runs ({sum('error' in r for r in allrows)} errors). Written by `experiments/phase13_poolreport.py --report`.\n")
    groups = [("All one-regressor runs", rows),
              ("Textbook laws, strong instruments", [r for r in rows if r["grid"] == "fresh" and r["design"] != "D5"]),
              ("Textbook laws, weak instrument", [r for r in rows if r["grid"] == "fresh" and r["design"] == "D5"]),
              ("Held-out laws", [r for r in rows if r["grid"] == "held"]),
              ("Random laws", [r for r in rows if r["grid"] == "random"])]
    for title, field in (("## 1. Verdict of the pool's report (trimmed distance, as the report computes it)\n", "verdict"),
                         ("## 2. The same with the untrimmed distance\n", "verdict_untrimmed")):
        w(title)
        w("| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |")
        w("|---|---|---|---|---|---|---|")
        for name, rs in groups:
            for v in VERDICTS:
                sub = [r for r in rs if r[field] == v]
                if sub:
                    w(f"| {name} | {LABEL[v]} | {len(sub)} | {cnt(r['recovered'] for r in sub)} | {cnt(r['rel_error'] <= 0.1 for r in sub)} | "
                      f"{cnt(r['rel_error'] <= 0.2 for r in sub)} | {cnt(r['coverage'] for r in sub)} |")
        w("")
    w("## 3. The pool's verdict against the method's on the same run\n")
    w("| Method \\ Pool | " + " | ".join(LABEL[v] for v in VERDICTS) + " | Total |")
    w("|---|---|---|---|---|")
    for a in VERDICTS:
        sub = [r for r in rows if r["verdict_method"] == a]
        w(f"| {LABEL[a]} | " + " | ".join(str(sum(r["verdict"] == b for r in sub)) for b in VERDICTS) + f" | {len(sub)} |")
    w("")
    conc = [r for r in rows if r["verdict"] == "identified"]
    w(f"Same selected formula as the method in {cnt(r['same_selection'] for r in rows)} of runs. "
      f"Median number of candidates {sorted(r['n_candidates'] for r in rows)[len(rows) // 2]}; "
      f"median number of other candidates in the confidence set, concordant runs: {sorted(r['n_in_set'] for r in conc)[len(conc) // 2] if conc else '–'}. "
      f"Concordant runs with no other candidate in the set: {sum(r['n_in_set'] == 0 for r in conc)}.\n")
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    report() if a.report else run(a.workers, a.limit)
