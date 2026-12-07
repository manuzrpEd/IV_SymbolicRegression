"""Phase 13: the candidates of four searches pooled. A remedy for the variation of the search?

    python experiments/phase13_union.py --workers 2      # resumable -> phase13/union.jsonl
    python experiments/phase13_union.py --report         # -> phase13/union.md

`phase13_reruns.py` searched the data of 152 one-regressor runs of Phase 12 three more times and found that the
selected form varies between executions. Here the fronts of the four executions of each run (the search of
Phase 12 and the three repetitions) are pooled into one candidate set, together with the templates, and that set
is scored as the method scores: `phase12.compute` with the pooled front as the plain front, an empty distilled
front and an empty library path, so that the refit, the pilot weight, the criterion and the identification report
are those of arm c. Nothing is searched.

The report compares, on the same 152 runs, the outcome of one search (the search of Phase 12, and the mean over
the four executions) with the outcome of the pooled set. Not in the specification of the evaluation.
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
import phase12  # noqa: E402
from phase12 import ARMS_FILE, ID_KEYS, RUNS, key, read  # noqa: E402
from phase13_reruns import RERUN_ARMS, RERUNS, subset  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "union.jsonl"
REPORT = OUT_DIR / "union.md"
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def task(rec: dict) -> dict:
    warnings.filterwarnings("ignore")
    ids = {k: rec[k] for k in ID_KEYS}
    try:
        phase12.library_path_candidates = lambda *a, **k: []
        out = phase12.compute(dict(rec, fronts={"plain": {"exprs": rec["pooled"]}, "distill": {"exprs": []}}))
        c = out["arms"]["c"]
        assert out["diagnostic"]["arm"] == "c"
        return ids | dict(n_pooled=len(rec["pooled"]), n_candidates=c["n_candidates"], coverage=c["coverage"], found=c["found"],
                          expr=c["expr"], recovered=c["recovered"], rel_error=c["rel_error"], verdict=out["diagnostic"]["verdict"],
                          n_in_set=out["diagnostic"]["n_in_set"], secs=out["secs"])
    except Exception:
        return ids | {"error": traceback.format_exc()}


def run_all(workers: int, limit: int | None) -> None:
    first = {key(r): r for r in read(RUNS) if not r["errors"]}
    more: dict[tuple, list] = {}
    for r in read(RERUNS):
        if not r["errors"]:
            more.setdefault(key(r), []).append(r)
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = []
    for u in subset():
        k = key(u)
        if k in done:
            continue
        assert len(more[k]) == 3, k
        pooled = list(dict.fromkeys(e for r in [first[k]] + sorted(more[k], key=lambda r: r["r"]) for e in r["fronts"]["plain"]["exprs"]))
        todo.append({kk: first[k][kk] for kk in ID_KEYS} | dict(pooled=pooled))
    todo = todo[:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(task, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 10 == 0 or i == len(todo) or "error" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s  about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done", flush=True)


def report() -> None:
    un = {key(r): r for r in read(OUT) if "error" not in r}
    a0 = {key(r): r for r in read(ARMS_FILE) if "error" not in r}
    rr: dict[tuple, list] = {}
    for r in read(RERUN_ARMS):
        if "error" not in r:
            rr.setdefault(key(r), []).append(r)
    keys = [key(u) for u in subset() if key(u) in un]
    groups = {"All": keys, "Textbook laws": [k for k in keys if k[0] == "fresh"], "Held-out laws": [k for k in keys if k[0] == "held"],
              "Random laws": [k for k in keys if k[0] == "random"]}

    def one(k):  # the search of Phase 12
        a = a0[k]
        return dict(recovered=a["arms"]["c"]["recovered"], rel_error=a["arms"]["c"]["rel_error"], verdict=a["diagnostic"]["verdict"],
                    coverage=a["arms"]["c"]["coverage"], sieve=a["sieve"]["rel_error"], n=a["arms"]["c"]["n_candidates"])

    def stats(rows):
        n = len(rows)
        conc = [r for r in rows if r["verdict"] == "identified"]
        return dict(n=n, cov=sum(r["coverage"] for r in rows), rec=sum(r["recovered"] for r in rows),
                    med=float(np.median([r["rel_error"] for r in rows])), closer=sum(r["rel_error"] < r["sieve"] for r in rows),
                    conc=len(conc), c01=sum(r["rel_error"] <= 0.1 for r in conc), c02=sum(r["rel_error"] <= 0.2 for r in conc),
                    rej=sum(r["verdict"] == "rejected" for r in rows))

    def pct(a, b):
        return f"{a}/{b} ({100 * a / b:.0f}%)" if b else "–"

    L = [f"# Phase 13: the candidates of four searches pooled\n",
         f"{len(keys)} one-regressor runs of Phase 12 (the subset of `phase13_reruns.py`). \"One search\" is the search of Phase 12; "
         "\"pooled\" selects from the fronts of the four executions together, plus the templates, with the refit, the criterion and "
         "the report of the method. Written by `experiments/phase13_union.py --report`. Not in the specification of the evaluation.\n",
         "| Runs | Candidates | N | True form among candidates | Form recovered | Median error | Closer than the sieve | Concordant | within 0.1 | within 0.2 | Rejected |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, ks in groups.items():
        if not ks:
            continue
        for label, rows in (("one search", [one(k) for k in ks]),
                            ("pooled", [dict(un[k], sieve=a0[k]["sieve"]["rel_error"]) for k in ks])):
            s = stats(rows)
            L.append(f"| {name} | {label} | {s['n']} | {pct(s['cov'], s['n'])} | {pct(s['rec'], s['n'])} | {s['med']:.3f} | {pct(s['closer'], s['n'])} | "
                     f"{s['conc']} | {pct(s['c01'], s['conc'])} | {pct(s['c02'], s['conc'])} | {s['rej']} |")
    ncand1 = float(np.median([one(k)["n"] for k in keys]))
    ncandu = float(np.median([un[k]["n_candidates"] for k in keys]))
    L.append(f"\nMedian number of candidates: {ncand1:.0f} with one search, {ncandu:.0f} pooled.\n")
    # agreement of the pooled outcome with the four single outcomes
    same_form = sum(un[k]["found"] in {a0[k]["arms"]["c"]["found"]} | {r["found"] for r in rr.get(k, [])} for k in keys)
    v1 = [a0[k]["diagnostic"]["verdict"] for k in keys]
    vu = [un[k]["verdict"] for k in keys]
    L.append(f"The pooled selection is the selection of one of the four executions in {pct(same_form, len(keys))} of runs "
             "(it is always a candidate of one of them or a template).\n")
    L.append("Verdict with one search (rows) against the pooled verdict (columns):\n")
    L.append("| | concordant | discordant | rejected |\n|---|---|---|---|")
    for a in LABEL:
        L.append(f"| {LABEL[a]} | " + " | ".join(str(sum(x == a and y == b for x, y in zip(v1, vu))) for b in LABEL) + " |")
    worse = sum(un[k]["rel_error"] > a0[k]["arms"]["c"]["rel_error"] + 0.02 for k in keys)
    better = sum(un[k]["rel_error"] < a0[k]["arms"]["c"]["rel_error"] - 0.02 for k in keys)
    L.append(f"\nError of the pooled selection against that of the one search: lower by more than 0.02 in {better} runs, higher by more than 0.02 in {worse}.\n")
    L.append(f"Scoring time of the pooled set: median {float(np.median([un[k]['secs']['score'] + un[k]['secs']['S'] for k in keys])):.0f} s per run.\n")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--report", action="store_true")
    args = ap.parse_args()
    if args.report:
        report()
    else:
        run_all(args.workers, args.limit)


if __name__ == "__main__":
    main()
