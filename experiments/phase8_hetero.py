"""Phase 8, part 2: scalar common scale or pilot robust weight? A design with conditionally heteroskedastic errors.

    python experiments/phase8_hetero.py --part search [--limit N]   # PySR; resumable -> phase8/runs-hetero.jsonl
    python experiments/phase8_hetero.py --part analyze --workers 8  # five statistics per run -> phase8/hetero.jsonl
    python experiments/phase8_hetero.py --part report               # -> phase8/hetero.md

In designs D1-D6 the error is homoskedastic given the instrument, so the saved runs cannot tell a scalar scale
(n Q_s / sigma_hat^2) from a robust weight matrix estimated on a pilot fit: both are the efficient weight there.
Here the error of D1 is scaled by exp(het Z - het^2): E[u | Z] = 0 still holds, the unconditional variance is
unchanged, and Var(u | Z) rises with Z by a factor exp(4 het) between Z = -1 and Z = 1 (7.4 at het = 0.5, 55 at
het = 1). The scalar scale is then the wrong weight and the pilot robust weight is the efficient one.

Cells: D1 in the strong-endogeneity setting (pi = 0.7, rho = 1.2), where the n-scaling runs showed the statistics
apart; power and log laws; n = 1000 and 2000; het = 0, 0.5, 1; seeds 0-29. Candidates: plain PySR and PySR
distilled from the sieve-2SLS curve, with the Phase 2-6 budget, plus the library path. The statistics, penalties
and tie rules are those of phase8_commonscale.py, whose `analyze` is called on each run.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from phase4 import STRONG  # noqa: E402
from phase8_commonscale import ID, OUT_DIR, STAT_LABEL, STATS, _safe  # noqa: E402

RUNS = OUT_DIR / "runs-hetero.jsonl"
ANALYSIS = OUT_DIR / "hetero.jsonl"
REPORT = OUT_DIR / "hetero.md"
HETS = (0.0, 0.5, 1.0)
LAWS = ("power", "log")
NS = (1000, 2000)
SEEDS = 30


def units():
    # Seeds are the outer loop, so an interrupted job leaves every cell with the same number of seeds.
    for seed in range(SEEDS):
        for het in HETS:
            for law in LAWS:
                for n in NS:
                    yield dict(grid="hetero", design="D1", law=law, n=n, seed=seed, setting=f"strong_het{het:g}",
                               params=dict(STRONG, het=het), ops="default", gens=["plain", "distill"])


def key(r: dict) -> tuple:
    return (r["law"], r["n"], r["seed"], r["setting"])


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


def search(limit: int | None) -> None:
    from phase4 import run

    done = {key(r) for r in read(RUNS) if not r["errors"]}
    todo = [u for u in units() if key(u) not in done][:limit]
    print(f"{len(todo)} runs to do", flush=True)
    for i, u in enumerate(todo, 1):
        t = time.time()
        rec = run(u)
        with RUNS.open("a") as f:
            f.write(json.dumps(rec) + "\n")
        errs = f" errors: {sorted(rec['errors'])}" if rec["errors"] else ""
        print(f"[{i}/{len(todo)}] {u['setting']:14s} {u['law']:6s} n={u['n']:<5d} seed={u['seed']:2d} {time.time() - t:5.0f}s{errs}", flush=True)
    print("search done", flush=True)


def analyze(workers: int) -> None:
    runs = {key(r): r for r in read(RUNS) if not r["errors"]}  # the last record of a rerun unit wins
    done = {key(r) for r in read(ANALYSIS) if "error" not in r}
    todo = [r for k, r in runs.items() if k not in done]
    print(f"{len(todo)} runs to analyze", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            out = fut.result()
            with ANALYSIS.open("a") as f:
                f.write(json.dumps(out) + "\n")
            if i % 20 == 0 or i == len(todo):
                print(f"[{i}/{len(todo)}] {time.time() - t0:6.0f}s{' ERROR' if 'error' in out else ''}", flush=True)
    print("analysis done", flush=True)


def report() -> None:
    rows = {key(r): r for r in read(ANALYSIS) if "error" not in r}.values()
    cells = defaultdict(list)
    for r in rows:
        cells[(r["params"]["het"], r["law"], r["n"])].append(r)

    def pct(rs, f):
        return f"{100 * np.mean([f(r) for r in rs]):.0f}%" if rs else "–"

    def table(pen: str, rows_of) -> list[str]:
        L = ["| het | Law | n | Runs | True form a candidate | " + " | ".join(STATS) + " |", "|---|---|---|---|---|" + "---|" * len(STATS)]
        for label, rs in rows_of:
            L.append(f"| {label} | {len(rs)} | {pct(rs, lambda r: r['coverage']['pooled'])} | "
                     + " | ".join(pct(rs, lambda r, s=s: r["select"]["pooled"][f"{s}_{pen}"]["recovered"]) for s in STATS) + " |")
        return L

    by_cell = [(f"{h:g} | {law} | {n}", cells[(h, law, n)]) for h in HETS for law in LAWS for n in NS]
    by_het = [(f"{h:g} | all | all", [r for (hh, _, _), rs in cells.items() if hh == h for r in rs]) for h in HETS]
    L = ["# Phase 8, part 2: conditionally heteroskedastic errors", "",
         "D1, strong-endogeneity setting, errors scaled by exp(het Z - het^2). Pooled candidates (plain PySR, distilled PySR,",
         "library path). Share of runs whose selected formula has the true form. Statistics:", ""]
    L += [f"- `{s}`: {STAT_LABEL[s]}" for s in STATS]
    L += ["", "## BIC + structure (w = 0.5)", ""] + table("s05", by_het + by_cell)
    L += ["", "## BIC without the structure term", ""] + table("bic", by_het + by_cell)

    L += ["", "## Wrong candidates that beat the true form under BIC, mean per run", "",
          "| het | " + " | ".join(STATS) + " |", "|---|" + "---|" * len(STATS)]
    for h in HETS:
        rs = [r for (hh, _, _), v in cells.items() if hh == h for r in v]
        L.append(f"| {h:g} | " + " | ".join(f"{np.mean([r['beaters']['pooled'][s] for r in rs]):.2f}" if rs else "–" for s in STATS) + " |")

    L += ["", "## Error of the selected formula (median relative RMSE, BIC + structure)", "",
          "| het | " + " | ".join(STATS) + " |", "|---|" + "---|" * len(STATS)]
    for h in HETS:
        rs = [r for (hh, _, _), v in cells.items() if hh == h for r in v]
        L.append(f"| {h:g} | " + " | ".join(f"{np.median([r['select']['pooled'][f'{s}_s05']['rel_error'] for r in rs]):.3f}" if rs else "–"
                                               for s in STATS) + " |")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {REPORT} ({len(list(rows))} runs)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["search", "analyze", "report"])
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    assert set(ID) <= {"grid", "design", "law", "n", "seed", "setting", "params", "ops"}
    {"search": lambda: search(args.limit), "analyze": lambda: analyze(args.workers), "report": report}[args.part]()


if __name__ == "__main__":
    main()
