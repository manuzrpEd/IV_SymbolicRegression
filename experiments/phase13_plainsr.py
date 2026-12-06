"""Phase 13: the squared-error search with its own pick, on the runs of Phase 12.

The paper's premise is that symbolic regression selected by fit estimates the conditional mean and not the structural
function. Phase 12 saved, for every run, the formula that PySR itself picks from its squared-error front
(`fronts.plain.pick` in `phase12/runs.jsonl`: PySR's default "best" rule, with the constants fitted by least squares).
This script scores that formula against the law, with the outcomes of Phase 12 (form recovered; RMS error over the
sample in standard deviations of the law), next to the method and the sieve curve of the same run. No search is run.

    python experiments/phase13_plainsr.py            # about two minutes; writes phase13/plainsr.jsonl and plainsr.md
"""
from __future__ import annotations

import json
import statistics
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase12 import ARMS_FILE, RUNS, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.metrics import relative_error  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "plainsr.jsonl"
REPORT = OUT_DIR / "plainsr.md"
IDS = ("grid", "design", "law", "n", "seed")


def main() -> None:
    warnings.filterwarnings("ignore")
    arms = {key(r): r for r in read(ARMS_FILE) if "error" not in r}
    runs = list({key(r): r for r in read(RUNS) if not r["errors"]}.values())
    rows = []
    for i, r in enumerate(runs, 1):
        a = arms.get(key(r))
        if a is None:
            continue
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        pick = r["fronts"]["plain"]["pick"]
        rr = form_recovered(pick, s.law, s.X)
        arm = "c" if "c" in a["arms"] else "p"
        out = {k: r[k] for k in IDS}
        out.update(d=a["d"], pick=pick, recovered=bool(rr.recovered), rel_error=relative_error(pick, s.law, s.X),
                   method_recovered=bool(a["arms"][arm]["recovered"]), method_error=a["arms"][arm]["rel_error"],
                   sieve_error=(a.get("sieve") or {}).get("rel_error"))
        rows.append(out)
        if i % 100 == 0:
            print(i, flush=True)
    OUT_DIR.mkdir(exist_ok=True)
    OUT.write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")

    def line(name, rs):
        if not rs:
            return None
        n = len(rs)
        med = lambda k: statistics.median(r[k] for r in rs)  # noqa: E731
        closer = sum(r["method_error"] < r["rel_error"] for r in rs)
        return (f"| {name} | {n} | {sum(r['recovered'] for r in rs)} ({100 * sum(r['recovered'] for r in rs) / n:.0f}%) | "
                f"{sum(r['method_recovered'] for r in rs)} ({100 * sum(r['method_recovered'] for r in rs) / n:.0f}%) | "
                f"{med('rel_error'):.3f} | {med('method_error'):.3f} | {med('sieve_error'):.3f} | {closer} ({100 * closer / n:.0f}%) | "
                f"{sum(r['rel_error'] <= 0.2 for r in rs)} ({100 * sum(r['rel_error'] <= 0.2 for r in rs) / n:.0f}%) | "
                f"{sum(r['method_error'] <= 0.2 for r in rs)} ({100 * sum(r['method_error'] <= 0.2 for r in rs) / n:.0f}%) |")

    one = [r for r in rows if r["d"] == 1]
    groups = [("All runs with one regressor", one),
              ("Textbook laws, D1", [r for r in one if r["grid"] == "fresh" and r["design"] == "D1"]),
              ("Textbook laws, D2", [r for r in one if r["grid"] == "fresh" and r["design"] == "D2"]),
              ("Textbook laws, D3", [r for r in one if r["grid"] == "fresh" and r["design"] == "D3"]),
              ("Textbook laws, D5 (weak instrument)", [r for r in one if r["grid"] == "fresh" and r["design"] == "D5"]),
              ("Held-out laws, D1", [r for r in one if r["grid"] == "held"]),
              ("Random laws, D1", [r for r in one if r["grid"] == "random" and r["design"] == "D1"]),
              ("Random laws, D9", [r for r in one if r["grid"] == "random" and r["design"] == "D9"]),
              ("Two regressors", [r for r in rows if r["d"] == 2])]
    lines = ["# Phase 13: the squared-error search with its own pick (PySR's default rule), on the runs of Phase 12", "",
             f"{len(rows)} runs. The pick is `fronts.plain.pick` of `phase12/runs.jsonl`, with the constants PySR fitted by least squares. "
             "Errors are RMS(f_hat - f0)/sd(f0) over the sample. \"Method\" is the squared-error front plus templates, selected by the "
             "moment criterion (for two regressors, the front alone).", "",
             "| Runs | N | Form recovered, own pick | Form recovered, method | Median error, own pick | Median error, method | "
             "Median error, sieve | Method closer than own pick | Own pick within 0.2 | Method within 0.2 |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    lines += [x for x in (line(n, rs) for n, rs in groups) if x]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
