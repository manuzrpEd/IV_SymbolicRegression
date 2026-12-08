"""The exploration that preceded Phase 15: the control-function check on the saved runs of Phases 12 and 14.

    python experiments/phase15_exploration.py --workers 3   # no search -> phase15/exploration.jsonl, exploration.md

This is not a pre-specified analysis. The check (`symiv.reduced_form.control_function_deviation`), its spline
dimensions and the threshold 0.10 were chosen while looking at these runs, and the counts below are the ones that
the specification of Phase 15 quotes. Phase 15 is the test of the rule on new laws and new samples. The script
recomputes the deviation for the selected formula of every one-regressor run of the two evaluations from the
records of their candidates (`phase12/arms.jsonl`, `phase14/arms.jsonl`) and the regenerated sample.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).parent
OUT = ROOT / "phase15" / "exploration.jsonl"
THRESHOLDS = (0.05, 0.10, 0.15, 0.20)


def task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    import phase12  # noqa: F401  (registers the random laws of Phase 12)
    import phase14  # noqa: F401  (registers the laws of Phase 14)
    from symiv.dgp import simulate
    from symiv.expressions import parametrize
    from symiv.reduced_form import control_function_deviation

    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    f = parametrize(r["arms"]["c"]["expr"], 1)
    fx, f0 = f(s.X), s.law(s.X)
    err = float(np.sqrt(np.mean((fx - f0) ** 2)) / f0.std()) if np.all(np.isfinite(fx)) else float("inf")
    return dict(phase=r["phase"], grid=r.get("grid", ""), design=r["design"], law=r["law"], n=r["n"], seed=r["seed"],
                params=r["params"], verdict=r["diagnostic"]["verdict"], recovered=bool(r["arms"]["c"]["recovered"]), error=err,
                check=control_function_deviation(f, s.X, s.y, s.Z))


def runs() -> list[dict]:
    rows = []
    for phase in (12, 14):
        for line in (ROOT / f"phase{phase}" / "arms.jsonl").open(encoding="utf-8"):
            r = json.loads(line)
            if not isinstance(r.get("arms"), dict) or "c" not in r["arms"] or r.get("d", 1) != 1:
                continue
            r.pop("candidates", None)
            rows.append(dict(r, phase=phase))
    return rows


def summary(rows: list[dict]) -> str:
    out = ["# The control-function check on the runs of Phases 12 and 14 (exploratory)\n",
           "Written by `experiments/phase15_exploration.py`. The rule was chosen on these runs; Phase 15 tests it on new ones. "
           "For each group: the runs that the report calls concordant and, for a threshold on the deviation, those that the amended "
           "verdict keeps and how many of them have a selected function within 0.1 and 0.2 sd of the law.\n",
           "| Runs | N | Rule | Concordant | within 0.1 | within 0.2 | farther than 0.2 |", "|---|---|---|---|---|---|---|"]
    groups = (("Phase 12, one regressor", [r for r in rows if r["phase"] == 12]),
              ("Phase 14, laws outside the class, n = 2,000", [r for r in rows if r["phase"] == 14 and r["grid"] == "out" and r["n"] == 2000]),
              ("Phase 14, laws outside the class, n = 8,000", [r for r in rows if r["phase"] == 14 and r["grid"] == "out" and r["n"] == 8000]),
              ("Phase 14, new laws inside the class", [r for r in rows if r["phase"] == 14 and r["grid"] == "new"]))
    for name, rs in groups:
        c = [r for r in rs if r["verdict"] == "identified"]
        rules = [("report alone", c)] + [(f"deviation <= {t:.2f}", [r for r in c if r["check"]["dev"] <= t]) for t in THRESHOLDS]
        rules.append(("Wald test, p >= 0.05", [r for r in c if r["check"]["p"] >= 0.05]))
        for rule, k in rules:
            w1, w2 = sum(r["error"] <= 0.1 for r in k), sum(r["error"] <= 0.2 for r in k)
            out.append(f"| {name} | {len(rs)} | {rule} | {len(k)} | {w1} | {w2} | {len(k) - w2} |")
    out += ["", "Runs of Phase 12 in which the form is recovered, and the Wald test at the 5% level:\n",
            "| Design | Form recovered | Test rejects |", "|---|---|---|"]
    for d in sorted({r["design"] for r in rows if r["phase"] == 12}):
        rec = [r for r in rows if r["phase"] == 12 and r["design"] == d and r["recovered"]]
        if rec:
            out.append(f"| {d} | {len(rec)} | {sum(r['check']['p'] < 0.05 for r in rec)} |")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    todo = runs()
    print(len(todo), "runs", flush=True)
    with ProcessPoolExecutor(a.workers) as pool, OUT.open("w", encoding="utf-8") as fo:
        res = []
        for i, o in enumerate(pool.map(task, todo, chunksize=8), 1):
            fo.write(json.dumps(o) + "\n")
            res.append(o)
            if i % 200 == 0:
                print(i, flush=True)
    text = summary(res)
    (ROOT / "phase15" / "exploration.md").write_text(text, encoding="utf-8")
    print(text)
    print("exploration done", flush=True)
