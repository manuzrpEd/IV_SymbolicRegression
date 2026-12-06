"""Phase 13: form recovery under other weights of the structure term, on the runs of Phase 12.

The selection criterion is J + p ln n + w * nodes * ln(m), with w = 0.5 fixed in development and m the number of
operators and symbols. `phase12/arms.jsonl` stores, for every candidate of every run, its score at w = 0.5, its number
of nodes, its number of constants and whether it has the form of the law, so the selection can be made again at any w
without refitting: score(w) = score(0.5) + (w - 0.5) * nodes * ln(m), ties broken by constants and then nodes as in
Phase 12. Only recovery of the form can be recounted this way: the error of the selected function was stored for the
selection at w = 0.5 only.

    python experiments/phase13_weight.py            # seconds; writes phase13/weight.md
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401
from phase12 import ARM_SETS, ARMS_FILE, key, read  # noqa: E402

from symiv.selection import N_OPERATORS  # noqa: E402

REPORT = Path(__file__).parent / "phase13" / "weight.md"
WEIGHTS = (0.0, 0.25, 0.5, 1.0, 2.0)
ARMS = (("c", "Method (squared-error front and templates)"), ("a", "Pool (four sources)"))


def recovered(r: dict, arm: str, w: float) -> bool | None:
    pool = [c for c in r["candidates"] if ARM_SETS[arm] & set(c["sets"]) and math.isfinite(c["score"])]
    if not pool:
        return None
    lm = math.log(N_OPERATORS + r["d"])
    best = min(pool, key=lambda c: (c["score"] + (w - 0.5) * c["nodes"] * lm, c["p"], c["nodes"]))
    return bool(best["recovered"])


def main() -> None:
    rows = list({key(r): r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1}.values())
    groups = [("Textbook laws, strong instruments", [r for r in rows if r["grid"] == "fresh" and r["design"] != "D5"]),
              ("Textbook laws, weak instrument", [r for r in rows if r["grid"] == "fresh" and r["design"] == "D5"]),
              ("Held-out laws", [r for r in rows if r["grid"] == "held"]),
              ("Random laws", [r for r in rows if r["grid"] == "random"]),
              ("All runs with one regressor", rows)]
    out = ["# Phase 13: form recovery under other weights of the structure term", "",
           f"{len(rows)} one-regressor runs of Phase 12. Selection made again from the stored candidates at each weight w of the structure term "
           "(0.5 is the weight of the method); no refit. Percent of runs in which the selected formula has the form of the law. "
           "Written by `experiments/phase13_weight.py`.", ""]
    for arm, name in ARMS:
        check = sum(bool(recovered(r, arm, 0.5)) == bool(r["arms"][arm]["recovered"]) for r in rows)
        out += [f"**{name}.** At w = 0.5 the recount agrees with the stored selection in {check} of {len(rows)} runs.", "",
                "| Runs | N | " + " | ".join(f"w = {w:g}" for w in WEIGHTS) + " |", "|---|---|" + "---|" * len(WEIGHTS)]
        for g, rs in groups:
            cells = []
            for w in WEIGHTS:
                k = sum(bool(recovered(r, arm, w)) for r in rs)
                cells.append(f"{k} ({100 * k / len(rs):.0f}%)")
            out.append(f"| {g} | {len(rs)} | " + " | ".join(cells) + " |")
        out.append("")
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    main()
