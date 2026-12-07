"""Phase 13: which guard of the S statistic changes a verdict? Twelve runs, each guard removed alone.

    python experiments/phase13_guards.py        # about 10 minutes -> phase13/guards.md

`phase13_conditions.py --part unguarded` computes the report with both guards of the S statistic removed (the
envelope on the function values and the winsorization inside the weight) and finds that many runs reported as
concordant become discordant. Here twelve of those runs, every k-th in the order of phase13/unguarded.jsonl sorted by
(grid, design, law, seed), are computed three times: both guards removed, the envelope removed alone, the cap removed
alone. For each: the verdict, the largest distance between the selected function and a fit in the confidence set,
whether the intervals of the selected constants stop short of the bound, and the size of the set. Not in the
specification of the evaluation.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
warnings.filterwarnings("ignore")
import phase12  # noqa: E402
from phase12 import ARM_SETS, key  # noqa: E402
from phase13_conditions import ARM, default_criterion, identification_report, simulate  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
N_RUNS = 12
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}
VARIANTS = (("both removed", dict(envelope_factor=1e9, cap_factor=1e9)), ("envelope removed", dict(envelope_factor=1e9)),
            ("cap removed", dict(cap_factor=1e9)))


def main() -> None:
    ung = sorted((json.loads(l) for l in (OUT_DIR / "unguarded.jsonl").open()), key=lambda u: (u["grid"], u["design"], u["law"], u["seed"]))
    flips = [u for u in ung if "error" not in u and u["verdict_guarded"] == "identified" and u["verdict"] == "weakly identified"]
    chosen = flips[:: max(1, len(flips) // N_RUNS)][:N_RUNS]
    arms = {key(r): r for r in phase12.read(phase12.ARMS_FILE) if "error" not in r}
    L = ["# Phase 13: the two guards of the S statistic, one at a time\n",
         f"{len(flips)} runs are concordant with the guards and discordant without them (`phase13/unguarded.jsonl`); {len(chosen)} of them, every "
         f"{max(1, len(flips) // N_RUNS)}th in the order (grid, design, law, seed), are computed here with each guard removed alone. "
         "Distance: the largest between the selected function and a fit in the confidence set, in the report's units. "
         "Written by `experiments/phase13_guards.py`.\n",
         "| Run | " + " | ".join(f"{n}: verdict | distance | forms in the set" for n, _ in VARIANTS) + " |",
         "|---|" + "---|---|---|" * len(VARIANTS)]
    n_alone = {n: 0 for n, _ in VARIANTS}
    dists = []
    for u in chosen:
        r = arms[key(u)]
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        crit = default_criterion(s)
        pool = [c["expr"] for c in r["candidates"] if ARM_SETS[ARM] & set(c["sets"])]
        cells = []
        for name, kw in VARIANTS:
            rep = identification_report(r["arms"][ARM]["expr"], pool, s.X, s.y, crit, seed=r["seed"], **kw)
            n_alone[name] += rep.verdict == "identified"
            if name == "both removed":
                dists.append(rep.max_distance)
            cells.append(f"{LABEL[rep.verdict]} | {rep.max_distance:.2f} | {len(rep.formula_set)}")
        L.append(f"| {r['law']}, {r['design']}, seed {r['seed']} | " + " | ".join(cells) + " |")
        print(L[-1], flush=True)
    L.append(f"\nWith both guards removed the largest distance ranges from {min(dists):.2f} to {max(dists):.0f}. Concordant with the envelope removed alone: "
             f"{n_alone['envelope removed']} of {len(chosen)}; with the cap removed alone: {n_alone['cap removed']} of {len(chosen)}.\n")
    (OUT_DIR / "guards.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(L[-1])


if __name__ == "__main__":
    main()
