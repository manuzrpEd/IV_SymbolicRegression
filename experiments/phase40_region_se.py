"""Uncertainty of the numbers on the operating region, with the laws as the clusters.

    python experiments/phase40_region_se.py     # writes experiments/phase40/dev/region_se.md

The samples of the two earlier simulation studies are a few laws, each seen in several designs and with several seeds, so
that the samples are not independent. This program reads the records through `phase40_tables.py` (imported, not changed),
fits nothing, and gives for every ratio of median errors and every coverage rate that the paper quotes the number of laws
behind it and a bootstrap over laws: laws are drawn with replacement within the subset (2,000 draws, seed fixed), all the
samples of a drawn law come with it, and the statistic is computed again. Reported: the 5th and 95th percentiles of the
ratio, and the standard error of a coverage rate in percentage points.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase40_dev_report as R40  # noqa: E402
import phase40_tables as T40  # noqa: E402

OUT = Path(__file__).resolve().parent / "phase40" / "dev" / "region_se.md"
D, B, SEED = "G5_u2", 2000, 20261226
NAME = {"A": "listed", "B": "no list", "C": "outside", "N": "near"}
CELLS = {"37": ("base500", "base1000", "base2000", "weak", "skew"), "38": ("base", "noisy", "weak")}


def by_law(rs: list[dict]) -> dict:
    out: dict = {}
    for r in rs:
        out.setdefault((r["group"], r["d"], r["law"]), []).append(r)  # a law name is used once for each number of regressors
    return out


def ratio(rs: list[dict], key: str) -> float:
    a = T40.med([R40.val(r, D, key) for r in rs] if key != "f" else [R40.val(r, D) for r in rs])
    c = T40.med([R40.val(r, "cf", key) for r in rs] if key != "f" else [R40.val(r, "cf") for r in rs])
    return a / c


def rate(rs: list[dict]) -> float | None:
    s = T40.cover(rs, D)
    return None if not s["n"] else s["k"] / s["n"]


def boot(rs: list[dict], stat, rng) -> tuple[int, np.ndarray]:
    laws = by_law(rs)
    names = sorted(laws)
    v = []
    for _ in range(B):
        draw = [x for i in rng.integers(0, len(names), len(names)) for x in laws[names[i]]]
        s = stat(draw)
        if s is not None and np.isfinite(s):
            v.append(s)
    return len(names), np.asarray(v)


def main() -> None:
    rng = np.random.default_rng(SEED)
    L = ["# The operating region: uncertainty with the laws as clusters", "",
         f"Written by `experiments/phase40_region_se.py` from the records of the two earlier simulation studies ({B} draws of laws, seed {SEED}). "
         "Ratio: median error of the procedure over that of the control-function spline; in brackets the 5th and 95th percentiles over draws of laws. "
         "Coverage: of the interval of the procedure for the elasticity at the median point; the standard error is over draws of laws, in percentage points.", ""]
    for design, title in (("37", "First study"), ("38", "Second study")):
        data = T40.holds(design)
        L += [f"## {title}: ratios of median errors", "", "| laws | subset | laws | samples | function | elasticity |", "|---|---|---:|---:|---|---|"]
        for g in sorted({r["group"] for r in data}):
            rs_g = [r for r in data if r["group"] == g]
            subsets = [("all designs in which the condition holds", rs_g)] + [(f"d = {d}", [r for r in rs_g if r["d"] == d]) for d in (1, 2, 3)]
            subsets += [(c, [r for r in rs_g if r["cell"] == c]) for c in CELLS[design]]
            for label, rs in subsets:
                if not rs:
                    continue
                cells = []
                for key in ("f", "elast_rms"):
                    n_l, v = boot(rs, lambda x, k=key: ratio(x, k), rng)
                    cells.append(f"{ratio(rs, key):.2f} [{np.percentile(v, 5):.2f}, {np.percentile(v, 95):.2f}]")
                L.append(f"| {NAME[g]} | {label} | {n_l} | {len(rs)} | {cells[0]} | {cells[1]} |")
        L += ["", f"## {title}: coverage", "", "| laws | subset | laws | intervals | coverage | s.e. over laws | binomial s.e. |", "|---|---|---:|---:|---:|---:|---:|"]
        groups = sorted({r["group"] for r in data})
        sets = [("listed and no list", "all designs in which the condition holds", [r for r in data if r["group"] in "AB"])]
        for g in groups:
            rs_g = [r for r in data if r["group"] == g]
            sets.append((NAME[g], "all designs in which the condition holds", rs_g))
            sets += [(NAME[g], c, [r for r in rs_g if r["cell"] == c]) for c in CELLS[design]]
        for name, label, rs in sets:
            s = T40.cover(rs, D) if rs else {"n": 0}
            if not s["n"]:
                continue
            p = s["k"] / s["n"]
            n_l, v = boot(rs, rate, rng)
            L.append(f"| {name} | {label} | {n_l} | {s['n']} | {100 * p:.1f}% | {100 * v.std(ddof=1):.1f} | {100 * np.sqrt(p * (1 - p) / s['n']):.1f} |")
        L.append("")
    OUT.write_text("\n".join(L), encoding="utf-8", newline="\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
