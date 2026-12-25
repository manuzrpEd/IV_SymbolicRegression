"""Sampling error of the medians drawn in the figures of the first simulation study (post hoc; descriptive).

    python experiments/phase37_figures_se.py     # prints, and writes experiments/phase37/figures_se.md

The figures written by `phase37_figures.py` show medians over 90 samples (over d) or over the samples of a base design
(over n), and no measure of their error. The samples of one law are not independent, so the error is measured by a
bootstrap over laws: the laws of a point are drawn with replacement 2,000 times (seed 20261225), all the samples of a
drawn law are kept, and the median is taken again. Reported: the standard error of the logarithm of the median (a
relative error), for the procedure and for the control-function spline, and for the logarithm of their ratio, at every
point of the two figures; and the largest of each. Nothing here is used by any table.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase37 as P  # noqa: E402  (first: it sets the thread variables)

import numpy as np  # noqa: E402

REPS, SEED = 2000, 20261225
GROUPS = (("A", "listed"), ("B", "in the class, on no list"), ("C", "outside the class"))
METRICS = (("error", "function"), ("elast_rms", "elasticity"))


def med(v: np.ndarray) -> float:
    v = v[~np.isnan(v)]
    return float(np.median(v)) if len(v) else float("nan")


def point(S: list[dict], metric: str, rng) -> dict:
    laws = sorted({r["law"] for r in S})
    by = {name: (P.err([r for r in S if r["law"] == name], "F", metric), P.err([r for r in S if r["law"] == name], "cf", metric)) for name in laws}
    f, c = np.concatenate([by[k][0] for k in laws]), np.concatenate([by[k][1] for k in laws])
    draws = []
    for _ in range(REPS):
        pick = rng.choice(len(laws), len(laws))
        fb, cb = np.concatenate([by[laws[i]][0] for i in pick]), np.concatenate([by[laws[i]][1] for i in pick])
        draws.append((np.log(med(fb)), np.log(med(cb))))
    D = np.array(draws)
    return {"laws": len(laws), "samples": len(S), "F": med(f), "cf": med(c), "se_F": float(np.nanstd(D[:, 0])), "se_cf": float(np.nanstd(D[:, 1])),
            "se_ratio": float(np.nanstd(D[:, 0] - D[:, 1]))}


def main() -> None:
    P.configure()
    R = P.load(False)
    key = "law" if "law" in R[0] else "name"
    for r in R:
        r["law"] = r[key]
    rng = np.random.default_rng(SEED)
    L = ["# Sampling error of the medians of the figures of the first study (post hoc)", "",
         f"Written by `experiments/phase37_figures_se.py` from {len(R)} samples. Bootstrap over laws, {REPS} draws. se: standard error of the "
         "logarithm of the median (a relative error); ratio: procedure over control-function spline.", "",
         "| figure | point | group | error of | laws | samples | procedure | se | spline | se | se of log ratio |", "|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    worst = {"d": [0, 0, 0], "n": [0, 0, 0]}
    axes = {"d": ([1, 2, 3], lambda x, g: P.sub(R, group=g, d=(x,))), "n": ([500, 1000, 2000], lambda x, g: P.sub(R, cells=(f"base{x}",), group=g))}
    for name, (xs, pick) in axes.items():
        for g, gname in GROUPS:
            for metric, mname in METRICS:
                for x in xs:
                    q = point(pick(x, g), metric, rng)
                    L.append(f"| over {name} | {x} | {gname} | {mname} | {q['laws']} | {q['samples']} | {q['F']:.3f} | {q['se_F']:.2f} | {q['cf']:.3f} | {q['se_cf']:.2f} | {q['se_ratio']:.2f} |")
                    if g != "C":
                        worst[name] = [max(a, b) for a, b in zip(worst[name], (q["se_F"], q["se_cf"], q["se_ratio"]))]
    L += ["", "## Largest standard errors, laws in the class (groups listed and on no list)", ""]
    for name in axes:
        L.append(f"- over {name}: procedure {worst[name][0]:.2f}, spline {worst[name][1]:.2f}, log ratio {worst[name][2]:.2f}")
    text = "\n".join(L) + "\n"
    (Path(__file__).parent / "phase37" / "figures_se.md").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
