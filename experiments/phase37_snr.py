"""Phase 37, post hoc: the results by the signal-to-noise ratio of the law.

    python experiments/phase37_snr.py     # -> experiments/phase37/snr.md, paper/tables/supp_snr.tex

Written after the results of Phase 37 had been read. The laws were kept if their sd on the reference sample of the generator
was between 0.3 and 6, while the error u has the same variance, rho^2 + sigma^2 = 0.89, in every design, so the ratio of
signal to noise varies across laws; the errors are in units of the sd of the law. The ratio of a law here is sd_ref / sqrt(0.89),
sd_ref the sd of the law on that reference sample (experiments/phase37/laws.json). Within each group the 18 laws are split into
thirds by this ratio (six laws each), and the results of the five designs in which the condition holds are given by third.
Describes; tests nothing.
"""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables)

import numpy as np  # noqa: E402

P37.configure()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SD_U = float(np.sqrt(0.8**2 + 0.5**2))
NAMES = {"A": "Listed", "B": "On no list", "C": "Outside"}


def snr_of_laws() -> dict:
    laws = json.loads((P37.OUT_DIR / "laws.json").read_text(encoding="utf-8"))["laws"]
    return {(int(d), l["name"]): l["sd_ref"] / SD_U for d, ls in laws.items() for l in ls}


def main() -> None:
    snr = snr_of_laws()
    R = [dict(r, snr=snr[(r["d"], r["law"])]) for r in P37.load(False)]
    H = P37.sub(R, P37.HOLDS)
    md = ["# Phase 37, post hoc: results by the signal-to-noise ratio of the law", "",
          "Written by `experiments/phase37_snr.py` after the results had been read. Ratio: sd of the law on the reference sample of "
          f"the generator / sd of the error ({SD_U:.3f}). Thirds of the 18 laws of each group by the ratio; the five designs in which "
          "the condition holds. Function errors in units of the sd of the law; elasticity errors absolute.", "",
          "| group | third | laws | ratio | samples | reported | within 0.2, of reported | procedure | spline | ratio of medians | "
          "closer / farther | elasticity: procedure | elasticity: spline |", "|---|---|---:|---|---:|---:|---:|---:|---:|---:|---|---:|---:|"]
    tex = ["% Written by experiments/phase37_snr.py (post hoc)", r"\begin{table}[tbp]", r"\centering\footnotesize",
           r"\caption{Results by the ratio of signal to noise of the law, in the five designs in which the control-function condition "
           r"holds. Ratio: the standard deviation of the law on the reference sample of the generator of the laws over that of the "
           rf"error, {SD_U:.3f} in every design; within each group the 18 laws are split into thirds by the ratio. Function errors "
           r"are in units of the standard deviation of the law, elasticity errors in absolute units. Computed after the results had "
           r"been read. The laws outside the class have ratios between 2.09 and 2.14 and are not shown.}", r"\label{tab:new-snr}", r"\fittable{%", r"\begin{tabular}{@{}llrrrrrrrr@{}}", r"\toprule",
           r"& & & & \multicolumn{2}{c}{Function error} & & & \multicolumn{2}{c}{Elasticity error} \\", r"\cmidrule(lr){5-6}\cmidrule(lr){9-10}",
           r"Laws & Third & Ratio & \makecell{Formula\\reported} & Procedure & Spline & \makecell{Closer /\\farther} & \makecell{Within\\0.2} & Procedure & Spline \\",
           r"\midrule"]
    for g in "ABC":
        laws = sorted({(r["d"], r["law"]) for r in H if r["group"] == g}, key=lambda k: snr[k])
        thirds = [laws[i * len(laws) // 3:(i + 1) * len(laws) // 3] for i in range(3)]
        for i, part in enumerate(thirds):
            rs = [r for r in H if (r["d"], r["law"]) in set(part)]
            rep = [r for r in rs if r["reported"]]
            lo, hi = snr[part[0]], snr[part[-1]]
            a, b, _ = P37.closer(rs, "F", "cf")
            within = sum(r["E"]["sel"]["error"] <= P37.WITHIN for r in rep)
            mF, mS = P37.med(rs, "F"), P37.med(rs, "cf")
            eF, eS = P37.med(rs, "F", "elast_rms"), P37.med(rs, "cf", "elast_rms")
            md.append(f"| {g} | {i + 1} | {len(part)} | {lo:.2f} to {hi:.2f} | {len(rs)} | {len(rep)} | {within} | {mF:.3f} | {mS:.3f} | {mF / mS:.2f} | {a} / {b} | {eF:.3f} | {eS:.3f} |")
            if g != "C":
                tex.append(f"{NAMES[g] if i == 0 else ''} & {('first', 'second', 'third')[i]} & {lo:.2f}--{hi:.2f} & {len(rep)} of {len(rs)} & {mF:.3f} & {mS:.3f} & {a}/{b} & "
                           f"{within} & {eF:.3f} & {eS:.3f}" + r" \\")
        if g == "A":
            tex.append(r"\addlinespace")
    md += ["", "By law (all five designs where the condition holds): the ratio, the median errors of the procedure and the spline.", "",
           "| d | law | group | ratio | procedure | spline |", "|---|---|---|---:|---:|---:|"]
    for (d, name) in sorted({(r["d"], r["law"]) for r in H}):
        rs = [r for r in H if r["d"] == d and r["law"] == name]
        md.append(f"| {d} | {name} | {rs[0]['group']} | {snr[(d, name)]:.2f} | {P37.med(rs, 'F'):.3f} | {P37.med(rs, 'cf'):.3f} |")
    allr = np.array(sorted(snr.values()))
    md += ["", f"Ratio over the 54 laws: from {allr.min():.2f} to {allr.max():.2f}, median {np.median(allr):.2f}.", ""]
    tex += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    (P37.OUT_DIR / "snr.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    with open(os.path.join(ROOT, "paper", "tables", "supp_snr.tex"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(tex))
    print("\n".join(md))


if __name__ == "__main__":
    main()
