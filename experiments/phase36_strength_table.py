"""The strength of the instruments of the simulations in conventional units, as one table of the supplement.

Reads experiments/phase36/strength/cells.jsonl (written by experiments/phase36_strength.py from the regenerated samples
of Phases 26, 27, 30, 31 and 34; rows with "table": "design") and writes paper/tables/supp_strength.tex.

    python experiments/phase36_strength_table.py
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REC = ROOT / "experiments" / "phase36" / "strength" / "cells.jsonl"
OUT = ROOT / "paper" / "tables" / "supp_strength.tex"


def num(x, dec=1):
    s = f"{x:,.{dec}f}"
    return s.replace(",", "{,}")


def main():
    rows = [json.loads(line) for line in open(REC, encoding="utf-8")]
    rows = [r for r in rows if r["table"] == "design"]
    assert len(rows) == 19, len(rows)
    body = []
    last = None
    for r in rows:
        key = (r["pi"], r["d"])
        if last is not None and (r["pi"] != last[0] or (r["pi"] == 1.0 and r["d"] != last[1])):
            body.append("\\addlinespace")
        last = key
        n = f"{r['n'] // 1000}{{,}}{r['n'] % 1000:03d}" if r["n"] >= 1000 else str(r["n"])
        pi = f"{r['pi']:g}"
        body.append(
            f"{pi} & {r['d']} & {n} & {r['samples']} & {r['K']} & {r['r2_pop']:.3f} & {num(r['conc_pop'], 0)} & "
            f"{num(r['F_own'])} & {num(r['F_lin'])} & {num(r['F_basis'])} & {num(r['cd_lin'])} & {num(r['cd_basis'])} & "
            f"{num(r['sw_lin'])} & {num(r['sw_basis'])} & {num(r['mop_own'])} & {num(r['mop_basis'])} \\\\"
        )
    tex = (
        "\\begin{table}[tbp]\n\\centering\\footnotesize\n\\setlength{\\tabcolsep}{3pt}\n"
        "\\caption{The strength of the instruments of the simulations in conventional units. Each cell is the median over the samples "
        "of the row, regenerated from their seeds, and over the regressors; $\\log X$ is the dependent variable of the first stage and a constant is partialled out. "
        "$R^2$ and the concentration parameter per regressor, $n\\pi^2$, are population values. $F$: of a regressor on its own linear instrument, "
        "on the $d$ linear instruments, and on the instrument basis of P with $K$ columns, the $F$ that the paper reports. "
        "CD: the minimum-eigenvalue statistic of \\citet{craggdonald1993}; SW: the conditional $F$ of \\citet{sandersonwindmeijer2016}; "
        "MOP: the effective $F$ of \\citet{montieloleapflueger2013}; each with the linear instruments or with the basis. "
        "With one regressor CD and SW are the $F$ of the same columns. All phases and error forms are pooled, since the first stage is the same.}\n"
        "\\label{tab:supp-strength}\n"
        "\\fittable{\\begin{tabular}{@{}rrrrr rr rrr rr rr rr@{}}\n\\toprule\n"
        " & & & & & & & \\multicolumn{3}{c}{$F$} & \\multicolumn{2}{c}{CD} & \\multicolumn{2}{c}{SW} & \\multicolumn{2}{c}{MOP} \\\\\n"
        "\\cmidrule(lr){8-10}\\cmidrule(lr){11-12}\\cmidrule(lr){13-14}\\cmidrule(lr){15-16}\n"
        "$\\pi$ & $d$ & $n$ & samples & $K$ & $R^2$ & $n\\pi^2$ & own & $d$ linear & basis & linear & basis & linear & basis & own & basis \\\\\n\\midrule\n"
        + "\n".join(body)
        + "\n\\bottomrule\n\\end{tabular}}\n\\end{table}\n"
    )
    OUT.write_text(tex, encoding="utf-8", newline="\n")
    print("wrote", OUT, len(body), "lines")


if __name__ == "__main__":
    main()
