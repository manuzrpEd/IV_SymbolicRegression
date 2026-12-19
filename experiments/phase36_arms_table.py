"""The arms of the evaluation over d and n on the listed laws, as one table of the paper.

Reads experiments/phase26/analysis.jsonl (the committed analysis records of the first evaluation; nothing is refitted)
and writes paper/tables/curves_arms.tex: for every cell of group A the median function and elasticity error of P
(library + searches + templates), LT (library + templates, no search), T (templates only), the control-function spline
and the oracle, the number of samples in which LT is closer to the law than P and than the spline, and the number in
which P and LT select the form of the law. The arms were part of the pre-specified design; the comparison of LT with P
and with the spline was not among the expectations, so these counts are not fixed in advance.

    python experiments/phase36_arms_table.py          # writes the table and prints the pooled counts used in the text
"""
from __future__ import annotations

import json
import statistics as st
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REC = ROOT / "experiments" / "phase26" / "analysis.jsonl"
OUT = ROOT / "paper" / "tables" / "curves_arms.tex"
TIE = 1e-9


def med(rs, arm, key):
    return st.median(r["est"][arm][key] for r in rs)


def closer(rs, a, b, key="error"):
    c = sum(1 for r in rs if r["est"][a][key] < r["est"][b][key] - TIE)
    f = sum(1 for r in rs if r["est"][a][key] > r["est"][b][key] + TIE)
    return c, f


def fmt_n(n):
    return f"{n // 1000}{{,}}{n % 1000:03d}" if n >= 1000 else str(n)


def main():
    R = [json.loads(line) for line in open(REC, encoding="utf-8")]
    A = [r for r in R if r["group"] == "A"]
    rows = []
    cells = [(d, n, "hom") for d in (1, 2, 3) for n in (250, 500, 1000, 2000, 4000)] + [(d, 1000, "het") for d in (1, 2, 3)]
    last_d, last_cell = None, None
    for d, n, cell in cells:
        rs = [r for r in A if r["d"] == d and r["n"] == n and r["cell"] == cell]
        assert len(rs) == 36, (d, n, cell, len(rs))
        if last_d is not None and (d != last_d or cell != last_cell):
            rows.append("\\addlinespace")
        last_d, last_cell = d, cell
        c_p, f_p = closer(rs, "LT", "P")
        c_cf, _ = closer(rs, "LT", "cf")
        ex_p = sum(1 for r in rs if r["sets"]["P"]["exact"])
        ex_lt = sum(1 for r in rs if r["sets"]["LT"]["exact"])
        label = fmt_n(n) + (" het" if cell == "het" else "")
        rows.append(
            f"{d} & {label} & "
            + " & ".join(f"{med(rs, a, 'error'):.3f}" for a in ("P", "LT", "T", "cf", "oracle"))
            + f" & {c_p}/{f_p} & {c_cf}/36 & "
            + " & ".join(f"{med(rs, a, 'elast_rms'):.3f}" for a in ("P", "LT", "T", "cf"))
            + f" & {ex_p} & {ex_lt} \\\\"
        )
    tex = (
        "\\begin{table}[tbp]\n\\centering\\footnotesize\n\\setlength{\\tabcolsep}{3.5pt}\n"
        "\\caption{Listed laws (group A): the arms of the procedure. P pools the library, three searches and the templates; "
        "LT is the same selection among the library forms and the templates, without the searches; T among the templates alone; "
        "CF is the control-function spline, the first step; the oracle is the true form with estimated constants. "
        "Medians over 36 samples per row. LT/P: the number of samples in which LT is closer to the law than P, and farther "
        "(the rest are ties, mostly the same formula); LT/CF: the number in which LT is closer than the spline. "
        "True form: the number of samples in which the arm selects the form of the law. het: the heteroskedastic cell. "
        "The arms were part of the design specified in advance; no expectation was stated on these comparisons.}\n"
        "\\label{tab:curves-arms}\n"
        "\\fittable{\\begin{tabular}{@{}rr rrrrr rr rrrr rr@{}}\n\\toprule\n"
        " & & \\multicolumn{5}{c}{Function error} & \\multicolumn{2}{c}{Closer} & \\multicolumn{4}{c}{Elasticity error} & \\multicolumn{2}{c}{True form} \\\\\n"
        "\\cmidrule(lr){3-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-13}\\cmidrule(lr){14-15}\n"
        "$d$ & $n$ & P & LT & T & CF & oracle & LT/P & LT/CF & P & LT & T & CF & P & LT \\\\\n\\midrule\n"
        + "\n".join(rows)
        + "\n\\bottomrule\n\\end{tabular}}\n\\end{table}\n"
    )
    OUT.write_text(tex, encoding="utf-8", newline="\n")
    print("wrote", OUT)

    hom = [r for r in A if r["cell"] == "hom" and r["d"] >= 2]
    print("d >= 2, homoskedastic, 360 samples")
    for key in ("error", "elast_rms"):
        print(" ", key, "LT closer/farther than P", closer(hom, "LT", "P", key), "| LT vs CF", closer(hom, "LT", "cf", key),
              "| P vs CF", closer(hom, "P", "cf", key), "| T vs P", closer(hom, "T", "P", key), "| T vs CF", closer(hom, "T", "cf", key))
    for n in (250, 500, 1000, 2000, 4000):
        rs = [r for r in hom if r["n"] == n]
        print("  n", n, "LT vs CF", closer(rs, "LT", "cf"), "P vs CF", closer(rs, "P", "cf"), "LT vs P", closer(rs, "LT", "P"))
    for arm in ("P", "LT", "T", "ST"):
        print("  true form selected,", arm, sum(1 for r in hom if r["sets"][arm]["exact"]), "of", len(hom))
    het = [r for r in A if r["cell"] == "het" and r["d"] >= 2]
    print("d >= 2, heteroskedastic,", len(het), "samples: LT vs P", closer(het, "LT", "P"), "LT vs CF", closer(het, "LT", "cf"), "P vs CF", closer(het, "P", "cf"))
    for g in "BC":
        rs = [r for r in R if r["group"] == g and r["cell"] == "hom"]
        print("group", g, len(rs), "samples: LT vs P", closer(rs, "LT", "P"), "LT vs CF", closer(rs, "LT", "cf"), "P vs CF", closer(rs, "P", "cf"),
              "| medians P, LT, CF", " ".join(f"{med(rs, a, 'error'):.3f}" for a in ("P", "LT", "cf")))
    o = [r for r in A if r["cell"] == "hom" and r["n"] == 1000]
    for d in (1, 2, 3):
        rs = [r for r in o if r["d"] == d and "O" in r["est"]]
        if rs:
            print("O against P at n = 1,000, d =", d, f"{med(rs, 'O', 'error'):.3f}", f"{med(rs, 'P', 'error'):.3f}", closer(rs, "O", "P"))


if __name__ == "__main__":
    main()
