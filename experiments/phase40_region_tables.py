"""The operating region of the procedure on the samples of the two earlier simulation studies: a table and the facts.

    python experiments/phase40_region_tables.py            # writes paper/tables/region_main.tex
    python experiments/phase40_region_tables.py --facts    # prints the numbers that the text quotes; writes nothing

Reads the records of `phase40_dev.py` through `phase40_tables.py` and `phase40_dev_report.py` (imported, not changed) and
fits nothing. The procedure is G5_u2 (the tested average) with its interval G5_u2 (the tests repeated in every resample).
These samples were also used to choose among variants of the procedure; the table says so.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase40_dev_report as R40  # noqa: E402
import phase40_tables as T40  # noqa: E402

TAB = Path(__file__).resolve().parents[1] / "paper" / "tables"
ROWS = (("cf", "Control-function spline"), ("G5_u2", "Procedure"), ("GL5_u2", "\\quad without the searches"), ("F_cv", "\\quad first-ranked formula only"),
        ("pl", "Polynomial in logs, BIC"), ("fp", "Fractional polynomials"), ("sw", "Stepwise from a dictionary"))
D, CELLNAME = "G5_u2", {"37": ("base500", "base1000", "base2000", "weak", "skew"), "38": ("base", "noisy", "weak")}


def table(DATA: dict) -> str:
    L = ["% Written by experiments/phase40_region_tables.py from experiments/phase40/dev/records_37.jsonl and records_38.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{Two simulation studies with one to three regressors, in the designs in which the control-function condition holds (five designs of the first study, three of the second, "
         "which adds more noise and a weak first stage). Function and elasticity: median errors, $\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$ and the root mean square of the error of the "
         "elasticities over the interior observations. Reported: samples in which an average, or a formula, is returned and not the spline. Closer, farther: samples in which the estimator is "
         "closer to the law than the control-function spline, and farther; a sample in which the two fits coincide, because what is reported is the spline or because the fit is the first step itself, is in neither count, so that the two need not add up to the number of samples. The three last estimators are linear in their coefficients, use the control columns of the procedure and always return "
         "their fit. The designs, laws and samples were specified before they were run, for the first-formula rule; the procedure of the first row was not, and the samples of these studies were also used to choose among variants of the procedure.}", "\\label{tab:region-main}", "\\fittable{%",
         "\\begin{tabular}{@{}lrrrrrrrrrr@{}}", "\\toprule", "& \\multicolumn{5}{c}{Listed laws} & \\multicolumn{5}{c}{In the class, on no list} \\\\", "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}",
         "& Function & Elasticity & Reported & Closer & Farther & Function & Elasticity & Reported & Closer & Farther \\\\", "\\midrule"]
    for design, title in (("37", "First study"), ("38", "Second study")):
        n = {g: len([r for r in DATA[design] if r["group"] == g]) for g in "AB"}
        L.append(f"\\multicolumn{{11}}{{@{{}}l}}{{\\emph{{{title} ({n['A']} and {n['B']} samples)}}}} \\\\")
        for a, label in ROWS:
            cells = []
            for g in "AB":
                s = T40.acc([r for r in DATA[design] if r["group"] == g], a)
                cells += [f"{s['f']:.3f}", f"{s['e']:.3f}", "--" if s["rep"] is None else str(s["rep"]), "--" if a == "cf" else str(s["vscf"][0]), "--" if a == "cf" else str(s["vscf"][1])]
            L.append(f"{label} & " + " & ".join(cells) + " \\\\")
        if design == "37":
            L.append("\\addlinespace")
    L += ["\\bottomrule", "\\end{tabular}}", "\\end{table}", ""]
    return "\n".join(L)


def line(rs, a=D) -> str:
    s, c = T40.acc(rs, a), T40.acc(rs, "cf")
    return (f"n {s['n']}: {a} {s['f']:.3f}/{s['e']:.3f} against cf {c['f']:.3f}/{c['e']:.3f}; ratio {s['f'] / c['f']:.2f}/{s['e'] / c['e']:.2f}; reported {s['rep']} within 0.2 {s['within']}; "
            f"closer/farther than cf {s['vscf']}")


def cov(rs, c=D) -> str:
    s = T40.cover(rs, c)
    return "-" if not s["n"] else f"{s['k']} of {s['n']} ({100 * s['k'] / s['n']:.0f}%) length {s['length']:.3f}; where reported {s['k_rep']} of {s['n_rep']}" + (f" ({100 * s['k_rep'] / s['n_rep']:.0f}%) length {s['length_rep']:.3f}" if s["n_rep"] else "")


def facts(DATA: dict) -> None:
    for design in ("37", "38"):
        allr = R40.load(design)
        print(f"== study {design}: cells {sorted({r['cell'] for r in allr})}; groups {sorted({r['group'] for r in allr})}")
        for g in sorted({r["group"] for r in allr}):
            rs = [r for r in DATA[design] if r["group"] == g]
            print(f"  group {g}, the designs in which the condition holds: {line(rs)}")
            print(f"     coverage of the interval: {cov(rs)}; interval of the first-ranked formula with the selection repeated: {cov(rs, 'R5')}")
            for d in (1, 2, 3):
                print(f"     d={d}: {line([r for r in rs if r['d'] == d])}; sw {T40.acc([r for r in rs if r['d'] == d], 'sw')['f']:.3f}")
            for cell in CELLNAME[design]:
                rc = [r for r in rs if r["cell"] == cell]
                if rc:
                    print(f"     {cell}: {line(rc)}; coverage {cov(rc)}")
        fails = [r for r in allr if r["cell"] not in R40.HOLDS[design]]
        for cell in sorted({r["cell"] for r in fails}):
            for g in sorted({r["group"] for r in fails}):
                rc = [r for r in fails if r["cell"] == cell and r["group"] == g]
                if rc:
                    print(f"  condition fails, {cell}, group {g}: {line(rc)}")
        ab = [r for r in DATA[design] if r["group"] in "AB"]
        print(f"  groups A and B together: coverage {cov(ab)}; first-ranked formula, selection repeated {cov(ab, 'R5')}")


def main() -> None:
    DATA = {d: T40.holds(d) for d in ("37", "38")}
    if "--facts" in sys.argv:
        facts(DATA)
        return
    (TAB / "region_main.tex").write_text(table(DATA), encoding="utf-8", newline="\n")
    print("wrote", TAB / "region_main.tex")


if __name__ == "__main__":
    main()
