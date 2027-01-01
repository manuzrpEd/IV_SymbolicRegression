"""Phase 44: the compact tables of the main text, cut from the tables that `phase44_tables.py` writes.

    python experiments/phase44_main_tables.py        # paper/tables/p44_*.tex -> paper/tables/p44_main_*.tex

No record is read and no number is computed here: every entry is a cell of a table written by `phase44_tables.py`
(which cross-checks its numbers against `phase44/report.md` and `phase44/expectations.md`), copied as text. A cell that
cannot be found by its row names stops the script.
"""

from __future__ import annotations

import re
from pathlib import Path

TAB = Path(__file__).resolve().parents[1] / "paper" / "tables"


def rows(name: str, label: str | None = None) -> list[list[str] | None]:
    """The body rows of a table of a file (of the table with `label` when the file holds several); None: a gap."""
    text = (TAB / f"{name}.tex").read_text(encoding="utf-8").replace("\r\n", "\n")
    parts = text.split("\\begin{table}")[1:]
    part = parts[0] if label is None else next(p for p in parts if f"\\label{{{label}}}" in p)
    body = part.split("\\midrule\n", 1)[1].split("\\bottomrule", 1)[0]
    out: list[list[str] | None] = []
    for line in body.strip().split("\n"):
        if line.startswith("\\addlinespace"):
            out.append(None)
        else:
            assert line.endswith("\\\\"), line
            out.append([c.strip() for c in re.split(r"\s*&\s*", line[:-2].rstrip())])
    return out


def keyed(name: str, label: str | None = None, nkey: int = 2) -> dict[tuple, list[str]]:
    return {tuple(r[:nkey]): r for r in rows(name, label) if r is not None}


def write(name: str, caption: str, label: str, spec: str, head: str, body: list[str], resize: bool = True) -> None:
    tab = "\\begin{tabular}{" + spec + "}\n\\toprule\n" + head + "\n\\midrule\n" + "\n".join(body) + "\n\\bottomrule\n\\end{tabular}"
    if resize:
        tab = "\\setlength{\\tabcolsep}{3pt}\\resizebox{\\textwidth}{!}{" + tab + "}"
    text = ("% Written by experiments/phase44_main_tables.py from the tables of experiments/phase44_tables.py\n"
            "\\begin{table}[tbp]\n\\centering\\footnotesize\n\\caption{" + caption + "}\n\\label{" + label + "}\n" + tab + "\n\\end{table}\n")
    (TAB / f"{name}.tex").write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {TAB / (name + '.tex')}")


def main() -> None:
    order = rows("p44_ratio_s_poly")  # the 20 cells, with the gaps
    poly, std, abl = keyed("p44_ratio_s_poly"), keyed("p44_ratio_s_std"), keyed("p44_ratio_s_abl")
    npoly, nstd = keyed("p44_ratio_ns_poly"), keyed("p44_ratio_ns_std")
    search = keyed("p44_search")

    # 1. accuracy: ratios of median errors
    body = []
    for r in order:
        if r is None:
            body.append("\\addlinespace")
            continue
        k = tuple(r[:2])
        body.append(" & ".join([r[0], r[1], poly[k][4], std[k][3], std[k][4], abl[k][3], abl[k][5], npoly[k][4], nstd[k][3]]) + " \\\\")
    write("p44_main_ratio",
          "The study specified in advance: the median function error of the procedure over that of a rival, with 95\\% percentile intervals from "
          "2{,}000 paired resamples of the replications of a cell (200 a cell at $n = 2{,}000$, 120 at $8{,}000$). A ratio below one favours the "
          "procedure; an interval that contains one is a tie. Polynomial: in the two logs with all products, degree one to three by AIC. "
          "Post-lasso: over products of powers of the two logs. Spline: that of the first step of the procedure. Templates by BIC: the choice by BIC "
          "among the textbook forms. Average, no tests: the BIC average of the five first forms without the two tests. All rivals have the four "
          "control columns of the procedure. First block of truths: forms on the lists of the procedure (additive, translog, quadratic, library "
          "form) and three on no list; second block: the eight truths that are new in this study. The other rivals and the other measures of error "
          "are in the supplement (Tables~\\ref{tab:p44-accuracy} to~\\ref{tab:p44-risk-p90}).",
          "tab:p44-main-ratio", "@{}lrrrrrrrr@{}",
          "& & \\multicolumn{5}{c}{With the searches (the procedure), over} & \\multicolumn{2}{c}{Without the searches, over} \\\\\n"
          "\\cmidrule(lr){3-7}\\cmidrule(lr){8-9}\n"
          "Truth & $n$ & \\shortstack{Polynomial,\\\\AIC} & Post-lasso & \\shortstack{Spline,\\\\first step} & \\shortstack{Templates\\\\by BIC} & "
          "\\shortstack{Average,\\\\no tests} & \\shortstack{Polynomial,\\\\AIC} & Post-lasso \\\\", body)

    # 2. coverage
    cp, cq = keyed("p44_cover_proc"), keyed("p44_cover_poly")
    body = []
    for r in rows("p44_cover_proc"):
        if r is None:
            body.append("\\addlinespace")
            continue
        k = tuple(r[:2])
        a, b = cp[k], cq[k]
        body.append(" & ".join([a[0], a[1], a[2], a[3], a[4], b[4], b[5], b[16], b[17], a[14], a[15], b[14]]) + " \\\\")
    write("p44_main_cover",
          "The study specified in advance: coverage in percent of nominal 95\\% intervals for the expenditure elasticity at the median household "
          "(Monte Carlo standard error in parentheses) and median length. Percentile intervals from 99 resamples in which the first stage and "
          "every choice (tests, degree, selection) are repeated. Without: the procedure without the searches. Average, no tests: the BIC average "
          "of the five first forms, the ranking repeated. Pooled rows: the four listed truths; the three earlier truths on no list; the eight new "
          "truths; all fifteen. The other intervals and the other points are in the supplement (Tables~\\ref{tab:p44-cover-proc} "
          "to~\\ref{tab:p44-points-sizeeff}).",
          "tab:p44-main-cover", "@{}lrrrrrrrrrrr@{}",
          "& & \\multicolumn{2}{c}{Procedure} & Without & \\multicolumn{2}{c}{Polynomial, AIC} & \\multicolumn{2}{c}{Post-lasso} & "
          "\\multicolumn{2}{c}{Average, no tests} & \\shortstack{Templates\\\\by BIC} \\\\\n"
          "\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}\n"
          "Truth & $n$ & cov. & length & cov. & cov. & length & cov. & length & cov. & length & cov. \\\\", body)

    # 3. the searches
    body = []
    for r in rows("p44_search"):
        if r is None:
            body.append("\\addlinespace")
            continue
        body.append(" & ".join([r[0], r[1], r[3], r[4], r[5], r[7], r[14], r[15]]) + " \\\\")
    write("p44_main_search",
          "The study specified in advance: the procedure with the three symbolic-regression searches among its candidates against the procedure "
          "without them, on the same samples. Median function error; the ratio of the two medians with a 95\\% interval from 2{,}000 paired "
          "resamples; the replications in which the procedure with the searches is the closer, of those in which the two differ; and the share of "
          "samples in which an average of forms is reported and not the spline; 200 replications a truth with 2{,}000 households, 120 with 8{,}000. Closed forms on no list, pooled: the two formulas searched on "
          "other budget shares and the truths with a kink, a logistic term and the ratio $\\log x_1/x_2$. Coverage with and without is in "
          "Table~\\ref{tab:p44-main-cover}; the full table is Table~\\ref{tab:p44-search} of the supplement.",
          "tab:p44-main-search", "@{}lrrrrrrr@{}",
          "& & \\multicolumn{2}{c}{Median error} & & & \\multicolumn{2}{c}{Average reported} \\\\\n"
          "\\cmidrule(lr){3-4}\\cmidrule(lr){7-8}\n"
          "Truth & $n$ & with & without & Ratio of medians & Closer with & with & without \\\\", body)

    # 4. the size of the tests at true forms
    body, block, keep = [], 0, {0: "Additive in logs", 2: "Translog"}
    for r in rows("p44_size"):
        if r is None:
            block += 1
            continue
        if block in keep:
            if r[0]:
                if body:
                    body.append("\\addlinespace")
                assert r[0] == keep[block] and r[1].endswith("true"), r[:2]
            rowsname = {"independent rows": "independent", "sampling units kept together": "within units"}[r[3]]
            body.append(" & ".join([r[0], r[2], rowsname, r[4], r[7], r[8], r[9], r[10], r[12], r[13]]) + " \\\\")
    write("p44_main_size",
          "The size of the tests at fixed forms in the calibrated design: rejection rates in percent at the 5\\% level, with 95\\% Wilson "
          "intervals, of a true form fitted with the control columns (the additive form under the additive truth, the translog under the translog "
          "truth), 1{,}000 replications a cell. Errors: drawn independently across households, or the errors of whole sampling units kept "
          "together, with clustered variances. $K$: instrument functions. Lack of fit: against the richer basis, the test of the procedure; "
          "uncorrected: with the variance that takes the first-stage residuals as data. Residual check: the lack of fit of the first step against "
          "a richer spline in the first-stage residual. Check: of the control-function condition. The full table, with the false form, is "
          "Table~\\ref{tab:p44-size} of the supplement.",
          "tab:p44-main-size", "@{}lrlrrrrrrr@{}",
          "True form & $n$ & Errors & $K$ & Lack of fit & $J$ & Either & \\shortstack{Lack of fit,\\\\uncorrected} & \\shortstack{Residual\\\\check} & Check \\\\", body)


if __name__ == "__main__":
    main()
