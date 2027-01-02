"""Phase 44: the compact tables of the main text, cut from the tables that `phase44_tables.py` writes.

    python experiments/phase44_main_tables.py        # paper/tables/p44_*.tex -> paper/tables/p44_main_*.tex, p44_main_facts.md

No record is read here: every entry is a cell of a table written by `phase44_tables.py` (which cross-checks its numbers
against `phase44/report.md` and `phase44/expectations.md`), copied as text. Three things are derived from those cells and
nothing else: the standard error in parentheses is dropped from the coverage cells; two pooled rows of the coverage table
are means of the cells of their truths (every truth has the same number of replications, so the mean of the rates is the
pooled rate); and `p44_main_facts.md` counts the cells below one, tied and above one, and the truths in which one interval
covers more often than another. A cell that cannot be found by its row names stops the script.

The procedure of the paper is the one WITHOUT the searches (arm `ns` of the records); the one with them is reported beside.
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


CELL = re.compile(r"^(-?\d+\.\d+) \[(-?\d+\.\d+), (-?\d+\.\d+)\]$")
COV = re.compile(r"^(\d+\.\d) \((\d+\.\d)\)$")
ENGINE = ("Searched formula", "Searched on public transport", "Searched on clothing")
LISTED = ("Additive in logs", "Translog", "Quadratic in log expenditure", "Library form")


def side(c: str) -> int:
    """-1: the interval of the ratio lies below one; 0: it contains one; 1: it lies above one."""
    m = CELL.match(c)
    assert m, c
    return -1 if float(m[3]) < 1 else 1 if float(m[2]) > 1 else 0


def tally(cells: list[str]) -> str:
    v = [side(c) for c in cells]
    return f"{v.count(-1)} below, {v.count(0)} tied, {v.count(1)} above"


def bare(c: str) -> str:
    m = COV.match(c)
    assert m, c
    return m[1]


def main() -> None:
    order = rows("p44_ratio_ns_poly")  # the 20 cells, with the gaps
    poly, std, abl = keyed("p44_ratio_s_poly"), keyed("p44_ratio_s_std"), keyed("p44_ratio_s_abl")
    npoly, nstd, nabl = keyed("p44_ratio_ns_poly"), keyed("p44_ratio_ns_std"), keyed("p44_ratio_ns_abl")
    facts = ["# The counts behind the main text (written by experiments/phase44_main_tables.py from the cells of paper/tables/p44_*.tex)", "",
             "Ratio of median function errors, the procedure over a rival: below = the 95% interval lies below one, tied = it contains one, above = it lies above one.", ""]

    # 1. accuracy: ratios of median errors
    body = []
    for r in order:
        if r is None:
            body.append("\\addlinespace")
            continue
        k = tuple(r[:2])
        body.append(" & ".join([r[0], r[1], npoly[k][4], npoly[k][5], npoly[k][8], nstd[k][3], nstd[k][4], poly[k][4], poly[k][8], std[k][3]]) + " \\\\")
    write("p44_main_ratio",
          "The benchmark study: the median function error of the procedure over that of a rival, with 95\\% percentile intervals from "
          "2{,}000 paired resamples of the replications of a cell (200 a cell at $n = 2{,}000$, 120 at $8{,}000$). A ratio below one favours the "
          "procedure; an interval that contains one is a tie. The procedure: library, templates, the two tests, the average and the spline; with "
          "the searches: the three symbolic-regression searches added to its candidates. Polynomial: in the two logs with all products, total "
          "degree one to three by AIC or by five-fold cross-validation; Mallows average: of the three degrees. Post-lasso: over the 24 products of "
          "powers up to four of each log. Spline: that of the first step of the procedure. All rivals have the four control columns of the "
          "procedure. First block of truths: forms on the lists of the procedure (additive, translog, quadratic, library form) and three on no "
          "list; second block: the eight further truths (Table~\\ref{tab:p44-formulas}). The other rivals, the ablations and the other measures of "
          "error are in the supplement (Tables~\\ref{tab:p44-accuracy} to~\\ref{tab:p44-risk-p90}).",
          "tab:p44-main-ratio", "@{}lrrrrrrrrr@{}",
          "& & \\multicolumn{5}{c}{The procedure, over} & \\multicolumn{3}{c}{With the searches, over} \\\\\n"
          "\\cmidrule(lr){3-7}\\cmidrule(lr){8-10}\n"
          "Truth & $n$ & \\shortstack{Polynomial,\\\\AIC} & \\shortstack{Polynomial,\\\\CV} & \\shortstack{Mallows\\\\average} & Post-lasso & "
          "\\shortstack{Spline,\\\\first step} & \\shortstack{Polynomial,\\\\AIC} & \\shortstack{Mallows\\\\average} & Post-lasso \\\\", body)

    cells = [tuple(r[:2]) for r in order if r is not None]
    rivals = (("polynomial, degree by BIC", "poly", 3), ("polynomial, degree by AIC", "poly", 4), ("polynomial, degree by cross-validation", "poly", 5),
              ("cubic", "poly", 6), ("polynomial average, BIC weights", "poly", 7), ("polynomial average, Mallows weights", "poly", 8),
              ("post-lasso", "std", 3), ("spline of the first step", "std", 4), ("richer spline", "std", 5),
              ("templates by BIC", "abl", 3), ("first-ranked form, no tests", "abl", 4), ("average of five, no tests", "abl", 5), ("pretest of the translog", "abl", 7))
    src = {("ns", "poly"): npoly, ("ns", "std"): nstd, ("ns", "abl"): nabl, ("s", "poly"): poly, ("s", "std"): std, ("s", "abl"): abl}
    for n in ("2{,}000", "8{,}000"):
        ks = [k for k in cells if k[1] == n]
        for arm, label in (("ns", "the procedure (without the searches)"), ("s", "with the searches")):
            facts.append(f"## n = {n.replace('{,}', ',')}, {label}: {len(ks)} truths")
            for name, tab, j in rivals:
                col = [src[arm, tab][k][j] for k in ks]
                extra = ""
                if n == "2{,}000" and tab != "abl":
                    rest = [src[arm, tab][k][j] for k in ks if k[0] not in ENGINE]
                    low = [float(CELL.match(c)[1]) for c in col if side(c) < 0]
                    low_rest = [float(CELL.match(c)[1]) for c in rest if side(c) < 0]
                    extra = (f"; without the three formulas made by the engine: {tally(rest)}; ratios below one from {min(low):.2f} to {max(low):.2f}" if low else "") + \
                            (f" (without the three: {min(low_rest):.2f} to {max(low_rest):.2f})" if low_rest else "")
                above = [f"{k[0]} {CELL.match(src[arm, tab][k][j])[1]}" for k in ks if side(src[arm, tab][k][j]) > 0]
                tied = [f"{k[0]} {CELL.match(src[arm, tab][k][j])[1]}" for k in ks if side(src[arm, tab][k][j]) == 0]
                facts.append(f"- over the {name}: {tally(col)}{extra}. Above: {', '.join(above) or 'none'}. Tied: {', '.join(tied) or 'none'}.")
            best, names = [], []
            for k in ks:
                c = max((src[arm, "poly"][k][j] for j in range(3, 9)), key=lambda c: float(CELL.match(c)[1]))
                best.append(c)
                names.append(f"{k[0]} {c}")
            facts.append(f"- over the polynomial variant with the smallest median error under each truth (of the six; chosen after the fact, which favours the rival): {tally(best)}. " + "; ".join(names) + ".")
            facts.append("")

    # 2. coverage
    cp, cq, cm = keyed("p44_cover_proc"), keyed("p44_cover_poly"), keyed("p44_cover_more")
    cols = (("cp", 4, 5), ("cp", 2, None), ("cp", 12, None), ("cm", 8, 9), ("cm", 4, None), ("cq", 4, 5), ("cq", 6, None), ("cq", 12, 13), ("cq", 16, 17))
    cname = ("the procedure", "with the searches", "tests held", "spline of the first step, tuning held", "pretest of the translog", "polynomial by AIC",
             "polynomial by cross-validation", "Mallows average", "post-lasso")
    tabs = {"cp": cp, "cq": cq, "cm": cm}

    def crow(k) -> list[str]:
        out = []
        for t, c, ln in cols:
            out.append(bare(tabs[t][k][c]))
            if ln is not None:
                out.append(tabs[t][k][ln])
        return out

    def mean_row(label: str, ks: list[tuple]) -> str:
        out = []
        for t, c, ln in cols:
            out.append(f"{sum(float(bare(tabs[t][k][c])) for k in ks) / len(ks):.1f}")
            if ln is not None:
                out.append("")
        return " & ".join([label, ks[0][1], *out]) + " \\\\"

    body = []
    truths2 = [tuple(r[:2]) for r in order if r is not None and r[1] == "2{,}000"]
    new2 = truths2[7:]
    assert len(truths2) == 15 and new2[0][0] == "Searched on public transport", truths2
    logis, cloth = ("Additive plus a logistic term", "2{,}000"), ("Searched on clothing", "2{,}000")
    assert logis in truths2 and cloth in truths2
    for r in rows("p44_cover_proc"):
        if r is None:
            body.append("\\addlinespace")
            continue
        k = tuple(r[:2])
        body.append(" & ".join([r[0], r[1], *crow(k)]) + " \\\\")
        if r[0] == "All truths, pooled":
            body.append(mean_row("New truths without the logistic term and the clothing formula", [k for k in new2 if k not in (logis, cloth)]))
            body.append(mean_row("All truths without the logistic term", [k for k in truths2 if k != logis]))
    write("p44_main_cover",
          "The benchmark study: coverage in percent of nominal 95\\% intervals for the expenditure elasticity at the median household, and median "
          "length. Percentile intervals from 99 resamples in which the first stage and every choice (tests, degree, selection) are repeated; with "
          "399 resamples the coverage of the procedure and of the polynomial is 1.8 points lower and that of the post-lasso 1.0 (Table~\\ref{tab:p44-b399}). "
          "Monte Carlo standard errors: at most 3.5 points for a truth with 200 replications, 4.6 with 120, about one point for a pooled row; they "
          "are in the supplement with the other intervals and the other points (Tables~\\ref{tab:p44-cover-proc} to~\\ref{tab:p44-points-sizeeff}). "
          "The procedure: without the searches. Tests held: the average of the forms that passed in the sample, refitted in every resample, the "
          "tests not repeated. Spline: the interval of the first-step spline with its tuning held. Pretest: the translog if it passes the two "
          "tests, the spline otherwise. Pooled rows: the four listed truths; the three earlier truths on no list; the eight further truths; all "
          "fifteen; and two rows that leave out the truths under which a polynomial rival fails (Table~\\ref{tab:p44-formulas}).",
          "tab:p44-main-cover", "@{}lrrrrrrrrrrrrrrr@{}",
          "& & \\multicolumn{2}{c}{Procedure} & \\shortstack{With\\\\searches} & \\shortstack{Tests\\\\held} & \\multicolumn{2}{c}{Spline, first step} & "
          "\\shortstack{Pretest,\\\\translog} & \\multicolumn{2}{c}{Polynomial, AIC} & \\shortstack{Polyn.,\\\\CV} & \\multicolumn{2}{c}{Mallows average} & "
          "\\multicolumn{2}{c}{Post-lasso} \\\\\n"
          "\\cmidrule(lr){3-4}\\cmidrule(lr){7-8}\\cmidrule(lr){10-11}\\cmidrule(lr){13-14}\\cmidrule(lr){15-16}\n"
          "Truth & $n$ & cov. & length & cov. & cov. & cov. & length & cov. & cov. & length & cov. & cov. & length & cov. & length \\\\", body)

    facts += ["## Coverage of the 95% intervals for the elasticity at the median household, 99 resamples, n = 2,000, by truth (15 truths, 200 replications each)", ""]
    for i, (t, c, _) in enumerate(cols):
        v = [(float(bare(tabs[t][k][c])), float(COV.match(tabs[t][k][c])[2])) for k in truths2]
        low = [k[0] for k, (x, se) in zip(truths2, v) if x + 2 * se < 95]
        line = f"- {cname[i]}: more than two standard errors below 95% under {len(low)} truths ({', '.join(low) or 'none'}); lowest {min(x for x, _ in v):.1f}"
        if i:
            mine = [float(bare(cp[k][4])) for k in truths2]
            line += f"; the procedure covers more often under {sum(a > b for a, (b, _) in zip(mine, v))} truths, as often under {sum(a == b for a, (b, _) in zip(mine, v))}, less often under {sum(a < b for a, (b, _) in zip(mine, v))}"
        facts.append(line + ".")
    facts.append("")
    for label, ks in (("the eight further truths without the logistic term and the clothing formula (6)", [k for k in new2 if k not in (logis, cloth)]),
                      ("the eight further truths without the logistic term (7)", [k for k in new2 if k != logis]),
                      ("all truths without the logistic term (14)", [k for k in truths2 if k != logis]),
                      ("all truths without the logistic term and the clothing formula (13)", [k for k in truths2 if k not in (logis, cloth)]),
                      ("the eleven truths that are not listed forms", [k for k in truths2 if k[0] not in LISTED])):
        facts.append(f"- pooled over {label}: " + "; ".join(f"{cname[i]} {sum(float(bare(tabs[t][k][c])) for k in ks) / len(ks):.1f}" for i, (t, c, _) in enumerate(cols)) + ".")
    (TAB / "p44_main_facts.md").write_text("\n".join(facts) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {TAB / 'p44_main_facts.md'}")

    # 3. the searches
    body = []
    for r in rows("p44_search"):
        if r is None:
            body.append("\\addlinespace")
            continue
        body.append(" & ".join([r[0], r[1], r[3], r[4], r[5], r[7], r[14], r[15]]) + " \\\\")
    write("p44_main_search",
          "The benchmark study: the three symbolic-regression searches added to the candidates of the procedure, against the procedure "
          "without them, on the same samples. Median function error; the ratio of the two medians with a 95\\% interval from 2{,}000 paired "
          "resamples; the replications in which the variant with the searches is the closer, of those in which the two differ; and the share of "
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
