"""Tables for the supplement from the development records of Phase 37 (post hoc): paper/tables/supp_cfdev_*.tex.

    python experiments/phase37_cfdev_tables.py

Reads phase37/cfdev/records.jsonl (`phase37_cfdev.py`), splinej.jsonl (`phase37_splinej.py`) and splineci.jsonl
(`phase37_splineci.py`), joined to the rows of Phase 37 by `phase37_cfdev_report.joined`. Everything here was computed after
the results of Phase 37 had been read, on its samples: the tables describe, they are not evidence for any rule they suggest.
Writes three tables and prints the numbers that the text of the paper cites.

  supp_cfdev_baselines.tex   median errors of the baselines that use the control function, and closer/farther of the procedure
  supp_cfdev_intervals.tex   coverage of the 95% intervals for the spline's elasticities and of whatever the procedure reports
  supp_cfdev_check.tex       how often the check of the condition (the J test at the spline) rejects, by design
"""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

import phase37_cfdev_report as REP  # noqa: E402  (through phase37 it sets the thread variables)
from phase37_cfdev import OUT  # noqa: E402

P37 = REP.P37
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLES = os.path.join(ROOT, "paper", "tables")
CI = OUT / "splineci.jsonl"
HOLDS, FAILS = P37.HOLDS, ("hfs",)
GROUPS = (("A", "Listed"), ("B", "On no list"), ("C", "Outside"))
HEAD = "% Written by experiments/phase37_cfdev_tables.py (development, post hoc)\n"


def f3(x: float) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.3f}"


def pct(h: list) -> str:
    return "--" if not h else f"{100 * np.mean(h):.0f}"


def head6(first: str) -> list[str]:
    g = " & ".join(name for _, name in GROUPS)
    return [r"\toprule",
            rf"{first} & \multicolumn{{3}}{{c}}{{Condition holds}} & \multicolumn{{3}}{{c}}{{Condition fails}} \\",
            r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
            rf" & {g} & {g} \\", r"\midrule"]


def blocks(R: list[dict]) -> list[list[dict]]:
    return [P37.sub(R, cells, g) for cells in (HOLDS, FAILS) for g, _ in GROUPS]


# ------------------------------------------------------------------ baselines

BASE = [("F", "Procedure"), ("cf", "Control-function spline"), ("T", r"Templates only, with the two tests"),
        ("T_sel", r"Templates only, tests ignored"), ("tl", "Translog with the control function"),
        ("cd", r"Cobb--Douglas with the control function"), ("bma", "Average over the candidates by BIC"),
        ("naive", "Formula ignoring the endogeneity"), ("x2", "Extended control function"), ("P", "GMM selection")]


def baselines(R: list[dict]) -> str:
    B = blocks(R)
    L = [HEAD + r"\begin{table}[tbp]", r"\centering\footnotesize",
         r"\caption{Baselines that use the control function, on the samples of the evaluation (development, computed after its results "
         r"had been read; \code{experiments/phase37\_cfdev.py}). Median function error and median elasticity error over the five designs "
         r"in which the control-function condition holds and in the design in which it fails, and the number of samples in which the "
         r"procedure is closer to the law than each baseline and farther from it (function error, by more than $10^{-9}$). Templates only: "
         r"the templates (eleven for one regressor, eight for more), selected by BIC with the control function, reported if neither test rejects and otherwise the spline. "
         r"Average by BIC: the formulas of all the candidates averaged with weights proportional to $\exp(-\Delta\mathrm{BIC}/2)$. Formula "
         r"ignoring the endogeneity: the library forms and templates fitted to $y$ by least squares with no control, the smallest BIC. "
         r"Extended control function: the spline with the products of the first-stage residuals and the instruments as extra controls.}",
         r"\label{tab:cfdev-baselines}", r"\fittable{%", r"\begin{tabular}{@{}lrrrrrr@{}}"] + head6("")
    for metric, title in (("error", "Function error"), ("elast_rms", "Elasticity error")):
        L.append(rf"\multicolumn{{7}}{{@{{}}l}}{{\emph{{{title}}}}} \\")
        for e, name in BASE:
            L.append(f"{name} & " + " & ".join(f3(P37.med(b, e, metric)) for b in B) + r" \\")
        L.append(r"\addlinespace")
    L.append(r"\multicolumn{7}{@{}l}{\emph{Procedure closer / farther, function error}} \\")
    for e, name in BASE[1:]:
        L.append(f"{name} & " + " & ".join("{}/{}".format(*P37.closer(b, "F", e)[:2]) for b in B) + r" \\")
    L.append(r"\addlinespace")
    L.append("Samples & " + " & ".join(str(len(b)) for b in B) + r" \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    return "\n".join(L)


# ------------------------------------------------------------------ intervals

def ci_rows() -> dict:
    out = {}
    if CI.exists():
        for line in CI.read_text(encoding="utf-8").splitlines():
            if line.strip():
                q = json.loads(line)
                if "error" not in q:
                    out[(q["d"], q["law"], q["n"], q["cell"], q["index"])] = q
    return out


def hits(lo, hi, truth, part: str, d: int) -> list[bool] | None:
    """Hits of the 2d functionals (median point, then the interior average); None if any end of the part is undefined."""
    s = slice(0, d) if part == "med" else slice(d, 2 * d)
    lo, hi, t = lo[s], hi[s], truth[s]
    if any(x is None or not np.isfinite(x) for x in list(lo) + list(hi)):
        return None
    return [bool(a <= v <= b) for a, b, v in zip(lo, hi, t)]


def spline_hit(r: dict, part: str, variant: str = "cv") -> list[bool] | None:
    if not r["defined"]:
        return None
    q, d = r["dev"], r["d"]
    if variant == "cv":
        return hits(q["S"]["lo"], q["S"]["hi"], q["truth"], part, d)
    c = r.get("ci")
    if not c or not c.get(variant) or c[variant].get("lo") is None:
        return None
    return hits(c[variant]["lo"], c[variant]["hi"], c["truth"], part, d)


def proc_hit(r: dict, part: str, variant: str = "cv") -> list[bool] | None:
    if r["reported"]:
        return None if not r.get("hit_B") else r["hit_B"][part]
    return spline_hit(r, part, variant)


def cov(R: list[dict], f) -> list[bool]:
    return [x for r in R for x in (f(r) or [])]


def intervals(R: list[dict]) -> str:
    B = blocks(R)
    have_ci = sum(bool(r.get("ci")) for r in R) >= 0.99 * len(R)  # the less smoothed splines once their run is complete
    variants = [("cv", "tuning by cross-validation")] + ([("u1", "one step less smoothing"), ("u2", "two steps less smoothing")] if have_ci else [])
    L = [HEAD + r"\begin{table}[tbp]", r"\centering\footnotesize",
         r"\caption{Coverage (\%) of nominal 95\% intervals for the elasticities, one interval for each regressor, on the samples of the "
         r"evaluation (development, computed after its results had been read). Spline: a pairs bootstrap of the first step, 199 resamples "
         r"of the rows with the instrument basis, the first-stage residuals and the fit recomputed in each and the tuning held"
         + (r"; with less smoothing, the number of spline columns per regressor is raised by one or two steps of the grid "
            r"$\{1, 4, 6, 8, 10, 12\}$" if have_ci else "") +
         r". What is reported: the bootstrap of the formula (Section~\ref{sec:cf-steps}) where the procedure reports one, the spline's "
         r"interval otherwise, over all samples.}",
         r"\label{tab:cfdev-intervals}", r"\fittable{%", r"\begin{tabular}{@{}lrrrrrr@{}}"] + head6("")
    for part, title in (("med", "Elasticity at the median point"), ("avg", "Average elasticity over the interior")):
        L.append(rf"\multicolumn{{7}}{{@{{}}l}}{{\emph{{{title}}}}} \\")
        for v, name in variants:
            L.append(f"Spline, {name} & " + " & ".join(pct(cov(b, lambda r: spline_hit(r, part, v))) for b in B) + r" \\")
        for v, name in variants:
            L.append(f"What is reported, spline {name.split(',')[0]} & " + " & ".join(pct(cov(b, lambda r: proc_hit(r, part, v))) for b in B) + r" \\")
        L.append(r"\addlinespace")
    L.append("Intervals, median point, spline & " + " & ".join(str(len(cov(b, lambda r: spline_hit(r, "med")))) for b in B) + r" \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    return "\n".join(L)


# ------------------------------------------------------------------ the check

CELL_NAMES = {"base500": r"Base, $n = 500$", "base1000": r"Base, $n = 1{,}000$", "base2000": r"Base, $n = 2{,}000$",
              "weak": "Weaker instruments", "skew": "Other distributions", "hfs": "Heteroskedastic first stage (fails)"}


def check(R: list[dict]) -> str:
    Rs = [r for r in R if r.get("sj")]
    L = [HEAD + r"\begin{table}[tbp]", r"\centering\small",
         r"\caption{The check of the control-function condition (Section~\ref{sec:cf-tests}) on the samples of the evaluation: the share "
         r"of samples (\%) in which the $J$ test at the spline rejects at 5\%, by design and group, and, in the last column, the same "
         r"statistic with the first stage taken as known. Development, computed after the results had been read "
         r"(\code{experiments/phase37\_splinej.py}).}",
         r"\label{tab:cfdev-check}", r"\begin{tabular}{@{}lrrrrr@{}}", r"\toprule",
         r"Design & Samples & Listed & On no list & Outside & \makecell{First stage\\as known} \\", r"\midrule"]
    for c in P37.CELLS:
        rs = [r for r in Rs if r["cell"] == c]
        if not rs:
            continue
        L.append(f"{CELL_NAMES.get(c, c)} & {len(rs)} & " + " & ".join(pct([r["sj"]["p"] < 0.05 for r in rs if r["group"] == g]) for g, _ in GROUPS)
                 + f" & {pct([r['sj']['naive_p'] < 0.05 for r in rs])}" + r" \\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    return "\n".join(L)


# ------------------------------------------------------------------ numbers for the text

def numbers(R: list[dict]) -> None:
    AB = P37.sub(R, HOLDS, "AB")
    print(f"samples joined {len(R)}; with spline J {sum(bool(r.get('sj')) for r in R)}; with splineci {sum(bool(r.get('ci')) for r in R)}")
    for g in "ABC":
        for cells, name in ((HOLDS, "holds"), (FAILS, "fails")):
            rs = P37.sub(R, cells, g)
            print(f"{g} {name}: n={len(rs)} " + " ".join(f"{e}={f3(P37.med(rs, e))}/{f3(P37.med(rs, e, 'elast_rms'))}" for e, _ in BASE))
    for e, _ in BASE[1:]:
        a, b, n = P37.closer(AB, "F", e)
        print(f"AB holds: F vs {e}: closer {a} farther {b} of {n}; ratio of medians {P37.med(AB, 'F') / P37.med(AB, e):.3f}, "
              f"elasticity {P37.med(AB, 'F', 'elast_rms') / P37.med(AB, e, 'elast_rms'):.3f}")
    for g in "AB":
        for d in P37.DS:
            rs = P37.sub(R, HOLDS, g, (d,))
            print(f"{g} d={d}: " + " ".join(f"{e}={f3(P37.med(rs, e))}" for e in ("F", "cf", "T", "tl", "bma", "naive")))
    for cells, name in ((HOLDS, "holds"), (FAILS, "fails")):
        for g in "ABC":
            rs = P37.sub(R, cells, g)
            nf = [r for r in rs if not r["reported"]]
            for v in ("cv", "u1", "u2"):
                for part in ("med", "avg"):
                    s, p, s_nf = cov(rs, lambda r: spline_hit(r, part, v)), cov(rs, lambda r: proc_hit(r, part, v)), cov(nf, lambda r: spline_hit(r, part, v))
                    if s:
                        print(f"coverage {name} {g} {v} {part}: spline {pct(s)}% of {len(s)}; where no formula {pct(s_nf)}% of {len(s_nf)}; reported {pct(p)}% of {len(p)}")
    Rs = [r for r in R if r.get("sj")]
    if Rs:
        for cells, name in ((HOLDS, "holds"), (FAILS, "fails")):
            rs = [r for r in Rs if r["cell"] in cells]
            print(f"check {name}: {np.mean([r['sj']['p'] < 0.05 for r in rs]):.3f} of {len(rs)}; naive {np.mean([r['sj']['naive_p'] < 0.05 for r in rs]):.3f}; "
                  f"where no formula {np.mean([r['sj']['p'] < 0.05 for r in rs if not r['reported']]) if any(not r['reported'] for r in rs) else float('nan'):.3f}")


def main() -> None:
    R = REP.joined()
    ci = ci_rows()
    R = [dict(r, ci=ci.get((r["d"], r["law"], r["n"], r["cell"], r["index"]))) for r in R]
    for name, text in (("supp_cfdev_baselines.tex", baselines(R)), ("supp_cfdev_intervals.tex", intervals(R)), ("supp_cfdev_check.tex", check(R))):
        with open(os.path.join(TABLES, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    numbers(R)


if __name__ == "__main__":
    main()
