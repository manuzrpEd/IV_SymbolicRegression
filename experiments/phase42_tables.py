"""Phase 42: the tables of the paper from the records of the Monte Carlo calibrated to the Mexican survey (two
regressors) and of the applications.

    python experiments/phase42_tables.py            # writes paper/tables/multi_*.tex and phase42/facts.md
    python experiments/phase42_tables.py --facts    # writes phase42/facts.md only (the numbers that the text quotes)
    python experiments/phase42_tables.py --engel    # writes paper/tables/multi_app_engel.tex and phase47/facts.md only

The table of the three Engel samples sets, beside the procedure with the searches among its candidates (the records of
`phase42/app.jsonl`, pre-specified), the procedure without them, which is the procedure as the paper defines it, from
`phase47/app.jsonl` (`phase47_engel_nosearch.py`: same code path and seeds, run after the results with the searches were
known, not pre-specified). If that file is absent the table has the rows with the searches only.

Reads `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl` and `expectations.md` (written by `phase42.py`,
`phase42_shares.py` and `phase42_expect.py`) and `phase41/app.jsonl` (the Engel intervals with 99 resamples). Fits nothing.
Written after the results were known; the expectations of the specification are scored by `phase42_expect.py`, which was
committed before the run: this script takes "met / not met" from `expectations.md` and repeats none of its decisions.
The definitions (records without an error, coverage, the functionals) are those of `phase42.py`, imported.
The intervals of the ratios of median errors are percentile intervals from 2,000 resamples of the replications of a cell
(the same replications for the two estimators, seed fixed here); a ratio "ties" when its interval contains one.
Names of the paper: the procedure = G5_u2 with the interval B5_u2; the spline of the first step = cf (tuning by
cross-validation; its interval with the tuning chosen again in every resample = cf_rep); the richer spline = cf_u2;
polynomial with products = pli; post-lasso = lasso; 2SLS and OLS = iv_translog and ols_translog.
"""
from __future__ import annotations

import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase42 as P  # noqa: E402  (imported, not changed)

import numpy as np  # noqa: E402

OD = P.OUT
TAB = P.Path(__file__).resolve().parent.parent / "paper" / "tables"
D, I = "G5_u2", "B5_u2"
J_EL, J_SZ, J_MEL = P.J_EL, P.J_SZ, P.J_MEL
TNAME = {"addlog": "Additive in logs", "translog": "Translog", "quaids": "Quadratic in log expenditure", "pli3": "Cubic in logs with products",
         "rbf": "Gaussian bumps", "lib": "Library form", "sr": "Searched formula"}
VNAME = {"base": "as in the survey", "endo": "endogeneity $\\times 3$", "cfout": "control function outside, $\\times 3$", "cfout1": "control function outside"}
VPLAIN = {"base": "base", "endo": "endo", "cfout": "cfout", "cfout1": "cfout1"}
SHARE = {"food_home": "Food at home", "food_away": "Food away from home", "energy": "Energy", "clothing": "Clothing", "public_transport": "Public transport",
         "vehicle_fuel": "Vehicle fuel", "communications": "Communications", "leisure": "Leisure"}
SNAME = {"E95": "UK 1995", "BDP": "UK 1980--82", "SHIW": "Italy 2010"}
LISTED = ("addlog", "translog", "quaids", "lib")
SRC = "% Written by experiments/phase42_tables.py from experiments/phase42/"

R = P.records(OD, "mc")
BY: dict = {}
for _r in R:
    BY.setdefault((_r["truth"], _r["n"], _r["variant"]), []).append(_r)


# ------------------------------------------------------------------------------------------------------------- helpers
def cell(t, n=2000, v="base", arm="ns", boot=False) -> list[dict]:
    return [r for r in BY.get((t, n, v), []) if arm in r["arms"] and (not boot or "ci" in r["arms"][arm])]


def err(r, name, k="error", arm="ns") -> float:
    e = r["arms"][arm]["est"].get(name, {})
    return e["E"][k] if "E" in e and e["E"].get(k) is not None else np.nan


def med(rs, name, k="error", arm="ns") -> float:
    v = np.array([err(r, name, k, arm) for r in rs], float)
    return float(np.nanmedian(v)) if np.isfinite(v).any() else float("nan")


def closer(rs, a, b, k="error") -> tuple[int, int]:
    d = [(err(r, a, k), err(r, b, k)) for r in rs]
    d = [(x, y) for x, y in d if np.isfinite(x) and np.isfinite(y) and x != y]
    return sum(x < y for x, y in d), len(d)


def cov(rs, ci, j=J_EL, arm="ns") -> tuple[int, int, float]:
    h, ln = P.cover(rs, arm, ci, j)
    return int(sum(h)), len(h), float(np.median(ln)) if ln else float("nan")


def reported(rs, arm="ns") -> float:
    return float(np.mean([bool(r["arms"][arm]["est"][D].get("rep")) for r in rs])) if rs else float("nan")


def check_rate(rs) -> float:
    v = [r["arms"]["ns"]["check"]["p"] < 0.05 for r in rs if "p" in r["arms"]["ns"]["check"]]
    return float(np.mean(v)) if v else float("nan")


def rej(rs, name, g) -> float:
    v = [r["arms"]["ns"]["est"][name]["t"][g][2] < 0.05 for r in rs if "t" in r["arms"]["ns"]["est"].get(name, {})]
    return float(np.mean(v)) if v else float("nan")


NB, SEED = 2000, 20261229


def ratio_ci(rs, a, b, k="error", arm_a="ns", arm_b="ns") -> tuple[float, float, float]:
    """Ratio of the median error of a to that of b with a paired percentile interval over the replications."""
    x = np.array([err(r, a, k, arm_a) for r in rs], float)
    y = np.array([err(r, b, k, arm_b) for r in rs], float)
    if not len(x) or not np.isfinite(x).any() or not np.isfinite(y).any():
        return float("nan"), float("nan"), float("nan")
    idx = np.random.default_rng(SEED).integers(0, len(x), (NB, len(x)))
    d = np.nanmedian(x[idx], axis=1) / np.nanmedian(y[idx], axis=1)
    return float(np.nanmedian(x) / np.nanmedian(y)), float(np.quantile(d, 0.025)), float(np.quantile(d, 0.975))


def rci(t, d=2) -> str:
    return "--" if not np.isfinite(t[0]) else f"{t[0]:.{d}f} [{t[1]:.{d}f}, {t[2]:.{d}f}]"


def tie(t) -> str:
    return "tie" if t[1] <= 1 <= t[2] else ("below" if t[2] < 1 else "above")


def degree(r, name) -> int | None:
    lab = r["arms"]["ns"]["est"].get(name, {}).get("label", "")
    m = re.search(r"(\d+)$", lab)
    return int(m.group(1)) if m else None


def f3(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.3f}"


def f2(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.2f}"


def cv(c, count=False) -> str:
    """Coverage in percent with its Monte Carlo standard error (and the number of intervals)."""
    h, n, _ = c
    if not n:
        return "--"
    p = h / n
    return f"{100 * p:.1f} ({100 * np.sqrt(p * (1 - p) / n):.1f}" + (f"; {n})" if count else ")")


def pc(a, b) -> str:
    return "--" if not b else f"{100 * a / b:.0f}\\%"


def num(x, d=3) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.{d}f}".replace("-", "$-$")


def iv(c, j, d=3) -> str:
    return "--" if not c or "lo" not in c or c["lo"][j] is None else f"[{num(c['lo'][j], d)}, {num(c['hi'][j], d)}]"


def counts(cs) -> str:
    s = sorted({c[1] for c in cs if c[1]})
    return " or ".join(str(x) for x in s)


def table(src: str, caption: str, label: str, spec: str, head: list[str], rows: list[str], fit: bool = True) -> str:
    L = [SRC + src, "\\begin{table}[tbp]", "\\centering\\footnotesize", f"\\caption{{{caption}}}", f"\\label{{{label}}}"]
    L.append(("\\setlength{\\tabcolsep}{3pt}\\resizebox{\\textwidth}{!}{" if fit else "") + f"\\begin{{tabular}}{{{spec}}}")
    L += ["\\toprule", *head, "\\midrule", *rows, "\\bottomrule", "\\end{tabular}" + ("}" if fit else ""), "\\end{table}"]
    return "\n".join(L) + "\n"


def write(name: str, text: str) -> None:
    (TAB / name).write_text(text, encoding="utf-8", newline="\n")
    print("wrote", TAB / name)


# -------------------------------------------------------------------------------------------------------------- tables
ACC = (("G5_u2", "Proc."), ("cf", "\\shortstack{Spline\\\\first step}"), ("cf_u2", "\\shortstack{Spline\\\\richer}"), ("pli", "\\shortstack{Polyn.\\\\products}"),
       ("lasso", "\\shortstack{Post-\\\\lasso}"), ("T", "\\shortstack{Textbook\\\\by BIC}"), ("addlog", "\\shortstack{Additive\\\\fixed}"), ("translog", "\\shortstack{Translog\\\\fixed}"),
       ("fp", "\\shortstack{Fract.\\\\polyn.}"), ("sw", "\\shortstack{Step-\\\\wise}"), ("iv_translog", "\\shortstack{2SLS\\\\translog}"),
       ("ols_translog", "\\shortstack{OLS\\\\translog}"), ("npiv", "\\shortstack{Sieve\\\\2SLS}"))


def tab_accuracy() -> str:
    rows = []
    for t in P.TRUTHS:
        rs = cell(t)
        w, n = closer(rs, D, "pli")
        rows.append(f"{TNAME[t]} & " + " & ".join(f3(med(rs, e)) for e, _ in ACC) + f" & {rci(ratio_ci(rs, D, 'pli'))} & {pc(w, n)} \\\\")
    k = sorted({len(cell(t)) for t in P.TRUTHS})
    cap = ("The study calibrated to the Mexican survey, two regressors (per-capita expenditure, endogenous; household size, exogenous), $n = 2{,}000$: median function error, "
           "$\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$, over " + " or ".join(map(str, k)) + " replications of each truth. \\emph{The procedure is run without the symbolic searches}: its candidates are the library and the templates. "
           "Spline, first step: the control-function spline with the tuning of cross-validation; richer: two sizes above. Polynomial with products: in the two logs, total degree one to three by BIC. "
           "Post-lasso: over the products of powers of the two logs up to the fourth. Textbook by BIC: the choice by BIC among the eight textbook templates. Additive and translog, fixed: those forms imposed. "
           "Fractional polynomials and stepwise: additive families. All of these use the control columns of the procedure; 2SLS and the sieve 2SLS use the instruments alone; "
           "OLS ignores the endogeneity. Ratio: the median error of the procedure over that of the polynomial with products, with a 95\\% interval from 2{,}000 paired resamples of the replications. "
           "Last column: the share of replications in which the procedure is closer to the truth than that polynomial. Pre-specified design and estimators; the intervals of the ratios are not.")
    return table("mc.jsonl", cap, "tab:multi-accuracy", "@{}l" + "r" * (len(ACC) + 2) + "@{}", ["Truth & " + " & ".join(h for _, h in ACC) + " & \\shortstack{Ratio to\\\\polyn.} & \\shortstack{Closer\\\\than polyn.} \\\\"], rows)


COV = ((I, "Procedure"), ("pli", "Polyn., products"), ("lasso", "Post-lasso"), ("T", "Textbook by BIC"), ("translog", "Translog, fixed"), ("cf_rep", "Spline, tuning repeated"), ("cf_u2", "Spline, richer"))


def tab_coverage() -> str:
    rows, allc, rep = [], [], []
    for t in P.TRUTHS:
        rs = cell(t, boot=True)
        cs = [cov(rs, c) for c, _ in COV]
        sz = [cov(rs, c, J_SZ) for c in (I, "pli", "lasso")]
        allc += [c for (name, _), c in zip(COV, cs) if name != "cf_rep"] + sz
        rep.append(cs[5])
        rows.append(f"{TNAME[t]} & " + " & ".join(f"{cv(c)} & {f3(c[2])}" for c in cs) + " & " + " & ".join(cv(c) for c in sz) + " \\\\")
    cap = ("The same study, $n = 2{,}000$: coverage in percent of the nominal 95\\% intervals for the expenditure elasticity at the median household (Monte Carlo standard error in parentheses) and their median length; "
           f"{counts(allc)} replications with intervals for each truth, {counts(rep)} for the spline with its tuning chosen again by cross-validation in every resample. "
           "\\emph{The procedure is run without the symbolic searches.} "
           "Every interval is a percentile interval from the same 99 resamples of the rows, with the first stage computed again; the polynomial, the post-lasso and the choice among the textbook templates repeat their choice in every resample. "
           "Last three columns: coverage for the effect of household size on the share, $\\partial w/\\partial \\log x_2$, at the median household. Pre-specified.")
    head = ["& " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{h}}}" for _, h in COV) + " & \\multicolumn{3}{c}{Size effect} \\\\",
            "".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(len(COV))) + f"\\cmidrule(lr){{{2 + 2 * len(COV)}-{4 + 2 * len(COV)}}}",
            "Truth & " + " & ".join("cov. & length" for _ in COV) + " & Proc. & Polyn. & Lasso \\\\"]
    return table("mc.jsonl", cap, "tab:multi-coverage", "@{}l" + "rr" * len(COV) + "rrr@{}", head, rows)


def tab_n() -> str:
    rows = []
    for t in ("translog", "pli3", "rbf", "sr"):
        first = True
        for n in (2000, 8000, 32000):
            rs = cell(t, n)
            if not rs:
                continue
            w, k = closer(rs, D, "pli")
            c = cov(cell(t, n, boot=True), I)
            rows.append(f"{TNAME[t] if first else ''} & {n:,}".replace(",", "{,}") + f" & {len(rs)} & " + " & ".join(f3(med(rs, e)) for e in (D, "pli", "lasso", "cf", "translog"))
                        + f" & {pc(w, k)} & {100 * reported(rs):.0f}\\% & {cv(c, True)} & {f3(c[2])} \\\\")
            first = False
        rows.append("\\addlinespace")
    cap = ("The same study by sample size: median function error of the procedure, the polynomial with products, the post-lasso, the spline of the first step and the fixed translog, without the searches; "
           "the share of replications in which the procedure is closer than the polynomial; the share in which it reports an average of forms and not the spline; "
           "coverage of its interval for the elasticity at the median household (standard error; number of intervals) with its median length. No interval was computed at $n = 32{,}000$. Pre-specified.")
    head = ["Truth & $n$ & Repl. & Proc. & \\shortstack{Polyn.\\\\products} & \\shortstack{Post-\\\\lasso} & \\shortstack{Spline\\\\first step} & \\shortstack{Translog\\\\fixed} & "
            "\\shortstack{Closer\\\\than polyn.} & \\shortstack{Average\\\\reported} & Coverage & Length \\\\"]
    return table("mc.jsonl", cap, "tab:multi-n", "@{}lrrrrrrrrrrr@{}", head, rows[:-1])


VCELLS = (("translog", "base"), ("translog", "endo"), ("translog", "cfout"), ("translog", "cfout1"), ("rbf", "base"), ("rbf", "endo"), ("rbf", "cfout"))


def tab_variants() -> str:
    rows, last = [], None
    for t, v in VCELLS:
        rs, rb = cell(t, 2000, v), cell(t, 2000, v, boot=True)
        if last and last != t:
            rows.append("\\addlinespace")
        rows.append(f"{TNAME[t] if last != t else ''} & {VNAME[v]} & " + " & ".join(f3(med(rs, e)) for e in (D, "pli", "T", "ols_translog"))
                    + f" & {cv(cov(rb, I), True)} & {cv(cov(rb, 'pli'), True)} & {cv(cov(rb, 'ols_translog'), True)} & {100 * check_rate(rs):.1f}\\% & {100 * reported(rs):.0f}\\% \\\\")
        last = t
    cap = ("The same study, $n = 2{,}000$, when the endogeneity is stronger and when the control function is outside the control spline: median function error of the procedure, the polynomial with products, "
           "the BIC choice among the textbook forms and OLS translog (250 replications a cell, without the searches); coverage of the intervals of the procedure, the polynomial and OLS for the elasticity at the median household "
           "(standard error; number of intervals); the share of replications in which the check of the control-function condition rejects at 5\\%; the share in which the procedure reports an average of forms. "
           "Endogeneity $\\times 3$: the control function of the survey multiplied by three. Control function outside: a sine of the first-stage residual that the four control columns cannot represent, "
           "with three times the standard deviation of the control function of the survey, or with that standard deviation. Pre-specified.")
    head = ["& & \\multicolumn{4}{c}{Median function error} & \\multicolumn{3}{c}{Coverage, elasticity} & & \\\\", "\\cmidrule(lr){3-6}\\cmidrule(lr){7-9}",
            "Truth & Variant & Proc. & \\shortstack{Polyn.\\\\products} & \\shortstack{Textbook\\\\by BIC} & \\shortstack{OLS\\\\translog} & Proc. & Polyn. & OLS & \\shortstack{Check\\\\rejects} & \\shortstack{Average\\\\reported} \\\\"]
    return table("mc.jsonl", cap, "tab:multi-variants", "@{}llrrrrrrrrr@{}", head, rows)


def search_row(t, n):
    rs = cell(t, n, arm="s")
    pairs = [(err(r, D, arm="s"), err(r, D)) for r in rs]
    ratio = float(np.median([x / y for x, y in pairs])) if pairs else float("nan")
    d = [(x, y) for x, y in pairs if x != y]
    return rs, float(np.median([x for x, _ in pairs])), float(np.median([y for _, y in pairs])), ratio, sum(x < y for x, y in d), len(d)


def tab_search() -> str:
    rows = []
    for t, n in [(t, 2000) for t in P.TRUTHS] + [("sr", 8000)]:
        rs, ms, mn, ratio, w, k = search_row(t, n)
        if not rs:
            continue
        cs, cn = cov(rs, I, arm="s"), cov(rs, I)
        rows.append(f"{TNAME[t]} & {n:,}".replace(",", "{,}") + f" & {len(rs)} & {f3(ms)} & {f3(mn)} & {rci(ratio_ci(rs, D, D, arm_a='s'))} & {f3(ratio)} & {w} of {k} & {rci(ratio_ci(rs, D, 'pli', arm_a='s'))} & "
                    f"{cs[0]} of {cs[1]} & {cn[0]} of {cn[1]} & {100 * reported(rs, 's'):.0f}\\% & {100 * reported(rs):.0f}\\% \\\\")
    v = [err(r, D, arm="s") / err(r, D) for t in LISTED for r in cell(t, arm="s")]
    cap = ("The same study: the procedure with the three symbolic-regression searches among its candidates against the procedure without them, on the same replications (the first 40 of a cell; the searches are deterministic given their seeds). "
           "Median function error with and without; the ratio of the two medians with a 95\\% interval from 2{,}000 paired resamples of the replications; the median over the replications of the ratio of the two errors; "
           "the number of replications in which the procedure with the searches is closer to the truth, among those in which the two differ; the ratio of the median error with the searches to that of the polynomial with products on the same replications, with its interval; "
           "the number of replications in which the interval of the procedure covers the elasticity at the median household, with the searches among the candidates and without (the resamples do not repeat the searches); "
           f"the share in which an average of forms is reported. Pooled over the four truths that are textbook or library forms, the median ratio is {np.median(v):.3f} ({len(v)} replications). "
           "Pre-specified design; the intervals of the ratios are not.")
    head = ["& & & \\multicolumn{2}{c}{Median function error} & & & & & \\multicolumn{2}{c}{Interval covers} & \\multicolumn{2}{c}{Average reported} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){10-11}\\cmidrule(lr){12-13}",
            "Truth & $n$ & Repl. & with & without & \\shortstack{Ratio of\\\\medians} & \\shortstack{Median\\\\ratio} & \\shortstack{Closer\\\\with} & \\shortstack{With, over\\\\polynomial} & with & without & with & without \\\\"]
    return table("mc.jsonl", cap, "tab:multi-search", "@{}lrrrrrrrrrrrr@{}", head, rows)


BASE = [(t, 2000) for t in P.TRUTHS] + [(t, 8000) for t in ("translog", "pli3", "rbf", "sr")] + [(t, 32000) for t in ("translog", "rbf", "sr")]
POINTS = ((3, "lower quartile"), (J_EL, "median"), (5, "upper quartile"), (J_MEL, "mean, interior"))
PCI = ((I, "Proc."), ("pli", "Polyn."), ("lasso", "Lasso"), ("T", "Textb."), ("cf_u2", "Richer"))


def nfmt(n) -> str:
    return f"{n:,}".replace(",", "{,}")


def tab_points() -> str:
    """Coverage away from the median household: the elasticity at the quartiles of expenditure and its mean over the interior households."""
    rows = []
    groups = [(TNAME[t], [t]) for t in P.TRUTHS] + [("Listed truths, pooled", list(LISTED)), ("Truths on no list, pooled", ["pli3", "rbf", "sr"])]
    for i, (lab, ts) in enumerate(groups):
        rs = [r for t in ts for r in cell(t, boot=True)]
        if i == len(P.TRUTHS):
            rows.append("\\addlinespace")
        rows.append(f"{lab} & " + " & ".join(f"{100 * c[0] / c[1]:.1f}" for j, _ in POINTS for c in [cov(rs, ci, j) for ci, _ in PCI]) + " \\\\")
    cap = ("The same study, $n = 2{,}000$, without the searches: coverage in percent of the nominal 95\\% intervals for the expenditure elasticity at the lower quartile, the median and the upper quartile of expenditure per head "
           "(household size at its median) and for the mean elasticity over 50 interior households; 200 replications of each truth, so that the standard error of an entry is 1.5 points at 95\\% and 3.5 at 50\\%. "
           "Intervals of the procedure, the polynomial with products, the post-lasso, the choice by BIC among the textbook templates and the richer spline. The functionals were recorded by the pre-specified program; "
           "the specification stated its expectations for the median household only.")
    head = ["& " + " & ".join(f"\\multicolumn{{{len(PCI)}}}{{c}}{{Elasticity, {h}}}" for _, h in POINTS) + " \\\\",
            "".join(f"\\cmidrule(lr){{{2 + len(PCI) * i}-{1 + len(PCI) * (i + 1)}}}" for i in range(len(POINTS))),
            "Truth & " + " & ".join(h for _ in POINTS for _, h in PCI) + " \\\\"]
    return table("mc.jsonl", cap, "tab:multi-points", "@{}l" + "r" * (len(PCI) * len(POINTS)) + "@{}", head, rows)


def tab_degree() -> str:
    rows, last = [], None
    for t, n in BASE:
        rs = cell(t, n)
        if last is not None and last != n:
            rows.append("\\addlinespace")
        last = n
        sh = lambda name, k: 100 * np.mean([degree(r, name) == k for r in rs])  # noqa: E731
        terms = float(np.median([degree(r, "lasso") or 0 for r in rs]))
        rows.append(f"{TNAME[t]} & {nfmt(n)} & " + " & ".join(f"{sh('pli', k):.0f}" for k in (1, 2, 3)) + " & " + " & ".join(f"{sh('pl', k):.0f}" for k in (1, 2, 3)) + f" & {terms:.0f} \\\\")
    cap = ("The same study: the degree that BIC chooses, in percent of the replications of a cell, for the polynomial in the two logs with all products (total degree one to three) and for the polynomial without products, "
           "and the median number of terms that the post-lasso keeps. Without the searches. The degree of the cubic truth is three and that of the translog two. Recorded by the pre-specified program; the table is not in its specification.")
    head = ["& & \\multicolumn{3}{c}{Polynomial with products, degree} & \\multicolumn{3}{c}{Polynomial without products, degree} & \\\\", "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
            "Truth & $n$ & 1 & 2 & 3 & 1 & 2 & 3 & \\shortstack{Post-lasso\\\\terms} \\\\"]
    return table("mc.jsonl", cap, "tab:multi-degree", "@{}lrrrrrrrr@{}", head, rows)


RISK = ((D, "Proc."), ("pli", "Polyn."), ("lasso", "Lasso"), ("cf", "Spline"))


def risk(rs, name) -> tuple[float, float, float]:
    v = np.array([err(r, name) for r in rs], float)
    v = v[np.isfinite(v)]
    return float(v.mean()), float(np.sqrt((v ** 2).mean())), float(np.quantile(v, 0.9))


def tab_risk() -> str:
    rows, last = [], None
    for t, n in BASE:
        rs = cell(t, n)
        if last is not None and last != n:
            rows.append("\\addlinespace")
        last = n
        q = [risk(rs, e) for e, _ in RISK]
        rows.append(f"{TNAME[t]} & {nfmt(n)} & " + " & ".join(f3(x[k]) for k in range(3) for x in q) + " \\\\")
    cap = ("The same study: the mean, the root mean square and the 90th percentile over the replications of the function error, for the procedure (without the searches), the polynomial with products, the post-lasso "
           "and the spline of the first step. The medians are in Tables~\\ref{tab:multi-accuracy} and~\\ref{tab:multi-n} of the paper. Not in the specification.")
    head = ["& & " + " & ".join(f"\\multicolumn{{{len(RISK)}}}{{c}}{{{h}}}" for h in ("Mean", "Root mean square", "90th percentile")) + " \\\\",
            "".join(f"\\cmidrule(lr){{{3 + len(RISK) * i}-{2 + len(RISK) * (i + 1)}}}" for i in range(3)),
            "Truth & $n$ & " + " & ".join(h for _ in range(3) for _, h in RISK) + " \\\\"]
    return table("mc.jsonl", cap, "tab:multi-risk", "@{}lr" + "r" * (3 * len(RISK)) + "@{}", head, rows)


def tab_ratios() -> str:
    rows, last = [], None
    for t, n in BASE:
        rs = cell(t, n)
        if last is not None and last != n:
            rows.append("\\addlinespace")
        last = n
        rows.append(f"{TNAME[t]} & {nfmt(n)} & {len(rs)} & " + " & ".join(rci(ratio_ci(rs, D, b)) for b in ("pli", "cf", "lasso", "T", "translog")) + " \\\\")
    cap = ("The same study: the median function error of the procedure (without the searches) over that of the polynomial with products, the spline of the first step, the post-lasso, the choice by BIC among the textbook templates "
           "and the fixed translog, with 95\\% percentile intervals from 2{,}000 resamples of the replications of a cell, the same replications for the two estimators. A ratio whose interval contains one is called a tie in the paper. "
           "Not in the specification.")
    head = ["Truth & $n$ & Repl. & Polynomial, products & Spline, first step & Post-lasso & Textbook by BIC & Translog, fixed \\\\"]
    return table("mc.jsonl", cap, "tab:multi-ratios", "@{}lrrrrrrr@{}", head, rows)


TRUE_FORM = {"addlog": "addlog", "translog": "translog"}


def rate(v) -> str:
    v = list(v)
    return "--" if not v else f"{100 * np.mean(v):.1f}"


def tab_tests() -> str:
    rows, last = [], None
    for t, n in BASE:
        rs = cell(t, n)
        if last is not None and last != n:
            rows.append("\\addlinespace")
        last = n
        f = TRUE_FORM.get(t)
        tf = [r["arms"]["ns"]["est"][f]["t"] for r in rs] if f else []
        fs = [r["arms"]["ns"]["est"]["F_sel"]["t"] for r in rs]
        rows.append(f"{TNAME[t]} & {nfmt(n)} & {len(rs)} & {rate(x['u2'][2] < 0.05 for x in tf)} & {rate(x['J'][2] < 0.05 for x in tf)} & {rate(x['u2'][2] < 0.05 or x['J'][2] < 0.05 for x in tf)} & "
                    f"{rate(x['u2'][2] < 0.05 for x in fs)} & {rate(x['J'][2] < 0.05 for x in fs)} & {100 * (1 - reported(rs)):.1f} & {100 * check_rate(rs):.1f} \\\\")
    cap = ("The same study, the tests inside the procedure (without the searches), in percent of the replications of a cell at the 5\\% level. True form: the rejection of the true textbook form fitted directly, by the lack-of-fit test "
           "against the richer basis, by the $J$ test, and by either, where the truth is the additive form or the translog. First-ranked: the rejection of the formula with the smallest BIC. No form passes: the samples in which all five forms "
           "are rejected and the spline is reported. Check: the rejection of the control-function condition, which holds in these cells. The number of instrument functions is 19, 26 and 36 at the three sample sizes. "
           "The standard error of a rate of 5\\% is 1.4 points with 250 replications, 2.0 with 120 and 2.8 with 60. Recorded by the pre-specified program; the table is not in its specification.")
    head = ["& & & \\multicolumn{3}{c}{True form rejected} & \\multicolumn{2}{c}{First-ranked rejected} & & \\\\", "\\cmidrule(lr){4-6}\\cmidrule(lr){7-8}",
            "Truth & $n$ & Repl. & lack of fit & $J$ & either & lack of fit & $J$ & \\shortstack{No form\\\\passes} & \\shortstack{Check\\\\rejects} \\\\"]
    return table("mc.jsonl", cap, "tab:multi-tests", "@{}lrrrrrrrrr@{}", head, rows)


def figure() -> None:
    """Ratios of median errors by sample size with their paired intervals (paper/figures/multi_ratio_n.pdf)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5", "grid.linewidth": 0.6,
                         "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42})
    style = {"translog": ("#257de0", "o"), "pli3": ("#f47230", "s"), "rbf": ("#00b894", "^"), "sr": ("#6a4ce2", "D")}
    ns = (2000, 8000, 32000)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
    for ax, (b, title) in zip(axes, (("pli", "Procedure over the polynomial with products"), ("cf", "Procedure over the spline of the first step"))):
        ax.axhline(1.0, color="#7a7a7a", lw=1.0, ls="--", zorder=1)
        for k, t in enumerate(("translog", "pli3", "rbf", "sr")):
            xs, ys, lo, hi = [], [], [], []
            for i, n in enumerate(ns):
                rs = cell(t, n)
                if not rs:
                    continue
                r = ratio_ci(rs, D, b)
                xs.append(i + (k - 1.5) * 0.07), ys.append(r[0]), lo.append(r[0] - r[1]), hi.append(r[2] - r[0])
            c, m = style[t]
            ax.errorbar(xs, ys, yerr=[lo, hi], color=c, marker=m, ms=4, lw=1.1, capsize=2, label=TNAME[t], zorder=3)
        ax.set_xticks(range(len(ns)))
        ax.set_xticklabels([f"{n:,}" for n in ns])
        ax.set_xlabel("households")
        ax.set_title(title, fontsize=8)
        ax.set_yscale("log")
        ax.set_yticks([0.5, 0.6, 0.8, 1.0, 1.25, 1.5])
        ax.set_yticklabels(["0.5", "0.6", "0.8", "1", "1.25", "1.5"])
        ax.minorticks_off()
    axes[0].set_ylabel("ratio of median function errors")
    axes[1].legend(title="Truth", fontsize=7, title_fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    out = TAB.parent / "figures" / "multi_ratio_n.pdf"
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(OD / "multi_ratio_n.png", bbox_inches="tight", dpi=110)
    plt.close(fig)
    print("wrote", out)


def figure_cover() -> None:
    """Coverage of four 95% intervals for the elasticity at the median household by truth, n = 2,000 (paper/figures/multi_cover.pdf)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5", "grid.linewidth": 0.6,
                         "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42})
    arms = (("B5_u2", "Procedure", "#257de0", "o"), ("pli", "Polynomial with products", "#f47230", "s"), ("lasso", "Post-lasso", "#00b894", "^"), ("T", "Textbook form by BIC", "#6a4ce2", "D"))
    truths = ("addlog", "translog", "quaids", "lib", "pli3", "rbf", "sr")
    short = {"addlog": "Additive", "translog": "Translog", "quaids": "Quadratic", "lib": "Library", "pli3": "Cubic", "rbf": "Bumps", "sr": "Searched"}
    fig, ax = plt.subplots(figsize=(6.2, 2.5))
    ax.axhline(95.0, color="#7a7a7a", lw=1.0, ls="--", zorder=1)
    ax.axvline(3.5, color="#b0b0b0", lw=0.8, zorder=1)
    for k, (ci, name, c, m) in enumerate(arms):
        xs, ys, es = [], [], []
        for i, t in enumerate(truths):
            h, n, _ = cov(cell(t, 2000), ci)
            p = h / n
            xs.append(i + (k - 1.5) * 0.15), ys.append(100 * p), es.append(196 * (p * (1 - p) / n) ** 0.5)
        ax.errorbar(xs, ys, yerr=es, color=c, marker=m, ms=4, lw=0, elinewidth=1.0, capsize=2, label=name, zorder=3)
    ax.set_xticks(range(len(truths)))
    ax.set_xticklabels([short[t] for t in truths])
    ax.set_ylabel("coverage of the 95% interval, %")
    ax.set_ylim(25, 101)
    ax.text(1.5, 27, "listed forms", ha="center", fontsize=7, color="#555555")
    ax.text(5.0, 27, "on no list", ha="center", fontsize=7, color="#555555")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    out = TAB.parent / "figures" / "multi_cover.pdf"
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(OD / "multi_cover.png", bbox_inches="tight", dpi=110)
    plt.close(fig)
    print("wrote", out)


SENS_ROWS = (("The procedure (5 forms, level 5\\%, richer basis two sizes above)", "G5_u2"), ("3 forms tested", "G3_u2"), ("10 forms tested", "G10_u2"), ("Level 1\\%", "G5_u2@0.01"),
             ("Level 10\\%", "G5_u2@0.1"), ("Richer basis one size above", "G5_u1"), ("Richer basis three sizes above", "G5_u3"), ("Spline of the first step alone", "cf"))
SENS_MORE = {"jv4": "Control spline with 3 columns", "jv7": "Control spline with 6 columns", "starts5": "Five starts of each fit"}


def sens_lines():
    S = P.records(OD, "sens")
    base = [r for r in cell(*P.SENS_CELL) if r["r"] < P.R_SENS]
    out = []
    for label, name in SENS_ROWS:
        out.append((label, med(base, name), med(base, name, "elast_rms"), float(np.mean([bool(r["arms"]["ns"]["est"][name].get("rep")) for r in base])), len(base)))
    for s, label in SENS_MORE.items():
        rs = [r for r in S if r["sens"] == s]
        out.append((label, med(rs, D), med(rs, D, "elast_rms"), reported(rs), len(rs)))
    return out


def b399():
    Bq = P.records(OD, "b399")
    keys = {P.key(r) for r in Bq}
    same = [r for r in R if P.key(r) in keys]
    return {lab: {j: cov(rs, I, j) for j in (J_EL, J_SZ)} for lab, rs in (("99", same), ("399", Bq))}


def tab_sens() -> str:
    rows = [f"{lab} & {f3(a)} & {f3(b)} & {100 * c:.0f}\\% & {n} \\\\" for lab, a, b, c, n in sens_lines()]
    cap = ("The same study, sensitivity to the constants of the procedure (truth: the searched formula; $n = 2{,}000$; without the searches; no intervals): median function error, "
           "median error of the elasticity over the interior households, and the share of replications in which an average of forms is reported. The first eight rows are computed on the same 100 samples. Pre-specified.")
    a = table("mc.jsonl and sens.jsonl", cap, "tab:multi-sens", "@{}lrrrr@{}", ["Setting & \\shortstack{Function\\\\error} & \\shortstack{Elasticity\\\\error} & \\shortstack{Average\\\\reported} & Repl. \\\\"], rows, fit=False)
    q = b399()
    rows = [f"{lab} & {cv(q[lab][J_EL], True)} & {f3(q[lab][J_EL][2])} & {cv(q[lab][J_SZ], True)} & {f3(q[lab][J_SZ][2])} \\\\" for lab in ("99", "399")]
    cap = ("The same study: the interval of the procedure with 99 and with 399 resamples on the same samples (truth: translog; $n = 2{,}000$). Coverage in percent (standard error; number of intervals) and median length, "
           "for the elasticity and for the size effect at the median household. Pre-specified.")
    b = table("mc.jsonl and b399.jsonl", cap, "tab:multi-b399", "@{}lrrrr@{}", ["& \\multicolumn{2}{c}{Elasticity} & \\multicolumn{2}{c}{Size effect} \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
                                                                                 "Resamples & coverage & length & coverage & length \\\\"], rows, fit=False)
    return a + "\n" + b


def apps():
    A = P.records(OD, "app")
    return [r for r in A if r["data"] == "enigh" and not r.get("rows")], [r for r in A if r["data"] == "engel"]


def tab_app() -> str:
    E2, _ = apps()
    order = {s: i for i, s in enumerate(SHARE)}
    rows = []
    for r in sorted(E2, key=lambda r: order[r["unit"]]):
        a = r["arms"]["s"]
        e, ci, j = a["est"], a["ci"], J_EL
        v = lambda k: num(e[k]["f"][j])  # noqa: E731
        rows.append(f"{SHARE[r['unit']]} & {'yes' if e[D].get('rep') else 'no'} & {e[D].get('k', 0)} & {v(D)} & {iv(ci.get(I), j)} & {v('cf')} & {iv(ci.get('cf_rep'), j)} & {v('pli')} & {iv(ci.get('pli'), j)} & "
                    f"{v('translog')} & {iv(ci.get('translog'), j)} & {v('iv_translog')} & {iv(ci.get('iv_translog'), j)} & {v('ols_translog')} & {iv(ci.get('ols_translog'), j)} & {a['check'].get('p', float('nan')):.3f} \\\\")
    n, cl = E2[0]["n"], E2[0]["clusters"]
    cap = (f"The Mexican survey ({n:,} households in {cl:,} sampling units)".replace(",", "{,}") + ": the expenditure elasticity of eight budget shares at the median household, with the searches among the candidates; without them no form passes for any share and the procedure reports the spline of the first step. "
           "Average: whether the procedure reports an average of forms that pass the two tests ($k$ forms) or, when none passes, the spline of the first step. Intervals: 95\\%, from resamples of whole sampling units "
           "(999 for food at home, 399 for the other shares); that of the spline chooses its tuning again in every resample; 2SLS and OLS: delta method, clustered. "
           "Check: the $p$-value of the check of the control-function condition, which cannot tell a failure of the condition from a basis too small for the function. Pre-specified.")
    head = ["& & & \\multicolumn{2}{c}{With the searches} & \\multicolumn{2}{c}{Spline, first step} & \\multicolumn{2}{c}{Polyn., products} & \\multicolumn{2}{c}{Translog, control f.} & \\multicolumn{2}{c}{2SLS translog} & \\multicolumn{2}{c}{OLS translog} & \\\\",
            "".join(f"\\cmidrule(lr){{{4 + 2 * i}-{5 + 2 * i}}}" for i in range(6)),
            "Share & Average & $k$ & " + " & ".join("est. & interval" for _ in range(6)) + " & Check \\\\"]
    return table("app.jsonl", cap, "tab:multi-app", "@{}llr" + "rl" * 6 + "r@{}", head, rows)


def engel41() -> dict:
    return {r["sample"]: r for r in P.P26.read(P.P41.OUT / "app.jsonl") if "error" not in r and r["units"] == "median" and not r["cov"]}


P47 = OD.parent / "phase47"


def engel_ns() -> dict:
    """The three Engel samples without the searches (`phase47_engel_nosearch.py`, 999 resamples): unit -> record."""
    p = P47 / "app.jsonl"
    return {r["unit"]: r for r in P.P26.read(p) if "error" not in r and r.get("reps", 0) >= 999} if p.exists() else {}


def same_ci(c1, c2, j=J_EL) -> bool:
    return bool(c1 and c2 and c1.get("lo") and c2.get("lo") and abs(c1["lo"][j] - c2["lo"][j]) < 5e-4 and abs(c1["hi"][j] - c2["hi"][j]) < 5e-4)


def tab_app_engel() -> str:
    _, E1 = apps()
    A41, NS = engel41(), engel_ns()
    rows, rivals_same = [], True
    for s in ("E95", "BDP", "SHIW"):
        r = next(x for x in E1 if x["unit"] == s)
        a = r["arms"]["s"]
        e, ci, j = a["est"], a["ci"], J_EL
        c41 = A41[s]["arms"]["s"]["ci"][I]
        v = lambda k: num(e[k]["f"][j])  # noqa: E731
        if rows and NS:
            rows.append("\\addlinespace")
        rows.append(f"{SNAME[s]} & {r['n']:,}".replace(",", "{,}") + f" & with & {e[D].get('k', 0)} & {v(D)} & {iv(ci.get(I), j)} & {iv(c41, j)} & {100 * ci[I]['fell']:.0f}\\% & {v('cf_u2')} & {iv(ci.get('cf_u2'), j)} & "
                    f"{v('pli')} & {iv(ci.get('pli'), j)} & {v('cf')} & {iv(ci.get('cf_rep'), j)} \\\\")
        if s in NS:
            b = NS[s]["arms"]["ns"]
            e2, ci2 = b["est"], b["ci"]
            same = all(abs(e2[k]["f"][j] - e[k]["f"][j]) < 5e-4 for k in ("cf_u2", "pli", "cf")) and all(same_ci(ci2.get(k), ci.get(k)) for k in ("cf_u2", "pli", "cf_rep"))
            rivals_same = rivals_same and same
            riv = " & ".join(["", ""] * 3) if same else f"{num(e2['cf_u2']['f'][j])} & {iv(ci2.get('cf_u2'), j)} & {num(e2['pli']['f'][j])} & {iv(ci2.get('pli'), j)} & {num(e2['cf']['f'][j])} & {iv(ci2.get('cf_rep'), j)}"
            rows.append(f" & & without & {e2[D].get('k', 0)} & {num(e2[D]['f'][j])} & {iv(ci2.get(I), j)} & -- & {100 * ci2[I]['fell']:.0f}\\% & {riv} \\\\")
    cap = ("The food share on the three Engel samples with 999 resamples: the expenditure elasticity at the median household. Procedure: the tested average ($k$ forms), "
           + ("without the searches among the candidates, which is the procedure as defined, and with them, " if NS else "with the searches among the candidates, ")
           + "with its interval from 999 resamples and, beside it, "
           "the interval from 99 resamples (supplement, Table~\\ref{tab:engel2-main}); fell: the share of the 999 resamples in which no form passed and the spline of the resample was used. "
           "Richer spline, polynomial in logs by BIC (its choice repeated in every resample) and the spline of the first step with its tuning chosen again in every resample: from the same 999 resamples"
           + ((", which do not depend on the candidates and are the same in the two rows of a sample" if rivals_same else "") + ". The rows with the searches were pre-specified; the rows without them were computed "
              "with the same program and seeds after the rows with the searches were known, and are not pre-specified." if NS else ". Pre-specified."))
    head = ["& & & & \\multicolumn{4}{c}{Procedure} & \\multicolumn{2}{c}{Spline, richer} & \\multicolumn{2}{c}{Polynomial in logs} & \\multicolumn{2}{c}{Spline, first step} \\\\",
            "\\cmidrule(lr){5-8}\\cmidrule(lr){9-10}\\cmidrule(lr){11-12}\\cmidrule(lr){13-14}",
            "Sample & $n$ & Searches & $k$ & est. & interval, 999 & interval, 99 & fell & est. & interval & est. & interval & est. & interval \\\\"]
    return table("app.jsonl, experiments/phase47/app.jsonl and experiments/phase41/app.jsonl", cap, "tab:multi-app-engel", "@{}lrlrrllrrlrlrl@{}", head, rows)


def facts_engel_ns() -> str:
    """The numbers of the three Engel samples without the searches, beside those with them (plain text for the paper's paragraphs)."""
    _, E1 = apps()
    NS, j = engel_ns(), J_EL
    L = ["# The three Engel samples with the procedure as defined (without the searches)", "",
         "Written by `experiments/phase42_tables.py --engel` from `experiments/phase47/app.jsonl` (without the searches; not pre-specified: run after the results with the searches were known, "
         "same code path and seeds) and `experiments/phase42/app.jsonl` (with the searches; pre-specified). Elasticity of the food share at the median household; intervals from 999 resamples.", ""]
    f3 = lambda x: "-" if x is None else f"{x:.3f}"  # noqa: E731
    pci = lambda c: "-" if not c or not c.get("lo") or c["lo"][j] is None else f"[{c['lo'][j]:.3f}, {c['hi'][j]:.3f}]"  # noqa: E731
    ln = lambda c: c["hi"][j] - c["lo"][j]  # noqa: E731
    for s in ("E95", "BDP", "SHIW"):
        r = next(x for x in E1 if x["unit"] == s)
        a, lite = r["arms"]["s"], r["arms"].get("ns", {})
        L += [f"## {s} ({SNAME[s]}, n = {r['n']})", ""]
        L.append(f"- with the searches: D {f3(a['est'][D]['f'][j])} {pci(a['ci'].get(I))}, k = {a['est'][D].get('k', 0)}, top weight {a['est'][D].get('top', float('nan')):.3f}, fell {a['ci'][I]['fell']:.3f}, length {ln(a['ci'][I]):.3f}")
        if s not in NS:
            L += ["- without the searches: no record", ""]
            continue
        b = NS[s]["arms"]["ns"]
        e, ci = b["est"], b["ci"]
        L.append(f"- without the searches: D {f3(e[D]['f'][j])} {pci(ci.get(I))}, k = {e[D].get('k', 0)}, top weight {e[D].get('top', float('nan')):.3f}, fell {ci[I]['fell']:.3f}, length {ln(ci[I]):.3f}; "
                 f"length without over with {ln(ci[I]) / ln(a['ci'][I]):.2f}; the point estimate equals the one stored with the pre-specified run (its arm without the searches, no interval): "
                 f"{bool(lite) and abs(lite['est'][D]['f'][j] - e[D]['f'][j]) < 1e-9}")
        L.append(f"- the forms averaged without the searches: {'; '.join(map(str, e[D].get('forms', []))) or 'none (the spline)'}")
        L.append(f"- the forms averaged with the searches: {'; '.join(map(str, a['est'][D].get('forms', []))) or 'none (the spline)'}")
        for k, c, name in ((I, I, None), ("Bc5_u2", "Bc5_u2", "interval with the tuning repeated"), ("Bs5_u2", "Bs5_u2", "Bs5_u2"), ("Bu5_u2", "Bu5_u2", "Bu5_u2"), ("W5_u2", "W5_u2", "interval with the tests held")):
            if name and ci.get(c):
                L.append(f"- {name} ({c}): {pci(ci.get(c))}; with the searches {pci(a['ci'].get(c))}")
        for k, c, name in (("pli", "pli", "polynomial in logs by BIC"), ("lasso", "lasso", "post-lasso"), ("cf", "cf_rep", "spline of the first step, tuning repeated"), ("cf_u2", "cf_u2", "richer spline"),
                           ("T", "T", "template by BIC"), ("addlog", "addlog", "Working-Leser form (control function)"), ("translog", "translog", "quadratic in logs (control function)")):
            if k in e:
                L.append(f"- {name} ({k}): {f3(e[k]['f'][j])} {pci(ci.get(c))}; in the run with the searches {f3(a['est'][k]['f'][j]) if k in a['est'] else '-'} {pci(a['ci'].get(c))}; "
                         f"length of I without the searches over its length {ln(ci[I]) / ln(ci[c]):.2f}" if ci.get(c) and ci[c].get('lo') and ci[c]['lo'][j] is not None else
                         f"- {name} ({k}): {f3(e[k]['f'][j])}; in the run with the searches {f3(a['est'][k]['f'][j]) if k in a['est'] else '-'}")
        ck = b.get("check", {})
        L.append(f"- check of the control-function condition: p = {ck.get('p', float('nan')):.3f}; forms passing (u2) {b.get('passing', {}).get('u2')} of {b.get('n_forms')} distinct forms, {b.get('n_candidates')} candidates; tuning {b.get('tuning')}")
        L.append("")
    return "\n".join(L) + "\n"


EXPECTED = {
    "E1": "True textbook form rejected by each test in 2--8\\%",
    "E2": "A loss to the polynomial under the two simplest truths",
    "E3": "A tie with the polynomial under translog, cubic and bumps",
    "E4": "A gain over the polynomial under the library form and the searched formula",
    "E5": "Closer than the spline of the first step, pooled and in most truths",
    "E6": "A loss to the true translog fitted directly",
    "E7": "OLS at least 2.5 times the error; 2SLS at least 1.1 times in 5 truths of 7",
    "E8": "Coverage 91--98\\% under the four listed truths, elasticity and size effect",
    "E9": "Coverage 84--94\\% under the three truths on no list",
    "E10": "Length near the polynomial's and the spline's; at most 0.6 of the spline's with tuning repeated",
    "E11": "No form passes in at least 60\\% of resamples; holding the tests changes coverage by at most 3 points",
    "E12": "$n = 8{,}000$: gain under the searched formula, tie elsewhere, loss to the spline, coverage",
    "E13": "Stronger endogeneity: coverage at least 90\\%; control function outside: a loss, check silent",
    "E14": "Searches: no effect under listed truths, a gain under the searched formula",
    "E15": "Error within 8\\% under every change of the constants",
    "E16": "399 against 99 resamples: coverage within 5 points, length 0.95--1.10",
    "E17": "$n = 32{,}000$: near the true translog, gain under bumps, loss under the searched formula",
    "E18": "Control function outside at the survey's scale: no loss, coverage at least 88\\%",
    "A1": "Survey: an average for at most 3 of 8 shares; the check rejects for at least 5",
    "A2": "Food at home: elasticity 0.41--0.47, within 0.03 of the spline's",
    "A3": "Engel samples: same estimate; length with 999 resamples within 15\\% (20\\%)",
    "A4": "Food at home: share within $[0, 1]$, elasticity not negative",
    "A5": "Food at home: length 0.8--1.3 of the polynomial's; the spline's at least twice",
}


def results() -> dict:
    """One short line of numbers for each expectation, computed here from the records (checked against expectations.md)."""
    o = {}
    cs = [("addlog", 2000, "addlog"), ("translog", 2000, "translog"), ("translog", 8000, "translog")]
    o["E1"] = "; ".join(f"{100 * rej(cell(t, n), f, 'u2'):.1f}\\% and {100 * rej(cell(t, n), f, 'J'):.1f}\\%" for t, n, f in cs)
    ratio = {t: med(cell(t), D) / med(cell(t), "pli") for t in P.TRUTHS}
    win = {t: closer(cell(t), D, "pli") for t in P.TRUTHS}
    show = lambda ts: "; ".join(f"closer in {100 * win[t][0] / win[t][1]:.0f}\\%, ratio {ratio[t]:.2f}" for t in ts)  # noqa: E731
    o["E2"], o["E3"], o["E4"] = show(("addlog", "quaids")), show(("translog", "pli3", "rbf")), show(("lib", "sr"))
    a = [closer(cell(t), D, "cf") for t in P.TRUTHS]
    rr = [med(cell(t), D) / med(cell(t), "cf") for t in P.TRUTHS]
    o["E5"] = f"closer in {100 * sum(x for x, _ in a) / sum(y for _, y in a):.0f}\\%; ratios {min(rr):.2f} to {max(rr):.2f}"
    w = {n: closer(cell("translog", n), D, "translog") for n in (2000, 8000)}
    o["E6"] = "; ".join(f"closer in {100 * w[n][0] / w[n][1]:.0f}\\%" for n in w)
    ro = [med(cell(t), "ols_translog") / med(cell(t), D) for t in P.TRUTHS]
    ri = [med(cell(t), "iv_translog") / med(cell(t), D) for t in P.TRUTHS]
    o["E7"] = f"OLS {min(ro):.1f} to {max(ro):.1f} times; 2SLS at least 1.1 times in {sum(r >= 1.1 for r in ri)} of 7"
    c = [cov(cell(t, boot=True), I, j) for t in LISTED for j in (J_EL, J_SZ)]
    o["E8"] = f"{100 * min(h / n for h, n, _ in c):.1f}\\% to {100 * max(h / n for h, n, _ in c):.1f}\\%"
    c = [cov(cell(t, boot=True), I) for t in ("sr", "pli3", "rbf")]
    o["E9"] = ", ".join(f"{100 * h / n:.1f}\\%" for h, n, _ in c)
    ln = lambda t, ci, tuned=False: cov([r for r in cell(t, boot=True) if not tuned or "cf_rep" in r["arms"]["ns"]["ci"]], ci)[2]  # noqa: E731
    a = [ln(t, I) / ln(t, "pli") for t in LISTED]
    b = [ln(t, I) / ln(t, "cf_held") for t in LISTED]
    d = [ln(t, I, True) / ln(t, "cf_rep", True) for t in LISTED]
    o["E10"] = f"{min(a):.2f}--{max(a):.2f}; {min(b):.2f}--{max(b):.2f}; {min(d):.2f}--{max(d):.2f}"
    fell = [float(np.median([r["arms"]["ns"]["ci"][I]["fell"] for r in cell(t, boot=True)])) for t in LISTED]
    hb = [cov(cell(t, boot=True), I)[:2] for t in LISTED]
    hw = [cov(cell(t, boot=True), "W5_u2")[:2] for t in LISTED]
    o["E11"] = f"{100 * min(fell):.0f}--{100 * max(fell):.0f}\\% under the listed truths; {100 * sum(h for h, _ in hb) / sum(n for _, n in hb):.1f}\\% against {100 * sum(h for h, _ in hw) / sum(n for _, n in hw):.1f}\\%"
    r8 = {t: med(cell(t, 8000), D) / med(cell(t, 8000), "pli") for t in ("translog", "pli3", "rbf", "sr")}
    c8 = {t: med(cell(t, 8000), D) / med(cell(t, 8000), "cf") for t in ("translog", "pli3")}
    o["E12"] = f"ratio to polynomial {r8['sr']:.2f}; {r8['translog']:.2f}, {r8['pli3']:.2f}, {r8['rbf']:.2f}; to spline {c8['translog']:.2f}, {c8['pli3']:.2f}"
    en = cell("translog", 2000, "endo", boot=True) + cell("rbf", 2000, "endo", boot=True)
    ce = cov(en, I)
    rc = [med(cell(t, 2000, "cfout"), D) / med(cell(t, 2000, "cfout"), "pli") for t in ("translog", "rbf")]
    out = [r for t in ("translog", "rbf") for r in cell(t, 2000, "cfout")]
    chk = np.mean([r["arms"]["ns"]["check"].get("p", 1.0) < 0.05 for r in out])
    o["E13"] = f"coverage {100 * ce[0] / ce[1]:.1f}\\%; ratios {rc[0]:.2f} and {rc[1]:.2f}, check rejects {100 * chk:.1f}\\%"
    v = [err(r, D, arm="s") / err(r, D) for t in LISTED for r in cell(t, arm="s")]
    s2, s8 = search_row("sr", 2000), search_row("sr", 8000)
    o["E14"] = f"median ratio {np.median(v):.3f}; closer in {s2[4]} of {s2[5]} and {s8[4]} of {s8[5]}"
    sl = sens_lines()
    ref = sl[0][1]
    dev = [abs(x[1] / ref - 1) for x in sl[1:] if not x[0].startswith("Spline")]
    o["E15"] = f"largest change {100 * max(dev):.1f}\\%"
    q = b399()
    o["E16"] = (f"{100 * q['99'][J_EL][0] / q['99'][J_EL][1]:.1f}\\% and {100 * q['399'][J_EL][0] / q['399'][J_EL][1]:.1f}\\%; length ratio {q['399'][J_EL][2] / q['99'][J_EL][2]:.2f}")
    q32 = {t: {e: med(cell(t, 32000), e) for e in (D, "pli", "translog", "cf")} for t in ("translog", "rbf", "sr")}
    o["E17"] = (f"{q32['translog'][D] / q32['translog']['translog']:.2f} of translog; {q32['rbf'][D] / q32['rbf']['pli']:.2f} and {q32['sr'][D] / q32['sr']['pli']:.2f} of polynomial")
    o1 = cell("translog", 2000, "cfout1")
    c1 = cov(cell("translog", 2000, "cfout1", boot=True), I)
    o["E18"] = f"ratio {med(o1, D) / med(o1, 'pli'):.2f}; coverage {100 * c1[0] / c1[1]:.1f}\\%"
    E2, E1 = apps()
    o["A1"] = f"{sum(bool(r['arms']['s']['est'][D].get('rep')) for r in E2)} of {len(E2)}; {sum(r['arms']['s']['check'].get('p', 1.0) < 0.05 for r in E2)}"
    f = next(r for r in E2 if r["unit"] == "food_home")
    e, ci, sh = f["arms"]["s"]["est"], f["arms"]["s"]["ci"], f["arms"]["s"]["shape"]
    o["A2"] = f"{e[D]['f'][J_EL]:.3f} and {e['cf']['f'][J_EL]:.3f}"
    L = {k: ci[k]["hi"][J_EL] - ci[k]["lo"][J_EL] for k in (I, "pli", "cf_rep")}
    o["A5"] = f"{L[I] / L['pli']:.2f} of the polynomial's; spline's {L['cf_rep'] / L[I]:.2f} times"
    o["A4"] = f"outside for {100 * sh['outside']:.2f}\\%; negative for {100 * sh['elast_negative']:.2f}\\%"
    A41 = engel41()
    rt = []
    for r in E1:
        c, c41 = r["arms"]["s"]["ci"][I], A41[r["unit"]]["arms"]["s"]["ci"][I]
        rt.append((c["hi"][4] - c["lo"][4]) / (c41["hi"][4] - c41["lo"][4]))
    o["A3"] = f"same in {sum(bool(r.get('same_D')) for r in E1)} of {len(E1)}; length ratios {min(rt):.2f} to {max(rt):.2f}"
    return o


def scored() -> dict:
    out = {}
    for line in (OD / "expectations.md").read_text(encoding="utf-8").splitlines():
        m = re.match(r"- \*\*([EA]\d+)[^*]*\*\*: (met|NOT met|not yet)\. (.*)", line)
        if m:
            out[m.group(1)] = (m.group(2), m.group(3))
    return out


def tab_expect() -> str:
    S, res = scored(), results()
    tags = [f"E{i}" for i in range(1, 19)] + [f"A{i}" for i in range(1, 6)]
    rows = []
    for t in tags:
        if t == "A1":
            rows.append("\\addlinespace")
        rows.append(f"{t} & {EXPECTED[t]} & {res[t]} & {'met' if S[t][0] == 'met' else 'not met'} \\\\")
    k = sum(S[t][0] == "met" for t in tags[:18])
    ka = sum(S[t][0] == "met" for t in tags[18:])
    cap = (f"The expectations fixed with the specification of the study, before any replication of its design, and what was found: {k} of 18 on the Monte Carlo and {ka} of 5 on the applications were met. "
           "Each expectation was a band written from a few trial replications outside the design; the bands and the scoring are in the replication files. Ratios are of median function errors, the procedure over the rival.")
    return table("expectations.md and the records", cap, "tab:multi-expect", "@{}llll@{}", ["& Expected & Found & \\\\"], rows)


# --------------------------------------------------------------------------------------------------------------- facts
def facts() -> str:
    L = ["# Phase 42: the numbers that the text quotes", "", "Written by `experiments/phase42_tables.py --facts` from the records (`mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl`). "
         "Names: D = G5_u2 (the procedure), I = B5_u2 (its interval), cf = the spline of the first step, cf_u2 = the richer spline, pli = the polynomial with products, "
         "cf_rep = the interval of the spline with its tuning chosen again in every resample. Errors are medians over the replications of a cell; arm ns (no searches) unless said.", ""]
    P_ = L.append
    A = P.records(OD, "app")
    P_(f"- replications {len(R)}; with intervals {sum('ci' in r['arms']['ns'] for r in R)}; with the tuning repeated {sum('cf_rep' in r['arms']['ns'].get('ci', {}) for r in R)}; "
       f"with searches {sum('s' in r['arms'] for r in R)}; sensitivity units {len(P.records(OD, 'sens'))}; units with 399 resamples {len(P.records(OD, 'b399'))}; application units {len(A)}; cells {len(BY)}")
    S = scored()
    tags = [f"E{i}" for i in range(1, 19)] + [f"A{i}" for i in range(1, 6)]
    P_(f"- expectations met: {sum(S[t][0] == 'met' for t in tags[:18])} of 18 ({', '.join(t for t in tags[:18] if S[t][0] == 'met')}); not met: {', '.join(t for t in tags[:18] if S[t][0] != 'met')}; "
       f"applications met: {', '.join(t for t in tags[18:] if S[t][0] == 'met')}; not met: {', '.join(t for t in tags[18:] if S[t][0] != 'met')}")
    P_("")
    P_("## Accuracy, n = 2,000, base")
    P_("")
    ests = (D, "F_u2", "cf", "cf_u2", "cf_big", "T", "addlog", "translog", "pl", "pli", "fp", "sw", "lasso", "ols_translog", "iv_translog", "npiv")
    for t in P.TRUTHS:
        rs = cell(t)
        P_(f"- {t} ({len(rs)} replications): function error " + ", ".join(f"{e} {med(rs, e):.3f}" for e in ests))
        P_(f"  - elasticity error: " + ", ".join(f"{e} {med(rs, e, 'elast_rms'):.3f}" for e in ests) + "; size-effect error: " + ", ".join(f"{e} {med(rs, e, 'size_rms'):.3f}" for e in (D, "cf", "pli", "lasso", "translog")))
        P_("  - D closer than: " + "; ".join(f"{b} {closer(rs, D, b)[0]} of {closer(rs, D, b)[1]} ({100 * closer(rs, D, b)[0] / closer(rs, D, b)[1]:.1f}%), ratio of medians {med(rs, D) / med(rs, b):.3f}"
                                           for b in ("pli", "pl", "cf", "cf_u2", "cf_big", "lasso", "translog", "T", "iv_translog", "ols_translog", "npiv"))
           + f"; elasticity: closer than pli {closer(rs, D, 'pli', 'elast_rms')[0]} of {closer(rs, D, 'pli', 'elast_rms')[1]}, ratio {med(rs, D, 'elast_rms') / med(rs, 'pli', 'elast_rms'):.3f}")
        fs = [r["arms"]["ns"]["est"]["F_sel"]["t"] for r in rs]
        P_(f"  - an average reported in {100 * reported(rs):.1f}%; forms averaged (median) {np.median([r['arms']['ns']['est'][D].get('k', 0) for r in rs]):.0f}; first-ranked formula rejected: lack of fit "
           f"{100 * np.mean([x['u2'][2] < 0.05 for x in fs]):.1f}%, J {100 * np.mean([x['J'][2] < 0.05 for x in fs]):.1f}%; check rejects {100 * check_rate(rs):.1f}%")
    pool = [r for t in P.TRUTHS for r in cell(t)]
    for b in ("pli", "cf", "cf_u2", "lasso", "translog", "iv_translog", "ols_translog"):
        w, n = closer(pool, D, b)
        P_(f"- pooled over the seven truths, D closer than {b}: {w} of {n} ({100 * w / n:.1f}%)")
    r_ = [med(cell(t), D) / med(cell(t), "pli") for t in P.TRUTHS]
    P_(f"- ratio of the median error of D to that of pli over the seven truths: {min(r_):.3f} to {max(r_):.3f}; to cf: " + ", ".join(f"{t} {med(cell(t), D) / med(cell(t), 'cf'):.3f}" for t in P.TRUTHS))
    P_(f"- OLS translog over D: " + ", ".join(f"{t} {med(cell(t), 'ols_translog') / med(cell(t), D):.2f}" for t in P.TRUTHS) + "; 2SLS translog over D: "
       + ", ".join(f"{t} {med(cell(t), 'iv_translog') / med(cell(t), D):.2f}" for t in P.TRUTHS))
    P_(f"- the true textbook form rejected (lack of fit / J): " + "; ".join(f"{t} n={n}: {100 * rej(cell(t, n), f, 'u2'):.1f}% / {100 * rej(cell(t, n), f, 'J'):.1f}%"
                                                                              for t, n, f in (("addlog", 2000, "addlog"), ("translog", 2000, "translog"), ("translog", 8000, "translog"))))
    P_("")
    P_("## Coverage and length, elasticity at the median household, n = 2,000, base (hits of n; median length)")
    P_("")
    CI = (I, "W5_u2", "Bu5_u2", "Bc5_u2", "Bs5_u2", "cf_held", "cf_rep", "cf_u2", "cf_big", "T", "addlog", "translog", "pl", "pli", "lasso", "ols_translog", "iv_translog")
    for t in P.TRUTHS:
        rs = cell(t, boot=True)
        P_(f"- {t}: " + "; ".join(f"{c} {cv(cov(rs, c), True)} {cov(rs, c)[2]:.3f}" for c in CI))
        P_(f"  - size effect: " + "; ".join(f"{c} {cv(cov(rs, c, J_SZ), True)} {cov(rs, c, J_SZ)[2]:.3f}" for c in (I, "pli", "lasso", "translog", "cf_rep", "cf_u2"))
           + "; mean elasticity: " + "; ".join(f"{c} {cv(cov(rs, c, J_MEL), True)}" for c in (I, "pli", "lasso", "cf_u2")))
        P_(f"  - resamples in which no form passed (median share) {np.median([r['arms']['ns']['ci'][I]['fell'] for r in rs]):.3f}; length of I over pli {cov(rs, I)[2] / cov(rs, 'pli')[2]:.2f}, over cf_held "
           f"{cov(rs, I)[2] / cov(rs, 'cf_held')[2]:.2f}, over cf_u2 {cov(rs, I)[2] / cov(rs, 'cf_u2')[2]:.2f}")
    for name, ts in (("listed truths (addlog, translog, quaids, lib)", LISTED), ("truths on no list (pli3, rbf, sr)", ("pli3", "rbf", "sr")), ("all seven", P.TRUTHS)):
        rs = [r for t in ts for r in cell(t, boot=True)]
        P_(f"- pooled, {name}: " + "; ".join(f"{c} {cv(cov(rs, c), True)}" for c in (I, "W5_u2", "pli", "lasso", "translog", "cf_rep", "cf_u2")) + f"; size effect: I {cv(cov(rs, I, J_SZ), True)}, pli {cv(cov(rs, 'pli', J_SZ), True)}")
    P_("")
    P_("## By sample size")
    P_("")
    for t in ("translog", "pli3", "rbf", "sr"):
        for n in (2000, 8000, 32000):
            rs = cell(t, n)
            if not rs:
                continue
            w, k = closer(rs, D, "pli")
            rb = cell(t, n, boot=True)
            P_(f"- {t}, n = {n} ({len(rs)} replications): " + ", ".join(f"{e} {med(rs, e):.3f}" for e in (D, "F_u2", "cf", "cf_u2", "pli", "pl", "lasso", "translog", "T", "sw", "iv_translog", "ols_translog", "npiv"))
               + f"; D closer than pli {w} of {k} ({100 * w / k:.1f}%), ratio to pli {med(rs, D) / med(rs, 'pli'):.3f}, to cf {med(rs, D) / med(rs, 'cf'):.3f}, to lasso {med(rs, D) / med(rs, 'lasso'):.3f}; "
               f"average reported {100 * reported(rs):.0f}%"
               + ("" if not rb else f"; coverage: I {cv(cov(rb, I), True)} length {cov(rb, I)[2]:.3f}, pli {cv(cov(rb, 'pli'), True)} {cov(rb, 'pli')[2]:.3f}, lasso {cv(cov(rb, 'lasso'), True)} {cov(rb, 'lasso')[2]:.3f}, "
                                        f"cf_rep {cv(cov(rb, 'cf_rep'), True)}, cf_u2 {cv(cov(rb, 'cf_u2'), True)}; size effect: I {cv(cov(rb, I, J_SZ), True)}, pli {cv(cov(rb, 'pli', J_SZ), True)}"))
    P_("")
    P_("## Variants, n = 2,000")
    P_("")
    for t, v in VCELLS:
        rs, rb = cell(t, 2000, v), cell(t, 2000, v, boot=True)
        P_(f"- {t}, {VPLAIN[v]} ({len(rs)} replications): " + ", ".join(f"{e} {med(rs, e):.3f}" for e in (D, "cf", "pli", "T", "translog", "lasso", "ols_translog", "iv_translog"))
           + f"; ratio to pli {med(rs, D) / med(rs, 'pli'):.2f}; coverage: I {cv(cov(rb, I), True)}, pli {cv(cov(rb, 'pli'), True)}, ols_translog {cv(cov(rb, 'ols_translog'), True)}, iv_translog {cv(cov(rb, 'iv_translog'), True)}, "
             f"cf_rep {cv(cov(rb, 'cf_rep'), True)}; check rejects {100 * check_rate(rs):.1f}%; average reported {100 * reported(rs):.0f}%")
    en = cell("translog", 2000, "endo", boot=True) + cell("rbf", 2000, "endo", boot=True)
    out = [r for t in ("translog", "rbf") for r in cell(t, 2000, "cfout")]
    P_(f"- endo, the two truths pooled: I {cv(cov(en, I), True)}, OLS translog {cv(cov(en, 'ols_translog'), True)}; cfout pooled: check rejects {100 * check_rate(out):.1f}%")
    o1, b0 = cell("translog", 2000, "cfout1"), cell("translog")
    P_(f"- cfout1: error of D over that in the base cell {med(o1, D) / med(b0, D):.3f}")
    P_("")
    P_("## The searches (arm s against arm ns on the same replications)")
    P_("")
    for t, n in [(t, 2000) for t in P.TRUTHS] + [("sr", 8000)]:
        rs, ms, mn, ratio, w, k = search_row(t, n)
        P_(f"- {t}, n = {n}: {len(rs)} replications; median error with {ms:.3f}, without {mn:.3f}; median ratio {ratio:.3f}; closer with the searches in {w} of {k}; "
           f"average reported with {100 * reported(rs, 's'):.0f}%, without {100 * reported(rs):.0f}%; elasticity error with {med(rs, D, 'elast_rms', 's'):.3f}, without {med(rs, D, 'elast_rms'):.3f}; "
           f"coverage of I with the searches {cv(cov(rs, I, arm='s'), True)}")
    v = [err(r, D, arm="s") / err(r, D) for t in LISTED for r in cell(t, arm="s")]
    P_(f"- listed truths pooled: median ratio {np.median(v):.3f} ({len(v)} replications)")
    P_("")
    P_("## Ratios of median function errors with paired 95% intervals (2,000 resamples of the replications); arm ns")
    P_("")
    for t, n in BASE:
        rs = cell(t, n)
        P_(f"- {t}, n = {n}: " + "; ".join(f"D/{b} {rci(ratio_ci(rs, D, b), 3)} ({tie(ratio_ci(rs, D, b))})" for b in ("pli", "pl", "cf", "cf_u2", "lasso", "T", "addlog", "translog", "fp", "sw", "iv_translog", "npiv"))
           + f"; elasticity error D/pli {rci(ratio_ci(rs, D, 'pli', 'elast_rms'), 3)}; ols_translog/D {rci(ratio_ci(rs, 'ols_translog', D), 2)}")
    for t, v in VCELLS:
        if v != "base":
            rs = cell(t, 2000, v)
            P_(f"- {t}, {VPLAIN[v]}: " + "; ".join(f"D/{b} {rci(ratio_ci(rs, D, b), 3)}" for b in ("pli", "cf", "T", "translog", "lasso", "ols_translog", "iv_translog")))
    P_("")
    P_("## The searches: ratios with paired intervals, the procedure with the searches against the rivals, coverage with the searches")
    P_("")
    for t, n in [(t, 2000) for t in P.TRUTHS] + [("sr", 8000)]:
        rs = cell(t, n, arm="s")
        cs, cn = cov(rs, I, arm="s"), cov(rs, I)
        P_(f"- {t}, n = {n} ({len(rs)} replications): ratio of medians with/without {rci(ratio_ci(rs, D, D, arm_a='s'), 3)} ({tie(ratio_ci(rs, D, D, arm_a='s'))}); with the searches over pli {rci(ratio_ci(rs, D, 'pli', arm_a='s'), 3)}, "
           f"over cf {rci(ratio_ci(rs, D, 'cf', arm_a='s'), 3)}, over lasso {rci(ratio_ci(rs, D, 'lasso', arm_a='s'), 3)}; without, on the same replications, over pli {rci(ratio_ci(rs, D, 'pli'), 3)}; "
           f"I covers with the searches {cs[0]} of {cs[1]} (length {cs[2]:.3f}), without {cn[0]} of {cn[1]} (length {cn[2]:.3f}); size effect with {cov(rs, I, J_SZ, 's')[0]} of {cov(rs, I, J_SZ, 's')[1]}, without {cov(rs, I, J_SZ)[0]} of {cov(rs, I, J_SZ)[1]}")
    for name, ts in (("listed truths", LISTED), ("truths on no list", ("pli3", "rbf", "sr")), ("all seven", P.TRUTHS)):
        rs = [r for t in ts for r in cell(t, arm="s")]
        cs, cn = cov(rs, I, arm="s"), cov(rs, I)
        P_(f"- pooled, {name}, n = 2,000: I covers with the searches {cv(cs, True)}, without on the same replications {cv(cn, True)}")
    P_("")
    P_("## Coverage away from the median household (n = 2,000, base, arm ns): elasticity at the lower quartile (3), the median (4), the upper quartile (5) of expenditure, at the two other household sizes (6, 7), mean over interior households (11)")
    P_("")
    CIS = (I, "W5_u2", "pli", "pl", "lasso", "T", "addlog", "translog", "cf_rep", "cf_u2", "cf_big", "iv_translog")
    groups = [(t, [t]) for t in P.TRUTHS] + [("listed pooled", list(LISTED)), ("no list pooled", ["pli3", "rbf", "sr"])]
    for lab, ts in groups:
        rs = [r for t in ts for r in cell(t, boot=True)]
        for j in (3, 4, 5, 6, 7, 11):
            P_(f"- {lab}, functional {j}: " + "; ".join(f"{c} {cv(cov(rs, c, j), True)} {cov(rs, c, j)[2]:.3f}" for c in CIS))
        P_(f"- {lab}, size effect (8): " + "; ".join(f"{c} {cv(cov(rs, c, J_SZ), True)}" for c in CIS) + "; mean size effect (12): " + "; ".join(f"{c} {cv(cov(rs, c, 12), True)}" for c in (I, "pli", "lasso", "T", "cf_u2")))
    for n in (8000,):
        for t in ("translog", "pli3", "rbf", "sr"):
            rs = cell(t, n, boot=True)
            for j in (3, 4, 5, 11):
                P_(f"- {t}, n = {n}, functional {j}: " + "; ".join(f"{c} {cv(cov(rs, c, j), True)}" for c in (I, "pli", "lasso", "T", "cf_u2")))
    P_("")
    P_("## The degree chosen by BIC (share of replications with degree 1 / 2 / 3) and the terms of the post-lasso (median)")
    P_("")
    for t, n in BASE:
        rs = cell(t, n)
        sh = lambda name: " / ".join(f"{100 * np.mean([degree(r, name) == k for r in rs]):.0f}%" for k in (1, 2, 3))  # noqa: E731
        P_(f"- {t}, n = {n}: pli {sh('pli')}; pl {sh('pl')}; lasso terms {np.median([degree(r, 'lasso') or 0 for r in rs]):.0f}")
    P_("")
    P_("## The tests inside the procedure (arm ns, 5%)")
    P_("")
    for t, n in BASE:
        rs = cell(t, n)
        f = TRUE_FORM.get(t)
        tf = [r["arms"]["ns"]["est"][f]["t"] for r in rs] if f else []
        fs = [r["arms"]["ns"]["est"]["F_sel"]["t"] for r in rs]
        P_(f"- {t}, n = {n} ({len(rs)} replications): true form rejected: lack of fit {rate(x['u2'][2] < 0.05 for x in tf)}%, J {rate(x['J'][2] < 0.05 for x in tf)}%, either {rate(x['u2'][2] < 0.05 or x['J'][2] < 0.05 for x in tf)}%; "
           f"first-ranked rejected: lack of fit {rate(x['u2'][2] < 0.05 for x in fs)}%, J {rate(x['J'][2] < 0.05 for x in fs)}%; no form passes {100 * (1 - reported(rs)):.1f}%; check rejects {100 * check_rate(rs):.1f}%; "
           f"forms averaged (median) {np.median([r['arms']['ns']['est'][D].get('k', 0) for r in rs]):.0f}")
    P_("")
    P_("## Mean, root mean square and 90th percentile of the function error (arm ns)")
    P_("")
    for t, n in BASE:
        rs = cell(t, n)
        P_(f"- {t}, n = {n}: " + "; ".join(f"{e} {risk(rs, e)[0]:.3f} / {risk(rs, e)[1]:.3f} / {risk(rs, e)[2]:.3f}" for e in (D, "pli", "lasso", "cf", "T", "translog")))
    P_("")
    P_("## Seconds per replication (median); the arm without the searches includes every rival and every interval")
    P_("")
    for n in (2000, 8000, 32000):
        rs = [r for r in R if r["n"] == n and r["variant"] == "base"]
        ns_b = [r["secs"]["ns"] for r in rs if "ci" in r["arms"]["ns"] and isinstance(r["secs"], dict)]
        ns_n = [r["secs"]["ns"] for r in rs if "ci" not in r["arms"]["ns"] and isinstance(r["secs"], dict)]
        se = [sum(r["secs"]["searches"]) for r in rs if isinstance(r["secs"], dict) and r["secs"].get("searches")]
        P_(f"- n = {n}: without the searches, with intervals {np.median(ns_b) if ns_b else float('nan'):.0f} s ({len(ns_b)}), without intervals {np.median(ns_n) if ns_n else float('nan'):.0f} s ({len(ns_n)}); "
           f"the three searches {np.median(se) if se else float('nan'):.0f} s ({len(se)})")
    P_("")
    P_("## Sensitivity and the number of resamples")
    P_("")
    for lab, a, b, c, n in sens_lines():
        P_(f"- {lab.replace(chr(92) + '%', '%')}: function error {a:.3f}, elasticity error {b:.3f}, average reported {100 * c:.0f}%, {n} replications")
    q = b399()
    for lab in ("99", "399"):
        P_(f"- {lab} resamples: elasticity {cv(q[lab][J_EL], True)} length {q[lab][J_EL][2]:.3f}; size effect {cv(q[lab][J_SZ], True)} length {q[lab][J_SZ][2]:.3f}")
    P_("")
    P_("## The applications (arm s; elasticity at the median household)")
    P_("")
    E2, E1 = apps()
    order = {s: i for i, s in enumerate(SHARE)}
    pl_ = lambda x: f"{x:.3f}"  # noqa: E731
    pi = lambda c, j: "-" if not c or "lo" not in c or c["lo"][j] is None else f"[{c['lo'][j]:.3f}, {c['hi'][j]:.3f}]"  # noqa: E731
    for r in sorted(E2, key=lambda r: order[r["unit"]]):
        a = r["arms"]["s"]
        e, ci, sh = a["est"], a["ci"], a["shape"]
        P_(f"- {r['unit']} (n {r['n']}, {r['clusters']} sampling units, {r['settings']['reps']} resamples): average reported {bool(e[D].get('rep'))}, forms {e[D].get('k', 0)}; "
           + "; ".join(f"{k} {pl_(e[k]['f'][J_EL])} {pi(ci.get(c), J_EL)}" for k, c in ((D, I), ("cf", "cf_rep"), ("cf_u2", "cf_u2"), ("pli", "pli"), ("translog", "translog"), ("iv_translog", "iv_translog"), ("ols_translog", "ols_translog")))
           + f"; fell {ci[I].get('fell', float('nan')):.2f}; check p {a['check'].get('p', float('nan')):.3f}; share outside [0, 1] {sh['outside']:.4f}; elasticity {sh['elast_min']:.2f} to {sh['elast_max']:.2f}, negative {sh['elast_negative']:.4f}; "
           f"size effect: D {e[D]['f'][J_SZ]:.4f} {pi(ci.get(I), J_SZ)}, translog {e['translog']['f'][J_SZ]:.4f} {pi(ci.get('translog'), J_SZ)}; "
           f"without the searches D {pl_(r['arms']['ns']['est'][D]['f'][J_EL])}, average reported {bool(r['arms']['ns']['est'][D].get('rep'))}")
        ln = {k: ci[k]["hi"][J_EL] - ci[k]["lo"][J_EL] for k in (I, "pli", "cf_rep", "translog") if ci.get(k) and "lo" in ci[k] and ci[k]["lo"][J_EL] is not None}
        P_("  - lengths: " + ", ".join(f"{k} {x:.3f}" for k, x in ln.items()))
    P_(f"- the survey: an average reported for {sum(bool(r['arms']['s']['est'][D].get('rep')) for r in E2)} of {len(E2)} shares; the check rejects at 5% for {sum(r['arms']['s']['check'].get('p', 1.0) < 0.05 for r in E2)}")
    A41 = engel41()
    for s in ("E95", "BDP", "SHIW"):
        r = next(x for x in E1 if x["unit"] == s)
        a = r["arms"]["s"]
        e, ci = a["est"], a["ci"]
        c41 = A41[s]["arms"]["s"]["ci"][I]
        P_(f"- {s} (n {r['n']}, {r['settings']['reps']} resamples): forms {e[D].get('k', 0)}; D the same as with 99 resamples: {r.get('same_D')}; "
           + "; ".join(f"{k} {pl_(e[k]['f'][J_EL])} {pi(ci.get(c), J_EL)}" for k, c in ((D, I), ("cf", "cf_rep"), ("cf_u2", "cf_u2"), ("pli", "pli"), ("translog", "translog"), ("iv_translog", "iv_translog"), ("ols_translog", "ols_translog")))
           + f"; interval with 99 resamples {pi(c41, J_EL)}; length with 999 over 99: {(ci[I]['hi'][4] - ci[I]['lo'][4]) / (c41['hi'][4] - c41['lo'][4]):.2f}; fell {ci[I]['fell']:.2f}; check p {a['check'].get('p', float('nan')):.3f}; "
           f"length of I over that of cf_u2 {(ci[I]['hi'][4] - ci[I]['lo'][4]) / (ci['cf_u2']['hi'][4] - ci['cf_u2']['lo'][4]):.2f}, over pli {(ci[I]['hi'][4] - ci[I]['lo'][4]) / (ci['pli']['hi'][4] - ci['pli']['lo'][4]):.2f}")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    if "--engel" in sys.argv[1:]:
        write("multi_app_engel.tex", tab_app_engel())
        if engel_ns():
            (P47 / "facts.md").write_text(facts_engel_ns(), encoding="utf-8", newline="\n")
            print("wrote", P47 / "facts.md")
        raise SystemExit(0)
    if "--facts" not in sys.argv[1:]:
        for name, f in (("multi_accuracy.tex", tab_accuracy), ("multi_coverage.tex", tab_coverage), ("multi_n.tex", tab_n), ("multi_variants.tex", tab_variants), ("multi_search.tex", tab_search),
                        ("multi_sens.tex", tab_sens), ("multi_app.tex", tab_app), ("multi_app_engel.tex", tab_app_engel), ("multi_expect.tex", tab_expect),
                        ("multi_points.tex", tab_points), ("multi_degree.tex", tab_degree), ("multi_risk.tex", tab_risk), ("multi_ratios.tex", tab_ratios), ("multi_tests.tex", tab_tests)):
            write(name, f())
        figure()
        figure_cover()
    (OD / "facts.md").write_text(facts(), encoding="utf-8", newline="\n")
    print("wrote", OD / "facts.md")
