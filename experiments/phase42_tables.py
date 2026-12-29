"""Phase 42: the tables of the paper from the records of the Monte Carlo calibrated to the Mexican survey (two
regressors) and of the applications.

    python experiments/phase42_tables.py            # writes paper/tables/multi_*.tex and phase42/facts.md
    python experiments/phase42_tables.py --facts    # writes phase42/facts.md only (the numbers that the text quotes)

Reads `phase42/mc.jsonl`, `sens.jsonl`, `b399.jsonl`, `app.jsonl` and `expectations.md` (written by `phase42.py`,
`phase42_shares.py` and `phase42_expect.py`) and `phase41/app.jsonl` (the Engel intervals with 99 resamples). Fits nothing.
Written after the results were known; the expectations of the specification are scored by `phase42_expect.py`, which was
committed before the run: this script takes "met / not met" from `expectations.md` and repeats none of its decisions.
The definitions (records without an error, coverage, the functionals) are those of `phase42.py`, imported.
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
       ("lasso", "\\shortstack{Post-\\\\lasso}"), ("translog", "\\shortstack{Translog\\\\fixed}"), ("iv_translog", "\\shortstack{2SLS\\\\translog}"),
       ("ols_translog", "\\shortstack{OLS\\\\translog}"), ("npiv", "\\shortstack{Sieve\\\\2SLS}"))


def tab_accuracy() -> str:
    rows = []
    for t in P.TRUTHS:
        rs = cell(t)
        w, n = closer(rs, D, "pli")
        rows.append(f"{TNAME[t]} & " + " & ".join(f3(med(rs, e)) for e, _ in ACC) + f" & {pc(w, n)} \\\\")
    k = sorted({len(cell(t)) for t in P.TRUTHS})
    cap = ("The study calibrated to the Mexican survey, two regressors (per-capita expenditure, endogenous; household size, exogenous), $n = 2{,}000$: median function error, "
           "$\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$, over " + " or ".join(map(str, k)) + " replications of each truth, without the searches. Procedure: the tested average. "
           "Spline, first step: the control-function spline with the tuning of cross-validation; richer: two sizes above. Polynomial with products: in the two logs, total degree one to three by BIC. "
           "Post-lasso: over the products of powers of the two logs up to the fourth. These and the fixed translog use the control columns of the procedure; 2SLS and the sieve 2SLS use the instruments alone; "
           "OLS ignores the endogeneity. Last column: the share of replications in which the procedure is closer to the truth than the polynomial with products.")
    return table("mc.jsonl", cap, "tab:multi-accuracy", "@{}l" + "r" * (len(ACC) + 1) + "@{}", ["Truth & " + " & ".join(h for _, h in ACC) + " & \\shortstack{Closer\\\\than polyn.} \\\\"], rows)


COV = ((I, "Procedure"), ("pli", "Polyn., products"), ("lasso", "Post-lasso"), ("translog", "Translog, fixed"), ("cf_rep", "Spline, tuning repeated"), ("cf_u2", "Spline, richer"))


def tab_coverage() -> str:
    rows, allc, rep = [], [], []
    for t in P.TRUTHS:
        rs = cell(t, boot=True)
        cs = [cov(rs, c) for c, _ in COV]
        sz = [cov(rs, c, J_SZ) for c in (I, "pli")]
        allc += [c for (name, _), c in zip(COV, cs) if name != "cf_rep"] + sz
        rep.append(cs[4])
        rows.append(f"{TNAME[t]} & " + " & ".join(f"{cv(c)} & {f3(c[2])}" for c in cs) + " & " + " & ".join(cv(c) for c in sz) + " \\\\")
    cap = ("The same study, $n = 2{,}000$: coverage in percent of the nominal 95\\% intervals for the expenditure elasticity at the median household (Monte Carlo standard error in parentheses) and their median length; "
           f"{counts(allc)} replications with intervals for each truth, {counts(rep)} for the spline with its tuning chosen again by cross-validation in every resample. "
           "Every interval is a percentile interval from the same 99 resamples of the rows, with the first stage computed again; the polynomial and the post-lasso repeat their choice in every resample. "
           "Last two columns: coverage for the effect of household size on the share, $\\partial w/\\partial \\log x_1$, at the median household.")
    head = ["& " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{h}}}" for _, h in COV) + " & \\multicolumn{2}{c}{Size effect} \\\\",
            "".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(len(COV) + 1)),
            "Truth & " + " & ".join("cov. & length" for _ in COV) + " & Proc. & Polyn. \\\\"]
    return table("mc.jsonl", cap, "tab:multi-coverage", "@{}l" + "rr" * len(COV) + "rr@{}", head, rows)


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
           "coverage of its interval for the elasticity at the median household (standard error; number of intervals) with its median length. No interval was computed at $n = 32{,}000$.")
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
           "with three times the standard deviation of the control function of the survey, or with that standard deviation.")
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
        rows.append(f"{TNAME[t]} & {n:,}".replace(",", "{,}") + f" & {len(rs)} & {f3(ms)} & {f3(mn)} & {f3(ratio)} & {w} of {k} & {100 * reported(rs, 's'):.0f}\\% & {100 * reported(rs):.0f}\\% \\\\")
    v = [err(r, D, arm="s") / err(r, D) for t in LISTED for r in cell(t, arm="s")]
    cap = ("The same study: the procedure with the three symbolic-regression searches among its candidates against the procedure without them, on the same replications (the first 40 of a cell; the searches are deterministic given their seeds). "
           "Median function error with and without; the median over the replications of the ratio of the two errors; the number of replications in which the procedure with the searches is closer to the truth, among those in which the two differ; "
           f"the share in which an average of forms is reported. Pooled over the four truths that are textbook or library forms, the median ratio is {np.median(v):.3f} ({len(v)} replications).")
    head = ["& & & \\multicolumn{2}{c}{Median function error} & & & \\multicolumn{2}{c}{Average reported} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){8-9}",
            "Truth & $n$ & Repl. & with & without & \\shortstack{Median\\\\ratio} & \\shortstack{Closer\\\\with} & with & without \\\\"]
    return table("mc.jsonl", cap, "tab:multi-search", "@{}lrrrrrrrr@{}", head, rows, fit=False)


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
           "median error of the elasticity over the interior households, and the share of replications in which an average of forms is reported. The first eight rows are computed on the same 100 samples.")
    a = table("mc.jsonl and sens.jsonl", cap, "tab:multi-sens", "@{}lrrrr@{}", ["Variant & \\shortstack{Function\\\\error} & \\shortstack{Elasticity\\\\error} & \\shortstack{Average\\\\reported} & Repl. \\\\"], rows, fit=False)
    q = b399()
    rows = [f"{lab} & {cv(q[lab][J_EL], True)} & {f3(q[lab][J_EL][2])} & {cv(q[lab][J_SZ], True)} & {f3(q[lab][J_SZ][2])} \\\\" for lab in ("99", "399")]
    cap = ("The same study: the interval of the procedure with 99 and with 399 resamples on the same samples (truth: translog; $n = 2{,}000$). Coverage in percent (standard error; number of intervals) and median length, "
           "for the elasticity and for the size effect at the median household.")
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
    cap = (f"The Mexican survey ({n:,} households in {cl:,} sampling units)".replace(",", "{,}") + ": the expenditure elasticity of eight budget shares at the median household, with the searches among the candidates. "
           "Average: whether the procedure reports an average of forms that pass the two tests ($k$ forms) or, when none passes, the spline of the first step. Intervals: 95\\%, from resamples of whole sampling units "
           "(999 for food at home, 399 for the other shares); that of the spline chooses its tuning again in every resample; 2SLS and OLS: delta method, clustered. "
           "Check: the $p$-value of the check of the control-function condition.")
    head = ["& & & \\multicolumn{2}{c}{Procedure} & \\multicolumn{2}{c}{Spline, first step} & \\multicolumn{2}{c}{Polyn., products} & \\multicolumn{2}{c}{Translog, control f.} & \\multicolumn{2}{c}{2SLS translog} & \\multicolumn{2}{c}{OLS translog} & \\\\",
            "".join(f"\\cmidrule(lr){{{4 + 2 * i}-{5 + 2 * i}}}" for i in range(6)),
            "Share & Average & $k$ & " + " & ".join("est. & interval" for _ in range(6)) + " & Check \\\\"]
    return table("app.jsonl", cap, "tab:multi-app", "@{}llr" + "rl" * 6 + "r@{}", head, rows)


def engel41() -> dict:
    return {r["sample"]: r for r in P.P26.read(P.P41.OUT / "app.jsonl") if "error" not in r and r["units"] == "median" and not r["cov"]}


def tab_app_engel() -> str:
    _, E1 = apps()
    A41 = engel41()
    rows = []
    for s in ("E95", "BDP", "SHIW"):
        r = next(x for x in E1 if x["unit"] == s)
        a = r["arms"]["s"]
        e, ci, j = a["est"], a["ci"], J_EL
        c41 = A41[s]["arms"]["s"]["ci"][I]
        v = lambda k: num(e[k]["f"][j])  # noqa: E731
        rows.append(f"{SNAME[s]} & {r['n']:,}".replace(",", "{,}") + f" & {e[D].get('k', 0)} & {v(D)} & {iv(ci.get(I), j)} & {iv(c41, j)} & {100 * ci[I]['fell']:.0f}\\% & {v('cf_u2')} & {iv(ci.get('cf_u2'), j)} & "
                    f"{v('pli')} & {iv(ci.get('pli'), j)} & {v('cf')} & {iv(ci.get('cf_rep'), j)} \\\\")
    cap = ("The food share on the three Engel samples with 999 resamples: the expenditure elasticity at the median household. Procedure: the tested average ($k$ forms) with its interval from 999 resamples and, beside it, "
           "the interval from 99 resamples of Section~\\ref{sec:cf-engel}; fell: the share of the 999 resamples in which no form passed and the spline of the resample was used. "
           "Richer spline, polynomial in logs by BIC (its choice repeated in every resample) and the spline of the first step with its tuning chosen again in every resample: from the same 999 resamples.")
    head = ["& & & \\multicolumn{4}{c}{Procedure} & \\multicolumn{2}{c}{Spline, richer} & \\multicolumn{2}{c}{Polynomial in logs} & \\multicolumn{2}{c}{Spline, first step} \\\\",
            "\\cmidrule(lr){4-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}\\cmidrule(lr){12-13}",
            "Sample & $n$ & $k$ & est. & interval, 999 & interval, 99 & fell & est. & interval & est. & interval & est. & interval \\\\"]
    return table("app.jsonl and experiments/phase41/app.jsonl", cap, "tab:multi-app-engel", "@{}lrrrllrrlrlrl@{}", head, rows)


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
    o["E11"] = f"{100 * min(fell):.0f}--{100 * max(fell):.0f}\\%; {100 * sum(h for h, _ in hb) / sum(n for _, n in hb):.1f}\\% against {100 * sum(h for h, _ in hw) / sum(n for _, n in hw):.1f}\\%"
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
    if "--facts" not in sys.argv[1:]:
        for name, f in (("multi_accuracy.tex", tab_accuracy), ("multi_coverage.tex", tab_coverage), ("multi_n.tex", tab_n), ("multi_variants.tex", tab_variants), ("multi_search.tex", tab_search),
                        ("multi_sens.tex", tab_sens), ("multi_app.tex", tab_app), ("multi_app_engel.tex", tab_app_engel), ("multi_expect.tex", tab_expect)):
            write(name, f())
    (OD / "facts.md").write_text(facts(), encoding="utf-8", newline="\n")
    print("wrote", OD / "facts.md")
