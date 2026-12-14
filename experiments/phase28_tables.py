"""The LaTeX tables of the application with two regressors (Phase 28: Engel curves on ENIGH 2022 as functions of
per-capita expenditure and household size), written from its run and analysis records, so that no number of these
tables is copied by hand.

    python experiments/phase28_tables.py     # -> paper/tables/enigh2_main.tex and paper/tables/supp_enigh2_*.tex

Each file is a complete table environment; the paper inputs it. The quantities are those that the docstring of
experiments/phase28_enigh2.py fixes and that its summary.md reports; this script selects and formats them, and adds
nothing computed. Written after the run.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DIR = ROOT / "experiments" / "phase28"
OUT = ROOT / "paper" / "tables"
SHARES = ("food_home", "food_away", "clothing", "energy", "public_transport", "vehicle_fuel", "communications", "leisure")
NAME = {"food_home": "Food at home", "food_away": "Food away from home", "clothing": "Clothing", "energy": "Energy",
        "public_transport": "Public transport", "vehicle_fuel": "Vehicle fuel", "communications": "Communications",
        "leisure": "Leisure"}
HEAD = {"food_home": r"\makecell{Food at\\home}", "food_away": r"\makecell{Food\\away}", "clothing": "Clothing",
        "energy": "Energy", "public_transport": r"\makecell{Public\\transport}", "vehicle_fuel": r"\makecell{Vehicle\\fuel}",
        "communications": r"\makecell{Commu-\\nications}", "leisure": "Leisure"}
OTHERS = ("sieve_tensor", "pen", "kiv", "rkhs", "cf", "loglin", "translog")
EST = ("P", "T", "LT", "ST") + OTHERS
EST_NAME = {"P": "The method (P)", "T": "T: templates", "LT": "LT: library, templates",
            "ST": "ST: searches, templates", "sieve_tensor": "Sieve (CV)", "pen": "Penalized sieve",
            "kiv": "Kernel IV", "rkhs": "RKHS minimax", "cf": "Control function",
            "loglin": "Working--Leser, 2SLS", "translog": "Translog, 2SLS"}
EST_SHORT = {"P": "P", "T": "T", "LT": "LT", "ST": "ST", "sieve_tensor": "sieve", "pen": "pen",
             "kiv": "KIV", "rkhs": "RKHS", "cf": "CF", "loglin": "WL", "translog": "TL"}
SHORT_NAME = {"food_away": "Food away"}
PP = 100.0  # the effect of household size is reported in percentage points of the budget share
VERDICT = {"identified": "C", "weakly identified": "D", "rejected": "R"}
SOURCE = {"c1": "search 1", "c2": "search 2", "c3": "search 3", "lib": "library", "T": "template"}
BOUND = 10.0
NUM = re.compile(r"(?<![\w.])(\d+\.\d*(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)")


def read(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return [json.loads(line) for line in fh if line.strip()]


RUNS = {(r["share"], r["sample"]): r for r in read(DIR / "runs.jsonl")}
ANA = {(r["share"], r["part"]): r for r in read(DIR / "analysis.jsonl")}


def code(expr: str) -> str:
    """A SymPy string as the paper writes formulas: three significant digits, max for Max, ^ for **, a space for *."""
    def short(m):
        s = f"{float(m.group(1)):.3g}"
        if "e" in s:
            mant, ex = s.split("e")
            s = f"{mant}e{int(ex)}"
        return s
    s = NUM.sub(short, expr)
    s = s.replace("**", "^").replace("*", " ").replace("Max(", "max(").replace("Min(", "min(")
    return r"\code{" + s.replace("^", r"\^{}") + "}"


def num(x, nd: int) -> str:
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "--"
    s = f"{x:.{nd}f}"
    if s.lstrip("-").strip("0.") == "":
        s = s.lstrip("-")
    return "$-$" + s[1:] if s.startswith("-") else s


def span(lo, hi, nd: int, sep: str = " to ") -> str:
    a, b = num(lo, nd), num(hi, nd)
    return a if a == b else a + sep + b


def setr(a: dict) -> dict:
    """The set range of an analysis record; None in the record when no form is not rejected."""
    return a.get("set_range") or {"forms": 0, "distinct": 0}


def at_bound(theta) -> bool:
    return any(abs(c) >= BOUND - 1e-6 for c in (theta or []))


def write(name: str, text: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(text, encoding="utf-8", newline="\n")
    print("wrote", OUT / name)


def holdout(share: str) -> list[dict]:
    return ANA[(share, "holdout")]["directions"]


def ar_pair(share: str, est: str) -> str:
    out = []
    for d in holdout(share):
        a = d["ar"].get(est)
        if a is None or not math.isfinite(a):
            out.append("--")
        else:
            s = f"{a:.1f}"
            out.append(r"\textbf{" + s + "}" if a > d["critical"] else s)
    return "/".join(out)


def main_table() -> None:
    crit = {round(RUNS[(s, "full")]["sets"]["P"]["critical"], 1) for s in SHARES}
    hcrit = {round(d["critical"], 1) for s in SHARES for d in holdout(s)}
    assert len(crit) == 1 and len(hcrit) == 1, (crit, hcrit)
    a0 = ANA[("food_home", "full")]
    x0m, x1m = a0["median_point"]
    rows = []
    for s in SHARES:
        P = RUNS[(s, "full")]["sets"]["P"]
        a = ANA[(s, "full")]
        sr = setr(a)
        forms = f"{sr['forms']} ({sr['distinct']})" if sr["forms"] else "0"
        pe, ps = a["est"]["P"]["median"]["elasticity"], PP * a["est"]["P"]["median"]["d_logsize"]
        el = num(pe, 2) + (" [" + span(*sr["elasticity"], 2, ", ") + "]" if sr["forms"] else "")
        sz = num(ps, 1) + (" [" + span(*(PP * v for v in sr["d_logsize"]), 1, ", ") + "]" if sr["forms"] else "")
        oe = [a["est"][e]["median"]["elasticity"] for e in OTHERS]
        osz = [a["est"][e]["median"]["d_logsize"] for e in OTHERS]
        oe = [v for v in oe if v is not None and math.isfinite(v)]
        osz = [PP * v for v in osz if v is not None and math.isfinite(v)]
        rows.append(" & ".join([
            SHORT_NAME.get(s, NAME[s]), f"{VERDICT[P['verdict']]} ({P['S_selected']:.1f})", forms, el,
            span(min(oe), max(oe), 2), sz, span(min(osz), max(osz), 1), ar_pair(s, "P")]) + r" \\")
    k = RUNS[("food_home", "full")]["K"]
    text = r"""\begin{table}[ht]
\centering\scriptsize
\caption{Engel curves with two regressors on ENIGH 2022: 32{,}007 households in 9{,}003 sampling units, $K = %d$, specified before the run. The budget share is a function of per-capita expenditure $e$ (endogenous) and household size $h$ (exogenous). Verdict of the method's selection on all households, with its S statistic (critical value %.1f): C concordant, D discordant, R rejected. Forms: the candidates that their S tests do not reject, and in brackets the distinct functions among them. The expenditure elasticity $1 + (\partial w/\partial \log e)/w$ and the effect of household size $\partial w/\partial \log h$, in percentage points of the share, are at the median household ($e$ = %s pesos a quarter, $h = %d$): the method's selection, in brackets the range over the forms not rejected (each at the constants that minimize its S statistic), and the range over the seven other estimators (the cross-validated and penalized sieves, kernel IV, RKHS minimax, the control-function spline, and the Working--Leser and translog forms by 2SLS). Hold-out: the Anderson--Rubin statistic of the selection fitted on one half of the sampling units and tested on the other, both ways (critical value %.1f; bold if rejected); every estimator's is in Table~\ref{tab:enigh2-holdout} of the supplement.}
\label{tab:enigh2}
\fittable{%%
\begin{tabular}{@{}l@{\ \ }c@{\ \ }c@{\ \ }l@{\ \ }c@{\ \ }l@{\ \ }c@{\ \ }c@{}}
\toprule
& & & \multicolumn{2}{c}{Elasticity} & \multicolumn{2}{c}{$\partial w/\partial \log h$, points} & \\
\cmidrule(lr){4-5}\cmidrule(lr){6-7}
Share & \makecell{Verdict\\(S)} & Forms & \makecell[l]{Method\\{[forms]}} & Others & \makecell[l]{Method\\{[forms]}} & Others & \makecell{Hold-out,\\method} \\
\midrule
%s
\bottomrule
\end{tabular}}
\end{table}
""" % (k, crit.pop(), f"{x0m * 10000:,.0f}".replace(",", "{,}"), round(x1m), hcrit.pop(), "\n".join(rows))
    write("enigh2_main.tex", text)


def supp_selection_table() -> None:
    rows = []
    for s in SHARES:
        r = RUNS[(s, "full")]
        P = r["sets"]["P"]
        a = ANA[(s, "full")]
        sr = setr(a)
        src = ", ".join(SOURCE.get(o, o) for o in P["origin"])
        n_bound = sum(at_bound(c.get("theta")) for c in r["cands"] if c.get("theta") is not None)
        n_ref = sum(1 for c in r["cands"] if c.get("theta") is not None)
        s_bound = sum(at_bound(f.get("theta")) for f in a["screened"])
        far = num(P["max_distance"], 3) if sr["forms"] else "--"
        rows.append(" & ".join([
            NAME[s], str(P["p"]), f"{P['S_selected']:.1f}", VERDICT[P["verdict"]],
            f"{P['n_candidates']} ({P['n_finite']})", f"{sr['forms']} ({sr['distinct']})" if sr["forms"] else "0", far,
            f"{n_bound}/{n_ref}", f"{s_bound}/{sr['forms']}" if sr["forms"] else "--"]) + r" \\")
        rows.append(r"\multicolumn{9}{@{}l}{\quad " + code(P["expr"]) + f" ({src})" + r"} \\[2pt]")
    text = r"""\begin{table}[ht]
\centering\scriptsize
\caption{Engel curves with two regressors on ENIGH 2022: the method on all households. Under each share, the selected formula written as code ($x0$ is per-capita quarterly expenditure in tens of thousands of pesos, $x1$ household size), with the source of the candidate; $p$ is its number of constants; S its guarded statistic (critical value %.1f); C concordant, D discordant, R rejected. Candidates: all, and in brackets those with a finite score after the refit. Not rejected: the forms that their S tests do not reject, and in brackets the distinct functions among them (forms whose fits are within 0.01 standard deviations of the share are one function). Farthest: the largest distance from the selection of a form not rejected, by the report's distance, in standard deviations of the selected function. Bound: the refitted candidates with a constant at the bound $|c| = 10$, and the forms not rejected with one at their S minimizer.}
\label{tab:enigh2-P}
\begin{tabular}{@{}lrrcrrrrr@{}}
\toprule
Share & $p$ & S & Verdict & Candidates & Not rejected & Farthest & \makecell[r]{Bound,\\refits} & \makecell[r]{Bound,\\not rejected} \\
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (RUNS[("food_home", "full")]["sets"]["P"]["critical"], "\n".join(rows))
    write("supp_enigh2_P.tex", text)


def supp_functional_table(field: str, nd: int, label: str, title: str, scale: float = 1.0) -> None:
    def sc(v):
        return None if v is None else scale * v
    head = " & ".join([""] + [HEAD[s] for s in SHARES]) + r" \\"
    lines = [r"\multicolumn{9}{@{}l}{\emph{At the median household}} \\"]
    for e in EST:
        vals = [num(sc(ANA[(s, "full")]["est"][e]["median"][field]), nd) for s in SHARES]
        lines.append(" & ".join([EST_NAME[e]] + vals) + r" \\")
        if e == "P":
            rng = []
            for s in SHARES:
                sr = setr(ANA[(s, "full")])
                if sr["forms"]:
                    lo_hi = [sc(v) for v in sr[field]]
                    rng.append(span(*lo_hi, nd, " to " if min(lo_hi) < 0 else "--"))
                else:
                    rng.append("--")
            lines.append(" & ".join([r"\quad forms not rejected"] + rng) + r" \\")
    lines.append(r"\addlinespace")
    lines.append(r"\multicolumn{9}{@{}l}{\emph{Mean over the interior households}} \\")
    for e in EST:
        vals = [num(sc(ANA[(s, "full")]["est"][e]["interior"][field]), nd) for s in SHARES]
        lines.append(" & ".join([EST_NAME[e]] + vals) + r" \\")
    left = max((ANA[(s, "full")]["est"][e]["interior"].get("elast_undefined") or 0.0) for s in SHARES for e in EST)
    note = ""
    if field == "elasticity":
        note = (r" The mean of the elasticity leaves out the interior households at which the fitted share is not above"
                r" 5\%% of the standard deviation of the share: at most %.0f\%% of them." % (math.ceil(100 * left)))
    text = r"""\begin{table}[ht]
\centering\scriptsize
\caption{Engel curves with two regressors on ENIGH 2022: %s, by estimator. At the median household (per-capita expenditure %s pesos a quarter, four members), and averaged over the %s households whose per-capita expenditure and size are both between their 5th and 95th percentiles. ``Forms not rejected'': the range over the forms that their S tests do not reject, each at the constants that minimize its S statistic (no range is defined over the interior). The method's selection is a rejected point estimate for all shares but the first two (Table~\ref{tab:enigh2-P}).%s}
\label{%s}
\begin{tabular}{@{}l*{8}{r}@{}}
\toprule
%s
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (title, f"{ANA[('food_home', 'full')]['median_point'][0] * 10000:,.0f}".replace(",", "{,}"),
       f"{ANA[('food_home', 'full')]['n_interior']:,}".replace(",", "{,}"), note, label, head, "\n".join(lines))
    write(f"supp_enigh2_{field}.tex", text)


def ar_one(share: str, est: str, k: int) -> str:
    d = holdout(share)[k]
    a = d["ar"].get(est)
    if a is None or not math.isfinite(a):
        return "--"
    return r"\textbf{" + f"{a:.1f}" + "}" if a > d["critical"] else f"{a:.1f}"


def supp_holdout_table() -> None:
    head = " & ".join([""] + [HEAD[s] for s in SHARES]) + r" \\"
    lines = []
    for k, title in enumerate(("Fitted on the first half, tested on the second", "Fitted on the second half, tested on the first")):
        if k:
            lines.append(r"\addlinespace")
        lines.append(r"\multicolumn{9}{@{}l}{\emph{" + title + r"}} \\")
        lines += [" & ".join([EST_NAME[e]] + [ar_one(s, e, k) for s in SHARES]) + r" \\" for e in EST]
    d0 = holdout("food_home")[0]
    text = r"""\begin{table}[ht]
\centering\scriptsize
\caption{Engel curves with two regressors on ENIGH 2022: the hold-out. The sampling units are split at random into two halves (%s and %s households); each estimator is fitted on one half and its moment conditions are tested on the other by the Anderson--Rubin statistic, clustered by sampling unit, with $K = %d$ in each half (critical value %.1f), in bold when rejected. For the method and the arms, the formula selected on the fitting half with its constants from there. The estimation error of the fitted function is not allowed for, so the test rejects somewhat too often and passing it is the conservative outcome.}
\label{tab:enigh2-holdout}
\begin{tabular}{@{}l*{8}{r}@{}}
\toprule
%s
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (f"{d0['n_fit']:,}".replace(",", "{,}"), f"{d0['n_test']:,}".replace(",", "{,}"), d0["K_test"], d0["critical"],
       head, "\n".join(lines))
    write("supp_enigh2_holdout.tex", text)


def supp_food_forms_table() -> None:
    a = ANA[("food_home", "full")]
    sel = RUNS[("food_home", "full")]["sets"]["P"]["expr"]
    counted = [f for f in a["screened"] if f.get("same_as") is None]  # same_as: the 0-based index of the counted form
    merged = {}
    for f in a["screened"]:
        if f.get("same_as") is not None:
            merged[f["same_as"]] = merged.get(f["same_as"], 0) + 1
    lines = []
    for i, f in enumerate(a["screened"]):
        if f.get("same_as") is not None:
            continue
        m = f["median"]
        mark = r"$^{\ast}$" if f.get("role") == "selected" or f.get("candidate") == sel else ""
        dist = "--" if f.get("role") == "selected" else num(f.get("distance"), 3)
        lines.append(" & ".join([code(f["fitted"]) + mark, f"{f['S']:.1f}", dist, str(1 + merged.get(i, 0)),
                                 num(m["share"], 3), num(m["elasticity"], 3), num(PP * m["d_logsize"], 2)]) + r" \\")
    text = r"""\begin{table}[ht]
\centering\scriptsize
\caption{Food at home, two regressors, all households: the %d distinct functions among the %d forms that their S tests do not reject (critical value %.1f), in increasing order of S, each at the constants that minimize its S statistic ($x0$ is per-capita expenditure in tens of thousands of pesos, $x1$ household size; the asterisk marks the method's selection). Distance: from the selection, by the report's distance, in standard deviations of the selected function. Forms: how many of the forms not rejected are this function (their fits within 0.01 standard deviations of the share). At the median household: the share, the expenditure elasticity and $\partial w/\partial \log h$ in percentage points of the share.}
\label{tab:enigh2-food}
\begin{tabular}{@{}>{\raggedright\arraybackslash}p{6.8cm}rrrrrr@{}}
\toprule
Formula & S & Distance & Forms & Share & Elasticity & $\partial w/\partial \log h$ \\
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (len(counted), len(a["screened"]), RUNS[("food_home", "full")]["sets"]["P"]["critical"], "\n".join(lines))
    write("supp_enigh2_food.tex", text)


if __name__ == "__main__":
    main_table()
    supp_selection_table()
    supp_functional_table("elasticity", 2, "tab:enigh2-elast", "the expenditure elasticity at fixed household size")
    supp_functional_table("d_logsize", 1, "tab:enigh2-size",
                          r"the effect of household size at fixed per-capita expenditure, $\partial w/\partial \log h$,"
                          r" in percentage points of the budget share", scale=PP)
    supp_holdout_table()
    supp_food_forms_table()
