"""The LaTeX tables of the evaluations over d and n (Phase 26) and over instrument strength (Phase 27), written from
their analysis records, so that no number of these tables is copied by hand.

    python experiments/phase26_tables.py            # -> paper/tables/curves_*.tex, curve_pi*.tex, supp_curves_*.tex
    python experiments/phase26_tables.py --trial    # the same from the trial records, to paper/tables/trial/ (not evidence)

Each file is a complete table environment; the paper inputs it. Medians over the samples of a cell; "P closer than b":
samples in which P's error is below b's by more than 1e-9, out of the samples with both (Phase 26's rule). The best NP
of a cell is the nonparametric baseline (sieve, penalized sieve, kernel IV, RKHS minimax, control function, and at d = 1
the paper's penalized sieve) with the smallest median there, as in the expectations of Phase 26. Written after the
specifications of Phases 26 and 27; the tables report quantities that their docstrings name.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase26 as P26  # noqa: E402  (not configured for Phase 27: this script reads the records of both directly)

import argparse  # noqa: E402
from pathlib import Path  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
NP_SHORT = {"sieve": "sieve", "pen": "pen", "kiv": "KIV", "rkhs": "RKHS", "cf": "CF", "pen_paper": "pen*"}
COLS = ("P", "T", "LT", "ST", "O", "oracle", "sieve", "pen", "pen_paper", "kiv", "rkhs", "cf", "loglin", "translog")
HEAD = {"P": "P", "T": "T", "LT": "LT", "ST": "ST", "O": "O", "oracle": "oracle", "sieve": "sieve", "pen": "pen", "pen_paper": "pen*",
        "kiv": "KIV", "rkhs": "RKHS", "cf": "CF", "loglin": "CD 2SLS", "translog": "TL 2SLS"}
METRIC_TITLE = {"error": "function error", "fresh": "function error on a fresh sample", "deriv": "derivative error",
                "elast_rms": "elasticity error (RMS over interior points)", "elast_med": "elasticity error at the median point"}
med, val, having, closer = P26.median, P26.val, P26.having, P26.closer


def f3(x) -> str:
    if x is None or x != x:
        return "--"
    if x > 1e6:
        return "inf"
    return f"{x:.3f}" if x < 10 else f"{x:.1f}"


def rows26(trial: bool) -> list[dict]:
    d = ROOT / "experiments" / "phase26" / ("trial" if trial else "")
    return list({P26.key(r): r for r in P26.read(d / "analysis.jsonl") if "exception" not in r}.values())


def rows27(trial: bool) -> list[dict]:
    d = ROOT / "experiments" / "phase27" / ("trial" if trial else "")
    return list({(r["law"], r["index"], r.get("pi")): r for r in P26.read(d / "analysis.jsonl") if "exception" not in r}.values())


def cell(rows, d, n, c, g):
    return [r for r in rows if r["d"] == d and r["n"] == n and r["cell"] == c and r["group"] == g]


def best_np(rs, field):
    b, m = P26._best_np(rs, field)
    return b, m


def share(rs, a, b, field="error") -> str:
    g = having(rs, a, b, field=field)
    return f"{sum(closer(r, a, b, field) for r in g)}/{len(g)}" if g else "--"


def write(path: Path, lines: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(lines)} lines -> {path.relative_to(ROOT)}")


def cells_order():
    return [(d, n, "hom") for d in P26.DS for n in P26.NS] + [(d, 1000, "het") for d in P26.DS]


def label_dn(d, n, c):
    return f"{d} & {n:,}{'' if c == 'hom' else ' het'}".replace(",", "{,}")


# ------------------------------------------------------------------ main text


def table_listed(rows, out: Path) -> None:
    """Group A: function, derivative and elasticity errors of P against the oracle and the best NP of each cell."""
    L = [r"\begin{table}[tbp]", r"\centering\footnotesize", r"\setlength{\tabcolsep}{3.5pt}",
         r"\caption{Listed laws (group A): median errors of P, of the oracle (the true form with estimated constants) and of the best "
         r"nonparametric baseline of each cell (its name in brackets), with the number of samples in which P is closer than that baseline. "
         r"Function: RMS error in standard deviations of the law; derivative: relative RMS error of $\partial f/\partial\log x_j$ over the interior "
         r"points; elasticity: RMS error in absolute units over the interior points. 36 samples per row; het: the heteroskedastic cell.}",
         r"\label{tab:curves-listed}",
         r"\fittable{\begin{tabular}{@{}rr rrlr rlr rlr@{}}", r"\toprule",
         r" & & \multicolumn{4}{c}{Function} & \multicolumn{3}{c}{Derivative} & \multicolumn{3}{c}{Elasticity} \\",
         r"\cmidrule(lr){3-6}\cmidrule(lr){7-9}\cmidrule(lr){10-12}",
         r"$d$ & $n$ & P & oracle & best NP & P closer & P & best NP & P closer & P & best NP & P closer \\", r"\midrule"]
    last_d = None
    for d, n, c in cells_order():
        rs = cell(rows, d, n, c, "A")
        if not rs:
            continue
        if last_d is not None and (d != last_d or c == "het") and not L[-1].startswith(r"\addlinespace"):
            L.append(r"\addlinespace")
        last_d = d
        parts = [label_dn(d, n, c)]
        for field in ("error", "deriv", "elast_rms"):
            p = med(val(r, "P", field) for r in having(rs, "P", field=field))
            b, m = best_np(rs, field)
            if field == "error":
                parts.append(f3(p))
                parts.append(f3(med(val(r, "oracle", field) for r in having(rs, "oracle", field=field))))
            else:
                parts.append(f3(p))
            parts.append(f"{f3(m)} ({NP_SHORT.get(b, '--')})" if b else "--")
            parts.append(share(rs, "P", b, field) if b else "--")
        L.append(" & ".join(parts) + r" \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    write(out, L)


def table_off_list(rows, out: Path) -> None:
    """Groups B and C at n = 250, 1,000 and 4,000: P, its arms without the library or without the searches, the control
    function and the best NP, with the paired counts against the control function."""
    L = [r"\begin{table}[tbp]", r"\centering\footnotesize", r"\setlength{\tabcolsep}{3.5pt}",
         r"\caption{Laws on no list: median function error of P, of LT (library and templates, no search), of ST (searches and templates, "
         r"no library), of the control-function spline (CF, the first step of P) and of the best nonparametric baseline, with the number of "
         r"samples in which P is closer than CF and than the best baseline. B: inside the formula class; C: outside it. 36 samples per row.}",
         r"\label{tab:curves-offlist}",
         r"\fittable{\begin{tabular}{@{}lrr rrrr lrr@{}}", r"\toprule",
         r"Group & $d$ & $n$ & P & LT & ST & CF & best NP & P closer than CF & P closer than best \\", r"\midrule"]
    for g in ("B", "C"):
        for d in P26.DS:
            for n in (250, 1000, 4000):
                rs = cell(rows, d, n, "hom", g)
                if not rs:
                    continue
                b, m = best_np(rs, "error")
                L.append(" & ".join([g, str(d), f"{n:,}".replace(",", "{,}")] + [f3(med(val(r, a) for r in having(rs, a))) for a in ("P", "LT", "ST", "cf")]
                                    + [f"{f3(m)} ({NP_SHORT.get(b, '--')})" if b else "--", share(rs, "P", "cf"), share(rs, "P", b) if b else "--"]) + r" \\")
            L.append(r"\addlinespace")
    if L[-1] == r"\addlinespace":
        L.pop()
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    write(out, L)


def table_verdict(rows, out: Path) -> None:
    """The verdict of P by group and d (homoskedastic cells pooled over n, and the heteroskedastic cell): share positive,
    and of the positive samples the share within 0.2."""
    L = [r"\begin{table}[tbp]", r"\centering\footnotesize",
         r"\caption{The verdict of P: samples with a positive verdict (for $d = 1$ the amended verdict; for $d > 1$ the report alone) and, "
         r"of those, the samples whose function error is at most 0.2; homoskedastic cells pooled over the five sample sizes, and the "
         r"heteroskedastic cell.}",
         r"\label{tab:curves-verdict}",
         r"\begin{tabular}{@{}l r rr rr@{}}", r"\toprule",
         r" & & \multicolumn{2}{c}{Homoskedastic, all $n$} & \multicolumn{2}{c}{Heteroskedastic, $n = 1{,}000$} \\",
         r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}",
         r"Group & $d$ & positive & within 0.2 & positive & within 0.2 \\", r"\midrule"]
    for g in P26.GROUPS:
        for d in P26.DS:
            parts = [g, str(d)]
            for c in ("hom", "het"):
                rs = [r for r in rows if r["d"] == d and r["cell"] == c and r["group"] == g and "P" in r["sets"] and "P" in r["est"]]
                pos = [r for r in rs if r["sets"]["P"]["positive"]]
                good = sum(val(r, "P") <= 0.2 for r in pos)
                parts += [f"{len(pos)}/{len(rs)}" if rs else "--", f"{good}/{len(pos)}" if pos else "--"]
            L.append(" & ".join(parts) + r" \\")
        L.append(r"\addlinespace")
    L.pop()
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    write(out, L)


def table_pi(rows, rows_ref, out: Path) -> None:
    """Phase 27 and the point pi = 1 of Phase 26: by level, group A errors of P and the best NP (function, derivative,
    elasticity), the verdict, and P against the control function off the lists."""
    allr = [dict(r) for r in rows] + [dict(r, pi=1.0) for r in rows_ref]
    pis = sorted({r["pi"] for r in allr})
    L = [r"\begin{table}[tbp]", r"\centering\footnotesize", r"\setlength{\tabcolsep}{3.5pt}",
         r"\caption{The curve over instrument strength ($d = 2$, $n = 1{,}000$): first-stage $R^2 = \pi^2/(1 + \pi^2)$ of each regressor on its "
         r"instrument. Group A: median errors of P and of the best nonparametric baseline, the number of samples in which P is closer, and the "
         r"verdict (positive samples, and of those the samples within 0.2). Groups B and C: median function error of P and of the control "
         r"function, and the number of samples in which P is closer. $\pi = 1$ is the cell of the evaluation over $d$ and $n$; 36 samples per "
         r"group and level.}",
         r"\label{tab:curve-pi}",
         r"\fittable{\begin{tabular}{@{}rr rlr rl rl rr rrr@{}}", r"\toprule",
         r" & & \multicolumn{3}{c}{A: function} & \multicolumn{2}{c}{A: derivative} & \multicolumn{2}{c}{A: elasticity} & \multicolumn{2}{c}{A: verdict} & \multicolumn{3}{c}{B and C: function} \\",
         r"\cmidrule(lr){3-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(lr){10-11}\cmidrule(lr){12-14}",
         r"$\pi$ & $R^2$ & P & best NP & P closer & P & best NP & P & best NP & positive & within 0.2 & P & CF & P closer \\", r"\midrule"]
    for pi in pis:
        a = [r for r in allr if r["pi"] == pi and r["group"] == "A"]
        bc = [r for r in allr if r["pi"] == pi and r["group"] in ("B", "C")]
        parts = [f"{pi:g}", f"{pi * pi / (1 + pi * pi):.3f}"]
        for field in ("error", "deriv", "elast_rms"):
            b, m = best_np(a, field)
            parts.append(f3(med(val(r, "P", field) for r in having(a, "P", field=field))))
            parts.append(f"{f3(m)} ({NP_SHORT.get(b, '--')})" if b else "--")
            if field == "error":
                parts.append(share(a, "P", b) if b else "--")
        aa = [r for r in a if "P" in r["sets"] and "P" in r["est"]]
        pos = [r for r in aa if r["sets"]["P"]["positive"]]
        parts += [f"{len(pos)}/{len(aa)}" if aa else "--", f"{sum(val(r, 'P') <= 0.2 for r in pos)}/{len(pos)}" if pos else "--"]
        parts += [f3(med(val(r, "P") for r in having(bc, "P"))), f3(med(val(r, "cf") for r in having(bc, "cf"))), share(bc, "P", "cf")]
        L.append(" & ".join(parts) + r" \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    write(out, L)


# The statements of the expectations, shortened from the docstrings of phase26.py (E1-E8) and phase27.py (W1-W6),
# where they are quoted in full; written before any outcome was read. Outcomes and failing parts come from the
# expectations.md that each specification's own code writes (`--part expectations`).
STATEMENTS = {
    "E1": r"Listed laws, $d \ge 2$, all $n$: P closer than each of sieve, pen, KIV, RKHS, CF, CD and TL 2SLS in at least 70\%",
    "E2": r"Listed laws, pooled over $n$: P's median derivative error below half the best NP's at $d = 2$ and 3, and below it at $d = 1$",
    "E3": r"Listed laws, $d \ge 2$: P's median elasticity error below that of each of sieve, pen, KIV, RKHS, CF and TL 2SLS in at least 9 of the 10 cells",
    "E4": r"Listed laws: P's median function error at $n = 4{,}000$ at most half that at $n = 250$, for every $d$; at $d = 3$, P at $n = 250$ below the best NP at $n = 4{,}000$",
    "E5": r"Listed laws, $n = 1{,}000$: (best NP)/P larger at $d = 2$ and at $d = 3$ than at $d = 1$; P's median at most O's, in groups A and B",
    "E6": r"Off the lists, an expected failure: CF closer than P in at least 60\% in group B and 75\% in group C at $n = 4{,}000$; P selects the true form in under 25\% of group B",
    "E7": r"Heteroskedastic cell, listed laws: P closer than CF in at least 60\%, and at $d \ge 2$ than each of sieve, pen, KIV and RKHS in at least 70\%",
    "E8": r"At least 90\% of the samples with a positive verdict within 0.2; P positive in at least 50\% of the listed-law samples at $n \ge 2{,}000$",
    "W1": r"Listed laws: P closer than each of the seven baselines of E1 in at least 70\% over the four levels, and than each NP in at least 60\% at $\pi = 0.15$",
    "W2": r"Listed laws, at each level: P's median derivative error below half the best NP's",
    "W3": r"Listed laws, at each level: P's median elasticity error below that of each of sieve, pen, KIV, RKHS, CF and TL 2SLS",
    "W4": r"Listed laws: P's median function error at $\pi = 0.6$ at most half that at 0.15; (best NP)/P larger at 0.6 than at 0.15",
    "W5": r"Listed laws: P positive in fewer samples at $\pi = 0.15$ than at 0.6; over all samples, at least 90\% of the positive ones within 0.2",
    "W6": r"At $\pi = 0.15$, off the lists: P closer than CF in at least 50\%",
}


def outcome_word(met) -> str:
    return "MET" if met else ("NOT MET" if met is False else "no verdict")


def official_outcomes(path: Path) -> dict:
    """{'E1': 'MET' | 'NOT MET' | 'no verdict'} from the expectations.md that a specification's chain writes."""
    if not path.exists():
        return {}
    return {line[3:].split(": ", 1)[0].strip(): line[3:].split(": ", 1)[1].strip()
            for line in path.read_text(encoding="utf-8").splitlines() if line.startswith("## ")}


def scored(trial: bool) -> dict:
    """Each expectation scored by the code of its own specification on the records: {'E1': {'met', 'parts', 'lines'}}.
    Phase 27's functions W1-W6 are pure functions of the rows; importing phase27 without running it does not repoint
    Phase 26's functions (it does that only as the main program). Its rows exclude the point pi = 1, as its own
    `write_expectations` does. Each outcome is checked against the expectations.md of the chain, where there is one."""
    import phase27 as P27

    out = {}
    r26 = rows26(trial)
    if r26:
        out.update(P26.score_expectations(r26))
    r27 = [r for r in rows27(trial) if r.get("pi") != P27.PI_REFERENCE]
    if r27:
        out.update({f.__name__: f(r27) for f in P27.EXPECTATIONS})
    for ph in ("phase26", "phase27"):
        for name, word in official_outcomes(ROOT / "experiments" / ph / ("trial" if trial else "") / "expectations.md").items():
            if name in out:
                assert outcome_word(out[name]["met"]) == word, (ph, name, word, out[name]["met"])
    return out


def tex_text(s: str) -> str:
    """A part as the code wrote it, made safe for LaTeX text."""
    s = s.replace("\\", "/").replace("%", r"\%").replace("_", r"\_").replace("&", r"\&").replace("#", r"\#")
    s = s.replace(">=", r"$\ge$").replace("<=", r"$\le$").replace(" < ", r" $<$ ").replace(" > ", r" $>$ ")
    s = s.replace("pi = ", r"$\pi$ = ")
    return s


def table_expectations(trial: bool, out: Path) -> None:
    res = {k: {"outcome": outcome_word(v["met"]), "failed": [s for s, ok in v["parts"] if not ok]} for k, v in scored(trial).items()}
    if not res:
        print("no analysis records: no table of the expectations")
        return
    word = {"MET": "met", "NOT MET": r"\textbf{not met}", "no verdict": "no verdict"}
    L = [r"\begin{table}[tbp]", r"\centering\footnotesize",
         r"\caption{The expectations of the two evaluations, shortened (the supplement quotes them in full), with the outcome that the code "
         r"of each specification computes from its records and, for an expectation not met, the parts that fail, as that code states them: "
         r"each is printed as the condition that was expected, followed by the values found, which do not satisfy it. "
         r"E1--E8: the evaluation over $d$ and $n$; W1--W6: the evaluation over the strength of the instruments, without its point $\pi = 1$.}",
         r"\label{tab:curves-expectations}",
         r"\begin{tabular}{@{}l>{\raggedright\arraybackslash}p{8.6cm}l>{\raggedright\arraybackslash}p{4.4cm}@{}}", r"\toprule",
         r" & Expectation & Outcome & Parts that fail \\", r"\midrule"]
    for name in STATEMENTS:
        if name == "W1" and L[-1] != r"\midrule":
            L.append(r"\midrule")
        r = res.get(name)
        if r is None:
            L.append(f"{name} & {STATEMENTS[name]} & -- & \\\\")
            continue
        failed = "; ".join(tex_text(p) for p in r["failed"]) if r["outcome"] != "MET" else ""
        L.append(f"{name} & {STATEMENTS[name]} & {word.get(r['outcome'], r['outcome'])} & {failed} \\\\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    write(out, L)


# ------------------------------------------------------------------ supplement


def supp_medians(rows, field: str, group: str, out: Path) -> None:
    lab = f"tab:supp-curves-{field.replace('_', '')}-{group}"
    L = [r"\begin{table}[htbp]", r"\centering\scriptsize", r"\setlength{\tabcolsep}{2.5pt}",
         rf"\caption{{Group {P26.GROUP_LABEL[group][3:]}: median {METRIC_TITLE[field]} of every arm and baseline, by cell (36 samples per row). "
         r"O is run at $n = 1{,}000$ only; pen* is the penalized sieve of the earlier evaluations ($d = 1$ only); CD and TL 2SLS are the Cobb--Douglas "
         r"and translog 2SLS. The last column: the number of samples in which P is closer than the best nonparametric baseline of the row.}",
         rf"\label{{{lab}}}",
         r"\fittable{\begin{tabular}{@{}rr " + "r" * len(COLS) + r" r@{}}", r"\toprule",
         r"$d$ & $n$ & " + " & ".join(HEAD[c] for c in COLS) + r" & P closer \\", r"\midrule"]
    last_d = None
    for d, n, c in cells_order():
        rs = cell(rows, d, n, c, group)
        if not rs:
            continue
        if last_d is not None and (d != last_d or c == "het") and L[-1] != r"\addlinespace":
            L.append(r"\addlinespace")
        last_d = d
        b, _ = best_np(rs, field)
        vals = [f3(med(val(r, a, field) for r in having(rs, a, field=field))) if having(rs, a, field=field) else "--" for a in COLS]
        L.append(label_dn(d, n, c) + " & " + " & ".join(vals) + f" & {share(rs, 'P', b, field) if b else '--'}" + r" \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    write(out, L)


def main(trial: bool) -> None:
    td = ROOT / "paper" / "tables" / ("trial" if trial else "")
    r26 = rows26(trial)
    if r26:
        table_listed(r26, td / "curves_listed.tex")
        table_off_list(r26, td / "curves_offlist.tex")
        table_verdict(r26, td / "curves_verdict.tex")
        for field in ("error", "deriv", "elast_rms"):
            for g in P26.GROUPS:
                supp_medians(r26, field, g, td / f"supp_curves_{field}_{g}.tex")
    else:
        print("no Phase 26 analysis records")
    r27 = rows27(trial)
    if r27:
        ref = [r for r in r26 if r["d"] == 2 and r["n"] == 1000 and r["cell"] == "hom"] if not trial else []
        table_pi(r27, ref, td / "curve_pi.tex")
    else:
        print("no Phase 27 analysis records")
    table_expectations(trial, td / "curves_expectations.tex")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trial", action="store_true")
    main(ap.parse_args().trial)
