"""Phase 41: the tables of the paper from the records of the calibrated Monte Carlo and of the application rerun.

    python experiments/phase41_tables.py            # writes paper/tables/calib_*.tex and engel2_*.tex
    python experiments/phase41_tables.py --facts    # prints the numbers that the text quotes; writes nothing

Reads `phase41/mc.jsonl` (restore it from `mc.jsonl.gz`, see `phase41/README.md`) and `phase41/app.jsonl`, written by
`phase41.py`, and `phase41/shape.jsonl`, written by `phase41_shape.py`. Fits nothing. Written after the results were known; the expectations of the specification are scored by
`phase41_expect.py`, which was committed before the run, and this script repeats none of its decisions.
Names of the paper: the procedure = G5_u2 with the interval B5_u2; the spline of the first step = cf (tuning by
cross-validation); the richer spline = cf_u2 (two sizes above); Working-Leser = wl; quadratic in logs = quad.
Functionals: 0-2 the share at the quartiles of x, 3-5 the elasticity at the quartiles, 6 the mean interior elasticity.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "phase41"
TAB = HERE.parent / "paper" / "tables"
SAMPLES = ("E95", "BDP", "SHIW")
SNAME = {"E95": "UK 1995", "BDP": "UK 1980--82", "SHIW": "Italy 2010"}
TNAME = {"wl": "Working--Leser", "quad": "Quadratic in logs", "lib": "Library form", "spline": "Spline", "kink": "Kinked"}
D, I = "G5_u2", "B5_u2"
IN, OFF = ("wl", "quad", "lib"), ("spline", "kink")
EST = (("G5_u2", "Procedure"), ("cf", "Spline, first step"), ("cf_u2", "Spline, richer"), ("wl", "Working--Leser"), ("quad", "Quadratic in logs"),
       ("pl", "Polynomial in logs, BIC"), ("fp", "Fractional polynomials"), ("sw", "Stepwise from a dictionary"))
CIS = (("B5_u2", "Procedure"), ("cf_u2", "Spline, richer"), ("wl", "Working--Leser, pairs"), ("quad", "Quadratic in logs, pairs"),
       ("pl", "Polynomial in logs, BIC"), ("fp", "Fractional polynomials"))
TIE = 1e-9


def read(p: Path) -> list[dict]:
    out = []
    with open(p, encoding="utf-8") as f:
        for line in f:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if "error" not in r:
                out.append(r)
    return out


class MC:
    def __init__(self) -> None:
        self.R = read(OUT / "mc.jsonl")
        self.by: dict = {}
        for r in self.R:
            self.by.setdefault((r["sample"], r["truth"], r["variant"]), []).append(r)

    def cell(self, s, t, v="base", arm="ns") -> list[dict]:
        return [r for r in self.by.get((s, t, v), []) if arm in r["arms"]]

    def cells(self, ss, ts, v="base", arm="ns") -> list[dict]:
        return [r for s in ss for t in ts for r in self.cell(s, t, v, arm)]


def val(r, name, what="error", arm="ns"):
    return r["arms"][arm]["est"][name]["E"][what]


def med(rs, name, what="error", arm="ns") -> float:
    v = [val(r, name, what, arm) for r in rs]
    v = [x for x in v if x is not None]
    return float(np.median(v)) if v else float("nan")


def paired(rs, a, b, what="error", arm="ns") -> tuple[int, int]:
    w = l = 0
    for r in rs:
        x, y = val(r, a, what, arm), val(r, b, what, arm)
        if x is not None and y is not None and abs(x - y) > TIE:
            w, l = w + (x < y), l + (x > y)
    return w, l


def cover(rs, ci, idx=(4,), arm="ns") -> tuple[float, int]:
    h = []
    for r in rs:
        c = r["arms"][arm].get("ci", {}).get(ci)
        if not c or "lo" not in c or any(c["lo"][j] is None or c["hi"][j] is None for j in idx):
            continue
        h.append(np.mean([c["lo"][j] <= r["truth_f"][j] <= c["hi"][j] for j in idx]))
    return float(np.sum(h)), len(h)


def length(rs, ci, j=4, arm="ns") -> float:
    v = [c["hi"][j] - c["lo"][j] for r in rs if (c := r["arms"][arm].get("ci", {}).get(ci)) and "lo" in c and c["lo"][j] is not None and c["hi"][j] is not None]
    return float(np.median(v)) if v else float("nan")


def rate(rs, f) -> float:
    return float(np.mean([bool(f(r)) for r in rs])) if rs else float("nan")


def pc(h, n) -> str:
    return "-" if not n else f"{100 * h / n:.1f}% ({h:.0f}/{n})"


def boot(rs) -> list[dict]:
    return [r for r in rs if r["arms"]["ns"].get("ci")]


# ---------------------------------------------------------------------------------------------------------------- facts
def facts(M: MC, A: list[dict]) -> None:
    P = print
    P(f"replications {len(M.R)}; with intervals {len(boot(M.R))}; with searches {sum('s' in r['arms'] for r in M.R)}; application units {len(A)}")
    P("\n== calibration: first-stage F (median), share outside [0,1], truth elasticity at the median (first replication)")
    for s in SAMPLES:
        for t in IN + OFF:
            rs = M.cell(s, t)
            P(f"  {s} {t}: n {rs[0]['n']}, F {np.median([r['first_stage_F'] for r in rs]):.0f}, elasticity at quartiles {[round(x, 3) for x in rs[0]['truth_f'][3:6]]}")
    P("\n== accuracy, arm ns, 400 replications a cell: median function error / elasticity error")
    for v, ts in (("base", IN + OFF), ("cov", ("wl", "quad")), ("hetero", ("wl",))):
        for s in SAMPLES:
            for t in ts:
                rs = M.cell(s, t, v)
                P(f"  {s} {t} {v}: " + "; ".join(f"{n} {med(rs, n):.3f}/{med(rs, n, 'elast_rms'):.3f}" for n, _ in EST) + f"; F_cv {med(rs, 'F_cv'):.3f}/{med(rs, 'F_cv', 'elast_rms'):.3f}"
                  + f"; GL5_u2 {med(rs, 'GL5_u2'):.3f}; A5 {med(rs, 'A5'):.3f}; reported {rate(rs, lambda r: r['arms']['ns']['est'][D].get('rep')):.3f}"
                  + f"; median k {np.median([r['arms']['ns']['est'][D].get('k') or 0 for r in rs]):.0f}")
    P("\n== paired, function error (closer, farther), in-class cells pooled by sample and all")
    for b in ("cf", "cf_u2", "wl", "quad", "pl", "fp", "sw", "F_cv"):
        row = []
        for s in SAMPLES:
            row.append(f"{s} {paired(M.cells([s], IN), D, b)}")
        w, l = paired(M.cells(SAMPLES, IN), D, b)
        P(f"  D vs {b}: " + ", ".join(row) + f"; all ({w}, {l}) = {100 * w / (w + l):.1f}%")
        we, le = paired(M.cells(SAMPLES, IN), D, b, "elast_rms")
        P(f"     elasticity: all ({we}, {le}) = {100 * we / (we + le):.1f}%")
    P("  by cell, D vs cf and D vs pl and D vs wl:")
    for s in SAMPLES:
        for t in IN + OFF:
            rs = M.cell(s, t)
            P(f"    {s} {t}: cf {paired(rs, D, 'cf')}, pl {paired(rs, D, 'pl')}, wl {paired(rs, D, 'wl')}, quad {paired(rs, D, 'quad')}, cf_u2 {paired(rs, D, 'cf_u2')}")
    P("\n== ratios of medians of D")
    for s in SAMPLES:
        for t in IN + OFF:
            rs = M.cell(s, t)
            P(f"  {s} {t}: D/cf {med(rs, D) / med(rs, 'cf'):.2f}, D/cf_u2 {med(rs, D) / med(rs, 'cf_u2'):.2f}, D/wl {med(rs, D) / med(rs, 'wl'):.2f}, D/quad {med(rs, D) / med(rs, 'quad'):.2f}, D/pl {med(rs, D) / med(rs, 'pl'):.2f};"
              f" elasticity D/cf {med(rs, D, 'elast_rms') / med(rs, 'cf', 'elast_rms'):.2f}, D/cf_u2 {med(rs, D, 'elast_rms') / med(rs, 'cf_u2', 'elast_rms'):.2f}, D/wl {med(rs, D, 'elast_rms') / med(rs, 'wl', 'elast_rms'):.2f}")
    P("\n== intervals, elasticity at the median (index 4): coverage and median length")
    names = ("B5_u2", "Bu5_u2", "W5_u2", "F", "cf_u2", "wl", "wl_delta", "quad", "quad_delta", "pl", "fp")
    for v, ts in (("base", IN + OFF), ("cov", ("wl", "quad")), ("hetero", ("wl",))):
        for s in SAMPLES:
            for t in ts:
                rs = M.cell(s, t, v)
                P(f"  {s} {t} {v}: " + "; ".join(f"{c} {pc(*cover(rs, c))} len {length(rs, c):.3f}" for c in names))
    P("  pooled over the three samples, by truth (base):")
    for t in IN + OFF:
        rs = M.cells(SAMPLES, [t])
        P(f"    {t}: " + "; ".join(f"{c} {pc(*cover(rs, c))}" for c in names))
        P(f"    {t}, quartile points (3,5): " + "; ".join(f"{c} {pc(*cover(rs, c, (3, 5)))}" for c in names))
        P(f"    {t}, share at the median (1): " + "; ".join(f"{c} {pc(*cover(rs, c, (1,)))}" for c in names))
    rs = M.cells(SAMPLES, IN)
    P("  in-class, all: " + "; ".join(f"{c} {pc(*cover(rs, c))}" for c in names))
    P("  in-class, all, three quartile points: " + "; ".join(f"{c} {pc(*cover(rs, c, (3, 4, 5)))}" for c in names))
    for s in SAMPLES:
        rs = M.cells([s], IN)
        P(f"  in-class, {s}: " + "; ".join(f"{c} {pc(*cover(rs, c))}" for c in names))
    for t in ("wl", "quad"):
        rs = M.cells(SAMPLES, [t], "cov")
        P(f"  covariate cells, {t}: " + "; ".join(f"{c} {pc(*cover(rs, c))}" for c in names))
    rs = M.cells(SAMPLES, ["wl"], "hetero")
    P("  hetero cells: " + "; ".join(f"{c} {pc(*cover(rs, c))}" for c in names))
    P("\n== length ratios of I (medians by cell)")
    for s in SAMPLES:
        for t in IN + OFF:
            rs = M.cell(s, t)
            a = length(rs, I)
            P(f"  {s} {t}: I/cf_u2 {a / length(rs, 'cf_u2'):.2f}, I/wl {a / length(rs, 'wl'):.2f}, I/wl_delta {a / length(rs, 'wl_delta'):.2f}, I/quad {a / length(rs, 'quad'):.2f}, I/W5 {a / length(rs, 'W5_u2'):.2f}, I/Bu5 {a / length(rs, 'Bu5_u2'):.2f}, I/pl {a / length(rs, 'pl'):.2f}")
    P("\n== share of resamples in which no form passes (fell), median by cell; tuning of the first step")
    for s in SAMPLES:
        for t in IN + OFF:
            rs = boot(M.cell(s, t))
            fell = [r["arms"]["ns"]["ci"][I].get("fell") for r in rs if r["arms"]["ns"]["ci"].get(I)]
            fell = [x for x in fell if x is not None]
            tun = [tuple(r["arms"]["ns"]["tuning"]) for r in M.cell(s, t)]
            P(f"  {s} {t}: fell median {np.median(fell):.2f}; first step with one column {np.mean([x[0] == 1 for x in tun]):.2f}; lack of fit against cv without df {rate(M.cell(s, t), lambda r: r['arms']['ns']['lof_df']['cv'] == 0):.3f}")
    P("\n== tests at 5%: true form (lack of fit u2, cv, J); the check")
    for v, ts in (("base", IN + OFF), ("cov", ("wl", "quad")), ("hetero", ("wl",))):
        for s in SAMPLES:
            for t in ts:
                rs = M.cell(s, t, v)
                line = f"  {s} {t} {v}: check {rate(rs, lambda r: r['arms']['ns']['check']['p'] < 0.05):.3f}"
                for f in ("wl", "quad"):
                    line += f"; {f}: u2 {rate(rs, lambda r, f=f: r['arms']['ns']['est'][f]['t']['u2'][2] < 0.05):.3f}, cv {rate(rs, lambda r, f=f: r['arms']['ns']['est'][f]['t']['cv'][2] < 0.05):.3f}, J {rate(rs, lambda r, f=f: r['arms']['ns']['est'][f]['t']['J'][2] < 0.05):.3f}"
                line += f"; D reported {rate(rs, lambda r: r['arms']['ns']['est'][D].get('rep')):.3f}"
                P(line)
    P("\n== the fixed textbook forms off the class: error of wl and quad, distance")
    for s in SAMPLES:
        for t in OFF:
            rs = M.cell(s, t)
            P(f"  {s} {t}: wl {med(rs, 'wl'):.3f}, quad {med(rs, 'quad'):.3f}, D {med(rs, D):.3f}, cf {med(rs, 'cf'):.3f}, cf_u2 {med(rs, 'cf_u2'):.3f}")
    P("\n== arm s against ns (the same 40 replications): median ratio of the function error of D")
    for s in SAMPLES:
        for t in IN + OFF:
            rs = M.cell(s, t, "base", "s")
            q = [val(r, D, "error", "s") / val(r, D, "error", "ns") for r in rs if val(r, D, "error", "s") and val(r, D, "error", "ns")]
            P(f"  {s} {t}: {np.median(q):.3f} over {len(q)}; medians s {med(rs, D, 'error', 's'):.3f}, ns {med(rs, D, 'error', 'ns'):.3f}; coverage s {pc(*cover(rs, I, (4,), 's'))}, ns {pc(*cover(rs, I))}")
    rs = [r for s in SAMPLES for t in IN for r in M.cell(s, t, "base", "s")]
    q = [val(r, D, "error", "s") / val(r, D, "error", "ns") for r in rs if val(r, D, "error", "s") and val(r, D, "error", "ns")]
    P(f"  in-class pooled: median ratio {np.median(q):.3f} over {len(q)}; coverage with searches {pc(*cover(rs, I, (4,), 's'))}")
    P("\n== application")
    for r in sorted(A, key=lambda r: (SAMPLES.index(r["sample"]), r["cov"], r["units"])):
        P("  " + app_line(r))


def app_arm(r) -> dict:
    return r["arms"]["s"]


def app_line(r) -> str:
    a = app_arm(r)
    e, c = a["est"], a["ci"]
    g = e[D]
    out = f"{r['sample']} {r['units']} cov={r['cov']}: D {g['f'][4]:.3f} k={g.get('k')} top weight {g.get('top'):.2f} rep {g.get('rep')}"
    for n in (I, "Bu5_u2", "W5_u2", "wl", "wl_delta", "quad", "cf_u2"):
        if n in c and "lo" in c[n]:
            out += f"; {n} [{c[n]['lo'][4]:.3f}, {c[n]['hi'][4]:.3f}] len {c[n]['hi'][4] - c[n]['lo'][4]:.3f}"
    out += f"; fell {c[I].get('fell')}; wl {e['wl']['f'][4]:.3f}, quad {e['quad']['f'][4]:.3f}, cf {e['cf']['f'][4]:.3f}, cf_u2 {e['cf_u2']['f'][4]:.3f}, pl {e['pl']['f'][4]:.3f}"
    out += f"; check p {a['check']['p']:.3f}; tests wl u2 {e['wl']['t']['u2'][2]:.3f} J {e['wl']['t']['J'][2]:.3f}; quad u2 {e['quad']['t']['u2'][2]:.3f} J {e['quad']['t']['J'][2]:.3f}; tuning {a['tuning']}; lof_df {a['lof_df']}"
    out += f"; elasticities at quartiles D {[round(x, 3) for x in g['f'][3:6]]}"
    return out


# --------------------------------------------------------------------------------------------------------------- tables
def f3(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.3f}"


def pct(h, n) -> str:
    return "--" if not n else f"{100 * h / n:.0f}\\%"


FIT = {"calib_error.tex", "calib_elast.tex", "calib_cover.tex", "calib_tests.tex", "calib_variants.tex"}


def write(name: str, text: str) -> None:
    if name in FIT:  # tables wider than the text block are scaled to it
        text = text.replace("\\begin{tabular}", "\\setlength{\\tabcolsep}{3pt}\\resizebox{\\textwidth}{!}{\\begin{tabular}", 1)
        text = text.replace("\\end{tabular}", "\\end{tabular}}", 1)
    (TAB / name).write_text(text, encoding="utf-8", newline="\n")
    print("wrote", TAB / name)


def tab_error(M: MC) -> str:
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/mc.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The study calibrated to the three household samples: median function error, $\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$, over 400 replications of each cell, without the searches. "
         "Procedure: the tested average of Section~\\ref{sec:cf-steps}. Spline, first step: the control-function spline with the tuning of cross-validation; richer: two sizes above. "
         "The Working--Leser form, the quadratic and the three rivals are estimated with the control columns of the procedure. Library form: a hyperbola in the British samples, $(a\\,x^b)^x$ in the Italian one. "
         "Spline and kinked: truths off the class (the richer spline of the sample; a Working--Leser form with a change of slope at the median).}",
         "\\label{tab:calib-error}", "\\begin{tabular}{@{}ll" + "r" * len(EST) + "@{}}", "\\toprule",
         "Sample & Truth & " + " & ".join(["Proc.", "\\shortstack{Spline\\\\first step}", "\\shortstack{Spline\\\\richer}", "\\shortstack{Working--\\\\Leser}", "\\shortstack{Quadr.\\\\in logs}", "\\shortstack{Polyn.\\\\in logs}", "\\shortstack{Fract.\\\\polyn.}", "Stepwise"]) + " \\\\", "\\midrule"]
    for i, s in enumerate(SAMPLES):
        if i:
            L.append("\\addlinespace")
        for t in IN + OFF:
            rs = M.cell(s, t)
            L.append(f"{SNAME[s] if t == 'wl' else ''} & {TNAME[t]} & " + " & ".join(f3(med(rs, n)) for n, _ in EST) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    return "\n".join(L)


def tab_elast(M: MC) -> str:
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/mc.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The calibrated study: median elasticity error (root mean square over the interior observations of the difference between the estimated and the true expenditure elasticity), cells and estimators as in Table~\\ref{tab:calib-error}.}",
         "\\label{tab:calib-elast}", "\\begin{tabular}{@{}ll" + "r" * len(EST) + "@{}}", "\\toprule",
         "Sample & Truth & " + " & ".join(["Proc.", "\\shortstack{Spline\\\\first step}", "\\shortstack{Spline\\\\richer}", "\\shortstack{Working--\\\\Leser}", "\\shortstack{Quadr.\\\\in logs}", "\\shortstack{Polyn.\\\\in logs}", "\\shortstack{Fract.\\\\polyn.}", "Stepwise"]) + " \\\\", "\\midrule"]
    for i, s in enumerate(SAMPLES):
        if i:
            L.append("\\addlinespace")
        for t in IN + OFF:
            rs = M.cell(s, t)
            L.append(f"{SNAME[s] if t == 'wl' else ''} & {TNAME[t]} & " + " & ".join(f3(med(rs, n, "elast_rms")) for n, _ in EST) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    return "\n".join(L)


COVER_COLS = (("B5_u2", "Procedure"), ("cf_u2", "\\shortstack{Spline\\\\richer}"), ("wl", "\\shortstack{Working--\\\\Leser}"), ("quad", "\\shortstack{Quadr.\\\\in logs}"), ("pl", "\\shortstack{Polyn.\\\\in logs}"))


def tab_cover(M: MC) -> str:
    k = len(COVER_COLS)
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/mc.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The calibrated study: coverage and median length of 95\\% intervals for the expenditure elasticity at the median household, over the 120 replications of each cell that have intervals (99 resamples). "
         "Procedure: the bootstrap that repeats the two tests. Spline, richer: the interval of the control-function spline two sizes above the tuning of cross-validation. "
         "Working--Leser and quadratic: pairs bootstrap of the form taken as given, with the control function. Polynomial in logs: bootstrap that repeats the choice of the degree. "
         "For the kinked truth, whose change of slope is at the median, the coverage is averaged over the first and third quartiles and the length is that at the first. "
         "Standard errors of the coverage rates, in percentage points: with 120 replications 2.0 at 95\\%, 2.7 at 90\\% and 4.5 at 40\\%; in the three last rows, 0.7 for the 1{,}080 replications in the class and "
         "2.6 and 2.0 for the 360 of each truth off the class (binomial, for the procedure). The spline truth is the richer spline of each sample, so that it lies in the family of the richer spline. Pre-specified.}",
         "\\label{tab:calib-cover}", "\\begin{tabular}{@{}ll" + "r" * (2 * k) + "@{}}", "\\toprule",
         "& & \\multicolumn{" + str(k) + "}{c}{Coverage} & \\multicolumn{" + str(k) + "}{c}{Median length} \\\\", f"\\cmidrule(lr){{3-{2 + k}}}\\cmidrule(lr){{{3 + k}-{2 + 2 * k}}}",
         "Sample & Truth & " + " & ".join(h for _, h in COVER_COLS) + " & " + " & ".join(h for _, h in COVER_COLS) + " \\\\", "\\midrule"]
    for i, s in enumerate(SAMPLES):
        if i:
            L.append("\\addlinespace")
        for t in IN + OFF:
            rs = M.cell(s, t)
            idx, j = ((3, 5), 3) if t == "kink" else ((4,), 4)
            L.append(f"{SNAME[s] if t == 'wl' else ''} & {TNAME[t]} & " + " & ".join(pct(*cover(rs, c, idx)) for c, _ in COVER_COLS) + " & " + " & ".join(f3(length(rs, c, j)) for c, _ in COVER_COLS) + " \\\\")
    L.append("\\addlinespace")
    for lab, ts in (("In the class", IN), ("Spline", ("spline",)), ("Kinked", ("kink",))):
        rs = M.cells(SAMPLES, ts)
        idx = (3, 5) if ts == ("kink",) else (4,)
        L.append(f"All three & {lab} & " + " & ".join(pct(*cover(rs, c, idx)) for c, _ in COVER_COLS) + " & " + " & ".join("" for _ in COVER_COLS) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    return "\n".join(L)


def tab_tests(M: MC) -> str:
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/mc.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The calibrated study, by cell (400 replications, without the searches): the share of replications in which the procedure reports an average; the share in which the first step chosen by cross-validation has a single column in $\\log x$; "
         "the share in which the lack-of-fit test against the basis of the first step has no direction left at the first-ranked form; rejection rates at the 5\\% level of the lack-of-fit test against the richer basis and of the $J$ test, "
         "for the Working--Leser form and for the quadratic in $\\log x$ (true in the rows of that name, false elsewhere); and the rejection rate of the check of the control-function condition, which holds in every row but the last three, where it may fail.}",
         "\\label{tab:calib-tests}", "\\begin{tabular}{@{}llrrrrrrrr@{}}", "\\toprule",
         "& & & One & Not & \\multicolumn{2}{c}{Working--Leser} & \\multicolumn{2}{c}{Quadratic} & \\\\", "\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
         "Sample & Truth & Reports & column & tested & fit & $J$ & fit & $J$ & Check \\\\", "\\midrule"]
    r1 = lambda x: f"{100 * x:.1f}"  # noqa: E731
    for v, ts, lab in (("base", IN + OFF, ""), ("cov", ("wl", "quad"), ", covariate"), ("hetero", ("wl",), ", heteroskedastic")):
        for s in SAMPLES:
            for t in ts:
                rs = M.cell(s, t, v)
                a = lambda r: r["arms"]["ns"]  # noqa: E731
                L.append(f"{SNAME[s]} & {TNAME[t]}{lab} & " + " & ".join([
                    r1(rate(rs, lambda r: a(r)["est"][D].get("rep"))), r1(rate(rs, lambda r: a(r)["tuning"][0] == 1)), r1(rate(rs, lambda r: a(r)["lof_df"]["cv"] == 0)),
                    r1(rate(rs, lambda r: a(r)["est"]["wl"]["t"]["u2"][2] < 0.05)), r1(rate(rs, lambda r: a(r)["est"]["wl"]["t"]["J"][2] < 0.05)),
                    r1(rate(rs, lambda r: a(r)["est"]["quad"]["t"]["u2"][2] < 0.05)), r1(rate(rs, lambda r: a(r)["est"]["quad"]["t"]["J"][2] < 0.05)),
                    r1(rate(rs, lambda r: a(r)["check"]["p"] < 0.05))]) + " \\\\")
        L.append("\\addlinespace")
    L[-1] = "\\bottomrule"
    L += ["\\end{tabular}", "\\end{table}", ""]
    return "\n".join(L)


MORE_CI = (("B5_u2", "Procedure: tests repeated, first-step spline if none passes"), ("Bu5_u2", "\\quad richer spline if none passes"), ("W5_u2", "\\quad tests of the sample held"),
           ("F", "First-ranked formula, selection repeated"), ("cf_u2", "Spline, richer"), ("wl", "Working--Leser, pairs"), ("wl_delta", "Working--Leser, delta method"),
           ("quad", "Quadratic in logs, pairs"), ("quad_delta", "Quadratic in logs, delta method"), ("pl", "Polynomial in logs, choice repeated"), ("fp", "Fractional polynomials, choice repeated"))


def tab_intervals(M: MC) -> str:
    cols = [(t, (4,)) for t in IN + OFF] + [(t, (3, 5)) for t in IN + OFF]
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/mc.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The calibrated study: coverage of eleven 95\\% intervals for the expenditure elasticity, by truth, the three samples together (360 replications with intervals for each truth, 99 resamples). "
         "Median: the elasticity at the median household. Quartiles: the average over the first and the third quartile. WL, Q, Lib: the Working--Leser, quadratic and library truths; Spl, Kink: the two truths off the class. "
         "The last column is the median length at the median household over the nine cells in the class, relative to that of the procedure.}",
         "\\label{tab:calib-intervals}", "\\fittable{%", "\\begin{tabular}{@{}l" + "r" * 11 + "@{}}", "\\toprule",
         "& \\multicolumn{5}{c}{Median} & \\multicolumn{5}{c}{Quartiles} & \\\\", "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}",
         "& WL & Q & Lib & Spl & Kink & WL & Q & Lib & Spl & Kink & Length \\\\", "\\midrule"]
    for c, lab in MORE_CI:
        rel = np.median([length(M.cell(s, t), c) / length(M.cell(s, t), I) for s in SAMPLES for t in IN])
        L.append(f"{lab} & " + " & ".join(pct(*cover(M.cells(SAMPLES, [t]), c, idx)) for t, idx in cols) + f" & {rel:.2f} \\\\")
    L += ["\\bottomrule", "\\end{tabular}}", "\\end{table}", ""]
    return "\n".join(L)


def tab_variants(M: MC) -> str:
    names = ("G5_u2", "cf", "cf_u2", "wl", "quad", "pl")
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/mc.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The calibrated study, the cells with a covariate (the presence of children, partialled out and added to the instruments) and with the heteroskedasticity of the first-stage residual kept: "
         "median function errors, and coverage and median length of the interval of the procedure and of the pairs interval of the Working--Leser form for the elasticity at the median household.}",
         "\\label{tab:calib-variants}", "\\begin{tabular}{@{}ll" + "r" * 10 + "@{}}", "\\toprule",
         "& & \\multicolumn{6}{c}{Median function error} & \\multicolumn{2}{c}{Procedure} & \\multicolumn{2}{c}{Working--Leser} \\\\", "\\cmidrule(lr){3-8}\\cmidrule(lr){9-10}\\cmidrule(lr){11-12}",
         "Sample & Cell & Proc. & \\shortstack{Spline\\\\first} & \\shortstack{Spline\\\\richer} & \\shortstack{W.--\\\\Leser} & Quadr. & \\shortstack{Polyn.\\\\logs} & Cover & Length & Cover & Length \\\\", "\\midrule"]
    for s in SAMPLES:
        for v, t, lab in (("cov", "wl", "Working--Leser, covariate"), ("cov", "quad", "Quadratic, covariate"), ("hetero", "wl", "Working--Leser, heteroskedastic")):
            rs = M.cell(s, t, v)
            L.append(f"{SNAME[s] if (v, t) == ('cov', 'wl') else ''} & {lab} & " + " & ".join(f3(med(rs, n)) for n in names) + f" & {pct(*cover(rs, I))} & {f3(length(rs, I))} & {pct(*cover(rs, 'wl'))} & {f3(length(rs, 'wl'))} \\\\")
        L.append("\\addlinespace")
    L[-1] = "\\bottomrule"
    L += ["\\end{tabular}", "\\end{table}", ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------------------------------------- application
UNAME = {"median": "its median", "mean": "its mean", "file": "units of the file", "file10": "units of the file over ten"}


def shape_records() -> dict:
    p = OUT / "shape.jsonl"
    return {(r["sample"], r["units"], r["cov"]): r for r in read(p)} if p.exists() else {}


def shape_summary(r: dict, a: str = D) -> dict:
    e = r["est"][a]
    w, el, x = np.array(e["share"], dtype=float), np.array(e["elast"], dtype=float), np.array(r["x_over_median"])
    neg = el < 0
    return dict(in01=bool(np.nanmin(w) >= 0 and np.nanmax(w) <= 1), decreasing=bool(np.all(np.diff(w) <= 1e-12)), el_min=float(np.nanmin(el)), el_max=float(np.nanmax(el)),
                neg=float(np.mean(neg)), above1=float(np.mean(el > 1)), neg_from=float(x[neg].min()) if neg.any() else None)


def iv(c, j=4) -> str:
    m = lambda v: f"{v:.2f}".replace("-", "$-$")  # noqa: E731
    return f"[{m(c['lo'][j])}, {m(c['hi'][j])}]"


def ln(c, j=4) -> str:
    return f"{c['hi'][j] - c['lo'][j]:.2f}"


def tab_engel2(A: list[dict]) -> str:
    by = {(r["sample"], r["units"], r["cov"]): r["arms"]["s"] for r in A}
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/app.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The food share on the three samples, all households, expenditure divided by its median: the expenditure elasticity of food at the median household. Procedure: the tested average, with the number $k$ of forms averaged, "
         "the largest weight, and the interval that repeats the two tests (99 resamples). Working--Leser and quadratic in $\\log x$: least squares with the control columns of the procedure, with a pairs-bootstrap interval; "
         "fit and $J$ are the $p$-values of the lack-of-fit test against the richer basis and of the $J$ test. Spline, richer: the control-function spline two sizes above the tuning of cross-validation, with its interval; "
         "first step: the spline with the tuning of cross-validation. Check: $p$-value of the check of the control-function condition. Lengths of the intervals in brackets below them. "
         "In the calibrated study the interval of the procedure, like those of the two textbook forms, has its level only for curves in or near the class of the candidates (Section~\\ref{sec:calib}); "
         "the interval of the richer spline does not assume that. With 99 resamples the endpoints carry resampling noise.}",
         "\\label{tab:engel2-main}", "\\fittable{%", "\\begin{tabular}{@{}lrrlrrlrrlrlrr@{}}", "\\toprule",
         "& \\multicolumn{3}{c}{Procedure} & \\multicolumn{4}{c}{Working--Leser} & \\multicolumn{3}{c}{Quadratic in logs} & \\multicolumn{2}{c}{Spline, richer} & First \\\\",
         "\\cmidrule(lr){2-4}\\cmidrule(lr){5-8}\\cmidrule(lr){9-11}\\cmidrule(lr){12-13}",
         "Sample & $k$ & est. & interval & est. & interval & fit & $J$ & est. & interval & fit & est. & interval & step \\\\", "\\midrule"]
    chk = []
    for s in SAMPLES:
        a = by[(s, "median", False)]
        e, c = a["est"], a["ci"]
        L.append(f"{SNAME[s]} & {e[D]['k']} ({e[D]['top']:.2f}) & {e[D]['f'][4]:.2f} & {iv(c[I])} & {e['wl']['f'][4]:.2f} & {iv(c['wl'])} & {e['wl']['t']['u2'][2]:.3f} & {e['wl']['t']['J'][2]:.3f} & "
                 f"{e['quad']['f'][4]:.2f} & {iv(c['quad'])} & {e['quad']['t']['u2'][2]:.3f} & {e['cf_u2']['f'][4]:.2f} & {iv(c['cf_u2'])} & {e['cf']['f'][4]:.2f} \\\\")
        L.append(f" & & & ({ln(c[I])}) & & ({ln(c['wl'])}) & & & & ({ln(c['quad'])}) & & & ({ln(c['cf_u2'])}) & \\\\")
        chk.append(f"{a['check']['p']:.2f}")
    L += ["\\bottomrule", "\\end{tabular}}", "", f"\\smallskip\\footnotesize Check of the condition, $p$-values in the order of the rows: {', '.join(chk)}.", "\\end{table}", ""]
    return "\n".join(L)


def tab_engel2_units(A: list[dict]) -> str:
    by = {(r["sample"], r["units"], r["cov"]): r["arms"]["s"] for r in A}
    SH = shape_records()
    L = ["% Written by experiments/phase41_tables.py from experiments/phase41/app.jsonl and shape.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The food share on the three samples: the tested average with expenditure in four units, and with a covariate (children; expenditure divided by its median). "
         "Elasticity at the median household with the interval of the procedure; $k$ forms averaged; the Working--Leser estimate with its pairs interval, which does not depend on the units but for the resamples drawn; the interval of the richer spline (two sizes above the tuning of cross-validation), which does not assume a curve in the class. "
         "Shape, which the specification did not include, at every household between the 1st and the 99th percentile of expenditure: whether the share decreases throughout, the range of the elasticity, and the share of those households at which it is negative or above one. "
         "The intervals of the procedure are conditional on a curve in or near the class of the candidates (Section~\\ref{sec:calib}).}",
         "\\label{tab:engel2-units}", "\\fittable{%", "\\begin{tabular}{@{}llrrlrlrllrr@{}}", "\\toprule",
         "& & & \\multicolumn{2}{c}{Procedure} & \\multicolumn{2}{c}{Working--Leser} & Spline, richer & \\multicolumn{4}{c}{Shape of the average} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-8}\\cmidrule(lr){9-12}",
         "Sample & Expenditure divided by & $k$ & est. & interval & est. & interval & interval & decreasing & elasticity & negative & above one \\\\", "\\midrule"]
    m = lambda v: f"{v:.2f}".replace("-", "$-$")  # noqa: E731
    for s in SAMPLES:
        for ux, cv in (("median", False), ("mean", False), ("file", False), ("file10", False), ("median", True)):
            a = by[(s, ux, cv)]
            e, c = a["est"], a["ci"]
            sh = shape_summary(SH[(s, ux, cv)]) if (s, ux, cv) in SH else None
            shape = "& & & " if sh is None else f"{'yes' if sh['decreasing'] else 'no'} & {m(sh['el_min'])} to {m(sh['el_max'])} & {100 * sh['neg']:.0f}\\% & {100 * sh['above1']:.0f}\\%"
            L.append(f"{SNAME[s] if (ux, cv) == ('median', False) else ''} & {UNAME[ux]}{', covariate' if cv else ''} & {e[D]['k']} & {e[D]['f'][4]:.2f} & {iv(c[I])} & {e['wl']['f'][4]:.2f} & {iv(c['wl'])} & {iv(c['cf_u2'])} & {shape} \\\\")
        L.append("\\addlinespace")
    L[-1] = "\\bottomrule"
    L += ["\\end{tabular}}", "\\end{table}", ""]
    return "\n".join(L)


def shape_facts(A: list[dict]) -> None:
    SH = shape_records()
    print("\n== shape of the averages and of the comparisons (after the fact)")
    for k, r in sorted(SH.items(), key=lambda kv: (SAMPLES.index(kv[0][0]), kv[0][2], kv[0][1])):
        for a in ("G5_u2", "wl", "quad", "cf", "cf_u2", "pl"):
            s = shape_summary(r, a)
            print(f"  {k} {a}: in [0,1] {s['in01']}, decreasing {s['decreasing']}, elasticity {s['el_min']:.3f} to {s['el_max']:.3f}, negative {100 * s['neg']:.1f}% from x/median {s['neg_from']}, above one {100 * s['above1']:.1f}%")
        el = np.array(r["est"]["G5_u2"]["elast"], dtype=float)
        print(f"     G5_u2 elasticity at the 1st and 99th percentile: {el[0]:.3f}, {el[-1]:.3f}; members: " + "; ".join(f"{m['expr'][:60]} ({m['weight']:.2f}, {'/'.join(m['src'])})" for m in r["members"]))


def main() -> None:
    M = MC()
    A = read(OUT / "app.jsonl")
    if "--facts" in sys.argv:
        facts(M, A)
        shape_facts(A)
        return
    write("calib_error.tex", tab_error(M))
    write("calib_elast.tex", tab_elast(M))
    write("calib_cover.tex", tab_cover(M))
    write("calib_tests.tex", tab_tests(M))
    write("calib_intervals.tex", tab_intervals(M))
    write("calib_variants.tex", tab_variants(M))
    write("engel2_main.tex", tab_engel2(A))
    write("engel2_units.tex", tab_engel2_units(A))


if __name__ == "__main__":
    main()
