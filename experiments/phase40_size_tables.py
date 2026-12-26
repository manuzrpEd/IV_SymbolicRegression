"""Phase 40: the tables of the paper from the records of the size study at fixed forms.

    python experiments/phase40_size_tables.py            # writes paper/tables/size_*.tex
    python experiments/phase40_size_tables.py --facts    # prints the numbers that the text quotes; writes nothing

Reads `phase40/size/records.jsonl` (written by `phase40_size.py --part run`) through `phase40_size.gather` and takes the cells
from `phase40_size.cells`. Fits nothing. `phase40_tables.py` calls `main` when the records exist.

"Passes" is here what the procedure requires: the lack-of-fit test against the RICHER basis (LF2 in the records) and the J test
both have p >= 0.05. The report of `phase40_size.py` gives the same with the basis of the first step as well.
Rates are in percent. A cell that has no record yet is printed as "--".
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase40_size as S  # noqa: E402

TAB = Path(__file__).resolve().parents[1] / "paper" / "tables"
HEAD = "% Written by experiments/phase40_size_tables.py from experiments/phase40/size/records.jsonl"
R2 = {1.0: "0.50", 0.4685: "0.18", 0.2: "0.04"}
FORM = {"wl": "$a + b\\log x$", "power": "$a x^{\\theta}$", "hyper": "$a/(b + x)$", "kink": "$a x + b\\max(x - c, 0)$", "cd": "$A x_1^{\\alpha} x_2^{\\beta}$"}
FAIL = {("hfs", 0.2): "Heteroskedastic first stage, mild", ("hfs", 0.5): "Heteroskedastic first stage, strong",
        ("zdep", None): "Confounding varies with the instrument", ("inter", None): "Shocks interact in the confounder"}
SMOOTH = ("wl", "power", "hyper", "cd")


def rej(g: dict, k: str, level: float = 0.05) -> float:
    p = g[k][np.isfinite(g[k])]
    return 100 * float(np.mean(p < level)) if len(p) else float("nan")


def either(g: dict) -> float:
    ok = np.isfinite(g["lof2"]) & np.isfinite(g["J"])
    return 100 * float(np.mean(np.minimum(g["lof2"], g["J"])[ok] < 0.05)) if ok.sum() else float("nan")


def passed(g: dict) -> tuple[np.ndarray, np.ndarray]:
    ok = np.isfinite(g["lof2"]) & np.isfinite(g["J"])
    return ok, ok & (g["lof2"] >= 0.05) & (g["J"] >= 0.05)


def cov(g: dict, mask: np.ndarray | None = None, boot: bool = False) -> tuple[float, int]:
    m = np.isfinite(g["lof"]) if mask is None else mask
    if boot:
        ok = m & np.isfinite(g["blo"]) & np.isfinite(g["bhi"]) & np.isfinite(g["e0"])
        hit = (g["blo"] <= g["e0"]) & (g["e0"] <= g["bhi"])
    else:
        ok = m & np.isfinite(g["est"]) & np.isfinite(g["se"]) & np.isfinite(g["e0"])
        hit = np.abs(g["est"] - g["e0"]) <= 1.96 * g["se"]
    return (100 * float(hit[ok].mean()), int(ok.sum())) if ok.sum() else (float("nan"), 0)


def f1(x: float) -> str:
    return "--" if not np.isfinite(x) else f"{x:.1f}"


def f0(x: float) -> str:
    return "--" if not np.isfinite(x) else f"{x:.0f}"


def span(v: list[float], f=f1) -> str:
    v = [x for x in v if np.isfinite(x)]
    return "--" if not v else f"{f(float(np.mean(v)))} ({f(min(v))}--{f(max(v))})"


def load():
    by, C = S.gather(), S.cells()
    done = {c["key"] for c in C if c["key"] in by and by[c["key"]]["n"] + by[c["key"]]["failed"] >= c["R"]}
    return by, C, done


def get(by, C, done, **kw) -> list[tuple[dict, dict]]:
    out = []
    for c in C:
        if c["key"] in done and all(c.get(k) == v for k, v in kw.items()):
            out.append((c, by[c["key"]]))
    return out


def fail_label(c: dict) -> str:
    return FAIL[(c["design"], (c.get("par") or {}).get("a"))]


def size_main(by, C, done) -> str:
    L = [HEAD, "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The two tests and the check at fixed forms: no search and no selection. Rejection rates at the 5\\% level, in percent. "
         "Panel A: the true form is fitted; five forms (Working--Leser, a power, a hyperbola, a kinked line, a Cobb--Douglas form of two regressors) and "
         "$n = 500$, 1,000, 2,000 and 4,000 at the base noise, $n = 1{,}000$ and 2,000 with three times the noise; 1,000 replications a cell (800 for two regressors); "
         "the mean over the cells of the row with the smallest and the largest cell in parentheses. Either: the form does not pass. Coverage: of the delta-method 95\\% interval "
         "of the elasticity at the median point, the four smooth forms. Panel B: Working--Leser is fitted and the law has a term in $(\\log x)^2$ that puts the best "
         "Working--Leser form at the distance shown, in standard deviations of the law; the share of 500 replications in which the form passes both tests. "
         "Panel C: the true form is fitted and the control-function condition fails; rejection rate of the check, 500 replications a cell, first-stage $R^2$ of 0.50. "
         "The lack-of-fit test is the one against the richer basis. Specified before it was run. Standard errors, in percentage points: for a cell of 1,000 replications, 0.7 for a rejection rate of 5\\% "
         "or a coverage of 95\\% and 1.3 for a coverage of 80\\%; for a cell of 500, 1.0 at 5\\% and 2.2 at 50\\%.}",
         "\\label{tab:size-main}", "\\begin{tabular}{@{}llrrrrr@{}}", "\\toprule",
         "\\multicolumn{7}{@{}l}{\\emph{A. The true form is fitted}} \\\\",
         "First-stage $R^2$ & Noise & Lack of fit & $J$ & Either & Check & Coverage \\\\", "\\midrule"]
    for sigma, name in ((S.SIGMA, "base"), (S.SIGMA_NOISY, "three times")):
        for pi in S.PIS:
            rows = get(by, C, done, kind="size", pi=pi, sigma=sigma)
            L.append(f"{R2[pi]} & {name} & {span([rej(g, 'lof2') for _, g in rows])} & {span([rej(g, 'J') for _, g in rows])} & {span([either(g) for _, g in rows])} & "
                     f"{span([rej(g, 'chk') for _, g in rows])} & {span([cov(g)[0] for c, g in rows if c['form'] in SMOOTH], f0)} \\\\")
    L += ["\\midrule", "\\end{tabular}", "", "\\medskip", "\\begin{tabular}{@{}lrrrrrrrrrrrr@{}}",
          "\\multicolumn{13}{@{}l}{\\emph{B. A wrong form is fitted: share that passes both tests}} \\\\",
          "& \\multicolumn{4}{c}{$R^2 = 0.50$} & \\multicolumn{4}{c}{$R^2 = 0.18$} & \\multicolumn{4}{c}{$R^2 = 0.04$} \\\\",
          "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-13}",
          "Distance & " + " & ".join(" & ".join(f"{n:,}".replace(",", "{,}") for n in S.NS) for _ in S.PIS) + " \\\\", "\\midrule"]
    for r in S.QUAD_R:
        cells = []
        for pi in S.PIS:
            for n in S.NS:
                rows = get(by, C, done, kind="quad", pi=pi, n=n, r=r)
                if rows:
                    ok, p = passed(rows[0][1])
                    cells.append(f0(100 * p[ok].mean()))
                else:
                    cells.append("--")
        L.append(f"{r:g} & " + " & ".join(cells) + " \\\\")
    L += ["\\midrule", "\\end{tabular}", "", "\\medskip", "\\begin{tabular}{@{}llrrrr@{}}",
          "\\multicolumn{6}{@{}l}{\\emph{C. The condition fails: rejection rate of the check}} \\\\",
          "Failure & Form & " + " & ".join(f"$n = {n:,}$".replace(",", "{,}") for n in S.NS) + " \\\\", "\\midrule"]
    seen = []
    for c in C:
        if c["kind"] == "fail" and (fail_label(c), c["form"]) not in seen:
            seen.append((fail_label(c), c["form"]))
    for lab, form in seen:
        cells = []
        for n in S.NS:
            rows = [(c, g) for c, g in get(by, C, done, kind="fail", form=form, n=n) if fail_label(c) == lab]
            cells.append(f0(rej(rows[0][1], "chk")) if rows else "--")
        L.append(f"{lab} & {'Working--Leser' if form == 'wl' else 'Cobb--Douglas'} & " + " & ".join(cells) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    return "\n".join(L) + "\n"


def size_forms(by, C, done) -> str:
    L = [HEAD]
    for i, f in enumerate(S.FORMS):
        L += ["\\begin{table}[tbp]", "\\centering\\footnotesize",
              f"\\caption{{The tests at the true form {FORM[f]}: rejection rates at the 5\\% level in percent, with Monte Carlo standard errors of at most "
              f"{'0.8' if S.FORMS[f].dim == 1 else '0.9'} points for the rates below 7\\%. First step: the lack-of-fit test against the basis of the first step, and the share of "
              "replications in which that test has no direction left (its $p$-value is then one). Richer: against the richer basis, the test of the procedure. "
              "Either: the richer test or the $J$ test rejects. Check: the check of the control-function condition. Coverage: of the delta-method 95\\% interval of the "
              "elasticity at the median point. Noise: the scale of the structural error.}",
              f"\\label{{tab:size-{f}}}", "\\setlength{\\tabcolsep}{4.5pt}", "\\begin{tabular}{@{}lrrrrrrrrrr@{}}", "\\toprule",
              "$R^2$ & Noise & $n$ & Replications & First step & No direction & Richer & $J$ & Either & Check & Coverage \\\\", "\\midrule"]
        for pi in S.PIS:
            for c, g in get(by, C, done, kind="size", form=f, pi=pi):
                L.append(f"{R2[pi]} & {c['sigma']:g} & {c['n']:,} & {g['n']:,} & {f1(rej(g, 'lof'))} & {f0(100 * np.mean(g['df'] == 0))}\\% & {f1(rej(g, 'lof2'))} & {f1(rej(g, 'J'))} & "
                         f"{f1(either(g))} & {f1(rej(g, 'chk'))} & {f0(cov(g)[0])}\\% \\\\".replace(",", "{,}"))
            if pi != S.PIS[-1]:
                L.append("\\addlinespace")
        L += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
        if i % 2 == 1:
            L += ["\\clearpage", ""]
    return "\n".join(L) + "\n"


def size_power(by, C, done) -> str:
    L = [HEAD]
    for kind, step, what, pis in (("quad", "r", "Working--Leser is fitted and the law is $a + b\\log x + c(\\log x)^2$; $r$ is the distance of the best Working--Leser form from the law in the population, "
                                   "in standard deviations of the law", S.PIS),
                                  ("mix", "lam", "the hyperbola $a/(b + x)$ is fitted and the law is $(1 - \\lambda)\\,6/(1 + x) + \\lambda\\,3x^{-1/2}$", S.PIS[:2])):
        for pi in pis:
            L += ["\\begin{table}[tbp]", "\\centering\\footnotesize",
                  f"\\caption{{Power at a fixed wrong form, first-stage $R^2$ of {R2[pi]}: {what}. 500 replications a cell. Error: the median function error of the fitted form. "
                  "Rejection rates at 5\\% in percent: the lack-of-fit test against the basis of the first step and against the richer basis, the $J$ test and the check. Passes: "
                  "neither the richer test nor the $J$ test rejects. Coverage of the delta-method 95\\% interval of the elasticity at the median point: in all replications, and "
                  "in those that pass, with their number.}",
                  f"\\label{{tab:size-{kind}-{R2[pi][2:]}}}", "\\begin{tabular}{@{}rrrrrrrrrrr@{}}", "\\toprule",
                  f"$n$ & ${'r' if kind == 'quad' else chr(92) + 'lambda'}$ & Error & First step & Richer & $J$ & Check & Passes & Coverage & \\multicolumn{{2}}{{r}}{{Coverage if it passes}} \\\\", "\\midrule"]
            for n in S.NS:
                for c, g in get(by, C, done, kind=kind, pi=pi, n=n):
                    ok, p = passed(g)
                    cp = cov(g, p)
                    L.append(f"{n:,} & {c[step]:g} & {np.nanmedian(g['err']):.3f} & {f1(rej(g, 'lof'))} & {f1(rej(g, 'lof2'))} & {f1(rej(g, 'J'))} & {f1(rej(g, 'chk'))} & "
                             f"{f1(100 * p[ok].mean())} & {f0(cov(g, ok)[0])}\\% & {(f0(cp[0]) + chr(92) + '%') if cp[1] >= 20 else '--'} & {cp[1]} \\\\".replace(",", "{,}"))
                if n != S.NS[-1]:
                    L.append("\\addlinespace")
            L += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
        L += ["\\clearpage", ""]
    return "\n".join(L) + "\n"


def size_fail(by, C, done) -> str:
    L = [HEAD, "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{The true form is fitted and the control-function condition fails, first-stage $R^2$ of 0.50: rejection rates at 5\\% in percent, 500 replications a cell. "
         "Richer: the lack-of-fit test against the richer basis. Coverage: of the delta-method 95\\% interval of the elasticity at the median point of the true form. "
         "The four failures are those of the second simulation study.}",
         "\\label{tab:size-fail}", "\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{4.2cm}lrrrrrr@{}}", "\\toprule", "Failure & Form & $n$ & Replications & Richer & $J$ & Check & Coverage \\\\", "\\midrule"]
    last = None
    for c, g in get(by, C, done, kind="fail"):
        lab = (fail_label(c), c["form"])
        if last is not None and lab != last:
            L.append("\\addlinespace")
        L.append(f"{lab[0] if lab != last else ''} & {('Working--Leser' if c['form'] == 'wl' else 'Cobb--Douglas') if lab != last else ''} & {c['n']:,} & {g['n']} & ".replace(",", "{,}")
                 + f"{f1(rej(g, 'lof2'))} & {f1(rej(g, 'J'))} & {f1(rej(g, 'chk'))} & {f0(cov(g)[0])}\\% \\\\")
        last = lab
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    return "\n".join(L) + "\n"


def facts(by, C, done) -> list[str]:
    L = [f"size study: {len(done)} of {len(C)} cells complete; replications {sum(by[k]['n'] for k in done)}, failed {sum(by[k]['failed'] for k in done)}; "
         f"{sum(g['secs'] for g in by.values()) / 3600:.1f} hours of one process"]

    def rng(rows, fn):
        v = [fn(g) for _, g in rows]
        v = [x for x in v if np.isfinite(x)]
        return f"{min(v):.1f}-{max(v):.1f} (mean {np.mean(v):.1f}, {len(v)} cells)" if v else "-"

    for sigma in (S.SIGMA, S.SIGMA_NOISY):
        for pi in S.PIS:
            rows = get(by, C, done, kind="size", pi=pi, sigma=sigma)
            L.append(f"true form, R2 {R2[pi]}, sigma {sigma}: LF2 {rng(rows, lambda g: rej(g, 'lof2'))}; J {rng(rows, lambda g: rej(g, 'J'))}; either {rng(rows, either)}; "
                     f"check {rng(rows, lambda g: rej(g, 'chk'))}; LF first step {rng(rows, lambda g: rej(g, 'lof'))}")
            for f in S.FORMS:
                rf = [(c, g) for c, g in rows if c["form"] == f]
                L.append(f"    {f}: LF2 {rng(rf, lambda g: rej(g, 'lof2'))}; J {rng(rf, lambda g: rej(g, 'J'))}; check {rng(rf, lambda g: rej(g, 'chk'))}; "
                         f"coverage {rng(rf, lambda g: cov(g)[0])}; no direction {rng(rf, lambda g: 100 * float(np.mean(g['df'] == 0)))}")
    rows = get(by, C, done, kind="size", form="wl")
    d = np.concatenate([g["df"] for _, g in rows])
    p = np.concatenate([g["lof"] for _, g in rows])
    L.append(f"Working-Leser, all size cells: the first-step test has no direction in {100 * np.mean(d == 0):.0f}% of {len(d)} replications; where it has one it rejects at 5% in "
             f"{100 * np.mean(p[d > 0] < 0.05):.1f}% of {int((d > 0).sum())}")
    for f in ("power", "hyper", "kink", "cd"):
        rows = get(by, C, done, kind="size", form=f)
        d = np.concatenate([g["df"] for _, g in rows])
        L.append(f"{f}: no direction in {100 * np.mean(d == 0):.1f}% of {len(d)}")
    L.append("pretest at the true form (size cells): coverage of the delta interval in all replications / in those that pass / in those that do not")
    for pi in S.PIS:
        for sigma in (S.SIGMA, S.SIGMA_NOISY):
            hit_a = hit_p = hit_n = n_a = n_p = n_n = 0
            for c, g in get(by, C, done, kind="size", pi=pi, sigma=sigma):
                if c["form"] not in SMOOTH:
                    continue
                ok, ps = passed(g)
                for m, key in ((ok, "a"), (ps, "p"), (ok & ~ps, "n")):
                    x = cov(g, m)
                    if key == "a":
                        hit_a += x[0] * x[1]; n_a += x[1]
                    elif key == "p":
                        hit_p += x[0] * x[1]; n_p += x[1]
                    else:
                        hit_n += x[0] * x[1]; n_n += x[1]
            if n_a:
                L.append(f"    R2 {R2[pi]}, sigma {sigma}, smooth forms pooled: all {hit_a / n_a:.1f}% of {n_a}; passes {hit_p / n_p:.1f}% of {n_p}; does not pass {hit_n / max(n_n, 1):.1f}% of {n_n}")
    L.append("bootstrap (quad cells at n = 1000, first 200 replications): percentile interval, all / passes; delta on the same replications")
    for c, g in get(by, C, done, kind="quad", n=1000):
        if not c.get("boot"):
            continue
        ok, ps = passed(g)
        hb = np.isfinite(g["blo"])
        L.append(f"    R2 {R2[c['pi']]}, r {c['r']}: bootstrap all {cov(g, ok, True)[0]:.0f}% of {cov(g, ok, True)[1]}, passes {cov(g, ps, True)[0]:.0f}% of {cov(g, ps, True)[1]}; "
                 f"delta on the same {cov(g, ok & hb)[0]:.0f}%, passes {cov(g, ps & hb)[0]:.0f}%")
    L.append("wrong forms that pass (both tests, richer basis): share that passes, median error, coverage of the delta interval among those that pass")
    for kind, step in (("quad", "r"), ("mix", "lam")):
        for c, g in get(by, C, done, kind=kind):
            ok, ps = passed(g)
            share = 100 * ps[ok].mean()
            if 10 <= share <= 90 and c[step] > 0:
                L.append(f"    {kind} R2 {R2[c['pi']]} n {c['n']} {step} {c[step]}: passes {share:.0f}%, error {np.nanmedian(g['err']):.3f}, coverage if it passes {cov(g, ps)[0]:.0f}% of {cov(g, ps)[1]}, "
                         f"all {cov(g, ok)[0]:.0f}%; LF2 {rej(g, 'lof2'):.0f} J {rej(g, 'J'):.0f} check {rej(g, 'chk'):.1f}")
    rows = get(by, C, done, kind="quad") + get(by, C, done, kind="mix")
    L.append(f"check under a wrong form with the condition true (quad and mix cells): {rng(rows, lambda g: rej(g, 'chk'))}; at R2 0.50 and 0.18 only: "
             f"{rng([(c, g) for c, g in rows if c['pi'] != 0.2], lambda g: rej(g, 'chk'))}")
    v = [(100 * float(np.mean(g["df"] == 0)), 100 * float(np.mean(g["lof"][g["df"] > 0] < 0.05))) for _, g in get(by, C, done, kind="size", form="wl")]
    L.append(f"Working-Leser by cell: no direction in {min(x for x, _ in v):.1f}-{max(x for x, _ in v):.1f}%; rejection where there is one {min(y for _, y in v):.1f}-{max(y for _, y in v):.1f}%")
    L.append("replications with a function error of 0.1 to 0.3 (cells with a wrong or a true form pooled): share that passes, coverage of the delta interval if it passes")
    for pi in S.PIS:
        for kind in ("quad", "mix"):
            n_b = n_p = tot = 0
            hit = 0.0
            for _, g in get(by, C, done, kind=kind, pi=pi):
                ok, ps = passed(g)
                band = ok & (g["err"] >= 0.1) & (g["err"] <= 0.3)
                n_b += int(band.sum())
                n_p += int((band & ps).sum())
                x = cov(g, band & ps)
                hit += x[0] * x[1] if x[1] else 0.0
                tot += x[1]
            if n_b:
                L.append(f"    {kind}, R2 {R2[pi]}: {n_p} of {n_b} pass ({100 * n_p / n_b:.1f}%); coverage {hit / max(tot, 1):.1f}% of {tot}")
    rows = get(by, C, done, kind="fail")
    for f in ("wl", "cd"):
        r = [g for c, g in rows if c["form"] == f]
        if r:
            L.append(f"condition fails, {f}: J {min(rej(g, 'J') for g in r):.1f}-{max(rej(g, 'J') for g in r):.1f}; LF2 {min(rej(g, 'lof2') for g in r):.1f}-{max(rej(g, 'lof2') for g in r):.1f}")
    for n in S.NS:
        r = [g for c, g in rows if c["n"] == n]
        if r:
            L.append(f"condition fails, n {n}: check {min(rej(g, 'chk') for g in r):.1f}-{max(rej(g, 'chk') for g in r):.1f}; LF2 {min(rej(g, 'lof2') for g in r):.1f}-{max(rej(g, 'lof2') for g in r):.1f}")
    L.append("condition fails: check / LF2 / J / coverage")
    for c, g in get(by, C, done, kind="fail"):
        L.append(f"    {fail_label(c)}, {c['form']}, n {c['n']}: check {rej(g, 'chk'):.1f}, LF2 {rej(g, 'lof2'):.1f}, J {rej(g, 'J'):.1f}, coverage {cov(g)[0]:.0f}% ({g['n']} replications)")
    return L


def main(write: bool = True) -> None:
    by, C, done = load()
    if write:
        for name, text in (("size_main.tex", size_main(by, C, done)), ("size_forms.tex", size_forms(by, C, done)), ("size_power.tex", size_power(by, C, done)),
                           ("size_fail.tex", size_fail(by, C, done))):
            (TAB / name).write_text(text, encoding="utf-8")
            print(f"written {TAB / name}")
    else:
        print("\n".join(facts(by, C, done)))


if __name__ == "__main__":
    main("--facts" not in sys.argv)
