"""Phase 37, POST HOC: analyses of the records added after the results had been read. Nothing here was specified in advance.

    python experiments/phase37_posthoc.py     # -> experiments/phase37/posthoc.md, paper/tables/supp_new_posthoc.tex

1. Every part of every expectation with a 95% interval over laws (`phase37.law_interval`: the laws drawn with replacement,
   the samples of a law together), and whether the whole interval is on the side of the threshold that the part requires.
2. Recall: in how many samples the true form is among the candidates, and how often it is selected and reported when it is.
3. Losses: where the reported formula is farther from the law than the spline, by how much (ratio of the function errors).
4. The gap with the development samples: the median error of the procedure on listed laws was 0.026 on the samples it was
   built on and 0.072 here. Both sets in the same designs (n = 500, 1,000, 2,000, pi = 1; Phase 26's cell "hom" against
   base500, base1000, base2000), by the number of constants of the law; the development records are those of
   experiments/phase36/formula/formula.jsonl, the formula if reported and the spline otherwise, as in Phase 37.
5. The ranges of the regressors by design: the samples are drawn again (`phase37.draw`, nothing is estimated) and the
   quantiles of x are taken over every regressor of every sample of a design; also the ratio of the largest to the
   smallest x within a sample.
6. The design in which the condition fails (hfs): the median errors of every estimator by group, which the paper had
   given in its text only.
7. The strong failure of Section 4 of the paper: the 216 development samples on which the procedure as fixed was run in the
   design with a strong failure of the condition (Phase 26's cell het and Phase 34's cell het50, eta = 0.5; records of
   experiments/phase36/formula/formula.jsonl): how many formulas are reported, and the median function error on listed laws
   of the formula selected under the condition and of the GMM selection P (experiments/phase26 and phase34, analysis.jsonl).
The statistics are those of `phase37.py`; the records are read through `phase37.load` and runs.jsonl.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase37 as P  # noqa: E402  (first: it sets the thread variables)

import numpy as np  # noqa: E402

HERE = Path(__file__).parent
RIVALS8 = ("cf", "sieve", "pen", "kiv", "rkhs", "adaptive", "translog", "loglin")


def share(k, n):
    return k / n if n else float("nan")


def parts(R):
    """(expectation, label, statistic of a set of rows, threshold, '>=' or '<=')"""
    sub, med = P.sub, P.med

    def closer_share(g):
        return lambda X: share(P.closer(sub(X, group=g), "F", "cf")[0], len(sub(X, group=g)))

    def ratio(g, b, metric="error"):
        return lambda X: med(sub(X, group=g), "F", metric) / med(sub(X, group=g), b, metric)

    def reported(g):
        return lambda X: share(sum(r["reported"] for r in sub(X, group=g)), len(sub(X, group=g)))

    def within(X):
        v = [r for r in sub(X) if r["reported"]]
        return share(sum(r["E"]["sel"]["error"] <= P.WITHIN for r in v), len(v))

    def e6(g, d):
        def f(X):
            v = sub(X, group=g, d=(d,))
            m = [med(v, e) for e in RIVALS8]
            m = [x for x in m if np.isfinite(x)]
            return med(v, "F") / min(m) if m else float("nan")
        return f

    def e7(e):
        def f(X):
            a, b, _ = P.closer(sub(X), "F", e)
            return a / b if b else float("inf")
        return f

    def e8(i):
        def f(X):
            v = [r for r in sub(X, group="AB") if "p_O" in r]
            return share(sum(r["p_O"][i] < 0.05 for r in v), len(v))
        return f

    def e9(g):
        def f(X):
            k, n = P.coverage([r for r in sub(X, group=g) if r["reported"]], "B")
            return share(k, n)
        return f

    def e10(X):
        v = sub(X, cells=("hfs",))
        return share(sum(r["reported"] and r["E"]["sel"]["error"] > P.WITHIN for r in v), len(v))

    out = [("E1", "A: share closer than the spline", closer_share("A"), 0.65, ">="),
           ("E1", "A: ratio of medians to the spline", ratio("A", "cf"), 0.70, "<="),
           ("E2", "B: share closer than the spline", closer_share("B"), 0.50, ">="),
           ("E2", "B: ratio of medians to the spline", ratio("B", "cf"), 0.80, "<="),
           ("E3", "C: share with a formula reported", reported("C"), 0.15, "<="),
           ("E3", "C: ratio of medians to the spline", ratio("C", "cf"), 1.05, "<="),
           ("E4", "reported formulas within 0.2", within, 0.85, ">=")]
    for g in "AB":
        for b in ("cf", "sieve"):
            out.append(("E5", f"{g}: elasticity, ratio of medians to the {'spline' if b == 'cf' else 'sieve'}", ratio(g, b, "elast_rms"), 0.70, "<="))
    for g in "AB":
        for d in P.DS:
            out.append(("E6", f"{g}, d = {d}: ratio of medians to the best of eight rivals", e6(g, d), 1.0, "<"))
    out += [("E7", "closer / farther, against the GMM selection", e7("P"), 2.0, ">="),
            ("E7", "closer / farther, against the distance rule", e7("R2"), 2.0, ">="),
            ("E8", "true form rejected, lack of fit", e8(0), 0.08, "<="),
            ("E8", "true form rejected, J", e8(1), 0.08, "<="),
            ("E9", "A: bootstrap coverage", e9("A"), 0.90, ">="),
            ("E9", "B: bootstrap coverage", e9("B"), 0.80, ">="),
            ("E10", "condition fails: formula beyond 0.2 reported", e10, 0.10, "<=")]
    return out


def ok(x, t, op):
    return {">=": x >= t, "<=": x <= t, "<": x < t}[op]


def recall(R):
    runs = {}
    with open(HERE / "phase37" / "runs.jsonl", encoding="utf-8") as fh:
        for line in fh:
            r = json.loads(line)
            if isinstance(r.get("error"), str):
                continue
            runs[P.key(r)] = any(c.get("exact") for c in r["cands"])
    rows = []
    for g in "AB":
        for d in P.DS:
            v = P.sub(R, group=g, d=(d,))
            has = [r for r in v if runs[(r["d"], r["law"], r["n"], r["cell"], r["index"])]]
            rows.append((g, d, len(v), len(has), sum(r["exact"] for r in has), sum(r["exact"] and r["reported"] for r in has),
                         sum(r["exact"] for r in v)))
    return rows


def losses(R):
    rows = []
    for g in "ABC":
        v = [r for r in P.sub(R, group=g) if r["reported"]]
        q = np.array([r["E"]["F"]["error"] / r["E"]["cf"]["error"] for r in v if r["E"]["F"]["error"] > r["E"]["cf"]["error"] + P.TIE])
        rows.append((g, len(v), len(q), *(np.quantile(q, (0.5, 0.9)) if len(q) else (np.nan, np.nan)), q.max() if len(q) else np.nan))
    return rows


def n_constants(laws_file: Path) -> dict:
    spec = json.loads(laws_file.read_text())["laws"]
    return {(int(d), l["name"]): P.P26.C.make_law(l["name"], int(d), l["expr"]).parametric.n_constants for d, ls in spec.items() for l in ls}


def gap(R):
    """Rows (label, samples, median error of the procedure, of the spline)."""
    med = lambda v: float(np.median(v)) if len(v) else float("nan")  # noqa: E731
    k37 = n_constants(HERE / "phase37" / "laws.json")
    k26 = n_constants(HERE / "phase26" / "laws.json")
    dev = [json.loads(x) for x in (HERE / "phase36" / "formula" / "formula.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
    dev = [r for r in dev if r["phase"] == 26 and r["cell"] == "hom" and r["n"] in (500, 1000, 2000)]
    new = P.sub(R, cells=("base500", "base1000", "base2000"))
    rows = []
    for g in "AB":
        for name, few in (("all", None), ("at most 3 constants", True), ("more than 3 constants", False)):
            if g == "B" and few is not None:
                continue
            dv = [r for r in dev if r["group"] == g and (few is None or (k26[r["d"], r["law"]] <= 3) == few)]
            nw = [r for r in new if r["group"] == g and (few is None or (k37[r["d"], r["law"]] <= 3) == few)]
            rows.append((g, name, len({(r["d"], r["law"]) for r in dv}), len(dv), med([r["sel"]["error"] if r["reported"] else r["cf"]["error"] for r in dv]),
                         med([r["cf"]["error"] for r in dv]), len({(r["d"], r["law"]) for r in nw}), len(nw), med(P.err(nw, "F")), med(P.err(nw, "cf"))))
    other = [(c, P.med(P.sub(R, cells=(c,), group="A"), "F"), P.med(P.sub(R, cells=(c,), group="A"), "cf")) for c in ("weak", "skew")]
    return rows, other


def ranges() -> list[tuple]:
    """Per design: samples, the 0.1st, 1st, 50th, 99th and 99.9th percentiles of x over all regressors of all its samples,
    the largest x, and the median and largest ratio of the largest to the smallest x within a sample."""
    out = []
    for c in P.CELLS:
        xs, ratios = [], []
        for u in (u for u in P.units(False) if u["cell"] == c):
            s = P.draw(u)[0]
            X = np.asarray(s.X, dtype=float).reshape(len(s.y), -1)
            xs.append(X.ravel())
            ratios.append(float(X.max() / X.min()))
        x = np.concatenate(xs)
        q = np.quantile(x, [0.001, 0.01, 0.5, 0.99, 0.999])
        out.append((c, len(ratios), *map(float, q), float(x.max()), float(np.median(ratios)), float(np.max(ratios))))
    return out


FAIL_ROWS = (("F", "Procedure"), ("sel", "\\quad its formula, verdict ignored"), ("cf", "Control-function spline"), ("P", "GMM selection"),
             ("sieve", "Sieve"), ("pen", "Penalized sieve"), ("adaptive", "Adaptive sieve"), ("kiv", "Kernel IV"), ("rkhs", "RKHS minimax"),
             ("loglin", "Cobb--Douglas 2SLS"), ("translog", "Translog 2SLS"), ("oracle", "True form"))


def failing(R) -> list[tuple]:
    """(key, label, [function error by group A, B, C], [elasticity error by group]) in the cell hfs."""
    S = {g: P.sub(R, ("hfs",), g) for g in "ABC"}
    return [(k, lab, [P.med(S[g], k) for g in "ABC"], [P.med(S[g], k, "elast_rms") for g in "ABC"]) for k, lab in FAIL_ROWS]


def strong() -> dict:
    F = [json.loads(x) for x in (HERE / "phase36" / "formula" / "formula.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
    F = [r for r in F if "error" not in r and r["cell"] in ("het", "het50")]
    A = {}
    for ph in (26, 34):
        for x in (HERE / f"phase{ph}" / "analysis.jsonl").read_text(encoding="utf-8").splitlines():
            if x.strip():
                a = json.loads(x)
                A[ph, int(a["d"]), a["law"], int(a["n"]), a["cell"], int(a["index"])] = a
    listed = [r for r in F if r["group"] == "A"]
    sel = [r["sel"]["error"] for r in listed]
    gmm = [A[r["phase"], int(r["d"]), r["law"], int(r["n"]), r["cell"], int(r["index"])]["est"]["P"]["error"] for r in listed]
    return dict(samples=len(F), reported=sum(bool(r["reported"]) for r in F), listed=len(listed), selected=float(np.median(sel)), gmm=float(np.median(gmm)))


def main() -> None:
    P.configure()
    R = P.load(False)
    L = ["# Phase 37: post hoc analyses of the records", "",
         f"Written by `experiments/phase37_posthoc.py` on {len(R)} samples, after the results had been read. Nothing here was specified in advance.", "",
         "## 1. Every part of every expectation, with a 95% interval over laws", "",
         "2,000 draws of the laws with replacement, the samples of a law together (`phase37.law_interval`). 'Clears': the whole interval is on the required side of the threshold.", "",
         "| E | part | estimate | 95% interval over laws | threshold | met | clears |", "|---|---|---|---|---|---|---|"]
    tex = []
    for e, label, stat, t, op in parts(R):
        x = stat(R)
        lo, hi = P.law_interval(R, stat)
        clears = ok(hi, t, op) if op in ("<=", "<") else ok(lo, t, op)
        L.append(f"| {e} | {label} | {x:.3f} | {lo:.3f} to {hi:.3f} | {op} {t:g} | {'yes' if ok(x, t, op) else 'no'} | {'yes' if clears else 'no'} |")
        sym = {">=": "$\\geq$", "<=": "$\\leq$", "<": "$<$"}[op]
        tex.append(f"{e} & {label} & {x:.3f} & {lo:.3f} to {hi:.3f} & {sym} {t:g} & {'yes' if clears else 'no'} \\\\")
    L += ["", "## 2. Recall: is the true form among the candidates? (cells where the condition holds)", "",
          "| group | d | samples | true form among the candidates | selected, of those | also reported | selected, all samples |", "|---|---|---|---|---|---|---|"]
    rec = recall(R)
    for g, d, n, has, sel, rep, allsel in rec:
        L.append(f"| {g} | {d} | {n} | {has} | {sel} | {rep} | {allsel} |")
    L += ["", "## 3. Losses: reported formulas farther from the law than the spline (function error)", "",
          "| group | formulas reported | farther than the spline | ratio of errors, median | 90th percentile | largest |", "|---|---|---|---|---|---|"]
    for g, n, k, m, q9, mx in losses(R):
        L.append(f"| {g} | {n} | {k} | {m:.2f} | {q9:.2f} | {mx:.2f} |")
    L += ["", "## 4. The gap with the development samples", "",
          "Median function error of the procedure (the formula if reported, otherwise the spline) and of the spline, in the same designs: "
          "n = 500, 1,000, 2,000 with pi = 1 (development: Phase 26's cell hom, records of experiments/phase36/formula; here: base500, "
          "base1000, base2000).", "",
          "| group | laws | development: laws, samples | procedure | spline | evaluation: laws, samples | procedure | spline |", "|---|---|---|---|---|---|---|---|"]
    grows, other = gap(R)
    for g, name, dl, dn, df, dc, nl, nn, nf, nc in grows:
        L.append(f"| {g} | {name} | {dl}, {dn} | {df:.3f} | {dc:.3f} | {nl}, {nn} | {nf:.3f} | {nc:.3f} |")
    L += ["", "Listed laws in the other two designs where the condition holds: " + "; ".join(f"{c}, procedure {f:.3f}, spline {sp:.3f}" for c, f, sp in other) + "."]
    L += ["", "## 5. The ranges of the regressors by design", "",
          "Over every regressor of every sample of the design (the samples drawn again; nothing estimated). Ratio: largest to smallest x within a sample.", "",
          "| design | samples | 0.1% | 1% | median | 99% | 99.9% | largest | ratio, median | ratio, largest |", "|---|---|---|---|---|---|---|---|---|---|"]
    rg = ranges()
    for c, k, q0, q1, q5, q9, q99, mx, rm, rx in rg:
        L.append(f"| {c} | {k} | {q0:.3g} | {q1:.3g} | {q5:.3g} | {q9:.3g} | {q99:.3g} | {mx:.4g} | {rm:.3g} | {rx:.4g} |")
    fl = failing(R)
    L += ["", "## 6. The design in which the condition fails (hfs): median errors", "",
          "| estimator | function, A | B | C | elasticity, A | B | C |", "|---|---|---|---|---|---|---|"]
    f3 = lambda v: "--" if not np.isfinite(v) else f"{v:.3f}"  # noqa: E731
    for k, lab, fe, ee in fl:
        L.append(f"| {k} | " + " | ".join(f3(v) for v in fe + ee) + " |")
    st = strong()
    L += ["", "## 7. The strong failure of Section 4 (development samples of the procedure as fixed)", "",
          f"Samples {st['samples']} (cells het and het50), formulas reported {st['reported']}; listed laws {st['listed']}: median function error of the "
          f"formula selected under the condition {st['selected']:.3f}, of the GMM selection P {st['gmm']:.3f}."]
    (HERE / "phase37" / "posthoc.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    T = [r"% Written by experiments/phase37_posthoc.py (post hoc)", r"\begin{table}[tbp]", r"\centering\footnotesize",
         r"\caption{The parts of the ten expectations with 95\% intervals over laws: 2{,}000 draws of the 54 laws with replacement, the samples of a law together. Clears: the whole interval is on the side of the threshold that the part requires. Computed after the results had been read; the expectations themselves are point estimates (Table~\ref{tab:new-expectations}).}",
         r"\label{tab:new-lawci}", r"\fittable{%", r"\begin{tabular}{@{}llrlll@{}}", r"\toprule",
         r"& Part & Estimate & Interval over laws & Threshold & Clears \\", r"\midrule", *tex, r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    rt = [r"\begin{table}[tbp]", r"\centering\small",
          r"\caption{Recall: samples in which the true form is among the candidates, in the five designs in which the control-function condition holds, and how often it is then selected and reported. Computed after the results had been read.}",
          r"\label{tab:new-recall}", r"\begin{tabular}{@{}lrrrrr@{}}", r"\toprule",
          r"Laws & $d$ & Samples & \makecell{True form among\\the candidates} & \makecell{Selected,\\of those} & \makecell{Also\\reported} \\", r"\midrule"]
    for g, d, n, has, sel, rep, _ in rec:
        rt.append(f"{'Listed' if g == 'A' else 'On no list'} & {d} & {n} & {has} & {sel} & {rep} \\\\")
    rt += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    gt = [r"\begin{table}[tbp]", r"\centering\small",
          r"\caption{The development samples and the evaluation in the same designs ($n = 500$, 1{,}000, 2{,}000, $\pi = 1$): median function error of the procedure (the formula if reported, otherwise the spline) and of the spline, by the number of constants of the law. Development: the samples in these designs among those on which the procedure was built, with the procedure as fixed. Computed after the results had been read.}",
          r"\label{tab:new-gap}", r"\begin{tabular}{@{}llrrrrrr@{}}", r"\toprule",
          r"& & \multicolumn{3}{c}{Development} & \multicolumn{3}{c}{Evaluation} \\ \cmidrule(lr){3-5} \cmidrule(lr){6-8}",
          r"Laws & Constants & Laws & Procedure & Spline & Laws & Procedure & Spline \\", r"\midrule"]
    for g, name, dl, dn, df, dc, nl, nn, nf, nc in grows:
        gt.append(f"{'Listed' if g == 'A' else 'On no list'} & {dict(all='all').get(name, name.replace('at most 3 constants', '$\\leq 3$').replace('more than 3 constants', '$> 3$'))} & {dl} & {df:.3f} & {dc:.3f} & {nl} & {nf:.3f} & {nc:.3f} \\\\")
    gt += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    ft = [r"\begin{table}[tbp]", r"\centering\small",
          r"\caption{The design in which the control-function condition fails (heteroskedastic first stage): median errors by group of laws. The procedure reports the spline where its tests reject; the second row is the formula it selected, whatever the tests say. Computed after the results had been read.}",
          r"\label{tab:new-fail}", r"\begin{tabular}{@{}lrrrrrr@{}}", r"\toprule",
          r"& \multicolumn{3}{c}{Function error} & \multicolumn{3}{c}{Elasticity error} \\ \cmidrule(lr){2-4} \cmidrule(lr){5-7}",
          r"& Listed & No list & Outside & Listed & No list & Outside \\", r"\midrule"]
    for k, lab, fe, ee in fl:
        ft.append(f"{lab} & " + " & ".join(f3(v) for v in fe + ee) + r" \\")
    ft += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    rt += [""] + gt + [""] + ft
    (Path(__file__).parents[1] / "paper" / "tables" / "supp_new_posthoc.tex").write_text("\n".join(T + [""] + rt) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
