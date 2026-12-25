"""Phase 40: the tables of the paper from the development records (post hoc) and from the size study at fixed forms.

    python experiments/phase40_tables.py            # writes paper/tables/dev_*.tex (and size_*.tex if the size records exist)
    python experiments/phase40_tables.py --facts    # prints the numbers that the text quotes; writes nothing

Reads `phase40/dev/records_37.jsonl`, `records_38.jsonl` and `pooled.jsonl` (written by `phase40_dev.py`) and, for the size
tables, `phase40/size/records.jsonl` (written by `phase40_size.py`). Fits nothing. The loading, the medians, the paired counts
and the coverage are those of `phase40_dev_report.py`, imported and not changed; the size tables are in `size_tables` below.
Names of the paper: the single-formula version = F_cv; the procedure = G5_u2; listed candidates only = GL5_u2.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase40_dev_report as R40  # noqa: E402

TAB = Path(__file__).resolve().parents[1] / "paper" / "tables"
ROWS = (("cf", "Control-function spline"), ("F_cv", "Single-formula version"), ("G5_u2", "Tested average (the procedure)"),
        ("GL5_u2", "\\quad listed candidates only"), ("pl", "Polynomial in logs, BIC"), ("fp", "Fractional polynomials"), ("sw", "Stepwise from a dictionary"))
GROUP = {"A": "Listed laws", "B": "In the class, on no list", "C": "Outside the class", "N": "Near the class"}
CI_ROWS = (("R5", "Selection repeated (single-formula version)"), ("W5_u2", "Average, tests of the sample held"), ("G5_u2", "Average, tests repeated (the procedure)"))


def holds(design: str) -> list[dict]:
    return [r for r in R40.load(design) if r["cell"] in R40.HOLDS[design]]


def med(v) -> float:
    v = [x for x in v if x is not None]
    return float(np.median(v)) if v else float("nan")


def acc(rs: list[dict], a: str) -> dict:
    gated = "rep" in rs[0]["est"][a]
    rep = [r for r in rs if r["est"][a].get("rep")]
    x = [(R40.val(r, a), R40.val(r, "F_cv")) for r in rs]
    x = [(p, q) for p, q in x if p is not None and q is not None]
    y = [(R40.val(r, a), R40.val(r, "cf")) for r in rs]
    y = [(p, q) for p, q in y if p is not None and q is not None]
    return dict(n=len(rs), rep=len(rep) if gated else None, within=sum((R40.val(r, a) or 9) <= R40.WITHIN for r in rep) if gated else None,
                f=med([R40.val(r, a) for r in rs]), e=med([R40.val(r, a, "elast_rms") for r in rs]),
                vsF=(sum(p < q - R40.TIE for p, q in x), sum(p > q + R40.TIE for p, q in x)),
                vscf=(sum(p < q - R40.TIE for p, q in y), sum(p > q + R40.TIE for p, q in y)))


def cover(rs: list[dict], c: str) -> dict:
    """As `phase40_dev_report.coverage`: the elasticity at the median point, one interval per regressor."""
    hit, length, hit_rep, length_rep, n_s = [], [], [], [], 0
    for r in rs:
        if not (r.get("ci") and r["med_defined"]):
            continue
        q, d = r["ci"].get(c), r["d"]
        if q is None or any(x is None for x in q["lo"] + q["hi"]):
            continue
        n_s += 1
        h = [lo <= t <= hi for t, lo, hi in zip(r["truth"][:d], q["lo"][:d], q["hi"][:d])]
        ln = float(np.mean(np.subtract(q["hi"][:d], q["lo"][:d])))
        hit += h
        length.append(ln)
        if r["est"].get(R40.GATE_OF.get(c, c), {}).get("rep"):
            hit_rep += h
            length_rep.append(ln)
    return dict(samples=n_s, n=len(hit), k=sum(hit), length=med(length), n_rep=len(hit_rep), k_rep=sum(hit_rep), length_rep=med(length_rep))


def dev_main(D: dict) -> str:
    L = ["% Written by experiments/phase40_tables.py from experiments/phase40/dev/records_37.jsonl and records_38.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{What should be reported: a comparison computed after the results of both simulation studies were known, on their samples, in the designs in which the "
         "control-function condition holds (five designs of the first study, three of the second). Function and elasticity: median errors as in "
         "Table~\\ref{tab:new-main}. Reported: samples in which the estimator returns a formula or an average and not the spline. Closer, farther: samples in which "
         "the estimator is closer to the law than the control-function spline, and farther. The three last estimators are linear in their coefficients and use the "
         "control columns of the procedure; they always return their fit.}", "\\label{tab:dev-main}", "\\fittable{%", "\\begin{tabular}{@{}lrrrrrrrrrr@{}}", "\\toprule",
         "& \\multicolumn{5}{c}{Listed laws} & \\multicolumn{5}{c}{In the class, on no list} \\\\", "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}",
         "& Function & Elasticity & Reported & Closer & Farther & Function & Elasticity & Reported & Closer & Farther \\\\", "\\midrule"]
    for design, title in (("37", "First study"), ("38", "Second study")):
        n = {g: len([r for r in D[design] if r["group"] == g]) for g in "AB"}
        L.append(f"\\multicolumn{{11}}{{@{{}}l}}{{\\emph{{{title} ({n['A']} and {n['B']} samples)}}}} \\\\")
        for a, label in ROWS:
            cells = []
            for g in "AB":
                s = acc([r for r in D[design] if r["group"] == g], a)
                cells += [f"{s['f']:.3f}", f"{s['e']:.3f}", "--" if s["rep"] is None else str(s["rep"]), "--" if a == "cf" else str(s["vscf"][0]), "--" if a == "cf" else str(s["vscf"][1])]
            L.append(f"{label} & " + " & ".join(cells) + " \\\\")
        if design == "37":
            L.append("\\addlinespace")
    L += ["\\bottomrule", "\\end{tabular}}", "\\end{table}", ""]
    return "\n".join(L)


def dev_cover(D: dict) -> str:
    L = ["% Written by experiments/phase40_tables.py from experiments/phase40/dev/records_37.jsonl and records_38.jsonl", "\\begin{table}[tbp]", "\\centering\\footnotesize",
         "\\caption{Coverage of three 95\\% bootstrap intervals for the elasticity at the median point, one interval for each regressor, on the samples of "
         "Table~\\ref{tab:dev-main} with seed index 0 (a subset fixed before these results were computed), listed laws and laws on no list together; 99 resamples. "
         "All: every sample, with the interval of whatever the estimator returns. Reported: the samples in which a formula or an average is returned. Length: median "
         "over samples of the mean length over the regressors. Computed after the results of both studies were known.}", "\\label{tab:dev-cover}",
         "\\begin{tabular}{@{}lrrrrrr@{}}", "\\toprule", "& \\multicolumn{3}{c}{All} & \\multicolumn{3}{c}{Reported} \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
         "& Intervals & Cover & Length & Intervals & Cover & Length \\\\", "\\midrule"]
    blocks = [("First study", [r for r in D["37"] if r["group"] in "AB"])]
    blocks += [(f"Second study, {name}", [r for r in D["38"] if r["group"] in "AB" and r["cell"] == cell]) for cell, name in
               (("base", "base design"), ("noisy", "more noise"), ("weak", "weak first stage"))]
    for k, (title, rs) in enumerate(blocks):
        L.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\emph{{{title}}}}} \\\\")
        for c, label in CI_ROWS:
            s = cover(rs, c)
            L.append(f"{label} & {s['n']} & {100 * s['k'] / s['n']:.0f}\\% & {s['length']:.3f} & {s['n_rep']} & {100 * s['k_rep'] / s['n_rep']:.0f}\\% & {s['length_rep']:.3f} \\\\")
        if k < len(blocks) - 1:
            L.append("\\addlinespace")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    return "\n".join(L)


def pooled_facts() -> list[str]:
    P = [r for r in R40.read(R40.OUT / "pooled.jsonl") if "error" not in r]
    out = [f"pooled: {len(P)} samples"]
    for g in ("A", "B", "C", "ABC"):
        rs = [r for r in P if r["group"] in g]
        for a in ("F_cv", "G5_u2"):
            e0 = [r["run0"][a]["E"].get("error") for r in rs]
            ep = [r["runpool"][a]["E"].get("error") for r in rs]
            same = sum(len({bool(r[f"run{k}"][a].get("rep")) for k in (0, 1, 2)}) == 1 for r in rs)
            out.append(f"  group {g} {a}: run 0 median {med(e0):.3f}, pooled {med(ep):.3f}, pooled closer/farther {sum(p < q - R40.TIE for p, q in zip(ep, e0))}/"
                       f"{sum(p > q + R40.TIE for p, q in zip(ep, e0))}, same verdict in the three runs {same} of {len(rs)}")
    return out


def facts(D: dict) -> None:
    for design in ("37", "38"):
        print(f"== design {design}: {len(D[design])} samples in the designs in which the condition holds")
        for g in ("A", "B", "C", "N"):
            rs = [r for r in D[design] if r["group"] == g]
            if not rs:
                continue
            for a in ("cf", "cf_u2", "F_cv", "F_u2", "G5_u2", "GL5_u2", "A5", "pl", "fp", "sw"):
                s = acc(rs, a)
                print(f"  {g} {a:7s} n {s['n']} function {s['f']:.3f} elasticity {s['e']:.3f} reported {s['rep']} within {s['within']} "
                      f"closer/farther than F_cv {s['vsF'][0]}/{s['vsF'][1]} than cf {s['vscf'][0]}/{s['vscf'][1]}")
            for d in (1, 2, 3):
                rd = [r for r in rs if r["d"] == d]
                print(f"    d={d}: " + ", ".join(f"{a} {acc(rd, a)['f']:.3f}/{acc(rd, a)['e']:.3f}" for a in ("cf", "F_cv", "G5_u2", "GL5_u2", "pl", "fp", "sw")))
        for g in ("A", "B", "AB", "C", "N"):
            rs = [r for r in D[design] if r["group"] in g]
            if not any(r.get("ci") for r in rs):
                continue
            for c in ("R5", "W5_u2", "G5_u2", "pl", "fp"):
                s = cover(rs, c)
                fell = [r["ci"][c].get("fell") for r in rs if r.get("ci") and c in r["ci"] and r["est"].get("G5_u2", {}).get("rep")] if c == "G5_u2" else []
                print(f"  coverage {g} {c:6s}: {s['k']} of {s['n']} ({100 * s['k'] / max(s['n'], 1):.0f}%) length {s['length']:.3f}; where reported {s['k_rep']} of {s['n_rep']} "
                      f"length {s['length_rep']:.3f}" + (f"; resamples in which no candidate passes, median where reported {med(fell):.2f}" if fell else ""))
        ts = [r["est"]["F_sel"]["t"] for r in D[design]]
        tt = [r["true"] for r in D[design] if r.get("true")]
        print(f"  lack of fit against the cross-validated basis has no degrees of freedom: selected formula {sum(t['cv'][1] == 0 for t in ts)} of {len(ts)}; "
              f"against the richer basis {sum(t['u2'][1] == 0 for t in ts)}")
        print(f"  true form (groups A and B, {len(tt)}): richer lack of fit rejects {sum(t['u2'][2] < 0.05 for t in tt)}, J rejects {sum(t['J'][2] < 0.05 for t in tt)}, "
              f"either {sum(t['u2'][2] < 0.05 or t['J'][2] < 0.05 for t in tt)}")
    print("\n".join(pooled_facts()))


# ------------------------------------------------------------------ the size study at fixed forms (filled when its records exist)


def size_tables(write: bool) -> None:
    import phase40_size_tables as S  # noqa: PLC0415  (a separate file, so that this one runs without the size records)

    S.main(write)


if __name__ == "__main__":
    D = {design: holds(design) for design in ("37", "38")}
    if "--facts" in sys.argv:
        facts(D)
    else:
        for name, text in (("dev_main.tex", dev_main(D)), ("dev_cover.tex", dev_cover(D))):
            (TAB / name).write_text(text, encoding="utf-8")
            print(f"written {TAB / name}")
    if (Path(__file__).parent / "phase40" / "size" / "records.jsonl").exists() and (Path(__file__).parent / "phase40_size_tables.py").exists():
        size_tables("--facts" not in sys.argv)
