"""The tables of the paper on Phase 37, from its records: paper/tables/new_*.tex. Written before any sample of the design was
drawn; it uses the functions of `experiments/phase37.py` and adds no statistic of its own.

    python experiments/phase37_tables.py [--trial | --laws]     # --trial writes to paper/tables/trial/, a test of the code

  new_main           by group and cell: formulas reported, of which within 0.2 and of the true form; median function error of
                     the procedure, the spline and the true form; samples in which it is closer / farther than the spline
  new_rivals         median function and elasticity error of every estimator by group and number of regressors
  new_coverage       coverage and length of the two intervals over the reported formulas, and the rejections of the true form
  new_expectations   the ten expectations with their parts and outcomes
  supp_new_bylaw     the same for each law, over the five cells where the control-function condition holds, and the formulas reported where it fails
  supp_new_laws      the 54 laws, and the draws rejected with the reasons (from phase37/laws_d*.json; `--laws` writes this one only)
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase37 as P  # noqa: E402  (first: it sets the thread variables)

import argparse  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

CELLS = (("base500", "$n = 500$"), ("base1000", "$n = 1{,}000$"), ("base2000", "$n = 2{,}000$"), ("weak", "Weaker instruments"), ("skew", "Skewed"), ("hfs", "Condition fails"))
GROUPS = (("A", "Listed laws"), ("B", "In the class, on no list"), ("C", "Outside the class"))
ESTIMATORS = (("F", "Procedure"), ("L", "\\quad without searches"), ("cf", "Control-function spline"), ("sieve", "Sieve"), ("pen", "Penalized sieve"), ("adaptive", "Adaptive sieve"), ("kiv", "Kernel IV"),
              ("rkhs", "RKHS minimax"), ("loglin", "Cobb--Douglas 2SLS"), ("translog", "Translog 2SLS"), ("P", "GMM selection"), ("R2", "Distance rule"), ("oracle", "True form"))


def num(x: float) -> str:
    return "--" if not np.isfinite(x) else f"{x:.3f}"


def tex(s: str) -> str:
    return s.replace("%", "\\%").replace(">=", "$\\geq$").replace("<=", "$\\leq$").replace("–", "--")


def table(label: str, caption: str, spec: str, head: list[str], body: list[str], size: str = "\\small") -> str:
    return "\n".join(["\\begin{table}[tbp]", f"\\centering{size}", f"\\caption{{{caption}}}", f"\\label{{tab:{label}}}", "\\fittable{%", f"\\begin{{tabular}}{{{spec}}}", "\\toprule", *head, "\\midrule", *body,
                      "\\bottomrule", "\\end{tabular}}", "\\end{table}", ""])


def grouped(rows) -> list[str]:
    """Rows by group with a heading for each; `rows(g)` gives the lines of a group."""
    out = []
    for i, (g, name) in enumerate(GROUPS):
        out += (["\\addlinespace"] if i else []) + [f"\\multicolumn{{2}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"] + rows(g)
    return out


def main_table(R) -> str:
    def rows(g):
        out = []
        for c, name in CELLS:
            v = P.sub(R, cells=(c,), group=g)
            rep = [r for r in v if r["reported"]]
            within, exact = sum(r["E"]["sel"]["error"] <= P.WITHIN for r in rep), sum(bool(r["exact"]) for r in rep)
            a, b, _ = P.closer(v, "F", "cf")
            out.append(f"{name} & {len(v)} & {len(rep)} & {within} & {exact if g != 'C' else '--'} & {num(P.med(v, 'F'))} & {num(P.med(v, 'cf'))} & {num(P.med(v, 'oracle')) if g != 'C' else '--'} & {a} / {b} \\\\")
        return out
    head = ["& & \\multicolumn{3}{c}{Formula reported} & \\multicolumn{3}{c}{Median function error} & \\\\", "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
            "Design & Samples & All & \\makecell{Within\\\\0.2} & \\makecell{True\\\\form} & Procedure & Spline & \\makecell{True\\\\form} & \\makecell{Closer / farther\\\\than the spline} \\\\"]
    return table("new-main", "The procedure on new laws. Function error: $\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$; that of the procedure is the error of what it reports, the formula or the spline, so that the two are equal where no formula is "
                 "reported. Within 0.2: reported formulas with a function error of at most 0.2. True form, last error column: the form of the law with constants estimated as in the procedure.", "@{}lrrrrrrrr@{}", head, grouped(rows))


def rivals_table(R) -> str:
    blocks = [(g, d, P.sub(R, group=g, d=(d,))) for g, _ in GROUPS for d in P.DS]
    head = ["& " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{n}}}" for _, n in GROUPS) + " \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}", "& " + " & ".join(f"$d = {d}$" for _, d, _ in blocks) + " \\\\"]
    body = []
    for i, (metric, name) in enumerate((("error", "Function error"), ("elast_rms", "Elasticity error"))):
        body += (["\\addlinespace"] if i else []) + [f"\\multicolumn{{10}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"]
        body += [f"{label} & " + " & ".join(num(P.med(v, e, metric)) if not (g == "C" and e == "oracle") else "--" for g, _, v in blocks) + " \\\\" for e, label in ESTIMATORS]
    return table("new-rivals", "Median errors by group of laws and number of regressors, over the five designs in which the control-function condition holds. Elasticity error: root mean square over the interior observations and the regressors, "
                 "in absolute units.", "@{}l" + "r" * 9 + "@{}", head, body, "\\footnotesize")


def coverage_table(R) -> str:
    def cov(v, w):
        k, n = P.coverage(v, w)
        return "--" if not n else f"{100 * k / n:.0f}\\% ({n})"

    def width(v, i):
        x = [r["width"][i] for r in v if r["width"][i] is not None]
        return num(float(np.median(x)) if x else float("nan"))

    def rows(g):
        out = []
        for c, name in CELLS:
            v = P.sub(R, cells=(c,), group=g)
            rep = [r for r in v if r["reported"]]
            o = [r["p_O"] for r in v if "p_O" in r]
            rej = [f"{100 * sum(x[i] < 0.05 for x in o) / len(o):.0f}\\%" if o else "--" for i in (0, 1)]
            out.append(f"{name} & {cov(rep, 'B')} & {cov(rep, 'F')} & {width(rep, 1)} & {width(rep, 0)} & {rej[0]} & {rej[1]} \\\\")
        return out
    head = ["& \\multicolumn{4}{c}{95\\% intervals, reported formulas} & \\multicolumn{2}{c}{\\makecell{True form rejected\\\\at 5\\%}} \\\\", "\\cmidrule(lr){2-5}\\cmidrule(lr){6-7}",
            "Design & \\makecell{Coverage,\\\\procedure} & \\makecell{Coverage,\\\\delta method} & \\makecell{Length,\\\\procedure} & \\makecell{Length,\\\\delta method} & \\makecell{Lack\\\\of fit} & $J$ \\\\"]
    return table("new-coverage", "Inference on new laws. Coverage of the law's elasticity at the median point, one interval per regressor, with the number of intervals in brackets. The procedure repeats the selection in every bootstrap resample; "
                 "the delta method takes the selected form as given. Length: the median over samples of the mean over regressors.", "@{}lrrrrrr@{}", head, grouped(rows))


def expectations_table(R) -> str:
    body = []
    for f in P.EXPECTATIONS:
        parts = f(R)
        met = "--" if any(ok is None for _, ok in parts) else "met" if all(ok for _, ok in parts) else "not met"
        for i, (t, ok) in enumerate(parts):
            body.append(f"{f.__name__ if not i else ''} & {tex(t)} & {'--' if ok is None else 'yes' if ok else 'no'} & {met if not i else ''} \\\\")
    return table("new-expectations", "The ten expectations fixed before the samples were drawn. An expectation is met if all its parts are. Over the five designs in which the control-function condition holds, except E10.", "@{}lp{0.68\\textwidth}ll@{}",
                 ["& Statement and result & Part & Outcome \\\\"], body, "\\footnotesize")


def bylaw_table(R) -> str:
    by: dict = {}
    for r in R:
        by.setdefault((r["d"], r["law"], r["group"]), []).append(r)
    body = []
    for d in P.DS:
        body += (["\\addlinespace"] if body else []) + [f"\\multicolumn{{10}}{{@{{}}l}}{{\\emph{{$d = {d}$}}}} \\\\"]
        for (_, law, g), v in sorted((k, v) for k, v in by.items() if k[0] == d):
            h, f = P.sub(v), P.sub(v, cells=("hfs",))
            rep, bad = [r for r in h if r["reported"]], [r for r in f if r["reported"]]
            within = lambda x: sum(r["E"]["sel"]["error"] <= P.WITHIN for r in x)  # noqa: E731
            a, b, _ = P.closer(h, "F", "cf")
            body.append(f"\\code{{{law}}} & {len(h)} & {sum(bool(r['exact']) for r in h) if g != 'C' else '--'} & {len(rep)} & {within(rep)} & {num(P.med(h, 'F'))} & {num(P.med(h, 'cf'))} & {a} / {b} & {len(bad)} of {len(f)} & {within(bad)} \\\\")
    head = ["& \\multicolumn{7}{c}{Condition holds (five designs)} & \\multicolumn{2}{c}{Condition fails} \\\\", "\\cmidrule(lr){2-8}\\cmidrule(lr){9-10}",
            "Law & Samples & \\makecell{True form\\\\selected} & \\makecell{Formula\\\\reported} & \\makecell{Within\\\\0.2} & \\makecell{Error,\\\\procedure} & \\makecell{Error,\\\\spline} & \\makecell{Closer /\\\\farther} & \\makecell{Formula\\\\reported} & \\makecell{Within\\\\0.2} \\\\"]
    return table("new-bylaw", "The procedure by law. Errors: medians of the function error. Closer / farther: samples in which the procedure is closer to the law than the spline, and farther.", "@{}lrrrrrrrrr@{}", head, body, "\\scriptsize")


def code(expr: str) -> str:
    """A law as code, constants of more than three decimals rounded to three, with places to break the line."""
    e = re.sub(r"\d+\.\d{4,}", lambda m: f"{float(m.group()):.3f}", expr).replace("+ -", "- ").replace("**", "^")
    e = re.sub(r"\b(\d+\.\d*?[1-9])0+\b", r"\1", e)
    return "\\code{" + e.replace("_", "\\_").replace("^", "\\^{}") + "}"


def laws_table(parts: dict[int, dict]) -> str:
    """`parts`: {d: the contents of phase37/laws_d{d}.json}."""
    body = []
    for d, p in parts.items():
        body += (["\\addlinespace"] if body else []) + [f"\\multicolumn{{3}}{{@{{}}l}}{{\\emph{{$d = {d}$}}}} \\\\"]
        for l in p["laws"]:
            origin = l["form"].replace("template:", "template, ").replace("_", "\\_") if l["group"] == "A" else "random formula" if l["group"] == "B" else l["family"]
            body.append(f"\\code{{{l['name']}}} & {origin} & {code(l['expr'])} \\\\")
    return table("new-laws", "The 54 laws of the evaluation, as code. a: listed, with the library form or the template from which the law was drawn; b: random formulas on no list; c: outside the class, with the kind of irregularity. "
                 "Constants are rounded to three decimals for display.", "@{}ll>{\\raggedright\\arraybackslash}p{11.5cm}@{}", ["Name & Origin & Law \\\\"], body, "\\scriptsize")


def rejected_table(parts: dict[int, dict]) -> str:
    """The draws that the generator tested for groups A and B, by outcome."""
    label = {"form of an earlier law": "form of an earlier law", "on a list": "a listed form reproduces it", "scale": "standard deviation out of range", "tail": "heavy tail", "affine": "nearly linear",
             "constants not identified": "constants not locally identified", "not finite": "not finite", "a regressor does not matter": "a regressor does not matter", "regressors": "not all regressors appear", "kept": "kept"}
    cols = [(g, d, {k: v for k, v in p["reasons"][g].items() if k != "generator"}) for g in ("A", "B") for d, p in parts.items()]
    unknown = {k for *_, r in cols for k in r} - set(label)
    if unknown:
        raise SystemExit(f"outcomes without a label: {unknown}")
    body = [f"{t} & " + " & ".join(str(r.get(k, 0)) for *_, r in cols) + " \\\\" for k, t in label.items() if any(k in r for *_, r in cols)]
    body += ["\\midrule", "Draws tested & " + " & ".join(str(sum(r.values())) for *_, r in cols) + " \\\\"]
    n = len(parts)
    head = [f"& \\multicolumn{{{n}}}{{c}}{{Listed laws}} & \\multicolumn{{{n}}}{{c}}{{Random formulas}} \\\\", f"\\cmidrule(lr){{2-{n + 1}}}\\cmidrule(lr){{{n + 2}-{2 * n + 1}}}", "Outcome of the draw & " + " & ".join(f"$d = {d}$" for _, d, _ in cols) + " \\\\"]
    return table("new-draws", "The draws of the generator of the laws, by outcome. The random formulas had first passed the screens of the generator of an earlier evaluation.", "@{}l" + "r" * (2 * n) + "@{}", head, body)


def write_laws(trial: bool) -> None:
    parts = {d: json.loads(f.read_text(encoding="utf-8")) for d in P.DS if (f := Path(__file__).parent / "phase37" / f"laws_d{d}.json").exists()}
    if len(parts) < len(P.DS) and not trial:
        raise SystemExit("not all laws are drawn")
    out = Path(__file__).parents[1] / "paper" / "tables" / ("trial" if trial else "") / "supp_new_laws.tex"
    out.write_text("% Written by experiments/phase37_tables.py\n" + laws_table(parts) + "\n" + rejected_table(parts), encoding="utf-8")
    print(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trial", action="store_true")
    ap.add_argument("--laws", action="store_true", help="the tables of the laws only")
    a = ap.parse_args()
    write_laws(a.trial)
    if a.laws:
        raise SystemExit
    P.configure()
    R = P.load(a.trial)
    if not a.trial and len(R) != len(P.units()):
        raise SystemExit(f"{len(R)} of {len(P.units())} samples have their records: no table is written from an incomplete run")
    out = Path(__file__).parents[1] / "paper" / "tables" / ("trial" if a.trial else "")
    out.mkdir(exist_ok=True)
    for name, make in (("new_main", main_table), ("new_rivals", rivals_table), ("new_coverage", coverage_table), ("new_expectations", expectations_table), ("supp_new_bylaw", bylaw_table)):
        (out / f"{name}.tex").write_text(f"% Written by experiments/phase37_tables.py{' --trial: TRIAL SEEDS, NOT EVIDENCE' if a.trial else ''}\n" + make(R), encoding="utf-8")
        print(out / f"{name}.tex")
