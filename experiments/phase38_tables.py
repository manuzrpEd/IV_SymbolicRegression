"""The tables of the paper on Phase 38, from its records: paper/tables/second_*.tex and supp_second_*.tex. Written after the
run had ended and its expectations had been read; it uses the functions of `experiments/phase38.py` (imported, not changed)
and adds no estimate of its own: every figure is a count or a median over the records.

    python experiments/phase38_tables.py        # the records must be those of the design (791 or 792 complete samples)

  second_expectations   the fourteen expectations with their parts and outcomes (the text of `phase38.E1` ... `E14`, with
                        the names of the paper: `short`)
  second_main           by group and design: median function error of the procedure with the check, the procedure, the
                        spline, the GMM selection, three estimators on the moments alone and the translog with the control
                        function; median elasticity error of the first, the spline and the GMM selection
  second_verdicts       by group and design: formulas reported, within 0.2 and farther, the check, the fallback, and the
                        samples in which the procedure with the check is closer / farther than the spline and the procedure
  second_coverage       coverage of the 95% intervals at the median point: the bootstrap of the reported formula, the
                        spline's intervals where no formula is reported, the sample split
  supp_second_laws      the 72 laws, one table per number of regressors
  supp_second_rivals    median function and elasticity error of every estimator by group, condition holds / fails
  supp_second_byd       by group and number of regressors, where the condition holds
  supp_second_split     the sample split against the procedure on the whole sample and the spline on the half
  supp_second_points    coverage of the bootstrap of the reported formula at the median point, over the interior and at the
                        quartile points
  supp_second_lawci     the main ratios and shares with 95% intervals over laws (`phase38.law_interval`)
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase38 as P  # noqa: E402  (first: it sets the thread variables and configures the readers)

import json  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase37_tables as T37  # noqa: E402  (num, tex, table, code: the formats of the tables of the first evaluation)

num, table, code = T37.num, T37.table, T37.code
OUT = Path(__file__).parents[1] / "paper" / "tables"
GROUPS = (("A", "Listed laws"), ("B", "In the class, on no list"), ("C", "Outside the class"), ("N", "Near the class"))
CELL_NAMES = {"base": "Base", "noisy": "Noisy", "weak": "Weak first stage", "hfs2": "Heteroskedastic, mild", "hfs5": "Heteroskedastic, strong",
              "zdep": "Varying confounding", "inter": "Interacting shocks"}
WITHIN = P.P37.WITHIN


def tex(s: str) -> str:
    return T37.tex(s).replace(" x ", " $\\times$ ").replace("delta ", "$\\delta$ = ").replace("_", "\\_")


def rows_of(R, g: str, pooled: bool = True) -> list[tuple[str, list[dict]]]:
    """The blocks of a group: the designs where the condition holds, pooled and one by one, then those where it fails."""
    out = []
    for label, cells in (("Condition holds", P.HOLDS), ("Condition fails", P.FAILS)):
        v = P.sub(R, cells, g)
        if v and pooled:
            out.append((f"{label}, pooled", v))
        out += [(f"\\quad {CELL_NAMES[c]}", w) for c in cells if (w := P.sub(R, (c,), g))]
    return out


def grouped(R, row, ncol: int, pooled: bool = True) -> list[str]:
    out = []
    for i, (g, name) in enumerate(GROUPS):
        out += (["\\addlinespace"] if i else []) + [f"\\multicolumn{{{ncol}}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"] + [row(label, v) for label, v in rows_of(R, g, pooled)]
    return out


def share(k: int, n: int) -> str:
    return "--" if not n else f"{k} ({100 * k / n:.0f}\\%)"


def cov(k: int, n: int) -> str:
    return "--" if not n else f"{100 * k / n:.0f}\\% ({n})"


SHORT = (("procedure with the check closer than", "closer than"), (" of the procedure with the check", ""), ("that of the control-function spline", "the spline's"), ("the control-function spline", "the spline"),
         ("that of the procedure", "the procedure's"), ("hfs2:", "heteroskedastic, mild:"), ("hfs5:", "heteroskedastic, strong:"), ("zdep:", "varying confounding:"),
         ("inter:", "interacting shocks:"), ("weak:", "weak first stage:"), ("group A, reported:", "listed laws:"), ("group B, reported:", "laws on no list:"),
         ("no formula, all groups: the spline's intervals (u2) cover", "no formula reported: the spline's intervals with less smoothing cover"), ("fallback in", "GMM selection reported in"),
         ("reported: intervals that cover in >= 85%", "split, listed laws: intervals that cover in >= 85%"), ("procedure, sample split closer than the spline on half the sample", "split closer than the spline on its half"),
         ("procedure, average by BIC where reported closer than the procedure", "average by BIC closer than the selected formula"), ("the translog, control function", "the translog with the control function"),
         ("the Cobb-Douglas, control function", "the Cobb--Douglas with the control function"), ("closer > farther", "closer $>$ farther"))


def short(s: str) -> str:
    """The statement of a part as `phase38` words it, with the names of the paper and without the subject where it is the procedure with the check."""
    for a, b in SHORT:
        s = s.replace(a, b)
    return s


def expectations_table(R) -> str:
    body = []
    for f in P.EXPECTATIONS:
        parts = f(R)
        met = "--" if any(ok is None for _, ok in parts) else "met" if all(ok for _, ok in parts) else "not met"
        for i, (t, ok) in enumerate(parts):
            body.append(f"{f.__name__ if not i else ''} & {tex(short(t))} & {'--' if ok is None else 'yes' if ok else 'no'} & {met if not i else ''} \\\\")
    return table("second-expectations", "The fourteen expectations of the second evaluation, fixed before its samples were drawn. An expectation is met if all its parts are. Holds: the base, noisy and weak designs; fails: the other four. "
                 "Errors are function errors unless said, and errors and comparisons with no estimator named are of the procedure with the check: the formula if one is reported; otherwise the GMM selection if the check rejects at 5\\% and the GMM selection's own $J$ test does not reject at 25\\%; "
                 "otherwise the spline. E1 to E3: listed laws, laws on no list and laws outside the class where the condition holds; E7 and E8: where it fails; E10: laws near the class.",
                 "@{}lp{0.74\\textwidth}ll@{}", ["& Statement and result & Part & Outcome \\\\"], body, "\\footnotesize")


MAIN = (("F3", "\\makecell{With the\\\\check}"), ("F", "Procedure"), ("cf", "Spline"), ("P", "\\makecell{GMM\\\\selection}"), ("sieve", "Sieve"), ("kiv", "\\makecell{Kernel\\\\IV}"), ("rkhs", "\\makecell{RKHS\\\\minimax}"),
        ("tl", "\\makecell{Translog,\\\\control f.}"))
MAIN_E = (("F3", "\\makecell{With the\\\\check}"), ("cf", "Spline"), ("P", "\\makecell{GMM\\\\selection}"))


def main_table(R) -> str:
    def row(label, v):
        return f"{label} & {len(v)} & " + " & ".join(num(P.med(v, e)) for e, _ in MAIN) + " & " + " & ".join(num(P.med(v, e, "elast_rms")) for e, _ in MAIN_E) + " \\\\"
    n, m = len(MAIN), len(MAIN_E)
    head = [f"& & \\multicolumn{{{n}}}{{c}}{{Function error}} & \\multicolumn{{{m}}}{{c}}{{Elasticity error}} \\\\", f"\\cmidrule(lr){{3-{n + 2}}}\\cmidrule(lr){{{n + 3}-{n + m + 2}}}",
            "Design & Samples & " + " & ".join(x for _, x in MAIN) + " & " + " & ".join(x for _, x in MAIN_E) + " \\\\"]
    return table("second-main", "The second evaluation: median errors by group of laws and design, $n = 1{,}000$. Function error: $\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$; elasticity error: root mean square over the interior "
                 "observations and the regressors. With the check: the procedure with the rule of Table~\\ref{tab:second-expectations}; procedure: the formula if reported, otherwise the spline. Translog, control f.: the translog "
                 "regression with the control spline of the procedure. Heteroskedastic, mild and strong: the heteroskedastic first stage with $a = 0.2$ and $a = 0.5$; varying confounding: the strength of the confounding varies with "
                 "the instrument; interacting shocks: two first-stage shocks interact in the confounder ($d \\geq 2$).", "@{}lr" + "r" * (n + m) + "@{}", head, grouped(R, row, n + m + 2), "\\footnotesize")


def verdicts_table(R) -> str:
    def row(label, v):
        rep = [r for r in v if r["reported"]]
        within = sum(r["E"]["sel"]["error"] <= WITHIN for r in rep)
        a, b, _ = P.closer(v, "F3", "cf")
        c, d, _ = P.closer(v, "F3", "F")
        return (f"{label} & {len(v)} & {share(len(rep), len(v))} & {within} & {len(rep) - within} & {share(sum(r['sj_p'] < P.ALPHA_S for r in v), len(v))} & {share(sum(r['fallback'] for r in v), len(v))} & "
                f"{a} / {b} & {c} / {d} \\\\")
    head = ["& & \\multicolumn{3}{c}{Formula reported} & & & \\multicolumn{2}{c}{\\makecell{With the check:\\\\closer / farther than}} \\\\", "\\cmidrule(lr){3-5}\\cmidrule(lr){8-9}",
            "Design & Samples & All & \\makecell{Within\\\\0.2} & \\makecell{Farther\\\\than 0.2} & \\makecell{Check rejects\\\\at 5\\%} & \\makecell{GMM selection\\\\reported} & the spline & the procedure \\\\"]
    return table("second-verdicts", "The second evaluation: what is reported. Within 0.2: reported formulas with a function error of at most 0.2. GMM selection reported: no formula is reported, the check rejects and the GMM selection's own "
                 "$J$ test does not reject at 25\\%. Closer / farther: samples in which the procedure with the check is closer to the law than the spline, or than the procedure without the check, and farther; ties are left out.",
                 "@{}lrrrrrrrr@{}", head, grouped(R, row, 9), "\\footnotesize")


def coverage_table(R) -> str:
    def row(label, v):
        rep, no = [r for r in v if r["reported"]], [r for r in v if not r["reported"]]
        h = [r for r in v if r["H_reported"]]
        return f"{label} & {cov(*P.coverage(rep, 'B'))} & {cov(*P.coverage(rep, 'B', 'avg'))} & {cov(*P.coverage(no, 'S'))} & {cov(*P.coverage(no, P.SPLINE_CI))} & {cov(*P.coverage(h, 'H'))} \\\\"
    head = ["& \\multicolumn{2}{c}{\\makecell{Formula reported:\\\\bootstrap of the procedure}} & \\multicolumn{2}{c}{\\makecell{No formula reported:\\\\bootstrap of the spline}} & \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
            "Design & \\makecell{Median\\\\point} & \\makecell{Interior\\\\average} & \\makecell{Tuning of\\\\cross-validation} & \\makecell{Less\\\\smoothing} & \\makecell{Sample split,\\\\formula reported} \\\\"]
    return table("second-coverage", "The second evaluation: coverage of nominal 95\\% intervals for the law's elasticity, one interval per regressor, with the number of intervals in brackets. At the median point of the sample except in the "
                 "second column. Less smoothing: the number of spline columns per regressor raised by two steps of its grid in the bootstrap; this is the interval that the expectation E12 scores. Sample split: the split version of "
                 "the procedure, run in the base and noisy designs only.", "@{}lrrrrr@{}", head, grouped(R, row, 6), "\\footnotesize")


ALL = (("F3", "Procedure with the check"), ("F", "Procedure"), ("F_mdl", "\\quad with a penalty on the structure"), ("L", "\\quad without searches"), ("T", "\\quad templates only"), ("bma", "Average by BIC"),
       ("cf", "Control-function spline"), ("cf_u2", "\\quad with less smoothing"), ("x2", "Extended control function"), ("tl", "Translog, control function"), ("cd", "Cobb--Douglas, control function"), ("P", "GMM selection"),
       ("sieve", "Sieve"), ("pen", "Penalized sieve"), ("adaptive", "Adaptive sieve"), ("kiv", "Kernel IV"), ("rkhs", "RKHS minimax"), ("translog", "Translog 2SLS"), ("loglin", "Cobb--Douglas 2SLS"),
       ("naive", "Formula ignoring endogeneity"), ("oracle", "True form"))


def rivals_table(R) -> str:
    blocks = [(g, c, v) for g, _ in GROUPS for c in (P.HOLDS, P.FAILS) if (v := P.sub(R, c, g))]
    head = ["& " + " & ".join(f"\\multicolumn{{{sum(b[0] == g for b in blocks)}}}{{c}}{{{n}}}" for g, n in GROUPS) + " \\\\",
            "& " + " & ".join("Holds" if c == P.HOLDS else "Fails" for _, c, _ in blocks) + " \\\\"]
    body = []
    for i, (metric, name) in enumerate((("error", "Function error"), ("elast_rms", "Elasticity error"))):
        body += (["\\addlinespace"] if i else []) + [f"\\multicolumn{{{len(blocks) + 1}}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"]
        body += [f"{label} & " + " & ".join(num(P.med(v, e, metric)) if not (g in "CN" and e == "oracle") else "--" for g, _, v in blocks) + " \\\\" for e, label in ALL]
    return table("second-rivals", "The second evaluation: median errors of every estimator by group of laws, over the designs in which the control-function condition holds (three; two for laws near the class) and over those in which it "
                 "fails (four). True form: the form of the law with constants estimated as in the procedure; where the condition fails it was not computed.", "@{}l" + "r" * len(blocks) + "@{}", head, body, "\\footnotesize")


def byd_table(R) -> str:
    body = []
    for i, (g, name) in enumerate(GROUPS):
        body += (["\\addlinespace"] if i else []) + [f"\\multicolumn{{10}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"]
        for d in P.DS:
            v = P.sub(R, P.HOLDS, g, (d,))
            rep = [r for r in v if r["reported"]]
            a, b, _ = P.closer(v, "F3", "cf")
            body.append(f"$d = {d}$ & {len(v)} & {len(rep)} & {sum(r['E']['sel']['error'] <= WITHIN for r in rep)} & {num(P.med(v, 'F3'))} & {num(P.med(v, 'cf'))} & {num(P.med(v, 'F3', 'elast_rms'))} & "
                        f"{num(P.med(v, 'cf', 'elast_rms'))} & {a} / {b} & {cov(*P.coverage(rep, 'B'))} \\\\")
    head = ["& & \\multicolumn{2}{c}{Formula reported} & \\multicolumn{2}{c}{Function error} & \\multicolumn{2}{c}{Elasticity error} & & \\\\", "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
            "& Samples & All & \\makecell{Within\\\\0.2} & \\makecell{With the\\\\check} & Spline & \\makecell{With the\\\\check} & Spline & \\makecell{Closer / farther\\\\than the spline} & \\makecell{Coverage,\\\\bootstrap} \\\\"]
    return table("second-byd", "The second evaluation by number of regressors, over the designs in which the control-function condition holds. Errors are medians. Coverage: of the bootstrap of the reported formula at the median point, with "
                 "the number of intervals in brackets.", "@{}lrrrrrrrrr@{}", head, body, "\\footnotesize")


def split_table(R) -> str:
    body = []
    for i, (g, name) in enumerate(GROUPS):
        body += (["\\addlinespace"] if i else []) + [f"\\multicolumn{{12}}{{@{{}}l}}{{\\emph{{{name}}}}} \\\\"]
        for label, cells in (("Base and noisy", P.SPLIT_CELLS), ("\\quad Base", ("base",)), ("\\quad Noisy", ("noisy",))):
            v = [r for r in P.sub(R, cells, g) if r.get("H_reported") is not None]
            rep, repF = [r for r in v if r["H_reported"]], [r for r in v if r["reported"]]
            a, b, _ = P.closer(v, "H", "cf_half")
            c, d, _ = P.closer(v, "H", "F")
            body.append(f"{label} & {len(v)} & {len(rep)} & {sum((r['E']['H'].get('error') or P.INF) <= WITHIN for r in rep)} & {num(P.med(v, 'H'))} & {num(P.med(v, 'cf_half'))} & {num(P.med(v, 'F'))} & {num(P.med(v, 'cf'))} & "
                        f"{a} / {b} & {c} / {d} & {cov(*P.coverage(rep, 'H'))} & {cov(*P.coverage(repF, 'B'))} \\\\")
    head = ["& & \\multicolumn{2}{c}{\\makecell{Split: formula\\\\reported}} & \\multicolumn{4}{c}{Median function error} & \\multicolumn{2}{c}{\\makecell{Split: closer /\\\\farther than}} & \\multicolumn{2}{c}{Coverage} \\\\",
            "\\cmidrule(lr){3-4}\\cmidrule(lr){5-8}\\cmidrule(lr){9-10}\\cmidrule(lr){11-12}",
            "Design & Samples & All & \\makecell{Within\\\\0.2} & Split & \\makecell{Spline,\\\\half} & Procedure & \\makecell{Spline,\\\\whole} & \\makecell{spline,\\\\half} & procedure & Split & Procedure \\\\"]
    return table("second-split", "The split version of the procedure in the second evaluation. Split: the candidates come from one half of the sample, and the estimation, the selection, the two tests and the bootstrap use the other half; "
                 "it reports its formula or the spline of that half. Spline, half: the control-function spline on the half that the split estimates on. Procedure and spline, whole: on the whole sample. Coverage: of the bootstrap at "
                 "the median point where a formula is reported, with the number of intervals in brackets.", "@{}lrrrrrrrrrrr@{}", head, body, "\\footnotesize")


def points_table(R) -> str:
    def row(label, v):
        rep = [r for r in v if r["reported"]]
        qs = [[x for r in rep if r.get("hit_Q") and k in r["hit_Q"] for x in r["hit_Q"][k]] for k in ("q25", "q75")]
        return f"{label} & {cov(*P.coverage(rep, 'B'))} & {cov(*P.coverage(rep, 'B', 'avg'))} & " + " & ".join(cov(sum(h), len(h)) for h in qs) + " \\\\"
    return table("second-points", "The second evaluation: coverage of the bootstrap of the reported formula at other points. Interior average: the average elasticity over the interior observations. 25th and 75th percentiles: the points "
                 "whose coordinates are those percentiles of the regressors. Number of intervals in brackets.", "@{}lrrrr@{}",
                 ["Design & \\makecell{Median\\\\point} & \\makecell{Interior\\\\average} & \\makecell{25th\\\\percentiles} & \\makecell{75th\\\\percentiles} \\\\"], grouped(R, row, 5), "\\footnotesize")


def lawci_table(R) -> str:
    def ratio(a, b, metric="error"):
        return lambda v: P.med(v, a, metric) / P.med(v, b, metric)

    def closer_share(a, b):
        def f(v):
            k, _, n = P.closer(v, a, b)
            return k / n if n else float("nan")
        return f

    def within(v):
        rep = [r for r in v if r["reported"]]
        return sum(r["E"]["sel"]["error"] <= WITHIN for r in rep) / len(rep) if rep else float("nan")

    def far(v):
        return sum(r["reported"] and r["E"]["sel"]["error"] > WITHIN for r in v) / len(v) if v else float("nan")

    def cover(which, reported=True):
        def f(v):
            k, n = P.coverage([r for r in v if bool(r["reported"]) == reported], which)
            return k / n if n else float("nan")
        return f

    def reported(v):
        return sum(r["reported"] for r in v) / len(v) if v else float("nan")

    def rejects(v):
        return sum(r["sj_p"] < P.ALPHA_S for r in v) / len(v) if v else float("nan")

    near = lambda delta: [r for r in P.sub(R, ("base", "noisy"), "N") if abs(r.get("delta", -1) - delta) < 1e-9]  # noqa: E731
    items = [("E1", "Listed laws, holds: ratio of the median error to the spline's", P.sub(R, P.HOLDS, "A"), ratio("F3", "cf"), "$\\leq$ 0.75"),
             ("", "\\quad the same for the elasticities", P.sub(R, P.HOLDS, "A"), ratio("F3", "cf", "elast_rms"), "$\\leq$ 0.70"),
             ("", "\\quad share of samples closer than the spline", P.sub(R, P.HOLDS, "A"), closer_share("F3", "cf"), "$\\geq$ 0.60"),
             ("E2", "Laws on no list, holds: ratio of the median error to the spline's", P.sub(R, P.HOLDS, "B"), ratio("F3", "cf"), "$\\leq$ 0.85"),
             ("", "\\quad the same for the elasticities", P.sub(R, P.HOLDS, "B"), ratio("F3", "cf", "elast_rms"), "$\\leq$ 0.70"),
             ("", "\\quad share of samples closer than the spline", P.sub(R, P.HOLDS, "B"), closer_share("F3", "cf"), "$\\geq$ 0.45"),
             ("E3", "Outside the class, holds: share of samples with a formula reported", P.sub(R, P.HOLDS, "C"), reported, "$\\leq$ 0.15")]
    items += [("E4" if not i else "", f"Reported formulas within 0.2, {CELL_NAMES[c].lower()}", P.sub(R, (c,)), within, f"$\\geq$ {P.WITHIN_SHARE[c]:.2f}") for i, c in enumerate(P.HOLDS)]
    items += [("E5" if not i else "", f"The check rejects, {CELL_NAMES[c].lower()}", P.sub(R, (c,)), rejects, "$\\leq$ 0.10") for i, c in enumerate(P.HOLDS)]
    items += [("E6", "The check rejects, heteroskedastic, strong", P.sub(R, ("hfs5",)), rejects, "$\\geq$ 0.70"),
              ("E7", "In the class, fails: ratio of the median error to the procedure's", P.sub(R, P.FAILS, "AB"), ratio("F3", "F"), "$\\leq$ 0.85"),
              ("E8", "Outside the class, fails: ratio of the median error to the spline's", P.sub(R, P.FAILS, "C"), ratio("F3", "cf"), "$\\leq$ 1.10")]
    items += [("E9" if not i else "", f"A formula farther than 0.2 reported, {CELL_NAMES[c].lower()}", P.sub(R, (c,)), far, "$\\leq$ 0.10") for i, c in enumerate(P.FAILS)]
    items += [("E10" if not i else "", f"Near the class, $\\delta = {dl:g}$: a formula farther than 0.2 reported", near(dl), far, "$\\leq$ 0.15") for i, dl in enumerate((0.10, 0.25))]
    items += [("E11", "Coverage of the bootstrap, listed laws, holds", P.sub(R, P.HOLDS, "A"), cover("B"), "$\\geq$ 0.88"),
              ("", "Coverage of the bootstrap, laws on no list, holds", P.sub(R, P.HOLDS, "B"), cover("B"), "$\\geq$ 0.78"),
              ("E12", "Coverage of the spline with less smoothing, no formula reported, holds", P.sub(R, P.HOLDS), cover(P.SPLINE_CI, False), "$\\geq$ 0.85"),
              ("E13", "Coverage of the split, listed laws, base and noisy", [r for r in P.sub(R, P.SPLIT_CELLS, "A") if r["H_reported"]], lambda v: (lambda k, n: k / n if n else float("nan"))(*P.coverage(v, "H")), "$\\geq$ 0.85"),
              ("", "\\quad share of samples in which the split is closer than the spline on the half", P.sub(R, P.SPLIT_CELLS, "A"), closer_share("H", "cf_half"), "$\\geq$ 0.55")]
    body = []
    for e, text, v, stat, thr in items:
        lo, hi = P.law_interval(v, stat)
        body.append(f"{e} & {text} & {thr} & {stat(v):.2f} & {lo:.2f} to {hi:.2f} \\\\")
    return table("second-lawci", f"The second evaluation: the main figures of the expectations with 95\\% intervals over laws. The laws are drawn with replacement, all the samples of a law together (" + f"{P.BOOT:,}".replace(",", "{,}")
                 + " draws); the interval is the percentile interval of the statistic. Computed after the results had been read. Shares and coverages are fractions; the ratios are of medians of the procedure with the check.",
                 "@{}lp{0.52\\textwidth}lrr@{}", ["& Statistic & Threshold & Value & Interval over laws \\\\"], body, "\\footnotesize")


def laws_table() -> str:
    """One table per number of regressors (the 72 laws do not fit on a page)."""
    q = json.loads((P.OUT_DIR / "laws.json").read_text(encoding="utf-8"))
    out, n = [], 0
    for k, (d, laws) in enumerate(q["laws"].items()):
        body = []
        for l in laws:
            n += 1
            g = l["group"]
            origin = (l["form"].replace("template:", "template, ").replace("_", "\\_") if g == "A" else "random formula" if g == "B" else l["family"] if g == "C"
                      else f"\\code{{{l['base']}}} plus a wave, $\\delta = {l['delta']:g}$")
            body.append(f"\\code{{{l['name']}}} & {origin} & {code(l['expr'])} \\\\")
        caption = ("The 72 laws of the second evaluation, as code: the 24 with one regressor (Tables~\\ref{tab:second-laws-2} and~\\ref{tab:second-laws-3} have those with two and three). a: listed, with the library form or the "
                   "template from which the law was drawn; b: random formulas on no list; c: outside the class, with the kind of irregularity; n: near the class, a listed law plus a wave in the first regressor whose root mean "
                   "square is $\\delta$ times the standard deviation of the law. Constants are rounded to three decimals for display." if not k else
                   f"The laws of the second evaluation with {'two' if d == '2' else 'three'} regressors. Notes as in Table~\\ref{{tab:second-laws}}.")
        out.append(table("second-laws" + ("" if not k else f"-{d}"), caption, "@{}ll>{\\raggedright\\arraybackslash}p{11cm}@{}", ["Name & Origin & Law \\\\"], body, "\\scriptsize"))
    assert n == 72, n
    return "\n".join(out)


if __name__ == "__main__":
    R, n = P.load(False), len(P.units())
    if len(R) < n - 1:
        raise SystemExit(f"{len(R)} of {n} samples have their records: no table is written from an incomplete run")
    head = f"% Written by experiments/phase38_tables.py from {len(R)} of the {n} samples\n"
    for name, make in (("second_expectations", expectations_table), ("second_main", main_table), ("second_verdicts", verdicts_table), ("second_coverage", coverage_table), ("supp_second_rivals", rivals_table),
                       ("supp_second_byd", byd_table), ("supp_second_split", split_table), ("supp_second_points", points_table), ("supp_second_lawci", lawci_table)):
        (OUT / f"{name}.tex").write_text(head + make(R), encoding="utf-8")
        print(OUT / f"{name}.tex")
    (OUT / "supp_second_laws.tex").write_text("% Written by experiments/phase38_tables.py\n" + laws_table(), encoding="utf-8")
    print(OUT / "supp_second_laws.tex")
