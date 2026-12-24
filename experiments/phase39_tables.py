"""The tables of the paper on Phase 39, from its records: paper/tables/engel_*.tex and supp_engel_*.tex. Written after the run
had ended and its expectations had been read; it uses the functions of `experiments/phase39.py` (imported, not changed).
Every figure is read from the records, with one exception: whether two formulas have the same form (A3) is not saved in the
records, so it is computed again here by `phase39.same_form`, as `phase39.py --part analysis` does; the counts are checked
against the outcome of `phase39.A3`.

    python experiments/phase39_tables.py        # the records must be those of the design (36 units)

  engel_expectations    the seven expectations with their results and outcomes
  engel_main            the food share on the three samples: the selected formula, the tests, the check, the elasticity at the
                        median with its intervals, the spline, the GMM selection, and the textbook forms
  supp_engel_units      the other eleven shares and the seven children groups: formula, tests, check, verdict
  supp_engel_elast      the elasticity at the median of every unit: formula, intervals, spline, GMM selection, reported
  supp_engel_textbook   Working-Leser and the quadratic in logs on every unit: the two tests, the BIC against the selected
                        formula; how many of the five candidates with the smallest BIC pass; the columns of the first step
  supp_engel_quartiles  the share and the elasticity of the reported estimate at the quartiles of expenditure
  supp_engel_halves     the fifteen splits: the formula of each half, whether it has the form of the whole sample, its
                        elasticity and the Anderson-Rubin test on the other half
  supp_engel_split      the fifteen splits: the sample-split procedure in both directions

It also prints the figures that the text of the paper quotes by hand (`--facts`).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase39 as P  # noqa: E402  (first: through phase38 and phase26 it sets the thread variables)

import re  # noqa: E402
from pathlib import Path  # noqa: E402

import sympy as sp  # noqa: E402

import phase37_tables as T37  # noqa: E402  (table: the format of the tables of the paper)

table = T37.table
OUT = Path(__file__).parents[1] / "paper" / "tables"
I = P.I_ELAST
TALL = "\\footnotesize\\renewcommand{\\arraystretch}{1.35}"  # rows with fractions
NQ = P.NQ
SAMPLE = {"E95": "UK 1995", "BDP": "UK 1980--82", "SHIW": "Italy 2010"}
SHARE = {"food": "food", "catering": "catering", "alcohol": "alcohol", "fuel": "fuel", "motor": "motoring", "fares": "fares", "leisure": "leisure",
         "wfood": "food", "wfuel": "fuel", "wcloth": "clothing", "walc": "alcohol", "wtrans": "transport", "wother": "other", "w": "food"}
ROWS = {"all": "all", "kids0": "no children", "kids1": "children", "nk1": "one child", "nk2": "two children", "nokids": "no children", "onekid": "one child",
        "morekids": "more than one"}
VERDICT = {"formula": "formula", "spline": "spline", "moments": "GMM selection"}
X = sp.Symbol("x")


def formula(expr: str) -> str:
    """A formula as mathematics in x, its constants at three significant digits."""
    e = sp.sympify(expr)
    e = e.xreplace({a: sp.Float(a, 3) for a in e.atoms(sp.Float)}).xreplace({sp.Symbol("x0"): X})
    s = sp.latex(e, mul_symbol=None, ln_notation=False).replace("\\log{\\left(", "\\log{(").replace(" \\right)}", ")}").replace("\\left(", "(").replace("\\right)", ")")
    return "$" + re.sub(r"(\d) \{(\d)", r"\1 \\cdot {\2", s) + "$"


def f3(v, k: int = 3) -> str:
    return "--" if v is None else f"{v:.{k}f}".replace("-", "$-$")


def nn(n: int) -> str:
    return f"{n:,}".replace(",", "{,}")


def pv(v) -> str:
    return "--" if v is None else "$<$0.001" if v < 0.0005 else f"{v:.3f}"


def iv(lo, hi, k: int = 2) -> str:
    return "--" if lo is None or hi is None else f"[{f3(lo, k)}, {f3(hi, k)}]"


def est_iv(q: dict, i: int = I, k: int = 2) -> str:
    return f3(q["est"][i], k) + (" " + iv(q["lo"][i], q["hi"][i], k) if q.get("lo") else "")


def name(r: dict) -> str:
    return f"{SAMPLE[r['sample']]} & {SHARE[r['share']]} & {ROWS[r['unit']]}"


def full_units(R: dict, roles: tuple) -> list[dict]:
    return [R[P.key(u)] for u in P.units(False) if u["kind"] == "full" and u["role"] in roles]


def split_records(R: dict) -> list[dict]:
    return sorted((R[P.key(u)] for u in P.units(False) if u["kind"] == "split"), key=lambda r: (list(SAMPLE).index(r["sample"]), r["unit"]))


_FORMS: dict = {}


def forms(R: dict) -> dict:
    """{(sample, split, half): (each form reproduces the other, at least one does)} against the formula of the whole sample."""
    if not _FORMS:
        F = P.food_units(R, P.DESIGN)
        for sp_ in split_records(R):
            r = F[sp_["sample"]]
            for h in "ab":
                _FORMS[(sp_["sample"], sp_["unit"], h)] = P.same_form(r["selected"], sp_["halves"][h]["selected"], r["x_range"])
    return _FORMS


def expectations_table(R: dict) -> str:
    D = P.DESIGN
    F, S = P.food_units(R, D), P.split_units(R, D)
    ok = {f.__name__: f(R, D)[1] for f in P.EXPECTATIONS}
    fm = forms(R)
    same = {s: (sum(fm[(s, sp_["unit"], h)][0] for sp_ in S[s] for h in "ab"), sum(fm[(s, sp_["unit"], h)][1] for sp_ in S[s] for h in "ab")) for s in F}
    assert (sum(2 * k >= 10 for k, _ in same.values()) >= 2) == ok["A3"]
    ar = [sp_["ar"][h]["rejected"] for s in F for sp_ in S[s] for h in "ab"]
    k6 = n6 = 0
    for s, r in F.items():
        for sp_ in S[s]:
            for h in sp_["H"].values():
                eh, lo, hi = P.h_interval(h)
                n6 += 1
                k6 += abs(r["reported"]["est"][I] - eh) < (hi - lo) / 2
    others = [R[(s, o, "all")] for s, (_, os_, _) in D.items() for o in os_]
    per = lambda g: "; ".join(f"{SAMPLE[s]}: {g(s, r)}" for s, r in F.items())  # noqa: E731
    rows = [
        ("A1", f"Food: a formula is reported on at least 2 of the 3 samples. Reported on {sum(r['verdict'] == 'formula' for r in F.values())}."),
        ("A2", "Food, where a formula is reported: it decreases over the interior of the sample and its elasticity at the median is between 0 and 1. "
               + per(lambda s, r: ("decreasing" if r["decreasing"]["formula"] else "not decreasing") + f", {r['formula']['est'][I]:.2f}") + "."),
        ("A3", "Food: on at least 2 of the 3 samples, the procedure on a half selects the form selected on the whole sample in at least 5 of the 10 halves. "
               + per(lambda s, r: f"{same[s][0]} of 10") + f". (One form reproducing the other is enough: {', '.join(str(same[s][1]) for s in F)}.)"),
        ("A4", f"Food: the estimate reported on a half is not rejected at 5\\% by the Anderson--Rubin test on the other half in at least 80\\% of the 30 halves. Not rejected in {sum(not x for x in ar)} of {len(ar)}."),
        ("A5", "Food, where a formula is reported: the bootstrap interval of the elasticity at the median is shorter than the interval of the spline with less smoothing, and the two overlap. "
               + per(lambda s, r: f"{iv(r['boot']['lo'][I], r['boot']['hi'][I])} and {iv(r['u2']['lo'][I], r['u2']['hi'][I])}") + "."),
        ("A6", f"Food: the elasticity at the median reported on the whole sample is within half the length of the interval of the sample split, in at least 80\\% of its 30 fits. Within in {k6} of {n6}."),
        ("A7", f"The other eleven shares of the two British samples: a formula is reported for at least 6. Reported for {sum(r['verdict'] == 'formula' for r in others)}."),
    ]
    assert ok["A4"] == (sum(not x for x in ar) >= 0.8 * len(ar)) and ok["A6"] == (k6 >= 0.8 * n6)
    body = [f"{a} & {t} & {'met' if ok[a] else 'not met'} \\\\" for a, t in rows]
    return table("engel-expectations", "The seven expectations of the application to Engel curves, fixed before any model was fitted on the three samples. The median is the household with the median "
                 "total expenditure of its sample. Interior: between the 5th and 95th percentiles of expenditure. Same form: each of the two forms, with its constants fitted again, reproduces the other formula.",
                 "@{}lp{0.80\\textwidth}l@{}", ["& Statement and result & Outcome \\\\"], body, "\\footnotesize")


def main_table(R: dict) -> str:
    F = P.food_units(R, P.DESIGN)
    top, bot = [], []
    for s, r in F.items():
        q, wl, qd = r["selected"], r["textbook"]["working_leser"], r["textbook"]["quadratic_log"]
        top.append(f"{SAMPLE[s]} & {nn(r['n'])} & {r['first_stage_F']:.0f} & {formula(q['expr'])} & {pv(q['lof_p'])} & {pv(q['J_p'])} & {pv(r['check']['p'])} & "
                   f"{pv(wl['lof_p'])} & {pv(wl['J_p'])} & {f3(wl['bic'] - q['bic'], 1)} & {pv(qd['lof_p'])} & {pv(qd['J_p'])} & {f3(qd['bic'] - q['bic'], 1)} \\\\")
        b, u = r["boot"], r["u2"]
        bot.append(f"{SAMPLE[s]} & {f3(r['formula']['est'][I], 2)} & {iv(b['lo'][I], b['hi'][I])} & {b['hi'][I] - b['lo'][I]:.2f} & {f3(u['est'][I], 2)} & {iv(u['lo'][I], u['hi'][I])} & {u['hi'][I] - u['lo'][I]:.2f} & "
                   f"{f3(r['spline']['est'][I], 2)} & {f3(r['moments']['est'][I], 2)} & & & & \\\\")
    head = ["& & & & \\multicolumn{3}{c}{Selected formula, $p$} & \\multicolumn{3}{c}{Working--Leser} & \\multicolumn{3}{c}{Quadratic in logs} \\\\", "\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(lr){11-13}",
            "Sample & $n$ & $F$ & Selected formula & fit & $J$ & check & fit & $J$ & BIC & fit & $J$ & BIC \\\\"]
    mid = ["\\midrule", "& \\multicolumn{3}{c}{Formula} & \\multicolumn{3}{c}{Spline, less smoothing} & First & GMM & & & & \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
           "Elasticity at the median & estimate & interval & length & estimate & interval & length & step & selection & & & & \\\\", "\\midrule"]
    return table("engel-main", "The food share on the three samples, all households. The formula gives the share as a function of $x$, total expenditure divided by its median over the sample. $F$: first-stage statistic of the instrument. "
                 "Fit and $J$: $p$-values of the lack-of-fit test and of the $J$ test; check: $p$-value of the check of the control-function condition. A formula is reported on the three samples. Working--Leser, $a + b\\log x$, and the quadratic in $\\log x$ "
                 "are estimated like any candidate; BIC: their BIC minus that of the selected formula. The lack-of-fit test of a form that the first step nests has no degrees of freedom, and its $p$-value is then given as 1. Lower part: the expenditure elasticity at $x = 1$ by the formula, "
                 "with its bootstrap interval; by the spline with less smoothing, with its interval; by the first step; and by the GMM selection. Intervals at 95\\%; the lengths are computed from the endpoints before rounding.",
                 "@{}lrrlrrrrrrrrr@{}", head, top + mid + bot, TALL)


def units_table(R: dict) -> str:
    body = []
    for label, roles in (("Other shares, all households", ("other",)), ("Food share by children", ("children",))):
        body += (["\\addlinespace"] if body else []) + [f"\\multicolumn{{12}}{{@{{}}l}}{{\\emph{{{label}}}}} \\\\"]
        for r in full_units(R, roles):
            q = r["selected"]
            body.append(f"{name(r)} & {nn(r['n'])} & {r['first_stage_F']:.0f} & {100 * r['zeros'] / r['n']:.0f} & {formula(q['expr'])} & {pv(q['lof_p'])} & {pv(q['J_p'])} & {pv(r['check']['p'])} & {pv(r['P']['J_p'])} & {VERDICT[r['verdict']]} \\\\")
    return table("engel-units", "The other shares and the food share by children: the selected formula, the two tests, the check and what is reported. $x$: total expenditure divided by its median over the whole sample. $F$: first-stage statistic. "
                 "Zeros: households with a zero share, in per cent. Fit, $J$: $p$-values of the two tests of the formula; check: of the check of the control-function condition; GMM: of the $J$ test of the GMM selection. "
                 "The formula is reported if neither test rejects it at 5\\%; otherwise the GMM selection if the check rejects at 5\\% and its own $J$ test does not reject at 25\\%; otherwise the spline.",
                 "@{}lllrrrlrrrrl@{}", ["Sample & Share & Households & $n$ & $F$ & Zeros & Selected formula & Fit & $J$ & Check & GMM & Reported \\\\"], body, TALL)


def elast_table(R: dict) -> str:
    body = []
    for r in full_units(R, ("primary", "other", "children")):
        b, u = r["boot"], r["u2"]
        body.append(f"{name(r)} & {est_iv(r['formula'])} & {iv(b['lo'][I], b['hi'][I])} & {f3(r['spline']['est'][I], 2)} & {est_iv(u)} & {f3(r['moments']['est'][I], 2)} & {VERDICT[r['verdict']]} & {est_iv(r['reported'])} \\\\")
    return table("engel-elast", "The expenditure elasticity at the median household of the whole sample ($x = 1$), every unit. Formula: the selected formula with its delta-method interval, and its bootstrap interval, which repeats the selection among five forms. "
                 "First step: the control-function spline. Less smoothing: the spline with two more steps of its grid, with its interval. GMM: the GMM selection. Reported: the formula with the bootstrap interval or the spline with the interval of the spline with less smoothing, by the verdict. "
                 "A delta-method interval of length zero is at a formula whose elasticity at $x = 1$ does not depend on its constants.",
                 "@{}lllllrlrll@{}", ["Sample & Share & Households & Formula, delta method & Bootstrap & First step & Less smoothing & GMM & Verdict & Reported \\\\"], body, "\\footnotesize")


def textbook_table(R: dict) -> str:
    body = []
    for r in full_units(R, ("primary", "other", "children")):
        q, tb = r["selected"], r["textbook"]
        cell = lambda t: f"{pv(t['lof_p'])} & {pv(t['J_p'])} & {'yes' if t['passes'] else 'no'} & {f3(t['bic'] - q['bic'], 1)}"  # noqa: E731
        body.append(f"{name(r)} & {r['cf_info']['J']} & {cell(tb['working_leser'])} & {cell(tb['quadratic_log'])} & {sum(t['passes'] for t in r['top'])} of {len(r['top'])} \\\\")
    head = ["& & & & \\multicolumn{4}{c}{Working--Leser} & \\multicolumn{4}{c}{Quadratic in logs} & \\\\", "\\cmidrule(lr){5-8}\\cmidrule(lr){9-12}",
            "Sample & Share & Households & Columns & fit & $J$ & passes & BIC & fit & $J$ & passes & BIC & Five best \\\\"]
    return table("engel-textbook", "The two textbook forms on every unit, estimated like any candidate: $p$-values of the lack-of-fit test and of the $J$ test, whether neither rejects at 5\\%, and the BIC minus that of the selected formula. "
                 "Columns: the number of columns in $\\log x$ of the first-step spline chosen by cross-validation; with one column the first step is the Working--Leser form itself, the lack-of-fit test of that form and of the quadratic has no degrees of freedom, and its $p$-value is given as 1. "
                 "Five best: how many of the five candidates with the smallest BIC pass both tests; several of the five can be the same form proposed by different sources.",
                 "@{}lllrrrlrrrlrl@{}", head, body, "\\footnotesize")


def quartiles_table(R: dict) -> str:
    body = []
    for r in full_units(R, ("primary", "other", "children")):
        q = r["reported"]
        body.append(f"{name(r)} & {VERDICT[r['verdict']]} & " + " & ".join(est_iv(q, j, 3) for j in range(NQ)) + " & " + " & ".join(est_iv(q, j, 2) for j in range(2 * NQ, 3 * NQ)) + " \\\\")
    head = ["& & & & \\multicolumn{3}{c}{Share} & \\multicolumn{3}{c}{Expenditure elasticity} \\\\", "\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}", "Sample & Share & Households & Reported & 25\\% & 50\\% & 75\\% & 25\\% & 50\\% & 75\\% \\\\"]
    return table("engel-quartiles", "The share and the expenditure elasticity of the reported estimate at the quartiles of total expenditure of the whole sample, with 95\\% intervals: the bootstrap interval of the formula, or the interval of the spline with less smoothing.",
                 "@{}llllllllll@{}", head, body, "\\footnotesize")


def halves_table(R: dict) -> str:
    fm, body, last = forms(R), [], None
    for sp_ in split_records(R):
        if last not in (None, sp_["sample"]):
            body.append("\\addlinespace")
        last = sp_["sample"]
        for h in "ab":
            v, ar = sp_["halves"][h], sp_["ar"][h]
            both, one = fm[(sp_["sample"], sp_["unit"], h)]
            body.append(f"{SAMPLE[sp_['sample']]} & {sp_['unit'][-1]}{h} & {nn(v['n'])} & {v['first_stage_F']:.0f} & {formula(v['selected']['expr'])} & {'yes' if both else 'one way' if one else 'no'} & {VERDICT[v['verdict']]} & "
                        f"{f3(v['reported']['est'][I], 2)} & {ar['stat']:.1f} & {ar['critical']:.1f}{'*' if ar['rejected'] else ''} \\\\")
    return table("engel-halves", "The food share on five random splits of each sample in two halves, a and b: the procedure on each half, with its own first step, library ranking and searches. $F$: first-stage statistic. "
                 "Same form: whether the formula of the half and the formula of the whole sample have the same form (each, with its constants fitted again, reproduces the other); one way: only one of the two reproduces the other. "
                 "Elasticity: at the median household of the whole sample. AR: the Anderson--Rubin statistic of the estimate reported on the half, computed on the other half, and its 5\\% critical value; an asterisk marks a rejection. "
                 "The halves of the Italian sample are halves of the 83 groups of its instrument.",
                 "@{}llrrlllrrr@{}", ["Sample & Half & $n$ & $F$ & Selected formula & Same form & Reported & Elasticity & AR & Critical \\\\"], body, TALL)


def split_table(R: dict) -> str:
    body, last = [], None
    for sp_ in split_records(R):
        if last not in (None, sp_["sample"]):
            body.append("\\addlinespace")
        last = sp_["sample"]
        for d in ("ab", "ba"):
            h = sp_["H"][d]
            e, lo, hi = P.h_interval(h)
            q = h["selected"]
            body.append(f"{SAMPLE[sp_['sample']]} & {sp_['unit'][-1]} & {d[0]} & {d[1]} & {formula(q['expr'])} & {pv(q['lof_p'])} & {pv(q['J_p'])} & {VERDICT[h['verdict']]} & {f3(e, 2)} & {iv(lo, hi)} \\\\")
    return table("engel-split", "The sample split on the same fifteen splits, in both directions: the candidates are those of the procedure on one half, and the first step, the estimation, the selection, the two tests and the intervals use the other half only. "
                 "Fit, $J$: $p$-values of the two tests. Elasticity: at the median household of the whole sample, with the bootstrap interval of the formula.",
                 "@{}lllllrrlrl@{}", ["Sample & Split & Candidates & Estimation & Selected formula & Fit & $J$ & Reported & Elasticity & Interval \\\\"], body, TALL)


def facts(R: dict) -> None:
    """The figures that the text quotes by hand."""
    F, S = P.food_units(R, P.DESIGN), P.split_units(R, P.DESIGN)
    for s, r in F.items():
        b, u, q, tb = r["boot"], r["u2"], r["selected"], r["textbook"]
        lb, lu = b["hi"][I] - b["lo"][I], u["hi"][I] - u["lo"][I]
        hs = [sp_["halves"][h]["reported"]["est"][I] for sp_ in S[s] for h in "ab"]
        Hs = [sp_["H"][d]["reported"]["est"][I] for sp_ in S[s] for d in ("ab", "ba")]
        print(f"{s}: n {r['n']}, F {r['first_stage_F']:.1f}, clusters {r['clusters']}, candidates {r['n_candidates']}, first-step columns {r['cf_info']['J']}, source {q['sources']}, constants {q['p']}; "
              f"elasticity {r['formula']['est'][I]:.3f}, bootstrap length {lb:.3f}, spline length {lu:.3f}, ratio {lb / lu:.2f}; BIC of Working-Leser minus selected {tb['working_leser']['bic'] - q['bic']:.1f}, "
              f"quadratic {tb['quadratic_log']['bic'] - q['bic']:.1f}; halves {min(hs):.3f} to {max(hs):.3f}; split {min(Hs):.3f} to {max(Hs):.3f}; "
              f"verdicts of the halves {sorted({sp_['halves'][h]['verdict'] for sp_ in S[s] for h in 'ab'})}, of the split {sorted({sp_['H'][d]['verdict'] for sp_ in S[s] for d in ('ab', 'ba')})}; "
              f"share at the quartiles {[round(v, 3) for v in r['reported']['est'][:NQ]]}, elasticity {[round(v, 3) for v in r['reported']['est'][2 * NQ:]]}; x at the quartiles {[round(v, 3) for v in r['points']]}; unit of x {r['scale']:.1f}")
    for r in full_units(R, ("other", "children")):
        b, u = r["boot"], r["u2"]
        print(f"{r['sample']} {r['share']} {r['unit']}: {r['verdict']}, n {r['n']}, F {r['first_stage_F']:.1f}, zeros {r['zeros']} ({100 * r['zeros'] / r['n']:.0f}%), bootstrap length {b['hi'][I] - b['lo'][I]:.3f}, spline length {u['hi'][I] - u['lo'][I]:.3f}")
    secs = [r["secs"] for r in R.values()]
    print(f"units {len(R)}, sum of the times {sum(secs) / 3600:.2f} h")


if __name__ == "__main__":
    R, n = P.read_records(False), len(P.units(False))
    if len(R) != n:
        raise SystemExit(f"{len(R)} of {n} units have their records: no table is written from an incomplete run")
    if "--facts" in sys.argv:
        facts(R)
        raise SystemExit(0)
    head = f"% Written by experiments/phase39_tables.py from {len(R)} of the {n} units\n"
    for fname, make in (("engel_expectations", expectations_table), ("engel_main", main_table), ("supp_engel_units", units_table), ("supp_engel_elast", elast_table), ("supp_engel_textbook", textbook_table),
                        ("supp_engel_quartiles", quartiles_table), ("supp_engel_halves", halves_table), ("supp_engel_split", split_table)):
        (OUT / f"{fname}.tex").write_text(head + make(R), encoding="utf-8")
        print(OUT / f"{fname}.tex")
