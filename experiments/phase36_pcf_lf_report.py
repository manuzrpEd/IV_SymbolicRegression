"""Phase 36 (pcf), EXPLORATORY: the report of `phase36_pcf_lf.py`. On USED samples; nothing here is evidence.

    python experiments/phase36_pcf_lf.py --part report      # -> phase36/pcf/lf.md

Joins `phase36/pcf/lf.jsonl` (the lack-of-fit statistics of a formula against the first step) with the samples of
`phase36_pcf_report.load` (errors, distances, J at the control-function constants, LM2). A verdict decides whether the
formula that the parametric control-function arm selects is reported; where it is not, the estimate reported is the
extended control function x2 if LM2 rejects at 1e-4 and the spline otherwise (the fallback of the paper's rule R3), or
the spline always.

Verdicts (all on the form PCF selects):
  Vp(tau)        J not rejected at 5% against chi2(K), and within tau of the spline
  VL(test, a)    J not rejected at 5%, and the lack-of-fit test (LF, LFr or F) not rejected at a
  VL-J(test, a)  the lack-of-fit test alone
  and / or tau   VL with "and" / "or" within tau of the spline (J required in both)
Every rule is listed. The constants of a family are chosen on the even half of the seed indices and scored on the odd
half; the tables that use all samples say so and choose nothing.
"""
from __future__ import annotations

import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402
import phase36_pcf_report as R  # noqa: E402

import numpy as np  # noqa: E402

WITHIN, TIE = 0.2, 1e-9
ALPHAS = (0.05, 0.01, 0.001)
TAUS = (0.1, 0.15, 0.2)
TESTS = ("LF", "LFr", "F")
REGIMES = ("hom", "weak", "het25", "het50")
GROUPS = ("A", "B", "C")
CELLS = [(r, g) for r in REGIMES for g in GROUPS]


def key(s) -> tuple:
    return (s["phase"], s["d"], s["law"], s["n"], s["cell"], s["index"], s.get("pi"))


def load() -> tuple[list[dict], dict]:
    S, _ = R.load()
    lf = {}
    info = dict(lines=0, errors=0, form_errors=0, sd_bad=0, first_bad=0, rss_dev=0.0, foc=0.0, bound=0, bad_grad=0, df0=0, forms=0, unmatched=0)
    with open(M.OUT / "lf.jsonl", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            info["lines"] += 1
            if "error" in r:
                info["errors"] += 1
                continue
            lf[key(r)] = r
            info["sd_bad"] += not r["sd_ok"]
            info["first_bad"] += not r["first_step_ok"]
            for v in r["forms"].values():
                info["forms"] += 1
                if "error" in v:
                    info["form_errors"] += 1
                    continue
                info["rss_dev"] = max(info["rss_dev"], v["rss_dev"] or 0.0)
                info["foc"] = max(info["foc"], v["foc"])
                info["bound"] += v["n_bound"] > 0
                info["bad_grad"] += v["n_bad_grad"] > 0
                info["df0"] += v["df"] == 0
    out = []
    for s in S:
        r = lf.get(key(s))
        if r is None:
            info["unmatched"] += 1
            continue
        s["lf"] = {}
        for name, v in r["forms"].items():
            if "error" in v:
                continue
            s["lf"][name] = dict(df=v["df"], **{t: v.get(t + "_p", 1.0) for t in TESTS})  # not defined: counts as not rejected
        out.append(s)
    return out, info


def med(v) -> float:
    v = [x for x in v if not math.isnan(x)]
    return float(np.median(v)) if v else float("nan")


def f3(x) -> str:
    return "–" if math.isnan(x) else ("inf" if math.isinf(x) else f"{x:.3f}")


def pct(k, n) -> str:
    return "–" if n == 0 else f"{100 * k / n:.1f}"


def cell(S, rg, g):
    return [s for s in S if s["regime"] == rg and s["group"] == g]


def rate_table(S, form, groups) -> list[str]:
    L = ["| samples | N | " + " | ".join(f"{t} at {a:g}" for t in TESTS for a in ALPHAS) + " | median df |", "|" + "---|" * (3 + len(TESTS) * len(ALPHAS))]

    def row(lab, rs):
        rs = [s for s in rs if form in s["lf"]]
        if rs:
            L.append(f"| {lab} | {len(rs)} | " + " | ".join(pct(sum(s["lf"][form][t] < a for s in rs), len(rs)) for t in TESTS for a in ALPHAS)
                     + f" | {np.median([s['lf'][form]['df'] for s in rs]):.0f} |")

    for rg in REGIMES:
        for g in groups:
            row(f"{rg} {g}", cell(S, rg, g))
    for g in groups:
        for d in (1, 2, 3):
            row(f"hom {g}, d = {d}", [s for s in cell(S, "hom", g) if s["d"] == d])
        for n in (250, 500, 1000, 2000, 4000):
            row(f"hom {g}, n = {n:,}", [s for s in cell(S, "hom", g) if s["n"] == n])
    return L


# ------------------------------------------------------------------ the rules


def jp(s) -> bool:
    return s["t"]["pcf"]["Jp"] >= 0.05


def near(s, tau) -> bool:
    return s["t"]["pcf"]["dist"] <= tau


def rules() -> dict[str, list[tuple[str, object]]]:
    """Family -> [(constants, verdict)]."""
    fam: dict[str, list] = {"always": [("–", lambda s: True)], "never": [("–", lambda s: False)]}
    fam["Vp(tau)"] = [(f"tau {t:g}", lambda s, t=t: jp(s) and near(s, t)) for t in TAUS]
    for T in TESTS:
        fam[f"VL({T})"] = [(f"a {a:g}", lambda s, T=T, a=a: jp(s) and s["lf"]["pcf"][T] >= a) for a in ALPHAS]
        fam[f"VL-J({T})"] = [(f"a {a:g}", lambda s, T=T, a=a: s["lf"]["pcf"][T] >= a) for a in ALPHAS]
        fam[f"VL({T}) and tau"] = [(f"a {a:g}, tau {t:g}", lambda s, T=T, a=a, t=t: jp(s) and s["lf"]["pcf"][T] >= a and near(s, t)) for a in ALPHAS for t in TAUS]
        fam[f"VL({T}) or tau"] = [(f"a {a:g}, tau {t:g}", lambda s, T=T, a=a, t=t: jp(s) and (s["lf"]["pcf"][T] >= a or near(s, t))) for a in ALPHAS for t in TAUS]
    return fam


def reported(s, v, m="error", fb="R3") -> float:
    e = s["e"][m]
    if v(s):
        return e["pcf"]
    return e["x2"] if fb == "R3" and s["lm2_p"] < 1e-4 else e["cf"]


def objective(S, v, m="error", fb="R3") -> float:
    """Mean over the cells of the ratio of the rule's median error to the spline's."""
    q = []
    for rg, g in CELLS:
        rs = cell(S, rg, g)
        if rs:
            q.append(med(reported(s, v, m, fb) for s in rs) / med(s["e"][m]["cf"] for s in rs))
    return float(np.mean(q))


def rule_row(S, name, const, v, m="error", fb="R3") -> str:
    cells_ = []
    for rg, g in CELLS:
        rs = cell(S, rg, g)
        pos = [s for s in rs if v(s)]
        w = sum(s["e"]["error"]["pcf"] <= WITHIN for s in pos)
        cells_.append(f"{f3(med(reported(s, v, m, fb) for s in rs))} ({len(pos)}; {w})" if rs else "–")
    C = [s for s in S if s["group"] == "C"]
    far = sum(v(s) and s["e"]["error"]["pcf"] > WITHIN for s in C)
    allpos = [s for s in S if v(s)]
    prec = pct(sum(s["e"]["error"]["pcf"] <= WITHIN for s in allpos), len(allpos))
    ab = [s for s in S if s["group"] in "AB"]
    true = sum(v(s) and s["exact"]["pcf"] for s in ab)
    return f"| {name} | {const} | " + " | ".join(cells_) + f" | {objective(S, v, m, fb):.3f} | {len(allpos)} | {prec} | {far} of {len(C)} | {true} of {len(ab)} |"


HEAD = ["| verdict | constants | " + " | ".join(f"{r} {g}" for r, g in CELLS) + " | mean ratio to the spline | formulas | % within 0.2 | C beyond 0.2 | true form reported (A, B) |",
        "|" + "---|" * (2 + len(CELLS) + 5)]


def all_rules(S, m="error", fb="R3") -> list[str]:
    return HEAD + [rule_row(S, name, c, v, m, fb) for name, vs in rules().items() for c, v in vs]


def chosen_rules(S, m="error", fb="R3") -> list[str]:
    ev, od = [s for s in S if s["index"] % 2 == 0], [s for s in S if s["index"] % 2 == 1]
    L = list(HEAD)
    for name, vs in rules().items():
        c, v = min(vs, key=lambda cv: objective(ev, cv[1], m, fb))
        L.append(rule_row(od, name, c, v, m, fb))
    return L


def crosstab(S) -> list[str]:
    L = ["| samples | test | not rejected, within 0.2 | not rejected, beyond 0.2 | rejected, within 0.2 | rejected, beyond 0.2 | not rejected, closer than spline | not rejected, farther | rejected, closer | rejected, farther |",
         "|" + "---|" * 10]
    for rg, g in CELLS:
        rs = cell(S, rg, g)
        for a in (0.05, 0.01):
            if not rs:
                continue
            ok = lambda s: s["lf"]["pcf"]["LFr"] >= a  # noqa: E731
            w = lambda s: s["e"]["error"]["pcf"] <= WITHIN  # noqa: E731
            c = lambda s: s["e"]["error"]["pcf"] < s["e"]["error"]["cf"] - TIE  # noqa: E731
            n = lambda p, q, P, Q: sum(p(s) is P and q(s) is Q for s in rs)  # noqa: E731
            L.append(f"| {rg} {g} | LFr at {a:g} | {n(ok, w, True, True)} | {n(ok, w, True, False)} | {n(ok, w, False, True)} | {n(ok, w, False, False)} | "
                     f"{n(ok, c, True, True)} | {n(ok, c, True, False)} | {n(ok, c, False, True)} | {n(ok, c, False, False)} |")
    return L


def by_law(S, g) -> list[str]:
    L = ["| d | law | regime | N | median error formula | spline | LFr not rejected at 5% | J and LFr not rejected | of which within 0.2 | median error of these | spline, same samples |",
         "|" + "---|" * 11]
    for d, law in sorted({(s["d"], s["law"]) for s in S if s["group"] == g}):
        for rg in ("hom", "weak", "het50"):
            rs = [s for s in cell(S, rg, g) if s["d"] == d and s["law"] == law]
            if not rs:
                continue
            a = [s for s in rs if s["lf"]["pcf"]["LFr"] >= 0.05]
            b = [s for s in a if jp(s)]
            L.append(f"| {d} | {law} | {rg} | {len(rs)} | {f3(med(s['e']['error']['pcf'] for s in rs))} | {f3(med(s['e']['error']['cf'] for s in rs))} | {len(a)} | {len(b)} | "
                     f"{sum(s['e']['error']['pcf'] <= WITHIN for s in b)} | {f3(med(s['e']['error']['pcf'] for s in b))} | {f3(med(s['e']['error']['cf'] for s in b))} |")
    return L


def by_n(S) -> list[str]:
    L = ["| group | n | N | formulas within 0.2 | rejected by LFr at 5% | of those within 0.2 | of those beyond 0.2 | J and LFr not rejected | of which within 0.2 |", "|" + "---|" * 9]
    for g in GROUPS:
        for n in (250, 500, 1000, 2000, 4000):
            rs = [s for s in cell(S, "hom", g) if s["n"] == n]
            w = [s for s in rs if s["e"]["error"]["pcf"] <= WITHIN]
            f = [s for s in rs if s["e"]["error"]["pcf"] > WITHIN]
            rej = lambda q: sum(s["lf"]["pcf"]["LFr"] < 0.05 for s in q)  # noqa: E731
            pos = [s for s in rs if jp(s) and s["lf"]["pcf"]["LFr"] >= 0.05]
            L.append(f"| {g} | {n:,} | {len(rs)} | {len(w)} | {rej(rs)} | {rej(w)} of {len(w)} | {rej(f)} of {len(f)} | {len(pos)} | {sum(s['e']['error']['pcf'] <= WITHIN for s in pos)} |")
    return L


def main() -> None:
    S, info = load()
    miss = [s for s in S if "pcf" not in s["lf"]]
    S = [s for s in S if "pcf" in s["lf"]]
    L = ["# Phase 36 (pcf), EXPLORATORY: a lack-of-fit test of the selected formula against the first step", "",
         "**EXPLORATORY, on used samples.** Nothing here is evidence; it serves to choose what a test on new laws should test. Definitions: the docstrings of "
         "`experiments/phase36_pcf_lf.py` (the statistics) and `experiments/phase36_pcf_lf_report.py` (the verdicts). Regimes: hom, weak (Phase 27), het25 and het50 (the control-function "
         "condition fails). Groups: A listed laws, B in the class on no list, C outside the class.", "",
         f"**Checks.** Lines {info['lines']}, samples with an error {info['errors']}, samples without a lack-of-fit record {info['unmatched']}, samples whose selected form has none {len(miss)}; "
         f"regenerated spline differs from the record in {info['sd_bad']}, refitted first step in {info['first_bad']}. Forms tested {info['forms']}, with an error {info['form_errors']}; largest relative "
         f"deviation of the recomputed RSS {info['rss_dev']:.1e}; largest cosine between the residual and a gradient column {info['foc']:.1e}; with a constant at the bound {info['bound']}; "
         f"with a non-finite gradient column {info['bad_grad']}; with no degree of freedom (counted as not rejected) {info['df0']}.", "",
         "## 1. Size: the true form at its control-function constants (% rejected)", ""] + rate_table(S, "oracle", ("A", "B"))
    L += ["", "## 2. The form PCF selects (% rejected)", ""] + rate_table(S, "pcf", GROUPS)
    L += ["", "The test against the error of the formula and against the spline:", ""] + crosstab(S)
    cellnote = ("Cells: median error of the reported estimate (formulas reported; of which with a function error within 0.2). Mean ratio: over the cells, the median of the rule over the median of the "
                "spline; lower is better. Fallback: x2 if LM2 rejects at 1e-4, else the spline.")
    L += ["", "## 3. Verdicts and reported estimates", "", "### 3a. Function error, constants chosen on the even half, scored on the odd half", "", cellnote, ""] + chosen_rules(S)
    L += ["", "### 3b. Interior elasticity error, constants chosen on the even half for it, scored on the odd half", "", cellnote, ""] + chosen_rules(S, "elast_rms")
    L += ["", "### 3c. Function error, the spline as the only fallback, even / odd as above", "", cellnote, ""] + chosen_rules(S, fb="cf")
    L += ["", "### 3d. Every rule, function error, ALL samples (nothing chosen here)", "", cellnote, ""] + all_rules(S)
    L += ["", "### 3e. Every rule, interior elasticity error, ALL samples (nothing chosen here)", "", cellnote, ""] + all_rules(S, "elast_rms")
    L += ["", "## 4. By sample size (hom)", ""] + by_n(S)
    for g in ("C", "B"):
        L += ["", f"## 5{'a' if g == 'C' else 'b'}. By law, group {g}", ""] + by_law(S, g)
    (M.OUT / "lf.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(S)} samples -> {M.OUT / 'lf.md'}")


if __name__ == "__main__":
    main()
