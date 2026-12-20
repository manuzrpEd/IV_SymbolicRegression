"""Phase 36 (pcf), EXPLORATORY: the tables of the parametric control-function arm -> phase36/pcf/exploratory.md.

    python experiments/phase36_pcf.py --part report        (or: python experiments/phase36_pcf_report.py)

Reads `phase36/pcf/pcf.jsonl` (written by `phase36_pcf.py --part run`) and the candidate records of the earlier phases
(read only). Everything is on USED samples; nothing here is evidence. See the docstring of `phase36_pcf.py`.

Arms (function error RMS(f_hat - f0)/sd(f0) in the sample; derivative and elasticity errors of `symiv.metrics_multi`):
  PCF            the candidate with the smallest BIC = n ln(RSS/n) + p ln n in the parametric control-function
                 regression, among all candidates of P (ties: fewer constants, fewer nodes, order)
  PCF-L          the same among the listed candidates (library and templates)
  PCFn, PCFn-L   the same with BICn = BIC + 0.5 nodes ln(9 + d)
  PCF oracle     the true form estimated by the parametric control-function regression (groups A and B)
  P              the formula P selects (J + p ln n + node term; GMM constants)
  GMM-L          the same rule among the listed candidates (GMM constants)
  spline         the control-function spline, P's first step
  GMM oracle     the true form by GMM (the oracle of the earlier phases)
  R3             what the paper's rule reports: the S2 formula if V2 is positive, otherwise the extended control
                 function x2 if LM2 rejects at 1e-4, otherwise the spline (`symiv.selection2`, `symiv.extcf`)
Closer / farther: by more than 1e-6. Halves: the parity of the seed index; constants of rules are chosen on the even
half, rule tables are on the odd half.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402  (imports phase26 first)

import json  # noqa: E402
import math  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from symiv.pcf import node_term  # noqa: E402
from symiv.selection2 import select2, select_original, verdict2  # noqa: E402

TIE = 1e-6
ARMS = ("pcf", "pcfL", "pcfn", "pcfnL", "opcf", "P", "LT", "cf", "ogmm")
NAMES = {"pcf": "PCF", "pcfL": "PCF-L", "pcfn": "PCFn", "pcfnL": "PCFn-L", "opcf": "PCF oracle", "P": "P", "LT": "GMM-L", "cf": "spline", "ogmm": "GMM oracle",
         "x2": "x2", "R3": "R3"}
METRIC = {"error": "function", "deriv": "derivative", "elast_rms": "elasticity (interior)"}
REGIMES = ("hom", "weak", "het25", "het50")


def _f(x) -> float:
    return float(x) if x is not None else float("nan")


def regime_of(r: dict) -> str:
    if r.get("pi") is not None:
        return "weak"
    return {"hom": "hom", "het": "het50", "het50": "het50", "het25": "het25"}[r["cell"]]


def load() -> tuple[list[dict], dict]:
    recs = M.read_done(M.RECORDS)
    info = dict(n_records=len(recs), bad_check=0, sel_mismatch=0, n_cands=0, n_ok=0, n_capped=0, n_lost=0, n_other=0, two=0, differ_1pct=0, differ_any=0, second_wins=0,
                J_dev=0.0, secs=[], not_ok_samples=0, sel_two=0, sel_differ=0, sel_differ_1pct=0, sel_capped=0, sel_n=0)
    out = []
    for ph, path in M.SOURCES.items():
        with M.open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r:
                    continue
                k = M.key(r)
                g = recs.get(k)
                if g is None:
                    continue
                cs = r["cands"]
                n, K, d = r["n"], r["K"], r["d"]
                c = g["cands"]
                info["bad_check"] += not (g["sd_ok"] and g["err_ok"] and g["J_dev"] < 1e-6)
                info["J_dev"] = max(info["J_dev"], g["J_dev"])
                info["n_cands"] += g["n_cands"]
                info["n_ok"] += g["n_ok"]
                info["n_capped"] += g["n_capped"]
                info["n_lost"] += g["n_lost_constant"]
                info["n_other"] += g["n_other_form"]
                info["secs"].append(g["secs"]["total"])
                for rs, st in zip(c["rss_starts"], c["start"]):
                    if rs and len(rs) == 2 and all(x is not None and math.isfinite(x) for x in rs):
                        info["two"] += 1
                        info["differ_any"] += abs(rs[0] - rs[1]) > 1e-6 * min(rs)
                        info["differ_1pct"] += abs(rs[0] - rs[1]) > 1e-2 * min(rs)
                        info["second_wins"] += rs[1] < rs[0] * (1 - 1e-6)
                ok = [j for j in range(len(cs)) if c["ok"][j] and c["error"][j] is not None]
                if not ok:
                    info["not_ok_samples"] += 1
                    continue
                lnn = math.log(n)
                bic = {j: n * math.log(c["rss"][j] / n) + cs[j]["p"] * lnn for j in ok}
                bicn = {j: bic[j] + node_term(cs[j]["nodes"], d) for j in ok}
                listed = [j for j in ok if M.LISTED & set(cs[j]["src"])]

                def pick(score, pool):
                    return min(pool, key=lambda j: (score[j], cs[j]["p"], cs[j]["nodes"], j)) if pool else None

                sel = dict(pcf=pick(bic, ok), pcfL=pick(bic, listed), pcfn=pick(bicn, ok), pcfnL=pick(bicn, listed))
                for a, b in (("pcf", "bic"), ("pcfL", "bic_listed"), ("pcfn", "bicn"), ("pcfnL", "bicn_listed")):
                    info["sel_mismatch"] += (g["sel"].get(b) or {}).get("j") != sel[a]
                for a in ("pcf", "pcfL"):
                    j = sel[a]
                    if j is None:
                        continue
                    info["sel_n"] += 1
                    info["sel_capped"] += bool(c["capped"][j])
                    rs = c["rss_starts"][j]
                    if rs and len(rs) == 2 and all(x is not None and math.isfinite(x) for x in rs):
                        info["sel_two"] += 1
                        info["sel_differ"] += abs(rs[0] - rs[1]) > 1e-6 * min(rs)
                        info["sel_differ_1pct"] += abs(rs[0] - rs[1]) > 1e-2 * min(rs)
                o = select_original(cs)
                fin = [q for q in cs if q.get("score") is not None and math.isfinite(q["score"]) and q.get("fitted") is not None and M.LISTED & set(q["src"])]
                lt = min(fin, key=lambda q: (q["score"], q["p"], q["nodes"])) if fin else None
                c2 = select2(cs, n)
                pos2 = bool(verdict2(c2, K))
                S = dict(phase=r["phase"], d=d, law=r["law"], group=r["group"], n=n, cell=r["cell"], pi=r.get("pi"), index=r["index"], half=r["index"] % 2,
                         regime=regime_of(r), K=K, lm2_p=g["lm2_p"], lm2_df=g["lm2_df"], e={}, exact={}, t={}, sel=sel)
                for m in METRIC:
                    e = {}
                    for a, j in sel.items():
                        e[a] = _f(c[m][j]) if j is not None else float("nan")
                        e[a + "_gmm"] = _f(cs[j].get(m)) if j is not None else float("nan")
                    e["opcf"] = _f((g.get("oracle") or {}).get(m))
                    e["opcfx"] = _f(((g.get("oracle") or {}).get("x") or {}).get(m))
                    e["P"] = _f(o.get(m)) if o is not None else float("nan")
                    e["LT"] = _f(lt.get(m)) if lt is not None else float("nan")
                    e["cf"] = _f(r["cf"].get(m))
                    e["x2"] = _f(g["x2"].get(m))
                    e["ogmm"] = _f(((r.get("oracle") or {}).get("errors") or {}).get(m))
                    e["S2"] = _f(c2.get(m)) if c2 is not None else float("nan")
                    e["R2"] = e["S2"] if pos2 else e["cf"]
                    e["R3"] = e["S2"] if pos2 else (e["x2"] if g["lm2_p"] < 1e-4 else e["cf"])
                    for a, b in (("pcf", "bic"), ("pcfL", "bic_listed")):
                        x = (g["sel"].get(b) or {}).get("x") or {}
                        e[a + "_x"] = _f(x.get(m)) if x else e[a]
                    S["e"][m] = e
                S["pos2"] = pos2
                S["Ppos"] = bool((r.get("verdict") or {}).get("positive"))
                for a, j in sel.items():
                    S["exact"][a] = bool(cs[j].get("exact")) if j is not None else False
                S["exact"]["P"] = bool(o.get("exact")) if o is not None else False
                S["exact"]["LT"] = bool(lt.get("exact")) if lt is not None else False
                S["covered"] = any(bool(q.get("exact")) for q in cs)
                S["covered_ok"] = any(bool(cs[j].get("exact")) for j in ok)
                # the tests, for the two base selections and for the oracle form
                for a, b in (("pcf", "bic"), ("pcfL", "bic_listed")):
                    j = sel[a]
                    if j is None:
                        continue
                    x = g["sel"].get(b) or {}
                    p = cs[j]["p"]
                    dj = max(0.0, c["J_pcf"][j] - cs[j]["J"])
                    S["t"][a] = dict(Jp=float(chi2.sf(c["J_pcf"][j], K)), DJ=float(chi2.sf(dj, p)) if p > 0 else 1.0, LM2=g["lm2_p"],
                                     LM2p=float(chi2.sf(x["lm2p"], g["lm2_df"])) if x.get("lm2p") is not None and x.get("j") == j else float("nan"),
                                     dg=_f(c["d_gmm"][j]), dist=_f(c["dist_cf"][j]), J=float(c["J_pcf"][j]), p=p)
                og, orr = g.get("oracle") or {}, r.get("oracle") or {}
                if og.get("J_pcf") is not None and orr.get("J") is not None:
                    p = og["p"]
                    S["t"]["opcf"] = dict(Jp=float(chi2.sf(og["J_pcf"], K)), DJ=float(chi2.sf(max(0.0, og["J_pcf"] - orr["J"]), p)) if p > 0 else 1.0, LM2=g["lm2_p"],
                                          LM2p=float(chi2.sf(og["lm2p"], g["lm2_df"])) if og.get("lm2p") is not None else float("nan"),
                                          dg=float("nan"), dist=_f(og.get("dist_cf")), J=float(og["J_pcf"]), p=p)
                out.append(S)
    info["n_samples"] = len(out)
    return out, info


# ------------------------------------------------------------------ helpers


def med(v) -> float:
    v = np.asarray(list(v), float)
    v = v[~np.isnan(v)]
    return float(np.median(v)) if len(v) else float("nan")


def fmt(x) -> str:
    return "–" if x is None or (isinstance(x, float) and math.isnan(x)) else ("inf" if math.isinf(x) else f"{x:.3f}")


def closer(S, a, b, m="error") -> str:
    ea, eb = np.array([s["e"][m][a] for s in S]), np.array([s["e"][m][b] for s in S])
    okk = ~(np.isnan(ea) | np.isnan(eb))
    return f"{int(np.sum(ea[okk] < eb[okk] - TIE))}/{int(okk.sum())}"


def sub(S, **kw):
    out = S
    for k, v in kw.items():
        out = [s for s in out if (s[k] in v if isinstance(v, (tuple, list, set)) else s[k] == v)]
    return out


def main_table(rows, m="error") -> list[str]:
    """rows: (label, samples). One line per row: medians of every arm, counts closer, true form selected."""
    L = ["| samples | N | " + " | ".join(NAMES[a] for a in ARMS) + " | PCF closer than spline | than P | PCF-L closer than spline | than P | PCF oracle closer than spline | "
         "true form selected: PCF | PCF-L | P | GMM-L |", "|" + "---|" * (len(ARMS) + 11)]
    for lab, S in rows:
        if not S:
            continue
        cells = [fmt(med(s["e"][m][a] for s in S)) for a in ARMS]
        inclass = S[0]["group"] != "C" if len({s["group"] for s in S}) == 1 else True
        ex = [f"{sum(s['exact'][a] for s in S)}" if inclass else "–" for a in ("pcf", "pcfL", "P", "LT")]
        L.append(f"| {lab} | {len(S)} | " + " | ".join(cells) + f" | {closer(S, 'pcf', 'cf', m)} | {closer(S, 'pcf', 'P', m)} | {closer(S, 'pcfL', 'cf', m)} | "
                 f"{closer(S, 'pcfL', 'P', m)} | {closer(S, 'opcf', 'cf', m)} | " + " | ".join(ex) + " |")
    return L + [""]


def rows_hom26(S, group):
    return [(f"{group}, d = {d}, n = {n:,}", sub(S, phase=26, regime="hom", group=group, d=d, n=n)) for d in (1, 2, 3) for n in (250, 500, 1000, 2000, 4000)]


def rows_weak(S, group, phases=(27,)):
    return [(f"{group}, pi = {pi:g}", [s for s in sub(S, regime="weak", group=group, phase=phases) if s["pi"] == pi]) for pi in (0.15, 0.25, 0.4, 0.6)]


def rows_het(S, group):
    out = []
    for reg in ("het50", "het25"):
        for d in (1, 2, 3):
            out.append((f"{reg}, {group}, d = {d}", sub(S, regime=reg, group=group, d=d)))
        out.append((f"**{reg}, {group}, all d**", sub(S, regime=reg, group=group)))
    return out


# ------------------------------------------------------------------ the rules of section 4

LEVELS = (0.05, 0.01, 1e-3, 1e-4, 1e-6)
TAUS = (0.03, 0.05, 0.1, 0.15, 0.2, 0.3)
TESTS = ("Jp", "DJ", "LM2", "LM2p", "LM2|Jp", "LM2p|Jp", "dg")
FALLBACKS = ("gmm", "P", "pcfx", "R3")
TEST_TXT = {"Jp": "J of the IV moments at the control-function constants of the selected form, against chi2(K)",
            "DJ": "J at the control-function constants minus J at the GMM constants of the same form, against chi2(p)",
            "LM2": "LM2 of `symiv.extcf` (on the spline first step; the same for every formula)",
            "LM2p": "LM2 in the parametric regression of the selected form, against chi2(2 d q)",
            "LM2|Jp": "LM2 or Jp rejects", "LM2p|Jp": "LM2p or Jp rejects",
            "dg": "RMS distance between the control-function and the GMM estimate of the selected form, in sd of the spline, above tau"}
FALL_TXT = {"gmm": "the GMM estimate of the same form", "P": "the formula of P", "pcfx": "the same form with the products v z, v (z^2 - 1) among its controls",
            "R3": "what the paper's rule R3 reports"}


def rejects(s, base, test, c) -> bool:
    t = s["t"][base]
    if test == "dg":
        return bool(t["dg"] > c)
    ps = [t[k] for k in test.split("|")]
    return bool(np.nanmin(ps) < c) if not all(math.isnan(p) for p in ps) else False


def rule_err(s, base, test, c, fb) -> float:
    e = s["e"]["error"]
    if test is None:
        return e[base]
    if rejects(s, base, test, c):
        return {"gmm": e[base + "_gmm"], "P": e["P"], "pcfx": e[base + "_x"], "R3": e["R3"]}[fb]
    return e[base]


def cell_medians(S, f) -> dict:
    return {(reg, g): med(f(s) for s in sub(S, regime=reg, group=g)) for reg in REGIMES for g in "ABC"}


def score_of(S, f) -> float:
    """The mean over regime x group cells of (median error of the report / median error of the spline)."""
    a, b = cell_medians(S, f), cell_medians(S, lambda s: s["e"]["error"]["cf"])
    v = [a[k] / b[k] for k in a if not math.isnan(a[k]) and not math.isnan(b[k])]
    return float(np.mean(v)) if v else float("nan")


def rule_row(name, const, S, f, ref) -> str:
    a = cell_medians(S, f)
    c = sum(f(s) < ref(s) - TIE for s in S)
    w = sum(f(s) > ref(s) + TIE for s in S)
    return f"| {name} | {const} | " + " | ".join(fmt(a[(reg, g)]) for reg in REGIMES for g in "ABC") + f" | {score_of(S, f):.3f} | {c} / {w} |"


RULE_HEAD = ["| rule | constant (even half) | " + " | ".join(f"{reg} {g}" for reg in REGIMES for g in "ABC") + " | mean of median / spline's median | closer / farther than the ungated arm |",
             "|" + "---|" * 16]


def rules_section(S, base) -> list[str]:
    S = [s for s in S if base in s["t"]]
    tr, te = sub(S, half=0), sub(S, half=1)
    L = [f"### Base selection: {NAMES[base]} ({len(tr)} samples in the even half, {len(te)} in the odd half)", "",
         "Medians of the function error on the ODD half, by regime and group; the last columns: the mean over the twelve cells of the ratio of the rule's median to the "
         "spline's (the criterion by which the constant was chosen on the even half; lower is better), and the number of odd-half samples in which the rule is closer / "
         "farther than the ungated arm.", ""] + RULE_HEAD
    plain = lambda s: s["e"]["error"][base]  # noqa: E731
    refs = [("spline", lambda s: s["e"]["error"]["cf"]), ("P", lambda s: s["e"]["error"]["P"]), ("R3 (the paper's rule)", lambda s: s["e"]["error"]["R3"]),
            (f"{NAMES[base]}, ungated", plain), (f"GMM estimate of the {NAMES[base]} form, always", lambda s: s["e"]["error"][base + "_gmm"]),
            (f"{NAMES[base]} form with extended controls (pcfx), always", lambda s: s["e"]["error"][base + "_x"]),
            ("oracle: the closer of the ungated arm and the GMM estimate of its form", lambda s: min(s["e"]["error"][base], s["e"]["error"][base + "_gmm"])),
            ("oracle: the closer of the ungated arm and the spline", lambda s: min(s["e"]["error"][base], s["e"]["error"]["cf"]))]
    for nm, f in refs:
        L.append(rule_row(nm, "–", te, f, plain))
    best = []
    for test in TESTS:
        for fb in FALLBACKS:
            grid = TAUS if test == "dg" else LEVELS
            sc = {c: score_of(tr, lambda s, c=c: rule_err(s, base, test, c, fb)) for c in grid}
            c = min(grid, key=lambda c: (round(sc[c], 9), -c if test != "dg" else c))
            f = lambda s, c=c, test=test, fb=fb: rule_err(s, base, test, c, fb)  # noqa: E731
            L.append(rule_row(f"{test} -> {fb}", f"{c:g}", te, f, plain))
            best.append((score_of(te, f), test, fb, c, sc))
    L += ["", "Every setting of every grid (the ODD-half criterion, mean of median / spline's median; fragility):", "",
          "| rule | " + " | ".join(f"{c:g}" for c in LEVELS) + " | | " + " | ".join(f"tau {c:g}" for c in TAUS) + " |", "|" + "---|" * (len(LEVELS) + len(TAUS) + 2)]
    for test in TESTS:
        for fb in FALLBACKS:
            grid = TAUS if test == "dg" else LEVELS
            vals = [f"{score_of(te, lambda s, c=c: rule_err(s, base, test, c, fb)):.3f}" for c in grid]
            L.append(f"| {test} -> {fb} | " + (" | ".join(vals) + " | | " + " | ".join("" for _ in TAUS) if test != "dg" else " | ".join("" for _ in LEVELS) + " | | " + " | ".join(vals)) + " |")
    L.append("")
    return L


def reject_table(S, base, levels=(0.05, 0.01, 1e-4)) -> list[str]:
    L = ["| regime | group | N | " + " | ".join(f"{t} at " + " / ".join(f"{lv:g}" for lv in levels) for t in ("Jp", "DJ", "LM2", "LM2p")) + " | dg > 0.05 / 0.1 / 0.2 | median dg |",
         "|" + "---|" * 9]
    for reg in REGIMES:
        for g in "ABC":
            X = [s for s in sub(S, regime=reg, group=g) if base in s["t"]]
            if not X:
                continue
            cells = []
            for t in ("Jp", "DJ", "LM2", "LM2p"):
                cells.append(" / ".join(f"{100 * np.mean([s['t'][base][t] < lv for s in X]):.0f}%" for lv in levels))
            dg = " / ".join(f"{100 * np.mean([s['t'][base]['dg'] > c for s in X]):.0f}%" for c in (0.05, 0.1, 0.2)) if base != "opcf" else "–"
            L.append(f"| {reg} | {g} | {len(X)} | " + " | ".join(cells) + f" | {dg} | {fmt(med(s['t'][base]['dg'] for s in X)) if base != 'opcf' else '–'} |")
    return L + [""]


def within_table(S) -> list[str]:
    """Section 5: formulas within 0.2 of the law, and the verdicts."""
    L = ["| regime | group | N | PCF within 0.2 | PCF-L within 0.2 | P within 0.2 | Vp positive (PCF) | of which within 0.2 | Vp positive (PCF-L) | of which within 0.2 | "
         "V2 positive | of which within 0.2 | verdict of P positive | of which within 0.2 |", "|" + "---|" * 14]

    def vp(s, a):
        t = s["t"].get(a)
        return bool(t is not None and t["Jp"] >= 0.05 and t["dist"] <= 0.1)

    for reg in REGIMES:
        for g in ("A", "B", "C"):
            X = sub(S, regime=reg, group=g)
            if not X:
                continue
            w = lambda a: sum(s["e"]["error"][a] <= 0.2 for s in X)  # noqa: E731
            pa, pl = [s for s in X if vp(s, "pcf")], [s for s in X if vp(s, "pcfL")]
            p2, pp = [s for s in X if s["pos2"]], [s for s in X if s["Ppos"]]
            L.append(f"| {reg} | {g} | {len(X)} | {w('pcf')} | {w('pcfL')} | {w('P')} | {len(pa)} | {sum(s['e']['error']['pcf'] <= 0.2 for s in pa)} | {len(pl)} | "
                     f"{sum(s['e']['error']['pcfL'] <= 0.2 for s in pl)} | {len(p2)} | {sum(s['e']['error']['S2'] <= 0.2 for s in p2)} | {len(pp)} | "
                     f"{sum(s['e']['error']['P'] <= 0.2 for s in pp)} |")
    return L + [""]


def report_rule(s, base, tau, level, gate) -> tuple[float, bool]:
    """A reported estimate in the image of the paper's R3: the formula of `base` if its verdict Vp(tau, level) is positive
    (Jp does not reject at `level`, within `tau` of the spline; with gate "lm2", also LM2 does not reject at 1e-4);
    otherwise what R3 reports where it reports no formula (x2 if LM2 rejects at 1e-4, else the spline)."""
    t = s["t"].get(base)
    pos = bool(t is not None and t["Jp"] >= level and t["dist"] <= tau and not (gate == "lm2" and s["lm2_p"] < 1e-4))
    e = s["e"]["error"]
    return (e[base], True) if pos else ((e["x2"] if s["lm2_p"] < 1e-4 else e["cf"]), False)


def report_table(S) -> list[str]:
    L = ["| reported estimate | " + " | ".join(f"{reg} {g}" for reg in REGIMES for g in "ABC") + " | mean of median / spline's median | group C, all regimes: formulas beyond 0.2 |",
         "|" + "---|" * 15]

    def row(name, f):
        cells = []
        for reg in REGIMES:
            for g in "ABC":
                X = sub(S, regime=reg, group=g)
                if not X:
                    cells.append("–")
                    continue
                v = [f(s) for s in X]
                k = sum(b for _, b in v)
                cells.append(f"{fmt(med(a for a, _ in v))} ({k}; {sum(b and a <= 0.2 for a, b in v)})")
        far = sum(b and a > 0.2 for a, b in (f(s) for s in sub(S, group="C")))
        return f"| {name} | " + " | ".join(cells) + f" | {score_of(S, lambda s: f(s)[0]):.3f} | {far} of {len(sub(S, group='C'))} |"

    L.append(row("R3 (the paper's rule)", lambda s: (s["e"]["error"]["R3"], s["pos2"])))
    L.append(row("R2 (S2 formula if V2 positive, else spline)", lambda s: (s["e"]["error"]["R2"], s["pos2"])))
    L.append(row("spline", lambda s: (s["e"]["error"]["cf"], False)))
    for base in ("pcf", "pcfL"):
        L.append(row(f"{NAMES[base]}, always", lambda s, base=base: (s["e"]["error"][base], True)))
        for gate in ("none", "lm2"):
            for level in (0.05, 1e-4):
                for tau in (0.1, 0.2, math.inf):
                    L.append(row(f"{NAMES[base]} if Vp(tau = {tau:g}, level = {level:g}){' and LM2 does not reject' if gate == 'lm2' else ''}",
                                 lambda s, base=base, tau=tau, level=level, gate=gate: report_rule(s, base, tau, level, gate)))
    return L + [""]


def bylaw(S, rows) -> list[str]:
    L = ["| cell | law | N | PCF | PCF-L | PCF oracle | P | GMM-L | spline | GMM oracle | PCF closer than spline | PCF-L closer than spline | PCF-L closer than P | "
         "true form selected: PCF | PCF-L | P |", "|" + "---|" * 16]
    for lab, X in rows:
        for law in sorted({s["law"] for s in X}, key=lambda l: [s["law"] for s in X].index(l)):
            Y = [s for s in X if s["law"] == law]
            e = lambda a: fmt(med(s["e"]["error"][a] for s in Y))  # noqa: E731
            L.append(f"| {lab} | {law} | {len(Y)} | {e('pcf')} | {e('pcfL')} | {e('opcf')} | {e('P')} | {e('LT')} | {e('cf')} | {e('ogmm')} | {closer(Y, 'pcf', 'cf')} | "
                     f"{closer(Y, 'pcfL', 'cf')} | {closer(Y, 'pcfL', 'P')} | {sum(s['exact']['pcf'] for s in Y)} | {sum(s['exact']['pcfL'] for s in Y)} | {sum(s['exact']['P'] for s in Y)} |")
    return L + [""]


def main() -> None:
    S, info = load()
    by_phase = {ph: len(sub(S, phase=ph)) for ph in (26, 27, 30, 31, 34)}
    secs = np.array(info["secs"])
    L = ["# Phase 36 (pcf), EXPLORATORY: a parametric control-function arm on used samples", "",
         "**EXPLORATORY. Everything below is computed on USED samples**, regenerated from their seeds: the samples of Phases 26, 27, 31 and of Part F of Phase 34 "
         "(and of Phase 30 where it was run), whose candidates, errors and verdicts earlier phases have read. Nothing here is evidence for the arm. What looks good here "
         "needs a pre-registered test on samples that no phase has drawn. Written by `experiments/phase36_pcf.py --part report`; no search was run, no existing "
         "file was edited and no earlier record changed.", "",
         "**The arm.** For every candidate form of P in the record of a sample, y = f(X; theta) + sum_j g_j(v_j) + e by nonlinear least squares, with v the first-stage "
         "residuals of log x on P's instrument matrix and g_j the spline of P's first step (4 centred columns per regressor), projected out for each theta; constants "
         "bounded by 10 as in P; no observation trimmed; two starts (the GMM-refitted constants and the constants as proposed), each with at most "
         f"{M.MAX_NFEV} function evaluations. Selection: BIC = n ln(RSS/n) + p ln n (PCF over all candidates, PCF-L over the listed ones); PCFn and PCFn-L add P's node term "
         "0.5 nodes ln(9 + d). The primary arm of these tables is BIC without the node term; both are shown. Code: `src/symiv/pcf.py`, `experiments/phase36_pcf.py`.", "",
         f"**Samples.** {info['n_samples']} samples with a record: " + ", ".join(f"Phase {ph}: {k}" for ph, k in by_phase.items()) + ". "
         f"Regimes: hom {len(sub(S, regime='hom'))}, weak {len(sub(S, regime='weak'))}, het25 {len(sub(S, regime='het25'))}, het50 {len(sub(S, regime='het50'))} "
         "(het50: the heteroskedastic cells of Phases 26, 31 and 34; het25 and one homoskedastic cell at n = 1,000: Phase 34 Part F). "
         "Groups: A listed laws, B laws of the class on no list, C laws outside the class.", "",
         f"**Checks and numerics.** Samples whose regenerated spline (sd and error) or recomputed J of the candidates does not match the record: {info['bad_check']} "
         f"(largest relative deviation of a recomputed J: {info['J_dev']:.1e}). Selections recomputed here that differ from those of the run: {info['sel_mismatch']}. "
         f"Candidates: {info['n_cands']}, fitted {info['n_ok']}; stopped at the cap of evaluations (RSS an upper bound): {info['n_capped']} "
         f"({100 * info['n_capped'] / max(1, info['n_ok']):.1f}%); refitted string had lost a constant (one start): {info['n_lost']}; strings parsed to two forms (each fitted): "
         f"{info['n_other']}. Candidates with two starts: {info['two']}; the two RSS differ by more than 1e-6 relative in {info['differ_any']} "
         f"({100 * info['differ_any'] / max(1, info['two']):.1f}%), by more than 1% in {info['differ_1pct']} ({100 * info['differ_1pct'] / max(1, info['two']):.1f}%); "
         f"the second start (proposed constants) is the lower in {info['second_wins']}. Of the {info['sel_n']} selected candidates (PCF and PCF-L), {info['sel_capped']} stopped at the cap; "
         f"{info['sel_two']} had two starts, which differ by more than 1e-6 in {info['sel_differ']} and by more than 1% in {info['sel_differ_1pct']}. Samples without any fitted candidate: {info['not_ok_samples']}. "
         f"Worker-seconds per sample: median {np.median(secs):.1f}, mean {secs.mean():.1f}, total {secs.sum() / 3600:.2f} worker-hours.", ""]

    L += ["## 1. Homoskedastic cells (the control-function condition holds): function error", "",
          "Phase 26, 36 samples per row (3 laws x 12 seed indices). Medians; counts of samples in which the first is closer.", ""]
    for g in "ABC":
        L += [f"### Group {g}", ""] + main_table(rows_hom26(S, g))
    L += ["### Phase 26 pooled over n, by d and group", ""] + main_table([(f"{g}, d = {d}, all n", sub(S, phase=26, regime="hom", group=g, d=d)) for g in "ABC" for d in (1, 2, 3)]
                                                                         + [(f"**{g}, all d, all n**", sub(S, phase=26, regime="hom", group=g)) for g in "ABC"])
    extra = [(f"Phase {ph}, {g}, d = {d}, n = {n:,}", [s for s in sub(S, phase=ph, regime="hom", group=g, d=d, n=n)]) for ph in (34, 30) for g in "ABC" for d in (1, 2, 3)
             for n in (500, 1000, 2000)]
    extra = [x for x in extra if x[1]]
    if extra:
        L += ["### Other homoskedastic samples (Phase 34 Part F; Phase 30 where run), 24 per row", ""] + main_table(extra)

    L += ["## 2. Homoskedastic cells: derivative and elasticity errors (Phase 26)", ""]
    for m in ("deriv", "elast_rms"):
        for g in "ABC":
            L += [f"### {METRIC[m]} error, group {g}", ""] + main_table(rows_hom26(S, g), m)

    L += ["## 3. Weaker instruments (d = 2, n = 1,000; Phase 27; 36 samples per row)", ""]
    for m in ("error", "deriv", "elast_rms"):
        L += [f"### {METRIC[m]} error", ""] + main_table([r for g in "ABC" for r in rows_weak(S, g)], m)
    w30 = [r for g in "ABC" for r in rows_weak(S, g, (30,)) if r[1]]
    if w30:
        L += ["### Phase 30, weaker instruments (24 per row), function error", ""] + main_table(w30)

    L += ["## 4. By law, group A (function error; 12 samples per row)", "", "### Phase 26, homoskedastic", ""]
    L += bylaw(S, [(f"d = {d}, n = {n:,}", sub(S, phase=26, regime="hom", group="A", d=d, n=n)) for d in (1, 2, 3) for n in (250, 500, 1000, 2000, 4000)])
    L += ["### Phase 27, weaker instruments (d = 2, n = 1,000)", ""]
    L += bylaw(S, [(f"pi = {pi:g}", [s for s in sub(S, phase=27, group="A") if s["pi"] == pi]) for pi in (0.15, 0.25, 0.4, 0.6)])
    L += ["### Group B, Phase 26 homoskedastic, pooled over n (60 samples per row)", ""]
    L += bylaw(S, [(f"d = {d}", sub(S, phase=26, regime="hom", group="B", d=d)) for d in (1, 2, 3)])
    L += ["### Group C, Phase 26 homoskedastic, pooled over n (60 samples per row)", ""]
    L += bylaw(S, [(f"d = {d}", sub(S, phase=26, regime="hom", group="C", d=d)) for d in (1, 2, 3)])

    L += ["## 5. Where the control-function condition fails (n = 1,000)", "",
          "het50: e = u exp(0.5 zbar - 0.25) (Phases 26, 31, 34); het25: e = u exp(0.25 zbar - 0.0625) (Phase 34). The arm is not consistent here.", ""]
    for m in ("error", "deriv", "elast_rms"):
        L += [f"### {METRIC[m]} error", ""] + main_table([r for g in "ABC" for r in rows_het(S, g)], m)
    L += ["### The homoskedastic samples of the same size for comparison (n = 1,000, Phases 26 and 34 pooled), function error", ""]
    L += main_table([(f"hom, {g}, d = {d}, n = 1,000", sub(S, regime="hom", group=g, d=d, n=1000, phase=(26, 34))) for g in "ABC" for d in (1, 2, 3)]
                    + [(f"**hom, {g}, all d, n = 1,000**", sub(S, regime="hom", group=g, n=1000, phase=(26, 34))) for g in "ABC"])
    L += ["### By law, group A", ""] + bylaw(S, [(f"{reg}, d = {d}", sub(S, regime=reg, group="A", d=d)) for reg in ("het50", "het25") for d in (1, 2, 3)])
    L += ["### Further columns: the paper's rule, the extended first step, and the extended parametric controls", "",
          "R3: the paper's rule. x2: the extended control function. pcfx: the PCF form refitted with the products v z and v (z^2 - 1) among its controls (selection unchanged). "
          "GMM of PCF form: the GMM-refitted constants of the form PCF selects.", "",
          "| samples | N | PCF | GMM of PCF form | PCF pcfx | PCF-L | GMM of PCF-L form | PCF-L pcfx | PCF oracle | PCF oracle pcfx | GMM oracle | P | R3 | x2 | spline | PCF closer than R3 | PCF-L closer than R3 |",
          "|" + "---|" * 17]
    for reg in REGIMES:
        for g in "ABC":
            X = sub(S, regime=reg, group=g) if reg != "hom" else sub(S, regime=reg, group=g, n=1000)
            if not X:
                continue
            e = lambda a: fmt(med(s["e"]["error"][a] for s in X))  # noqa: E731
            L.append(f"| {reg}{' (n = 1,000)' if reg == 'hom' else ''} {g} | {len(X)} | {e('pcf')} | {e('pcf_gmm')} | {e('pcf_x')} | {e('pcfL')} | {e('pcfL_gmm')} | {e('pcfL_x')} | {e('opcf')} | "
                     f"{e('opcfx')} | {e('ogmm')} | {e('P')} | {e('R3')} | {e('x2')} | {e('cf')} | {closer(X, 'pcf', 'R3')} | {closer(X, 'pcfL', 'R3')} |")
    L.append("")

    L += ["## 6. Is the failure detected?", "",
          "Statistics, all computable from the data. " + " ".join(f"**{k}**: {v}." for k, v in TEST_TXT.items() if "|" not in k) +
          " Jp and DJ use P's orthonormal instrument matrix (`multi_criterion(Z)`) and P's pilot robust weight; the chi-square references are not exact "
          "(the constants are not chosen to minimise J, and the weight is a pilot weight): they are thresholds.", "",
          "### Rejection rates with the TRUE form at its control-function constants (groups A and B; all samples, both halves)", "",
          "The cleanest reading of size (hom, weak) and power (het25, het50): no misspecification of the form.", ""] + reject_table(S, "opcf")
    L += ["### Rejection rates for the form PCF selects (all samples, both halves)", ""] + reject_table(S, "pcf")
    L += ["### Rejection rates for the form PCF-L selects (all samples, both halves)", ""] + reject_table(S, "pcfL")
    L += ["### Rules: the control-function estimate of the selected form unless a test rejects, then a fallback", "",
          "Every rule tried is listed, the ones that fail included. `test -> fallback`: fallbacks: " + "; ".join(f"`{k}`: {v}" for k, v in FALL_TXT.items()) +
          f". Constants: levels {', '.join(f'{c:g}' for c in LEVELS)} for the tests, thresholds {', '.join(f'{c:g}' for c in TAUS)} for `dg`; chosen on the even half by "
          "the mean over the regime x group cells of the ratio of the rule's median error to the spline's. " + " ".join(f"`{k}`: {v}." for k, v in TEST_TXT.items() if "|" in k), ""]
    for base in ("pcf", "pcfL"):
        L += rules_section(S, base)

    L += ["## 7. Outside the class: formulas within 0.2 of the law, and verdicts", "",
          "The arm always returns a formula. Vp is a verdict made here in the image of V2: positive iff Jp does not reject at 5% (J at the control-function constants against "
          "chi2(K)) and the estimate is within 0.1 of the spline (in sd of the spline). V2: the distance verdict of `symiv.selection2` on the S2 formula. All samples, both halves.", ""]
    L += within_table(S)
    L += ["### Group C by law: the error of the selected formula and the tests (hom and weak)", "",
          "| regime | d | law | N | median error PCF | PCF-L | spline | PCF within 0.2 | PCF-L within 0.2 | Jp rejects at 5% (PCF) | (PCF-L) | median distance of PCF from the spline | Vp positive (PCF) |",
          "|" + "---|" * 13]
    for reg in ("hom", "weak"):
        for d in (1, 2, 3):
            X = sub(S, regime=reg, group="C", d=d)
            for law in sorted({s["law"] for s in X}):
                Y = [s for s in X if s["law"] == law]
                e = lambda a: fmt(med(s["e"]["error"][a] for s in Y))  # noqa: E731
                L.append(f"| {reg} | {d} | {law} | {len(Y)} | {e('pcf')} | {e('pcfL')} | {e('cf')} | {sum(s['e']['error']['pcf'] <= 0.2 for s in Y)} | "
                         f"{sum(s['e']['error']['pcfL'] <= 0.2 for s in Y)} | {sum(s['t']['pcf']['Jp'] < 0.05 for s in Y)} | {sum(s['t']['pcfL']['Jp'] < 0.05 for s in Y if 'pcfL' in s['t'])} | "
                         f"{fmt(med(s['t']['pcf']['dist'] for s in Y))} | {sum(s['t']['pcf']['Jp'] >= 0.05 and s['t']['pcf']['dist'] <= 0.1 for s in Y)} |")
    L.append("")
    L += ["## 8. A reported estimate in the image of the paper's rule", "",
          "The formula of the arm where a verdict Vp is positive; elsewhere what R3 reports where it reports no formula (the extended control function x2 if LM2 rejects at "
          "1e-4, otherwise the spline). No constant was chosen on these samples: tau = 0.1 and the level 5% are V2's, the others are shown for fragility. ALL samples, both halves. "
          "Cells: median function error (formulas reported; of which within 0.2).", ""] + report_table(S)
    M.OUT.mkdir(parents=True, exist_ok=True)
    (M.OUT / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
