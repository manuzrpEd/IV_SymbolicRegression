"""The report of `phase37_cfdev.py` (DEVELOPMENT, post hoc): phase37/cfdev/report.md.

    python experiments/phase37_cfdev.py --part report

Joins the records of phase37/cfdev/records.jsonl to the rows of `phase37.load` (the errors of every estimator of Phase 37)
by sample. Describes; tests nothing. The rules of section 4 are candidates for a later evaluation, chosen here on these
samples: their numbers here are not evidence for them. Section 4 also has rules that fall back on P only where P's own J test
does not reject (pj: chi-squared with K - p degrees of freedom at the J of P's selected formula, from runs.jsonl). Section 6:
relative errors of the elasticities at the median point (the truth and the formula's estimates from formula.jsonl, the spline's
from the records here).
"""

from __future__ import annotations

import numpy as np
from scipy.stats import chi2

import phase37 as P37
from phase37_cfdev import OUT, REC, key, read

SJ = OUT / "splinej.jsonl"  # experiments/phase37_splinej.py

HOLDS, TIE, DS = P37.HOLDS, P37.TIE, P37.DS
LEVELS = (0.05, 0.01, 1e-4)
NAMES = {"F": "procedure", "cf": "spline (its first step)", "T": "procedure, templates only", "T_sel": "templates only, verdict ignored",
         "tl": "translog with the control function", "cd": "Cobb-Douglas with the control function", "translog": "translog 2SLS",
         "loglin": "Cobb-Douglas 2SLS", "bma": "average over candidates by BIC", "naive": "formula ignoring endogeneity",
         "x2": "extended control function", "P": "GMM selection P", "sieve": "sieve", "adaptive": "adaptive sieve", "L": "procedure, lists only"}
NEW = ("T", "T_sel", "tl", "cd", "bma", "naive", "x2")


def joined() -> list[dict]:
    dev = {key(r): r for r in read(REC) if "error" not in r}
    sj = {key(r): r for r in read(SJ) if "error" not in r}
    runs = {P37.key(r): r for r in P37.P29.read(P37.OUT_DIR / "runs.jsonl") if "error" not in r}
    form = {P37.key(r): r for r in P37.P29.read(P37.OUT_DIR / "formula.jsonl") if "error" not in r}
    rows = []
    for r in P37.load(False):
        k = (r["d"], r["law"], r["n"], r["cell"], r["index"])
        if k in dev:
            q, u = dev[k], runs[k]
            r = dict(r, dev=q, sj=sj.get(k), pj=float(chi2.sf(u["sets"]["P"]["J"], max(u["K"] - u["sets"]["P"]["p"], 1))),
                     F_est=form[k]["F"]["est"], truth=form[k]["truth"])
            r["E"] = dict(r["E"], **{w: {m: (P37.INF if m == "error" and q[w].get(m) is None else q[w].get(m)) for m in P37.METRICS} for w in NEW})
            rows.append(r)
    return rows


def fmt(x) -> str:
    return "-" if x is None or not np.isfinite(x) else f"{x:.3f}"


def pvalue(r: dict, test: str) -> float:
    if test == "lm2":
        return r["dev"]["lm2"]["p"]
    return r["sj"]["p"] if r.get("sj") else float("nan")


def rule(r: dict, fallback: str, level: float | None, test: str = "lm2") -> str:
    """The estimator a three-way rule reports: the formula if the procedure reports one; otherwise `fallback` if the test
    (LM2, or "sj", the J test at the spline) rejects at `level` (always if level is None), else the spline."""
    if r["reported"]:
        return "F"
    if level is None or pvalue(r, test) < level:
        return fallback
    return "cf"


def rule_pj(r: dict, sj_level: float | None, pj_level: float | None, fallback: str = "P", on_report: str = "F") -> str:
    """`on_report` (the formula, or "bma") if the procedure reports a formula; otherwise `fallback` (P, or "bma") if the J test at
    the spline rejects at `sj_level` (always if None) and P's own J test does not reject at `pj_level` (no condition if None);
    otherwise the spline."""
    if r["reported"]:
        return on_report
    if (sj_level is None or (r.get("sj") and r["sj"]["p"] < sj_level)) and (pj_level is None or r["pj"] >= pj_level):
        return fallback
    return "cf"


# rules with the average over the candidates by BIC: (name, sj level, pj level, fallback, on report)
BMA_RULES = [("F_bma", None, None, "cf", "bma")] + [(f"{rep}#{fb}sj{sl:g}" + ("" if pl is None else f"&pj{pl:g}"), sl, pl, fb, rep)
                                                    for rep in ("F", "bma") for fb in ("bma",) for sl in (0.05, 0.01) for pl in (None, 0.05, 0.25)]


PJ_RULES = [(sl, pl) for sl in (0.05, 0.01, None) for pl in (0.01, 0.05, 0.10, 0.25, 0.50)]


def pj_name(sl, pl) -> str:
    return f"P#sj{'all' if sl is None else f'{sl:g}'}&pj{pl:g}"


def with_rules(R: list[dict]) -> list[dict]:
    out = []
    for r in R:
        E = dict(r["E"])
        for fb in ("P", "x2"):
            for lv in LEVELS:
                E[f"{fb}@{lv:g}"] = E[rule(r, fb, lv)]
            E[f"{fb}@all"] = E[rule(r, fb, None)]
            for lv in (0.05, 0.01):
                E[f"{fb}#sj{lv:g}"] = E[rule(r, fb, lv, "sj")] if r.get("sj") else {}
        for sl, pl in PJ_RULES:
            E[pj_name(sl, pl)] = E[rule_pj(r, sl, pl)] if (r.get("sj") or sl is None) else {}
        for name, sl, pl, fb, rep in BMA_RULES:
            E[name] = E[rule_pj(r, sl, pl, fb, rep)] if (r.get("sj") or sl is None) else {}
        out.append(dict(r, E=E))
    return out


def hit(lo, hi, t) -> bool | None:
    return None if not (np.isfinite(lo) and np.isfinite(hi)) else bool(lo <= t <= hi)


def spline_hits(r: dict) -> list[bool] | None:
    q, d = r["dev"], r["d"]
    if not r["defined"]:
        return None
    h = [hit(lo, hi, t) for lo, hi, t in zip(q["S"]["lo"][:d], q["S"]["hi"][:d], q["truth"][:d])]
    return None if any(x is None for x in h) else h


def proc_hits(r: dict) -> list[bool] | None:
    """The interval the procedure would give: the bootstrap of the formula when it reports one, otherwise the spline's."""
    if r["reported"]:
        return None if not r.get("hit_B") else r["hit_B"]["med"]
    return spline_hits(r)


def cover(R, f) -> str:
    h = [x for r in R for x in (f(r) or [])]
    return "-" if not h else f"{np.mean(h):.0%} ({sum(h)}/{len(h)})"


def report() -> None:
    R = with_rules(joined())
    dev = [r["dev"] for r in R]
    L = ["# Phase 37, development (post hoc): baselines with the control function, the test LM2, intervals for the spline", "",
         "Written by `experiments/phase37_cfdev.py --part report`. Computed after the results of Phase 37 were known, on its samples: "
         "a description that chooses what a later evaluation should test, not evidence. Errors: RMS of the estimate minus the law over "
         "the sample, divided by the sd of the law (\"function\"); RMS error of the elasticities over the interior points (\"elasticity\").", "",
         f"Samples joined: {len(R)} of 971. The refit selects the formula of the record in {sum(q['same'] for q in dev)}; the first step "
         f"is reproduced by the bootstrap's fit with the tuning held in {sum(q['cf_fixed_same'] for q in dev)}; the spline's function error "
         f"equals that of the record (to 1e-9) in {sum(abs(r['dev']['cf']['error'] - r['E']['cf']['error']) < 1e-9 for r in R)}.", ""]

    # 1 medians
    ests = ("F", "cf", "T", "T_sel", "tl", "translog", "cd", "loglin", "bma", "naive", "x2", "P", "sieve", "adaptive")
    for metric, what in (("error", "function"), ("elast_rms", "elasticity")):
        L += [f"## 1. Median {what} error", "", "| estimator | " + " | ".join(f"{g}, holds" for g in "ABC") + " | " + " | ".join(f"{g}, hfs" for g in "ABC") + " |",
              "|---|" + "---:|" * 6]
        for e in ests:
            L.append(f"| {NAMES[e]} | " + " | ".join(fmt(P37.med(P37.sub(R, cells, g), e, metric)) for cells in (HOLDS, ("hfs",)) for g in "ABC") + " |")
        L.append("")
    L += ["## 2. The procedure against the new baselines, where the condition holds", "",
          "Closer / farther (function error, by more than the tie), in the five cells where the condition holds; and the median "
          "error by d for groups A and B (the form of E6).", "",
          "| baseline | A | B | C | A d=1 | A d=2 | A d=3 | B d=1 | B d=2 | B d=3 |", "|---|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for e in ("T", "tl", "cd", "bma", "naive", "x2"):
        cl = [P37.closer(P37.sub(R, HOLDS, g), "F", e) for g in "ABC"]
        meds = [fmt(P37.med(P37.sub(R, HOLDS, g, (d,)), e)) for g in "AB" for d in DS]
        L.append(f"| {NAMES[e]} | " + " | ".join(f"{a}/{b}" for a, b, _ in cl) + " | " + " | ".join(meds) + " |")
    L.append("| procedure | - | - | - | " + " | ".join(fmt(P37.med(P37.sub(R, HOLDS, g, (d,)), "F")) for g in "AB" for d in DS) + " |")
    L.append("")

    # 3 LM2
    L += ["## 3. The test LM2 of the control-function condition", "", "Share of samples where LM2 rejects, by cell (all groups and d).", "",
          "| cell | samples | " + " | ".join(f"p < {lv:g}" for lv in LEVELS) + " |", "|---|---:|" + "---:|" * len(LEVELS)]
    for c in P37.CELLS:
        rs = [r for r in R if r["cell"] == c]
        L.append(f"| {c} | {len(rs)} | " + " | ".join(f"{np.mean([r['dev']['lm2']['p'] < lv for r in rs]):.0%}" for lv in LEVELS) + " |")
    L += ["", "By d, in the cells where the condition holds and in hfs:", "", "| d | holds, p < 0.05 | holds, p < 1e-4 | hfs, p < 0.05 | hfs, p < 1e-4 |", "|---|---:|---:|---:|---:|"]
    for d in DS:
        h, f = [r for r in R if r["d"] == d and r["cell"] in HOLDS], [r for r in R if r["d"] == d and r["cell"] == "hfs"]
        L.append(f"| {d} | " + " | ".join(f"{np.mean([r['dev']['lm2']['p'] < lv for r in rs]):.0%}" for rs in (h, f) for lv in (0.05, 1e-4)) + " |")
    L += ["", "Where the procedure reports no formula: the share where LM2 rejects at 1e-4.", "",
          "| | A | B | C |", "|---|---:|---:|---:|"]
    for cells, name in ((HOLDS, "holds"), (("hfs",), "hfs")):
        L.append(f"| {name} | " + " | ".join((lambda rs: f"{np.mean([r['dev']['lm2']['p'] < 1e-4 for r in rs]):.0%} of {len(rs)}" if rs else "-")(
            [r for r in P37.sub(R, cells, g) if not r["reported"]]) for g in "ABC") + " |")
    L.append("")

    # 3b the J test at the spline
    Rs = [r for r in R if r.get("sj")]
    if Rs:
        L += ["### The J test at the spline", "", f"`symiv.cfcheck.spline_j` (records of experiments/phase37_splinej.py, {len(Rs)} samples): the share that rejects; "
              "\"naive\": the same statistic with the first stage taken as known.", "",
              "| cell | samples | p < 0.05 | p < 0.01 | naive, p < 0.05 |", "|---|---:|---:|---:|---:|"]
        for c in P37.CELLS:
            rs = [r for r in Rs if r["cell"] == c]
            L.append(f"| {c} | {len(rs)} | " + " | ".join(f"{np.mean([r['sj'][k] < lv for r in rs]):.0%}" for k, lv in (("p", 0.05), ("p", 0.01), ("naive_p", 0.05))) + " |")
        L += ["", "By d and group, p < 0.05:", "", "| | " + " | ".join(f"{g}, d={d}" for g in "ABC" for d in DS) + " |", "|---|" + "---:|" * 9]
        for cells, name in ((HOLDS, "holds"), (("hfs",), "hfs")):
            L.append(f"| {name} | " + " | ".join((lambda rs: f"{np.mean([r['sj']['p'] < 0.05 for r in rs]):.0%}" if rs else "-")(
                [r for r in P37.sub(Rs, cells, g, (d,))]) for g in "ABC" for d in DS) + " |")
        L += ["", "Where the procedure reports no formula, the share where it rejects at 5%:", "", "| | A | B | C |", "|---|---:|---:|---:|"]
        for cells, name in ((HOLDS, "holds"), (("hfs",), "hfs")):
            L.append(f"| {name} | " + " | ".join((lambda rs: f"{np.mean([r['sj']['p'] < 0.05 for r in rs]):.0%} of {len(rs)}" if rs else "-")(
                [r for r in P37.sub(Rs, cells, g) if not r["reported"]]) for g in "ABC") + " |")
        L.append("")

    # 4 three-way rules
    L += ["## 4. Candidate rules with three outcomes", "",
          "The formula if the procedure reports one; otherwise the fallback (P, the GMM selection on the instruments' moments, or x2, the "
          "extended control function) if LM2 rejects at the level, otherwise the spline. \"all\": the fallback whenever no formula is "
          "reported. Median function error and, in brackets, median elasticity error.", "",
          "| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs |", "|---|---:|---:|---:|---:|---:|---:|"]
    sjrules = [(f"{fb}#sj{lv:g}", f"{fb} if spline J p < {lv:g}") for fb in ("P", "x2") for lv in (0.05, 0.01)] if any(r.get("sj") for r in R) else []
    pjrules = [(pj_name(sl, pl), f"P if {'no formula' if sl is None else f'spline J p < {sl:g}'} and P's J p >= {pl:g}") for sl, pl in PJ_RULES]
    for e, name in [("F", "procedure (formula or spline)")] + [(f"{fb}@{lv}", f"{fb} if LM2 p < {lv}") for fb in ("P", "x2") for lv in [f"{x:g}" for x in LEVELS] + ["all"]] + sjrules + pjrules:
        e = e.replace("@all", "@all")
        L.append(f"| {name if not name.endswith('< all') else name.replace(' if LM2 p < all', ' whenever no formula')} | " + " | ".join(
            f"{fmt(P37.med(P37.sub(R, cells, g), e))} ({fmt(P37.med(P37.sub(R, cells, g), e, 'elast_rms'))})" for cells in (HOLDS, ("hfs",)) for g in "ABC") + " |")
    L += ["", "How often each rule with P's J falls back on P (share of all samples of the block), and the share where P's own J test rejects at 5%:", "",
          "| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs |", "|---|---:|---:|---:|---:|---:|---:|"]
    for sl, pl in PJ_RULES:
        L.append(f"| {pj_name(sl, pl)} | " + " | ".join((lambda rs: f"{np.mean([rule_pj(r, sl, pl) == 'P' for r in rs]):.0%}" if rs else "-")(
            [r for r in P37.sub(R, cells, g) if r.get("sj") or sl is None]) for cells in (HOLDS, ("hfs",)) for g in "ABC") + " |")
    L.append("| P's J rejects at 5% | " + " | ".join(f"{np.mean([r['pj'] < 0.05 for r in P37.sub(R, cells, g)]):.0%}" for cells in (HOLDS, ("hfs",)) for g in "ABC") + " |")
    L += ["", "How often each rule gives a formula (the procedure's, or P's on the fallback) farther than 0.2 from the law (function "
          "error), as a share of all samples of the block; and, in the last two columns, the median function error of the rule over "
          "the samples of C in hfs relative to the spline's, and over A and B in hfs relative to the procedure's.", "",
          "| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs | C hfs: rule / spline | A+B hfs: rule / procedure |",
          "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]

    def far(rs, sl, pl):
        out = [rule_pj(r, sl, pl) for r in rs]
        return f"{np.mean([o in ('F', 'P') and r['E'][o]['error'] > P37.WITHIN for o, r in zip(out, rs)]):.0%}" if rs else "-"

    for sl, pl in PJ_RULES:
        e = pj_name(sl, pl)
        blk = [[r for r in P37.sub(R, cells, g) if r.get("sj") or sl is None] for cells in (HOLDS, ("hfs",)) for g in "ABC"]
        c_h, ab_h = [r for r in P37.sub(R, ("hfs",), "C") if r.get("sj") or sl is None], [r for r in P37.sub(R, ("hfs",), "AB") if r.get("sj") or sl is None]
        L.append(f"| {e} | " + " | ".join(far(rs, sl, pl) for rs in blk) + f" | {fmt(P37.med(c_h, e) / P37.med(c_h, 'cf')) if c_h else '-'} | "
                 f"{fmt(P37.med(ab_h, e) / P37.med(ab_h, 'F')) if ab_h else '-'} |")
    L += ["", "Rules with the average over the candidates by BIC (\"bma\"): F_bma reports the average where the procedure reports a "
          "formula and the spline elsewhere; \"F#bmasj...\" falls back on the average, \"bma#bmasj...\" also reports the average where the "
          "procedure reports a formula. Median function error, (elasticity error), and in the last two columns closer/farther than "
          "the procedure over A and B, where the condition holds and in hfs.", "",
          "| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs | vs F, AB holds | vs F, AB hfs |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for name, sl, pl, fb, rep in BMA_RULES:
        blk = [[r for r in P37.sub(R, cells, g) if r.get("sj") or sl is None] for cells in (HOLDS, ("hfs",)) for g in "ABC"]
        ab = [[r for r in P37.sub(R, cells, "AB") if r.get("sj") or sl is None] for cells in (HOLDS, ("hfs",))]
        L.append(f"| {name} | " + " | ".join(f"{fmt(P37.med(rs, name))} ({fmt(P37.med(rs, name, 'elast_rms'))})" if rs else "-" for rs in blk) + " | "
                 + " | ".join("{}/{}".format(*P37.closer(rs, name, "F")[:2]) if rs else "-" for rs in ab) + " |")
    L.append("")

    # 5 intervals
    L += ["## 5. Intervals for the spline and for what the procedure reports", "",
          "Nominal 95% intervals for the elasticities at the median point. Spline: the pairs bootstrap with the tuning held. "
          "Procedure: the bootstrap of the formula (Phase 37) where a formula is reported, the spline's interval otherwise.", "",
          "| | spline, all samples | spline, where no formula | procedure |", "|---|---|---|---|"]
    for cells, name in ((HOLDS, "holds"), (("hfs",), "hfs")):
        for g in "ABC":
            rs = P37.sub(R, cells, g)
            L.append(f"| {g}, {name} | {cover(rs, spline_hits)} | {cover([r for r in rs if not r['reported']], spline_hits)} | {cover(rs, proc_hits)} |")
    rs = P37.sub(R, HOLDS)
    L.append(f"| all groups, holds | {cover(rs, spline_hits)} | {cover([r for r in rs if not r['reported']], spline_hits)} | {cover(rs, proc_hits)} |")
    L += ["", "By cell (all groups, the spline's interval in every sample):", "", "| cell | coverage | median length |", "|---|---|---:|"]
    for c in P37.CELLS:
        rs = [r for r in R if r["cell"] == c]
        lens = [np.mean(np.subtract(r["dev"]["S"]["hi"][: r["d"]], r["dev"]["S"]["lo"][: r["d"]])) for r in rs if np.all(np.isfinite(r["dev"]["S"]["lo"]))]
        L.append(f"| {c} | {cover(rs, spline_hits)} | {fmt(float(np.median(lens)) if lens else float('nan'))} |")
    L.append("")
    # 6 relative errors of the elasticities at the median point
    L += ["## 6. Relative errors of the elasticities at the median point", "",
          "|estimate - truth| / |truth| for each regressor at the median point (the vector of the medians of the regressors), over the "
          "samples where the point is defined. Procedure: the formula's estimate where it reports one, the spline's otherwise. Median, "
          "and in brackets the share within 10%; absolute errors for comparison.", "",
          "| block | values | procedure, relative | spline, relative | procedure, absolute | spline, absolute |", "|---|---:|---|---|---:|---:|"]

    def rel(rs, which):
        out = []
        for r in rs:
            d = r["d"]
            if not r["defined"]:
                continue
            est = (r["F_est"] if (which == "F" and r["reported"]) else r["dev"]["S"]["est"])[:d]
            for e, t in zip(est, r["truth"][:d]):
                if e is not None and np.isfinite(e) and abs(t) > 0:
                    out.append((abs(e - t) / abs(t), abs(e - t)))
        return np.array(out).reshape(-1, 2)

    for cells, name in ((HOLDS, "holds"), (("hfs",), "hfs")):
        for g in "ABC":
            rs = P37.sub(R, cells, g)
            a, b = rel(rs, "F"), rel(rs, "cf")
            L.append(f"| {g}, {name} | {len(a)} | {np.median(a[:, 0]):.3f} ({np.mean(a[:, 0] <= 0.1):.0%}) | {np.median(b[:, 0]):.3f} ({np.mean(b[:, 0] <= 0.1):.0%}) | "
                     f"{np.median(a[:, 1]):.3f} | {np.median(b[:, 1]):.3f} |")
    L.append("")
    secs = np.array([q["secs"]["total"] for q in dev])
    L += [f"Compute: {secs.sum() / 3600:.1f} worker-hours, median {np.median(secs):.0f} s per sample.", ""]
    (OUT / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
