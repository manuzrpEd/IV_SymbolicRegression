"""Phase 12 report: the tables of the confirmatory evaluation (`phase12.py --part report` -> phase12/summary.md).

Written and committed while the searches were running and before any of their results had been read; the
comparisons are those listed in the docstring of `phase12.py`.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np
from phase2_report import wilson
from phase4_report import mcnemar
from phase12 import ARM_SETS, ARMS_FILE, FRESH_DESIGNS, FRESH_LAWS, HELD_LAWS, RANDOM_DESIGNS, REPORT, key, random_laws, read
from scipy.stats import chi2

ARM_LABEL = {"c": "(c) plain + templates", "a": "(a) all four", "b": "(b) templates only", "f": "(f) library + templates",
             "e": "(e) distilled + templates", "p": "(p) plain front only"}
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def rec_of(rs, arm, field="recovered"):
    return [bool(r["arms"][arm][field]) if arm in r["arms"] else False for r in rs]


def rate(xs) -> str:
    xs = list(xs)
    return wilson(int(sum(xs)), len(xs)) if xs else "–"


def q(xs, p=50) -> str:
    xs = [x for x in xs if x is not None]
    if not xs:
        return "–"
    v = float(np.percentile(np.where(np.isfinite(xs), xs, 1e9), p))
    return "inf" if v >= 1e8 else f"{v:.3f}"


def test_pick(r, members, rule="simplest"):
    K = r["K"]
    pool = [c for c in r["candidates"] if members & set(c["sets"]) and np.isfinite(c["J"]) and K - c["p"] > 0]
    keep = [c for c in pool if c["J"] <= chi2.ppf(0.95, K - c["p"])]
    if not keep:
        return None
    if rule == "simplest":
        return min(keep, key=lambda c: (c["p"], c["nodes"], c["J"]))
    return max(keep, key=lambda c: chi2.sf(c["J"], K - c["p"]))


def report() -> None:
    rows = [r for r in read(ARMS_FILE) if "error" not in r]
    errors = [r for r in read(ARMS_FILE) if "error" in r]
    rows = list({key(r): r for r in rows}.values())
    laws = {law["name"]: law for law in random_laws()}
    out: list[str] = []
    w = out.append

    def cells_of(grid):
        rs = [r for r in rows if r["grid"] == grid]
        by = defaultdict(list)
        for r in rs:
            by[(r["law"], r["design"])].append(r)
        return rs, by

    one = [r for r in rows if r["d"] == 1]
    menu = [r for r in one if r["grid"] == "fresh"]
    off = [r for r in one if r["grid"] in ("held", "random")]
    two = [r for r in rows if r["d"] == 2]

    w("# Phase 12: confirmatory evaluation\n")
    w(f"{len(rows)} runs analysed ({len(errors)} errors): fresh {sum(r['grid'] == 'fresh' for r in rows)}, "
      f"held {sum(r['grid'] == 'held' for r in rows)}, random {sum(r['grid'] == 'random' for r in rows)}. n = 2,000; seeds from 100.\n")

    w("## 1. The random laws\n")
    w("| Law | Formula | Constants | Nodes | sd on the D1 regressor | On the menu |")
    w("|---|---|---|---|---|---|")
    for law in laws.values():
        w(f"| {law['name']} | `{law['expr']}` | {law['constants']} | {law['nodes']} | {law['sd']:.2f} | {', '.join(law['on_menu']) or 'no'} |")
    w("")

    def arm_table(title, groups, arms, field="recovered"):
        w(f"### {title}\n")
        w("| Runs | n | " + " | ".join(ARM_LABEL[a] for a in arms) + " |")
        w("|---|---|" + "---|" * len(arms))
        for name, rs in groups:
            if rs:
                w(f"| {name} | {len(rs)} | " + " | ".join(rate(rec_of(rs, a, field)) if any(a in r["arms"] for r in rs) else "–" for a in arms) + " |")
        w("")

    def paired(title, rs):
        w(f"- {title} (n = {len(rs)}): " + "; ".join(
            f"c against {b}: {mcnemar(rec_of(rs, 'c'), rec_of(rs, b))}" for b in ("a", "b", "f", "e")))

    arms1 = ["c", "a", "b", "f", "e", "p"]
    w("## 2. Recovery of the form (primary outcome), one regressor\n")
    groups = [("Laws of the menu (fresh)", menu), ("Laws off the menu (held + random)", off),
              ("  held-out laws of Phase 9", [r for r in off if r["grid"] == "held"]),
              ("  random laws", [r for r in off if r["grid"] == "random"]), ("All one-regressor runs", one)]
    arm_table("By group", groups, arms1)
    w("Paired comparisons (runs recovered only by the first / only by the second, exact two-sided p):\n")
    for name, rs in groups:
        if rs:
            paired(name.strip(), rs)
    w("")
    _, by = cells_of("fresh")
    arm_table("Fresh runs by design", [(d, [r for r in menu if r["design"] == d]) for d in FRESH_DESIGNS], arms1)
    arm_table("Fresh runs by law", [(law, [r for r in menu if r["law"] == law]) for law in FRESH_LAWS if law != "cobb_douglas"], arms1)
    arm_table("Fresh runs by law and design", [(f"{law} {d}", by.get((law, d), [])) for law in FRESH_LAWS if law != "cobb_douglas" for d in FRESH_DESIGNS], arms1)
    arm_table("Held-out laws (D1)", [(law, [r for r in off if r["law"] == law]) for law in HELD_LAWS], arms1)
    arm_table("Random laws by design", [(d, [r for r in off if r["grid"] == "random" and r["design"] == d]) for d in RANDOM_DESIGNS], arms1)
    arm_table("Random laws by law", [(f"{n} `{laws[n]['expr']}`", [r for r in off if r["law"] == n]) for n in laws], arms1)

    w("## 3. The two-regressor law (no templates, no library path)\n")
    arm_table("Recovery", [(d, [r for r in two if r["design"] == d]) for d in FRESH_DESIGNS] + [("All", two)], ["p", "a", "e"])
    if two:
        w(f"Plain front (p) against plain + distilled (a): {mcnemar(rec_of(two, 'p'), rec_of(two, 'a'))}\n")

    w("## 4. Secondary outcome: the exact form with any number of constants\n")
    arm_table("By group", groups, arms1, "exact")
    arm_table("Coverage: a candidate of the arm has the form (recovery criterion)", groups, arms1, "coverage")

    w("## 5. Secondary outcome: the error of the selected function\n")
    w("RMS(f_hat − f0) / sd(f0) in the sample; the sieve column is the sieve-2SLS curve of the same run.\n")

    def err_table(title, groups, field):
        w(f"### {title}\n")
        w("| Runs | n | " + " | ".join(f"{ARM_LABEL[a]} median" for a in ("c", "a", "b", "f")) + " | sieve median | "
          + " | ".join(f"{a} 90th pct" for a in ("c", "a", "b", "f")) + " | sieve 90th pct | c within 0.1 sd | sieve within 0.1 sd | c below sieve |")
        w("|---|---|" + "---|" * 13)
        for name, rs in groups:
            if not rs:
                continue
            e = {a: [r["arms"][a][field] for r in rs if a in r["arms"]] for a in ("c", "a", "b", "f")}
            sv = [(r.get("sieve") or {}).get(field) for r in rs]
            pairs = [(r["arms"]["c"][field], (r.get("sieve") or {}).get(field)) for r in rs if "c" in r["arms"] and (r.get("sieve") or {}).get(field) is not None]
            w(f"| {name} | {len(rs)} | " + " | ".join(q(e[a]) for a in e) + f" | {q(sv)} | " + " | ".join(q(e[a], 90) for a in e)
              + f" | {q(sv, 90)} | {rate(x < 0.1 for x in e['c'])} | {rate(x < 0.1 for x in sv if x is not None)} | {rate(a < b for a, b in pairs)} |")
        w("")

    err_groups = groups + [(f"  random, {d}", [r for r in off if r["grid"] == "random" and r["design"] == d]) for d in RANDOM_DESIGNS] \
        + [(f"  fresh, {d}", [r for r in menu if r["design"] == d]) for d in FRESH_DESIGNS]
    err_table("In the sample", err_groups, "rel_error")
    err_table("On the extrapolation grid (beyond the 99th percentile, to three times it)", err_groups, "extrap_error")
    err_table("Random laws, in the sample, by law", [(n, [r for r in off if r["law"] == n]) for n in laws], "rel_error")

    w("## 6. A menu with a specification test in place of the criterion\n")
    w("| Runs | n | (c) | (b) templates, criterion | Menu + test, simplest not rejected | Menu + test, highest p-value | Menu: every form rejected |")
    w("|---|---|---|---|---|---|---|")
    for name, rs in groups:
        if rs:
            picks = [test_pick(r, ARM_SETS["b"]) for r in rs]
            picks2 = [test_pick(r, ARM_SETS["b"], "pvalue") for r in rs]
            w(f"| {name} | {len(rs)} | {rate(rec_of(rs, 'c'))} | {rate(rec_of(rs, 'b'))} | {rate(bool(c and c['recovered']) for c in picks)} | "
              f"{rate(bool(c and c['recovered']) for c in picks2)} | {rate(c is None for c in picks)} |")
    w("")

    w("## 7. The report of the primary method\n")
    w("| Runs | n | Verdict | Runs | Form recovered | Within 0.1 sd of the law | Median error | True form among the candidates |")
    w("|---|---|---|---|---|---|---|---|")
    for name, rs in groups + [("Two regressors", two)]:
        for v in ("identified", "weakly identified", "rejected"):
            sub = [r for r in rs if r.get("diagnostic", {}).get("verdict") == v]
            if sub:
                a = sub[0]["diagnostic"]["arm"]
                sel = [r["arms"][r["diagnostic"]["arm"]] for r in sub]
                w(f"| {name} | {len(rs)} | {VERDICT[v]} | {len(sub)} | {rate(s['recovered'] for s in sel)} | {rate(s['rel_error'] < 0.1 for s in sel)} | "
                  f"{q([s['rel_error'] for s in sel])} | {rate(r['arms'][a]['coverage'] for r in sub)} |")
    w("")
    nocov = [r for r in one if "c" in r["arms"] and not r["arms"]["c"]["coverage"]]
    w(f"Runs in which no candidate of the primary method has the form: {len(nocov)}; reported concordant "
      f"{rate(r['diagnostic']['verdict'] == 'identified' for r in nocov)}, of which within 0.1 sd of the law "
      f"{rate(r['arms']['c']['rel_error'] < 0.1 for r in nocov if r['diagnostic']['verdict'] == 'identified')}.")
    cov = [r for r in one if "c" in r["arms"] and r["arms"]["c"]["coverage"]]
    w(f"Runs in which a candidate has the form: {len(cov)}; the confidence set contains a formula with the true form in "
      f"{rate(r['diagnostic']['truth_in_set'] for r in cov)}.\n")

    w("## 8. Search time and candidates\n")
    t = [r["times"] for r in rows if r.get("times")]
    w(f"Median seconds per run: plain search {q([x.get('plain') for x in t])}, distilled search {q([x.get('distill') for x in t])}; "
      f"scoring {q([r['secs']['score'] for r in rows])}, report {q([r['secs']['S'] for r in rows])}.")
    w("Median number of candidates: " + ", ".join(f"{a} {q([r['arms'][a]['n_candidates'] for r in rows if a in r['arms']])}" for a in arms1) + ".\n")

    REPORT.write_text("\n".join(out), encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} runs)")
