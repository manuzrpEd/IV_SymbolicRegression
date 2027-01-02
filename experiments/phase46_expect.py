"""Phase 46: the expectations of `phase46.py`, scored from its records.

    python experiments/phase46_expect.py [--trial]      # -> phase46/expectations.md

The expectations are those of `phase46.EXPECTATIONS`; this file only reads what `phase46.facts` computes from the
records. With --trial the same lines are applied to the records of the trials: a test of this file.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

LEVEL_MAX = 8.0  # "at the level": a rejection rate of at most 8% (nominal 5%)
TRUE = (("addlog", "addlog"), ("addlog", "translog"), ("translog", "translog"))  # (truth, form)
N_BIG = 32000


def verdict(ok) -> str:
    return "not scored (no record)" if ok is None else ("MET" if ok else "NOT MET")


def main() -> None:
    import phase46 as P

    ap = argparse.ArgumentParser()
    ap.add_argument("--trial", action="store_true")
    a = ap.parse_args()
    od = P.out_dir(a.trial)
    F = P.facts(a.trial)
    L = ["# Phase 46: the expectations, scored", "", f"From the records in `{od.name}` by `experiments/phase46_expect.py{' --trial' if a.trial else ''}`.", ""]

    def add(name: str, ok, detail: str) -> None:
        L.append(f"**{name}**: {verdict(ok)}. {detail}")
        L.append("")

    def lf(truth: str, form: str, err: str, rule: str = "gc", stat: str = "lf", n: int = N_BIG):
        c = F["size"].get(f"{truth}|{n}|{err}")
        d = None if not c else c["rules"].get(rule, {}).get("forms", {}).get(form, {}).get(stat)
        return None if not d or not d["n"] else d["rate"]

    def every(vals: list, test) -> bool | None:
        return None if any(v is None for v in vals) or not vals else all(test(v) for v in vals)

    fmt = lambda vals: ", ".join("-" if v is None else f"{v:.1f}" for v in vals)  # noqa: E731

    # SIZE
    v = [lf(t, f, "exact") for t, f in TRUE]
    add("S1", every(v, lambda x: x <= LEVEL_MAX), f"Exact errors, n = {N_BIG:,}, lack of fit of the three true forms: {fmt(v)}%.")
    v = [lf(t, f, "pair") for t, f in TRUE]
    add("S2", every(v, lambda x: x > 10), f"Pair errors: {fmt(v)}%.")
    v = [lf("addlog", f, "indep") for f in P.FORMS]
    add("S3", every(v, lambda x: x <= LEVEL_MAX), f"Indep errors, additive truth: {fmt(v)}%; lin errors: {fmt([lf('addlog', f, 'lin') for f in P.FORMS])}%.")
    v = [lf("addlog", "addlog", e, stat="lfv") for e in ("exact", "indep", "pair")]
    add("S4", every(v, lambda x: True) and v[0] <= LEVEL_MAX and v[1] <= LEVEL_MAX and v[2] > 50, f"LFv at the additive form under exact, indep, pair errors: {fmt(v)}%.")
    v = [lf(t, f, "pair", rule="hh") for t, f in TRUE]
    add("S5", every(v, lambda x: x > LEVEL_MAX), f"Pair errors, rule hh: {fmt(v)}%; rule gh: {fmt([lf(t, f, 'pair', rule='gh') for t, f in TRUE])}%; rule hc: {fmt([lf(t, f, 'pair', rule='hc') for t, f in TRUE])}%.")
    moves, worst = [], (0.0, "")
    for cell, c in F["size"].items():
        for form, d in c["rules"]["gc"]["forms"].items():
            for s in ("lf_c", "lf_t6", "lf_nom"):
                if d["lf"]["n"] and d[s]["n"]:
                    m = abs(d[s]["rate"] - d["lf"]["rate"])
                    moves.append(m)
                    worst = max(worst, (m, f"{cell} {form} {s}"))
    add("S6", None if not moves else max(moves) < 1.0, f"Largest move of the rejection rate by a variant: {worst[0]:.1f} points ({worst[1]}).")
    gaps, worst = [], (0.0, "")
    for cell, c in F["size"].items():
        for form, d in c["rules"]["gc"]["forms"].items():
            if d["lf_mult"]["n"]:
                g = abs(d["lf_mult"]["rate"] - d["lf_chi_sub"]["rate"])
                gaps.append(g)
                worst = max(worst, (g, f"{cell} {form}: multiplier {d['lf_mult']['rate']:.1f}, chi-squared {d['lf_chi_sub']['rate']:.1f}"))
    add("S7", None if not gaps else max(gaps) <= 2.5, f"Largest gap: {worst[0]:.1f} points ({worst[1]}).")

    # POLY
    def cells(n: int) -> dict:
        return {k.split("|")[0]: c for k, c in F["poly"].items() if not k.startswith("cover") and k.endswith(f"|{n}")}

    def below(c: dict, k: str) -> bool:
        r = c["ratio"][k]
        return r["hi"] is not None and r["hi"] < 1

    def above(c: dict, k: str) -> bool:
        r = c["ratio"][k]
        return r["lo"] is not None and r["lo"] > 1

    c2 = cells(2000)
    if c2:
        nb, na = sum(below(c, "s/aic5") for c in c2.values()), sum(above(c, "s/aic5") for c in c2.values())
        nb3, na3 = sum(below(c, "s/pli_aic") for c in c2.values()), sum(above(c, "s/pli_aic") for c in c2.values())
        add("P1", nb >= 8 and na <= 3, f"Of {len(c2)} truths at n = 2,000 the procedure with the searches is below the AIC polynomial with cap five in {nb} and above it in {na} (cap three on the same records: {nb3} and {na3}).")
        cv = F["poly"].get("cover2000|new", {})
        add("P2", None if not cv or not cv["aic5"]["n"] else cv["aic5"]["rate"] >= 80, f"Coverage over the new truths: cap five {P.show(cv['aic5'])}, cap three {P.show(cv['pli_aic'])}, I with the searches {P.show(cv['s'])}.")
        nm = sum(below(c, "s/mma5") for c in c2.values())
        add("P3", nm >= 6, f"Below the Mallows average with cap five in {nm} of {len(c2)} truths; above it in {sum(above(c, 's/mma5') for c in c2.values())}.")
    else:
        for k in ("P1", "P2", "P3"):
            add(k, None, "")
    c8 = cells(8000).get("translog")
    add("P4", None if not c8 or c8["ratio"]["s/aic5"]["ratio"] is None else c8["ratio"]["s/aic5"]["ratio"] > 1.10, "" if not c8 else f"Translog, n = 8,000: {P.rshow(c8['ratio']['s/aic5'])} (cap three: {P.rshow(c8['ratio']['s/pli_aic'])}).")

    # B399
    b = F["b399"].get("all")
    if b and b["399"]["I"]["n"]:
        fall = {k: b["99"][k]["rate"] - b["399"][k]["rate"] for k in ("I", "lasso", "pli_aic", "aic5")}
        add("B1", abs(fall["I"]) <= 2.5 and fall["I"] - fall["lasso"] <= 1.5, f"Fall of coverage from 99 to 399 resamples: I {fall['I']:.1f} points, post-lasso {fall['lasso']:.1f}, AIC polynomial cap three {fall['pli_aic']:.1f}, cap five {fall['aic5']:.1f}.")
        add("B2", b["399"]["I"]["rate"] >= 85, f"Coverage of I with 399 resamples: {P.show(b['399']['I'])}; with 99: {P.show(b['99']['I'])}.")
    else:
        add("B1", None, "")
        add("B2", None, "")

    # NGRID
    def le(d: dict, k: str) -> bool:
        return d["ratio"][k]["ratio"] is not None and d["ratio"][k]["ratio"] <= 1

    g4, g8 = F["ngrid"].get("4000"), F["ngrid"].get("8000")
    add("N1", None if not g4 else sum(le(d, "aic5") for d in g4["truths"].values()) >= 8, "" if not g4 else f"n = 4,000: at most the AIC polynomial with cap five in {sum(le(d, 'aic5') for d in g4['truths'].values())} of {len(g4['truths'])} truths.")
    add("N2", None if not g8 else sum(le(d, "aic5") for d in g8["truths"].values()) >= 5, "" if not g8 else f"n = 8,000: in {sum(le(d, 'aic5') for d in g8['truths'].values())} of {len(g8['truths'])} truths.")
    n3 = None if not g4 else sum(d["ratio"]["lasso"]["lo"] is not None and d["ratio"]["lasso"]["lo"] > 1 for d in g4["truths"].values())
    add("N3", None if n3 is None else n3 <= 2, "" if n3 is None else f"n = 4,000: above the post-lasso in {n3} truths.")
    cov = [g["cover"]["I"] for g in (g4, g8) if g]
    add("N4", None if len(cov) < 2 else all(c["rate"] >= 85 for c in cov), "Coverage of I: " + "; ".join(P.show(c) for c in cov) + ".")

    # RANK
    rk = F["rank"]
    tl = rk.get("translog|8000")
    for name, v in (("R1", "until5"), ("R2", "templ")):
        add(name, None if not tl or tl[v]["to_aic3"]["ratio"] is None else tl[v]["to_aic3"]["ratio"] <= 1.10,
            "" if not tl else f"Translog, n = 8,000: {v} / AIC polynomial {P.rshow(tl[v]['to_aic3'])}; D / AIC polynomial {P.rshow(tl['D']['to_aic3'])}.")
    worst = [(c[v]["to_D"]["ratio"], k, v) for k, c in rk.items() if k != "translog|8000" for v in ("until5", "templ") if c[v]["to_D"]["ratio"] is not None]
    add("R3", None if not worst else max(worst)[0] <= 1.05, "" if not worst else f"Largest ratio to D in the other cells: {max(worst)[0]:.2f} ({max(worst)[2]}, {max(worst)[1]}).")

    # SURVS
    sv = F["survs"].get("hh|8000")
    if sv:
        worse = [b_ for b_, d in sv["bench"].items() if d["s_to_aic"]["ratio"] is not None and d["s_to_aic"]["ratio"] > 1]
        add("V1", None if all(d["s_to_aic"]["ratio"] is None for d in sv["bench"].values()) else len(worse) >= 3,"With the searches / AIC polynomial by benchmark: " + "; ".join(f"{b_} {P.rshow(d['s_to_aic'])} (no search {P.rshow(d['ns_to_aic'])})" for b_, d in sv["bench"].items()) + ".")
    else:
        add("V1", None, "")

    # TUNE
    p = F["tune"].get("p45")
    if p and p.get("at") and p["range"] is not None:
        add("T1", len(p["chosen"]) >= 2 and p["range"] >= 0.10, f"Tunings chosen by {p['n_seeds']} fold seeds: {p['chosen']} (the fold seeds of Phase 45's arms: {p['phase45']}); range of the difference over them: {p['range']:.2f} points a year.")
        add("T2", p["max_abs"] < 0.25, f"Largest absolute difference at a tuning chosen: {p['max_abs']:.2f} points a year.")
    else:
        add("T1", None, "")
        add("T2", None, "")

    L += ["## Checks", ""] + [f"- {k}: {P.show(v)} of {v['n']}" for k, v in F["checks"].items()]
    (od / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {od / 'expectations.md'}")


if __name__ == "__main__":
    main()
