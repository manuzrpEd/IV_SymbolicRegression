"""Phase 41: the expectations of the specification (the docstring of `phase41.py`) scored from the records only.

    python experiments/phase41_expect.py [--trial]      # -> phase41/expectations.md

Written after the specification was committed and before the design had produced a full cell; it computes what the
specification defines and decides nothing. An expectation whose records are missing is printed as "not yet".
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).parent / "phase41"
SAMPLES = ("E95", "BDP", "SHIW")
D, I = "G5_u2", "B5_u2"
IN_CLASS = [(s, t) for s in SAMPLES for t in ("wl", "quad", "lib")]


def read(p: Path) -> list[dict]:
    if not p.exists():
        return []
    out = []
    for line in p.read_text(encoding="utf-8").splitlines():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        if "error" not in r:
            out.append(r)
    return out


def main(trial: bool) -> None:
    od = OUT / "trial" if trial else OUT
    R, A = read(od / "mc.jsonl"), read(od / "app.jsonl")
    cell = lambda s, t, v="base", arm="ns": [r for r in R if (r["sample"], r["truth"], r["variant"]) == (s, t, v) and arm in r["arms"]]  # noqa: E731

    def med(rs, name, what, arm="ns"):
        v = [r["arms"][arm]["est"][name]["E"][what] for r in rs if r["arms"][arm]["est"][name]["E"][what] is not None]
        return float(np.median(v)) if v else float("nan")

    def cover(rs, ci, idx, arm="ns"):
        """(hits, n): an interval counts once; with several indices the hits are averaged over them."""
        h = []
        for r in rs:
            c = r["arms"][arm].get("ci", {}).get(ci)
            if not c or "lo" not in c or any(c["lo"][j] is None or c["hi"][j] is None for j in idx):
                continue
            h.append(np.mean([c["lo"][j] <= r["truth_f"][j] <= c["hi"][j] for j in idx]))
        return (float(np.sum(h)), len(h))

    def length(rs, ci, j=4, arm="ns"):
        v = [c["hi"][j] - c["lo"][j] for r in rs if (c := r["arms"][arm].get("ci", {}).get(ci)) and "lo" in c and c["lo"][j] is not None and c["hi"][j] is not None]
        return float(np.median(v)) if v else float("nan")

    def rate(rs, f):
        return float(np.mean([f(r) for r in rs])) if rs else float("nan")

    pct = lambda h, n: "-" if not n else f"{h:.0f} of {n} ({100 * h / n:.1f}%)"  # noqa: E731
    L = ["# Phase 41: the expectations", "", f"Written by `experiments/phase41_expect.py` from {len(R)} replications and {len(A)} units of the application"
         + (" of the TRIAL (a test of the code)." if trial else "."), ""]

    def verdict(name: str, met, detail: str) -> None:
        L.append(f"- **{name}**: {'not yet' if met is None else 'met' if met else 'NOT met'}. {detail}")

    have = lambda cells, v="base": all(cell(s, t, v) for s, t in cells)  # noqa: E731

    # E1
    cells = [(s, t) for s in SAMPLES for t in ("wl", "quad")]
    rows = [(s, t, rate(cell(s, t), lambda r, t=t: r["arms"]["ns"]["est"][t]["t"]["u2"][2] < 0.05), rate(cell(s, t), lambda r, t=t: r["arms"]["ns"]["est"][t]["t"]["J"][2] < 0.05)) for s, t in cells]
    ok_l, ok_j = sum(0.02 <= a <= 0.09 for *_, a, _ in rows), sum(0.02 <= b <= 0.10 for *_, b in rows)
    verdict("E1", (ok_l >= 5 and ok_j >= 5) if have(cells) else None, "true form rejected (lack of fit u2 / J): " + "; ".join(f"{s} {t} {a:.3f} / {b:.3f}" for s, t, a, b in rows) + f". In band: {ok_l} and {ok_j} of 6.")
    # E2
    a = [rate(cell(s, "wl"), lambda r: r["arms"]["ns"]["lof_df"]["cv"] == 0) for s in ("E95", "BDP")]
    b = rate([r for r in R if "ns" in r["arms"]], lambda r: r["arms"]["ns"]["lof_df"]["u2"] > 0)
    verdict("E2", (min(a) > 0.40 and b == 1.0) if have([("E95", "wl"), ("BDP", "wl")]) else None, f"lack of fit against cv without degrees of freedom: E95 {a[0]:.3f}, BDP {a[1]:.3f}; against u2 with degrees of freedom in {b:.4f} of all replications.")
    # E3, E4, E5
    T = {(s, t): {n: (med(cell(s, t), n, "error"), med(cell(s, t), n, "elast_rms")) for n in (D, "cf", "cf_u2", "wl", "pl", "fp", "sw", "quad")} for s, t in IN_CLASS}
    L += ["", "Median function error / elasticity error, arm ns, in-class cells:", "", "| cell | D | cf | cf_u2 | wl | quad | pl | fp | sw |", "|---|---|---|---|---|---|---|---|---|"]
    L += [f"| {s} {t} | " + " | ".join(f"{T[s, t][n][0]:.3f} / {T[s, t][n][1]:.3f}" for n in (D, "cf", "cf_u2", "wl", "quad", "pl", "fp", "sw")) + " |" for s, t in IN_CLASS] + [""]
    full = have(IN_CLASS)
    n3 = sum(T[c][D][k] < T[c]["cf_u2"][k] for c in IN_CLASS for k in (0, 1))
    verdict("E3", (n3 >= 16) if full else None, f"D below cf_u2 in {n3} of 18 comparisons.")
    a4 = sum(T[c][D][0] <= 1.3 * T[c]["cf"][0] for c in IN_CLASS)
    b4 = sum(T["SHIW", t][D][0] < T["SHIW", t]["cf"][0] for t in ("wl", "quad", "lib"))
    c4 = [T[s, "wl"][D][0] > T[s, "wl"]["cf"][0] for s in ("E95", "BDP")]
    verdict("E4a", (a4 >= 8) if full else None, f"within 1.3 times cf in {a4} of 9 cells.")
    verdict("E4b", (b4 >= 2) if full else None, f"smaller than cf in {b4} of 3 SHIW cells.")
    verdict("E4c (a predicted loss)", all(c4) if full else None, f"larger than cf on E95 wl: {c4[0]}, BDP wl: {c4[1]}.")
    a5 = [T[s, "wl"][D][0] / T[s, "wl"]["wl"][0] for s in SAMPLES]
    b5 = [T["SHIW", t][D][0] < T["SHIW", t]["wl"][0] for t in ("quad", "lib")]
    verdict("E5a", all(x <= 1.75 for x in a5) if full else None, "ratio to the fixed Working-Leser where it is true: " + ", ".join(f"{s} {x:.2f}" for s, x in zip(SAMPLES, a5)) + ".")
    verdict("E5b", all(b5) if full else None, f"smaller than Working-Leser on SHIW quad: {b5[0]}, SHIW lib: {b5[1]}.")
    # E6
    w = l = 0
    for s, t in IN_CLASS:
        for r in cell(s, t):
            e = r["arms"]["ns"]["est"]
            x, y = e[D]["E"]["error"], e["pl"]["E"]["error"]
            if x is not None and y is not None and abs(x - y) > 1e-9:
                w, l = w + (x < y), l + (x > y)
    verdict("E6", (0.35 <= w / (w + l) <= 0.65) if full and w + l else None, f"D closer than pl in {pct(w, w + l)} of the replications in which they differ.")
    # E7, E8, E9
    cov7 = {t: cover([r for s in SAMPLES for r in cell(s, t)], I, [4]) for t in ("wl", "quad", "lib")}
    per = {c: cover(cell(*c), I, [4]) for c in IN_CLASS}
    verdict("E7", all(h / n >= 0.90 for h, n in cov7.values()) if full and all(n for _, n in cov7.values()) else None, "coverage of I, elasticity at the median: " + "; ".join(f"{t} {pct(*cov7[t])}" for t in cov7)
            + ". Per cell: " + "; ".join(f"{s} {t} {pct(*per[s, t])}" for s, t in IN_CLASS) + f" (at least 85% in {sum(n > 0 and h / n >= 0.85 for h, n in per.values())} of 9).")
    allin = [r for c in IN_CLASS for r in cell(*c)]
    cw, ci_ = cover(allin, "W5_u2", [4]), cover(allin, I, [4])
    verdict("E8", (cw[0] / cw[1] < ci_[0] / ci_[1] and cw[0] / cw[1] < 0.92) if full and cw[1] and ci_[1] else None, f"gate held {pct(*cw)}; I {pct(*ci_)}; the bootstrap of the earlier procedure {pct(*cover(allin, 'F', [4]))}.")
    len9 = {c: (length(cell(*c), I), length(cell(*c), "cf_u2"), length(cell(*c), "wl"), length(cell(*c), "W5_u2"), length(cell(*c), "F")) for c in IN_CLASS}
    L += ["", "Median length of the intervals of the elasticity at the median, arm ns:", "", "| cell | I | cf_u2 | wl (pairs) | gate held | earlier bootstrap |", "|---|---:|---:|---:|---:|---:|"]
    L += [f"| {s} {t} | " + " | ".join(f"{x:.3f}" for x in len9[s, t]) + " |" for s, t in IN_CLASS] + [""]
    a9, b9 = sum(v[0] < v[1] for v in len9.values()), sum(len9[s, "wl"][0] >= len9[s, "wl"][2] for s in SAMPLES)
    verdict("E9a", (a9 >= 8) if full else None, f"I shorter than the interval of cf_u2 in {a9} of 9 cells.")
    verdict("E9b", (b9 >= 2) if full else None, f"I at least as long as the pairs interval of Working-Leser in {b9} of 3 cells where it is true.")
    # E10
    e10 = {t: (cover(cell("SHIW", t), "wl", [3, 4, 5]), cover(cell("SHIW", t), I, [3, 4, 5])) for t in ("quad", "lib")}
    verdict("E10", all(a[1] and b[1] and a[0] / a[1] < 0.85 and b[0] / b[1] >= 0.88 for a, b in e10.values()) if have([("SHIW", "quad"), ("SHIW", "lib")]) else None,
            "; ".join(f"SHIW {t}: Working-Leser {pct(*a)}, I {pct(*b)}" for t, (a, b) in e10.items()) + " (averaged over the three quartile points).")
    # E11
    e11 = {t: cover([r for s in SAMPLES for r in cell(s, t, "cov")], I, [4]) for t in ("wl", "quad")}
    verdict("E11", all(n and h / n >= 0.88 for h, n in e11.values()) if have([(s, t) for s in SAMPLES for t in ("wl", "quad")], "cov") else None, "covariate cells, coverage of I: " + "; ".join(f"{t} {pct(*v)}" for t, v in e11.items()) + ".")
    # E12
    off = [(s, t) for s in SAMPLES for t in ("spline", "kink")]
    r12 = {c: med(cell(*c), D, "error") / med(cell(*c), "cf", "error") if cell(*c) else float("nan") for c in off}
    c12 = {"spline": cover([r for s in SAMPLES for r in cell(s, "spline")], I, [4]), "kink": cover([r for s in SAMPLES for r in cell(s, "kink")], I, [3, 5])}
    rep12 = {c: rate(cell(*c), lambda r: bool(r["arms"]["ns"]["est"][D].get("rep"))) for c in off}
    verdict("E12", (sum(x <= 1.25 for x in r12.values()) >= 5 and all(n and h / n >= 0.80 for h, n in c12.values())) if have(off) else None,
            "ratio of D to cf: " + ", ".join(f"{s} {t} {x:.2f}" for (s, t), x in r12.items()) + "; coverage of I: " + "; ".join(f"{t} {pct(*v)}" for t, v in c12.items())
            + "; an average reported in: " + ", ".join(f"{s} {t} {x:.2f}" for (s, t), x in rep12.items()) + ".")
    # E13
    base = [(s, t) for s in SAMPLES for t in ("wl", "quad", "spline", "lib", "kink")]
    r13 = {c: rate(cell(*c), lambda r: r["arms"]["ns"]["check"]["p"] < 0.05) for c in base}
    het = {s: rate(cell(s, "wl", "hetero"), lambda r: r["arms"]["ns"]["check"]["p"] < 0.05) for s in SAMPLES}
    verdict("E13", (sum(0.02 <= x <= 0.10 for x in r13.values()) >= 12) if have(base) else None, "the check rejects: " + ", ".join(f"{s} {t} {x:.3f}" for (s, t), x in r13.items())
            + f"; in band in {sum(0.02 <= x <= 0.10 for x in r13.values())} of 15. Cells hetero (no expectation): " + ", ".join(f"{s} {x:.3f}" for s, x in het.items()) + ".")
    # E14
    ratios = [r["arms"]["s"]["est"][D]["E"]["error"] / r["arms"]["ns"]["est"][D]["E"]["error"] for c in IN_CLASS for r in cell(*c, arm="s") if r["arms"]["ns"]["est"][D]["E"]["error"]]
    m14 = float(np.median(ratios)) if ratios else float("nan")
    offr = {c: float(np.median([r["arms"]["s"]["est"][D]["E"]["error"] / r["arms"]["ns"]["est"][D]["E"]["error"] for r in cell(*c, arm="s")])) if cell(*c, arm="s") else float("nan") for c in off}
    verdict("E14", (0.9 <= m14 <= 1.1) if ratios and all(cell(*c, arm="s") for c in IN_CLASS) else None, f"median ratio of the error with searches to without, in-class: {m14:.3f} ({len(ratios)} replications). Off the class (no expectation): "
            + ", ".join(f"{s} {t} {x:.2f}" for (s, t), x in offr.items()) + ".")

    # the application
    if A:
        L += ["", "## The application again", ""]
        U = {(r["sample"], r["units"], bool(r["cov"])): r for r in A}
        g = lambda r, name="G5_u2": r["arms"]["s"]["est"][name]  # noqa: E731
        el = lambda r: g(r)["f"][4]  # noqa: E731
        ln = lambda r, ci: (lambda c: c["hi"][4] - c["lo"][4] if c and "lo" in c and c["lo"][4] is not None else float("nan"))(r["arms"]["s"]["ci"].get(ci))  # noqa: E731
        L += ["| sample | units | covariate | verdict of the earlier rule | D reports | elasticity of D at the median | I | Working-Leser [pairs] | cf_u2 [interval] |", "|---|---|---|---|---|---:|---|---|---|"]
        iv = lambda r, ci: (lambda c: "-" if not c or "lo" not in c or c["lo"][4] is None else f"[{c['lo'][4]:.3f}, {c['hi'][4]:.3f}]")(r["arms"]["s"]["ci"].get(ci))  # noqa: E731
        for (s, ux, cv), r in sorted(U.items()):
            L.append(f"| {s} | {ux} | {cv} | {r['phase39']['verdict']} | {bool(g(r).get('rep'))} | {el(r):.3f} | {iv(r, I)} | {g(r, 'wl')['f'][4]:.3f} {iv(r, 'wl')} | {g(r, 'cf_u2')['f'][4]:.3f} {iv(r, 'cf_u2')} |")
        L.append("")
        if all((s, ux, False) in U for s in SAMPLES for ux in ("median", "file", "mean", "file10")):
            m = {s: U[s, "median", False] for s in SAMPLES}
            a1 = all(U[s, "mean", False]["phase39"]["verdict"] == m[s]["phase39"]["verdict"] and abs(el(U[s, "mean", False]) - el(m[s])) < 0.05 for s in SAMPLES)
            b1 = any(abs(el(U[s, ux, False]) - el(m[s])) > 0.05 or bool(g(U[s, ux, False]).get("rep")) != bool(g(m[s]).get("rep")) for s in SAMPLES for ux in ("file", "file10"))
            verdict("A1", a1 and b1, f"mean units agree with median units: {a1}; file units differ on some sample (predicted): {b1}. Moves of the elasticity: "
                    + "; ".join(f"{s} " + ", ".join(f"{ux} {el(U[s, ux, False]) - el(m[s]):+.3f}" for ux in ("mean", "file", "file10")) for s in SAMPLES) + ".")
            a3 = [0.8 <= ln(m[s], I) / ln(m[s], "wl") <= 2.0 for s in ("E95", "BDP")] + [ln(m[s], I) < ln(m[s], "cf_u2") for s in SAMPLES]
            verdict("A3", all(a3), "length of I over that of Working-Leser: " + ", ".join(f"{s} {ln(m[s], I) / ln(m[s], 'wl'):.2f}" for s in SAMPLES) + "; over that of cf_u2: " + ", ".join(f"{s} {ln(m[s], I) / ln(m[s], 'cf_u2'):.2f}" for s in SAMPLES) + ".")
            verdict("A4", all(bool(g(m[s]).get("rep")) for s in SAMPLES), "D reports an average: " + ", ".join(f"{s} {bool(g(m[s]).get('rep'))} (k = {g(m[s]).get('k')})" for s in SAMPLES) + ".")
            if all((s, "median", True) in U for s in SAMPLES):
                inside = [(lambda c, x: c["lo"][4] <= x <= c["hi"][4])(m[s]["arms"]["s"]["ci"][I], el(U[s, "median", True])) for s in SAMPLES]
                verdict("A2", sum(inside) >= 2, "with the covariate, inside the interval without it: " + ", ".join(f"{s} {x} ({el(U[s, 'median', True]):.3f})" for s, x in zip(SAMPLES, inside)) + ".")
    (od / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--trial", action="store_true")
    main(ap.parse_args().trial)
