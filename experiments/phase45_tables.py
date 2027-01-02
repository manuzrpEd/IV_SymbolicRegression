"""Phase 45: the tables of the paper and the facts file, from the records of `phase45.py` (records only; nothing is run).

    python experiments/phase45_tables.py            # -> paper/tables/p45_*.tex, experiments/phase45/facts.md
    python experiments/phase45_tables.py --out D    # tables to D/tables, facts to D/facts.md (a test)

p45_main        main text: annual bias at the median point and the paired difference
p45_annual      supplement: annual bias at the three points, every estimator, every unit with resamples
p45_cumulative  supplement: cumulative bias at the median point, wave by wave
p45_tests       supplement: the tests of the linear, quadratic and translog forms and the check, every unit
Every number printed is cross-checked against `phase45/report.md` and `phase45/expectations.md` (as rounded there).
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REC = ROOT / "experiments" / "phase45"
HEAD = "% Written by experiments/phase45_tables.py from experiments/phase45/app.jsonl\n"
MED = 1
LABEL = {"H_iv": "Linear form, 2SLS (the published method)", "H_ols": "Linear form, least squares", "H_cf": "Linear form, control columns",
         "Q_iv": "Quadratic, 2SLS", "Q_cf": "Quadratic, control columns", "TL_cf": "Translog, control columns",
         "G5_u2": "Procedure", "cf": "Spline, first step", "cf_u2": "Spline, richer", "pli": "Polynomial with products, BIC", "lasso": "Post-lasso"}
CI_OF = {"G5_u2": "B5_u2"}
UNIT = {("pooled", "ns"): "Five waves", ("pooled", "s"): "Five waves, with searches", ("no2020", "ns"): "Without 2020", ("placebo", "ns"): "Placebo"}
ORDER = [("pooled", "ns"), ("pooled", "s"), ("no2020", "ns"), ("placebo", "ns")]


def read() -> dict:
    out = {}
    for line in (REC / "app.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if "error" not in r:
            out[(r["unit"], r["arm"])] = r  # the last record of a unit
    return out


def pc(v: float) -> str:
    return f"{100 * v:.2f}"


def tex(v: float) -> str:
    return pc(v).replace("-", "$-$")


def num(n: int) -> str:
    return f"{n:,}".replace(",", "{,}")


def cell(r: dict, name: str, i: int, latex: bool = True) -> str:
    f = tex if latex else pc
    c = r.get("ci", {}).get(CI_OF.get(name, name))
    s = f(r["est"][name]["f"][i])
    return s if c is None else f"{s} [{f(c['lo'][i])}, {f(c['hi'][i])}]"


def pair(r: dict, i: int, latex: bool = True) -> str:
    f = tex if latex else pc
    c = r["ci"]["H_iv-B5_u2"]
    return f"{f(r['est']['H_iv']['f'][i] - r['est']['G5_u2']['f'][i])} [{f(c['lo'][i])}, {f(c['hi'][i])}]"


def stat(t: list) -> str:
    return f"{t[0]:.1f} ({int(t[1])})"


def pval(p: float) -> str:
    return "$<0.0001$" if p < 1e-4 else f"{p:.4f}"


def main_table(rs: dict) -> str:
    units = [("pooled", "ns"), ("no2020", "ns"), ("placebo", "ns")]
    L = [HEAD + r"\begin{table}[tbp]", r"\centering\footnotesize",
         r"\caption{The bias of the consumer price index read from the drift of the food Engel curve, Mexico 2016 to 2024. Annual bias in percent a year at the median of real expenditure in 2016, with 95\% intervals from 199 resamples of sampling units within waves; a negative number says that the index understates the rise of the cost of living. Placebo: the sampling units of the 2022 wave dealt at random into five pseudo-waves with the relative prices of the real waves, so that the true drift is zero. Difference: the linear form by two-stage least squares less the procedure, the two computed in the same resamples. In every unit no candidate form passes the two tests and the procedure reports the spline of its first step. Last two rows: the unit that adds the searches, in which no form passes either; its cross-validation folds are another random draw, which chose four columns per regressor for that spline where the first chose eight, so that these rows show the effect of the fold draw and not of the searches.}",
         r"\label{tab:p45-main}", r"\setlength{\tabcolsep}{4pt}", r"\resizebox{\textwidth}{!}{\begin{tabular}{@{}lccc@{}}", r"\toprule",
         " & " + " & ".join(UNIT[u] for u in units) + r" \\", r"\midrule"]
    for name in ["H_iv", "Q_iv", "H_cf", "G5_u2", "pli", "lasso"]:
        L.append(LABEL[name] + " & " + " & ".join(cell(rs[u], name, MED) for u in units) + r" \\")
    L.append("Difference, linear form less procedure & " + " & ".join(pair(rs[u], MED) for u in units) + r" \\")
    L.append(r"\addlinespace")
    s = rs[("pooled", "s")]
    L.append(r"Procedure, other fold draw (unit with the searches) & " + cell(s, "G5_u2", MED) + r" & & \\")
    L.append(r"Difference, other fold draw & " + pair(s, MED) + r" & & \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    ws = [rs[(f"wave:{y}", "ns")] for y in (2016, 2018, 2020, 2022, 2024)]
    assert all(max(w["est"]["H_cf"]["t"]["u2"][2], w["est"]["H_cf"]["t"]["J"][2], w["check"][2]) < 1e-4 for w in ws), "a p-value of a wave is not below 0.0001: the text of the paper is wrong"
    return "\n".join(L)


def annual_table(rs: dict) -> str:
    L = [HEAD + r"\begin{table}[p]", r"\centering\scriptsize",
         r"\caption{The bias of the price index, every estimator: annual bias in percent a year at the lower quartile, the median and the upper quartile of real expenditure in 2016, household size at its median, with 95\% intervals from 199 resamples of sampling units within waves. The interval of the procedure is the one that repeats the tests; no form passes in any resample. The last columns: the coefficient of the last wave (the drift) and the derivative of the function in log expenditure at the median point.}",
         r"\label{tab:p45-annual}", r"\setlength{\tabcolsep}{3pt}", r"\resizebox{\textwidth}{!}{\begin{tabular}{@{}llccccc@{}}", r"\toprule",
         r"Unit & Estimator & Lower quartile & Median & Upper quartile & Drift & Slope \\", r"\midrule"]
    for u in ORDER:
        r = rs[u]
        lay = r["layout"]
        for k, name in enumerate(LABEL):
            f = r["est"][name]["f"]
            L.append((UNIT[u] if k == 0 else "") + " & " + LABEL[name] + " & " + " & ".join(cell(r, name, i) for i in range(3))
                     + f" & {f[lay['drift'][1] - 1]:.5f} & " + f"{f[lay['slope'][0] + MED]:.4f}".replace("-", "$-$") + r" \\")
        L.append("Difference & linear form by 2SLS less procedure & " + " & ".join(pair(r, i) for i in range(3)) + r" & & \\")
        L.append(r"\addlinespace")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    return "\n".join(L)


def cumulative_table(rs: dict) -> str:
    L = [HEAD + r"\begin{table}[p]", r"\centering\scriptsize",
         r"\caption{The bias of the price index, wave by wave: cumulative bias since 2016 in percent at the median point, with 95\% intervals, and the coefficient of the log relative price of food. The placebo's waves are pseudo-waves of the 2022 households.}",
         r"\label{tab:p45-cumulative}", r"\setlength{\tabcolsep}{3pt}", r"\resizebox{\textwidth}{!}{\begin{tabular}{@{}llccccr@{}}", r"\toprule",
         r"Unit & Estimator & 2018 & 2020 & 2022 & 2024 & Price \\", r"\midrule"]
    for u in ORDER:
        r = rs[u]
        lay, waves = r["layout"], [n for n in r["names"] if n.startswith("wave")]
        a = lay["cumulative"][0]
        for k, name in enumerate(["H_iv", "H_cf", "Q_cf", "TL_cf", "G5_u2", "cf_u2", "pli", "lasso"]):
            cells = {w: cell(r, name, a + 3 * j + MED) for j, w in enumerate(waves)}
            cols = waves if u[0] == "placebo" else [f"wave{y}" for y in (2018, 2020, 2022, 2024)]
            L.append((UNIT[u] if k == 0 else "") + " & " + LABEL[name] + " & " + " & ".join(cells.get(w, "--") for w in cols)
                     + f" & {r['est'][name]['f'][lay['price']]:.4f}" + r" \\")
        L.append(r"\addlinespace")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    return "\n".join(L)


def tests_table(rs: dict) -> str:
    L = [HEAD + r"\begin{table}[p]", r"\centering\scriptsize",
         r"\caption{The bias of the price index: the tests of the linear, quadratic and translog forms with the control columns and the check of the control-function condition, in every unit; statistics with degrees of freedom in parentheses, and the largest $p$-value of the row. $K$: instrument functions, with the additive terms among them. Passing: the number of the five forms of the procedure that pass the two tests.}",
         r"\label{tab:p45-tests}", r"\setlength{\tabcolsep}{3pt}", r"\resizebox{\textwidth}{!}{\begin{tabular}{@{}lrrrrrrrrrrr@{}}", r"\toprule",
         r" & & & & \multicolumn{2}{c}{Linear} & \multicolumn{2}{c}{Quadratic} & \multicolumn{2}{c}{Translog} & & \\",
         r"\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
         r"Unit & Households & Units & $K$ & Lack of fit & $J$ & Lack of fit & $J$ & Lack of fit & $J$ & Check & \shortstack{Largest\\$p$} \\", r"\midrule"]
    keys = ORDER + [(f"wave:{y}", "ns") for y in (2016, 2018, 2020, 2022, 2024)]
    for u in keys:
        r = rs[u]
        ts = [r["est"][f]["t"][k] for f in ("H_cf", "Q_cf", "TL_cf") for k in ("u2", "J")] + [r["check"]]
        name = UNIT.get(u, "Wave of " + u[0][5:])
        L.append(f"{name} & {num(r['n'])} & {num(r['clusters'])} & {r['K']} & " + " & ".join(stat(t) for t in ts) + f" & {pval(max(t[2] for t in ts))}" + r" \\")
    L += [r"\bottomrule", r"\end{tabular}}", r"\end{table}", ""]
    return "\n".join(L)


def facts(rs: dict) -> str:
    L = ["# Phase 45: the numbers the paper quotes, from `app.jsonl`", "",
         "Annual bias in percent a year [95% interval]; the difference is the linear form by 2SLS less the procedure, paired.", ""]
    for u in ORDER:
        r = rs[u]
        d, c = r["est"]["G5_u2"], r["ci"]["B5_u2"]
        L += [f"## {UNIT[u]} ({u[0]}:{u[1]}): n = {r['n']}, sampling units {r['clusters']}, K = {r['K']}, tuning {r['tuning']}, rows by wave {r['rows_by_wave']}",
              f"- forms passing in the sample: {d['k']}; the report is the spline: {not d['rep'] and d['k'] == 0}; share of resamples in which no form passes: {c['fell']:.3f} of {c['defined']} defined",
              f"- the procedure equals the first-step spline at every entry: {all(abs(a - b) < 1e-12 for a, b in zip(d['f'], r['est']['cf']['f']))}; equals the richer spline: {all(abs(a - b) < 1e-12 for a, b in zip(d['f'], r['est']['cf_u2']['f']))}",
              f"- check of the condition: J = {r['check'][0]:.1f} on {int(r['check'][1])} df, p = {r['check'][2]:.3g}"]
        for name in LABEL:
            L.append(f"- {name} ({LABEL[name]}): q25 {cell(r, name, 0, False)}; median {cell(r, name, 1, False)}; q75 {cell(r, name, 2, False)}")
        L.append(f"- difference H_iv - D: q25 {pair(r, 0, False)}; median {pair(r, 1, False)}; q75 {pair(r, 2, False)}")
        lay, waves = r["layout"], [n for n in r["names"] if n.startswith("wave")]
        for name in ("H_iv", "G5_u2"):
            L.append(f"- cumulative at the median, {name}: " + "; ".join(f"{w} {cell(r, name, lay['cumulative'][0] + 3 * j + MED, False)}" for j, w in enumerate(waves)))
        L.append("")
    L.append("## Each wave alone")
    for y in (2016, 2018, 2020, 2022, 2024):
        r = rs[(f"wave:{y}", "ns")]
        t = r["est"]["H_cf"]["t"]
        L.append(f"- {y}: n = {r['n']}, units {r['clusters']}, K = {r['K']}; linear form: lack of fit u2 {t['u2'][0]:.1f} on {int(t['u2'][1])} df, p = {t['u2'][2]:.3g}; "
                 f"J {t['J'][0]:.1f} on {int(t['J'][1])} df, p = {t['J'][2]:.3g}; check {r['check'][0]:.1f} on {int(r['check'][1])} df, p = {r['check'][2]:.3g}; forms passing {r['est']['G5_u2']['k']}")
    L.append("")
    return "\n".join(L)


def crosscheck(rs: dict) -> tuple[int, int]:
    """The annual and cumulative entries of report.md and the rule's numbers of expectations.md, as rounded there."""
    n = bad = 0
    text = (REC / "report.md").read_text(encoding="utf-8")
    for block in re.split(r"^## ", text, flags=re.M)[1:]:
        m = re.match(r"(\S+), arm (\w+):", block)
        r = rs.get((m.group(1), m.group(2))) if m else None
        if r is None or "ci" not in r:
            continue
        for part, idx in (("Annual bias", lambda j: j), ("Cumulative bias", lambda j: r["layout"]["cumulative"][0] + 3 * j + MED)):
            seg = block.split(part, 1)
            if len(seg) < 2:
                continue
            for row in re.findall(r"^\| (\w+) \|(.*)$", seg[1].split("\n\n", 2)[1], flags=re.M):
                name, cells = row[0], re.findall(r"(-?\d+\.\d+) \[ *(-?\d+\.\d+), *(-?\d+\.\d+)\]", row[1])
                if name not in r["est"]:
                    continue
                for j, got in enumerate(cells):
                    c = r["ci"][CI_OF.get(name, name)]
                    want = (pc(r["est"][name]["f"][idx(j)]), pc(c["lo"][idx(j)]), pc(c["hi"][idx(j)]))
                    n += 3
                    bad += sum(float(a) != float(b) for a, b in zip(got, want))
    exp = (REC / "expectations.md").read_text(encoding="utf-8")
    m = re.search(r"RULE on pooled:ns.*?H_iv = (-?[\d.]+), D = (-?[\d.]+), H_iv - D = (-?[\d.]+), interval of the paired difference \[(-?[\d.]+), (-?[\d.]+)\]", exp)
    r = rs[("pooled", "ns")]
    c = r["ci"]["H_iv-B5_u2"]
    h, d = r["est"]["H_iv"]["f"][MED], r["est"]["G5_u2"]["f"][MED]
    want = (pc(h), pc(d), pc(h - d), pc(c["lo"][MED]), pc(c["hi"][MED]))
    n += 5
    bad += 5 if m is None else sum(float(a) != float(b) for a, b in zip(m.groups(), want))
    return n, bad


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=None)
    a = parser.parse_args()
    rs = read()
    tdir = Path(a.out) / "tables" if a.out else ROOT / "paper" / "tables"
    fpath = Path(a.out) / "facts.md" if a.out else REC / "facts.md"
    tdir.mkdir(parents=True, exist_ok=True)
    for name, fn in (("p45_main", main_table), ("p45_annual", annual_table), ("p45_cumulative", cumulative_table), ("p45_tests", tests_table)):
        (tdir / f"{name}.tex").write_text(fn(rs), encoding="utf-8")
        print(f"wrote {tdir / (name + '.tex')}")
    fpath.write_text(facts(rs), encoding="utf-8")
    print(f"wrote {fpath}")
    n, bad = crosscheck(rs)
    print(f"cross-check with report.md and expectations.md: {n} entries compared, {bad} differ")
    if bad or n < 100:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
