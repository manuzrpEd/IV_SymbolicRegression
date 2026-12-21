"""Phase 36 (ENIGH), POST HOC: the tables of the paper on the Engel curves, from the records only; nothing is computed here.

    python experiments/phase36_enigh_table.py     # phase36/enigh/{runs,boot,size,distance,check}.jsonl -> paper/tables/app_main.tex, supp_app.tex

  app_main   the formula of each share, its tests, what is reported, the elasticity and the distance from the spline, centred and
             uncentred, with the standard deviation of the spline (phase36_enigh_distance.py)
  supp_app   the best textbook form of each share; the half samples with their elasticities and the hold-out; one more member of
             the household; the check of the control-function condition and the test of the moments alone (phase36_enigh_check.py)
"""
from __future__ import annotations

import json
import re
from pathlib import Path

HERE = Path(__file__).parent
NAMES = {"food_home": "Food at home", "food_away": "Food away from home", "clothing": "Clothing", "energy": "Energy", "public_transport": "Public transport",
         "vehicle_fuel": "Vehicle fuel", "communications": "Communications", "leisure": "Leisure"}


def rows_of(name: str) -> list[dict]:
    rows = [json.loads(x) for x in (HERE / "phase36" / "enigh" / name).read_text(encoding="utf-8").splitlines()]
    return [r for r in rows if "error" not in r]


def read(name: str) -> dict[str, dict]:
    return {r["share"]: r for r in rows_of(name) if r["sample"] == "full"}


def table(label: str, caption: str, spec: str, head: list[str], body: list[str]) -> str:
    return "\n".join(["\\begin{table}[tbp]", "\\centering\\scriptsize", f"\\caption{{{caption}}}", f"\\label{{tab:{label}}}", "\\fittable{%", f"\\begin{{tabular}}{{{spec}}}", "\\toprule", *head, "\\midrule", *body,
                      "\\bottomrule", "\\end{tabular}}", "\\end{table}", ""])


def supplement(runs: dict[str, dict]) -> str:
    halves = {(r["share"], r["sample"]): r for r in rows_of("runs.jsonl") if r["sample"] != "full"}
    size = read("size.jsonl")
    if len(halves) != 16 or set(size) != set(NAMES) or not all(r["same"] for r in size.values()):
        raise SystemExit("the records are incomplete, or a formula differs between two files")
    code_col = ">{\\raggedright\\arraybackslash}p{6.2cm}"
    text = []
    for k, name in NAMES.items():
        t = min(runs[k]["templates"], key=lambda c: c["bic"])
        text.append(f"{name} & {code(t['expr'])} & {t['p']} & {t['bic'] - runs[k]['top'][0]['bic']:.1f} & {t['lof']:.1f} ({t['lof_df']}) & {p(t['lof_p'])} & {t['J']:.1f} ({t['J_df']}) & {p(t['J_p'])} \\\\")
    half = []
    for k, name in NAMES.items():
        for i, h in enumerate(("half1", "half2")):
            r = halves[k, h]
            a, s = r["holdout"], r["selected"]
            ar = [f"{a['ar'][e]:.1f}" + ("" if a["ar"][e] <= a["critical"] else "$^*$") for e in ("formula", "spline")]
            half.append(f"{name if not i else ''} & {i + 1} & {code(s['expr'])} & {p(s['lof_p'])} & {p(s['J_p'])} & {'formula' if r['reported'] else 'spline'} & {r['est'][4]:.2f} & {r['spline'][4]:.2f} & {ar[0]} & {ar[1]} \\\\")
    critical = {round(r["holdout"]["critical"], 1) for r in halves.values()}
    assert len(critical) == 1
    n = lambda v: f"{v:.2f}".replace("-0.00", "0.00").replace("-", "$-$")  # noqa: E731
    check = {(r["share"], r["sample"]): r for r in rows_of("check.jsonl")}
    if len(check) != 24 or not all(r["tuning_same"] for r in check.values()):
        raise SystemExit("the records of the check are incomplete, or a first step differs from the record")
    chk = []
    for k, name in NAMES.items():
        a, f = check[k, "full"], check[k, "full"]["functionals"]
        chk.append(f"{name} & {p(a['p'])} & {p(check[k, 'half1']['p'])} & {p(check[k, 'half2']['p'])} & {p(a['richer']['u2v12']['p'])} & "
                   f"{p(a['sieve']['cv']['p'])} & {p(a['P_p'])} & {f['spline'][4]:.2f} & {f['sieve'][4]:.2f} ({f['sieve_se'][4]:.2f}) \\\\")
    more = [f"{name} & " + " & ".join(f"{n(size[k]['est'][j])} [{n(size[k]['lo'][j])}, {n(size[k]['hi'][j])}] & {n(size[k]['first'][j])}" for j in (0, 1, 2, 3)) + " \\\\" for k, name in NAMES.items()]
    return "% Written by experiments/phase36_enigh_table.py\n" + "\n".join([
        table("app-textbook", "The textbook form with the smallest BIC for each budget share, all households. BIC: less that of the selected formula of Table~\\ref{tab:app-main}. Statistics with their degrees of freedom. No textbook form passes either test for any share.",
              f"@{{}}l{code_col}rrrrrr@{{}}", ["Share & Form & Constants & BIC & Lack of fit & $p$ & $J$ & $p$ \\\\"], text),
        table("app-halves", f"The procedure on each half of the sampling units: the formula with the smallest BIC, its tests, what is reported, the expenditure elasticity averaged over the interior households by the formula and by the spline, and the Anderson--Rubin statistic of the formula and of the spline on the other half. An asterisk marks a statistic above the critical value at 5\\%, {critical.pop()}.",
              f"@{{}}lr{code_col}rrlrrrr@{{}}", ["& & & \\multicolumn{2}{c}{$p$-value} & & \\multicolumn{2}{c}{Elasticity} & \\multicolumn{2}{c}{Other half} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}", "Share & Half & Formula & \\makecell{Lack\\\\of fit} & $J$ & Reported & Formula & Spline & Formula & Spline \\\\"], half),
        table("app-size", "One more member in the household: change of the budget share, in points of the budget, at the median expenditure per head. Formula, with the 95\\% interval of the procedure, and spline. Only the formula for food away from home is reported by the procedure.",
              "@{}lrrrrrrrr@{}", ["& " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{a} to {a + 1} members}}" for a in (2, 3, 4, 5)) + " \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}", "Share" + " & Formula & Spline" * 4 + " \\\\"], more),
        table("app-check", "The check of the control-function condition: $p$-values of the $J$ test of the instruments' moments at the control-function spline, with the correction for the first stage, on all households and on each half; on all households with a richer spline (two steps more on the grid of columns per regressor, from 8 to 12 for most shares, and 11 columns instead of 4 for the first-stage residual). Moments: Hansen's $J$ of the sieve with the same spline in $\\log e$, estimated on the instruments' moments alone. P: the $J$ test of the selection by the moments. Elasticity: the expenditure elasticity averaged over the interior households by the control-function spline and by the sieve (standard error). Clustered by sampling unit. Post hoc.",
              "@{}lrrrrrrrr@{}", ["& \\multicolumn{4}{c}{Check of the condition} & & & \\multicolumn{2}{c}{Elasticity} \\\\", "\\cmidrule(lr){2-5}\\cmidrule(lr){8-9}",
                                  "Share & All & Half 1 & Half 2 & Richer & Moments & P & Spline & Sieve \\\\"], chk)])


def code(e: str) -> str:
    e = re.sub(r"\d+\.\d+", lambda m: f"{float(m.group()):.3g}", e)
    e = e.replace("x0", "e").replace("x1", "h").replace("Max", "max").replace("**", "^")
    return "\\code{" + e.replace("^", "\\^{}") + "}"


def p(v: float) -> str:
    return "$<$0.001" if v < 0.001 else f"{v:.3f}"


def main() -> None:
    runs, boot = read("runs.jsonl"), read("boot.jsonl")
    dist = {r["share"]: r for r in rows_of("distance.jsonl") if r["kind"] == "distance"}
    if set(dist) != set(NAMES) or not all(r["same"] and abs(r["centred"] - r["centred_record"]) < 5e-4 for r in dist.values()):
        raise SystemExit("the distances are incomplete, or do not reproduce the record")
    if set(runs) != set(NAMES) or set(boot) != set(NAMES) or not all(r["same"] for r in boot.values()):
        raise SystemExit("the records are incomplete, or a formula differs between the two files")
    body = []
    for k, name in NAMES.items():
        r, b = runs[k], boot[k]
        s = r["selected"]
        body.append(f"{name} & {code(s['expr'])} & {p(s['lof_p'])} & {p(s['J_p'])} & {'formula' if r['reported'] else 'spline'} & {b['est'][4]:.2f} [{b['lo'][4]:.2f}, {b['hi'][4]:.2f}] & {r['spline'][4]:.2f} & {dist[k]['centred']:.2f} & {dist[k]['uncentred']:.2f} & {dist[k]['sd_spline']:.2f} \\\\")
    L = ["% Written by experiments/phase36_enigh_table.py", "\\begin{table}[tbp]", "\\centering\\scriptsize",
         "\\caption{Engel curves on ENIGH 2022, 32{,}007 households: the formula with the smallest BIC for each budget share, the $p$-values of the two tests, and what the procedure reports. $e$: expenditure per head in tens of thousands of pesos; "
         "$h$: household size. Elasticity: the expenditure elasticity averaged over the interior households, with the 95\\% interval of the procedure (199 resamples of the sampling units, the selection repeated); for a share whose formula is rejected it "
         "describes a formula that is not reported. Distance: root mean square difference between formula and spline over the interior households, centred at zero and not, and sd: standard deviation of the spline over the interior households, all in points of the budget. Post hoc.}",
         "\\label{tab:app-main}", "\\fittable{%", "\\begin{tabular}{@{}l>{\\raggedright\\arraybackslash}p{5.2cm}rrlrrrrr@{}}", "\\toprule",
         "& & \\multicolumn{2}{c}{$p$-value} & & \\multicolumn{2}{c}{Elasticity} & \\multicolumn{2}{c}{Distance} & \\\\", "\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
         "Share & Formula & \\makecell{Lack\\\\of fit} & $J$ & Reported & Formula & Spline & Centred & Not & sd \\\\", "\\midrule", *body, "\\bottomrule", "\\end{tabular}}", "\\end{table}", ""]
    out = HERE.parent / "paper" / "tables" / "app_main.tex"
    out.write_text("\n".join(L), encoding="utf-8", newline="\n")
    print(out)
    assert not any(t["lof_p"] > 0.05 or t["J_p"] > 0.05 for r in runs.values() for t in r["templates"])  # the caption of app-textbook says so
    out = out.with_name("supp_app.tex")
    out.write_text(supplement(runs), encoding="utf-8", newline="\n")
    print(out)


if __name__ == "__main__":
    main()
