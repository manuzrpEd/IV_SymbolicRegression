"""Phase 36 (ENIGH), POST HOC: the table of the paper on the Engel curves, from the records only; nothing is computed here.

    python experiments/phase36_enigh_table.py     # phase36/enigh/runs.jsonl and boot.jsonl -> paper/tables/app_main.tex
"""
from __future__ import annotations

import json
import re
from pathlib import Path

HERE = Path(__file__).parent
NAMES = {"food_home": "Food at home", "food_away": "Food away from home", "clothing": "Clothing", "energy": "Energy", "public_transport": "Public transport",
         "vehicle_fuel": "Vehicle fuel", "communications": "Communications", "leisure": "Leisure"}


def read(name: str) -> dict[str, dict]:
    rows = [json.loads(x) for x in (HERE / "phase36" / "enigh" / name).read_text(encoding="utf-8").splitlines()]
    return {r["share"]: r for r in rows if "error" not in r and r["sample"] == "full"}


def code(e: str) -> str:
    e = re.sub(r"\d+\.\d+", lambda m: f"{float(m.group()):.3g}", e)
    e = e.replace("x0", "e").replace("x1", "h").replace("Max", "max").replace("**", "^")
    return "\\code{" + e.replace("^", "\\^{}") + "}"


def p(v: float) -> str:
    return "$<$0.001" if v < 0.001 else f"{v:.3f}"


def main() -> None:
    runs, boot = read("runs.jsonl"), read("boot.jsonl")
    if set(runs) != set(NAMES) or set(boot) != set(NAMES) or not all(r["same"] for r in boot.values()):
        raise SystemExit("the records are incomplete, or a formula differs between the two files")
    body = []
    for k, name in NAMES.items():
        r, b = runs[k], boot[k]
        s = r["selected"]
        body.append(f"{name} & {code(s['expr'])} & {p(s['lof_p'])} & {p(s['J_p'])} & {'formula' if r['reported'] else 'spline'} & {b['est'][4]:.2f} [{b['lo'][4]:.2f}, {b['hi'][4]:.2f}] & {r['spline'][4]:.2f} & {b['selected']['points_inner']:.2f} \\\\")
    L = ["% Written by experiments/phase36_enigh_table.py", "\\begin{table}[tbp]", "\\centering\\scriptsize",
         "\\caption{Engel curves on ENIGH 2022, 32{,}007 households: the formula with the smallest BIC for each budget share, the $p$-values of the two tests, and what the procedure reports. $e$: expenditure per head in tens of thousands of pesos; "
         "$h$: household size. Elasticity: the expenditure elasticity averaged over the interior households, with the 95\\% interval of the procedure (199 resamples of the sampling units, the selection repeated); for a share whose formula is rejected it "
         "describes a formula that is not reported. Distance: root mean square difference between formula and spline over the interior households, centred, in points of the budget. Post hoc.}",
         "\\label{tab:app-main}", "\\fittable{%", "\\begin{tabular}{@{}l>{\\raggedright\\arraybackslash}p{5.2cm}rrlrrr@{}}", "\\toprule",
         "& & \\multicolumn{2}{c}{$p$-value} & & \\multicolumn{2}{c}{Elasticity} & \\\\", "\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}",
         "Share & Formula & \\makecell{Lack\\\\of fit} & $J$ & Reported & Formula & Spline & Distance \\\\", "\\midrule", *body, "\\bottomrule", "\\end{tabular}}", "\\end{table}", ""]
    out = HERE.parent / "paper" / "tables" / "app_main.tex"
    out.write_text("\n".join(L), encoding="utf-8", newline="\n")
    print(out)


if __name__ == "__main__":
    main()
