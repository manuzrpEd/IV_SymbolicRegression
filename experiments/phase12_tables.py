"""Phase 12: the rows of the LaTeX tables of the confirmatory evaluation (paper/sections/confirmatory.tex and supp-first.tex), from arms.jsonl and inference.jsonl.

    python experiments/phase12_tables.py

Only formatting: every number is a count, a median or a percentile of the records that `phase12.py` and
`phase12_inference.py` wrote. Rows that are not among the comparisons listed in `phase12.py` (the share of runs
within 0.2 standard deviations by verdict) are marked as such in the paper.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from phase2_report import wilson  # noqa: E402
from phase12 import ARMS_FILE, OUT_DIR, key, read  # noqa: E402

SECTIONS = [Path(__file__).parent.parent / "paper" / "sections" / f for f in ("confirmatory.tex", "supp-first.tex")]
LAWS = {"log": r"$1 + 2\log x$", "power": r"$2x^{0.7}$", "kink": r"$x - 0.8\max(x - 1.5, 0)$", "saturation": r"$3x/(1 + x)$",
        "cobb_douglas": r"$1.5\,x_1^{0.3}x_2^{0.5}$", "inverse": r"$3 - 1.2/x$", "shiftpower": r"$1 + 2x^{0.4}$",
        "log1p": r"$2\log(1 + 1.5x)$", "expsat": r"$3(1 - e^{-0.8x})$",
        "r01": r"$(\log x - 2.7)/(e^x + 0.833)$", "r02": r"$0.164(x + \log x)$", "r03": r"$\exp(-0.357x(x - 2.4))$",
        "r04": r"$\log(3.2/(x + 0.7))$", "r05": r"$\log(3.5x + 0.6)$", "r06": r"$0.8^{e^x} + 0.8x - \log x$",
        "r07": r"$(e^x - 0.385x)/x^{0.8x}$", "r08": r"$\log x - 1.4 + 2.46e^{-x}$", "r09": r"$\exp((x + 1.6)^{1.8 - x})$",
        "r10": r"$0.5/(0.4 - x^x)$", "r11": r"$\log x/(0.571x + 0.857)$", "r12": r"$0.7x - \exp(0.5^x)$"}


def pct(xs) -> str:
    xs = [bool(x) for x in xs]
    return f"{sum(xs)} ({100 * sum(xs) / len(xs):.0f}\\%)" if xs else "--"


def pct_ci(xs) -> str:
    xs = [bool(x) for x in xs]
    if not xs:
        return "--"
    lo_hi = wilson(sum(xs), len(xs)).split("(")[1].rstrip(")").split(", ")[1].replace("–", "--")
    return f"{100 * sum(xs) / len(xs):.0f} ({lo_hi})"


def med(xs, p=50) -> str:
    xs = [x for x in xs if x is not None]
    if not xs:
        return "--"
    v = float(np.percentile(np.where(np.isfinite(xs), xs, 1e9), p))
    return r"$\infty$" if v >= 1e8 else f"{v:.2f}"


def rec(rs, arm, field="recovered"):
    return [bool(r["arms"][arm][field]) if arm in r["arms"] else False for r in rs]


def write(name: str, lines: list[str]) -> None:
    """Writes the rows, and the closing rule, between the markers `% BEGIN name` and `% END name` of the section
    file that has them: the paper's section or, for the tables that moved to the supplement, supp-first.tex.
    (A tabular cannot take its rows from an input file when one of them starts with a multicolumn.)"""
    section = next(s for s in SECTIONS if f"% BEGIN {name}" in s.read_text(encoding="utf-8"))
    text = section.read_text(encoding="utf-8")
    a, b = text.index(f"% BEGIN {name}"), text.index(f"% END {name}")
    a = text.index("\n", a) + 1
    section.write_text(text[:a] + "\n".join(lines) + "\n\\bottomrule\n" + text[b:], encoding="utf-8", newline="\n")
    print(f"wrote {name} ({len(lines)} rows)")



def main() -> None:
    rows = list({key(r): r for r in read(ARMS_FILE) if "error" not in r}.values())
    one = [r for r in rows if r["d"] == 1]
    two = [r for r in rows if r["d"] == 2]
    menu = [r for r in one if r["grid"] == "fresh"]
    held = [r for r in one if r["grid"] == "held"]
    rand = [r for r in one if r["grid"] == "random"]
    off = held + rand
    groups = [("Laws on the menu", menu), ("Laws off the menu", off), (r"\quad held-out laws", held), (r"\quad random laws", rand),
              ("All runs with one regressor", one)]

    # 1. recovery by group and candidate set
    arms = ["c", "a", "b", "f", "e", "p"]
    out = [f"{n} & {len(rs)} & " + " & ".join(pct_ci(rec(rs, a)) for a in arms) + r" \\" for n, rs in groups]
    out.append(r"\midrule")
    out.append(f"Two regressors & {len(two)} & {pct_ci(rec(two, 'p'))} & {pct_ci(rec(two, 'a'))} & -- & -- & {pct_ci(rec(two, 'e'))} & {pct_ci(rec(two, 'p'))} \\\\")
    write("conf-recovery", out)

    # 2. by law: recovery and error of c and a, error of the sieve curve
    def law_row(label, rs):
        e = lambda a: med([r["arms"][a]["rel_error"] for r in rs if a in r["arms"]])  # noqa: E731
        sv = med([(r.get("sieve") or {}).get("rel_error") for r in rs])
        ca, aa = ("p", "a") if rs[0]["d"] == 2 else ("c", "a")
        cov = lambda a: f"{sum(rec(rs, a, 'coverage'))}"  # noqa: E731
        return f"{label} & {len(rs)} & {cov(ca)} & {pct(rec(rs, ca))} & {cov(aa)} & {pct(rec(rs, aa))} & {e(ca)} & {e(aa)} & {sv} \\\\"

    out = []
    strong = lambda rs: [r for r in rs if r["design"] != "D5"]  # noqa: E731
    for law in ("log", "power", "kink", "saturation"):
        out.append(law_row(LAWS[law], strong([r for r in menu if r["law"] == law])))
    out.append(law_row(LAWS["cobb_douglas"], strong(two)))
    out.append(r"\midrule")
    for law in ("log", "power", "kink", "saturation"):
        out.append(law_row(LAWS[law] + ", weak instrument", [r for r in menu if r["law"] == law and r["design"] == "D5"]))
    out.append(law_row(LAWS["cobb_douglas"] + ", weak instrument", [r for r in two if r["design"] == "D5"]))
    out.append(r"\midrule")
    for law in ("inverse", "shiftpower", "log1p", "expsat"):
        out.append(law_row(LAWS[law], [r for r in held if r["law"] == law]))
    out.append(r"\midrule")
    for law in sorted({r["law"] for r in rand}):
        out.append(law_row(LAWS[law], [r for r in rand if r["law"] == law]))
    write("conf-laws", out)

    # 3. error of the selected function against the sieve curve
    out = []
    egroups = [("Laws on the menu, strong instruments", strong(menu)), ("Laws on the menu, weak instrument", [r for r in menu if r["design"] == "D5"]),
               ("Held-out laws", held), ("Random laws, D1", [r for r in rand if r["design"] == "D1"]),
               ("Random laws, D9", [r for r in rand if r["design"] == "D9"]), ("All runs with one regressor", one)]
    for field, title in (("rel_error", "In the sample"), ("extrap_error", "Beyond the sample")):
        out.append(rf"\multicolumn{{10}}{{@{{}}l}}{{\emph{{{title}}}}} \\")
        for n, rs in egroups:
            e = {a: [r["arms"][a][field] for r in rs] for a in ("c", "a", "b")}
            sv = [(r.get("sieve") or {}).get(field) for r in rs]
            pairs = [(r["arms"]["c"][field], (r.get("sieve") or {}).get(field)) for r in rs if (r.get("sieve") or {}).get(field) is not None]
            out.append(f"{n} & {len(rs)} & " + " & ".join(med(e[a]) for a in e) + f" & {med(sv)} & {med(e['c'], 90)} & {med(e['a'], 90)} & {med(sv, 90)} & "
                       f"{100 * np.mean([x < y for x, y in pairs]):.0f}\\% \\\\")
    write("conf-error", out)

    # 4. the report of the method
    out = []
    names = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}
    for n, rs in [("Laws on the menu", menu), ("Held-out laws", held), ("Random laws", rand), ("All, one regressor", one), ("Two regressors", two)]:
        for v in names:
            sub = [r for r in rs if r["diagnostic"]["verdict"] == v]
            if not sub:
                continue
            sel = [r["arms"][r["diagnostic"]["arm"]] for r in sub]
            out.append(f"{n} & {names[v]} & {len(sub)} & {pct(s['recovered'] for s in sel)} & {pct(s['rel_error'] < 0.1 for s in sel)} & "
                       f"{pct(s['rel_error'] < 0.2 for s in sel)} & {med([s['rel_error'] for s in sel])} & {pct(s['coverage'] for s in sel)} \\\\")
        out.append(r"\addlinespace")
    write("conf-verdict", out[:-1])

    # 5. unconditional inference
    inf = [r for r in read(OUT_DIR / "inference.jsonl") if "error" not in r and r["B"] and r["A"]]
    names = ["f_q25", "f_q50", "f_q75", "elasticity"]
    igroups = [("All runs", inf), ("Laws on the menu, strong instruments", [r for r in inf if r["grid"] == "fresh" and r["design"] != "D5"]),
               ("Laws on the menu, weak instrument", [r for r in inf if r["design"] == "D5"]),
               ("Laws off the menu", [r for r in inf if r["grid"] != "fresh"]),
               ("Form recovered", [r for r in inf if r["recovered"]]),
               ("Form recovered, strong instruments", [r for r in inf if r["recovered"] and r["design"] != "D5"]),
               ("Form not recovered", [r for r in inf if not r["recovered"]]),
               (r"\quad of which within 0.1 sd of the law", [r for r in inf if not r["recovered"] and r["rel_error"] < 0.1]),
               ("Reported concordant", [r for r in inf if r["verdict"] == "identified"]),
               ("Reported discordant", [r for r in inf if r["verdict"] == "weakly identified"]),
               ("Reported rejected", [r for r in inf if r["verdict"] == "rejected"])]
    out = []
    for n, rs in igroups:
        cells = [f"{100 * np.mean([r['B'][t]['cover'] for r in rs]):.0f}" for t in names]
        cells_a = [f"{100 * np.mean([r['A'][t]['cover'] for r in rs]):.0f}" for t in names]
        rej = [r["B"]["J"]["reject"] for r in rs if r["B"]["J"]["reject"] is not None]
        out.append(f"{n} & {len(rs)} & " + " & ".join(cells) + " & " + " & ".join(cells_a) + f" & {100 * np.mean(rej):.0f} \\\\")
    write("conf-inference", out)

    # numbers quoted in the text
    facts = dict(
        n_runs=len(rows), concordant_within02_with_form=[sum(1 for r in one if r["diagnostic"]["verdict"] == "identified" and r["arms"]["c"]["coverage"] and r["arms"]["c"]["rel_error"] > 0.2),
                                                           sum(1 for r in one if r["diagnostic"]["verdict"] == "identified" and r["arms"]["c"]["coverage"])],
        verdict_by_design={d: {v: sum(1 for r in one if r["design"] == d and r["diagnostic"]["verdict"] == v) for v in names_v} for d in ("D1", "D2", "D3", "D5", "D9")
                           for names_v in [("identified", "weakly identified", "rejected")]},
        median_candidates={a: float(np.median([r["arms"][a]["n_candidates"] for r in rows if a in r["arms"]])) for a in arms},
        strong_menu_c=[sum(rec(strong(menu), "c")), len(strong(menu))], strong_menu_a=[sum(rec(strong(menu), "a")), len(strong(menu))],
        strong_menu_b=[sum(rec(strong(menu), "b")), len(strong(menu))])
    (OUT_DIR / "facts.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")
    print(json.dumps(facts))


if __name__ == "__main__":
    main()
