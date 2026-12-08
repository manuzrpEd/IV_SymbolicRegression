r"""Phase 15: the LaTeX tables of the laws and of the results.

    python experiments/phase15_tables.py     # -> paper/sections/third-laws.tex, third-results.tex

The table of the results holds the same counts as phase15/summary.md, which `phase15.py --part report` writes
from the same file (phase15/analysis.jsonl). Formulas are printed as code, as in phase14_tables.py.
"""
from __future__ import annotations

import json
from pathlib import Path

from phase14_tables import short, tex

ROOT = Path(__file__).parent
OUT = ROOT.parent / "paper" / "sections"
HEAD = "% written by experiments/phase15_tables.py\n"
THRESHOLD = 0.10
SETTING = {"strong": "Strong instrument", "het": "Heteroskedastic error", "D9": "Nonlinear confounding",
           "D2": "Heteroskedastic first stage"}
DESCRIPTION = {"atanlog": "arctangent of the log", "fastwave": "log with a fast wave", "ratiowave": "ratio with a wave",
               "twokinks": "two kinks"}
IN_LAWS = ("log", "power", "kink", "saturation")


def row(name: str, rs: list[dict]) -> str:
    def within(xs, t):
        return sum(r["error"]["method"] <= t for r in xs)

    def of(k, n):
        return f"{k} of {n}" if n else "--"

    c = [r for r in rs if r["verdict"] == "identified"]
    a = [r for r in c if r["check"]["dev"] <= THRESHOLD]
    return (f"{name} & {len(rs)} & {len(c)} & {of(within(c, .1), len(c))} & {of(within(c, .2), len(c))} & {len(a)} & "
            f"{of(within(a, .1), len(a))} & {of(within(a, .2), len(a))} & {within(c, .2) - within(a, .2)} & "
            f"{(len(c) - within(c, .2)) - (len(a) - within(a, .2))} \\\\")


if __name__ == "__main__":
    laws = json.loads((ROOT / "phase15" / "laws.json").read_text())["laws"]
    rows = [f"{tex(l['name'])} & {DESCRIPTION.get(l['name'], 'drawn, $\\lambda = ' + str(l['lam']) + '$')} & {tex(short(l['expr']))} \\\\"
            for l in laws]
    (OUT / "third-laws.tex").write_text(HEAD + "\n".join(rows) + "\n\\bottomrule\n", encoding="utf-8")
    R = [json.loads(l) for l in (ROOT / "phase15" / "analysis.jsonl").open(encoding="utf-8")]
    assert len(R) == 512 and not any("exception" in r for r in R)
    o, i = [r for r in R if r["grid"] == "out"], [r for r in R if r["grid"] == "in"]
    # the heading of the first block is written in third.tex: a multicolumn cannot be the first thing that an
    # input gives to a tabular
    lines = [row("All", o)]
    lines += [row("\\quad " + v, [r for r in o if r["setting"] == k]) for k, v in SETTING.items()]
    lines.append("\\addlinespace")
    for l in laws:
        lines.append(row("\\quad " + tex(l["name"]), [r for r in o if r["law"] == l["name"]]))
    lines += ["\\addlinespace", "\\multicolumn{10}{@{}l}{\\emph{Four textbook laws}} \\\\", row("All", i)]
    lines += [row("\\quad " + v, [r for r in i if r["setting"] == k]) for k, v in SETTING.items()]
    lines.append("\\addlinespace")
    lines += [row("\\quad " + tex(k), [r for r in i if r["law"] == k]) for k in IN_LAWS]
    (OUT / "third-results.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")
    print(len(laws), "laws;", len(R), "runs")
