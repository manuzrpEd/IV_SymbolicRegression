r"""Phase 16: the LaTeX table of the results.

    python experiments/phase16_tables.py     # -> paper/sections/fourth-results.tex

The table holds the same counts as phase16/summary.md, which `phase16.py --part report` writes from the same file
(phase16/analysis.jsonl), with two more columns from that file: the median first-stage F and the number of runs in
which the selected formula is closer to the law than the cross-validated sieve.
"""
from __future__ import annotations

import json
import statistics
from pathlib import Path

ROOT = Path(__file__).parent
OUT = ROOT.parent / "paper" / "sections"
HEAD = "% written by experiments/phase16_tables.py\n"
THRESHOLD = 0.10
CELL = {"strong8": "Strong instrument, $n = 8{,}000$", "het8": "Heteroskedastic error, $n = 8{,}000$",
        "medium2": "Intermediate instrument, $n = 2{,}000$", "medium8": "Intermediate instrument, $n = 8{,}000$"}


def row(name: str, rs: list[dict]) -> str:
    def within(xs, t):
        return sum(r["error"]["method"] <= t for r in xs)

    def of(k, n):
        return f"{k} of {n}" if n else "--"

    c = [r for r in rs if r["verdict"] == "identified"]
    a = [r for r in c if r["check"]["dev"] <= THRESHOLD]
    f = statistics.median(r["first_stage_F"][0] for r in rs)
    closer = sum(r["error"]["method"] < r["error"]["sieve"] for r in rs)
    return (f"{name} & {len(rs)} & {f:.0f} & {len(c)} & {of(within(c, .1), len(c))} & {of(within(c, .2), len(c))} & "
            f"{len(a)} & {of(within(a, .1), len(a))} & {of(within(a, .2), len(a))} & {within(c, .2) - within(a, .2)} & "
            f"{(len(c) - within(c, .2)) - (len(a) - within(a, .2))} & {closer} \\\\")


if __name__ == "__main__":
    R = [json.loads(l) for l in (ROOT / "phase16" / "analysis.jsonl").open(encoding="utf-8")]
    assert len(R) == 384 and not any("exception" in r for r in R)
    o, i = [r for r in R if r["grid"] == "out"], [r for r in R if r["grid"] == "in"]
    # the heading of the first block is written in third.tex: a multicolumn cannot be the first thing that an
    # input gives to a tabular
    lines = [row("All", o)]
    lines += [row("\\quad " + v, [r for r in o if r["setting"] == k]) for k, v in CELL.items()]
    lines += ["\\addlinespace", "\\multicolumn{12}{@{}l}{\\emph{Four textbook laws}} \\\\", row("All", i)]
    lines += [row("\\quad " + v, [r for r in i if r["setting"] == k]) for k, v in CELL.items()]
    (OUT / "fourth-results.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")
    print(len(R), "runs")
