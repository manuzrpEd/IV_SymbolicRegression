r"""Phase 14: the LaTeX tables of the laws and of the results.

    python experiments/phase14_tables.py     # -> paper/sections/second-laws.tex, second-newlaws.tex and, when
                                             #    phase14/analysis.jsonl exists, second-results.tex,
                                             #    second-secondary.tex and second-new.tex
    python experiments/phase14_tables.py --trial   # the result tables from the trial runs, into phase14/trial/

The tables of the laws are written from phase14/laws.json; formulas are printed as code, with constants rounded
to three significant digits for display (the file of the laws has them in full). The tables of the results hold
the same counts as phase14/summary.md, which `phase14.py --part report` writes from the same file.
"""
from __future__ import annotations

import argparse
import json
import re
import statistics
from pathlib import Path

ROOT = Path(__file__).parent
LAWS = json.loads((ROOT / "phase14" / "laws.json").read_text())["laws"]
META = {l["name"]: l for l in LAWS}
OUT = ROOT.parent / "paper" / "sections"
HEAD = "% written by experiments/phase14_tables.py\n"
N, N_LARGE = 2000, 8000
DESCRIPTION = {
    "arctan": "arctangent", "wave": "log with a wave", "cosroot": "root with a wave", "localwave": "log with a local wave",
    "threeknots": "three knots",
}
SETTING = {"strong": "Strong instrument", "medium": "Intermediate instrument", "het": "Heteroskedastic error",
           "D9": "Nonlinear confounding"}


def short(expr: str) -> str:
    def rnd(m):
        x = float(m.group(0))
        s = f"{x:.3g}"
        return s
    e = re.sub(r"(?<![\w.])\d+\.\d{4,}", rnd, expr)
    e = e.replace("x0", "x").replace("**", "^").replace("+ -", "- ").replace("Max", "max")
    return e


def tex(code: str) -> str:
    return "\\code{" + code.replace("^", "\\^{}").replace("_", "\\_") + "}"


def law_tables() -> None:
    out = [l for l in LAWS if l["group"] == "out"]
    new = [l for l in LAWS if l["group"] == "new"]
    rows = []
    for l in out:
        name = DESCRIPTION.get(l["name"], f"drawn, $\\lambda = {l['lam']}$")
        rows.append(f"{tex(l['name'])} & {name} & {tex(short(l['expr']))} \\\\")
    # the closing rule is written here: an \input placed just before \bottomrule in a tabular does not compile
    (OUT / "second-laws.tex").write_text(HEAD + "\n".join(rows) + "\n\\bottomrule\n", encoding="utf-8")
    rows = [f"{tex(l['name'])} & {l['constants']} & {l['nodes']} & {l['sd']:.2f} & {tex(short(l['expr']))} \\\\" for l in new]
    (OUT / "second-newlaws.tex").write_text(HEAD + "\n".join(rows) + "\n\\bottomrule\n", encoding="utf-8")
    print(len(out), len(new), "laws")


def med(xs) -> str:
    xs = [x for x in xs if x is not None]
    return f"{statistics.median(xs):.2f}" if xs else "--"


def share(k: int, n: int) -> str:
    return f"{100 * k / n:.0f}\\%" if n else "--"


def count(k: int, n: int) -> str:
    return f"{k} of {n}" if n else "--"


def main_row(name: str, rs: list[dict]) -> str:
    e = lambda k: med([r["error"].get(k) for r in rs])  # noqa: E731
    closer = sum(r["error"]["method"] < r["error"]["sieve"] for r in rs)
    conc = [r for r in rs if r["verdict"] == "identified"]
    return (f"{name} & {len(rs)} & {share(closer, len(rs))} & {e('method')} & {e('sieve')} & {e('pen')} & {e('pick')} & {e('templates')} & "
            f"{len(conc)} & {count(sum(r['error']['method'] <= 0.1 for r in conc), len(conc))} & "
            f"{count(sum(r['error']['method'] <= 0.2 for r in conc), len(conc))} \\\\")


def second_row(name: str, rs: list[dict]) -> str:
    f = lambda k: med([r["error_fresh"].get(k) for r in rs])  # noqa: E731
    d = lambda k: med([r["error_deriv"].get(k) for r in rs])  # noqa: E731
    b = lambda k: f"{share(sum(r[k]['covers'] for r in rs), len(rs))} & {med([r[k]['half'] for r in rs])}"  # noqa: E731
    return (f"{name} & {len(rs)} & {f('method')} & {f('sieve')} & {f('pen')} & {d('method')} & {d('sieve')} & {d('pen')} & "
            f"{b('band_cv')} & {b('band_Jplus2')} & {b('band_formula')} \\\\")


def law_name(name: str) -> str:
    lam = META[name].get("lam")
    return tex(name) + (f", $\\lambda = {lam}$" if lam else "")


def result_tables(analysis: Path, out: Path) -> None:
    rows = {}
    for line in analysis.read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if "exception" not in r:
            rows[(r["grid"], r["law"], r["n"], r["seed"], r["setting"])] = r
    rows = list(rows.values())
    o = [r for r in rows if r["grid"] == "out"]
    o2 = [r for r in o if r["n"] == N]
    big = [r for r in o if r["n"] == N_LARGE]
    new = [r for r in rows if r["grid"] == "new"]
    groups = [("All, $n = 2{,}000$", o2)] + [(SETTING[s], [r for r in o2 if r["setting"] == s]) for s in SETTING]
    groups = [g for g in groups if g[1]]
    tail = [("Strong instrument, $n = 8{,}000$", big)] if big else []
    by_law = [(law_name(l["name"]), [r for r in o2 if r["law"] == l["name"]]) for l in LAWS if l["group"] == "out"]
    by_law = [g for g in by_law if g[1]]
    for fname, row in (("second-results.tex", main_row), ("second-secondary.tex", second_row)):
        lines = [row(*g) for g in groups] + ["\\addlinespace"] + [row(*g) for g in tail] + ["\\addlinespace"] + [row(*g) for g in by_law]
        (out / fname).write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")
    ng = [("All", new), ("Two constants", [r for r in new if META[r["law"]]["constants"] == 2]),
          ("Three constants", [r for r in new if META[r["law"]]["constants"] == 3])]
    lines = []
    for name, rs in ng:
        if not rs:
            continue
        e = lambda k: med([r["error"].get(k) for r in rs])  # noqa: E731
        conc = [r for r in rs if r["verdict"] == "identified"]
        lines.append(
            f"{name} & {len(rs)} & {share(sum(r['coverage'] for r in rs), len(rs))} & {share(sum(r['recovered'] for r in rs), len(rs))} & "
            f"{len({r['law'] for r in rs if r['recovered']})} of {len({r['law'] for r in rs})} & "
            f"{share(sum(r['error']['method'] < r['error']['sieve'] for r in rs), len(rs))} & {e('method')} & {e('sieve')} & "
            f"{len(conc)} & {count(sum(r['error']['method'] <= 0.1 for r in conc), len(conc))} & "
            f"{count(sum(r['error']['method'] <= 0.2 for r in conc), len(conc))} \\\\")
    (out / "second-new.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")
    print(len(rows), "runs in the result tables")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--trial", action="store_true")
    a = ap.parse_args()
    if a.trial:
        result_tables(ROOT / "phase14" / "trial" / "analysis.jsonl", ROOT / "phase14" / "trial")
    else:
        law_tables()
        if (ROOT / "phase14" / "analysis.jsonl").exists():
            result_tables(ROOT / "phase14" / "analysis.jsonl", OUT)
