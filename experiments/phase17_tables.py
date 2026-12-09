r"""Phase 17: the LaTeX tables of the laws and of the results.

    python experiments/phase17_tables.py
    # -> paper/sections/fifth-results.tex, fifth-verdicts.tex, fifth-baselines.tex, fifth-laws.tex, fifth-bylaw.tex,
    #    fifth-size.tex, fifth-sens.tex, fifth-enigh.tex

The tables of the evaluation hold the same counts as phase17/summary.md, which `phase17.py --part report` writes from
the same file (phase17/analysis.jsonl); the script checks the primary counts against that file. The tables of the
size study and of the sensitivity are the tables of phase17/size.md and phase17/sensitivity.md, read from those
files and set in LaTeX. Formulas are printed as code, as in phase14_tables.py.
"""
from __future__ import annotations

import json
import re
import statistics
from pathlib import Path

from phase14 import sign_test
from phase14_tables import short, tex

ROOT = Path(__file__).parent
P17 = ROOT / "phase17"
OUT = ROOT.parent / "paper" / "sections"
HEAD = "% written by experiments/phase17_tables.py\n"
THRESHOLD = 0.10
CELL = {"strong": "D1", "D9": "D9, nonlinear confounding", "D7": "D7, uniform instrument, $t(5)$ shocks",
        "D8": "D8, first stage in $Z^2$", "het": "D1 with the heteroskedastic error", "D2": "D2, heteroskedastic first stage",
        "strong8": "D1, $n = 8{,}000$"}
HOLDS = ("strong", "D9", "D7", "D8", "strong8")
FAMILY = {"wave": "Waves in $\\log x$", "step": "Smooth steps in $\\log x$", "level": "A step in $x$", "bump": "A local oscillation"}
IN_LAWS = ("log", "power", "kink", "saturation")
BASELINE = {"sieve": "Cross-validated sieve", "pen": "Penalized sieve", "kiv": "Kernel IV", "cf": "Control-function spline"}
SIZE = {"D1": "D1", "het": "D1 with the heteroskedastic error", "D2": "D2", "D5": "D5, weak instrument", "D7": "D7",
        "D9": "D9", "D1, n = 8,000": "D1, $n = 8{,}000$", "D7, n = 8,000": "D7, $n = 8{,}000$"}


def E(r):
    return r["error"]["method"]


def conc(r):
    return r["verdict"] == "identified"


def amend(r):
    return conc(r) and r["check"]["dev"] <= THRESHOLD


def within(xs, t):
    return sum(E(r) <= t for r in xs)


def of(k, n):
    return f"{k} of {n}" if n else "--"


def row(name: str, rs: list[dict]) -> str:
    c = [r for r in rs if conc(r)]
    a = [r for r in c if amend(r)]
    f = statistics.median(r["first_stage_F"][0] for r in rs)
    return (f"{name} & {len(rs)} & {f:.0f} & {len(c)} & {of(within(c, .1), len(c))} & {of(within(c, .2), len(c))} & "
            f"{len(a)} & {of(within(a, .1), len(a))} & {of(within(a, .2), len(a))} & {within(c, .2) - within(a, .2)} & "
            f"{(len(c) - within(c, .2)) - (len(a) - within(a, .2))} \\\\")


def verdict_rows(o: list[dict]) -> list[str]:
    groups = [o, [r for r in o if r["setting"] in HOLDS], [r for r in o if r["setting"] not in HOLDS]]
    cats = [("Amended positive", amend), ("Positive, withheld by the check", lambda r: conc(r) and not amend(r)),
            ("Discordant", lambda r: r["verdict"] == "weakly identified"), ("Rejected", lambda r: r["verdict"] == "rejected"),
            ("All", lambda r: True)]
    lines = []
    for name, fn in cats:
        cells = []
        for rs in groups:
            g = [r for r in rs if fn(r)]
            cells.append(f"{len(g)} & {within(g, .1)} & {within(g, .2) - within(g, .1)} & {len(g) - within(g, .2)}")
        if name == "All":
            lines.append("\\midrule")
        lines.append(f"{name} & " + " & ".join(cells) + " \\\\")
    return lines


def q90(v):
    v = sorted(v)
    return v[min(len(v) - 1, int(.9 * len(v)))]


def baseline_rows(rs: list[dict]) -> list[str]:
    lines = []
    for b, name in BASELINE.items():
        k = sum(r["error"]["method"] < r["error"][b] for r in rs)
        law = {}
        for r in rs:
            law.setdefault(r["law"], []).append(r["error"]["method"] < r["error"][b])
        maj = sum(sum(v) > len(v) / 2 for v in law.values())
        kf = sum(r["error_fresh"]["method"] < r["error_fresh"][b] for r in rs)
        kd = sum(r["error_deriv"]["method"] < r["error_deriv"][b] for r in rs)
        p = sign_test(k, len(rs))
        ptxt = f"{p:.2f}" if p >= 0.01 else ("{:.3f}".format(p) if p >= 0.001 else "$<0.001$")
        lines.append(f"\\quad {name} & {k} & {ptxt} & {maj} & {statistics.median(r['error']['method'] for r in rs):.3f} & "
                     f"{statistics.median(r['error'][b] for r in rs):.3f} & {q90([r['error']['method'] for r in rs]):.3f} & "
                     f"{q90([r['error'][b] for r in rs]):.3f} & {sum(r['error'][b] <= .2 for r in rs)} & {kf} & {kd} & "
                     f"{statistics.median(r['error_deriv']['method'] for r in rs):.3f} & {statistics.median(r['error_deriv'][b] for r in rs):.3f} \\\\")
    return lines


def md_table(path: Path, heading: str | None) -> list[list[str]]:
    """The rows of the first table after `heading` (or of the first table of the file) in a Markdown file."""
    L = path.read_text(encoding="utf-8").splitlines()
    i = 0 if heading is None else next(k for k, l in enumerate(L) if l.strip() == heading) + 1
    while not L[i].startswith("|"):
        i += 1
    rows = []
    for l in L[i + 2:]:
        if not l.startswith("|"):
            break
        rows.append([c.strip() for c in l.strip().strip("|").split("|")])
    return rows


if __name__ == "__main__":
    laws = json.loads((P17 / "laws.json").read_text())["laws"]
    R = [json.loads(l) for l in (P17 / "analysis.jsonl").open(encoding="utf-8")]
    assert len(R) == 1420 and not any("exception" in r for r in R)
    o, i = [r for r in R if r["grid"] == "out"], [r for r in R if r["grid"] == "in"]
    assert len(o) == 1120 and len(i) == 140
    summary = (P17 / "summary.md").read_text(encoding="utf-8")
    a_all = [r for r in o if amend(r)]
    assert f"| All (P1) | 1120 | {sum(conc(r) for r in o)} |" in summary and f"| {len(a_all)} | " in summary
    assert f"{within(a_all, .2)}/{len(a_all)}" in summary

    # the laws
    kind = {"wave": lambda l: f"wave, $\\lambda = {l['lam']:g}$", "step": lambda l: "two smooth steps", "level": lambda l: "step in $x$",
            "bump": lambda l: "local oscillation"}
    rows = [f"{tex(l['name'])} & {kind[l['family']](l)} & {tex(short(l['expr']))} \\\\" for l in laws]
    (OUT / "fifth-laws.tex").write_text(HEAD + "\n".join(rows) + "\n\\bottomrule\n", encoding="utf-8")

    # the results: the heading of the first block is written in fifth.tex (a multicolumn cannot be the first thing
    # that an input gives to a tabular)
    fam = {"p17_" + l["name"]: l["family"] for l in laws}
    lines = [row("All", o)]
    lines += [row("\\quad " + v, [r for r in o if r["setting"] == k]) for k, v in CELL.items()]
    lines.append("\\addlinespace")
    lines += [row("\\quad " + v, [r for r in o if fam[r["law"]] == k]) for k, v in FAMILY.items()]
    lines += ["\\addlinespace", "\\multicolumn{11}{@{}l}{\\emph{Four textbook laws}} \\\\", row("All", i)]
    lines += [row("\\quad " + v, [r for r in i if r["setting"] == k]) for k, v in CELL.items()]
    (OUT / "fifth-results.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")

    (OUT / "fifth-verdicts.tex").write_text(HEAD + "\n".join(verdict_rows(o)) + "\n\\bottomrule\n", encoding="utf-8")

    n2, n8 = [r for r in o if r["n"] == 2000], [r for r in o if r["n"] == 8000]
    lines = baseline_rows(n2) + ["\\addlinespace", f"\\multicolumn{{13}}{{@{{}}l}}{{\\emph{{$n = 8{{,}}000$, D1 ({len(n8)} runs)}}}} \\\\"] + baseline_rows(n8)
    (OUT / "fifth-baselines.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")

    # by law
    lines = []
    for l in laws:
        rs = [r for r in o if r["law"] == "p17_" + l["name"]]
        c = [r for r in rs if conc(r)]
        a = [r for r in c if amend(r)]
        if l["name"].endswith(("_1", "025a")) and lines:
            lines.append("\\addlinespace")
        lines.append(f"{tex(l['name'])} & {len(c)} & {within(c, .2)} & {len(a)} & {within(a, .1)} & {within(a, .2)} & {within(rs, .2)} & "
                     f"{statistics.median(E(r) for r in rs):.3f} & {statistics.median(r['error']['sieve'] for r in rs):.3f} & "
                     f"{statistics.median(r['error']['pen'] for r in rs):.3f} & {statistics.median(r['error']['cf'] for r in rs):.3f} & "
                     f"{sum(E(r) < r['error']['sieve'] for r in rs)} \\\\")
    (OUT / "fifth-bylaw.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")

    # the size study and the sensitivity: the tables of the two reports
    rows = md_table(P17 / "size.md", "## By design, the four laws pooled")
    assert len(rows) == 8
    lines = [f"{SIZE[r[0]]} & " + f"{int(r[1]):,}".replace(",", "{,}") + f" & {r[2]} & " + " & ".join(r[3:]) + " \\\\" for r in rows]
    (OUT / "fifth-size.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")
    if (P17 / "sensitivity.md").exists():
        rows = md_table(P17 / "sensitivity.md", None)
        name = lambda v: "Default" if v == "default" else "$" + re.sub(r"^(\w) = ", r"\1 = ", v) + "$"  # noqa: E731
        lines = [f"{name(r[0])} & " + " & ".join(r[1:]) + " \\\\" for r in rows]
        (OUT / "fifth-sens.tex").write_text(HEAD + "\n".join(lines) + "\n\\bottomrule\n", encoding="utf-8")
    # the application: selection and functionals by sample and weighting, from phase17/enigh_use.md
    md = P17 / "enigh_use.md"
    sel = {(r[0], r[1]): r for r in md_table(md, "## Selection, verdict and set")}
    text = md.read_text(encoding="utf-8").splitlines()
    heads = [l for l in text if l.startswith("### ")]
    label = {"S0": "All households", "c2k0": "Two members, no minors", "c3k1": "Three members, one minor", "c4k2": "Four members, two minors"}
    num = lambda c: c.replace(" to ", "--").replace("-", "$-$") if c.startswith("-") or " -" in c else c.replace(" to ", "--")  # noqa: E731
    lines = []
    for h in heads:
        s_ = h[4:].split(":")[0]
        fun = md_table(md, h)
        for wgt in ("U", "W"):
            g = {r[1].split(" (")[0].split(":")[0]: r for r in fun if r[0] == wgt}
            acc = next(r for r in fun if r[0] == wgt and r[1].startswith("Accepted forms"))
            m = re.search(r"\((\d+)\)", acc[1])
            sr = sel[(s_, wgt)]
            cells = [label[s_] if wgt == "U" else "", f"{int(sr[2]):,}".replace(",", "{,}") if wgt == "U" else "", wgt, sr[9], m.group(1)]
            for col in (3, 7):  # share at the median, elasticity at the median
                cells += [num(g["Selected formula"][col]), num(acc[col]), num(g["Working–Leser"][col]), num(g["Quadratic"][col]), num(g["Sieve 2SLS"][col])]
            lines.append(" & ".join(cells) + " \\\\")
        lines.append("\\addlinespace")
    (OUT / "fifth-enigh.tex").write_text(HEAD + "\n".join(lines[:-1]) + "\n\\bottomrule\n", encoding="utf-8")
    print(len(laws), "laws;", len(R), "runs")
