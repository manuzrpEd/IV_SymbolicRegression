"""Phase 44: the tables and figures of the paper from the records of the study with the searches in every replication,
the polynomial rivals with their degree by AIC and cross-validation, the truths away from the additive form, the samples
of the survey as they are, the control spline under the sine, 399 resamples and the size of the tests.

    python experiments/phase44_tables.py                    # paper/tables/p44_*.tex, paper/figures/p44_*.pdf, phase44/facts.md
    python experiments/phase44_tables.py --facts            # phase44/facts.md only (the numbers that the text quotes)
    python experiments/phase44_tables.py --partial          # the same before the study has ended (cells are incomplete)
    python experiments/phase44_tables.py --dir D --out O    # records in the folder D; writes O/tables, O/figures, O/facts.md

Reads `mc.jsonl`, `survey.jsonl`, `ctrl.jsonl`, `b399.jsonl`, `size.jsonl`, `app.jsonl`, `report.md` and
`expectations.md` of the folder (written by `phase44.py` and `phase44_expect.py`) and `phase44/calibration.json`. Fits
nothing; the only computation on data is the distance of each truth to the additive form and to the cubic in the two
logs, by the lines of `phase44.calib` (least squares on the households of the survey).

Written while the study was running, before any of its records was read, and tested on the trial records of
`phase44/trial/` only. The expectations H1-H13 are scored by `phase44_expect.py`, committed with the specification: this
script takes "met / not met" from `expectations.md`; it computes the same numbers again only to check that the two agree
(`cross-check` lines of the output), and it compares its medians, coverages, lengths, ratios and rates with `report.md`.
The definitions (records without an error, coverage, the functionals, the paired interval of a ratio of medians with its
seed) are those of `phase44.py`, imported or repeated line by line.

It runs on incomplete records: a cell with no record gives no row, every caption states the replications it used, and
the output begins with the replications of every cell of the design. Without `--partial` it refuses to read the folder
of the study while `logs/chain_done.txt` is missing.

Names of the paper: the procedure = G5_u2 (D) with the interval B5_u2 (I); arm s = with the three searches among the
candidates, arm ns = without; Br5_u2 = the interval with the statistics of the forms that passed recentred in the
resamples; Bc5_u2 = the interval with the tuning of the spline chosen again in every resample; W5_u2 = the tests of the
sample held; pli, pli_aic, pli_cv = the polynomial in the two logs with products, its degree by BIC, AIC,
cross-validation; cubic; pli_bma, pli_mma = the averages over the three degrees with BIC and Mallows weights; T = the BIC
choice among the textbook templates; F1 = the first-ranked formula without tests; A5 = the BIC average of the five first
forms without tests; PT_add, PT_tl, PT_seq = the pretest rivals; lasso = post-lasso; cf = the spline of the first step;
cf_u2 = the richer spline. F1 and A5 depend on the candidates, so beside D of an arm they are those of the same arm;
every other rival is computed once (arm ns).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase44 as P  # noqa: E402  (imported, not changed; it imports phase42 first, which sets the thread variables)

import argparse  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

P42 = P.P42
ROOT = Path(__file__).resolve().parent.parent
D, I = "G5_u2", "B5_u2"
J_EL, J_SZ, J_MEL = P42.J_EL, P42.J_SZ, P42.J_MEL
NAN = float("nan")
LISTED = ("addlog", "translog", "quaids", "lib")  # the pool of H3
OFF = ("pli3", "rbf", "sr")
TNAME = {"addlog": "Additive in logs", "translog": "Translog", "quaids": "Quadratic in log expenditure", "pli3": "Cubic in logs with products",
         "rbf": "Gaussian bumps", "lib": "Library form", "sr": "Searched formula", "bump25": "Additive plus bumps, 0.25", "bump50": "Additive plus bumps, 0.50",
         "inter35": "Additive plus $\\log x_1 \\log x_2$", "kink35": "Additive plus a kink", "logis35": "Additive plus a logistic term", "sizex35": "Additive plus $\\log x_1 / x_2$"}
SHORT = {"addlog": "Additive", "translog": "Translog", "quaids": "Quadratic", "lib": "Library", "pli3": "Cubic", "rbf": "Bumps", "sr": "Searched", "bump25": "Add.+bumps 0.25",
         "bump50": "Add.+bumps 0.50", "inter35": "Add.+product", "kink35": "Add.+kink", "logis35": "Add.+logistic", "sizex35": "Add.+size ratio"}
SHARE = {"food_home": "Food at home", "food_away": "Food away from home", "energy": "Energy", "clothing": "Clothing", "public_transport": "Public transport",
         "vehicle_fuel": "Vehicle fuel", "communications": "Communications", "leisure": "Leisure"}
SNAME = {"E95": "UK 1995", "BDP": "UK 1980--82", "SHIW": "Italy 2010"}
DESIGN = {"hh": "households", "psu": "whole sampling units", "iid": "independent rows", "blk": "sampling units kept together"}
JVCOLS = {"jv4": "3", "jv5": "4 (the procedure)", "jv7": "6", "jv9": "8", "jvcv": "chosen by cross-validation"}
SRC = "% Written by experiments/phase44_tables.py from "

OD = P.OUT  # the folder of the records; set by `main`
TAB, FIG, FACTS = ROOT / "paper" / "tables", ROOT / "paper" / "figures", P.OUT / "facts.md"
REL = "experiments/phase44/"
REC: dict = {}  # kind -> records without an error
BY: dict = {}  # (kind, truth, n, variant) -> records
NOTES: list = []  # what the reader found (unreadable lines, repeated keys, errors)


# ------------------------------------------------------------------------------------------------------------- records
def read_jsonl(p: Path) -> tuple[list, int]:
    out, bad = [], 0
    if not p.exists():
        return out, bad
    with p.open(encoding="utf-8") as f:
        for line in f:
            if line.strip():
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    bad += 1  # the last line of a file that is being written
    return out, bad


def load(od: Path) -> None:
    """The records without an error; a key written twice keeps its last record (APP: one record a unit)."""
    REC.clear(), BY.clear(), NOTES.clear(), _CELL.clear(), _RATIO.clear()
    for kind, name in P.FILE.items():
        rows, bad = read_jsonl(od / name)
        good = [r for r in rows if "error" not in r]
        key = (lambda r: (r["truth"], r["variant"])) if kind == "app" else P.key
        last = {key(r): r for r in good}
        REC[kind] = list(last.values())
        NOTES.append(f"{name}: {len(rows) + bad} lines, {len(rows) - len(good)} with an error, {bad} unreadable, {len(good) - len(last)} repeated keys, {len(last)} records used")
        for r in REC[kind]:
            BY.setdefault((r["kind"], r["truth"], r["n"], r["variant"]), []).append(r)


def expected() -> dict:
    """The replications of every cell of the design (`phase44.units`, without building the units)."""
    e = {}
    for t, n, v in P.mc_cells():
        e[("mc", t, n, v)] = P.R_MC_8000 if n == 8000 else (P.R_MC_OLD if t in P.OLD else P.R_MC_NEW)
    for v, n in P.SURVEY_CELLS:
        e[("survey", "survey", n, v)] = P.R_SURVEY[n]
    for t in P.CTRL_TRUTHS:
        e[("ctrl", t, 2000, "cfout")] = P.R_CTRL
        e[("mc", t, 2000, "cfz")] = P.R_CTRL
    for t, n, v in P.B399_CELLS:
        e[("b399", t, n, v)] = P.R_399
    for t in P.SIZE_TRUTHS:
        for n in P.SIZE_N:
            for v in P.SIZE_DESIGNS:
                e[("size", t, n, v)] = P.R_SIZE[n]
    return e


def count_lines() -> tuple[list[str], bool]:
    e = expected()
    L, full = [], True
    for k in list(e) + sorted(k for k in BY if k not in e and k[0] != "app"):
        rs = BY.get(k, [])
        want = e.get(k)
        s = sum("s" in r.get("arms", {}) for r in rs)
        ci = sum("ci" in r.get("arms", {}).get("ns", {}) for r in rs)
        full = full and (want is None or len(rs) >= want)
        L.append(f"{k[0]} {k[1]} n={k[2]} {k[3]}: {len(rs)}" + (" (not a cell of the design)" if want is None else f" of {want}") + (f"; with the searches {s}" if s else "") + (f"; with intervals {ci}" if ci else ""))
    a = len(REC.get("app", []))
    full = full and a >= 11
    L.append(f"app: {a} of 11 units")
    return L, full


_CELL: dict = {}


def cell(t, n=2000, v="base", kind="mc", arm=None) -> list[dict]:
    """The records of a cell (those with the arm, if one is named). The same list at every call."""
    k = (kind, t, n, v, arm)
    if k not in _CELL:
        rs = BY.get((kind, t, n, v), [])
        _CELL[k] = rs if arm is None else [r for r in rs if arm in r["arms"]]
    return _CELL[k]


def pool(ts, n=2000, v="base", kind="mc", arm=None) -> list[dict]:
    k = (kind, tuple(ts), n, v, arm, "pool")
    if k not in _CELL:
        _CELL[k] = [r for t in ts for r in cell(t, n, v, kind, arm)]
    return _CELL[k]


def arm_of(r, arm) -> dict:
    return r["arms"].get(r.get("jvcv") if arm == "jvcv" else arm, {})


def err(r, arm, e, k="error", bench=None) -> float:
    E = arm_of(r, arm).get("est", {}).get(e, {}).get("E")
    if E and bench and "by" in E and bench in E["by"]:
        E = E["by"][bench]
    x = None if not E else E.get(k)
    return NAN if x is None else float(x)


def vals(rs, arm, e, k="error", bench=None) -> np.ndarray:
    return np.array([err(r, arm, e, k, bench) for r in rs], float)


def med(rs, arm, e, k="error", bench=None) -> float:
    v = vals(rs, arm, e, k, bench)
    return float(np.median(v[np.isfinite(v)])) if np.isfinite(v).any() else NAN


def risk(rs, arm, e, bench=None) -> tuple[float, float, float]:
    """The mean, the root mean square and the 90th percentile of the function error (`phase44.risk`)."""
    v = vals(rs, arm, e, bench=bench)
    v = v[np.isfinite(v)]
    return (float(v.mean()), float(np.sqrt((v ** 2).mean())), float(np.quantile(v, 0.9))) if len(v) else (NAN, NAN, NAN)


_RATIO: dict = {}


def ratio(rs, a, b, k="error", bench=None) -> tuple[float, float, float, int]:
    """The ratio of the median error of a = (arm, estimator) to that of b over the replications with both, with the paired
    percentile interval of `phase44.ratio_ci` (its lines, its seed), and the number of pairs."""
    key = (id(rs), a, b, k, bench)
    if key in _RATIO and _RATIO[key][0] is rs:
        return _RATIO[key][1]
    x, y = vals(rs, *a, k, bench), vals(rs, *b, k, bench)
    ok = np.isfinite(x) & np.isfinite(y)
    pair = np.column_stack([x[ok], y[ok]])
    if len(pair) < 2 or not np.median(pair[:, 1]) > 0:
        out = (NAN, NAN, NAN, len(pair))
    else:
        idx = np.random.default_rng(P.SEED_PAIRED).integers(0, len(pair), (P.NB_PAIRED, len(pair)))
        with np.errstate(all="ignore"):
            dr = np.median(pair[idx, 0], axis=1) / np.median(pair[idx, 1], axis=1)
        dr = dr[np.isfinite(dr)]
        out = (float(np.median(pair[:, 0]) / np.median(pair[:, 1])), float(np.quantile(dr, 0.025)), float(np.quantile(dr, 0.975)), len(pair))
    _RATIO[key] = (rs, out)
    return out


def closer(rs, a, b, k="error", bench=None) -> tuple[int, int, int, int]:
    """(replications in which a is closer, among those in which the two differ; the same among all with both)."""
    x, y = vals(rs, *a, k, bench), vals(rs, *b, k, bench)
    ok = np.isfinite(x) & np.isfinite(y)
    d = ok & (np.abs(x - y) > 1e-9)
    return int((x[d] < y[d]).sum()), int(d.sum()), int((x[ok] < y[ok]).sum()), int(ok.sum())


def cov(rs, ci, j=J_EL, arm="ns", nest=None, bench=None) -> tuple[int, int, float]:
    """(intervals that cover, intervals, median length) by `phase44.cover`."""
    h, ln = P.cover(rs, arm, ci, j, nest=nest, bench=bench)
    return int(sum(h)), len(h), float(np.median(ln)) if ln else NAN


def reported(rs, arm="ns") -> float:
    v = [bool(arm_of(r, arm)["est"][D].get("rep")) for r in rs if D in arm_of(r, arm).get("est", {})]
    return float(np.mean(v)) if v else NAN


def check_rate(rs, arm="ns") -> float:
    v = [arm_of(r, arm)["check"]["p"] < 0.05 for r in rs if "p" in arm_of(r, arm).get("check", {})]
    return float(np.mean(v)) if v else NAN


def lfv_rate(rs, arm="ns", which="cf") -> float:
    v = [arm_of(r, arm)["x"]["lfv"][which][2] < 0.05 for r in rs if which in arm_of(r, arm).get("x", {}).get("lfv", {})]
    return float(np.mean(v)) if v else NAN


def test_rate(rs, e, g, arm="ns") -> float:
    """The share of replications in which the estimator e is rejected at 5% by the test g ("u2", "J", or "either")."""
    ts = [arm_of(r, arm)["est"][e]["t"] for r in rs if "t" in arm_of(r, arm).get("est", {}).get(e, {})]
    v = [(t["u2"][2] < 0.05 or t["J"][2] < 0.05) if g == "either" else t[g][2] < 0.05 for t in ts]
    return float(np.mean(v)) if v else NAN


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if not n:
        return NAN, NAN
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


# ---------------------------------------------------------------------------------------------------------- formatting
def tname(t: str) -> str:
    if t in TNAME:
        return TNAME[t]
    if t.startswith("srx_"):
        return "Searched on " + SHARE.get(t[4:], t[4:].replace("_", " ")).lower()
    return t.replace("_", "\\_")


def short(t: str) -> str:
    if t in SHORT:
        return SHORT[t]
    if t.startswith("srx_"):
        return "Searched (" + SHARE.get(t[4:], t[4:].replace("_", " ")).lower() + ")"
    return t


def plain(t: str) -> str:
    return re.sub(r"[$\\]", "", tname(t)).replace("log x_1 log x_2", "log x1 log x2").replace("log x_1 / x_2", "log x1 / x2")


def f3(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.3f}"


def f2(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.2f}"


def p1(x) -> str:
    """A share in percent, one decimal."""
    return "--" if x is None or not np.isfinite(x) else f"{100 * x:.1f}"


def p0(x) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{100 * x:.0f}\\%"


def rci(t, d=2) -> str:
    return "--" if not np.isfinite(t[0]) else f"{t[0]:.{d}f} [{t[1]:.{d}f}, {t[2]:.{d}f}]"


def tie(t) -> str:
    return "-" if not np.isfinite(t[0]) else ("tie" if t[1] <= 1 <= t[2] else ("below" if t[2] < 1 else "above"))


def cv(c, count=False) -> str:
    """Coverage in percent with its Monte Carlo standard error (and the number of intervals)."""
    h, n = c[0], c[1]
    if not n:
        return "--"
    p = h / n
    return f"{100 * p:.1f} ({100 * np.sqrt(p * (1 - p) / n):.1f}" + (f"; {n})" if count else ")")


def srate(v) -> str:
    """A rejection rate in percent with its 95% Wilson interval."""
    v = [bool(x) for x in v]
    if not v:
        return "--"
    lo, hi = wilson(sum(v), len(v))
    return f"{100 * np.mean(v):.1f} [{100 * lo:.1f}, {100 * hi:.1f}]"


def of(a, b) -> str:
    return "--" if not b else f"{a} of {b}"


def pc(a, b) -> str:
    return "--" if not b else f"{100 * a / b:.0f}\\%"


def num(x, d=3) -> str:
    return "--" if x is None or not np.isfinite(x) else f"{x:.{d}f}".replace("-", "$-$")


def at(v, j):
    return None if v is None or j >= len(v) or v[j] is None else float(v[j])


def iv(c, j, d=3) -> str:
    return "--" if not c or at(c.get("lo"), j) is None or at(c.get("hi"), j) is None else f"[{num(at(c['lo'], j), d)}, {num(at(c['hi'], j), d)}]"


def nfmt(n) -> str:
    return f"{n:,}".replace(",", "{,}")


def counts(ns) -> str:
    s = sorted({int(x) for x in ns if x})
    return "no" if not s else (str(s[0]) if len(s) == 1 else f"{s[0]} to {s[-1]}")


def table(src: str, caption: str, label: str, spec: str, head: list[str], rows: list[str], fit: bool = True) -> str:
    if not [r for r in rows if r != "\\addlinespace"]:
        ncol = len(re.sub(r"@\{[^}]*\}|\{[^}]*\}", "", spec))
        rows = [f"\\multicolumn{{{ncol}}}{{c}}{{no records}} \\\\"]
    L = [SRC + REL + src, "\\begin{table}[tbp]", "\\centering\\footnotesize", f"\\caption{{{caption}}}", f"\\label{{{label}}}"]
    L.append(("\\setlength{\\tabcolsep}{3pt}\\resizebox{\\textwidth}{!}{" if fit else "") + f"\\begin{{tabular}}{{{spec}}}")
    L += ["\\toprule", *head, "\\midrule", *rows, "\\bottomrule", "\\end{tabular}" + ("}" if fit else ""), "\\end{table}"]
    return "\n".join(L) + "\n"


def write(name: str, text: str) -> None:
    TAB.mkdir(parents=True, exist_ok=True)
    (TAB / name).write_text(text, encoding="utf-8", newline="\n")
    print("wrote", TAB / name)


def blocks() -> list[list[tuple]]:
    return [[(t, 2000) for t in P.OLD], [(t, 2000) for t in P.new_truths()], [(t, n) for n in sorted(P.MC_CELLS) if P.MC_CELLS[n] for t in P.MC_CELLS[n]]]


def base_cells() -> list[tuple]:
    return [c for b in blocks() for c in b]


def rows_over(fn, bl=None) -> list[str]:
    """One row for each cell that has records, a space between the blocks (earlier truths, new truths, the larger n)."""
    rows = []
    for b in (bl or blocks()):
        part = [x for x in (fn(t, n) for t, n in b if cell(t, n)) if x]
        if part and rows:
            rows.append("\\addlinespace")
        rows += part
    return rows


def pools(n=2000) -> tuple:
    new = P.new_truths()
    if n == 2000:
        return (("Listed truths, pooled", LISTED), ("Earlier truths on no list, pooled", OFF), ("New truths, pooled", new), ("All truths, pooled", (*P.OLD, *new)))
    return ((f"The truths at $n = {nfmt(n)}$, pooled", P.MC_CELLS[n]),)


def reps_of(arm=None, n=None) -> str:
    return counts(len(cell(t, m, arm=arm)) for t, m in base_cells() if n is None or m == n)


# -------------------------------------------------------------------------------------------- (a) accuracy and ratios
EST = (("s", D, "\\shortstack{Proc.\\\\with}"), ("ns", D, "\\shortstack{Proc.\\\\without}"), ("ns", "pli", "\\shortstack{Polyn.\\\\BIC}"), ("ns", "pli_aic", "\\shortstack{Polyn.\\\\AIC}"),
       ("ns", "pli_cv", "\\shortstack{Polyn.\\\\CV}"), ("ns", "cubic", "Cubic"), ("ns", "pli_bma", "\\shortstack{Polyn.\\\\avg. BIC}"), ("ns", "pli_mma", "\\shortstack{Polyn.\\\\avg. Mallows}"),
       ("ns", "lasso", "\\shortstack{Post-\\\\lasso}"), ("ns", "cf", "\\shortstack{Spline\\\\first step}"), ("ns", "cf_u2", "\\shortstack{Spline\\\\richer}"), ("ns", "T", "\\shortstack{Templates\\\\by BIC}"),
       ("s", "F1", "\\shortstack{First-ranked\\\\no tests}"), ("s", "A5", "\\shortstack{Average\\\\no tests}"), ("ns", "PT_add", "\\shortstack{Pretest\\\\additive}"), ("ns", "PT_tl", "\\shortstack{Pretest\\\\translog}"),
       ("ns", "PT_seq", "\\shortstack{Pretest\\\\both}"), ("ns", "translog", "\\shortstack{Translog\\\\fixed}"), ("ns", "iv_translog", "\\shortstack{2SLS\\\\translog}"), ("ns", "ols_translog", "\\shortstack{OLS\\\\translog}"),
       ("ns", "npiv", "\\shortstack{Sieve\\\\2SLS}"))
DEFS = ("Polynomial: in the two logs with all products, total degree one to three chosen by BIC, by AIC or by five-fold cross-validation; cubic: degree three imposed; polynomial averages: over the three degrees with BIC "
        "weights and with Mallows weights. Templates by BIC: the choice by BIC among the eight textbook templates. First-ranked, no tests: the candidate with the smallest BIC. Average, no tests: the BIC average of the "
        "five first forms. Pretest rivals: the additive form if it passes the two tests, otherwise the spline of the first step; the translog likewise; the additive form, otherwise the translog, otherwise the spline. ")


def tab_accuracy() -> str:
    lead = EST[:2]
    parts = ((lead + EST[2:8] + EST[11:14], "", "the polynomial rivals and the simpler rules. " + DEFS + "The first-ranked formula and the average without tests are those of the candidates with the searches. "),
             (lead + EST[8:11] + EST[14:], "-b", "the other rivals: the post-lasso over the products of powers of the two logs, the spline of the first step and the richer spline, the three pretest rivals (the additive form if it passes "
                                                 "the two tests, otherwise the spline; the translog likewise; the additive form, otherwise the translog, otherwise the spline), the fixed translog with the control columns, "
                                                 "2SLS and OLS translog, and the sieve 2SLS on the instruments alone. "))
    out = []
    for cols, tag, txt in parts:
        def row(t, n, cols=cols):
            rs = cell(t, n)
            return f"{tname(t)} & {nfmt(n)} & {len(rs)} & " + " & ".join(f3(med(rs, a, e)) for a, e, _ in cols) + " \\\\"

        cap = ("The study with the searches in every replication: median function error, $\\mathrm{RMS}(\\hat f - f_0)/\\mathrm{sd}(f_0)$, over the replications of each truth "
               f"({reps_of(n=2000)} at $n = 2{{,}}000$, {reps_of(n=8000)} at $n = 8{{,}}000$). Procedure with: the three symbolic-regression searches are among the candidates; without: the library and the templates only, "
               "on the same samples. Beside it, " + txt + "Pre-specified design, estimators and report.")
        out.append(table("mc.jsonl", cap, f"tab:p44-accuracy{tag}", "@{}lrr" + "r" * len(cols) + "@{}", ["Truth & $n$ & Repl. & " + " & ".join(h for _, _, h in cols) + " \\\\"], rows_over(row)))
    return "\n".join(out)


POLY = (("pli", "Degree by BIC"), ("pli_aic", "Degree by AIC"), ("pli_cv", "Degree by cross-validation"), ("cubic", "Cubic"), ("pli_bma", "Average, BIC weights"), ("pli_mma", "Average, Mallows weights"))
ABL = (("T", "Templates by BIC"), ("F1", "First-ranked, no tests"), ("A5", "Average of five, no tests"), ("PT_add", "Pretest: additive"), ("PT_tl", "Pretest: translog"), ("PT_seq", "Pretest: additive, translog"))
STD = (("lasso", "Post-lasso"), ("cf", "Spline, first step"), ("cf_u2", "Spline, richer"), ("translog", "Translog, fixed"), ("iv_translog", "2SLS translog"), ("ols_translog", "OLS translog"))
FAMILY = {"poly": (POLY, "the polynomial rivals in the two logs with products"), "abl": (ABL, "the simpler rules built from the same candidates and tests"), "std": (STD, "the other rivals")}
ARMTXT = {"s": "with the searches among its candidates", "ns": "without the searches"}


def rival(arm: str, e: str) -> tuple[str, str]:
    return (arm if e in ("F1", "A5") else "ns", e)


def tab_ratio(arm: str, fam: str) -> str:
    cols, what = FAMILY[fam]

    def row(t, n):
        rs = cell(t, n, arm=arm)
        return None if not rs else f"{tname(t)} & {nfmt(n)} & {len(rs)} & " + " & ".join(rci(ratio(rs, (arm, D), rival(arm, e))) for e, _ in cols) + " \\\\"

    cap = (f"The same study: the median function error of the procedure {ARMTXT[arm]} over that of {what}, with 95\\% percentile intervals from 2{{,}}000 resamples of the replications of a cell, "
           "the same replications for the two estimators. A ratio below one favours the procedure; a ratio whose interval contains one is called a tie in the text. "
           + (DEFS if fam != "std" else "") + ("The first-ranked formula and the average without tests are those of the same candidates as the procedure. " if fam == "abl" else "")
           + "Pre-specified, the intervals and their seed included.")
    head = ["Truth & $n$ & Repl. & " + " & ".join(h for _, h in cols) + " \\\\"]
    return table("mc.jsonl", cap, f"tab:p44-ratio-{arm}-{fam}", "@{}lrr" + "r" * len(cols) + "@{}", head, rows_over(row))


RISK = (("s", D, "\\shortstack{Proc.\\\\with}"), ("ns", D, "\\shortstack{Proc.\\\\without}"), ("ns", "pli", "\\shortstack{Polyn.\\\\BIC}"), ("ns", "pli_aic", "\\shortstack{Polyn.\\\\AIC}"),
        ("ns", "pli_bma", "\\shortstack{Polyn.\\\\avg. BIC}"), ("ns", "lasso", "\\shortstack{Post-\\\\lasso}"), ("ns", "cf", "\\shortstack{Spline\\\\first step}"), ("ns", "T", "\\shortstack{Templates\\\\by BIC}"),
        ("s", "A5", "\\shortstack{Average\\\\no tests}"))


def tab_risk() -> str:
    out = []
    for k, (stat, lab) in enumerate((("mean", "mean"), ("root mean square", "rms"), ("90th percentile", "p90"))):
        def row(t, n, k=k):
            rs = cell(t, n)
            return f"{tname(t)} & {nfmt(n)} & " + " & ".join(f3(risk(rs, a, e)[k]) for a, e, _ in RISK) + " \\\\"

        cap = (f"The same study: the {stat} over the replications of the function error, for the procedure with and without the searches, the polynomial with its degree by BIC and by AIC, the polynomial average with BIC weights, "
               "the post-lasso, the spline of the first step, the BIC choice among the templates and the BIC average of the five first forms without tests (candidates with the searches). The medians are in Table~\\ref{tab:p44-accuracy}. "
               "Pre-specified.")
        out.append(table("mc.jsonl", cap, f"tab:p44-risk-{lab}", "@{}lr" + "r" * len(RISK) + "@{}", ["Truth & $n$ & " + " & ".join(h for _, _, h in RISK) + " \\\\"], rows_over(row)))
    return "\n".join(out)


# ---------------------------------------------------------------------------------------------------- (b) the intervals
CI_PROC = (("s", I, "With searches"), ("ns", I, "Without"), ("s", "Br5_u2", "Recentred, with"), ("ns", "Br5_u2", "Recentred, without"), ("ns", "Bc5_u2", "Tuning repeated, without"),
           ("ns", "W5_u2", "Tests held, without"), ("s", "A5", "Average, no tests"), ("s", "F1", "First-ranked, no tests"))
CI_POLY = (("ns", "pli", "Polyn., BIC"), ("ns", "pli_aic", "Polyn., AIC"), ("ns", "pli_cv", "Polyn., CV"), ("ns", "cubic", "Cubic"), ("ns", "pli_bma", "Polyn. avg., BIC"), ("ns", "pli_mma", "Polyn. avg., Mallows"),
           ("ns", "T", "Templates by BIC"), ("ns", "lasso", "Post-lasso"))
CI_MORE = (("ns", "PT_add", "Pretest: additive"), ("ns", "PT_tl", "Pretest: translog"), ("ns", "PT_seq", "Pretest: both"), ("ns", "cf_held", "Spline, tuning held"), ("ns", "cf_rep", "Spline, tuning repeated"),
           ("ns", "cf_u2", "Spline, richer"), ("ns", "translog", "Translog, fixed"), ("ns", "iv_translog", "2SLS translog"))
CI_TXT = {"proc": ("the intervals of the procedure and of the two rules without tests. With, without: the searches among the candidates or not (the resamples do not repeat the searches). Recentred: the two statistics of a form that "
                   "passed in the sample are recentred in the resamples. Tuning repeated: the spline that is reported when no form passes chooses its tuning again in every resample (computed in the first replications of a cell). "
                   "Tests held: the forms that passed in the sample are averaged in every resample. ", CI_PROC),
          "poly": ("the intervals of the polynomial rivals, of the BIC choice among the templates and of the post-lasso; every choice (degree, weights, template, terms) is repeated in every resample. ", CI_POLY),
          "more": ("the intervals of the pretest rivals (the tests repeated in every resample), of the spline of the first step with its tuning held and chosen again, of the richer spline, of the fixed translog and of 2SLS "
                   "(delta method). ", CI_MORE)}


def cover_rows(arms, j=J_EL, length=True) -> list[str]:
    one = (lambda c: f"{cv(c)} & {f3(c[2])}") if length else (lambda c: cv(c))
    rows = rows_over(lambda t, n: f"{tname(t)} & {nfmt(n)} & " + " & ".join(one(cov(cell(t, n), ci, j, a)) for a, ci, _ in arms) + " \\\\", blocks()[:2])
    rows.append("\\addlinespace")
    rows += [f"{lab} & {nfmt(2000)} & " + " & ".join(one(cov(pool(ts), ci, j, a)) for a, ci, _ in arms) + " \\\\" for lab, ts in pools(2000) if pool(ts)]
    big = rows_over(lambda t, n: f"{tname(t)} & {nfmt(n)} & " + " & ".join(one(cov(cell(t, n), ci, j, a)) for a, ci, _ in arms) + " \\\\", blocks()[2:])
    if big:
        rows += ["\\addlinespace", *big]
        for n in sorted(m for m in P.MC_CELLS if P.MC_CELLS[m]):
            rows += [f"{lab} & {nfmt(n)} & " + " & ".join(one(cov(pool(ts, n), ci, j, a)) for a, ci, _ in arms) + " \\\\" for lab, ts in pools(n) if pool(ts, n)]
    return rows


def n_intervals(arms, j=J_EL) -> str:
    return "; ".join(f"{h.lower()} {counts(cov(cell(t, n), ci, j, a)[1] for t, n in base_cells())}" for a, ci, h in arms)


def tab_cover(which: str) -> str:
    txt, arms = CI_TXT[which]
    cap = ("The same study: coverage in percent of the nominal 95\\% intervals for the expenditure elasticity at the median household (Monte Carlo standard error in parentheses) and their median length: " + txt
           + "Percentile intervals from the same 99 resamples of the rows, the first stage computed again in each. Listed truths: the additive form, the translog, the quadratic and the library form. "
           f"Intervals in a cell: {n_intervals(arms)}. Pre-specified.")
    head = ["& & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{h}}}" for _, _, h in arms) + " \\\\", "".join(f"\\cmidrule(lr){{{3 + 2 * i}-{4 + 2 * i}}}" for i in range(len(arms))),
            "Truth & $n$ & " + " & ".join("cov. & length" for _ in arms) + " \\\\"]
    return table("mc.jsonl", cap, f"tab:p44-cover-{which}", "@{}lr" + "rr" * len(arms) + "@{}", head, cover_rows(arms))


PCI = (("s", I, "With"), ("ns", I, "Without"), ("s", "Br5_u2", "Recentred"), ("ns", "pli", "Polyn. BIC"), ("ns", "pli_aic", "Polyn. AIC"), ("ns", "lasso", "Post-lasso"), ("ns", "T", "Templates"))
POINTS = (("quart", ((3, "lower quartile of expenditure"), (5, "upper quartile of expenditure")), "for the expenditure elasticity at the lower and at the upper quartile of expenditure per head (household size at its median)"),
           ("mean", ((J_EL, "median household"), (J_MEL, "mean over interior households")), "for the expenditure elasticity at the median household and for its mean over 50 interior households"),
           ("sizes", ((6, "first other household size"), (7, "second other household size")), "for the expenditure elasticity at the median expenditure and the two other household sizes"),
           ("sizeeff", ((J_SZ, "median household"), (12, "mean over interior households")), "for the effect of household size on the share, $\\partial w/\\partial \\log x_2$, at the median household and on average over the interior households"))


def tab_points() -> str:
    out = []
    for lab, pts, what in POINTS:
        arms = [(a, ci, h, j) for j, _ in pts for a, ci, h in PCI]
        one = lambda rs: " & ".join(p1(c[0] / c[1]) if c[1] else "--" for c in (cov(rs, ci, j, a) for a, ci, _, j in arms))  # noqa: E731
        rows = rows_over(lambda t, n: f"{tname(t)} & {nfmt(n)} & {one(cell(t, n))} \\\\", blocks()[:2])
        rows += ["\\addlinespace"] + [f"{lb} & {nfmt(2000)} & {one(pool(ts))} \\\\" for lb, ts in pools(2000) if pool(ts)]
        big = rows_over(lambda t, n: f"{tname(t)} & {nfmt(n)} & {one(cell(t, n))} \\\\", blocks()[2:])
        rows += (["\\addlinespace", *big] if big else [])
        cap = (f"The same study: coverage in percent of the nominal 95\\% intervals {what}. Intervals of the procedure with the searches, without them, and recentred (with the searches); of the polynomial with its degree by BIC and "
               f"by AIC; of the post-lasso; of the BIC choice among the templates. {reps_of(n=2000)} replications of a truth at $n = 2{{,}}000$ and {reps_of(n=8000)} at $n = 8{{,}}000$: the standard error of an entry near 95\\% is "
               "1.5 and 2.0 points with 200 and 120 replications. The functionals are recorded by the pre-specified program; the expectations of the specification are for the elasticity at the median household.")
        head = ["& & " + " & ".join(f"\\multicolumn{{{len(PCI)}}}{{c}}{{{h[0].upper() + h[1:]}}}" for _, h in pts) + " \\\\",
                "".join(f"\\cmidrule(lr){{{3 + len(PCI) * i}-{2 + len(PCI) * (i + 1)}}}" for i in range(len(pts))), "Truth & $n$ & " + " & ".join(h for _ in pts for _, _, h in PCI) + " \\\\"]
        out.append(table("mc.jsonl", cap, f"tab:p44-points-{lab}", "@{}lr" + "r" * len(arms) + "@{}", head, rows))
    return "\n".join(out)


# ----------------------------------------------------------------------------------------------------- (c) the searches
def search_stats(rs) -> dict:
    """Arm s against arm ns on the records with both (the lines of the report and of H1 and H2)."""
    x, y = vals(rs, "s", D), vals(rs, "ns", D)
    ok = np.isfinite(x) & np.isfinite(y) & (y > 0)
    w, k, _, _ = closer(rs, ("s", D), ("ns", D))
    return dict(n=len(rs), ms=med(rs, "s", D), mn=med(rs, "ns", D), med_ratio=float(np.median(x[ok] / y[ok])) if ok.any() else NAN, pairs=int(ok.sum()), wins=w, differ=k)


SEARCH_POOLS = (("Listed truths, pooled", lambda: LISTED), ("Closed forms on no list, pooled", lambda: (*[t for t in P.new_truths() if t.startswith("srx_")], "logis35", "sizex35", "kink35")),
                ("All truths, pooled", lambda: (*P.OLD, *P.new_truths())))


def tab_search() -> str:
    def line(lab, n, rs):
        s = search_stats(rs)
        cs, cn = cov(rs, I, arm="s"), cov(rs, I)
        return (f"{lab} & {nfmt(n)} & {s['n']} & {f3(s['ms'])} & {f3(s['mn'])} & {rci(ratio(rs, ('s', D), ('ns', D)))} & {f3(s['med_ratio'])} & {of(s['wins'], s['differ'])} & {rci(ratio(rs, ('s', D), ('ns', 'pli')))} & "
                f"{rci(ratio(rs, ('ns', D), ('ns', 'pli')))} & {cv(cs)} & {cv(cn)} & {f3(cs[2])} & {f3(cn[2])} & {p0(reported(rs, 's'))} & {p0(reported(rs))} \\\\")

    rows = rows_over(lambda t, n: line(tname(t), n, cell(t, n, arm="s")) if cell(t, n, arm="s") else None, blocks()[:2])
    rows += ["\\addlinespace"] + [line(lab, 2000, pool(ts(), arm="s")) for lab, ts in SEARCH_POOLS if pool(ts(), arm="s")]
    big = rows_over(lambda t, n: line(tname(t), n, cell(t, n, arm="s")) if cell(t, n, arm="s") else None, blocks()[2:])
    rows += (["\\addlinespace", *big] if big else [])
    cap = ("The same study: the procedure with the three symbolic-regression searches among its candidates against the procedure without them, on the same samples (the searches are deterministic given their seeds). "
           "Median function error with and without; the ratio of the two medians with a 95\\% interval from 2{,}000 paired resamples of the replications; the median over the replications of the ratio of the two errors; "
           "the replications in which the procedure with the searches is closer to the truth, among those in which the two differ; the ratio of the median error to that of the polynomial with its degree by BIC, with and without the searches; "
           "coverage in percent (standard error) and median length of the interval for the elasticity at the median household; the share of replications in which an average of forms is reported and not the spline. "
           "Closed forms on no list: the two formulas found by the searches on other budget shares, the logistic term, the size ratio and the kink. Pre-specified.")
    head = ["& & & \\multicolumn{2}{c}{Median error} & & & & \\multicolumn{2}{c}{Over the polynomial} & \\multicolumn{2}{c}{Coverage} & \\multicolumn{2}{c}{Length} & \\multicolumn{2}{c}{Average reported} \\\\",
            "\\cmidrule(lr){4-5}\\cmidrule(lr){9-10}\\cmidrule(lr){11-12}\\cmidrule(lr){13-14}\\cmidrule(lr){15-16}",
            "Truth & $n$ & Repl. & with & without & \\shortstack{Ratio of\\\\medians} & \\shortstack{Median\\\\ratio} & \\shortstack{Closer\\\\with} & with & without & with & without & with & without & with & without \\\\"]
    return table("mc.jsonl", cap, "tab:p44-search", "@{}lrrrrrrrrrrrrrrr@{}", head, rows)


# ------------------------------------------------------------------------------------------- the tests and the degrees
TRUE_FORM = {"addlog": "addlog", "translog": "translog", "inter35": "translog"}


def tab_tests() -> str:
    def row(t, n):
        rs = cell(t, n)
        f = TRUE_FORM.get(t)
        tf = [test_rate(rs, f, g) if f else NAN for g in ("u2", "J", "either")]
        return (f"{tname(t)} & {nfmt(n)} & {len(rs)} & " + " & ".join(p1(x) for x in tf) + f" & {p1(test_rate(rs, 'F_sel', 'u2'))} & {p1(test_rate(rs, 'F_sel', 'J'))} & {p1(test_rate(rs, 'F_sel', 'either', 's'))} & "
                f"{p1(1 - reported(rs))} & {p1(1 - reported(cell(t, n, arm='s'), 's'))} & {p1(check_rate(rs))} & {p1(lfv_rate(rs))} & {p1(lfv_rate(rs, which='pli'))} \\\\")

    cap = ("The same study, the tests inside the procedure, in percent of the replications of a cell at the 5\\% level. True form: the rejection of the true textbook form fitted directly, by the lack-of-fit test against the richer basis, "
           "by the $J$ test, and by either, where the truth is the additive form or a translog. First-ranked: the rejection of the candidate with the smallest BIC, without the searches (each test) and with them (either test). "
           "No form passes: all five forms are rejected and the spline is reported, without and with the searches. Check: the rejection of the control-function condition, which holds in these cells. "
           "Residual check: the candidate check of the control spline against a richer one, at the spline of the first step and at the polynomial; its variance ignores the estimated first stage. "
           "The standard error of a rate of 5\\% is 1.5 points with 200 replications and 2.0 with 120. Recorded by the pre-specified program.")
    head = ["& & & \\multicolumn{3}{c}{True form rejected} & \\multicolumn{3}{c}{First-ranked rejected} & \\multicolumn{2}{c}{No form passes} & & \\multicolumn{2}{c}{Residual check rejects} \\\\",
            "\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}\\cmidrule(lr){10-11}\\cmidrule(lr){13-14}",
            "Truth & $n$ & Repl. & lack of fit & $J$ & either & lack of fit & $J$ & \\shortstack{either,\\\\with} & without & with & \\shortstack{Check\\\\rejects} & spline & polyn. \\\\"]
    return table("mc.jsonl", cap, "tab:p44-tests", "@{}lrrrrrrrrrrrrr@{}", head, rows_over(row))


def degrees(rs) -> list[dict]:
    return [r["arms"]["ns"]["x"]["degree"] for r in rs if "degree" in r["arms"].get("ns", {}).get("x", {})]


def lasso_terms(rs) -> float:
    v = [int(m.group(1)) for m in (re.search(r"(\d+)$", r["arms"]["ns"]["est"].get("lasso", {}).get("label", "")) for r in rs) if m]
    return float(np.median(v)) if v else NAN


def tab_degree() -> str:
    def row(t, n):
        g = degrees(cell(t, n))
        sh = lambda k, m: "--" if not [x for x in g if k in x] else f"{100 * np.mean([x[k] == m for x in g if k in x]):.0f}"  # noqa: E731
        w = lambda k: " & ".join("--" if not g else f"{np.mean([x[k][m] for x in g]):.2f}" for m in range(3))  # noqa: E731
        return (f"{tname(t)} & {nfmt(n)} & " + " & ".join(sh(k, m) for k in ("bic", "aic", "cv") for m in (1, 2, 3)) + f" & {w('w_bma')} & {w('w_mma')} & " + ("--" if not np.isfinite(lasso_terms(cell(t, n))) else f"{lasso_terms(cell(t, n)):.0f}") + " \\\\")

    cap = ("The same study: the degree of the polynomial in the two logs with all products that BIC, AIC and five-fold cross-validation choose, in percent of the replications of a cell; the mean weights of the three degrees in the "
           "averages with BIC weights and with Mallows weights; the median number of terms that the post-lasso keeps. The cubic truth has degree three, the translog and the additive form with the product degree two. "
           "Recorded by the pre-specified program.")
    head = ["& & \\multicolumn{3}{c}{BIC} & \\multicolumn{3}{c}{AIC} & \\multicolumn{3}{c}{Cross-validation} & \\multicolumn{3}{c}{BIC weights} & \\multicolumn{3}{c}{Mallows weights} & \\\\",
            "".join(f"\\cmidrule(lr){{{3 + 3 * i}-{5 + 3 * i}}}" for i in range(5)), "Truth & $n$ & " + " & ".join("1 & 2 & 3" for _ in range(5)) + " & \\shortstack{Post-lasso\\\\terms} \\\\"]
    return table("mc.jsonl", cap, "tab:p44-degree", "@{}lr" + "r" * 16 + "@{}", head, rows_over(row))


# ----------------------------------------------------------------------------------------- the truths (the calibration)
_DIST: dict = {}


def distances() -> dict:
    """truth -> (sd, distance to the additive form, distance to the cubic in the two logs), root mean squares over the
    households of the survey divided by the sd of the truth: the lines of `phase44.calib`. Empty if the survey is not there."""
    if not _DIST:
        try:
            with warnings.catch_warnings(), np.errstate(all="ignore"):
                warnings.simplefilter("ignore")
                X = P42.cal(P.SHARE).X
                L = np.column_stack([np.ones(len(X)), np.log(X)])
                Dc = P42.poly_cols(P42.monomials(3))(X)
                for t in (*P.OLD, *P.new_truths()):
                    v = P.truth(t)[0](X)
                    sd = float(v.std())
                    _DIST[t] = (sd, float(np.std(v - L @ np.linalg.lstsq(L, v, rcond=None)[0]) / sd), float(np.std(v - Dc @ np.linalg.lstsq(Dc, v, rcond=None)[0]) / sd))
        except Exception as ex:  # the tables do not need the distances
            print(f"distances of the truths not computed: {str(ex)[:200]}")
            _DIST["-"] = None
    return {k: v for k, v in _DIST.items() if v is not None}


def tab_truths() -> str:
    dist, spec = distances(), P.new_specs()
    rows = []
    for b in blocks()[:2]:
        if rows:
            rows.append("\\addlinespace")
        for t, _ in b:
            s = spec.get(t, {})
            d = dist.get(t, (s.get("sd"), s.get("dist_additive"), s.get("dist_cubic")))
            rows.append(f"{tname(t)} & {f3(d[0])} & {f3(d[1])} & {f3(d[2])} & {f3(s.get('dist_lists'))} & {f3(s.get('dist_templates'))} \\\\")
    cap = ("The truths of the study. Standard deviation of the truth over the households of the survey; its distance to the additive form in logs and to the cubic in the two logs with all products (root mean squares of the "
           "least-squares remainder over the households, divided by the standard deviation of the truth); for the new truths, the distance to the nearest candidate of the library and the templates, and to the nearest template, "
           "fitted by the first two steps of the procedure on 4{,}000 households with noise of 0.05 standard deviations. Computed from the survey before any replication.")
    return table("calibration.json", cap, "tab:p44-truths", "@{}lrrrrr@{}", ["Truth & sd & \\shortstack{To the\\\\additive form} & \\shortstack{To the\\\\cubic} & \\shortstack{To the\\\\lists} & \\shortstack{To the\\\\templates} \\\\"], rows, fit=False)


# ------------------------------------------------------------------------------------------------------- (d) the survey
SV_EST = (("G5_u2", "Proc."), ("pli", "\\shortstack{Polyn.\\\\BIC}"), ("pli_aic", "\\shortstack{Polyn.\\\\AIC}"), ("lasso", "\\shortstack{Post-\\\\lasso}"), ("cf", "\\shortstack{Spline\\\\first step}"), ("T", "\\shortstack{Templates\\\\by BIC}"))
SV_CI = ((I, "Proc."), ("Br5_u2", "Recent."), ("pli", "BIC"), ("pli_aic", "AIC"), ("lasso", "Lasso"))


def tab_survey() -> str:
    rows = []
    for v, n in P.SURVEY_CELLS:
        rs = cell("survey", n, v, "survey")
        if not rs:
            continue
        if rows:
            rows.append("\\addlinespace")
        for i, b in enumerate(P.BENCH):
            rows.append((f"{DESIGN[v].capitalize()} & {nfmt(n)} & {len(rs)} & {p1(check_rate(rs))}" if i == 0 else " & & &") + f" & {tname(b)} & " + " & ".join(f3(med(rs, "ns", e, bench=b)) for e, _ in SV_EST)
                        + f" & {rci(ratio(rs, ('ns', D), ('ns', 'pli'), bench=b))} & {rci(ratio(rs, ('ns', D), ('ns', 'pli_aic'), bench=b))} & " + " & ".join(cv(cov(rs, ci, bench=b)) for ci, _ in SV_CI) + " \\\\")
    cap = ("Samples of the survey as they are: households drawn without replacement with their observed share, or whole sampling units (estimators and resamples clustered), so that whatever failure of the control-function condition "
           "the survey holds is in the sample. There is no known truth: the function error and the coverage are against four benchmarks fitted on the whole survey, side by side, and none is the reference. "
           "Median function error of the procedure (without the searches), the polynomial with its degree by BIC and by AIC, the post-lasso, the spline of the first step and the BIC choice among the templates; "
           "the ratio of the median error of the procedure to that of the two polynomials with 95\\% paired intervals; coverage in percent (standard error) of the nominal 95\\% intervals for the benchmark's elasticity at the median household. "
           "Check: the share of samples, in percent, in which the check of the control-function condition rejects at 5\\%. Three of the benchmarks (translog, cubic, bumps) are fitted with the control columns of the procedure. Pre-specified.")
    head = ["& & & & & \\multicolumn{6}{c}{Median function error} & \\multicolumn{2}{c}{Procedure over the polynomial} & \\multicolumn{5}{c}{Coverage, elasticity} \\\\", "\\cmidrule(lr){6-11}\\cmidrule(lr){12-13}\\cmidrule(lr){14-18}",
            "Sample & $n$ & Repl. & Check & Benchmark & " + " & ".join(h for _, h in SV_EST) + " & by BIC & by AIC & " + " & ".join(h for _, h in SV_CI) + " \\\\"]
    return table("survey.jsonl", cap, "tab:p44-survey", "@{}lrrrl" + "r" * 13 + "@{}", head, rows)


# --------------------------------------------------------------------------------------------- (e) the control function
CT_EST = ((D, "Proc."), ("cf", "\\shortstack{Spline\\\\first step}"), ("pli", "\\shortstack{Polyn.\\\\BIC}"), ("lasso", "\\shortstack{Post-\\\\lasso}"), ("T", "\\shortstack{Templates\\\\by BIC}"),
          ("ols_translog", "\\shortstack{OLS\\\\translog}"))


def tab_ctrl() -> str:
    rows = []
    for t in P.CTRL_TRUTHS:
        rs = cell(t, 2000, "cfout", "ctrl")
        if not rs:
            continue
        if rows:
            rows.append("\\addlinespace")
        for i, a in enumerate(("jv4", "jv5", "jv7", "jv9", "jvcv")):
            ch = "--" if a == "jvcv" else p1(np.mean([r.get("jvcv") == a for r in rs]))
            rows.append((f"{tname(t)} & {len(rs)}" if i == 0 else " &") + f" & {JVCOLS[a]} & " + " & ".join(f3(med(rs, a, e)) for e, _ in CT_EST) + f" & {rci(ratio(rs, (a, D), (a, 'pli')))} & "
                        + ("1" if a == "jv5" else rci(ratio(rs, (a, D), ("jv5", D)))) + f" & {p1(reported(rs, a))} & {p1(check_rate(rs, a))} & {p1(lfv_rate(rs, a))} & {p1(lfv_rate(rs, a, 'pli'))} & {ch} \\\\")
    cap = ("When the control function is a sine of the first-stage residual with three times the standard deviation of the control function of the survey ($n = 2{,}000$, without the searches, no intervals): the whole procedure and the "
           "rivals with 3, 4, 6 and 8 columns in the control spline, and with the number that five-fold cross-validation of the first step chooses. Median function error; the ratio of the median error of the procedure to that of the "
           "polynomial with the same control columns, and to that of the procedure with four columns, with 95\\% paired intervals; in percent of the samples: an average of forms is reported; the check of the control-function condition "
           "rejects at 5\\%; the residual check of the control spline against a richer one rejects, at the spline of the first step and at the polynomial; cross-validation chooses that number of columns. Pre-specified.")
    head = ["& & & \\multicolumn{6}{c}{Median function error} & \\multicolumn{2}{c}{Procedure over} & & & \\multicolumn{2}{c}{Residual check} & \\\\", "\\cmidrule(lr){4-9}\\cmidrule(lr){10-11}\\cmidrule(lr){14-15}",
            "Truth & Repl. & \\shortstack{Control\\\\columns} & " + " & ".join(h for _, h in CT_EST) + " & polynomial & four columns & \\shortstack{Average\\\\reported} & \\shortstack{Check\\\\rejects} & spline & polyn. & \\shortstack{Chosen\\\\by CV} \\\\"]
    a = table("ctrl.jsonl", cap, "tab:p44-ctrl", "@{}lrl" + "r" * 13 + "@{}", head, rows)
    rows = []
    for t in P.CTRL_TRUTHS:
        for i, v in enumerate(("base", "cfz")):
            rs = cell(t, 2000, v)
            if not rs:
                continue
            if rows and i == 0:
                rows.append("\\addlinespace")
            rows.append(f"{tname(t)} & {'as in the survey' if v == 'base' else 'confounding not additive'} & {len(rs)} & " + " & ".join(f3(med(rs, "ns", e)) for e in (D, "pli", "pli_aic", "lasso", "T", "ols_translog"))
                        + f" & {rci(ratio(rs, ('ns', D), ('ns', 'pli')))} & " + " & ".join(cv(cov(rs, ci)) for ci in (I, "Br5_u2", "pli", "pli_aic", "lasso", "ols_translog"))
                        + f" & {p1(check_rate(rs))} & {p1(lfv_rate(rs))} & {p1(reported(rs))} \\\\")
    cap = ("When the confounding is not additive: the control function of the survey times three and times $(1 + z)$, $z$ the standardised first-stage fitted value, so that no function of the first-stage residual alone removes it "
           "($n = 2{,}000$, without the searches), beside the cell with the design of the survey. Median function error; the ratio of the median error of the procedure to that of the polynomial by BIC with a 95\\% paired interval; "
           "coverage in percent (standard error) of the intervals for the elasticity at the median household; in percent of the samples: the check of the control-function condition rejects, the residual check rejects, "
           "an average of forms is reported. Pre-specified.")
    head = ["& & & \\multicolumn{6}{c}{Median function error} & & \\multicolumn{6}{c}{Coverage, elasticity} & & & \\\\", "\\cmidrule(lr){4-9}\\cmidrule(lr){11-16}",
            "Truth & Design & Repl. & Proc. & \\shortstack{Polyn.\\\\BIC} & \\shortstack{Polyn.\\\\AIC} & \\shortstack{Post-\\\\lasso} & \\shortstack{Templates\\\\by BIC} & \\shortstack{OLS\\\\translog} & \\shortstack{Proc. over\\\\polyn.} & "
            "Proc. & Recent. & BIC & AIC & Lasso & OLS & \\shortstack{Check\\\\rejects} & \\shortstack{Residual\\\\check} & \\shortstack{Average\\\\reported} \\\\"]
    return a + "\n" + table("mc.jsonl", cap, "tab:p44-cfz", "@{}llr" + "r" * 16 + "@{}", head, rows)


# ------------------------------------------------------------------------------------------------- (f) 399 resamples
B_CI = ((I, "Procedure"), ("Br5_u2", "Procedure, recentred"), ("pli", "Polynomial, BIC"), ("pli_aic", "Polynomial, AIC"), ("lasso", "Post-lasso"), ("T", "Templates by BIC"), ("cf_held", "Spline, tuning held"))


def b399_cells() -> list[tuple]:
    out = [(tname(t), cell(t, n, v, "b399")) for t, n, v in P.B399_CELLS]
    return out + [("The two truths, pooled", [r for _, rs in out for r in rs])]


def nest_of(m: int):
    return None if m == P.NEST[-1] else str(m)


def tab_b399() -> str:
    rows = []
    for lab, rs in b399_cells():
        if not rs:
            continue
        if rows:
            rows.append("\\addlinespace")
        for i, (ci, name) in enumerate(B_CI):
            c = [cov(rs, ci, j, nest=nest_of(m)) for j in (J_EL, J_SZ) for m in P.NEST]
            rows.append((f"{lab} & {len(rs)}" if i == 0 else " &") + f" & {name} & " + " & ".join(f"{cv(x)} & {f3(x[2])}" for x in c) + " \\\\")
    cap = ("The number of resamples: the intervals from 399 resamples and from the first 99 and 199 of them, on the same samples ($n = 2{,}000$, without the searches). Coverage in percent (standard error) and median length, for the "
           "elasticity and for the effect of household size at the median household. Pre-specified.")
    head = ["& & & \\multicolumn{6}{c}{Elasticity} & \\multicolumn{6}{c}{Size effect} \\\\", "\\cmidrule(lr){4-9}\\cmidrule(lr){10-15}",
            "& & & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{m}}}" for _ in range(2) for m in P.NEST) + " \\\\", "".join(f"\\cmidrule(lr){{{4 + 2 * i}-{5 + 2 * i}}}" for i in range(6)),
            "Truth & Repl. & Interval & " + " & ".join("cov. & length" for _ in range(6)) + " \\\\"]
    return table("b399.jsonl", cap, "tab:p44-b399", "@{}lrl" + "rr" * 6 + "@{}", head, rows)


# ------------------------------------------------------------------------------------------- (g) the size of the tests
SIZE_FORMS = (("addlog", "addlog", "true"), ("addlog", "translog", "true"), ("translog", "translog", "true"), ("translog", "addlog", "false"))  # (truth, form fitted, true or false under that truth)
FORMNAME = {"addlog": "additive", "translog": "translog"}


def size_rates(rs, form) -> list[list]:
    """The rejections at 5% of the form in a cell: lack of fit against the first-step basis and against u2, J, either of the
    last two, the two with the variance that ignores the first stage, LFv at the form, and the check."""
    f = [r["forms"][form] for r in rs if form in r.get("forms", {})]
    return [[x["cv"][2] < 0.05 for x in f if x["cv"][1] > 0], [x["u2"][2] < 0.05 for x in f], [x["J"][2] < 0.05 for x in f], [x["u2"][2] < 0.05 or x["J"][2] < 0.05 for x in f],
            [x["naive_u2"][2] < 0.05 for x in f], [x["naive_J"][2] < 0.05 for x in f], [x["lfv"][2] < 0.05 for x in f], [r["check"]["p"] < 0.05 for r in rs if "p" in r.get("check", {})]]


def tab_size() -> str:
    rows, last = [], None
    for t, form, kind in SIZE_FORMS:
        for n in P.SIZE_N:
            for v in P.SIZE_DESIGNS:
                rs = cell(t, n, v, "size")
                if not rs:
                    continue
                if last is not None and last != (t, form):
                    rows.append("\\addlinespace")
                first, last = last != (t, form), (t, form)
                K = sorted({r["K"] for r in rs})
                rows.append((f"{TNAME[t]} & {FORMNAME[form]}, {kind}" if first else " &") + f" & {nfmt(n)} & {DESIGN[v]} & {K[0] if len(K) == 1 else f'{K[0]}--{K[-1]}'} & {len(rs)} & "
                            + " & ".join(srate(x) for x in size_rates(rs, form)) + " \\\\")
    cap = ("The size of the tests at fixed forms: rejection rates at the 5\\% level, in percent, with 95\\% Wilson intervals, of the additive form and of the translog fitted with the control columns, in samples of the additive truth "
           "(both forms are true) and of the translog truth (the translog is true; the additive form is false, so that its rows are power). Rows independent, or the errors of whole sampling units kept together (the tests clustered). "
           "$K$: the number of instrument functions. Lack of fit against the basis of the first-step spline and against the richer basis; the $J$ test; either of the last two (the gate of the procedure); "
           "the lack of fit against the richer basis and the $J$ test with the variance that ignores the estimated first stage; the residual check of the control spline at the form; the check of the control-function condition, "
           "which does not depend on the form. Pre-specified.")
    head = ["& & & & & & \\multicolumn{4}{c}{With the first-stage correction} & \\multicolumn{2}{c}{First stage ignored} & & \\\\", "\\cmidrule(lr){7-10}\\cmidrule(lr){11-12}",
            "Truth & Form fitted & $n$ & Rows & $K$ & Repl. & \\shortstack{Lack of fit,\\\\first-step basis} & \\shortstack{Lack of fit,\\\\richer basis} & $J$ & either & \\shortstack{Lack of fit,\\\\richer basis} & $J$ & "
            "\\shortstack{Residual\\\\check} & Check \\\\"]
    return table("size.jsonl", cap, "tab:p44-size", "@{}llrlrr" + "r" * 8 + "@{}", head, rows)


# ---------------------------------------------------------------------------------------------- (h) the applications
def app_records() -> list[dict]:
    order = {("enigh", s): i for i, s in enumerate(SHARE)} | {("engel", s): 100 + i for i, s in enumerate(SNAME)}
    return sorted(REC.get("app", []), key=lambda r: order.get((r["truth"], r["variant"]), 999))


def app_name(r) -> str:
    return (SHARE if r["truth"] == "enigh" else SNAME).get(r["variant"], str(r["variant"]).replace("_", " "))


def jf(t) -> str:
    return "-- & --" if not isinstance(t, list) else f"{t[0]:.1f} ({t[1]}) & {t[2]:.3f}"


def sieves(r) -> tuple[list, list]:
    """(every spline sieve tested, those not rejected at 5%), each (columns, name, p), sorted by the number of columns."""
    s = sorted((t[3], k[6:], t[2]) for k, t in r["J"].items() if k.startswith("sieve") and isinstance(t, list))
    return s, [x for x in s if x[2] >= 0.05]


def tab_app() -> str:
    A = app_records()
    rows, last = [], None
    for r in A:
        if last is not None and last != r["truth"]:
            rows.append("\\addlinespace")
        last = r["truth"]
        s, ok = sieves(r)
        npv = r["J"].get("npiv")
        rows.append(f"{app_name(r)} & {nfmt(r['n'])} & {r['K']} & {r['check']['J']:.1f} ({r['check']['df']}) & {r['check']['p']:.3f} & {jf(r['J'].get('addlog'))} & {jf(r['J'].get('translog'))} & "
                    + (f"{npv[3]}" if isinstance(npv, list) else "--") + f" & {jf(npv)} & " + ("none" if not ok else f"{ok[0][0]} ({ok[0][1].replace(',', ', ')})") + f" & {of(len(s) - len(ok), len(s))} \\\\")
    cap = ("The applications, the moment conditions alone: beside the check of the control-function condition, the overidentification test of the instrument moments without that condition (Hansen's $J$ for a sieve 2SLS, robust, clustered "
           "by sampling unit where the sample has them), for the additive form and the translog in logs, for the sieve that the moments-only estimator chooses, and for every spline sieve of its grid with fewer columns than moments. "
           "Statistic (degrees of freedom) and $p$-value. Smallest sieve not rejected: the number of columns (knots, order of the interactions) of the smallest sieve whose $J$ does not reject at 5\\%; sieves rejected: of those tested. "
           "The sieve is held fixed in the test; with a sieve too small the test rejects for the approximation error of the function as well as for invalid instruments. Pre-specified.")
    head = ["& & & \\multicolumn{2}{c}{Check} & \\multicolumn{2}{c}{$J$, additive} & \\multicolumn{2}{c}{$J$, translog} & \\multicolumn{3}{c}{$J$, chosen sieve} & & \\\\", "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-12}",
            "Sample & $n$ & $K$ & stat. (df) & $p$ & stat. (df) & $p$ & stat. (df) & $p$ & columns & stat. (df) & $p$ & \\shortstack{Smallest sieve\\\\not rejected} & \\shortstack{Sieves\\\\rejected} \\\\"]
    a = table("app.jsonl", cap, "tab:p44-app-tests", "@{}lrrrrrrrrrrrll@{}", head, rows)
    rows, last = [], None
    for r in A:
        if last is not None and last != r["truth"]:
            rows.append("\\addlinespace")
        last = r["truth"]
        j, e, ci, q = J_EL, r["est"], r.get("ci", {}), r.get("p42", {})
        dq = q.get("D", {})
        deg = re.search(r"(\d+)$", e.get("pli", {}).get("label", ""))
        rows.append(f"{app_name(r)} & {num(at(dq.get('f'), j))} & {iv(q.get('ci', {}).get(I), j)} & " + ("--" if not dq else (f"{dq.get('k', 0)}" if dq.get("rep") else "spline")) + f" & {num(at(e.get('lasso', {}).get('f'), j))} & {iv(ci.get('lasso'), j)} & "
                    f"{num(at(e.get('pli', {}).get('f'), j))} & {iv(ci.get('pli'), j)} & {deg.group(1) if deg else '--'} & {num(at(e.get('npiv', {}).get('f'), j))} & {iv(ci.get('npiv_delta'), j)} & {iv(ci.get('npiv'), j)} \\\\")
    reps = counts(r.get("settings", {}).get("reps") for r in A)
    cap = ("The applications: the expenditure elasticity at the median household. Procedure: the estimate and the interval of the earlier computation (with the searches; forms: the number of forms averaged, or the spline of the first "
           f"step when none passes). Post-lasso and the polynomial with its degree by BIC, with the control columns of the procedure and percentile intervals from {reps} resamples (of whole sampling units where the sample has them), "
           "the choice repeated in every resample. Moments only: the sieve 2SLS with its dimension by the held-out moment criterion, with a delta-method interval (the dimension held) and a percentile interval from the same resamples. "
           "Pre-specified.")
    head = ["& \\multicolumn{3}{c}{Procedure} & \\multicolumn{2}{c}{Post-lasso} & \\multicolumn{3}{c}{Polynomial by BIC} & \\multicolumn{3}{c}{Moments only, sieve 2SLS} \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-9}\\cmidrule(lr){10-12}",
            "Sample & est. & interval & forms & est. & interval & est. & interval & degree & est. & delta method & resamples \\\\"]
    return a + "\n" + table("app.jsonl", cap, "tab:p44-app-est", "@{}lrlrrlrlrrll@{}", head, rows)


# ------------------------------------------------------------------------------------------------ (i) the expectations
EXPECTED = {
    "H1": "The searches cost under the four listed truths: median ratio of the errors, with over without, above one",
    "H2": "The searches help under closed forms on no list: closer with them in more than half of the replications that differ",
    "H3": "The interval with the searches covers the elasticity in at least 90\\% under the listed truths",
    "H4": "The interval of the polynomial by AIC covers in at least 90\\% under the seven earlier truths",
    "H5": "With the searches, closer than the BIC choice among the templates in more than half, all truths",
    "H6": "Closer than the average without tests in more than half of the replications that differ, five new truths",
    "H7": "Under the larger bumps, median error with the searches below the polynomial's by BIC at both $n$",
    "H8": "Survey samples: error at most 1.10 of the polynomial's and coverage at least 85\\%, benchmark bumps",
    "H9": "Under the sine, error with eight control columns below 0.7 of that with four, both truths",
    "H10": "The residual check rejects in at least half of the samples with the sine and in at most 10\\% of the base samples",
    "H11": "399 against 99 resamples: coverage within 3 points, median length at least 0.95",
    "H12": "True forms rejected in at most 8\\% by the lack of fit and by $J$ in every cell of the size study",
    "H13": "Without the first-stage correction the lack of fit rejects the true form in more than 8\\%",
}
TAGS = tuple(f"H{i}" for i in range(1, 14))


def share(v) -> str:
    return "no records" if not len(v) else f"{sum(v)} of {len(v)} ({100 * np.mean(v):.1f}%)"


def sh_tex(v) -> str:
    return "no records" if not len(v) else f"{sum(v)} of {len(v)} ({100 * np.mean(v):.1f}\\%)"


def mirror() -> dict:
    """H -> (met or None, the line of `phase44_expect.py`, a short line for the table): the same numbers computed again from
    the records, by the lines of that script, to check `expectations.md`; nothing here decides what the paper reports."""
    mc, sv, b3, ct, sz = (REC.get(k, []) for k in ("mc", "survey", "b399", "ctrl", "size"))
    new = P.new_truths()
    srx = tuple(t for t in new if t.startswith("srx_"))
    cell_ = lambda R, kind, truths, n, variant: [r for r in R if r["kind"] == kind and r["truth"] in ((truths,) if isinstance(truths, str) else truths) and r["n"] == n and r["variant"] == variant]  # noqa: E731
    errs = lambda rs, a, e, bench=None: [P.err_of(r, a, e, bench) for r in rs]  # noqa: E731

    def pairs(rs, a1, e1, a2, e2):
        out = [(P.err_of(r, a1, e1), P.err_of(r, a2, e2)) for r in rs]
        return [(x, y) for x, y in out if x is not None and y is not None]

    o = {}
    p = pairs(cell_(mc, "mc", LISTED, 2000, "base"), "s", D, "ns", D)
    r_ = [x / y for x, y in p if y > 0]
    m = np.median(r_) if r_ else NAN
    o["H1"] = (None if not r_ else bool(m > 1), f"median ratio with/without {m:.3f} over {len(r_)} replications", f"median ratio {m:.3f} ({len(r_)} replications)")
    p = [(x, y) for x, y in pairs(cell_(mc, "mc", (*srx, "logis35", "sizex35", "kink35"), 2000, "base"), "s", D, "ns", D) if abs(x - y) > 1e-9]
    w = [x < y for x, y in p]
    o["H2"] = (None if not p else bool(np.mean(w) > 0.5), f"closer with the searches in {share(w)} of the replications in which they differ", f"closer in {sh_tex(w)}")
    h, _ = P.cover(cell_(mc, "mc", LISTED, 2000, "base"), "s", I, J_EL)
    o["H3"] = (None if not h else bool(np.mean(h) >= 0.90), f"I with the searches covers in {share(h)}", f"covers in {sh_tex(h)}")
    h, _ = P.cover(cell_(mc, "mc", P.OLD, 2000, "base"), "ns", "pli_aic", J_EL)
    hb, _ = P.cover(cell_(mc, "mc", P.OLD, 2000, "base"), "ns", "pli", J_EL)
    o["H4"] = (None if not h else bool(np.mean(h) >= 0.90), f"the polynomial by AIC covers in {share(h)}; by BIC {share(hb)}", f"by AIC {sh_tex(h)}; by BIC {sh_tex(hb)}")
    p = pairs(cell_(mc, "mc", (*P.OLD, *new), 2000, "base"), "s", D, "ns", "T")
    w = [x < y for x, y in p]
    o["H5"] = (None if not p else bool(np.mean(w) > 0.5), f"D with searches closer than the templates by BIC in {share(w)}", f"closer in {sh_tex(w)}")
    p = [(x, y) for x, y in pairs(cell_(mc, "mc", ("bump50", "inter35", "kink35", "logis35", "sizex35"), 2000, "base"), "ns", D, "ns", "A5") if abs(x - y) > 1e-9]
    w = [x < y for x, y in p]
    o["H6"] = (None if not p else bool(np.mean(w) > 0.5), f"D closer than the average without tests in {share(w)} of the replications in which they differ", f"closer in {sh_tex(w)}")
    res, txt, sht = [], [], []
    for n in (2000, 8000):
        rs = cell_(mc, "mc", "bump50", n, "base")
        d, q = [x for x in errs(rs, "s", D) if x is not None], [x for x in errs(rs, "ns", "pli") if x is not None]
        if d and q:
            res.append(np.median(d) < np.median(q))
            txt.append(f"n = {n}: D {np.median(d):.3f}, pli {np.median(q):.3f}")
            sht.append(f"$n = {nfmt(n)}$: {np.median(d):.3f} against {np.median(q):.3f}")
    o["H7"] = (None if len(res) < 2 else bool(all(res)), "; ".join(txt), "; ".join(sht))
    rs = cell_(sv, "survey", "survey", 2000, "hh")
    d, q = [x for x in errs(rs, "ns", D) if x is not None], [x for x in errs(rs, "ns", "pli") if x is not None]
    h, _ = P.cover(rs, "ns", I, J_EL, bench=P.BENCH[0])
    rt = np.median(d) / np.median(q) if d and q else NAN
    o["H8"] = (None if not (d and q and h) else bool(np.median(d) <= 1.10 * np.median(q) and np.mean(h) >= 0.85),
               f"error of D over that of pli {rt:.3f}; I covers the benchmark in {share(h)}; against the other benchmarks: "
               + "; ".join(f"{b_}: {P.ratio_ci([P.err_of(r, 'ns', D, b_) for r in rs], [P.err_of(r, 'ns', 'pli', b_) for r in rs])}, {share(P.cover(rs, 'ns', I, J_EL, bench=b_)[0])}" for b_ in P.BENCH[1:]),
               f"ratio {rt:.3f}; covers in {sh_tex(h)}")
    res, txt = [], []
    for t in P.CTRL_TRUTHS:
        rs = [r for r in ct if r["truth"] == t]
        e9 = [r["arms"]["jv9"]["est"][D]["E"]["error"] for r in rs]
        e5 = [r["arms"]["jv5"]["est"][D]["E"]["error"] for r in rs]
        if rs:
            res.append(np.median(e9) < 0.7 * np.median(e5))
            txt.append(f"{t}: {np.median(e9) / np.median(e5):.3f}")
    o["H9"] = (None if not res else bool(all(res)), "error with 8 control columns over that with 4: " + "; ".join(txt), "no records" if not txt else "ratio " + "; ".join(x.replace(":", "") for x in txt))
    out_ = [r["arms"]["jv5"]["x"]["lfv"]["cf"][2] < 0.05 for r in ct if "cf" in r["arms"]["jv5"]["x"].get("lfv", {})]
    in_ = [r["arms"]["ns"]["x"]["lfv"]["cf"][2] < 0.05 for r in cell_(mc, "mc", ("translog", "rbf"), 2000, "base") if "cf" in r["arms"]["ns"]["x"].get("lfv", {})]
    o["H10"] = (None if not (out_ and in_) else bool(np.mean(out_) >= 0.5 and np.mean(in_) <= 0.10), f"LFv rejects in {share(out_)} of the samples with the sine and in {share(in_)} of the base samples",
                f"sine {sh_tex(out_)}; base {sh_tex(in_)}")
    h399, l399 = P.cover(b3, "ns", I, J_EL)
    h99, l99 = P.cover(b3, "ns", I, J_EL, nest="99")
    lr = np.median(l399) / np.median(l99) if l399 and l99 else NAN
    o["H11"] = (None if not (h399 and h99) else bool(abs(np.mean(h399) - np.mean(h99)) <= 0.03 and np.median(l399) >= 0.95 * np.median(l99)),
                f"399 resamples: {share(h399)}; 99: {share(h99)}; median length 399 over 99: {lr:.3f}", f"399: {sh_tex(h399)}; 99: {sh_tex(h99)}; length ratio {lr:.3f}")
    worst, txt, a_, b_ = [], [], [], []
    for t in P.SIZE_TRUTHS:
        for n in P.SIZE_N:
            for v in P.SIZE_DESIGNS:
                f = [r["forms"][t] for r in cell_(sz, "size", t, n, v)]
                if f:
                    a, b = np.mean([x["u2"][2] < 0.05 for x in f]), np.mean([x["J"][2] < 0.05 for x in f])
                    worst += [a, b]
                    a_.append(a), b_.append(b)
                    txt.append(f"{t} {n} {v}: {a:.3f} / {b:.3f}")
    o["H12"] = (None if not worst else bool(max(worst) <= 0.08), "lack of fit u2 / J: " + "; ".join(txt),
                "no records" if not worst else f"lack of fit {100 * min(a_):.1f}\\% to {100 * max(a_):.1f}\\%; $J$ {100 * min(b_):.1f}\\% to {100 * max(b_):.1f}\\% ({len(a_)} cells)")
    res, txt, sht = [], [], []
    for t in P.SIZE_TRUTHS:
        f = [r["forms"][t] for r in cell_(sz, "size", t, 2000, "iid")]
        if f:
            a = np.mean([x["naive_u2"][2] < 0.05 for x in f])
            res.append(a > 0.08)
            txt.append(f"{t}: {a:.3f}")
            sht.append(f"{FORMNAME[t]} {100 * a:.1f}\\%")
    o["H13"] = (None if not res else bool(all(res)), "lack of fit u2 with the first stage ignored rejects the true form in " + "; ".join(txt), "; ".join(sht) or "no records")
    return o


def scored() -> dict:
    p = OD / "expectations.md"
    out = {}
    if p.exists():
        for line in p.read_text(encoding="utf-8").splitlines():
            m = re.match(r"- \*\*(H\d+)\*\*: (met|NOT met|no records)\. (.*)", line)
            if m:
                out[m.group(1)] = (m.group(2), m.group(3))
    return out


def tab_expect() -> str:
    S, M = scored(), mirror()
    verdict = lambda t: "--" if t not in S or S[t][0] == "no records" else ("met" if S[t][0] == "met" else "not met")  # noqa: E731
    rows = [f"{t} & {EXPECTED[t]} & {M[t][2] or '--'} & {verdict(t)} \\\\" for t in TAGS]
    k, tot = sum(S.get(t, ("",))[0] == "met" for t in TAGS), sum(S.get(t, ("no records",))[0] != "no records" for t in TAGS)
    cap = ("The expectations fixed with the specification of the study, before any replication of its design, and what was found" + (f": {k} of {tot} were met" if S else "") + ". Each is one statement with the direction that matters for what the paper "
           "says; the statements, what follows if each is not met, and the scoring are in the replication files. Errors are function errors; coverage is of the nominal 95\\% interval for the elasticity at the median household."
           + ("" if S else " \\emph{The expectations are not scored yet.}"))
    return table("expectations.md and the records", cap, "tab:p44-expect", "@{}lp{0.47\\textwidth}p{0.33\\textwidth}l@{}", ["& Expected & Found & \\\\"], rows, fit=False)


# -------------------------------------------------------------------------------------------------------------- figures
RC = {"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5", "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
      "pdf.fonttype": 42}
BLUE, ORANGE, GREEN, PURPLE, YELLOW, PINK = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#f2a600", "#ee7fac"  # the colours of the paper's figures


def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(RC)
    return plt


def save(fig, name: str) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(PNG / f"{name}.png", bbox_inches="tight", dpi=110)
    print("wrote", FIG / f"{name}.pdf")


def figure_cover() -> None:
    """Coverage of the 95% intervals for the elasticity at the median household by truth, n = 2,000 (p44_cover.pdf):
    above, the intervals of the procedure; below, those of the rivals."""
    plt = _plt()
    truths = [t for t in (*LISTED, *OFF, *P.new_truths()) if cell(t)]
    if not truths:
        print("p44_cover: no records")
        return
    panels = (("Intervals of the procedure", ((("ns", I), "Without the searches (the procedure)", BLUE, "o", True), (("s", I), "With the searches", BLUE, "o", False),
                                               (("ns", "W5_u2"), "Tests held at their outcome in the sample", YELLOW, "v", True), (("ns", "cf_held"), "Spline of the first step, tuning held", PURPLE, "D", False))),
              ("Intervals of the rivals", ((("ns", "pli_aic"), "Polynomial, degree by AIC", PINK, "P", True), (("ns", "pli_cv"), "Polynomial, degree by cross-validation", ORANGE, "s", True),
                                            (("ns", "pli_mma"), "Polynomial average, Mallows weights", PURPLE, "D", True), (("ns", "lasso"), "Post-lasso", GREEN, "^", True))))
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 4.4), sharex=True, sharey=True)
    low = 100.0
    for ax, (title, arms) in zip(axes, panels):
        ax.axhline(95.0, color="#7a7a7a", lw=1.0, ls="--", zorder=1)
        for k, ((a, ci), name, c, m, filled) in enumerate(arms):
            xs, ys, es = [], [], []
            for i, t in enumerate(truths):
                h, n, _ = cov(cell(t), ci, J_EL, a)
                if n:
                    p = h / n
                    xs.append(i + (k - (len(arms) - 1) / 2) * 0.17), ys.append(100 * p), es.append(196 * (p * (1 - p) / n) ** 0.5)
            if xs:
                ax.errorbar(xs, ys, yerr=es, color=c, marker=m, ms=4.5, lw=0, elinewidth=1.0, capsize=2, mfc=c if filled else "white", mew=1.0, label=name, zorder=3)
                low = min(low, min(ys))
        ax.set_ylabel("coverage of the 95% interval, %")
        ax.legend(title=title, fontsize=7, title_fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), alignment="left")
    lo = max(0.0, 5 * np.floor((low - 8) / 5))
    groups = [(g, [i for i, t in enumerate(truths) if t in ts]) for g, ts in (("listed forms", LISTED), ("earlier truths on no list", OFF), ("new truths", P.new_truths()))]
    for ax in axes:
        ax.set_ylim(lo, 101)
        for _, idx in groups[1:]:
            if idx:
                ax.axvline(idx[0] - 0.5, color="#b0b0b0", lw=0.8, zorder=1)
    for g, idx in groups:
        if idx:
            axes[0].text(np.mean(idx), 1.03, g, ha="center", va="bottom", fontsize=7, color="#555555", transform=axes[0].get_xaxis_transform())
    axes[1].set_xticks(range(len(truths)))
    axes[1].set_xticklabels([short(t) for t in truths], rotation=35, ha="right", rotation_mode="anchor")
    axes[1].set_xlim(-0.6, len(truths) - 0.4)
    save(fig, "p44_cover")
    plt.close(fig)


def log_axis(ax, lo: float, hi: float) -> None:
    ticks = [x for x in (0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0) if lo / 1.06 <= x <= hi * 1.06] or [1.0]
    ax.set_yscale("log")
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{x:g}" for x in ticks])
    ax.minorticks_off()
    ax.set_ylim(min(lo, 0.95) / 1.05, max(hi, 1.05) * 1.05)


def figure_ratio() -> None:
    """The ratio of the median error of the procedure to that of the polynomial, by truth, the truths in the order of their
    distance to the cubic in the two logs, n = 2,000 (p44_ratio.pdf)."""
    plt = _plt()
    dist = distances()
    truths = [t for t in (*P.OLD, *P.new_truths()) if cell(t)]
    if not truths:
        print("p44_ratio: no records")
        return
    if dist:
        truths.sort(key=lambda t: (round(dist[t][2], 3), dist[t][1]))
    series = ((("ns", D), ("ns", "pli_aic"), "Without the searches, over the polynomial by AIC", BLUE, "o", True), (("ns", D), ("ns", "pli_mma"), "Without the searches, over the Mallows average", PINK, "P", True),
              (("s", D), ("ns", "pli_aic"), "With the searches, over the polynomial by AIC", BLUE, "o", False))
    fig, ax = plt.subplots(figsize=(7.2, 2.9))
    ax.axhline(1.0, color="#7a7a7a", lw=1.0, ls="--", zorder=1)
    lo, hi = 1.0, 1.0
    for k, (a, b, name, c, m, filled) in enumerate(series):
        xs, ys, el, eh = [], [], [], []
        for i, t in enumerate(truths):
            r = ratio(cell(t, arm=a[0]), a, b)
            if np.isfinite(r[0]):
                xs.append(i + (k - 1) * 0.2), ys.append(r[0]), el.append(r[0] - r[1]), eh.append(r[2] - r[0])
                lo, hi = min(lo, r[1]), max(hi, r[2])
        if xs:
            ax.errorbar(xs, ys, yerr=[el, eh], color=c, marker=m, ms=4.5, lw=0, elinewidth=1.0, capsize=2, mfc=c if filled else "white", mew=1.0, label=name, zorder=3)
    log_axis(ax, lo, hi)
    ax.set_xticks(range(len(truths)))
    ax.set_xticklabels([short(t) + (f" ({dist[t][2]:.2f})" if dist else "") for t in truths], rotation=35, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(truths) - 0.4)
    ax.set_ylabel("ratio of median function errors")
    if dist:
        ax.set_xlabel("truth (its distance to the cubic in the two logs, in standard deviations of the truth)")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    save(fig, "p44_ratio")
    plt.close(fig)


def figure_n() -> None:
    """The same ratios by sample size, for the truths run at both (p44_ratio_n.pdf)."""
    plt = _plt()
    ns = sorted(P.MC_CELLS)
    truths = [t for n in ns if P.MC_CELLS[n] for t in P.MC_CELLS[n]]
    style = dict(zip(truths, zip((BLUE, ORANGE, GREEN, PURPLE, YELLOW, PINK), ("o", "s", "^", "D", "v", "P"))))
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    lo, hi, drawn = 1.0, 1.0, False
    for ax, (a, b, title) in zip(axes, ((("s", D), ("ns", "pli"), "With the searches,\nover the polynomial by BIC"), (("s", D), ("ns", "pli_aic"), "With the searches,\nover the polynomial by AIC"),
                                        (("s", D), ("ns", D), "With the searches,\nover without"))):
        ax.axhline(1.0, color="#7a7a7a", lw=1.0, ls="--", zorder=1)
        for k, t in enumerate(truths):
            xs, ys, el, eh = [], [], [], []
            for i, n in enumerate(ns):
                r = ratio(cell(t, n, arm="s"), a, b)
                if np.isfinite(r[0]):
                    xs.append(i + (k - (len(truths) - 1) / 2) * 0.07), ys.append(r[0]), el.append(r[0] - r[1]), eh.append(r[2] - r[0])
                    lo, hi = min(lo, r[1]), max(hi, r[2])
            if xs:
                c, m = style[t]
                ax.errorbar(xs, ys, yerr=[el, eh], color=c, marker=m, ms=4, lw=1.1, capsize=2, label=tname(t) if "$" not in tname(t) else short(t), zorder=3)
                drawn = True
        ax.set_xticks(range(len(ns)))
        ax.set_xticklabels([f"{n:,}" for n in ns])
        ax.set_xlim(-0.5, len(ns) - 0.5)
        ax.set_xlabel("households")
        ax.set_title(title, fontsize=8)
    if not drawn:
        print("p44_ratio_n: no records")
        plt.close(fig)
        return
    for ax in axes:
        log_axis(ax, lo, hi)
    axes[0].set_ylabel("ratio of median function errors")
    axes[-1].legend(title="Truth", fontsize=7, title_fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    save(fig, "p44_ratio_n")
    plt.close(fig)


# --------------------------------------------------------------------------------------------- the check with report.md
def crosscheck() -> list[str]:
    """Compare what this script computes with `report.md` and `expectations.md`, entry by entry, where the two overlap and
    were written from the same number of records. Returns the lines of the result."""
    out, n_cmp, bad = [], 0, []

    def same(what: str, mine: str, theirs: str) -> None:
        nonlocal n_cmp
        n_cmp += 1
        if mine.replace("--", "-") != theirs.strip():
            bad.append(f"{what}: here {mine}, report {theirs.strip()}")

    cvs = lambda c: "-" if not c[1] else f"{100 * c[0] / c[1]:.1f} ({100 * np.sqrt(max(c[0] / c[1] * (1 - c[0] / c[1]), 0) / c[1]):.1f}; {c[1]})"  # noqa: E731
    r3 = lambda x: "-" if not np.isfinite(x) else f"{x:.3f}"  # noqa: E731
    r2 = lambda x: "-" if not np.isfinite(x) else f"{x:.2f}"  # noqa: E731
    p = OD / "report.md"
    if not p.exists():
        out.append("cross-check: no report.md in the folder")
    else:
        sec, rs, bench, skipped = None, [], None, []
        for line in p.read_text(encoding="utf-8").splitlines():
            if line.startswith("## "):
                m = re.match(r"## (mc|survey|b399): (\S+), n = (\d+), (\S+) \((\d+) replications\)(?:, against the benchmark (\w+))?", line)
                c = re.match(r"## ctrl: (\S+), n = (\d+), cfout \((\d+) replications\)", line)
                if m:
                    sec, bench, rs = m.group(1), m.group(6), cell(m.group(2), int(m.group(3)), m.group(4), m.group(1))
                    head, want = f"{sec} {m.group(2)} {m.group(3)} {m.group(4)}" + (f" [{bench}]" if bench else ""), int(m.group(5))
                elif c:
                    sec, bench, rs, head, want = "ctrl", None, cell(c.group(1), int(c.group(2)), "cfout", "ctrl"), f"ctrl {c.group(1)}", int(c.group(3))
                else:
                    sec, head, want, rs = ("size" if line.startswith("## size") else ("app" if line.startswith("## app") else None)), line[3:20], None, []
                if want is not None and want != len(rs):
                    skipped.append(f"{head} (report {want}, records {len(rs)})")
                    sec = None
                continue
            cols = [x.strip() for x in line.strip().strip("|").split("|")] if line.startswith("| ") else []
            if sec in ("mc", "survey", "b399") and len(cols) == 9 and cols[1] in ("ns", "s"):
                e, a = cols[0], cols[1]
                ci = P.SHOW_CI.get(e)
                if "(" not in e:
                    same(f"{head} {e} {a} error", r3(med(rs, a, e, bench=bench)), cols[2])
                if ci:
                    c0 = cov(rs, ci, J_EL, a, bench=bench)
                    same(f"{head} {e} {a} coverage", cvs(c0), cols[4])
                    same(f"{head} {e} {a} length", r3(c0[2]), cols[5])
                    for j, x in zip((3, 5, 11), cols[6:]):
                        same(f"{head} {e} {a} coverage at {j}", cvs(cov(rs, ci, j, a, bench=bench)), x)
            elif sec in ("mc", "survey", "b399") and line.startswith("Ratio of median function errors, D (arm "):
                aD = re.match(r"Ratio of median function errors, D \(arm (\w+)\)", line).group(1)
                for name, val in re.findall(r"(D without the searches|\w+) (-|[\d.]+ \[[\d.]+, [\d.]+\])", line.split("):", 1)[1]):
                    b = ("ns", D) if name.startswith("D ") else ("ns", name)
                    mine = ratio(rs, ("s" if name.startswith("D ") else aD, D), b, bench=bench)
                    same(f"{head} ratio D ({aD}) over {name}", rci(mine), val)
            elif sec in ("mc", "survey", "b399") and line.startswith("D with the searches over D without"):
                m = re.match(r"D with the searches over D without: median ratio ([\d.]+) \((\d+) replications\); closer with the searches in (\d+) of the (\d+)", line)
                s = search_stats([r for r in rs if "s" in r["arms"]])
                same(f"{head} searches", f"{s['med_ratio']:.3f} {s['pairs']} {s['wins']} {s['differ']}", " ".join(m.groups()))
            elif sec in ("mc", "survey", "b399") and line.startswith("LFv rejects at 5%"):
                m = re.match(r"LFv rejects at 5%: first step ([\d.]+), polynomial ([\d.]+); the check ([\d.]+)", line)
                same(f"{head} LFv and check", f"{lfv_rate(rs):.3f} {lfv_rate(rs, which='pli'):.3f} {np.mean([r['arms']['ns']['check'].get('p', 1) < 0.05 for r in rs]):.3f}", " ".join(m.groups()))
            elif sec in ("mc", "survey", "b399") and line.startswith("Degree chosen"):
                g = degrees(rs)
                mine = "; ".join(f"{k} " + "/".join(f"{np.mean([x[k] == m for x in g if k in x]):.2f}" for m in (1, 2, 3)) for k in ("bic", "aic", "cv"))
                same(f"{head} degrees", mine, line.split("): ", 1)[1])
            elif sec == "b399" and re.match(r"(\w+): \d+ resamples", line):
                ci = line.split(":", 1)[0]
                mine = "; ".join(f"{m} resamples {cvs(cov(rs, ci, J_EL, nest=nest_of(m)))}, length {r3(cov(rs, ci, J_EL, nest=nest_of(m))[2])}" for m in P.NEST)
                same(f"{head} {ci} by resamples", mine, line.split(": ", 1)[1])
            elif sec == "ctrl" and len(cols) == 8 and cols[0] in JVCOLS:
                a = cols[0]
                for e, x in zip((D, "cf", "pli", "lasso", "T"), cols[1:6]):
                    same(f"{head} {a} {e}", r3(med(rs, a, e)), x)
                same(f"{head} {a} average reported", r2(reported(rs, a)), cols[6])
                same(f"{head} {a} LFv", r2(np.mean([arm_of(r, a)["x"].get("lfv", {}).get("cf", [0, 0, 1])[2] < 0.05 for r in rs])), cols[7])
            elif sec == "size" and len(cols) == 13 and cols[4] in FORMNAME:
                t, n, v, form = cols[0], int(cols[1]), cols[2], cols[4]
                rs_ = cell(t, n, v, "size")
                if len(rs_) != int(cols[12]):
                    skipped.append(f"size {t} {n} {v} (report {cols[12]}, records {len(rs_)})")
                    continue
                q = size_rates(rs_, form)
                for lab, k, x in zip(("LF cv", "LF u2", "J", "LF u2 ignored", "J ignored", "LFv", "check"), (0, 1, 2, 4, 5, 6, 7), cols[5:12]):
                    same(f"size {t} {n} {v} {form} {lab}", "-" if not q[k] else f"{np.mean(q[k]):.3f}", x)
            elif sec == "app" and len(cols) == 18 and cols[0] in ("enigh", "engel"):
                r = next((x for x in REC.get("app", []) if (x["truth"], x["variant"]) == (cols[0], cols[1]) and str(x["n"]) == cols[2]), None)
                if r is None:
                    skipped.append(f"app {cols[0]} {cols[1]}")
                    continue
                pl = lambda x: "-" if x is None else f"{x:.3f}"  # noqa: E731
                pi = lambda c_: "-" if not c_ or at(c_.get("lo"), J_EL) is None else f"[{c_['lo'][J_EL]:.3f}, {c_['hi'][J_EL]:.3f}]"  # noqa: E731
                same(f"app {cols[1]} check p", f"{r['check']['p']:.3f}", cols[4])
                for lab, mine, x in (("J additive", jf(r["J"].get("addlog")).replace(" & ", " "), cols[5]), ("J translog", jf(r["J"].get("translog")).replace(" & ", " "), cols[6]), ("J npiv", jf(r["J"].get("npiv")).replace(" & ", " "), cols[7]),
                                     ("npiv", pl(at(r["est"]["npiv"]["f"], J_EL)), cols[9]), ("npiv delta", pi(r["ci"].get("npiv_delta")), cols[10]), ("npiv resamples", pi(r["ci"].get("npiv")), cols[11]),
                                     ("lasso", pl(at(r["est"]["lasso"]["f"], J_EL)), cols[12]), ("lasso interval", pi(r["ci"].get("lasso")), cols[13]), ("pli", pl(at(r["est"]["pli"]["f"], J_EL)), cols[14]),
                                     ("pli interval", pi(r["ci"].get("pli")), cols[15])):
                    same(f"app {cols[1]} {lab}", mine.replace("-- --", "-"), x)
        out.append(f"cross-check with report.md: {n_cmp} entries compared, {len(bad)} differ" + (f"; sections not compared because the report was written from other records: {'; '.join(skipped)}" if skipped else ""))
    n0, nb = n_cmp, len(bad)
    S = scored()
    if not S:
        out.append("cross-check: no expectations.md in the folder")
    else:
        M = mirror()
        want = re.search(r"from (\d+) replications of MC, (\d+) of SURVEY, (\d+) of B399, (\d+) of CTRL, (\d+) of SIZE", (OD / "expectations.md").read_text(encoding="utf-8"))
        have = tuple(len(REC.get(k, [])) for k in ("mc", "survey", "b399", "ctrl", "size"))
        if want and tuple(map(int, want.groups())) != have:
            out.append(f"cross-check: expectations.md was written from {want.groups()} records, the folder has {have}: not compared")
        else:
            for t in TAGS:
                if t in S:
                    same(f"{t} verdict", "no records" if M[t][0] is None else ("met" if M[t][0] else "NOT met"), S[t][0])
                    same(f"{t} numbers", M[t][1], S[t][1])
            out.append(f"cross-check with expectations.md: {n_cmp - n0} entries compared, {len(bad) - nb} differ")
    return out + [f"  DIFFERS {b}" for b in bad[:60]] + ([f"  ... and {len(bad) - 60} more"] if len(bad) > 60 else [])


# --------------------------------------------------------------------------------------------------------------- facts
def facts(check: list[str], cells: list[str], full: bool) -> str:
    L = ["# Phase 44: the numbers that the text quotes", "", f"Written by `experiments/phase44_tables.py` from the records in `{OD.name}/`. Names: D = G5_u2 (the procedure), I = B5_u2 (its interval); arm s = with the searches, "
         "arm ns = without; the other names are those of `phase44.py` (see the head of `phase44_tables.py`). Errors are function errors, medians over the replications of a cell unless said; ratios of medians carry "
         "their paired 95% interval (2,000 resamples of the replications) and the word tie, below or above (one inside, above or below the interval). Coverage: percent (Monte Carlo standard error; intervals).", ""]
    P_ = L.append
    if not full:
        P_("**THE RECORDS ARE INCOMPLETE: some cells have fewer replications than the design; nothing below is a result of the study.**")
        P_("")
    P_("## Records")
    P_("")
    for x in NOTES + cells + check:
        P_(f"- {x}")
    S = scored()
    if S:
        P_(f"- expectations met: {', '.join(t for t in TAGS if S.get(t, ('',))[0] == 'met') or 'none'}; not met: {', '.join(t for t in TAGS if S.get(t, ('',))[0] == 'NOT met') or 'none'}; "
           f"no records: {', '.join(t for t in TAGS if S.get(t, ('no records',))[0] == 'no records') or 'none'}")
        for t in TAGS:
            if t in S:
                P_(f"  - {t}: {S[t][0]}. {S[t][1]}")
    P_("")
    P_("## The truths")
    P_("")
    dist, spec = distances(), P.new_specs()
    for t in (*P.OLD, *P.new_truths()):
        s = spec.get(t, {})
        d = dist.get(t)
        P_(f"- {t} ({plain(t)}): " + ("" if d is None else f"sd {d[0]:.3f}, distance to the additive form {d[1]:.3f}, to the cubic {d[2]:.3f}")
           + ("" if "dist_lists" not in s else f"; to the lists {s['dist_lists']:.3f}, to the templates {s['dist_templates']:.3f}, nearest is a template: {s['nearest_is_template']}"))
    P_("")
    P_("## Accuracy by cell")
    P_("")
    ests = [("s", D), ("ns", D), ("s", "F1"), ("s", "A5"), ("ns", "F1"), ("ns", "A5")] + [("ns", e) for e in ("pli", "pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma", "lasso", "cf", "cf_u2", "T", "PT_add", "PT_tl", "PT_seq",
                                                                                                     "addlog", "translog", "iv_translog", "ols_translog", "npiv")]
    rivals = ("pli", "pli_aic", "pli_cv", "cubic", "pli_bma", "pli_mma", "lasso", "cf", "cf_u2", "T", "F1", "A5", "PT_add", "PT_tl", "PT_seq", "translog", "iv_translog", "ols_translog", "npiv")
    for t, n in base_cells():
        rs = cell(t, n)
        if not rs:
            continue
        P_(f"- {t}, n = {n} ({len(rs)} replications, {len(cell(t, n, arm='s'))} with the searches): median error " + ", ".join(f"{e}{'' if a == 'ns' else ' (s)'} {med(rs, a, e):.3f}" for a, e in ests))
        P_("  - elasticity error (median): " + ", ".join(f"{e}{'' if a == 'ns' else ' (s)'} {med(rs, a, e, 'elast_rms'):.3f}" for a, e in ests[:2] + [("ns", x) for x in ("pli", "pli_aic", "lasso", "cf", "T")])
           + "; size-effect error: " + ", ".join(f"{e}{'' if a == 'ns' else ' (s)'} {med(rs, a, e, 'size_rms'):.3f}" for a, e in ests[:2] + [("ns", x) for x in ("pli", "pli_aic", "lasso")]))
        for a in ("s", "ns"):
            ra = cell(t, n, arm=a)
            if ra:
                P_(f"  - D (arm {a}) over: " + "; ".join(f"{e} {rci(ratio(ra, (a, D), rival(a, e)), 3)} ({tie(ratio(ra, (a, D), rival(a, e)))}), closer {of(*closer(ra, (a, D), rival(a, e))[:2])} that differ, "
                                                          f"{of(*closer(ra, (a, D), rival(a, e))[2:])} in all" for e in rivals))
                P_(f"  - D (arm {a}): mean {risk(ra, a, D)[0]:.3f}, root mean square {risk(ra, a, D)[1]:.3f}, 90th percentile {risk(ra, a, D)[2]:.3f}; an average reported in {p1(reported(ra, a))}%; "
                   f"elasticity error over pli {rci(ratio(ra, (a, D), ('ns', 'pli'), 'elast_rms'), 3)}, over pli_aic {rci(ratio(ra, (a, D), ('ns', 'pli_aic'), 'elast_rms'), 3)}")
        P_("  - mean / root mean square / 90th percentile: " + "; ".join(f"{e} {risk(rs, 'ns', e)[0]:.3f} / {risk(rs, 'ns', e)[1]:.3f} / {risk(rs, 'ns', e)[2]:.3f}" for e in ("pli", "pli_aic", "pli_bma", "lasso", "cf", "T", "A5")))
        f = TRUE_FORM.get(t)
        g = degrees(rs)
        P_(f"  - tests (5%): " + ("" if not f else f"true form rejected: lack of fit {p1(test_rate(rs, f, 'u2'))}%, J {p1(test_rate(rs, f, 'J'))}%, either {p1(test_rate(rs, f, 'either'))}%; ")
           + f"first-ranked rejected (ns): lack of fit {p1(test_rate(rs, 'F_sel', 'u2'))}%, J {p1(test_rate(rs, 'F_sel', 'J'))}%; no form passes: ns {p1(1 - reported(rs))}%, s {p1(1 - reported(cell(t, n, arm='s'), 's'))}%; "
           f"check rejects {p1(check_rate(rs))}%; LFv rejects: first step {p1(lfv_rate(rs))}%, polynomial {p1(lfv_rate(rs, which='pli'))}%; pretest passes: "
           + ", ".join(f"{k} {p1(np.mean([r['arms']['ns']['x']['pretest'][k] for r in rs if 'pretest' in r['arms']['ns'].get('x', {})]) if any('pretest' in r['arms']['ns'].get('x', {}) for r in rs) else NAN)}%" for k in ("addlog", "translog")))
        if g:
            P_("  - degree chosen (share with 1 / 2 / 3): " + "; ".join(f"{k} " + " / ".join(f"{100 * np.mean([x[k] == m for x in g if k in x]):.0f}%" for m in (1, 2, 3)) for k in ("bic", "aic", "cv"))
               + "; mean weights: " + "; ".join(f"{k} " + " / ".join(f"{np.mean([x[k][m] for x in g]):.2f}" for m in range(3)) for k in ("w_bma", "w_mma")) + f"; post-lasso terms (median) {lasso_terms(rs):.0f}")
    P_("")
    P_("## Pooled, n = 2,000: D closer than each rival (replications that differ; all)")
    P_("")
    for lab, ts in pools(2000):
        for a in ("s", "ns"):
            ra = pool(ts, arm=a)
            if ra:
                P_(f"- {lab.lower()}, arm {a} ({len(ra)} replications): " + "; ".join(f"{e} {of(*closer(ra, (a, D), rival(a, e))[:2])} ({pc(*closer(ra, (a, D), rival(a, e))[:2])[:-2]}%), all {of(*closer(ra, (a, D), rival(a, e))[2:])}" for e in rivals))
    rr = {a: {e: [ratio(cell(t, 2000, arm=a), (a, D), rival(a, e))[0] for t, _ in base_cells()[:len(P.OLD) + len(P.new_truths())] if cell(t, 2000, arm=a)] for e in ("pli", "pli_aic", "pli_cv", "pli_bma", "pli_mma", "lasso", "cf", "T", "A5", "F1")} for a in ("s", "ns")}
    for a in ("s", "ns"):
        P_(f"- range over the truths at n = 2,000 of the ratio of D (arm {a}) to: " + "; ".join(f"{e} {f3(np.nanmin(v) if np.isfinite(v).any() else NAN)} to {f3(np.nanmax(v) if np.isfinite(v).any() else NAN)}" for e, v in ((e, np.array(v, float)) for e, v in rr[a].items()) if len(v)))
    P_("")
    P_("## Coverage and length, elasticity at the median household")
    P_("")
    CI = (("s", I), ("ns", I), ("s", "Br5_u2"), ("ns", "Br5_u2"), ("s", "W5_u2"), ("ns", "W5_u2"), ("ns", "Bc5_u2"), ("s", "A5"), ("ns", "A5"), ("s", "F1"), ("ns", "F1"), ("ns", "pli"), ("ns", "pli_aic"), ("ns", "pli_cv"),
          ("ns", "cubic"), ("ns", "pli_bma"), ("ns", "pli_mma"), ("ns", "T"), ("ns", "lasso"), ("ns", "PT_add"), ("ns", "PT_tl"), ("ns", "PT_seq"), ("ns", "cf_held"), ("ns", "cf_rep"), ("ns", "cf_u2"), ("ns", "addlog"),
          ("ns", "translog"), ("ns", "iv_translog"), ("ns", "ols_translog"))
    one = lambda rs, a, ci, j=J_EL: f"{ci}{'' if a == 'ns' else ' (s)'} {cv(cov(rs, ci, j, a), True)} {f3(cov(rs, ci, j, a)[2])}"  # noqa: E731
    fell = lambda rs, a, ci: f3(float(np.median([r["arms"][a]["ci"][ci]["fell"] for r in rs if "fell" in r["arms"].get(a, {}).get("ci", {}).get(ci, {})])) if any("fell" in r["arms"].get(a, {}).get("ci", {}).get(ci, {}) for r in rs) else NAN)  # noqa: E731
    groups = [(f"{t}, n = {n}", cell(t, n)) for t, n in base_cells()] + [(f"{lab.lower()}, n = 2000", pool(ts)) for lab, ts in pools(2000)] + [(f"{lab.lower()}", pool(ts, n)) for n in sorted(P.MC_CELLS) if P.MC_CELLS[n] for lab, ts in pools(n)]
    for lab, rs in groups:
        if not rs:
            continue
        P_(f"- {lab}: " + "; ".join(one(rs, a, ci) for a, ci in CI))
        P_(f"  - resamples in which no form passed (median share): I (s) {fell(rs, 's', I)}, I (ns) {fell(rs, 'ns', I)}, recentred (s) {fell(rs, 's', 'Br5_u2')}, recentred (ns) {fell(rs, 'ns', 'Br5_u2')}; "
           f"length of I (s) over pli {f2(cov(rs, I, arm='s')[2] / cov(rs, 'pli')[2] if cov(rs, 'pli')[1] and cov(rs, I, arm='s')[1] else NAN)}, over pli_aic {f2(cov(rs, I, arm='s')[2] / cov(rs, 'pli_aic')[2] if cov(rs, 'pli_aic')[1] and cov(rs, I, arm='s')[1] else NAN)}, "
           f"over lasso {f2(cov(rs, I, arm='s')[2] / cov(rs, 'lasso')[2] if cov(rs, 'lasso')[1] and cov(rs, I, arm='s')[1] else NAN)}")
        for j, nm in ((3, "elasticity, lower quartile"), (5, "elasticity, upper quartile"), (J_MEL, "mean elasticity"), (6, "elasticity, other size 1"), (7, "elasticity, other size 2"), (J_SZ, "size effect"), (12, "mean size effect")):
            P_(f"  - {nm} ({j}): " + "; ".join(one(rs, a, ci, j) for a, ci in (("s", I), ("ns", I), ("s", "Br5_u2"), ("ns", "Br5_u2"), ("ns", "pli"), ("ns", "pli_aic"), ("ns", "pli_cv"), ("ns", "pli_bma"), ("ns", "lasso"), ("ns", "T"), ("ns", "cf_u2"))))
    P_("")
    P_("## The searches (arm s against arm ns on the same samples)")
    P_("")
    sg = [(f"{t}, n = {n}", cell(t, n, arm="s")) for t, n in base_cells()] + [(lab.lower() + ", n = 2000", pool(ts(), arm="s")) for lab, ts in SEARCH_POOLS]
    for lab, rs in sg:
        if not rs:
            continue
        s = search_stats(rs)
        P_(f"- {lab} ({s['n']} replications): median error with {f3(s['ms'])}, without {f3(s['mn'])}; ratio of medians {rci(ratio(rs, ('s', D), ('ns', D)), 3)} ({tie(ratio(rs, ('s', D), ('ns', D)))}); median ratio {f3(s['med_ratio'])} "
           f"({s['pairs']} pairs); closer with the searches in {of(s['wins'], s['differ'])} that differ; with over pli {rci(ratio(rs, ('s', D), ('ns', 'pli')), 3)}, without over pli {rci(ratio(rs, ('ns', D), ('ns', 'pli')), 3)}; "
           f"I covers with {cv(cov(rs, I, arm='s'), True)} length {f3(cov(rs, I, arm='s')[2])}, without {cv(cov(rs, I), True)} length {f3(cov(rs, I)[2])}; average reported with {p1(reported(rs, 's'))}%, without {p1(reported(rs))}%; "
           f"seconds of the three searches (median) {f3(float(np.median([sum(r['secs']['searches']) for r in rs if r.get('secs', {}).get('searches')])) if any(r.get('secs', {}).get('searches') for r in rs) else NAN)}")
    P_("")
    P_("## The survey as it is (arm ns); errors and coverage against each benchmark")
    P_("")
    for v, n in P.SURVEY_CELLS:
        rs = cell("survey", n, v, "survey")
        if not rs:
            continue
        P_(f"- {v}, n = {n} ({len(rs)} replications; rows {counts(r['n_rows'] for r in rs)}): check rejects {p1(check_rate(rs))}%; LFv rejects: first step {p1(lfv_rate(rs))}%, polynomial {p1(lfv_rate(rs, which='pli'))}%; "
           f"an average reported in {p1(reported(rs))}%")
        for b in P.BENCH:
            P_(f"  - benchmark {b}: median error " + ", ".join(f"{e} {med(rs, 'ns', e, bench=b):.3f}" for e in (D, "pli", "pli_aic", "pli_cv", "pli_bma", "lasso", "cf", "cf_u2", "T", "A5", "F1", "translog", "iv_translog", "ols_translog"))
               + "; D over: " + "; ".join(f"{e} {rci(ratio(rs, ('ns', D), ('ns', e), bench=b), 3)} ({tie(ratio(rs, ('ns', D), ('ns', e), bench=b))})" for e in ("pli", "pli_aic", "pli_cv", "pli_bma", "lasso", "cf", "T", "A5"))
               + "; coverage: " + "; ".join(f"{ci} {cv(cov(rs, ci, bench=b), True)} {f3(cov(rs, ci, bench=b)[2])}" for ci in (I, "Br5_u2", "W5_u2", "pli", "pli_aic", "pli_cv", "pli_bma", "lasso", "T", "cf_held", "cf_u2", "iv_translog")))
    P_("")
    P_("## The control function: the sine by the columns of the control spline (points only), and the confounding that is not additive")
    P_("")
    for t in P.CTRL_TRUTHS:
        rs = cell(t, 2000, "cfout", "ctrl")
        if not rs:
            continue
        P_(f"- {t}, cfout ({len(rs)} replications); cross-validation chooses: " + ", ".join(f"{JVCOLS[a].split(' ')[0]} columns {p1(np.mean([r.get('jvcv') == a for r in rs]))}%" for a in ("jv4", "jv5", "jv7", "jv9")))
        for a in ("jv4", "jv5", "jv7", "jv9", "jvcv"):
            P_(f"  - control columns {JVCOLS[a]}: median error " + ", ".join(f"{e} {med(rs, a, e):.3f}" for e in (D, "cf", "pli", "pli_aic", "lasso", "T", "translog", "ols_translog", "iv_translog"))
               + f"; D over pli {rci(ratio(rs, (a, D), (a, 'pli')), 3)}; D over D with four columns {rci(ratio(rs, (a, D), ('jv5', D)), 3)}; D over OLS {rci(ratio(rs, (a, D), (a, 'ols_translog')), 3)}; "
               f"average reported {p1(reported(rs, a))}%; check rejects {p1(check_rate(rs, a))}%; LFv rejects: first step {p1(lfv_rate(rs, a))}%, polynomial {p1(lfv_rate(rs, a, 'pli'))}%")
    for t in P.CTRL_TRUTHS:
        for v in ("base", "cfz"):
            rs = cell(t, 2000, v)
            if rs:
                P_(f"- {t}, {v} ({len(rs)} replications): median error " + ", ".join(f"{e} {med(rs, 'ns', e):.3f}" for e in (D, "cf", "pli", "pli_aic", "lasso", "T", "translog", "ols_translog", "iv_translog"))
                   + f"; D over pli {rci(ratio(rs, ('ns', D), ('ns', 'pli')), 3)}, over OLS {rci(ratio(rs, ('ns', D), ('ns', 'ols_translog')), 3)}; coverage: "
                   + "; ".join(f"{ci} {cv(cov(rs, ci), True)}" for ci in (I, "Br5_u2", "pli", "pli_aic", "lasso", "T", "iv_translog", "ols_translog"))
                   + f"; check rejects {p1(check_rate(rs))}%; LFv rejects: first step {p1(lfv_rate(rs))}%, polynomial {p1(lfv_rate(rs, which='pli'))}%; average reported {p1(reported(rs))}%")
    P_("")
    P_("## The number of resamples (the same samples; elasticity and size effect at the median household)")
    P_("")
    for lab, rs in b399_cells():
        if not rs:
            continue
        for ci, name in B_CI:
            P_(f"- {plain(lab) if lab in TNAME.values() else lab} ({len(rs)} replications), {ci}: " + "; ".join(f"{m} resamples {cv(cov(rs, ci, nest=nest_of(m)), True)} length {f3(cov(rs, ci, nest=nest_of(m))[2])}" for m in P.NEST)
               + "; size effect: " + "; ".join(f"{m} {cv(cov(rs, ci, J_SZ, nest=nest_of(m)), True)} {f3(cov(rs, ci, J_SZ, nest=nest_of(m))[2])}" for m in P.NEST)
               + f"; length with {P.NEST[-1]} over {P.NEST[0]}: {f3(cov(rs, ci)[2] / cov(rs, ci, nest=nest_of(P.NEST[0]))[2] if cov(rs, ci)[1] and cov(rs, ci, nest=nest_of(P.NEST[0]))[1] else NAN)}")
    P_("")
    P_("## The size of the tests at fixed forms: rejections at 5% in percent [95% Wilson interval]")
    P_("")
    for t, form, kind in SIZE_FORMS:
        for n in P.SIZE_N:
            for v in P.SIZE_DESIGNS:
                rs = cell(t, n, v, "size")
                if rs:
                    q = size_rates(rs, form)
                    P_(f"- truth {t}, form {form} ({kind}), n = {n}, {v} ({len(rs)} replications; K {counts(r['K'] for r in rs)}; sampling units {counts(r.get('clusters') for r in rs)}): "
                       + "; ".join(f"{lab} {srate(x)}" for lab, x in zip(("lack of fit cv", "lack of fit u2", "J", "either", "lack of fit u2, first stage ignored", "J, first stage ignored", "LFv at the form", "check"), q))
                       + f"; LFv at the first step {srate([r['lfv_cf'][2] < 0.05 for r in rs if 'lfv_cf' in r])}")
    P_("")
    P_("## The applications (elasticity at the median household)")
    P_("")
    pl = lambda x: "-" if x is None else f"{x:.3f}"  # noqa: E731
    pi = lambda c: "-" if not c or at(c.get("lo"), J_EL) is None or at(c.get("hi"), J_EL) is None else f"[{c['lo'][J_EL]:.3f}, {c['hi'][J_EL]:.3f}]"  # noqa: E731
    ln = lambda c: NAN if not c or at(c.get("lo"), J_EL) is None or at(c.get("hi"), J_EL) is None else c["hi"][J_EL] - c["lo"][J_EL]  # noqa: E731
    js = lambda t: "-" if not isinstance(t, list) else f"{t[0]:.1f} ({t[1]}) p {t[2]:.3f}"  # noqa: E731
    for r in app_records():
        s, ok = sieves(r)
        e, ci, q = r["est"], r.get("ci", {}), r.get("p42", {})
        P_(f"- {r['truth']} {r['variant']} (n {r['n']}, K {r['K']}, sampling units {r.get('clusters')}, {r.get('settings', {}).get('reps')} resamples): check J {r['check']['J']:.1f} ({r['check']['df']}) p {r['check']['p']:.3f}; "
           f"J additive {js(r['J'].get('addlog'))}; J translog {js(r['J'].get('translog'))}; J of the chosen sieve {js(r['J'].get('npiv'))} with {r['J']['npiv'][3] if isinstance(r['J'].get('npiv'), list) else '-'} columns; "
           f"sieves rejected at 5%: {len(s) - len(ok)} of {len(s)}; smallest not rejected: " + ("none" if not ok else f"{ok[0][1]} ({ok[0][0]} columns, p {ok[0][2]:.3f})"))
        P_(f"  - post-lasso {pl(at(e['lasso']['f'], J_EL))} {pi(ci.get('lasso'))} ({e['lasso'].get('label')}); polynomial by BIC {pl(at(e['pli']['f'], J_EL))} {pi(ci.get('pli'))} ({e['pli'].get('label')}); "
           f"moments only {pl(at(e['npiv']['f'], J_EL))} delta {pi(ci.get('npiv_delta'))} resamples {pi(ci.get('npiv'))} (tuning {e['npiv'].get('tuning')}, {e['npiv'].get('columns')} columns); lengths: lasso {f3(ln(ci.get('lasso')))}, "
           f"pli {f3(ln(ci.get('pli')))}, npiv delta {f3(ln(ci.get('npiv_delta')))}, npiv resamples {f3(ln(ci.get('npiv')))}")
        if q:
            P_(f"  - the earlier computation: D {pl(at(q['D']['f'], J_EL))} {pi(q['ci'].get(I))} (average reported {q['D'].get('rep')}, forms {q['D'].get('k')}); " + "; ".join(f"{k} {pl(at(x, J_EL))} {pi(q['ci'].get('cf_rep' if k == 'cf' else k))}" for k, x in q.get("est", {}).items())
               + f"; check p {q['check'].get('p', NAN):.3f}, the same check here: {q.get('same_check')}; length of I {f3(ln(q['ci'].get(I)))}, over lasso here {f2(ln(q['ci'].get(I)) / ln(ci.get('lasso')))}, over pli here {f2(ln(q['ci'].get(I)) / ln(ci.get('pli')))}")
        P_("  - every sieve (columns, knots and interactions, p): " + "; ".join(f"{c_} [{k}] {p_:.3f}" for c_, k, p_ in s))
    P_("")
    P_("## Seconds per unit (median)")
    P_("")
    for kind in ("mc", "survey", "b399", "ctrl", "size", "app"):
        for n in sorted({r["n"] for r in REC.get(kind, [])}) if kind != "app" else [None]:
            rs = [r for r in REC.get(kind, []) if n is None or r["n"] == n]
            tot = [r["secs"]["total"] for r in rs if isinstance(r.get("secs"), dict) and "total" in r["secs"]]
            if tot:
                se = [sum(r["secs"]["searches"]) for r in rs if r["secs"].get("searches")]
                P_(f"- {kind}" + ("" if n is None else f", n = {n}") + f": {np.median(tot):.0f} s ({len(tot)} units)" + (f"; the three searches {np.median(se):.0f} s" if se else ""))
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------------------------- main
TABLES = (("p44_truths.tex", tab_truths), ("p44_accuracy.tex", tab_accuracy), ("p44_ratio_s_poly.tex", lambda: tab_ratio("s", "poly")), ("p44_ratio_s_abl.tex", lambda: tab_ratio("s", "abl")),
          ("p44_ratio_s_std.tex", lambda: tab_ratio("s", "std")), ("p44_ratio_ns_poly.tex", lambda: tab_ratio("ns", "poly")), ("p44_ratio_ns_abl.tex", lambda: tab_ratio("ns", "abl")),
          ("p44_ratio_ns_std.tex", lambda: tab_ratio("ns", "std")), ("p44_risk.tex", tab_risk), ("p44_cover_proc.tex", lambda: tab_cover("proc")), ("p44_cover_poly.tex", lambda: tab_cover("poly")),
          ("p44_cover_more.tex", lambda: tab_cover("more")), ("p44_points.tex", tab_points), ("p44_search.tex", tab_search), ("p44_tests.tex", tab_tests), ("p44_degree.tex", tab_degree),
          ("p44_survey.tex", tab_survey), ("p44_ctrl.tex", tab_ctrl), ("p44_b399.tex", tab_b399), ("p44_size.tex", tab_size), ("p44_app.tex", tab_app), ("p44_expect.tex", tab_expect))
PNG = P.OUT


def main() -> None:
    global OD, TAB, FIG, FACTS, PNG, REL
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dir", default=None, help="the folder of the records (default: experiments/phase44)")
    ap.add_argument("--out", default=None, help="write the tables to OUT/tables, the figures to OUT/figures and the facts to OUT/facts.md (default: paper/tables, paper/figures, the folder of the records)")
    ap.add_argument("--facts", action="store_true", help="the facts only")
    ap.add_argument("--partial", action="store_true", help="read the folder of the study before it has ended")
    a = ap.parse_args()
    OD = Path(a.dir).resolve() if a.dir else P.OUT
    live = OD == P.OUT.resolve() or OD == P.OUT
    if live and not (OD / "logs" / "chain_done.txt").exists() and not a.partial:
        raise SystemExit("the study has not ended (logs/chain_done.txt is missing): nothing is read. Pass --partial to tabulate incomplete records.")
    if a.out:
        out = Path(a.out).resolve()
        TAB, FIG, FACTS, PNG = out / "tables", out / "figures", out / "facts.md", out / "figures"
    else:
        FACTS, PNG = OD / "facts.md", OD
    try:
        REL = OD.relative_to(ROOT).as_posix() + "/"
    except ValueError:
        REL = OD.as_posix() + "/"
    load(OD)
    cells, full = count_lines()
    print("\n".join(NOTES))
    print("replications of every cell:\n  " + "\n  ".join(cells))
    if not full:
        print("THE RECORDS ARE INCOMPLETE: some cells have fewer replications than the design.")
    check = crosscheck()
    print("\n".join(check))
    if not a.facts:
        for name, f in TABLES:
            write(name, f())
        for f in (figure_cover, figure_ratio, figure_n):
            f()
    FACTS.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write_text(facts(check, cells, full), encoding="utf-8", newline="\n")
    print("wrote", FACTS)


if __name__ == "__main__":
    main()
