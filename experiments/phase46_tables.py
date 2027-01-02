"""Phase 46: the tables, the figure and the facts of the paper from the records of the diagnostics study (the size of the
tests at large n by error design, the polynomial rivals with cap five, 399 resamples under every truth, n = 4,000 and
8,000, the rule that ranks the forms, the survey as it is with the searches, the tuning of the spline).

    python experiments/phase46_tables.py                    # paper/tables/p46_*.tex, paper/figures/p46_*.pdf, phase46/facts.md
    python experiments/phase46_tables.py --facts            # phase46/facts.md only (the numbers that the text quotes)
    python experiments/phase46_tables.py --partial          # the same before the study has ended (cells are incomplete)
    python experiments/phase46_tables.py --dir D --out O    # records in the folder D; writes O/tables, O/figures, O/facts.md
    python experiments/phase46_tables.py --p44dir E         # the folder of the Phase 44 records (default experiments/phase44)

Reads `size.jsonl`, `poly.jsonl`, `b399.jsonl`, `ngrid.jsonl`, `rank.jsonl`, `survs.jsonl`, `tune.jsonl`, `report.md`,
`expectations.md` and `facts.json` of the folder (written by `phase46.py` and `phase46_expect.py`, which are imported
and not changed) and, for the paired comparisons, `mc.jsonl` and `survey.jsonl` of Phase 44 (`mc.jsonl` is restored
from the committed `mc.jsonl.gz` if it is absent). Fits nothing.

Written while the study was running, before any of its records was read, and tested on the trial records of
`phase46/trial/` and on synthetic copies of them only. The expectations are scored by `phase46_expect.py`, committed
with the specification: this script takes "MET / NOT MET" from `expectations.md`. The numbers that `phase46.facts`
computes (rejection rates, paired ratios, coverages) are computed by that function, called here on the records of the
folder one block at a time; what it does not compute (lengths of intervals, counts of truths and of samples, coverage
by truth, the join with n = 2,000) is computed here with its definitions (`phase46.ratio`, `rate`, `hit`, `err`).
Cross-checks printed and written to the facts: the facts computed here against `facts.json`; `report.md` and
`expectations.md` written again into a temporary folder by the frozen functions and compared line by line with those
of the folder; the coverages computed here against those of `phase46.facts`.

It runs on incomplete records: a block with no record gives tables that say so, a line that cannot be read (the last
line of a file being written) is skipped, every caption states the replications it used, and the output begins with
the replications of every cell of the design. Without `--partial` it refuses to read the folder of the study while
`logs/chain_done.txt` is missing.

Names: D = G5_u2 (the procedure), I = B5_u2 (its interval); arm s = with the three searches among the candidates, arm
ns = without; aic5, bic5, cv5, mma5 = the polynomial in the two logs with all products, maximal degree five, its degree
by AIC, BIC, five-fold cross-validation, and the Mallows average over the five degrees; lasso5 = the post-lasso with
powers up to five; pli_aic, pli_mma, lasso = the same with cap three (power four for the post-lasso), as in Phase 44;
cf = the spline of the first step (interval cf_held). A ratio is a ratio of median function errors over paired samples
with a percentile interval over resamples of the pairs; below / tied / above: the interval lies below one, contains
one, lies above one.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase46 as P  # noqa: E402  (imported, not changed; it imports phase44 first, which sets the thread variables)

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import tempfile  # noqa: E402
import warnings  # noqa: E402
from collections import Counter  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

P44 = P.P44
ROOT = Path(__file__).resolve().parent.parent
J_EL = P.J_EL
NAN = float("nan")
SRC = "% Written by experiments/phase46_tables.py from "
RIV = (*P.NEW_RIVALS, *P.OLD_RIVALS)
NEST = tuple(map(str, P.NEST))

OD = P.OUT  # the folder of the records; set by `main`
O44 = P44.OUT  # the folder of the Phase 44 records
TAB = ROOT / "paper" / "tables"
FIG = ROOT / "paper" / "figures"
FACTS = P.OUT / "facts.md"
PNG = P.OUT
REL = "experiments/phase46/"
REC: dict = {}  # kind -> records without an error, the first of a key
OLD: dict = {}  # `phase46.p44_index`: (kind, truth, n, variant, r) -> what the comparisons need of Phase 44
FX: dict = {}  # `phase46.facts` on the records read here
NOTES: list = []
TABLES: list = []  # (name, tex, markdown)

TNAME = {"addlog": "Additive in logs", "translog": "Translog", "quaids": "Quadratic in log expenditure", "lib": "Library form", "pli3": "Cubic in logs with products",
         "rbf": "Smooth bumps", "sr": "Searched form", "bump25": "Additive plus bump, 0.25", "bump50": "Additive plus bump, 0.50", "inter35": "Additive plus interaction",
         "kink35": "Additive plus kink", "logis35": "Additive plus logistic step", "sizex35": "Additive plus size effect"}
SHARES = {"food_home": "food at home", "food_away": "food away from home", "energy": "energy", "clothing": "clothing", "public_transport": "public transport"}
ERRS = {"exact": "exact", "lin": "linear", "indep": "independent", "pair": "pairs"}
ERR_ORDER = ("exact", "lin", "indep", "pair")
METHOD = {"s": "Interval of the procedure, with searches", "ns": "Interval of the procedure", "I": "Interval of the procedure", "Br5_u2": "The same, statistics recentred",
          "cf": "Spline of the first step", "aic5": "Polynomial, AIC, cap five", "bic5": "Polynomial, BIC, cap five", "cv5": "Polynomial, cross-validation, cap five",
          "mma5": "Mallows average, cap five", "lasso5": "Post-lasso, powers to five", "pli_aic": "Polynomial, AIC, cap three", "pli_mma": "Mallows average, cap three",
          "lasso": "Post-lasso, powers to four"}
HEAD = {"aic5": "\\shortstack{AIC\\\\cap 5}", "bic5": "\\shortstack{BIC\\\\cap 5}", "cv5": "\\shortstack{CV\\\\cap 5}", "mma5": "\\shortstack{Mallows\\\\cap 5}",
        "lasso5": "\\shortstack{Post-lasso\\\\to five}", "pli_aic": "\\shortstack{AIC\\\\cap 3}", "pli_mma": "\\shortstack{Mallows\\\\cap 3}",
        "lasso": "\\shortstack{Post-lasso\\\\to four}", "cf": "\\shortstack{Spline,\\\\first step}"}
RIVTXT = {"aic5": "polynomial with its degree by AIC and a cap of five", "mma5": "Mallows average of the polynomials with a cap of five", "lasso": "post-lasso with powers up to four",
          "cf": "spline of the first step"}
VARIANT = {"D": "The rule of the paper", "until5": "In BIC order until five pass", "templ": "Five first and every template", "aic": "Five first by AIC",
           "ut": "Until five pass and every template"}
BENCH = {"rbf": "Smooth bumps", "translog": "Translog", "pli3": "Cubic with products", "sr": "Searched form"}
EXPECTED = {
    "S1": "Errors exactly in the model, 32{,}000 households: the lack-of-fit test rejects each true form in at most 8\\%",
    "S2": "Errors drawn as pairs, 32{,}000: it rejects each true form in more than 10\\%",
    "S3": "Errors independent of the control variable, 32{,}000, additive truth: at most 8\\%",
    "S4": "Residual check at the additive form, 32{,}000: at most 8\\% under exact and independent errors, above 50\\% under pairs",
    "S5": "Pairs, 32{,}000, number of instruments and tuning held: still more than 8\\%",
    "S6": "Centred variance, looser rank tolerance, nominal degrees of freedom: each moves the rate by less than one point",
    "S7": "Multiplier bootstrap within 2.5 points of the chi-squared rate in every cell",
    "P1": "2{,}000 households: the procedure with the searches below the AIC polynomial with cap five in at least 8 of 15 truths, above in at most 3",
    "P2": "2{,}000: the interval of the AIC polynomial with cap five covers in at least 80\\% over the eight truths off the additive form",
    "P3": "2{,}000: below the Mallows average with cap five in at least 6 of 15 truths",
    "P4": "8{,}000, translog: the ratio to the AIC polynomial with cap five stays above 1.10",
    "B1": "Coverage with 399 resamples within 2.5 points of that with 99; its fall not above that of the post-lasso by more than 1.5",
    "B2": "Coverage of the interval with 399 resamples at least 85\\%",
    "N1": "4{,}000, no searches: median error at most that of the AIC polynomial with cap five in at least 8 of 15 truths",
    "N2": "8{,}000: the same in at least 5 of 10 truths",
    "N3": "4{,}000: above the post-lasso in at most 2 truths",
    "N4": "Coverage of the interval at least 85\\% at 4{,}000 and at 8{,}000",
    "R1": "Translog, 8{,}000: testing in BIC order until five pass brings the ratio to the AIC polynomial to at most 1.10",
    "R2": "The same for always testing the templates",
    "R3": "Neither variant raises the median error by more than 5\\% in any other cell",
    "V1": "Survey as it is, 8{,}000, with the searches: median error still above the AIC polynomial against at least three of four benchmarks",
    "T1": "Price-index application: 20 fold draws choose at least two tunings and the difference ranges over at least 0.10 points a year",
    "T2": "At every tuning chosen the absolute difference stays below the threshold of 0.25 points",
}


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


def restore44() -> None:
    p, g = O44 / "mc.jsonl", O44 / "mc.jsonl.gz"
    if not p.exists() and g.exists():
        tmp = p.with_suffix(".jsonl.part")
        with gzip.open(g, "rb") as a, tmp.open("wb") as b:
            shutil.copyfileobj(a, b, 1 << 22)
        tmp.replace(p)
        NOTES.append(f"restored {p.name} of Phase 44 from {g.name}")
    if not p.exists():
        NOTES.append(f"NO {p} and no {g.name}: the paired comparisons with Phase 44 (POLY, SURVS, the n = 2,000 column) have no record")


def load() -> None:
    """The records without an error; of a key written twice the first is kept, as `phase46.records` does."""
    global OLD
    REC.clear(), NOTES.clear(), TABLES.clear()
    for kind, name in P.FILE.items():
        rows, bad = read_jsonl(OD / name)
        good = [r for r in rows if "error" not in r]
        seen, out = set(), []
        for r in good:
            if P.key(r) not in seen:
                seen.add(P.key(r))
                out.append(r)
        REC[kind] = out
        NOTES.append(f"{name}: {len(rows) + bad} lines, {len(rows) - len(good)} with an error, {bad} unreadable, {len(good) - len(out)} repeated keys, {len(out)} records used")
    restore44()
    P44.out_dir = lambda trial: O44  # noqa: E731  (this process only reads; `phase46.p44_index` then reads the folder given)
    try:
        OLD = P.p44_index(False)
    except Exception as e:  # noqa: BLE001
        OLD = {}
        NOTES.append(f"the Phase 44 records could not be read ({type(e).__name__}: {e})")
    NOTES.append(f"Phase 44 records indexed from {O44}: {len(OLD)}")


def compute_facts() -> None:
    """`phase46.facts`, one block at a time (a block that fails leaves the others), on the records read here."""
    FX.clear()
    FX.update(size={}, poly={}, b399={}, ngrid={}, rank={}, survs={}, tune={}, checks={})
    keep = (P.records, P.p44_index, P.out_dir)
    P.p44_index = lambda trial: OLD  # noqa: E731
    P.out_dir = lambda trial: OD  # noqa: E731
    try:
        for kind in P.FILE:
            P.records = lambda od, k, kind=kind: REC[k] if k == kind else []  # noqa: E731
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    fx = P.facts(False)
            except Exception as e:  # noqa: BLE001
                NOTES.append(f"phase46.facts failed on the block {kind} ({type(e).__name__}: {e}): its tables have no record")
                continue
            FX[kind] = fx[kind]
            for k, v in fx["checks"].items():
                if k.startswith(kind):
                    FX["checks"][k] = v
    finally:
        P.records, P.p44_index, P.out_dir = keep


def expected() -> Counter:
    """The replications of every cell of the design (`phase46.units`); TUNE without its n."""
    try:
        return Counter(cell_key(u) for u in P.units())
    except Exception as e:  # noqa: BLE001
        NOTES.append(f"phase46.units failed ({type(e).__name__}: {e}): the design is not compared")
        return Counter()


def cell_key(r: dict) -> tuple:
    return (r["kind"], r["truth"], 0 if r["kind"] == "tune" else r["n"], r["variant"])


def count_lines() -> tuple[list[str], bool]:
    e = expected()
    have = Counter(cell_key(r) for rs in REC.values() for r in rs)
    L, full = [], bool(e)
    for k in list(e) + sorted(k for k in have if k not in e):
        want = e.get(k)
        full = full and (want is None or have[k] >= want)
        L.append(f"{k[0]} {k[1]}" + (f" n={k[2]}" if k[2] else "") + f" {k[3]}: {have[k]}" + (" (not a cell of the design)" if want is None else f" of {want}"))
    return L, full


# ---------------------------------------------------------------------------------------------------------- statistics
def fin(x) -> bool:
    return x is not None and bool(np.isfinite(x))


def length(ci: dict | None, j: int = J_EL):
    if not ci or not ci.get("lo") or ci["lo"][j] is None or ci["hi"][j] is None:
        return None
    return float(ci["hi"][j] - ci["lo"][j])


def cover(pairs: list) -> dict:
    """Pairs (interval, truth): the coverage as `phase46.rate` and the median length of the intervals that exist."""
    h = [x for x in (P.hit(ci, tf) for ci, tf in pairs) if x is not None]
    ln = [x for x in (length(ci) for ci, tf in pairs) if x is not None]
    return P.rate(h) | dict(len=float(np.median(ln)) if ln else None)


def side(d: dict | None):
    if not d or d.get("ratio") is None:
        return None
    return -1 if d["hi"] < 1 else (1 if d["lo"] > 1 else 0)


def tally(ds: list) -> tuple[int, int, int, int]:
    s = [side(d) for d in ds]
    s = [x for x in s if x is not None]
    return s.count(-1), s.count(0), s.count(1), len(s)


def closer(x: list, y: list) -> tuple[int, int, int]:
    """Samples in which the first is closer to the truth, the two are equal (1e-9), the second is closer."""
    pair = [(a, b) for a, b in zip(x, y) if fin(a) and fin(b)]
    w = sum(a < b - 1e-9 for a, b in pair)
    l_ = sum(a > b + 1e-9 for a, b in pair)
    return w, len(pair) - w - l_, l_


def med(v: list):
    v = [x for x in v if fin(x)]
    return float(np.median(v)) if v else None


def old_of(r: dict, kind: str = "mc"):
    return OLD.get((kind, r["truth"], r["n"], r["variant"], r["r"]))


def paired(kind: str) -> list[tuple]:
    """(record, the Phase 44 record of the same sample) for the records that have one."""
    out = [(r, old_of(r, "survey" if kind == "survs" else "mc")) for r in REC.get(kind, [])]
    return [(r, o) for r, o in out if o]


def ci_at(r: dict, where: str, k: str, mm: str):
    A = r.get(where, {})
    return (A.get("ci", {}) if int(mm) == r.get("reps") else A.get("nest", {}).get(mm, {})).get(k)


def truths(ts) -> list[str]:
    """The truths in the order of the design, then any other."""
    try:
        order = list(P.truths15())
    except Exception:  # noqa: BLE001
        order = []
    ts = set(ts)
    return [t for t in order if t in ts] + sorted(t for t in ts if t not in order)


# ---------------------------------------------------------------------------------------------------------- formatting
def tname(t: str) -> str:
    if t in TNAME:
        return TNAME[t]
    if t.startswith("srx_"):
        return "Searched on " + SHARES.get(t[4:], t[4:].replace("_", " "))
    return t.replace("_", "\\_")


def nfmt(n) -> str:
    return f"{int(n):,}".replace(",", "{,}")


def rt(d: dict | None) -> str:
    """A rate in percent with its 95% Wilson interval."""
    return "--" if not d or not d.get("n") else f"{d['rate']:.1f} [{max(d['lo'], 0):.1f}, {min(d['hi'], 100):.1f}]"


def rr(d: dict | None) -> str:
    return "--" if not d or d.get("ratio") is None else f"{d['ratio']:.2f} [{d['lo']:.2f}, {d['hi']:.2f}]"


def num(x, d: int = 3) -> str:
    return "--" if not fin(x) else f"{x:.{d}f}".replace("-", "$-$")


def cl(c: dict | None) -> list[str]:
    """Coverage and median length, two cells."""
    return [rt(c), num(c.get("len")) if c else "--"]


def reps(ns) -> str:
    s = sorted({int(x) for x in ns if x})
    return "none" if not s else (nfmt(s[0]) if len(s) == 1 else f"{nfmt(s[0])} to {nfmt(s[-1])}")


def untex(s: str) -> str:
    s = re.sub(r"\\shortstack\{([^{}]*)\}", lambda m: m.group(1).replace("\\\\", " "), s)
    s = re.sub(r"\\(?:emph|textit|textbf)\{([^{}]*)\}", r"\1", s)
    s = re.sub(r"\\multicolumn\{\d+\}\{[^{}]*\}\{([^{}]*)\}", r"\1", s)
    return s.replace("{,}", ",").replace("$-$", "-").replace("\\%", "%").replace("\\_", "_").replace("$", "").replace("~", " ").replace("\\,", " ").replace("|", "/")


def table(name: str, src: str, caption: str, label: str, cols: list[str], rows: list, nl: int = 1, fit: bool = True, spec: str | None = None) -> None:
    """One table: TeX for the paper and the same cells in Markdown for the facts. A row is a list of cells or "\\addlinespace"."""
    body = [r for r in rows if r != "\\addlinespace"]
    spec = spec or ("@{}" + "l" * nl + "c" * (len(cols) - nl) + "@{}")
    lines = [r if isinstance(r, str) else " & ".join(r) + " \\\\" for r in rows] if body else [f"\\multicolumn{{{len(cols)}}}{{c}}{{no records}} \\\\"]
    while lines and lines[-1] == "\\addlinespace":
        lines.pop()
    L = [SRC + REL + src, "\\begin{table}[tbp]", "\\centering\\footnotesize", f"\\caption{{{caption}}}", f"\\label{{{label}}}"]
    L.append(("\\setlength{\\tabcolsep}{3pt}\\resizebox{\\textwidth}{!}{" if fit else "") + f"\\begin{{tabular}}{{{spec}}}")
    L += ["\\toprule", " & ".join(cols) + " \\\\", "\\midrule", *lines, "\\bottomrule", "\\end{tabular}" + ("}" if fit else ""), "\\end{table}"]
    M = [f"### {name} ({label})", "", untex(caption), "", "| " + " | ".join(untex(c) for c in cols) + " |", "|" + "---|" * len(cols)]
    M += ["| " + " | ".join(untex(c) for c in r) + " |" for r in body] or ["| no records |"]
    TABLES.append((name, "\n".join(L) + "\n", "\n".join(M) + "\n"))


# ---------------------------------------------------------------------------------------------------------------- SIZE
def size_cells() -> list[tuple]:
    out = []
    for k in FX["size"]:
        t, n, e = k.split("|")
        out.append((t, int(n), e))
    return sorted(out, key=lambda c: (P.SIZE_TRUTHS.index(c[0]) if c[0] in P.SIZE_TRUTHS else 9, c[1], ERR_ORDER.index(c[2]) if c[2] in ERR_ORDER else 9))


def form_name(t: str, f: str) -> str:
    return ("Additive" if f == "addlog" else "Translog") + (" (false)" if (t, f) == ("translog", "addlog") else "")


ERR_TXT = ("Errors: exact, the control function linear in the first-stage residual and the first stage linear in the instruments, so that everything the fitted model assumes "
           "holds; linear, the same with the first stage of the survey; independent, the error drawn independently of the first-stage residual with the control function "
           "of the design; pairs, the first-stage residual and the error drawn jointly from the residuals of the survey, where the error is orthogonal to the four control "
           "columns and to nothing else. ")


def tab_size() -> None:
    rows, last = [], None
    for t, n, e in size_cells():
        c = FX["size"][f"{t}|{n}|{e}"]
        if last is not None and last != (t, n):
            rows.append("\\addlinespace")
        last = (t, n)
        for f in P.FORMS:
            d = {r: c["rules"].get(r, {}).get("forms", {}).get(f) for r in P.RULES}
            g = d["gc"] or {}
            rows.append([tname(t), nfmt(n), ERRS.get(e, e), form_name(t, f), rt(g.get("lf")), rt(g.get("J")), rt(g.get("either")), rt(g.get("lfv")),
                         *[rt((d[r] or {}).get("lf")) for r in ("gh", "hc", "hh")]])
    cap = ("Rejection at the 5\\% level of forms that are true, and of one that is false, by error design and sample size: percent of samples with 95\\% Wilson intervals. "
           "Under the additive truth the additive form and the translog are both true; under the translog the additive form is false (power). " + ERR_TXT +
           "Lack of fit, $J$, either, residual check: the rule of the paper for the number of instruments and the tuning of the spline. The last three columns repeat the "
           "lack-of-fit test with the tuning held at its modal value at 2{,}000 households, with the number of instruments held at its value for 2{,}000, and with both held. "
           f"Samples a cell: {reps(c['n'] for c in FX['size'].values())}.")
    table("p46_size", "size.jsonl", cap, "tab:p46-size", ["Truth", "$n$", "Errors", "Form", "Lack of fit", "$J$", "Either", "\\shortstack{Residual\\\\check}",
          "\\shortstack{Tuning\\\\held}", "\\shortstack{Instruments\\\\held}", "\\shortstack{Both\\\\held}"], rows, nl=4)


def tab_size_var() -> None:
    rows, last = [], None
    for t, n, e in size_cells():
        c = FX["size"][f"{t}|{n}|{e}"]
        if last is not None and last != (t, n):
            rows.append("\\addlinespace")
        last = (t, n)
        for f in P.FORMS:
            g = c["rules"].get("gc", {}).get("forms", {}).get(f) or {}
            rows.append([tname(t), nfmt(n), ERRS.get(e, e), form_name(t, f), rt(g.get("lf")), rt(g.get("lf_c")), rt(g.get("lf_t6")), rt(g.get("lf_nom")), num(g.get("df"), 1),
                         rt(g.get("rank_short")), rt(g.get("lf_chi_sub")), rt(g.get("lf_mult")), rt(g.get("J_chi_sub")), rt(g.get("J_mult"))])
    mu = [g["lf_mult"]["n"] for c in FX["size"].values() for g in c["rules"].get("gc", {}).get("forms", {}).values() if g.get("lf_mult")]
    cap = ("Variants of the lack-of-fit statistic and a multiplier bootstrap of the two tests, rule of the paper: rejection at the 5\\% level, percent of samples with 95\\% "
           "Wilson intervals. As used: the variance uncentred, the rank with a tolerance of $10^{-10}$ of the largest eigenvalue, the degrees of freedom equal to that rank. "
           "Centred: the variance centred. Looser rank: a tolerance of $10^{-6}$. Nominal: the number of columns as degrees of freedom. Mean df: the mean rank. Rank short: "
           "samples in which the rank is below the number of columns. The last four columns are the first samples of each cell, in which a multiplier bootstrap $p$-value "
           "(499 Gaussian multipliers on the centred rows of the statistic, the variance recomputed in every draw, the first stage and the form held) is set beside the "
           f"chi-squared $p$-value of the same samples. Samples a cell: {reps(c['n'] for c in FX['size'].values())}; with the multiplier bootstrap: {reps(mu)}.")
    table("p46_size_var", "size.jsonl", cap, "tab:p46-size-var", ["Truth", "$n$", "Errors", "Form", "As used", "Centred", "\\shortstack{Looser\\\\rank}", "Nominal",
          "\\shortstack{Mean\\\\df}", "\\shortstack{Rank\\\\short}", "\\shortstack{Lack of fit,\\\\chi-squared}", "\\shortstack{Lack of fit,\\\\multiplier}",
          "\\shortstack{$J$,\\\\chi-squared}", "\\shortstack{$J$,\\\\multiplier}"], rows, nl=4)


def tab_size_spline() -> None:
    rows = []
    for t, n, e in size_cells():
        c = FX["size"][f"{t}|{n}|{e}"]
        K = {r: "/".join(map(str, c["rules"].get(r, {}).get("K", []))) or "--" for r in ("gc", "hh")}
        tun = "; ".join(f"{k.replace(' ', '')} {v}" for k, v in (c.get("tunings") or {}).items()) or "--"
        rows.append([tname(t), nfmt(n), ERRS.get(e, e), rt(c.get("check")), rt(c.get("lfv_cf")), K["gc"], K["hh"], tun])
    cap = ("The first-step spline in the samples of Table~\\ref{tab:p46-size}: rejection at the 5\\% level of its overidentification check and of the residual check applied to "
           "it (percent, 95\\% Wilson intervals), the number of instrument functions under the rule of the paper and held, and the tunings of the spline chosen by "
           "cross-validation with the number of samples that chose each (columns per regressor, order of the products; the four most frequent).")
    table("p46_size_spline", "size.jsonl", cap, "tab:p46-size-spline", ["Truth", "$n$", "Errors", "Check of the spline", "\\shortstack{Residual check\\\\of the spline}",
          "\\shortstack{Instruments,\\\\rule}", "\\shortstack{Instruments,\\\\held}", "Tunings chosen"], rows, nl=3)


# ---------------------------------------------------------------------------------------------------------------- POLY
def poly_cells(n: int) -> list[str]:
    return truths(k.split("|")[0] for k in FX["poly"] if not k.startswith("cover") and k.endswith(f"|{n}"))


def poly_ns() -> list[int]:
    return sorted({int(k.split("|")[1]) for k in FX["poly"] if not k.startswith("cover")})


ARMTXT = {"s": "with the three searches among its candidates", "ns": "without the searches (the procedure as defined)"}


def tab_poly(arm: str) -> None:
    rows, used = [], []
    for n in poly_ns():
        if rows:
            rows.append("\\addlinespace")
        cs = [FX["poly"][f"{t}|{n}"] for t in poly_cells(n)]
        for t, c in zip(poly_cells(n), cs):
            used.append(c["n"])
            rows.append([tname(t), nfmt(n), *[rr(c["ratio"].get(f"{arm}/{k}")) for k in RIV]])
        if len(cs) > 1:
            tl = [tally([c["ratio"].get(f"{arm}/{k}") for c in cs]) for k in RIV]
            rows.append([f"Below / tied / above, {len(cs)} truths", nfmt(n), *[f"{b} / {t_} / {a}" for b, t_, a, m in tl]])
    cap = (f"The procedure {ARMTXT[arm]} against polynomial rivals with a maximal degree of five, on the samples of the main study: ratio of median function errors, the "
           "procedure over the rival, with a 95\\% percentile interval over resamples of the paired samples. The polynomial is in the two logs with all products; its degree "
           "is chosen by AIC, by BIC or by five-fold cross-validation among one to five, or the five degrees are averaged with Mallows weights; the post-lasso takes powers "
           "up to five of each log. The last three columns are the rivals of the main study on the same samples, with a cap of three (power four for the post-lasso). "
           f"Below / tied / above: truths in which the interval lies below one, contains one, lies above one. Paired samples a cell: {reps(used)}.")
    table(f"p46_poly_{arm}", "poly.jsonl and the records of the main study", cap, f"tab:p46-poly-{arm}", ["Truth", "$n$", *[HEAD[k] for k in RIV]], rows, nl=2)


def tab_poly_wtl() -> None:
    rows, used = [], []
    P_ = paired("poly")
    for n in poly_ns():
        if rows:
            rows.append("\\addlinespace")
        tot = {}
        for t in poly_cells(n):
            rs = [(r, o) for r, o in P_ if r["truth"] == t and r["n"] == n]
            used.append(len(rs))
            row = [tname(t), nfmt(n)]
            for a in ("ns", "s"):
                for k in ("aic5", "mma5", "lasso5"):
                    w = closer([P.err(o.get(a, {}).get("E")) for r, o in rs], [P.err(r["riv"]["est"].get(k, {}).get("E")) for r, o in rs])
                    tot[a, k] = tuple(x + y for x, y in zip(tot.get((a, k), (0, 0, 0)), w))
                    row.append(f"{w[0]} / {w[1]} / {w[2]}")
            rows.append(row)
        if tot:
            rows.append(["All truths", nfmt(n), *[f"{tot[a, k][0]} / {tot[a, k][1]} / {tot[a, k][2]}" for a in ("ns", "s") for k in ("aic5", "mma5", "lasso5")]])
    cap = ("Samples in which the procedure is closer to the truth than a rival with cap five, the two are equal, and the rival is closer (function error; the samples of the "
           f"main study). Without, with: the searches among the candidates. Paired samples a cell: {reps(used)}.")
    table("p46_poly_wtl", "poly.jsonl and the records of the main study", cap, "tab:p46-poly-wtl", ["Truth", "$n$", *[f"\\shortstack{{{w},\\\\{h}}}" for w in ("Without", "With")
          for h in ("AIC cap 5", "Mallows cap 5", "post-lasso to five")]], rows, nl=2)


def poly_cover(n: int, g: str) -> dict:
    rs = [(r, o) for r, o in paired("poly") if r["n"] == n and (g == "all" or P.group_of(r["truth"]) == g)]
    out = {a: cover([(o.get(a, {}).get("ci"), o["truth_f"]) for r, o in rs]) for a in ("s", "ns")}
    out |= {k: cover([(r["riv"].get("ci", {}).get(k), r["truth_f"]) for r, o in rs]) for k in RIV}
    out["cf"] = cover([(o.get("cf", {}).get("ci"), o["truth_f"]) for r, o in rs])
    return out | dict(n=len(rs))


def tab_poly_cover() -> None:
    blocks = [(2000, "earlier"), (2000, "new"), (2000, "all")] + [(n, "all") for n in poly_ns() if n != 2000]
    C = [poly_cover(n, g) for n, g in blocks]
    rows = [[METHOD[k], *[x for c in C for x in cl(c[k])]] for k in ("s", "ns", *RIV, "cf")] if any(c["n"] for c in C) else []
    name = {"earlier": "Listed and library truths", "new": "Truths off the additive form", "all": "All truths"}
    heads = [f"\\shortstack{{{name[g]},\\\\$n = {nfmt(n)}$}}" for n, g in blocks]
    cap = ("Coverage of the nominal 95\\% intervals for the expenditure elasticity at the median household (percent of samples, 95\\% Wilson interval) and their median "
           "length, on the samples of the main study: the interval of the procedure with and without the searches, the polynomial and post-lasso rivals with cap five and "
           "with cap three, and the first-step spline. Every interval is a percentile interval from 99 resamples with the choice of the degree, the weights or the terms "
           f"repeated in each. Samples: {', '.join(nfmt(c['n']) for c in C)}.")
    table("p46_poly_cover", "poly.jsonl and the records of the main study", cap, "tab:p46-poly-cover", ["Interval", *[x for h in heads for x in (h, "Length")]], rows)


def tab_poly_degree() -> None:
    rows, used = [], []
    for n in sorted({r["n"] for r in REC.get("poly", [])}):
        if rows:
            rows.append("\\addlinespace")
        for t in truths(r["truth"] for r in REC["poly"] if r["n"] == n):
            rs = [r for r in REC["poly"] if r["truth"] == t and r["n"] == n]
            used.append(len(rs))
            x = [r["riv"]["x"] for r in rs]
            dist = lambda k: " / ".join(str(sum(v.get(k) == d for v in x)) for d in range(1, P.CAP + 1))  # noqa: E731
            rows.append([tname(t), nfmt(n), dist("aic"), dist("bic"), dist("cv"), " / ".join(str(sum(v.get("aic3") == d for v in x)) for d in (1, 2, 3)),
                         num(np.mean([v["lasso5"] for v in x if v.get("lasso5") is not None] or [NAN]), 1), num(np.mean([v["lasso"] for v in x if v.get("lasso") is not None] or [NAN]), 1)])
    cap = ("The degree chosen for the polynomial with a maximal degree of five, by criterion: samples choosing degree one / two / three / four / five; beside it the degree "
           "chosen by AIC with a cap of three (one / two / three) and the mean number of terms kept by the post-lasso with powers up to five and up to four. "
           f"Samples a cell: {reps(used)}.")
    table("p46_poly_degree", "poly.jsonl", cap, "tab:p46-poly-degree", ["Truth", "$n$", "AIC", "BIC", "Cross-validation", "AIC, cap 3", "\\shortstack{Post-lasso\\\\to five}",
          "\\shortstack{Post-lasso\\\\to four}"], rows, nl=2)


# ---------------------------------------------------------------------------------------------------------------- B399
B_ROWS = (("arm", "B5_u2", "I"), ("arm", "Br5_u2", "Br5_u2"), ("arm", "cf_held", "cf"), *[("riv", k, k) for k in RIV])


def b399_cover(rs: list, where: str, k: str, mm: str) -> dict:
    return cover([(ci_at(r, where, k, mm), r["truth_f"]) for r in rs])


def tab_b399() -> None:
    R = REC.get("b399", [])
    rows = []
    for g, gname in (("all", "All truths"), ("earlier", "Listed and library truths"), ("new", "Truths off the additive form")):
        rs = [r for r in R if g == "all" or P.group_of(r["truth"]) == g]
        if not rs:
            continue
        if rows:
            rows.append("\\addlinespace")
        rows.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\emph{{{gname}: {nfmt(len(rs))} samples}}}} \\\\")
        for where, k, name in B_ROWS:
            c = [b399_cover(rs, where, k, mm) for mm in NEST]
            rows.append([METHOD[name], *[rt(x) for x in c], *[num(x["len"]) for x in c]])
    cap = ("Coverage of the nominal 95\\% intervals for the expenditure elasticity at the median household by the number of resamples, without the searches: percent of samples "
           "(95\\% Wilson interval) and median length, from the first 99, the first 199 and all 399 resamples of the same samples (the first samples of every truth of the "
           "main study at 2{,}000 households). The percentile interval takes the 2nd and 98th of 99 (nominal 96\\%), the 5th and 195th of 199, the 10th and 390th of 399.")
    table("p46_b399", "b399.jsonl", cap, "tab:p46-b399", ["Interval", *[f"\\shortstack{{Coverage,\\\\{m}}}" for m in NEST], *[f"\\shortstack{{Length,\\\\{m}}}" for m in NEST]], rows)


def tab_b399_truth() -> None:
    R = REC.get("b399", [])
    rows = []
    for t in truths(r["truth"] for r in R):
        rs = [r for r in R if r["truth"] == t]
        c = {mm: b399_cover(rs, "arm", "B5_u2", mm) for mm in NEST}
        fell = [ci_at(r, "arm", "B5_u2", NEST[-1]) for r in rs]
        fell = [x["fell"] for x in fell if x and x.get("fell") is not None]
        a, l_ = b399_cover(rs, "riv", "aic5", NEST[-1]), b399_cover(rs, "riv", "lasso", NEST[-1])
        rows.append([tname(t), str(len(rs)), *[rt(c[mm]) for mm in NEST], num(c[NEST[0]]["len"]), num(c[NEST[-1]]["len"]), num(100 * np.mean(fell) if fell else NAN, 0),
                     rt(a), num(a["len"]), rt(l_), num(l_["len"])])
    cap = ("Coverage by truth and by the number of resamples, without the searches: the interval of the procedure with 99, 199 and 399 resamples (percent of samples, 95\\% "
           "Wilson interval), its median length with 99 and with 399, the mean percent of the 399 resamples in which no form passes and the spline is used, and the "
           "intervals of the AIC polynomial with cap five and of the post-lasso with 399 resamples. Samples a truth in the second column.")
    table("p46_b399_truth", "b399.jsonl", cap, "tab:p46-b399-truth", ["Truth", "Samples", *[f"\\shortstack{{Procedure,\\\\{m}}}" for m in NEST], "\\shortstack{Length,\\\\99}",
          "\\shortstack{Length,\\\\399}", "\\shortstack{Spline in\\\\resamples}", "\\shortstack{AIC cap 5,\\\\399}", "Length", "\\shortstack{Post-lasso,\\\\399}", "Length"], rows)


# --------------------------------------------------------------------------------------------------------------- NGRID
def ratio_2000(t: str, k: str, n: int = 2000) -> dict | None:
    """The procedure without the searches over a rival on the samples of the main study (paired)."""
    c = FX["poly"].get(f"{t}|{n}")
    if k != "cf":
        return None if not c else c["ratio"].get(f"ns/{k}")
    rs = [(r, o) for r, o in paired("poly") if r["truth"] == t and r["n"] == n]
    return P.ratio([P.err(o.get("ns", {}).get("E")) for r, o in rs], [P.err(o.get("cf", {}).get("E")) for r, o in rs]) if rs else None


def ngrid_ratio(t: str, n: int, k: str) -> dict | None:
    return FX["ngrid"].get(str(n), {}).get("truths", {}).get(t, {}).get("ratio", {}).get(k)


def ngrid_truths() -> list[str]:
    ts = {t for g in FX["ngrid"].values() for t in g["truths"]} | {k.split("|")[0] for k in FX["poly"] if not k.startswith("cover")}
    return truths(ts)


NG_COLS = (("2000", "\\shortstack{$n = 2{,}000$,\\\\main study}"), ("4000", "\\shortstack{$n = 4{,}000$,\\\\new samples}"), ("8000", "\\shortstack{$n = 8{,}000$,\\\\new samples}"),
           ("8000m", "\\shortstack{$n = 8{,}000$,\\\\main study}"))


def ngrid_row(t: str, k: str) -> dict:
    return {"2000": ratio_2000(t, k), "4000": ngrid_ratio(t, 4000, k), "8000": ngrid_ratio(t, 8000, k), "8000m": ratio_2000(t, k, 8000)}


def tab_ngrid(k: str) -> None:
    rows, col = [], {c: [] for c, h in NG_COLS}
    for t in ngrid_truths():
        d = ngrid_row(t, k)
        for c in col:
            col[c].append(d[c])
        rows.append([tname(t), *[rr(d[c]) for c, h in NG_COLS]])
    if rows:
        rows.append("\\addlinespace")
        rows.append(["Below / tied / above", *["{} / {} / {}".format(*tally(col[c])[:3]) if tally(col[c])[3] else "--" for c, h in NG_COLS]])
        le = lambda ds: [d for d in ds if d and d.get("ratio") is not None]  # noqa: E731
        rows.append(["Ratio at most one", *[f"{sum(d['ratio'] <= 1 for d in le(col[c]))} of {len(le(col[c]))}" if le(col[c]) else "--" for c, h in NG_COLS]])
    ns = {n: [d["n"] for d in FX["ngrid"].get(n, {}).get("truths", {}).values()] for n in ("4000", "8000")}
    cap = (f"The procedure without the searches against the {RIVTXT[k]} by sample size: ratio of median function errors, the procedure over the "
           "rival, with a 95\\% percentile interval over resamples of the paired samples. Main study: its samples, on which the rival was computed afterwards; new samples: "
           "drawn for this comparison with seeds of their own (8{,}000 households only under the truths that the main study did not run at that size). Below / tied / "
           "above: truths in which the interval lies below one, contains one, lies above one; ratio at most one: truths in which the point ratio is at most one. "
           f"Samples a truth: {reps(FX['poly'][c]['n'] for c in FX['poly'] if c.endswith('|2000') and not c.startswith('cover'))} at 2{{,}}000 and "
           f"{reps(FX['poly'][c]['n'] for c in FX['poly'] if c.endswith('|8000') and not c.startswith('cover'))} at 8{{,}}000 in the main study, {reps(ns['4000'])} and {reps(ns['8000'])} new.")
    table(f"p46_ngrid_{k}", "ngrid.jsonl, poly.jsonl and the records of the main study", cap, f"tab:p46-ngrid-{k.replace('_', '-')}", ["Truth", *[h for c, h in NG_COLS]], rows)


def ngrid_cover(n: int) -> dict:
    rs = [r for r in REC.get("ngrid", []) if r["n"] == n]
    out = {"ns": cover([(r["arm"]["ci"].get("B5_u2"), r["truth_f"]) for r in rs]), "cf": cover([(r["arm"]["ci"].get("cf_held"), r["truth_f"]) for r in rs])}
    return out | {k: cover([(r["riv"]["ci"].get(k), r["truth_f"]) for r in rs]) for k in RIV} | dict(n=len(rs))


def tab_ngrid_cover() -> None:
    C = {"2000": poly_cover(2000, "all"), "4000": ngrid_cover(4000), "8000": ngrid_cover(8000), "8000m": poly_cover(8000, "all")}
    rows = [[METHOD[k], *[x for c, h in NG_COLS for x in cl(C[c][k])]] for k in ("ns", "cf", *RIV)] if any(c["n"] for c in C.values()) else []
    cap = ("Coverage of the nominal 95\\% intervals for the expenditure elasticity at the median household by sample size, without the searches, all truths of a column "
           "pooled: percent of samples (95\\% Wilson interval) and median length; 99 resamples. Main study: its samples; new samples: drawn for this comparison (at 8{,}000 "
           f"the two columns hold different truths). Samples: {', '.join(nfmt(C[c]['n']) for c, h in NG_COLS)}.")
    table("p46_ngrid_cover", "ngrid.jsonl, poly.jsonl and the records of the main study", cap, "tab:p46-ngrid-cover", ["Interval", *[x for c, h in NG_COLS for x in (h, "Length")]], rows)


def tab_ngrid_truth() -> None:
    rows, used = [], []
    for n in sorted({r["n"] for r in REC.get("ngrid", [])}):
        if rows:
            rows.append("\\addlinespace")
        for t in truths(r["truth"] for r in REC["ngrid"] if r["n"] == n):
            rs = [r for r in REC["ngrid"] if r["n"] == n and r["truth"] == t]
            used.append(len(rs))
            d = FX["ngrid"][str(n)]["truths"].get(t, {})
            I, a = cover([(r["arm"]["ci"].get("B5_u2"), r["truth_f"]) for r in rs]), cover([(r["riv"]["ci"].get("aic5"), r["truth_f"]) for r in rs])
            sp = P.rate([r["arm"]["est"]["G5_u2"].get("k", 0) == 0 for r in rs])
            w = closer([P.err(r["arm"]["est"]["G5_u2"]["E"]) for r in rs], [P.err(r["riv"]["est"]["aic5"]["E"]) for r in rs])
            rows.append([tname(t), nfmt(n), num(d.get("med")), num(med([P.err(r["riv"]["est"]["aic5"]["E"]) for r in rs])), f"{w[0]} / {w[1]} / {w[2]}", num(sp["rate"], 0) if sp["n"] else "--",
                         *cl(I), *cl(a), *[rr(d.get("variants", {}).get(v)) for v in ("until5", "templ")]])
    cap = ("The new samples by truth, without the searches: median function error of the procedure and of the AIC polynomial with cap five; samples in which the procedure "
           "is closer, equal, farther; percent of samples in which no form passes and the spline is reported; coverage (percent, 95\\% Wilson interval) and median length "
           "of the two intervals; and the ratio of the median error of two variants of the rule that picks the forms to test to that of the procedure (Table~\\ref{tab:p46-rank}). "
           f"Samples a cell: {reps(used)}.")
    table("p46_ngrid_truth", "ngrid.jsonl", cap, "tab:p46-ngrid-truth", ["Truth", "$n$", "\\shortstack{Error,\\\\procedure}", "\\shortstack{Error,\\\\AIC cap 5}",
          "\\shortstack{Closer / equal\\\\/ farther}", "\\shortstack{Spline\\\\reported}", "\\shortstack{Coverage,\\\\procedure}", "Length", "\\shortstack{Coverage,\\\\AIC cap 5}", "Length",
          "\\shortstack{Until five\\\\pass}", "\\shortstack{Every\\\\template}"], rows, nl=2)


# ---------------------------------------------------------------------------------------------------------------- RANK
def tab_rank() -> None:
    rows, used = [], []
    R = REC.get("rank", [])
    cells = sorted({(r["n"], r["truth"]) for r in R}, key=lambda c: (c[0], truths([c[1]]), c[1]))
    order = {t: i for i, t in enumerate(truths(c[1] for c in cells))}
    for n, t in sorted(cells, key=lambda c: (c[0], order[c[1]])):
        c = FX["rank"].get(f"{t}|{n}")
        if not c:
            continue
        if rows:
            rows.append("\\addlinespace")
        rs = [r for r in R if r["truth"] == t and r["n"] == n]
        used.append(len(rs))
        for v in ("D", *P.VARIANTS):
            k = [r["rank"][v].get("k") for r in rs if r["rank"][v].get("k") is not None]
            tm = [r["rank"][v].get("templ") for r in rs if r["rank"][v].get("templ") is not None]
            rows.append([tname(t) if v == "D" else "", nfmt(n) if v == "D" else "", VARIANT[v], num(c[v]["med"]), "1" if v == "D" else rr(c[v]["to_D"]), rr(c[v]["to_aic3"]), rr(c[v]["to_aic5"]),
                         rt(c[v]["spline"]), num(np.mean(k) if k else NAN, 1), num(np.mean(tm) if tm else NAN, 1)])
    same = [FX["rank"][k]["same_D"] for k in FX["rank"]]
    cap = ("Variants of the rule that picks the forms to test, points only, without the searches, on samples of the main study: median function error; its ratio to that of "
           "the rule of the paper, of the AIC polynomial with cap three and with cap five (95\\% percentile intervals over resamples of the paired samples); percent of "
           "samples in which no form passes and the spline is reported; mean number of forms averaged and of templates among them. The rule of the paper tests the five "
           "first distinct forms by BIC. Variants: forms tested in BIC order until five pass (at most 20 tested); the five first and every template; the five first by AIC; "
           "until five pass and every template. Each averages the forms that pass with BIC weights and reports the spline if none passes. "
           f"Samples a cell: {reps(used)}" + (f"; the rule of the paper recomputed here equals the committed estimate in {sum(int(round(s['rate'] * s['n'] / 100)) for s in same if s['n'])} of {sum(s['n'] for s in same)} samples." if same else "."))
    table("p46_rank", "rank.jsonl and the records of the main study", cap, "tab:p46-rank", ["Truth", "$n$", "Rule", "\\shortstack{Median\\\\error}", "\\shortstack{Over the\\\\rule}",
          "\\shortstack{Over AIC,\\\\cap 3}", "\\shortstack{Over AIC,\\\\cap 5}", "\\shortstack{Spline\\\\reported}", "\\shortstack{Forms\\\\averaged}", "\\shortstack{Templates\\\\among them}"], rows, nl=3)


# --------------------------------------------------------------------------------------------------------------- SURVS
def tab_survs() -> None:
    rows, used = [], []
    P_ = paired("survs")
    for key_, c in FX["survs"].items():
        v, n = key_.split("|")
        rs = [(r, o) for r, o in P_ if r["variant"] == v and r["n"] == int(n)]
        used.append(c["n"])
        for b, d in c["bench"].items():
            cs = cover([(r["arm"]["ci"].get("B5_u2"), r["truth_by"][b]) for r, o in rs])
            cn = cover([(o["ns"]["ci"], o["truth_by"][b]) for r, o in rs])
            w = closer([P.err(r["arm"]["est"]["G5_u2"]["E"], b) for r, o in rs], [P.err(o["ns"]["E"], b) for r, o in rs])
            rows.append([BENCH.get(b, b), nfmt(n), rr(d["s_to_aic"]), rr(d["ns_to_aic"]), rr(d["s_to_ns"]), f"{w[0]} / {w[1]} / {w[2]}", *cl(cs), *cl(cn)])
    cap = ("The survey as it is, samples of households, with the three searches among the candidates, against four benchmarks for the truth: ratio of median function errors "
           "of the procedure with the searches and without them to the AIC polynomial with cap three, and of the two to each other (95\\% percentile intervals over resamples "
           "of the paired samples); samples in which the procedure with the searches is closer than without, equal, farther; coverage (percent, 95\\% Wilson interval) and "
           f"median length of the two intervals for the elasticity at the median household. Paired samples: {reps(used)}.")
    table("p46_survs", "survs.jsonl and the records of the main study", cap, "tab:p46-survs", ["Benchmark", "$n$", "\\shortstack{With searches\\\\over AIC}", "\\shortstack{Without\\\\over AIC}",
          "\\shortstack{With over\\\\without}", "\\shortstack{Closer / equal\\\\/ farther}", "\\shortstack{Coverage,\\\\with}", "Length", "\\shortstack{Coverage,\\\\without}", "Length"], rows, nl=2)


def tab_survs_rank() -> None:
    rows, used = [], []
    R = REC.get("survs", [])
    for v, n in sorted({(r["variant"], r["n"]) for r in R}):
        rs = [r for r in R if r["variant"] == v and r["n"] == n]
        used.append(len(rs))
        for vv in P.VARIANTS:
            rows.append([VARIANT[vv], nfmt(n), *[rr(P.ratio([P.err(r["rank"][vv]["E"], b) for r in rs], [P.err(r["rank"]["D"]["E"], b) for r in rs])) for b in P44.BENCH],
                         rt(P.rate([r["rank"][vv].get("k") == 0 for r in rs]))])
        rows.append([VARIANT["D"], nfmt(n), *["1"] * len(P44.BENCH), rt(P.rate([r["rank"]["D"].get("k") == 0 for r in rs]))])
    cap = ("The variants of Table~\\ref{tab:p46-rank} on the samples of Table~\\ref{tab:p46-survs}, with the three searches among the candidates, points only: ratio of the median "
           "function error of each variant to that of the rule of the paper, by benchmark for the truth (95\\% percentile intervals over resamples of the paired samples), and "
           f"percent of samples in which no form passes and the spline is reported. Samples: {reps(used)}.")
    table("p46_survs_rank", "survs.jsonl", cap, "tab:p46-survs-rank", ["Rule", "$n$", *[BENCH.get(b, b) for b in P44.BENCH], "\\shortstack{Spline\\\\reported}"], rows, nl=2)


# ---------------------------------------------------------------------------------------------------------------- TUNE
def tu(s) -> str:
    a, b = (s.split(",") if isinstance(s, str) else s)
    return f"({int(a)}, {int(b)})"


def tab_tune() -> None:
    p = FX["tune"].get("p45") or {}
    rows = [[tu(k), str(d["seeds"]), num(d["mean"]["cf"], 2), num(d["mean"]["G5_u2"], 2), num(d["mean"]["H_iv"], 2), num(d["diff"], 2), str(d["passed"])] for k, d in (p.get("at") or {}).items()]
    arms = "; ".join(f"{'with' if a == 's' else 'without'} the searches {tu(v)}" for a, v in (p.get("phase45") or {}).items())
    cap = ("The price-index application, pooled waves, by the tuning of the first-step spline (columns per regressor, order of the products): the number of fold draws of the "
           f"five-fold cross-validation, of {p.get('n_seeds', 0)}, that choose the tuning; the annual drift in percent a year (mean over the three quartiles) from the spline, from the procedure "
           "and from linear two-stage least squares; the difference, linear minus the procedure, on which the decision rule acts with a threshold of 0.25; and the number "
           "of forms that pass both tests. Points only, no resamples; candidates and tests as in the unit without the searches. "
           + (f"The fold draws of the two units of the application chose: {arms}. " if arms else "")
           + (f"Over the tunings chosen the difference ranges over {num(p.get('range'), 2)} points and its largest absolute value is {num(p.get('max_abs'), 2)}." if p.get("range") is not None else ""))
    table("p46_tune", "tune.jsonl", cap, "tab:p46-tune", ["Tuning", "\\shortstack{Fold draws\\\\choosing it}", "Spline", "Procedure", "\\shortstack{Linear\\\\2SLS}", "Difference", "\\shortstack{Forms\\\\passing}"], rows, fit=False)


def tab_tune_shares() -> None:
    S = {k[6:]: d for k, d in FX["tune"].items() if k.startswith("enigh:")}
    grid = sorted({g for d in S.values() for g in d["elasticity"]}, key=lambda s: tuple(map(int, s.split(","))))
    rows = [[tu(g), *[x for d in S.values() for x in (str(d["chosen"].get(g, 0)), num(d["elasticity"].get(g)))]] for g in grid]
    if rows:
        rows.append("\\addlinespace")
        rows.append(["Range over the tunings chosen", *[x for d in S.values() for x in ("", num(d["range"]))]])
    cap = ("Two budget shares of the survey, all households: the number of fold draws of the cross-validation that choose each tuning of the first-step spline (columns per "
           "regressor, order of the products) and the expenditure elasticity at the median household from the spline at that tuning.")
    table("p46_tune_shares", "tune.jsonl", cap, "tab:p46-tune-shares", ["Tuning", *[x for s in S for x in (f"\\shortstack{{Fold draws,\\\\{SHARES.get(s, s.replace('_', ' '))}}}", "Elasticity")]], rows, fit=False)


# --------------------------------------------------------------------------------------------------------- the scoring
def scored() -> dict:
    p, out = OD / "expectations.md", {}
    if p.exists():
        for line in p.read_text(encoding="utf-8").splitlines():
            m = re.match(r"\*\*([A-Z]\d+)\*\*: (MET|NOT MET|not scored \(no record\))\. ?(.*)", line)
            if m:
                out[m.group(1)] = (m.group(2), m.group(3))
    return out


def found_tex(s: str) -> str:
    """The detail of `expectations.md` in the words of the paper."""
    s = re.sub(r"\(the fold seeds of Phase 45's arms: (.*?)\); ", "", s)
    s = s.replace("Phase 44's ", "the main study's ").replace("Phase 45's ", "the application's ").replace("until5", "until five pass").replace("templ ", "every template ")
    s = s.replace("lf_t6", "looser rank").replace("lf_c", "centred").replace("lf_nom", "nominal df").replace("LFv", "residual check").replace("rule hh", "both held").replace("rule gh", "tuning held")
    s = s.replace("rule hc", "instruments held").replace(" D /", " the rule /").replace("I with", "the interval with").replace("of I ", "of the interval ").replace(": I ", ": the interval ").replace("of I:", "of the interval:").replace("ratio to D ", "ratio to the rule ").replace("(templ,", "(every template,")
    s = re.sub(r"(\w+)\|(\d+)\|(\w+)", lambda m: f"{m.group(1)}, {int(m.group(2)):,}, {m.group(3)}", s)
    s = re.sub(r"(\w+)\|(\d+)", lambda m: f"{m.group(1)}, {int(m.group(2)):,}", s)
    s = re.sub(r"(?<=\d),(?=\d{3}\b)", "{,}", s)
    return s.replace("%", "\\%").replace("_", "\\_").replace("|", ", ")


def tab_expect() -> None:
    S = scored()
    verdict = {"MET": "met", "NOT MET": "not met"}
    k, tot = sum(S.get(t, ("",))[0] == "MET" for t in EXPECTED), sum(S.get(t, ("",))[0] in verdict for t in EXPECTED)
    for name, label, tags, what in (("p46_expect", "tab:p46-expect", "SPB", "the size of the tests, the rivals with a cap of five and the number of resamples"),
                                    ("p46_expect_b", "tab:p46-expect-b", "NRVT", "the sample size, the rule that picks the forms, the survey with the searches and the tuning")):
        rows = [[t, EXPECTED[t], found_tex(S[t][1]) if t in S and S[t][1] else "--", verdict.get(S.get(t, ("",))[0], "--")] for t in EXPECTED if t[0] in tags]
        cap = (f"The expectations fixed in advance for the diagnostics, with the specification and before any sample of the design was drawn, and what was found: {what}"
               + (f". Of the {tot} expectations of this table and of Table~\\ref{{tab:p46-expect{'-b' if name == 'p46_expect' else ''}}}, {k} were met" if tot else "")
               + ". Rates are rejection rates at the 5\\% level; ratios are ratios of median function errors with 95\\% intervals; coverage is of the nominal 95\\% interval for the "
               "elasticity at the median household. The statements in full, what follows if each is not met, and the scoring are in the replication files."
               + ("" if tot else " \\emph{The expectations are not scored yet.}"))
        table(name, "expectations.md", cap, label, ["", "Expected", "Found", ""], rows, fit=False, spec="@{}lp{0.40\\textwidth}p{0.42\\textwidth}l@{}")


# -------------------------------------------------------------------------------------------------------------- figure
def figure_n() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5", "grid.linewidth": 0.6, "axes.axisbelow": True,
                         "legend.frameon": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.9), sharey=True)
    drawn = 0
    for ax, (k, title) in zip(axes, (("aic5", "Over the AIC polynomial, cap five"), ("lasso", "Over the post-lasso"))):
        for t in ngrid_truths():
            d = ngrid_row(t, k)
            pts = [(2000, d["2000"]), (4000, d["4000"]), (8000, d["8000"] if d["8000"] and d["8000"].get("ratio") is not None else d["8000m"])]
            pts = [(n, x["ratio"]) for n, x in pts if x and x.get("ratio") is not None and x["ratio"] > 0]
            if pts:
                drawn += 1
                old = P.group_of(t) == "earlier"
                ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", ms=3, lw=1.0, color="#257de0" if old else "#f47230", alpha=0.75)
        ax.axhline(1, color="#555555", lw=0.8)
        ax.set_xscale("log"), ax.set_yscale("log")
        ax.set_xticks([2000, 4000, 8000]), ax.set_xticklabels(["2,000", "4,000", "8,000"]), ax.minorticks_off()
        ax.set_xlabel("Households"), ax.set_title(title, fontsize=8)
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

    lo, hi = axes[0].get_ylim()
    ticks = [v for v in (0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4) if lo <= v <= hi] or [1]
    axes[0].yaxis.set_major_locator(FixedLocator(ticks)), axes[0].yaxis.set_minor_locator(NullLocator())
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axes[0].set_ylabel("Ratio of median errors")
    axes[0].plot([], [], color="#257de0", label="Listed and library truths"), axes[0].plot([], [], color="#f47230", label="Truths off the additive form")
    axes[0].legend(fontsize=7)
    if drawn:
        FIG.mkdir(parents=True, exist_ok=True)
        PNG.mkdir(parents=True, exist_ok=True)
        fig.savefig(FIG / "p46_ratio_n.pdf", bbox_inches="tight")
        fig.savefig(PNG / "p46_ratio_n.png", bbox_inches="tight", dpi=110)
        print("wrote", FIG / "p46_ratio_n.pdf")
    else:
        print("figure p46_ratio_n: no ratio to draw")
    plt.close(fig)


# --------------------------------------------------------------------------------------------------------- cross-check
def leaves(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from leaves(v, f"{path}/{k}")
    elif isinstance(x, (list, tuple)):
        for i, v in enumerate(x):
            yield from leaves(v, f"{path}/{i}")
    else:
        yield path, x


def same_leaf(a, b) -> bool:
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        return bool(np.isclose(a, b, rtol=1e-9, atol=1e-9, equal_nan=True))
    return a == b


def lines_of(p: Path) -> list[str]:
    return [s for s in p.read_text(encoding="utf-8").splitlines() if s.strip() and not s.startswith(("Written by", "From the records in"))]


def crosscheck() -> list[str]:
    L = []
    # the facts computed here against facts.json of the folder
    p = OD / "facts.json"
    if p.exists():
        a, b = dict(leaves(json.loads(json.dumps(FX)))), dict(leaves(json.loads(p.read_text(encoding="utf-8"))))
        diff = [k for k in sorted(set(a) | set(b)) if k not in a or k not in b or not same_leaf(a[k], b[k])]
        L.append(f"cross-check facts.json: {len(a)} numbers computed here, {len(b)} in the file, {len(diff)} differ" + (": " + "; ".join(diff[:6]) if diff else ""))
    else:
        L.append("cross-check facts.json: the file is missing")
    # report.md and expectations.md written again by the frozen functions, into a temporary folder
    tmp = Path(tempfile.mkdtemp(prefix="p46_check_"))
    keep, argv = (P.facts, P.out_dir), sys.argv
    try:
        P.facts = lambda trial: json.loads(json.dumps(FX))  # noqa: E731
        P.out_dir = lambda trial: tmp  # noqa: E731
        sys.argv = ["phase46_expect.py"]
        for name, make in (("report.md", lambda: P.report(False)), ("expectations.md", lambda: __import__("phase46_expect").main())):
            try:
                import contextlib
                import io

                with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    make()
            except Exception as e:  # noqa: BLE001
                L.append(f"cross-check {name}: could not be written again ({type(e).__name__}: {e})")
                continue
            if not (OD / name).exists():
                L.append(f"cross-check {name}: the file is missing in the folder")
                continue
            a, b = lines_of(tmp / name), lines_of(OD / name)
            diff = [(x, y) for x, y in zip(a, b) if x != y]
            L.append(f"cross-check {name}: {len(a)} lines written again, {len(b)} in the folder, {len(diff) + abs(len(a) - len(b))} differ" + (f"; the first: `{diff[0][0][:160]}` against `{diff[0][1][:160]}`" if diff else ""))
    finally:
        (P.facts, P.out_dir), sys.argv = keep, argv
        shutil.rmtree(tmp, ignore_errors=True)
    # the coverages computed here against those of phase46.facts
    bad = n = 0
    for g in ("earlier", "new", "all"):
        c, mine = FX["poly"].get(f"cover2000|{g}"), poly_cover(2000, g)
        for k in ("s", "ns", *RIV):
            if c:
                n += 1
                bad += not (c[k]["n"] == mine[k]["n"] and (not c[k]["n"] or abs(c[k]["rate"] - mine[k]["rate"]) < 1e-9))
        rs = [r for r in REC.get("b399", []) if g == "all" or P.group_of(r["truth"]) == g]
        for mm in NEST:
            for where, k, name in (("arm", "B5_u2", "I"), ("arm", "cf_held", "cf"), *[("riv", k, k) for k in RIV]):
                c = FX["b399"].get(g, {}).get(mm, {}).get(name)
                if c:
                    mine_ = b399_cover(rs, where, k, mm)
                    n += 1
                    bad += not (c["n"] == mine_["n"] and (not c["n"] or abs(c["rate"] - mine_["rate"]) < 1e-9))
    for nn in ("4000", "8000"):
        c = FX["ngrid"].get(nn, {}).get("cover")
        if c:
            mine = ngrid_cover(int(nn))
            for k, name in (("ns", "I"), ("cf", "cf"), *[(k, k) for k in RIV]):
                n += 1
                bad += not (c[name]["n"] == mine[k]["n"] and (not c[name]["n"] or abs(c[name]["rate"] - mine[k]["rate"]) < 1e-9))
    L.append(f"cross-check coverages (POLY at 2,000, B399, NGRID): {n} computed here and by phase46.facts, {bad} differ")
    for k, v in FX["checks"].items():
        L.append(f"check of the study, {k}: {P.show(v)} of {v['n']}")
    return L


# --------------------------------------------------------------------------------------------------------------- facts
def sentences() -> list[str]:
    """Counts that the text quotes and that no table states in one cell."""
    L = []
    for n in poly_ns():
        cs = [FX["poly"][f"{t}|{n}"] for t in poly_cells(n)]
        for a in ("s", "ns"):
            for k in RIV:
                b, t_, ab, m = tally([c["ratio"].get(f"{a}/{k}") for c in cs])
                who = [(t, side(FX["poly"][f"{t}|{n}"]["ratio"].get(f"{a}/{k}"))) for t in poly_cells(n)]
                L.append(f"- POLY n = {n}, procedure {'with' if a == 's' else 'without'} the searches over {k}: below {b}, tied {t_}, above {ab} of {m} truths. Below: "
                         f"{', '.join(t for t, s in who if s == -1) or 'none'}. Above: {', '.join(t for t, s in who if s == 1) or 'none'}.")
    for k in ("aic5", "mma5", "lasso5", "pli_aic", "lasso", "cf"):
        for c, h in NG_COLS:
            ds = [(t, ngrid_row(t, k)[c]) for t in ngrid_truths()]
            ds = [(t, d) for t, d in ds if d and d.get("ratio") is not None]
            if ds:
                b, t_, ab, m = tally([d for t, d in ds])
                L.append(f"- NGRID column {c} (procedure without the searches over {k}): below {b}, tied {t_}, above {ab} of {m} truths; point ratio at most one in {sum(d['ratio'] <= 1 for t, d in ds)}; "
                         f"median of the ratios {np.median([d['ratio'] for t, d in ds]):.2f}; largest {max(ds, key=lambda x: x[1]['ratio'])[0]} {max(d['ratio'] for t, d in ds):.2f}; "
                         f"above: {', '.join(t for t, d in ds if side(d) == 1) or 'none'}.")
    b = FX["b399"].get("all")
    if b and b.get("n"):
        for k in ("I", "cf", *RIV):
            if b[NEST[0]][k]["n"] and b[NEST[-1]][k]["n"]:
                L.append(f"- B399 all truths, {k}: coverage {b[NEST[0]][k]['rate']:.1f} with {NEST[0]} resamples, {b[NEST[1]][k]['rate']:.1f} with {NEST[1]}, {b[NEST[-1]][k]['rate']:.1f} with {NEST[-1]}; "
                         f"fall from {NEST[0]} to {NEST[-1]}: {b[NEST[0]][k]['rate'] - b[NEST[-1]][k]['rate']:.1f} points.")
    return L


def facts(check: list[str], cells: list[str], full: bool) -> str:
    S = scored()
    L = ["# Phase 46: the numbers of the paper", "", f"Written by `experiments/phase46_tables.py` from the records in `{REL}`. " + ("The records are complete." if full else
         "**THE RECORDS ARE INCOMPLETE: some cells have fewer replications than the design; every number below is provisional.**"), "",
         "Rates and coverages in percent with 95% Wilson intervals; ratios of median function errors with paired 95% percentile intervals; below / tied / above: the interval lies below one, contains one, lies above one.", "",
         "## Files read", "", *[f"- {s}" for s in NOTES], "", "## Cross-checks", "", *[f"- {s}" for s in check], "",
         "## The expectations (from expectations.md)", ""]
    L += [f"- **{t}**: {S[t][0]}. {S[t][1]}" for t in S] or ["- not scored yet"]
    L += ["", f"Met: {sum(v[0] == 'MET' for v in S.values())}; not met: {sum(v[0] == 'NOT MET' for v in S.values())}; not scored: {sum(v[0].startswith('not scored') for v in S.values())}.", "",
          "## Counts for the text", "", *(sentences() or ["- no records"]), "", "## The tables", ""]
    L += [md for name, tex, md in TABLES]
    L += ["## Replications of every cell", "", *[f"- {s}" for s in cells], ""]
    return "\n".join(L)


# ---------------------------------------------------------------------------------------------------------------- main
def build() -> None:
    for f in (tab_expect, tab_size, tab_size_var, tab_size_spline, lambda: tab_poly("ns"), lambda: tab_poly("s"), tab_poly_wtl, tab_poly_cover, tab_poly_degree, tab_b399, tab_b399_truth,
              lambda: tab_ngrid("aic5"), lambda: tab_ngrid("mma5"), lambda: tab_ngrid("lasso"), lambda: tab_ngrid("cf"), tab_ngrid_cover, tab_ngrid_truth, tab_rank, tab_survs, tab_survs_rank, tab_tune,
              tab_tune_shares):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                f()
        except Exception as e:  # noqa: BLE001
            import traceback

            NOTES.append(f"A TABLE FAILED ({getattr(f, '__name__', 'table')}): {type(e).__name__}: {e} | {traceback.format_exc().splitlines()[-3].strip()}")
            print(NOTES[-1])


def main() -> None:
    global OD, O44, TAB, FIG, FACTS, PNG, REL
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dir", default=None, help="the folder of the records (default: experiments/phase46)")
    ap.add_argument("--p44dir", default=None, help="the folder of the Phase 44 records (default: experiments/phase44)")
    ap.add_argument("--out", default=None, help="write the tables to OUT/tables, the figure to OUT/figures and the facts to OUT/facts.md (default: paper/tables, paper/figures, the folder of the records)")
    ap.add_argument("--facts", action="store_true", help="the facts only")
    ap.add_argument("--partial", action="store_true", help="read the folder of the study before it has ended")
    a = ap.parse_args()
    OD = Path(a.dir).resolve() if a.dir else P.OUT.resolve()
    O44 = Path(a.p44dir).resolve() if a.p44dir else P44.OUT.resolve()
    if OD == P.OUT.resolve() and not (OD / "logs" / "chain_done.txt").exists() and not a.partial:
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
    load()
    compute_facts()
    cells, full = count_lines()
    print("\n".join(NOTES))
    print("replications of every cell:\n  " + "\n  ".join(cells))
    if not full:
        print("THE RECORDS ARE INCOMPLETE: some cells have fewer replications than the design.")
    check = crosscheck()
    print("\n".join(check))
    build()
    if not a.facts:
        TAB.mkdir(parents=True, exist_ok=True)
        for name, tex, md in TABLES:
            (TAB / f"{name}.tex").write_text(tex, encoding="utf-8", newline="\n")
            print("wrote", TAB / f"{name}.tex")
        try:
            figure_n()
        except Exception as e:  # noqa: BLE001
            print(f"the figure failed ({type(e).__name__}: {e})")
    FACTS.parent.mkdir(parents=True, exist_ok=True)
    FACTS.write_text(facts(check, cells, full), encoding="utf-8", newline="\n")
    print("wrote", FACTS)


if __name__ == "__main__":
    main()
