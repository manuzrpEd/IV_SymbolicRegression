"""Phase 18: every expectation of the specification scored from the records, as it is worded.

    python experiments/phase18_expectations.py --part stable   # the stable reduced-form check on every sample -> phase18/stable_check.jsonl (resumable)
    python experiments/phase18_expectations.py --part report   # -> phase18/expectations.md

Written after the evaluation had finished. The expectations are those of the docstring of `experiments/phase18.py`
(committed before the first search); this script quotes them from that file, computes the numbers that decide each
one from `phase18/analysis.jsonl`, `arms.jsonl` and `runs.jsonl`, and compares every number that `phase18/summary.md`
also prints with the printed one. Nothing is searched, refitted or drawn in `--part report`. `--part stable`
regenerates each sample from its seed and evaluates the selected formula of p3, c1, c2, c3 and of the units arm with
`symiv.reduced_form.control_function_deviation` (as coded, to compare with the saved value) and with
`symiv.reduced_form_stable.control_function_deviation_stable`, as `phase22_stable.py` did for the earlier evaluations.

The rules of the scoring, fixed here before any number was looked at:
- "within 0.2" is error <= 0.2 and "closer" is an error smaller by more than 1e-9, as in the report of `phase18.py`
  (an error that differs by less is a tie; the count without the tolerance is given beside it where it differs).
- A threshold is compared exactly (integers or unrounded floats), never after rounding.
- Where the wording admits more than one reading, each is computed. The expectation is MET if it holds under every
  reading, NOT MET if a part of it fails under every reading, and NOT DECIDABLE (with the readings named) otherwise.
"""
from __future__ import annotations

import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import re  # noqa: E402
import statistics  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import Counter  # noqa: E402
from pathlib import Path  # noqa: E402

ROOT = Path(__file__).parent
OUT_DIR = ROOT / "phase18"
SPEC = ROOT / "phase18.py"
RUNS, ARMS, ANALYSIS, SUMMARY = OUT_DIR / "runs.jsonl", OUT_DIR / "arms.jsonl", OUT_DIR / "analysis.jsonl", OUT_DIR / "summary.md"
STABLE, MD = OUT_DIR / "stable_check.jsonl", OUT_DIR / "expectations.md"
T = 0.10  # the threshold of the amended verdict
TOL = 1e-9  # the tie tolerance of the report
BIG = 1e6  # a deviation above this is that of a formula constant on the sample (as `phase22_stable.py`)
CELLS = ("strong", "D9", "het", "strong8")
EXTRA_CELLS = ("strong", "het")
FAMILIES_OUT = ("wave", "step", "level", "bump", "xwave")
CHECKED = ("p3", "c1", "c2", "c3")
UNITS = ("u100", "unorm")
LABEL = {"c1": "c1: one search + templates", "p3": "p3: three searches + templates (final)", "b": "b: templates alone", "m": "m: moment-loss search + templates",
         "ds": "ds: PySR's pick, distilled sieve", "dc": "dc: PySR's pick, distilled CF spline", "pen": "penalized sieve",
         "cf": "control-function spline (assumes the condition)", "h_pen": "h_pen: p3 if amended positive, else penalized sieve", "rkhs": "rkhs",
         "u100": "u100: x and y times 100", "unorm": "unorm: x / median, y standardized", "c2": "c2"}


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as fh:
        return [json.loads(line) for line in fh if line.strip()]


def key(r: dict) -> tuple:
    return (r["setting"], r["law"], r["n"], r["seed"])


# ------------------------------------------------------------------ the stable check


def stable_part(limit: int | None) -> None:
    warnings.filterwarnings("ignore")
    import numpy as np

    import phase18 as P  # registers the laws

    from symiv.dgp import simulate
    from symiv.expressions import parametrize
    from symiv.reduced_form import control_function_deviation
    from symiv.reduced_form_stable import control_function_deviation_stable

    arms = {key(r): r for r in read(ARMS) if "error" not in r}
    done = {tuple(r["key"]) for r in read(STABLE) if "exception" not in r}
    todo = [r for k, r in arms.items() if k not in done][:limit]
    print(f"{time.strftime('%H:%M:%S')} {len(todo)} samples to do of {len(arms)}", flush=True)
    t0 = time.time()
    with STABLE.open("a", encoding="utf-8") as fo:
        for i, r in enumerate(todo, 1):
            rec = dict(key=list(key(r)), grid=r["grid"], sets={})
            t = time.time()
            try:
                s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
                h = lambda v: hashlib.sha1(np.ascontiguousarray(v).tobytes()).hexdigest()[:16]  # noqa: E731
                rec["sig"] = dict(X=h(s.X), Z=h(s.Z), u=h(np.round(s.y - s.law(s.X), 8)))  # regressor, instruments, structural error
                for name in CHECKED:
                    st = r["sets"][name]
                    f = parametrize(st["expr"], 1)
                    rec["sets"][name] = dict(expr=st["expr"], verdict=st["verdict"], saved=st["check"], coded=control_function_deviation(f, s.X, s.y, s.Z),
                                             stable=control_function_deviation_stable(f, s.X, s.y, s.Z))
                for name in UNITS:  # the check of the units arm is on the rescaled sample, as in `phase18.score_task`
                    if name in r["units"]:
                        st = r["units"][name]
                        s_t, _ = P.variant_sample(s, name)
                        f = parametrize(st["expr"], 1)
                        rec["sets"][name] = dict(expr=st["expr"], verdict=st["verdict"], saved=st["check"],
                                                 coded=control_function_deviation(f, s_t.X, s_t.y, s_t.Z),
                                                 stable=control_function_deviation_stable(f, s_t.X, s_t.y, s_t.Z))
            except Exception:
                rec["exception"] = traceback.format_exc()
                print(f"  ERROR {rec['key']}: {rec['exception'].strip().splitlines()[-1]}", flush=True)
            rec["secs"] = time.time() - t
            fo.write(json.dumps(rec, default=float) + "\n")
            fo.flush()
            if i % 50 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)
    print(f"done: {len(todo)} samples in {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ the summary, for the comparison


class Summary:
    """The tables of summary.md by section. A section runs from its heading to the next heading of any level."""

    def __init__(self, path: Path):
        self.sections: dict[str, list[list[list[str]]]] = {}
        head, tables, cur = None, [], None
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("#"):
                head = line.lstrip("# ").strip()
                tables, cur = [], None
                self.sections[head] = tables
            elif line.startswith("|") and head is not None:
                if cur is None:
                    cur = []
                    tables.append(cur)
                cur.append([c.strip() for c in line.strip().strip("|").split("|")])
            else:
                cur = None

    def cell(self, sec: str, table: int, first: tuple, col: int) -> str | None:
        name = next((h for h in self.sections if h.startswith(sec)), None)
        if name is None or table >= len(self.sections[name]):
            return None
        hits = [row for row in self.sections[name][table] if tuple(row[:len(first)]) == tuple(first)]
        if len(hits) != 1 or col >= len(hits[0]):
            return None
        return re.sub(r"\s*\[[^\]]*\]$", "", hits[0][col])  # without the bootstrap interval


# ------------------------------------------------------------------ helpers


def f3(x) -> str:
    return "inf" if math.isinf(x) else f"{x:.3f}"


def f4(x) -> str:
    return "inf" if math.isinf(x) else f"{x:.4f}"


def spct(k, n) -> str:
    """The format of summary.md."""
    return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"


def pc(k, n) -> str:
    return f"{k}/{n} ({100 * k / n:.1f}%)" if n else f"{k}/{n}"


def med(v):
    v = list(v)
    return statistics.median(v) if v else float("nan")


def yn(b: bool) -> str:
    return "holds" if b else "fails"


class Scorer:
    """The expectations on one set of deviations (`dev`: (run, set name) -> deviation). `S` is the summary to compare
    with, or None (for the stable deviations, of which summary.md prints nothing)."""

    def __init__(self, rows: list[dict], dev=None, S: Summary | None = None):
        self.rows, self.S = rows, S
        self.dev = dev or (lambda r, name: r["sets"][name]["dev"])
        self.o = [r for r in rows if r["grid"] == "out"]
        self.i = [r for r in rows if r["grid"] == "in"]
        self.checks: list[tuple] = []
        self.res: dict[str, dict] = {}

    # -- as `phase18.report`
    def positive(self, r, name, rule="amended"):
        st = r["sets"].get(name)
        if st is None:
            return None
        v = st["verdict_u" if rule.endswith("_u") else "verdict"] == "identified"
        return bool(v and (not rule.startswith("amended") or self.dev(r, name) <= T))

    def val(self, r, name, field="error"):
        if name in ("h_pen", "h_cf"):
            pos = self.positive(r, "p3", "amended")
            if pos is None:
                return None
            name = "p3" if pos else {"h_pen": "pen", "h_cf": "cf"}[name]
        e = r["est"].get(name)
        return None if e is None else e[field]

    def having(self, rs, *names):
        return [r for r in rs if all(self.val(r, n) is not None for n in names)]

    def closer(self, rs, a, b, tol=TOL):
        """(runs with both, a closer, b closer, ties)."""
        g = self.having(rs, a, b)
        k = sum(self.val(r, a) < self.val(r, b) - tol for r in g)
        k2 = sum(self.val(r, b) < self.val(r, a) - tol for r in g)
        return len(g), k, k2, len(g) - k - k2

    def m(self, rs, name):
        return med(self.val(r, name) for r in self.having(rs, name))

    def within(self, rs, name, t=0.2):
        return sum(self.val(r, name) <= t for r in rs)

    def cellrows(self, rs, c):
        return [r for r in rs if r["setting"] == c]

    # -- the comparison with summary.md
    def chk(self, what: str, mine: str, sec: str, table: int, first: tuple, col: int) -> str:
        if self.S is None:
            return ""
        theirs = self.S.cell(sec, table, first, col)
        same = theirs == mine
        self.checks.append((what, mine, theirs if theirs is not None else "row not found", f"{sec}, row `{' | '.join(first)}`", same))
        return f" [summary {sec}: {theirs}{'' if same else ' — DIFFERS'}]" if theirs is not None else f" [summary {sec}: row not found]"

    def put(self, id_: str, parts: list, lines: list[str], decide: str, n: str, amb: list[str] | None = None):
        """parts: [(what, [(reading, bool), ...])]."""
        all_ok = all(ok for _, rd in parts for _, ok in rd)
        dead = any(not any(ok for _, ok in rd) for _, rd in parts)
        if all_ok:
            verdict, why = "MET", ""
        elif dead:
            verdict = "NOT MET"
            why = "; ".join(f"{w} fails" + (" under every reading" if len(rd) > 1 else "") for w, rd in parts if not any(ok for _, ok in rd))
        else:
            verdict = "NOT DECIDABLE"
            why = "the readings disagree: " + "; ".join(f"{w}: " + ", ".join(f"{yn(ok)} if {lab}" for lab, ok in rd)
                                                        for w, rd in parts if len({ok for _, ok in rd}) > 1)
        self.res[id_] = dict(verdict=verdict, why=why, parts=parts, lines=lines, decide=decide, n=n, amb=amb or [])

    # ------------------------------------------------------------------ the expectations

    def run(self) -> "Scorer":
        for fn in (self.P1, self.P2, self.P3, self.S1, self.S2, self.S3, self.S4, self.S5, self.S6, self.S7, self.S8, self.S9, self.S10, self.S11, self.S12):
            fn()
        return self

    def by_law(self, rs):
        out: dict[str, list] = {}
        for r in rs:
            out.setdefault(r["law"], []).append(r)
        return out

    def P1(self):
        o, L = self.o, []
        A = B = A0 = 0
        L += ["| Law | Runs | p3 closer | b closer | Ties | p3 closer in more runs than farther | p3 closer in more than half of the runs | Median p3 | Median b |",
              "|---|---|---|---|---|---|---|---|---|"]
        for law, g in self.by_law(o).items():
            n, k, k2, eq = self.closer(g, "p3", "b")
            _, k0, k20, _ = self.closer(g, "p3", "b", tol=0.0)
            A += k > k2
            A0 += k0 > k20
            B += k > n / 2
            L.append(f"| {law} | {n} | {k} | {k2} | {eq} | {'yes' if k > k2 else 'no'} | {'yes' if k > n / 2 else 'no'} | {f3(self.m(g, 'p3'))} | {f3(self.m(g, 'b'))} |")
        n, k, k2, eq = self.closer(o, "p3", "b")
        mp, mb = self.m(o, "p3"), self.m(o, "b")
        first = ("outside the class", LABEL["b"])
        L += ["", f"Laws outside the class in which p3 is closer than b in more runs than it is farther: **{A} of {len(self.by_law(o))}** (threshold 12). "
              f"Without the tie tolerance of 1e-9: {A0}.",
              f"Laws in which p3 is closer in more than half of the runs (the column of the summary, where a tie counts against p3): {B} of {len(self.by_law(o))}"
              + self.chk("P1 laws, p3 closer in a majority of runs", f"{B} of {len(self.by_law(o))}", "1.2", 0, first, 7) + ".",
              f"Runs: p3 closer {pc(k, n)}" + self.chk("P1 runs p3 closer than b", spct(k, n), "1.2", 0, first, 3) + f", b closer {pc(k2, n)}"
              + self.chk("P1 runs b closer", spct(k2, n), "1.2", 0, first, 5) + f", ties {eq}" + self.chk("P1 ties", str(eq), "1.2", 0, first, 6) + ".",
              f"Median error over the {n} runs outside the class: p3 {f4(mp)}" + self.chk("P1 median p3", f3(mp), "1.2", 0, first, 8)
              + f", b {f4(mb)}" + self.chk("P1 median b", f3(mb), "1.2", 0, first, 9) + "."]
        self.put("P1", [("at least 12 of the 20 laws", [("\"closer in more runs than farther\" (the wording)", A >= 12), ("\"closer in more than half of the runs\" (the summary's column)", B >= 12)]),
                        ("the median of p3 below that of b", [("", mp < mb)])], L,
                 f"laws {A} of 20 (wording) / {B} of 20 (majority of runs), threshold 12; medians p3 {f3(mp)}, b {f3(mb)}", f"{n} runs, 20 laws x 16",
                 ["\"closer in more runs than it is farther\" compares the two counts and leaves ties out; the summary's column counts the laws in which p3 is "
                  "closer in more than half of the runs, so that a tie counts against p3. Both are given.",
                  "\"the median error of p3 over those runs\" is read as the median over all the runs outside the class (the reference numbers of Phase 17 in "
                  "the parenthesis are pooled medians)."])

    def P2(self, name="p3", id_="P2"):
        o = self.having([r for r in self.o if name in r["sets"]], name)
        pos = [r for r in o if self.positive(r, name)]
        k = self.within(pos, name)
        per = {law: [self.val(r, name) <= .2 for r in g] for law, g in self.by_law(pos).items()}
        mean = statistics.mean(sum(v) / len(v) for v in per.values()) if per else float("nan")
        L = ["| Law | Runs | Amended verdict positive | of which within 0.2 | Share |", "|---|---|---|---|---|"]
        for law, g in self.by_law(o).items():
            v = per.get(law)
            L.append(f"| {law} | {len(g)} | {len(v) if v else 0} | {sum(v) if v else '–'} | {f'{100 * sum(v) / len(v):.1f}%' if v else '–'} |")
        first = ("outside the class", name, "amended, guarded")
        near = [self.val(r, name) for r in pos if abs(self.val(r, name) - .2) < 0.005]
        L += ["", f"Amended verdict of {name} positive, laws outside the class: {pc(len(pos), len(o))}" + self.chk(f"{id_} positive", spct(len(pos), len(o)), "3.1", 0, first, 4) + ".",
              f"Of these, within 0.2: **{pc(k, len(pos))}** (threshold 80%, that is at least {math.ceil(0.8 * len(pos))} of {len(pos)})"
              + self.chk(f"{id_} within 0.2", spct(k, len(pos)), "3.1", 0, first, 6) + ".",
              f"Laws with at least one positive verdict: {len(per)} of {len(self.by_law(o))}"
              + self.chk(f"{id_} laws with a positive verdict", f"{len(per)} of {len(self.by_law(o))} ({len(self.by_law(o)) - len(per)} with none)", "3.1", 0, first, 7)
              + f"; mean over these laws of the share within 0.2: **{100 * mean:.2f}%** (threshold 65%)" + self.chk(f"{id_} mean over laws", f"{100 * mean:.1f}%", "3.1", 0, first, 8)
              + f"; laws with a positive verdict farther than 0.2: {sum(not all(v) for v in per.values())}"
              + self.chk(f"{id_} laws with a positive verdict farther than 0.2", str(sum(not all(v) for v in per.values())), "3.1", 0, first, 9) + ".",
              f"Positive verdicts with an error between 0.195 and 0.205 (where the cut at 0.2 could matter): {len(near)}" + (f" ({', '.join(f4(x) for x in sorted(near))})" if near else "") + f". With every one of them counted as within 0.2 the count would be {k + sum(x > .2 for x in near)} of {len(pos)}."]
        a, b = bool(pos) and 5 * k >= 4 * len(pos), bool(per) and mean >= 0.65
        self.put(id_, [("at least 80% of the positive verdicts within 0.2", [("", a)]), ("the mean over laws at least 65%", [("", b)])], L,
                 f"within 0.2: {pc(k, len(pos))}, threshold 80%; mean over {len(per)} laws {100 * mean:.1f}%, threshold 65%",
                 f"{len(pos)} positive verdicts in {len(per)} laws, of {len(o)} runs")

    def P3(self):
        o = self.having(self.o, "h_pen", "p3", "pen")
        mh, mp, ms = self.m(o, "h_pen"), self.m(o, "p3"), self.m(o, "pen")
        wh, wp, ws = (self.within(o, x) for x in ("h_pen", "p3", "pen"))
        g = lambda x: ("outside the class", LABEL[x])  # noqa: E731
        L = [f"Median error over the {len(o)} runs outside the class: h_pen {f4(mh)}" + self.chk("P3 median h_pen", f3(mh), "4.", 0, g("h_pen"), 3) + f", p3 {f4(mp)}"
             + self.chk("P3 median p3", f3(mp), "4.", 0, g("p3"), 3) + f", penalized sieve {f4(ms)}" + self.chk("P3 median pen", f3(ms), "4.", 0, g("pen"), 3) + ".",
             f"Runs within 0.2: h_pen {pc(wh, len(o))}" + self.chk("P3 within 0.2 h_pen", spct(wh, len(o)), "4.", 0, g("h_pen"), 12) + f", p3 {pc(wp, len(o))}"
             + self.chk("P3 within 0.2 p3", spct(wp, len(o)), "4.", 0, g("p3"), 12) + f", penalized sieve {pc(ws, len(o))}"
             + self.chk("P3 within 0.2 pen", spct(ws, len(o)), "4.", 0, g("pen"), 12) + ".",
             f"h_pen is the formula of p3 in {sum(bool(self.positive(r, 'p3')) for r in o)} runs and the penalized sieve in the other {sum(not self.positive(r, 'p3') for r in o)}."]
        self.put("P3", [("median of h_pen below that of p3", [("", mh < mp)]), ("median of h_pen below that of the penalized sieve", [("", mh < ms)]),
                        ("more runs within 0.2 than p3", [("", wh > wp)]), ("more runs within 0.2 than the penalized sieve", [("", wh > ws)])], L,
                 f"medians h_pen {f3(mh)}, p3 {f3(mp)}, pen {f3(ms)}; within 0.2: {wh}, {wp}, {ws} of {len(o)}", f"{len(o)} runs")

    def S1(self):
        tb = [r for r in self.i if r["family"] == "textbook"]
        rn = [r for r in self.i if r["family"] == "random"]
        n, k, k2, eq = self.closer(tb, "p3", "b")
        mp, mb = self.m(tb, "p3"), self.m(tb, "b")
        first = ("family textbook", LABEL["b"])
        L = [f"Textbook laws, {n} runs pooled: median error p3 {f4(mp)}" + self.chk("S1 textbook median p3", f3(mp), "1.2", 0, first, 8) + f", b {f4(mb)}"
             + self.chk("S1 textbook median b", f3(mb), "1.2", 0, first, 9) + f", difference {abs(mp - mb):.4f} (threshold 0.01); p3 closer {k}"
             + self.chk("S1 textbook p3 closer", spct(k, n), "1.2", 0, first, 3) + f", b closer {k2}" + self.chk("S1 textbook b closer", spct(k2, n), "1.2", 0, first, 5) + f", ties {eq}.", "",
             "| Law | Runs | Median p3 | Median b | Difference | p3 closer | b closer | Ties |", "|---|---|---|---|---|---|---|---|"]
        each_m, each_c = True, True
        for law, g in self.by_law(tb).items():
            n_, a, b, e = self.closer(g, "p3", "b")
            x, y = self.m(g, "p3"), self.m(g, "b")
            each_m &= abs(x - y) <= 0.01
            each_c &= b >= a
            L.append(f"| {law} | {n_} | {f4(x)}{self.chk(f'S1 median p3, {law}', f3(x), '1.6', 0, (law,), 3)} | {f4(y)}{self.chk(f'S1 median b, {law}', f3(y), '1.6', 0, (law,), 5)} | "
                     f"{abs(x - y):.4f} | {a} | {b} | {e} |")
        L += ["", "| Random law | Runs | Median p3 | Median b | p3 lower |", "|---|---|---|---|---|"]
        low = 0
        for law, g in self.by_law(rn).items():
            x, y = self.m(g, "p3"), self.m(g, "b")
            low += x < y
            L.append(f"| {law} | {len(g)} | {f4(x)}{self.chk(f'S1 median p3, {law}', f3(x), '1.6', 0, (law,), 3)} | {f4(y)}{self.chk(f'S1 median b, {law}', f3(y), '1.6', 0, (law,), 5)} | "
                     f"{'yes' if x < y else ('equal' if x == y else 'no')} |")
        L += ["", f"Random laws in which p3 has the lower median error: **{low} of {len(self.by_law(rn))}** (threshold 6)."]
        self.put("S1", [("textbook medians within 0.01", [("the four laws pooled", abs(mp - mb) <= 0.01), ("each of the four laws", each_m)]),
                        ("b closer at least as often as p3", [("the four laws pooled", k2 >= k), ("each of the four laws", each_c)]),
                        ("p3 lower median in at least 6 random laws", [("", low >= 6)])], L,
                 f"textbook medians p3 {f3(mp)}, b {f3(mb)}; b closer {k2}, p3 closer {k} of {n}; random laws with p3 lower {low} of 8, threshold 6",
                 f"{len(tb)} textbook runs, {len(rn)} random-law runs",
                 ["\"On the four textbook laws ... their median errors are within 0.01 and b is closer at least as often as p3\": pooled over the four laws, or in each law. Both are given.",
                  "\"p3 has the lower median error\" on the random laws is read as lower than b, the comparison of the sentence before."])

    def S2(self):
        o = self.having(self.o, "p3", "c1")
        mp, mc = self.m(o, "p3"), self.m(o, "c1")
        first = ("outside the class", LABEL["c1"])
        rn = [r for r in self.i if r["family"] == "random"]
        L = [f"Median error outside the class, {len(o)} runs: p3 {f4(mp)}" + self.chk("S2 median p3", f3(mp), "1.2", 0, first, 8) + f", c1 {f4(mc)}"
             + self.chk("S2 median c1", f3(mc), "1.2", 0, first, 9) + f"; p3 / c1 = {mp / mc:.4f}, c1 / p3 = {mc / mp:.4f} (within 10%: between 0.9 and 1.1)."]
        parts = [("median of p3 within 10% of that of c1", [("10% of the median of c1", abs(mp - mc) <= 0.1 * mc), ("10% of the median of p3", abs(mp - mc) <= 0.1 * mp)])]
        rd = []
        for fld, lab, col in (("exact", "the test of form without the bound on the number of constants", 5), ("recovered", "with the bound", 6)):
            kp, kc = sum(r["sets"]["p3"][fld] for r in rn), sum(r["sets"]["c1"][fld] for r in rn)
            both = sum(r["sets"]["p3"][fld] and r["sets"]["c1"][fld] for r in rn)
            L.append(f"Random laws, {len(rn)} runs, the selected formula has the true form ({lab}): p3 {pc(kp, len(rn))}"
                     + self.chk(f"S2 true form selected, p3, {fld}", spct(kp, len(rn)), "1.5", 1, ("family random", "p3"), col) + f", c1 {pc(kc, len(rn))}"
                     + self.chk(f"S2 true form selected, c1, {fld}", spct(kc, len(rn)), "1.5", 1, ("family random", "c1"), col)
                     + f"; difference {100 * (kp - kc) / len(rn):+.2f} points; both {both}, p3 only {kp - both}, c1 only {kc - both}.")
            rd.append((lab, kp > kc and 100 * (kp - kc) < 10 * len(rn)))
        parts.append(("the true form selected more often from p3, by fewer than 10 points", rd))
        self.put("S2", parts, L, f"medians p3 {f3(mp)}, c1 {f3(mc)} (ratio {mp / mc:.3f}); true form selected, random laws: p3 "
                 f"{sum(r['sets']['p3']['exact'] for r in rn)}, c1 {sum(r['sets']['c1']['exact'] for r in rn)} of {len(rn)}", f"{len(o)} runs outside; {len(rn)} random-law runs",
                 ["\"within 10% of that of c1\": 10% of the median of c1, or of p3 (\"on either side\"). Both are given.",
                  "\"the true form is selected\": the records hold the test of form with and without the bound on the number of constants. Both are given."])

    def S3(self):
        L, rd_a = [], []
        three = [r for r in self.o if r["setting"] in ("strong", "D9", "strong8")]
        n, k, k2, eq = self.closer(three, "cf", "p3")
        L.append(f"Outside the class, cells strong, D9 and strong8 pooled: the control-function spline closer than p3 in **{pc(k, n)}** (threshold 85%), p3 closer in {k2}, ties {eq}.")
        rd_a.append(("the three cells pooled", 20 * k >= 17 * n))
        each = True
        for c in ("strong", "D9", "strong8"):
            n_, a, b, e = self.closer(self.cellrows(self.o, c), "cf", "p3")
            each &= 20 * a >= 17 * n_
            L.append(f"- cell {c}: control-function spline closer {pc(a, n_)}, p3 closer {pc(b, n_)}"
                     + self.chk(f"S3 p3 closer than cf, {c}", spct(b, n_), "5.", 0, (f"outside the class, cell {c}", LABEL["cf"]), 3)
                     + self.chk(f"S3 cf closer than p3, {c}", spct(a, n_), "5.", 0, (f"outside the class, cell {c}", LABEL["cf"]), 5) + ".")
        rd_a.append(("each of the three cells", each))
        rd_b, rd_c = [], []
        for cls, rs in (("laws outside the class", self.o), ("all laws", self.rows)):
            g = self.having(self.cellrows(rs, "strong"), "dc", "p3")
            x, y = self.m(g, "dc"), self.m(g, "p3")
            extra = (self.chk("S3 median dc, strong, outside", f3(x), "1.1", 0, ("outside the class, cell strong", LABEL["dc"]), 3)
                     + self.chk("S3 median p3, strong, outside", f3(y), "1.1", 0, ("outside the class, cell strong", LABEL["p3"]), 3)) if rs is self.o else ""
            L.append(f"Cell strong, {cls}, {len(g)} runs: median error dc {f4(x)}, p3 {f4(y)}{extra}.")
            rd_b.append((cls, x < y))
            g = self.having(self.cellrows(rs, "het"), "dc", "p3")
            x, y = self.m(g, "dc"), self.m(g, "p3")
            extra = (self.chk("S3 median dc, het, outside", f3(x), "1.1", 0, ("outside the class, cell het", LABEL["dc"]), 3)
                     + self.chk("S3 median p3, het, outside", f3(y), "1.1", 0, ("outside the class, cell het", LABEL["p3"]), 3)) if rs is self.o else ""
            L.append(f"Cell het, {cls}, {len(g)} runs: median error dc {f4(x)}, p3 {f4(y)}, dc / p3 = {x / y:.4f} (fails only if dc is below p3 by more than 10%){extra}.")
            rd_c.append((cls, x > y or abs(x - y) <= 0.1 * y))
        self.put("S3", [("the control-function spline closer than p3 in at least 85% of the runs", rd_a), ("in strong, median of dc below that of p3", rd_b),
                        ("in het, median of dc above that of p3 or within 10%", rd_c)], L,
                 f"cf closer than p3 in {k}/{n} ({100 * k / n:.1f}%), threshold 85%", f"{n} runs outside (three cells); 80 outside per cell for dc",
                 ["\"in strong, D9 and strong8 ... in at least 85% of the runs\": the three cells pooled, or each cell. Both are given.",
                  "The sentences on dc do not repeat \"outside the class\"; they are computed on the laws outside the class and on all laws."])

    def S4(self):
        L, parts, dec = [], [], []
        for c in EXTRA_CELLS:
            g = self.having(self.cellrows(self.o, c), "ds", "p3")
            x, y = self.m(g, "ds"), self.m(g, "p3")
            dec.append(f"{c}: ds {f3(x)}, p3 {f3(y)}")
            L.append(f"Outside the class, cell {c}, {len(g)} runs: median error ds {f4(x)}" + self.chk(f"S4 median ds, {c}", f3(x), "1.1", 0, (f"outside the class, cell {c}", LABEL["ds"]), 3)
                     + f", p3 {f4(y)}" + self.chk(f"S4 median p3, {c}", f3(y), "1.1", 0, (f"outside the class, cell {c}", LABEL["p3"]), 3) + ".")
            parts.append((f"median of ds above that of p3 in {c}", [("", x > y)]))
        self.put("S4", parts, L, "medians outside the class, " + "; ".join(dec), "80 runs outside per cell (strong, het)")

    def S5(self):
        L, rd_m, rd_s, dec = [], [], [], []
        for cls, rs in (("all laws", self.rows), ("laws outside the class", self.o), ("laws inside the class", self.i)):
            okm, oks, K, K2 = True, True, 0, 0
            for c in EXTRA_CELLS:
                g = self.having(self.cellrows(rs, c), "m", "c1")
                x, y = self.m(g, "m"), self.m(g, "c1")
                n, k2, k, eq = self.closer(g, "c1", "m")  # k: m closer
                K, K2 = K + k, K2 + k2
                okm &= abs(x - y) <= 0.1 * y
                if cls == "all laws":
                    dec.append(f"{c}: m / c1 = {x / y:.3f}, m closer in {k}/{k + k2} ({100 * k / (k + k2):.1f}%)")
                oks &= 100 * k < 55 * (k + k2)
                grp = {"laws outside the class": "outside the class", "laws inside the class": "inside the class"}.get(cls)
                extra = (self.chk(f"S5 c1 closer than m, {cls}, {c}", spct(k2, n), "1.3", 0, (f"{grp}, cell {c}", LABEL["m"]), 3)
                         + self.chk(f"S5 m closer than c1, {cls}, {c}", spct(k, n), "1.3", 0, (f"{grp}, cell {c}", LABEL["m"]), 5)
                         + self.chk(f"S5 median m, {cls}, {c}", f3(x), "1.3", 0, (f"{grp}, cell {c}", LABEL["m"]), 9)) if grp else ""
                L.append(f"- {cls}, cell {c}, {n} runs: median error m {f4(x)}, c1 {f4(y)}, m / c1 = {x / y:.4f}; they differ in {k + k2} runs, m closer in "
                         f"{pc(k, k + k2)}, c1 closer in {k2}, ties {eq}{extra}.")
            L.append(f"- {cls}, the two cells pooled: m closer in {pc(K, K + K2)} of the runs in which they differ.")
            if cls != "laws inside the class":
                rd_m.append((cls, okm))
                rd_s.append((cls + ", each cell", oks))
                rd_s.append((cls + ", the two cells pooled", 100 * K < 55 * (K + K2)))
        L.append("The rows of the laws inside the class are given for completeness and do not enter the verdict.")
        self.put("S5", [("median of m within 10% of that of c1 in both cells", rd_m), ("m closer in fewer than 55% of the runs in which they differ", rd_s)], L,
                 "all laws, " + "; ".join(dec) + "; thresholds 0.9 to 1.1 and below 55%", "256 runs (128 per cell); 160 outside",
                 ["No class of laws is named; the preamble says that a count is over the runs unless a cell is named, so the literal reading is all laws. "
                  "Computed on all laws and on the laws outside the class.",
                  "\"in fewer than 55% of the runs in which they differ\": in each cell, or over the two cells. Both are given."])

    def S6(self):
        rn = [r for r in self.i if r["family"] == "random"]
        L, rd_o, rd_p = [], [], []
        for fld, lab, col in (("exact", "the test of form without the bound on the number of constants", 5), ("recovered", "with the bound", 6)):
            ko, kp = sum(r["sets"]["o"][fld] for r in rn), sum(r["sets"]["p3"][fld] for r in rn)
            L.append(f"Random laws, {len(rn)} runs, the selected formula has the true form ({lab}): from o **{pc(ko, len(rn))}** (threshold at least 80%)"
                     + self.chk(f"S6 true form selected, o, {fld}", spct(ko, len(rn)), "1.5", 1, ("family random", "o"), col) + f"; from p3 **{pc(kp, len(rn))}** (threshold below 60%)"
                     + self.chk(f"S6 true form selected, p3, {fld}", spct(kp, len(rn)), "1.5", 1, ("family random", "p3"), col) + ".")
            rd_o.append((lab, 5 * ko >= 4 * len(rn)))
            rd_p.append((lab, 5 * kp < 3 * len(rn)))
        cov = sum(r["sets"]["p3"]["coverage_exact"] for r in rn)
        L.append(f"A candidate of p3 has the true form in {pc(cov, len(rn))} of these runs" + self.chk("S6 a candidate of p3 has the true form", spct(cov, len(rn)), "1.5", 1, ("family random", "p3"), 3)
                 + "; by construction a candidate of o has it in every run.")
        L += ["", "| Random law | Runs | o selects the true form | p3 selects it | a candidate of p3 has it |", "|---|---|---|---|---|"]
        for law, g in self.by_law(rn).items():
            L.append(f"| {law} | {len(g)} | {sum(r['sets']['o']['exact'] for r in g)} | {sum(r['sets']['p3']['exact'] for r in g)} | {sum(r['sets']['p3']['coverage_exact'] for r in g)} |")
        ko, kp = sum(r["sets"]["o"]["exact"] for r in rn), sum(r["sets"]["p3"]["exact"] for r in rn)
        self.put("S6", [("with the true form inserted, selected in at least 80% of the runs", rd_o), ("from p3, in fewer than 60%", rd_p)], L,
                 f"o {pc(ko, len(rn))}, threshold at least 80%; p3 {pc(kp, len(rn))}, threshold below 60%", f"{len(rn)} runs, 8 laws x 16",
                 ["\"has the true form\": with and without the bound on the number of constants. Both are given."])

    def S7(self):
        L, rd_e, rd_v, rd_n = [], [], [], []
        st = self.cellrows(self.rows, "strong")
        for cls, rs, grp in (("all laws", st, None), ("laws outside the class", self.cellrows(self.o, "strong"), "outside the class"),
                             ("laws inside the class", self.cellrows(self.i, "strong"), "inside the class")):
            g = self.having([r for r in rs if "u100" in r["sets"] and "c1" in r["sets"]], "c1", "u100", "unorm")
            mc, mu, mn = self.m(g, "c1"), self.m(g, "u100"), self.m(g, "unorm")
            ex = lambda what, mine, tbl, row, col: self.chk(f"S7 {what}, {cls}", mine, "6.", tbl, (grp, row), col) if grp else ""  # noqa: E731
            L.append(f"- cell strong, {cls}, {len(g)} runs: median error c1 {f4(mc)}{ex('median c1', f3(mc), 0, LABEL['c1'], 3)}, u100 {f4(mu)}{ex('median u100', f3(mu), 0, LABEL['u100'], 3)} "
                     f"(u100 / c1 = {mu / mc:.4f}, threshold 1.5), unorm {f4(mn)}{ex('median unorm', f3(mn), 0, LABEL['unorm'], 3)} (unorm / c1 = {mn / mc:.4f}, within 15%: 0.85 to 1.15).")
            ac, au, an_ = (sum(bool(self.positive(r, x, "amended")) for r in g) for x in ("c1", "u100", "unorm"))
            rc, ru, rn_ = (sum(bool(self.positive(r, x, "report")) for r in g) for x in ("c1", "u100", "unorm"))
            L.append(f"  verdict positive: amended c1 {ac}{ex('amended positive c1', str(ac), 2, 'u100', 6)}, u100 {au}{ex('amended positive u100', str(au), 2, 'u100', 7)}, unorm {an_}"
                     f"{ex('amended positive unorm', str(an_), 2, 'unorm', 7)}; report alone c1 {rc}{ex('report concordant c1', str(rc), 2, 'u100', 3)}, u100 {ru}"
                     f"{ex('report concordant u100', str(ru), 2, 'u100', 4)}, unorm {rn_}{ex('report concordant unorm', str(rn_), 2, 'unorm', 4)} (of {len(g)}).")
            if cls != "laws inside the class":
                rd_e.append((cls, mu >= 1.5 * mc))
                rd_v += [(cls + ", amended verdict", au < ac), (cls + ", report alone", ru < rc)]
                rd_n.append((cls, abs(mn - mc) <= 0.15 * mc))
            if cls == "all laws":
                dec = f"medians c1 {f3(mc)}, u100 {f3(mu)} (ratio {mu / mc:.2f}, threshold 1.5), unorm {f3(mn)} (ratio {mn / mc:.2f}); amended positive c1 {ac}, u100 {au} of {len(g)}"
        g = [r for r in st if "u100" in r["sets"]]
        L.append(f"A constant of the selected formula at the bound of 10: c1 {sum(r['sets']['c1']['at_bound'] for r in g)}, u100 {sum(r['sets']['u100']['at_bound'] for r in g)}, "
                 f"unorm {sum(r['sets']['unorm']['at_bound'] for r in g)} of {len(g)} runs. The rows of the laws inside the class do not enter the verdict.")
        self.put("S7", [("median of u100 at least 1.5 times that of c1", rd_e), ("verdict of u100 positive less often", rd_v), ("median of unorm within 15% of that of c1", rd_n)], L,
                 dec, "128 runs of cell strong (80 outside, 48 inside)",
                 ["No class of laws is named: all the laws of cell strong (the literal reading) and the laws outside the class are both given.",
                  "\"its verdict is positive less often\": the amended verdict, or the report alone. Both are given."])

    def S8(self):
        g = self.having([r for r in self.rows if r["family"] == "xwave"], "p3")
        k, pos = self.within(g, "p3"), sum(bool(self.positive(r, "p3")) for r in g)
        L = [f"Family xwave, {len(g)} runs: p3 within 0.2 in **{pc(k, len(g))}** (threshold below 30%)"
             + self.chk("S8 p3 within 0.2, xwave", spct(k, len(g)), "1.1", 0, ("family xwave", LABEL["p3"]), 12) + f"; amended verdict positive in **{pc(pos, len(g))}** (threshold below 15%)"
             + self.chk("S8 amended positive, xwave", spct(pos, len(g)), "3.1", 0, ("family xwave", "p3", "amended, guarded"), 4) + ".", "",
             "The statement names xwave \"the hardest\" family; the two thresholds are what is scored. For the comparison, by family:", "",
             "| Family | Runs | p3 within 0.2 | Amended verdict positive | Median error of p3 |", "|---|---|---|---|---|"]
        hardest = {}
        for fam in FAMILIES_OUT:
            gg = [r for r in self.rows if r["family"] == fam]
            hardest[fam] = (self.within(gg, "p3"), -self.m(gg, "p3"))
            L.append(f"| {fam} | {len(gg)} | {pc(self.within(gg, 'p3'), len(gg))} | {pc(sum(bool(self.positive(r, 'p3')) for r in gg), len(gg))} | {f4(self.m(gg, 'p3'))} |")
        worst_w = min(hardest, key=lambda f_: hardest[f_][0])
        worst_m = min(hardest, key=lambda f_: hardest[f_][1])
        L += ["", f"Fewest runs within 0.2: {worst_w}. Largest median error: {worst_m}."]
        self.put("S8", [("p3 within 0.2 in fewer than 30% of the runs of xwave", [("", 10 * k < 3 * len(g))]), ("amended verdict positive in fewer than 15%", [("", 100 * pos < 15 * len(g))])], L,
                 f"within 0.2: {pc(k, len(g))}, threshold below 30%; amended positive {pc(pos, len(g))}, threshold below 15%", f"{len(g)} runs, 4 laws x 16")

    def S9(self):
        L, rd = ["| Runs | Stable runs (three amended verdicts positive, largest distance at most 0.2) | p3 within 0.2 | c1 within 0.2 | c1, c2 and c3 all within 0.2 | "
                 "Runs with a positive amended verdict of p3 | p3 within 0.2 | In both groups |", "|---|---|---|---|---|---|---|---|"], []
        dec, nn = "", []
        for cls, rs in (("all laws", self.rows), ("laws outside the class", self.o), ("laws inside the class", self.i)):
            rs = [r for r in rs if r.get("stability")]
            A = [r for r in rs if all(self.positive(r, x) for x in ("c1", "c2", "c3")) and r["stability"]["max_distance"] <= 0.2]
            B = [r for r in rs if self.positive(r, "p3")]
            ap, ac = self.within(A, "p3"), self.within(A, "c1")
            a3 = sum(all(self.val(r, x) <= .2 for x in ("c1", "c2", "c3")) for r in A)
            bp = self.within(B, "p3")
            if cls != "laws inside the class":
                nn.append(f"{len(A)} stable runs against {len(B)} positive verdicts of p3 ({cls})")
            L.append(f"| {cls} | {len(A)} of {len(rs)} | {pc(ap, len(A))} | {pc(ac, len(A))} | {pc(a3, len(A))} | {len(B)} | {pc(bp, len(B))} | {sum(r in B for r in A)} |")
            if cls != "laws inside the class":
                for lab, a in (("the formula of p3", ap), ("the formula of c1", ac), ("the three formulas", a3)):
                    rd.append((f"{cls}, {lab}", bool(A) and bool(B) and a * len(B) > bp * len(A)))
            if cls == "all laws":
                dec = f"all laws: stable runs {ap}/{len(A)} ({100 * ap / len(A):.1f}%) against {bp}/{len(B)} ({100 * bp / len(B):.1f}%)" if A and B else "a group is empty"
            if cls == "laws outside the class" and A and B:
                dec += f"; outside: {ap}/{len(A)} ({100 * ap / len(A):.1f}%) against {bp}/{len(B)} ({100 * bp / len(B):.1f}%)"
        if self.S is not None:
            o = [r for r in self.o if r.get("stability") and "p3" in r["sets"]]
            c_pos = [r for r in o if self.positive(r, "c1")]
            L += ["", "The summary prints the size of neither group as defined here; of its section 2, the count of c1 amended positive with the three amended verdicts positive, "
                  f"laws outside the class: {spct(sum(all(r['stability']['amended']) for r in c_pos), len(c_pos))}"
                  + self.chk("S9 c1 amended positive, of which positive in all three, outside", spct(sum(all(r["stability"]["amended"]) for r in c_pos), len(c_pos)), "2.", 0, ("outside the class",), 16)
                  + f"; largest pairwise distance at most 0.2: {spct(sum(r['stability']['max_distance'] <= .2 for r in o), len(o))}"
                  + self.chk("S9 largest distance at most 0.2, outside", spct(sum(r["stability"]["max_distance"] <= .2 for r in o), len(o)), "2.", 0, ("outside the class",), 12) + "."]
            bad = sum([self.positive(r, x) for x in ("c1", "c2", "c3")] != r["stability"]["amended"] for r in self.rows if r.get("stability"))
            L.append(f"The three amended verdicts recomputed here from the verdicts and deviations differ from those stored in the field `stability` in {bad} runs.")
        L.append("The rows of the laws inside the class do not enter the verdict.")
        self.put("S9", [("the stable runs are within 0.2 more often", rd)], L, dec, "; ".join(nn) + "; every stable run is also in the other group",
                 ["The statement does not say which formula of a stable run is \"within 0.2\": that of p3 (the final procedure), that of c1, or all three of c1, c2 and c3. All are given.",
                  "No class of laws is named: all laws (the literal reading) and the laws outside the class are both given."])

    def S10(self):
        L, rd = ["| Runs | N | Report of p3 positive: with the guards | guards removed | both | Amended positive: with the guards | guards removed |", "|---|---|---|---|---|---|---|"], []
        dec = ""
        for cls, rs, grp in (("all laws", self.rows, None), ("laws outside the class", self.o, "outside the class"), ("laws inside the class", self.i, "inside the class")):
            g = [r for r in rs if "p3" in r["sets"]]
            a, u = sum(self.positive(r, "p3", "report") for r in g), sum(self.positive(r, "p3", "report_u") for r in g)
            both = sum(self.positive(r, "p3", "report") and self.positive(r, "p3", "report_u") for r in g)
            aa, au = sum(self.positive(r, "p3", "amended") for r in g), sum(self.positive(r, "p3", "amended_u") for r in g)
            ex = (self.chk(f"S10 concordant guarded, {cls}", spct(a, len(g)), "3.4", 0, (grp, "p3"), 3), self.chk(f"S10 concordant unguarded, {cls}", spct(u, len(g)), "3.4", 0, (grp, "p3"), 4),
                  self.chk(f"S10 concordant both, {cls}", str(both), "3.4", 0, (grp, "p3"), 5)) if grp else ("", "", "")
            L.append(f"| {cls} | {len(g)} | {a}{ex[0]} | {u}{ex[1]} | {both}{ex[2]} | {aa} | {au} |")
            rd.append((cls, u < a))
            if cls == "all laws":
                dec = f"report positive in {u} runs without the guards against {a} with them, of {len(g)}"
        self.put("S10", [("the report of p3 positive in fewer runs with the guards removed", rd)], L, dec, "512 runs")

    def S11(self):
        o2 = [r for r in self.o if r["n"] == 2000]
        n, k, k2, eq = self.closer(o2, "rkhs", "p3")
        grp = "outside the class, n = 2,000, three cells"
        L = [f"Outside the class, n = 2,000 (cells strong, D9, het), {n} runs: the RKHS estimator closer than p3 in **{pc(k, n)}** (expected between 40% and 65%)"
             + self.chk("S11 rkhs closer than p3", spct(k, n), "5.", 0, (grp, "rkhs"), 5) + f", p3 closer in {pc(k2, n)}" + self.chk("S11 p3 closer than rkhs", spct(k2, n), "5.", 0, (grp, "rkhs"), 3)
             + f", ties {eq}."]
        rd = []
        for other, lab in (("rkhs", "\"it\" is the RKHS estimator (the grammar of the sentence)"), ("p3", "\"it\" is p3")):
            K = N = 0
            each = True
            for c in ("strong", "D9"):
                n_, a, b, e = self.closer(self.cellrows(self.o, c), "cf", other)
                K, N = K + a, N + n_
                each &= 2 * a > n_
                ex = (self.chk(f"S11 cf closer than p3, {c}", spct(a, n_), "5.", 0, (f"outside the class, cell {c}", LABEL["cf"]), 5)) if other == "p3" else ""
                L.append(f"- cell {c}, outside the class: the control-function spline closer than {other} in {pc(a, n_)}, {other} closer in {b}, ties {e}{ex}.")
            L.append(f"- strong and D9 pooled: the control-function spline closer than {other} in {pc(K, N)}.")
            rd += [(lab + ", the two cells pooled", 2 * K > N), (lab + ", each cell", each)]
        self.put("S11", [("the RKHS estimator closer than p3 in 40% to 65% of the runs", [("", 5 * k >= 2 * n and 20 * k <= 13 * n)]),
                         ("the control-function spline closer than it in most runs of strong and D9", rd)], L,
                 f"rkhs closer than p3 in {pc(k, n)}, expected 40% to 65%", f"{n} runs; 160 for the second part",
                 ["\"the control-function spline is closer than it\": \"it\" is the RKHS estimator by the grammar of the sentence, p3 by the theme of the section. Both are given.",
                  "\"in most runs of strong and D9\": pooled, or in each cell. Both are given."])

    def S12(self):
        L, rd = ["| Runs | Cell | N | Median p3 | Median h_pen | Gain (difference) | Gain as a share of the median of p3 | Median over runs of (error p3 - error h_pen) | Runs in which h_pen is the sieve |",
                 "|---|---|---|---|---|---|---|---|---|"], []
        dec = ""
        for cls, rs, grp in (("laws outside the class", self.o, "outside the class"), ("all laws", self.rows, None), ("laws inside the class", self.i, "inside the class")):
            gain, rel = {}, {}
            for c in CELLS:
                g = self.having(self.cellrows(rs, c), "p3", "h_pen")
                x, y = self.m(g, "p3"), self.m(g, "h_pen")
                gain[c], rel[c] = x - y, (x - y) / x
                ex = (self.chk(f"S12 median p3, {cls}, {c}", f3(x), "4.", 0, (f"{grp}, cell {c}", LABEL["p3"]), 3),
                      self.chk(f"S12 median h_pen, {cls}, {c}", f3(y), "4.", 0, (f"{grp}, cell {c}", LABEL["h_pen"]), 3)) if grp else ("", "")
                L.append(f"| {cls} | {c} | {len(g)} | {f4(x)}{ex[0]} | {f4(y)}{ex[1]} | {x - y:+.4f} | {100 * (x - y) / x:+.1f}% | "
                         f"{med(self.val(r, 'p3') - self.val(r, 'h_pen') for r in g):+.4f} | {sum(not self.positive(r, 'p3') for r in g)} |")
            top, topr = max(gain, key=gain.get), max(rel, key=rel.get)
            L.append(f"| {cls} | largest gain | | | | {top} | {topr} | | |")
            if cls != "laws inside the class":
                rd += [(f"{cls}, difference of medians", top == "strong8" and gain["strong8"] > 0), (f"{cls}, relative difference", topr == "strong8" and gain["strong8"] > 0)]
            if cls == "laws outside the class":
                dec = "gain outside the class: " + ", ".join(f"{c} {gain[c]:+.3f}" for c in CELLS) + f"; largest in {top}"
        L.append("")
        L.append("The rows of the laws inside the class do not enter the verdict.")
        self.put("S12", [("the gain of h_pen over p3 in median error is largest in strong8", rd)], L, dec, "80 runs outside per cell (128 with the laws inside)",
                 ["\"The gain in median error\": the difference of the two medians, or that difference as a share of the median of p3. Both are given, with the median of the paired "
                  "differences beside them.", "No class is named; P3, which defines the rule, is stated outside the class. The laws outside the class and all laws are both given."])


# ------------------------------------------------------------------ the report


def spec_text() -> dict[str, str]:
    """The expectations, verbatim, from the docstring of phase18.py."""
    out, cur = {}, None
    for line in SPEC.read_text(encoding="utf-8").splitlines():
        if line.startswith("Set after the trial"):
            break
        m_ = re.match(r"^([PS]\d+)\s+(\S.*)$", line)
        if m_:
            cur = m_.group(1)
            out[cur] = m_.group(2).strip()
        elif cur and line.startswith("    ") and line.strip():
            out[cur] += " " + line.strip()
        elif cur and not line.strip():
            cur = None
    return out


def fin(x) -> float:
    return x if x is not None and math.isfinite(x) and x < BIG else BIG


def git(*args) -> str:
    try:
        return subprocess.run(["git", *args], cwd=ROOT.parent, capture_output=True, text=True, timeout=60).stdout.strip()
    except Exception:
        return ""


def report() -> None:
    an_all, arms_all, runs = read(ANALYSIS), read(ARMS), read(RUNS)
    rows = list({key(r): r for r in an_all if "exception" not in r}.values())
    arms = {key(r): r for r in arms_all if "error" not in r}
    S = Summary(SUMMARY)
    sc = Scorer(rows, S=S).run()
    spec = spec_text()
    ids = [f"P{i}" for i in (1, 2, 3)] + [f"S{i}" for i in range(1, 13)]
    out: list[str] = []
    w = out.append
    w("# Phase 18: the expectations of the specification, scored from the records\n")
    w("Written by `experiments/phase18_expectations.py --part report` from `experiments/phase18/analysis.jsonl`, `arms.jsonl` and `runs.jsonl`. The expectations are "
      "quoted from the docstring of `experiments/phase18.py`. This scoring was written after the evaluation had finished; the expectations and the tables of "
      "`summary.md` were fixed before it. \"Within 0.2\" is error <= 0.2; \"closer\" is an error smaller by more than 1e-9 (a smaller difference is a tie), as in the "
      "report of `phase18.py`. Thresholds are compared on integers or unrounded numbers. Where the wording admits more than one reading each is computed: MET means that "
      "the expectation holds under every reading, NOT MET that a part of it fails under every reading, NOT DECIDABLE that the readings disagree. A number followed by "
      "`[summary X: ...]` was compared with the cell of section X of `summary.md`; a difference is marked DIFFERS.\n")
    w(f"{len(rows)} samples analysed. Deviations of the reduced-form check are those of the records (the check as coded), except in the section on the stable version.\n")

    w("## Verdicts\n")
    w("| | Verdict | Deciding numbers | Rests on |")
    w("|---|---|---|---|")
    for i in ids:
        r = sc.res[i]
        w(f"| {i} | **{r['verdict']}**{' — ' + r['why'] if r['why'] else ''} | {r['decide']} | {r['n']} |")
    w("")
    cnt = Counter(sc.res[i]["verdict"] for i in ids)
    prim = [sc.res[i]["verdict"] for i in ids[:3]]
    w(f"Primary: {prim.count('MET')} met, {prim.count('NOT MET')} not met, {prim.count('NOT DECIDABLE')} not decidable, of 3. All fifteen: {cnt['MET']} met, "
      f"{cnt['NOT MET']} not met, {cnt['NOT DECIDABLE']} not decidable.\n")

    for i in ids:
        r = sc.res[i]
        w(f"## {i}\n")
        w(f"> {i}  {spec.get(i, '(not found in the docstring)')}\n")
        for line in r["lines"]:
            w(line)
        w("")
        if r["amb"]:
            w("Readings:\n")
            for a in r["amb"]:
                w(f"- {a}")
            w("")
        w("Parts:\n")
        for what, rd in r["parts"]:
            if len(rd) == 1 and not rd[0][0]:
                w(f"- {what}: {yn(rd[0][1])}.")
            else:
                w(f"- {what}: " + "; ".join(f"{yn(ok)} ({lab})" for lab, ok in rd) + ".")
        w("")
        w(f"**{i}: {r['verdict']}**{' — ' + r['why'] if r['why'] else ''}.\n")

    # ---------------- the stable check
    w("## Sensitivity to the stable version of the reduced-form check\n")
    st_all = read(STABLE)
    st = {tuple(r["key"]): r for r in st_all if "exception" not in r}
    if len(st) < len(rows):
        w(f"The stable check has been computed on {len(st)} of {len(rows)} samples (`--part stable`); the section is written when it is complete.\n")
        sc2 = None
    else:
        secs = [r["secs"] for r in st.values()]
        w("NOT PRE-SPECIFIED. `symiv.reduced_form_stable.control_function_deviation_stable` in place of `symiv.reduced_form.control_function_deviation`, on the "
          "selected formula of p3, c1, c2, c3 and of the two units variants (on the rescaled sample), each sample regenerated from its seed "
          f"(`--part stable`, records in `phase18/stable_check.jsonl`; one process, {sum(secs):.0f} s of computation for {len(st)} samples, {statistics.median(secs):.2f} s per "
          "sample at the median). The amended verdict is positive when the report is concordant and the deviation is at most 0.10; a deviation that is infinite or above "
          "1e6 counts as above the threshold. \"Coded now\" is the check as coded run again on the regenerated sample.\n")
        w("| Set | Runs | Largest abs(coded now - saved) | Coded now on the other side of 0.10 than saved | Largest abs(stable - saved) | above 1e-6 | above 0.001 | above 0.01 | "
          "df differs | Deviation crosses 0.10 (all runs) | Report concordant | Amended verdict changes | to positive | to withheld |")
        w("|" + "---|" * 14)
        flips = []
        for name in CHECKED + UNITS:
            R = [(k, r["sets"][name]) for k, r in st.items() if name in r["sets"]]
            ok = [(k, x) for k, x in R if fin(x["saved"]["dev"]) < BIG and fin(x["stable"]["dev"]) < BIG and fin(x["coded"]["dev"]) < BIG]
            dd = [abs(x["stable"]["dev"] - x["saved"]["dev"]) for _, x in ok] or [0.0]
            c = [(k, x) for k, x in R if x["verdict"] == "identified"]
            fl = [(k, x) for k, x in c if (fin(x["stable"]["dev"]) <= T) != (fin(x["saved"]["dev"]) <= T)]
            flips += [(name, k, x) for k, x in fl]
            w(f"| {name} | {len(R)} | {max((abs(x['coded']['dev'] - x['saved']['dev']) for _, x in ok), default=0.0):.3g} | "
              f"{sum((fin(x['coded']['dev']) <= T) != (fin(x['saved']['dev']) <= T) for _, x in R)} | {max(dd):.4f} | {sum(d > 1e-6 for d in dd)} | {sum(d > 1e-3 for d in dd)} | "
              f"{sum(d > 1e-2 for d in dd)} | {sum(x['stable']['df'] != x['coded']['df'] for _, x in ok)} | "
              f"{sum((fin(x['stable']['dev']) <= T) != (fin(x['saved']['dev']) <= T) for _, x in R)} | {len(c)} | {len(fl)} | {sum(fin(x['stable']['dev']) <= T for _, x in fl)} | "
              f"{sum(fin(x['stable']['dev']) > T for _, x in fl)} |")
        w("")
        mis = sum(abs(fin(st[key(r)]["sets"][n_]["saved"]["dev"]) - fin(r["sets"][n_]["dev"])) > 0 for r in rows for n_ in st[key(r)]["sets"])
        w(f"The saved deviation read from `arms.jsonl` differs from the one in `analysis.jsonl` in {mis} set-runs.\n")
        w("Every amended verdict that changes:\n")
        if not flips:
            w("None.\n")
        else:
            byk = {key(r): r for r in rows}
            w("| Set | Cell | Law | Seed | Class | Selected formula | Deviation: saved | stable | df: coded | stable | Error of the formula | Change |")
            w("|" + "---|" * 12)
            for name, k, x in flips:
                r = byk[k]
                w(f"| {name} | {k[0]} | {k[1]} | {k[3]} | {r['grid']} | `{x['expr']}` | {x['saved']['dev']:.4f} | {x['stable']['dev']:.4f} | {x['coded']['df']} | {x['stable']['df']} | "
                  f"{f3(r['est'][name]['error'])} | {'to positive' if fin(x['stable']['dev']) <= T else 'to withheld'} |")
            w("")
        sc2 = Scorer(rows, dev=lambda r, name: fin(st[key(r)]["sets"][name]["stable"]["dev"]) if name in st[key(r)]["sets"] else r["sets"][name]["dev"]).run()
        sc2.P2(name="c1", id_="P2c1")
        sc.P2(name="c1", id_="P2c1")
        w("The expectations with the stable deviation in place of the saved one (the amended verdict enters P2, P3, S7, S8, S9, S10 in its amended columns, and S12; the "
          "others do not depend on it):\n")
        w("| | With the saved deviation | Verdict | With the stable deviation | Verdict | Verdict changes |")
        w("|---|---|---|---|---|---|")
        for i in ids:
            a, b = sc.res[i], sc2.res[i]
            parts_differ = [(x[0]) for x, y in zip(a["parts"], b["parts"]) if x[1] != y[1]]
            w(f"| {i} | {a['decide']} | {a['verdict']} | {b['decide'] if b['decide'] != a['decide'] else 'the same numbers'} | {b['verdict']} | "
              f"{'YES' if a['verdict'] != b['verdict'] else 'no'}{' (a reading of: ' + '; '.join(parts_differ) + ' changes)' if parts_differ and a['verdict'] == b['verdict'] else ''} |")
        a, b = sc.res["P2c1"], sc2.res["P2c1"]
        w(f"| P2 computed for c1 (not an expectation) | {a['decide']} | {'thresholds ' + ('met' if a['verdict'] == 'MET' else 'not met')} | "
          f"{b['decide'] if b['decide'] != a['decide'] else 'the same numbers'} | {'thresholds ' + ('met' if b['verdict'] == 'MET' else 'not met')} | "
          f"{'YES' if a['verdict'] != b['verdict'] else 'no'} |")
        w("")
        for nm in ("p3", "c1"):
            for cls, rs in (("outside the class", sc.o), ("inside the class", sc.i)):
                a = [r for r in rs if sc.positive(r, nm)]
                b = [r for r in rs if sc2.positive(r, nm)]
                w(f"- Amended verdict of {nm}, laws {cls}: saved {len(a)} positive, {sc.within(a, nm)} within 0.2 ({pc(sc.within(a, nm), len(a))}); stable {len(b)} positive, "
                  f"{sc.within(b, nm)} within 0.2 ({pc(sc.within(b, nm), len(b))}); changed to positive {sum(r not in a for r in b)}, to withheld {sum(r not in b for r in a)}.")
        w("")
        w(f"**P2 with the stable check: {sc2.res['P2']['verdict']}** ({sc2.res['P2']['decide']}); with the check as coded: {sc.res['P2']['verdict']} ({sc.res['P2']['decide']}).\n")
        if st_all and len(st_all) != len(st):
            w(f"Records of the stable check with an exception: {len(st_all) - len(st)}.\n")

    # ---------------- things a reader should know
    w("## Things a reader should know\n")
    w("### The records\n")
    exp_sets = {c: {"c1", "p3", "c2", "c3", "b", "s1only", "s3only"} | ({"m", "e", "f", "a"} if c in EXTRA_CELLS else set()) | ({"u100", "unorm"} if c == "strong" else set()) for c in CELLS}
    exp_est = {c: {"sr", "sieve", "pen", "cf", "kiv_tuned", "rkhs"} | ({"ds", "dc"} if c in EXTRA_CELLS else set()) | ({"kiv"} if c != "strong8" else set()) for c in CELLS}
    bad_sets = sum(set(r["sets"]) != exp_sets[r["setting"]] | ({"o"} if r["grid"] == "in" else set()) for r in rows)
    bad_est = sum(set(r["est"]) != set(r["sets"]) | exp_est[r["setting"]] for r in rows)
    per_law = Counter(r["law"] for r in rows)
    per_cell = Counter((r["law"], r["setting"]) for r in rows)
    sr = Counter(r["search"] for r in runs)
    w(f"- Samples: {len(rows)} analysed of 512 in the design; {len(arms)} scored; laws {len(per_law)}, each with {', '.join(map(str, sorted(set(per_law.values()))))} runs and "
      f"{', '.join(map(str, sorted(set(per_cell.values()))))} per cell; seeds {', '.join(map(str, sorted({r['seed'] for r in rows})))}. Scoring records with an error: {sum('error' in r for r in arms_all)}; analysis records "
      f"with an exception: {sum('exception' in r for r in an_all)}.")
    w(f"- Searches: {len(runs)} records, {sum('error' in r for r in runs)} with an error, {len(runs) - len({(key(r), r['search']) for r in runs})} repeated; by name "
      + ", ".join(f"{k} {v}" for k, v in sorted(sr.items())) + ".")
    w(f"- Candidate sets against the specification (c1, p3, c2, c3, b, s1only, s3only in every cell; m, e, f, a in strong and het; o on the laws inside the class; u100 and unorm "
      f"in strong): samples whose sets differ from that list: {bad_sets}. Estimators against the specification (sr, the sieve, the penalized sieve, the control-function spline, "
      f"kiv_tuned and rkhs in every cell; ds and dc in strong and het; kernel IV as coded at n = 2,000 only): samples that differ: {bad_est}. Candidate sets that raised: "
      f"{sum(len(r['set_errors']) for r in arms.values())}; samples with a missing search: {sum(bool(r['search_errors']) for r in arms.values())}; baselines, formulas or whole-set "
      f"verdicts that raised in the analysis: {sum(len(v) for r in rows for v in r['failures'].values())}; extra baselines absent: {', '.join(sorted({b for r in rows for b in r['absent_baselines']})) or 'none'}.")
    w("- By design and not a failure: the sets m, e, f and a and the estimators ds and dc exist in the cells strong and het only (S3, S4 and S5 rest on those cells); kernel IV as "
      "coded in Phase 17 is not computed in strong8; DeepIV is not run; the units arm is cell strong only.")
    tot = lambda k_: sum(r["counts"][k_] for r in arms.values())  # noqa: E731
    w(f"- Not finite: refits without a finite J {tot('refit_not_finite')} of {tot('refits')}; two-step fits inside the report without a finite J {tot('report_fit_not_finite')} of "
      f"{tot('report_fits')}; S statistics not finite {tot('S_not_finite')} of {tot('S')} ({100 * tot('S_not_finite') / tot('S'):.1f}%; samples with at least one: "
      f"{sum(r['counts']['S_not_finite'] > 0 for r in arms.values())} of {len(arms)}); pilot weight rank deficient in {sum(r['weight_rank'] < r['K'] for r in arms.values())} samples; "
      f"check not computable (deviation infinite) in {sum(math.isinf(s_['dev']) for r in rows for s_ in r['sets'].values())} of {sum(len(r['sets']) for r in rows)} sets.")
    nf = []
    for name in sorted({n_ for r in rows for n_ in r["est"]}):
        bad = {f_: sum(math.isinf(r["est"][name][f_]) or math.isnan(r["est"][name][f_]) for r in rows if name in r["est"]) for f_ in ("error", "fresh", "deriv", "central")}
        if any(bad.values()):
            nf.append(f"{name} ({', '.join(f'{f_} {k_}' for f_, k_ in bad.items() if k_)})")
    w(f"- Estimates not finite, by estimator and error: {'; '.join(nf) if nf else 'none'}. No error in the sample is infinite, so no expectation (all are stated on the error in the "
      "sample) is touched by them.")
    w("")
    w("### How many samples each expectation rests on\n")
    w("| | Rests on |")
    w("|---|---|")
    for i in ids:
        w(f"| {i} | {sc.res[i]['n']} |")
    w("")
    w("Each law has 16 runs (4 cells x 4 seeds), so a count \"by law\" rests on 16 runs per law and a count by law and cell on 4. The runs of a law are not independent draws of "
      "a law: the bootstrap intervals of `summary.md` resample laws and are wide (for the first part of P2, 38% to 100%).\n")

    w("### Checks of the records for errors of computation\n")
    shared = ""
    if len(st) == len(rows) and all("sig" in r for r in st.values()):
        sig = lambda f_, ks: len({st[k]["sig"][f_] for k in ks})  # noqa: E731
        n2k = [k for k in st if k[2] == 2000]
        by_cs = {}
        for k in st:
            by_cs.setdefault((k[0], k[3]), []).append(k)
        shared = (f"In the regenerated samples the regressor takes {sig('X', st)} distinct arrays and the instruments {sig('Z', st)} over the {len(st)} samples "
                  f"({sig('X', n2k)} over the {len(n2k)} samples of n = 2,000): for a seed, x and z are the same numbers for every law and in strong, D9 and het, and strong8 is "
                  f"another draw. The structural error y - f0(x) (rounded to 1e-8) takes {sig('u', st)} distinct arrays: within a cell and seed it is the same for every law (at most "
                  f"{max(sig('u', ks) for ks in by_cs.values())} per cell and seed). So the 16 runs of a law are 4 seeds, and the laws of a cell are compared on the same 4 draws of "
                  "(x, z, error): the runs are far from 512 independent samples, and a count over runs carries the dependence of 4 seeds per cell. This is how `simulate` draws "
                  "a sample from a seed, not an error of this evaluation.")
    front = {}
    for r in runs:
        if "front" in r:
            front[(key(r), r["search"])] = r["front"]["exprs"]
    same3 = sum(front[(k, "s1")] == front[(k, "s2")] == front[(k, "s3")] for k in arms)
    same2 = sum(front[(k, "s1")] == front[(k, "s2")] or front[(k, "s1")] == front[(k, "s3")] or front[(k, "s2")] == front[(k, "s3")] for k in arms)
    w(f"- The three squared-error searches of a sample (unseeded, so they should differ): the three fronts are identical in {same3} of {len(arms)} samples, two of the three in {same2}.")
    eq_err = lambda a, b, rs: sum(abs(r["est"][a]["error"] - r["est"][b]["error"]) < TOL for rs_ in [rs] for r in rs_ if a in r["est"] and b in r["est"])  # noqa: E731
    w(f"- The same error (to 1e-9) for two estimators, which happens when the same formula is selected: p3 and c1 in {eq_err('p3', 'c1', rows)} of {len(rows)} runs, c1 and c2 in "
      f"{eq_err('c1', 'c2', rows)}, c1 and c3 in {eq_err('c1', 'c3', rows)}, c1, c2 and c3 all three in "
      f"{sum(abs(r['est']['c1']['error'] - r['est']['c2']['error']) < TOL and abs(r['est']['c1']['error'] - r['est']['c3']['error']) < TOL for r in rows)}, p3 and b in "
      f"{eq_err('p3', 'b', rows)}, c1 and b in {eq_err('c1', 'b', rows)}. The selected formula of p3 is a template in "
      f"{sum('templates' in r['sets']['p3']['origin'] for r in rows)} runs and that of c1 in {sum('templates' in r['sets']['c1']['origin'] for r in rows)}.")
    bl = ("sieve", "pen", "kiv", "cf", "kiv_tuned", "rkhs")
    pairs = [(a, b, eq_err(a, b, rows)) for i_, a in enumerate(bl) for b in bl[i_ + 1:]]
    w("- Baselines with the same error (to 1e-9) on a run, which would point to one being computed in place of another: "
      + (", ".join(f"{a} and {b} in {k_}" for a, b, k_ in pairs if k_) or "none, for any pair of the six") + ".")
    d_err = max(abs(r["est"][n_]["error"] - arms[key(r)]["sets"][n_]["rel_error"]) for r in rows for n_ in arms[key(r)]["sets"] if math.isfinite(arms[key(r)]["sets"][n_]["rel_error"]))
    d_dev = max(abs(r["sets"][n_]["dev"] - arms[key(r)]["sets"][n_]["check"]["dev"]) for r in rows for n_ in arms[key(r)]["sets"])
    w(f"- The error of a selected formula is computed twice, in the scoring (`rel_error`, arms.jsonl) and in the analysis (`error`, analysis.jsonl): largest difference {d_err:.3g}. "
      f"The deviation in the two files: largest difference {d_dev:.3g}.")
    sup = sum(not set(arms[k]["sets"]["c1"]["members"]) <= set(arms[k]["sets"]["p3"]["members"]) for k in arms)
    worse = [k for k in arms if arms[k]["sets"]["p3"]["score"] > arms[k]["sets"]["c1"]["score"] + 1e-9]
    w(f"- p3 holds every candidate of c1 except in {sup} samples; its selected formula has a criterion above that of c1 (which a larger candidate set should not give) in "
      f"{len(worse)} samples" + (f" ({', '.join(f'{k[0]} {k[1]} seed {k[3]}' for k in worse[:6])}{', ...' if len(worse) > 6 else ''})" if worse else "") + ".")
    orc = sum(r["sets"][n_]["oracle"] > r["est"][n_]["error"] + 1e-6 for r in rows for n_ in r["sets"] if "oracle" in r["sets"][n_])
    w(f"- The smallest error among the candidates of a set is above the error of the selected formula (it should not be) in {orc} set-runs.")
    hp = sum((sc.val(r, "h_pen") == r["est"]["p3"]["error"]) != bool(sc.positive(r, "p3")) and r["est"]["p3"]["error"] != r["est"]["pen"]["error"] for r in rows)
    w(f"- h_pen is not stored: it is the error of p3 where the amended verdict of p3 is positive and that of the penalized sieve elsewhere, computed here as in the report; runs in "
      f"which it is neither: {hp}.")
    Fs = {c: med(r["first_stage_F"][0] for r in rows if r["setting"] == c and r.get("first_stage_F")) for c in CELLS}
    w("- Median first-stage F by cell: " + ", ".join(f"{c} {Fs[c]:.0f}" for c in CELLS) + " (the instruments are strong in every cell; strong8 has four times the sample).")
    Fv = {}
    for r in rows:
        Fv.setdefault((r["n"], r["seed"]), set()).add(round(r["first_stage_F"][0], 9))
    w(f"- The samples share their draws. The first-stage F takes {len({x for v in Fv.values() for x in v})} distinct values over the {len(rows)} samples: one for each seed and "
      f"sample size ({len(Fv)} combinations; largest number of distinct values within a combination: {max(len(v) for v in Fv.values())}), the same for the 32 laws and for the cells "
      "strong, D9 and het." + (" " + shared if shared else " (`--part stable` records the signatures of the regenerated samples; not available.)"))
    g = [r for r in rows if "u100" in r["sets"]]
    w(f"- Units arm: with x and y multiplied by 100 a constant of the selected formula is at the bound of 10 in {sum(r['sets']['u100']['at_bound'] for r in g)} of {len(g)} runs "
      f"(c1: {sum(r['sets']['c1']['at_bound'] for r in g)}), and the denominator of the formula carried back changes sign on the grid in "
      f"{sum(r['est']['u100']['domain']['den_sign_change'] for r in g)} runs. The amended verdict of u100 is positive in {sum(bool(sc.positive(r, 'u100')) for r in g)} of them: S7 is "
      "decided by the bound on the constants as much as by the search.")
    xw = [r for r in rows if r["family"] == "xwave"]
    w(f"- Family xwave: the report of p3 is concordant in {sum(sc.positive(r, 'p3', 'report') for r in xw)} of {len(xw)} runs and p3 is within 0.2 in {sc.within(xw, 'p3')}; the second "
      "threshold of S8 is met with no positive verdict at all, and P2 holds no information about this family.")
    pos = [r for r in sc.o if sc.positive(r, "p3")]
    per = Counter(r["law"] for r in pos)
    top = per.most_common(3)
    w(f"- P2 rests on {len(pos)} positive verdicts in {len(per)} of 20 laws; " + ", ".join(f"{l_} gives {k_}" for l_, k_ in top) + f" ({sum(k_ for _, k_ in top)} of {len(pos)}). "
      f"By cell: " + ", ".join(f"{c} {sum(r['setting'] == c for r in pos)} positive, {sum(r['setting'] == c and r['est']['p3']['error'] <= .2 for r in pos)} within 0.2" for c in CELLS) + ".")
    log = OUT_DIR / "logs" / "run.log"
    first = log.read_text(encoding="utf-8", errors="replace").splitlines()[0][:19] if log.exists() else "(no log)"
    commit = git("log", "--format=%h %ad", "--date=iso", "--", "experiments/phase18.py")
    dirty = git("status", "--porcelain", "--", "experiments/phase18.py", "experiments/phase18/laws.json", "src")
    w(f"- The specification: commits that touch `experiments/phase18.py`: {commit.replace(chr(10), '; ') or '(git not available)'}; first line of `phase18/logs/run.log`: {first}; "
      f"uncommitted changes to `phase18.py`, `laws.json` or `src/` when this was written: {dirty or 'none'}.")
    w("")

    w("### Jacobian diagnostics and the flag of weak identification (section 7 of the summary)\n")
    fl = [r for r in rows if r["sets"]["p3"]["verdict"] == "weakly identified"]
    nfl = [r for r in rows if r["sets"]["p3"]["verdict"] != "weakly identified"]
    cn = [r for r in rows if r["sets"]["p3"]["verdict"] == "identified"]
    flo, nflo = [r for r in fl if r["grid"] == "out"], [r for r in nfl if r["grid"] == "out"]
    jo = sorted([r for r in sc.o if (r["sets"]["p3"].get("jacobian") or {}).get("finite")], key=lambda r: r["sets"]["p3"]["jacobian"]["sv_min"])
    lo_, mid_, hi_ = jo[:len(jo) // 3], jo[len(jo) // 3:2 * len(jo) // 3], jo[2 * len(jo) // 3:]
    alo, ahi = [r for r in lo_ if sc.positive(r, "p3")], [r for r in hi_ if sc.positive(r, "p3")]
    w(f"In short. The report flags the selected formula of p3 as weakly identified in {pc(len(fl), len(rows))} of the runs ({pc(len(flo), len(sc.o))} outside the class, "
      f"{pc(len(fl) - len(flo), len(sc.i))} inside). The flagged formula is within 0.2 in {pc(sc.within(fl, 'p3'), len(fl))} of the flagged runs against "
      f"{pc(sc.within(nfl, 'p3'), len(nfl))} of the others and {pc(sc.within(cn, 'p3'), len(cn))} of the concordant ones (outside the class: {pc(sc.within(flo, 'p3'), len(flo))} "
      f"against {pc(sc.within(nflo, 'p3'), len(nflo))}); median error {f3(sc.m(fl, 'p3'))} against {f3(sc.m(nfl, 'p3'))}. A flagged run never has a positive verdict, by "
      f"construction; {sc.within(fl, 'p3')} of the {sc.within(rows, 'p3')} runs within 0.2 are flagged and so withheld. The Jacobian diagnostic has no threshold in the "
      f"specification and does not order accuracy: outside the class the lowest tercile of the scaled smallest singular value is within 0.2 in "
      f"{pc(sc.within(lo_, 'p3'), len(lo_))}, the middle in {pc(sc.within(mid_, 'p3'), len(mid_))} and the highest in {pc(sc.within(hi_, 'p3'), len(hi_))}; the positive verdicts "
      f"of the highest tercile are within 0.2 in {pc(sc.within(ahi, 'p3'), len(ahi))} and those of the lowest in {pc(sc.within(alo, 'p3'), len(alo))}. The report's flag is raised in "
      f"{pc(sum(r in fl for r in lo_), len(lo_))} of the lowest tercile and {pc(sum(r in fl for r in hi_), len(hi_))} of the highest (table below).\n")
    w("The specification defines no threshold on the Jacobian diagnostics; section 7 prints terciles. The flag that the procedure itself raises is the verdict "
      "\"weakly identified\" of the report (discordant: a form that is not rejected lies farther than 0.2 from the selected one). Both are given for p3.\n")
    w("| Runs | Report of p3 | N | Median error | Within 0.2 | Amended verdict positive | of which within 0.2 |")
    w("|---|---|---|---|---|---|---|")
    for cls, rs in (("outside the class", sc.o), ("inside the class", sc.i)):
        for v, lab in (("weakly identified", "weakly identified (flagged)"), ("identified", "concordant"), ("rejected", "rejected")):
            gg = [r for r in rs if r["sets"]["p3"]["verdict"] == v]
            am = [r for r in gg if sc.positive(r, "p3")]
            w(f"| {cls} | {lab} | {pc(len(gg), len(rs))} | {f3(sc.m(gg, 'p3')) if gg else '–'} | {pc(sc.within(gg, 'p3'), len(gg))} | {len(am)} | {pc(sc.within(am, 'p3'), len(am)) if am else '–'} |")
        other = [r for r in rs if r["sets"]["p3"]["verdict"] not in ("weakly identified", "identified", "rejected")]
        if other:
            w(f"| {cls} | other ({', '.join(sorted({r['sets']['p3']['verdict'] for r in other}))}) | {len(other)} | {f3(sc.m(other, 'p3'))} | {pc(sc.within(other, 'p3'), len(other))} | 0 | – |")
    w("")
    w("| Runs | Smallest singular value of the Jacobian, columns scaled | N | Range | Median error | Within 0.2 | Report weakly identified | Amended positive | of which within 0.2 |")
    w("|---|---|---|---|---|---|---|---|---|")
    for cls, rs in (("outside the class", sc.o), ("inside the class", sc.i)):
        ok = sorted([r for r in rs if (r["sets"]["p3"].get("jacobian") or {}).get("finite")], key=lambda r: r["sets"]["p3"]["jacobian"]["sv_min"])
        for t_ in range(3):
            gg = ok[t_ * len(ok) // 3:(t_ + 1) * len(ok) // 3]
            am = [r for r in gg if sc.positive(r, "p3")]
            tl = ("lowest", "middle", "highest")[t_]
            first_ = (cls, "p3", "columns scaled", tl)
            w(f"| {cls} | {tl} tercile | {len(gg)}{sc.chk(f'Jacobian tercile N, {cls}, {tl}', str(len(gg)), '7.', 0, first_, 4)} | "
              f"{gg[0]['sets']['p3']['jacobian']['sv_min']:.3g} to {gg[-1]['sets']['p3']['jacobian']['sv_min']:.3g} | "
              f"{f3(sc.m(gg, 'p3'))}{sc.chk(f'Jacobian tercile median error, {cls}, {tl}', f3(sc.m(gg, 'p3')), '7.', 0, first_, 6)} | "
              f"{pc(sc.within(gg, 'p3'), len(gg))}{sc.chk(f'Jacobian tercile within 0.2, {cls}, {tl}', spct(sc.within(gg, 'p3'), len(gg)), '7.', 0, first_, 7)} | "
              f"{pc(sum(r['sets']['p3']['verdict'] == 'weakly identified' for r in gg), len(gg))} | {len(am)}{sc.chk(f'Jacobian tercile amended positive, {cls}, {tl}', str(len(am)), '7.', 0, first_, 8)} | "
              f"{pc(sc.within(am, 'p3'), len(am)) if am else '–'} |")
        rest = [r for r in rs if r not in ok]
        w(f"| {cls} | no constants, or not finite | {len(rest)} | – | {f3(sc.m(rest, 'p3')) if rest else '–'} | {pc(sc.within(rest, 'p3'), len(rest))} | "
          f"{sum(r['sets']['p3']['verdict'] == 'weakly identified' for r in rest)} | {sum(bool(sc.positive(r, 'p3')) for r in rest)} | – |")
    w("")
    allok = [r for r in rows if (r["sets"]["p3"].get("jacobian") or {}).get("finite")]
    small = [r for r in allok if r["sets"]["p3"]["jacobian"]["sv_min"] < 0.01]
    big = [r for r in allok if r["sets"]["p3"]["jacobian"]["cond"] > 100]
    w(f"With cuts that are mine and not the specification's: the scaled smallest singular value is below 0.01 in {pc(len(small), len(allok))} of the runs of p3 with a finite Jacobian "
      f"(within 0.2: {pc(sc.within(small, 'p3'), len(small))}; amended positive {sum(bool(sc.positive(r, 'p3')) for r in small)}), and the condition number is above 100 in "
      f"{pc(len(big), len(allok))} (within 0.2: {pc(sc.within(big, 'p3'), len(big))}; amended positive {sum(bool(sc.positive(r, 'p3')) for r in big)}).\n")

    # ---------------- comparison with the summary
    w("## Comparison with summary.md\n")
    ch = sc.checks
    diff = [c for c in ch if not c[4]]
    w(f"{len(ch)} numbers of this file were compared with the cell of `summary.md` that prints the same quantity (in the format of the summary); {len(ch) - len(diff)} are equal and "
      f"{len(diff)} differ or were not found.\n")
    if diff:
        w("| Quantity | Here | summary.md | Where |")
        w("|---|---|---|---|")
        for what, mine, theirs, where, _ in diff:
            w(f"| {what} | {mine} | {theirs} | {where} |")
        w("")
    w("Quantities that decide an expectation and that `summary.md` does not print: the count of laws of P1 as worded (the summary counts a majority of the runs, ties against p3); "
      "the pooled count of S3 over three cells; the comparisons of S5 over all laws; the accuracy of the stable runs of S9; the control-function spline against the RKHS estimator "
      "in S11; the comparisons of S7 over all the laws of cell strong.\n")
    MD.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"{len(out)} lines written to {MD}")
    for i in ids:
        print(f"{i:4s} {sc.res[i]['verdict']:14s} {sc.res[i]['decide']}  {('| ' + sc.res[i]['why']) if sc.res[i]['why'] else ''}")
    print(f"checks against summary.md: {len(ch)}, differing or not found: {len(diff)}")
    for c in diff:
        print("  DIFF", c[:4])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["stable", "report"], required=True)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples (stable part)")
    a = ap.parse_args()
    if a.part == "stable":
        stable_part(a.limit)
    else:
        report()
