"""Phase 11: candidate-set arms under the final rule, and Wilson intervals for the headline tables.

    python experiments/phase11_arms.py --part compute --workers 3     # pure Python, no PySR; resumable
    python experiments/phase11_arms.py --part report                  # -> phase11/arms.md

A fixed re-analysis of the 1,560 saved searches of Phase 9 (`experiments/phase9.py`). Nothing of the rule is varied:
the refit (`symiv.selection.score`, 4 starts, the run's seed), the statistic (J under the pilot robust weight), the
penalty (BIC) and the structure term (w = 0.5) are those of `phase9.analyze`. Only the candidate set changes.

The pilot weight is `symiv.gmm.pilot_weight(X, y, crit, kind="robust")`: the residuals of a sieve-2SLS fit of y on X.
It does not take the candidates as an argument, `phase9.analyze` computes it once per run before any candidate is
scored, and so does this script: every arm of a run is scored with the same matrix, and a candidate's refit and score
do not depend on the arm. Each distinct candidate is therefore refitted once per run and the arms are subsets of the
scored candidates. `phase9/analysis.jsonl` holds the pick of each of its arms, not the candidates' J, so the candidates
are refitted here (with the functions `phase9.analyze` calls) and their J and scores are saved in `arms.jsonl`.

Arms (a candidate that several sources propose belongs to each of them):
- a: plain PySR front + distilled front + library path + templates (the method; must equal Phase 9's pick)
- b: templates only (no search)
- c: plain PySR front + templates (no instrument used in generating candidates)
- d: plain + distilled + library path (everything except the templates; Phase 9's "base")
- e: distilled front + templates
The two-regressor law has no templates and no library path: there arm b is empty (not defined), a = d = plain +
distilled, c = plain front, e = distilled front.

For arm b the S statistic of the selected template is computed with `symiv.identification.identification_report`
called with no other candidates, which is the computation of `S_selected` in Phase 9.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.stats import binomtest  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import phase9  # noqa: E402
from phase2_report import wilson  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase9 import HELD_DESIGNS, HELD_LAWS, LADDER_PI, LAW_LABEL, MAIN_DESIGNS, MAIN_LAWS, key, read  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.metrics import relative_error  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase11"
ARMS_FILE = OUT_DIR / "arms.jsonl"
REPORT = OUT_DIR / "arms.md"
ARM_SETS = {
    "a": {"plain", "distill", "library", "templates"},
    "b": {"templates"},
    "c": {"plain", "templates"},
    "d": {"plain", "distill", "library"},
    "e": {"distill", "templates"},
}
ARM_LABEL = {"a": "(a) all four", "b": "(b) templates only", "c": "(c) plain + templates",
             "d": "(d) all but templates", "e": "(e) distilled + templates"}
ID_KEYS = ("grid", "design", "law", "n", "seed", "setting", "params")


# ------------------------------------------------------------------ compute


def compute(rec: dict, saved: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
    X, y, law, d = s.X, s.y, s.law, s.X.shape[1]
    crit = default_criterion(s)
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)  # as in phase9.analyze: once per run, before any candidate

    sets = {g: list(rec["fronts"][g]["exprs"]) for g in phase9.GENS}
    if d == 1:
        sets["library"] = library_path_candidates(X, y, crit)
        sets["templates"] = list(TEMPLATES.values())
    canon: dict[str, dict] = {}
    for name, exprs in sets.items():
        for e in exprs:
            c = canon.setdefault(str(sp.sympify(e)), dict(sets=[]))
            if name not in c["sets"]:
                c["sets"].append(name)
    fitted = {}
    for expr, c in canon.items():
        cand = score(expr, X, y, crit, n_starts=4, seed=rec["seed"], weight=W, structure=selection.STRUCTURE)
        rr = form_recovered(expr, law, X)
        c.update(expr=expr, p=cand.n_constants, nodes=n_nodes(expr), J=float(cand.fit.J), score=float(cand.mmsc),
                 recovered=bool(rr.recovered))
        fitted[expr] = str(cand.fitted_expr)
    cands = list(canon.values())  # in the order of phase9.analyze: ties are broken by it

    out = {k: rec[k] for k in ID_KEYS}
    out.update(K=crit.K, d=d, candidates=cands, arms={})
    for arm, members in ARM_SETS.items():
        pool = [c for c in cands if members & set(c["sets"])]
        if not pool:
            continue
        best = min(pool, key=lambda c: (c["score"], c["p"], c["nodes"]))
        out["arms"][arm] = dict(n_candidates=len(pool), coverage=any(c["recovered"] for c in pool), found=best["expr"],
                                expr=fitted[best["expr"]], sets=best["sets"], p=best["p"], recovered=best["recovered"],
                                J=best["J"], score=best["score"], rel_error=relative_error(fitted[best["expr"]], law, X))

    def same(mine: dict, theirs: dict) -> dict:
        return dict(found=mine["found"] == theirs["found"], fitted=mine["expr"] == theirs["expr"],
                    recovered=mine["recovered"] == theirs["recovered"], n_candidates=mine["n_candidates"] == theirs["n_candidates"])

    out["agree"] = dict(a_vs_method=same(out["arms"]["a"], saved["arms"]["tmpl"]), d_vs_base=same(out["arms"]["d"], saved["arms"]["base"]))
    t1 = time.time()
    if "b" in out["arms"]:
        b = out["arms"]["b"]
        rep = identification_report(b["expr"], [], X, y, crit, seed=rec["seed"])
        b.update(S_selected=rep.S_selected, critical=rep.critical)
    out["secs"] = dict(score=t1 - t0, S=time.time() - t1)
    return out


def _safe(rec: dict, saved: dict) -> dict:
    try:
        return compute(rec, saved)
    except Exception:
        return {k: rec[k] for k in ID_KEYS} | {"error": traceback.format_exc()}


def compute_all(workers: int, limit: int | None) -> None:
    runs = phase9.all_runs()
    saved = {key(r): r for r in read(phase9.ANALYSIS) if "error" not in r}
    done = {key(r) for r in read(ARMS_FILE) if "error" not in r}
    todo = [(k, r) for k, r in runs.items() if k not in done and k in saved][:limit]
    print(f"{len(todo)} runs to do ({len(done)} done; {len(runs)} searches, {len(saved)} analysed in phase 9)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, ARMS_FILE.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r, saved[k]) for k, r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 25 == 0 or i == len(todo) or "error" in out:
                print(f"[{i}/{len(todo)}] {time.time() - t0:6.0f}s{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print("compute done", flush=True)


# ------------------------------------------------------------------ report


def rate(xs) -> str:
    xs = list(xs)
    return wilson(int(sum(xs)), len(xs))


def pct(xs) -> str:
    xs = list(xs)
    return f"{100 * np.mean(xs):.0f}%" if xs else "–"


def rec_of(rs: list[dict], arm: str) -> list[bool]:
    return [r["arms"][arm]["recovered"] for r in rs if arm in r["arms"]]


def paired(rs: list[dict], arm: str) -> str:
    """Arm against (a) on the runs where the arm is defined: runs gained / lost and the exact McNemar p
    (two-sided binomial test on the discordant runs, as `phase4_report.mcnemar`)."""
    both = [r for r in rs if arm in r["arms"]]
    if not both:
        return "–"
    x, a = rec_of(both, arm), rec_of(both, "a")
    gained = sum(u and not v for u, v in zip(x, a))
    lost = sum(v and not u for u, v in zip(x, a))
    p = binomtest(gained, gained + lost).pvalue if gained + lost else 1.0
    ptxt = f"p = {p:.3f}" if p >= 0.001 else f"p = {p:.1e}"
    return f"{sum(x)}/{len(x)} vs. {sum(a)}/{len(a)}: +{gained} / −{lost} ({ptxt})"


def report() -> None:
    rows = list({key(r): r for r in read(ARMS_FILE) if "error" not in r}.values())
    errors = [r for r in read(ARMS_FILE) if "error" in r]
    p9 = {key(r): r for r in read(phase9.ANALYSIS) if "error" not in r}
    summary = (phase9.OUT_DIR / "summary.md").read_text(encoding="utf-8").splitlines()
    L: list[str] = []
    w = L.append
    arms = list(ARM_SETS)

    main = [r for r in rows if r["grid"] == "main"]
    strong = [r for r in main if r["design"] != "D5"]
    d5 = [r for r in main if r["design"] == "D5"]
    ladder = [r for r in rows if r["grid"] == "ladder"]
    held = [r for r in rows if r["grid"] == "heldout"]
    one = lambda rs: [r for r in rs if r["d"] == 1]  # noqa: E731

    w("# Phase 11: candidate-set arms under the final rule, and Wilson intervals for the headline tables\n")
    w(f"Generated by `experiments/phase11_arms.py` from {len(rows)} runs ({len(errors)} errors; Phase 9 analysed {len(p9)}), "
      "the saved searches of Phase 9, n = 2000. No new search. Each distinct candidate of a run is refitted once by "
      "`symiv.selection.score` (4 starts, the run's seed) under the run's pilot robust weight, which is computed once per run from "
      "a sieve-2SLS fit and does not depend on the candidates; the arms select among subsets of the scored candidates by "
      "J + BIC + the structure term (w = 0.5), ties broken as in Phase 9. Recovery = the selected formula has the true form. "
      "Rates are k/n with a 95% Wilson interval (percent).\n")
    w("Arms: **(a)** plain PySR front + distilled front + library path + the 11 templates (the method); **(b)** the templates only; "
      "**(c)** plain front + templates; **(d)** plain + distilled + library path, no templates (Phase 9's \"base\"); "
      "**(e)** distilled front + templates. A candidate proposed by several sources belongs to each of them. The two-regressor "
      "law has no templates and no library path: arm (b) is not defined there (–) and is summarized over the one-regressor "
      "runs; (a) = (d) = plain + distilled, (c) = the plain front, (e) = the distilled front.\n")

    # ---- agreement
    w("## 1. Arms\n")
    w("### 1.1 Agreement with Phase 9\n")
    for label, k, theirs in (("Arm (a) against Phase 9's method", "a_vs_method", "tmpl"), ("Arm (d) against Phase 9's base", "d_vs_base", "base")):
        ag = [r["agree"][k] for r in rows]
        w(f"- {label}, run by run over {len(rows)} runs: same selected candidate in {sum(x['found'] for x in ag)}; same fitted formula "
          f"(string with all digits) in {sum(x['fitted'] for x in ag)}; same recovery flag in {sum(x['recovered'] for x in ag)}; "
          f"same number of candidates in {sum(x['n_candidates'] for x in ag)}.")
    bad = [r for r in rows if not (r["agree"]["a_vs_method"]["found"] and r["agree"]["a_vs_method"]["recovered"])]
    for r in bad:
        w(f"  - DISAGREEMENT {r['grid']} {r['design']} {r['law']} seed={r['seed']} {r['setting']}: here `{r['arms']['a']['found']}`, "
          f"Phase 9 `{p9[key(r)]['arms']['tmpl']['found']}`.")
    missing = sorted(set(p9) - {key(r) for r in rows})
    w(f"- Runs of Phase 9 not analysed here: {len(missing)}.\n")

    def arm_table(cells: list[tuple[str, list[dict]]]) -> None:
        w("| Runs | n | " + " | ".join(ARM_LABEL[a] for a in arms) + " |")
        w("|---|---|" + "---|" * len(arms))
        for label, rs in cells:
            if rs:
                w(f"| {label} | {len(rs)} | " + " | ".join(rate(rec_of(rs, a)) for a in arms) + " |")
        w("")

    w("### 1.2 One row per grid\n")
    arm_table([("Main grid, D1–D4", strong), ("Main grid, D1–D4, one-regressor laws", one(strong)),
               ("Main grid, D5 (weak instrument)", d5), ("Main grid, D5, one-regressor laws", one(d5)),
               ("Main grid, all", main), ("Ladder, π = 0.2–0.5", ladder), ("Held-out laws and designs", held),
               ("All runs", rows), ("All runs, one-regressor laws", one(rows))])

    w("### 1.3 Main grid by law\n")
    w("Strong-instrument designs (D1–D4):\n")
    arm_table([(LAW_LABEL[law], [r for r in strong if r["law"] == law]) for law in MAIN_LAWS] + [("All laws", strong)])
    w("Weak instrument (D5):\n")
    arm_table([(LAW_LABEL[law], [r for r in d5 if r["law"] == law]) for law in MAIN_LAWS] + [("All laws", d5)])

    def by_design(rs: list[dict], laws, designs, f) -> None:
        w("| Law | " + " | ".join(designs) + " |")
        w("|---|" + "---|" * len(designs))
        for law in laws:
            w(f"| {LAW_LABEL[law]} | " + " | ".join(f([r for r in rs if r["law"] == law and r["design"] == dd]) for dd in designs) + " |")
        w("")

    w("By design, in the layout of the paper's main-grid table, one table per arm:\n")
    for a in arms:
        w(f"Arm {ARM_LABEL[a]}:\n")
        by_design(main, MAIN_LAWS, MAIN_DESIGNS, lambda rs, a=a: rate(rec_of(rs, a)) if rs else "–")

    w("### 1.4 Held-out grid by law\n")
    hl = ("log", "power") + HELD_LAWS
    w("Pooled over the designs of the grid (D7 and D8 for the log and power laws; D1, D7 and D8 for the four held-out laws):\n")
    arm_table([(LAW_LABEL[law], [r for r in held if r["law"] == law]) for law in hl]
              + [("Tuning laws, held-out designs (D7, D8)", [r for r in held if r["law"] in ("log", "power")]),
                 ("Held-out laws, tuning design (D1)", [r for r in held if r["design"] == "D1"]),
                 ("Held-out laws, held-out designs", [r for r in held if r["design"] != "D1" and r["law"] in HELD_LAWS]),
                 ("All held-out cells", held)])
    w("By cell:\n")
    arm_table([(f"{dd} · {LAW_LABEL[law]}", [r for r in held if r["design"] == dd and r["law"] == law])
               for dd in ("D1",) + HELD_DESIGNS for law in hl])

    w("### 1.5 Ladder by instrument strength\n")
    w("D1 with first-stage coefficient π (π = 0.1 and π = 1 are the D5 and D1 cells of the main grid).\n")

    def ladder_cell(pi, law, source):
        if pi == 0.1:
            return [r for r in source if r["grid"] == "main" and r["design"] == "D5" and r["law"] == law]
        if pi == 1.0:
            return [r for r in source if r["grid"] == "main" and r["design"] == "D1" and r["law"] == law]
        return [r for r in source if r["grid"] == "ladder" and r["law"] == law and r["params"].get("pi") == pi]

    arm_table([(f"π = {pi:g} · {LAW_LABEL[law]}", ladder_cell(pi, law, rows)) for pi in (0.1,) + LADDER_PI + (1.0,) for law in ("log", "power")])

    w("### 1.6 Paired comparisons against arm (a) on the same runs\n")
    w("Each entry: recovered by the arm vs. by (a), runs gained / lost by the arm relative to (a), exact McNemar p (two-sided). "
      "Arm (b) over the runs where it is defined (one-regressor laws).\n")
    others = [a for a in arms if a != "a"]
    w("| Runs | n | " + " | ".join(ARM_LABEL[a] for a in others) + " |")
    w("|---|---|" + "---|" * len(others))
    blocks = ([("Main grid, D1–D4, all laws", strong)] + [(f"Main grid, D1–D4, {LAW_LABEL[law]}", [r for r in strong if r["law"] == law]) for law in MAIN_LAWS]
              + [("Main grid, D5, all laws", d5)] + [(f"Main grid, D5, {LAW_LABEL[law]}", [r for r in d5 if r["law"] == law]) for law in MAIN_LAWS]
              + [("Ladder, π = 0.2–0.5", ladder), ("Held-out, all cells", held)]
              + [(f"Held-out, {LAW_LABEL[law]}", [r for r in held if r["law"] == law]) for law in hl] + [("All runs", rows)])
    for label, rs in blocks:
        if rs:
            w(f"| {label} | {len(rs)} | " + " | ".join(paired(rs, a) for a in others) + " |")
    w("")

    w("### 1.7 Arm (b): the selected template and the run's own S test\n")
    w("S statistic of the template selected by arm (b), computed as `S_selected` in Phase 9 (`identification_report`; 5% critical "
      "value of χ²(K)). \"Rejected\" = S above the critical value. For comparison, the same for the pick of arm (a), from "
      "`phase9/analysis.jsonl`. \"Template has the law\" = one of the 11 templates has the true form (log, power, kink, saturation).\n")
    hasb = [r for r in rows if "b" in r["arms"]]
    samepick = [r for r in hasb if r["arms"]["b"]["expr"] == p9[key(r)]["arms"]["tmpl"]["expr"]]
    close = sum(abs(r["arms"]["b"]["S_selected"] - p9[key(r)]["diagnostic"]["S_selected"]) <= 1e-6 * max(1.0, abs(r["arms"]["b"]["S_selected"]))
                for r in samepick)
    rej_b = lambda rs: [r["arms"]["b"]["S_selected"] > r["arms"]["b"]["critical"] for r in rs if "b" in r["arms"]]  # noqa: E731
    rej_a = lambda rs: [p9[key(r)]["diagnostic"]["S_selected"] > p9[key(r)]["diagnostic"]["critical"] for r in rs if "b" in r["arms"]]  # noqa: E731
    w("| Runs (one-regressor laws) | n | (b) pick rejected | (b) rejected, among picks with the true form | (b) rejected, among picks with a wrong form | (a) pick rejected |")
    w("|---|---|---|---|---|---|")
    tl = ("log", "power", "kink", "saturation")
    sblocks = ([("Main grid, D1–D4", one(strong))] + [(f"Main grid, D1–D4, {LAW_LABEL[law]}", [r for r in strong if r["law"] == law]) for law in tl]
               + [("Main grid, D5", one(d5)), ("Ladder, π = 0.2–0.5", ladder), ("Held-out, all cells", held),
                  ("Held-out, tuning laws (template has the law)", [r for r in held if r["law"] in ("log", "power")]),
                  ("Held-out, held-out laws (no template has the law)", [r for r in held if r["law"] in HELD_LAWS])]
               + [(f"Held-out, {LAW_LABEL[law]}", [r for r in held if r["law"] == law]) for law in HELD_LAWS]
               + [("All one-regressor runs", hasb)])
    for label, rs in sblocks:
        rs = [r for r in rs if "b" in r["arms"]]
        if rs:
            right = [r for r in rs if r["arms"]["b"]["recovered"]]
            wrong = [r for r in rs if not r["arms"]["b"]["recovered"]]
            w(f"| {label} | {len(rs)} | {rate(rej_b(rs))} | {rate(rej_b(right))} | {rate(rej_b(wrong))} | {rate(rej_a(rs))} |")
    w("")
    w(f"Check: in the {len(samepick)} runs where arm (b) and the method select the same fitted formula, the S statistic computed here "
      f"equals the one saved by Phase 9 (relative difference below 1e-6) in {close}.\n")

    # ---- Wilson intervals for the paper's tables
    a9 = list(p9.values())
    m9 = [r for r in a9 if r["grid"] == "main"]
    h9 = [r for r in a9 if r["grid"] == "heldout"]
    r9 = lambda rs, arm="tmpl": [r["arms"][arm]["recovered"] for r in rs]  # noqa: E731
    c9 = lambda rs, arm="tmpl": [r["arms"][arm]["coverage"] for r in rs]  # noqa: E731
    checks = []  # (description, ok)

    def row_of(first: str, second: str | None = None) -> list[str] | None:
        for line in summary:
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if line.startswith("|") and cells[0] == first and (second is None or cells[1] == second):
                return cells
        return None

    def check_cell(label: str, rs: list[dict]) -> None:
        cells = row_of(label)
        ok = (cells is not None and cells[1] == str(len(rs)) and cells[3] == rate(r9(rs, "base")) and cells[4] == f"**{rate(r9(rs))}**"
              and cells[2] == f"{pct(c9(rs, 'base'))} / {pct(c9(rs))}")
        checks.append((label, ok))

    w("## 2. Wilson intervals for the tables of the paper's Section 5\n")
    w("Counts from `phase9/analysis.jsonl` (the method as evaluated in Phase 9; no refit). Each entry is count/total (percent, "
      "95% Wilson interval in percent), z = 1.96, the `wilson` helper of `phase2_report.py`.\n")
    w("### 2.1 Main grid (paper: form recovery by law and design)\n")
    w("Recovery of the method:\n")
    by_design(m9, MAIN_LAWS, MAIN_DESIGNS, lambda rs: rate(r9(rs)) if rs else "–")
    w("Recovery from the same candidates without the templates (the figures in parentheses in the paper's table):\n")
    by_design(m9, MAIN_LAWS, MAIN_DESIGNS, lambda rs: rate(r9(rs, "base")) if rs else "–")
    for law in MAIN_LAWS:
        for dd in MAIN_DESIGNS:
            rs = [r for r in m9 if r["law"] == law and r["design"] == dd]
            if rs:
                check_cell(f"{dd} · {LAW_LABEL[law]}", rs)
    s9 = [r for r in m9 if r["design"] != "D5"]
    w("Pooled rates quoted with the table:\n")
    w("| Runs | Method | Without the templates |")
    w("|---|---|---|")
    for label, rs in ([("D1–D4, all laws", s9)] + [(f"D1–D4, {LAW_LABEL[law]}", [r for r in s9 if r["law"] == law]) for law in MAIN_LAWS]
                      + [("D5, all laws", [r for r in m9 if r["design"] == "D5"])]):
        w(f"| {label} | {rate(r9(rs))} | {rate(r9(rs, 'base'))} |")
    w("")

    w("### 2.2 Instrument strength (paper: the ladder)\n")
    w("| π | Recovery: log | Recovery: power | Reported identified (both laws) | Right form when identified (both laws) |")
    w("|---|---|---|---|---|")
    for pi in (0.1,) + LADDER_PI + (1.0,):
        cells, both = [], []
        for law in ("log", "power"):
            rs = ladder_cell(pi, law, a9)
            both += rs
            cells.append(rate(r9(rs)))
            ident = [r for r in rs if r["diagnostic"]["verdict"] == "identified"]
            srow = row_of(f"{pi:g}", LAW_LABEL[law])
            v = [r["diagnostic"]["verdict"] for r in rs]
            ok = (srow is not None and srow[2] == str(len(rs)) and srow[5] == f"**{rate(r9(rs))}**" and srow[4] == rate(r9(rs, "base"))
                  and srow[7] == f"{pct(x == 'identified' for x in v)} / {pct(x == 'weakly identified' for x in v)} / {pct(x == 'rejected' for x in v)}"
                  and srow[8] == (rate(r9(ident)) if ident else "–"))
            checks.append((f"ladder π = {pi:g} · {LAW_LABEL[law]}", ok))
        ident = [r for r in both if r["diagnostic"]["verdict"] == "identified"]
        w(f"| {pi:g} | {cells[0]} | {cells[1]} | {rate(r['diagnostic']['verdict'] == 'identified' for r in both)} | "
          f"{rate(r9(ident)) if ident else '–'} |")
    w("")
    w("Per law, for the last two columns:\n")
    w("| π | Law | Reported identified | Right form when identified |")
    w("|---|---|---|---|")
    for pi in (0.1,) + LADDER_PI + (1.0,):
        for law in ("log", "power"):
            rs = ladder_cell(pi, law, a9)
            ident = [r for r in rs if r["diagnostic"]["verdict"] == "identified"]
            w(f"| {pi:g} | {LAW_LABEL[law]} | {rate(r['diagnostic']['verdict'] == 'identified' for r in rs)} | {rate(r9(ident)) if ident else '–'} |")
    w("")

    w("### 2.3 Held-out laws and designs (paper: coverage → recovery by law and design)\n")
    w("The D1 cells of the log and power laws are those of the main grid (50 runs), as in the paper's table.\n")

    def held_cell(law, dd):
        return [r for r in (m9 if dd == "D1" and law in ("log", "power") else h9) if r["law"] == law and r["design"] == dd]

    hd = ("D1",) + HELD_DESIGNS
    for title, f in (("Some candidate has the true form (coverage):", lambda rs: rate(c9(rs))), ("Form recovery:", lambda rs: rate(r9(rs)))):
        w(title + "\n")
        w("| Law | " + " | ".join(hd) + " |")
        w("|---|" + "---|" * len(hd))
        for law in hl:
            w(f"| {LAW_LABEL[law]} | " + " | ".join(f(held_cell(law, dd)) for dd in hd) + " |")
        w("")
    for law in hl:
        for dd in hd:
            if not (dd == "D1" and law in ("log", "power")):
                check_cell(f"{dd} · {LAW_LABEL[law]}", held_cell(law, dd))
    w("Blocks quoted with the table:\n")
    w("| Runs | Coverage | Recovery |")
    w("|---|---|---|")
    hblocks = [("Tuning laws, tuning design (D1; log and power laws)", [r for r in m9 if r["design"] == "D1" and r["law"] in ("log", "power")]),
               ("Held-out laws, tuning design (D1)", [r for r in h9 if r["design"] == "D1"]),
               ("Tuning laws, held-out designs (D7, D8)", [r for r in h9 if r["design"] != "D1" and r["law"] in ("log", "power")]),
               ("Held-out laws, held-out designs", [r for r in h9 if r["design"] != "D1" and r["law"] in HELD_LAWS]),
               ("Held-out laws, all designs", [r for r in h9 if r["law"] in HELD_LAWS])]
    for label, rs in hblocks:
        w(f"| {label} | {rate(c9(rs))} | {rate(r9(rs))} |")
        if row_of(label) is not None:
            check_cell(label, rs)
    for law in HELD_LAWS:
        rs = [r for r in h9 if r["law"] == law]
        w(f"| {LAW_LABEL[law]}, D1 + D7 + D8 | {rate(c9(rs))} | {rate(r9(rs))} |")
    w("")
    w("### 2.4 Check against `phase9/summary.md`\n")
    w(f"Rows of `summary.md` compared with the counts above (number of runs, coverage percentages, recovery of the base and of the "
      f"method as printed, and for the ladder the verdict shares and the right-form rate among \"identified\"): "
      f"{sum(ok for _, ok in checks)} of {len(checks)} rows match exactly.")
    for label, ok in checks:
        if not ok:
            w(f"- MISMATCH: {label}")
    # ---- a menu of forms and a specification test in place of the criterion
    from scipy.stats import chi2

    def test_pick(r: dict, members: set, rule: str) -> dict | None:
        """Among the candidates of `members` that Hansen's J test does not reject at 5% (pilot-weight J against
        chi-square with K - p degrees of freedom), the simplest (fewest constants, then nodes, then J) or the one
        with the highest p-value. None when every candidate is rejected."""
        K = r["K"]
        pool = [c for c in r["candidates"] if members & set(c["sets"]) and np.isfinite(c["J"]) and K - c["p"] > 0]
        keep = [c for c in pool if c["J"] <= chi2.ppf(0.95, K - c["p"])]
        if not keep:
            return None
        if rule == "simplest":
            return min(keep, key=lambda c: (c["p"], c["nodes"], c["J"]))
        return max(keep, key=lambda c: chi2.sf(c["J"], K - c["p"]))

    TESTS = [("Menu + test, simplest not rejected", ARM_SETS["b"], "simplest"),
             ("Menu + test, highest p-value", ARM_SETS["b"], "pvalue"),
             ("All four sources + test, simplest not rejected", ARM_SETS["a"], "simplest")]

    def test_rec(rs: list[dict], members: set, rule: str) -> list[bool]:
        out = []
        for r in rs:
            c = test_pick(r, members, rule)
            out.append(bool(c and c["recovered"]))
        return out

    def test_table(cells: list[tuple[str, list[dict]]]) -> None:
        w("| Runs | n | (a) the method | (b) templates, criterion | " + " | ".join(t[0] for t in TESTS) + " | Menu: every form rejected | Menu: true form rejected |")
        w("|---|---|---|---|" + "---|" * len(TESTS) + "---|---|")
        for label, rs in cells:
            rs = one(rs)
            if not rs:
                continue
            none = [test_pick(r, ARM_SETS["b"], "simplest") is None for r in rs]
            true_rej = []
            for r in rs:
                tr = [c for c in r["candidates"] if "templates" in c["sets"] and c["recovered"] and np.isfinite(c["J"])]
                if tr:
                    true_rej.append(all(c["J"] > chi2.ppf(0.95, r["K"] - c["p"]) for c in tr))
            w(f"| {label} | {len(rs)} | {rate(rec_of(rs, 'a'))} | {rate(rec_of(rs, 'b'))} | "
              + " | ".join(rate(test_rec(rs, m, rule)) for _, m, rule in TESTS)
              + f" | {rate(none)} | {rate(true_rej) if true_rej else '–'} |")
        w("")

    w("\n## 3. A menu of forms and a specification test in place of the criterion\n")
    w("The route of applied work without a formula search: a list of parametric forms, each fitted by GMM and tested by the test of "
      "overidentifying restrictions against the nonparametric alternative spanned by the sieve instruments, and the simplest form "
      "that is not rejected is kept. Here the list is the 11 templates, the statistic is the pilot-weight J of each candidate as "
      "scored above (the weight comes from a sieve-2SLS fit and is the same for all candidates), the critical value is chi-square "
      "with K − p degrees of freedom at 5%, and \"simplest\" is fewest constants, then fewest nodes, then lowest J. A second version "
      "keeps the form with the highest p-value. A run in which every form is rejected returns no formula and counts as not "
      "recovered. The third column applies the same test rule to the method's own candidates. One-regressor runs only (the "
      "templates have one regressor). \"Menu: true form rejected\" is over the runs in which a template has the true form.\n")
    test_table([("Main grid, D1–D4", strong), ("Main grid, D5 (weak instrument)", d5), ("Ladder, π = 0.2–0.5", ladder),
                ("Held-out laws (D1 + D7 + D8)", [r for r in held if r["law"] in HELD_LAWS]),
                ("Main laws on held-out designs", [r for r in held if r["law"] not in HELD_LAWS]), ("All runs", rows)])
    w("By law, strong-instrument designs of the main grid (D1–D4):\n")
    test_table([(LAW_LABEL[law], [r for r in strong if r["law"] == law]) for law in MAIN_LAWS])
    w("By law, weak instrument (D5):\n")
    test_table([(LAW_LABEL[law], [r for r in d5 if r["law"] == law]) for law in MAIN_LAWS])
    w("Held-out laws:\n")
    test_table([(LAW_LABEL[law], [r for r in held if r["law"] == law]) for law in HELD_LAWS])
    for label, members, rule in TESTS[:1] + TESTS[2:]:
        rs = one(rows)
        x, a = test_rec(rs, members, rule), rec_of(rs, "a")
        gained = sum(u and not v for u, v in zip(x, a))
        lost = sum(v and not u for u, v in zip(x, a))
        pv = binomtest(gained, gained + lost).pvalue if gained + lost else 1.0
        w(f"- {label} against the method, all one-regressor runs: {sum(x)}/{len(x)} vs. {sum(a)}/{len(a)}: +{gained} / −{lost} (p = {pv:.2g}).")
    w("")

    if errors:
        w("\n## Errors\n")
        for r in errors:
            w(f"- {r['grid']} {r['design']} {r['law']} seed={r['seed']} {r['setting']}: `{r['error'].strip().splitlines()[-1]}`")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} runs)")
    n_bad = len(bad) + len(missing) + sum(not ok for _, ok in checks) + len(errors)
    if n_bad:
        print(f"CHECKS FAILED: {len(bad)} disagreements of arm (a), {len(missing)} runs missing, "
              f"{sum(not ok for _, ok in checks)} summary rows not matched, {len(errors)} errors")
        sys.exit(1)
    print("all checks passed")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["compute", "report"])
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.part == "compute":
        compute_all(args.workers, args.limit)
    else:
        sys.stdout.reconfigure(encoding="utf-8")
        report()


if __name__ == "__main__":
    main()
