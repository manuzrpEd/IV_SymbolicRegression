"""Phase 9: the method as it is presented, on the main grid, across instrument strengths and on held-out laws and
designs; and how often the formula is right when the diagnostic says "identified".

    python experiments/phase9.py --part search --grid main ladder heldout --shard 0 --of 2   # PySR; resumable
    python experiments/phase9.py --part analyze --workers 8                                  # pure Python; resumable
    python experiments/phase9.py --part report                                               # -> phase9/summary.md

The method (README §12.6, point 4): candidates from plain PySR, from PySR distilled from the sieve-2SLS curve, from
the library path and from the template library; selection by the pilot-robust-weight J with BIC and the structure
term (the defaults of symiv.selection); then the identification diagnostic (symiv.identification). Earlier phases
evaluated its parts on different runs. Here the whole chain is applied to every run.

Grids (n = 2000 throughout; plain and distilled searches with the Phase 2-6 budget):
- main:    the Phase 4 breadth cells, 5 laws x D1-D5. The saved Phase 4 fronts (plain and distilled; 12 or 50 seeds)
           are reused, and seeds 12-29 are searched for the cells that had 12, so that every cell has at least 30.
- ladder:  D1 with pi = 0.2, 0.3 and 0.5, log and power laws, seeds 0-29: instrument strengths between the weak
           design D5 (pi = 0.1) and D1 (pi = 1), which the main grid holds.
- heldout: laws and designs fixed before any of these runs and used in no earlier experiment (symiv.dgp): four
           laws (log1p, inverse, expsat, shiftpower) on D1; the log and power laws on the designs D7 (uniform
           instrument, Student-t(5) shocks) and D8 (first stage in Z^2 only); and the four laws on D7 and D8.
           Seeds 0-29. Every choice of the method was made on D1-D6 and the earlier laws.

Arms, on identical data and candidates (each distinct candidate is refitted once):
- base:  plain + distilled + library path
- tmpl:  base + the 11 templates (the method)
- loo:   base + the templates that cannot represent the true law (leave the truth out): what the template library
         costs or gains when the law is not one of its shapes. Defined where some template has the true form.
For two-regressor laws there are no templates and no library path, and the three arms coincide.
The diagnostic is computed for the pick of the method (tmpl).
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
from collections import defaultdict  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from phase2_report import wilson  # noqa: E402
from phase4 import OUT_DIR as PHASE4_DIR  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase4_report import mcnemar  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.gmm import fit_gmm, pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.metrics import extrapolation_error, relative_error  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402
from symiv.selection import mmsc, n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase9"
ANALYSIS = OUT_DIR / "analysis.jsonl"
REPORT = OUT_DIR / "summary.md"
N = 2000
SEEDS = 30
GENS = ("plain", "distill")
MAIN_LAWS = ("log", "power", "kink", "saturation", "cobb_douglas")
MAIN_DESIGNS = ("D1", "D2", "D3", "D4", "D5")
LADDER_PI = (0.2, 0.3, 0.5)
HELD_LAWS = ("log1p", "inverse", "expsat", "shiftpower")
HELD_DESIGNS = ("D7", "D8")
ARMS = ("base", "tmpl", "loo")
LAW_LABEL = {"log": "1 + 2 log x", "power": "2 x^0.7", "kink": "x − 0.8 max(x − 1.5, 0)", "saturation": "3x / (1 + x)",
             "cobb_douglas": "1.5 x1^0.3 x2^0.5", "log1p": "2 log(1 + 1.5x)", "inverse": "3 − 1.2 / x",
             "expsat": "3 (1 − exp(−0.8x))", "shiftpower": "1 + 2 x^0.4"}
WRONG_NEAR = 0.1  # a wrong form within this error (in sd of f0) is counted as "close"


def unit(grid, design, law, seed, setting="default", params=None) -> dict:
    return dict(grid=grid, design=design, law=law, n=N, seed=seed, setting=setting, params=params or {},
                ops="default", gens=list(GENS))


def key(r: dict) -> tuple:
    return (r["grid"], r["design"], r["law"], r["seed"], r["setting"])


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


def saved_main() -> dict[tuple, dict]:
    """The Phase 4 breadth runs (12 or 50 seeds per cell) with their plain and distilled fronts, as `main` records."""
    out = {}
    for f in sorted(PHASE4_DIR.glob("runs-*.jsonl")):
        for r in read(f):
            if r["grid"] == "breadth" and r["ops"] == "default" and all(g in r["fronts"] for g in GENS):
                r = dict(r, grid="main", fronts={g: r["fronts"][g] for g in GENS}, source="phase4")
                out[key(r)] = r
    return out


def units(grid: str):
    """The new searches of a grid. Seeds are the outer loop, so an interrupted job leaves the cells balanced."""
    if grid == "main":
        have = saved_main()
        for seed in range(SEEDS):
            for design in MAIN_DESIGNS:
                for law in MAIN_LAWS:
                    u = unit("main", design, law, seed)
                    if not (design == "D3" and law == "cobb_douglas") and key(u) not in have:
                        yield u
    elif grid == "ladder":
        for seed in range(SEEDS):
            for pi in LADDER_PI:
                for law in ("log", "power"):
                    yield unit("ladder", "D1", law, seed, f"pi{pi:g}", {"pi": pi})
    elif grid == "heldout":
        for seed in range(SEEDS):
            for law in HELD_LAWS:
                yield unit("heldout", "D1", law, seed)
            for design in HELD_DESIGNS:
                for law in ("log", "power") + HELD_LAWS:
                    yield unit("heldout", design, law, seed)
    else:
        raise ValueError(grid)


def all_runs() -> dict[tuple, dict]:
    runs = saved_main()
    for f in sorted(OUT_DIR.glob("runs-*.jsonl")):
        for r in read(f):
            if not r["errors"]:
                runs[key(r)] = r
    return runs


# ------------------------------------------------------------------ search


def search(grids: list[str], shard: int, of: int, limit: int | None) -> None:
    from phase4 import run

    for grid in grids:
        done = {key(r) for f in OUT_DIR.glob("runs-*.jsonl") for r in read(f) if not r["errors"]}
        todo = [u for i, u in enumerate(units(grid)) if i % of == shard and key(u) not in done][:limit]
        print(f"{grid} shard {shard}/{of}: {len(todo)} runs to do", flush=True)
        out_file = OUT_DIR / f"runs-{grid}-{shard}.jsonl"
        for i, u in enumerate(todo, 1):
            t = time.time()
            rec = run(u)
            with out_file.open("a") as f:
                f.write(json.dumps(rec) + "\n")
            errs = f" errors: {sorted(rec['errors'])}" if rec["errors"] else ""
            print(f"[{i}/{len(todo)}] {u['grid']:7s} {u['design']} {u['setting']:7s} {u['law']:12s} seed={u['seed']:2d} "
                  f"{time.time() - t:5.0f}s{errs}", flush=True)
    print("search done", flush=True)


# ------------------------------------------------------------------ analysis


def analyze(rec: dict) -> dict:
    warnings.filterwarnings("ignore")
    s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
    X, y, law, n, d = s.X, s.y, s.law, s.n, s.X.shape[1]
    crit = default_criterion(s)
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)  # one weight for every candidate, as in phase4_analysis

    sets = {g: list(rec["fronts"][g]["exprs"]) for g in GENS}
    if d == 1:
        sets["library"] = library_path_candidates(X, y, crit)
        sets["templates"] = list(TEMPLATES.values())
    canon: dict[str, dict] = {}
    for name, exprs in sets.items():
        for e in exprs:
            c = canon.setdefault(str(sp.sympify(e)), dict(sets=[]))
            if name not in c["sets"]:
                c["sets"].append(name)
    for expr, c in canon.items():
        cand = score(expr, X, y, crit, n_starts=4, seed=rec["seed"], weight=W, structure=selection.STRUCTURE)
        rr = form_recovered(expr, law, X)
        c.update(expr=expr, p=cand.n_constants, nodes=n_nodes(expr), score=float(cand.mmsc),
                 bic=float(mmsc(cand.fit, n, "bic")) if np.isfinite(cand.fit.J) else np.inf,
                 recovered=bool(rr.recovered), wrong=bool(rr.rel_error > 1e-3), fitted=str(cand.fitted_expr))
    true_bic = mmsc(fit_gmm(law.parametric, X, y, crit, theta0=np.array(law.values), weight=W), n, "bic")

    cands = list(canon.values())
    true_templates = [c for c in cands if "templates" in c["sets"] and c["recovered"]]

    def in_arm(c, arm):
        others = [g for g in c["sets"] if g != "templates"]
        if arm == "base":
            return bool(others)
        if arm == "tmpl":
            return True
        return bool(others) or not c["recovered"]  # loo: a template with the true form enters only if a search found it too

    out = {k: rec[k] for k in ("grid", "design", "law", "n", "seed", "setting", "params")}
    out.update(K=crit.K, source=rec.get("source", "phase9"), template_has_law=bool(true_templates), arms={})
    for arm in ARMS:
        if arm == "loo" and not true_templates:
            continue
        pool = [c for c in cands if in_arm(c, arm)]
        best = min(pool, key=lambda c: (c["score"], c["p"], c["nodes"]))
        out["arms"][arm] = dict(
            n_candidates=len(pool), coverage=any(c["recovered"] for c in pool),
            beaters=int(sum(c["wrong"] and c["bic"] < true_bic for c in pool)),
            expr=best["fitted"], found=best["expr"], sets=best["sets"], p=best["p"], recovered=best["recovered"],
            rel_error=relative_error(best["fitted"], law, X), extrap_error=extrapolation_error(best["fitted"], law, X))

    arm = "tmpl"
    pool = [c for c in cands if in_arm(c, arm)]
    sel = out["arms"][arm]
    rep = identification_report(sel["expr"], [c["expr"] for c in pool], X, y, crit, seed=rec["seed"])
    recovered_of = {c["expr"]: c["recovered"] for c in pool}
    in_set = [ch for ch in rep.candidates if ch.in_set]
    truth_in_set = (sel["recovered"] and rep.S_selected <= rep.critical) or any(recovered_of.get(ch.expr, False) for ch in in_set)
    out["diagnostic"] = dict(verdict=rep.verdict, first_stage_F=rep.first_stage.F, S_selected=rep.S_selected,
                             critical=rep.critical, max_distance=rep.max_distance, n_in_set=len(in_set),
                             truth_in_set=bool(truth_in_set), n_reasons=len(rep.reasons))
    return out


def _safe(rec: dict) -> dict:
    try:
        return analyze(rec)
    except Exception:
        return {k: rec[k] for k in ("grid", "design", "law", "n", "seed", "setting", "params")} | {"error": traceback.format_exc()}


def analyze_all(workers: int, limit: int | None) -> None:
    runs = all_runs()
    done = {key(r) for r in read(ANALYSIS) if "error" not in r}
    todo = [r for k, r in runs.items() if k not in done][:limit]
    print(f"{len(todo)} runs to analyze ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, ANALYSIS.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 25 == 0 or i == len(todo) or "error" in out:
                print(f"[{i}/{len(todo)}] {time.time() - t0:6.0f}s{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print("analysis done", flush=True)


# ------------------------------------------------------------------ report


def pct(xs) -> str:
    xs = list(xs)
    return f"{100 * np.mean(xs):.0f}%" if xs else "–"


def rate(xs) -> str:
    xs = list(xs)
    return wilson(int(sum(xs)), len(xs))


def med(xs) -> str:
    xs = [x for x in xs if x is not None]
    if not xs:
        return "–"
    m = float(np.median(xs))
    return "∞" if np.isinf(m) else f"{m:.3f}"


def outcome(r: dict, arm: str = "tmpl") -> str:
    a = r["arms"][arm]
    if a["recovered"]:
        return "right form"
    return "wrong form, close" if a["rel_error"] < WRONG_NEAR else "wrong form, far"


def report() -> None:
    rows = list({key(r): r for r in read(ANALYSIS) if "error" not in r}.values())
    errors = [r for r in read(ANALYSIS) if "error" in r]
    L: list[str] = []
    w = L.append
    rec = lambda rs, arm="tmpl": [r["arms"][arm]["recovered"] for r in rs if arm in r["arms"]]  # noqa: E731
    cov = lambda rs, arm="tmpl": [r["arms"][arm]["coverage"] for r in rs if arm in r["arms"]]  # noqa: E731

    w("# Phase 9: the method on the main grid, across instrument strengths and on held-out laws and designs\n")
    w(f"Generated by `experiments/phase9.py` from {len(rows)} analysed runs ({len(errors)} analysis errors), n = {N}. "
      "Candidates: plain PySR, PySR distilled from the sieve-2SLS curve and the library path (**base**); the same plus the "
      "11 templates (**method**); the same plus only the templates that cannot represent the true law (**truth left out**). "
      "Selection: pilot-robust-weight J, BIC and the structure term (w = 0.5). Coverage = some candidate has the true form; "
      "recovery = the selected formula has it. Rates are k/n with a 95% Wilson interval. Errors are RMS(f̂ − f₀) in units "
      "of the sd of f₀. The diagnostic is computed for the method's pick.\n")

    def cell_table(cells: list[tuple[str, list[dict]]]) -> None:
        w("| Cell | Runs | Coverage: base / method | Recovery: base | **Recovery: method** | Recovery: truth left out | Median error of the method's pick | Extrapolation error |")
        w("|---|---|---|---|---|---|---|---|")
        for label, rs in cells:
            if not rs:
                continue
            loo = rate(rec(rs, "loo")) if any("loo" in r["arms"] for r in rs) else "–"
            w(f"| {label} | {len(rs)} | {pct(cov(rs, 'base'))} / {pct(cov(rs))} | {rate(rec(rs, 'base'))} | **{rate(rec(rs))}** | {loo} | "
              f"{med(r['arms']['tmpl']['rel_error'] for r in rs)} | {med(r['arms']['tmpl']['extrap_error'] for r in rs)} |")
        w("")

    def paired(rs: list[dict], a: str, b: str) -> str:
        both = [r for r in rs if a in r["arms"] and b in r["arms"]]
        if not both:
            return "–"
        return f"{pct(rec(both, a))} vs. {pct(rec(both, b))}: {mcnemar(rec(both, a), rec(both, b))} over {len(both)} runs"

    main = [r for r in rows if r["grid"] == "main"]
    w("## 1. Main grid: every cell with at least 30 seeds\n")
    cell_table([(f"{d} · {LAW_LABEL[law]}", [r for r in main if r["design"] == d and r["law"] == law])
                for law in MAIN_LAWS for d in MAIN_DESIGNS])
    strong = [r for r in main if r["design"] != "D5"]
    w("Paired on the same runs (recovery, exact McNemar):\n")
    for label, rs in (("D1–D4, all laws", strong), ("D5, all laws", [r for r in main if r["design"] == "D5"]),
                      *[(f"D1–D4, {LAW_LABEL[law]}", [r for r in strong if r["law"] == law]) for law in MAIN_LAWS[:4]]):
        w(f"- {label}: method vs. base, {paired(rs, 'tmpl', 'base')}; truth left out vs. base, {paired(rs, 'loo', 'base')}.")
    w("")
    w("Source of the method's pick (D1–D4, one-regressor laws): "
      + ", ".join(f"{k} {v}" for k, v in sorted(_sources([r for r in strong if r['law'] != 'cobb_douglas']).items(), key=lambda kv: -kv[1])) + ".\n")

    w("## 2. Instrument strength\n")
    w("D1 with first-stage coefficient π; π = 0.1 is design D5 and π = 1 is D1 of the main grid.\n")
    w("| π | Law | Runs | First-stage F, median | Recovery: base | **Recovery: method** | Median error | Verdict: identified / weakly identified / rejected | Right form among \"identified\" |")
    w("|---|---|---|---|---|---|---|---|---|")
    ladder = [r for r in rows if r["grid"] == "ladder"]
    for pi in (0.1,) + LADDER_PI + (1.0,):
        for law in ("log", "power"):
            if pi == 0.1:
                rs = [r for r in main if r["design"] == "D5" and r["law"] == law]
            elif pi == 1.0:
                rs = [r for r in main if r["design"] == "D1" and r["law"] == law]
            else:
                rs = [r for r in ladder if r["law"] == law and r["params"].get("pi") == pi]
            if not rs:
                continue
            v = [r["diagnostic"]["verdict"] for r in rs]
            ident = [r for r in rs if r["diagnostic"]["verdict"] == "identified"]
            w(f"| {pi:g} | {LAW_LABEL[law]} | {len(rs)} | {np.median([r['diagnostic']['first_stage_F'][0] for r in rs]):.1f} | {rate(rec(rs, 'base'))} | "
              f"**{rate(rec(rs))}** | {med(r['arms']['tmpl']['rel_error'] for r in rs)} | "
              f"{pct(x == 'identified' for x in v)} / {pct(x == 'weakly identified' for x in v)} / {pct(x == 'rejected' for x in v)} | "
              f"{rate(rec(ident)) if ident else '–'} |")
    w("")

    held = [r for r in rows if r["grid"] == "heldout"]
    w("## 3. Held-out laws and designs\n")
    w("Laws and designs fixed before these runs and used in no earlier experiment. D7: uniform instrument and Student-t(5) shocks. "
      "D8: the first stage depends on the instrument through Z² only. No template has the form of a held-out law; "
      "`3 − 1.2 / x` is in the term library of the library path, the other three are not.\n")
    cell_table([(f"{d} · {LAW_LABEL[law]}", [r for r in held if r["design"] == d and r["law"] == law])
                for d in ("D1",) + HELD_DESIGNS for law in ("log", "power") + HELD_LAWS])
    w("By block (the first row is the main grid's D1 cells, for comparison):\n")
    blocks = [("Tuning laws, tuning design (D1; log and power laws)", [r for r in main if r["design"] == "D1" and r["law"] in ("log", "power")]),
              ("Held-out laws, tuning design (D1)", [r for r in held if r["design"] == "D1"]),
              ("Tuning laws, held-out designs (D7, D8)", [r for r in held if r["design"] != "D1" and r["law"] in ("log", "power")]),
              ("Held-out laws, held-out designs", [r for r in held if r["design"] != "D1" and r["law"] in HELD_LAWS])]
    cell_table(blocks)
    w("Most frequent picks of the method in the held-out cells (form with constants as fitted in one run):\n")
    for d in ("D1",) + HELD_DESIGNS:
        for law in ("log", "power") + HELD_LAWS:
            rs = [r for r in held if r["design"] == d and r["law"] == law]
            wrong = [r for r in rs if not r["arms"]["tmpl"]["recovered"]]
            if wrong:
                srcs = _sources(wrong)
                ex = min(wrong, key=lambda r: r["seed"])["arms"]["tmpl"]
                w(f"- {d} · {LAW_LABEL[law]}: {len(wrong)}/{len(rs)} wrong forms (median error {med(r['arms']['tmpl']['rel_error'] for r in wrong)}; "
                  f"sources: {', '.join(f'{k} {v}' for k, v in sorted(srcs.items(), key=lambda kv: -kv[1]))}); e.g. `{ex['expr']}`.")
    w("")

    w("## 4. What the verdict says about the formula\n")
    w(f"Rows: the diagnostic's verdict for the method's pick. \"Close\" is a wrong form whose error is below {WRONG_NEAR:g} sd of f₀.\n")
    w("| Runs | Verdict | Share of runs | **Right form** | Wrong form, close | Wrong form, far | Median error | 90th percentile of the error | True form in the confidence set, when a candidate |")
    w("|---|---|---|---|---|---|---|---|---|")
    groups = [("Main grid, D1–D4", strong), ("Main grid, D5 (π = 0.1)", [r for r in main if r["design"] == "D5"]),
              ("Ladder, π = 0.2–0.5", ladder), ("Held-out laws and designs", held), ("All runs", rows)]
    for label, rs in groups:
        if not rs:
            continue
        for verdict in ("identified", "weakly identified", "rejected"):
            vs = [r for r in rs if r["diagnostic"]["verdict"] == verdict]
            if not vs:
                continue
            o = [outcome(r) for r in vs]
            errs = [r["arms"]["tmpl"]["rel_error"] for r in vs]
            candidate = [r for r in vs if r["arms"]["tmpl"]["coverage"]]
            w(f"| {label} ({len(rs)}) | {verdict} | {100 * len(vs) / len(rs):.0f}% | **{rate(x == 'right form' for x in o)}** | "
              f"{pct(x == 'wrong form, close' for x in o)} | {pct(x == 'wrong form, far' for x in o)} | {med(errs)} | "
              f"{np.quantile(errs, 0.9):.3f} | {rate(r['diagnostic']['truth_in_set'] for r in candidate) if candidate else '–'} |")
    w("")
    w("By law, among the runs with verdict \"identified\" (all grids):\n")
    w("| Law | Runs \"identified\" | Right form | Median error | 90th percentile |")
    w("|---|---|---|---|---|")
    for law in MAIN_LAWS + HELD_LAWS:
        vs = [r for r in rows if r["law"] == law and r["diagnostic"]["verdict"] == "identified"]
        if vs:
            errs = [r["arms"]["tmpl"]["rel_error"] for r in vs]
            w(f"| {LAW_LABEL[law]} | {len(vs)} | {rate(rec(vs))} | {med(errs)} | {np.quantile(errs, 0.9):.3f} |")

    def flagged(rs):
        return [r["diagnostic"]["verdict"] != "identified" for r in rs]

    uncovered = [r for r in rows if not r["arms"]["tmpl"]["coverage"]]
    covered = [r for r in rows if r["arms"]["tmpl"]["coverage"]]
    w("")
    w(f"- Runs in which no candidate has the true form: {len(uncovered)}; reported \"identified\": "
      f"{rate(not f for f in flagged(uncovered))}.")
    w(f"- True form in the confidence set, over the runs in which it is a candidate: "
      f"{rate(r['diagnostic']['truth_in_set'] for r in covered)}.")
    w(f"- Weak-instrument runs (D5) flagged as weakly identified or rejected: {rate(flagged([r for r in main if r['design'] == 'D5']))}.")
    w("")
    w("The report by the outcome of the run. \"Flagged\" is a verdict of weakly identified or rejected; the last column is over "
      "the runs in which the true form is a candidate.\n")
    w("| Runs | Outcome | Runs | Flagged | Of which rejected | True form in the confidence set |")
    w("|---|---|---|---|---|---|")
    d5 = [r for r in main if r["design"] == "D5"]

    def kind(r: dict) -> str:
        a = r["arms"]["tmpl"]
        return "form recovered" if a["recovered"] else ("true form a candidate, not selected" if a["coverage"] else "true form not a candidate")

    for label, rs, split in (("Main grid, D5", d5, False), ("Ladder, π = 0.2–0.5", ladder, True), ("Main grid, D1–D4", strong, True),
                             ("Held-out laws and designs", held, True)):
        parts = [(k, [r for r in rs if kind(r) == k]) for k in ("form recovered", "true form a candidate, not selected",
                                                                 "true form not a candidate")] if split else [("all runs", rs)]
        for k, sub in parts:
            if not sub:
                continue
            cand = [r for r in sub if r["arms"]["tmpl"]["coverage"]]
            tis = f"{sum(bool(r['diagnostic']['truth_in_set']) for r in cand)} of {len(cand)}" if cand else "–"
            w(f"| {label} | {k} | {len(sub)} | {sum(flagged(sub))} ({pct(flagged(sub))}) | "
              f"{sum(r['diagnostic']['verdict'] == 'rejected' for r in sub)} ({pct(r['diagnostic']['verdict'] == 'rejected' for r in sub)}) | {tis} |")
    w("")
    wrong_cand = [r for r in rows if r["arms"]["tmpl"]["coverage"] and not r["arms"]["tmpl"]["recovered"]]
    wrong_strong = [r for r in strong + held if r["arms"]["tmpl"]["coverage"] and not r["arms"]["tmpl"]["recovered"]]
    quiet = [r for r in strong if r["arms"]["tmpl"]["coverage"] and not r["arms"]["tmpl"]["recovered"]
             and r["diagnostic"]["verdict"] == "identified"]
    d4 = [r for r in main if r["design"] == "D4"]
    d4w = [r for r in d4 if r["diagnostic"]["verdict"] == "weakly identified"]
    w(f"- Runs in which the true form is a candidate and another formula is selected: {len(wrong_cand)}; true form in the confidence set: "
      f"{sum(bool(r['diagnostic']['truth_in_set']) for r in wrong_cand)}. Among them, under strong instruments (main grid D1–D4 and held-out "
      f"cells): {len(wrong_strong)}, in the set {sum(bool(r['diagnostic']['truth_in_set']) for r in wrong_strong)}, flagged {pct(flagged(wrong_strong))}.")
    w(f"- Main grid, D1–D4, true form a candidate and not selected, reported \"identified\": {len(quiet)}; selected formula within 0.2 sd of "
      f"the law: {sum(r['arms']['tmpl']['rel_error'] < 0.2 for r in quiet)}.")
    w(f"- D5: median first-stage F {np.median([r['diagnostic']['first_stage_F'][0] for r in d5]):.1f}; median share of the candidates in the "
      f"confidence set {100 * np.median([r['diagnostic']['n_in_set'] / r['arms']['tmpl']['n_candidates'] for r in d5]):.0f}%; median distance "
      f"of the farthest member of the set from the selected formula {med(r['diagnostic']['max_distance'] for r in d5)} sd; "
      f"flagged among the runs whose form is right: {rate(flagged([r for r in d5 if r['arms']['tmpl']['recovered']]))}.")
    w(f"- D4: {len(d4w)} of {len(d4)} runs weakly identified; median first-stage F {np.median([r['diagnostic']['first_stage_F'][0] for r in d4]):.0f}; "
      f"median distance of the farthest member of the set among them {med(r['diagnostic']['max_distance'] for r in d4w)} sd.")
    w(f"- Held-out cells whose selected formula has the true form: flagged {rate(flagged([r for r in held if r['arms']['tmpl']['recovered']]))}.")
    w(f"- Median error of the method's pick over the main grid, D1–D4: {med(r['arms']['tmpl']['rel_error'] for r in strong)} in sample; "
      f"beyond the data, {med(r['arms']['tmpl']['extrap_error'] for r in strong if r['arms']['tmpl']['recovered'])} when the form is "
      f"recovered and {med(r['arms']['tmpl']['extrap_error'] for r in strong if not r['arms']['tmpl']['recovered'])} when it is not.")
    w("")
    w("False alarms: runs of the main grid, D1–D4, whose selected formula has the true form and which are reported as weakly identified or rejected.\n")
    w("| Runs | Recovered | Flagged |")
    w("|---|---|---|")
    right = [r for r in strong if r["arms"]["tmpl"]["recovered"]]
    d13 = ("D1", "D2", "D3")
    fa_groups = [("All", right),
                 ("Log, power and two-regressor laws, D1–D3", [r for r in right if r["law"] in ("log", "power", "cobb_douglas") and r["design"] in d13]),
                 ("Log, power and two-regressor laws, D4", [r for r in right if r["law"] in ("log", "power", "cobb_douglas") and r["design"] == "D4"]),
                 ("Power law, D4", [r for r in right if r["law"] == "power" and r["design"] == "D4"]),
                 ("Saturation law", [r for r in right if r["law"] == "saturation"]),
                 ("Kink law", [r for r in right if r["law"] == "kink"])]
    for label, rs in fa_groups:
        if rs:
            w(f"| {label} | {len(rs)} | {rate(flagged(rs))} |")
    ident5 = PHASE4_DIR.parent / "phase5" / "identification.jsonl"
    if ident5.exists():
        old = {(r["design"], r["law"], r["seed"]): r for r in read(ident5)}
        both = [(old[k], r) for r in right if r["source"] == "phase4" and (k := (r["design"], r["law"], r["seed"])) in old
                and old[k]["outcome"] == "recovered"]
        if both:
            w("")
            w(f"On the {len(both)} saved runs of the main grid, D1–D4, whose selection has the true form both here and in the analysis of "
              f"`phase5_identification.py` (pooled candidates with the one-step front and without the templates): flagged there "
              f"{rate(a['verdict'] != 'identified' for a, _ in both)}; flagged here {rate(flagged([b for _, b in both]))}.")
    if errors:
        w("\n## Analysis errors\n")
        for r in errors:
            w(f"- {r['grid']} {r['design']} {r['law']} seed={r['seed']} {r['setting']}: `{r['error'].strip().splitlines()[-1]}`")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} runs)")


def _sources(rs: list[dict]) -> dict[str, int]:
    out: dict[str, int] = defaultdict(int)
    for r in rs:
        out["+".join(r["arms"]["tmpl"]["sets"])] += 1
    return dict(out)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["search", "analyze", "report"])
    parser.add_argument("--grid", nargs="+", default=["main", "ladder", "heldout"], choices=["main", "ladder", "heldout"])
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--of", type=int, default=1)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.part == "search":
        search(args.grid, args.shard, args.of, args.limit)
    elif args.part == "analyze":
        analyze_all(args.workers, args.limit)
    else:
        sys.stdout.reconfigure(encoding="utf-8")
        report()


if __name__ == "__main__":
    main()
