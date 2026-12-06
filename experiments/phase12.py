"""Phase 12: a confirmatory evaluation, specified before any of its data were drawn.

    python experiments/phase12.py --part laws                      # draw the random laws -> phase12/laws.json
    python experiments/phase12.py --part search                    # PySR; resumable -> phase12/runs.jsonl
    python experiments/phase12.py --part compute --workers 3       # pure Python; resumable -> phase12/arms.jsonl
    python experiments/phase12.py --part report                    # -> phase12/summary.md

Why. The re-analysis of Phase 11 (`phase11_arms.py`) found, on the runs the method had been evaluated on, that the
plain front with the templates recovers the law more often than the four sources pooled, and that on the laws of the
menu the templates alone do better than either. A comparison found on the evaluation runs is not a test. This script
is the test: the candidate sets are fixed here, and the data, the laws and one of the designs are new.

What is fixed (this file was committed before the first search was run, and nothing below was changed afterwards):

- The rule. Refit by GMM with the pilot robust weight, J + BIC + structure term with w = 0.5 (`symiv.selection.score`,
  4 starts, the run's seed), ties broken by constants and then nodes: the rule of Phases 9 and 11.
- The candidate sets ("arms"). A candidate that several sources propose belongs to each of them.
    c: plain PySR front + templates                      (the PRIMARY method: no instrument used to generate candidates)
    a: plain front + distilled front + library path + templates   (the method as evaluated in Phase 9)
    b: templates only                                    (a menu of forms and the criterion; no search)
    f: library path + templates                          (no search)
    e: distilled front + templates
    p: plain front only
  and, from the candidates' J, the menu with a specification test (templates; the simplest not rejected at 5% by the
  pilot-weight J against chi-square with K - p degrees of freedom), as in Phase 11.
- The primary outcome: recovery of the form (`symiv.recovery.form_recovered`: the selected form reproduces f0 to
  1e-4 of its standard deviation once its constants are refit to f0, with no more free constants than the law's tree
  needs). Secondary outcomes, which do not depend on counting constants: "exact", the same without the bound on the
  number of constants; and the error of the selected function, RMS(f_hat - f0) / sd(f0), in the sample and on the
  extrapolation grid, next to the error of the sieve-2SLS curve (a nonparametric IV estimate).
- The primary comparisons, each a paired exact test over runs: c against a, c against b, c against f, on (i) the
  laws of the menu and (ii) the laws that are not on it. The expectations written down beforehand: c recovers at
  least as often as a; b recovers at least as often as c on the laws of the menu; c recovers more often than b and
  than f on the laws off the menu.
- The grids. n = 2,000. Seeds start at 100; no earlier experiment used a seed above 49.
    fresh:   the five laws of the main grid in D1, D2, D3, D5 (the two-regressor law not in D3), 20 seeds: 380 runs.
    held:    the four held-out laws of Phase 9 in D1, 20 seeds: 80 runs.
    random:  12 laws drawn at random from the search's own grammar (below) in D1 and in D9, 12 seeds: 288 runs.
  D9 is new (`symiv.dgp.designs`): the confounder enters the error through a linear and a quadratic term, so
  E[y | X] is not the law plus a multiple of log X, the case in which a plain search has the law on its front.
- The random laws. Trees of depth at most 3 over the operators of the search (+, -, *, /, ^, log, exp) with x and
  constants as leaves, drawn with a fixed generator seed; constants are uniform on 0.3-3 in absolute value with one
  decimal, negative with probability 0.3. A tree is kept if it has 2 or 3 free constants and at most 12 nodes; is
  finite on a reference sample of the D1 regressor with a standard deviation between 0.3 and 6; is not affine in x
  (R^2 of a line below 0.999); has constants that are locally identified (Jacobian with full column rank); and has a
  form that is neither that of a law used in any earlier experiment nor that of a law already drawn. The first 12
  kept are the laws. Whether a law is on the menu of templates is recorded, not selected on.

The reference sample that screens the laws is drawn with its own seed and is not used in any run.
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

sys.path.insert(0, str(Path(__file__).parent))
from phase4 import default_criterion  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS, Law  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.metrics import extrapolation_error, relative_error  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase12"
LAWS_FILE = OUT_DIR / "laws.json"
RUNS = OUT_DIR / "runs.jsonl"
ARMS_FILE = OUT_DIR / "arms.jsonl"
REPORT = OUT_DIR / "summary.md"

N = 2000
SEED0 = 100
FRESH_SEEDS, HELD_SEEDS, RANDOM_SEEDS = 20, 20, 12
N_RANDOM = 12
LAW_SEED = 20261206
GENS = ("plain", "distill")
FRESH_LAWS = ("log", "power", "kink", "saturation", "cobb_douglas")
FRESH_DESIGNS = ("D1", "D2", "D3", "D5")
HELD_LAWS = ("log1p", "inverse", "expsat", "shiftpower")
RANDOM_DESIGNS = ("D1", "D9")
ARM_SETS = {
    "c": {"plain", "templates"},
    "a": {"plain", "distill", "library", "templates"},
    "b": {"templates"},
    "f": {"library", "templates"},
    "e": {"distill", "templates"},
    "p": {"plain"},
}
PRIMARY = "c"
ID_KEYS = ("grid", "design", "law", "n", "seed", "setting", "params")
EARLIER_LAWS = tuple(k for k, v in LAWS.items() if v.dim == 1)  # every one-regressor law of Phases 1-11


# ------------------------------------------------------------------ the random laws


def law_from(name: str, expr: str) -> Law:
    f = parametrize(expr, 1)
    return Law(name, 1, f.form, f.params, tuple(float(v) for v in f.values))


def _tree(rng: np.random.Generator, depth: int) -> str:
    if depth == 0 or rng.random() < 0.3:
        if rng.random() < 0.55:
            return "x0"
        while True:
            c = round(float(rng.uniform(0.3, 3.0)), 1)
            if c != 1.0:
                return f"({'-' if rng.random() < 0.3 else ''}{c:.1f})"
    if rng.random() < 0.3:
        return f"{rng.choice(['log', 'exp'])}({_tree(rng, depth - 1)})"
    op = rng.choice(["+", "-", "*", "/", "**"], p=[0.22, 0.22, 0.22, 0.22, 0.12])
    return f"({_tree(rng, depth - 1)}) {op} ({_tree(rng, depth - 1)})"


def _same_form(expr_a: str, law_b: Law, X: np.ndarray) -> bool:
    """The form of `expr_a` reproduces `law_b`, or the form of `law_b` reproduces the law `expr_a`."""
    law_a = law_from("tmp", expr_a)
    return (form_recovered(expr_a, law_b, X).rel_error < 1e-4
            or form_recovered(str(law_b.expr), law_a, X).rel_error < 1e-4)


def _admissible(text: str, X: np.ndarray, kept: list[dict]) -> tuple[bool, str]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            e = sp.sympify(text)
        except Exception:
            return False, "not parsed"
        if {s.name for s in e.free_symbols} != {"x0"} or e.has(sp.zoo, sp.nan, sp.oo, sp.I):
            return False, "no regressor"
        f = parametrize(e, 1)
        if not 2 <= f.n_constants <= 3:
            return False, "constants"
        if n_nodes(e) > 12:
            return False, "size"
        v = f(X)
        if not np.all(np.isfinite(v)):
            return False, "not finite"
        if not 0.3 <= v.std() <= 6.0:
            return False, "scale"
        x = X[:, 0]
        if np.corrcoef(x, v)[0, 1] ** 2 >= 0.999:
            return False, "affine"
        h = 1e-5
        jac = np.column_stack([(f(X, f.values + h * np.eye(f.n_constants)[j]) - f(X, f.values - h * np.eye(f.n_constants)[j])) / (2 * h)
                               for j in range(f.n_constants)])
        if not np.all(np.isfinite(jac)):
            return False, "jacobian"
        sv = np.linalg.svd(jac / np.linalg.norm(jac, axis=0).clip(1e-12), compute_uv=False)
        if sv[-1] / sv[0] < 1e-3:
            return False, "constants not identified"
        Xs = X[:2000]
        for name in EARLIER_LAWS:
            if _same_form(str(e), LAWS[name], Xs):
                return False, f"form of {name}"
        for k in kept:
            if _same_form(str(e), law_from(k["name"], k["expr"]), Xs):
                return False, f"form of {k['name']}"
    return True, "kept"


def draw_laws() -> None:
    if LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} exists: the laws are drawn once")
    rng = np.random.default_rng(LAW_SEED)
    ref = np.random.default_rng(LAW_SEED + 1)
    X = np.exp(ref.standard_normal((20000, 1)) + ref.standard_normal((20000, 1)))  # the regressor of D1
    kept, reasons, tried = [], {}, 0
    while len(kept) < N_RANDOM:
        tried += 1
        text = _tree(rng, 3)
        ok, why = _admissible(text, X, kept)
        reasons[why] = reasons.get(why, 0) + 1
        if not ok:
            continue
        e = str(sp.sympify(text))
        law = law_from(f"r{len(kept) + 1:02d}", e)
        on_menu = [k for k, t in TEMPLATES.items() if (r := form_recovered(t, law, X[:2000])).rel_error < 1e-4 and r.n_constants <= law.n_constants]
        grid = np.exp(np.linspace(-6.0, 6.0, 400))[:, None]
        kept.append(dict(name=law.name, expr=e, drawn=text, constants=law.n_constants, nodes=n_nodes(e), on_menu=on_menu,
                         sd=float(law(X).std()), increasing=bool(np.all(np.diff(law(grid)) > 0)), draw=tried))
        print(kept[-1], flush=True)
    OUT_DIR.mkdir(exist_ok=True)
    LAWS_FILE.write_text(json.dumps(dict(seed=LAW_SEED, tried=tried, reasons=reasons, laws=kept), indent=1))
    print(f"{tried} trees drawn; {reasons}")


def random_laws() -> list[dict]:
    return json.loads(LAWS_FILE.read_text())["laws"] if LAWS_FILE.exists() else []


for _l in random_laws():  # registered at import, so that `simulate` and the worker processes know them by name
    LAWS[_l["name"]] = law_from(_l["name"], _l["expr"])


# ------------------------------------------------------------------ search


def unit(grid, design, law, seed) -> dict:
    return dict(grid=grid, design=design, law=law, n=N, seed=seed, setting="default", params={}, ops="default", gens=list(GENS))


def key(r: dict) -> tuple:
    return (r["grid"], r["design"], r["law"], r["seed"])


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


def units():
    """Seeds are the outer loop and the grids are interleaved, so an interrupted job leaves the cells balanced."""
    for i in range(max(FRESH_SEEDS, HELD_SEEDS, RANDOM_SEEDS)):
        seed = SEED0 + i
        if i < FRESH_SEEDS:
            for design in FRESH_DESIGNS:
                for law in FRESH_LAWS:
                    if not (design == "D3" and law == "cobb_douglas"):
                        yield unit("fresh", design, law, seed)
        if i < HELD_SEEDS:
            for law in HELD_LAWS:
                yield unit("held", "D1", law, seed)
        if i < RANDOM_SEEDS:
            for design in RANDOM_DESIGNS:
                for law in random_laws():
                    yield unit("random", design, law["name"], seed)


def search(limit: int | None) -> None:
    from phase4 import run

    if len(random_laws()) != N_RANDOM:
        raise SystemExit("draw the laws first: --part laws")
    done = {key(r) for r in read(RUNS) if not r["errors"]}
    todo = [u for u in units() if key(u) not in done][:limit]
    print(f"{len(todo)} runs to do ({len(done)} done)", flush=True)
    for i, u in enumerate(todo, 1):
        t = time.time()
        rec = run(u)
        with RUNS.open("a") as f:
            f.write(json.dumps(rec) + "\n")
        errs = f" errors: {sorted(rec['errors'])}" if rec["errors"] else ""
        print(f"[{i}/{len(todo)}] {u['grid']:6s} {u['design']} {u['law']:12s} seed={u['seed']:3d} {time.time() - t:5.0f}s{errs}", flush=True)
    print("search done", flush=True)


# ------------------------------------------------------------------ compute


def compute(rec: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
    X, y, law, d = s.X, s.y, s.law, s.X.shape[1]
    crit = default_criterion(s)
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)  # once per run, before any candidate, as in Phases 9 and 11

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
    fitted = {}
    for expr, c in canon.items():
        cand = score(expr, X, y, crit, n_starts=4, seed=rec["seed"], weight=W, structure=selection.STRUCTURE)
        rr = form_recovered(expr, law, X)
        c.update(expr=expr, p=cand.n_constants, nodes=n_nodes(expr), J=float(cand.fit.J), score=float(cand.mmsc),
                 recovered=bool(rr.recovered), exact=bool(rr.rel_error < 1e-4))
        fitted[expr] = str(cand.fitted_expr)
    cands = list(canon.values())

    out = {k: rec[k] for k in ID_KEYS}
    out.update(K=crit.K, d=d, candidates=cands, arms={}, sieve=rec.get("sieve"), times=rec.get("times"))
    for arm, members in ARM_SETS.items():
        pool = [c for c in cands if members & set(c["sets"])]
        if not pool:
            continue
        best = min(pool, key=lambda c: (c["score"], c["p"], c["nodes"]))
        fit = fitted[best["expr"]]
        out["arms"][arm] = dict(n_candidates=len(pool), coverage=any(c["recovered"] for c in pool),
                                coverage_exact=any(c["exact"] for c in pool), found=best["expr"], expr=fit,
                                sets=best["sets"], p=best["p"], recovered=best["recovered"], exact=best["exact"],
                                J=best["J"], score=best["score"], rel_error=relative_error(fit, law, X),
                                extrap_error=extrapolation_error(fit, law, X))
    t1 = time.time()
    arm = PRIMARY if PRIMARY in out["arms"] else "p"
    pool = [c for c in cands if ARM_SETS[arm] & set(c["sets"])]
    sel = out["arms"][arm]
    rep = identification_report(sel["expr"], [c["expr"] for c in pool], X, y, crit, seed=rec["seed"])
    ok = {c["expr"]: c["recovered"] for c in pool}
    in_set = [ch for ch in rep.candidates if ch.in_set]
    out["diagnostic"] = dict(arm=arm, verdict=rep.verdict, first_stage_F=rep.first_stage.F, S_selected=rep.S_selected,
                             critical=rep.critical, max_distance=rep.max_distance, n_in_set=len(in_set),
                             truth_in_set=bool((sel["recovered"] and rep.S_selected <= rep.critical)
                                               or any(ok.get(ch.expr, False) for ch in in_set)))
    out["secs"] = dict(score=t1 - t0, S=time.time() - t1)
    return out


def _safe(rec: dict) -> dict:
    try:
        return compute(rec)
    except Exception:
        return {k: rec[k] for k in ID_KEYS} | {"error": traceback.format_exc()}


def compute_all(workers: int, limit: int | None) -> None:
    runs = {key(r): r for r in read(RUNS) if not r["errors"]}
    done = {key(r) for r in read(ARMS_FILE) if "error" not in r}
    todo = [r for k, r in runs.items() if k not in done][:limit]
    print(f"{len(todo)} runs to do ({len(done)} done; {len(runs)} searches)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, ARMS_FILE.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 25 == 0 or i == len(todo) or "error" in out:
                print(f"[{i}/{len(todo)}] {time.time() - t0:6.0f}s{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print("compute done", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["laws", "search", "compute", "report"])
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    OUT_DIR.mkdir(exist_ok=True)
    if args.part == "laws":
        draw_laws()
    elif args.part == "search":
        search(args.limit)
    elif args.part == "compute":
        compute_all(args.workers, args.limit)
    else:
        from phase12_report import report

        report()


if __name__ == "__main__":
    main()
