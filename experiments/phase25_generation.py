"""Phase 25, a study of candidate GENERATION on trial seed indices (1,990,200 and above). Development only: not an
evaluation, not pre-specified, not evidence. Question: on laws inside the class that are on no template list, which
generator of candidates has the true form among its candidates, and what does the paper's criterion then select?

    python experiments/phase25_generation.py --part laws       # draws the random laws for d = 2, 3 once -> trial/random_laws.json
    python experiments/phase25_generation.py --part contain    # which test laws the compositional library holds -> trial/contain.json
    python experiments/phase25_generation.py --part count      # prints the units; writes nothing
    python experiments/phase25_generation.py --part run --workers 2 [--minutes M]   # resumable -> trial/generation.jsonl
    python experiments/phase25_generation.py --part report     # -> trial/generation.md

Test bed (all inside the class, none on a template list): d = 1: the eight random laws g01-g08 of
`phase18/laws.json`, `log1p`, `shiftpower`; d = 2: `satpower`, `loglin`, `leontief` and four random laws of
`phase25_common.draw_random_laws`; d = 3: those three, `ces` and three random laws. Samples: the design of
`symiv.dgp.multi`. (The CES of d = 3 is on the template list in its untied form; it is in the test bed because the
search cannot write it with 15 nodes.)

Generators. Every candidate set is pooled with the templates of its d and selected by the paper's criterion
(`symiv.selection.score`: GMM refit with the pilot robust weight, 4 starts; J + BIC + 0.5 nodes ln(9 + d)).
  G0     three squared-error searches on y (40 iterations, maxsize 15): the paper's
  G1r    three searches of the same kind on the fitted values of the RKHS minimax estimate at the sample points
  G1c    the same on the control-function spline;  G1t  the same on the cross-validated tensor sieve (tier B)
  G1rd   the same on the RKHS estimate at 1,000 jittered points (tier D: n = 250)
  G1     G1r + G1c (+ G1t where it was run)
  G2six  six searches on y;  G2i80, G2i160  three searches with 80, 160 iterations;  G2z  three with maxsize 20 (tier B)
  G0nb   three searches on y with batching=False (tier N: n = 4,000, where the default batches)
  G3     the compositional library of `symiv.library_compose`, no search: every form fitted by least squares to the
         RKHS estimate, the best 40 by n log(RSS/n) + p log n refitted by GMM.  G3y: the same with y as the target.
         G3c: with the control-function spline as the target.
  G4     one search with the moment loss (`symiv.search.fit_symbolic_iv`) (tier B)
  G5a    G1r + G1c + G3;  G5b  G0 + G1r + G1c + G3;  G5c  G0 + G3;  G5d  G1r + G3
  T      the templates alone.
Recorded per candidate: its sources, constants, nodes, J, score, structure term, error in the sample, and whether
it has the true form (the test of `symiv.recovery.form_recovered` without its SymPy check and without the bound on
the constants: the form reproduces the law to 1e-4 of its sd when its constants are refitted to the law).
Per generator: whether a candidate has the true form (coverage), the smallest error among its candidates, the
selected formula with and without the structure term, and the worker-seconds (searches, first step, library fit,
GMM refits of its candidates).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

import phase25_common as C  # noqa: E402
from symiv import library_compose as LIB  # noqa: E402
from symiv import selection  # noqa: E402
from symiv._lsq import robust_least_squares  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

OUT = Path(__file__).parent / "phase25" / "trial"
GEN, CACHE, RLAWS, CONTAIN = OUT / "generation.jsonl", OUT / "gen_cache", OUT / "random_laws.json", OUT / "contain.json"
P18_LAWS = Path(__file__).parent / "phase18" / "laws.json"
INDEX0 = C.TRIAL_INDEX0 + 200
RANDOM_SEED, N_RANDOM = 20270104, {2: 4, 3: 3}
LIB_TOP = 40
FIXED = {1: ("log1p", "shiftpower"), 2: ("satpower", "loglin", "leontief"), 3: ("satpower", "loglin", "leontief", "ces")}

TIERS = {
    "A": [("s1", "y"), ("s2", "y"), ("s3", "y"), ("r1", "r"), ("r2", "r"), ("r3", "r"), ("c1", "c"), ("c2", "c"), ("c3", "c")],
    "B": [("s4", "y"), ("s5", "y"), ("s6", "y"), ("t1", "t"), ("t2", "t"), ("t3", "t"), ("z1", "y20"), ("z2", "y20"), ("z3", "y20"),
          ("i80a", "y80"), ("i80b", "y80"), ("i80c", "y80"), ("m1", "m"), ("i160a", "y160"), ("i160b", "y160"), ("i160c", "y160")],
    "D": [("rd1", "rd"), ("rd2", "rd"), ("rd3", "rd")],
    "N": [("nb1", "ynb"), ("nb2", "ynb"), ("nb3", "ynb")],
}
SETS = {
    "T": [], "G0": ["s1", "s2", "s3"], "G1r": ["r1", "r2", "r3"], "G1c": ["c1", "c2", "c3"], "G1t": ["t1", "t2", "t3"],
    "G1rd": ["rd1", "rd2", "rd3"], "G1": ["r1", "r2", "r3", "c1", "c2", "c3", "t1", "t2", "t3"], "G2six": ["s1", "s2", "s3", "s4", "s5", "s6"],
    "G2i80": ["i80a", "i80b", "i80c"], "G2i160": ["i160a", "i160b", "i160c"], "G2z": ["z1", "z2", "z3"], "G0nb": ["nb1", "nb2", "nb3"],
    "G3": ["lib_r"], "G3y": ["lib_y"], "G3c": ["lib_c"], "G4": ["m1"],
    "G5a": ["r1", "r2", "r3", "c1", "c2", "c3", "lib_r"], "G5b": ["s1", "s2", "s3", "r1", "r2", "r3", "c1", "c2", "c3", "lib_r"],
    "G5c": ["s1", "s2", "s3", "lib_r"], "G5d": ["r1", "r2", "r3", "lib_r"],
}
REQUIRED = {"G1t": "t1", "G1rd": "rd1", "G2six": "s4", "G2i80": "i80a", "G2i160": "i160a", "G2z": "z1", "G0nb": "nb1", "G4": "m1"}  # sets that exist only with a tier
FIRST = {"r": ("G1r", "G1rd", "G1", "G3", "G5a", "G5b", "G5c", "G5d"), "c": ("G1c", "G1", "G3c", "G5a", "G5b"), "t": ("G1t",)}


# ------------------------------------------------------------------ the laws of the test bed


def random_laws() -> dict:
    return {int(k): v for k, v in json.loads(RLAWS.read_text()).items()} if RLAWS.exists() else {}


def test_laws(d: int) -> dict[str, dict]:
    out = {}
    if d == 1:
        for l in json.loads(P18_LAWS.read_text())["laws"]:
            if l["group"] == "in":
                out[l["name"]] = dict(name=l["name"], expr=l["expr"], kind="log", origin="random")
    fixed = {l["name"]: l for l in C.in_laws(d)}
    for name in FIXED[d]:
        out[name] = dict(fixed[name], origin="fixed")
    for l in random_laws().get(d, {}).get("laws", []):
        out[l["name"]] = dict(name=l["name"], expr=l["expr"], kind="log", origin="random")
    return out


def get_law(d: int, name: str):
    l = test_laws(d)[name]
    return C.make_law(name, d, l["expr"], l.get("tree")), l


def draw_laws() -> None:
    if RLAWS.exists():
        raise SystemExit(f"{RLAWS} exists; the laws are drawn once")
    out = {}
    for d in (2, 3):
        t = time.time()
        laws, stats = C.draw_random_laws(d, N_RANDOM[d], seed=RANDOM_SEED)
        for l in laws:
            l["name"] = f"h{d}{l['name'][1:]}"
        out[d] = dict(laws=laws, seed=RANDOM_SEED, secs=time.time() - t, **stats)
        print(d, stats, f"{time.time() - t:.0f}s", flush=True)
        for l in laws:
            print("  ", l, flush=True)
    RLAWS.write_text(json.dumps(out, indent=1))


def exact_form(expr: str, law, X: np.ndarray, rtol: float = 1e-4, n_starts: int = 8, max_points: int = 2000, seed: int = 0) -> tuple[bool, float]:
    """The least-squares part of `symiv.recovery.form_recovered`, line by line: the smallest RMS distance to the law,
    in sd of the law, that the form reaches when its constants are refitted to the law; and whether it is below rtol."""
    rng = np.random.default_rng(seed)
    if len(X) > max_points:
        X = X[rng.choice(len(X), size=max_points, replace=False)]
    form = parametrize(expr, law.dim)
    target = law(X)
    scale = target.std() if target.std() > 0 else 1.0

    def residuals(theta):
        r = (form(X, theta) - target) / scale
        return np.where(np.isfinite(r), r, 1e6)

    p = form.n_constants
    if p == 0:
        rel = float(np.sqrt(np.mean(residuals(np.empty(0)) ** 2)))
    else:
        starts = [form.values] + [form.values * (1 + 0.5 * rng.standard_normal(p)) + 0.5 * rng.standard_normal(p) for _ in range(n_starts - 1)]
        fits = [f for f in (robust_least_squares(residuals, s) for s in starts) if f is not None]
        rel = float(np.sqrt(np.mean(min(fits, key=lambda f: f.cost).fun ** 2))) if fits else float("inf")
    return bool(rel < rtol), rel


def contain() -> None:
    """For every test law: the library forms that reproduce it (least squares to the law itself on a reference
    sample; the three best by RSS are then tested with `exact_form`). Also the templates."""
    warnings.filterwarnings("ignore")
    out = {}
    for d in (1, 2, 3):
        X = C.reference_X(d)[:1000]
        for name in test_laws(d):
            t = time.time()
            law, _ = get_law(d, name)
            top = LIB.prescreen(d, X, law(X), top=3, starts=4, seed=1)
            hits = [r["name"] for r in top if exact_form(r["expr"], law, X)[0]]
            tpl = [k for k, e in templates_for(d).items() if exact_form(e, law, X)[0]]
            out[f"{d}:{name}"] = dict(library=hits, templates=tpl, best=[(r["name"], r["rss"] / (len(X) * law(X).var())) for r in top])
            print(d, name, "library:", hits, "templates:", tpl, f"{time.time() - t:.0f}s", flush=True)
    CONTAIN.write_text(json.dumps(out, indent=1))


def contained() -> dict:
    return json.loads(CONTAIN.read_text()) if CONTAIN.exists() else {}


# ------------------------------------------------------------------ the units


def unit(d, law, n=1000, cell="hom", seed=0, tiers="A") -> dict:
    return dict(d=d, law=law, n=n, cell=cell, index=INDEX0 + seed, tiers=tiers)


def units() -> list[dict]:
    """In the order of priority: d = 2 and d = 1 at n = 1,000 with two seeds; then d = 3; then the other sample sizes
    and the heteroskedastic cell; then the tier B searches (larger budgets, which triple the time of a unit)."""
    L = {d: list(test_laws(d)) for d in (1, 2, 3)}
    three = ("satpower", "loglin", "leontief")
    us = [unit(2, law, seed=i) for i in (0, 1) for law in L[2]]
    us += [unit(1, law, seed=i) for i in (0, 1) for law in L[1]]
    us += [unit(3, law, seed=i) for i in (0, 1) for law in L[3]]
    us += [unit(2, law, n=250, tiers="AD") for law in three] + [unit(2, law, n=4000, tiers="AN") for law in three]
    us += [unit(2, law, cell="het") for law in three]
    us += [unit(2, law, tiers="AB") for law in three]
    us += [unit(3, law, n=250, tiers="AD") for law in ("satpower", "loglin")] + [unit(3, law, n=4000, tiers="AN") for law in ("satpower", "loglin")]
    us += [unit(1, law, cell="het") for law in ("log1p", "g01", "g04")]
    us += [unit(3, law, tiers="AB") for law in ("satpower", "ces")]
    us += [unit(2, law, seed=2) for law in L[2]] + [unit(1, law, seed=2) for law in L[1]] + [unit(3, law, seed=2) for law in L[3]]
    return us


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["n"], u["cell"], u["index"])


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


# ------------------------------------------------------------------ one unit


def run_search(kind: str, s, crit, targets: dict, index: int) -> dict:
    X, y = s.X, s.y
    if kind == "y":
        return C.search_front(X, y, 15)
    if kind in ("r", "c", "t"):
        return C.search_front(X, targets[kind](X), 15)
    if kind == "y20":
        return C.search_front(X, y, 20)
    if kind in ("y80", "y160"):
        return C.search_front(X, y, 15, niterations=int(kind[1:]))
    if kind == "ynb":
        return C.search_front(X, y, 15, batching=False)
    if kind == "rd":  # the first-step estimate at 1,000 points around the sample points
        rng = np.random.default_rng([index, 77])
        T = np.log(X)
        Xd = np.exp(T[rng.integers(len(T), size=1000)] + 0.15 * T.std(axis=0) * rng.standard_normal((1000, T.shape[1])))
        return C.search_front(Xd, targets["r"](Xd), 15)
    if kind == "m":
        from symiv.search import fit_symbolic_iv, pareto_front

        model = fit_symbolic_iv(X, y, crit, niterations=C.NITERATIONS, maxsize=15, temp_equation_file=True)
        exprs, cx = pareto_front(model)
        return dict(exprs=[str(e) for e in exprs], complexity=cx, pick=str(model.sympy()))
    raise ValueError(kind)


def cache_file(u: dict) -> Path:
    return CACHE / f"d{u['d']}_{u['law']}_n{u['n']}_{u['cell']}_{u['index']}.jsonl"


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    assert u["index"] >= C.TRIAL_INDEX0, "trial seed indices only"
    out = dict(u, pid=os.getpid())
    try:
        t0 = time.time()
        d, index = u["d"], u["index"]
        law, meta = get_law(d, u["law"])
        s, fresh = C.draw(law, u["n"], index, u["cell"])
        X, y = s.X, s.y
        f0 = s.f0
        sd = float(f0.std())
        crit = multi_criterion(s.Z)
        rel = lambda v: float(np.sqrt(np.mean((v - f0) ** 2)) / sd) if np.all(np.isfinite(v)) else float("inf")  # noqa: E731
        # first steps
        first, targets = {}, {}
        for k, fit in (("r", lambda: B.fit_rkhs_minimax_multi(X, y, s.Z, seed=index)), ("c", lambda: B.fit_control_function(X, y, crit, seed=index)),
                       ("t", lambda: B.fit_sieve_tensor(X, y, crit, seed=index))):
            t = time.time()
            targets[k] = fit()
            first[k] = dict(secs=time.time() - t, error=rel(targets[k](X)))
        # searches, each saved as it finishes
        CACHE.mkdir(parents=True, exist_ok=True)
        cf = cache_file(u)
        done = {r["name"]: r for r in read(cf)}
        plan = [x for tier in u["tiers"] for x in TIERS[tier]]
        for name, kind in plan:
            if name in done:
                continue
            t = time.time()
            try:
                rec = dict(name=name, kind=kind, **run_search(kind, s, crit, targets, index))
            except Exception:
                rec = dict(name=name, kind=kind, exprs=[], error=traceback.format_exc())
            rec["secs"] = time.time() - t
            with cf.open("a") as f:
                f.write(json.dumps(rec) + "\n")
            done[name] = rec
        searches = {name: done[name] for name, _ in plan}
        # the library
        lib, lib_secs = {}, {}
        for k, target in (("lib_r", targets["r"](X)), ("lib_y", y), ("lib_c", targets["c"](X))):
            if k == "lib_c" and d == 3:  # the library fit of d = 3 is the slow one: two targets only
                continue
            t = time.time()
            lib[k] = LIB.prescreen(d, X, target, top=LIB_TOP, seed=index)
            lib_secs[k] = time.time() - t
        # every candidate scored once
        t = time.time()
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        sources: dict[str, set] = {}
        for name, r in searches.items():
            for e in r["exprs"]:
                sources.setdefault(C.canon(e), set()).add(name)
        for k, rows in lib.items():
            for r in rows:
                sources.setdefault(C.canon(r["expr"]), set()).add(k)
        for e in templates_for(d).values():
            sources.setdefault(C.canon(e), set()).add("T")
        cands = []
        for expr, src in sources.items():
            tc = time.time()
            c = dict(expr=expr, src=sorted(src), nodes=n_nodes(expr))
            try:
                sc = score(expr, X, y, crit, n_starts=4, seed=index, weight=W, structure=selection.STRUCTURE)
                fitted = str(sc.fitted_expr)
                c.update(p=sc.n_constants, J=float(sc.fit.J), score=float(sc.mmsc), structure=float(sc.structure), fitted=fitted,
                         error=rel(parametrize(fitted, d)(X)) if np.isfinite(sc.mmsc) else float("inf"))
            except Exception as ex:
                c.update(p=-1, J=float("inf"), score=float("inf"), structure=0.0, fitted=None, error=float("inf"), failed=repr(ex))
            c["refit_secs"] = time.time() - tc
            tc = time.time()
            try:
                c["exact"], c["form_error"] = exact_form(expr, law, X)
            except Exception:
                c["exact"], c["form_error"] = False, float("inf")
            c["exact_secs"] = time.time() - tc
            cands.append(c)
        scoring_secs = time.time() - t
        oracle = score(str(law.expr), X, y, crit, n_starts=4, seed=index, weight=W, structure=selection.STRUCTURE)
        o_err = rel(parametrize(str(oracle.fitted_expr), d)(X))

        def describe(c):
            if c is None or c["fitted"] is None:
                return None
            m = multi_errors(C.formula_function(c["fitted"], d), law, X, fresh.X, meta["kind"])
            return dict(expr=c["fitted"], src=c["src"], p=c["p"], nodes=c["nodes"], exact=c["exact"], error=m["error"], fresh=m["fresh"], deriv=m["deriv"],
                        score=c["score"], J=c["J"])

        sets = {}
        for name, members in SETS.items():
            if name in REQUIRED and REQUIRED[name] not in searches:
                continue
            if any(m.startswith("lib_") and m not in lib for m in members):
                continue
            mem = set(m for m in members if m in searches or m.startswith("lib_")) | {"T"}
            pool = [c for c in cands if mem & set(c["src"])]
            own = [c for c in pool if (mem - {"T"}) & set(c["src"])]
            fin = [c for c in pool if np.isfinite(c["score"])]
            if not fin:
                continue
            sel = min(fin, key=lambda c: (c["score"], c["p"], c["nodes"]))
            sel0 = min(fin, key=lambda c: (c["score"] - c["structure"], c["p"], c["nodes"]))
            best = min(fin, key=lambda c: c["error"])
            true = [c for c in fin if c["exact"]]
            secs = sum(searches[m]["secs"] for m in members if m in searches) + sum(lib_secs[m] for m in members if m.startswith("lib_"))
            secs += sum(first[k]["secs"] for k, names in FIRST.items() if name in names)
            sets[name] = dict(n_candidates=len(pool), n_own=len(own), coverage=bool(true), coverage_own=any(c["exact"] for c in own),
                              best_error=best["error"], best_true_error=min((c["error"] for c in true), default=None),
                              best_true_rank=(sorted(fin, key=lambda c: (c["score"], c["p"], c["nodes"])).index(min(true, key=lambda c: c["score"])) + 1) if true else None,
                              selected=describe(sel), selected_nostruct=describe(sel0), search_secs=secs,
                              refit_secs=sum(c["refit_secs"] for c in own))
        out.update(group=meta["origin"], sd_f0=sd, K=crit.K, first=first, lib_secs=lib_secs, lib_top={k: [r["name"] for r in rows[:5]] for k, rows in lib.items()},
                   searches={name: dict(kind=r["kind"], secs=r["secs"], n=len(r["exprs"]), error=r.get("error")) for name, r in searches.items()},
                   n_candidates=len(cands), scoring_secs=scoring_secs, oracle=dict(error=o_err, J=float(oracle.fit.J), score=float(oracle.mmsc)),
                   sets=sets, cands=cands, secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run(workers: int, minutes: float, limit: int | None) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    have = {}
    for r in read(GEN):
        if "error" not in r:
            have[key(r)] = max(have.get(key(r), ""), r["tiers"], key=len)
    todo = [u for u in units() if len(have.get(key(u), "")) < len(u["tiers"])][:limit]
    print(f"{time.strftime('%H:%M:%S')}  {len(todo)} units to do, {workers} workers, stop submitting after {minutes} min", flush=True)
    t0, pending, n_done = time.time(), {}, 0
    pool = ProcessPoolExecutor(max_workers=workers)
    with GEN.open("a") as f:
        while todo or pending:
            while todo and len(pending) < workers and time.time() - t0 < 60 * minutes:
                # two units of the same sample (tiers A and AB) share a cache file: never at the same time
                i = next((i for i, u in enumerate(todo) if key(u) not in {key(p) for p in pending.values()}), None)
                if i is None:
                    break
                u = todo.pop(i)
                pending[pool.submit(task, u)] = u
            if not pending:
                break
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                pending.pop(fut)
                out = fut.result()
                f.write(json.dumps(out) + "\n")
                f.flush()
                n_done += 1
                if "error" in out:
                    msg = "ERROR " + out["error"].strip().splitlines()[-1]
                else:
                    st = out["sets"]
                    msg = " ".join(f"{g}:{'Y' if st[g]['coverage'] else 'n'}{st[g]['selected']['error']:.2f}" for g in ("G0", "G1r", "G1c", "G3", "G5b") if g in st)
                    msg += f" oracle {out['oracle']['error']:.2f} | {out['secs']:.0f}s"
                print(f"[{n_done}] d={out['d']} n={out['n']} {out['cell']} {out['law']:10s} seed={out['index'] - INDEX0} {out['tiers']:2s} {msg}  {time.time() - t0:6.0f}s elapsed", flush=True)
    print(f"{time.strftime('%H:%M:%S')}  stopped with {len(todo)} units left", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


# ------------------------------------------------------------------ the report


def med(v):
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else float("nan")


def f3(x):
    return "–" if x is None or x != x else ("inf" if x > 1e6 else f"{x:.3f}")


ORDER = ("T", "G0", "G1r", "G1c", "G1", "G3", "G3y", "G3c", "G5c", "G5d", "G5a", "G5b", "G1t", "G1rd", "G2six", "G2i80", "G2i160", "G2z", "G0nb", "G4")


def table(rows: list[dict], gens=ORDER) -> list[str]:
    L = ["| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | "
         "median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | "
         "median worker-seconds (generation) | (GMM refits) | median candidates |", "|" + "---|" * 15]
    for g in gens:
        rs = [r["sets"][g] for r in rows if g in r["sets"]]
        if not rs:
            continue
        n = len(rs)
        cov, own = sum(x["coverage"] for x in rs), sum(x["coverage_own"] for x in rs)
        sel = sum(x["selected"]["exact"] for x in rs)
        L.append(f"| {g} | {n} | {cov} | {own} | {f3(med([x['best_error'] for x in rs]))} | {sel} | {cov - sel} | {f3(med([x['selected']['error'] for x in rs]))} | "
                 f"{f3(med([x['selected']['deriv'] for x in rs]))} | {sum(x['selected']['error'] <= 0.1 for x in rs)} | {sum(x['selected_nostruct']['exact'] for x in rs)} | "
                 f"{f3(med([x['selected_nostruct']['error'] for x in rs]))} | {med([x['search_secs'] for x in rs]):.0f} | {med([x['refit_secs'] for x in rs]):.0f} | {med([x['n_candidates'] for x in rs]):.0f} |")
    return L


def latest(rows: list[dict]) -> list[dict]:
    """One record per sample: the one with the most tiers."""
    best = {}
    for r in rows:
        if key(r) not in best or len(r["tiers"]) > len(best[key(r)]["tiers"]):
            best[key(r)] = r
    return list(best.values())


def report() -> None:
    rows = latest([r for r in read(GEN) if "error" not in r])
    bad = [r for r in read(GEN) if "error" in r]
    cont = contained()
    is_in = lambda r: bool(cont.get(f"{r['d']}:{r['law']}", {}).get("library"))  # noqa: E731
    L = ["# Phase 25: which generator of candidates has the true form — development on trial seeds, not evidence", "",
         f"Written by `experiments/phase25_generation.py --part report` from `phase25/trial/generation.jsonl`: {len(rows)} trial samples (seed indices {INDEX0}+), "
         f"{len(bad)} failed units. **Nothing here is a result**: two or three samples per law, laws and generators chosen during development. "
         "Worker-seconds were measured with 2 worker processes of 2 Julia threads on a laptop on which another job used 2 workers; they are relative.", "",
         "Generators are defined in the docstring of the script. Every set includes the templates. \"True form\": a candidate reproduces the law to 1e-4 of its sd "
         "when its constants are refitted to the law. \"Library-contained\": a form of the compositional library reproduces the law (`contain.json`); for those laws the "
         "library generators say nothing about generalisation. Generation seconds: searches, first step and library fit of that generator; the refits of its candidates are "
         "in the next column.", ""]
    L += ["## 0. The test laws", "", "| d | law | formula | in the library | on the template list |", "|---|---|---|---|---|"]
    for d in (1, 2, 3):
        for name, l in test_laws(d).items():
            c = cont.get(f"{d}:{name}", {})
            L.append(f"| {d} | {name} | `{l['expr']}` | {', '.join(c.get('library', [])) or 'no'} | {', '.join(c.get('templates', [])) or 'no'} |")
    main = [r for r in rows if r["n"] == 1000 and r["cell"] == "hom"]
    for d in (1, 2, 3):
        for label, flt in (("laws NOT in the library", lambda r: not is_in(r)), ("laws in the library by construction", is_in)):
            rs = [r for r in main if r["d"] == d and flt(r)]
            if rs:
                L += ["", f"## d = {d}, n = 1,000, homoskedastic: {label} ({len(rs)} samples, {len({r['law'] for r in rs})} laws)", "",
                      f"Median error of the true form with estimated constants: {f3(med([r['oracle']['error'] for r in rs]))}. "
                      f"Median error of the first steps: RKHS {f3(med([r['first']['r']['error'] for r in rs]))}, control function {f3(med([r['first']['c']['error'] for r in rs]))}, "
                      f"tensor sieve {f3(med([r['first']['t']['error'] for r in rs]))}.", ""] + table(rs)
    for title, flt, gens in (("Tier B (more budget, tensor-sieve distillation, moment loss): the samples on which those searches were run", lambda r: "B" in r["tiers"],
                              ("G0", "G2six", "G2i80", "G2i160", "G2z", "G1r", "G1c", "G1t", "G4", "G3", "G5b")),
                             ("n = 250 (with the distillation on 1,000 jittered points)", lambda r: r["n"] == 250, ("T", "G0", "G1r", "G1rd", "G1c", "G3", "G3y", "G5c", "G5b")),
                             ("n = 4,000 (the default search batches; G0nb does not)", lambda r: r["n"] == 4000, ("T", "G0", "G0nb", "G1r", "G1c", "G3", "G3y", "G5c", "G5b")),
                             ("The heteroskedastic cell, n = 1,000", lambda r: r["cell"] == "het", ORDER)):
        rs = [r for r in rows if flt(r)]
        if rs:
            L += ["", f"## {title} ({len(rs)} samples: {', '.join(sorted({f'd{r['d']} {r['law']}' for r in rs}))})", ""] + table(rs, gens)
    L += ["", "## By sample: coverage (Y/n) and the error of the selected formula", "",
          "| d | n | cell | law | seed | in library | oracle | RKHS | CF | " + " | ".join(ORDER[:12]) + " |", "|" + "---|" * (9 + 12)]
    for r in sorted(rows, key=lambda r: (r["d"], r["n"], r["cell"], r["law"], r["index"])):
        cells = [f"{'Y' if r['sets'][g]['coverage'] else 'n'}{'*' if r['sets'][g]['selected']['exact'] else ''} {r['sets'][g]['selected']['error']:.2f}" if g in r["sets"] else "–"
                 for g in ORDER[:12]]
        L.append(f"| {r['d']} | {r['n']:,} | {r['cell']} | {r['law']} | {r['index'] - INDEX0} | {'yes' if is_in(r) else 'no'} | {r['oracle']['error']:.2f} | "
                 f"{r['first']['r']['error']:.2f} | {r['first']['c']['error']:.2f} | " + " | ".join(cells) + " |")
    L += ["", "Y: a candidate of the set has the true form; *: the selected formula has it.", "", "## Seconds", "",
          "| d | n | samples | one search on y | one search on a distilled target | library fit to one target | forms in the library | GMM refit per candidate | true-form test per candidate | whole unit |",
          "|" + "---|" * 10]
    for d in (1, 2, 3):
        for n in (250, 1000, 4000):
            rs = [r for r in rows if r["d"] == d and r["n"] == n]
            if not rs:
                continue
            sy = [x["secs"] for r in rs for k, x in r["searches"].items() if x["kind"] == "y"]
            sr = [x["secs"] for r in rs for k, x in r["searches"].items() if x["kind"] in ("r", "c", "t")]
            L.append(f"| {d} | {n:,} | {len(rs)} | {med(sy):.0f} | {med(sr):.0f} | {med([r['lib_secs']['lib_r'] for r in rs]):.0f} | {len(LIB.forms(d))} | "
                     f"{med([c['refit_secs'] for r in rs for c in r['cands']]):.2f} | {med([c['exact_secs'] for r in rs for c in r['cands']]):.2f} | {med([r['secs'] for r in rs]):.0f} |")
    kinds = {}
    for r in rows:
        for k, x in r["searches"].items():
            kinds.setdefault((r["d"], r["n"], x["kind"]), []).append(x["secs"])
    L += ["", "Median seconds of one search by kind (d, n, kind: seconds, searches): " +
          "; ".join(f"d{d} n{n} {k}: {med(v):.0f} ({len(v)})" for (d, n, k), v in sorted(kinds.items())) + ".", ""]
    if bad:
        L += ["## Failed units", ""] + [f"- d={r['d']} n={r['n']} {r['law']}: `{r['error'].strip().splitlines()[-1]}`" for r in bad]
    reading = OUT / "generation_reading.md"  # hand-written reading of the tables, appended as it stands
    if reading.exists():
        L += ["", reading.read_text(encoding="utf-8").rstrip()]
    (OUT / "generation.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(rows)} samples -> {OUT / 'generation.md'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["laws", "contain", "count", "run", "report"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--minutes", type=float, default=600.0)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "laws":
        draw_laws()
    elif a.part == "contain":
        contain()
    elif a.part == "count":
        us = units()
        for u in us:
            print(u, len([x for t in u["tiers"] for x in TIERS[t]]), "searches")
        print(len(us), "units")
    elif a.part == "run":
        if a.workers > 2:
            raise SystemExit("at most 2 workers")
        run(a.workers, a.minutes, a.limit)
    else:
        report()


if __name__ == "__main__":
    main()
