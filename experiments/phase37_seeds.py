"""Phase 37, DEVELOPMENT (post hoc): how much what the procedure reports depends on the run of the symbolic searches.

    python experiments/phase37_seeds.py --part sim --workers 3   # resumable -> phase37/seeds/sim.jsonl (about 9 worker-hours)
    python experiments/phase37_seeds.py --part app               # resumable -> phase37/seeds/app.jsonl (one process, about 2 hours)
    python experiments/phase37_seeds.py --part report            # -> phase37/seeds/report.md
    --limit N   at most N units of the part

The searches run on several threads and are not reproducible from their seed, and the bootstrap of the procedure repeats the
selection among the candidates but not the searches. This measures the variability that a user meets on running the
procedure again on the same data.

Simulation: the 54 samples of the cell base1000 with seed index 0 of Phase 37 (all laws, d = 1, 2, 3). In each, the three
searches are run twice more ("runs" 1 and 2, seeds derived from the tag "phase37/seeds"), on the same first step; the
library forms and the templates are those of the record. The procedure is fitted with each set of fronts. Recorded: the
selected formula, its form (the formula with its constants as symbols), whether it is reported, its errors, its
elasticities at the median point with the interval of the delta method; the bootstrap of the record is not repeated. Run 0
is the record of Phase 37 (phase37/formula.jsonl).

Application: the eight shares on all households (`phase36_enigh_formula.py`), two more runs of the three searches on the
first step, with the library forms of the record of Phase 28; the procedure with each set of fronts, its formula, its form,
its verdict and the expenditure elasticity at the median household and averaged over the interior households. Run 0 is the
record (phase36/enigh/runs.jsonl).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_cf import fit_formula  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

P37.configure()
P26, I = P37.P26, P37.I
OUT = P37.OUT_DIR / "seeds"
SIM, APP = OUT / "sim.jsonl", OUT / "app.jsonl"
RUNS = (1, 2)
TAG = "phase37/seeds"


def form_of(expr: str, d: int) -> str:
    return str(parametrize(expr, d).form)


def read(path: Path) -> list[dict]:
    return [json.loads(x) for x in path.read_text(encoding="utf-8").splitlines() if x.strip()] if path.exists() else []


def fronts(X, target, cache: Path, seeds: dict[str, int]) -> dict[str, list[str]]:
    """The three searches on the target, from the cache where they are already there."""
    done = {r["name"]: r for r in read(cache) if "error" not in r}
    for g, rs in seeds.items():
        if g not in done:
            t = time.time()
            rec = dict(name=g, random_state=rs)
            rec.update(P26.C.search_front(X, target, P26.MAXSIZE, P26.NITERATIONS, random_state=rs))
            rec["secs"] = time.time() - t
            with cache.open("a", encoding="utf-8") as f:
                f.write(json.dumps(rec) + "\n")
            done[g] = rec
    return {g: done[g]["exprs"] for g in seeds}


# ------------------------------------------------------------------ simulation


def sim_units() -> list[dict]:
    return [dict(u, run=k) for u in P37.units(False) if u["cell"] == "base1000" and u["index"] == 0 for k in RUNS]


def sim_key(u: dict) -> tuple:
    return P37.key(u) + (u["run"],)


def sim_task(u: dict, library: list[str]) -> dict:
    out = {k: u[k] for k in ("d", "law", "group", "n", "cell", "index", "run")}
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        d = u["d"]
        law, meta = P26.get_law(d, u["law"])
        s, fresh = P37.draw(u)
        ws = P37.work_seed(u)
        X = B.as_2d(s.X)
        with np.errstate(all="ignore"):
            target = B.fit_control_function(X, s.y, multi_criterion(s.Z), seed=ws)(X)
        seeds = {g: derived_seed(TAG, u["run"], u["index"], u["law"], u["cell"], u["d"], u["n"], g) for g in P26.SRC_C}
        cache = OUT / "cache" / f"d{d}_{u['law']}_{u['cell']}_{u['index']}_run{u['run']}.jsonl"
        cache.parent.mkdir(parents=True, exist_ok=True)
        fr = fronts(X, target, cache, seeds)
        errs = lambda g: {k: v for k, v in P26.clean(multi_errors(g, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in P37.METRICS}  # noqa: E731
        with np.errstate(all="ignore"):
            fit = fit_formula(s.X, s.y, s.Z, seed=ws, fronts=[fr[g] for g in P26.SRC_C], library=library)
            pts = I.make_points(law, meta["kind"], s.X)
            truth = I.functionals(law, pts)[0]
            desc = P37.describe(fit, errs, pts, truth)
        out.update(F=desc, form=form_of(fit.candidate.expr, d), truth=[float(x) for x in truth], seeds=seeds, n_candidates=len(fit.candidates), secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def run_sim(workers: int, limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    runs = {P37.key(r): r for r in P26.read(P37.OUT_DIR / "runs.jsonl") if "error" not in r}
    done = {sim_key(r) for r in read(SIM) if "error" not in r}
    todo = [u for u in sim_units() if sim_key(u) not in done and P37.key(u) in runs][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done), {workers} workers", flush=True)
    pool, pending, fails = ProcessPoolExecutor(max_workers=workers), {}, 0
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                lib = [c["expr"] for c in runs[P37.key(u)]["cands"] if "lib" in c["src"]]
                pending[pool.submit(sim_task, u, lib)] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                fails += "error" in r
                with SIM.open("a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                print(f"{time.strftime('%H:%M:%S')}  {sim_key(u)}" + ("  ERROR" if "error" in r else f"  {r['secs']:.0f} s"), flush=True)
    finally:
        pool.shutdown(wait=True)
    return 1 if fails else 0


# ------------------------------------------------------------------ application


def app_task(share: str, run: int) -> dict:
    import phase28_enigh2 as P28
    import phase36_enigh_formula as P36
    from symiv.baselines.multi_exog import fit_control_function_exog

    out = dict(share=share, sample="full", run=run)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        r = next(x for x in P26.read(P28.OUT_DEFAULT / "runs.jsonl") if "error" not in x and P28.key(x) == (share, "full"))
        X, y, Z, psu = P28.arrays(dict(share=share, sample="full", rows=None))
        crit = P28.criterion(Z, psu)
        with np.errstate(all="ignore"):
            target = fit_control_function_exog(X, y, crit, P28.EXOGENOUS, seed=r["work_seed"])(X)
        seeds = {g: derived_seed(TAG, "app", run, share, g) for g in P26.SRC_C}
        cache = OUT / "cache" / f"app_{share}_run{run}.jsonl"
        cache.parent.mkdir(parents=True, exist_ok=True)
        fr = fronts(X, target, cache, seeds)
        with np.errstate(all="ignore"):
            fit = fit_formula(X, y, Z, seed=r["work_seed"], fronts=[fr[g] for g in P26.SRC_C], library=[c["expr"] for c in r["cands"] if "lib" in c["src"]],
                              exogenous=P28.EXOGENOUS, cluster=psu)
            med = np.median(P28.sample(None)["X"], axis=0)
            inner, floor = X[P28.points(X)[3]], P28.FLOOR * float(y.std())
            F, _ = P36.functional(med, inner, floor, fit.selected)
            est = F(fit.selected)
        t = fit.tests
        out.update(expr=fit.selected.expr, form=form_of(fit.candidate.expr, 2), p=fit.candidate.n_constants, bic=fit.candidate.bic, lof_p=t.lof_p, J_p=t.J_p,
                   reported=bool(fit.reported), est=[float(v) if np.isfinite(v) else None for v in est], seeds=seeds, secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def run_app(limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    shares = ("food_home", "food_away", "clothing", "energy", "public_transport", "vehicle_fuel", "communications", "leisure")
    done = {(r["share"], r["run"]) for r in read(APP) if "error" not in r}
    todo = [(s, k) for k in RUNS for s in shares if (s, k) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done)", flush=True)
    fails = 0
    for s, k in todo:
        r = app_task(s, k)
        fails += "error" in r
        with APP.open("a", encoding="utf-8") as f:
            f.write(json.dumps(r) + "\n")
        print(f"{time.strftime('%H:%M:%S')}  {s} run {k}" + ("  ERROR" if "error" in r else f"  {r['secs']:.0f} s"), flush=True)
    return 1 if fails else 0


# ------------------------------------------------------------------ report


def report() -> None:
    fmt = lambda x: "-" if x is None or not np.isfinite(x) else f"{x:.3f}"  # noqa: E731
    L = ["# How much the procedure depends on the run of the searches (DEVELOPMENT, post hoc)", "",
         "Written by `experiments/phase37_seeds.py --part report`. Run 0 is the record; runs 1 and 2 repeat the three searches with "
         "new seeds on the same data, first step and library.", ""]
    rec = {P37.key(r): r for r in P26.read(P37.OUT_DIR / "formula.jsonl") if "error" not in r}
    S = [r for r in read(SIM) if "error" not in r]
    by: dict[tuple, dict[int, dict]] = {}
    for r in S:
        by.setdefault(P37.key(r), {})[r["run"]] = r
    full = {k: v for k, v in by.items() if set(v) == set(RUNS) and k in rec}
    if full:
        rows = []
        for k, v in full.items():
            r0 = rec[k]
            d = r0["d"]
            runs = [dict(F=r0["F"], form=form_of(r0["F"]["found"], d))] + [v[j] for j in RUNS]
            forms = [x["form"] for x in runs]
            rep = [x["F"]["reported"] for x in runs]
            est = np.array([x["F"]["est"][:d] for x in runs], dtype=float)
            err = [x["F"]["errors"]["error"] for x in runs]
            b = r0["B"]
            half = (np.full(d, np.nan) if b.get("undefined") or b.get("lo") is None or b.get("hi") is None
                    else (np.array(b["hi"][:d], dtype=float) - np.array(b["lo"][:d], dtype=float)) / 2)
            rows.append(dict(group=r0["group"], d=d, same_form=len(set(forms)) == 1, pairs=sum(a == b for i, a in enumerate(forms) for b in forms[i + 1:]),
                             same_verdict=len(set(rep)) == 1, any_rep=any(rep), sd=np.nanstd(est, axis=0, ddof=1), half=half, err=err,
                             err_range=max(err) - min(err)))
        L += ["## Simulation: the 54 samples of base1000, seed index 0", "", f"Samples with all three runs: {len(rows)}.", "",
              "| group | samples | same form in all 3 runs | pairs of runs with the same form | same verdict in all 3 | median range of the function error | median sd of the elasticity over runs / half-length of the bootstrap interval |",
              "|---|---:|---:|---:|---:|---:|---:|"]
        for g in ("A", "B", "C", "ABC"):
            rs = [r for r in rows if r["group"] in g]
            if not rs:
                continue
            ratio = [s / h for r in rs for s, h in zip(r["sd"], r["half"]) if np.isfinite(s) and np.isfinite(h) and h > 0]
            L.append(f"| {g} | {len(rs)} | {sum(r['same_form'] for r in rs)} | {sum(r['pairs'] for r in rs)} of {3 * len(rs)} | {sum(r['same_verdict'] for r in rs)} | "
                     f"{fmt(float(np.median([r['err_range'] for r in rs])))} | {fmt(float(np.median(ratio)) if ratio else float('nan'))} |")
        L.append("")
    A = [r for r in read(APP) if "error" not in r]
    if A:
        r36 = {r["share"]: r for r in P26.read(P37.OUT_DIR.parent / "phase36" / "enigh" / "runs.jsonl") if "error" not in r and r["sample"] == "full"}
        L += ["## Application: all households", "", "| share | run | formula | reported | elasticity, median household | elasticity, interior mean |", "|---|---:|---|---|---:|---:|"]
        for s in r36:
            r0 = r36[s]
            L.append(f"| {s} | 0 | `{r0['selected']['expr']}` | {'yes' if r0['reported'] else 'no'} | {fmt(r0['est'][1])} | {fmt(r0['est'][4])} |")
            for r in sorted((x for x in A if x["share"] == s), key=lambda x: x["run"]):
                L.append(f"| | {r['run']} | `{r['expr']}` | {'yes' if r['reported'] else 'no'} | {fmt(r['est'][1])} | {fmt(r['est'][4])} |")
        L.append("")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["sim", "app", "report"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.part == "report":
        report()
        sys.exit(0)
    code = run_sim(a.workers, a.limit) if a.part == "sim" else run_app(a.limit)
    sys.stdout.flush()
    os._exit(code)
