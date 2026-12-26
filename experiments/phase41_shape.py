"""Phase 41, after the fact: the shape of the tested averages of the application rerun.

    python experiments/phase41_shape.py [--workers 3]     # -> phase41/shape.jsonl, phase41/shape.md

The records of the rerun (`phase41/app.jsonl`) hold the average at the quartiles only and not its member formulas, so this
script fits the procedure again on each of the 15 units, exactly as `phase41.app_task` does and with the fronts of the
searches saved in `phase41/app_cache` (no search is run: a missing front is an error), and evaluates the average at every
household between the 1st and the 99th percentile of expenditure. It checks that the refit reproduces the recorded values at
the quartiles. It imports `phase41.py` and changes nothing in it. Not part of the specification; computed with the results
known; nothing here was used to select.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase41 as P41  # noqa: E402

import numpy as np  # noqa: E402

OUT = Path(__file__).resolve().parent / "phase41"
GATE = "u2"
NAMES = ("G5_u2", "wl", "quad", "cf", "cf_u2", "pl")


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    s, ux, cov = u["sample"], u["units"], u["cov"]
    d, X, y, Z, cl, W = P41.sample_arrays(s)
    factor = {"median": 1.0, "file": d["scale"], "mean": 1.0 / float(d["x"].mean()), "file10": d["scale"] / 10.0}[ux]
    X = X * factor
    Zi = P41.instruments(Z, W if cov else None)
    if cov:
        y, _ = P41.partial_out(X, y, Zi, W)
    q = np.quantile(d["x"], P41.P39.QUARTILES)[:, None] * factor
    lo, hi = np.quantile(X[:, 0], [0.01, 0.99])
    xs = np.sort(X[(X[:, 0] >= lo) & (X[:, 0] <= hi), 0])[:, None]
    inn = np.exp(np.linspace(*np.quantile(np.log(d["x"]), [0.05, 0.95]), P41.N_INTERIOR))[:, None] * factor
    F = P41.make_functional(np.vstack([q, xs]), inn)
    name = f"{s}_{ux}{'_cov' if cov else ''}"
    cfile = OUT / "app_cache" / f"{name}.jsonl"
    cached = {r["name"] for r in P41.P26.read(cfile)} if cfile.exists() else set()
    if not set(P41.P26.SRC_C) <= cached:
        raise RuntimeError(f"fronts missing for {name}")
    ws = P41.seed(s, ux, cov, "work")
    sd = dict(work=ws, boot=P41.seed(s, ux, cov, "boot"), spline=P41.seed(s, ux, cov, "spline"), pairs=P41.seed(s, ux, cov, "pairs"))
    nothing = lambda g: dict(error=None, elast_rms=None)  # noqa: E731
    with np.errstate(all="ignore"):
        base = P41.first_and_library(X, y, Zi, cl, ws)
        fronts, _ = P41.searches(X, base["target"], [P41.seed(s, ux, cov, g) for g in P41.P26.SRC_C], cfile)
        fit = P41.fit_formula(X, y, Zi, seed=ws, fronts=fronts, library=base["library"], cluster=cl)
        est = P41.estimators(X, y, Zi, cl, fit, F, nothing, sd, False)["est"]
        # the members of the average: the lines of `phase41.estimators`, repeated
        crit = P41.P39.criterion(Zi, cl)
        ctrl = P41.pcf.control(X, crit)
        J, qq = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
        cfu = P41.DEV.cf_fixed(X, y, Zi, P41.SCI.raised(J, 2), qq)
        T = np.log(X)
        tester = P41.Tester(ctrl, crit, {"cv": fit.first_step.basis(T), "u2": cfu.basis(T)})
        forms = P41.distinct_forms(fit.candidates, X, float(y.std()), top=10**6)[:5]
        tests = [P41.form_tests(tester, form, th, X, y, P41.BOUND) for _, form, th in forms]
        keep = [k for k in range(len(forms)) if P41.passes(tests[k], GATE)]
        w = P41.D40.weights([forms[k][0].bic for k in keep]) if keep else []
    m, n = 3, len(xs)
    out = dict(u, name=name, n=int(len(y)), factor=float(factor), x_units=[float(v) for v in xs[:, 0]], x_over_median=[float(v) for v in xs[:, 0] / (float(np.median(d["x"])) * factor)],
               members=[dict(expr=str(forms[k][1].expr(forms[k][2])), found=forms[k][0].expr, src=list(forms[k][0].sources), p=int(forms[k][0].n_constants), bic=float(forms[k][0].bic), weight=float(wi),
                             lof_p=float(tests[k]["u2"][2]), J_p=float(tests[k]["J"][2])) for wi, k in zip(w, keep)],
               top5=[dict(expr=str(forms[k][1].expr(forms[k][2])), bic=float(forms[k][0].bic), passes=bool(P41.passes(tests[k], GATE))) for k in range(len(forms))], est={})
    for a in NAMES:
        f = np.asarray(est[a]["f"], dtype=float)
        out["est"][a] = dict(quartiles=[None if not np.isfinite(v) else float(v) for v in np.r_[f[:m], f[m + n:m + n + m]]], share=[None if not np.isfinite(v) else float(v) for v in f[m:m + n]],
                             elast=[None if not np.isfinite(v) else float(v) for v in f[m + n + m:m + n + m + n]], k=est[a].get("k"), rep=est[a].get("rep"))
    return out


def summary(r: dict, a: str) -> dict:
    e = r["est"][a]
    w, el, x = np.array(e["share"], dtype=float), np.array(e["elast"], dtype=float), np.array(r["x_over_median"])
    neg = el < 0
    return dict(share_min=float(np.nanmin(w)), share_max=float(np.nanmax(w)), in01=bool(np.nanmin(w) >= 0 and np.nanmax(w) <= 1), decreasing=bool(np.all(np.diff(w) <= 1e-12)),
                el_min=float(np.nanmin(el)), el_max=float(np.nanmax(el)), el_first=float(el[0]), el_last=float(el[-1]), neg=float(np.mean(neg)), above1=float(np.mean(el > 1)),
                neg_from=float(x[neg].min()) if neg.any() else None)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    f = OUT / "shape.jsonl"
    done = {r["name"]: r for r in P41.P26.read(f)} if f.exists() else {}
    units = [u for u in P41.app_units() if f"{u['sample']}_{u['units']}{'_cov' if u['cov'] else ''}" not in done]
    if units:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for r in pool.map(task, units):
                with f.open("a") as h:
                    h.write(json.dumps(r) + "\n")
                done[r["name"]] = r
                print("done", r["name"], flush=True)
    rec = {(r["sample"], r["units"], r["cov"]): r for r in P41.P26.read(OUT / "app.jsonl")}
    L = ["# Phase 41, after the fact: the shape of the tested averages of the application rerun", "",
         "Written by `experiments/phase41_shape.py` (a refit of the 15 units with the saved fronts; see its docstring). Every household between the 1st and the 99th percentile of expenditure. "
         "`same`: the largest difference between the refit and the record of the rerun over the three shares and the three elasticities at the quartiles.", "",
         "| sample | units | cov | estimator | k | same | share min | share max | in [0,1] | decreasing | elasticity at 1% | at 99% | min | max | households with negative elasticity | from x/median | above 1 |",
         "|---|---|---|---|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    order = sorted(done.values(), key=lambda r: (P41.SAMPLES.index(r["sample"]), r["cov"], r["units"]))
    for r in order:
        ra = rec[(r["sample"], r["units"], r["cov"])]["arms"]["s"]["est"]
        for a_ in NAMES:
            s_ = summary(r, a_)
            ref = np.array(ra[a_]["f"][:6], dtype=float)
            same = float(np.nanmax(np.abs(np.array(r["est"][a_]["quartiles"], dtype=float) - ref)))
            L.append(f"| {r['sample']} | {r['units']} | {r['cov']} | {a_} | {r['est'][a_]['k'] if r['est'][a_]['k'] is not None else '-'} | {same:.1e} | {s_['share_min']:.3f} | {s_['share_max']:.3f} | {s_['in01']} | {s_['decreasing']} | "
                     f"{s_['el_first']:.3f} | {s_['el_last']:.3f} | {s_['el_min']:.3f} | {s_['el_max']:.3f} | {100 * s_['neg']:.1f}% | {'-' if s_['neg_from'] is None else format(s_['neg_from'], '.2f')} | {100 * s_['above1']:.1f}% |")
    L += ["", "## The members of the averages", ""]
    for r in order:
        L.append(f"- **{r['sample']} {r['units']}{' cov' if r['cov'] else ''}** (k = {len(r['members'])}): " + "; ".join(f"`{m['expr']}` (weight {m['weight']:.2f}, {'/'.join(m['src'])}, fit p {m['lof_p']:.2f}, J p {m['J_p']:.2f})" for m in r["members"])
                 + ". Not passing among the five: " + (", ".join(f"`{t['expr']}`" for t in r["top5"] if not t["passes"]) or "none") + ".")
    (OUT / "shape.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("->", OUT / "shape.md")


if __name__ == "__main__":
    main()
