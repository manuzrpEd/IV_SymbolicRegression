"""Phase 36 (ENIGH), POST HOC: the procedure `symiv.formula_cf.fit_formula` on the two-regressor Engel curves of Phase 28.

    python experiments/phase36_enigh_formula.py --part run --workers 1   # -> phase36/enigh/runs.jsonl (resumable: one line per share and sample)
    python experiments/phase36_enigh_formula.py --part report            # -> phase36/enigh/summary.md, from the records only
    --shares food_home ...   only these shares;  --limit N   at most N units

The procedure was built on simulated samples after the results of Phase 28 had been read, so nothing here was specified before
the data were analysed. No search is run: the samples, the seeds, the saved search fronts and the library forms are those of
Phase 28 (experiments/phase28_enigh2.py; records read, not changed), whose searches were run on the same first step.

One unit is a share (eight) on all households or on one half of the sampling units (`phase28_enigh2.sample`). The share is a
function of per-capita expenditure x0 (endogenous) and household size x1 (exogenous, its own instrument); the variances of the
two tests and of the intervals are clustered by primary sampling unit. Recorded:
  the selected formula, its two tests and whether it is reported; the same two tests for every textbook template and for the
  five candidates with the smallest BIC;
  the share, the expenditure elasticity 1 + (dw/dlog x0)/w and dw/dlog x1, at the median household of the WHOLE sample and
  averaged over the interior points of the sample of the unit, with delta-method intervals for the formula (the form taken as
  given) and without intervals for the first step. Interior points at which the estimate of the share is below the floor of
  Phase 28 are left out of the mean of the elasticity; the set of points is held fixed in the interval;
  halves: the Anderson-Rubin statistic on the OTHER half of the selected formula, of the first step and of the reported
  estimate, as `phase28_enigh2.analyse_holdout`;
  a check: the first step has the (J, q) of the record of Phase 28.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase28_enigh2 as P28  # noqa: E402  (first: it sets the thread variables before NumPy loads)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase26 as P26  # noqa: E402
from symiv import pcf  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_cf import BOUND, decide, fit_formula  # noqa: E402
from symiv.identification import ar_statistic  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402

OUT = Path(__file__).parent / "phase36" / "enigh"
OTHER = {"half1": "half2", "half2": "half1"}
NAMES = ("share", "elasticity", "d_logsize")
TOP = 5


def num(v):
    return [float(x) if np.isfinite(x) else None for x in np.atleast_1d(v)]


def functional(med: np.ndarray, inner: np.ndarray, floor: float, g0):
    """g -> (share, elasticity, dw/dlog x1) at the median point, then averaged over the interior points where g0 exceeds the floor."""
    with np.errstate(all="ignore"):
        keep = np.asarray(g0(inner), dtype=float) > floor
    P = np.vstack([med[None, :], inner])

    def f(g):
        with np.errstate(all="ignore"):
            w, D = np.asarray(g(P), dtype=float), log_gradient(g, P, P28.H)
            e = 1 + D[:, 0] / w
            return np.array([w[0], e[0], D[0, 1], w[1:].mean(), e[1:][keep].mean() if keep.any() else np.nan, D[1:, 1].mean()])

    return f, float(1 - keep.mean())


def tests_dict(t) -> dict:
    return dict(lof=t.lof, lof_df=t.lof_df, lof_p=t.lof_p, J=t.J, J_df=t.J_df, J_p=t.J_p, passes=decide(t.lof_p, t.J_p))


def task(share: str, sample: str) -> dict:
    warnings.filterwarnings("ignore")
    u = dict(share=share, sample=sample, rows=None)
    out = dict(share=share, sample=sample)
    try:
        t0 = time.time()
        r = next(x for x in P26.read(P28.OUT_DEFAULT / "runs.jsonl") if "error" not in x and P28.key(x) == (share, sample))
        saved = {c["name"]: c for c in P26.read(P28.cache_file(P28.OUT_DEFAULT, u)) if "error" not in c}
        X, y, Z, psu = P28.arrays(u)
        fit = fit_formula(X, y, Z, seed=r["work_seed"], fronts=[saved[g]["exprs"] for g in P26.SRC_C], library=[c["expr"] for c in r["cands"] if "lib" in c["src"]],
                          exogenous=P28.EXOGENOUS, cluster=psu)
        crit = P28.criterion(Z, psu)
        ctrl, basis = pcf.control(X, crit, exogenous=P28.EXOGENOUS), fit.first_step.basis(np.log(X))

        def tested(c) -> dict:
            form = parametrize(c.expr, 2)
            return dict(expr=str(form.expr(c.theta)), sources=list(c.sources), p=c.n_constants, bic=c.bic, rss=c.rss,
                        at_bound=P28.at_bound(c.theta)) | tests_dict(formula_tests(form, c.theta, X, y, ctrl, crit, basis, BOUND))

        ok = sorted((c for c in fit.candidates if c.theta is not None), key=lambda c: (c.bic, c.n_constants, c.nodes))
        c = fit.candidate
        med = np.median(P28.sample(None)["X"], axis=0)
        inner, floor = X[P28.points(X)[3]], P28.FLOOR * float(y.std())
        F, left = functional(med, inner, floor, fit.selected)
        est, lo, hi = fit.interval(F)
        Fs, left_s = functional(med, inner, floor, fit.first_step)
        out.update(n=len(y), psus=int(len(np.unique(psu))), K=crit.K, rss_first=float(np.sum(ctrl.M(y - fit.first_step(X)) ** 2)), n_candidates=len(fit.candidates),
                   first_ok=[fit.first_step.info[k] for k in ("J", "q")] == [r["cf_info"][k] for k in ("J", "q")], cf_info=dict(J=int(fit.first_step.info["J"]), q=int(fit.first_step.info["q"])),
                   selected=tested(c), theta=num(c.theta), se=num(np.sqrt(np.diag(fit.tests.theta_cov))), capped=bool(c.capped), reported=fit.reported, est=num(est), lo=num(lo), hi=num(hi),
                   left_out=left, spline=num(Fs(fit.first_step)), left_out_spline=left_s, median_point=num(med), p28=r["sets"]["P"]["expr"],
                   top=[tested(x) for x in ok[:TOP]], templates=[tested(x) for x in ok if "template" in x.sources])
        if sample in OTHER:
            Xt, yt, Zt, pt = P28.arrays(dict(u, sample=OTHER[sample]))
            ct = P28.criterion(Zt, pt)
            ar = {k: float(ar_statistic(P28._Fitted(g), Xt, yt, ct, np.empty(0))) for k, g in (("formula", fit.selected), ("spline", fit.first_step), ("reported", fit))}
            out["holdout"] = dict(ar=ar, critical=float(chi2.ppf(P28.LEVEL, ct.K)), K=ct.K)
        out.update(secs=time.time() - t0, parts={k: round(v, 1) for k, v in fit.secs.items()})
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run(shares, workers: int, limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "runs.jsonl"
    done = {P28.key(r) for r in P26.read(path) if "error" not in r}
    todo = [(u["share"], u["sample"]) for u in P28.units(shares, None) if P28.key(u) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} units to run ({len(done)} done), {workers} workers", flush=True)
    failed, t0 = 0, time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, fut in enumerate(as_completed([pool.submit(task, *u) for u in todo]), 1):
            r = fut.result()
            with path.open("a", encoding="utf-8") as f:
                f.write(json.dumps(r) + "\n")
            if "error" in r:
                failed += 1
                print(f"[{i}/{len(todo)}] {r['share']} {r['sample']} ERROR {r['error'].strip().splitlines()[-1]}", flush=True)
            else:
                s = r["selected"]
                print(f"[{i}/{len(todo)}] {r['share']} {r['sample']} {r['secs']:.0f}s {'reported' if r['reported'] else 'first step'} {s['expr'][:80]} lof p {s['lof_p']:.3f} J p {s['J_p']:.3f}  "
                      f"{time.time() - t0:.0f}s elapsed, about {(time.time() - t0) / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    return 1 if failed else 0


def short(e: str) -> str:
    return P28.short(e)


def report() -> None:
    R = {P28.key(r): r for r in P26.read(OUT / "runs.jsonl") if "error" not in r}
    f = lambda v, k=3: "–" if v is None else f"{v:.{k}f}"  # noqa: E731
    ci = lambda r, i: f"{f(r['est'][i])} [{f(r['lo'][i])}, {f(r['hi'][i])}]"  # noqa: E731
    t = lambda s: f"{s['lof']:.1f} ({s['lof_df']}), {s['lof_p']:.3f} | {s['J']:.1f} ({s['J_df']}), {s['J_p']:.3f}"  # noqa: E731
    L = ["# Phase 36, ENIGH 2022 with two regressors: the one procedure (post hoc)", "", f"Written by `experiments/phase36_enigh_formula.py --part report` from {len(R)} of 24 units. x0: per-capita quarterly "
         "expenditure in tens of thousands of pesos; x1: household size. Tests and intervals clustered by sampling unit; the intervals take the selected form as given.", "",
         f"First steps equal to those of Phase 28 in (J, q): {sum(r['first_ok'] for r in R.values())} of {len(R)}.", "",
         "## The selected formula", "", "| share | sample | formula | constants | lack of fit (df), p | J (df), p | reported | a constant at the bound |", "|" + "---|" * 8]
    for (s, h), r in R.items():
        c = r["selected"]
        L.append(f"| {s} | {h} | {short(c['expr'])} | {c['p']} | {t(c)} | {'formula' if r['reported'] else 'first step'} | {'yes' if c['at_bound'] else 'no'} |")
    for j, where in ((0, "at the median household"), (3, "averaged over the interior")):
        L += ["", f"## Functionals {where}: formula [95% interval], first step", "", "| share | sample | reported | share of the budget | first step | elasticity | first step | dw/dlog x1 | first step |", "|" + "---|" * 9]
        for (s, h), r in R.items():
            L.append(f"| {s} | {h} | {'formula' if r['reported'] else 'first step'} | " + " | ".join(f"{ci(r, j + i)} | {f(r['spline'][j + i])}" for i in range(3)) + " |")
    L += ["", "## Hold-out: Anderson-Rubin statistics on the other half", "", "| share | fitted on | critical value | selected formula | first step | reported estimate |", "|" + "---|" * 6]
    for (s, h), r in R.items():
        if "holdout" in r:
            a = r["holdout"]
            L.append(f"| {s} | {h} | {a['critical']:.1f} | " + " | ".join(f"{a['ar'][k]:.1f}{' rejected' if a['ar'][k] > a['critical'] else ''}" for k in ("formula", "spline", "reported")) + " |")
    L += ["", "## All households: the templates and the five candidates with the smallest BIC", "", "| share | formula | sources | constants | BIC less the smallest | lack of fit (df), p | J (df), p |", "|" + "---|" * 7]
    for (s, h), r in R.items():
        if h == "full":
            seen = set()
            for c in r["top"] + r["templates"]:
                if c["expr"] not in seen:
                    seen.add(c["expr"])
                    L.append(f"| {s} | {short(c['expr'])} | {'+'.join(c['sources'])} | {c['p']} | {c['bic'] - r['top'][0]['bic']:.1f} | {t(c)} |")
    (OUT / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["run", "report"])
    ap.add_argument("--shares", nargs="+", default=list(P28.SHARES), choices=list(P28.SHARES))
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(run(a.shares, a.workers, a.limit))
    report()
