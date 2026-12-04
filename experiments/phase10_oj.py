"""Phase 10: the shape of demand for refrigerated orange juice (README §8.3, §12.9).

    python experiments/fetch_data.py --only oj          # data/orangejuice_yx.csv (needs ".[apps]")
    python experiments/phase10_oj.py --part run          # resumable; -> experiments/phase10/runs.jsonl
    python experiments/phase10_oj.py --part report       # -> experiments/phase10/summary.md

Data: weekly sales of 11 refrigerated orange-juice products in 83 stores of Dominick's Finer Foods (Chicago), the
`orangeJuice` data of the R package `bayesm` (Montgomery 1997): log units sold, the shelf price of each product in
dollars per ounce, feature-advertisement and in-store-deal indicators, and the retailer's gross margin in percent.

Model, one product at a time:

    log q_st = f0(p_st) + a_s + g'w_st + u_st,     E[u_st | c_st, s, w_st] = 0,

with p the product's own price in cents per ounce, a_s a store effect, w the controls of the specification and c the
wholesale cost, price x (1 - margin / 100), which shifts the price and is taken to be excluded from demand.

The store effects and the controls are handled through the instruments, as the cohort effects are in phase6_ak.py:
the instruments are a cubic-spline basis of log cost, residualized on the store dummies and on the controls, plus the
constant. A residualized column is orthogonal in the sample to every store dummy and every control, so its moment
with log q - f(p) does not depend on a_s or g and the model needs no estimate of either. The constant's moment sets
the level of f, which the store effects leave unidentified: f is normalized to have the mean of the outcome, which is
demeaned within store. Only the shape of f is identified, and every statement below is about the shape.

Dependence. Wholesale cost is set for the chain: 95% of its within-store variation is common to all stores in a week,
and so is 76% of the variation of sales. The store-weeks of one week are therefore one draw of the instrument, not
83. The weights and the S tests are clustered by week (symiv.criteria.clustered), which leaves about 120 clusters,
and the number of instruments is set to K = 6 so that the clustered variance of the moments can be estimated.
Treating the store-weeks as independent rejects every candidate formula, by a wide margin.

Specifications: "promo" (controls: feature and deal; the main one), "cross" (the same plus the log prices of the ten
other products), "none" (store effects only).

The method is the one of Phase 9: plain PySR, PySR distilled from the sieve-2SLS curve, the library path and the
templates; pilot-weight J, BIC and the structure term; the identification report.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import sympy as sp
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).parent))
from phase4 import DISTILL_POINTS, SEARCH  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.criteria import MomentCriterion, clustered  # noqa: E402
from symiv.criteria.instruments import orthonormalize, spline_basis  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm, pilot_weight  # noqa: E402
from symiv.identification import identification_report, s_statistic  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

HERE = Path(__file__).parent
DATA = HERE.parent / "data" / "orangejuice_yx.csv"
OUT_DIR = HERE / "phase10"
RUNS = OUT_DIR / "runs.jsonl"
INDEPENDENCE = OUT_DIR / "independence.jsonl"
REPORT = OUT_DIR / "summary.md"

BRANDS = {1: "Tropicana Premium 64 oz", 2: "Tropicana Premium 96 oz", 3: "Florida's Natural 64 oz", 4: "Tropicana 64 oz",
          5: "Minute Maid 64 oz", 6: "Minute Maid 96 oz", 7: "Citrus Hill 64 oz", 8: "Tree Fresh 64 oz",
          9: "Florida Gold 64 oz", 10: "Dominick's 64 oz", 11: "Dominick's 128 oz"}
SPECS = ("promo", "cross", "none")
SPEC_LABEL = dict(promo="store effects, feature and deal", cross="store effects, feature, deal and the other products' log prices",
                  none="store effects only")
QUANTILES = (0.1, 0.5, 0.9)
K_INSTRUMENTS = 6  # few, because the moment variance is estimated from about 120 week clusters
BENCHMARKS = {"constant elasticity": "0.5 - 0.5*log(x0)", "semi-log": "0.5 - 0.5*x0"}  # a + b log p and a + b p


def load(brand: int, spec: str) -> dict:
    df = pd.read_csv(DATA)
    d = df[df["brand"] == brand].reset_index(drop=True)
    price = d[f"price{brand}"].to_numpy(dtype=float)
    cost = price * (1.0 - d["profit"].to_numpy(dtype=float) / 100.0)
    keep = cost > 0
    d, price, cost = d[keep].reset_index(drop=True), price[keep], cost[keep]
    store, week = d["store"].to_numpy(), d["week"].to_numpy()
    y = (d["logmove"] - d.groupby("store")["logmove"].transform("mean")).to_numpy(dtype=float)
    controls = []
    if spec in ("promo", "cross"):
        controls += [d["feat"].to_numpy(dtype=float), d["deal"].to_numpy(dtype=float)]
    if spec == "cross":
        controls += [np.log(d[f"price{j}"].to_numpy(dtype=float)) for j in BRANDS if j != brand]
    stores = np.unique(store)
    D = np.column_stack([(store == s).astype(float) for s in stores] + controls)  # store dummies span the constant
    return dict(y=y, X=(100.0 * price)[:, None], log_cost=np.log(cost), D=D, store=store, week=week, n_dropped=int((~keep).sum()))


def residualize(M: np.ndarray, D: np.ndarray) -> np.ndarray:
    return M - D @ np.linalg.lstsq(D, M, rcond=None)[0]


def criterion(log_cost: np.ndarray, D: np.ndarray, week: np.ndarray) -> MomentCriterion:
    """The constant and the spline basis of log cost residualized on the store dummies and the controls; week clusters."""
    B = spline_basis(log_cost[:, None], K_INSTRUMENTS)
    crit = MomentCriterion(orthonormalize(np.column_stack([np.ones(len(log_cost)), residualize(B[:, 1:], D)])), "gmm")
    return clustered(crit, week)


def linear_iv(lx: np.ndarray, y: np.ndarray, lc: np.ndarray, D: np.ndarray, store: np.ndarray, week: np.ndarray) -> dict:
    """Log-log benchmark with one instrument: OLS and 2SLS elasticities, and the first-stage F clustered by week and by store."""
    x, yy, z = (residualize(v, D) for v in (lx, y, lc))
    pi = (z @ x) / (z @ z)
    e = x - pi * z
    F = {}
    for name, ids in (("week", week), ("store", store)):
        g = pd.Series(z * e).groupby(ids).sum().to_numpy()
        F[name] = float(pi**2 * (z @ z) ** 2 / (g @ g))
    common = float(pd.Series(z).groupby(week).transform("mean").var() / z.var())
    return dict(ols=float((x @ yy) / (x @ x)), tsls=float((z @ yy) / (z @ x)), first_stage_F=F["week"], first_stage_F_store=F["store"],
                sd_log_price=float(x.std()), cost_common_to_week=common, n_weeks=int(len(np.unique(week))))


def derivs(expr: str, p: np.ndarray):
    """f', f'' at the prices p, by central differences on the fitted formula."""
    f = parametrize(expr, 1)
    h = 1e-3 * p
    val = lambda q: f(np.asarray(q, dtype=float)[:, None])  # noqa: E731
    f1 = (val(p + h) - val(p - h)) / (2 * h)
    f2 = (val(p + h) - 2 * val(p) + val(p - h)) / h**2
    return f1, f2


def shape(expr: str, prices: np.ndarray) -> dict:
    """Elasticity p f'(p) at quantiles of the price, and the pass-through 1 / (1 - f''/f'^2) a single-product monopolist
    with constant marginal cost would have at that price (1 for semi-log demand, e/(e - 1) for constant elasticity e)."""
    q = np.quantile(prices, QUANTILES)
    f1, f2 = derivs(expr, q)
    den = 1.0 - f2 / f1**2
    pt = np.where((f1 < 0) & (den > 0), 1.0 / np.where(den > 0, den, 1.0), np.nan)
    return dict(prices=[float(v) for v in q], elasticity=[float(v) for v in q * f1], pass_through=[float(v) for v in pt])


def run(brand: int, spec: str, seed: int = 0) -> dict:
    from symiv.search import pareto_front, plain_regressor

    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = load(brand, spec)
    X, y, n = s["X"], s["y"], len(s["y"])
    crit = criterion(s["log_cost"], s["D"], s["week"])
    out = dict(brand=brand, spec=spec, n=n, n_dropped=s["n_dropped"], K=crit.K, n_stores=int(len(np.unique(s["store"]))),
               linear=linear_iv(np.log(X[:, 0]), y, s["log_cost"], s["D"], s["store"], s["week"]))

    plain = plain_regressor(**SEARCH)
    plain.fit(X, y)
    curve = fit_sieve_iv(X, y, crit)
    rng = np.random.default_rng(seed)
    idx = rng.choice(n, size=min(DISTILL_POINTS, n), replace=False)
    dist = plain_regressor(**SEARCH)
    dist.fit(X[idx], curve(X[idx]))
    sets = dict(plain=[str(e) for e in pareto_front(plain)[0]], distill=[str(e) for e in pareto_front(dist)[0]],
                library=[str(e) for e in library_path_candidates(X, y, crit)], templates=list(TEMPLATES.values()))
    out["plain_pick"] = str(plain.sympy())

    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    canon: dict[str, dict] = {}
    for name, exprs in sets.items():
        for e in exprs:
            c = canon.setdefault(str(sp.sympify(e)), dict(sets=[]))
            if name not in c["sets"]:
                c["sets"].append(name)
    for expr, c in canon.items():
        cand = score(expr, X, y, crit, n_starts=4, seed=seed, weight=W, structure=selection.STRUCTURE)
        c.update(expr=expr, p=cand.n_constants, nodes=n_nodes(expr), score=float(cand.mmsc), J=float(cand.fit.J),
                 fitted=str(cand.fitted_expr))
    cands = [c for c in canon.values() if np.isfinite(c["score"])]
    best = min(cands, key=lambda c: (c["score"], c["p"], c["nodes"]))
    out.update(n_candidates=len(cands), selected=best["fitted"], selected_form=best["expr"], selected_sets=best["sets"],
               selected_p=best["p"], selected_J=best["J"], shape=shape(best["fitted"], X[:, 0]),
               sieve_J=int(curve.J), runner_up=[dict(expr=c["fitted"], score=c["score"] - best["score"], sets=c["sets"])
                                                for c in sorted(cands, key=lambda c: c["score"])[1:4]])

    rep = identification_report(best["fitted"], [c["expr"] for c in cands], X, y, crit, seed=seed)
    in_set = [ch for ch in rep.candidates if ch.in_set]
    out["diagnostic"] = dict(verdict=rep.verdict, S_selected=float(rep.S_selected), critical=float(rep.critical),
                             n_in_set=len(in_set), n_checked=len(rep.candidates), max_distance=float(rep.max_distance),
                             reasons=rep.reasons[:4], farthest=max(in_set, key=lambda ch: ch.distance).expr if in_set else None)

    # The two textbook forms, tested on their own: is a + b log p, or a + b p, rejected by the S test?
    out["benchmarks"] = {}
    for name, expr in BENCHMARKS.items():
        form = parametrize(expr, 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=seed, weight=W)
        S, th = s_statistic(form, X, y, crit, fit.theta, seed=seed)
        fitted = str(form.expr(fit.theta))
        out["benchmarks"][name] = dict(S=float(S), p_value=float(chi2.sf(S, crit.K)), rejected=bool(S > rep.critical), J=float(fit.J),
                                       fitted=fitted, shape=shape(fitted, X[:, 0]))
    out["seconds"] = time.time() - t0
    return out


def independence(brands: list[int], specs: list[str], seed: int = 0) -> None:
    """The same S tests with the store-weeks treated as independent: the two textbook forms and the selected form of each
    saved run, refitted and tested with an unclustered weight. -> independence.jsonl"""
    import dataclasses

    warnings.filterwarnings("ignore")
    saved = {(r["brand"], r["spec"]): r for r in read()}
    with INDEPENDENCE.open("w") as out:
        for spec in specs:
            for brand in brands:
                if (brand, spec) not in saved:
                    continue
                d = load(brand, spec)
                X, y = d["X"], d["y"]
                crit = dataclasses.replace(criterion(d["log_cost"], d["D"], d["week"]), cluster_sum=None)
                W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
                row = dict(brand=brand, spec=spec, K=crit.K, critical=float(chi2.ppf(0.95, crit.K)), S={})
                for name, expr in {**BENCHMARKS, "selected": saved[(brand, spec)]["selected_form"]}.items():
                    form = parametrize(expr, 1)
                    fit = fit_gmm(form, X, y, crit, n_starts=4, seed=seed, weight=W)
                    row["S"][name] = float(s_statistic(form, X, y, crit, fit.theta, seed=seed)[0])
                out.write(json.dumps(row) + "\n")
                print(f"brand {brand:2d} {spec:5s} " + "  ".join(f"{k} {v:.1f}" for k, v in row["S"].items()) + f"  (critical {row['critical']:.1f})", flush=True)
    print("independence done", flush=True)


def read() -> list[dict]:
    return [json.loads(line) for line in RUNS.read_text().splitlines()] if RUNS.exists() else []


def run_all(brands: list[int], specs: list[str]) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    done = {(r["brand"], r["spec"]) for r in read()}
    todo = [(b, s) for s in specs for b in brands if (b, s) not in done]
    print(f"{len(todo)} runs to do ({len(done)} done)", flush=True)
    for i, (b, s) in enumerate(todo, 1):
        r = run(b, s)
        with RUNS.open("a") as f:
            f.write(json.dumps(r, default=float) + "\n")
        print(f"[{i}/{len(todo)}] brand {b:2d} {s:5s} {r['diagnostic']['verdict']:17s} {r['seconds']:5.0f}s  {r['selected'][:70]}", flush=True)
    print("runs done", flush=True)


def fmt(v, d=2) -> str:
    return "–" if v is None or not np.isfinite(v) else f"{v:.{d}f}"


def report() -> None:
    rows = read()
    indep = [json.loads(line) for line in INDEPENDENCE.read_text().splitlines()] if INDEPENDENCE.exists() else []
    L: list[str] = []
    w = L.append
    w("# Phase 10: the shape of demand for refrigerated orange juice\n")
    w(f"Generated by `experiments/phase10_oj.py` from {len(rows)} runs. Dominick's Finer Foods, 83 stores, weekly; one product at a "
      "time. Outcome: log units sold, demeaned within store. Regressor: the product's price in cents per ounce. Instruments: the "
      "constant and a cubic-spline basis of log wholesale cost (price × (1 − margin)), residualized on the store dummies and on the "
      "controls of the specification. Candidates: plain PySR, PySR distilled from the sieve-2SLS curve, the library path and the "
      "templates; selection by pilot-weight J, BIC and the structure term. Only the shape of f is identified (the level is absorbed "
      "by the store effects). Elasticities are p f′(p) at the 10th, 50th and 90th percentiles of the product's price. The weights "
      f"and the S tests are clustered by week, with K = {K_INSTRUMENTS} instruments.\n")
    for spec in SPECS:
        rs = sorted((r for r in rows if r["spec"] == spec), key=lambda r: r["brand"])
        if not rs:
            continue
        w(f"## Controls: {SPEC_LABEL[spec]}\n")
        w("| Product | n | K | First-stage F (log-log; clustered by week, and by store) | Elasticity, log-log: OLS / 2SLS | Selected formula | Source | "
          "Elasticity at p10 / p50 / p90 | Verdict | Not rejected / checked; farthest (sd) | Constant elasticity: S test p | Semi-log: S test p |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rs:
            d, b = r["diagnostic"], r["benchmarks"]
            w(f"| {BRANDS[r['brand']]} | {r['n']} | {r['K']} | {r['linear']['first_stage_F']:.0f}, {r['linear']['first_stage_F_store']:.0f} | {r['linear']['ols']:.2f} / {r['linear']['tsls']:.2f} | "
              f"`{sp.sympify(r['selected']).evalf(3)}` | {', '.join(r['selected_sets'])} | "
              f"{' / '.join(fmt(v) for v in r['shape']['elasticity'])} | {d['verdict']} | {d['n_in_set']} / {d['n_checked']}; {fmt(d['max_distance'])} | "
              f"{b['constant elasticity']['p_value']:.3f} | {b['semi-log']['p_value']:.3f} |")
        w("")
        v = [r["diagnostic"]["verdict"] for r in rs]
        w(f"- Verdicts: {', '.join(f'{v.count(k)} {k}' for k in ('identified', 'weakly identified', 'rejected') if v.count(k))}.")
        for name in BENCHMARKS:
            rej = [BRANDS[r["brand"]] for r in rs if r["benchmarks"][name]["rejected"]]
            w(f"- The {name} form is rejected at 5% by its own S test for {len(rej)} of {len(rs)} products"
              + (f": {', '.join(rej)}." if rej else "."))
        up = sum(abs(r["shape"]["elasticity"][2]) > abs(r["shape"]["elasticity"][0]) for r in rs)
        w(f"- The selected formula's elasticity is larger in absolute value at the 90th percentile of the price than at the 10th for {up} of {len(rs)} products.")
        common = [r["linear"]["cost_common_to_week"] for r in rs]
        w(f"- Share of the variance of the residualized log cost that is common to all stores in a week: {min(common):.2f} to {max(common):.2f} "
          f"across products ({rs[0]['linear']['n_weeks']} weeks).")
        ind = [x for x in indep if x["spec"] == spec]
        if ind:
            crit_i = ind[0]["critical"]
            for name in (*BENCHMARKS, "selected"):
                S = [x["S"][name] for x in ind]
                label = "selected form" if name == "selected" else f"{name} form"
                w(f"- With the store-weeks treated as independent, the {label} is rejected for {sum(v > crit_i for v in S)} of {len(S)} products "
                  f"(S from {min(S):.0f} to {max(S):.0f}, median {float(np.median(S)):.0f}, against {crit_i:.1f}).")
        w("")
        w("Implied pass-through of a single-product monopolist with constant marginal cost, 1 / (1 − f″/f′²), at the 10th, 50th and "
          "90th percentiles of the price (– where f is not decreasing, the second-order condition fails, or the elasticity is one, so that the monopoly price is not defined):\n")
        w("| Product | Selected formula | Constant elasticity (fitted) | Semi-log |")
        w("|---|---|---|---|")
        for r in rs:
            w(f"| {BRANDS[r['brand']]} | {' / '.join(fmt(x if x is not None and x < 1e3 else None) for x in r['shape']['pass_through'])} | "
              f"{fmt(r['benchmarks']['constant elasticity']['shape']['pass_through'][1])} | 1.00 |")
        w("")
        w("Selected formulas in full, with the plain search's own pick and the runners-up (score above the selected formula's):\n")
        for r in rs:
            w(f"- **{BRANDS[r['brand']]}**: `{r['selected']}` (J = {r['selected_J']:.1f}, {r['selected_p']} constants; {r['n_candidates']} candidates). "
              f"Plain PySR's pick: `{r['plain_pick']}`. Runners-up: "
              + "; ".join(f"`{sp.sympify(c['expr']).evalf(3)}` (+{c['score']:.1f})" for c in r["runner_up"]) + ".")
            if r["diagnostic"]["reasons"]:
                w(f"  - Report: {'; '.join(x[:150] for x in r['diagnostic']['reasons'][:2])}")
        w("")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} runs)")


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "independence", "report"])
    parser.add_argument("--brands", nargs="+", type=int, default=list(BRANDS))
    parser.add_argument("--specs", nargs="+", default=list(SPECS), choices=SPECS)
    args = parser.parse_args()
    if args.part == "independence":
        independence(args.brands, args.specs)
        return
    if args.part == "run":
        run_all(args.brands, args.specs)
    else:
        report()


if __name__ == "__main__":
    main()
