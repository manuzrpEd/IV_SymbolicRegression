"""Phase 11: the orange-juice application run again with every search saved (README §12.10).

    python experiments/phase11_oj.py --part run       # resumable; -> experiments/phase11/oj.jsonl (22 runs)
    python experiments/phase11_oj.py --part report    # -> experiments/phase11/oj.md

The runs of `phase10_oj.py` kept the selection, three runners-up and plain PySR's pick, not the Pareto fronts, so the
check of the BIC term in `phase11_checks.py` (the logarithm of the number of weeks in place of that of the number of
store-weeks) could only be made on a restricted pool and gave a lower bound. Here the 22 runs (11 products, the
"promo" and "cross" controls) are made again as `phase10_oj.run` makes them, with the same data, instruments, search
settings and seed, and everything is saved: the fronts of the two searches, the library path, the templates, and
every distinct candidate with its constants refitted, its J, and its score under both penalties. The searches are
not seeded, so the fronts are new and a run may select another formula than the run of Phase 10; the report counts
that too.

For each run: the selection with ln n (the method) and with ln(weeks); the identification report of each; the S
tests of the two textbook forms and of the selection against the chi-square critical value with K and with K - p
degrees of freedom.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).parent))
import phase10_oj as OJ  # noqa: E402
from phase4 import DISTILL_POINTS, SEARCH  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm, pilot_weight  # noqa: E402
from symiv.identification import identification_report, s_statistic  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase11"
RUNS = OUT_DIR / "oj.jsonl"
REPORT = OUT_DIR / "oj.md"
SPECS = ("promo", "cross")


def form_of(expr: str) -> str:
    try:
        return str(parametrize(expr, 1).form)
    except Exception:
        return str(expr)


def diagnostic(expr: str, all_exprs: list[str], X, y, crit, seed: int) -> dict:
    rep = identification_report(expr, all_exprs, X, y, crit, seed=seed)
    in_set = [ch for ch in rep.candidates if ch.in_set]
    return dict(verdict=rep.verdict, S_selected=float(rep.S_selected), critical=float(rep.critical), n_in_set=len(in_set),
                n_checked=len(rep.candidates), max_distance=float(rep.max_distance))


def run(brand: int, spec: str, seed: int = 0) -> dict:
    from symiv.search import pareto_front, plain_regressor

    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = OJ.load(brand, spec)
    X, y, n = s["X"], s["y"], len(s["y"])
    G = int(len(np.unique(s["week"])))
    crit = OJ.criterion(s["log_cost"], s["D"], s["week"])
    out = dict(brand=brand, spec=spec, n=n, weeks=G, K=crit.K)

    plain = plain_regressor(**SEARCH)
    plain.fit(X, y)
    curve = fit_sieve_iv(X, y, crit)
    rng = np.random.default_rng(seed)
    idx = rng.choice(n, size=min(DISTILL_POINTS, n), replace=False)
    dist = plain_regressor(**SEARCH)
    dist.fit(X[idx], curve(X[idx]))
    sets = dict(plain=[str(e) for e in pareto_front(plain)[0]], distill=[str(e) for e in pareto_front(dist)[0]],
                library=[str(e) for e in library_path_candidates(X, y, crit)], templates=list(TEMPLATES.values()))
    out.update(fronts=sets, plain_pick=str(plain.sympy()), seconds_search=time.time() - t0)

    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    canon: dict[str, dict] = {}
    for name, exprs in sets.items():
        for e in exprs:
            c = canon.setdefault(str(sp.sympify(e)), dict(sets=[]))
            if name not in c["sets"]:
                c["sets"].append(name)
    for expr, c in canon.items():
        cand = score(expr, X, y, crit, n_starts=4, seed=seed, weight=W, structure=selection.STRUCTURE)
        c.update(expr=expr, p=cand.n_constants, nodes=n_nodes(expr), J=float(cand.fit.J), df=float(cand.fit.df),
                 score_n=float(cand.mmsc), fitted=str(cand.fitted_expr), form=form_of(expr),
                 score_weeks=float(cand.fit.J - cand.fit.df * np.log(G) + cand.structure) if np.isfinite(cand.fit.J) else float("inf"))
    cands = [c for c in canon.values() if np.isfinite(c["score_n"])]
    out["candidates"] = cands
    all_exprs = [c["expr"] for c in cands]
    for rule in ("score_n", "score_weeks"):
        best = min(cands, key=lambda c: (c[rule], c["p"], c["nodes"]))
        gaps = sorted(c[rule] for c in cands)
        out[rule] = dict(expr=best["expr"], fitted=best["fitted"], form=best["form"], sets=best["sets"], p=best["p"], J=best["J"],
                         gap=float(gaps[1] - gaps[0]) if len(gaps) > 1 else None, shape=OJ.shape(best["fitted"], X[:, 0]))
    out["changed"] = out["score_n"]["form"] != out["score_weeks"]["form"]
    out["score_n"]["diagnostic"] = diagnostic(out["score_n"]["fitted"], all_exprs, X, y, crit, seed)
    out["score_weeks"]["diagnostic"] = (diagnostic(out["score_weeks"]["fitted"], all_exprs, X, y, crit, seed) if out["changed"]
                                        else out["score_n"]["diagnostic"])

    out["benchmarks"] = {}
    for name, expr in OJ.BENCHMARKS.items():
        form = parametrize(expr, 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=seed, weight=W)
        S, _ = s_statistic(form, X, y, crit, fit.theta, seed=seed)
        out["benchmarks"][name] = dict(S=float(S), p=form.n_constants, J=float(fit.J), fitted=str(form.expr(fit.theta)))
    out["seconds"] = time.time() - t0
    return out


def read(path: Path = RUNS) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


def run_all(brands: list[int], specs: list[str]) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    done = {(r["brand"], r["spec"]) for r in read()}
    todo = [(b, s) for s in specs for b in brands if (b, s) not in done]
    print(f"{len(todo)} runs to do ({len(done)} done)", flush=True)
    for i, (b, s) in enumerate(todo, 1):
        r = run(b, s)
        with RUNS.open("a") as f:
            f.write(json.dumps(r, default=float) + "\n")
        print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{i}/{len(todo)}] brand {b:2d} {s:5s} {r['score_n']['diagnostic']['verdict']:17s} "
              f"changed={r['changed']} {r['seconds']:5.0f}s  {r['score_n']['fitted'][:60]}", flush=True)
    print("runs done", flush=True)


def short(expr: str) -> str:
    return f"`{sp.sympify(expr).evalf(3)}`"


def report() -> None:
    rows = sorted(read(), key=lambda r: (SPECS.index(r["spec"]), r["brand"]))
    old = {(r["brand"], r["spec"]): r for r in OJ.read()}
    L: list[str] = []
    w = L.append
    w("# Phase 11: the orange-juice application run again with every search saved\n")
    w(f"Generated by `experiments/phase11_oj.py` from {len(rows)} runs (11 products × the controls \"promo\" and \"cross\"), made as "
      "`phase10_oj.run` makes them, with the fronts of both searches and every scored candidate saved. The searches are not "
      "seeded, so the fronts differ from those of the runs of Phase 10 (`phase10/runs.jsonl`). K = 6 instruments, weights and "
      "tests clustered by week.\n")

    crit_K = lambda r: float(chi2.ppf(0.95, r["K"]))  # noqa: E731
    crit_Kp = lambda r, p: float(chi2.ppf(0.95, r["K"] - p))  # noqa: E731

    w("## 1. This run against the run of Phase 10 (both with ln n)\n")
    same_form = [r for r in rows if form_of(old[(r["brand"], r["spec"])]["selected_form"]) == r["score_n"]["form"]]
    same_verdict = [r for r in rows if old[(r["brand"], r["spec"])]["diagnostic"]["verdict"] == r["score_n"]["diagnostic"]["verdict"]]
    w(f"- Same selected form in {len(same_form)} of {len(rows)} runs; same verdict in {len(same_verdict)} of {len(rows)}.")
    for label, get in (("this run", lambda r: r["score_n"]["diagnostic"]["verdict"]),
                       ("Phase 10", lambda r: old[(r["brand"], r["spec"])]["diagnostic"]["verdict"])):
        v = [get(r) for r in rows]
        w(f"- Verdicts, {label}: " + ", ".join(f"{v.count(k)} {k}" for k in ("identified", "weakly identified", "rejected") if v.count(k)) + ".")
    w("")
    w("| Product | Controls | Candidates | Selected, Phase 10 | Selected, this run | Sources | J | Gap to the runner-up | Verdict: Phase 10 → this run |")
    w("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        o = old[(r["brand"], r["spec"])]
        a = r["score_n"]
        w(f"| {OJ.BRANDS[r['brand']]} | {r['spec']} | {len(r['candidates'])} | {short(o['selected'])} | {short(a['fitted'])} | {'+'.join(a['sets'])} | "
          f"{a['J']:.1f} | {a['gap']:.1f} | {o['diagnostic']['verdict']} → {a['diagnostic']['verdict']} |")
    w("")

    w("## 2. The BIC term with the logarithm of the number of weeks\n")
    ch = [r for r in rows if r["changed"]]
    vch = [r for r in rows if r["score_n"]["diagnostic"]["verdict"] != r["score_weeks"]["diagnostic"]["verdict"]]
    w(f"ln n is {min(np.log(r['n']) for r in rows):.2f} to {max(np.log(r['n']) for r in rows):.2f} and ln(weeks) "
      f"{min(np.log(r['weeks']) for r in rows):.2f} to {max(np.log(r['weeks']) for r in rows):.2f}. With every candidate of the run "
      f"rescored, the selection changes in **{len(ch)} of {len(rows)}** runs and the verdict in {len(vch)}.\n")
    if ch:
        w("| Product | Controls | With ln n (p, J) | With ln(weeks) (p, J) | Sources | Verdict: ln n → ln(weeks) |")
        w("|---|---|---|---|---|---|")
        for r in ch:
            a, b = r["score_n"], r["score_weeks"]
            w(f"| {OJ.BRANDS[r['brand']]} | {r['spec']} | {short(a['fitted'])} ({a['p']}, {a['J']:.1f}) | {short(b['fitted'])} ({b['p']}, {b['J']:.1f}) | "
              f"{'+'.join(b['sets'])} | {a['diagnostic']['verdict']} → {b['diagnostic']['verdict']} |")
        w("")
        semilog = form_of(OJ.BENCHMARKS["semi-log"])
        loglog = form_of(OJ.BENCHMARKS["constant elasticity"])
        w(f"- Of the {len(ch)} changed selections, {sum(r['score_weeks']['form'] == semilog for r in ch)} are the semi-log line and "
          f"{sum(r['score_weeks']['form'] == loglog for r in ch)} the constant-elasticity form; "
          f"{sum(r['score_weeks']['p'] > r['score_n']['p'] for r in ch)} have more constants than the selection with ln n.\n")

    w("## 3. The S tests with K and with K − p degrees of freedom\n")
    w("| Form | Rejected, χ²(K) | Rejected, χ²(K − p) | Tests |")
    w("|---|---|---|---|")
    tot = [0, 0, 0]
    for name in OJ.BENCHMARKS:
        a = sum(r["benchmarks"][name]["S"] > crit_K(r) for r in rows)
        b = sum(r["benchmarks"][name]["S"] > crit_Kp(r, r["benchmarks"][name]["p"]) for r in rows)
        w(f"| {name} | {a} | {b} | {len(rows)} |")
        tot = [tot[0] + a, tot[1] + b, tot[2] + len(rows)]
    a = sum(r["score_n"]["diagnostic"]["S_selected"] > crit_K(r) for r in rows)
    b = sum(r["score_n"]["diagnostic"]["S_selected"] > crit_Kp(r, r["score_n"]["p"]) for r in rows)
    w(f"| selected formula | {a} | {b} | {len(rows)} |")
    w(f"| all | {tot[0] + a} | {tot[1] + b} | {tot[2] + len(rows)} |")
    w("")

    w("## 4. Shape\n")
    up = sum(abs(r["score_n"]["shape"]["elasticity"][2]) > abs(r["score_n"]["shape"]["elasticity"][0]) for r in rows)
    w(f"- The selected formula's elasticity is larger in absolute value at the 90th percentile of the price than at the 10th in {up} of {len(rows)} runs.")
    src = {}
    for r in rows:
        for s_ in r["score_n"]["sets"]:
            src[s_] = src.get(s_, 0) + 1
    w("- Sources of the selected formula (a formula proposed by several sources counts for each): " + ", ".join(f"{k} {v}" for k, v in sorted(src.items())) + ".")
    secs = [r["seconds"] for r in rows]
    w(f"- Seconds per run: median {np.median(secs):.0f}, total {sum(secs) / 60:.0f} minutes.")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "report"])
    parser.add_argument("--brands", nargs="+", type=int, default=list(OJ.BRANDS))
    parser.add_argument("--specs", nargs="+", default=list(SPECS), choices=SPECS)
    args = parser.parse_args()
    if args.part == "run":
        run_all(args.brands, args.specs)
    else:
        report()


if __name__ == "__main__":
    main()
