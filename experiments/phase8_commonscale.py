"""Phase 8: the common-scale statistic of Theorem 2 against the two-step statistic the experiments used.

    python experiments/phase8_commonscale.py --workers 8   # -> phase8/commonscale.jsonl (resumable)
    python experiments/phase8_commonscale.py --report      # -> phase8/summary.md

No new searches: the saved Phase 4 fronts are rescored. Per run the data are re-simulated (seeded, as in the
search), the candidate sets are built as in phase4_analysis.py, every candidate is refitted once by
symiv.gmm.fit_gmm with the default instruments, and the same candidates are ranked under five statistics:

  ts   two-step: Hansen's J with the heteroskedasticity-robust weight of the candidate's own first-step
       residuals (THEORY.md Proposition 1.2). The statistic of Phases 2-3, and of Phases 4-7 as first run.
  cso  common scale, oracle: n Q_s / sigma_u^2 with the true error variance. Q_s is the first-step criterion
       (2SLS weight), so this is Theorem 2's Setting (F): one fixed normalization for every candidate.
  css  common scale, feasible: n Q_s / sigma_hat^2 with sigma_hat^2 the residual mean square of the sieve-2SLS
       curve, an estimate that does not depend on any candidate (Corollary 2.5).
  own  own scale: n Q_s / s_s^2 with s_s^2 the candidate's residual mean square at its refitted constants: a
       candidate-specific scalar (Sargan's statistic), between the two.
  prw  pilot robust weight: n min_theta g(theta)' Omega_p^{-1} g(theta), with Omega_p the heteroskedasticity-robust
       matrix of the sieve-2SLS curve's residuals. One weight for every candidate, so it is a single GMM criterion
       (Theorem 1 as stated) and keeps the robustness of the two-step weight without the candidate's own misfit.
       The statistic Phases 4-7 now select with (symiv.gmm.pilot_weight); the report compares this column with
       phase4/analysis.jsonl.
       Minimized by bounded least squares from the two-step constants and from the formula's own constants.

Each statistic is combined with the BIC penalty per constant ("bic") and with BIC plus the structure term
0.5 * nodes * ln(m) ("s05"). Ties go to fewer constants, then fewer nodes. Runs with n > 10000 are skipped (cost).
The reported error of a pick is that of the formula with its two-step constants under ts, cso, css and own (fit_gmm
keeps only those), and with the constants that minimize the pilot-weighted criterion under prw.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # one BLAS thread per worker process

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from phase4 import OUT_DIR as PHASE4_DIR  # noqa: E402
from phase4 import default_criterion, key  # noqa: E402
from phase4_analysis import N_SYMBOLS, nodes  # noqa: E402

from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv._lsq import robust_least_squares  # noqa: E402
from symiv.gmm import efficient_weight_sqrt, fit_gmm  # noqa: E402
from symiv.metrics import relative_error  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase8"
MAX_N = 10000
STATS = ("ts", "cso", "css", "own", "prw")
BOUND = 10.0
PENS = ("bic", "s05")
ID = ("grid", "design", "law", "n", "seed", "setting", "params", "ops")
STAT_LABEL = {"ts": "Two-step, robust weight per candidate", "cso": "Common scale, true error variance",
              "css": "Common scale, sieve-2SLS residual variance", "own": "Own scale, candidate's residual variance",
              "prw": "Pilot robust weight, one for all candidates (the paper's statistic)"}


def analyze(rec: dict) -> dict:
    warnings.filterwarnings("ignore")
    s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
    X, y, law, n, d = s.X, s.y, s.law, s.n, s.X.shape[1]
    crit = default_criterion(s)

    # Candidate sets, as in phase4_analysis.analyze.
    sets = {g: list(fr["exprs"]) for g, fr in rec["fronts"].items()}
    if d == 1:
        sets["library"] = library_path_candidates(X, y, crit)
    sets["pooled"] = [e for name in list(sets) for e in sets[name]]
    canon, cands = {}, []
    for name, exprs in sets.items():
        ids = []
        for e in exprs:
            c = str(sp.sympify(e))
            if c not in canon:
                canon[c] = len(cands)
                cands.append(dict(expr=c))
            ids.append(canon[c])
        sets[name] = sorted(set(ids))

    sigma_u2 = float(np.var(s.hidden["u"]))
    curve = fit_sieve_iv(X, y, crit)
    pilot_resid = y - curve(X)
    sigma_sieve2 = float(np.mean(pilot_resid ** 2))
    W_pilot = efficient_weight_sqrt(crit, pilot_resid)  # Omega_p^{-1/2}, the same for every candidate
    kappa_s, ln_n = np.log(N_SYMBOLS[rec["ops"]] + d), np.log(n)

    def pilot_fit(form, fit) -> tuple[float, np.ndarray]:
        """J under the pilot weight, minimized over the constants, and the minimizer."""
        def moments(theta):
            r = y - form(X, theta)
            return W_pilot @ crit.moments(r) if np.all(np.isfinite(r)) else np.full(W_pilot.shape[0], 1e6)

        at_fit = moments(fit.theta)
        best_j, best_theta = float(at_fit @ at_fit), fit.theta
        if form.n_constants == 0:
            return best_j, best_theta
        eps = 1e-9 * BOUND
        for start in (fit.theta, np.asarray(form.values, dtype=float)):
            res = robust_least_squares(moments, np.clip(start, -BOUND + eps, BOUND - eps), bounds=(-BOUND, BOUND))
            if res is not None and 2 * res.cost < best_j:
                best_j, best_theta = float(2 * res.cost), res.x
        return best_j, best_theta

    def statistics(form, fit) -> tuple[dict, np.ndarray]:
        """The fit statistics of one refitted candidate (inf where the refit failed), and the pilot-weight constants."""
        if not np.isfinite(fit.J):
            return dict.fromkeys(STATS, np.inf), fit.theta
        r = y - form(X, fit.theta)
        s2 = float(np.mean(r ** 2)) if np.all(np.isfinite(r)) else np.nan
        nq = n * fit.Q  # = ||A'r||^2 at the first-step constants: n times the 2SLS-weight criterion
        prw, theta_p = pilot_fit(form, fit)
        return dict(ts=fit.J, cso=nq / sigma_u2, css=nq / sigma_sieve2, own=nq / s2 if s2 > 0 else np.inf, prw=prw), theta_p

    for c in cands:
        form = parametrize(c["expr"], d)
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=rec["seed"])
        rr = form_recovered(c["expr"], law, X)
        stat, theta_p = statistics(form, fit)
        c.update(p=form.n_constants, nodes=nodes(sp.sympify(c["expr"])), recovered=bool(rr.recovered),
                 wrong=bool(rr.rel_error > 1e-3), stat=stat, fitted=str(form.expr(fit.theta)), fitted_prw=str(form.expr(theta_p)))

    def score(c, stat, pen):
        v = c["stat"][stat] + c["p"] * ln_n
        return v + 0.5 * c["nodes"] * kappa_s if pen == "s05" else v

    true_form = law.parametric
    true_fit = fit_gmm(true_form, X, y, crit, theta0=np.array(law.values))
    true = dict(p=true_form.n_constants, stat=statistics(true_form, true_fit)[0])

    out = {k: rec[k] for k in ID}
    out.update(K=crit.K, sigma_u2=sigma_u2, sigma_sieve2=sigma_sieve2, coverage={}, select={}, beaters={})
    errors = {}
    for name, ids in sets.items():
        if not ids:
            continue
        pool = [cands[i] for i in ids]
        out["coverage"][name] = any(c["recovered"] for c in pool)
        out["select"][name], out["beaters"][name] = {}, {}
        for stat in STATS:
            # Wrong candidates (cannot represent f0) that outscore the law's own form under BIC with this statistic.
            out["beaters"][name][stat] = int(sum(c["wrong"] and score(c, stat, "bic") < true["stat"][stat] + true["p"] * ln_n
                                                 for c in pool))
            for pen in PENS:
                best = min(pool, key=lambda c: (score(c, stat, pen), c["p"], c["nodes"]))
                fitted = best["fitted_prw" if stat == "prw" else "fitted"]
                if fitted not in errors:
                    errors[fitted] = relative_error(sp.sympify(fitted), law, X)
                out["select"][name][f"{stat}_{pen}"] = dict(expr=best["expr"], fitted=fitted, recovered=best["recovered"],
                                                            p=best["p"], nodes=best["nodes"], rel_error=errors[fitted])
    return out


def _safe(rec):
    try:
        return analyze(rec)
    except Exception:
        return {k: rec[k] for k in ID} | {"error": traceback.format_exc()}


# ------------------------------------------------------------------ report


def mcnemar(b: int, c: int) -> float:
    """Exact two-sided McNemar p-value for b wins against c losses."""
    from scipy.stats import binomtest

    return float(binomtest(b, b + c, 0.5).pvalue) if b + c else 1.0


def report() -> None:
    rows = [r for r in map(json.loads, (OUT_DIR / "commonscale.jsonl").read_text().splitlines()) if "error" not in r]
    old = {key(r): r for r in map(json.loads, (PHASE4_DIR / "analysis.jsonl").read_text().splitlines()) if "error" not in r}
    L = ["# Phase 8: common-scale statistic against the two-step statistic", "",
         f"{len(rows)} saved Phase 4 runs with n ≤ {MAX_N}, rescored; no new searches. Statistics: "
         + "; ".join(f"`{k}` = {v}" for k, v in STAT_LABEL.items()) + ". `bic` is the BIC penalty per constant, `s05` adds the "
         "structure term (w = 0.5).", ""]

    # 1. Phase 4's own analysis uses the pilot robust weight (symiv.selection.WEIGHT); its picks are compared with the
    # prw column here (same statistic, computed separately) and with the two-step column.
    same = diff = same_ts = 0
    for r in rows:
        o = old.get(key(r))
        if o is None:
            continue
        for name, sel in r["select"].items():
            for pen, rule in (("bic", "bic"), ("s05", "bic_s05")):
                if name in o["select"] and rule in o["select"][name]:
                    agree = sel[f"prw_{pen}"]["recovered"] == o["select"][name][rule]["recovered"]
                    same, diff = same + agree, diff + (not agree)
                    same_ts += sel[f"ts_{pen}"]["recovered"] == o["select"][name][rule]["recovered"]
    L += ["## 1. Check against Phase 4", "",
          f"`phase4/analysis.jsonl` selects with the pilot robust weight. Its recovery agrees with the `prw` column here, "
          f"computed separately from the same fronts, in {same} of {same + diff} (run, candidate set, rule) comparisons, and "
          f"with the two-step column in {same_ts}. (When Phase 4 was analysed with the two-step statistic, the `ts` column "
          "reproduced it in all 9992 comparisons.) The two computations of the pilot statistic differ only in where the "
          "second-step minimization starts.", ""]

    def table(title, subset, name="pooled"):
        sub = [r for r in subset if name in r["select"]]
        out = [f"### {title} ({len(sub)} runs, {name} candidates)", "",
               "| Statistic | BIC | BIC + structure | Recovery given coverage (BIC + structure) | Wrong formulas that outscore the truth, per run | Median error of the pick (BIC + structure) |",
               "|---|---|---|---|---|---|"]
        cov = [r for r in sub if r["coverage"][name]]
        for stat in STATS:
            rec = {pen: np.mean([r["select"][name][f"{stat}_{pen}"]["recovered"] for r in sub]) for pen in PENS}
            given = np.mean([r["select"][name][f"{stat}_s05"]["recovered"] for r in cov]) if cov else np.nan
            beat = np.mean([r["beaters"][name][stat] for r in sub])
            err = np.median([r["select"][name][f"{stat}_s05"]["rel_error"] for r in sub])
            out.append(f"| {STAT_LABEL[stat]} | {rec['bic']:.0%} | {rec['s05']:.0%} | {given:.0%} | {beat:.2f} | {err:.3f} |")
        for stat in STATS[1:]:
            for pen in PENS:
                b = sum(r["select"][name][f"{stat}_{pen}"]["recovered"] and not r["select"][name][f"ts_{pen}"]["recovered"] for r in sub)
                c = sum(r["select"][name][f"ts_{pen}"]["recovered"] and not r["select"][name][f"{stat}_{pen}"]["recovered"] for r in sub)
                out.append(f"\n`{stat}_{pen}` against `ts_{pen}`: {b} runs won, {c} lost (exact McNemar p = {mcnemar(b, c):.3g}).")
        return out + [""]

    balanced = [r for r in rows if r["seed"] < 12 and r["n"] <= 5000]
    L += ["## 2. Pooled recovery", ""]
    L += table("Balanced grid: 12 seeds per cell, n ≤ 5000", balanced)
    L += table("Strong instruments (D1-D4), all seeds, breadth grid", [r for r in rows if r["grid"] == "breadth" and r["design"] != "D5"])
    L += table("Weak instrument (D5), all seeds", [r for r in rows if r["grid"] == "breadth" and r["design"] == "D5"])
    L += table("n-scaling cells (D1 strong setting), all seeds", [r for r in rows if r["grid"] == "nscale"])
    L += ["## 3. By candidate set (balanced grid, BIC + structure)", "", "| Statistic | " + " | ".join(("plain", "onestep", "distill", "library", "pooled")) + " |",
          "|---|---|---|---|---|---|"]
    for stat in STATS:
        cells = []
        for name in ("plain", "onestep", "distill", "library", "pooled"):
            sub = [r for r in balanced if name in r["select"]]
            cells.append(f"{np.mean([r['select'][name][f'{stat}_s05']['recovered'] for r in sub]):.0%} ({len(sub)})" if sub else "–")
        L.append(f"| {STAT_LABEL[stat]} | " + " | ".join(cells) + " |")

    L += ["", "## 4. By cell (breadth grid, pooled, BIC + structure): recovery under each statistic", "",
          "| Design | Law | Runs | " + " | ".join(STATS) + " |", "|---|---|---|" + "---|" * len(STATS)]
    cells = defaultdict(list)
    for r in rows:
        if r["grid"] == "breadth" and "pooled" in r["select"]:
            cells[(r["design"], r["law"])].append(r)
    for (design, law), sub in sorted(cells.items()):
        L.append(f"| {design} | {law} | {len(sub)} | " + " | ".join(
            f"{np.mean([r['select']['pooled'][f'{stat}_s05']['recovered'] for r in sub]):.0%}" for stat in STATS) + " |")

    L += ["", "## 5. n-scaling cells (pooled, BIC and BIC + structure): recovery under each statistic", "",
          "| Law | n | Runs | " + " | ".join(f"{stat}: bic / s05" for stat in STATS) + " |", "|---|---|---|" + "---|" * len(STATS)]
    cells = defaultdict(list)
    for r in rows:
        if r["grid"] == "nscale" and "pooled" in r["select"]:
            cells[(r["law"], r["n"])].append(r)
    for (law, n), sub in sorted(cells.items()):
        L.append(f"| {law} | {n} | {len(sub)} | " + " | ".join(
            " / ".join(f"{np.mean([r['select']['pooled'][f'{stat}_{pen}']['recovered'] for r in sub]):.0%}" for pen in PENS)
            for stat in STATS) + " |")

    ratio = np.array([r["sigma_sieve2"] / r["sigma_u2"] for r in rows])
    L += ["", "## 6. The feasible scale", "",
          f"Sieve-2SLS residual variance over the true error variance: median {np.median(ratio):.2f}, "
          f"5%–95% range {np.quantile(ratio, 0.05):.2f}–{np.quantile(ratio, 0.95):.2f}.", ""]
    (OUT_DIR / "summary.md").write_text("\n".join(L), encoding="utf-8")
    print(f"wrote {OUT_DIR / 'summary.md'} ({len(rows)} runs)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--limit", type=int, default=None, help="only the first LIMIT runs (smoke test)")
    args = parser.parse_args()
    OUT_DIR.mkdir(exist_ok=True)
    if args.report:
        report()
        return
    out_file = OUT_DIR / "commonscale.jsonl"
    runs = [json.loads(line) for f in sorted(PHASE4_DIR.glob("runs-*.jsonl")) for line in f.read_text().splitlines() if line.strip()]
    done = set()
    if out_file.exists():
        done = {key(r) for r in map(json.loads, out_file.read_text().splitlines()) if "error" not in r}
    todo = [r for r in runs if key(r) not in done and not r["errors"] and r["n"] <= MAX_N][: args.limit]
    print(f"phase 8: {len(todo)} runs to do ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(args.workers) as pool, out_file.open("a") as f:
        futures = [pool.submit(_safe, r) for r in todo]
        for i, fut in enumerate(as_completed(futures), 1):
            res = fut.result()
            f.write(json.dumps(res) + "\n")
            f.flush()
            if i % 25 == 0 or "error" in res:
                print(f"[{i}/{len(todo)}] {res['grid']} {res['design']} {res['law']} n={res['n']} seed={res['seed']}"
                      + (" ERROR " + res["error"].strip().splitlines()[-1] if "error" in res else ""), flush=True)


if __name__ == "__main__":
    main()
