"""Phase 13: checks of the conditions of the theory on the one-regressor runs of Phase 12, and law-level variation.

The theory of the paper assumes things that the implementation does not enforce. This script measures, on the 688
runs, how far the runs are from them. Nothing here was specified before the evaluation.

--part conditions (about 2.5 minutes with 2 workers; no search):
  1. The pilot weight. Omega_hat = A' diag(r^2) A / n with r the residuals of the sieve pilot: its eigenvalues,
     condition number and numerical rank (Proposition on the pilot-weight statistic needs them bounded and bounded
     away from zero).
  2. Admissibility of the selected formula. Whether it has a pole or leaves the sample envelope 3 max|y| BETWEEN
     sample points (5,000 points, log-spaced over the range of the sample), which the check of finite residuals at
     the sample points cannot see; and whether it explodes beyond the sample (|f| above 1,000 max|y| at twice or ten
     times the largest x).
  3. Optimization. For the true form, the criterion J reached from the standard starts (the best candidate of the
     method that has the true form) against J reached when the fit is started at the true constants (an oracle start,
     a diagnostic and not a feasible estimator), with the same weight.
--part unguarded (about one hour with 2 workers; no search):
  4. The report with the S statistic unguarded: no envelope on the constants and no winsorization inside the weight
     (`identification_report` with envelope_factor = cap_factor = 1e9), next to the guarded report of Phase 12.
The headline rates by law, and their range when one law is left out, are computed by --report (seconds).
--report writes experiments/phase13/conditions.md from whatever parts exist.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ARMS_FILE, key, read  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.selection import score  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
COND, UNG, REPORT = OUT_DIR / "conditions.jsonl", OUT_DIR / "unguarded.jsonl", OUT_DIR / "conditions.md"
ARM = "c"
IDS = ("grid", "design", "law", "n", "seed")
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def conditions(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    X, y = s.X, s.y
    crit = default_criterion(s)
    res = y - fit_sieve_iv(X, y, crit, seed=0)(X)
    Om = (crit.A * res[:, None] ** 2).T @ crit.A / len(y)
    ev = np.linalg.eigvalsh((Om + Om.T) / 2)
    out = {k: r[k] for k in IDS}
    out.update(K=int(crit.K), eig_min=float(ev[0]), eig_max=float(ev[-1]), cond=float(ev[-1] / max(ev[0], 1e-300)),
               rank=int(np.linalg.matrix_rank(Om)), sigma2=float(np.mean(res**2)))
    sel = r["arms"][ARM]
    f = parametrize(sel["expr"], 1)
    x = X[:, 0]
    G = np.exp(np.linspace(np.log(x.min()), np.log(x.max()), 5000))[:, None]
    env = 3.0 * float(np.max(np.abs(y)))
    v = f(G)
    far = [f(np.array([[m * x.max()]]))[0] for m in (2.0, 10.0)]
    out.update(pole_between=bool(not np.all(np.isfinite(v))), envelope_between=bool(np.all(np.isfinite(v)) and np.max(np.abs(v)) > env),
               explodes=bool(any((not np.isfinite(a)) or abs(a) > 1000 * float(np.max(np.abs(y))) for a in far)),
               verdict=r["diagnostic"]["verdict"], rel_error=sel["rel_error"])
    true_c = [c for c in r["candidates"] if ARM_SETS[ARM] & set(c["sets"]) and c["recovered"]]
    if true_c:
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        oracle = score(str(s.law.expr), X, y, crit, n_starts=1, seed=r["seed"], weight=W, structure=selection.STRUCTURE)
        out.update(J_standard=float(min(c["J"] for c in true_c)), J_oracle=float(oracle.fit.J))
    return out


def unguarded(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    crit = default_criterion(s)
    pool = [c for c in r["candidates"] if ARM_SETS[ARM] & set(c["sets"])]
    sel = r["arms"][ARM]
    rep = identification_report(sel["expr"], [c["expr"] for c in pool], s.X, s.y, crit, seed=r["seed"], envelope_factor=1e9, cap_factor=1e9)
    ok = {c["expr"]: c["recovered"] for c in pool}
    in_set = [ch for ch in rep.candidates if ch.in_set]
    out = {k: r[k] for k in IDS}
    out.update(verdict=rep.verdict, verdict_guarded=r["diagnostic"]["verdict"], S_selected=rep.S_selected, S_guarded=r["diagnostic"]["S_selected"],
               critical=rep.critical, n_in_set=len(in_set), n_in_set_guarded=r["diagnostic"]["n_in_set"],
               truth_in_set=bool((sel["recovered"] and rep.S_selected <= rep.critical) or any(ok.get(ch.expr, False) for ch in in_set)),
               truth_in_set_guarded=bool(r["diagnostic"]["truth_in_set"]), coverage=bool(sel["coverage"]), recovered=bool(sel["recovered"]),
               rel_error=sel["rel_error"], secs=time.time() - t0)
    return out


def _safe(fn, r):
    try:
        return fn(r)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and r["diagnostic"]["arm"] == ARM]
    return list({key(r): r for r in rows}.values())


def run(fn, path: Path, workers: int, limit: int | None) -> None:
    done = {key(r) for r in read(path) if "error" not in r}
    todo = [r for r in rows_in() if key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {fn.__name__}: {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, path.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, fn, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 50 == 0 or i == len(todo) or "error" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s  about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {fn.__name__} done", flush=True)


def pct(k, n):
    return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"


def bylaw(w) -> None:
    rows = rows_in()
    w("## 5. The headline rates by law, and with one law left out\n")
    w("Runs are clustered in laws (20 laws with one regressor: 4 textbook, 4 held out, 12 random). The four headline rates of the evaluation, "
      "for each law, and the range of each rate over the 20 subsets that leave one law out.\n")

    def rates(rs):
        conc = [r for r in rs if r["diagnostic"]["verdict"] == "identified"]
        closer = sum(r["arms"][ARM]["rel_error"] < r["sieve"]["rel_error"] for r in rs)
        return (closer, len(rs), sum(r["arms"][ARM]["rel_error"] <= 0.1 for r in conc), sum(r["arms"][ARM]["rel_error"] <= 0.2 for r in conc), len(conc),
                sum(r["arms"][ARM]["recovered"] for r in rs))

    w("| Law | Runs | Closer than the sieve | Concordant | of which within 0.1 | within 0.2 | Form recovered |")
    w("|---|---|---|---|---|---|---|")
    laws = sorted({(r["grid"], r["law"]) for r in rows}, key=lambda t: ("fresh", "held", "random").index(t[0]) * 100 + sorted({x["law"] for x in rows}).index(t[1]))
    for g, law in laws:
        rs = [r for r in rows if r["law"] == law]
        c, n, w1, w2, nc, rec = rates(rs)
        w(f"| {law} ({g}) | {n} | {pct(c, n)} | {nc} | {pct(w1, nc)} | {pct(w2, nc)} | {pct(rec, n)} |")
    c, n, w1, w2, nc, rec = rates(rows)
    w(f"| All | {n} | {pct(c, n)} | {nc} | {pct(w1, nc)} | {pct(w2, nc)} | {pct(rec, n)} |")
    w("")
    loo = []
    for g, law in laws:
        c, n, w1, w2, nc, rec = rates([r for r in rows if r["law"] != law])
        loo.append((100 * c / n, 100 * w1 / nc, 100 * w2 / nc, 100 * rec / n))
    L = np.array(loo)
    names = ("closer than the sieve", "concordant runs within 0.1", "concordant runs within 0.2", "form recovered")
    w("Leaving one law out: " + "; ".join(f"{nm} {L[:, j].min():.0f}–{L[:, j].max():.0f}%" for j, nm in enumerate(names)) + ".\n")
    per = []
    for g, law in laws:
        c, n, w1, w2, nc, rec = rates([r for r in rows if r["law"] == law])
        per.append((c / n, w2 / nc if nc else np.nan))
    P = np.array(per)
    w(f"Law-level view: the method is closer than the sieve in more than half of the runs of {int(np.sum(P[:, 0] > 0.5))} of the {len(per)} laws; "
      f"among the {int(np.sum(~np.isnan(P[:, 1])))} laws with a concordant run, the share of concordant runs within 0.2 has a minimum of "
      f"{100 * np.nanmin(P[:, 1]):.0f}% and a median of {100 * np.nanmedian(P[:, 1]):.0f}%.\n")


def report() -> None:
    out: list[str] = []
    w = out.append
    w("# Phase 13: conditions of the theory on the evaluation runs\n")
    w("One-regressor runs of Phase 12, method's candidates. Written by `experiments/phase13_conditions.py --report`. Not in the specification of the evaluation.\n")
    cs = list({key(r): r for r in read(COND) if "error" not in r}.values())
    if cs:
        q = lambda xs, p: float(np.quantile(xs, p))  # noqa: E731
        cond = [r["cond"] for r in cs]
        w(f"## 1. The pilot weight ({len(cs)} runs)\n")
        w(f"Condition number of Omega_hat (largest over smallest eigenvalue): median {q(cond, 0.5):.1f}, 90th percentile {q(cond, 0.9):.1f}, "
          f"99th {q(cond, 0.99):.1f}, maximum {max(cond):.1f}. Full numerical rank in {pct(sum(r['rank'] == r['K'] for r in cs), len(cs))} of runs. "
          f"Smallest eigenvalue over the pilot's residual variance: median {q([r['eig_min'] / r['sigma2'] for r in cs], 0.5):.2g}, "
          f"minimum {min(r['eig_min'] / r['sigma2'] for r in cs):.2g}; largest: median {q([r['eig_max'] / r['sigma2'] for r in cs], 0.5):.2g}, "
          f"maximum {max(r['eig_max'] / r['sigma2'] for r in cs):.2g}.\n")
        for name, rs in (("strong instruments", [r for r in cs if r["design"] != "D5"]), ("weak instrument", [r for r in cs if r["design"] == "D5"])):
            if rs:
                w(f"- {name}: median condition number {q([r['cond'] for r in rs], 0.5):.1f}, maximum {max(r['cond'] for r in rs):.1f}.")
        w("")
        w("## 2. Admissibility of the selected formula between and beyond the sample points\n")
        w("| Runs | N | Pole between sample points | Leaves the envelope 3 max|y| between sample points | Explodes at 2 or 10 times the largest x |")
        w("|---|---|---|---|---|")
        for name, rs in (("All", cs), ("Reported concordant", [r for r in cs if r["verdict"] == "identified"])):
            w(f"| {name} | {len(rs)} | {pct(sum(r['pole_between'] for r in rs), len(rs))} | {pct(sum(r['envelope_between'] for r in rs), len(rs))} | "
              f"{pct(sum(r['explodes'] for r in rs), len(rs))} |")
        w("")
        bad = [r for r in cs if r["verdict"] == "identified" and (r["pole_between"] or r["envelope_between"])]
        if bad:
            w(f"Of the concordant runs with a pole or an excursion between sample points, {pct(sum(r['rel_error'] <= 0.2 for r in bad), len(bad))} are within 0.2 sd of the law over the sample.\n")
        os_ = [r for r in cs if "J_oracle" in r]
        gap = np.array([r["J_standard"] - r["J_oracle"] for r in os_])
        w(f"## 3. Optimization of the true form ({len(os_)} runs in which a candidate has the true form)\n")
        w(f"J from the standard starts minus J from a start at the true constants: within 0.01 in {pct(int(np.sum(np.abs(gap) <= 0.01)), len(gap))}; "
          f"above 0.01 (the standard starts stop above the oracle) in {pct(int(np.sum(gap > 0.01)), len(gap))}, above 1 in {pct(int(np.sum(gap > 1)), len(gap))}, "
          f"largest {gap.max():.2f}; below -0.01 (the oracle start stops above) in {pct(int(np.sum(gap < -0.01)), len(gap))}, lowest {gap.min():.2f}. "
          "A candidate of the true form can have more constants than the law (a tree that nests it), so a negative gap is not an error.\n")
    us = list({key(r): r for r in read(UNG) if "error" not in r}.values())
    if us:
        w(f"## 4. The report with the unguarded S statistic ({len(us)} runs)\n")
        w("| Guarded \\ Unguarded | concordant | discordant | rejected | Total |")
        w("|---|---|---|---|---|")
        for a in LABEL:
            rs = [r for r in us if r["verdict_guarded"] == a]
            w(f"| {LABEL[a]} | " + " | ".join(str(sum(r["verdict"] == b for r in rs)) for b in LABEL) + f" | {len(rs)} |")
        w("")
        w("| Report | Concordant | of which within 0.1 sd | within 0.2 sd | True form outside the set, of runs with one |")
        w("|---|---|---|---|---|")
        cov = [r for r in us if r["coverage"]]
        for name, kv, kt in (("Guarded (the method)", "verdict_guarded", "truth_in_set_guarded"), ("Unguarded", "verdict", "truth_in_set")):
            rs = [r for r in us if r[kv] == "identified"]
            w(f"| {name} | {len(rs)} | {pct(sum(r['rel_error'] <= 0.1 for r in rs), len(rs))} | {pct(sum(r['rel_error'] <= 0.2 for r in rs), len(rs))} | "
              f"{pct(sum(not r[kt] for r in cov), len(cov))} |")
        w("")
        w(f"Median number of other candidates in the confidence set: guarded {np.median([r['n_in_set_guarded'] for r in us]):.0f}, "
          f"unguarded {np.median([r['n_in_set'] for r in us]):.0f}.\n")
    bylaw(w)
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["conditions", "unguarded"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    if a.report:
        report()
    elif a.part == "conditions":
        run(conditions, COND, a.workers, a.limit)
    elif a.part == "unguarded":
        run(unguarded, UNG, a.workers, a.limit)
    else:
        ap.error("give --part or --report")
