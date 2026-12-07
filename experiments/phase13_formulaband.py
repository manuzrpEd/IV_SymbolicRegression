"""Phase 13: a band for the structural function from the formula confidence set, on the one-regressor runs of Phase 12.

The set of functions that the data do not reject among the candidates,

    G = { f_s(.; theta) : s a candidate, theta in Theta_s, AR_s(theta) <= chi2_{K, 0.95} },

contains the law with limiting probability at least 0.95 whenever a candidate has the true form, with no
identification condition (Proposition on the formula confidence set, part (a)). Its pointwise envelope over x,
[min_G f(x), max_G f(x)], is therefore a band for the function, relative to the candidates. This script computes it
for the method's candidates (squared-error front plus templates) on the grid of the sieve band of
`phase13_band.py` (100 points between the 5th and 95th percentiles of x) and records whether it contains the law.

The set of constants {theta : AR_s(theta) <= c} of each candidate is explored by sampling, not solved exactly:
normal proposals around the S-minimizing constants at several scales of the Wald standard errors, then two rounds of
proposals around the accepted points that are extreme on the grid. The computed band is thus an inner approximation
of the envelope: its coverage can only understate that of the exact band and its width can only understate its width.
The AR statistic is the guarded one of the report (sample envelope, winsorized weight), as in
`symiv.identification.identification_report`.

    python experiments/phase13_formulaband.py --workers 2      # about two hours; resumable
    python experiments/phase13_formulaband.py --report         # writes experiments/phase13/formulaband.md
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ARMS_FILE, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import ar_statistic, s_statistic, wald_se  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "formulaband.jsonl"
REPORT = OUT_DIR / "formulaband.md"
ARM = "c"
LEVEL = 0.95
BOUND = 10.0
GRID_POINTS, GRID_Q = 100, (0.05, 0.95)
SCALES, DRAWS_PER_SCALE = (0.5, 1.5, 3.0, 5.0), 300
REFINE_ROUNDS, REFINE_POINTS, REFINE_DRAWS, REFINE_SCALE = 2, 30, 15, 0.5
IDS = ("grid", "design", "law", "n", "seed")


def explore(form, X, y, crit, theta_s, c, restrict, G, rng) -> tuple[np.ndarray, np.ndarray, int]:
    """Lower and upper envelope on the grid G of f(.; theta) over sampled theta with AR(theta) <= c; number accepted."""
    p = len(theta_s)
    vals0 = form(G, theta_s)
    lo, hi = vals0.copy(), vals0.copy()
    if p == 0:
        return lo, hi, 1
    se = wald_se(form, X, y, crit, theta_s)
    step = np.array([float(se[j]) if np.isfinite(se[j]) and se[j] > 0 else 0.05 * max(1.0, abs(theta_s[j])) for j in range(p)])
    accepted = [np.asarray(theta_s, dtype=float)]
    values = [vals0]

    def propose(center, scale, k):
        for _ in range(k):
            th = np.clip(center + scale * step * rng.standard_normal(p), -BOUND, BOUND)
            if ar_statistic(form, X, y, crit, th, **restrict) <= c:
                v = form(G, th)
                if np.all(np.isfinite(v)):
                    accepted.append(th)
                    values.append(v)

    for sc in SCALES:
        propose(accepted[0], sc, DRAWS_PER_SCALE)
    for _ in range(REFINE_ROUNDS):
        V = np.array(values)
        extreme = set(np.argmin(V, axis=0).tolist()) | set(np.argmax(V, axis=0).tolist())
        for i in list(extreme)[:REFINE_POINTS]:
            propose(accepted[i], REFINE_SCALE, REFINE_DRAWS)
    V = np.array(values)
    return V.min(axis=0), V.max(axis=0), len(accepted)


def work(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    X, y = s.X, s.y
    crit = default_criterion(s)
    c = float(chi2.ppf(LEVEL, crit.K))
    rng = np.random.default_rng([20261207, zlib.crc32(f"{r['grid']}|{r['design']}|{r['law']}".encode()), int(r["seed"])])
    x = np.linspace(*np.quantile(X[:, 0], GRID_Q), GRID_POINTS)
    G = x.reshape(-1, 1)
    f0 = s.law(G)
    sd_f0 = float(s.f0.std())
    envelope = 3.0 * float(np.max(np.abs(y)))
    floor = 1e-8 * float(np.std(y))
    cap_n = max(5.0, float(np.sqrt(2 * np.log(len(y)))))
    lo = np.full(GRID_POINTS, np.inf)
    hi = np.full(GRID_POINTS, -np.inf)
    n_in, n_true_in, n_acc = 0, 0, 0
    pool = [cd for cd in r["candidates"] if ARM_SETS[ARM] & set(cd["sets"])]
    for cd in pool:
        try:
            form = parametrize(cd["expr"], 1)
            fit = fit_gmm(form, X, y, crit, bound=BOUND, n_starts=2, seed=r["seed"])
            res = y - form(X, fit.theta)
            if not np.all(np.isfinite(res)):
                continue
            a = np.abs(res)
            cap = max(cap_n * max(1.4826 * float(np.median(a)), floor), float(np.quantile(a, 0.995)))
            restrict = dict(envelope=envelope, cap=cap)
            S, th = s_statistic(form, X, y, crit, fit.theta, BOUND, n_starts=2, seed=r["seed"], **restrict)
            if not S <= c:
                continue
            l, h, k = explore(form, X, y, crit, th, c, restrict, G, rng)
            if not (np.all(np.isfinite(l)) and np.all(np.isfinite(h))):
                continue
            lo, hi = np.minimum(lo, l), np.maximum(hi, h)
            n_in += 1
            n_true_in += bool(cd["recovered"])
            n_acc += k
        except Exception:
            continue
    out = {k: r[k] for k in IDS}
    a = r["arms"][ARM]
    out.update(n_candidates=len(pool), n_in_set=n_in, true_form_in_set=bool(n_true_in), accepted=n_acc, empty=bool(n_in == 0),
               coverage=bool(a["coverage"]), recovered=bool(a["recovered"]), rel_error=a["rel_error"],
               verdict=r["diagnostic"]["verdict"], secs=time.time() - t0)
    if n_in:
        inside = (f0 >= lo) & (f0 <= hi)
        half = (hi - lo) / 2
        out.update(f0_in_band=bool(inside.all()), f0_share=float(inside.mean()),
                   half_mean_sdf0=float(half.mean() / sd_f0), half_max_sdf0=float(half.max() / sd_f0),
                   miss_max_sdf0=float(np.max(np.maximum(lo - f0, f0 - hi).clip(min=0)) / sd_f0))
    return out


def _safe(r: dict) -> dict:
    try:
        return work(r)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and ARM in r["arms"] and r["diagnostic"]["arm"] == ARM]
    return list({key(r): r for r in rows}.values())


def run(workers: int, limit: int | None) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in rows_in() if key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 20 == 0 or i == len(todo) or "error" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s  about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  formulaband done", flush=True)


def report() -> None:
    allrows = read(OUT)
    rows = list({key(r): r for r in allrows if "error" not in r}.values())
    out: list[str] = []
    w = out.append
    w("# Phase 13: a band for the function from the formula confidence set\n")
    w(f"{len(rows)} one-regressor runs of Phase 12 ({sum('error' in r for r in allrows)} errors), method's candidates. "
      "Written by `experiments/phase13_formulaband.py --report`.\n")
    w(f"Band: pointwise envelope over the candidates and the constants that the guarded AR test does not reject at {LEVEL}, on {GRID_POINTS} points "
      f"between the {int(100 * GRID_Q[0])}th and {int(100 * GRID_Q[1])}th percentiles of x. The constants are explored by sampling "
      f"({len(SCALES) * DRAWS_PER_SCALE} proposals around the S-minimizer and {REFINE_ROUNDS} rounds around the extreme accepted points), so the band is an inner "
      "approximation: coverage and width are lower bounds for those of the exact envelope. Half-widths are in standard deviations of the law over the sample.\n")

    def med(xs):
        xs = sorted(xs)
        return f"{xs[len(xs) // 2]:.3f}" if xs else "–"

    def cnt(xs):
        xs = [bool(v) for v in xs]
        return f"{sum(xs)}/{len(xs)} ({100 * sum(xs) / len(xs):.0f}%)" if xs else "–"

    groups = [("All runs", rows),
              ("A candidate has the true form", [r for r in rows if r["coverage"]]),
              ("No candidate has the true form", [r for r in rows if not r["coverage"]]),
              ("Textbook laws, strong instruments", [r for r in rows if r["grid"] == "fresh" and r["design"] != "D5"]),
              ("Textbook laws, weak instrument", [r for r in rows if r["grid"] == "fresh" and r["design"] == "D5"]),
              ("Held-out laws", [r for r in rows if r["grid"] == "held"]),
              ("Random laws", [r for r in rows if r["grid"] == "random"]),
              ("Reported concordant", [r for r in rows if r["verdict"] == "identified"]),
              ("Reported discordant", [r for r in rows if r["verdict"] == "weakly identified"]),
              ("Reported rejected", [r for r in rows if r["verdict"] == "rejected"])]
    w("| Runs | N | Set empty | Band contains the law on the whole grid (of all runs) | of runs with a non-empty set | Mean share of grid points covered | "
      "Median mean half-width | Median largest half-width | Median number of forms in the set |")
    w("|---|---|---|---|---|---|---|---|---|")
    for name, rs in groups:
        ne = [r for r in rs if not r["empty"]]
        if not rs:
            continue
        w(f"| {name} | {len(rs)} | {sum(r['empty'] for r in rs)} | {cnt([(not r['empty']) and r['f0_in_band'] for r in rs])} | {cnt(r['f0_in_band'] for r in ne)} | "
          f"{(sum(r['f0_share'] for r in ne) / len(ne)) if ne else float('nan'):.2f} | {med([r['half_mean_sdf0'] for r in ne])} | "
          f"{med([r['half_max_sdf0'] for r in ne])} | {med([r['n_in_set'] for r in ne]).split('.')[0]} |")
    w("")
    w("The sieve bands of `phase13_band.py` on the same groups of runs (coverage of the law on the whole grid; median mean half-width), "
      "and the joint event that a candidate has the true form and the formula band misses the law:\n")
    sieve = {v: {key(r): r for r in read(OUT_DIR / f) if "error" not in r} for v, f in (("cv", "band.jsonl"), ("J+2", "band_Jplus2.jsonl"))}
    w("| Runs | N | Formula band | Sieve band, cross-validated J | Sieve band, J + 2 |")
    w("|---|---|---|---|---|")
    for name, rs in groups:
        if not rs:
            continue
        cells = []
        for v in ("cv", "J+2"):
            ss = [sieve[v][key(r)] for r in rs if key(r) in sieve[v]]
            cells.append(f"{cnt(s['f0_in_uniform'] for s in ss)}; {med([s['half_mean_sdf0'] for s in ss])}")
        fb = [r for r in rs if not r["empty"]]
        w(f"| {name} | {len(rs)} | {cnt([(not r['empty']) and r['f0_in_band'] for r in rs])}; {med([r['half_mean_sdf0'] for r in fb])} | {cells[0]} | {cells[1]} |")
    w("")
    joint = sum(r["coverage"] and not ((not r["empty"]) and r["f0_in_band"]) for r in rows)
    w(f"A candidate has the true form and the formula band does not contain the law on the whole grid: {joint} of {len(rows)} runs "
      f"({100 * joint / len(rows):.1f}%).\n")
    ne = [r for r in rows if not r["empty"]]
    miss = [r for r in ne if not r["f0_in_band"]]
    w(f"Where the band misses the law, the largest miss on the grid has a median of {med([r['miss_max_sdf0'] for r in miss])} standard deviations. "
      f"Median seconds per run {med([r['secs'] for r in rows])}.\n")
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    report() if a.report else run(a.workers, a.limit)
