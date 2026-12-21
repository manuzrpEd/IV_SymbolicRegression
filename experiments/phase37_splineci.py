"""Phase 37, DEVELOPMENT (post hoc): intervals for the control-function spline with less smoothing, on the 971 samples.

    python experiments/phase37_splineci.py --workers 3     # resumable -> phase37/cfdev/splineci.jsonl

Why. The pairs bootstrap of `phase37_cfdev.py`, with the tuning (J, q) held at the one cross-validation chose, gives intervals
for the spline's elasticities that cover the truth in far fewer than 95% of the samples where the condition holds: the
interval is centred at a biased estimate, and cross-validation often stops at the top of its grid (J = 8). The usual remedy
is to undersmooth for inference. Here, per sample, the same bootstrap (199 resamples of the rows, the instruments, the
first-stage residuals, the bases and the fit recomputed in each) with the number of spline columns per regressor raised by one
and by two steps of the grid {1, 4, 6, 8, 10, 12}, q held: "u1" (1 -> 4, 4 -> 6, 6 -> 8, 8 -> 10) and "u2" (1 -> 6, 4 -> 8,
6 -> 10, 8 -> 12). For each: the 95% percentile intervals of the 2d elasticities at the points of `phase36_inference`
(median point, then the average over the interior), their hits of the truth, and the errors of the undersmoothed spline itself
as an estimate (`multi_errors`). The tuning chosen by cross-validation is that of the cfdev record.

Computed after the results of Phase 37 were known: it decides what a later evaluation uses, it is not evidence.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37_cfdev as DEV  # noqa: E402  (first: through phase37 and phase26 it sets the thread variables)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import numpy as np  # noqa: E402

from symiv.baselines import multi as B  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

P37, P26, I = DEV.P37, DEV.P26, DEV.I
OUT = DEV.OUT / "splineci.jsonl"
GRID = (1, 4, 6, 8, 10, 12)
VARIANTS = {"u1": 1, "u2": 2}


def raised(J: int, steps: int) -> int:
    return GRID[min(GRID.index(J) + steps, len(GRID) - 1)]


def task(u: dict, J: int, q: int) -> dict:
    out = {k: u[k] for k in DEV.KEYS}
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        d = u["d"]
        law, meta = P26.get_law(d, u["law"])
        s, fresh = P37.draw(u)
        X, y, Z = B.as_2d(s.X), np.asarray(s.y, dtype=float), B.as_2d(s.Z)
        n = len(y)
        pts = I.make_points(law, meta["kind"], s.X)
        truth = I.functionals(law, pts)[0]
        out.update(tuning=[J, q], truth=DEV.num(truth), med_defined=bool(pts["med_defined"]))
        for name, steps in VARIANTS.items():
            Ju = raised(J, steps)
            with np.errstate(all="ignore"):
                fit = DEV.cf_fixed(X, y, Z, Ju, q)
                est, low = I.functionals(fit, pts)
                errs = {k: v for k, v in P26.clean(multi_errors(fit, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in P37.METRICS}
                rng = np.random.default_rng(derived_seed("phase37_splineci", name, u["index"], u["law"], u["cell"], u["d"], u["n"]))
                draws = np.full((DEV.SPLINE_REPS, 2 * d), np.nan)
                for r in range(DEV.SPLINE_REPS):
                    idx = rng.integers(0, n, n)
                    try:
                        gb = DEV.cf_fixed(X[idx], y[idx], Z[idx], Ju, q)
                        v, _ = I.functionals(gb, pts)
                        if not (meta["kind"] == "level" and I.nonpositive(gb, pts)) and np.all(np.isfinite(v)):
                            draws[r] = v
                    except Exception:
                        pass
            good = np.all(np.isfinite(draws), axis=1)
            if good.mean() >= DEV.MIN_DEFINED:
                lo, hi = np.quantile(draws[good], 0.025, axis=0), np.quantile(draws[good], 0.975, axis=0)
            else:
                lo = hi = np.full(2 * d, np.nan)
            out[name] = dict(J=Ju, est=DEV.num(est), lo=DEV.num(lo), hi=DEV.num(hi), defined=int(good.sum()), low=bool(low), errors=errs)
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def main(workers: int, limit: int | None) -> int:
    warnings.filterwarnings("ignore")
    tuning = {DEV.key(r): r["tuning"] for r in DEV.read(DEV.REC) if "error" not in r}
    done = {DEV.key(r) for r in DEV.read(OUT) if "error" not in r}
    todo = [u for u in P37.units(False) if P37.key(u) in tuning and P37.key(u) not in done][:limit]
    total, n_done, n_fail, t0, pending, crashed = len(todo), 0, 0, time.time(), {}, False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do ({len(done)} done), {workers} workers", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                J, q = tuning[P37.key(u)]
                pending[pool.submit(task, u, J, q)] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with open(OUT, "a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                label = f"d={u['d']} {u['law']} {u['cell']} index={u['index']}"
                if "error" in r:
                    n_fail += 1
                    print(f"{label} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                el = time.time() - t0
                print(f"[{n_done}/{total}] {label} {r['secs']:.0f}s  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    sys.exit(main(a.workers, a.limit))
