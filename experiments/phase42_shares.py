"""Phase 42, the application on the seven other budget shares: a correction of an error of the code, written before any
result of Phase 42 was read.

`experiments/phase42.py` (the specification, unchanged) stopped on the seven shares that are not the outcome of the Monte
Carlo: `app_task` takes its evaluation points from `cal(share).pts`, and `Cal.__init__` reads the calibrated truths of
the share in `phase42/calibration.json`, which holds those of food at home only (KeyError, 28 December 2026; the error
records are kept in `phase42/app.jsonl`). The application uses nothing of the calibration but the points.

This file runs the same `app_task` of `phase42.py` with the points of a share computed by the same lines as
`Cal.__init__` (the same quantiles, the same seeded interior points) and nothing of the calibration. Nothing else differs:
the units, the seeds, the number of resamples (399), the records (`phase42/app.jsonl`) and the runner are those of
`phase42.py`. `--check` compares these points with `phase42.cal("food_home").pts`, which the specification computes.

    python experiments/phase42_shares.py --check
    python experiments/phase42_shares.py --trial clothing:3000 --fast     (a test of the code on a random subsample)
    python experiments/phase42_shares.py --workers 3                       (the seven units; skips those on disk)
"""

from __future__ import annotations

import argparse
import sys
import types

import numpy as np

import phase42 as P


def points(share: str) -> dict:
    """The evaluation points of `phase42.Cal.__init__`, by the same lines."""
    X, _, _, _ = P.enigh(share)
    med = np.median(X, axis=0)
    q0, q1 = np.quantile(X[:, 0], [0.25, 0.5, 0.75]), np.quantile(X[:, 1], P.SIZE_Q)
    lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
    inner = np.flatnonzero(np.all((X >= lo) & (X <= hi), axis=1))
    inn = X[np.sort(np.random.default_rng(P.seed(share, "interior")).choice(inner, P.N_INN, replace=False))]
    return dict(med=med, q0=q0, q1=q1, inn=inn)


def app_task(u: dict, settings: dict) -> dict:
    if u["data"] == "enigh" and u["unit"] != P.SHARE and u["unit"] not in P._CAL:
        P._CAL[u["unit"]] = types.SimpleNamespace(pts=points(u["unit"]))
    return P.app_task(u, settings)


def check() -> bool:
    a, b = points(P.SHARE), P.cal(P.SHARE).pts
    return all(np.array_equal(a[k], b[k]) for k in ("med", "q0", "q1", "inn"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--trial", default="", help="SHARE:ROWS, a random subsample (records in phase42/trial)")
    ap.add_argument("--fast", action="store_true", help="trial only: searches of 2 iterations, 19 resamples")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    if a.check:
        ok = check()
        print(f"the points of {P.SHARE} computed here equal those of phase42.cal: {ok}")
        sys.exit(0 if ok else 1)
    P.TASK["app"] = app_task
    if a.trial:
        if a.fast:
            P.SET.update(niterations=2, reps=19)
        share, rows = a.trial.split(":")
        sys.exit(P.run([dict(kind="app", data="enigh", unit=share, rows=int(rows), trial=True)], a.workers, True))
    if not P.SPECIFIED:
        raise SystemExit("SPECIFIED is False: nothing of the design is run.")
    sys.exit(P.run([u for u in P.app_units() if u["data"] == "enigh" and u["unit"] != P.SHARE], a.workers, False))
