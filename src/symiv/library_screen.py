"""A cheaper pre-screen of the compositional library for three regressors.

`symiv.library_compose.prescreen` ranks the 1,715 forms of the library for d = 3 in two stages: a short least-squares
fit of every form (one start, STAGE_NFEV = 20 function evaluations, STAGE_POINTS = 300 rows), then the full fit
(two starts and a start at the short fit's constants, up to 1,000 rows) of the best STAGE_KEEP = 250. Measured on a
laptop with other jobs running, that is about 180 seconds per target at n = 1,000 (stage 1 about 95, stage 2 about
85): with three searches, the refits and the report, a sample of d = 3 then costs about ten worker-minutes.

`prescreen_staged` is the same computation with the three stage constants as arguments (with the defaults of
`library_compose` it returns what `library_compose.prescreen` returns; tests/test_library_screen.py). The rule
`FAST` is the pre-screen used by the evaluation of Phase 26 for d = 3:

    stage 1   every form, one start, 12 function evaluations, 150 rows (a random subset)
    stage 2   the best 100 forms of stage 1 by n log(RSS / n) + p log n, full fit as in `library_compose`

For d <= 2 (245 forms or fewer) there is no stage 1 and the rule changes nothing. Whether the rule keeps a form that
reproduces the target is tested in tests/test_library_screen.py on the listed laws of d = 3 (Cobb-Douglas, CES,
Leontief in logs, saturation times powers) with noise added to the target.
"""

from __future__ import annotations

import numpy as np

from symiv import library_compose as LIB
from symiv.expressions import ParametricForm

FAST = dict(stage_points=150, stage_nfev=12, stage_keep=100)


def prescreen_staged(d: int, X: np.ndarray, target: np.ndarray, top: int = 40, starts: int = 2, seed: int = 0, max_points: int = 1000,
                     stage_from: int = LIB.STAGE_FROM, stage_keep: int = LIB.STAGE_KEEP, stage_points: int = LIB.STAGE_POINTS,
                     stage_nfev: int = LIB.STAGE_NFEV) -> list[dict]:
    """`symiv.library_compose.prescreen` with the stage constants as arguments (module docstring)."""
    X, target = np.asarray(X, dtype=float), np.asarray(target, dtype=float)
    ok = np.isfinite(target)
    X, target = X[ok], target[ok]
    if len(target) > max_points:
        idx = np.random.default_rng(seed).choice(len(target), size=max_points, replace=False)
        X, target = X[idx], target[idx]
    n = len(target)
    floor = 1e-12 * float(np.sum((target - target.mean()) ** 2)) + 1e-300
    lib = LIB.parametric_forms(d)
    names, warm = list(lib), {}
    if len(lib) > stage_from:
        sub = np.random.default_rng(seed + 1).choice(n, size=min(n, stage_points), replace=False)
        m = len(sub)
        short = []
        for name, f in lib.items():
            theta, rss = LIB.fit_least_squares(f, X[sub], target[sub], 1, seed, max_nfev=stage_nfev)
            if np.isfinite(rss):
                short.append((m * np.log(max(rss, floor) / m) + f.n_constants * np.log(m), name))
                warm[name] = theta
        names = [name for _, name in sorted(short)[:stage_keep]]
    rows = []
    for name in names:
        f = lib[name]
        theta, rss = LIB.fit_least_squares(f, X, target, starts, seed)
        if name in warm:
            f2 = ParametricForm(f.form, f.params, warm[name], f.variables)
            theta2, rss2 = LIB.fit_least_squares(f2, X, target, 1, seed)
            if rss2 < rss:
                theta, rss = theta2, rss2
        if not np.isfinite(rss):
            continue
        ic = n * np.log(max(rss, floor) / n) + f.n_constants * np.log(n)
        rows.append(dict(name=name, expr=str(f.expr(theta)), rss=rss, p=f.n_constants, ic=float(ic)))
    rows.sort(key=lambda r: r["ic"])
    return rows[:top]


def prescreen_fast(d: int, X: np.ndarray, target: np.ndarray, top: int = 40, starts: int = 2, seed: int = 0, max_points: int = 1000) -> list[dict]:
    """`prescreen_staged` with the rule FAST."""
    return prescreen_staged(d, X, target, top=top, starts=starts, seed=seed, max_points=max_points, **FAST)
