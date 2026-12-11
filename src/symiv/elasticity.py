"""The elasticity d log f / d log x of a function of one positive regressor, at given points.

The elasticity exists only where f is positive. It is computed as the central difference of log f in log x,

    e(x) = (log f(x e^h) - log f(x e^-h)) / (2 h),

with the same step for a law and for an estimate of it, so that the error of the difference (of order h^2 f''') is
common to both and a kink of a formula with `max` inside the window is averaged over the window in both. The
elasticity is declared undefined (NaN) at a point where f is not finite or not positive at any of the three points
x e^-h, x, x e^h, or where f(x) is at most `floor`: near a zero of f the elasticity diverges, and a floor on the level
keeps such points out of a comparison.
"""
from __future__ import annotations

import numpy as np

STEP = 0.01


def elasticity(g, x, h: float = STEP, floor: float = 0.0) -> np.ndarray:
    """d log g / d log x at the points `x` (positive numbers). `g` maps an (m, 1) array to m values. NaN where
    undefined (module docstring)."""
    x = np.asarray(x, dtype=float).ravel()
    if np.any(x <= 0) or h <= 0 or floor < 0:
        raise ValueError("need positive points, a positive step and a floor that is not negative")
    m = len(x)
    pts = np.concatenate([x * np.exp(-h), x, x * np.exp(h)])[:, None]
    with np.errstate(all="ignore"):
        v = np.broadcast_to(np.asarray(g(pts), dtype=float), (3 * m,)).reshape(3, m)
        ok = np.all(np.isfinite(v) & (v > 0), axis=0) & (v[1] > floor)
        out = np.full(m, np.nan)
        out[ok] = (np.log(v[2, ok]) - np.log(v[0, ok])) / (2 * h)
    return out
