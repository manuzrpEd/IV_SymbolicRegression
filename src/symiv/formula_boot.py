"""Bootstrap intervals for a functional of the formula that `symiv.formula_cf.fit_formula` selects, with the selection repeated
in every resample.

The delta-method interval of `FormulaFit.interval` takes the selected form as given. Where several forms fit about equally
well it is too short. Here, in each of `reps` resamples of the rows (or of the clusters), the instrument basis, the first-stage
residuals and their spline are computed again, the `top` distinct forms with the smallest BIC in the sample are estimated again
from their estimates in the sample, and the form with the smallest BIC in the resample gives the draw of the functional. The
interval is the percentile interval of the draws.

What is not repeated: the first step, the library's ranking and the searches. The candidates are held fixed, so a form that no
source proposed in the sample cannot appear in a draw. Two candidates are the same form when their RSS agree to 1e-6 (relative)
and their fitted values to 1e-4 standard deviations of y; the one with the smaller BIC stays.

A draw in which the functional is not finite is undefined; with fewer than MIN_DEFINED of the draws defined there is no
interval (nan).
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

from symiv import pcf
from symiv.criteria.multi import multi_criterion
from symiv.expressions import parametrize
from symiv.formula_cf import BOUND, MAX_NFEV, FormulaFit

REPS, TOP, MIN_DEFINED = 199, 5, 0.95

__all__ = ["ReselectionDraws", "distinct_forms", "reselection_draws"]


@dataclass
class ReselectionDraws:
    estimate: np.ndarray  # (m,) the functional at the selected formula
    fixed: np.ndarray  # (reps, m) the draws with the selected form kept
    reselected: np.ndarray  # (reps, m) the draws with the selection repeated
    picks: np.ndarray  # (reps,) the form of each draw, an index into `forms`; -1: no form could be estimated
    forms: list[str]

    def interval(self, level: float = 0.95, reselect: bool = True) -> tuple[np.ndarray, np.ndarray]:
        """(lower, upper), each (m,): the order statistics (B + 1) a / 2 and (B + 1)(1 - a / 2) of the B defined draws."""
        D = self.reselected if reselect else self.fixed
        lo, hi = np.full(D.shape[1], np.nan), np.full(D.shape[1], np.nan)
        for j in range(D.shape[1]):
            v = np.sort(D[np.isfinite(D[:, j]), j])
            if len(v) and len(v) >= MIN_DEFINED * len(D):
                k = max(1, int(np.floor((len(v) + 1) * (1 - level) / 2 + 1e-9)))
                lo[j], hi[j] = v[k - 1], v[len(v) - k]
        return lo, hi


def distinct_forms(candidates: Sequence, X: np.ndarray, sd_y: float, top: int = TOP) -> list[tuple]:
    """The `top` distinct estimated candidates with the smallest BIC: (candidate, form, constants)."""
    out, kept = [], []
    for c in sorted((c for c in candidates if c.theta is not None and np.isfinite(c.bic)), key=lambda c: (c.bic, c.n_constants, c.nodes)):
        form, th = parametrize(c.expr, X.shape[1]), np.asarray(c.theta, dtype=float)
        v = form(X, th)
        if any(abs(c.rss - r) <= 1e-6 * r and np.sqrt(np.mean((v - w) ** 2)) <= 1e-4 * sd_y for r, w in kept):
            continue
        out.append((c, form, th))
        kept.append((c.rss, v))
        if len(out) == top:
            break
    return out


def reselection_draws(fit: FormulaFit, X, y, Z, functional: Callable, *, reps: int = REPS, top: int = TOP, seed: int = 0,
                      exogenous: Sequence[int] = (), cluster=None) -> ReselectionDraws:
    """The draws of the module docstring for `functional(g)`, g a callable on an (m, d) array, as in `FormulaFit.interval`.
    `X`, `y`, `Z`, `exogenous` and `cluster` are those of the fit."""
    X, y, Z = np.asarray(X, dtype=float), np.asarray(y, dtype=float).reshape(-1), np.asarray(Z, dtype=float)
    X, Z = (a[:, None] if a.ndim == 1 else a for a in (X, Z))
    n, rng = len(y), np.random.default_rng(seed)
    rows = None
    if cluster is not None:
        codes = np.unique(np.asarray(cluster).reshape(-1), return_inverse=True)[1]
        rows = np.split(np.argsort(codes, kind="stable"), np.cumsum(np.bincount(codes))[:-1])

    def at(form, th) -> np.ndarray:
        return np.atleast_1d(np.asarray(functional(lambda Xn: form(Xn, th)), dtype=float))

    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        forms = distinct_forms(fit.candidates, X, float(y.std()), top)
        if not forms or forms[0][0].expr != fit.candidate.expr:
            raise ValueError("the selected formula of the fit is not the candidate with the smallest BIC")
        est = at(*forms[0][1:])
        fixed, again, picks = np.full((reps, len(est)), np.nan), np.full((reps, len(est)), np.nan), np.full(reps, -1)
        for b in range(reps):
            idx = rng.integers(0, n, n) if rows is None else np.concatenate([rows[g] for g in rng.integers(0, len(rows), len(rows))])
            try:
                Xb, yb = X[idx], y[idx]
                ctrl = pcf.control(Xb, multi_criterion(Z[idx]), exogenous=exogenous)
                fits = [pcf.fit_pcf(form, Xb, yb, ctrl, [th], bound=BOUND, max_nfev=MAX_NFEV) for _, form, th in forms]
            except Exception:
                continue
            bics = [f.bic for f in fits]
            if np.isfinite(bics[0]):
                fixed[b] = at(forms[0][1], fits[0].theta)
            k = int(np.argmin(bics))
            if np.isfinite(bics[k]):
                picks[b] = k
                again[b] = fixed[b] if k == 0 else at(forms[k][1], fits[k].theta)
    return ReselectionDraws(est, fixed, again, picks, [str(f[1].form) for f in forms])
