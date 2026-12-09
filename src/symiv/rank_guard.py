"""A rank safeguard for instruments of low rank (a discrete instrument): candidates that the moments cannot test.

An instrument with J support points gives at most J linearly independent moment conditions, whatever the number
of columns of the instrument matrix. A candidate whose constants can move the moments in as many independent
directions as there are moments has no overidentifying restriction left: it can set the sample moments to zero
whenever the moment equations have a solution in the parameter set, its S statistic is then zero by construction,
and "not rejected" says nothing about its form (supplement, Proposition 4).

Two numbers, both numerical ranks at a stated relative tolerance `tol` (a singular value counts when it exceeds
tol times the largest):

- `instrument_rank(A)`: the effective rank of the instrument moment matrix A'A / n. For a criterion built by
  `symiv.criteria` the columns of A are already orthonormal and the rank is the number of columns; the function
  also accepts a raw instrument matrix B.
- `effective_parameters(form, X, theta, A)`: the rank of the moment Jacobian A' D(theta) / sqrt(n) at the fit,
  D the n x p matrix of derivatives of the formula in its constants. It is at most min(p, rank of A): redundant
  constants (c0*c1*x0) and constants that the instruments do not see do not count.

A candidate is "not testable" when effective_parameters >= instrument_rank. The nominal rule of the paper, number
of constants p >= rank, is reported beside it (`nominal`); the two differ when constants are redundant at the fit.

`guard_report` applies the rule to an identification report: a candidate that is not testable is removed from the
set of non-rejected forms (it is listed as not testable) and its distance from the selected formula no longer
counts for or against the verdict; if the selected formula itself is not testable the verdict becomes
"not testable", which is not a positive verdict. Otherwise the verdict is recomputed from what remains by the rule
of `identification_report`: rejected if the selected formula fails its S test, weakly identified if an AR interval
of a constant is unbounded or a remaining non-rejected candidate is more than tau standard deviations away,
identified otherwise.

What the guard is not: having fewer effective parameters than moments is necessary for the S test to have power
against a candidate and is not sufficient for the candidate's constants, or the form, to be identified. The rank
of the Jacobian is evaluated at one point, the fit; a formula can be rank-deficient there and not elsewhere.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from symiv.expressions import ParametricForm, parametrize

TOL = 1e-8


def numerical_rank(M: np.ndarray, tol: float = TOL) -> int:
    M = np.atleast_2d(np.asarray(M, dtype=float))
    if M.size == 0 or not np.all(np.isfinite(M)):
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * s[0]).sum()) if s.size and s[0] > 0 else 0


def instrument_rank(A: np.ndarray, tol: float = TOL) -> int:
    """Numerical rank of A'A / n: eigenvalues above tol times the largest (equivalently singular values of A above
    sqrt(tol) times the largest)."""
    A = np.asarray(A, dtype=float)
    w = np.linalg.eigvalsh(A.T @ A / len(A))
    return int((w > tol * w.max()).sum()) if w.max() > 0 else 0


def jacobian(form: ParametricForm, X: np.ndarray, theta: np.ndarray, rel: float = 1e-6) -> np.ndarray:
    theta = np.asarray(theta, dtype=float)
    D = np.empty((len(X), len(theta)))
    for j in range(len(theta)):
        h = rel * max(1.0, abs(theta[j]))
        e = np.zeros(len(theta))
        e[j] = h
        D[:, j] = (form(X, theta + e) - form(X, theta - e)) / (2 * h)
    return D


def effective_parameters(form: ParametricForm, X: np.ndarray, theta: np.ndarray, A: np.ndarray, tol: float = TOL) -> int:
    """Rank of the moment Jacobian A' D / sqrt(n) at theta. Each column is scaled to unit length first, so that a
    constant with a small derivative (a coefficient of exp(5 x)) is not mistaken for a redundant one. A Jacobian with
    a non-finite entry gives the nominal count: the guard then errs on the side of flagging."""
    theta = np.asarray(theta, dtype=float)
    if len(theta) == 0:
        return 0
    G = np.asarray(A).T @ jacobian(form, X, theta) / np.sqrt(len(X)) if np.all(np.isfinite(form(X, theta))) else None
    if G is None or not np.all(np.isfinite(G)):
        return len(theta)
    norms = np.linalg.norm(G, axis=0)
    G = G[:, norms > 0] / norms[norms > 0]
    return numerical_rank(G, tol) if G.shape[1] else 0


@dataclass
class RankFlag:
    expr: str
    p: int  # constants
    effective: int  # rank of the moment Jacobian at the fit
    rank: int  # effective rank of the instruments
    testable: bool  # effective < rank
    nominal: bool  # p < rank: the nominal rule

    @property
    def restrictions_left(self) -> int:
        return self.rank - self.effective


def flag(expr, X: np.ndarray, A: np.ndarray, theta: np.ndarray | None = None, tol: float = TOL, rank: int | None = None) -> RankFlag:
    """The rank flag of a fitted candidate (constants as written in `expr` unless `theta` is given)."""
    X = np.asarray(X, dtype=float).reshape(len(A), -1)
    form = expr if isinstance(expr, ParametricForm) else parametrize(expr, X.shape[1])
    theta = np.asarray(form.values if theta is None else theta, dtype=float)
    r = instrument_rank(A, tol) if rank is None else rank
    eff = effective_parameters(form, X, theta, A, tol)
    return RankFlag(str(form.expr(theta)), form.n_constants, eff, r, eff < r, form.n_constants < r)


def guard_report(rep, selected_flag: RankFlag, candidate_flags: dict[str, RankFlag], tau: float = 0.2) -> dict:
    """The verdict of an `IdentificationReport` after the guard (module docstring). `candidate_flags`: by the
    candidate's expression as in `rep.candidates`. Returns dict(verdict, verdict_before, changed, not_testable,
    non_rejected, max_distance)."""
    untestable = [ch.expr for ch in rep.candidates if not candidate_flags[ch.expr].testable]
    kept = [ch for ch in rep.candidates if ch.in_set and candidate_flags[ch.expr].testable]
    removed = [ch.expr for ch in rep.candidates if ch.in_set and not candidate_flags[ch.expr].testable]
    far = [ch for ch in kept if ch.distance > tau]
    if not selected_flag.testable:
        verdict = "not testable"
    elif rep.S_selected > rep.critical:
        verdict = "rejected"
    elif far or not all(rep.ar_bounded):
        verdict = "weakly identified"
    else:
        verdict = "identified"
    return dict(verdict=verdict, verdict_before=rep.verdict, changed=verdict != rep.verdict, not_testable=untestable,
                removed_from_set=removed, non_rejected=[ch.expr for ch in kept],
                max_distance=max((ch.distance for ch in kept), default=0.0), selected_testable=selected_flag.testable)
