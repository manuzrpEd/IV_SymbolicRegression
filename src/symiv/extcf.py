"""The extended control function, the test LM2 of the control-function condition, and the reported estimate R3.

P's first step is the control-function regression of `symiv.baselines.multi.fit_control_function`: y on a basis in
t = log x and, per regressor, a spline in the first-stage residual v_j of t_j on the instruments. Its part in t (the
"spline") is consistent only if E[u | X, Z] is an additive function of the residuals v_j.

    design D      the columns of that regression at the basis (J, q) its cross-validation chose: the basis in t and the
                  centred spline columns in v
    products W    v_j z_k and v_j (z_k^2 - 1) for every regressor j and every instrument column k, with v_j divided by
                  its sample standard deviation and z_k standardised in the sample: 2 d q columns (q instrument columns)
    LM2           n R^2 of the regression of the residual of y on D on the products W, after the products are
                  residualised on D; reference chi-square with 2 d q degrees of freedom. The test REJECTS when its
                  p-value is below LEVEL_LM. (Not robust to heteroskedasticity, on purpose: in the design that this
                  rule was found on, a variance of the error that depends on z is what breaks the condition.)
    x2            the extended control function: the regression of y on D and the centred products W; the estimate is
                  its part in t. It allows E[u | X, Z] = sum_j g_j(v_j) + sum_jk v_j (a_jk z_k + b_jk z_k^2).

The distance rule (`symiv.selection2`: S2, V2, R2, constants unchanged) reports the S2 formula if V2 is positive and
the spline otherwise. With this module:

    R3 (the rule under test, "Q3" of the exploration)
                  V2 positive                          -> the S2 formula            (as R2)
                  V2 not positive and LM2 rejects      -> the extended control function x2
                  V2 not positive and LM2 does not     -> the spline                (as R2)
       R3 changes what is reported where no formula is reported; it does not change S2, V2 or any formula verdict.
    Q4 (recorded; not the rule under test)
                  LM2 does not reject                  -> as R2
                  LM2 rejects                          -> the distance rule with x2 in the place of the spline:
                      S2x minimises score + LAMBDA ln(n) dist_x2^2; V2x is positive iff J passes at LEVEL and
                      dist_x2 <= TAU; the S2x formula if V2x is positive, otherwise x2
       with dist_x2 the RMS over the sample of (fitted formula - x2), divided by the standard deviation of x2 over
       the sample, and LAMBDA, TAU, LEVEL those of `symiv.selection2`.

The constants were chosen by exploration on used samples (`experiments/phase33_explore.py`; `experiments/phase34.py`
tests the rule on new samples); they are fixed here. The computation of LM2 and of x2 is that of
`experiments/phase33_explore.py` (`lm2_task`, `diag_task`), step for step.

A candidate is a mapping with the keys of `symiv.selection2` and, for Q4, `dist_x2`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
from scipy.stats import chi2

from symiv.baselines import multi as B
from symiv.criteria import MomentCriterion
from symiv.selection2 import LAMBDA, TAU, _finite, j_critical, score2, select2, verdict2

LEVEL_LM = 1e-4  # LM2 rejects when its chi-square p-value is below this


@dataclass
class ExtendedFit:
    cf: B.ControlFunctionFit  # P's first step, as `fit_control_function` returns it
    xcf: B.ControlFunctionFit  # the extended control function x2: the part in t of the extended regression
    lm2: float
    df: int
    pvalue: float
    info: dict

    @property
    def rejects(self) -> bool:
        return bool(self.pvalue < LEVEL_LM)


def products(V: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """The 2 d q columns v_j z_k (all j, k), then v_j (z_k^2 - 1) (all j, k); v_j / sd, z_k standardised."""
    Zc = (Z - Z.mean(axis=0)) / Z.std(axis=0)
    Vc = V / V.std(axis=0)
    d, q = V.shape[1], Z.shape[1]
    return np.column_stack([Vc[:, j] * Zc[:, k] for j in range(d) for k in range(q)]
                           + [Vc[:, j] * (Zc[:, k] ** 2 - 1.0) for j in range(d) for k in range(q)])


def fit_extended(X: np.ndarray, y: np.ndarray, Z: np.ndarray, crit: MomentCriterion, seed: int = 0,
                 cf: B.ControlFunctionFit | None = None) -> ExtendedFit:
    """LM2 and x2 for the sample (X, y, Z) with the moment criterion `crit` of P (`multi_criterion(Z)`). `cf`: P's
    first step if it is already fitted (with the same seed); otherwise it is fitted here."""
    X, Z = B.as_2d(X), B.as_2d(Z)
    y = np.asarray(y, dtype=float)
    if cf is None:
        cf = B.fit_control_function(X, y, crit, seed=seed)
    T = np.log(X)
    A = crit.A
    V = T - A @ (A.T @ T)
    basis, vb = B._Basis.fit(T, cf.info["J"], cf.info["q"]), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    D = np.hstack([Bt, Bv - Bv.mean(axis=0)])
    beta = np.linalg.lstsq(D, y, rcond=None)[0]
    same = bool(np.allclose(beta[: Bt.shape[1]], cf.beta, rtol=1e-8, atol=1e-10))
    r = y - D @ beta
    P = products(V, Z)
    W = P - D @ np.linalg.lstsq(D, P, rcond=None)[0]
    rc = r - r.mean()
    fit = W @ np.linalg.lstsq(W, rc, rcond=None)[0]
    lm2 = float(len(rc) * (fit @ fit) / (rc @ rc))
    df = int(W.shape[1])
    bx = np.linalg.lstsq(np.hstack([D, P - P.mean(axis=0)]), y, rcond=None)[0]
    xcf = B.ControlFunctionFit(basis, bx[: Bt.shape[1]], dict(cf.info, extended=True))
    return ExtendedFit(cf=cf, xcf=xcf, lm2=lm2, df=df, pvalue=float(chi2.sf(lm2, df)), info=dict(J=cf.info["J"], q=cf.info["q"], first_step_reproduced=same))


def rejects(lm2: float, df: int) -> bool:
    """LM2 rejects at LEVEL_LM (from a recorded statistic)."""
    return bool(chi2.sf(float(lm2), int(df)) < LEVEL_LM)


def report3(cands: Sequence[Mapping], n: int, K: int, lm2_rejects: bool) -> tuple[str, Mapping | None]:
    """R3: ("formula", the S2 candidate) if V2 is positive; otherwise ("xcf", None) if LM2 rejects, ("spline", None) if not."""
    c = select2(cands, n)
    if verdict2(c, K):
        return "formula", c
    return ("xcf" if lm2_rejects else "spline"), None


def select2x(cands: Sequence[Mapping], n: int) -> Mapping | None:
    """S2x: the smallest (score + LAMBDA ln(n) dist_x2^2, p, nodes) among the candidates with a finite score, a fitted
    formula and a finite dist_x2; ties keep the order of the candidates."""
    fin = [c for c in cands if _finite(c.get("score")) and c.get("fitted") is not None and _finite(c.get("dist_x2"))]
    return min(fin, key=lambda c: (score2(c["score"], n, c["dist_x2"]), c["p"], c["nodes"])) if fin else None


def verdict2x(c: Mapping | None, K: int) -> bool:
    """V2x for the candidate S2x selected: J passes at LEVEL and dist_x2 <= TAU."""
    if c is None or not _finite(c.get("J")) or not _finite(c.get("dist_x2")):
        return False
    return bool(float(c["J"]) <= j_critical(K, int(c["p"])) and float(c["dist_x2"]) <= TAU)


def report4(cands: Sequence[Mapping], n: int, K: int, lm2_rejects: bool) -> tuple[str, Mapping | None]:
    """Q4: where LM2 does not reject, R2 (("formula", S2) or ("spline", None)); where it rejects, ("formula", S2x) if
    V2x is positive, otherwise ("xcf", None)."""
    if not lm2_rejects:
        c = select2(cands, n)
        return ("formula", c) if verdict2(c, K) else ("spline", None)
    c = select2x(cands, n)
    return ("formula", c) if verdict2x(c, K) else ("xcf", None)


__all__ = ["LEVEL_LM", "LAMBDA", "TAU", "ExtendedFit", "fit_extended", "products", "rejects", "report3", "select2x", "verdict2x", "report4"]
