"""The two tests of `symiv.lackfit` for many estimates on one sample, with the lack of fit taken against several bases at once.

DEVELOPMENT (Phase 40). `symiv.lackfit.formula_tests` computes, for one formula, the lack of fit against the basis B(t) that
the first step selected and the J test of the instruments' moments. Here the same statistics, step for step, for any estimate
that is given by its residual `raw = y - f_hat(X)` and the matrix `G` of the derivatives of f_hat in its free constants (for an
estimate that is linear in its constants, its design matrix), and for a dictionary of bases in place of the one basis: the
basis of the first step, and richer ones, so that the lack-of-fit test has degrees of freedom when cross-validation chooses a
small basis. What does not depend on the estimate (the derivative of the control spline in the first-stage residuals, the
leading singular value of each basis) is computed once per sample.

`Tester(ctrl, crit, bases)(raw, G)` returns {"J": (statistic, df, p), name: (statistic, df, p) for each basis}. With the basis
of the first step and the gradient of `symiv.lackfit.gradient` the numbers are those of `formula_tests` (checked by
`experiments/phase40_dev.py` on every sample: `tests_same`). A lack-of-fit test with no column left has df 0 and p 1: it is
not a test, and callers should report it as not testable.
"""

from __future__ import annotations

import numpy as np

from symiv.baselines import multi as B
from symiv.criteria import MomentCriterion
from symiv.expressions import ParametricForm
from symiv.lackfit import SV_TOL, _quadratic, gradient
from symiv.pcf import Control

__all__ = ["Tester", "form_tests", "passes"]


class Tester:
    def __init__(self, ctrl: Control, crit: MomentCriterion, bases: dict[str, np.ndarray]):
        self.ctrl, self.crit, self.bases = ctrl, crit, bases
        V = ctrl.V
        spline = B._v_basis(V, B.CF_JV)
        self.dS = []
        for j in range(V.shape[1]):
            h = np.zeros(V.shape[1])
            h[j] = 1e-5 * V[:, j].std()
            self.dS.append((spline(V + h) - spline(V - h)) / (2 * h[j]))
        self.sv0 = {k: np.linalg.svd(b, compute_uv=False)[0] for k, b in bases.items()}
        self.group = (lambda M: M) if crit.cluster_sum is None else (lambda M: np.asarray(crit.cluster_sum @ M))

    def __call__(self, raw: np.ndarray, G: np.ndarray) -> dict[str, tuple[float, int, float]]:
        ctrl, A, V = self.ctrl, self.crit.A, self.ctrl.V
        e = ctrl.M(raw)
        delta = np.linalg.lstsq(ctrl.C, raw, rcond=None)[0]
        g_hat = raw - e
        slopes = [S @ delta for S in self.dS]

        def q(H: np.ndarray) -> np.ndarray:
            Hc = H - H.mean(axis=0)
            M = e[:, None] * H + g_hat[:, None] * H.mean(axis=0)
            for j, slope in enumerate(slopes):
                M += (A * V[:, [j]]) @ ((Hc * slope[:, None]).T @ A).T
            return M

        D = np.hstack([G, ctrl.C])
        out = {}
        for name, basis in self.bases.items():
            U, sv, _ = np.linalg.svd(basis - D @ np.linalg.lstsq(D, basis, rcond=None)[0], full_matrices=False)
            U = U[:, sv > SV_TOL * self.sv0[name]]
            out[name] = _quadratic(U.T @ e, self.group(q(U)))
        M = A * raw[:, None]
        if G.shape[1]:
            Gt = np.column_stack([ctrl.M(g) for g in G.T])
            M = M - (q(Gt) @ np.linalg.pinv(Gt.T @ Gt, rcond=1e-12)) @ (G.T @ A)
        out["J"] = _quadratic(A.T @ raw, self.group(M))
        return out


def form_tests(tester: Tester, form: ParametricForm, theta: np.ndarray, X: np.ndarray, y: np.ndarray, bound: float = 10.0) -> dict:
    """The tests of a formula at its estimated constants."""
    theta = np.asarray(theta, dtype=float)
    return tester(y - form(X, theta), gradient(form, theta, X, bound)[0])


def passes(t: dict, gate: str, alpha: float = 0.05) -> bool:
    """Neither the lack of fit against the basis `gate` nor the J test rejects at `alpha`."""
    return bool(t[gate][2] >= alpha and t["J"][2] >= alpha)
