"""One procedure that returns a formula, the tests it passed, and intervals: `fit_formula(X, y, Z)`.

The model is y = f(X) + u with X positive (n x d) and endogenous, instruments Z (n x q) with E[u | Z] = 0, and the
control-function condition E[u | X, Z] = sum_j g_j(v_j), v_j the first-stage residual of log x_j. Steps:

  1 first step   the control-function spline (`symiv.baselines.multi.fit_control_function`), a nonparametric estimate of f.
  2 candidates   the 40 forms of the compositional library that fit the first step best, the templates, and the fronts of three
                 symbolic searches on the first step's fitted values, identical formulas merged (as `symiv.procedure.fit_p`).
  3 estimation   every candidate by the parametric control function (`symiv.pcf`): nonlinear least squares of y on the formula
                 and the control spline, one start at the proposed constants, |c| <= 10, at most 100 function evaluations.
  4 selection    the smallest BIC = n ln(RSS / n) + p ln n, p the number of constants; ties: fewer constants, then fewer nodes.
  5 tests        `symiv.lackfit.formula_tests` on the selected formula: its lack of fit against the first step, and the J
                 test of the moments of the instruments.
  6 report       the formula if neither test rejects it (levels ALPHA_LOF and ALPHA_J); otherwise the first step, and no formula.
  7 intervals    for a smooth functional of the reported formula, by the delta method with the variance `theta_cov` of the tests,
                 which includes the estimation of the first stage. They take the selected form as given.

No step uses the moments of the instruments to estimate: they enter in the J test only, which does not need the control-function
condition to be valid for a formula that is true.

Regressors that are exogenous (`exogenous`, column indices) must be among the instruments Z, themselves or as functions; they
enter the formula and the first step but have no control spline. With `cluster` (one label per row) the variances of step 5
and 7 allow dependence within clusters; steps 1 to 4 do not use a variance and are unchanged.
"""

from __future__ import annotations

import time
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy import stats

from symiv.expressions import parametrize
from symiv.procedure import LIB_TOP, LIBRARY, MAXSIZE, N_SEARCHES, NITERATIONS, TEMPLATE, Formula, _inputs, canon, search_front

ALPHA_LOF, ALPHA_J = 0.05, 0.05
MAX_NFEV = 100
BOUND = 10.0

__all__ = ["ALPHA_J", "ALPHA_LOF", "FormulaCandidate", "FormulaFit", "decide", "fit_formula"]


def decide(lof_p: float, J_p: float, alpha_lof: float = ALPHA_LOF, alpha_J: float = ALPHA_J) -> bool:
    """Step 6: whether the formula is reported."""
    return bool(lof_p >= alpha_lof and J_p >= alpha_J)


@dataclass
class FormulaCandidate:
    expr: str  # as proposed (merged by this string)
    sources: tuple[str, ...]
    nodes: int
    n_constants: int  # -1 when the estimation failed
    rss: float
    bic: float
    theta: np.ndarray | None
    capped: bool = False

    @property
    def listed(self) -> bool:
        return LIBRARY in self.sources or TEMPLATE in self.sources


@dataclass
class FormulaFit:
    d: int
    n: int
    seed: int
    selected: Formula  # the selected formula at its estimated constants
    candidate: FormulaCandidate
    tests: object  # `symiv.lackfit.FormulaTests`
    reported: bool  # step 6
    first_step: object  # callable on X
    candidates: list[FormulaCandidate]
    fronts: list[list[str]]
    library: list[str]
    secs: dict = field(default_factory=dict)

    @property
    def formula(self) -> str | None:
        """The reported formula, or None."""
        return self.selected.expr if self.reported else None

    def __call__(self, X) -> np.ndarray:
        """The reported estimate of f: the formula, or the first step."""
        X = np.asarray(X, dtype=float)
        return self.selected(X) if self.reported else np.asarray(self.first_step(X[:, None] if X.ndim == 1 else X), dtype=float)

    def interval(self, functional: Callable, level: float = 0.95) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(estimate, lower, upper) of functional(g), g a callable on an (m, d) array, at the selected formula; `functional`
        returns a number or a vector. The form is taken as given."""
        form, th, V = parametrize(self.candidate.expr, self.d), self.candidate.theta, self.tests.theta_cov

        def at(t):
            return np.atleast_1d(np.asarray(functional(lambda Xn: form(Xn, t)), dtype=float))

        est = at(th)
        D = np.zeros((len(est), len(th)))
        for j in np.flatnonzero(np.diag(V) > 0):
            h = np.zeros(len(th))
            h[j] = 1e-5 * (1.0 + abs(th[j]))
            D[:, j] = (at(th + h) - at(th - h)) / (2 * h[j])
        half = stats.norm.ppf(0.5 + level / 2) * np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", D, V, D), 0.0))
        return est, est - half, est + half

    def summary(self) -> str:
        t = self.tests
        return "\n".join([f"n = {self.n}, d = {self.d}, {len(self.candidates)} candidates",
                          f"selected: {self.selected.expr}  [{'+'.join(self.candidate.sources)}; {self.candidate.n_constants} constants]",
                          f"lack of fit against the first step: {t.lof:.2f} on {t.lof_df} df, p = {t.lof_p:.3f};  J: {t.J:.2f} on {t.J_df} df, p = {t.J_p:.3f}",
                          "reported: " + ("the formula" if self.reported else "the first step (no formula)")])


def fit_formula(X, y, Z, *, seed: int = 0, fronts: Sequence[Sequence[str]] | None = None, n_searches: int = N_SEARCHES,
                search_seeds: Sequence[int] | None = None, library: Sequence[str] | None = None, exogenous: Sequence[int] = (), cluster=None) -> FormulaFit:
    """The procedure of the module docstring. `fronts`: saved search fronts (lists of formula strings), then no search is run;
    PySR is multithreaded, so keep `FormulaFit.fronts` to repeat a fit. `n_searches=0`: the lists only.
    `library`: the library forms of an earlier fit of the same sample (`FormulaFit.library`), then they are not ranked again."""
    from symiv import library_compose as LIB
    from symiv import pcf
    from symiv.baselines.multi import as_2d, fit_control_function
    from symiv.baselines.multi_exog import fit_control_function_exog
    from symiv.criteria import clustered
    from symiv.criteria.multi import multi_criterion
    from symiv.derived_seeds import derived_seed
    from symiv.lackfit import formula_tests
    from symiv.library_screen import prescreen_fast
    from symiv.selection import n_nodes
    from symiv.templates_multi import templates_for

    X, y, Z = _inputs(X, y, Z)
    n, d = X.shape
    exo = tuple(sorted({int(j) for j in exogenous}))
    if any(j < 0 or j >= d for j in exo) or len(exo) == d:
        raise ValueError(f"exogenous column indices must be in 0..{d - 1} and leave one endogenous regressor, not {list(exogenous)}")
    secs = {}
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        t = time.time()
        crit = multi_criterion(Z)
        if cluster is not None:
            crit = clustered(crit, np.asarray(cluster).reshape(-1))
        first = fit_control_function_exog(X, y, crit, exo, seed=seed) if exo else fit_control_function(X, y, crit, seed=seed)
        target = first(X)
        secs["first_step"], t = time.time() - t, time.time()
        if library is None:
            library = [r["expr"] for r in (prescreen_fast if len(LIB.forms(d)) > LIB.STAGE_FROM else LIB.prescreen)(d, X, target, top=LIB_TOP, seed=seed)]
        library = [str(e) for e in library]
        secs["library"], t = time.time() - t, time.time()
        if fronts is None:
            seeds = search_seeds if search_seeds is not None else [derived_seed("symiv.formula_cf/search", seed, i) for i in range(1, n_searches + 1)]
            fronts = [search_front(X, target, int(s), NITERATIONS, MAXSIZE)["exprs"] for s in seeds]
        fronts = [[str(e) for e in f] for f in fronts]
        secs["searches"], t = time.time() - t, time.time()
        sources: dict[str, set] = {}
        for i, f in enumerate(fronts, 1):
            for e in f:
                sources.setdefault(canon(e), set()).add(f"search{i}")
        for e in library:
            sources.setdefault(canon(e), set()).add(LIBRARY)
        for e in templates_for(d).values():
            sources.setdefault(canon(e), set()).add(TEMPLATE)
        ctrl = pcf.control(X, crit, exogenous=exo)
        cands = []
        for e, src in sources.items():
            c = FormulaCandidate(e, tuple(sorted(src)), n_nodes(e), -1, float("inf"), float("inf"), None)
            try:
                form = parametrize(e, d)
                fit = pcf.fit_pcf(form, X, y, ctrl, [form.values], bound=BOUND, max_nfev=MAX_NFEV)
                if fit.ok:
                    c.n_constants, c.rss, c.bic, c.theta, c.capped = form.n_constants, fit.rss, fit.bic, np.asarray(fit.theta, dtype=float), fit.capped
            except Exception:
                pass
            cands.append(c)
        secs["estimation"], t = time.time() - t, time.time()
        sel = min(cands, key=lambda c: (c.bic, c.n_constants, c.nodes))
        if sel.theta is None:
            raise RuntimeError("no candidate could be estimated")
        form = parametrize(sel.expr, d)
        tests = formula_tests(form, sel.theta, X, y, ctrl, crit, first.basis(np.log(as_2d(X))), BOUND)
        secs["tests"] = time.time() - t
    return FormulaFit(d, n, seed, Formula(str(form.expr(sel.theta)), d), sel, tests, decide(tests.lof_p, tests.J_p), first, cands, fronts, library, secs)
