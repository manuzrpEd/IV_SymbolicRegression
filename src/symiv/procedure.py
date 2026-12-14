"""The procedure P of the paper in one call: `fit_p(X, y, Z)`.

What P is. A structural function y = f(X) + u with E[u | Z] = 0, X positive (n x d), instruments Z (n x q). P proposes
candidate formulas from three sources, refits every candidate's constants by GMM under the instruments, selects one
by a penalized criterion, and reports whether the forms that the data do not reject agree with it:

  first step   the control-function spline `symiv.baselines.multi.fit_control_function` (with `exogenous`, the
               variant `symiv.baselines.multi_exog.fit_control_function_exog`, which puts no residual spline on an
               exogenous regressor); its fitted values h(X_i) are the target of the library and of the searches.
  library      the 40 best forms of the compositional library `symiv.library_compose` by a least-squares fit to h(X_i)
               (`library_compose.prescreen`; the staged rule `symiv.library_screen.prescreen_fast` when the library
               has more than `library_compose.STAGE_FROM` forms, i.e. d = 3), with their fitted constants.
  searches     three squared-error PySR searches on (X, h(X_i)), 40 iterations, maximum size 15, the operators
               + - * / ^ max log exp; every formula of each Pareto front is a candidate. PySR runs multithreaded, so a
               search is not reproducible from its seed: pass `fronts` to reuse saved fronts (`PResult.fronts`).
  templates    `symiv.templates_multi.templates_for(d)` (the eleven one-regressor templates for d = 1).
  candidates   all of the above, identical formulas (the same SymPy string) merged.
  refit        every candidate once by `symiv.selection.score`: GMM with the pilot weight (`symiv.gmm.pilot_weight`,
               kind `selection.WEIGHT`), 4 starts, constants bounded by |c| <= 10, instruments
               `symiv.criteria.multi.multi_criterion(Z)` (cluster-robust moment variances with `cluster`).
  selection    the smallest score J - (K - p) ln n + 0.5 nodes ln(9 + d), which ranks as J + p ln n + 0.5 nodes
               ln(9 + d); ties go to fewer constants, then fewer nodes.
  report       `symiv.identification.identification_report` (alpha = 0.05, tau = 0.2) on the selected formula and
               every candidate: an S statistic (minimized Anderson-Rubin statistic) for each form.
  verdict      the report's verdict, named as in the paper: "concordant" (the code's "identified"), "discordant"
               ("weakly identified") or "rejected". Positive: for d = 1, concordant and a deviation of at most 0.10 in
               the reduced-form check `symiv.reduced_form_multi.control_function_deviation_multi` (the amended
               verdict); for d > 1, concordant (the check is computed and recorded, not used: its size and power
               have not been studied for d > 1).

What it assumes. The refit, the selection and the report use only E[u | Z] = 0. The first step assumes a
control-function condition, E[u | X, Z] = sum_j h_j(V_j) with V_j the first-stage residual of log x_j, and it is used
only to propose candidates: where the condition fails the library and the searches are fitted to a biased target,
and P can still select the law if some candidate has its form. The regressors must be positive (the first step, the
check and many forms work in log x). Exogenous regressors should also be columns (or functions) of Z: they are their
own instruments. The bound |c| <= 10 makes the units of the regressors matter: a shift x + c or a factor c x means
one thing when x is near 1 and another when it is near 100, so scale each regressor so that its median is of order
one, as the paper's simulations and application do.

What the report's set is. The forms that the report does not reject (`PResult.screen`) are a screen, not a
confidence set: at a nominal 5% the guarded S statistic rejects the true form at its true constants in 7 to 14% of
samples under heteroskedastic and t_3 errors at n = 2,000, and in up to 17.5% at n = 8,000 (the paper's section on
limits), and the thresholds tau = 0.2 and 0.10 are tuning constants whose operating characteristics the paper's
evaluations measure. A range of a functional over the screen (`PResult.screen_range`) says how much the forms the
data do not reject disagree; it is not a confidence interval.

Reproduction. Given the search fronts of a run of the paper's evaluation over d and n (`run_task` of
experiments/phase26.py) and that run's work seed, `fit_p(X, y, Z, seed=work_seed, fronts=fronts)` returns that run's
candidates, selection, report and verdict; with `exogenous`, `cluster` and `report=False` it returns the selection
of a run of the two-regressor application on a half of its hold-out (experiments/phase28_enigh2.py). The test file
tests/test_procedure.py checks both on saved runs. Those runs set one BLAS thread (OPENBLAS_NUM_THREADS etc. = 1)
before NumPy loaded and gave each search two Julia threads. The candidates are merged in run_task's order (the
searches, the library, the templates) in every cell of that evaluation but n = 1,000, where the searches of its arm O
on y were merged in the same pass: there the order of P's candidates (not their set) can differ, which can change the
selection only where two candidates tie exactly on (score, constants, nodes).

Cost: minutes per sample (on the trial samples of d = 2 and n = 250, one to two minutes for the library, the refits
and the report together, and about a minute per search, more for the first search of a process, which compiles
Julia's code). The searches need the `search` extra (PySR and Julia); everything else is NumPy, SciPy, SymPy and
scikit-learn. Importing this module does not import PySR or Julia.
"""

from __future__ import annotations

import math
import os
import sys
import threading
import time
import traceback
import warnings
from collections.abc import Callable, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field

import numpy as np
import sympy as sp

from symiv.expressions import parametrize
from symiv.metrics_multi import log_gradient

N_SEARCHES = 3  # squared-error searches on the first-step fit
NITERATIONS, MAXSIZE = 40, 15  # of each search
LIB_TOP = 40  # library forms kept by the pre-screen
N_STARTS = 4  # starts of the GMM refit of each candidate
THRESHOLD = 0.10  # d = 1: largest deviation of the reduced-form check with a positive verdict
MERGE = 0.01  # two forms of the screened set are one function when their fits are within MERGE sd of y
JULIA_THREADS = 2  # Julia threads of the searches (when Julia is not loaded yet and PYTHON_JULIACALL_THREADS is unset)
STEP = 1e-3  # step in log x of the central differences of the helpers (`symiv.metrics_multi.log_gradient`)
VERDICTS = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}  # code -> paper
LIBRARY, TEMPLATE = "library", "template"  # sources of a candidate; the searches are "search1", "search2", ...

__all__ = ["Formula", "PCandidate", "PResult", "ScreenMember", "VERDICTS", "canon", "fit_p", "search_front"]


def canon(e) -> str:
    """The string under which identical candidates are merged: SymPy's printing of the parsed formula."""
    return str(sp.sympify(e))


# ------------------------------------------------------------------ a fitted formula and its functionals


def _points(x, d: int) -> tuple[np.ndarray, bool]:
    """(m, d) points and whether `x` was a single point: a scalar (d = 1), a vector of length d (d > 1), or an (m, d)
    array; for d = 1 a vector is m points."""
    a = np.asarray(x, dtype=float)
    if a.ndim == 0 and d == 1:
        return a.reshape(1, 1), True
    if a.ndim == 1:
        if d == 1:
            return a.reshape(-1, 1), False
        if len(a) == d:
            return a.reshape(1, d), True
    if a.ndim == 2 and a.shape[1] == d:
        return a, False
    raise ValueError(f"points must be an (m, {d}) array" + (", a vector of m values or a scalar" if d == 1 else f" or one point of length {d}"))


class Formula:
    """A formula in x0, ..., x{d-1} with numeric constants (the regressors in the order of the columns of X).

    Calling it on an (m, d) array gives the m values; `value`, `log_derivatives` and `elasticities` take one point or
    several. Undefined operations (the log of a negative number, an overflow) give NaN."""

    def __init__(self, expr, d: int):
        self.expr = str(expr)
        self.d = int(d)
        self._form = parametrize(self.expr, self.d)

    def __repr__(self) -> str:
        return f"Formula({self.expr!r}, d={self.d})"

    def __str__(self) -> str:
        return self.expr

    def __call__(self, X) -> np.ndarray:
        return self._form(_points(X, self.d)[0])

    def value(self, x):
        """f at one point (a float) or at m points (m values)."""
        P, single = _points(x, self.d)
        v = self._form(P)
        return float(v[0]) if single else v

    def log_derivatives(self, x, h: float = STEP) -> np.ndarray:
        """d f / d log x_j: (d,) at one point, (m, d) at m points; central differences in log x with step h."""
        P, single = _points(x, self.d)
        D = log_gradient(self._form, P, h)
        return D[0] if single else D

    def elasticities(self, x, kind: str = "level", floor: float = 0.0, h: float = STEP) -> np.ndarray:
        """The elasticities in x_j, (d,) at one point, (m, d) at m points.

        kind "level": y is a quantity, the elasticity is d log f / d log x_j = (d f / d log x_j) / f, NaN where f is
        not above `floor` (it diverges near a zero of f). "log": y is the log of a quantity, the elasticity is
        d f / d log x_j. "share": y is a budget share w and x_j total or per-capita expenditure, the expenditure
        elasticity 1 + (d w / d log x_j) / w (the paper's application, with floor 5% of the sd of the share); for any
        other regressor this number has no such meaning."""
        if kind not in ("level", "log", "share"):
            raise ValueError(f"kind must be 'level', 'log' or 'share', not {kind!r}")
        P, single = _points(x, self.d)
        D = log_gradient(self._form, P, h)
        if kind != "log":
            f = self._form(P)
            with np.errstate(all="ignore"):
                ok = np.isfinite(f) & (f > floor)
                D = np.where(ok[:, None], D / np.where(ok, f, 1.0)[:, None], np.nan)
            if kind == "share":
                D = 1.0 + D
        return D[0] if single else D


# ------------------------------------------------------------------ the result


@dataclass
class PCandidate:
    """One candidate of P after the merge and the refit."""

    expr: str  # the formula as proposed (merged by this string), with its proposed constants
    sources: tuple[str, ...]  # "library", "search1", "search2", ..., "template" (sorted)
    nodes: int
    n_constants: int  # -1 when the refit failed
    J: float  # Hansen's J with the pilot weight at the refitted constants
    score: float  # J - (K - p) ln n + 0.5 nodes ln(9 + d); inf when the refit failed or J is not finite
    fitted: str | None  # the formula at its refitted constants
    theta: np.ndarray | None  # the refitted constants
    failed: str | None = None  # the exception of a failed refit
    refit_secs: float = 0.0
    selected: bool = False
    # The report. A candidate with the selected formula's parametric form is not tested on its own (the report tests
    # that form once): it gets the selected formula's S and test. None: no report, or a form the report could not test
    # (not parsed, or not finite at its two-step fit).
    S: float | None = None  # its S statistic
    in_set: bool | None = None  # the S test does not reject its form: it is in the screened set
    distance: float | None = None  # the report's distance from the selected formula, in sd of the selected function


@dataclass
class ScreenMember:
    """A form that the report does not reject, at the constants that minimise its S statistic."""

    role: str  # "selected" (the selected form, when its own S test does not reject it) or "candidate"
    candidate: str  # the candidate's string (for the selected form, the selected candidate's)
    form: str  # the parametric form, constants c0, c1, ...
    formula: Formula  # the form at its S minimizer
    theta: np.ndarray
    S: float
    distance: float  # the report's distance from the selected formula (0 for the selected form)
    finite: bool = True  # its values are finite at every sample point
    same_as: int | None = None  # position in the screen of the counted form it is merged into (None: counted itself)
    same_distance: float | None = None  # RMS distance to that form over the sample, in sd of y


@dataclass
class PResult:
    """The outcome of `fit_p`. Verdict names: `verdict` is the paper's, `report_verdict` the code's string."""

    d: int
    n: int
    K: int  # number of moments
    seed: int
    clustered: bool
    exogenous: tuple[int, ...]
    selected: Formula  # the selected formula at its refitted constants (callable on an (m, d) array)
    found: str  # the selected candidate as proposed (before the refit)
    sources: tuple[str, ...]  # of the selected candidate
    n_constants: int
    nodes: int
    J: float
    score: float  # the selection criterion of the selected formula
    report_verdict: str | None  # "identified", "weakly identified", "rejected"; None without a report
    verdict: str | None  # "concordant", "discordant", "rejected"; None without a report
    positive: bool | None  # d = 1: amended; d > 1: concordant; None without a report
    amended: bool | None  # concordant and check deviation <= 0.10 (the positive verdict for d = 1; recorded for d > 1)
    check: dict | None  # the reduced-form check: dev (in sd of f over the sample), stat, df, p
    S_selected: float | None  # the S statistic of the selected form
    critical: float | None  # the 5% critical value of chi-squared with K degrees of freedom
    max_distance: float | None  # the farthest candidate not rejected from the selected formula (the report's distance)
    n_in_set: int | None  # candidates of the report not rejected (the selected form itself not counted)
    candidates: list[PCandidate]  # in the order of the merge: searches, library, templates
    report: object | None  # the `symiv.identification.IdentificationReport`
    screen: list[ScreenMember] | None  # the forms not rejected, in increasing order of S
    n_distinct: int | None  # distinct functions among them (forms within 0.01 sd of y of a counted form are merged)
    first_step: object  # the fitted control-function spline (callable on X)
    library: list[dict]  # the library forms kept: name, expr (fitted to the first step), rss, p, ic
    fronts: list[list[str]]  # the search fronts used (pass them as `fronts` to rerun without the searches)
    searches: list[dict] = field(default_factory=list)  # the searches run: random_state, secs, size of the front, pick
    errors: dict = field(default_factory=dict)  # "report", "check", "screen": the exception of a step that failed
    secs: dict = field(default_factory=dict)  # seconds per step

    @property
    def formula(self) -> str:
        """The selected formula at its refitted constants."""
        return self.selected.expr

    @property
    def check_deviation(self) -> float | None:
        """The deviation of the reduced-form check (part of the verdict for d = 1 only)."""
        return None if self.check is None else self.check.get("dev")

    @property
    def n_candidates(self) -> int:
        return len(self.candidates)

    @property
    def n_finite(self) -> int:
        return sum(1 for c in self.candidates if np.isfinite(c.score) and c.fitted is not None)

    def ranked(self) -> list[PCandidate]:
        """The candidates with a finite score in the order of the selection rule (best first)."""
        fin = [c for c in self.candidates if np.isfinite(c.score) and c.fitted is not None]
        return sorted(fin, key=lambda c: (c.score, c.n_constants, c.nodes))

    def predict(self, X) -> np.ndarray:
        """The selected formula at the rows of X."""
        return self.selected(X)

    def value(self, x):
        return self.selected.value(x)

    def log_derivatives(self, x, h: float = STEP) -> np.ndarray:
        return self.selected.log_derivatives(x, h)

    def elasticities(self, x, kind: str = "level", floor: float = 0.0, h: float = STEP) -> np.ndarray:
        return self.selected.elasticities(x, kind, floor, h)

    def screen_values(self, functional: Callable[[Formula], float]) -> list[float | None]:
        """functional(formula) for each form of the screen, each at its own S minimizer (None: not finite or raised).
        Example: `res.screen_values(lambda f: f.elasticities(x)[0])`."""
        if self.screen is None:
            raise ValueError("no screened set: the report was not run or failed (see `errors`)")
        out = []
        for m in self.screen:
            try:
                with np.errstate(all="ignore"):
                    v = float(functional(m.formula))
                out.append(v if math.isfinite(v) else None)
            except Exception:
                out.append(None)
        return out

    def screen_range(self, functional: Callable[[Formula], float]) -> tuple[float, float] | None:
        """(minimum, maximum) of functional(formula) over the forms of the screen with a finite value; None if none.
        A measure of how much the forms the data do not reject disagree, not a confidence interval."""
        v = [x for x in self.screen_values(functional) if x is not None]
        return (min(v), max(v)) if v else None

    def summary(self) -> str:
        lines = [f"P with d = {self.d}, n = {self.n}, K = {self.K}{' (clustered)' if self.clustered else ''}"
                 + (f", exogenous {list(self.exogenous)}" if self.exogenous else ""),
                 f"selected: {self.formula}  [{'+'.join(self.sources)}; p = {self.n_constants}, nodes = {self.nodes}, "
                 f"J = {self.J:.2f}, score = {self.score:.2f}]",
                 f"candidates: {self.n_candidates} ({self.n_finite} with a finite score)"]
        if self.report_verdict is not None:
            lines.append(f"verdict: {self.verdict} (report: {self.report_verdict}; S = {self.S_selected:.2f}, critical value "
                         f"{self.critical:.2f}); positive: {self.positive}")
        elif "report" in self.errors:
            lines.append("verdict: none, the report failed: " + self.errors["report"].strip().splitlines()[-1])
        if self.check is not None:
            lines.append(f"reduced-form check deviation: {self.check['dev']:.3f}" + (" (part of the verdict)" if self.d == 1 else " (recorded)"))
        if self.screen is not None:
            lines.append(f"screened set: {len(self.screen)} forms not rejected, {self.n_distinct} distinct functions")
        return "\n".join(lines)


# ------------------------------------------------------------------ the S minimizers of the report

_S_LOCK = threading.Lock()


@contextmanager
def _capture_s(calls: list):
    """For the duration of an identification report in this thread: keep (form, S, S minimizer) of every S statistic
    it computes (`symiv.identification.s_statistic` is wrapped; the wrapper returns what the function returns)."""
    import symiv.identification as I

    owner = threading.get_ident()
    with _S_LOCK:
        orig = I.s_statistic

        def recording(form, X, y, crit, theta0, *a, **k):
            out = orig(form, X, y, crit, theta0, *a, **k)
            if threading.get_ident() == owner:
                calls.append((form, float(out[0]), np.array(out[1], dtype=float)))
            return out

        I.s_statistic = recording
        try:
            yield
        finally:
            I.s_statistic = orig


def _screen(calls: list, rep, selected_expr: str, d: int) -> list[ScreenMember]:
    """The forms the report does not reject, each at its S minimizer: the selected form if its own S test does not
    reject it, and every candidate of the report in its set."""
    if len(calls) != 1 + len(rep.candidates) or abs(calls[0][1] - rep.S_selected) > 1e-9:
        raise RuntimeError(f"{len(calls)} S statistics for {len(rep.candidates)} candidates and the selected formula")
    members = []
    form0, S0, th0 = calls[0]
    if S0 <= rep.critical:
        members.append(ScreenMember("selected", selected_expr, str(form0.form), Formula(form0.expr(th0), d), th0, S0, 0.0))
    for (form, S, th), ch in zip(calls[1:], rep.candidates):
        if abs(S - ch.S) > 1e-9:
            raise RuntimeError("the S statistics and the candidates of the report do not match")
        if ch.in_set:
            members.append(ScreenMember("candidate", ch.expr, str(form.form), Formula(form.expr(th), d), th, S, float(ch.distance)))
    return sorted(members, key=lambda m: m.S)  # stable: ties keep the report's order


def _distinct(members: list[ScreenMember], X: np.ndarray, sd_y: float, merge: float = MERGE) -> int:
    """The number of distinct functions among the forms of the screen (in increasing order of S), merged greedily: a
    form is counted unless its fit is within `merge` of a form already counted (RMS difference over the sample in sd
    of y), and is then recorded as the same function as the nearest such form. A form whose values are not all finite
    is counted and not merged."""
    scale = sd_y if sd_y > 0 else 1.0
    vals = []
    for m in members:
        try:
            with np.errstate(all="ignore"):
                v = np.broadcast_to(np.asarray(m.formula(X), dtype=float).reshape(-1), (len(X),))
            vals.append(v if np.all(np.isfinite(v)) else None)
        except Exception:
            vals.append(None)
    counted: list[int] = []
    for i, m in enumerate(members):
        near = None
        if vals[i] is not None:
            for j in counted:
                if vals[j] is not None:
                    dist = float(np.sqrt(np.mean((vals[i] - vals[j]) ** 2)) / scale)
                    if dist <= merge and (near is None or dist < near[1]):
                        near = (j, dist)
        m.finite = vals[i] is not None
        if near is None:
            counted.append(i)
            m.same_as, m.same_distance = None, None
        else:
            m.same_as, m.same_distance = near
    return len(counted)


# ------------------------------------------------------------------ the searches


def search_front(X: np.ndarray, target: np.ndarray, random_state: int, niterations: int = NITERATIONS, maxsize: int = MAXSIZE,
                 julia_threads: int | None = JULIA_THREADS, **kwargs) -> dict:
    """One squared-error PySR search on (X, target) (`symiv.search.plain_regressor`): its Pareto front as strings,
    their complexities, and the formula PySR picks. Needs the `search` extra."""
    if julia_threads and "juliacall" not in sys.modules:
        os.environ.setdefault("PYTHON_JULIACALL_THREADS", str(int(julia_threads)))
    from symiv.search import pareto_front, plain_regressor

    model = plain_regressor(niterations=niterations, maxsize=maxsize, temp_equation_file=True, random_state=random_state, **kwargs)
    model.fit(X, target)
    exprs, cx = pareto_front(model)
    return dict(exprs=[str(e) for e in exprs], complexity=cx, pick=str(model.sympy()))


# ------------------------------------------------------------------ P


def _inputs(X, y, Z):
    X = np.asarray(X, dtype=float)
    X = X[:, None] if X.ndim == 1 else X
    y = np.asarray(y, dtype=float)
    y = y.reshape(-1) if y.ndim == 2 and y.shape[1] == 1 else y
    Z = np.asarray(Z, dtype=float)
    Z = Z[:, None] if Z.ndim == 1 else Z
    if X.ndim != 2 or Z.ndim != 2 or y.ndim != 1:
        raise ValueError("X and Z must be (n, d) and (n, q) arrays (or vectors), y a vector")
    if not len(X) == len(y) == len(Z):
        raise ValueError(f"X, y and Z must have the same number of rows, not {len(X)}, {len(y)} and {len(Z)}")
    for name, a in (("X", X), ("y", y), ("Z", Z)):
        if not np.all(np.isfinite(a)):
            raise ValueError(f"{name} has values that are not finite")
    if not np.all(X > 0):
        raise ValueError("the regressors must be positive (P works in log x)")
    return X, y, Z


def fit_p(X, y, Z, *, exogenous: Sequence[int] | None = None, cluster=None, seed: int = 0, fronts: Sequence[Sequence[str]] | None = None,
          n_searches: int = N_SEARCHES, search_seeds: Sequence[int] | None = None, niterations: int = NITERATIONS, maxsize: int = MAXSIZE,
          search_kwargs: dict | None = None, julia_threads: int | None = JULIA_THREADS, report: bool = True) -> PResult:
    """Run the procedure P of the paper (module docstring) on y = f(X) + u, E[u | Z] = 0.

    X           (n, d) positive regressors (a vector for d = 1); in formulas they are x0, ..., x{d-1}.
    y           (n,) outcome.
    Z           (n, q) instruments (a vector for q = 1), including the exogenous regressors or functions of them.
    exogenous   column indices of X that are exogenous: the first step puts no residual spline on them (as the
                paper's application does for household size). None: every regressor endogenous.
    cluster     one label per row: every moment variance (pilot weight, J of the refits, the report's S statistics,
                AR intervals and Wald standard errors) is cluster-robust by these groups. The first step, the library,
                the searches and the reduced-form check do not use moment variances and are unchanged.
    seed        the seed of the first step's folds, the library's subsample and starts, the refits and the report
                (the paper's runs pass their work seed); the pilot weight keeps its own default seed, as in those
                runs; the searches get `search_seeds`.
    fronts      saved search fronts (a list of lists of formula strings in x0, ...): no search is run and
                `n_searches` is ignored. Each list is one search, its formulas in front order.
    n_searches  the number of searches when `fronts` is None (P: 3; 0 gives the library and the templates only,
                which is not P).
    search_seeds  the random_state of each search; default derived from `seed`. PySR is multithreaded, so a seed
                fixes only the start of a search, not its result: keep `PResult.fronts` to rerun a fit.
    niterations, maxsize, search_kwargs   of each search (P: 40, 15, nothing else); `search_kwargs` goes to
                `symiv.search.plain_regressor` (PySR's options).
    julia_threads  Julia threads of the searches, set only when Julia is not loaded yet and PYTHON_JULIACALL_THREADS
                is unset (the paper's runs: 2).
    report      False: stop after the selection (no report, no check, no verdict), which is not P but what the
                paper's application runs on the halves of its hold-out.

    Returns a `PResult`. Raises RuntimeError if no candidate can be refitted, and lets a failed search raise. A
    failure of the report or of the check is recorded in `errors` (the verdict is then not positive), as in the
    paper's runs.

    Example, with x a point (one value per regressor):
        res = fit_p(X, y, Z, seed=1)
        print(res.summary())                                 # the selected formula, the verdict, the screened set
        res.formula, res.verdict, res.positive
        res.value(x), res.log_derivatives(x), res.elasticities(x)          # of the selected formula
        res.screen_range(lambda f: f.elasticities(x)[0])     # over the forms not rejected, each at its S minimizer
        saved = res.fronts                                   # fit_p(X, y, Z, seed=1, fronts=saved) repeats the fit"""
    from symiv import library_compose as LIB
    from symiv import selection
    from symiv.baselines.multi import fit_control_function
    from symiv.baselines.multi_exog import fit_control_function_exog
    from symiv.criteria import clustered
    from symiv.criteria.multi import multi_criterion
    from symiv.derived_seeds import derived_seed
    from symiv.gmm import pilot_weight
    from symiv.identification import identification_report
    from symiv.library_screen import prescreen_fast
    from symiv.reduced_form_multi import control_function_deviation_multi
    from symiv.selection import n_nodes, score
    from symiv.templates_multi import templates_for

    X, y, Z = _inputs(X, y, Z)
    n, d = X.shape
    seed = int(seed)
    exo = tuple(sorted({int(j) for j in exogenous})) if exogenous is not None else ()
    if any(j < 0 or j >= d for j in exo):
        raise ValueError(f"exogenous column indices must be in 0..{d - 1}, not {list(exogenous)}")
    secs: dict[str, float] = {}
    errors: dict[str, str] = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = time.time()
        crit = multi_criterion(Z)
        if cluster is not None:
            labels = np.asarray(cluster).reshape(-1)
            if len(labels) != n:
                raise ValueError(f"cluster must have one label per row ({n}), not {len(labels)}")
            crit = clustered(crit, labels)
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        secs["pilot"] = time.time() - t

        t = time.time()
        first = fit_control_function_exog(X, y, crit, exo, seed=seed) if exo else fit_control_function(X, y, crit, seed=seed)
        target = first(X)
        secs["first_step"] = time.time() - t

        t = time.time()
        if len(LIB.forms(d)) > LIB.STAGE_FROM:
            lib = prescreen_fast(d, X, target, top=LIB_TOP, seed=seed)
        else:
            lib = LIB.prescreen(d, X, target, top=LIB_TOP, seed=seed)
        secs["library"] = time.time() - t

        searches: list[dict] = []
        if fronts is None:
            if search_seeds is None:
                search_seeds = [derived_seed("symiv.procedure/search", seed, i) for i in range(1, n_searches + 1)]
            search_seeds = [int(s) for s in search_seeds]
            if len(search_seeds) != n_searches:
                raise ValueError(f"{len(search_seeds)} search seeds for {n_searches} searches")
            fronts = []
            for i, rs in enumerate(search_seeds, 1):
                t = time.time()
                r = search_front(X, target, rs, niterations, maxsize, julia_threads, **(search_kwargs or {}))
                searches.append(dict(search=i, random_state=rs, secs=time.time() - t, n=len(r["exprs"]), complexity=r["complexity"], pick=r["pick"]))
                fronts.append(r["exprs"])
        fronts = [[str(e) for e in front] for front in fronts]
        secs["searches"] = sum(s["secs"] for s in searches)

        sources: dict[str, set] = {}
        for i, front in enumerate(fronts, 1):
            for e in front:
                sources.setdefault(canon(e), set()).add(f"search{i}")
        for r in lib:
            sources.setdefault(canon(r["expr"]), set()).add(LIBRARY)
        for e in templates_for(d).values():
            sources.setdefault(canon(e), set()).add(TEMPLATE)

        t0 = time.time()
        cands: list[PCandidate] = []
        for expr, src in sources.items():
            t = time.time()
            nodes = n_nodes(expr)
            try:
                sc = score(expr, X, y, crit, n_starts=N_STARTS, seed=seed, weight=W, structure=selection.STRUCTURE)
                c = PCandidate(expr, tuple(sorted(src)), nodes, sc.n_constants, float(sc.fit.J), float(sc.mmsc), str(sc.fitted_expr),
                               np.array(sc.fit.theta, dtype=float))
            except Exception as ex:
                c = PCandidate(expr, tuple(sorted(src)), nodes, -1, float("inf"), float("inf"), None, None, failed=repr(ex)[:300])
            c.refit_secs = time.time() - t
            cands.append(c)
        secs["refits"] = time.time() - t0

        fin = [c for c in cands if np.isfinite(c.score) and c.fitted is not None]
        if not fin:
            raise RuntimeError(f"no candidate could be refitted (first failure: {cands[0].failed if cands else 'no candidate'})")
        sel = sorted(fin, key=lambda c: (c.score, c.n_constants, c.nodes))[0]
        sel.selected = True

        rep = screen = n_distinct = check = None
        report_verdict = positive = amended = None
        if report:
            t = time.time()
            calls: list = []
            try:
                with _capture_s(calls):
                    rep = identification_report(sel.fitted, [c.expr for c in cands], X, y, crit, seed=seed)
                report_verdict = rep.verdict
            except Exception:
                errors["report"] = traceback.format_exc()[-2000:]
            secs["report"] = time.time() - t
            if rep is not None:
                checks = {ch.expr: ch for ch in rep.candidates}
                sel_form = str(parametrize(sel.fitted, d).form)
                for c in cands:
                    ch = checks.get(c.expr)
                    if ch is not None:
                        c.S, c.in_set, c.distance = float(ch.S), bool(ch.in_set), float(ch.distance)
                    else:
                        try:
                            same = str(parametrize(c.expr, d).form) == sel_form
                        except Exception:
                            same = False
                        if same or c is sel:  # the report tests the selected form once, not these candidates
                            c.S, c.in_set = float(rep.S_selected), bool(rep.S_selected <= rep.critical)
                            c.distance = 0.0 if c is sel else None
                try:
                    screen = _screen(calls, rep, sel.expr, d)
                    n_distinct = _distinct(screen, X, float(y.std()))
                except Exception:
                    errors["screen"] = traceback.format_exc()[-2000:]
                    screen = None
            t = time.time()
            try:
                chk = control_function_deviation_multi(parametrize(sel.fitted, d), X, y, Z)
                check = {k: float(v) for k, v in chk.items()}
            except Exception:
                errors["check"] = traceback.format_exc()[-2000:]
            secs["check"] = time.time() - t
            amended = bool(report_verdict == "identified" and (check or {}).get("dev", np.inf) <= THRESHOLD)
            positive = amended if d == 1 else report_verdict == "identified"

    return PResult(
        d=d, n=n, K=crit.K, seed=seed, clustered=cluster is not None, exogenous=exo,
        selected=Formula(sel.fitted, d), found=sel.expr, sources=sel.sources, n_constants=sel.n_constants, nodes=sel.nodes,
        J=sel.J, score=sel.score, report_verdict=report_verdict, verdict=VERDICTS.get(report_verdict) if report_verdict else None,
        positive=positive, amended=amended, check=check,
        S_selected=None if rep is None else float(rep.S_selected), critical=None if rep is None else float(rep.critical),
        max_distance=None if rep is None else float(rep.max_distance),
        n_in_set=None if rep is None else sum(ch.in_set for ch in rep.candidates),
        candidates=cands, report=rep, screen=screen, n_distinct=n_distinct, first_step=first, library=lib, fronts=fronts,
        searches=searches, errors=errors, secs=secs)
