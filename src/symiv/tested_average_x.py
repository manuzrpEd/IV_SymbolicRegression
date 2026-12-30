"""The procedure of the paper in one call when some regressors are exogenous: the average of the tested closed forms, with
the interval that repeats the tests.

    from symiv.tested_average_x import fit_tested_average_x
    r = fit_tested_average_x(X, y, Z, exogenous=[1], n_boot=99, seed=1)   # no search: no Julia needed
    r.state            # "average" (of r.k formulas) or "spline"
    r(Xnew)            # the reported estimate of f
    r.estimate, r.lower, r.upper   # functional(g) at the reported estimate, and its interval
    r.check            # the check of the control-function condition (J, df, p)
    print(r.summary())

The model is y = f(x) + sum over the endogenous j of g_j(v_j) + e, v_j the residual of the first stage of log x_j on the
instrument functions of Z (the control-function condition). X is (n, d) and positive in every column; the columns listed in
`exogenous` are exogenous regressors: they enter f, the first-step spline and the richer spline, and have no control spline.
At least one column must be endogenous. Z holds the instruments AND the exogenous regressors (themselves, or their logs):
an exogenous regressor is its own instrument, and the J test has a moment for it only if Z contains it. A warning is given
when the instrument functions of Z do not reproduce the log of a regressor declared exogenous. Scale every regressor so
that its median is of order one. The lists of candidates (library, templates) exist for d = 1, 2 and 3 regressors in all.

`symiv.tested_average` is this procedure with every regressor endogenous; with `exogenous=()` the two modules compute the
same numbers (`tests/test_tested_average_x.py`). That module is not changed; its helpers are used here. The steps are those
of its docstring, with these differences only:

  first step     `symiv.baselines.multi_exog.fit_control_function_exog` (through `symiv.formula_cf.fit_formula(...,
                 exogenous=...)`): the basis in the logs of all regressors, residual splines for the endogenous ones only.
  candidates     estimated with the control columns of the endogenous regressors (`symiv.pcf.control(..., exogenous=...)`).
  richer spline  `cf_fixed_x`: the first step with its size raised by two steps of the grid, the same control columns.
  the resamples  the same, with the control columns of the resample for the endogenous regressors.

The searches are off by default (`search=False`): the candidates are then the library and the templates, which is the
procedure "without the searches" of the study with two regressors, and nothing but NumPy, SciPy and SymPy is needed.
With `search=True` three symbolic-regression searches are run on the fitted values of the first step (PySR and Julia,
the `search` extra), by default serial and with PySR's `deterministic=True`, as in that study, so that a front can be
reproduced from its seed; `fronts` takes saved fronts in place of a search.

The interval is a device whose coverage is measured by simulation, not a theorem; compare it with that of the richer
spline, returned beside it, and with that of the first-step spline with its tuning held (`spline_lower`, `spline_upper`).
If the check of the control-function condition rejects, nothing here should be relied on.

Source. The computations for D (`G5_u2`) and I (`B5_u2`) repeat, without changing them, those of `estimators` in
`experiments/phase42.py` (the study with two regressors, one of them exogenous), whose lines are those of
`symiv.tested_average` with `exogenous` passed on; `cf_fixed_x` is `cf_fixed` of that script. `tests/test_tested_average_x.py`
checks on a simulated sample that the numbers agree with that function.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np

from symiv import pcf
from symiv import tested_average as TA
from symiv.baselines import multi as B
from symiv.cfcheck import spline_j
from symiv.criteria import clustered
from symiv.criteria.multi import multi_criterion
from symiv.formula_boot import distinct_forms
from symiv.formula_cf import BOUND, MAX_NFEV, FormulaFit, fit_formula
from symiv.gated import Tester, form_tests, passes

__all__ = ["TestedAverageX", "cf_fixed_x", "fit_tested_average_x", "search_fronts_x", "tested_average_x", "SPAN_R2"]

SPAN_R2 = 0.95  # a regressor declared exogenous whose log the instrument functions explain less than this: a warning
GATE = TA.GATE


def _exogenous(exogenous, d: int) -> tuple[int, ...]:
    exo = tuple(sorted({int(j) for j in exogenous}))
    if any(j < 0 or j >= d for j in exo) or len(exo) == d:
        raise ValueError(f"exogenous column indices must be in 0..{d - 1} and leave one endogenous regressor, not {list(exogenous)}")
    return exo


def _arrays(X, y, Z, cluster):
    X, Z = B.as_2d(np.asarray(X, dtype=float)), B.as_2d(np.asarray(Z, dtype=float))
    y = np.asarray(y, dtype=float).reshape(-1)
    if not (len(X) == len(y) == len(Z)):
        raise ValueError("X, y and Z must have the same number of rows")
    if not np.all(np.isfinite(X)) or np.any(X <= 0):
        raise ValueError("every regressor must be positive and finite (the first step and the first stage work in logs)")
    return X, y, Z, None if cluster is None else np.asarray(cluster).reshape(-1)


def span_r2(X: np.ndarray, crit, exo: Sequence[int]) -> dict[int, float]:
    """For each exogenous column, the share of the variance of its log that the instrument functions of `crit` reproduce
    (1 for a regressor that is itself an instrument and continuous; a column with no variance is left out)."""
    A, out = crit.A, {}
    for j in exo:
        t = np.log(X[:, j])
        tc = t - t.mean()
        if float(tc @ tc) > 0:
            r = t - A @ (A.T @ t)
            r = r - r.mean()
            out[int(j)] = 1.0 - float(r @ r) / float(tc @ tc)
    return out


def cf_fixed_x(X: np.ndarray, y: np.ndarray, Z: np.ndarray, J: int, q: int, exogenous: Sequence[int] = ()) -> B.ControlFunctionFit:
    """The last step of the first step with the tuning (J, q) given (no cross-validation) and no residual spline for the
    exogenous regressors. `cf_fixed` of `experiments/phase42.py`; with `exogenous` empty, `symiv.tested_average.cf_fixed`."""
    A = multi_criterion(Z).A
    T = np.log(B.as_2d(X))
    Te = T if not len(exogenous) else T[:, [j for j in range(T.shape[1]) if j not in set(exogenous)]]
    V = Te - A @ (A.T @ Te)
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


@dataclass
class TestedAverageX(TA.TestedAverage):
    """`symiv.tested_average.TestedAverage` with the exogenous columns and the first-step spline's own interval."""

    __test__ = False  # not a test class (pytest)

    exogenous: tuple[int, ...] = ()
    spline_estimate: np.ndarray | None = None  # functional at the first-step spline, and its interval (tuning held)
    spline_lower: np.ndarray | None = None
    spline_upper: np.ndarray | None = None
    instrument_r2: dict | None = None  # `span_r2`: exogenous column -> share of its log reproduced by the instruments

    def summary(self) -> str:
        exo = ", ".join(f"x{j}" for j in self.exogenous) if self.exogenous else "none"
        return "\n".join([f"exogenous regressors: {exo}", super().summary()])


def tested_average_x(fit: FormulaFit, X, y, Z, functional: Callable | None = None, *, exogenous: Sequence[int] = (), cluster=None,
                     n_boot: int = 99, seed: int = 0, level: float = 0.95, alpha: float = TA.ALPHA, top: int = TA.TOP,
                     bounds: tuple[float, float] | None = None) -> TestedAverageX:
    """Steps (2) to (4) of `symiv.tested_average` from a fit of `fit_formula(X, y, Z, exogenous=exogenous, cluster=cluster)`
    on the same sample. `functional(g)`: a number or a vector, g a callable on an (m, d) array (default:
    `symiv.tested_average.default_functional`: g at the medians and its derivatives in the logs of the regressors there).
    `n_boot=0`: no interval. `seed`: of the resamples (rows, or whole clusters with `cluster`)."""
    X, y, Z, cl = _arrays(X, y, Z, cluster)
    n, d = X.shape
    exo = _exogenous(exogenous, d)
    fitted_exo = tuple(int(j) for j in fit.first_step.info.get("exogenous", ()))
    if fitted_exo != exo:
        raise ValueError(f"`fit` was computed with exogenous={list(fitted_exo)}, not {list(exo)}")
    raw_F = functional if functional is not None else TA.default_functional(X)
    F = lambda g: np.atleast_1d(np.asarray(raw_F(g), dtype=float))  # noqa: E731
    with np.errstate(all="ignore"):
        crit = TA._criterion(Z, cl)
        r2 = span_r2(X, crit, exo)
        low = {j: v for j, v in r2.items() if v < SPAN_R2}
        if low:
            warnings.warn("the instrument functions of Z explain only " + ", ".join(f"{v:.2f} of log x{j}" for j, v in low.items())
                          + ": a regressor declared exogenous must be among the columns of Z (itself or its log)", stacklevel=2)
        ctrl = pcf.control(X, crit, exogenous=exo)
        J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
        Ju = TA.raised(J)
        cfu = cf_fixed_x(X, y, Z, Ju, q, exo)
        T = np.log(X)
        tester = Tester(ctrl, crit, {GATE: cfu.basis(T)})
        forms = distinct_forms(fit.candidates, X, float(y.std()), top=top)
        tests = [form_tests(tester, form, th, X, y, BOUND) for _, form, th in forms]
        ok = [passes(t, GATE, alpha) for t in tests]
        keep_idx = [k for k in range(len(forms)) if ok[k]]
        weight = [0.0] * len(forms)
        if keep_idx:
            w = TA.bic_weights([forms[k][0].bic for k in keep_idx])
            kept = [(wi, k) for wi, k in zip(w, keep_idx) if wi > TA.FLOOR_W]
            tot = sum(wi for wi, _ in kept)
            for wi, k in kept:
                weight[k] = float(wi / tot)
            g = TA.Average([(weight[k], forms[k][1], forms[k][2]) for _, k in kept])
            state, k_rep = "average", len(kept)
        else:
            g, state, k_rep = fit.first_step, "spline", 0
        try:
            sj = spline_j(X, y, fit.first_step, ctrl, crit)
            check = dict(J=float(sj.J), df=int(sj.df), p=float(sj.p))
        except Exception as ex:  # as the experiment script: the check is reported as not computed
            check = dict(J=float("nan"), df=0, p=float("nan"), error=str(ex)[:200])
        est, est_u, est_s = F(g), F(cfu), F(fit.first_step)
        trip = lambda t: (float(t[0]), int(t[1]), float(t[2]))  # noqa: E731
        listed = [TA.TestedForm(expr=str(form.expr(th)), found=c.expr, sources=list(c.sources), n_constants=int(c.n_constants), bic=float(c.bic),
                                lack_of_fit=trip(t[GATE]), J=trip(t["J"]), passed=p, weight=wt)
                  for (c, form, th), t, p, wt in zip(forms, tests, ok, weight)]
        lower = upper = lower_u = upper_u = lower_s = upper_s = None
        fell = defined = None
        if n_boot > 0:
            m = len(est)
            draws, draws_u, draws_s = (np.full((n_boot, m), np.nan) for _ in range(3))
            n_fell = 0
            rng, draw = np.random.default_rng(seed), TA.resampler(cl, n)
            basis_u = cfu.basis
            for b in range(n_boot):
                idx, clb = draw(rng)
                try:
                    Xb, yb, Zb = X[idx], y[idx], Z[idx]
                    critb = multi_criterion(Zb)
                    ctb = pcf.control(Xb, critb, exogenous=exo)
                    spl = F(cf_fixed_x(Xb, yb, Zb, Ju, q, exo))
                    draws_u[b] = spl
                    spl_cv = F(cf_fixed_x(Xb, yb, Zb, J, q, exo))  # the spline of the resample with the tuning of the sample
                    draws_s[b] = spl_cv
                    tb = Tester(ctb, critb if clb is None else clustered(critb, clb), {GATE: basis_u(np.log(Xb))})
                    fb = {}
                    for k, (_, form, th) in enumerate(forms):
                        try:
                            gb = pcf.fit_pcf(form, Xb, yb, ctb, [th], bound=BOUND, max_nfev=MAX_NFEV)
                            if np.isfinite(gb.bic):
                                thb = np.asarray(gb.theta, dtype=float)
                                fb[k] = (float(gb.bic), form, thb, passes(form_tests(tb, form, thb, Xb, yb, BOUND), GATE, alpha))
                        except Exception:
                            pass
                    ks = [k for k in range(len(forms)) if k in fb and fb[k][3]]
                    if ks:
                        wb = TA.bic_weights([fb[k][0] for k in ks])
                        draws[b] = F(TA.Average([(wi, fb[k][1], fb[k][2]) for wi, k in zip(wb, ks)]))
                    else:
                        draws[b] = spl_cv
                        n_fell += 1
                except Exception:
                    continue
            lower, upper = TA.percentile_interval(draws, level)
            lower_u, upper_u = TA.percentile_interval(draws_u, level)
            lower_s, upper_s = TA.percentile_interval(draws_s, level)
            fell, defined = n_fell / n_boot, int(np.all(np.isfinite(draws), axis=1).sum())
        shape = TA.shape_diagnostic(g, X, bounds)
    return TestedAverageX(state=state, k=k_rep, forms=listed, check=check, tuning=(J, q), estimate=est, lower=lower, upper=upper, fell=fell,
                          defined=defined, richer_estimate=est_u, richer_lower=lower_u, richer_upper=upper_u, shape=shape, fit=fit, _g=g,
                          _spline=fit.first_step, _richer=cfu, exogenous=exo, spline_estimate=est_s, spline_lower=lower_s, spline_upper=upper_s,
                          instrument_r2=r2)


def search_fronts_x(X, y, Z, *, exogenous: Sequence[int] = (), cluster=None, seed: int = 0, n_searches: int | None = None,
                    search_seeds: Sequence[int] | None = None, deterministic: bool = True) -> list[list[str]]:
    """The fronts of the symbolic-regression searches on the fitted values of the first step (PySR and Julia: the `search`
    extra). `deterministic=True`: serial searches with PySR's `deterministic=True`, as in the study with two regressors, so the
    same seeds give the same fronts; False: the multithreaded search of `symiv.formula_cf.fit_formula`, faster, not repeatable.
    `search_seeds`: one per search (default: derived from `seed`). Keep the fronts and pass them as `fronts` to repeat a fit."""
    from symiv.baselines.multi_exog import fit_control_function_exog
    from symiv.derived_seeds import derived_seed
    from symiv.procedure import MAXSIZE, N_SEARCHES, NITERATIONS, search_front

    X, y, Z, cl = _arrays(X, y, Z, cluster)
    exo = _exogenous(exogenous, X.shape[1])
    k = N_SEARCHES if n_searches is None else int(n_searches)
    seeds = list(search_seeds) if search_seeds is not None else [derived_seed("symiv.tested_average_x/search", int(seed), i) for i in range(1, k + 1)]
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        crit = TA._criterion(Z, cl)
        first = fit_control_function_exog(X, y, crit, exo, seed=seed) if exo else B.fit_control_function(X, y, crit, seed=seed)
        target = first(X)
        kw = dict(deterministic=True, parallelism="serial", julia_threads=None) if deterministic else {}
        return [[str(e) for e in search_front(X, target, int(s), NITERATIONS, MAXSIZE, **kw)["exprs"]] for s in seeds]


def fit_tested_average_x(X, y, Z, functional: Callable | None = None, *, exogenous: Sequence[int] = (), search: bool = False,
                         fronts: Sequence[Sequence[str]] | None = None, n_searches: int | None = None, search_seeds: Sequence[int] | None = None,
                         deterministic: bool = True, library: Sequence[str] | None = None, cluster=None, n_boot: int = 99, seed: int = 0,
                         boot_seed: int | None = None, level: float = 0.95, alpha: float = TA.ALPHA, top: int = TA.TOP,
                         bounds: tuple[float, float] | None = None) -> TestedAverageX:
    """The procedure in one call, with exogenous regressors (module docstring).

    X (n, d) positive; y (n,); Z (n, q): the instruments and the exogenous regressors. `exogenous`: the column indices of X
    that are exogenous (at least one column must be left endogenous). `functional`, `n_boot`, `level`, `alpha`, `top`,
    `bounds`: as `tested_average_x`. `search=False` (default): the library and the templates only; `search=True`: the
    searches of `search_fronts_x` (`n_searches`, `search_seeds`, `deterministic`); `fronts`: saved fronts (lists of formula
    strings), then no search is run whatever `search` says. `library`: the library forms of an earlier fit of the same sample
    (`r.fit.library`). `cluster`: one label per row, for clustered variances and resampling of whole clusters. `seed`: of
    the first step, the library ranking and the searches; `boot_seed`: of the resamples (default: `seed`)."""
    X, y, Z, cl = _arrays(X, y, Z, cluster)
    exo = _exogenous(exogenous, X.shape[1])
    if fronts is None:
        fronts = search_fronts_x(X, y, Z, exogenous=exo, cluster=cl, seed=seed, n_searches=n_searches, search_seeds=search_seeds,
                                 deterministic=deterministic) if search else []
    with np.errstate(all="ignore"):
        fit = fit_formula(X, y, Z, seed=seed, fronts=fronts, library=library, exogenous=exo, cluster=cl)
    return tested_average_x(fit, X, y, Z, functional, exogenous=exo, cluster=cl, n_boot=n_boot, seed=seed if boot_seed is None else boot_seed,
                            level=level, alpha=alpha, top=top, bounds=bounds)
