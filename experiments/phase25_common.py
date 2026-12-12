"""Phase 25, shared code: laws with d = 1, 2, 3 regressors, the procedure of the paper for d regressors, the
baselines and the errors. NOT an evaluation and not pre-specified: this file exists so that a design can be tried
on trial seeds (indices of 1,990,000 and above) and then specified. Nothing here reads or writes a record of an
earlier phase, and no file of `src/symiv` that existed before is changed; the new library code is in
`symiv.dgp.multi`, `symiv.criteria.multi`, `symiv.templates_multi`, `symiv.baselines.multi`,
`symiv.reduced_form_multi` and `symiv.metrics_multi`.

The procedure, for any d (the code path of `phase12.compute` / `phase18.score_task`, written out here because those
functions take the one-regressor designs, the one-regressor templates and `phase4.default_criterion`):
  search      `symiv.search.plain_regressor(niterations=40, maxsize=MAXSIZE[d], temp_equation_file=True)` on (X, y):
              squared-error loss, the operators + - * / ^ max log exp, PySR's other defaults, unseeded, 2 Julia
              threads per process; three times per sample.
  candidates  the three fronts pooled with `symiv.templates_multi.templates_for(d)`; identical strings dropped,
              formulas that SymPy prints alike merged.
  refit       `symiv.selection.score` (GMM with the pilot robust weight, 4 starts, bound 10), instruments
              `symiv.criteria.multi.multi_criterion`.
  selection   J + BIC + 0.5 * nodes * ln(9 + d); ties by constants, then nodes.
  report      `symiv.identification.identification_report` with its defaults (tau = 0.2) on the selected formula
              and the candidate set.
  check       `symiv.reduced_form_multi.control_function_deviation_multi` (for d = 1 the stable one-regressor check);
              "amended" = report "identified" and deviation <= 0.10. For d > 1 the check is not validated.
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHON_JULIACALL_THREADS", "2")

import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.baselines.npiv import fit_sieve_iv  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.laws import Law  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402
from symiv.reduced_form_multi import control_function_deviation_multi  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

TRIAL_INDEX0 = 1_990_000  # trial seed indices start here; an evaluation must stay below
MAXSIZE = {1: 15, 2: 15, 3: 15}  # the paper's search at every d unless a job overrides it
NITERATIONS = 40
THRESHOLD = 0.10
TARGET_SD = 2.0  # the laws outside the class are scaled to this sd on the reference sample
REF_N = 20000


# ------------------------------------------------------------------ the laws


def make_law(name: str, d: int, expr: str, tree_constants: int | None = None) -> Law:
    f = parametrize(expr, d)
    return Law(name, d, f.form, f.params, tuple(float(v) for v in f.values), tree_constants)


def _t(j: int) -> str:
    return f"log(x{j})"


def in_laws(d: int) -> list[dict]:
    """Laws inside the class. `listed`: the form is on the template list of its d. `kind`: how elasticities are
    defined (`symiv.metrics_multi`). Constants are fixed here by hand; none was tuned on an estimate."""
    if d == 1:
        return [
            dict(name="log", expr="1.0 + 2.0*log(x0)", listed=True, kind="log"),
            dict(name="power", expr="2.0*x0**0.7", listed=True, kind="level"),
            dict(name="saturation", expr="3.0*x0/(1.0 + x0)", listed=True, kind="level", note="Michaelis-Menten"),
            dict(name="log1p", expr="2.0*log(1 + 1.5*x0)", listed=False, kind="level", tree=3),
            dict(name="shiftpower", expr="1.0 + 2.0*x0**0.4", listed=False, kind="level"),
        ]
    third = d == 3
    return [
        dict(name="cobb_douglas", expr="1.5*x0**0.3*x1**0.5" + ("*x2**0.2" if third else ""), listed=True, kind="level"),
        dict(name="cd_logs", expr="1.0 + 0.8*log(x0) + 1.2*log(x1)" + (" + 0.6*log(x2)" if third else ""), listed=True, kind="log"),
        dict(name="ces", expr=("(0.5*x0**0.5 + 0.3*x1**0.5 + 0.2*x2**0.5)**1.6" if third else "(0.6*x0**0.5 + 0.4*x1**0.5)**1.6"),
             listed=True, kind="level"),
        dict(name="addpower", expr="0.5 + 1.2*x0**0.6 + 0.8*x1**0.4" + (" + 0.6*x2**0.5" if third else ""), listed=True, kind="level"),
        dict(name="translog1", expr="1.0 + 0.8*log(x0) + 0.6*log(x1) + 0.25*log(x0)*log(x1)" + (" + 0.5*log(x2)" if third else ""),
             listed=d == 2, kind="log", note="one interaction; for d = 3 the listed translog_cross has all three, so the law is nested, not listed"),
        dict(name="leontief", expr="1.0 + 1.2*log(x0) - 1.2*Max(log(x0/x1) - 0.4, 0)" + (" + 0.5*log(x2)" if third else ""),
             listed=False, kind="log", note="log of min(A x0^b, B x1^b), i.e. Leontief in logs"),
        dict(name="satpower", expr="3.0*x0/(1.2 + x0)*x1**0.4" + ("*x2**0.3" if third else ""), listed=False, kind="level",
             note="Michaelis-Menten in one input times a power of the others"),
        dict(name="loglin", expr="2.0*log(1 + 1.5*x0 + 0.8*x1" + (" + 0.5*x2)" if third else ")"), listed=False, kind="level",
             tree=4 + third, note="log of a linear aggregate"),
    ]


def out_laws(d: int, seed: int = 20270101, per_family: int = 1) -> list[dict]:
    """Laws outside the class, with t_j = log x_j, drawn with a generator (the seed here is a placeholder for the
    trial) and then scaled to the sd TARGET_SD on a reference sample of the design. Families:
      wave    sum_j [a_j t_j + b_j sin(w_j t_j + phi_j)]                         additive
      step    sum_j [a_j t_j + b_j atan(s_j (t_j - c_j))]                        additive
      bump    sum_j [a_j t_j + b_j cos(w_j t_j + phi_j) / (1 + (t_j - c_j)^2)]   additive
      xstep   sum_j a_j t_j + b atan(s_0 (t_0 - c_0)) atan(s_1 (t_1 - c_1))      an interaction (d >= 2)
      iwave   a i + b sin(w i + phi), i = sum_j t_j / sqrt(d)                    a wave in an index (d >= 2)
    The ranges are those of the families wave, step and bump of `phase18.out_laws` for one regressor."""
    rng = np.random.default_rng([seed, d])
    sign = lambda: float(rng.choice([-1.0, 1.0]))  # noqa: E731
    out = []
    for i in range(per_family):
        terms = [f"{rng.uniform(0.5, 1.5):.3f}*{_t(j)} + {sign() * rng.uniform(0.5, 1.2):.3f}*sin({rng.uniform(0.8, 2.4):.3f}*{_t(j)} + {rng.uniform(0, 2 * np.pi):.3f})"
                 for j in range(d)]
        out.append(dict(name=f"wave_{i + 1}", family="wave", expr=" + ".join(terms)))
        terms = [f"{rng.uniform(0.3, 1.2):.3f}*{_t(j)} + {sign() * rng.uniform(0.4, 1.2):.3f}*atan({rng.uniform(1.5, 5.0):.3f}*({_t(j)} - {rng.uniform(-1.5, 1.5):.3f}))"
                 for j in range(d)]
        out.append(dict(name=f"step_{i + 1}", family="step", expr=" + ".join(terms)))
        terms = [f"{rng.uniform(0.5, 1.5):.3f}*{_t(j)} + {sign() * rng.uniform(0.5, 1.5):.3f}*cos({rng.uniform(1.0, 4.0):.3f}*{_t(j)} + {rng.uniform(0, 2 * np.pi):.3f})"
                 f"/(1 + ({_t(j)} - {rng.uniform(-1.0, 1.0):.3f})**2)" for j in range(d)]
        out.append(dict(name=f"bump_{i + 1}", family="bump", expr=" + ".join(terms)))
        if d >= 2:
            lin = " + ".join(f"{rng.uniform(0.3, 1.0):.3f}*{_t(j)}" for j in range(d))
            prod = "*".join(f"atan({rng.uniform(1.5, 5.0):.3f}*({_t(j)} - {rng.uniform(-1.0, 1.0):.3f}))" for j in range(2))
            out.append(dict(name=f"xstep_{i + 1}", family="xstep", expr=f"{lin} + {sign() * rng.uniform(1.0, 2.0):.3f}*{prod}"))
            idx = "(" + " + ".join(_t(j) for j in range(d)) + f")/{np.sqrt(d):.4f}"
            out.append(dict(name=f"iwave_{i + 1}", family="iwave",
                            expr=f"{rng.uniform(0.5, 1.5):.3f}*{idx} + {sign() * rng.uniform(0.5, 1.2):.3f}*sin({rng.uniform(0.8, 2.4):.3f}*{idx} + {rng.uniform(0, 2 * np.pi):.3f})"))
    X = reference_X(d)
    for l in out:
        sd = float(make_law("tmp", d, l["expr"])(X).std())
        l.update(expr=f"{TARGET_SD / sd:.4f}*({l['expr']})", kind="log", listed=False, group="out", raw_sd=sd)
    return out


def reference_X(d: int, n: int = REF_N) -> np.ndarray:
    """A sample of the regressors of the design, with its own hashed seed; used to scale and to screen laws only."""
    dummy = make_law("reference", d, " + ".join(f"1.5*x{j}" for j in range(d)))
    return simulate_multi(dummy, n, 0, tag="phase25-reference").X


def all_laws(d: int) -> dict[str, dict]:
    ls = [dict(l, group="in") for l in in_laws(d)] + out_laws(d)
    return {l["name"]: l for l in ls}


def get_law(d: int, name: str) -> tuple[Law, dict]:
    l = all_laws(d)[name]
    return make_law(name, d, l["expr"], l.get("tree")), l


# ------------------------------------------------------------------ random laws of the grammar, for d regressors


def tree_multi(rng: np.random.Generator, depth: int, d: int) -> str:
    """`phase12._tree` with a leaf that is one of the d regressors with equal probability."""
    if depth == 0 or rng.random() < 0.3:
        if rng.random() < 0.55:
            return f"x{int(rng.integers(d))}"
        while True:
            c = round(float(rng.uniform(0.3, 3.0)), 1)
            if c != 1.0:
                return f"({'-' if rng.random() < 0.3 else ''}{c:.1f})"
    if rng.random() < 0.3:
        return f"{rng.choice(['log', 'exp'])}({tree_multi(rng, depth - 1, d)})"
    op = rng.choice(["+", "-", "*", "/", "**"], p=[0.22, 0.22, 0.22, 0.22, 0.12])
    return f"({tree_multi(rng, depth - 1, d)}) {op} ({tree_multi(rng, depth - 1, d)})"


def admissible_multi(text: str, d: int, X: np.ndarray, kept: list[Law]) -> tuple[bool, str]:
    """The screen of `phase12._admissible` for d regressors: every regressor appears; 2 to 2 + d constants; at most
    15 nodes; finite on the reference sample with an sd between 0.3 and 6; not affine in x (R^2 of the linear
    regression below 0.999); constants locally identified; not the form of a template of `templates_for(d)` nor of
    a law of `kept`."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            e = sp.sympify(text)
        except Exception:
            return False, "not parsed"
        if {s.name for s in e.free_symbols} != {f"x{j}" for j in range(d)} or e.has(sp.zoo, sp.nan, sp.oo, sp.I):
            return False, "regressors"
        f = parametrize(e, d)
        if not 2 <= f.n_constants <= 2 + d:
            return False, "constants"
        if n_nodes(e) > 15:
            return False, "size"
        v = f(X)
        if not np.all(np.isfinite(v)):
            return False, "not finite"
        if not 0.3 <= v.std() <= 6.0:
            return False, "scale"
        D = np.column_stack([np.ones(len(X)), X])
        res = v - D @ np.linalg.lstsq(D, v, rcond=None)[0]
        if 1 - res.var() / v.var() >= 0.999:
            return False, "affine"
        h, p = 1e-5, f.n_constants
        jac = np.column_stack([(f(X, f.values + h * np.eye(p)[j]) - f(X, f.values - h * np.eye(p)[j])) / (2 * h) for j in range(p)])
        if not np.all(np.isfinite(jac)):
            return False, "jacobian"
        sv = np.linalg.svd(jac / np.linalg.norm(jac, axis=0).clip(1e-12), compute_uv=False)
        if sv[-1] / sv[0] < 1e-3:
            return False, "constants not identified"
        law = make_law("tmp", d, str(e))
        Xs = X[:2000]
        for name, t in templates_for(d).items():
            if form_recovered(t, law, Xs).rel_error < 1e-4:
                return False, f"template {name}"
        for k in kept:
            if form_recovered(str(e), k, Xs).rel_error < 1e-4 or form_recovered(str(k.expr), law, Xs).rel_error < 1e-4:
                return False, f"form of {k.name}"
    return True, "kept"


def draw_random_laws(d: int, count: int, seed: int, max_tries: int = 20000) -> tuple[list[dict], dict]:
    rng = np.random.default_rng([seed, d])
    X = reference_X(d)
    kept, laws, reasons, tried = [], [], {}, 0
    while len(laws) < count and tried < max_tries:
        tried += 1
        text = tree_multi(rng, 3, d)
        ok, why = admissible_multi(text, d, X, kept)
        reasons[why] = reasons.get(why, 0) + 1
        if ok:
            e = str(sp.sympify(text))
            law = make_law(f"g{len(laws) + 1:02d}", d, e)
            kept.append(law)
            laws.append(dict(name=law.name, expr=e, drawn=text, constants=law.n_constants, nodes=n_nodes(e), sd=float(law(X).std()), draw=tried))
    return laws, dict(tried=tried, reasons=reasons)


# ------------------------------------------------------------------ the search


def search_front(X: np.ndarray, y: np.ndarray, maxsize: int, niterations: int = NITERATIONS, **kw) -> dict:
    from symiv.search import pareto_front, plain_regressor

    model = plain_regressor(niterations=niterations, maxsize=maxsize, temp_equation_file=True, **kw)
    model.fit(X, y)
    exprs, cx = pareto_front(model)
    return dict(exprs=[str(e) for e in exprs], complexity=cx, pick=str(model.sympy()))


# ------------------------------------------------------------------ scoring, selection, report


def canon(e) -> str:
    return str(sp.sympify(e))


def score_sample(s, fronts: list[list[str]], index: int, recovery: bool, report_sets=("p3",)) -> dict:
    """Refit of every candidate once, the selections of the candidate sets, the report and the check of those of
    `report_sets`. Sets: p3 (three fronts and the templates: the procedure), c1 (the first front and the templates),
    b (the templates alone), s3 (the three fronts without the templates)."""
    X, y, d = s.X, s.y, s.X.shape[1]
    t0 = time.time()
    crit = multi_criterion(s.Z)
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    out = dict(K=crit.K, weight_rank=int(np.linalg.matrix_rank(W)), secs={})
    out["secs"]["pilot"] = time.time() - t0
    sources: dict[str, set] = {}
    for g, exprs in enumerate(fronts):
        for e in exprs:
            sources.setdefault(canon(e), set()).add(f"s{g + 1}")
    for name, e in templates_for(d).items():
        sources.setdefault(canon(e), set()).add("templates")
    cands, fitted, t_refit, t_rec = {}, {}, 0.0, 0.0
    for expr, src in sources.items():
        t = time.time()
        try:
            c = score(expr, X, y, crit, n_starts=4, seed=index, weight=W, structure=selection.STRUCTURE)
            rec = dict(expr=expr, p=c.n_constants, nodes=n_nodes(expr), J=float(c.fit.J), score=float(c.mmsc), sets=sorted(src))
            fitted[expr] = str(c.fitted_expr)
        except Exception as ex:  # a candidate that cannot be scored is counted, not fatal
            rec = dict(expr=expr, p=-1, nodes=n_nodes(expr), J=float("inf"), score=float("inf"), sets=sorted(src), failed=repr(ex))
        rec["secs"] = time.time() - t
        t_refit += rec["secs"]
        if recovery and np.isfinite(rec["score"]):
            t = time.time()
            rr = form_recovered(expr, s.law, X)
            rec.update(recovered=bool(rr.recovered), exact=bool(rr.rel_error < 1e-4))
            t_rec += time.time() - t
        cands[expr] = rec
    out["secs"].update(refit=t_refit, recovery=t_rec)
    out["n_candidates"] = len(cands)
    out["n_not_finite"] = sum(not np.isfinite(c["score"]) for c in cands.values())
    members = {"p3": {"s1", "s2", "s3", "templates"}, "c1": {"s1", "templates"}, "b": {"templates"}, "s3": {"s1", "s2", "s3"}}
    out["sets"] = {}
    for name, m in members.items():
        pool = [c for c in cands.values() if m & set(c["sets"])]
        if not pool:
            continue
        best = min(pool, key=lambda c: (c["score"], c["p"], c["nodes"]))
        st = dict(n_candidates=len(pool), found=best["expr"], expr=fitted.get(best["expr"]), origin=best["sets"], p=best["p"], nodes=best["nodes"],
                  J=best["J"], score=best["score"])
        if recovery:
            st.update(coverage=any(c.get("exact", False) for c in pool), recovered=best.get("recovered", False), exact=best.get("exact", False))
        if name in report_sets and st["expr"] is not None:
            t = time.time()
            try:
                rep = identification_report(st["expr"], [c["expr"] for c in pool], X, y, crit, seed=index)
                st.update(verdict=rep.verdict, S_selected=rep.S_selected, critical=rep.critical, max_distance=rep.max_distance,
                          n_in_set=sum(ch.in_set for ch in rep.candidates), first_stage_F=rep.first_stage.F)
            except Exception:
                st["report_error"] = traceback.format_exc()
            st["report_secs"] = time.time() - t
            t = time.time()
            try:
                st["check"] = control_function_deviation_multi(parametrize(st["expr"], d), X, y, s.Z)
                st["amended"] = bool(st.get("verdict") == "identified" and st["check"]["dev"] <= THRESHOLD)
            except Exception:
                st["check_error"] = traceback.format_exc()
            st["check_secs"] = time.time() - t
        out["sets"][name] = st
    # the true form with its constants estimated by the same refit: the floor of the procedure (laws inside the class)
    if recovery:
        t = time.time()
        c = score(str(s.law.expr), X, y, crit, n_starts=4, seed=index, weight=W, structure=selection.STRUCTURE)
        out["oracle"] = dict(expr=str(c.fitted_expr), J=float(c.fit.J), score=float(c.mmsc), p=c.n_constants, nodes=n_nodes(str(s.law.expr)))
        out["secs"]["oracle"] = time.time() - t
    return out


# ------------------------------------------------------------------ baselines


def baseline_fits(d: int) -> dict:
    """Name -> fit(X, y, Z, crit, seed) returning a function of X."""
    fits = {
        "sieve_add": lambda X, y, Z, crit, seed: B.fit_sieve_additive(X, y, crit, seed=seed),
        "pen_add": lambda X, y, Z, crit, seed: B.fit_sieve_penalized(X, y, crit, "additive", seed=seed),
        "kiv": lambda X, y, Z, crit, seed: B.fit_kiv_tuned_multi(X, y, Z, seed=seed),
        "rkhs": lambda X, y, Z, crit, seed: B.fit_rkhs_minimax_multi(X, y, Z, seed=seed),
        "cf": lambda X, y, Z, crit, seed: B.fit_control_function(X, y, crit, seed=seed),
        "loglin": lambda X, y, Z, crit, seed: B.fit_2sls_loglinear(X, y, crit),
        "translog": lambda X, y, Z, crit, seed: B.fit_2sls_translog(X, y, crit),
    }
    if d > 1:
        fits["sieve_tensor"] = lambda X, y, Z, crit, seed: B.fit_sieve_tensor(X, y, crit, seed=seed)
        fits["pen_tensor"] = lambda X, y, Z, crit, seed: B.fit_sieve_penalized(X, y, crit, "tensor", seed=seed)
        fits["sieve_poly"] = lambda X, y, Z, crit, seed: fit_sieve_iv(X, y, crit, seed=seed)
    else:
        def pen_p14(X, y, Z, crit, seed):
            import phase14

            return phase14.fit_penalized_sieve(X, y, crit)[0]

        fits["pen_p14"] = pen_p14  # the penalized sieve of the paper's evaluations (one regressor)
        fits["sieve_p14"] = lambda X, y, Z, crit, seed: fit_sieve_iv(X, y, crit, seed=seed)  # the cross-validated sieve of the paper
    return fits


def formula_function(expr: str, d: int):
    f = parametrize(expr, d)
    return lambda Xn: f(Xn)


def analyse_sample(s, fresh, scored: dict | None, kind: str, index: int, picks: dict | None = None) -> dict:
    """Errors of every estimator on one sample: the selected formulas of the candidate sets, the oracle fit, the
    formula PySR picks in the first search (`sr`: symbolic regression without instruments), and the baselines."""
    d = s.X.shape[1]
    crit = multi_criterion(s.Z)
    est, secs, info, errors = {}, {}, {}, {}
    formulas = {}
    if scored:
        formulas.update({name: st["expr"] for name, st in scored["sets"].items() if st.get("expr")})
        if "oracle" in scored:
            formulas["oracle"] = scored["oracle"]["expr"]
    formulas.update(picks or {})
    for name, expr in formulas.items():
        try:
            est[name] = multi_errors(formula_function(expr, d), s.law, s.X, fresh.X, kind)
        except Exception:
            errors[name] = traceback.format_exc()
    for name, fit in baseline_fits(d).items():
        t = time.time()
        try:
            g = fit(s.X, s.y, s.Z, crit, index)
            secs[name] = time.time() - t
            est[name] = multi_errors(g, s.law, s.X, fresh.X, kind)
            if hasattr(g, "info"):
                info[name] = {k: v for k, v in g.info.items() if k != "halves"} | ({"halves": g.info["halves"]} if "halves" in g.info else {})
        except Exception:
            secs[name] = time.time() - t
            errors[name] = traceback.format_exc()
    return dict(est=est, baseline_secs=secs, baseline_info=info, estimator_errors=errors)


def draw(law: Law, n: int, index: int, cell: str):
    return simulate_multi(law, n, index, cell), simulate_multi(law, n, index, cell, purpose="fresh")

