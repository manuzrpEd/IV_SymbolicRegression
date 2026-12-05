"""Rerun of Phase 2 (part "main") and Phase 3 with every Pareto front saved and every selection under both rules.

    python experiments/phase11_rerun.py --part p2 p3 --shard 0 --of 2   # and --shard 1 --of 2, each with
                                                                         # PYTHON_JULIACALL_THREADS=4
    python experiments/phase11_rerun_report.py                           # tables -> experiments/phase11/rerun.md

Phases 2 and 3 selected formulas with the rule in use when they were run (`OLD_RULE`: two-step J, each candidate
with its own efficient weight, BIC, no structure term) and did not save their Pareto fronts, so they could not be
rescored. This script runs the same units again (same seeds, hence the same data; same sample size, instruments,
bound and search budget, all imported from phase2.py and phase3.py) and

- saves every search's candidate list (expression strings, complexities, PySR's pick) under `fronts`;
- applies to each candidate list both selection rules:
    old    `select_mmsc(exprs, X, y, crit, complexities=cx, **OLD_RULE)`, the call Phases 2 and 3 made;
    final  `select_mmsc(strings, X, y, crit, complexities=cx, seed=seed, weight=W, structure=selection.STRUCTURE)`
           with `W = pilot_weight(X, y, crit, kind=selection.WEIGHT)`: Hansen's J with the pilot
           heteroskedasticity-robust weight shared by all candidates, BIC, and the structure term with w = 0.5,
           scored on the saved expression strings with the run's seed for the restarts, as
           phase4_analysis.py and phase9.py score their candidates.

Candidate lists: the one-step (moment-criterion) front, the plain PySR front (selection from plain SR's candidates
by the moment criterion; new here), and in part p3 the fronts distilled from the sieve, KIV and DeepIV curves.
Baselines without a selection among candidates by this rule (oracle IV, wrong-form IV, library IV, the curves,
control-function SR, SRIT-style) are rerun as they were. As in Phase 3, symbolic IV and plain PySR on D1 come from
part p2 and are run in part p3 on D2 only.

Each finished unit is appended to experiments/phase11/rerun-<part>-<shard>.jsonl; rerunning skips finished units
(part p2 retries units that errored, as phase2.py does). The searches pass no random_state, as in Phases 2 and 3,
so the fronts differ from those of the original runs; the report compares the two under the old rule.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent))
import phase2  # noqa: E402
import phase3  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines import fit_kiv, fit_library_iv, fit_sieve_iv, fixed_form_iv, oracle_iv, wrong_forms  # noqa: E402
from symiv.criteria import gmm_criterion  # noqa: E402
from symiv.diagnostics import diagnose  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.gmm import fit_gmm, pilot_weight  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402
from symiv.selection import PENALTIES, mmsc, rerank, select_ls, select_mmsc, structure_term  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase11"
OLD_RULE = phase2.OLD_RULE
assert phase3.OLD_RULE == OLD_RULE == dict(weight=None, structure=0.0)
assert phase2.SEARCH == phase3.SEARCH and phase2.N == phase3.N
assert selection.WEIGHT == "robust" and selection.STRUCTURE == 0.5  # the final rule, as the library defines it
SEARCH, N = phase2.SEARCH, phase2.N
P2_SEEDS = 50  # phase2.py --part main


# ------------------------------------------------------------------ the two rules


def front_record(exprs, complexities, pick, law, X) -> dict:
    """A candidate list as saved in the run record; `recovered`: which candidates have the true form."""
    return dict(
        exprs=[str(e) for e in exprs],
        complexity=[None if c is None else int(c) for c in complexities],
        pick=str(pick),
        recovered=[bool(form_recovered(e, law, X).recovered) for e in exprs],
    )


def select_old(exprs, complexities, X, y, crit, bound=10.0):
    """The rule of Phases 2 and 3, called as they called it."""
    return select_mmsc(exprs, X, y, crit, complexities=complexities, bound=bound, **OLD_RULE)


def select_final(front: dict, X, y, crit, W, seed: int, bound=10.0):
    """The final rule on a saved front: every candidate scored with the pilot weight W, BIC + structure term."""
    return select_mmsc(front["exprs"], X, y, crit, complexities=front["complexity"], bound=bound, seed=seed,
                       weight=W, structure=selection.STRUCTURE)


def outcome_final(best, law, X, y, crit, W, penalty="bic", bound=10.0, tol=1e-8) -> dict:
    """`symiv.diagnostics.diagnose` for the final rule: the true form is scored as the candidates are (same weight W,
    same penalty, its own structure term), and a wrong pick is a search failure when the true form scores lower."""
    true_fit = fit_gmm(law.parametric, X, y, crit, bound=bound, theta0=np.array(law.values), weight=W)
    score_true = (mmsc(true_fit, len(y), penalty) + structure_term(law.expr, X.shape[1], selection.STRUCTURE)
                  if np.isfinite(true_fit.J) else np.inf)
    if form_recovered(best.fitted_expr, law, X).recovered:
        outcome = "success"
    elif score_true < best.mmsc - tol:
        outcome = "search_failure"
    else:
        outcome = "statistical_failure"
    return dict(outcome=outcome, mmsc=best.mmsc, mmsc_true=score_true)


def gap(sel):
    return (sel.candidates[1].mmsc - sel.best.mmsc) if len(sel.candidates) > 1 else None


# ------------------------------------------------------------------ part p2: phase2.py --part main


def run_p2(u: dict) -> dict:
    from symiv.search import fit_symbolic_iv, pareto_front, plain_regressor

    s = simulate("D1", u["law"], n=N, seed=u["seed"], **phase2.SETTINGS[u["setting"]])
    crit = gmm_criterion(s.Z, K=u["K"])
    law, X, y, C = s.law, s.X, s.y, u["C"]
    describe = phase2.describe
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    out = dict(u, n=N, K_used=crit.K, **phase2.SETTINGS[u["setting"]],
               elasticity_true=describe(law.expr, law, X)["elasticity"], fronts={})

    # Plain PySR: its own pick and least-squares selection as in Phase 2, then the moment criterion on its front.
    t = time.time()
    plain = plain_regressor(**SEARCH)
    plain.fit(X, y)
    exprs, cx = pareto_front(plain)
    out["time_plain"] = time.time() - t
    out["fronts"]["plain"] = front_record(exprs, cx, plain.sympy(), law, X)
    out["plain"] = {"pysr_pick": describe(plain.sympy(), law, X)}
    for pen in PENALTIES:
        out["plain"][pen] = describe(select_ls(exprs, X, y, cx, penalty=pen).best.fitted_expr, law, X)
    out["plain"]["mmsc_old"] = describe(select_old(exprs, cx, X, y, crit, C).best.fitted_expr, law, X)
    out["plain"]["mmsc_final"] = describe(select_final(out["fronts"]["plain"], X, y, crit, W, u["seed"], C).best.fitted_expr, law, X)

    form = law.parametric
    oracle = fit_gmm(form, X, y, crit, bound=C, theta0=np.array(law.values))
    oracle_ls = least_squares(lambda t: y - form(X, t), np.array(law.values)).x  # smooth true form: safe
    out["oracle_iv"] = describe(form.expr(oracle.theta), law, X)
    out["oracle_ls"] = describe(form.expr(oracle_ls), law, X)

    # Symbolic IV: the one-step search, then both rules on its front.
    t = time.time()
    model = fit_symbolic_iv(X, y, crit, bound=C, **SEARCH)
    exprs, cx = pareto_front(model)
    out["time_iv"] = time.time() - t
    out["front_size"] = len(exprs)
    out["fronts"]["onestep"] = front_record(exprs, cx, model.sympy(), law, X)

    by_bic = select_old(exprs, cx, X, y, crit, C)
    out["iv"] = {}  # old rule; the record layout of phase2.py
    for pen in PENALTIES:
        sel = by_bic if pen == "bic" else rerank(by_bic, N, pen)
        d = diagnose(sel.best, law, X, y, crit, penalty=pen, bound=C)
        out["iv"][pen] = dict(describe(sel.best.fitted_expr, law, X), outcome=d.outcome, mmsc=d.mmsc_selected,
                              mmsc_true=d.mmsc_true, gap=gap(sel))

    by_bic = select_final(out["fronts"]["onestep"], X, y, crit, W, u["seed"], C)
    out["iv_final"] = {}  # final rule (under HQIC and AIC: the same weight and structure term, another kappa_n)
    for pen in PENALTIES:
        sel = by_bic if pen == "bic" else rerank(by_bic, N, pen)
        out["iv_final"][pen] = dict(describe(sel.best.fitted_expr, law, X),
                                    **outcome_final(sel.best, law, X, y, crit, W, pen, C), gap=gap(sel))
    return out


# ------------------------------------------------------------------ part p3: phase3.py


def run_p3(u: dict, deep_threads: int) -> dict:
    from symiv.baselines.control_function import fit_control_function_sr
    from symiv.baselines.distill import distill
    from symiv.baselines.srit import fit_srit_style
    from symiv.search import fit_symbolic_iv, pareto_front, plain_regressor

    describe_formula, describe_curve = phase3.describe_formula, phase3.describe_curve
    s = simulate(u["design"], u["law"], n=N, seed=u["seed"], **phase3.CELLS[(u["design"], u["setting"])])
    crit = gmm_criterion(s.Z)
    law, X, y = s.law, s.X, s.y
    out = dict(u, n=N, K_used=crit.K, params=s.params, methods={}, fronts={}, errors={})
    methods, fronts = out["methods"], out["fronts"]
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)

    def attempt(name, fn):
        t = time.time()
        try:
            rec = fn()
            if rec is not None:
                methods[name] = dict(rec, time=time.time() - t)
        except Exception:
            out["errors"][name] = traceback.format_exc()

    def final_pick(front_name):
        return select_final(fronts[front_name], X, y, crit, W, u["seed"]).best

    attempt("oracle_iv", lambda: describe_formula(oracle_iv(law, X, y, crit).fitted_expr, law, X))
    for name, form in wrong_forms(law).items():
        attempt(f"wrong_{name}_iv", lambda form=form: describe_formula(fixed_form_iv(form, X, y, crit).fitted_expr, law, X))

    def library():
        fit = fit_library_iv(X, y, crit)
        return dict(describe_formula(fit.candidate.fitted_expr, law, X), terms=fit.terms)

    attempt("library_iv", library)

    npiv = {}

    def curve(name, fit_fn):
        def go():
            npiv[name] = fit_fn()
            return describe_curve(npiv[name], law, X)

        attempt(name, go)

    curve("sieve_iv", lambda: fit_sieve_iv(X, y, crit))
    curve("kiv", lambda: fit_kiv(X, y, s.Z, seed=u["seed"]))
    if u["seed"] < phase3.DEEP_SEEDS:
        from symiv.baselines.deepiv import fit_deepiv

        curve("deepiv", lambda: fit_deepiv(X, y, s.Z, seed=u["seed"], threads=deep_threads))

    for name, f_hat in npiv.items():
        holder = {}

        def run_distill(f_hat=f_hat, name=name, holder=holder):
            d = distill(f_hat, X, y, crit, selection=OLD_RULE, **SEARCH)  # search + the old rule, as in Phase 3
            cands = sorted(d.by_mmsc.candidates, key=lambda c: c.complexity)  # the front, in the search's order
            fronts[f"distill_{name}"] = front_record([c.expr for c in cands], [c.complexity for c in cands], d.pick, law, X)
            holder["d"] = d
            return describe_formula(d.pick, law, X)

        attempt(f"distill_{name}_pick", run_distill)
        if "d" in holder:
            attempt(f"distill_{name}_mmsc", lambda holder=holder: describe_formula(holder["d"].by_mmsc.best.fitted_expr, law, X))
            attempt(f"distill_{name}_mmsc_final", lambda name=name: describe_formula(final_pick(f"distill_{name}").fitted_expr, law, X))

    def control_function():
        fit = fit_control_function_sr(X, y, crit, **SEARCH)
        return dict(describe_formula(fit.f_expr, law, X), g=str(fit.g_expr))

    attempt("control_function_sr", control_function)

    def srit():
        fit = fit_srit_style(X, s.Z, y, seed=u["seed"], **SEARCH)
        return dict(describe_formula(fit.structural_expr, law, X), retained=fit.retained, full_expr=str(fit.expr))

    attempt("srit_style", srit)

    if u["design"] != "D1":  # D1 has these from part p2
        held = {}

        def plain():
            t = time.time()
            model = plain_regressor(**SEARCH)
            model.fit(X, y)
            exprs, cx = pareto_front(model)
            bic = describe_formula(select_ls(exprs, X, y, cx).best.fitted_expr, law, X)
            methods["plain_bic"] = dict(bic, time=time.time() - t)  # same search as PySR's pick
            held["plain"] = (exprs, cx)
            fronts["plain"] = front_record(exprs, cx, model.sympy(), law, X)
            return describe_formula(model.sympy(), law, X)

        def symbolic_iv():
            model = fit_symbolic_iv(X, y, crit, **SEARCH)
            exprs, cx = pareto_front(model)
            fronts["onestep"] = front_record(exprs, cx, model.sympy(), law, X)
            sel = select_old(exprs, cx, X, y, crit)
            d = diagnose(sel.best, law, X, y, crit)
            return dict(describe_formula(sel.best.fitted_expr, law, X), outcome=d.outcome)

        def symbolic_iv_final():
            best = final_pick("onestep")
            return dict(describe_formula(best.fitted_expr, law, X), outcome=outcome_final(best, law, X, y, crit, W)["outcome"])

        attempt("plain_pick", plain)
        if "plain" in fronts:
            attempt("plain_mmsc", lambda: describe_formula(select_old(*held["plain"], X, y, crit).best.fitted_expr, law, X))
            attempt("plain_mmsc_final", lambda: describe_formula(final_pick("plain").fitted_expr, law, X))
        attempt("symbolic_iv_bic", symbolic_iv)
        if "onestep" in fronts:
            attempt("symbolic_iv_final", symbolic_iv_final)
    return out


# ------------------------------------------------------------------ driver


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", nargs="+", choices=["p2", "p3"], default=["p2", "p3"], help="run in order in this process")
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--of", type=int, default=1)
    parser.add_argument("--deep-threads", type=int, default=4)
    parser.add_argument("--limit", type=int, default=None, help="stop each part after this many units (for timing)")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    for part in args.part:
        if part == "p2":
            all_units, key = list(phase2.units("main", P2_SEEDS)), phase2.key
        else:
            all_units, key = list(phase3.units()), phase3.key
        done = {key(r) for f in args.out_dir.glob(f"rerun-{part}-*.jsonl") for r in read(f) if "error" not in r}
        out_file = args.out_dir / f"rerun-{part}-{args.shard}.jsonl"
        todo = [u for i, u in enumerate(all_units) if i % args.of == args.shard and key(u) not in done][: args.limit]
        print(f"{part} shard {args.shard}/{args.of}: {len(todo)} units to do", flush=True)

        for i, u in enumerate(todo, 1):
            t = time.time()
            if part == "p2":
                try:
                    rec = run_p2(u)
                    status = (f"IV old {rec['iv']['bic']['outcome']:<19s} final {rec['iv_final']['bic']['outcome']:<19s} "
                              f"fronts: plain={len(rec['fronts']['plain']['exprs'])} onestep={len(rec['fronts']['onestep']['exprs'])}")
                except Exception:
                    rec = dict(u, error=traceback.format_exc())
                    status = "ERROR " + rec["error"].strip().splitlines()[-1]
                label = f"D1 {u['setting']:7s} {u['law']:5s} seed={u['seed']:2d}"
            else:
                rec = run_p3(u, args.deep_threads)
                status = ("fronts: " + " ".join(f"{g}={len(fr['exprs'])}" for g, fr in rec["fronts"].items())
                          + (f" errors: {sorted(rec['errors'])}" if rec["errors"] else ""))
                label = f"{u['design']} {u['setting']:7s} {u['law']:5s} seed={u['seed']:2d}"
            with out_file.open("a") as f:
                f.write(json.dumps(rec) + "\n")
            print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {part} [{i}/{len(todo)}] {label} {time.time() - t:5.0f}s  {status}", flush=True)
    print("all parts done", flush=True)


if __name__ == "__main__":
    main()
