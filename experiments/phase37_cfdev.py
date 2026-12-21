"""Phase 37, DEVELOPMENT (post hoc): baselines that use the control function, a test of the condition, intervals for the
spline, on the samples of Phase 37.

Everything here is computed after the results of Phase 37 were known, on its samples (regenerated from their seeds, with the
saved fronts of its searches and the library forms of its run records; no search is run). Nothing it finds is evidence for a
rule it suggests: it decides what a later evaluation, specified before its samples are drawn, should test. No record of
Phase 37 is changed; experiments/phase37.py and the modules it uses are not edited.

    python experiments/phase37_cfdev.py --part run --workers 3 [--limit N]   # resumable -> phase37/cfdev/records.jsonl
    python experiments/phase37_cfdev.py --part report                         # -> phase37/cfdev/report.md

Per sample (the 971 samples of Phase 37 with a formula record):

  refit     `fit_formula` again with the saved fronts and library forms and the seed of Phase 37 (as `phase37.formula_task`);
            `same`: whether it selects the formula of the record (it should: nothing is random given the fronts).
  tl, cd    the translog and the Cobb-Douglas regression (y on 1, log x_j and, for the translog, log x_i log x_j, i <= j)
            with the control spline of the procedure (`symiv.pcf.control`): least squares, the part in the logs. The
            textbook parametric control function, against the 2SLS translog and Cobb-Douglas of Phase 37.
  T         the procedure with the templates as its only candidates: among the eight templates estimated by the parametric
            control function, the smallest BIC; the two tests of `symiv.lackfit`; the template if neither rejects, otherwise
            the spline. "T_sel": the template, verdict ignored.
  bma       the average of the candidates' formulas with weights proportional to exp(-(BIC - BIC_min) / 2) (weights below
            1e-6 dropped), over all candidates of the refit.
  naive     a formula that ignores the endogeneity: the 40 library forms that fit y best (the library ranking of the
            procedure, with y in the place of the first step) and the templates, each by nonlinear least squares of y on
            the formula with no control (one start, |c| <= 10, at most 100 evaluations), the smallest BIC.
  lm2       the test LM2 of `symiv.extcf` (products v_j z_k and v_j (z_k^2 - 1) of the first-stage residuals and the
            instruments, added to the first step of the refit): the statistic, its degrees of freedom and p-value. "x2":
            the extended control function of the same module, the first step with the products as extra controls.
  spline intervals
            a pairs bootstrap of the first step: in each of 199 resamples of the rows the instrument basis, the first-stage
            residuals, the bases and the least-squares fit are computed again, with the tuning (J, q) held at the one the
            sample chose; the 2d elasticities of `phase36_inference.functionals` at the points of the sample; the 95%
            percentile interval (none if fewer than 95% of the draws are defined). Holding the tuning fixed ignores its
            variability: an interval that is short for that reason is reported as such.

The report joins these records to those of Phase 37 (`phase37.load`) and describes. Its rules (three-way reports: a formula,
otherwise the spline unless LM2 rejects, otherwise P or x2) are candidates for a later evaluation, not results.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables)

P37.configure()
P26, I = P37.P26, P37.I

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv import extcf, pcf  # noqa: E402
from symiv import library_compose as LIB  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, decide, fit_formula  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.library_screen import prescreen_fast  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.procedure import LIB_TOP, TEMPLATE, Formula, canon  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

OUT = P37.OUT_DIR / "cfdev"
REC = OUT / "records.jsonl"
SPLINE_REPS, MIN_DEFINED, BMA_FLOOR = 199, 0.95, 1e-6
KEYS = ("d", "law", "group", "n", "cell", "index")


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            pass  # a line cut by an interruption
    return out


def num(v) -> list[float]:
    return [float(x) for x in np.atleast_1d(np.asarray(v, dtype=float))]


def linear_cf(X: np.ndarray, y: np.ndarray, ctrl: pcf.Control, translog: bool) -> B.LinearInLogs:
    """y on the translog (or Cobb-Douglas) columns and the centred control columns; the part in the logs."""
    D = B.LinearInLogs.design(X, translog)
    beta = np.linalg.lstsq(np.hstack([D, ctrl.C]), y, rcond=None)[0]
    return B.LinearInLogs(beta[: D.shape[1]], translog)


def cf_fixed(X: np.ndarray, y: np.ndarray, Z: np.ndarray, J: int, q: int) -> B.ControlFunctionFit:
    """The last step of `fit_control_function` with the tuning (J, q) given: no cross-validation."""
    crit = multi_criterion(Z)
    T = np.log(B.as_2d(X))
    A = crit.A
    V = T - A @ (A.T @ T)
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


class Average:
    """A weighted average of formulas."""

    def __init__(self, parts):
        self.parts = parts  # (weight, form, theta)

    def __call__(self, X) -> np.ndarray:
        X = B.as_2d(np.asarray(X, dtype=float))
        return sum(w * form(X, th) for w, form, th in self.parts)


def task(u: dict, library: list[str], expected: str) -> dict:
    out = {k: u[k] for k in KEYS}
    warnings.filterwarnings("ignore")
    secs = {}
    try:
        t0 = t = time.time()
        d = u["d"]
        law, meta = P26.get_law(d, u["law"])
        s, fresh = P37.draw(u)
        X, y, Z = B.as_2d(s.X), np.asarray(s.y, dtype=float), B.as_2d(s.Z)
        n = len(y)
        errs = lambda g: {k: v for k, v in P26.clean(multi_errors(g, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in P37.METRICS}  # noqa: E731
        cache = {c["name"]: c for c in P26.read(P37.cache_file(u, False)) if "error" not in c}
        seed = P37.work_seed(u)
        with np.errstate(all="ignore"):
            fit = fit_formula(s.X, s.y, s.Z, seed=seed, fronts=[cache[g]["exprs"] for g in P26.SRC_C], library=library)
            secs["refit"], t = time.time() - t, time.time()
            crit = multi_criterion(s.Z)
            ctrl = pcf.control(s.X, crit)
            basis = fit.first_step.basis(np.log(X))
            pts = I.make_points(law, meta["kind"], s.X)
            truth = I.functionals(law, pts)[0]
            out.update(same=fit.candidate.expr == expected, reported=fit.reported, truth=num(truth), med_defined=bool(pts["med_defined"]),
                       cf=errs(fit.first_step), tuning=[int(fit.first_step.info["J"]), int(fit.first_step.info["q"])])

            # translog and Cobb-Douglas with the control spline
            out["tl"], out["cd"] = errs(linear_cf(X, y, ctrl, True)), errs(linear_cf(X, y, ctrl, False))

            # the templates only
            tm = [c for c in fit.candidates if TEMPLATE in c.sources and c.theta is not None]
            c = min(tm, key=lambda c: (c.bic, c.n_constants, c.nodes))
            form = parametrize(c.expr, d)
            tt = formula_tests(form, c.theta, s.X, s.y, ctrl, crit, basis, BOUND)
            g = Formula(str(form.expr(c.theta)), d)
            ge = errs(g)
            out["T_sel"], out["T_expr"], out["T_p"] = ge, g.expr, [float(tt.lof_p), float(tt.J_p)]
            out["T_reported"] = decide(tt.lof_p, tt.J_p)
            out["T"] = ge if out["T_reported"] else out["cf"]
            secs["templates"], t = time.time() - t, time.time()

            # the average over the candidates by BIC
            ok = [c for c in fit.candidates if c.theta is not None and np.isfinite(c.bic)]
            b = np.array([c.bic for c in ok])
            w = np.exp(-(b - b.min()) / 2)
            keep = w / w.sum() > BMA_FLOOR
            w = w[keep] / w[keep].sum()
            parts = [(float(wi), parametrize(c.expr, d), np.asarray(c.theta, float)) for wi, c in zip(w, [c for c, k in zip(ok, keep) if k])]
            out["bma"], out["bma_top"], out["bma_k"] = errs(Average(parts)), float(w.max()), int(len(parts))
            secs["bma"], t = time.time() - t, time.time()

            # a formula that ignores the endogeneity
            rank = prescreen_fast if len(LIB.forms(d)) > LIB.STAGE_FROM else LIB.prescreen
            lib_y = [str(r["expr"]) for r in rank(d, s.X, s.y, top=LIB_TOP, seed=seed)]
            exprs = list(dict.fromkeys([canon(e) for e in lib_y] + [canon(e) for e in templates_for(d).values()]))
            none = pcf.Control(np.zeros((n, 0)), np.zeros((n, 0)), ctrl.V)
            best = None
            for e in exprs:
                try:
                    form = parametrize(e, d)
                    f = pcf.fit_pcf(form, s.X, s.y, none, [form.values], bound=BOUND, max_nfev=MAX_NFEV)
                    if f.ok and (best is None or (f.bic, form.n_constants, n_nodes(e)) < best[0]):
                        best = ((f.bic, form.n_constants, n_nodes(e)), form, f.theta)
                except Exception:
                    pass
            g = Formula(str(best[1].expr(best[2])), d)
            out["naive"], out["naive_expr"] = errs(g), g.expr
            secs["naive"], t = time.time() - t, time.time()

            # the test of the condition and the extended control function
            ext = extcf.fit_extended(s.X, s.y, s.Z, crit, cf=fit.first_step)
            out["lm2"] = dict(stat=float(ext.lm2), df=int(ext.df), p=float(ext.pvalue), same=bool(ext.info["first_step_reproduced"]))
            out["x2"] = errs(ext.xcf)
            secs["lm2"], t = time.time() - t, time.time()

            # intervals for the spline
            J, q = out["tuning"]
            again = cf_fixed(X, y, Z, J, q)
            out["cf_fixed_same"] = bool(np.allclose(again.beta, fit.first_step.beta, rtol=1e-8, atol=1e-10))
            est, low = I.functionals(fit.first_step, pts)
            rng = np.random.default_rng(derived_seed("phase37_cfdev/spline", u["index"], u["law"], u["cell"], u["d"], u["n"]))
            draws = np.full((SPLINE_REPS, 2 * d), np.nan)
            for r in range(SPLINE_REPS):
                idx = rng.integers(0, n, n)
                try:
                    gb = cf_fixed(X[idx], y[idx], Z[idx], J, q)
                    v, lw = I.functionals(gb, pts)
                    if not (meta["kind"] == "level" and I.nonpositive(gb, pts)) and np.all(np.isfinite(v)):
                        draws[r] = v
                except Exception:
                    pass
            good = np.all(np.isfinite(draws), axis=1)
            if good.mean() >= MIN_DEFINED:
                lo, hi = np.quantile(draws[good], 0.025, axis=0), np.quantile(draws[good], 0.975, axis=0)
            else:
                lo = hi = np.full(2 * d, np.nan)
            out["S"] = dict(est=num(est), lo=num(lo), hi=num(hi), defined=int(good.sum()), low=bool(low),
                            sd=num(np.std(draws[good], axis=0, ddof=1)) if good.sum() > 1 else num(np.full(2 * d, np.nan)))
            secs["spline_boot"] = time.time() - t
        out["secs"] = secs | dict(total=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def key(r: dict) -> tuple:
    return tuple(r[k] for k in ("d", "law", "n", "cell", "index"))


def part_run(workers: int, limit: int | None, only: list[str] | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    od = P26.out_dir(False)
    formula = {P37.key(r): r for r in P26.read(od / "formula.jsonl") if "error" not in r}
    runs = {P37.key(r): r for r in P26.read(od / "runs.jsonl") if "error" not in r}
    done = {key(r) for r in read(REC) if "error" not in r}
    todo = [u for u in P37.units(False) if P37.key(u) in formula and P37.key(u) not in done]
    if only:
        todo = [u for u in todo if f"d{u['d']}_{u['law']}_{u['cell']}_{u['index']}" in only]
    todo = todo[:limit]
    total, n_done, n_fail, t0, pending = len(todo), 0, 0, time.time(), {}
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do ({len(done)} done), {workers} workers", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    crashed = False
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                k = P37.key(u)
                lib = [c["expr"] for c in runs[k]["cands"] if "lib" in c["src"]]
                pending[pool.submit(task, u, lib, formula[k]["F"]["found"])] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with open(REC, "a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                label = f"d={u['d']} {u['law']} {u['cell']} index={u['index']}"
                if "error" in r:
                    n_fail += 1
                    print(f"{label} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                el = time.time() - t0
                print(f"[{n_done}/{total}] {label} {r['secs']['total']:.0f}s same={r['same']} lm2 p={r['lm2']['p']:.3g}  "
                      f"{el:.0f}s elapsed, about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("run", "report"), required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(part_run(a.workers, a.limit, a.only))
    else:
        from phase37_cfdev_report import report

        report()
