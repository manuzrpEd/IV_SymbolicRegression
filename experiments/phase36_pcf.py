"""Phase 36 (pcf), EXPLORATORY: a parametric control-function arm on USED samples.

Everything here is computed on samples that earlier phases analysed (the candidate records of Phases 26 and 27 in
phase29/, of Phase 30, of Phase 31 and of Phase 34 Part F), regenerated from their seeds. Nothing it finds is evidence;
it decides what a later pre-registered test on new samples should test. No search is run, no existing file is edited,
no record of an earlier phase is changed.

    python experiments/phase36_pcf.py --part run --workers 2      # -> phase36/pcf/pcf.jsonl (resumable, one line per sample)
    python experiments/phase36_pcf.py --part report               # -> phase36/pcf/exploratory.md
    --limit N [--out trial.jsonl]: N samples spread evenly over the samples still to do (timing, trials)

The estimator (`symiv.pcf`): for every candidate form f_s(x; theta) of P in the record of a sample,

    y = f_s(X; theta) + sum_j g_j(v_j) + e

by nonlinear least squares, with v the first-stage residuals of log x on P's instrument matrix and g_j the spline of
P's first step in v_j (4 centred columns per regressor), the control part projected out, |theta_j| <= 10 (P's bound; P
trims no observation and neither does this). Starts: the GMM-refitted constants of the record and the constants as
proposed (fitted to the first-step spline by the library or the search); the lower RSS is kept. When the two strings
do not parse to one parametric form (SymPy orders the terms by the values of the constants) each is fitted from its
own constants and the lower RSS is kept; when the refitted string has lost a constant only the proposed one is used.
Each start has at most MAX_NFEV = 100 function evaluations (SciPy's default is 100 per constant; a few candidates crawl
to it and take most of the time): a start that stops there keeps the RSS it reached, and the candidate is marked
`capped`.

    BIC  = n ln(RSS/n) + p ln n                       p: the constants of the formula as the record counts them
    BICn = BIC + 0.5 nodes ln(9 + d)                  P's node term

Per sample (`run_task`), with the checks that the sample is the one of the record (the sd and the error of the
control-function spline refitted here equal those of the record; the J of every candidate at its refitted constants,
recomputed here with P's instrument matrix and P's pilot weight, equals the recorded J):
  per candidate, in the order of the record: rss, the function, derivative and elasticity error of the estimate
      (`symiv.metrics_multi.multi_errors`), J_pcf = |W A'(y - f_s(X; theta_pcf))|^2 with A the orthonormal instrument
      matrix of `multi_criterion(Z)` and W the pilot robust weight of P (`symiv.gmm.pilot_weight`), i.e. the statistic
      P minimises, evaluated at the control-function constants; dist_cf, the RMS distance of the estimate from the
      spline in sd of the spline; d_gmm, its RMS distance from the same form at its GMM constants, in sd of the spline
  the selections (BIC and BICn, over all candidates and over the listed ones, src lib or T): the formula, all errors,
      LM2p (the test LM2 of `symiv.extcf` in the parametric regression: n R^2 of its residual on the products
      v_j z_k and v_j (z_k^2 - 1) residualised on the gradient of f in theta and the control columns; df 2 d q), and
      the same form refitted with those products among the controls (pcfx)
  the oracle (the true form, from the true constants and from the GMM oracle's), the same quantities
  LM2 of `symiv.extcf.fit_extended` and the errors of the extended control function x2.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase26 as P26  # noqa: E402  (first: sets the thread variables before NumPy loads; loads no PySR/Julia)

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv import extcf, pcf, selection  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

HERE = Path(__file__).parent
OUT = HERE / "phase36" / "pcf"
RECORDS = OUT / "pcf.jsonl"
SOURCES = {29: HERE / "phase29" / "candidates.jsonl", 30: HERE / "phase30" / "candidates.jsonl", 31: HERE / "phase31" / "candidates.jsonl",
           34: HERE / "phase34" / "candidates.jsonl"}
HET = {"het25": 0.25, "het50": 0.5}
LISTED = {"lib", "T"}
METRICS = ("error", "fresh", "deriv", "elast_rms", "elast_med")
SELECTIONS = ("bic", "bic_listed", "bicn", "bicn_listed")
MAX_NFEV = 100


def key(r: dict) -> tuple:
    return (r["phase"], r["d"], r["law"], r["n"], r["cell"], r["index"], r.get("pi"))


def open_records(path: Path):
    return open(path, encoding="utf-8") if path.exists() else gzip.open(str(path) + ".gz", "rt", encoding="utf-8")


def draw_spec(u: dict) -> tuple[str, str, dict]:
    """(seed tag, cell of `simulate_multi`, design parameters) of a sample, as the phase that drew it."""
    ph, pi, cell = u["phase"], u.get("pi"), u["cell"]
    if ph == 26:
        return "phase26", cell, {}
    if ph == 27:
        return f"phase27-pi{pi:g}", cell, {"pi": pi}
    if ph == 30:
        return ("phase30", cell, {}) if pi is None else (f"phase30-pi{pi:g}", cell, {"pi": pi})
    if ph == 31:
        return "phase31", cell, {}
    if ph == 34:
        return (f"phase34-F-{cell}", "hom", {}) if cell == "hom" else (f"phase34-F-{cell}", "het", {"het": HET[cell]})
    raise ValueError(ph)


def priority(u: dict) -> int:
    """0: Phase 26, homoskedastic, group A; 1: groups B and C there; 2: Phase 27; 3: every heteroskedastic cell
    (Phases 26, 31 and the cells het50 and het25 of Phase 34 Part F); 4: Phase 30 and the homoskedastic cell of Phase 34
    Part F (left out of the run of this exploration to keep it near three hours)."""
    ph = u["phase"]
    if ph == 34 and u["cell"] == "hom":
        return 4
    if ph == 26 and u["cell"] == "hom":
        return 0 if u["group"] == "A" else 1
    if ph == 27:
        return 2
    if ph in (26, 31, 34):
        return 3
    return 4


def light_units() -> list[dict]:
    us = {}
    for ph, path in SOURCES.items():
        with open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r:
                    continue
                u = {k: r.get(k) for k in ("phase", "d", "law", "group", "n", "cell", "index", "pi", "work_seed", "sd_cf", "K", "kind")}
                u["err_cf"] = r["cf"]["error"]
                o = r.get("oracle") or {}
                u["oracle"] = dict(expr=o.get("expr"), nodes=o.get("nodes"), p=o.get("p")) if o.get("expr") else None
                u["cands"] = [dict(expr=c["expr"], fitted=c.get("fitted"), p=c["p"], nodes=c["nodes"], J=c["J"], score=c["score"],
                                   listed=bool(LISTED & set(c["src"]))) for c in r["cands"]]
                us[key(r)] = u
    out = list(us.values())
    out.sort(key=lambda u: (priority(u), u["index"]))  # stable: within a priority the seed indices are the outer loop
    return out


# ------------------------------------------------------------------ one sample


def _r(x, sig: int = 10):
    """A float rounded to `sig` significant digits for the record (None for nan)."""
    if x is None:
        return None
    x = float(x)
    if math.isnan(x):
        return None
    return float(f"{x:.{sig}g}") if math.isfinite(x) else x


def _fin(x) -> bool:
    return x is not None and math.isfinite(float(x))


def lm2_par(form, theta, X, y, ctrl, Pr) -> float:
    """LM2 in the parametric control-function regression (module docstring)."""
    n = len(y)
    f = form(X, theta)
    r = ctrl.M(y - f)
    cols = []
    for j in range(len(theta)):
        h = 1e-6 * (1.0 + abs(theta[j]))
        e = np.zeros(len(theta))
        e[j] = h
        g = (form(X, theta + e) - form(X, theta - e)) / (2 * h)
        if np.all(np.isfinite(g)):
            cols.append(g)
    D = np.column_stack(cols + [ctrl.C]) if cols else ctrl.C
    Wp = Pr - D @ np.linalg.lstsq(D, Pr, rcond=None)[0]
    rc = r - r.mean()
    fit = Wp @ np.linalg.lstsq(Wp, rc, rcond=None)[0]
    return float(n * (fit @ fit) / (rc @ rc))


def run_task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in ("phase", "d", "law", "group", "n", "cell", "index", "pi")}
    try:
        t0 = time.time()
        d, n = u["d"], u["n"]
        law, meta = P26.get_law(d, u["law"])
        kind = meta["kind"]
        tag, cell, par = draw_spec(u)
        s = simulate_multi(law, n, u["index"], cell, tag=tag, **par)
        fresh = simulate_multi(law, n, u["index"], cell, purpose="fresh", tag=tag, **par)
        X, y, Z = s.X, s.y, s.Z
        crit = multi_criterion(Z)
        A = crit.A
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        ws = u["work_seed"]
        ext = extcf.fit_extended(X, y, Z, crit, seed=ws)
        cf = ext.cf
        v_cf = np.asarray(cf(X), float)
        sd_cf = float(v_cf.std())

        law_fn = law.parametric  # the law with its compiled function kept (Law.__call__ compiles it at every call)

        def errs(g) -> dict:
            m = P26.clean(multi_errors(g, law_fn, X, fresh.X, kind))
            return {k: _r(m.get(k)) for k in METRICS}

        def jstat(v) -> float:
            m = W @ (A.T @ (y - v))
            return float(m @ m)

        e_cf = errs(cf)
        e_x2 = errs(ext.xcf)
        out.update(K=int(A.shape[1]), seed_text=s.params["seed_text"], sd_cf=sd_cf, cf=e_cf, x2=e_x2, lm2=ext.lm2, lm2_df=ext.df, lm2_p=ext.pvalue,
                   sd_ok=bool(abs(sd_cf - u["sd_cf"]) <= 1e-9 * abs(u["sd_cf"])),
                   err_ok=bool(abs(e_cf["error"] - u["err_cf"]) <= 1e-6 * max(1e-12, abs(u["err_cf"]))),
                   J_cf=jstat(v_cf), J_x2=jstat(np.asarray(ext.xcf(X), float)))
        ctrl = pcf.control(X, crit)
        ctrlx = pcf.control(X, crit, Z, extended=True)
        Pr = extcf.products(ctrl.V, Z)
        out["k_ctrl"], out["k_ctrlx"] = ctrl.k, ctrlx.k
        t_setup = time.time() - t0

        cols = {k: [] for k in ("ok", "rss", "error", "deriv", "elast_rms", "J_pcf", "dist_cf", "d_gmm", "start", "src_form", "theta", "rss_starts", "capped")}
        fits = []  # (form, theta) per candidate, for the selections
        j_dev, n_j, n_lost, n_other_form, t_fit, t_err = 0.0, 0, 0, 0, 0.0, 0.0
        for c in u["cands"]:
            row = dict(ok=False, rss=None, error=None, deriv=None, elast_rms=None, J_pcf=None, dist_cf=None, d_gmm=None, start=None, src_form=None,
                       theta=None, rss_starts=None, capped=None)
            fit_c = None
            if c["fitted"] is not None and _fin(c["score"]):
                try:
                    t = time.time()
                    p = c["p"]
                    F, E = parametrize(c["fitted"], d), parametrize(c["expr"], d)
                    v_gmm = F(X)
                    if np.all(np.isfinite(v_gmm)) and _fin(c["J"]):
                        j_dev = max(j_dev, abs(jstat(v_gmm) - c["J"]) / max(1e-9, abs(c["J"])))
                        n_j += 1
                    best, form, src = None, None, None
                    if F.n_constants == p:
                        same = E.n_constants == p and F.form == E.form
                        best, form, src = pcf.fit_pcf(F, X, y, ctrl, [F.values] + ([E.values] if same else []), max_nfev=MAX_NFEV), F, "fitted"
                        if not same and E.n_constants == p:
                            n_other_form += 1
                            alt = pcf.fit_pcf(E, X, y, ctrl, [E.values], max_nfev=MAX_NFEV)
                            best.rss_starts = best.rss_starts + alt.rss_starts
                            if alt.rss < best.rss:
                                alt.rss_starts, alt.start = best.rss_starts, 1
                                best, form, src = alt, E, "expr"
                    elif E.n_constants == p:
                        n_lost += 1
                        best, form, src = pcf.fit_pcf(E, X, y, ctrl, [E.values], max_nfev=MAX_NFEV), E, "expr"
                    t_fit += time.time() - t
                    if best is not None and best.ok:
                        t = time.time()
                        th = best.theta
                        v = form(X, th)
                        m = errs(lambda Xn, form=form, th=th: form(Xn, th))
                        t_err += time.time() - t
                        row.update(ok=True, rss=_r(best.rss, 12), error=m["error"], deriv=m["deriv"], elast_rms=m["elast_rms"], J_pcf=_r(jstat(v)),
                                   dist_cf=_r(np.sqrt(np.mean((v - v_cf) ** 2)) / sd_cf),
                                   d_gmm=_r(np.sqrt(np.mean((v - v_gmm) ** 2)) / sd_cf) if np.all(np.isfinite(v_gmm)) else None,
                                   start=best.start, src_form=src, theta=[_r(x, 12) for x in th], rss_starts=[_r(x, 12) for x in best.rss_starts], capped=best.capped)
                        fit_c = (form, th, m)
                except Exception:
                    row["exc"] = traceback.format_exc().strip().splitlines()[-1][:200]
            fits.append(fit_c)
            for k in cols:
                cols[k].append(row[k])
            if "exc" in row:
                out.setdefault("cand_errors", []).append(row["exc"])
        out.update(cands=cols, n_cands=len(u["cands"]), n_ok=int(sum(cols["ok"])), n_capped=int(sum(bool(x) for x in cols["capped"])), max_nfev=MAX_NFEV, J_dev=j_dev, n_J=n_j, n_lost_constant=n_lost, n_other_form=n_other_form)

        def extras(form, th, m=None) -> dict:
            """Everything recorded for a selected form (or the oracle) at its control-function constants."""
            v = form(X, th)
            e = dict(expr=str(form.expr(th)), **(m or errs(lambda Xn: form(Xn, th))), J_pcf=jstat(v), dist_cf=float(np.sqrt(np.mean((v - v_cf) ** 2)) / sd_cf))
            try:
                e["lm2p"] = lm2_par(form, th, X, y, ctrl, Pr)
            except Exception:
                e["lm2p"] = None
            try:
                fx = pcf.fit_pcf(form, X, y, ctrlx, [th], max_nfev=4 * MAX_NFEV)
                if fx.ok:
                    mx = errs(lambda Xn: form(Xn, fx.theta))
                    e["x"] = dict(rss=fx.rss, **mx, J_pcf=jstat(form(X, fx.theta)), theta=[float(t_) for t_ in fx.theta])
            except Exception:
                e["x_exc"] = traceback.format_exc().strip().splitlines()[-1][:200]
            return e

        # the selections
        t = time.time()
        ok = [j for j, f in enumerate(fits) if f is not None]
        lnn = math.log(n)
        sel = {}
        for name in SELECTIONS:
            pool = [j for j in ok if (not name.endswith("listed")) or u["cands"][j]["listed"]]
            if not pool:
                continue

            def crit_of(j):
                c = u["cands"][j]
                b = n * math.log(cols["rss"][j] / n) + c["p"] * lnn
                return (b + (pcf.node_term(c["nodes"], d) if name.startswith("bicn") else 0.0), c["p"], c["nodes"], j)

            sel[name] = min(pool, key=crit_of)
        done = {}
        out["sel"] = {}
        for name, j in sel.items():
            if j not in done:
                done[j] = extras(*fits[j])
            out["sel"][name] = dict(j=j, **done[j])
        # the oracle
        if u["oracle"] is not None:
            try:
                O = parametrize(str(law.expr), d)
                G = parametrize(u["oracle"]["expr"], d)
                starts = [O.values] + ([G.values] if G.n_constants == O.n_constants and G.form == O.form else [])
                fo = pcf.fit_pcf(O, X, y, ctrl, starts, max_nfev=4 * MAX_NFEV)
                if fo.ok:
                    out["oracle"] = dict(rss=fo.rss, p=O.n_constants, nodes=u["oracle"]["nodes"], start=fo.start, rss_starts=fo.rss_starts,
                                         theta=[float(t_) for t_ in fo.theta], n_starts=len(starts), **extras(O, fo.theta))
                else:
                    out["oracle"] = dict(failed=True)
            except Exception:
                out["oracle"] = dict(exc=traceback.format_exc()[-1500:])
        out["secs"] = dict(total=time.time() - t0, setup=t_setup, fit=t_fit, errors=t_err, extras=time.time() - t)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


# ------------------------------------------------------------------ the job


def read_done(path: Path) -> dict:
    """The records of a file without an error; where only the gzip copy of the repository is there, that copy."""
    out = {}
    if path.exists() or Path(str(path) + ".gz").exists():
        with open_records(path) as f:
            for line in f:
                line = line.strip()
                if line:
                    try:
                        r = json.loads(line)
                    except json.JSONDecodeError:  # a line cut by a kill
                        continue
                    if "error" not in r:
                        out[key(r)] = r
    return out


def append(path: Path, rec: dict) -> None:
    """One line, on disk before the call returns. A file left without a final newline by a kill gets one first."""
    line = json.dumps(rec) + "\n"
    with path.open("ab+") as f:
        f.seek(0, os.SEEK_END)
        if f.tell() > 0:
            f.seek(-1, os.SEEK_END)
            if f.read(1) != b"\n":
                f.write(b"\n")
        f.write(line.encode("utf-8"))
        f.flush()
        os.fsync(f.fileno())


def part_run(workers: int, limit: int | None, out_name: str | None, max_priority: int) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / out_name if out_name else RECORDS
    done = read_done(path)
    todo = [u for u in light_units() if key(u) not in done and priority(u) <= max_priority]
    if limit:
        step = max(1, len(todo) // limit)
        todo = todo[step // 2::step][:limit]
    total = len(todo)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pcf run: {len(done)} done, {total} to do, {workers} workers -> {path}", flush=True)
    t0, n_done, n_err, pending = time.time(), 0, 0, {}

    def record(u, r):
        nonlocal n_done, n_err
        append(path, r)
        n_done += 1
        n_err += "error" in r
        if "error" in r:
            print(f"[{n_done}/{total}] {key(u)} ERROR {r['error'].strip().splitlines()[-1]}", flush=True)
        elif n_done % 25 == 0 or n_done == total or limit:
            print(f"[{n_done}/{total}] {key(u)} {r['secs']['total']:.1f}s (fit {r['secs']['fit']:.1f}, errors {r['secs']['errors']:.1f}) ok {r['n_ok']}/{r['n_cands']} "
                  f"sd_ok={r['sd_ok']} err_ok={r['err_ok']} J_dev={r['J_dev']:.1e}  {time.time() - t0:.0f}s elapsed", flush=True)

    if workers <= 1:
        for u in todo:
            record(u, run_task(u))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            while todo or pending:
                while todo and len(pending) < 2 * workers:
                    u = todo.pop(0)
                    pending[pool.submit(run_task, u)] = u
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for fut in finished:
                    u = pending.pop(fut)
                    try:
                        r = fut.result()
                    except Exception:  # a worker died: the sample is left for the next pass
                        r = {k: u.get(k) for k in ("phase", "d", "law", "group", "n", "cell", "index", "pi")} | {"error": traceback.format_exc()}
                    record(u, r)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pcf run done: {n_done} written, {n_err} errors, {time.time() - t0:.0f}s", flush=True)
    return 1 if n_err else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "report"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", default=None, help="another record file under phase36/pcf/ (trials)")
    ap.add_argument("--max-priority", type=int, default=4)
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(part_run(min(a.workers, 2), a.limit, a.out, a.max_priority))
    else:
        import phase36_pcf_report

        phase36_pcf_report.main()
