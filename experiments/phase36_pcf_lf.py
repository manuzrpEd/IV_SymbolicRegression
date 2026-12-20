"""Phase 36 (pcf), EXPLORATORY: a lack-of-fit test of a formula against the nonparametric first step, under the same
control-function condition, and verdicts built on it. On USED samples; nothing here is evidence.

    python experiments/phase36_pcf_lf.py --part run --workers 2    # -> phase36/pcf/lf.jsonl (resumable, one line per sample)
    python experiments/phase36_pcf_lf.py --part report             # -> phase36/pcf/lf.md
    --limit N [--out trial.jsonl]: N samples spread evenly over the samples still to do (timing)

Reads `phase36/pcf/pcf.jsonl` (the run of `phase36_pcf.py`) and the candidate records of the earlier phases; changes
neither. No candidate is refitted: the constants of the forms are those of pcf.jsonl.

For a sample, regenerated from its seed, with P's first step refitted as the run does (`fit_control_function`, the work
seed; the standard deviation of its fit is checked against pcf.jsonl), and for a form f(.; theta_hat) at its
parametric control-function constants:

    model    y = f(X; theta) + B(t) gamma + C delta + e
             B(t): the basis in t = log x that the first step selected for the sample (`_Basis.fit(T, J, q)`, m columns,
             its intercept included); C: the centred spline columns in the first-stage residuals (`symiv.pcf.control`)
    H0       gamma = 0
    e_hat    the residual of the parametric control-function fit, y - f(X; theta_hat) - C delta_hat
    G        d f / d theta at theta_hat, by central differences (step 1e-6 (1 + |theta_j|)); the columns of constants
             at the bound (|theta_j| >= 10 - 1e-6) and non-finite columns are dropped
    B_perp   B minus its least-squares projection on [G, C]; of its singular directions those with a singular value
             above 1e-8 times the largest singular value of B are kept: U (n x df, orthonormal)
    LF       n e_hat' U U' e_hat / e_hat' e_hat  (n times the uncentred R^2 of e_hat on B_perp), against chi2(df)
    LFr      Wooldridge's heteroskedasticity-robust LM: with M = e_hat[:, None] * U, 1' M (M'M)^{-1} M' 1, against chi2(df)
    F        ((RSS_f - RSS_s) / (m - p)) / (RSS_s / (n - m - k)) against F(m - p, n - m - k), where m > p: RSS_f = e_hat'e_hat,
             RSS_s the residual sum of squares of the first-step regression of y on [B, C], p the constants of the
             form, k the control columns. A negative F has the p-value 1.
    df = 0: the test is not defined and counts as not rejected (recorded).

Forms: `oracle` (the true form at its control-function constants, groups A and B), `pcf` (the form PCF selects: the
smallest BIC among all candidates), `pcfL` (the same among the listed candidates).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402  (imports phase26 first: thread variables before NumPy)

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats as st  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402

LF_FILE = M.OUT / "lf.jsonl"
BOUND = 10.0
SV_TOL = 1e-8
FORMS = ("oracle", "pcf", "pcfL")
IDS = ("phase", "d", "law", "group", "n", "cell", "index", "pi")


def lf_stats(form, th: np.ndarray, X, y, ctrl, Bt, sv_B: float, rss_s: float) -> dict:
    n, p = len(y), len(th)
    f = form(X, th)
    e = ctrl.M(y - f)
    rss = float(e @ e)
    cols, n_bound, n_bad = [], 0, 0
    for j in range(p):
        if abs(th[j]) >= BOUND - 1e-6:
            n_bound += 1
            continue
        h = 1e-6 * (1.0 + abs(th[j]))
        d_ = np.zeros(p)
        d_[j] = h
        g = (form(X, th + d_) - form(X, th - d_)) / (2 * h)
        if np.all(np.isfinite(g)):
            cols.append(g)
        else:
            n_bad += 1
    D0 = np.column_stack(cols + [ctrl.C]) if cols else ctrl.C
    foc = max((abs(float(g @ e)) / max(1e-300, float(np.linalg.norm(g) * np.linalg.norm(e))) for g in cols), default=0.0)
    Bp = Bt - D0 @ np.linalg.lstsq(D0, Bt, rcond=None)[0]
    U, sv, _ = np.linalg.svd(Bp, full_matrices=False)
    keep = sv > SV_TOL * sv_B
    df = int(keep.sum())
    out = dict(p=p, rss=rss, df=df, n_bound=n_bound, n_bad_grad=n_bad, foc=foc, rank_G=len(cols))
    m, k = Bt.shape[1], ctrl.k
    if m > p and n - m - k > 0:
        F = ((rss - rss_s) / (m - p)) / (rss_s / (n - m - k))
        out.update(F=float(F), F_df1=m - p, F_df2=n - m - k, F_p=float(st.f.sf(max(F, 0.0), m - p, n - m - k)))
    if df > 0:
        U = U[:, keep]
        s1 = U.T @ e
        LF = float(n * (s1 @ s1) / rss)
        Mm = e[:, None] * U
        LFr = float(s1 @ np.linalg.lstsq(Mm.T @ Mm, s1, rcond=None)[0])
        out.update(LF=LF, LF_p=float(st.chi2.sf(LF, df)), LFr=LFr, LFr_p=float(st.chi2.sf(LFr, df)))
    return out


def lf_task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in IDS}
    try:
        t0 = time.time()
        d, n = u["d"], u["n"]
        law, _ = M.P26.get_law(d, u["law"])
        tag, cell, par = M.draw_spec(u)
        s = simulate_multi(law, n, u["index"], cell, tag=tag, **par)
        X, y, Z = s.X, s.y, s.Z
        crit = multi_criterion(Z)
        cf = B.fit_control_function(X, y, crit, seed=u["work_seed"])
        sd_cf = float(np.asarray(cf(X), float).std())
        T = np.log(B.as_2d(X))
        basis = B._Basis.fit(T, cf.info["J"], cf.info["q"])
        Bt = basis(T)
        ctrl = pcf.control(X, crit)
        D = np.hstack([Bt, ctrl.C])
        beta = np.linalg.lstsq(D, y, rcond=None)[0]
        r = y - D @ beta
        rss_s = float(r @ r)
        sv_B = float(np.linalg.svd(Bt, compute_uv=False)[0])
        out.update(seed_text=s.params["seed_text"], cf_J=int(cf.info["J"]), cf_q=int(cf.info["q"]), m=int(Bt.shape[1]), k=int(ctrl.k), rss_s=rss_s,
                   sd_ok=bool(abs(sd_cf - u["sd_cf"]) <= 1e-9 * abs(u["sd_cf"])),
                   first_step_ok=bool(np.allclose(beta[: Bt.shape[1]], cf.beta, rtol=1e-6, atol=1e-8)), forms={})
        for name, string, th, rss_rec in u["forms"]:
            try:
                form = parametrize(str(law.expr) if name == "oracle" else string, d)
                th = np.asarray(th, float)
                if form.n_constants != len(th):
                    out["forms"][name] = dict(error=f"the form has {form.n_constants} constants, the record {len(th)}")
                    continue
                g = lf_stats(form, th, X, y, ctrl, Bt, sv_B, rss_s)
                g["rss_dev"] = abs(g["rss"] - rss_rec) / rss_rec if rss_rec else None
                out["forms"][name] = g
            except Exception:
                out["forms"][name] = dict(error=traceback.format_exc().strip().splitlines()[-1][:300])
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def units() -> list[dict]:
    recs = M.read_done(M.RECORDS)
    out = []
    for u in M.light_units():
        g = recs.get(M.key(u))
        if g is None:
            continue
        forms = []
        o = g.get("oracle") or {}
        if o.get("theta") is not None:
            forms.append(("oracle", None, o["theta"], o["rss"]))
        for name, b in (("pcf", "bic"), ("pcfL", "bic_listed")):
            x = g["sel"].get(b)
            if x is None:
                continue
            j = x["j"]
            c = u["cands"][j]
            forms.append((name, c["fitted"] if g["cands"]["src_form"][j] == "fitted" else c["expr"], g["cands"]["theta"][j], g["cands"]["rss"][j]))
        out.append({k: u.get(k) for k in IDS} | dict(work_seed=u["work_seed"], sd_cf=g["sd_cf"], forms=forms))
    return out


def part_run(workers: int, limit: int | None, out_name: str | None) -> int:
    path = M.OUT / out_name if out_name else LF_FILE
    done = M.read_done(path)
    todo = [u for u in units() if M.key(u) not in done]
    if limit:
        step = max(1, len(todo) // limit)
        todo = todo[step // 2::step][:limit]
    total = len(todo)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  lf run: {len(done)} done, {total} to do, {workers} workers -> {path}", flush=True)
    t0, n_done, n_err, pending = time.time(), 0, 0, {}

    def record(u, r):
        nonlocal n_done, n_err
        M.append(path, r)
        n_done += 1
        n_err += "error" in r
        if "error" in r:
            print(f"[{n_done}/{total}] {M.key(u)} ERROR {r['error'].strip().splitlines()[-1]}", flush=True)
        elif n_done % 100 == 0 or n_done == total or limit:
            print(f"[{n_done}/{total}] {M.key(u)} {r['secs']:.2f}s sd_ok={r['sd_ok']} first_step_ok={r['first_step_ok']} "
                  + " ".join(f"{k}: df {v.get('df')} LF_p {v.get('LF_p', float('nan')):.3g}" for k, v in r["forms"].items()) + f"  {time.time() - t0:.0f}s elapsed", flush=True)

    if workers <= 1:
        for u in todo:
            record(u, lf_task(u))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            while todo or pending:
                while todo and len(pending) < 2 * workers:
                    u = todo.pop(0)
                    pending[pool.submit(lf_task, u)] = u
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for fut in finished:
                    u = pending.pop(fut)
                    try:
                        r = fut.result()
                    except Exception:
                        r = {k: u.get(k) for k in IDS} | {"error": traceback.format_exc()}
                    record(u, r)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  lf run done: {n_done} written, {n_err} errors, {time.time() - t0:.0f}s", flush=True)
    return 1 if n_err else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "report"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(part_run(min(a.workers, 2), a.limit, a.out))
    else:
        import phase36_pcf_lf_report

        phase36_pcf_lf_report.main()
