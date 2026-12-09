"""Check of a reported defect in `symiv.reduced_form.control_function_deviation`: the finite-difference gradient is
collinear with the other nuisance terms only up to its own error, so that the residualized spline in log X can keep a
direction with a singular value just above the cut 1e-6, which changes the degrees of freedom and the Wald statistic.
The quantity the paper uses is the deviation, compared with 0.10. This script recomputes the check on the saved runs
of the fifth evaluation (experiments/phase17) as coded and with robust variants. Nothing in src/ is modified.

    python experiments/phase22_checks/defect_a_cf_deviation.py --part run [--budget 480]   # -> defect_a_rows.jsonl (resumable)
    python experiments/phase22_checks/defect_a_cf_deviation.py --part report               # -> prints the summary
    python experiments/phase22_checks/defect_a_cf_deviation.py --part synthetic            # constructed cases

Fixed sampling rule. The rows of experiments/phase17/analysis.jsonl without an exception are split into eight strata:
the seven cells (grids "out" and "in" together) and the second searches (grid "rep"). Within a stratum the rows are
ordered by (seed, law). The strata are visited in turn, one row from each per round, so that any prefix of the order
is balanced over the cells and, within a cell, covers every law for a seed before the next seed. The run stops at
the end of the round in which the time budget is passed, and can be resumed; the report says how many rows of each
stratum were done.

Variants, for each row (f = the selected formula, sample re-simulated from its seed as in `phase17.analyse_task`):
  coded      `control_function_deviation(f, X, y, Z)` itself; compared with the saved record.
  perm       the same on the rows of the sample in another order (a fixed permutation, seed 0): the estimand is the
             same, only rounding differs.
  fd/an x cut   a re-implementation with the finite-difference gradient of the code (fd) or the symbolic gradient
             (an), and the cut on the relative singular values at 1e-8, 1e-6, 1e-4. The deviation is computed there
             in the orthonormal coordinates U (dev2 = sum_k [(u_k'e0)^2 - sum_i u_ik^2 e_i^2] / n), which is the same
             quantity as in the code without the inversion of W'W; fd with the cut 1e-6 is compared with `coded`.
The relative singular values of the residualized spline basis are saved for fd and an.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

from symiv.expressions import parametrize  # noqa: E402
from symiv.reduced_form import _gradient, _residual, _spline, control_function_deviation  # noqa: E402

ROWS = HERE / "defect_a_rows_v2.jsonl"
CUTS = (1e-8, 1e-6, 1e-4)
THRESHOLD = 0.10


def analytic_gradient(f, X, theta):
    cols = []
    for p in f.params:
        g = sp.lambdify(f.variables + f.params, sp.diff(f.form, p), modules="numpy")
        with np.errstate(all="ignore"):
            v = g(*X.T, *theta)
        cols.append(np.broadcast_to(np.asarray(v, dtype=float), (X.shape[0],)).copy())
    return np.column_stack(cols) if cols else None


def _project_out(N: np.ndarray, how: str):
    """A function M -> M minus its projection on the columns of N. "lstsq": as coded. "qr": Householder QR with
    column pivoting, every direction above 1e-14 kept (so the rounding-noise directions of the finite-difference
    gradient stay in, as in the code, but the projection is computed stably). "svd8": an orthonormal basis of the
    columns of N scaled to unit norm, directions below 1e-8 of the largest dropped (the rounding-noise directions
    go out)."""
    if how == "lstsq":
        return lambda M: _residual(M, N)
    from scipy.linalg import qr

    nrm = np.linalg.norm(N, axis=0)
    Ns = N[:, nrm > 0] / nrm[nrm > 0]  # a gradient column that is zero on the sample (an inactive Max) spans nothing
    if how == "qr":
        Q, Rr, _ = qr(Ns, mode="economic", pivoting=True)
        d = np.abs(np.diag(Rr))
        Q = Q[:, d > 1e-14 * d[0]]
    else:
        Q, sv, _ = np.linalg.svd(Ns, full_matrices=False)
        Q = Q[:, sv > 1e-8 * sv[0]]

    def res(M):
        R1 = M - Q @ (Q.T @ M)
        return R1 - Q @ (Q.T @ R1)  # a second pass, for orthogonality to rounding

    return res


def variant(f, X, y, Z, grad: str, cuts=CUTS, columns_x=6, columns_v=6, columns_z=8, proj: str = "lstsq") -> dict:
    """The check with the gradient `grad` ("fd" as coded, "an" symbolic, "none" no gradient columns) for each cut;
    also the relative singular values."""
    X = np.asarray(X, dtype=float).reshape(len(y), -1)
    theta = np.asarray(f.values, dtype=float)
    fx = f(X, theta)
    if not np.all(np.isfinite(fx)) or fx.std() == 0:
        return dict(rel=[], by_cut={str(c): dict(dev=float("inf"), stat=float("inf"), df=0) for c in cuts})
    n, t, u = len(y), np.log(X[:, 0]), y - fx
    Z = np.asarray(Z, dtype=float).reshape(n, -1)
    Bz = np.column_stack([np.ones(n)] + [_spline(Z[:, j], columns_z) for j in range(Z.shape[1])])
    v = _residual(t, Bz)
    nuisance = [Bz, _spline(v, columns_v)]
    g = _gradient(f, X, theta) if grad == "fd" else analytic_gradient(f, X, theta) if grad == "an" else None
    if g is not None:
        nuisance.append(g[:, np.isfinite(g).all(axis=0)])
    N = np.column_stack(nuisance)
    res = _project_out(N, proj)
    U, s, _ = np.linalg.svd(res(_spline(t, columns_x)), full_matrices=False)
    uN = res(u)
    out = dict(rel=[float(a) for a in s / s[0]], by_cut={})
    for c in cuts:
        Uk = U[:, s > c * s[0]]
        a = Uk.T @ uN  # W b = Uk a
        e = uN - Uk @ a
        M = (Uk * e[:, None] ** 2).T @ Uk  # the variance of a (U'U = I)
        dev2 = float(a @ a / n - np.trace(M) / n)
        try:
            stat = float(a @ np.linalg.solve(M, a))
        except np.linalg.LinAlgError:
            stat = float("nan")
        out["by_cut"][str(c)] = dict(dev=float(np.sqrt(max(dev2, 0.0)) / fx.std()), dev2=dev2 / float(fx.var()), stat=stat, df=int(Uk.shape[1]))
    return out


def strata_order():
    import phase17  # registers the laws  # noqa: F401
    from phase12 import read

    rows = [r for r in read(phase17.OUT_DIR / "analysis.jsonl") if "exception" not in r]
    rows = list({phase17.key(r): r for r in rows}.values())
    names = list(phase17.CELLS) + ["rep"]
    strata = {s: [] for s in names}
    for r in rows:
        strata["rep" if r["grid"] == "rep" else r["setting"]].append(r)
    for s in names:
        strata[s].sort(key=lambda r: (r["seed"], r["law"], r["grid"]))
    rounds = max(len(v) for v in strata.values())
    return [[strata[s][i] for s in names if i < len(strata[s])] for i in range(rounds)], phase17


def run(budget: float) -> None:
    warnings.filterwarnings("ignore")
    rounds, phase17 = strata_order()
    from symiv.dgp import simulate

    done = {tuple(json.loads(l)["key"]) for l in ROWS.open()} if ROWS.exists() else set()
    t0, k = time.time(), 0
    with ROWS.open("a") as fo:
        for i, rnd in enumerate(rounds):
            if time.time() - t0 > budget:
                print(f"time budget reached before round {i}", flush=True)
                break
            for r in rnd:
                key = tuple(phase17.key(r))
                if key in done:
                    continue
                s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
                X, y, Z = s.X, s.y, s.Z
                f = parametrize(r["expr"], 1)
                coded = control_function_deviation(f, X, y, Z)
                perm = np.random.default_rng(0).permutation(len(y))
                coded_perm = control_function_deviation(f, X[perm], y[perm], np.asarray(Z)[perm])
                try:
                    an, an_svd8 = variant(f, X, y, Z, "an"), variant(f, X, y, Z, "an", proj="svd8")
                except Exception as e:  # a derivative that sympy cannot hand to numpy (some formulas with Max)
                    an = an_svd8 = None
                out = dict(key=list(key), stratum="rep" if r["grid"] == "rep" else r["setting"], grid=r["grid"], law=r["law"], seed=r["seed"], n=r["n"],
                           verdict=r["verdict"], form=r["form"], p=int(f.n_constants), saved=r["check"], coded=coded, perm=coded_perm,
                           fd=variant(f, X, y, Z, "fd"), fd_qr=variant(f, X, y, Z, "fd", proj="qr"), fd_svd8=variant(f, X, y, Z, "fd", proj="svd8"),
                           an=an, an_svd8=an_svd8, fx_sd=float(np.std(f(X))), y_sd=float(np.std(y)), error=r["error"]["method"])
                fo.write(json.dumps(out) + "\n")
                fo.flush()
                k += 1
            if i % 10 == 0:
                print(f"round {i}: {k} rows in {time.time() - t0:.0f}s", flush=True)
    print(f"{k} rows written in {time.time() - t0:.0f}s", flush=True)


def report() -> None:
    R = [json.loads(l) for l in ROWS.open()]
    n = len(R)
    by = {}
    for r in R:
        by[r["stratum"]] = by.get(r["stratum"], 0) + 1
    print(f"{n} runs; by stratum: {by}; laws: {len({r['law'] for r in R})}; report concordant: {sum(r['verdict'] == 'identified' for r in R)}")
    fin = lambda x: x if np.isfinite(x) else 1e9  # noqa: E731
    d_saved = [abs(fin(r["coded"]["dev"]) - fin(r["saved"]["dev"])) for r in R]
    print(f"coded now against the saved record: max |dev - saved| = {max(d_saved):.3g}; df differs in {sum(r['coded']['df'] != r['saved']['df'] for r in R)}; "
          f"max |stat - saved| = {max(abs(fin(r['coded']['stat']) - fin(r['saved']['stat'])) for r in R):.3g}")
    d_rep = [abs(fin(r["coded"]["dev"]) - fin(r["fd"]["by_cut"]["1e-06"]["dev"])) for r in R]
    print(f"re-implementation (fd, cut 1e-6) against coded: max |dev diff| = {max(d_rep):.3g}; df differs in {sum(r['coded']['df'] != r['fd']['by_cut']['1e-06']['df'] for r in R)}")

    def compare(name, get):
        conc = [r for r in R if r["verdict"] == "identified"]
        dd = np.array([abs(fin(get(r)["dev"]) - fin(r["coded"]["dev"])) for r in R])
        flips = [r for r in R if (get(r)["dev"] <= THRESHOLD) != (r["coded"]["dev"] <= THRESHOLD)]
        flips_c = [r for r in flips if r["verdict"] == "identified"]
        ddf = sum(get(r)["df"] != r["coded"]["df"] for r in R)
        ds = np.array([abs(fin(get(r)["stat"]) - fin(r["coded"]["stat"])) for r in R if np.isfinite(get(r)["stat"])])
        cross = [(round(r["coded"]["dev"], 4), round(get(r)["dev"], 4), r["verdict"], r["form"]) for r in flips]
        print(f"  {name:22s} dev<=0.10 changes: {len(flips)} of {n} runs; amended verdict changes (report concordant): {len(flips_c)} of {len(conc)}; "
              f"max |d dev| = {dd.max():.3g} (median {np.median(dd):.2g}; > 1e-6 in {int(np.sum(dd > 1e-6))}, > 0.001 in {int(np.sum(dd > 1e-3))}, > 0.01 in {int(np.sum(dd > 1e-2))}); "
              f"df differs in {ddf}; |d stat| > 0.01 in {int(np.sum(ds > 0.01))}, max {ds.max():.3g}")
        for c in cross:
            print("       flip:", c)

    print("Variants against the check as coded:")
    compare("rows permuted (coded)", lambda r: r["perm"])
    for g in ("fd", "an"):
        for c in CUTS:
            compare(f"{g}, cut {c:g}", lambda r, g=g, c=c: r[g]["by_cut"][str(c)])
    print("Relative singular values of the residualized spline basis (6 columns per run):")
    for g in ("fd", "an"):
        allrel = np.array([a for r in R for a in r[g]["rel"]])
        kept_min = np.array([min((a for a in r[g]["rel"] if a > 1e-6), default=np.nan) for r in R])
        edges = [0, 1e-14, 1e-12, 1e-10, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0000001]
        h, _ = np.histogram(allrel, bins=edges)
        print(f"  {g}: all values, counts by bin " + ", ".join(f"[{edges[i]:g},{edges[i + 1]:.0e}): {h[i]}" for i in range(len(h))))
        print(f"  {g}: smallest KEPT value (> 1e-6) per run: min {np.nanmin(kept_min):.3g}, 1st percentile {np.nanquantile(kept_min, 0.01):.3g}, median {np.nanmedian(kept_min):.3g}; "
              f"in (1e-6, 1e-4]: {int(np.sum(kept_min <= 1e-4))} of {n} runs; in (1e-6, 1e-3]: {int(np.sum(kept_min <= 1e-3))}; in (1e-6, 1e-2]: {int(np.sum(kept_min <= 1e-2))}; "
              f"runs with any value in [1e-7, 1e-4]: {sum(any(1e-7 <= a <= 1e-4 for a in r[g]['rel']) for r in R)}; with any value in [1e-8, 1e-4]: "
              f"{sum(any(1e-8 <= a <= 1e-4 for a in r[g]['rel']) for r in R)}; df (coded cut): {dict(zip(*np.unique([sum(a > 1e-6 for a in r[g]['rel']) for r in R], return_counts=True)))}")
    near = [r for r in R if any(1e-9 <= a <= 1e-3 for a in r["fd"]["rel"] + r["an"]["rel"])]
    print(f"Runs with a relative singular value in [1e-9, 1e-3] under either gradient: {len(near)}")
    for r in near[:40]:
        print("   ", r["stratum"], r["law"], r["seed"], r["form"], "| fd rel", [f"{a:.1e}" for a in r["fd"]["rel"]], "| an rel", [f"{a:.1e}" for a in r["an"]["rel"]],
              "| dev coded", round(r["coded"]["dev"], 4), "an 1e-4:", round(r["an"]["by_cut"]["0.0001"]["dev"], 4), "an 1e-8:", round(r["an"]["by_cut"]["1e-08"]["dev"], 4), r["verdict"])
    margin = sorted(abs(r["coded"]["dev"] - THRESHOLD) for r in R if np.isfinite(r["coded"]["dev"]))
    print(f"Distance of the coded deviation from 0.10: smallest {margin[0]:.4f}, 5 smallest {[round(m, 4) for m in margin[:5]]}; within 0.005: {sum(m < 0.005 for m in margin)}")


def synthetic() -> None:
    """Constructed cases in which a column of the gradient lies in the span of the spline in log X and the other
    nuisance terms exactly (c0*log(x0) + c1), or nearly (x0**c0 with c0 small: exp(c0 t) is nearly a cubic in t)."""
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng(1)
    n = 2000
    Z = rng.standard_normal(n)
    V = rng.standard_normal(n)
    X = np.exp(0.7 * Z + 0.7 * V)[:, None]
    t = np.log(X[:, 0])
    exprs = ["0.9*log(x0) + 0.1", "0.5*log(x0)**2 + 0.3", "2.0*x0**0.05", "2.0*x0**0.01", "2.0*x0**0.2", "1.0*log(x0 + 0.001)", "0.8*log(x0)**3"]
    for e in exprs:
        f = parametrize(e, 1)
        y = f(X) + 0.5 * V + 0.5 * rng.standard_normal(n)
        res = {}
        for label, yy in (("y", y), ("y*(1+1e-15)", y * (1 + 1e-15)), ("rows permuted", None)):
            if yy is None:
                pm = rng.permutation(n)
                res[label] = control_function_deviation(f, X[pm], y[pm], Z[pm])
            else:
                res[label] = control_function_deviation(f, X, yy, Z)
        fd, an = variant(f, X, y, Z, "fd"), variant(f, X, y, Z, "an")
        print(e)
        print("   fd rel", [f"{a:.1e}" for a in fd["rel"]], " an rel", [f"{a:.1e}" for a in an["rel"]])
        for k, v in res.items():
            print(f"   coded, {k:14s} dev {v['dev']:.5f} stat {v['stat']:.4f} df {v['df']}")
        for g, o in (("fd", fd), ("an", an)):
            print(f"   {g}: " + "; ".join(f"cut {c}: dev {d['dev']:.5f} dev2 {d['dev2']:+.2e} stat {d['stat']:.3f} df {d['df']}" for c, d in o["by_cut"].items()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["run", "report", "synthetic"], required=True)
    ap.add_argument("--budget", type=float, default=480.0)
    a = ap.parse_args()
    {"run": lambda: run(a.budget), "report": report, "synthetic": synthetic}[a.part]()
