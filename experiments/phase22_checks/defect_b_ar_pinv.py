"""Check of a reported defect in `symiv.identification.ar_statistic`: the except branch calls np.linalg.pinv on a
weight matrix that may be non-finite, which raises LinAlgError. Nothing in src/ or in earlier phases is modified:
the functions are wrapped at run time, in this process only.

    python experiments/phase22_checks/defect_b_ar_pinv.py --part repro      # minimal reproduction
    python experiments/phase22_checks/defect_b_ar_pinv.py --part records    # integrity of the saved records
    python experiments/phase22_checks/defect_b_ar_pinv.py --part p13        # recompute 24 runs of phase13 unguarded
    python experiments/phase22_checks/defect_b_ar_pinv.py --part size       # recompute 32 samples of phase17_size
    python experiments/phase22_checks/defect_b_ar_pinv.py --part p17        # unguarded report on runs of phase 17 (crash hunt)

Fixed sampling rules.
  p13:  the 688 one-regressor rows of phase 12 (`phase13_conditions.rows_in`), sorted by key; every 29th from the 5th.
  size: for each of the 8 cells and each of the 4 laws, the first sample of block 7 (rep 175, seed 700175).
  p17:  rows of experiments/phase17/arms.jsonl with grid "out" and n = 2000, sorted by (setting, law, seed); every
        41st from the 3rd; stops at the time budget.
Instrumentation: `identification.solve` is wrapped to count the calls in which it raises (the except branch is then
taken) and whether the matrix was finite; `identification.ar_statistic` is wrapped to record any exception that
leaves it, with the state of the residuals and of the weight matrix.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import traceback
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402

from symiv import identification  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402

EVENTS = dict(solve_calls=0, solve_raised=0, solve_raised_nonfinite=0, solve_raised_finite=0, ar_exceptions=[])
_solve, _ar = identification.solve, identification.ar_statistic


def solve_wrapped(S, g, **kw):
    EVENTS["solve_calls"] += 1
    try:
        return _solve(S, g, **kw)
    except Exception as e:
        EVENTS["solve_raised"] += 1
        fin = bool(np.all(np.isfinite(S)) and np.all(np.isfinite(g)))
        EVENTS["solve_raised_finite" if fin else "solve_raised_nonfinite"] += 1
        EVENTS.setdefault("solve_exc_types", {}).setdefault(type(e).__name__ + (" finite" if fin else " nonfinite"), 0)
        EVENTS["solve_exc_types"][type(e).__name__ + (" finite" if fin else " nonfinite")] += 1
        raise


def ar_wrapped(form, X, y, crit, theta, envelope=None, max_residual=None, cap=None):
    try:
        return _ar(form, X, y, crit, theta, envelope, max_residual, cap)
    except Exception as e:
        vals = form(X, np.asarray(theta, dtype=float))
        r = y - vals
        r_w = np.clip(r, -cap, cap) if cap is not None else r
        with np.errstate(all="ignore"):
            S = crit.variance(r_w)
        EVENTS["ar_exceptions"].append(dict(type=type(e).__name__, msg=str(e), form=str(form.form), theta=[float(t) for t in theta],
                                            envelope=envelope, cap=cap, max_abs_vals=float(np.max(np.abs(vals))), max_abs_r=float(np.max(np.abs(r))),
                                            S_finite=bool(np.all(np.isfinite(S))), S_n_inf=int(np.sum(np.isinf(S))), S_n_nan=int(np.sum(np.isnan(S)))))
        raise


def instrument():
    identification.solve = solve_wrapped
    identification.ar_statistic = ar_wrapped


def reset():
    EVENTS.update(solve_calls=0, solve_raised=0, solve_raised_nonfinite=0, solve_raised_finite=0, ar_exceptions=[])
    EVENTS.pop("solve_exc_types", None)


def snapshot():
    return json.loads(json.dumps(EVENTS))


def repro():
    """A formula with finite values whose squared residuals overflow: the weight matrix is infinite, `solve` raises
    ValueError (its finiteness check), and pinv raises LinAlgError."""
    from symiv.criteria import gmm_criterion

    rng = np.random.default_rng(0)
    n = 500
    Z = rng.standard_normal(n)
    X = np.exp(0.5 * Z + 0.5 * rng.standard_normal(n))[:, None]
    y = np.log(X[:, 0]) + rng.standard_normal(n)
    crit = gmm_criterion(Z)
    f = parametrize("exp(1.0*x0)", 1)
    xmax = float(X.max())
    print(f"n = {n}, K = {crit.K}, max x = {xmax:.2f}, max|y| = {np.max(np.abs(y)):.2f}")
    for target in (1e10, 1e100, 1e150, 1e160, 1e200, 1e300):
        theta = np.array([np.log(target) / xmax])
        for name, kw in (("no envelope, no cap", {}), ("cap = 1e9 (finite), no envelope", dict(cap=1e9)),
                         ("envelope = 1e9 max|y|, cap = 1e9 (the 'unguarded' report)", dict(envelope=1e9 * float(np.max(np.abs(y))), cap=1e9)),
                         ("envelope = 3 max|y| (as run)", dict(envelope=3 * float(np.max(np.abs(y)))))):
            try:
                out = repr(_ar(f, X, y, crit, theta, **kw))
            except Exception as e:
                out = f"RAISES {type(e).__name__}: {e}"
            print(f"  max|f| = {target:.0e}  {name:60s} -> {out}")
    # through the minimizer and the report: is the exception swallowed anywhere?
    for label, call in (("s_statistic, no envelope, start at max|f| = 1e200",
                         lambda: identification.s_statistic(f, X, y, crit, np.array([np.log(1e200) / xmax]), bound=1e3)),
                        ("s_statistic, no envelope, start at 0.1 with bound 1e3 (the simplex may or may not reach the overflow)",
                         lambda: identification.s_statistic(f, X, y, crit, np.array([0.1]), bound=1e3))):
        try:
            print(f"  {label}: returns {call()[0]!r}")
        except Exception as e:
            print(f"  {label}: RAISES {type(e).__name__}: {e}")
    # a finite matrix that is not positive definite: the except branch works as intended
    S = np.diag([1.0, 0.0, -1e-20])
    try:
        _solve(S, np.ones(3), assume_a="pos")
        print("  finite singular S: solve did not raise")
    except Exception as e:
        print(f"  finite singular S: solve raises {type(e).__name__}; pinv then gives {float(np.ones(3) @ np.linalg.pinv(S) @ np.ones(3))!r}")
    for bad in (np.inf, np.nan):
        S = np.eye(3)
        S[0, 0] = bad
        try:
            np.linalg.pinv(S)
            print(f"  pinv of a matrix with {bad}: no error")
        except Exception as e:
            print(f"  pinv of a matrix with {bad}: RAISES {type(e).__name__}: {e}")


def records():
    from scipy.stats import chi2

    p13 = [json.loads(l) for l in (HERE.parent / "phase13" / "unguarded.jsonl").read_text().splitlines() if l.strip()]
    keys = {(r["grid"], r["design"], r["law"], r["seed"]) for r in p13}
    print(f"phase13/unguarded.jsonl: {len(p13)} lines, {len(keys)} distinct keys, with 'error': {sum('error' in r for r in p13)}, "
          f"S_selected not finite: {sum(not np.isfinite(r['S_selected']) for r in p13 if 'error' not in r)}, "
          f"S_guarded not finite: {sum(not np.isfinite(r['S_guarded']) for r in p13 if 'error' not in r)}")
    ok = [r for r in p13 if "error" not in r]
    print(f"  S unguarded <= S guarded + 1e-6 in {sum(r['S_selected'] <= r['S_guarded'] + 1e-6 for r in ok)} of {len(ok)}; "
          f"larger by more than 1e-3 in {sum(r['S_selected'] > r['S_guarded'] + 1e-3 for r in ok)}; verdict 'rejected' unguarded: "
          f"{sum(r['verdict'] == 'rejected' for r in ok)}, guarded: {sum(r['verdict_guarded'] == 'rejected' for r in ok)}")
    sz = [json.loads(l) for l in (HERE.parent / "phase17" / "size.jsonl").read_text().splitlines() if l.strip()]
    bk = {(r["cell"], r["law"], r["block"]) for r in sz}
    print(f"phase17/size.jsonl: {len(sz)} lines, {len(bk)} distinct blocks (design: 8 cells x 4 laws x 20 = 640), with 'exception': "
          f"{sum('exception' in r for r in sz)}, blocks with 25 rows: {sum(len(r.get('rows', [])) == 25 for r in sz)}")
    rows = [(rec["cell"], rec["law"], r) for rec in sz for r in rec.get("rows", [])]
    for v in ("both", "cap", "envelope", "none"):
        for j, nm in ((0, "AR"), (1, "S")):
            vals = np.array([r[v][j] for _, _, r in rows], dtype=float)
            print(f"  {v:8s} {nm:2s}: {len(vals)} values, inf {int(np.sum(np.isinf(vals)))}, nan {int(np.sum(np.isnan(vals)))}, "
                  f"> 1e6 and finite {int(np.sum((vals > 1e6) & np.isfinite(vals)))}, max finite {np.max(vals[np.isfinite(vals)]):.1f}")
    # the unguarded statistics against the guarded: a swallowed crash would show as inf or as a statistic that is larger without its guards
    d_ar = np.array([r["none"][0] - r["both"][0] for _, _, r in rows])
    d_s = np.array([r["none"][1] - r["both"][1] for _, _, r in rows])
    d_s_cap = np.array([r["cap"][1] - r["both"][1] for _, _, r in rows])
    print(f"  AR none - AR both: > 1e-6 in {int(np.sum(d_ar > 1e-6))} rows (max {np.nanmax(d_ar):.3g}); S none - S both: > 1e-3 in {int(np.sum(d_s > 1e-3))} "
          f"rows (max {np.nanmax(d_s):.3g}); S cap - S both: > 1e-3 in {int(np.sum(d_s_cap > 1e-3))} rows (max {np.nanmax(d_s_cap):.3g})")
    rej = lambda v, j: sum(r[v][j] > chi2.ppf(0.95, r["K"]) for _, _, r in rows)  # noqa: E731
    print("  rejections of", len(rows), "samples:", {f"{v}/{nm}": rej(v, j) for v in ("both", "cap", "envelope", "none") for j, nm in ((0, "AR"), (1, "S"))})


def p13(budget: float):
    import phase13_conditions as pc

    instrument()
    rows = sorted(pc.rows_in(), key=lambda r: tuple(map(str, pc.key(r))))
    saved = {pc.key(r): r for r in pc.read(pc.UNG) if "error" not in r}
    sample = rows[4::29]
    print(f"{len(rows)} rows, {len(sample)} in the sample", flush=True)
    t0, out = time.time(), []
    for i, r in enumerate(sample):
        if time.time() - t0 > budget:
            print("time budget reached", flush=True)
            break
        reset()
        new = pc._safe(pc.unguarded, r)
        old = saved[pc.key(r)]
        ev = snapshot()
        same = "error" not in new and all(new[k] == old[k] for k in ("verdict", "n_in_set", "truth_in_set")) and abs(new["S_selected"] - old["S_selected"]) <= 1e-6 * max(1, abs(old["S_selected"]))
        rec = dict(key=list(pc.key(r)), same=bool(same), error=new.get("error", "").strip().splitlines()[-1:] , verdict_new=new.get("verdict"), verdict_old=old["verdict"],
                   S_new=new.get("S_selected"), S_old=old["S_selected"], n_in_set_new=new.get("n_in_set"), n_in_set_old=old["n_in_set"], events=ev)
        out.append(rec)
        print(f"[{i + 1}/{len(sample)}] {rec['key']} same={same} verdict {rec['verdict_old']} -> {rec['verdict_new']} S {rec['S_old']:.4f} -> {rec['S_new'] if rec['S_new'] is None else round(rec['S_new'], 4)} "
              f"solve calls {ev['solve_calls']}, raised {ev['solve_raised']} (non-finite {ev['solve_raised_nonfinite']}), exceptions out of ar_statistic {len(ev['ar_exceptions'])} "
              f"{rec['error']}  {time.time() - t0:.0f}s", flush=True)
    (HERE / "defect_b_p13.jsonl").write_text("\n".join(json.dumps(o) for o in out) + "\n")
    print(f"SUMMARY p13: {len(out)} runs recomputed; identical to the record: {sum(o['same'] for o in out)}; with an error: {sum(bool(o['error']) for o in out)}; "
          f"solve calls {sum(o['events']['solve_calls'] for o in out)}, of which the except branch was taken {sum(o['events']['solve_raised'] for o in out)} "
          f"(matrix non-finite {sum(o['events']['solve_raised_nonfinite'] for o in out)})")


def size(budget: float):
    import phase17_size as ps

    instrument()
    saved = {(r["cell"], r["law"], r["block"]): r for r in (json.loads(l) for l in ps.OUT.open())}
    t0, out = time.time(), []
    b, off = 7, 0
    for cell in ps.CELLS:
        for law in ps.LAW_NAMES:
            if time.time() - t0 > budget:
                print("time budget reached", flush=True)
                break
            reset()
            warnings.filterwarnings("ignore")
            design, params, n = ps.CELLS[cell]
            form = ps.true_form(law)
            seed = ps.SEED0 + b * ps.BLOCK + off
            s = ps.simulate(design, law, n=n, seed=seed, **params)
            X, y = s.X, s.y
            crit = ps.default_criterion(s)
            fit = ps.fit_gmm(form, X, y, crit, bound=ps.BOUND, seed=seed)
            a = np.abs(y - form(X, fit.theta))
            cap_n = max(ps.CAP, float(np.sqrt(2 * np.log(n))))
            cap = max(cap_n * max(1.4826 * float(np.median(a)), 1e-8 * float(np.std(y))), float(np.quantile(a, 0.995)))
            env = ps.ENVELOPE * float(np.max(np.abs(y)))
            kw = {"both": dict(envelope=env, cap=cap), "cap": dict(cap=cap), "envelope": dict(envelope=env), "none": {}}
            row, err = dict(K=int(crit.K)), None
            try:
                for v in ps.VARIANTS:
                    row[v] = [float(identification.ar_statistic(form, X, y, crit, form.values, **kw[v])),
                              float(identification.s_statistic(form, X, y, crit, fit.theta, ps.BOUND, seed=seed, **kw[v])[0])]
            except Exception:
                err = traceback.format_exc().strip().splitlines()[-1]
            old = saved[(cell, law, b)]["rows"][off]
            diff = max((abs(row[v][j] - old[v][j]) for v in ps.VARIANTS if v in row for j in (0, 1)
                        if np.isfinite(row[v][j]) or np.isfinite(old[v][j])), default=0.0) if err is None else None
            ev = snapshot()
            out.append(dict(cell=cell, law=law, seed=seed, error=err, max_abs_diff=diff, events=ev))
            print(f"{cell:14s} {law:10s} seed {seed}: max |new - saved| over the 8 statistics = {diff}, error = {err}, solve calls {ev['solve_calls']}, "
                  f"raised {ev['solve_raised']} (non-finite {ev['solve_raised_nonfinite']}), exceptions {len(ev['ar_exceptions'])}  {time.time() - t0:.0f}s", flush=True)
    (HERE / "defect_b_size.jsonl").write_text("\n".join(json.dumps(o) for o in out) + "\n")
    ok = [o for o in out if o["error"] is None]
    print(f"SUMMARY size: {len(out)} samples recomputed; errors {len(out) - len(ok)}; largest |new - saved| {max((o['max_abs_diff'] for o in ok), default=None)}; "
          f"solve calls {sum(o['events']['solve_calls'] for o in out)}, except branch taken {sum(o['events']['solve_raised'] for o in out)} "
          f"(matrix non-finite {sum(o['events']['solve_raised_nonfinite'] for o in out)})")


def p17(budget: float, start: int, stride: int):
    import phase17  # registers the laws  # noqa: F401
    from phase4 import default_criterion
    from phase12 import ARM_SETS, read

    from symiv.dgp import simulate

    instrument()
    rows = [r for r in read(phase17.OUT_DIR / "arms.jsonl") if "error" not in r and r["grid"] == "out" and r["n"] == 2000]
    rows = sorted(rows, key=lambda r: (r["setting"], r["law"], r["seed"]))
    sample = rows[start::stride]
    print(f"{len(rows)} rows, {len(sample)} in the sample", flush=True)
    t0, out = time.time(), []
    for i, r in enumerate(sample):
        if time.time() - t0 > budget:
            print("time budget reached", flush=True)
            break
        reset()
        warnings.filterwarnings("ignore")
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        crit = default_criterion(s)
        pool = [c for c in r["candidates"] if ARM_SETS["c"] & set(c["sets"])]
        err, verdict = None, None
        try:
            rep = identification.identification_report(r["arms"]["c"]["expr"], [c["expr"] for c in pool], s.X, s.y, crit, seed=r["seed"],
                                                       envelope_factor=1e9, cap_factor=1e9)
            verdict = rep.verdict
        except Exception:
            err = traceback.format_exc().strip().splitlines()[-1]
        ev = snapshot()
        out.append(dict(setting=r["setting"], law=r["law"], seed=r["seed"], verdict_guarded=r["diagnostic"]["verdict"], verdict_unguarded=verdict, error=err, events=ev))
        print(f"[{i + 1}/{len(sample)}] {r['setting']:7s} {r['law']:14s} {r['seed']} guarded {r['diagnostic']['verdict']} unguarded {verdict} error {err} "
              f"solve calls {ev['solve_calls']}, raised {ev['solve_raised']} {ev.get('solve_exc_types', {})}, exceptions {len(ev['ar_exceptions'])}  {time.time() - t0:.0f}s", flush=True)
        for e in ev["ar_exceptions"]:
            print("    ", json.dumps(e), flush=True)
    with (HERE / "defect_b_p17.jsonl").open("a") as f:
        for o in out:
            f.write(json.dumps(o) + "\n")
    print(f"SUMMARY p17: {len(out)} unguarded reports; crashed {sum(o['error'] is not None for o in out)}; solve calls {sum(o['events']['solve_calls'] for o in out)}, "
          f"except branch taken {sum(o['events']['solve_raised'] for o in out)} (matrix non-finite {sum(o['events']['solve_raised_nonfinite'] for o in out)})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["repro", "records", "p13", "size", "p17"], required=True)
    ap.add_argument("--budget", type=float, default=420.0, help="seconds")
    ap.add_argument("--start", type=int, default=2)
    ap.add_argument("--stride", type=int, default=41)
    a = ap.parse_args()
    {"repro": repro, "records": records, "p13": lambda: p13(a.budget), "size": lambda: size(a.budget), "p17": lambda: p17(a.budget, a.start, a.stride)}[a.part]()
