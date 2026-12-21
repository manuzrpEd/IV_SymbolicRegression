"""Phase 37, DEVELOPMENT (post hoc): the check of the control-function condition and the test of the moments alone at the size
of the application (n = 32,000).

    python experiments/phase37_checkn.py               # resumable -> phase37/cfdev/checkn.jsonl, checkn.md (one process, about 5 minutes)
    python experiments/phase37_checkn.py --report      # the report from the records only

Written after the check had been applied to the application (experiments/phase36_enigh_check.py), where it rejects for six
of the eight shares while Hansen's J of the sieve does not. The simulations of Phases 37 and 38 have n <= 2,000; this asks
whether the two tests keep their size and power at n = 32,000, where a small error of approximation of the spline could be
detected. For each law of Phase 37 with d = 1 and d = 2 (18 laws each: six of A, B and C), one sample of n = 32,000 of
the base design (the condition holds) and one of hfs (it fails), seed index 0 with the tag "phase37/checkn" (samples that
are not those of Phase 37):

  the first step as `fit_formula` fits it (cross-validated tuning); the check (`symiv.cfcheck.spline_j`) at that spline and
  with J raised two steps on the grid (1, 4, 6, 8, 10, 12), q held ("u2");
  Hansen's J of the sieve with the same two bases (`symiv.cfcheck.moments_j`): the moments alone, without the condition.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables and the laws)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.cfcheck import moments_j, spline_j  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.dgp.multi_designs import simulate_design  # noqa: E402

P37.configure()  # the laws of Phase 37
P26 = P37.P26
OUT = P37.OUT_DIR / "cfdev"
REC = OUT / "checkn.jsonl"
N = 32000
DS = (1, 2)
CELLS = {"base": ("base", {}), "hfs": ("hfs", {})}  # the parameters of Phase 37's cells base1000 and hfs
TAG = "phase37/checkn"
GRID = (1, 4, 6, 8, 10, 12)


def units() -> list[dict]:
    return [dict(d=d, law=l["name"], group=l["group"], cell=c) for c in CELLS for d in DS for l in P26.laws(d)]


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["cell"])


def fixed(X, y, crit, J: int, q: int) -> B.ControlFunctionFit:
    """`phase37_cfdev.cf_fixed` with the criterion given."""
    T = np.log(B.as_2d(X))
    V = T - crit.A @ (crit.A.T @ T)
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


def task(u: dict) -> dict:
    out = dict(u)
    try:
        t0 = time.time()
        law, _ = P26.get_law(u["d"], u["law"])
        design, par = CELLS[u["cell"]]
        s = simulate_design(law, N, 0, design, purpose="sample", tag=TAG, **par)
        X, y, Z = B.as_2d(s.X), np.asarray(s.y, dtype=float), B.as_2d(s.Z)
        if not np.isfinite(y).all():  # a law that overflows at the largest regressors of so large a sample
            out.update(skipped=f"the outcome is not finite in {int((~np.isfinite(y)).sum())} rows", secs=time.time() - t0)
            return out
        T = np.log(X)
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            crit = multi_criterion(Z)
            cf = B.fit_control_function(X, y, crit, seed=derived_seed(TAG, u["d"], u["law"], u["cell"]))
            ctrl = pcf.control(X, crit)
            J, q = int(cf.info["J"]), int(cf.info["q"])
            J2 = GRID[min(GRID.index(J) + 2, len(GRID) - 1)]
            g2 = fixed(X, y, crit, J2, q)
            res = {}
            for name, fit in (("cv", cf), ("u2", g2)):
                a, b = spline_j(X, y, fit, ctrl, crit), moments_j(fit.basis(T), y, crit)
                res[name] = dict(columns=int(fit.info["columns"]), sj=dict(J=a.J, df=a.df, p=a.p, naive_p=a.naive_p), mj=dict(J=b.J, df=b.df, p=b.p))
        out.update(n=N, K=int(crit.K), tuning=[J, q], J2=J2, res=res, secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def read() -> list[dict]:
    return [json.loads(x) for x in REC.read_text(encoding="utf-8").splitlines() if x.strip()] if REC.exists() else []


def report() -> None:
    R = [r for r in read() if "error" not in r and "skipped" not in r]
    skipped = [r for r in read() if "skipped" in r]
    rate = lambda rs, f: f"{np.mean([f(r) for r in rs]):.0%}" if rs else "-"  # noqa: E731
    L = ["# The check and the test of the moments at n = 32,000 (DEVELOPMENT, post hoc)", "",
         "Written by `experiments/phase37_checkn.py`. One sample of n = 32,000 per law of Phase 37 (d = 1, 2) and design. Share of "
         "samples rejecting at 5%: the check at the cross-validated spline (\"check\"), the same with the first stage taken as known "
         "(\"naive\"), Hansen's J of the sieve with the same basis (\"moments\"), and both at J raised two steps (\"u2\"). Last column: "
         "the check rejects and the moments do not (the pattern of the application).", "",
         f"Samples: {len(R)} of {len(units())}" + ("." if not skipped else "; left out, because the outcome overflows: " + ", ".join(
             f"{r['law']} (d = {r['d']}, {r['cell']}, {r['skipped']})" for r in skipped) + "."), "",
         "| design | group | d | samples | check | naive | moments | check u2 | moments u2 | check, not moments |", "|---|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for c in CELLS:
        for g in ("A", "B", "C", "ABC"):
            for d in DS + (None,):
                rs = [r for r in R if r["cell"] == c and r["group"] in g and (d is None or r["d"] == d)]
                if not rs:
                    continue
                L.append(f"| {c} | {g} | {'all' if d is None else d} | {len(rs)} | {rate(rs, lambda r: r['res']['cv']['sj']['p'] < 0.05)} | "
                         f"{rate(rs, lambda r: r['res']['cv']['sj']['naive_p'] < 0.05)} | {rate(rs, lambda r: r['res']['cv']['mj']['p'] < 0.05)} | "
                         f"{rate(rs, lambda r: r['res']['u2']['sj']['p'] < 0.05)} | {rate(rs, lambda r: r['res']['u2']['mj']['p'] < 0.05)} | "
                         f"{rate(rs, lambda r: r['res']['cv']['sj']['p'] < 0.05 <= r['res']['cv']['mj']['p'])} |")
    L += ["", f"K: {sorted({r['K'] for r in R})}; tuning (J, q): " + ", ".join(f"{t}: {n}" for t, n in sorted(
        {tuple(r['tuning']): sum(tuple(x['tuning']) == tuple(r['tuning']) for x in R) for r in R}.items())), ""]
    secs = [r["secs"] for r in R]
    L += [f"Compute: {sum(secs) / 60:.0f} minutes, median {np.median(secs):.1f} s per sample." if secs else "", ""]
    (OUT / "checkn.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main(limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in read() if "error" not in r}  # skipped samples count as done
    todo = [u for u in units() if key(u) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} samples to do ({len(done)} done)", flush=True)
    fails = 0
    with REC.open("a", encoding="utf-8") as f:
        for i, u in enumerate(todo, 1):
            r = task(u)
            fails += "error" in r
            f.write(json.dumps(r) + "\n")
            f.flush()
            if i % 10 == 0 or "error" in r:
                print(f"{time.strftime('%H:%M:%S')}  {i}/{len(todo)}" + (f"  ERROR {key(u)}" if "error" in r else ""), flush=True)
    report()
    return 1 if fails else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.report:
        report()
        sys.exit(0)
    sys.exit(main(a.limit))
