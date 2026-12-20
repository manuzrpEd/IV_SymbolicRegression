"""Phase 36 (pcf), EXPLORATORY: an independent recomputation of the parametric control-function estimates on a few samples.

    python experiments/phase36_pcf_verify.py [--limit 24]      # -> phase36/pcf/verify.jsonl, and a summary on stdout

For samples spread over the records of `phase36_pcf.py --part run`, and for the forms PCF and PCF-L select and the
oracle, without `symiv.pcf.fit_pcf` and without the projection:
  (a) RSS at the recorded constants, by an explicit least-squares regression of y - f(X; theta) on the centred spline
      columns in the first-stage residuals (built here from `symiv.baselines.multi._v_basis`), against the recorded RSS;
  (b) the joint nonlinear least squares over (theta, the coefficients of the control columns), started at the GMM
      constants (or the true constants for the oracle) and zero, and from 3 perturbed starts (the perturbation of
      `symiv.gmm.fit_gmm`), without a cap on the evaluations: its smallest RSS against the recorded RSS (a smaller
      one means that the run stopped at a local minimum or at its cap);
  (c) the function error RMS(f - f0)/sd(f0) at the recorded constants against the recorded error.
One process; reads the records, changes none.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402

import argparse  # noqa: E402
import json  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402

VERIFY = M.OUT / "verify.jsonl"


def joint_nls(form, X, y, C, start, bound=10.0):
    p, k, n = form.n_constants, C.shape[1], len(y)

    def resid(par):
        f = form(X, par[:p])
        if not np.all(np.isfinite(f)):
            return np.full(n, 1e6)
        return y - f - C @ par[p:]

    lo = np.r_[np.full(p, -bound), np.full(k, -np.inf)]
    hi = np.r_[np.full(p, bound), np.full(k, np.inf)]
    g0 = np.linalg.lstsq(C, y - form(X, start), rcond=None)[0] if np.all(np.isfinite(form(X, start))) else np.zeros(k)
    res = least_squares(resid, np.r_[np.clip(start, -bound + 1e-8, bound - 1e-8), g0], bounds=(lo, hi))
    return float(2 * res.cost), res.x[:p]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=24)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    recs = M.read_done(M.RECORDS)
    us = [u for u in M.light_units() if M.key(u) in recs]
    step = max(1, len(us) // a.limit)
    us = us[step // 2::step][:a.limit]
    rows = []
    for u in us:
        g = recs[M.key(u)]
        d, n = u["d"], u["n"]
        law, _ = M.P26.get_law(d, u["law"])
        tag, cell, par = M.draw_spec(u)
        s = simulate_multi(law, n, u["index"], cell, tag=tag, **par)
        X, y, Z = s.X, s.y, s.Z
        A = multi_criterion(Z).A
        T = np.log(B.as_2d(X))
        V = T - A @ (A.T @ T)
        Bv = B._v_basis(V, B.CF_JV)(V)
        C = Bv - Bv.mean(axis=0)
        f0 = law.parametric(X)
        rng = np.random.default_rng(u["index"])
        jobs = []
        for name in ("bic", "bic_listed"):
            j = g["sel"][name]["j"]
            c = u["cands"][j]
            form = parametrize(c["fitted"] if g["cands"]["src_form"][j] == "fitted" else c["expr"], d)
            jobs.append((name, form, np.array(g["cands"]["theta"][j], float), g["cands"]["rss"][j], g["cands"]["error"][j], form.values))
        if g.get("oracle") and g["oracle"].get("theta") is not None:
            O = parametrize(str(law.expr), d)
            jobs.append(("oracle", O, np.array(g["oracle"]["theta"], float), g["oracle"]["rss"], g["oracle"]["error"], O.values))
        for name, form, th, rss, err, start in jobs:
            f = form(X, th)
            r = y - f
            r = r - C @ np.linalg.lstsq(C, r, rcond=None)[0]
            rss_a = float(r @ r)
            p = form.n_constants
            best = (rss_a, th)
            if p:
                starts = [start] + [start * (1 + 0.5 * rng.standard_normal(p)) + 0.1 * rng.standard_normal(p) for _ in range(3)] + [th]
                for st in starts:
                    try:
                        v, x = joint_nls(form, X, y, C, np.asarray(st, float))
                        if v < best[0]:
                            best = (v, x)
                    except Exception:
                        pass
            err_c = float(np.sqrt(np.mean((f - f0) ** 2)) / f0.std())
            err_best = float(np.sqrt(np.mean((form(X, best[1]) - f0) ** 2)) / f0.std())
            row = dict(key=list(M.key(u)), which=name, p=p, rss=rss, rss_explicit=rss_a, rss_joint=best[0], error=err, error_recomputed=err_c, error_at_joint=err_best,
                       rel_rss_explicit=abs(rss_a - rss) / rss, rel_gain_joint=(rss - best[0]) / rss, bic_gain_joint=float(n * np.log(rss / best[0])))
            rows.append(row)
            print(f"{M.key(u)} {name:10s} p={p} rss {rss:.6f} explicit {rss_a:.6f} joint {best[0]:.6f} (BIC gain {row['bic_gain_joint']:.3f}) "
                  f"error {err:.4f} recomputed {err_c:.4f} at joint {err_best:.4f}", flush=True)
    with open(VERIFY, "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")
    e = np.array([r["rel_rss_explicit"] for r in rows])
    gj = np.array([r["bic_gain_joint"] for r in rows])
    de = np.array([abs(r["error"] - r["error_recomputed"]) for r in rows])
    print(f"\n{len(rows)} estimates on {len(us)} samples. (a) largest relative difference of the RSS by explicit regression: {e.max():.2e}. "
          f"(b) the joint NLS with 5 starts lowers n ln(RSS) by more than 0.01 in {int((gj > 0.01).sum())}, by more than 1 in {int((gj > 1).sum())} "
          f"(largest {gj.max():.3f}). (c) largest absolute difference of the function error: {de.max():.2e}.")


if __name__ == "__main__":
    main()
