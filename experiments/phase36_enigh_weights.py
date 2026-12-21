"""Phase 36 (ENIGH), POST HOC: the survey weights.

    python experiments/phase36_enigh_weights.py [--boot 199]   # -> phase36/enigh/weights.jsonl, weights.md (one process)

The application is unweighted: the procedure estimates a model of the conditional mean of the share given expenditure and
household size, and its estimates average over the households of the sample. Written after the results had been read, two
checks with the expansion factors of the survey (`factor`, the number of households that each one represents), on all
households, for each of the eight shares, at the tuning (J, q) of the first step of the record:

  averages  the expenditure elasticity of the first step (the control-function spline) at the median household and averaged
            over the interior households (`phase36_enigh_formula.functional`: where the fitted share exceeds the floor),
            unweighted as in the paper and weighted by the factors: the sample average against the population average;
  fit       the first step fitted with the factors as weights, in the first stage (the residual of log expenditure on the
            instrument basis) and in the regression of the share on the spline and the control columns, and its elasticities;
            if the model of the conditional mean is right and the sampling depends on the regressors and the instruments
            only, the weighted and the unweighted fits estimate the same function and differ by sampling noise (Solon, Haider
            and Wooldridge 2015, "What are we weighting for?"). The difference of their average elasticities over the interior
            households, with a bootstrap of the primary sampling units (`--boot` resamples, the tuning held, the interior
            points and their factors those of the sample), is a test of that.

The reported formula (food away from home) is not refitted with weights; its weighted average elasticity is given.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase28_enigh2 as P28  # noqa: E402  (first: it sets the thread variables before NumPy loads)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase26 as P26  # noqa: E402
from symiv.baselines.multi import CF_JV, ControlFunctionFit, _Basis, _v_basis  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402

OUT = Path(__file__).parent / "phase36" / "enigh"


def first_step(T: np.ndarray, y: np.ndarray, A: np.ndarray, J: int, q: int, w: np.ndarray | None) -> ControlFunctionFit:
    """The first step at the tuning (J, q) (as `phase36_enigh_check.fixed_first`), by weighted least squares if `w` is given:
    the first-stage residual of log expenditure on the instrument basis A, and the share on the spline in log x and the
    centred control columns."""
    endo = [j for j in range(T.shape[1]) if j not in P28.EXOGENOUS]
    Te = T[:, endo]
    s = np.ones(len(y)) if w is None else np.sqrt(w)
    V = Te - A @ np.linalg.lstsq(A * s[:, None], Te * s[:, None], rcond=None)[0]
    basis = _Basis.fit(T, J, q)
    Bt, Bv = basis(T), _v_basis(V, CF_JV)(V)
    mean = Bv.mean(axis=0) if w is None else (w[:, None] * Bv).sum(axis=0) / w.sum()
    D = np.hstack([Bt, Bv - mean])
    beta = np.linalg.lstsq(D * s[:, None], y * s, rcond=None)[0]
    return ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1]))


def elasticities(g, med: np.ndarray, inner: np.ndarray, wi: np.ndarray, floor: float) -> dict:
    """At the median household; averaged over the interior households where g exceeds the floor, unweighted and weighted."""
    P = np.vstack([med[None, :], inner])
    with np.errstate(all="ignore"):
        v, D = np.asarray(g(P), dtype=float), log_gradient(g, P, P28.H)
        e = 1 + D[:, 0] / v
    keep = v[1:] > floor
    ei, wk = e[1:][keep], wi[keep]
    return dict(median=float(e[0]), mean=float(ei.mean()), mean_w=float((wk * ei).sum() / wk.sum()), left_out=float(1 - keep.mean()))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=199)
    ap.add_argument("--shares", nargs="*", default=None)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    runs = {P28.key(r): r for r in P26.read(OUT / "runs.jsonl") if "error" not in r}
    factor = P28.E.load()["factor"].to_numpy(float)
    recs = []
    for share in a.shares or P28.SHARES:
        t0 = time.time()
        r = runs[(share, "full")]
        X, y, Z, psu = P28.arrays(dict(share=share, sample="full", rows=None))
        assert len(factor) == len(y)
        crit = P28.criterion(Z, psu)
        A, T = crit.A, np.log(X)
        J, q = int(r["cf_info"]["J"]), int(r["cf_info"]["q"])
        med, _, _, inside = P28.points(X)
        inner, wi, floor = X[inside], factor[inside], P28.FLOOR * float(y.std())
        with np.errstate(all="ignore"):
            gu, gw = first_step(T, y, A, J, q, None), first_step(T, y, A, J, q, factor)
            eu, ew = elasticities(gu, med, inner, wi, floor), elasticities(gw, med, inner, wi, floor)
            rec = dict(share=share, n=len(y), tuning=[J, q], unweighted=eu, weighted=ew, record_spline=r["spline"], reported=bool(r["reported"]))
            if r["reported"]:
                f = parametrize(r["selected"]["expr"], X.shape[1])
                th = np.asarray(f.values, float)
                rec["formula"] = elasticities(lambda Xn: f(Xn, th), med, inner, wi, floor)
            # the bootstrap of the primary sampling units: the difference of the fits, at the same points and weights
            units, idx = np.unique(psu, return_inverse=True)
            rows = [np.flatnonzero(idx == k) for k in range(len(units))]
            rng = np.random.default_rng(derived_seed("phase36/enigh/weights", share))
            diff, diff_w = [], []
            for _ in range(a.boot):
                pick = np.concatenate([rows[k] for k in rng.integers(len(units), size=len(units))])
                bu = first_step(T[pick], y[pick], A[pick], J, q, None)
                bw = first_step(T[pick], y[pick], A[pick], J, q, factor[pick])
                xu, xw = elasticities(bu, med, inner, wi, floor), elasticities(bw, med, inner, wi, floor)
                diff.append(xw["mean"] - xu["mean"])
                diff_w.append(xw["mean_w"] - xu["mean_w"])
        dd, dw = ew["mean"] - eu["mean"], ew["mean_w"] - eu["mean_w"]
        se, se_w = float(np.std(diff, ddof=1)), float(np.std(diff_w, ddof=1))
        rec.update(diff=dd, diff_se=se, diff_w=dw, diff_w_se=se_w, boot=a.boot, secs=time.time() - t0)
        recs.append(rec)
        print(f"{share:18s} elasticity mean: unweighted fit {eu['mean']:.3f} (weighted average {eu['mean_w']:.3f}); weighted fit {ew['mean']:.3f} "
              f"({ew['mean_w']:.3f}); difference of the fits {dd:+.3f} (se {se:.3f}); median {eu['median']:.3f} / {ew['median']:.3f}  {time.time() - t0:.0f}s", flush=True)
    (OUT / "weights.jsonl").write_text("".join(json.dumps(P28.jsonable(r)) + "\n" for r in recs), encoding="utf-8")
    L = ["# The survey weights in the application (POST HOC)", "",
         "Written by `experiments/phase36_enigh_weights.py` after the results had been read. All households; the first step at the "
         "tuning of the record, fitted without weights (as in the paper) and with the expansion factors in the first stage and the "
         "regression. Expenditure elasticity at the median household and averaged over the interior households, with the average "
         f"unweighted and weighted by the factors. Difference: weighted fit minus unweighted fit, same averaging; standard error from "
         f"{a.boot} resamples of the primary sampling units, the tuning held.", "",
         "| share | median, unweighted fit | median, weighted fit | mean, unweighted fit | mean, unweighted fit, weighted average | "
         "mean, weighted fit | mean, weighted fit, weighted average | difference of the fits (se) | z |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in recs:
        u, w = r["unweighted"], r["weighted"]
        L.append(f"| {r['share']} | {u['median']:.3f} | {w['median']:.3f} | {u['mean']:.3f} | {u['mean_w']:.3f} | {w['mean']:.3f} | {w['mean_w']:.3f} | "
                 f"{r['diff']:+.3f} ({r['diff_se']:.3f}) | {r['diff'] / r['diff_se']:+.1f} |")
    F = [r for r in recs if "formula" in r]
    if F:
        L += ["", "The reported formula: " + "; ".join(f"{r['share']}, mean elasticity {r['formula']['mean']:.3f}, weighted average {r['formula']['mean_w']:.3f}" for r in F) + "."]
    gap = max(abs(r["unweighted"]["mean_w"] - r["unweighted"]["mean"]) for r in recs)
    L += ["", f"Largest difference between the weighted and the unweighted average of the same (unweighted) fit: {gap:.3f}.", ""]
    (OUT / "weights.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
