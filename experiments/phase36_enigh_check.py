"""Phase 36 (ENIGH), POST HOC: the check of the control-function condition (the J test at the spline) in the application.

    python experiments/phase36_enigh_check.py           # -> phase36/enigh/check.jsonl, check.md (one process, a few minutes)

The check (`symiv.cfcheck.spline_j`) was written after the results of the application and of Phase 37 had been read; nothing
here was specified before the data were analysed. For each share (eight) and sample (all households, each half of the sampling
units) of `phase36_enigh_formula.py`:

  the first step of the procedure, refitted as `symiv.formula_cf.fit_formula` fits it (the seed of the record of Phase 28,
  household size exogenous, variances clustered by primary sampling unit); its tuning must equal that of the record;
  the J test at that spline, with the first-stage correction, and the same statistic with the first stage taken as known;
  P's own J test: the J statistic of the GMM selection of Phase 28 at its formula against chi-squared with K - p degrees of
  freedom (P's weight is clustered, as the check's);
  what the rule F3 of Phase 38 would report, at the levels of its draft (0.05 and 0.05): the procedure's formula if it is
  reported; otherwise P's formula if the check rejects and P's J test does not; otherwise the spline;
  the same check at richer splines in log x, to tell a failure of the condition from a basis too small for the share (the
  cross-validation of the first step stops at J = 8, which it picks for most shares): J raised one and two steps on the grid
  (1, 4, 6, 8, 10, 12) of `phase37_splineci.py` with q held ("u1", "u2"), and two steps with interactions of order 2 ("u2q2");
  and at a richer control spline in the first-stage residual, from the 4 columns of `symiv.baselines.multi.CF_JV` = 5 to 7
  and 11 ("v8", "v12": CF_JV = 8 and 12, set for the first step, the control columns and the check alike), the tuning in
  log x the cross-validated one, and with J also raised two steps ("u2v12");
  a test of the moments alone: Hansen's J of the sieve estimated by two-step efficient GMM on the instruments' moments (no
  control function), with the spline in log x of the first step (and of "u2") as the sieve, the weight clustered, and K - p
  degrees of freedom. It does not use the condition: if it does not reject where the check does, the moments admit a function
  of the sieve and the control-function spline is not one of them, a failure of the condition; if it rejects as well, no
  function of the sieve satisfies the moments (the instruments, or the additive model, fail), and the check says nothing about
  the condition in particular;
  on each half, the Anderson-Rubin statistic on the OTHER half (as `phase28_enigh2.analyse_holdout`) of the sieve estimated by
  GMM on the moments of this half, with the spline basis of its first step, and of the first step itself. That statistic takes
  the estimate as known; for the sieve also the statistic with the variance of the estimate added to that of the moments,
  g2' (S2 + M2 V1 M2')^- g2, with g2 = A2'(y2 - B2 b1), M2 = A2'B2 and V1 = (M1' S1^- M1)^- the variance of the efficient
  GMM estimate b1 on this half (clustered), chi-square with K of the other half;
  on all households, the sieve's share, expenditure elasticity and dw/dlog h at the median household and averaged over the
  interior households (`phase36_enigh_formula.functional`, the points and the floor of the record), with delta-method standard
  errors from the variance of the GMM estimate, next to the spline's and the formula's of the record.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase28_enigh2 as P28  # noqa: E402  (first: it sets the thread variables before NumPy loads)

import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase26 as P26  # noqa: E402
import phase36_enigh_formula as P36  # noqa: E402
from symiv import pcf  # noqa: E402
import symiv.baselines.multi as BM  # noqa: E402
from symiv.baselines.multi import CF_JV, ControlFunctionFit, _Basis, _v_basis  # noqa: E402
from symiv.baselines.multi_exog import fit_control_function_exog  # noqa: E402
from symiv.cfcheck import moments_j, spline_j  # noqa: E402
from symiv.identification import ar_statistic  # noqa: E402

OUT = Path(__file__).parent / "phase36" / "enigh"
LEVEL_S, LEVEL_P = 0.05, 0.05  # the draft levels of F3 (experiments/phase38.py)
OTHER = {"half1": "half2", "half2": "half1"}
GRID = (1, 4, 6, 8, 10, 12)  # that of experiments/phase37_splineci.py


def raised(J: int, steps: int) -> int:
    return GRID[min(GRID.index(J) + steps, len(GRID) - 1)]


def fixed_first(X: np.ndarray, y: np.ndarray, crit, J: int, q: int, jv: int = CF_JV) -> ControlFunctionFit:
    """The first step of `fit_control_function_exog` at the tuning (J, q) instead of the cross-validated one (its last lines),
    with `jv` for CF_JV."""
    T = np.log(X)
    endo = [j for j in range(T.shape[1]) if j not in P28.EXOGENOUS]
    Te = T[:, endo]
    V = Te - crit.A @ (crit.A.T @ Te)
    basis = _Basis.fit(T, J, q)
    Bt, Bv = basis(T), _v_basis(V, jv)(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1], exogenous=list(P28.EXOGENOUS), v_columns=int(Bv.shape[1])))


def task(share: str, sample: str, p28: dict, p36: dict) -> dict:
    out = dict(share=share, sample=sample)
    try:
        t0 = time.time()
        X, y, Z, psu = P28.arrays(dict(share=share, sample=sample, rows=None))
        crit = P28.criterion(Z, psu)
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            first = fit_control_function_exog(X, y, crit, P28.EXOGENOUS, seed=p28["work_seed"])
            ctrl = pcf.control(X, crit, exogenous=P28.EXOGENOUS)
            s = spline_j(X, y, first, ctrl, crit)
            tuning = dict(J=int(first.info["J"]), q=int(first.info["q"]))
            richer = {}
            J0, q0, J2 = tuning["J"], tuning["q"], raised(tuning["J"], 2)
            T = np.log(X)
            sieve = {k: vars(moments_j(Bt, y, crit)) for k, Bt in (("cv", first.basis(T)), ("u2", _Basis.fit(T, J2, q0)(T)))}
            for name, Ju, qu, jv in (("u1", raised(J0, 1), q0, CF_JV), ("u2", J2, q0, CF_JV), ("u2q2", J2, 2, CF_JV),
                                     ("v8", J0, q0, 8), ("v12", J0, q0, 12), ("u2v12", J2, q0, 12)):
                BM.CF_JV = jv  # read at call time by pcf.control and spline_j
                try:
                    g = fixed_first(X, y, crit, Ju, qu, jv)
                    rs = spline_j(X, y, g, pcf.control(X, crit, exogenous=P28.EXOGENOUS), crit)
                finally:
                    BM.CF_JV = CF_JV
                richer[name] = dict(J_basis=Ju, q=qu, jv=jv, columns=int(g.info["columns"]), v_columns=int(g.info["v_columns"]), J=rs.J, df=rs.df, p=rs.p, naive_p=rs.naive_p)
        P = p28["sets"]["P"]
        df_p = max(int(p28["K"]) - int(P["p"]), 1)
        pj = float(chi2.sf(P["J"], df_p))
        if sample in OTHER:
            Xt, yt, Zt, pt = P28.arrays(dict(share=share, sample=OTHER[sample], rows=None))
            ct = P28.criterion(Zt, pt)
            beta = np.asarray(sieve["cv"]["beta"])
            fns = (("sieve", lambda Xn: first.basis(np.log(Xn)) @ beta), ("spline", first))
            B1, B2 = first.basis(np.log(X)), first.basis(np.log(Xt))
            M1, M2 = crit.A.T @ B1, ct.A.T @ B2
            V1 = np.linalg.pinv(M1.T @ np.linalg.pinv(crit.variance(y - B1 @ beta), rcond=1e-12) @ M1, rcond=1e-12)
            r2 = yt - B2 @ beta
            g2 = ct.A.T @ r2
            corrected = float(g2 @ np.linalg.pinv(ct.variance(r2) + M2 @ V1 @ M2.T, rcond=1e-12) @ g2)
            out["holdout"] = dict(ar={k: float(ar_statistic(P28._Fitted(g), Xt, yt, ct, np.empty(0))) for k, g in fns}, sieve_corrected=corrected,
                                  critical=float(chi2.ppf(P28.LEVEL, ct.K)), K=int(ct.K), ar_spline_record=p36["holdout"]["ar"]["spline"])
        if sample == "full":
            B1 = first.basis(np.log(X))
            beta = np.asarray(sieve["cv"]["beta"])
            M1 = crit.A.T @ B1
            V = np.linalg.pinv(M1.T @ np.linalg.pinv(crit.variance(y - B1 @ beta), rcond=1e-12) @ M1, rcond=1e-12)
            med = np.median(P28.sample(None)["X"], axis=0)
            inner, floor = X[P28.points(X)[3]], P28.FLOOR * float(y.std())
            g_of = lambda b: (lambda Xn: first.basis(np.log(Xn)) @ b)  # noqa: E731
            F, left = P36.functional(med, inner, floor, g_of(beta))
            with np.errstate(all="ignore"):
                est = F(g_of(beta))
                jac = np.column_stack([(F(g_of(beta + h * e)) - F(g_of(beta - h * e))) / (2 * h)
                                       for e, h in ((np.eye(len(beta))[k], 1e-6 * max(1.0, abs(beta[k]))) for k in range(len(beta)))])
            se = np.sqrt(np.clip(np.diag(jac @ V @ jac.T), 0, None))
            out["functionals"] = dict(names=["share_med", "elasticity_med", "dlogh_med", "share_mean", "elasticity_mean", "dlogh_mean"],
                                      sieve=P36.num(est), sieve_se=P36.num(se), sieve_left_out=left, spline=p36["spline"], formula=p36["est"],
                                      formula_lo=p36["lo"], formula_hi=p36["hi"])
        reported = bool(p36["reported"])
        f3 = "formula" if reported else ("P" if (s.p < LEVEL_S and pj >= LEVEL_P) else "spline")
        out.update(n=len(y), K=int(crit.K), tuning=tuning, tuning_same=tuning == p36["cf_info"], J=s.J, df=s.df, p=s.p, naive=s.naive, naive_p=s.naive_p,
                   P_expr=P["expr"], P_J=float(P["J"]), P_df=df_p, P_p=pj, reported=reported, F3=f3, columns=int(first.info["columns"]), richer=richer, sieve=sieve,
                   secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    p28 = {P28.key(r): r for r in P26.read(P28.OUT_DEFAULT / "runs.jsonl") if "error" not in r}
    p36 = {P28.key(r): r for r in P26.read(OUT / "runs.jsonl") if "error" not in r}
    recs = []
    for k in p36:
        r = task(*k, p28[k], p36[k])
        recs.append(r)
        print(json.dumps({x: r.get(x) for x in ("share", "sample", "tuning_same", "J", "df", "p", "naive_p", "P_p", "F3", "secs")}), flush=True)
    (OUT / "check.jsonl").write_text("".join(json.dumps(r) + "\n" for r in recs), encoding="utf-8")
    ok = [r for r in recs if "error" not in r]
    L = ["# The check of the control-function condition in the application (POST HOC)", "",
         "Written by `experiments/phase36_enigh_check.py`. The J test at the control-function spline (`symiv.cfcheck.spline_j`), "
         "clustered by primary sampling unit; P's own J test; and what the rule F3 of Phase 38 would report at its draft levels "
         f"({LEVEL_S:g}, {LEVEL_P:g}). The check was written after these data had been analysed.", "",
         f"Units: {len(ok)} of {len(recs)}; the first step has the tuning of the record in {sum(r['tuning_same'] for r in ok)}.", "",
         "| share | sample | n | spline J (df) | p | p, first stage known | P's J (df) | p | formula reported | F3 reports |", "|---|---|---:|---:|---:|---:|---:|---:|---|---|"]
    for r in ok:
        L.append(f"| {r['share']} | {r['sample']} | {r['n']} | {r['J']:.1f} ({r['df']}) | {r['p']:.3g} | {r['naive_p']:.3g} | {r['P_J']:.1f} ({r['P_df']}) | {r['P_p']:.3g} | "
                 f"{'yes' if r['reported'] else 'no'} | {r['F3']} |")
    L += ["", "The check at richer splines in log x: the p-value at the cross-validated tuning (J, q), then with J raised one step "
          "(u1) and two steps (u2) on the grid, q held, and two steps with q = 2 (u2q2); in brackets the number of columns of the "
          "spline in log x. Then the control spline in the first-stage residual with 7 and 11 columns instead of 4 (v8, v12), and "
          "11 columns with J raised two steps (u2v12).", "",
          "| share | sample | (J, q) | cross-validated | u1 | u2 | u2q2 | v8 | v12 | u2v12 |", "|---|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in ok:
        L.append(f"| {r['share']} | {r['sample']} | ({r['tuning']['J']}, {r['tuning']['q']}) | {r['p']:.3g} ({r['columns']}) | "
                 + " | ".join(f"{r['richer'][v]['p']:.3g} ({r['richer'][v]['columns']})" for v in ("u1", "u2", "u2q2")) + " | "
                 + " | ".join(f"{r['richer'][v]['p']:.3g}" for v in ("v8", "v12", "u2v12")) + " |")
    L += ["", "The moments alone: Hansen's J of the sieve (two-step efficient GMM, clustered) with the spline in log x of the first "
          "step and of u2, against the check at the same splines.", "",
          "| share | sample | check, p | sieve J (df) | p | check u2, p | sieve u2 J (df) | p |", "|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in ok:
        a, b = r["sieve"]["cv"], r["sieve"]["u2"]
        L.append(f"| {r['share']} | {r['sample']} | {r['p']:.3g} | {a['J']:.1f} ({a['df']}) | {a['p']:.3g} | {r['richer']['u2']['p']:.3g} | {b['J']:.1f} ({b['df']}) | {b['p']:.3g} |")
    L += ["", "Out of sample: the Anderson-Rubin statistic on the other half of the sieve estimated on the moments of a half, and of "
          "the first step (the control-function spline) of that half; in brackets the statistic of the spline in the record of "
          "`phase36_enigh_formula.py`; and the statistic of the sieve with the variance of its estimate (\"corrected\").", "",
          "| share | estimated on | critical value | sieve | sieve, corrected | spline |", "|---|---|---:|---:|---:|---:|"]
    H = [r for r in ok if "holdout" in r]
    for r in H:
        h = r["holdout"]
        L.append(f"| {r['share']} | {r['sample']} | {h['critical']:.1f} | {h['ar']['sieve']:.1f}{' *' if h['ar']['sieve'] > h['critical'] else ''} | "
                 f"{h['sieve_corrected']:.1f}{' *' if h['sieve_corrected'] > h['critical'] else ''} | "
                 f"{h['ar']['spline']:.1f}{' *' if h['ar']['spline'] > h['critical'] else ''} ({h['ar_spline_record']:.1f}) |")
    L += ["", f"Rejected (*): the sieve in {sum(r['holdout']['ar']['sieve'] > r['holdout']['critical'] for r in H)} of {len(H)}, "
          f"corrected in {sum(r['holdout']['sieve_corrected'] > r['holdout']['critical'] for r in H)} of {len(H)}, "
          f"the spline in {sum(r['holdout']['ar']['spline'] > r['holdout']['critical'] for r in H)} of {len(H)}."]
    L += ["", "On all households: the expenditure elasticity averaged over the interior households and at the median household, by the "
          "formula of the record (reported or not), the control-function spline, and the sieve estimated on the moments (standard "
          "error in brackets).", "",
          "| share | check, p | mean: formula | spline | sieve (se) | median: formula | spline | sieve (se) |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in ok:
        if "functionals" not in r:
            continue
        f = r["functionals"]
        v = lambda x: "-" if x is None else f"{x:.2f}"  # noqa: E731
        L.append(f"| {r['share']} | {r['p']:.2g} | {v(f['formula'][4])} | {v(f['spline'][4])} | {v(f['sieve'][4])} ({v(f['sieve_se'][4])}) | "
                 f"{v(f['formula'][1])} | {v(f['spline'][1])} | {v(f['sieve'][1])} ({v(f['sieve_se'][1])}) |")
    L += ["", "P's formulas (Phase 28):", ""] + [f"- {r['share']}, {r['sample']}: `{r['P_expr']}`" for r in ok if r["sample"] == "full"]
    L += [""] + [f"- ERROR {r['share']} {r['sample']}: {r['error'].splitlines()[-1]}" for r in recs if "error" in r]
    (OUT / "check.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    return 0 if len(ok) == len(recs) else 1


if __name__ == "__main__":
    sys.exit(main())
