"""Phase 35: the extended first step (`symiv.extcf`: LM2, x2, R3) on the two-regressor Engel curves of Phase 28.

POST HOC. Nothing here was specified before the data were analysed. Phase 28 was specified and run with the procedure
P; the distance rule (Phase 32 applies it to these data) and the extended first step (Phases 33 and 34) were chosen
afterwards on simulated samples of 500 to 2,000 independent observations with every regressor endogenous. The constants
(LEVEL_LM = 1e-4, the squared products) were never calibrated on data of this size (32,007 households) or with
clustering. This script was written after the results of Phases 28 and 32 had been read. It runs no search and refits
no candidate; it edits no file of the earlier phases.

    python experiments/phase35_enigh2_extcf.py --part check               # -> phase35/check.jsonl: can the frozen rule be applied as is? (structure only)
    python experiments/phase35_enigh2_extcf.py --part records --adapted   # -> phase35/records.jsonl (resumable: one line per run of Phase 28)
    python experiments/phase35_enigh2_extcf.py --part report              # -> phase35/summary.md, from records.jsonl (and null.jsonl for the reading rule)
    python experiments/phase35_enigh2_extcf.py --part null --workers 2    # -> phase35/null.jsonl, null.md: the adapted test where the condition holds (resumable)
    python experiments/phase35_enigh2_extcf.py --part toy                 # -> phase35/toy.jsonl and the toy section of null.md (resumable)
    python experiments/phase35_enigh2_extcf.py --part nullreport          # null.md again, from null.jsonl and toy.jsonl only
    --shares food_home ...   only these shares;  --samples full half1 half2   only these samples;  --out DIR  another folder
    --draws N (default 25 per share, scheme and sample)  --schemes A B C  --workers N (default 2)

THE FROZEN RULE CANNOT BE APPLIED AS IS, and `--part records` refuses to run without `--adapted`.
`symiv.extcf.fit_extended` is written for the simulations, where every regressor is endogenous. In Phase 28 household
size (x1) is exogenous and is its own instrument: the first-stage residual of log x1 is rounding noise (sd about 1e-15)
and P's first step is `fit_control_function_exog(..., exogenous=[1])`, with a residual spline for log x0 only.
`fit_extended` (i) fits `fit_control_function`, with a residual spline for every regressor, when no first step is passed;
(ii) when the first step of the application is passed, rebuilds the design D with residual splines of BOTH residuals, so
its design is not that of the application's first step (`info["first_step_reproduced"]` is False); and (iii) forms the
products v_j z_k for both j, dividing the rounding-noise residual of log x1 by its own sd: 4 of its 8 product columns
(2 d q = 2*2*2) are noise scaled to unit variance, in LM2 and in x2. `--part check` records these three facts for every
run (the sd of each residual, `first_step_reproduced`, the degrees of freedom) and no value of the test.

THE ADAPTATION (`fit_extended_exog`; labelled "adapted" everywhere; it is not `symiv.extcf` and was not tested by
Phase 34). It is `symiv.extcf.fit_extended` step for step with one change, the change `fit_control_function_exog` makes
to `fit_control_function`: the residuals V are those of the endogenous regressors only. Hence
    design D     the basis in t = (log x0, log x1) at the (J, q) the first step chose, and the centred residual spline
                 of v_0 only: exactly the regression of the application's first step (checked: `first_step_reproduced`);
    products W   v_0 z_k and v_0 (z_k^2 - 1) for the endogenous regressor j = 0 (per-capita expenditure) and BOTH
                 instrument columns k of Z = (log per-capita wages, log household size), v_0 divided by its sample sd
                 and z_k standardised in the sample, by `symiv.extcf.products(V[:, [0]], Z)`: 2 * 1 * 2 = 4 columns
                 (the rule's 2 d q with d counting the endogenous regressors). No product with the residual of household
                 size. The second instrument column is the exogenous regressor itself; it is kept, because the rule
                 says "every instrument column" and v_0 log x1 is not in D;
    LM2          n R^2 of the first-step residual on W residualised on D; chi-square with 4 df; rejects when the
                 p-value is below `extcf.LEVEL_LM`; not robust to heteroskedasticity or to clustering, as in the rule;
    x2           the regression of y on D and the centred W; its part in t.
With `endogenous` = all regressors the function returns what `fit_extended` returns (tests/test_extcf.py).
R3 is `symiv.extcf.report3`, unchanged, on the candidates of Phase 32's record with the adapted LM2.
THIS ADAPTATION WAS FIXED BEFORE ANY STATISTIC OF THE ADAPTED TEST ON THE SURVEY DATA WAS COMPUTED: `--part check`
records structure only, and the code was tried on the data once, before the adaptation was approved, with its output
unread and deleted (later changes of the report were tried on generated outcomes).
A labelled variant, NOT the rule and not used by R3: the same test with the products of the first instrument column only
(log per-capita wages; 2 df), recorded as `not_the_rule.lm2_wages_only`.

THE NULL CALIBRATION (`--part null`), specified before it was run and before the application was read. The adapted
LM2 on the application's own design, with outcomes generated so that the control-function condition holds.
  samples    each of the 8 shares on the whole sample and on half1: the actual X, Z and primary sampling units.
  truth      the application's first-step regression of that run: y = b(t) + g(v_0) + residual r, with b the part in t
             (the "spline", the truth for the distances), g the residual spline, v_0 the first-stage residual.
  scheme A   (main) y* = b(t) + g(v_0) + r w_c, with w_c = +1 or -1 with probability 1/2, one draw per primary sampling
             unit c: a wild bootstrap by cluster. It keeps the heteroskedasticity and the within-cluster dependence of
             the residuals and imposes E[y* | X, Z] = b(t) + g(v_0).
  scheme B   y* = b(t) + g(v_0) + r permuted across households: homoskedastic, independent.
  scheme C   ADDED AFTER THE TOY DIAGNOSIS (below) AND NOT PART OF THE READING RULE. Schemes A and B keep the estimated
             residual v_0 as the truth's control variable, so they are silent about the mechanism the toy diagnosis
             found (the first-stage residual being estimated). Here the regressor is redrawn too: log x0* = the
             first-stage fitted value of log x0 + v*, v* the residuals v_0 permuted across households (a shock
             independent of Z); y* = b(t*) + g(v*) + r w_c as in A. The first stage is then re-estimated on (x0*, Z), so
             the test works with an estimated residual of a known shock. Recorded beside it: LM2 with the true shock v*
             in the place of its estimate (`oracle_lm2`).
  the rule   on each draw, the first step is refitted as the application fits it, `fit_control_function_exog` with the
             work seed of the run, which chooses (J, q) again by cross-validation: this is what the rule does (the
             first step of P is cross-validated on every sample, and `fit_extended` takes its (J, q)), and it is the
             MAIN variant. Second variant, `fixed`: the (J, q) of the run imposed. Then the adapted LM2 and x2.
  recorded   per draw and variant: LM2, df, p-value, rejection at 1e-4; the two Wald p-values and the wages-only LM2
             (not the rule); the distance x2 - spline (in sd of the spline fit of the draw) and the distances of the
             spline and of x2 from the truth b (RMS over the sample, in sd of b).
  draws      25 per share, scheme and sample (200 pooled per scheme and sample; the standard error of a rate is at
             most 3.5 points); seeds `derived_seed("phase35/null", share, sample, scheme, draw)`.

THE READING RULE, fixed before the null part was run. If under scheme A at the application's sample size (the whole
sample, main variant) the adapted LM2 rejects at 1e-4 in more than 10% of draws pooled over shares, a rejection on the
survey data cannot be read as a failure of the control-function condition: R3 is then not reported as the rule's
estimate for the application, and x2 is shown as a description only. If the rate is at most 10%, the application is read
with R3 as the rule defines it. Either way the analysis is post hoc. `--part report` and `--part nullreport` print which
branch applies, from null.jsonl. (The rate on half1 is printed beside it for information.)

THE TOY (`--part toy`): the design of tests/test_multi_exog.py (`exogenous_sample`: x0 endogenous, x1 discrete,
exogenous and its own instrument; E[u | X, Z] = 0.6 v, so the condition holds), with the sd of the structural noise a
parameter (0.03 in the test file) and n in {1,000, 3,000}; seeds 0 to 39 of `numpy.random.default_rng`, first step with
seed 3. Per sample: the adapted LM2 (4 df), the frozen `fit_extended` given the same first step (8 df), and the
adapted LM2 recomputed with (a) the true shock v in the place of the first-stage residual, (b) the residual of a
3-column least-squares first stage (1, z, log x1) in the place of that of the instrument sieve, (c) J + 4, (d) q = 2,
(e) a residual spline of 10 columns in the place of 5.

What is recorded for one run (share, sample), beside the adapted LM2 and x2:
  first step   refitted as Phase 32 does; checks against phase32/records.jsonl: cf_info, the sd of the fit, the
               functionals of the spline (1e-9 relative), the hold-out statistic of the spline, the selection S2 and V2;
  NOT THE RULE two Wald tests of the same four products in the extended regression (coefficients of W residualised on D
               by Frisch-Waugh, residual e of the extended regression): `wald_cluster` with the sandwich variance summed
               within primary sampling units (G/(G-1) correction), and `wald_hc0` with the heteroskedasticity-robust
               variance of independent observations; chi-square with 4 df. Recorded to show how much of LM2 is the
               homoskedastic, independent-observations variance; the rule does not use them;
  effect size  LM2 / n (the partial R^2 of the four products) and the rise in R^2;
  functionals  `phase28_enigh2.functionals` of x2 at the median point of the whole sample and over the interior
               households of the run, as Phase 32 computes them for the spline and the formulas (copied from its record);
  distances    x2 from the spline: RMS over the sample of the difference, in sd of the spline fit (`dist_x2_cf`); the
               formula P selected and the formula S2 selects from x2: RMS of the difference in sd of x2 (the `dist_x2`
               of `symiv.extcf`);
  hold-out     halves: the Anderson-Rubin statistic of x2 on the other half, computed as Phase 32 computes the spline's
               (`ar_statistic(_Fitted(x2), ...)` with the clustered criterion of the other half), same critical value.

No PySR and no Julia are loaded.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase32_enigh2_distance as P32  # noqa: E402  (first: it imports phase28_enigh2 and phase25_common, which set the thread variables)

import argparse  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from functools import lru_cache  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase25_common as C  # noqa: E402
import phase28_enigh2 as P28  # noqa: E402
import phase29_candidates as P29  # noqa: E402
from symiv import extcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.baselines.multi_exog import fit_control_function_exog  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.identification import ar_statistic  # noqa: E402
from symiv.selection2 import select2, verdict2  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase35"
SRC32 = P32.OUT_DIR
D = P28.D
ENDOGENOUS = [j for j in range(D) if j not in P28.EXOGENOUS]
REL = 1e-9
NULL_SAMPLES = ("full", "half1")
SCHEMES = ("A", "B", "C")
DRAWS = 25
RULE_SCHEME, RULE_SAMPLE, RULE_RATE = "A", "full", 0.10  # the reading rule (module docstring)
READING_RULE = ("If under scheme A at the application's sample size (the whole sample, main variant) the adapted LM2 rejects at 1e-4 in more than "
                "10% of draws pooled over shares, a rejection on the survey data cannot be read as a failure of the control-function condition: R3 "
                "is then not reported as the rule's estimate for the application, and x2 is shown as a description only. If the rate is at most "
                "10%, the application is read with R3 as the rule defines it. Either way the analysis is post hoc.")
TOY_N, TOY_NOISE, TOY_SEEDS, TOY_CF_SEED = (1000, 3000), (0.03, 0.06, 0.1, 0.3), 40, 3
OTHER = P32.OTHER
key = P32.key


def fit_extended_exog(X, y, Z, crit, cf, endogenous) -> tuple[extcf.ExtendedFit, dict]:
    """ADAPTED: `symiv.extcf.fit_extended` step for step, with the residuals of the regressors in `endogenous` only
    (module docstring). Returns the fit and what the Wald tests and the effect sizes need."""
    X, Z = B.as_2d(X), B.as_2d(Z)
    y = np.asarray(y, dtype=float)
    T = np.log(X)
    A = crit.A
    endo = list(endogenous)
    Te = T if endo == list(range(T.shape[1])) else T[:, endo]
    V = Te - A @ (A.T @ Te)
    basis, vb = B._Basis.fit(T, cf.info["J"], cf.info["q"]), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    Dm = np.hstack([Bt, Bv - Bv.mean(axis=0)])
    beta = np.linalg.lstsq(Dm, y, rcond=None)[0]
    same = bool(np.allclose(beta[: Bt.shape[1]], cf.beta, rtol=1e-8, atol=1e-10))
    r = y - Dm @ beta
    P = extcf.products(V, Z)
    W = P - Dm @ np.linalg.lstsq(Dm, P, rcond=None)[0]
    rc = r - r.mean()
    fit = W @ np.linalg.lstsq(W, rc, rcond=None)[0]
    lm2 = float(len(rc) * (fit @ fit) / (rc @ rc))
    df = int(W.shape[1])
    bx = np.linalg.lstsq(np.hstack([Dm, P - P.mean(axis=0)]), y, rcond=None)[0]
    xcf = B.ControlFunctionFit(basis, bx[: Bt.shape[1]], dict(cf.info, extended=True, adapted=True))
    ef = extcf.ExtendedFit(cf=cf, xcf=xcf, lm2=lm2, df=df, pvalue=float(chi2.sf(lm2, df)),
                           info=dict(J=cf.info["J"], q=cf.info["q"], first_step_reproduced=same))
    return ef, dict(W=W, r=r, V=V, y=y, coef=bx[Dm.shape[1]:], rank_W=int(np.linalg.matrix_rank(W)))


def wald_tests(W: np.ndarray, r: np.ndarray, psu: np.ndarray) -> dict:
    """NOT THE RULE. Wald tests that the coefficients of the products are zero in the extended regression, with the
    cluster-robust (by `psu`) and the heteroskedasticity-robust sandwich variances. By Frisch-Waugh the coefficients are
    those of the first-step residual r on W (the products residualised on D) and the residual e is that of the extended
    regression."""
    g = np.linalg.lstsq(W, r, rcond=None)[0]
    e = r - W @ g
    bread = np.linalg.inv(W.T @ W)
    S = W * e[:, None]
    _, codes = np.unique(psu, return_inverse=True)
    G = int(codes.max()) + 1
    Sc = np.zeros((G, W.shape[1]))
    np.add.at(Sc, codes, S)
    out = {}
    for name, meat in (("cluster", (Sc.T @ Sc) * G / (G - 1)), ("hc0", S.T @ S)):
        Vg = bread @ meat @ bread
        w = float(g @ np.linalg.solve(Vg, g))
        out[name] = dict(stat=w, df=int(W.shape[1]), pvalue=float(chi2.sf(w, W.shape[1])))
    out["clusters"] = G
    return out


def lm_wages_only(W: np.ndarray, r: np.ndarray, q: int) -> dict:
    """NOT THE RULE. LM2 with the products of the first instrument column only (v_j z_0 and v_j (z_0^2 - 1)): the
    columns j q and d q + j q of the residualised products W (the order of `symiv.extcf.products`)."""
    half = W.shape[1] // 2
    Ws = W[:, [c for c in range(W.shape[1]) if (c % half) % q == 0]]
    rc = r - r.mean()
    fit = Ws @ np.linalg.lstsq(Ws, rc, rcond=None)[0]
    lm = float(len(rc) * (fit @ fit) / (rc @ rc))
    return dict(lm2=lm, df=int(Ws.shape[1]), pvalue=float(chi2.sf(lm, Ws.shape[1])))


def lm_general(T: np.ndarray, y: np.ndarray, Z: np.ndarray, V: np.ndarray, J: int, q: int, Jv: int = B.CF_JV) -> tuple[float, int, float]:
    """The LM2 computation of `symiv.extcf.fit_extended` with any residual matrix V, basis (J, q) and residual spline
    of Jv columns: (LM2, df, sd of the first-step residual). For the diagnostics of the toy and scheme C's oracle."""
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, Jv)
    Bt, Bv = basis(T), vb(V)
    Dm = np.hstack([Bt, Bv - Bv.mean(axis=0)])
    r = y - Dm @ np.linalg.lstsq(Dm, y, rcond=None)[0]
    P = extcf.products(V, Z)
    W = P - Dm @ np.linalg.lstsq(Dm, P, rcond=None)[0]
    rc = r - r.mean()
    fit = W @ np.linalg.lstsq(W, rc, rcond=None)[0]
    return float(len(rc) * (fit @ fit) / (rc @ rc)), int(W.shape[1]), float(r.std())


def first_step_at(X: np.ndarray, y: np.ndarray, crit, J: int, q: int) -> B.ControlFunctionFit:
    """The application's first-step regression at a given (J, q): the last lines of `fit_control_function_exog`."""
    T = np.log(B.as_2d(X))
    A = crit.A
    V = T[:, ENDOGENOUS] - A @ (A.T @ T[:, ENDOGENOUS])
    basis, vb = B._Basis.fit(T, J, q), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    beta = np.linalg.lstsq(np.hstack([Bt, Bv - Bv.mean(axis=0)]), y, rcond=None)[0]
    return B.ControlFunctionFit(basis, beta[: Bt.shape[1]], dict(J=J, q=q, columns=Bt.shape[1], exogenous=sorted(P28.EXOGENOUS), v_columns=int(Bv.shape[1])))


def structure(r: dict) -> dict:
    """`--part check`: what `symiv.extcf.fit_extended` does with the application's sample, structure only (no statistic)."""
    u = dict(share=r["share"], sample=r["sample"], rows=r.get("rows"))
    X, y, Z, psu = P28.arrays(u)
    crit = P28.criterion(Z, psu)
    T = np.log(X)
    V = T - crit.A @ (crit.A.T @ T)
    cf = fit_control_function_exog(X, y, crit, P28.EXOGENOUS, seed=r["work_seed"])
    with np.errstate(all="ignore"):
        e = extcf.fit_extended(X, y, Z, crit, seed=r["work_seed"], cf=cf)
        ea, _ = fit_extended_exog(X, y, Z, crit, cf, ENDOGENOUS)
    return P28.jsonable(dict(share=r["share"], sample=r["sample"], n=len(y), residual_sd=V.std(axis=0).tolist(), cf_info=cf.info,
                             frozen=dict(first_step_reproduced=e.info["first_step_reproduced"], df=e.df,
                                         product_columns_on_rounding_noise=int(e.df // D * len(P28.EXOGENOUS))),
                             adapted=dict(first_step_reproduced=ea.info["first_step_reproduced"], df=ea.df)))


def task(r: dict, r32: dict) -> dict:
    warnings.filterwarnings("ignore")
    u = dict(share=r["share"], sample=r["sample"], rows=r.get("rows"))
    out = dict(share=r["share"], sample=r["sample"])
    try:
        t0 = time.time()
        X, y, Z, psu = P28.arrays(u)
        med_all = np.median(P28.sample(u["rows"])["X"], axis=0)
        _, _, _, inner = P28.points(X)
        n, K, ws = len(y), r["K"], r["work_seed"]
        crit = P28.criterion(Z, psu)
        cf = fit_control_function_exog(X, y, crit, P28.EXOGENOUS, seed=ws)
        v_cf = np.asarray(cf(X), dtype=float)
        sd_cf = float(v_cf.std())
        floor = P28.FLOOR * float(y.std())
        ef, aux = fit_extended_exog(X, y, Z, crit, cf, ENDOGENOUS)
        x2 = ef.xcf
        v_x2 = np.asarray(x2(X), dtype=float)
        sd_x2 = float(v_x2.std())
        rej = bool(ef.rejects)
        wald = wald_tests(aux["W"], aux["r"], psu)
        wages = lm_wages_only(aux["W"], aux["r"], Z.shape[1])
        yc = aux["y"] - aux["y"].mean()
        e_ext = aux["r"] - aux["W"] @ np.linalg.lstsq(aux["W"], aux["r"], rcond=None)[0]
        r2_cf, r2_x2 = float(1 - aux["r"] @ aux["r"] / (yc @ yc)), float(1 - e_ext @ e_ext / (yc @ yc))

        # R3 on the candidates of Phase 32's record (their dist_cf is from the first step reproduced here)
        cands = r32["cands"]
        s2 = select2(cands, n)
        v2 = bool(verdict2(s2, K))
        kind, c3 = extcf.report3(cands, n, K, rej)
        fun_x2 = P28.functionals(x2, X, med_all, inner, floor)
        fun = dict(P=r32["functionals"].get("P"), S2=r32["functionals"].get("S2"), cf=r32["functionals"]["cf"], x2=fun_x2)
        fun["R3"] = fun["S2"] if kind == "formula" else fun["x2"] if kind == "xcf" else fun["cf"]
        fun_cf_here = P28.functionals(cf, X, med_all, inner, floor)

        dist = dict(x2_cf=P29.dist(v_x2, v_cf, sd_cf))
        for name in ("P", "S2"):
            c = r32.get(name)
            if c is not None and c.get("expr") is not None:
                g = C.formula_function(c["expr"], D)
                with np.errstate(all="ignore"):
                    v = np.broadcast_to(np.asarray(g(X), dtype=float).reshape(-1), (n,))
                dist[name + "_x2"] = P29.dist(v, v_x2, sd_x2)
                dist[name + "_cf"] = c["dist_cf"]

        checks = dict(first_step_reproduced=bool(ef.info["first_step_reproduced"]), cf_info_ok=P28.jsonable(cf.info) == r32["cf_info"],
                      sd_cf_ok=P29.close(sd_cf, r32["sd_cf"], REL),
                      functionals_cf_ok=bool(P32.same(fun_cf_here["median"], r32["functionals"]["cf"]["median"])
                                             and P32.same(fun_cf_here["interior"], r32["functionals"]["cf"]["interior"])),
                      selection_ok=bool(s2 is not None and r32["S2"] is not None and s2["fitted"] == r32["S2"]["expr"] and v2 == r32["V2"]),
                      n_ok=bool(n == r32["n"] and K == r32["K"]), products_full_rank=bool(aux["rank_W"] == ef.df))

        holdout = None
        if r["sample"] != "full":
            ut = dict(u, sample=OTHER[r["sample"]])
            Xt, yt, Zt, pt = P28.arrays(ut)
            crit_t = P28.criterion(Zt, pt)
            critical = float(chi2.ppf(P28.LEVEL, crit_t.K))
            ar = dict(r32["holdout"]["ar"])
            ar_cf = float(ar_statistic(P28._Fitted(cf), Xt, yt, crit_t, np.empty(0)))
            ar["x2"] = float(ar_statistic(P28._Fitted(x2), Xt, yt, crit_t, np.empty(0)))
            holdout = dict(fit=r["sample"], test=OTHER[r["sample"]], K_test=crit_t.K, critical=critical, ar=ar,
                           rejected={k: bool(v > critical) for k, v in ar.items()})
            checks["holdout_cf_ok"] = bool(P29.close(ar_cf, r32["holdout"]["ar"]["cf"], REL) and P29.close(critical, r32["holdout"]["critical"], REL))

        out.update(post_hoc=True, adapted=True, n=n, psus=r["psus"], K=K, work_seed=ws, cf_info=P28.jsonable(cf.info), sd_cf=sd_cf, sd_x2=sd_x2,
                   sd_y=float(y.std()), median_point=med_all.tolist(), n_interior=int(inner.sum()), endogenous=ENDOGENOUS,
                   instrument_columns=int(Z.shape[1]), residual_sd=aux["V"].std(axis=0).tolist(), LEVEL_LM=extcf.LEVEL_LM,
                   lm2=ef.lm2, df=ef.df, pvalue=ef.pvalue, rejects=rej, lm2_over_n=ef.lm2 / n, r2_cf=r2_cf, r2_x2=r2_x2,
                   product_coefficients=aux["coef"].tolist(), not_the_rule=dict(wald_cluster=wald["cluster"], wald_hc0=wald["hc0"], clusters=wald["clusters"], lm2_wages_only=wages),
                   V2=v2, R2=r32["R2"], R3=kind, R3_formula=None if c3 is None else c3["fitted"], P=r32.get("P"), S2=r32.get("S2"),
                   same_candidate=r32.get("same_candidate"), functionals=fun, dist=dist, holdout=holdout, checks=checks,
                   reproduced=bool(all(checks.values())), secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return P28.jsonable(out)


def sources():
    runs = {key(r): r for r in P29.read(P32.SRC_DIR / "runs.jsonl") if "error" not in r}
    r32 = {key(r): r for r in P29.read(SRC32 / "records.jsonl") if "error" not in r}
    return runs, r32


def run_check(out_dir: Path, shares, samples) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "check.jsonl"
    runs, _ = sources()
    done = {key(r) for r in P29.read(path)}
    todo = [u for u in P28.units(shares, None) if u["sample"] in samples and key(u) not in done]
    for i, u in enumerate(todo, 1):
        s = structure(runs[key(u)])
        P29.append(path, s)
        print(f"[{i}/{len(todo)}] {u['share']:17s} {u['sample']:5s} residual sd {s['residual_sd'][0]:.3g}, {s['residual_sd'][1]:.3g}; frozen fit_extended: "
              f"first step reproduced {s['frozen']['first_step_reproduced']}, df {s['frozen']['df']} ({s['frozen']['product_columns_on_rounding_noise']} on "
              f"rounding noise); adapted: reproduced {s['adapted']['first_step_reproduced']}, df {s['adapted']['df']}", flush=True)
    recs = P29.read(path)
    bad = sum(r["frozen"]["first_step_reproduced"] for r in recs)
    print(f"{len(recs)} runs checked -> {path}; the frozen fit_extended reproduces the application's first step in {bad}; the adapted one in "
          f"{sum(r['adapted']['first_step_reproduced'] for r in recs)}")
    return 0


def run(out_dir: Path, shares, samples) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "records.jsonl"
    runs, r32 = sources()
    done = {key(r) for r in P29.read(path) if "error" not in r}
    todo = [u for u in P28.units(shares, None) if u["sample"] in samples and key(u) not in done]
    missing = [key(u) for u in todo if key(u) not in runs or key(u) not in r32]
    if missing:
        raise SystemExit(f"no record of Phase 28 or Phase 32 for {missing}")
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done) -> {path}", flush=True)
    t0, n_err, n_bad = time.time(), 0, 0
    for i, u in enumerate(todo, 1):
        out = task(runs[key(u)], r32[key(u)])
        P29.append(path, out)
        tag = f"[{i}/{len(todo)}] {u['share']:17s} {u['sample']:5s}"
        if "error" in out:
            n_err += 1
            print(f"{tag} ERROR {out['error'].strip().splitlines()[-1]}", flush=True)
        else:
            n_bad += not out["reproduced"]
            print(f"{tag} {out['secs']:5.1f}s reproduced={out['reproduced']}" + ("" if out["reproduced"] else f" {out['checks']}")
                  + f"  {time.time() - t0:5.0f}s elapsed", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  records done: {len(todo)} written, {n_err} errors, {n_bad} not reproduced, {time.time() - t0:.0f}s", flush=True)
    return 1 if n_err or n_bad else 0


# ------------------------------------------------------------------ the null calibration (module docstring)


def null_key(r: dict) -> tuple:
    return (r["share"], r["sample"], r["scheme"], r["draw"])


@lru_cache(maxsize=2)
def null_base(share: str, smp: str) -> dict:
    """The truth of the null draws of one run: the application's first-step regression on the actual sample."""
    u = dict(share=share, sample=smp, rows=None)
    X, y, Z, psu = P28.arrays(u)
    crit = P28.criterion(Z, psu)
    ws = P28.work_seed(u)
    cf = fit_control_function_exog(X, y, crit, P28.EXOGENOUS, seed=ws)
    T = np.log(X)
    A = crit.A
    fitted_t0 = A @ (A.T @ T[:, ENDOGENOUS])
    V = T[:, ENDOGENOUS] - fitted_t0
    basis, vb = B._Basis.fit(T, cf.info["J"], cf.info["q"]), B._v_basis(V, B.CF_JV)
    Bt, Bv = basis(T), vb(V)
    mean_v = Bv.mean(axis=0)
    Dm = np.hstack([Bt, Bv - mean_v])
    beta = np.linalg.lstsq(Dm, y, rcond=None)[0]
    if not np.allclose(beta[: Bt.shape[1]], cf.beta, rtol=1e-8, atol=1e-10):
        raise RuntimeError(f"the first step of {share} {smp} is not reproduced")
    _, codes = np.unique(psu, return_inverse=True)
    return dict(X=X, Z=Z, psu=psu, crit=crit, ws=ws, cf=cf, T=T, V=V, fitted_t0=fitted_t0, vb=vb, mean_v=mean_v, beta_v=beta[Bt.shape[1]:],
                b=Bt @ beta[: Bt.shape[1]], g=(Bv - mean_v) @ beta[Bt.shape[1]:], r=y - Dm @ beta, codes=codes, G=int(codes.max()) + 1, n=len(y))


def null_measures(X, y, Z, crit, psu, cf, truth) -> dict:
    """The adapted test and x2 on one generated sample with the first step `cf`."""
    ef, aux = fit_extended_exog(X, y, Z, crit, cf, ENDOGENOUS)
    wald = wald_tests(aux["W"], aux["r"], psu)
    wages = lm_wages_only(aux["W"], aux["r"], Z.shape[1])
    v_cf, v_x2 = np.asarray(cf(X), dtype=float), np.asarray(ef.xcf(X), dtype=float)
    sd_t = float(truth.std())
    return dict(J=cf.info["J"], q=cf.info["q"], lm2=ef.lm2, df=ef.df, pvalue=ef.pvalue, rejects=bool(ef.rejects),
                first_step_reproduced=bool(ef.info["first_step_reproduced"]), wald_cluster_p=wald["cluster"]["pvalue"], wald_hc0_p=wald["hc0"]["pvalue"],
                lm2_wages_only=wages["lm2"], p_wages_only=wages["pvalue"], d_x2_cf=P29.dist(v_x2, v_cf, float(v_cf.std())),
                d_cf_truth=P29.dist(v_cf, truth, sd_t), d_x2_truth=P29.dist(v_x2, truth, sd_t))


def null_draw(share: str, smp: str, scheme: str, i: int) -> dict:
    out = dict(share=share, sample=smp, scheme=scheme, draw=i)
    try:
        t0 = time.time()
        b = null_base(share, smp)
        seed = derived_seed("phase35/null", share, smp, scheme, i)
        rng = np.random.default_rng(seed)
        X, Z, n = b["X"], b["Z"], b["n"]
        oracle = None
        if scheme == "A":
            y, truth = b["b"] + b["g"] + b["r"] * rng.choice([-1.0, 1.0], size=b["G"])[b["codes"]], b["b"]
        elif scheme == "B":
            y, truth = b["b"] + b["g"] + b["r"][rng.permutation(n)], b["b"]
        elif scheme == "C":
            v_true = b["V"][rng.permutation(n)]
            X = X.copy()
            X[:, ENDOGENOUS] = np.exp(b["fitted_t0"] + v_true)
            truth = np.asarray(b["cf"](X), dtype=float)
            y = truth + (b["vb"](v_true) - b["mean_v"]) @ b["beta_v"] + b["r"] * rng.choice([-1.0, 1.0], size=b["G"])[b["codes"]]
        else:
            raise ValueError(scheme)
        cf = fit_control_function_exog(X, y, b["crit"], P28.EXOGENOUS, seed=b["ws"])
        main = null_measures(X, y, Z, b["crit"], b["psu"], cf, truth)
        Jr, qr = b["cf"].info["J"], b["cf"].info["q"]
        fixed = main if (main["J"], main["q"]) == (Jr, qr) else null_measures(X, y, Z, b["crit"], b["psu"], first_step_at(X, y, b["crit"], Jr, qr), truth)
        if scheme == "C":
            oracle = lm_general(np.log(X), y, Z, v_true, main["J"], main["q"])[0]
        out.update(seed=seed, n=n, clusters=b["G"], J_run=Jr, q_run=qr, main=main, fixed=fixed, oracle_lm2=oracle, secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return P28.jsonable(out)


def null_chunk(share: str, smp: str, items: list) -> list[dict]:
    warnings.filterwarnings("ignore")
    return [null_draw(share, smp, scheme, i) for scheme, i in items]


def run_null(out_dir: Path, shares, samples, schemes, draws: int, workers: int, chunk: int = 5) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "null.jsonl"
    null_report(out_dir)  # null.md with the reading rule is on disk before any draw of this call
    done = {null_key(r) for r in P29.read(path) if "error" not in r}
    jobs = []
    for smp in samples:
        for share in shares:
            items = [(sc, i) for sc in schemes for i in range(draws) if (share, smp, sc, i) not in done]
            jobs += [(share, smp, items[k: k + chunk]) for k in range(0, len(items), chunk)]
    total = sum(len(j[2]) for j in jobs)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} draws to do ({len(done)} done), {workers} workers -> {path}", flush=True)
    t0, n_done, n_err, secs = time.time(), 0, 0, []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(null_chunk, *j) for j in jobs]
        for f in as_completed(futs):
            for rec in f.result():
                P29.append(path, rec)
                n_done += 1
                n_err += "error" in rec
                if "error" in rec:
                    print(f"ERROR {null_key(rec)} {rec['error'].strip().splitlines()[-1]}", flush=True)
                else:
                    secs.append(rec["secs"])
            print(f"[{n_done}/{total}] {time.time() - t0:6.0f}s elapsed, mean {np.mean(secs) if secs else float('nan'):.2f}s per draw", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  null draws done: {n_done} written, {n_err} errors, {time.time() - t0:.0f}s wall", flush=True)
    null_report(out_dir)
    return 1 if n_err else 0


# ------------------------------------------------------------------ the toy (module docstring)


def toy_sample(n: int, seed: int, noise: float):
    """`exogenous_sample` of tests/test_multi_exog.py, draw for draw, with the sd of the structural noise a parameter
    (0.03 there). Also returns the first-stage shock v."""
    rng = np.random.default_rng(seed)
    z = rng.standard_normal(n)
    x1 = rng.choice([2.0, 3.0, 4.0, 5.0, 6.0, 7.0], p=[0.15, 0.25, 0.3, 0.18, 0.08, 0.04], size=n)
    v = 0.5 * rng.standard_normal(n)
    x0 = np.exp(0.7 * z - 0.4 * np.log(x1) + v)
    f0 = 0.4 - 0.5 * np.log(x0) + 0.3 * np.log(x1) + 0.1 * np.log(x0) * np.log(x1)
    y = f0 + 0.6 * v + noise * rng.standard_normal(n)
    return np.column_stack([x0, x1]), y, np.column_stack([z, np.log(x1)]), v


def toy_task(n: int, noise: float, seed: int) -> dict:
    X, y, Z, v = toy_sample(n, seed, noise)
    crit = multi_criterion(Z)
    cf = fit_control_function_exog(X, y, crit, [1], seed=TOY_CF_SEED)
    J, q = cf.info["J"], cf.info["q"]
    T, A = np.log(X), crit.A
    Vh = T[:, [0]] - A @ (A.T @ T[:, [0]])
    Lz = np.column_stack([np.ones(n), Z])
    Vo = T[:, [0]] - Lz @ np.linalg.lstsq(Lz, T[:, [0]], rcond=None)[0]
    ef, _ = fit_extended_exog(X, y, Z, crit, cf, [0])
    with np.errstate(all="ignore"):
        fz = extcf.fit_extended(X, y, Z, crit, seed=TOY_CF_SEED, cf=cf)
    lm_rule, df, sd_r = lm_general(T, y, Z, Vh, J, q)
    return P28.jsonable(dict(n=n, noise=noise, seed=seed, K=int(A.shape[1]), J=J, q=q, lm2=ef.lm2, df=ef.df, pvalue=ef.pvalue, rejects=bool(ef.rejects),
                             lm2_general_equal=bool(P29.close(lm_rule, ef.lm2, 1e-9)), frozen=dict(lm2=fz.lm2, df=fz.df, pvalue=fz.pvalue, rejects=bool(fz.rejects)),
                             sd_residual=sd_r, sd_shock_absorbed=float(0.6 * (v - Vh[:, 0]).std()),
                             diag=dict(true_v=lm_general(T, y, Z, v[:, None], J, q)[0], ols_first_stage=lm_general(T, y, Z, Vo, J, q)[0],
                                       J_plus_4=lm_general(T, y, Z, Vh, J + 4, q)[0], q_2=lm_general(T, y, Z, Vh, J, 2)[0],
                                       Jv_10=lm_general(T, y, Z, Vh, J, q, 10)[0])))


def run_toy(out_dir: Path) -> int:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "toy.jsonl"
    done = {(r["n"], r["noise"], r["seed"]) for r in P29.read(path)}
    todo = [(n, s, seed) for n in TOY_N for s in TOY_NOISE for seed in range(TOY_SEEDS) if (n, s, seed) not in done]
    t0 = time.time()
    for i, t in enumerate(todo, 1):
        P29.append(path, toy_task(*t))
        if i % 40 == 0 or i == len(todo):
            print(f"[{i}/{len(todo)}] toy {time.time() - t0:5.0f}s", flush=True)
    null_report(out_dir)
    return 0


# ------------------------------------------------------------------ null.md (from null.jsonl and toy.jsonl only)


def reading_branch(out_dir: Path) -> dict:
    """Which branch of the reading rule applies, from null.jsonl."""
    recs = [r for r in P29.read(out_dir / "null.jsonl") if "error" not in r]

    def rate(smp):
        rr = [r for r in recs if r["scheme"] == RULE_SCHEME and r["sample"] == smp]
        k = sum(r["main"]["rejects"] for r in rr)
        return dict(draws=len(rr), rejections=k, rate=k / len(rr) if rr else None, shares=len({r["share"] for r in rr}))

    full, half = rate(RULE_SAMPLE), rate("half1")
    if not full["draws"]:
        branch, text = None, ("**The null calibration has not been run** (no draw of scheme A on the whole sample in `null.jsonl`): no branch of the "
                              "reading rule applies yet, and until one does R3 is not to be read as the rule's estimate for the application.")
    else:
        branch = "not_read" if full["rate"] > RULE_RATE else "read"
        head = (f"Under scheme A on the whole sample (main variant) the adapted LM2 rejects at 1e-4 in {full['rejections']} of {full['draws']} draws "
                f"({100 * full['rate']:.1f}%) pooled over {full['shares']} shares")
        if half["draws"]:
            head += f" (on half1, for information: {half['rejections']} of {half['draws']}, {100 * half['rate']:.1f}%)"
        if branch == "read":
            text = (head + f": at most {100 * RULE_RATE:g}%. **The second branch applies: the application is read with R3 as the rule defines it.** "
                    "The analysis is post hoc either way.")
        else:
            text = (head + f": more than {100 * RULE_RATE:g}%. **The first branch applies: a rejection on the survey data cannot be read as a failure "
                    "of the control-function condition; R3 is not reported as the rule's estimate for the application, and x2 is shown as a "
                    "description only.** The analysis is post hoc either way.")
    return dict(branch=branch, text=text, full=full, half1=half)


def pct(k: int, n: int) -> str:
    """A rate in percent with its binomial standard error (for a count of 0 or n: the 95% bound of the rule of three)."""
    if not n:
        return "–"
    p = k / n
    if k in (0, n):
        return f"{100 * p:.1f}% ({'<' if k == 0 else '>'} {100 * (3 / n if k == 0 else 1 - 3 / n):.1f}% at 95%)"
    return f"{100 * p:.1f}% (se {100 * math.sqrt(p * (1 - p) / n):.1f})"


def null_report(out_dir: Path) -> None:
    recs_all = P29.read(out_dir / "null.jsonl")
    recs = [r for r in recs_all if "error" not in r]
    toy = P29.read(out_dir / "toy.jsonl")
    L: list[str] = []
    w = L.append
    br = reading_branch(out_dir)
    w("# Phase 35: the adapted LM2 where the control-function condition holds — null calibration\n")
    w("Written by `experiments/phase35_enigh2_extcf.py` (`--part null`, `--part toy`, `--part nullreport`) from `null.jsonl` and `toy.jsonl` and "
      "from nothing else. The design, the schemes and the reading rule are in the docstring of the script and were written before the null part "
      "was run and before any statistic of the adapted test on the survey outcomes was computed. Outcomes here are generated; no survey outcome "
      "enters a test of this file except through the first-step fit and its residuals, which define the truth and the errors.\n")
    w("## The reading rule (fixed before the null part was run)\n")
    w("> " + READING_RULE + "\n")
    w(br["text"] + "\n")

    cells = [(sc, smp) for smp in NULL_SAMPLES for sc in SCHEMES if any(r["scheme"] == sc and r["sample"] == smp for r in recs)]
    shares = [s for s in P28.SHARES if any(r["share"] == s for r in recs)]
    SCH = {"A": "A: wild by PSU (main)", "B": "B: permuted residuals", "C": "C: regressor redrawn, wild by PSU (not in the reading rule)"}

    def sel(sc, smp, share=None):
        return [r for r in recs if r["scheme"] == sc and r["sample"] == smp and (share is None or r["share"] == share)]

    if recs:
        w("## 1. Design as run\n")
        w(f"- draws: {len(recs_all)} records, {len(recs_all) - len(recs)} with an error; shares {len(shares)}; first step reproduced inside the adapted "
          f"function in {sum(r['main']['first_step_reproduced'] and r['fixed']['first_step_reproduced'] for r in recs)} of {len(recs)} draws")
        for sc, smp in cells:
            rr = sel(sc, smp)
            per = sorted({len(sel(sc, smp, s)) for s in shares})
            w(f"- scheme {sc}, {smp}: {len(rr)} draws ({'/'.join(map(str, per))} per share), n = {rr[0]['n']:,}, {rr[0]['clusters']:,} clusters, "
              f"{np.mean([r['secs'] for r in rr]):.1f} s per draw")
        w(f"- worker-seconds in all: {sum(r['secs'] for r in recs):.0f}")
        w("")
        w("Scheme A: y* = b(t) + g(v_0) + r w_c, a sign per primary sampling unit. Scheme B: the residuals permuted across households. Scheme C "
          "(added after the toy diagnosis of Section 6; not part of the reading rule): log x0 redrawn as its first-stage fitted value plus a permuted "
          "residual, the outcome generated with that shock, the first stage re-estimated. Main variant: the first step re-cross-validated on each "
          "draw, as the rule does; fixed variant: the (J, q) of the run imposed. The reference distribution of LM2 is chi-squared with 4 degrees of "
          f"freedom: median {chi2.ppf(0.5, 4):.2f}, mean 4, rejection at 1e-4 above {chi2.isf(1e-4, 4):.1f}.\n")

        for sec, var, title in ((2, "main", "Rejection rates, main variant (first step re-cross-validated)"),
                                (3, "fixed", "Rejection rates, fixed variant (the (J, q) of the run imposed)")):
            w(f"## {sec}. {title}\n")
            w("Pooled over shares. Rates with their binomial standard errors. The Wald tests and the wages-only LM2 are not the rule.\n")
            w("| Scheme | Sample | Draws | LM2 rejects at 1e-4 | at 1% | at 5% | Median LM2 | Mean LM2 | Clustered Wald: p < 5% | p < 1e-4 | Het.-robust Wald: "
              "p < 5% | Wages-only LM2 (2 df): p < 1e-4 | p < 5% |" + (" Draws with another (J, q) than the run |" if var == "main" else ""))
            w("|---|---|---|---|---|---|---|---|---|---|---|---|---|" + ("---|" if var == "main" else ""))
            for sc, smp in cells:
                rr = sel(sc, smp)
                m = [r[var] for r in rr]
                N = len(m)
                row = (f"| {SCH[sc]} | {smp} | {N} | {sum(x['rejects'] for x in m)}: {pct(sum(x['rejects'] for x in m), N)} | "
                       f"{pct(sum(x['pvalue'] < 0.01 for x in m), N)} | {pct(sum(x['pvalue'] < 0.05 for x in m), N)} | "
                       f"{np.median([x['lm2'] for x in m]):.2f} | {np.mean([x['lm2'] for x in m]):.2f} | {pct(sum(x['wald_cluster_p'] < 0.05 for x in m), N)} | "
                       f"{pct(sum(x['wald_cluster_p'] < 1e-4 for x in m), N)} | {pct(sum(x['wald_hc0_p'] < 0.05 for x in m), N)} | "
                       f"{pct(sum(x['p_wages_only'] < 1e-4 for x in m), N)} | {pct(sum(x['p_wages_only'] < 0.05 for x in m), N)} |")
                if var == "main":
                    row += f" {sum((r['main']['J'], r['main']['q']) != (r['J_run'], r['q_run']) for r in rr)} |"
                w(row)
            w("")

        w("## 4. By share (main variant)\n")
        w("Per cell: rejections at 1e-4 / draws; rejections at 5%; median LM2.\n")
        w("| Share | (J, q) of the run: full, half1 | " + " | ".join(f"{sc}, {smp}" for sc, smp in cells) + " |")
        w("|---|---|" + "---|" * len(cells))
        for s in shares:
            jq = []
            for smp in NULL_SAMPLES:
                rr = [r for r in recs if r["share"] == s and r["sample"] == smp]
                jq.append(f"({rr[0]['J_run']}, {rr[0]['q_run']})" if rr else "–")
            row = []
            for sc, smp in cells:
                m = [r["main"] for r in sel(sc, smp, s)]
                row.append(f"{sum(x['rejects'] for x in m)}/{len(m)}; {sum(x['pvalue'] < 0.05 for x in m)}; {np.median([x['lm2'] for x in m]):.2f}" if m else "–")
            w(f"| {s} | {', '.join(jq)} | " + " | ".join(row) + " |")
        w("")

        w("## 5. What the extended regression costs when the condition holds (main variant)\n")
        w("Distances from the truth b (the part in t of the regression the outcomes were generated from): root mean square over the sample, in sd of "
          "b. x2 − spline: in sd of the spline fit of the draw. \"Farther\": x2 is farther from the truth than the spline of the same draw.\n")
        w("| Scheme | Sample | Draws | Median spline − truth | Median x2 − truth | x2 farther, all draws | Median x2 − spline | Maximum x2 − spline | "
          "Draws rejecting at 1e-4 | x2 farther among them | Draws rejecting at 5% | x2 farther among them | Median x2 − truth among them | "
          "Median spline − truth among them |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for sc, smp in cells:
            m = [r["main"] for r in sel(sc, smp)]
            rj, r5 = [x for x in m if x["rejects"]], [x for x in m if x["pvalue"] < 0.05]
            far = lambda xs: sum(x["d_x2_truth"] > x["d_cf_truth"] for x in xs)  # noqa: E731
            w(f"| {SCH[sc]} | {smp} | {len(m)} | {np.median([x['d_cf_truth'] for x in m]):.4f} | {np.median([x['d_x2_truth'] for x in m]):.4f} | "
              f"{far(m)} of {len(m)} | {np.median([x['d_x2_cf'] for x in m]):.4f} | {max(x['d_x2_cf'] for x in m):.4f} | {len(rj)} | "
              f"{f'{far(rj)} of {len(rj)}' if rj else '–'} | {len(r5)} | {f'{far(r5)} of {len(r5)}' if r5 else '–'} | "
              f"{f3x(np.median([x['d_x2_truth'] for x in r5])) if r5 else '–'} | {f3x(np.median([x['d_cf_truth'] for x in r5])) if r5 else '–'} |")
        w("")
        cc = [r for r in recs if r["scheme"] == "C" and r.get("oracle_lm2") is not None]
        if cc:
            w("Scheme C, the same draws with the true shock in the place of its first-stage estimate (same (J, q)): "
              + "; ".join(f"{smp}: median LM2 {np.median([r['oracle_lm2'] for r in cc if r['sample'] == smp]):.2f} against "
                          f"{np.median([r['main']['lm2'] for r in cc if r['sample'] == smp]):.2f} with the estimate, above {chi2.isf(1e-4, 4):.1f} in "
                          f"{sum(r['oracle_lm2'] > chi2.isf(1e-4, 4) for r in cc if r['sample'] == smp)} and "
                          f"{sum(r['main']['rejects'] for r in cc if r['sample'] == smp)} of {sum(r['sample'] == smp for r in cc)} draws"
                          for smp in NULL_SAMPLES if any(r["sample"] == smp for r in cc)) + ".\n")

    if toy:
        w("## 6. The toy design: what the test detects when the structural noise is small\n")
        w("The design of `tests/test_multi_exog.py` (x0 endogenous, x1 discrete, exogenous and its own instrument; E[u | X, Z] = 0.6 v, so the "
          f"control-function condition holds exactly), with the sd of the structural noise varied (0.03 in the test file); seeds 0 to {TOY_SEEDS - 1}. "
          "Rejections at 1e-4 of the adapted LM2 (4 df) and of the frozen `symiv.extcf.fit_extended` given the same first step (8 df, 4 of them "
          "products with rounding noise), over the first 20 seeds and over all; medians over all seeds.\n")
        w("| n | Noise sd | K | Adapted: rejects (seeds 0–19) | Adapted: rejects (all) | Frozen 8 df: rejects (seeds 0–19) | Frozen: rejects (all) | "
          "Median adapted LM2 | sd of the first-step residual | sd of 0.6 (v − v̂) |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        tcells = [(n, s) for n in TOY_N for s in TOY_NOISE if any(r["n"] == n and r["noise"] == s for r in toy)]
        for n, s in tcells:
            rr = [r for r in toy if r["n"] == n and r["noise"] == s]
            r20 = [r for r in rr if r["seed"] < 20]
            w(f"| {n:,} | {s:g} | {'/'.join(str(k) for k in sorted({r['K'] for r in rr}))} | {sum(r['rejects'] for r in r20)} of {len(r20)} | "
              f"{sum(r['rejects'] for r in rr)} of {len(rr)} | {sum(r['frozen']['rejects'] for r in r20)} of {len(r20)} | "
              f"{sum(r['frozen']['rejects'] for r in rr)} of {len(rr)} | {np.median([r['lm2'] for r in rr]):.1f} | "
              f"{np.median([r['sd_residual'] for r in rr]):.4f} | {np.median([r['sd_shock_absorbed'] for r in rr]):.4f} |")
        w("")
        w(f"Diagnosis. The adapted LM2 recomputed with one thing changed; median over the seeds and rejections at 1e-4 (LM2 above "
          f"{chi2.isf(1e-4, 4):.1f}). True shock: v in the place of the first-stage residual v̂ of the instrument sieve (K columns). Least-squares "
          "first stage: the residual of log x0 on (1, z, log x1), 3 columns, in the place of v̂. J + 4, q = 2: a richer basis in t. 10 columns: a "
          "richer residual spline.\n")
        names = (("true_v", "True shock"), ("ols_first_stage", "Least-squares first stage"), ("J_plus_4", "J + 4"), ("q_2", "q = 2"), ("Jv_10", "Residual spline of 10 columns"))
        w("| n | Noise sd | As the rule | " + " | ".join(lab for _, lab in names) + " |")
        w("|---|---|---|" + "---|" * len(names))
        thr = chi2.isf(1e-4, 4)
        for n, s in tcells:
            rr = [r for r in toy if r["n"] == n and r["noise"] == s]
            w(f"| {n:,} | {s:g} | {np.median([r['lm2'] for r in rr]):.1f}; {sum(r['rejects'] for r in rr)} of {len(rr)} | "
              + " | ".join(f"{np.median([r['diag'][k] for r in rr]):.1f}; {sum(r['diag'][k] > thr for r in rr)} of {len(rr)}" for k, _ in names) + " |")
        w("")
        w("Reading. A richer basis in t or in the residual does not remove the rejections; putting the true shock, or the residual of a first "
          "stage with 3 columns, in the place of the residual of the K-column instrument sieve does. What the test detects at small noise is "
          "therefore not a failure of the condition and not approximation error of the bases: it is the estimation of the first-stage residual. "
          "The sieve first stage absorbs a part of the shock, P_A v, of variance about sd(v)² K / n; the outcome contains 0.6 v, the regression "
          "controls for v̂ = v − P_A v, and 0.6 P_A v stays in the residual (last column of the first table). When the structural noise is as "
          "small as that term the test, which treats v̂ as known, rejects; when the noise is ten times larger the term is negligible. Schemes A "
          "and B of the null calibration hold v̂ fixed and cannot show this; scheme C redraws the regressor and re-estimates the first stage for "
          "that reason.\n")
    if recs:
        w("## Limits of this calibration\n")
        w("- The truth of every draw is the application's own first-step fit, which lies in the span of the basis the test works with. The draws "
          "therefore measure what heteroskedasticity, clustering, the cross-validated choice of the basis and (scheme C) the estimation of the "
          "first-stage residual do to the test when the condition holds; they do not measure what a share function outside the span of the basis "
          "(sieve approximation error at this n) does to it. A rejection on the survey data that passes the reading rule can still come from "
          "such a misfit and not from the control-function condition.")
        w("- Scheme C permutes the first-stage residuals across households: its shock is independent of the instruments and homoskedastic in them, "
          "which the survey's need not be.")
        w("- 200 draws per cell: a rejection rate of 0 at 1e-4 is bounded by 1.5% at 95%, not by 1e-4. At 5% the test is somewhat oversized under "
          "scheme A (Section 2).")
        w("- The rule was fixed for the whole sample; the rate on half1 is shown beside it and the half-sample runs of the application are read "
          "with the same branch.\n")
    path = out_dir / "null.md"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(L)} lines -> {path}")
    print(br["text"].replace("**", ""))


def f3x(v) -> str:
    return f"{v:.4f}"


# ------------------------------------------------------------------ the report (from records.jsonl; null.jsonl for the reading rule)

f1, f3, f4 = P32.f1, P32.f3, P32.f4
R3_LABEL = {"formula": "formula", "xcf": "x2", "spline": "spline"}


def pv(v) -> str:
    return "–" if v is None else (f"{v:.3f}" if v >= 0.01 else f"{v:.1e}")


def med(r: dict, name: str, fk: str):
    return ((r["functionals"].get(name) or {}).get("median") or {}).get(fk)


def report(out_dir: Path) -> None:
    recs_all = P29.read(out_dir / "records.jsonl")
    recs = {key(r): r for r in recs_all if "error" not in r}
    order = [key(u) for u in P28.units(P28.SHARES, None) if key(u) in recs]
    full = [k for k in order if k[1] == "full"]
    halves = [k for k in order if k[1] != "full"]
    shares = [s for s in P28.SHARES if any(k[0] == s for k in order)]
    L: list[str] = []
    w = L.append
    any_r = recs[order[0]]
    w("# Phase 35: the extended first step on the two-regressor Engel curves of Phase 28 — POST HOC, ADAPTED\n")
    w("**This analysis is post hoc.** Nothing in it was specified before the data were analysed. The application (Phase 28) was specified and run "
      "with the procedure P; the distance rule and the extended first step were chosen afterwards on simulated samples of 500 to 2,000 independent "
      f"observations in which every regressor is endogenous. The constants of the rule (the level {any_r['LEVEL_LM']:g} of the test, the squared "
      "products) were never calibrated on data of this size or with clustering, and this analysis was written after the results of Phases 28 and 32 "
      "had been read. It describes what an adapted form of the rule gives on these data; it is not a test of the rule and not a pre-specified result "
      "of the application.\n")
    w("**The rule is applied in an adapted form.** `symiv.extcf.fit_extended` cannot be applied to this application as is: household size is an "
      "exogenous regressor and its own instrument, its first-stage residual is rounding noise, and the frozen function would build its design and "
      "half of its products on that noise and would not reproduce the application's first step (`--part check`). The adaptation "
      "(`fit_extended_exog` in `experiments/phase35_enigh2_extcf.py`) uses the residual of the endogenous regressor only, as "
      f"`fit_control_function_exog` does: the products are v_0 z_k and v_0 (z_k² − 1) with v_0 the first-stage residual of log per-capita "
      f"expenditure and z_k the {any_r['instrument_columns']} instrument columns (log per-capita wages, log household size): {any_r['df']} columns, "
      f"so LM2 is referred to chi-squared with {any_r['df']} degrees of freedom. Everything else is the rule: the level, the statistic (n R², not "
      "robust to heteroskedasticity or clustering), the extended regression x2, and R3 (`symiv.extcf.report3`, unchanged). The adapted form was "
      "not part of the test of the rule on simulated samples.\n")
    w("**The adaptation was fixed before any statistic of the adapted test on the survey data was computed.** A variant with the products of "
      "the wage instrument only (2 degrees of freedom) is recorded in Section 1 as a labelled variant; it is not the rule and R3 does not use it.\n")
    br = reading_branch(out_dir)
    w("**The reading rule** (fixed before the null calibration was run and before this file was read; `null.md`): " + READING_RULE + "\n")
    w(br["text"] + "\n")
    if br["branch"] != "read":
        w("Accordingly, in the tables below the column \"R3\" is what the rule would report if its test could be read; it is **not** reported as "
          "the rule's estimate for the application, and x2 is shown as a description only.\n")
    w(f"Written by `experiments/phase35_enigh2_extcf.py --part report` from the {len(recs)} records of `records.jsonl`, and from `null.jsonl` for "
      "the reading rule only.\n")

    w("## 0. Checks\n")
    names = sorted({k for r in recs.values() for k in r["checks"]})
    w(f"- records: {len(recs_all)}, with an error: {sum('error' in r for r in recs_all)}; runs of Phase 28 covered: {len(recs)} of 24")
    w(f"- reproduced (every check that applies): {sum(r['reproduced'] for r in recs.values())} of {len(recs)}")
    for nm in names:
        app = [r for r in recs.values() if nm in r["checks"]]
        w(f"- {nm}: {sum(r['checks'][nm] for r in app)} of {len(app)}")
    w("")
    w("first_step_reproduced: the design of the adapted function gives the coefficients of the application's first step. cf_info_ok, sd_cf_ok, "
      "functionals_cf_ok, holdout_cf_ok: the first step refitted here has the dimensions, the sd of the fit, the functionals and the hold-out "
      "statistic of the record of Phase 32. selection_ok: S2 and V2 computed here are those of that record. products_full_rank: the residualised "
      "products have full column rank.\n")

    w("## 1. The test and the reported estimate\n")
    w(f"LM2 = n R² of the first-step residual on the {any_r['df']} residualised products; it rejects when its p-value is below "
      f"{any_r['LEVEL_LM']:g}. LM2/n is the share of the residual variance the products explain. **Not the rule:** the cluster-robust Wald test "
      "(sandwich variance summed within primary sampling units) and the heteroskedasticity-robust Wald test of the same coefficients. R3: the "
      "formula where the distance verdict V2 is positive; otherwise x2 if LM2 rejects and the spline if not.\n")
    w("| Share | Sample | n | LM2 | df | p-value | Rejects | LM2/n | Wald, clustered (not the rule) | its p-value | Wald, het.-robust (not the rule) | "
      "its p-value | V2 | R3 reports |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for k in order:
        r = recs[k]
        nr = r["not_the_rule"]
        w(f"| {k[0]} | {k[1]} | {r['n']:,} | {f1(r['lm2'])} | {r['df']} | {pv(r['pvalue'])} | {'yes' if r['rejects'] else 'no'} | {r['lm2_over_n']:.5f} | "
          f"{f1(nr['wald_cluster']['stat'])} | {pv(nr['wald_cluster']['pvalue'])} | {f1(nr['wald_hc0']['stat'])} | {pv(nr['wald_hc0']['pvalue'])} | "
          f"{'positive' if r['V2'] else 'not positive'} | {R3_LABEL[r['R3']]} |")
    w("")

    def count(keys, f):
        return sum(bool(f(recs[k])) for k in keys)

    lvl = any_r["LEVEL_LM"]
    w("**Labelled variant, not the rule:** LM2 with the products of the first instrument column only (v_0 times log per-capita wages and its "
      "square; 2 degrees of freedom).\n")
    w("| Share | Sample | Wages-only LM2 | df | p-value | Below 1e-4 |")
    w("|---|---|---|---|---|---|")
    for k in order:
        v = recs[k]["not_the_rule"]["lm2_wages_only"]
        w(f"| {k[0]} | {k[1]} | {f1(v['lm2'])} | {v['df']} | {pv(v['pvalue'])} | {'yes' if v['pvalue'] < recs[k]['LEVEL_LM'] else 'no'} |")
    w("")
    for lab, keys in (("whole-sample", full), ("half-sample", halves)):
        w(f"Of the {len(keys)} {lab} runs: LM2 rejects in {count(keys, lambda r: r['rejects'])}; the clustered Wald test has a p-value below "
          f"{lvl:g} in {count(keys, lambda r: r['not_the_rule']['wald_cluster']['pvalue'] < lvl)} and below 0.05 in "
          f"{count(keys, lambda r: r['not_the_rule']['wald_cluster']['pvalue'] < 0.05)}; R3 reports a formula in "
          f"{count(keys, lambda r: r['R3'] == 'formula')}, x2 in {count(keys, lambda r: r['R3'] == 'xcf')} and the spline in "
          f"{count(keys, lambda r: r['R3'] == 'spline')}. LM2 rejects and V2 is positive (the formula is reported, x2 is not) in "
          f"{count(keys, lambda r: r['rejects'] and r['V2'])}.")
    both = [s for s in shares if all((s, h) in recs for h in ("full", "half1", "half2"))]
    agree = sum(len({recs[(s, h)]["rejects"] for h in ("full", "half1", "half2")}) == 1 for s in both)
    w(f"The test gives the same answer on the whole sample and on both halves for {agree} of {len(both)} shares. The largest LM2/n is "
      f"{max(recs[k]['lm2_over_n'] for k in order):.5f} and the largest rise in R² from the products is "
      f"{max(recs[k]['r2_x2'] - recs[k]['r2_cf'] for k in order):.5f}.\n")

    w("## 2. How far x2 is from the spline and from the formulas\n")
    w("x2 − spline: root mean square over the sample, in sd of the spline fit. Formula − x2: in sd of x2; formula − spline: in sd of the spline fit "
      "(the distance of the rule, from Phase 32). R² of the first-step regression and of the extended regression.\n")
    w("| Share | Sample | x2 − spline | P's formula − spline | P's formula − x2 | distance-selected − spline | distance-selected − x2 | R², first step | "
      "R², extended |")
    w("|---|---|---|---|---|---|---|---|---|")
    for k in order:
        r = recs[k]
        d = r["dist"]
        w(f"| {k[0]} | {k[1]} | {f3(d['x2_cf'])} | {f3(d.get('P_cf'))} | {f3(d.get('P_x2'))} | {f3(d.get('S2_cf'))} | {f3(d.get('S2_x2'))} | "
          f"{r['r2_cf']:.4f} | {r['r2_x2']:.4f} |")
    w("")
    for nm, lab in (("P", "the formula P selected"), ("S2", "the distance-selected formula")):
        has = [k for k in order if recs[k]["dist"].get(nm + "_x2") is not None]
        w(f"- {lab} is closer to x2 than to the spline in {count(has, lambda r: r['dist'][nm + '_x2'] < r['dist'][nm + '_cf'])} of {len(has)} runs "
          f"(each distance in sd of its own reference).")
    w("")

    labels = (("P", "P's formula"), ("S2", "distance-selected formula"), ("cf", "spline"), ("x2", "x2"))
    for sec, fk, title, fm in ((3, "elasticity", "Expenditure elasticity at the median household", f3),
                               (4, "d_logsize", "Effect of household size at the median household (dw/dlog x1)", f4)):
        w(f"## {sec}. {title}\n")
        w(f"The median household of the whole sample (per-capita expenditure {any_r['median_point'][0]:.4f}, size {any_r['median_point'][1]:.0f}) in "
          "every row. The columns of the formulas and the spline repeat Phase 32.\n")
        w("| Share | Sample | " + " | ".join(lab for _, lab in labels) + " | Reported by R3 |")
        w("|---|---|---|---|---|---|---|")
        for k in order:
            r = recs[k]
            w(f"| {k[0]} | {k[1]} | " + " | ".join(fm(med(r, nm, fk)) for nm, _ in labels) + f" | {fm(med(r, 'R3', fk))} ({R3_LABEL[r['R3']]}) |")
        w("")
        w("Stability across the two halves: |half 1 − half 2| of the estimate.\n")
        w("| Share | " + " | ".join(lab for _, lab in labels) + " |")
        w("|---|---|---|---|---|")
        gaps = {nm: [] for nm, _ in labels}
        for s in both:
            cells = []
            for nm, _ in labels:
                a, b = med(recs[(s, "half1")], nm, fk), med(recs[(s, "half2")], nm, fk)
                g = None if a is None or b is None else abs(a - b)
                gaps[nm].append(g)
                cells.append(fm(g))
            w(f"| {s} | " + " | ".join(cells) + " |")
        w("")
        pairs = [(a, b) for a, b in zip(gaps["x2"], gaps["cf"]) if a is not None and b is not None]
        w(f"The gap between the halves is smaller for x2 than for the spline in {sum(a < b for a, b in pairs)} of {len(pairs)} shares and larger in "
          f"{sum(a > b for a, b in pairs)}; its median over the shares is {fm(float(np.median([a for a, _ in pairs])))} for x2 and "
          f"{fm(float(np.median([b for _, b in pairs])))} for the spline.\n")

    w("## 5. The same functionals averaged over the interior households (whole sample)\n")
    w("Means over the households whose two regressors are both between their 5th and 95th percentiles.\n")
    w("| Share | Quantity | " + " | ".join(lab for _, lab in labels) + " |")
    w("|---|---|---|---|---|---|")
    for k in full:
        r = recs[k]
        for fk, lab, fm in (("elasticity", "elasticity", f3), ("d_logsize", "dw/dlog x1", f4)):
            w(f"| {k[0]} | {lab} | " + " | ".join(fm(((r["functionals"].get(nm) or {}).get("interior") or {}).get(fk)) for nm, _ in labels) + " |")
    w("")

    w("## 6. Hold-out: fitted on one half, tested on the other\n")
    w("Anderson–Rubin statistic on the other half, clustered by sampling unit; **bold** when above the 5% critical value. The statistic of x2 is "
      "computed as that of the spline; the other columns repeat Phase 32.\n")
    w("| Share | Fitted on | Critical value | " + " | ".join(lab for _, lab in labels) + " | LM2 rejects on the fitting half |")
    w("|---|---|---|---|---|---|---|---|")
    for k in halves:
        r = recs[k]
        h = r["holdout"]
        cells = [("–" if h["ar"].get(nm) is None else (f"**{f1(h['ar'][nm])}**" if h["rejected"][nm] else f1(h["ar"][nm]))) for nm, _ in labels]
        w(f"| {k[0]} | {k[1]} | {f1(h['critical'])} | " + " | ".join(cells) + f" | {'yes' if r['rejects'] else 'no'} |")
    w("")
    cnt = {nm: sum(bool(recs[k]["holdout"]["rejected"].get(nm, True)) for k in halves) for nm, _ in labels}
    w(f"Rejected on the other half: P's formula in {cnt['P']} of {len(halves)} runs, the distance-selected formula in {cnt['S2']}, the spline in "
      f"{cnt['cf']}, x2 in {cnt['x2']}. The statistic of x2 is below that of the spline in "
      f"{count(halves, lambda r: r['holdout']['ar']['x2'] < r['holdout']['ar']['cf'])} runs and above it in "
      f"{count(halves, lambda r: r['holdout']['ar']['x2'] > r['holdout']['ar']['cf'])}. In the "
      f"{count(halves, lambda r: r['rejects'])} runs where LM2 rejects on the fitting half, x2 is rejected on the other half in "
      f"{count(halves, lambda r: r['rejects'] and r['holdout']['rejected']['x2'])} and the spline in "
      f"{count(halves, lambda r: r['rejects'] and r['holdout']['rejected']['cf'])}.\n")

    w("## 7. What is not comparable to the simulations\n")
    w(f"- **Sample size.** The rule was tested at n of 500 to 2,000; here n is {min(recs[k]['n'] for k in order):,} to "
      f"{max(recs[k]['n'] for k in order):,}. A test at a fixed level rejects any misfit of the control-function form once n is large enough: read "
      "LM2/n and the distance of x2 from the spline beside the p-value.")
    w("- **Clustering.** The households are sampled in primary sampling units and LM2 treats them as independent; the level of the rule is "
      "therefore not a size here. The clustered Wald test is shown for that reason and is not the rule.")
    w("- **Heteroskedasticity.** LM2 uses the homoskedastic variance on purpose (in the simulations a variance depending on the instruments is "
      "what breaks the condition). A budget share has a variance that depends on expenditure and household size whether or not the condition "
      "holds; the heteroskedasticity-robust Wald test shows how much of LM2 survives.")
    w("- **An exogenous regressor.** The simulations have none. The products are formed with the residual of per-capita expenditure only "
      "(the adaptation above); the second instrument column is the exogenous regressor itself and is discrete (household size).")
    w("- **No truth.** In the simulations x2 is compared with the law. Here nothing says which of the spline and x2 is closer; the hold-out "
      "statistic tests the moment conditions of each on the other half and the half-sample gaps measure stability, neither measures distance "
      "from the Engel curve.")
    w("- **Inference after the pre-test** is not addressed, as in the simulations.\n")
    path = out_dir / "summary.md"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(L)} lines -> {path}")
    print(br["text"].replace("**", ""))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", required=True, choices=["check", "records", "report", "null", "toy", "nullreport"])
    ap.add_argument("--adapted", action="store_true", help="required by --part records: apply the adapted form (module docstring), not the frozen rule")
    ap.add_argument("--shares", nargs="+", default=list(P28.SHARES), choices=list(P28.SHARES))
    ap.add_argument("--samples", nargs="+", default=list(P28.SAMPLES), choices=list(P28.SAMPLES))
    ap.add_argument("--out", default=str(OUT_DIR))
    ap.add_argument("--draws", type=int, default=DRAWS, help="--part null: draws per share, scheme and sample")
    ap.add_argument("--schemes", nargs="+", default=list(SCHEMES), choices=list(SCHEMES))
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    out_dir = Path(a.out)
    sh = [s for s in P28.SHARES if s in a.shares]
    if a.part == "check":
        sys.exit(run_check(out_dir, sh, a.samples))
    if a.part == "null":
        sys.exit(run_null(out_dir, sh, [x for x in NULL_SAMPLES if x in a.samples], a.schemes, a.draws, a.workers))
    if a.part == "toy":
        sys.exit(run_toy(out_dir))
    if a.part == "nullreport":
        null_report(out_dir)
        sys.exit(0)
    if a.part == "records":
        if not a.adapted:
            raise SystemExit("symiv.extcf.fit_extended cannot be applied to this application as is (an exogenous regressor; see the module docstring "
                             "and --part check). Pass --adapted to apply the adapted form, which is not the frozen rule.")
        sys.exit(run(out_dir, sh, a.samples))
    report(out_dir)
