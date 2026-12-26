"""Phase 43, SCOPING ONLY (no design, no specification, nothing here is evidence for the paper): is a production-function
test bed feasible and honest for the procedure of Phases 41 and 42?

    python experiments/phase43_scope.py --part signal            # first stages, fits, BIC of textbook forms -> phase43/scope_numbers.json
    python experiments/phase43_scope.py --part smoke --data chilean [--rows 1500]   # the frozen D once, no searches, no intervals

Data (not under version control; `data/production/README.md` says how to fetch them): `chilean` of the R package prodest
1.0.2 (log value added, log capital, log skilled and unskilled labour, log materials, log investment; 497 firms,
1996-2006) and `colombian` of the R package gnrprod 1.1.2 (log real gross output, log labour, log capital, log real
intermediates; food products, 912 plants, 1981-1991). Both GPL-3 packages on CRAN.

Formulation tried: y the log of output; x the inputs in levels divided by their medians (the forms of the library are
written in levels); the instrument of each input its own value one year before in the same firm (rows without a
consecutive year are dropped); rows clustered by firm. Whether that formulation satisfies the control-function condition
of the paper is discussed in `phase43/scope.md` (it does not under the usual model of productivity).
Single-threaded; the smoke test imports `phase42.estimators` (read only) and runs it once with `boot=False`.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
OUT = HERE / "phase43"
DATA = HERE.parent / "data" / "production"


def load(name: str) -> dict:
    """y (log output), logs of the inputs, firm, year; consecutive-year pairs only (the lag is the instrument)."""
    import pyreadr

    if name == "chilean":
        df = pyreadr.read_r(str(DATA / "prodest" / "prodest" / "data" / "chilean.rda"))["chilean"]
        firm, year, y = df["idvar"].to_numpy().astype(int), df["timevar"].to_numpy().astype(int), df["Y"].to_numpy(float)
        inputs = {"K": df["sX"].to_numpy(float), "L": np.log(np.exp(df["fX1"].to_numpy(float)) + np.exp(df["fX2"].to_numpy(float)))}
        extra = {"M": df["pX"].to_numpy(float), "inv": df["inv"].to_numpy(float)}
    else:
        df = pyreadr.read_r(str(DATA / "gnrprod" / "gnrprod" / "data" / "colombian.rda"))["colombian"]
        firm, year, y = df["id"].to_numpy().astype(int), df["year"].to_numpy().astype(int), df["RGO"].to_numpy(float)
        inputs = {"K": df["K"].to_numpy(float), "L": df["L"].to_numpy(float), "M": df["RI"].to_numpy(float)}
        extra = {}
    key = {(f, t): i for i, (f, t) in enumerate(zip(firm, year))}
    cur = np.array([i for i, (f, t) in enumerate(zip(firm, year)) if (f, t - 1) in key])
    lag = np.array([key[(firm[i], year[i] - 1)] for i in cur])
    ok = np.isfinite(y[cur])
    for v in inputs.values():
        ok &= np.isfinite(v[cur]) & np.isfinite(v[lag])
    cur, lag = cur[ok], lag[ok]
    return dict(name=name, n_all=len(y), firms_all=int(len(np.unique(firm))), y=y[cur], firm=firm[cur], year=year[cur],
                logs={k: v[cur] for k, v in inputs.items()}, lags={k: v[lag] for k, v in inputs.items()},
                extra={k: v[cur] for k, v in extra.items()}, y_lag=y[lag])


def ols(D: np.ndarray, y: np.ndarray):
    b = np.linalg.lstsq(D, y, rcond=None)[0]
    r = y - D @ b
    return b, r, 1 - r.var() / y.var()


def bic(r: np.ndarray, p: int) -> float:
    n = len(r)
    return n * np.log(r @ r / n) + p * np.log(n)


def translog_cols(T: np.ndarray) -> np.ndarray:
    d = T.shape[1]
    return np.column_stack([T] + [T[:, i] * T[:, j] for i in range(d) for j in range(i, d)])


def signal(name: str) -> dict:
    s = load(name)
    y, names = s["y"], list(s["logs"])
    T = np.column_stack([s["logs"][k] for k in names])
    TL = np.column_stack([s["lags"][k] for k in names])
    n, d = T.shape
    one = np.ones((n, 1))
    out = dict(data=name, n_all=s["n_all"], firms_all=s["firms_all"], n=n, firms=int(len(np.unique(s["firm"]))), inputs=names,
               sd_y=float(y.std()), sd_logs={k: float(T[:, j].std()) for j, k in enumerate(names)})
    V = np.empty_like(T)
    fs = {}
    for j, k in enumerate(names):
        _, r_own, r2_own = ols(np.column_stack([one, TL[:, j]]), T[:, j])
        _, r_all, r2_all = ols(np.column_stack([one, TL]), T[:, j])
        V[:, j] = r_all
        fs[k] = dict(r2_own_lag=float(r2_own), r2_all_lags=float(r2_all), sd_residual=float(r_all.std()))
    out["first_stage"] = fs
    ctrl = np.column_stack([V, V**2, V**3])
    forms = {"cobb_douglas": T, "translog": translog_cols(T)}
    fits = {}
    for with_cf in (False, True):
        C = np.column_stack([one, ctrl]) if with_cf else one
        for f, D in forms.items():
            b, r, r2 = ols(np.column_stack([C, D]), y)
            fitted = D @ b[C.shape[1]:]
            fits[f + ("+cf" if with_cf else "")] = dict(r2=float(r2), sd_resid=float(r.std()), sd_function=float(fitted.std()), p=D.shape[1],
                                                          bic=float(bic(r, D.shape[1] + C.shape[1])), coef=[float(v) for v in b[C.shape[1]: C.shape[1] + d]])
        if d == 2:  # CES in logs, a + (nu/rho) log(delta K^rho + (1-delta) L^rho): grid over (rho, delta), linear in (a, nu)
            best = None
            for rho in [v for v in np.linspace(-3, 3, 61) if abs(v) > 1e-9]:
                for de in np.linspace(0.02, 0.98, 49):
                    term = np.log(de * np.exp(rho * T[:, 0]) + (1 - de) * np.exp(rho * T[:, 1])) / rho
                    b, r, r2 = ols(np.column_stack([C, term]), y)
                    if best is None or r @ r < best[0]:
                        best = (float(r @ r), rho, de, float(b[-1]), r, r2, term * b[-1])
            _, rho, de, nu, r, r2, fitted = best
            fits["ces" + ("+cf" if with_cf else "")] = dict(r2=float(r2), sd_resid=float(r.std()), sd_function=float(fitted.std()), p=3,
                                                              bic=float(bic(r, 3 + C.shape[1])), rho=float(rho), delta=float(de), nu=nu)
    out["fits"] = fits
    # how much the control columns matter (the size of the endogeneity as this formulation sees it)
    _, r0, _ = ols(np.column_stack([one, translog_cols(T)]), y)
    b1, r1, _ = ols(np.column_stack([one, ctrl, translog_cols(T)]), y)
    out["control"] = dict(sd_control_function=float((ctrl @ b1[1: 1 + ctrl.shape[1]]).std()), sd_error=float(r1.std()),
                          F_like=float((r0 @ r0 - r1 @ r1) / ctrl.shape[1] / (r1 @ r1 / (n - 1 - ctrl.shape[1] - translog_cols(T).shape[1]))))
    # persistence of the residual: the reason lags are doubtful instruments
    _, rr, _ = ols(np.column_stack([one, translog_cols(T)]), y)
    key = {(f, t): i for i, (f, t) in enumerate(zip(s["firm"], s["year"]))}
    pairs = [(i, key[(f, t - 1)]) for i, (f, t) in enumerate(zip(s["firm"], s["year"])) if (f, t - 1) in key]
    if pairs:
        a, b = np.array(pairs).T
        out["residual_autocorrelation"] = float(np.corrcoef(rr[a], rr[b])[0, 1])
        out["corr_residual_lagged_inputs"] = {k: float(np.corrcoef(rr, TL[:, j])[0, 1]) for j, k in enumerate(names)}
    return out


def smoke(name: str, rows: int | None, seed: int = 4301) -> dict:
    import phase42 as P42  # read only: `estimators` (D of Phase 41 with rivals), nothing of its design is run

    s = load(name)
    names = list(s["logs"])
    X = np.column_stack([np.exp(s["logs"][k] - np.median(s["logs"][k])) for k in names])
    Z = np.column_stack([np.exp(s["lags"][k] - np.median(s["logs"][k])) for k in names])
    y, cl = s["y"] - s["y"].mean(), s["firm"]
    if rows and rows < len(y):
        firms = np.random.default_rng(seed).permutation(np.unique(cl))
        take, tot = [], 0
        for f in firms:
            take.append(f)
            tot += int((cl == f).sum())
            if tot >= rows:
                break
        i = np.isin(cl, take)
        X, Z, y, cl = X[i], Z[i], y[i], cl[i]
    n, d = X.shape
    P = np.vstack([np.median(X, axis=0)] + [np.quantile(X, q, axis=0) for q in (0.25, 0.75)])

    def F(g) -> np.ndarray:  # the output elasticities at the medians and at the quartile points, and their sum at the medians
        with np.errstate(all="ignore"):
            G = P42.log_gradient(g, P, P42.H)
            return np.r_[G.reshape(-1), G[0].sum()]

    errs = lambda g: {}  # noqa: E731
    t0 = time.time()
    with np.errstate(all="ignore"):
        base = P42.first_and_library(X, y, Z, cl, seed)
        fit = P42.fit_formula(X, y, Z, seed=seed, fronts=[], library=base["library"], exogenous=(), cluster=cl)
        a = P42.estimators(X, y, Z, cl, fit, F, errs, dict(work=seed, pairs=seed + 1), False)
    e = a["est"]
    show = lambda k: None if k not in e or "f" not in e[k] else [None if v is None else round(float(v), 3) for v in e[k]["f"]]  # noqa: E731
    out = dict(data=name, n=n, d=d, firms=int(len(np.unique(cl))), inputs=names, secs=round(time.time() - t0, 1), tuning=a["tuning"], check=a.get("check"),
               n_candidates=a["n_candidates"], passing=a["passing"], D=dict(reports_average=bool(e["G5_u2"].get("rep")), k=e["G5_u2"].get("k"), forms=e["G5_u2"].get("forms")),
               first_ranked=dict(expr=e["F_sel"]["expr"], tests=e["F_sel"]["t"]), template=None if "T" not in e else dict(expr=str(e["T"]["expr"]), tests=e["T"]["t"]),
               functionals="elasticities of the inputs at the medians, at the first quartiles, at the third quartiles; last: returns to scale at the medians",
               f={k: show(k) for k in ("G5_u2", "cf", "cf_u2", "cf_big", "pli", "pl", "addlog", "translog", "lasso", "ols_addlog", "ols_translog", "iv_addlog", "iv_translog", "npiv")},
               labels={k: e[k].get("label") for k in ("pli", "pl", "lasso") if k in e and "label" in e[k]})
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["signal", "smoke"])
    ap.add_argument("--data", default="chilean", choices=["chilean", "colombian"])
    ap.add_argument("--rows", type=int, default=None)
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    if a.part == "signal":
        res = {k: signal(k) for k in ("chilean", "colombian")}
        (OUT / "scope_numbers.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
        print(json.dumps(res, indent=1))
    else:
        res = smoke(a.data, a.rows)
        with open(OUT / "scope_smoke.jsonl", "a", encoding="utf-8") as f:
            f.write(json.dumps(res) + "\n")
        print(json.dumps(res, indent=1))


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    main()
