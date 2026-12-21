"""Phase 36 (ENIGH), POST HOC: two checks asked for after the results had been read; nothing here was specified in advance.

    python experiments/phase36_enigh_distance.py                # -> phase36/enigh/distance.jsonl, phase36/enigh/distance.md
    python experiments/phase36_enigh_distance.py --part boot    # -> phase36/enigh/constants_boot.jsonl, constants_boot.md

  distance   for each share on all households, the selected formula against the first step over the interior households:
             the root mean square difference centred at zero, as `phase36_enigh_boot.py` records it (and checked against
             its record), and uncentred; the mean difference; and the standard deviation of the first step over the interior,
             all in points of the budget. The fit is that of the run records (same sample, seed, fronts and library).
  constants  the formula of food away from home, refitted by `symiv.pcf.fit_pcf` on all households and on each half from
             four starting values, to show that its constants are estimated on each sample: those of the record and three
             others. The standard errors of the record are copied where the form was selected.
  profile    the residual sum of squares of that formula with its second constant (the kink) fixed on a grid from 2.60 to 2.90
             in steps of 0.0005 and the first, which enters linearly, estimated: on each sample, the minimum of the grid and the
             rise of the sum away from it. Explains why the constants of all households and of half 1 agree.
  boot       (--part boot) the sampling variability of the two constants of that formula on all households: 100 resamples of
             the primary sampling units with replacement, in each the control columns recomputed and the constants refitted
             from the four starts above (the best sum of squares kept); the standard deviation and the 2.5% and 97.5%
             quantiles of the draws, against the standard errors of the record.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase36_enigh_formula as F  # noqa: E402  (first: it sets the thread variables before NumPy loads)

import json  # noqa: E402
import re  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, fit_formula  # noqa: E402

P28, P26 = F.P28, F.P26
PATH, MD = F.OUT / "distance.jsonl", F.OUT / "distance.md"
AWAY = "food_away"
STARTS = ((0.12, 2.4), (0.16, 3.1), (0.10, 2.0))


def distance(share: str, ref: dict, boot: dict) -> dict:
    u = dict(share=share, sample="full", rows=None)
    r = next(x for x in P26.read(P28.OUT_DEFAULT / "runs.jsonl") if "error" not in x and P28.key(x) == (share, "full"))
    saved = {c["name"]: c for c in P26.read(P28.cache_file(P28.OUT_DEFAULT, u)) if "error" not in c}
    X, y, Z, psu = P28.arrays(u)
    fit = fit_formula(X, y, Z, seed=r["work_seed"], fronts=[saved[g]["exprs"] for g in P26.SRC_C], library=[c["expr"] for c in r["cands"] if "lib" in c["src"]],
                      exogenous=P28.EXOGENOUS, cluster=psu)
    inner = P28.points(X)[3]
    h = fit.first_step(X)
    c = fit.candidate
    D = parametrize(c.expr, 2)(X, c.theta) - h
    Dc = D - D.mean()
    rms = lambda v: 100 * float(np.sqrt(np.mean(v ** 2)))  # noqa: E731
    return dict(share=share, same=fit.selected.expr == ref["selected"]["expr"], centred=rms(Dc[inner]), centred_record=boot["selected"]["points_inner"],
                uncentred=rms(D[inner]), mean=100 * float(D[inner].mean()), mean_all=100 * float(D.mean()), sd_spline=100 * float(h[inner].std()),
                sd_ratio_record=boot["selected"]["sd_inner"], interior=int(inner.sum()))


def shape(e: str) -> str:
    return re.sub(r"\d+\.\d+(e-?\d+)?", "c", e)


def constants(runs: dict) -> list[dict]:
    expr = runs["full"]["selected"]["expr"]
    out = []
    for sample in ("full", "half1", "half2"):
        X, y, Z, psu = P28.arrays(dict(share=AWAY, sample=sample, rows=None))
        crit = P28.criterion(Z, psu)
        ctrl = pcf.control(X, crit, exogenous=P28.EXOGENOUS)
        form = parametrize(expr, 2)
        fits = [pcf.fit_pcf(form, X, y, ctrl, [np.asarray(s, dtype=float)], bound=BOUND, max_nfev=MAX_NFEV) for s in (tuple(form.values),) + STARTS]
        rec = runs[sample]
        own = shape(rec["selected"]["expr"]) == shape(expr)  # the form was selected on this sample
        out.append(dict(sample=sample, n=len(y), starts=[list(map(float, form.values))] + [list(s) for s in STARTS], theta=[list(map(float, f.theta)) for f in fits],
                        rss=[float(f.rss) for f in fits], record_theta=rec.get("theta") if own else None, record_se=rec.get("se") if own else None))
    return out


PROFILE = np.round(np.arange(2.60, 2.90 + 1e-9, 0.0005), 4)
SHOW = (2.65, 2.70, 2.72, 2.73, 2.74, 2.75, 2.77, 2.80, 2.85)


def profile() -> list[dict]:
    """w = c1 / max(max(c2, e + log h) / e, log h): for c2 on the grid, c1 by least squares with the controls (as `pcf.fit_pcf`)."""
    out = []
    for sample in ("full", "half1", "half2"):
        X, y, Z, psu = P28.arrays(dict(share=AWAY, sample=sample, rows=None))
        ctrl = pcf.control(X, P28.criterion(Z, psu), exogenous=P28.EXOGENOUS)
        My, Q = ctrl.M(y), ctrl.Q
        rss, c1 = [], []
        for c2 in PROFILE:
            f = 1.0 / np.maximum(np.maximum(c2, X[:, 0] + np.log(X[:, 1])) / X[:, 0], np.log(X[:, 1]))
            Mg = f - Q @ (Q.T @ f)
            c1.append(float(My @ Mg / (Mg @ Mg)))
            rss.append(float(My @ My - (My @ Mg) ** 2 / (Mg @ Mg)))
        i = int(np.argmin(rss))
        out.append(dict(sample=sample, c2=float(PROFILE[i]), c1=c1[i], rss=rss[i], rise={f"{c:.2f}": rss[int(np.argmin(np.abs(PROFILE - c)))] - rss[i] for c in SHOW}))
    return out


BOOT_REPS = 100


def boot_constants() -> None:
    runs = {r["sample"]: r for r in P26.read(F.OUT / "runs.jsonl") if "error" not in r and r["share"] == AWAY}
    rec = runs["full"]
    X, y, Z, psu = P28.arrays(dict(share=AWAY, sample="full", rows=None))
    form = parametrize(rec["selected"]["expr"], 2)
    starts = [np.asarray(form.values, dtype=float)] + [np.asarray(s, dtype=float) for s in STARTS]
    codes = np.unique(psu, return_inverse=True)[1]
    groups = np.split(np.argsort(codes, kind="stable"), np.cumsum(np.bincount(codes))[:-1])
    rng = np.random.default_rng(derived_seed("phase36/enigh-constants-boot", AWAY))
    draws = []
    with (F.OUT / "constants_boot.jsonl").open("w", encoding="utf-8") as f:
        for b in range(BOOT_REPS):
            pick = rng.integers(0, len(groups), len(groups))
            idx = np.concatenate([groups[i] for i in pick])
            cl = np.repeat(np.arange(len(pick)), [len(groups[i]) for i in pick])
            ctrl = pcf.control(X[idx], P28.criterion(Z[idx], cl), exogenous=P28.EXOGENOUS)
            fit = pcf.fit_pcf(form, X[idx], y[idx], ctrl, starts, bound=BOUND, max_nfev=MAX_NFEV)
            draws.append([float(v) for v in fit.theta])
            f.write(json.dumps(dict(draw=b, theta=draws[-1], rss=float(fit.rss), ok=bool(fit.ok))) + "\n")
            print(b, draws[-1], flush=True)
    D = np.array(draws)
    L = [f"# ENIGH: the constants of {AWAY} over {BOOT_REPS} resamples of the sampling units (post hoc)", "",
         "Written by `experiments/phase36_enigh_distance.py --part boot`, after the results had been read.", "",
         "| constant | estimate | standard error (record) | sd of the draws | 2.5% | 97.5% |", "|---|---|---|---|---|---|"]
    for j, (v, se) in enumerate(zip(rec["theta"], rec["se"])):
        L.append(f"| c{j + 1} | {v:.6f} | {se:.6f} | {D[:, j].std(ddof=1):.6f} | {np.quantile(D[:, j], 0.025):.6f} | {np.quantile(D[:, j], 0.975):.6f} |")
    (F.OUT / "constants_boot.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    warnings.filterwarnings("ignore")
    runs = [r for r in P26.read(F.OUT / "runs.jsonl") if "error" not in r]
    ref = {r["share"]: r for r in runs if r["sample"] == "full"}
    boot = {r["share"]: r for r in P26.read(F.OUT / "boot.jsonl") if "error" not in r}
    rows = []
    for s in P28.SHARES:
        rows.append(distance(s, ref[s], boot[s]))
        print(rows[-1], flush=True)
    cons = constants({r["sample"]: r for r in runs if r["share"] == AWAY})
    prof = profile()
    with PATH.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(dict(kind="distance") | r) + "\n")
        for r in cons:
            f.write(json.dumps(dict(kind="constants") | r) + "\n")
        for r in prof:
            f.write(json.dumps(dict(kind="profile") | r) + "\n")
    L = ["# ENIGH: distance between formula and spline, and the constants of food away from home (post hoc)", "",
         "Written by `experiments/phase36_enigh_distance.py`, after the results had been read.", "",
         "## Distance over the interior households, points of the budget", "",
         "| share | same formula | centred | centred (record) | uncentred | mean difference | sd of the spline | centred / sd | record |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['share']} | {r['same']} | {r['centred']:.3f} | {r['centred_record']:.3f} | {r['uncentred']:.3f} | {r['mean']:.3f} | {r['sd_spline']:.3f} | "
                 f"{r['centred'] / r['sd_spline']:.3f} | {r['sd_ratio_record']:.3f} |")
    L += ["", f"## The formula of {AWAY}, refitted from four starts", "", "| sample | n | start | constants | RSS |", "|---|---|---|---|---|"]
    for r in cons:
        for st, th, rss in zip(r["starts"], r["theta"], r["rss"]):
            L.append(f"| {r['sample']} | {r['n']} | {', '.join(f'{v:.4g}' for v in st)} | {', '.join(f'{v:.6f}' for v in th)} | {rss:.6f} |")
        if r["record_se"]:
            L.append(f"| {r['sample']} | record | | {', '.join(f'{v:.6f} ({s:.6f})' for v, s in zip(r['record_theta'], r['record_se']))} | |")
    L += ["", f"## The profile of {AWAY} in the kink constant c2 (c1 estimated at each c2)", "",
          "| sample | c2 at the minimum | c1 there | RSS | " + " | ".join(f"rise at {c:.2f}" for c in SHOW) + " |", "|---|---|---|---|" + "---|" * len(SHOW)]
    for r in prof:
        L.append(f"| {r['sample']} | {r['c2']:.4f} | {r['c1']:.6f} | {r['rss']:.6f} | " + " | ".join(f"{v:.5f}" for v in r["rise"].values()) + " |")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("distance", "boot"), default="distance")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    boot_constants() if a.part == "boot" else main()
