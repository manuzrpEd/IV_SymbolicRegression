"""Phase 32: the distance rule (`symiv.selection2`: S2, V2, R2) on the two-regressor Engel curves of Phase 28.

POST HOC. Nothing here was specified before the data were analysed. Phase 28 (experiments/phase28_enigh2.py) was
specified and run with the procedure P; the distance rule was chosen afterwards on simulated samples (Phases 29 and
30) and its constants (LAMBDA = 50, TAU = 0.1, LEVEL = 0.05) were never tested on data. This script was written after
the results of Phase 28 had been read. It runs no search and refits no candidate set: it reads the records of Phase 28
and recomputes. It edits no file of the earlier phases.

    python experiments/phase32_enigh2_distance.py --part records   # -> phase32/records.jsonl (resumable: one line per run of Phase 28)
    python experiments/phase32_enigh2_distance.py --part report    # -> phase32/summary.md, from records.jsonl only
    --shares food_home ...   only these shares;  --samples full half1 half2   only these samples

Why no new search is needed. `phase28/runs.jsonl` keeps, for each of the 24 runs (8 budget shares on all households
and on each half of the hold-out), every candidate of P that was refitted (`cands`: the formula as proposed, its
sources, nodes, number of constants, J, score, and the formula at its refitted constants), as the run records of
Phases 26 and 27 do, from which `phase29_candidates.py` built the candidate records of the simulations. What the rule
needs beyond that is each candidate's distance from the first step, which is computed here as Phase 29 computes it,
on the sample of the run, with the first step refitted from the work seed of the run record.

What is done for one run (share, sample):
  sample      `phase28_enigh2.arrays` and `criterion` (the clustered criterion of the run);
  first step  `fit_control_function_exog(X, y, crit, exogenous=[1], seed=work seed)`, as `phase28_enigh2.run_task`;
  dist_cf     for every candidate of P: root mean square over the sample of (fitted formula - first-step fit),
              divided by the sd of the first-step fit over the sample (`phase29_candidates.dist`);
  selection   `selection2.select_original` (the rule of P) and `selection2.select2(cands, n)`, n the number of
              households of the run; the J, p, nodes and score of a candidate are those of the run record;
  verdict     `selection2.verdict2(S2's candidate, K)`: positive iff J <= the 95% quantile of chi2(K - p) and
              dist_cf <= 0.1. J is the statistic of the run, with the weight clustered by primary sampling unit.
              The same two conditions are also recorded for the formula P selected (not a verdict of either rule);
  estimate    R2: the formula S2 selects if V2 is positive, otherwise the first-step spline;
  functionals `phase28_enigh2.functionals` for the formula P selected, the formula S2 selects and the spline: the
              share, dw/dlog x0, the expenditure elasticity and dw/dlog x1 at the median point of the WHOLE sample
              (also for the runs on a half, so that every row speaks of the same household), and averaged over the
              interior points of the sample of the run; the floor of the elasticity is that of Phase 28 with the sd
              of the share in the sample of the run;
  hold-out    for a run on a half: the Anderson-Rubin statistic on the other half (its clustered criterion) of the
              formula P selected, of the formula S2 selects and of the spline, as `phase28_enigh2.analyse_holdout`.
  checks      cf_info_ok        the first step fitted here has the `cf_info` (J, q, columns) of the run record;
              selected_ok       the original rule applied here to the recorded candidates returns sets.P of the run
                                record (found, expr, J within 1e-6 relative, number of candidates);
              refit_ok          the formula P selected, refitted here by the call of the run (`selection.score` with
                                the pilot weight and the work seed), has the recorded J (1e-6 relative) and the
                                recorded fitted formula; the same for the formula S2 selects (`refit2_ok`);
              functionals_ok    whole sample: the functionals of P and of the spline at the median point equal those
                                of phase28/analysis.jsonl (1e-9 relative);
              holdout_ok        halves: the AR statistics of P and of the spline equal those of phase28/analysis.jsonl
                                (1e-9 relative).
              `reproduced` is the conjunction of those that apply.

No PySR and no Julia are loaded.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase28_enigh2 as P28  # noqa: E402  (first: it imports phase25_common, which sets the thread variables before NumPy loads)

import argparse  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase25_common as C  # noqa: E402
import phase26 as P26  # noqa: E402
import phase29_candidates as P29  # noqa: E402
from symiv import selection  # noqa: E402
from symiv.baselines.multi_exog import fit_control_function_exog  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import ar_statistic  # noqa: E402
from symiv.selection import score  # noqa: E402
from symiv.selection2 import LAMBDA, LEVEL, TAU, j_critical, score2, select2, select_original, verdict2  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase32"
SRC_DIR = P28.OUT_DEFAULT
D = P28.D
P_SOURCES = P28.SETS["P"]
REL_J, REL_F = 1e-6, 1e-9
OTHER = {"half1": "half2", "half2": "half1"}
FKEYS = ("share", "d_logexp", "elasticity", "d_logsize")


def key(r: dict) -> tuple:
    return (r["share"], r["sample"])


def j_pvalue(J, K: int, p: int):
    return float(chi2.sf(J, K - p)) if K - p > 0 and J is not None and math.isfinite(J) else None


def describe(c: dict | None, n: int, K: int) -> dict | None:
    """What is recorded of a selected candidate."""
    if c is None:
        return None
    return dict(found=c["expr"], expr=c["fitted"], src=c["src"], p=c["p"], nodes=c["nodes"], J=c["J"], df=K - c["p"], J_critical=j_critical(K, c["p"]),
                J_pvalue=j_pvalue(c["J"], K, c["p"]), J_pass=bool(c["J"] <= j_critical(K, c["p"])), dist_cf=c["dist_cf"],
                dist_pass=bool(c["dist_cf"] is not None and c["dist_cf"] <= TAU), score=c["score"], score2=c["score2"])


def same(a: dict | None, b: dict | None) -> bool:
    return bool(a and b and all(P29.close(a.get(k), b.get(k), REL_F) if a.get(k) is not None or b.get(k) is not None else True for k in FKEYS))


def task(r: dict, analysis: dict) -> dict:
    warnings.filterwarnings("ignore")
    u = dict(share=r["share"], sample=r["sample"], rows=r.get("rows"))
    out = dict(share=r["share"], sample=r["sample"])
    try:
        t0 = time.time()
        X, y, Z, psu = P28.arrays(u)
        Xa = P28.sample(u["rows"])["X"]
        med_all = np.median(Xa, axis=0)  # the median point of the whole sample
        _, _, _, inner = P28.points(X)
        n, K, ws = len(y), r["K"], r["work_seed"]
        crit = P28.criterion(Z, psu)
        cf = fit_control_function_exog(X, y, crit, P28.EXOGENOUS, seed=ws)
        v_cf = np.asarray(cf(X), dtype=float)
        sd_cf = float(v_cf.std())
        floor = P28.FLOOR * float(y.std())

        cands = []
        for c in r["cands"]:
            if not P_SOURCES & set(c["src"]):
                continue
            rec = {k: c.get(k) for k in ("expr", "fitted", "src", "p", "nodes", "J", "score")}
            rec["dist_cf"] = None
            if c["fitted"] is not None:
                try:
                    g = C.formula_function(c["fitted"], D)
                    with np.errstate(all="ignore"):
                        v = np.broadcast_to(np.asarray(g(X), dtype=float).reshape(-1), (n,))
                    rec["dist_cf"] = P29.dist(v, v_cf, sd_cf)
                except Exception:
                    rec["dist_error"] = traceback.format_exc().strip().splitlines()[-1][:300]
            fin = rec["dist_cf"] is not None and math.isfinite(rec["dist_cf"]) and rec["score"] is not None and math.isfinite(rec["score"])
            rec["score2"] = score2(rec["score"], n, rec["dist_cf"]) if fin else None
            rec["J_pass"] = bool(rec["J"] is not None and rec["J"] <= j_critical(K, rec["p"])) if rec["p"] is not None and rec["p"] >= 0 else False
            cands.append(rec)

        o, s2 = select_original(cands), select2(cands, n)
        v2 = verdict2(s2, K)
        P = r["sets"]["P"]
        checks = dict(cf_info_ok=P28.jsonable(cf.info) == r["cf_info"],
                      selected_ok=bool(o is not None and o["expr"] == P.get("found") and o["fitted"] == P.get("expr") and P29.close(o["J"], P.get("J"), REL_J)
                                       and len(cands) == P["n_candidates"]))
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        for name, c in (("refit_ok", o), ("refit2_ok", s2)):
            if c is None:
                checks[name] = False
            elif name == "refit2_ok" and c is o:
                checks[name] = checks["refit_ok"]
            else:
                sc = score(c["expr"], X, y, crit, n_starts=4, seed=ws, weight=W, structure=selection.STRUCTURE)
                checks[name] = bool(P29.close(float(sc.fit.J), c["J"], REL_J) and str(sc.fitted_expr) == c["fitted"]
                                    and P29.close(float(sc.mmsc), c["score"], REL_J))

        fun = {}
        for name, g in (("P", C.formula_function(o["fitted"], D) if o else None), ("S2", C.formula_function(s2["fitted"], D) if s2 else None), ("cf", cf)):
            if g is not None:
                fun[name] = P28.functionals(g, X, med_all, inner, floor)
        fun["R2"] = fun.get("S2") if v2 else fun["cf"]

        holdout = None
        if r["sample"] == "full":
            a = analysis.get((r["share"], "full"))
            checks["functionals_ok"] = bool(a and same(fun.get("P", {}).get("median"), a["est"].get("P", {}).get("median"))
                                            and same(fun["cf"]["median"], a["est"].get("cf", {}).get("median"))
                                            and np.allclose(med_all, a["median_point"], rtol=0, atol=0))
        else:
            ut = dict(u, sample=OTHER[r["sample"]])
            Xt, yt, Zt, pt = P28.arrays(ut)
            crit_t = P28.criterion(Zt, pt)
            critical = float(chi2.ppf(P28.LEVEL, crit_t.K))
            ar = {}
            for name, c in (("P", o), ("S2", s2)):
                if c is not None:
                    f = parametrize(c["fitted"], D)
                    ar[name] = float(ar_statistic(f, Xt, yt, crit_t, f.values))
            ar["cf"] = float(ar_statistic(P28._Fitted(cf), Xt, yt, crit_t, np.empty(0)))
            holdout = dict(fit=r["sample"], test=OTHER[r["sample"]], K_test=crit_t.K, critical=critical, ar=ar,
                           rejected={k: bool(v > critical) for k, v in ar.items()})
            a = analysis.get((r["share"], "holdout"))
            dd = next((x for x in (a or {}).get("directions", []) if x["fit"] == r["sample"]), None)
            checks["holdout_ok"] = bool(dd and P29.close(ar.get("P"), dd["ar"].get("P"), REL_F) and P29.close(ar["cf"], dd["ar"].get("cf"), REL_F)
                                        and P29.close(critical, dd["critical"], REL_F))

        fin = [c for c in cands if c["score2"] is not None]
        by_score = sorted((c for c in cands if c["score"] is not None and math.isfinite(c["score"]) and c["fitted"] is not None),
                          key=lambda c: (c["score"], c["p"], c["nodes"]))
        by_score2 = sorted(fin, key=lambda c: (c["score2"], c["p"], c["nodes"]))
        nearest = min(fin, key=lambda c: c["dist_cf"]) if fin else None
        both = [c for c in fin if c["J_pass"] and c["dist_cf"] <= TAU]
        out.update(post_hoc=True, n=n, psus=r["psus"], K=K, work_seed=ws, cf_info=P28.jsonable(cf.info), sd_cf=sd_cf, sd_y=float(y.std()),
                   median_point=med_all.tolist(), n_interior=int(inner.sum()), floor=floor, constants=dict(LAMBDA=LAMBDA, TAU=TAU, LEVEL=LEVEL),
                   n_candidates=len(cands), n_with_distance=len(fin),
                   counts=dict(J_pass=sum(c["J_pass"] for c in fin), dist_pass=sum(c["dist_cf"] <= TAU for c in fin), both=len(both)),
                   nearest=describe(nearest, n, K),
                   best_passing_both=describe(min(both, key=lambda c: (c["score2"], c["p"], c["nodes"])), n, K) if both else None,
                   P=describe(o, n, K), S2=describe(s2, n, K), same_candidate=bool(o is not None and o is s2),
                   rank_of_P_under_score2=(by_score2.index(o) + 1) if o in by_score2 else None,
                   rank_of_S2_under_score=(by_score.index(s2) + 1) if s2 in by_score else None,
                   P_verdict=P.get("verdict"), P_positive=P.get("positive"), P_S_selected=P.get("S_selected"), P_critical=P.get("critical"),
                   V2=bool(v2), R2="formula" if v2 else "spline", functionals=fun, holdout=holdout, cands=cands, checks=checks,
                   reproduced=bool(all(checks.values())), secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return P28.jsonable(out)


def run(shares, samples) -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    path = OUT_DIR / "records.jsonl"
    runs = {key(r): r for r in P29.read(SRC_DIR / "runs.jsonl") if "error" not in r}
    analysis = {(a["share"], a["part"]): a for a in P29.read(SRC_DIR / "analysis.jsonl") if "exception" not in a}
    done = {key(r) for r in P29.read(path) if "error" not in r}
    todo = [u for u in P28.units(shares, None) if u["sample"] in samples and key(u) not in done]
    missing = [key(u) for u in todo if key(u) not in runs]
    if missing:
        raise SystemExit(f"no run record of Phase 28 for {missing}")
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done) -> {path}", flush=True)
    t0, n_err, n_bad = time.time(), 0, 0
    for i, u in enumerate(todo, 1):
        out = task(runs[key(u)], analysis)
        P29.append(path, out)
        tag = f"[{i}/{len(todo)}] {u['share']:17s} {u['sample']:5s}"
        if "error" in out:
            n_err += 1
            print(f"{tag} ERROR {out['error'].strip().splitlines()[-1]}", flush=True)
        else:
            n_bad += not out["reproduced"]
            print(f"{tag} {out['secs']:5.1f}s reproduced={out['reproduced']}" + ("" if out["reproduced"] else f" {out['checks']}")
                  + f" same={out['same_candidate']} V2={'+' if out['V2'] else '-'} dist {out['S2']['dist_cf']:.3f} J p {out['S2']['J_pvalue']:.3g}"
                  + f"  {time.time() - t0:5.0f}s elapsed", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  records done: {len(todo)} written, {n_err} errors, {n_bad} not reproduced, {time.time() - t0:.0f}s", flush=True)
    return 1 if n_err else 0


# ------------------------------------------------------------------ the report (from records.jsonl only)


def f3(v) -> str:
    return "–" if v is None or v != v else f"{v:.3f}"


def f4(v) -> str:
    return "–" if v is None or v != v else f"{v:.4f}"


def f1(v) -> str:
    return "–" if v is None or v != v else f"{v:.1f}"


def pv(v) -> str:
    return "–" if v is None else ("<0.0001" if v < 1e-4 else f"{v:.4f}" if v < 0.01 else f"{v:.3f}")


def same_fit(r: dict) -> bool:
    """The two rules select the same candidate, or two candidates that the refit brought to the same function (the same
    number of constants and nodes, and J, score and distance equal to 1e-6 relative)."""
    a, b = r["P"], r["S2"]
    return bool(r["same_candidate"] or (a and b and a["p"] == b["p"] and a["nodes"] == b["nodes"]
                                        and all(P29.close(a[k], b[k], REL_J) for k in ("J", "score", "dist_cf"))))


def report() -> None:
    recs_all = P29.read(OUT_DIR / "records.jsonl")
    recs = {key(r): r for r in recs_all if "error" not in r}
    order = [key(u) for u in P28.units(P28.SHARES, None) if key(u) in recs]
    full = [k for k in order if k[1] == "full"]
    halves = [k for k in order if k[1] != "full"]
    L: list[str] = []
    w = L.append
    w("# Phase 32: the distance rule on the two-regressor Engel curves of Phase 28 — POST HOC\n")
    w("**This analysis is post hoc.** Nothing in it was specified before the data were analysed: the application (Phase 28) was specified and "
      "run with the procedure P, the distance rule was chosen afterwards on simulated samples, its constants were never tested on data, and "
      "this analysis was written after the results of Phase 28 had been read. It is a description of what the rule gives on these data, not a "
      "test of the rule and not a pre-specified result of the application.\n")
    w(f"Written by `experiments/phase32_enigh2_distance.py --part report` from the {len(recs)} records of `phase32/records.jsonl` and from "
      f"nothing else. No search was run and no candidate set refitted: the candidates of P, with their J, constants and scores, are those of "
      f"`phase28/runs.jsonl`; the first step is refitted from the work seed of each run and each candidate's distance from it is computed on "
      f"the sample of the run. The rule (`symiv.selection2`, unchanged): the selection S2 minimises score + {LAMBDA:g} ln(n) dist² (score = "
      f"J + p ln n + 0.5 nodes ln(9 + d), the criterion of P; dist = root mean square of formula minus first-step spline over the sample, in sd "
      f"of the spline fit); the verdict V2 is positive iff the J test of the selected formula does not reject at {100 * LEVEL:g}% and dist ≤ "
      f"{TAU:g}; the reported estimate is the formula if V2 is positive, otherwise the spline. J is the statistic of the run, with the weight "
      "clustered by primary sampling unit; n is the number of households.\n")

    w("## 0. Checks\n")
    names = sorted({k for r in recs.values() for k in r["checks"]})
    w(f"- records: {len(recs_all)}, with an error: {sum('error' in r for r in recs_all)}; runs of Phase 28 covered: {len(recs)} of 24")
    w(f"- reproduced (every check that applies): {sum(r['reproduced'] for r in recs.values())} of {len(recs)}")
    for nm in names:
        app = [r for r in recs.values() if nm in r["checks"]]
        w(f"- {nm}: {sum(r['checks'][nm] for r in app)} of {len(app)}")
    w("")
    w("selected_ok: the rule of P applied to the recorded candidates returns the selection of the run record. cf_info_ok: the first step "
      "fitted here has the dimensions of the run record. refit_ok, refit2_ok: the formula P selected, and the formula S2 selects, refitted "
      "here by the call of the run, have the recorded J, score and constants. functionals_ok (whole sample): the functionals of P and of the "
      "spline at the median point equal those of the analysis of Phase 28. holdout_ok (halves): the hold-out statistics of P and of the "
      "spline equal those of the analysis of Phase 28.\n")

    def sel_table(keys, with_p_verdict):
        w("| Share | Sample | Rule | Selected formula (sources) | p | J | df | J p-value | dist | score | score + 50 ln(n) dist² | Verdict |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for k in keys:
            r = recs[k]
            for name, lab in (("P", "P"), ("S2", "distance")):
                c = r[name]
                if name == "S2" and r["same_candidate"]:
                    cell = "the same candidate"
                elif name == "S2" and same_fit(r):
                    cell = f"another candidate ({'+'.join(c['src'])}) refitted to the same function"
                else:
                    cell = f"{P28.short(c['expr'])} ({'+'.join(c['src'])})"
                if name == "P":
                    verdict = (r["P_verdict"] or "–") if with_p_verdict else "not run on a half"
                else:
                    verdict = "**positive**" if r["V2"] else ("not positive: " + " and ".join(
                        ([] if c["J_pass"] else ["J rejects"]) + ([] if c["dist_pass"] else [f"dist > {TAU:g}"])))
                w(f"| {k[0]} | {k[1]} | {lab} | {cell} | {c['p']} | {f1(c['J'])} | {c['df']} | {pv(c['J_pvalue'])} | {f3(c['dist_cf'])} | "
                  f"{f1(c['score'])} | {f1(c['score2'])} | {verdict} |")
        w("")

    w("## 1. Selection and verdict on the whole sample\n")
    w("Two rows per share: the formula P selected, with the verdict of its identification report (Phase 28), and the formula the distance "
      "rule selects, with the distance verdict. J p-value: of chi-squared with K − p degrees of freedom (K = 36).\n")
    sel_table(full, True)
    npos = sum(recs[k]["V2"] for k in full)
    w(f"The distance verdict is positive for {npos} of {len(full)} shares; the rule therefore reports the formula for {npos} and the first-step "
      f"spline for {len(full) - npos}. The two rules select the same function for {sum(same_fit(recs[k]) for k in full)} of {len(full)} shares.\n")

    w("## 2. Why the verdict is what it is: the candidates of each run\n")
    w(f"Of the candidates of P with a finite distance: how many pass the J test at {100 * LEVEL:g}%, how many are within {TAU:g} of the spline, "
      "how many do both (a positive verdict needs the selected candidate to do both); the candidate nearest to the spline, with its distance "
      "and its J p-value; the two conditions of the verdict applied to the formula P selected (not a verdict of either rule); the rank of P's "
      "formula under the distance criterion.\n")
    w("| Share | Sample | Candidates | J passes | dist ≤ 0.1 | both | Nearest: dist | Nearest: J p-value | Nearest: p | P's formula: J passes | "
      "P's formula: dist | Rank of P's formula under the distance criterion |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for k in order:
        r = recs[k]
        nr = r["nearest"]
        w(f"| {k[0]} | {k[1]} | {r['n_with_distance']} | {r['counts']['J_pass']} | {r['counts']['dist_pass']} | {r['counts']['both']} | "
          f"{f3(nr['dist_cf'])} | {pv(nr['J_pvalue'])} | {nr['p']} | {'yes' if r['P']['J_pass'] else 'no'} | {f3(r['P']['dist_cf'])} | "
          f"{r['rank_of_P_under_score2']} |")
    w("")

    w("## 3. Selection and verdict on the halves of the hold-out\n")
    w("The runs of P on each half of the primary sampling units (K = 31). P's report was not run on the halves.\n")
    sel_table(halves, False)
    w(f"The distance verdict is positive in {sum(recs[k]['V2'] for k in halves)} of {len(halves)} half-sample runs; the two rules select the "
      f"same function in {sum(same_fit(recs[k]) for k in halves)} (the same candidate in {sum(recs[k]['same_candidate'] for k in halves)}, and in "
      f"{sum(same_fit(recs[k]) and not recs[k]['same_candidate'] for k in halves)} two candidates that the refit brought to the same function).\n")

    labels = (("P", "P's formula"), ("S2", "distance-selected formula"), ("cf", "first-step spline"))
    for sec, fk, title, fm, note in (
            (4, "elasticity", "Expenditure elasticity at the median household", f3,
             "1 + (dw/dlog x0)/w at fixed household size."),
            (5, "d_logsize", "Effect of household size at the median household (dw/dlog x1)", f4,
             "The change of the budget share per unit of log household size at fixed per-capita expenditure."),
            (6, "share", "Fitted budget share at the median household", f4, "")):
        w(f"## {sec}. {title}\n")
        w((note + " " if note else "") + "The median household is the median point of the whole sample (per-capita expenditure "
          f"{recs[order[0]]['median_point'][0]:.4f}, size {recs[order[0]]['median_point'][1]:.0f}) in every row, also for the fits on a half. "
          "\"Reported by the distance rule\": the distance-selected formula where its verdict is positive, otherwise the spline.\n")
        w("| Share | Sample | " + " | ".join(lab for _, lab in labels) + " | Reported by the distance rule |")
        w("|---|---|---|---|---|---|")
        for k in order:
            r = recs[k]
            vals = [fm((r["functionals"].get(nm) or {}).get("median", {}).get(fk)) for nm, _ in labels]
            w(f"| {k[0]} | {k[1]} | " + " | ".join(vals) + f" | {fm(r['functionals']['R2']['median'].get(fk))} ({r['R2']}) |")
        w("")

    w("## 7. The same functionals averaged over the interior households (whole sample)\n")
    w("Means over the households whose two regressors are both between their 5th and 95th percentiles, as in Phase 28.\n")
    w("| Share | Quantity | " + " | ".join(lab for _, lab in labels) + " |")
    w("|---|---|---|---|---|")
    for k in full:
        r = recs[k]
        for fk, lab, fm in (("elasticity", "elasticity", f3), ("d_logsize", "dw/dlog x1", f4), ("share", "w", f4)):
            w(f"| {k[0]} | {lab} | " + " | ".join(fm((r["functionals"].get(nm) or {}).get("interior", {}).get(fk)) for nm, _ in labels) + " |")
    w("")

    w("## 8. Hold-out: fitted on one half, tested on the other\n")
    w("Anderson–Rubin statistic on the other half, clustered by sampling unit, as in Phase 28; **bold** when above the 5% critical value. "
      "The columns of P and of the spline repeat Phase 28 (check holdout_ok).\n")
    w("| Share | Fitted on | Critical value | " + " | ".join(lab for _, lab in labels) + " |")
    w("|---|---|---|---|---|---|")
    for k in halves:
        h = recs[k]["holdout"]
        cells = [("–" if h["ar"].get(nm) is None else (f"**{f1(h['ar'][nm])}**" if h["rejected"][nm] else f1(h["ar"][nm]))) for nm, _ in labels]
        w(f"| {k[0]} | {k[1]} | {f1(h['critical'])} | " + " | ".join(cells) + " |")
    w("")
    cnt = {nm: sum(not recs[k]["holdout"]["rejected"].get(nm, True) for k in halves) for nm, _ in labels}
    diff = [k for k in halves if not same_fit(recs[k])]
    low = sum(recs[k]["holdout"]["ar"]["S2"] < recs[k]["holdout"]["ar"]["P"] for k in diff)
    high = sum(recs[k]["holdout"]["ar"]["S2"] > recs[k]["holdout"]["ar"]["P"] for k in diff)
    w(f"Not rejected on the other half: P's formula in {cnt['P']} of {len(halves)} runs, the distance-selected formula in {cnt['S2']}, the spline in "
      f"{cnt['cf']}. The statistic of the distance-selected formula is below that of P's formula in {low} runs and above it in {high} "
      f"(the same function in the other {len(halves) - len(diff)}).\n")
    path = OUT_DIR / "summary.md"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(L)} lines -> {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", required=True, choices=["records", "report"])
    ap.add_argument("--shares", nargs="+", default=list(P28.SHARES), choices=list(P28.SHARES))
    ap.add_argument("--samples", nargs="+", default=list(P28.SAMPLES), choices=list(P28.SAMPLES))
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    if a.part == "records":
        sys.exit(run([s for s in P28.SHARES if s in a.shares], a.samples))
    report()
