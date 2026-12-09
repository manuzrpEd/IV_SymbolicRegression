"""Phase 19: three levels of the positive verdict on the audit subset: representative fits, all accepted constants,
and sets that hold the selected form alone.

    python experiments/phase19_fullset.py --part run --workers 3     # no search; resumable -> phase19/fullset.jsonl
    python experiments/phase19_fullset.py --part report              # -> phase19/fullset.md
    (--trial: the trial runs of Phase 17, written to phase19/trial/; --limit N; --no-functionals: the distance only)

NOT PRE-SPECIFIED: computed on records already seen (the audit subset of `phase19_common`: Phase 17, cells
strong, het and D8, seeds 500 and 501, 36 laws, 216 runs). The subset and the definitions below were fixed before
anything was computed on it; the script was tested on the trial runs of Phase 17 only.

Why. "Concordant" in the report means that the S-minimizing fit of every other non-rejected form is within 0.2
sd of the reference fit of the selected form: agreement among representative fits, one per form. A referee
distinguishes three objects and asks that they be made operational: (1) agreement across representative fits;
(2) agreement across all accepted constants of the accepted forms; (3) uncertainty beyond the candidates
searched. Nothing computed from a candidate set measures (3). This script computes (1) and (2) and counts
apart the runs in which the non-rejected set is the selected form alone, where (1) holds with nothing compared.

Definitions, for a run that the report calls concordant (the others keep their verdict: a discordant or rejected
run is not made concordant by a stricter comparison):

- Level 1: the verdict as coded (reproduced by `phase19_common.prepare` and checked against the saved one).
- Singleton: no form other than the selected one is in the non-rejected set.
- Level 2, by `symiv.envelope`: for the selected form and every other non-rejected form s, the accepted constants
  A_s = {theta in [-10, 10]^p : AR_s(theta) <= chi2_{K, 0.95}} with the guarded statistic of the report (its
  envelope, and its cap fixed at the report's value); the diameter is the largest, over the forms and over
  A_s, of the report's distance (5% trimmed, in sd of the reference function) between f_s(.; theta) and the
  reference function, computed by constrained optimization from the S minimizer, random starts, ray points
  and a continuation (`envelope.accepted_starts`, `functional_range`, default settings, generator seed
  1000 * the run's seed + the index of the form). The computed diameter is an inner value: the true one is at
  least as large. Two versions of level 2 are reported.
    Level 2, functions: positive when the reference constants are themselves accepted by the test and the
    diameter is at most 0.2. It does not depend on how a form is written.
    Level 2, functions and constants: also no accepted constant found at the bound of the cube (neither the
    constants that attain the diameter nor any accepted starting point). This is the verdict of
    `phase13_fullset.work` with the sampling of that script replaced by an optimization; the two are compared
    (diameters, bound and verdicts), using the value saved by Phase 17 (`analysis.jsonl`, field `fullset`). A
    constant that the function does not depend on over the sample (inside a Max that never switches, for
    instance) is accepted at any value, the bound included, so this version depends on the parametrization.
- The envelope's flags are reported: runs in which a start found an S below the report's minimum, runs in which
  the two computations of the diameter disagree (numerical-uncertainty flag), runs at the bound.
- Functionals over the accepted constants (unless --no-functionals), at the quartiles q25, q50, q75 of the
  regressor in the sample: f(q25), f(q50), f(q75), the derivative f'(q50) and the elasticity q50 f'(q50)/f(q50)
  (outcome and regressor in levels, as in the simulations). For each: the range over the representative fits
  (one per accepted form), the range over all accepted constants of all accepted forms (the union of the
  envelope's ranges), and whether each contains the value of the law, which is known here. To limit the cost the
  multistart search of each end of these functionals starts from three points (the minimizer and the two accepted
  starts at which the functional is most extreme); the diameter uses every start.
- Outcome: the positive verdicts that survive each level and their accuracy (selected function within 0.2 sd of
  the law, the error of the evaluations), by cell; singletons apart.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402

import phase19_common as C  # noqa: E402
from phase12 import read  # noqa: E402

from symiv.envelope import accepted_starts, derivative_at, distance_to, elasticity_at, functional_range, value_at  # noqa: E402

FUNCTIONALS = ("f_q25", "f_q50", "f_q75", "slope_q50", "elasticity_q50")
F_SEEDS = 3  # starts of the multistart search of each end of a functional: the minimizer and the two most extreme points


def functionals_of(form, q):
    return {"f_q25": value_at(form, q[0]), "f_q50": value_at(form, q[1]), "f_q75": value_at(form, q[2]),
            "slope_q50": derivative_at(form, q[1]), "elasticity_q50": elasticity_at(form, q[1], "level")}


def work(rec: dict, saved: dict | None, with_functionals: bool) -> dict:
    warnings.filterwarnings("ignore")
    ids = {k: rec[k] for k in C.IDS}
    try:
        t0 = time.time()
        s, crit = C.sample_of(rec)
        X, y, seed = s.X, s.y, rec["seed"]
        prep = C.prepare(rec["arms"]["c"]["expr"], [c["expr"] for c in C.pool_of(rec)], X, y, crit, seed)
        v = C.verdict_of(prep)
        out = ids | dict(K=int(crit.K), reproduction=C.reproduces(v, rec["diagnostic"]), verdict=v["verdict"], n_in_set=v["n_in_set"],
                         singleton=bool(v["in_set"][0] and v["n_in_set"] == 0), error=rec["arms"]["c"]["rel_error"], max_distance=v["max_distance"],
                         saved_fullset=saved)
        if v["verdict"] != "identified":
            return out | dict(level2=None, secs=time.time() - t0)
        sel = prep.selected
        reported_accepted = bool(prep.stat(sel)(sel.theta_gmm) <= prep.c)
        q = np.quantile(X[:, 0], (0.25, 0.5, 0.75))
        law = lambda t: float(s.law(np.array([[t]]))[0])  # noqa: E731
        d_law = (law(q[1] + 1e-4) - law(q[1] - 1e-4)) / 2e-4
        truth = {"f_q25": law(q[0]), "f_q50": law(q[1]), "f_q75": law(q[2]), "slope_q50": d_law, "elasticity_q50": q[1] * d_law / law(q[1])}
        forms, diam, at_bound, uncertain, lower = [], 0.0, False, False, False
        rep_range = {k: [np.inf, -np.inf] for k in FUNCTIONALS}
        full_range = {k: [np.inf, -np.inf] for k in FUNCTIONALS}
        f_flags = {k: dict(at_bound=False, uncertain=False) for k in FUNCTIONALS}
        for i, (it, member) in enumerate(zip(prep.items, v["in_set"])):
            if not member:
                continue
            stat = prep.stat(it)
            starts = accepted_starts(stat, it.theta_s, prep.c, C.BOUND, seed=1000 * seed + i)
            r = functional_range(stat, distance_to(it.form, X, prep.f_hat, prep.sd), starts, sides=("hi",))
            start_at_bound = bool(any(np.any(np.abs(p_) >= C.BOUND * (1 - 1e-6)) for p_ in starts.points))
            row = dict(expr=it.expr, role=it.role, p=it.form.n_constants, S=it.S, S_min_envelope=r.stat_min, empty=r.empty, diameter=r.hi,
                       representative=v["distance"][i], at_bound=bool(r.hi_at_bound or start_at_bound), uncertain=r.hi_uncertain,
                       by=r.hi_by, agree=r.hi_agree, n_starts=r.n_starts, random_accepted=starts.n_random_accepted, lower_min=r.lower_min_found, evals=r.evals)
            if not r.empty:
                diam = max(diam, r.hi)
                at_bound, uncertain, lower = at_bound or row["at_bound"], uncertain or r.hi_uncertain, lower or r.lower_min_found
            if with_functionals and not r.empty:
                row["functionals"] = {}
                for name, g in functionals_of(it.form, q).items():
                    fr = functional_range(stat, g, starts, max_seeds=F_SEEDS)
                    if fr.empty:
                        continue
                    row["functionals"][name] = [fr.lo, fr.hi, fr.value_at_min, fr.at_bound, fr.uncertain]
                    rep_range[name] = [min(rep_range[name][0], fr.value_at_min), max(rep_range[name][1], fr.value_at_min)]
                    full_range[name] = [min(full_range[name][0], fr.lo), max(full_range[name][1], fr.hi)]
                    f_flags[name]["at_bound"] |= fr.at_bound
                    f_flags[name]["uncertain"] |= fr.uncertain
            forms.append(row)
        level2f = "identified" if reported_accepted and diam <= C.TAU else "weakly identified"
        level2 = "identified" if level2f == "identified" and not at_bound else "weakly identified"
        out.update(level2=level2, level2_function=level2f, diameter=diam, at_bound=at_bound, uncertain=uncertain, lower_min=lower, reported_accepted=reported_accepted,
                   n_forms=len(forms), forms=forms, secs=time.time() - t0)
        if with_functionals:
            sel_f = {k: g(sel.form.values) for k, g in functionals_of(sel.form, q).items()}
            out["functionals"] = {k: dict(truth=truth[k], selected=sel_f[k], representative=rep_range[k], full=full_range[k], **f_flags[k]) for k in FUNCTIONALS
                                  if np.isfinite(full_range[k][0])}
        return out
    except Exception:
        return ids | dict(exception=traceback.format_exc())


def run(workers: int, limit: int | None, trial: bool, with_functionals: bool) -> None:
    OUT = C.out_dir(trial) / "fullset.jsonl"
    done = C.done_keys(OUT)
    _, analysis = C.arms_and_analysis(trial)
    todo = [r for r in C.subset(trial) if C.key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    t0 = time.time()
    with OUT.open("a") as fo:
        futs = [pool.submit(work, r, analysis.get(C.key(r), {}).get("fullset"), with_functionals) for r in todo]
        for i, fut in enumerate(as_completed(futs), 1):
            out = fut.result()
            C.write_jsonl(fo, out)
            el = time.time() - t0
            msg = "ERROR " + out["exception"].strip().splitlines()[-1] if "exception" in out else \
                f"{C.LABEL[out['verdict']]} -> {C.LABEL.get(out['level2'], '-')}  {out['secs']:.0f}s"
            print(f"[{i}/{len(todo)}] {out['setting']:7s} {out['law']:14s} seed={out['seed']} {msg}  about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


def report(trial: bool) -> None:
    OUT = C.out_dir(trial) / "fullset.jsonl"
    allrows = read(OUT)
    rows = list({C.key(r): r for r in allrows if "exception" not in r}.values())
    good = [r for r in rows if r["reproduction"]["ok"]]
    L: list[str] = []
    w = L.append
    acc = lambda rs: C.pct(sum(r["error"] <= 0.2 for r in rs), len(rs))  # noqa: E731
    w("# Phase 19: the positive verdict at three levels\n")
    w(f"NOT PRE-SPECIFIED: records already seen; subset and definitions fixed beforehand (docstring of `experiments/phase19_fullset.py`, which wrote this "
      f"file). {len(rows)} runs{' (TRIAL runs of Phase 17)' if trial else ' of 216 in the audit subset'}, {sum('exception' in r for r in allrows)} records with an "
      f"error; the report as coded reproduces the saved diagnostic in {C.pct(len(good), len(rows))}, and the tables use those. Accuracy: the selected "
      "function within 0.2 sd of the law. The diameters are inner values (the true ones are at least as large).\n")
    w("## 1. Positive verdicts that survive each level\n")
    w("| Runs | N | Level 1, representative fits: positive | within 0.2 | of which singleton (selected form alone) | within 0.2 | of which with another form in the set | within 0.2 | "
      "Level 2, functions: positive | within 0.2 | of which singleton | within 0.2 | of which with another form | within 0.2 | "
      "Level 2, functions and constants: positive | within 0.2 | "
      "Sampled whole-set verdict of Phase 13 (saved): positive | within 0.2 |")
    w("|" + "---|" * 18)
    cells = sorted({r["setting"] for r in good})
    groups = [("All", good)] + [(f"Cell {c}", [r for r in good if r["setting"] == c]) for c in cells] + \
             [(f"Laws: {f}", [r for r in good if C.family(r["law"]) == f]) for f in ("wave", "step", "level", "bump", "textbook")]
    for name, rs in groups:
        if not rs:
            continue
        l1 = [r for r in rs if r["verdict"] == "identified"]
        l2 = [r for r in l1 if r["level2_function"] == "identified"]
        l2c = [r for r in l1 if r["level2"] == "identified"]
        sv = [r for r in l1 if (r.get("saved_fullset") or {}).get("verdict") == "identified"]
        sg = lambda g, flag: [r for r in g if r["singleton"] == flag]  # noqa: E731
        w(f"| {name} | {len(rs)} | {len(l1)} | {acc(l1)} | {len(sg(l1, True))} | {acc(sg(l1, True))} | {len(sg(l1, False))} | {acc(sg(l1, False))} | "
          f"{len(l2)} | {acc(l2)} | {len(sg(l2, True))} | {acc(sg(l2, True))} | {len(sg(l2, False))} | {acc(sg(l2, False))} | {len(l2c)} | {acc(l2c)} | {len(sv)} | {acc(sv)} |")
    w("")
    l1 = [r for r in good if r["verdict"] == "identified"]
    if l1:
        lost = [r for r in l1 if r["level2"] != "identified"]
        w(f"Of the {len(l1)} positive verdicts, level 2 (functions and constants) withdraws {len(lost)}: the reference constants are not accepted in {sum(not r['reported_accepted'] for r in lost)}, "
          f"a constant is at the bound of the cube in {sum(r['at_bound'] for r in lost)}, the diameter exceeds 0.2 in {sum(r['diameter'] > C.TAU for r in lost)} "
          f"(a run can have several). The withdrawn verdicts are within 0.2 sd of the law in {acc(lost)}. "
          f"Diameter over the positive verdicts: median {statistics.median(r['diameter'] for r in l1):.3f}, 90th percentile {float(np.quantile([r['diameter'] for r in l1], 0.9)):.3f}; "
          f"singletons: median {statistics.median([r['diameter'] for r in l1 if r['singleton']] or [float('nan')]):.3f}.\n")
        w("## 2. The optimized diameter against the sampled one of `phase13_fullset.work`\n")
        both = [r for r in l1 if (r.get("saved_fullset") or {}).get("verdict")]
        if both:
            ratio = [r["diameter"] / r["saved_fullset"]["diameter"] for r in both if r["saved_fullset"]["diameter"] > 1e-9]
            w(f"{len(both)} positive verdicts have a saved sampled diameter. Optimized over sampled: median {statistics.median(ratio):.2f}; the optimized one is "
              f"larger by more than 10% in {sum(x > 1.1 for x in ratio)} and smaller by more than 10% in {sum(x < 0.9 for x in ratio)} (where it is smaller the "
              f"optimization missed accepted constants that the sampling found). Verdicts: both positive {sum(r['level2'] == 'identified' and r['saved_fullset']['verdict'] == 'identified' for r in both)}, "
              f"optimized positive only {sum(r['level2'] == 'identified' and r['saved_fullset']['verdict'] != 'identified' for r in both)}, "
              f"sampled positive only {sum(r['level2'] != 'identified' and r['saved_fullset']['verdict'] == 'identified' for r in both)}, "
              f"neither {sum(r['level2'] != 'identified' and r['saved_fullset']['verdict'] != 'identified' for r in both)}. "
              f"At the bound: optimized {sum(r['at_bound'] for r in both)}, sampled {sum(bool(r['saved_fullset'].get('at_bound')) for r in both)}.\n")
        else:
            w("No saved sampled diameter for these runs.\n")
        w("## 3. Flags of the envelope\n")
        fs = [f for r in l1 for f in r["forms"]]
        w(f"{len(fs)} accepted forms in {len(l1)} runs. No accepted constants found (the envelope's own minimum is above the critical value): {sum(f['empty'] for f in fs)}. "
          f"A random start reached an S below the report's minimum: {sum(f['lower_min'] for f in fs)} forms in {sum(r['lower_min'] for r in l1)} runs. "
          f"The diameter is flagged numerically uncertain (multistart and continuation disagree, or one start alone reaches it): {sum(f['uncertain'] for f in fs)} forms "
          f"in {sum(r['uncertain'] for r in l1)} runs. At the bound of the cube: {sum(f['at_bound'] for f in fs)} forms in {sum(r['at_bound'] for r in l1)} runs. "
          f"A random start ended in the accepted set for {sum(f['random_accepted'] > 0 for f in fs)} forms.\n")
        fr = [r for r in l1 if r.get("functionals")]
        if fr:
            w("## 4. Functionals over the accepted constants\n")
            w("Among the positive verdicts. Representative: the range over the S-minimizing fits, one per accepted form. All accepted constants: the union "
              "over the accepted forms of the envelope's ranges. Width in units of the absolute value of the law's functional.\n")
            w("| Functional | Runs | Law's value inside the representative range | inside the range over all accepted constants | Median width: representative | all accepted constants | "
              "Runs with an end at the bound | with an end flagged uncertain |")
            w("|---|---|---|---|---|---|---|---|")
            for k in FUNCTIONALS:
                fk = [r["functionals"][k] for r in fr if k in r["functionals"]]
                if not fk:
                    continue
                inside = lambda f, key: f[key][0] - 1e-12 <= f["truth"] <= f[key][1] + 1e-12  # noqa: E731
                width = lambda f, key: (f[key][1] - f[key][0]) / max(abs(f["truth"]), 1e-12)  # noqa: E731
                w(f"| {k} | {len(fk)} | {C.pct(sum(inside(f, 'representative') for f in fk), len(fk))} | {C.pct(sum(inside(f, 'full') for f in fk), len(fk))} | "
                  f"{statistics.median(width(f, 'representative') for f in fk):.3f} | {statistics.median(width(f, 'full') for f in fk):.3f} | "
                  f"{sum(f['at_bound'] for f in fk)} | {sum(f['uncertain'] for f in fk)} |")
            w("")
    w(f"Median seconds per run with a positive verdict {statistics.median([r['secs'] for r in l1] or [float('nan')]):.0f}, largest {max([r['secs'] for r in l1] or [float('nan')]):.0f}; "
      f"total {sum(r['secs'] for r in rows) / 3600:.2f} worker-hours.\n")
    (C.out_dir(trial) / "fullset.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["run", "report"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true")
    ap.add_argument("--no-functionals", action="store_true")
    a = ap.parse_args()
    run(a.workers, a.limit, a.trial, not a.no_functionals) if a.part == "run" else report(a.trial)
