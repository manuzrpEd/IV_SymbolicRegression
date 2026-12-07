"""Phase 13: the report computed over the whole accepted set, on the one-regressor runs of Phase 12.

The verdict of `symiv.identification.identification_report` compares one fit per candidate form (its S-minimizing
constants) with the reference fit of the selected form. A form can hold accepted constants whose functions are far
from the reference fit although its S-minimizer is near, and the selected form is tested through an infimum over its
constants, not at the constants that are reported. This script measures both, for the method's candidates:

- AR at the reported constants: the guarded AR statistic of the selected form at its reference (two-step GMM) fit,
  against the critical value of the report;
- the diameter of the accepted set: the largest distance, in the report's own distance (trimmed, and untrimmed), from
  the reference function to f_s(.; theta) over every candidate s (the selected one included) and every theta with
  AR_s(theta) <= critical value. The accepted constants of each form are explored by sampling, as in
  `phase13_formulaband.py` (normal proposals around the S-minimizer at four scales of the Wald standard errors, then
  two rounds around the accepted points that are farthest from the reference function), so the computed diameter is a
  LOWER bound of the true one;
- a verdict from these: "rejected" if the selected form fails its S test; otherwise "concordant" if the reported
  constants are accepted, no accepted constant is at the bound of the parameter set, and the diameter is at most
  tau = 0.2; otherwise "discordant";
- the event of the paper's guarantee for the report as computed (its equation for the trimmed distance): a candidate
  has the true form, the report says concordant, and the distance from the law to the reference function, with the
  tenth of the sample where they differ most left out and in the report's scale, exceeds 1.027 tau;
- on the subset of `phase13_reruns.py` (152 runs): for every accepted form with two constants, the
  diameter by a dense grid of 81 x 81 points over +-8 Wald standard errors around the S-minimizer, next to the sampled
  one, to measure what the sampling misses.

    python experiments/phase13_fullset.py --workers 2          # 1 h 38 min as measured; resumable
    python experiments/phase13_fullset.py --report             # writes experiments/phase13/fullset.md
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ARMS_FILE, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import ar_statistic, s_statistic, wald_se  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "fullset.jsonl"
REPORT = OUT_DIR / "fullset.md"
ARM, LEVEL, BOUND, TAU, SD_FLOOR = "c", 0.95, 10.0, 0.2, 0.1
SCALES, DRAWS_PER_SCALE = (0.5, 1.5, 3.0, 5.0), 300
REFINE_ROUNDS, REFINE_POINTS, REFINE_DRAWS, REFINE_SCALE = 2, 20, 20, 0.5
GRID_SIDE, GRID_SE = 81, 8.0
SEEDS_PER_CELL = {"fresh": 4, "held": 4, "random": 3}
IDS = ("grid", "design", "law", "n", "seed")
LABEL = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def explore(form, X, y, crit, theta_s, c, restrict, dist, rng, grid: bool):
    """Largest trimmed and untrimmed distance to the reference function over sampled accepted constants."""
    p = len(theta_s)
    accepted, d = [np.asarray(theta_s, dtype=float)], [dist(form(X, theta_s))]
    if p == 0:
        return d[0], 1, False, None
    se = wald_se(form, X, y, crit, theta_s)
    step = np.array([float(se[j]) if np.isfinite(se[j]) and se[j] > 0 else 0.05 * max(1.0, abs(theta_s[j])) for j in range(p)])

    def consider(th):
        if ar_statistic(form, X, y, crit, th, **restrict) <= c:
            v = form(X, th)
            if np.all(np.isfinite(v)):
                accepted.append(th)
                d.append(dist(v))

    for sc in SCALES:
        for _ in range(DRAWS_PER_SCALE):
            consider(np.clip(accepted[0] + sc * step * rng.standard_normal(p), -BOUND, BOUND))
    for _ in range(REFINE_ROUNDS):
        far = np.argsort([-a[0] for a in d])[:REFINE_POINTS]
        for i in far:
            for _ in range(REFINE_DRAWS):
                consider(np.clip(accepted[i] + REFINE_SCALE * step * rng.standard_normal(p), -BOUND, BOUND))
    at_bound = bool(any(np.any(np.abs(th) >= BOUND - 1e-9) for th in accepted))
    sampled = (max(a[0] for a in d), max(a[1] for a in d))
    grid_max = None
    if grid and p == 2:
        g = [], []
        axes = [np.clip(theta_s[j] + GRID_SE * step[j] * np.linspace(-1, 1, GRID_SIDE), -BOUND, BOUND) for j in range(2)]
        best = (0.0, 0.0)
        for a in axes[0]:
            for b in axes[1]:
                th = np.array([a, b])
                if ar_statistic(form, X, y, crit, th, **restrict) <= c:
                    v = form(X, th)
                    if np.all(np.isfinite(v)):
                        dd = dist(v)
                        best = (max(best[0], dd[0]), max(best[1], dd[1]))
        grid_max = best
    return sampled, len(accepted), at_bound, grid_max


def work(r: dict, benchmark: bool) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    X, y = s.X, s.y
    n = len(y)
    crit = default_criterion(s)
    c = float(chi2.ppf(LEVEL, crit.K))
    rng = np.random.default_rng([20261209, zlib.crc32(f"{r['grid']}|{r['design']}|{r['law']}".encode()), int(r["seed"])])
    envelope = 3.0 * float(np.max(np.abs(y)))
    floor = 1e-8 * float(np.std(y))
    cap_n = max(5.0, float(np.sqrt(2 * np.log(n))))
    keep, keep2 = int(np.ceil(0.95 * n)), 2 * int(np.ceil(0.95 * n)) - n

    def cap_for(res):
        a = np.abs(res)
        return max(cap_n * max(1.4826 * float(np.median(a)), floor), float(np.quantile(a, 0.995)))

    sel = r["arms"][ARM]
    form = parametrize(sel["expr"], 1)
    fit = fit_gmm(form, X, y, crit, bound=BOUND, seed=r["seed"])
    f_hat = form(X, fit.theta)
    sd = max(float(f_hat.std()), SD_FLOOR * float(np.std(y)))

    def dist(v):
        diff = np.sort((v - f_hat) ** 2)
        return float(np.sqrt(diff[:keep].mean()) / sd), float(np.sqrt(diff.mean()) / sd)

    restrict = dict(envelope=envelope, cap=cap_for(y - f_hat))
    S_sel, theta_s = s_statistic(form, X, y, crit, fit.theta, BOUND, seed=r["seed"], **restrict)
    ar_reported = float(ar_statistic(form, X, y, crit, fit.theta, **restrict))
    d0 = np.sort((s.f0 - f_hat) ** 2)
    out = {k: r[k] for k in IDS}
    out.update(verdict=r["diagnostic"]["verdict"], coverage=bool(sel["coverage"]), recovered=bool(sel["recovered"]), rel_error=sel["rel_error"],
               S_selected=float(S_sel), critical=c, ar_reported=ar_reported, reported_accepted=bool(ar_reported <= c),
               law_trim10=float(np.sqrt(d0[:keep2].mean()) / sd), law_trim5=float(np.sqrt(d0[:keep].mean()) / sd), law_full=float(np.sqrt(d0.mean()) / sd))
    diam, diam_full, at_bound, n_forms, n_acc, bench = 0.0, 0.0, False, 0, 0, []
    if S_sel <= c:
        sel_form = str(form.form)
        todo = [(form, theta_s, restrict, True)]
        for cd in r["candidates"]:
            if not ARM_SETS[ARM] & set(cd["sets"]):
                continue
            try:
                cf = parametrize(cd["expr"], 1)
                if str(cf.form) == sel_form:
                    continue
                cfit = fit_gmm(cf, X, y, crit, bound=BOUND, n_starts=2, seed=r["seed"])
                res = y - cf(X, cfit.theta)
                if not np.all(np.isfinite(res)):
                    continue
                rs = dict(envelope=envelope, cap=cap_for(res))
                S, th = s_statistic(cf, X, y, crit, cfit.theta, BOUND, n_starts=2, seed=r["seed"], **rs)
                if S <= c and np.all(np.isfinite(cf(X, th))):
                    todo.append((cf, th, rs, False))
            except Exception:
                continue
        for f, th, rs, is_sel in todo:
            try:
                (d5, dfull), k, ab, gm = explore(f, X, y, crit, th, c, rs, dist, rng, benchmark)
            except Exception:
                continue
            diam, diam_full, at_bound = max(diam, d5), max(diam_full, dfull), at_bound or ab
            n_forms += 1
            n_acc += k
            if gm is not None:
                bench.append(dict(selected=is_sel, sampled=d5, grid=gm[0], sampled_full=dfull, grid_full=gm[1]))
    rejected = bool(S_sel > c)
    full = "rejected" if rejected else ("identified" if out["reported_accepted"] and not at_bound and diam <= TAU else "weakly identified")
    out.update(diameter=diam, diameter_full=diam_full, at_bound=at_bound, n_forms=n_forms, accepted=n_acc, verdict_fullset=full,
               benchmark=bench, secs=time.time() - t0)
    return out


def _safe(r: dict, benchmark: bool) -> dict:
    try:
        return work(r, benchmark)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and r["diagnostic"]["arm"] == ARM]
    return list({key(r): r for r in rows}.values())


def in_subset(r: dict) -> bool:
    return r["seed"] < phase12.SEED0 + SEEDS_PER_CELL[r["grid"]]


def run(workers: int, limit: int | None) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in rows_in() if key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r, in_subset(r)) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 20 == 0 or i == len(todo) or "error" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s  about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  fullset done", flush=True)


def report() -> None:
    allrows = read(OUT)
    rows = list({key(r): r for r in allrows if "error" not in r}.values())
    out: list[str] = []
    w = out.append

    def pct(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    w("# Phase 13: the report over the whole accepted set\n")
    w(f"{len(rows)} one-regressor runs of Phase 12 ({sum('error' in r for r in allrows)} errors), method's candidates. Written by "
      "`experiments/phase13_fullset.py --report`. The diameter is a lower bound (sampled); distances are the report's (5% trimmed, in sd of the reference function).\n")
    w("## 1. The verdict of the report and the verdict over the whole accepted set\n")
    w("| Report \\ Whole set | concordant | discordant | rejected | Total |")
    w("|---|---|---|---|---|")
    for a in LABEL:
        rs = [r for r in rows if r["verdict"] == a]
        w(f"| {LABEL[a]} | " + " | ".join(str(sum(r["verdict_fullset"] == b for r in rs)) for b in LABEL) + f" | {len(rs)} |")
    w("")
    w("| Verdict | N | Within 0.1 sd of the law | Within 0.2 sd | Form recovered | A candidate has the true form |")
    w("|---|---|---|---|---|---|")
    for name, k in (("Report: concordant", "verdict"), ("Whole set: concordant", "verdict_fullset")):
        rs = [r for r in rows if r[k] == "identified"]
        w(f"| {name} | {len(rs)} | {pct(sum(r['rel_error'] <= 0.1 for r in rs), len(rs))} | {pct(sum(r['rel_error'] <= 0.2 for r in rs), len(rs))} | "
          f"{pct(sum(r['recovered'] for r in rs), len(rs))} | {pct(sum(r['coverage'] for r in rs), len(rs))} |")
    moved = [r for r in rows if r["verdict"] == "identified" and r["verdict_fullset"] != "identified"]
    w(f"| Report concordant, whole set not | {len(moved)} | {pct(sum(r['rel_error'] <= 0.1 for r in moved), len(moved))} | "
      f"{pct(sum(r['rel_error'] <= 0.2 for r in moved), len(moved))} | {pct(sum(r['recovered'] for r in moved), len(moved))} | "
      f"{pct(sum(r['coverage'] for r in moved), len(moved))} |")
    w("")
    conc = [r for r in rows if r["verdict"] == "identified"]
    w("Among the runs that the report calls concordant: the reported constants are not accepted by the AR test in "
      f"{pct(sum(not r['reported_accepted'] for r in conc), len(conc))}; an accepted constant is at the bound of the parameter set in "
      f"{pct(sum(r['at_bound'] for r in conc), len(conc))}; the diameter exceeds 0.2 in {pct(sum(r['diameter'] > TAU for r in conc), len(conc))} "
      f"(median diameter {np.median([r['diameter'] for r in conc]):.3f}, 90th percentile {np.quantile([r['diameter'] for r in conc], 0.9):.3f}; "
      f"report's own largest distance between fits, for comparison, is at most 0.2 by definition).\n")
    by = {}
    for g, name in (("fresh", "Textbook laws"), ("held", "Held-out laws"), ("random", "Random laws")):
        rs = [r for r in rows if r["grid"] == g]
        by[name] = rs
    w("| Runs | N | Report concordant | Whole set concordant | of which within 0.2 sd |")
    w("|---|---|---|---|---|")
    for name, rs in by.items():
        fs = [r for r in rs if r["verdict_fullset"] == "identified"]
        w(f"| {name} | {len(rs)} | {sum(r['verdict'] == 'identified' for r in rs)} | {len(fs)} | {pct(sum(r['rel_error'] <= 0.2 for r in fs), len(fs))} |")
    w("")
    w("## 2. The event of the guarantee, as stated for the report that is computed\n")
    thr = 1.027 * TAU
    ev = [r for r in rows if r["coverage"] and r["verdict"] == "identified" and r["law_trim10"] > thr]
    ev5 = [r for r in rows if r["coverage"] and r["verdict"] == "identified" and r["rel_error"] > TAU]
    w(f"A candidate has the true form, the report says concordant, and the distance from the law to the reference function (10% trimmed, report's scale) "
      f"exceeds 1.027 x 0.2: {pct(len(ev), len(rows))} of runs; the bound is 5%. The event with the untrimmed error in sd of the law above 0.2, which the tables "
      f"of the evaluation use: {pct(len(ev5), len(rows))}.\n")
    w(f"Among the concordant runs, the 10%-trimmed distance in the report's scale is above 1.027 x 0.2 in "
      f"{pct(sum(r['law_trim10'] > thr for r in conc), len(conc))}; the untrimmed error in sd of the law is above 0.2 in "
      f"{pct(sum(r['rel_error'] > TAU for r in conc), len(conc))}.\n")
    w("## 2b. The threshold: how many runs get a positive verdict, and how accurate they are\n")
    w("Whole-set verdict at other thresholds on the diameter (the selected formula passes at its reported constants, no accepted constant at the bound, "
      "diameter at most the threshold). The threshold of the report, 0.2, was fixed in development; the grid here was not tuned.\n")
    w("| Threshold | Positive verdicts | Share of runs | Within the threshold of the law | Within 0.1 sd | Within 0.2 sd |")
    w("|---|---|---|---|---|---|")
    ok = [r for r in rows if r["verdict"] != "rejected" and r["reported_accepted"] and not r["at_bound"]]
    for t in (0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0):
        rs = [r for r in ok if r["diameter"] <= t]
        w(f"| {t} | {len(rs)} | {100 * len(rs) / len(rows):.0f}% | {pct(sum(r['rel_error'] <= t for r in rs), len(rs))} | "
          f"{pct(sum(r['rel_error'] <= 0.1 for r in rs), len(rs))} | {pct(sum(r['rel_error'] <= 0.2 for r in rs), len(rs))} |")
    w("")
    w("## 2c. Positive verdicts with and without a competitor in the set\n")
    w("| Runs reported as concordant | N | Within 0.1 sd | Within 0.2 sd | Whole set concordant |")
    w("|---|---|---|---|---|")
    for name, rs in (("The selected form is the only form accepted", [r for r in conc if r["n_forms"] == 1]),
                     ("Other forms are accepted too", [r for r in conc if r["n_forms"] > 1])):
        w(f"| {name} | {len(rs)} | {pct(sum(r['rel_error'] <= 0.1 for r in rs), len(rs))} | {pct(sum(r['rel_error'] <= 0.2 for r in rs), len(rs))} | "
          f"{pct(sum(r['verdict_fullset'] == 'identified' for r in rs), len(rs))} |")
    w("")
    w("## 3. What the sampling misses: a dense grid for forms with two constants\n")
    b = [x for r in rows for x in r["benchmark"]]
    if b:
        ratio = np.array([x["sampled"] / x["grid"] for x in b if x["grid"] > 1e-6])
        w(f"{len(b)} accepted two-constant forms in {sum(bool(r['benchmark']) for r in rows)} runs of the subset. Sampled diameter over grid diameter "
          f"(81 x 81 points over +-8 standard errors): median {np.median(ratio):.2f}, 10th percentile {np.quantile(ratio, 0.1):.2f}, minimum {ratio.min():.2f}; "
          f"the sampled one is at least 0.9 of the grid one in {pct(int(np.sum(ratio >= 0.9)), len(ratio))}. The grid is itself finite, so ratios above one occur "
          f"(maximum {ratio.max():.2f}). Forms for which the grid diameter exceeds 0.2 and the sampled one does not: "
          f"{sum(x['grid'] > TAU >= x['sampled'] for x in b)} of {len(b)}.\n")
    w(f"Median seconds per run {np.median([r['secs'] for r in rows]):.1f}.\n")
    REPORT.write_text("\n".join(out), encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    report() if a.report else run(a.workers, a.limit)
