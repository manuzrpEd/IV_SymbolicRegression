"""Phase 19: three statistics for inclusion in the set of the report, side by side.

    python experiments/phase19_stat.py --part sets --workers 3     # Part 1, saved runs; resumable -> phase19/stat_sets.jsonl
    python experiments/phase19_stat.py --part size --workers 3     # Part 2, new samples; resumable -> phase19/stat_size.jsonl
    python experiments/phase19_stat.py --part report               # -> phase19/stat.md (both parts, from the records)
    (--trial: Part 1 on the trial runs of Phase 17, Part 2 on seeds 1,990,000 and above, written to phase19/trial/;
     --limit N: at most N runs or blocks)

Why. The report keeps a form when its S statistic is at most the 95% point of chi-square(K). The statistic that
is run is not the Anderson-Rubin statistic of the paper's proposition: the constants are restricted to an
envelope (values of the formula within 3 max|y|) and the residuals are winsorized inside the weight (the cap),
while the moments keep the residuals as they are. With the cap fixed, the statistic at the true constants is
asymptotically a weighted sum of chi-squares with weights of at least one, not a chi-square(K), so the test
rejects the true form more often than its level when the cap binds. A referee asked for the three statistics to
be compared, for false exclusion and for power, with heavy tails and heteroskedasticity, and for K to be varied
independently of n.

The three statistics, for a form s with constants theta, residuals r = y - f_s(X; theta), moments g = A'r and
Sigma_hat(theta) = A' diag(r^2) A:

  (i)   conventional:  AR(theta) = g' Sigma_hat(theta)^{-1} g, no envelope, no cap; S = its minimum over the
        cube; in the set when S <= chi2_{K, 0.95}.
  (ii)  guarded, as coded:  AR_w(theta) = g' Omega_w(theta)^{-1} g with Omega_w = A' diag(min(|r|, cap)^2) A,
        infinite outside the envelope; S_w = its minimum; in the set when S_w <= chi2_{K, 0.95}.
  (iii) guarded, calibrated:  the same S_w and minimizer theta_w, compared with q(theta_w), the 95% quantile of
        sum_j lambda_j chi2_1 with lambda the eigenvalues of Omega_w^{-1/2} Sigma_hat Omega_w^{-1/2} at theta_w.
        The quantile is computed by Imhof's inversion formula (numerical integration, Brent's method for the
        quantile; `phase19_common.calibrated_critical`); it is the chi-square quantile when no residual exceeds
        the cap; 20,000 simulated draws with a fixed seed are the fallback if the integration fails, and the
        number of fallbacks is recorded. The critical value is evaluated at the minimizer of the guarded
        statistic only, not minimized over the constants jointly with the statistic: a form is kept by (iii)
        only if its S_w-minimizing constants pass, so set (iii) as computed can be smaller than the set
        {s : AR_w(theta) <= q(theta) for some theta}. Since every lambda is at least one, (iii) keeps every
        form that (ii) keeps.
  In all three the minimum is the local search of the report (`s_statistic`: two starts, three for the selected
  form), the cap is computed from the form's two-step GMM fit as in the report, and the cube is [-10, 10]^p.

PART 1. NOT PRE-SPECIFIED: computed on records already seen (the audit subset of `phase19_common`: Phase 17,
cells strong, het, D8, seeds 500 and 501, 36 laws, 216 runs; subset fixed before anything was computed).
For each run, the report under each of the three statistics, the selection unchanged: the forms in the set,
the verdict (for (iii) the AR intervals of the selected constants use the calibrated critical value of the
selected form), and the largest distance. The report gives how the set and the verdict differ, and the positive
verdicts with their accuracy under each.

PART 2. A size and power study on new samples, specified here before any of them was drawn.
- Laws: log, power, kink, saturation, with their own forms and constants (as `phase17_size.py`).
- Designs: D1; het (D1 with het = 0.5); D2; D7 (uniform instrument, t(5) shocks); and t3, new: a sample of D1
  whose structural error u is replaced by u / sqrt(W) with W a chi-square(3) drawn independently of everything
  (generator seeded by the sample's seed and 1903). Given u normal this error has a Student t(3) law scaled to
  the variance of u, keeps its correlation with the first-stage error and has mean zero given Z.
  `designs.py` is not modified.
- n and K, varied separately: n = 2,000 with K in {7, 13, 26}; n = 8,000 with K in {13, 20}. Spline instruments
  (`gmm_criterion(Z, K)`); 13 and 20 are the method's rule at the two sample sizes. The K values of one n are
  computed on the same samples.
- Seeds 1,900,000 + rep, used by no other phase. For each design and law: 200 samples at n = 2,000 and 40 at
  n = 8,000; the first 10 at n = 2,000 and the first 2 at n = 8,000 also carry the power part. These numbers
  were set from the time per sample measured on trial seeds (1,990,000 and above) on the machine in use, one
  process, other jobs running: about 4.4 s for a sample at n = 2,000 without the power part (all three K) and
  48 s with it; about 11 s and 168 s at n = 8,000 (both K). With 20 combinations of design and law that is
  200 x 20 x 4.4 + 40 x 20 x 11 + 10 x 20 x 44 + 2 x 20 x 157 seconds, about 11.5 worker-hours.
  Monte Carlo standard error of a rejection rate of 5%: 0.77 percentage points for a design at n = 2,000 with
  the four laws pooled (800 samples) and 1.5 for one law (200); 1.7 and 3.4 at n = 8,000 (160 and 40). The
  power part has 40 samples for a design at n = 2,000 (about 300 pairs of sample and wrong form) and 8 at
  n = 8,000 (about 60 pairs): enough for differences of tens of percentage points, not for small ones.
- Size. For each sample and K, the form of the law: the two-step GMM fit and the cap as in the report; the three
  statistics (a) at the true constants and (b) minimized over the constants from the GMM fit and two perturbed
  starts (as the report treats the selected form). Outcome: the share of samples in which the form is rejected.
  At the true constants the nominal value is 5%; minimized, the rate is the rate at which the true form is left
  out of the set and is at most the first.
- Power. For each law, the wrong forms are the templates of the method that cannot reproduce the law (decided
  once on a reference sample of D1 with seed 1,899,999: `form_recovered` relative error of at least 1e-4). Each
  is refitted as the report refits a candidate (two-step GMM with two starts, its own cap, S from two starts).
  Outcome: the share of (sample, wrong form) pairs that each statistic retains; for each retained form its
  distance to the law, RMS(f - f0)/sd(f0) over the sample at the S minimizer, and the share retained AND farther
  than 0.2; the share of samples in which at least one wrong form farther than 0.2 is retained.
- No expectation is written down except the ordering that follows from the definitions: (iii) rejects no more
  often than (ii).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import dataclasses  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase19_common as C  # noqa: E402
from phase12 import read  # noqa: E402
from phase17_size import true_form  # noqa: E402

from symiv.criteria.criterion import gmm_criterion  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.envelope import report_guards  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import s_statistic  # noqa: E402

ar_statistic = C.ar_statistic  # the wrapped one (see phase19_common)
from symiv.recovery import form_recovered  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

LAW_NAMES = ("log", "power", "kink", "saturation")
P2_CELLS = {"D1": ("D1", {}, False), "het": ("D1", {"het": 0.5}, False), "D2": ("D2", {}, False), "D7": ("D7", {}, False),
            "t3": ("D1", {}, True)}
NK = {2000: (7, 13, 26), 8000: (13, 20)}
SEED0, TRIAL_SEED0, REF_SEED, T3_STREAM = 1_900_000, 1_990_000, 1_899_999, 1903
BLOCK = 5
REPS_SIZE = {2000: 200, 8000: 40}  # samples for each design, law and n (set from measured times: docstring)
REPS_POWER = {2000: 10, 8000: 2}  # of which the first carry the power part
STATS = ("conventional", "guarded", "calibrated")


def critical_at(form, X, y, crit, theta, cap) -> tuple[float, float]:
    """The calibrated critical value at theta and the largest eigenvalue."""
    lam = C.cap_eigenvalues(form, X, y, crit, theta, cap)
    if np.max(lam) - 1.0 < 1e-10:
        return float(chi2.ppf(C.LEVEL, crit.K)), 1.0
    q = C.calibrated_critical(lam)
    return q, float(lam.max())


# ------------------------------------------------------------------ Part 1: the saved runs


def sets_task(rec: dict) -> dict:
    warnings.filterwarnings("ignore")
    ids = {k: rec[k] for k in C.IDS}
    try:
        t0, fb0 = time.time(), C.FALLBACKS[0]
        s, crit = C.sample_of(rec)
        X, y, seed = s.X, s.y, rec["seed"]
        exprs = [c["expr"] for c in C.pool_of(rec)]
        g = C.prepare(rec["arms"]["c"]["expr"], exprs, X, y, crit, seed)
        vg = C.verdict_of(g)
        repro = C.reproduces(vg, rec["diagnostic"])
        u = C.prepare(rec["arms"]["c"]["expr"], exprs, X, y, crit, seed, guarded=False)
        vu = C.verdict_of(u)
        assert [it.expr for it in g.items] == [it.expr for it in u.items]
        cal = [critical_at(it.form, X, y, crit, it.theta_s, it.guards["cap"]) for it in g.items]
        vk = C.verdict_of(g, None, [c[0] for c in cal])
        items = []
        for i, (a, b) in enumerate(zip(g.items, u.items)):
            r = y - a.form(X, a.theta_s)
            items.append(dict(expr=a.expr, role=a.role, p=a.form.n_constants, S_conventional=b.S, S_guarded=a.S, critical_calibrated=cal[i][0],
                              lambda_max=cal[i][1], n_capped=int(np.sum(np.abs(r) > a.guards["cap"])) if np.all(np.isfinite(r)) else -1,
                              in_conventional=vu["in_set"][i], in_guarded=vg["in_set"][i], in_calibrated=vk["in_set"][i],
                              distance_conventional=vu["distance"][i], distance_guarded=vg["distance"][i]))
        out = ids | dict(K=int(crit.K), critical=g.c, reproduction=repro, items=items, error=rec["arms"]["c"]["rel_error"])
        for name, v in (("conventional", vu), ("guarded", vg), ("calibrated", vk)):
            out[name] = dict(verdict=v["verdict"], n_in_set=v["n_in_set"], max_distance=v["max_distance"], intervals_bounded=v["intervals_bounded"])
        out.update(secs=time.time() - t0, quantile_fallbacks=C.FALLBACKS[0] - fb0)
        return out
    except Exception:
        return ids | dict(exception=traceback.format_exc())


def run_sets(workers: int, limit: int | None, trial: bool) -> None:
    OUT = C.out_dir(trial) / "stat_sets.jsonl"
    done = C.done_keys(OUT)
    todo = [r for r in C.subset(trial) if C.key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    t0 = time.time()
    with OUT.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(sets_task, r) for r in todo]), 1):
            out = fut.result()
            C.write_jsonl(fo, out)
            el = time.time() - t0
            msg = "ERROR " + out["exception"].strip().splitlines()[-1] if "exception" in out else \
                " | ".join(f"{C.LABEL[out[k]['verdict']]} {out[k]['n_in_set']}" for k in STATS) + f"  {out['secs']:.0f}s"
            print(f"[{i}/{len(todo)}] {out['setting']:7s} {out['law']:14s} seed={out['seed']} {msg}  about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    finish(pool)


def finish(pool) -> None:
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


# ------------------------------------------------------------------ Part 2: new samples


def draw(cell: str, law: str, n: int, seed: int):
    design, params, heavy = P2_CELLS[cell]
    s = simulate(design, law, n=n, seed=seed, **params)
    if heavy:
        w = np.random.default_rng([seed, T3_STREAM]).chisquare(3.0, size=n)
        u = s.hidden["u"] / np.sqrt(w)
        s = dataclasses.replace(s, y=s.law(s.X) + u, hidden=dict(s.hidden, u=u))
    return s


_WRONG: dict[str, list[str]] = {}


def wrong_templates(law: str) -> list[str]:
    """The templates that cannot reproduce the law, decided on a reference sample that no run uses."""
    if law not in _WRONG:
        X = simulate("D1", law, n=2000, seed=REF_SEED).X
        _WRONG[law] = [k for k, t in TEMPLATES.items() if not form_recovered(t, LAWS[law], X).rel_error < 1e-4]
    return _WRONG[law]


def one_sample(cell: str, law: str, n: int, seed: int, power: bool) -> dict:
    s = draw(cell, law, n, seed)
    X, y, f0 = s.X, s.y, s.f0
    form = true_form(law)
    out = dict(seed=seed, K={})
    for K in NK[n]:
        crit = gmm_criterion(s.Z, K=K)
        fit = fit_gmm(form, X, y, crit, bound=C.BOUND, seed=seed)
        g = report_guards(y, y - form(X, fit.theta))
        S_c, _ = s_statistic(form, X, y, crit, fit.theta, C.BOUND, seed=seed)
        S_g, th_g = s_statistic(form, X, y, crit, fit.theta, C.BOUND, seed=seed, **g)
        q0, l0 = critical_at(form, X, y, crit, form.values, g["cap"])
        qS, lS = critical_at(form, X, y, crit, th_g, g["cap"])
        row = dict(Kc=int(crit.K), ar=[float(ar_statistic(form, X, y, crit, form.values)), float(ar_statistic(form, X, y, crit, form.values, **g)), q0],
                   S=[float(S_c), float(S_g), qS], lam=[l0, lS])
        if power:
            wrong = {}
            for name in wrong_templates(law):
                cf = parametrize(TEMPLATES[name], 1)
                cfit = fit_gmm(cf, X, y, crit, bound=C.BOUND, n_starts=2, seed=seed)
                res = y - cf(X, cfit.theta)
                if not np.all(np.isfinite(res)):
                    wrong[name] = None  # the report leaves such a candidate out
                    continue
                gc = report_guards(y, res)
                Sc, thc = s_statistic(cf, X, y, crit, cfit.theta, C.BOUND, n_starts=2, seed=seed)
                Sg, thg = s_statistic(cf, X, y, crit, cfit.theta, C.BOUND, n_starts=2, seed=seed, **gc)
                q, _ = critical_at(cf, X, y, crit, thg, gc["cap"])
                wrong[name] = [float(Sc), float(Sg), q, C.error_to_law(cf(X, thc), f0), C.error_to_law(cf(X, thg), f0)]
            row["wrong"] = wrong
        out["K"][str(K)] = row
    return out


def block(cell: str, law: str, n: int, b: int, trial: bool) -> dict:
    warnings.filterwarnings("ignore")
    ids = dict(cell=cell, law=law, n=n, block=b)
    try:
        t0, fb0 = time.time(), C.FALLBACKS[0]
        rows, t_size, t_power = [], [], []
        for rep in range(b * BLOCK, (b + 1) * BLOCK):
            t = time.time()
            power = rep < REPS_POWER[n]
            rows.append(one_sample(cell, law, n, (TRIAL_SEED0 if trial else SEED0) + rep, power))
            (t_power if power else t_size).append(time.time() - t)
        return ids | dict(rows=rows, secs=time.time() - t0, secs_size=t_size, secs_power=t_power, quantile_fallbacks=C.FALLBACKS[0] - fb0)
    except Exception:
        return ids | dict(exception=traceback.format_exc())


def size_units(trial: bool):
    """Blocks in an order that leaves the cells balanced when the job is interrupted."""
    nb = {n: REPS_SIZE[n] // BLOCK for n in NK}
    for b in range(max(nb.values())):
        for n in NK:
            if b < nb[n]:
                for cell in P2_CELLS:
                    for law in LAW_NAMES:
                        yield (cell, law, n, b)


def run_size(workers: int, limit: int | None, trial: bool, only_n: int | None) -> None:
    OUT = C.out_dir(trial) / "stat_size.jsonl"
    done = {(r["cell"], r["law"], r["n"], r["block"]) for r in read(OUT) if "exception" not in r} if OUT.exists() else set()
    todo = [u for u in size_units(trial) if u not in done and (only_n is None or u[2] == only_n)][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} blocks of {BLOCK} samples ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    t0 = time.time()
    with OUT.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(block, *u, trial) for u in todo]), 1):
            out = fut.result()
            C.write_jsonl(fo, out)
            if "exception" in out:
                print("ERROR", out["cell"], out["law"], out["n"], out["exception"].strip().splitlines()[-1], flush=True)
            elif i % 20 == 0 or i == len(todo):
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:.0f}s, about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    finish(pool)


# ------------------------------------------------------------------ report


def report(trial: bool) -> None:
    d = C.out_dir(trial)
    L: list[str] = []
    w = L.append
    w("# Phase 19: the conventional, the guarded and the calibrated statistic\n")
    w("Written by `experiments/phase19_stat.py --part report`; the definitions and the design are in the docstring of that file. "
      "(i) conventional: the Anderson-Rubin statistic without envelope or cap, chi-square critical value. (ii) guarded: the statistic of the report as "
      "coded, chi-square critical value. (iii) calibrated: the guarded statistic against the 95% quantile of the weighted chi-square law implied by the "
      "cap, evaluated at the minimizer of the guarded statistic." + (" TRIAL records." if trial else "") + "\n")

    # ---- Part 1
    p1 = d / "stat_sets.jsonl"
    rows = list({C.key(r): r for r in read(p1) if "exception" not in r}.values()) if p1.exists() else []
    w("## Part 1. The set and the verdict on saved runs (not pre-specified: records already seen)\n")
    if rows:
        good = [r for r in rows if r["reproduction"]["ok"]]
        w(f"{len(rows)} runs{' (trial runs of Phase 17)' if trial else ' of 216 in the audit subset'}; the report as coded reproduces the saved diagnostic in "
          f"{C.pct(len(good), len(rows))}; the tables use those.\n")
        w("| Runs | N | Other forms in the set, mean: (i) | (ii) | (iii) | Runs whose set differs: (i) against (ii) | (iii) against (ii) | "
          "Concordant: (i) | (ii) | (iii) | of which within 0.2 sd of the law: (i) | (ii) | (iii) | Rejected: (i) | (ii) | (iii) |")
        w("|" + "---|" * 16)
        cells = sorted({r["setting"] for r in good})
        groups = [("All", good)] + [(f"Cell {c}", [r for r in good if r["setting"] == c]) for c in cells] + \
                 [(f"Laws: {f}", [r for r in good if C.family(r["law"]) == f]) for f in ("wave", "step", "level", "bump", "textbook")]
        for name, rs in groups:
            if not rs:
                continue
            diff = lambda a: sum(any(it[f"in_{a}"] != it["in_guarded"] for it in r["items"]) for r in rs)  # noqa: E731
            pos = {k: [r for r in rs if r[k]["verdict"] == "identified"] for k in STATS}
            w(f"| {name} | {len(rs)} | " + " | ".join(f"{statistics.mean(r[k]['n_in_set'] for r in rs):.2f}" for k in STATS)
              + f" | {diff('conventional')} | {diff('calibrated')} | " + " | ".join(str(len(pos[k])) for k in STATS) + " | "
              + " | ".join(C.pct(sum(r["error"] <= 0.2 for r in pos[k]), len(pos[k])) for k in STATS) + " | "
              + " | ".join(str(sum(r[k]["verdict"] == "rejected" for r in rs)) for k in STATS) + " |")
        w("")
        for other in ("conventional", "calibrated"):
            w(f"Verdict under (ii), in rows, against the verdict under ({'i' if other == 'conventional' else 'iii'}), in columns:\n")
            w("| (ii) \\ other | concordant | discordant | rejected |")
            w("|---|---|---|---|")
            for a in C.LABEL:
                w(f"| {C.LABEL[a]} | " + " | ".join(str(sum(r["guarded"]["verdict"] == a and r[other]["verdict"] == b for r in good)) for b in C.LABEL) + " |")
            w("")
        its = [it for r in good for it in r["items"]]
        capped = [it for it in its if it["lambda_max"] > 1 + 1e-9]
        w(f"Forms: {len(its)}. The cap binds at the minimizer (some residual above it) for {C.pct(len(capped), len(its))}; among these the calibrated critical "
          f"value over the chi-square one has median {statistics.median(it['critical_calibrated'] / r_c for r in good for it in r['items'] if it['lambda_max'] > 1 + 1e-9 for r_c in [r['critical']]) if capped else float('nan'):.2f}. "
          f"In the set under (i) and not under (ii): {sum(it['in_conventional'] and not it['in_guarded'] for it in its)}, of which farther than 0.2 from the "
          f"reference function: {sum(it['in_conventional'] and not it['in_guarded'] and it['distance_conventional'] > C.TAU for it in its)}. "
          f"Under (ii) and not under (i): {sum(it['in_guarded'] and not it['in_conventional'] for it in its)}. "
          f"Under (iii) and not under (ii): {sum(it['in_calibrated'] and not it['in_guarded'] for it in its)}, of which farther than 0.2: "
          f"{sum(it['in_calibrated'] and not it['in_guarded'] and it['distance_guarded'] > C.TAU for it in its)}. "
          f"Median seconds per run {statistics.median(r['secs'] for r in rows):.0f}.\n")
    else:
        w("No records.\n")

    # ---- Part 2
    p2 = d / "stat_size.jsonl"
    recs = [r for r in read(p2) if "exception" not in r] if p2.exists() else []
    w("## Part 2. Size and power on new samples\n")
    if not recs:
        w("No records.\n")
    else:
        def samples(cell=None, law=None, n=None):
            return [row for r in recs if (cell is None or r["cell"] == cell) and (law is None or r["law"] == law) and (n is None or r["n"] == n) for row in r["rows"]]

        def size_line(name, rows_, K):
            ks = [row["K"][str(K)] for row in rows_ if str(K) in row["K"]]
            if not ks:
                return None
            n_ = len(ks)
            c = float(chi2.ppf(C.LEVEL, ks[0]["Kc"]))
            f = lambda k, crit: f"{100 * sum(crit(x[k]) for x in ks) / n_:.1f}"  # noqa: E731
            cells_ = [f("ar", lambda v: v[0] > c), f("ar", lambda v: v[1] > c), f("ar", lambda v: v[1] > v[2]),
                      f("S", lambda v: v[0] > c), f("S", lambda v: v[1] > c), f("S", lambda v: v[1] > v[2])]
            ratio = statistics.mean(x["ar"][2] / c for x in ks)
            return f"| {name} | {K} ({ks[0]['Kc']}) | {n_} | " + " | ".join(cells_) + f" | {ratio:.3f} | {100 * sum(x['lam'][0] > 1 + 1e-9 for x in ks) / n_:.0f} |"

        head = ("| Design | K asked (columns) | Samples | At the true constants: (i) | (ii) | (iii) | Minimized over the constants: (i) | (ii) | (iii) | "
                "Calibrated over chi-square critical value, mean | Samples in which the cap binds, % |")
        w("Rejection of the true form, in percent of samples (nominal 5% at the true constants). The four laws pooled.\n")
        for n in NK:
            if not samples(n=n):
                continue
            w(f"n = {n:,}:\n")
            w(head)
            w("|" + "---|" * 11)
            for cell in P2_CELLS:
                for K in NK[n]:
                    ln = size_line(cell, samples(cell=cell, n=n), K)
                    if ln:
                        w(ln)
            w("")
        w("By law (same columns):\n")
        w(head.replace("| Design |", "| Design, law, n |"))
        w("|" + "---|" * 11)
        for n in NK:
            for cell in P2_CELLS:
                for law in LAW_NAMES:
                    for K in NK[n]:
                        ln = size_line(f"{cell}, {law}, n = {n:,}", samples(cell=cell, law=law, n=n), K)
                        if ln:
                            w(ln)
        w("")
        w("Retention of wrong forms (the templates that cannot reproduce the law, refitted). A pair is one wrong form on one sample. "
          "Distance: RMS(f - f0)/sd(f0) at the S minimizer of the statistic named.\n")
        w("| Design | n | K asked | Pairs | Retained, %: (i) | (ii) | (iii) | Retained and farther than 0.2, %: (i) | (ii) | (iii) | "
          "Median distance of the retained: (i) | (ii) | Samples | with a retained wrong form farther than 0.2, %: (i) | (ii) | (iii) |")
        w("|" + "---|" * 16)
        for n in NK:
            for cell in P2_CELLS:
                for K in NK[n]:
                    rows_ = [row["K"][str(K)] for row in samples(cell=cell, n=n) if str(K) in row["K"] and "wrong" in row["K"][str(K)]]
                    if not rows_:
                        continue
                    c = float(chi2.ppf(C.LEVEL, rows_[0]["Kc"]))
                    pairs = [v for x in rows_ for v in x["wrong"].values() if v is not None]
                    if not pairs:
                        continue
                    kept = [lambda v: v[0] <= c, lambda v: v[1] <= c, lambda v: v[1] <= v[2]]
                    dist = [lambda v: v[3], lambda v: v[4], lambda v: v[4]]
                    sh = lambda k: f"{100 * sum(kept[k](v) for v in pairs) / len(pairs):.1f}"  # noqa: E731
                    far = lambda k: f"{100 * sum(kept[k](v) and dist[k](v) > C.TAU for v in pairs) / len(pairs):.1f}"  # noqa: E731
                    med = lambda k: (f"{statistics.median(dist[k](v) for v in pairs if kept[k](v)):.3g}" if any(kept[k](v) for v in pairs) else "–")  # noqa: E731
                    smp = lambda k: f"{100 * sum(any(v is not None and kept[k](v) and dist[k](v) > C.TAU for v in x['wrong'].values()) for x in rows_) / len(rows_):.1f}"  # noqa: E731
                    w(f"| {cell} | {n:,} | {K} | {len(pairs)} | {sh(0)} | {sh(1)} | {sh(2)} | {far(0)} | {far(1)} | {far(2)} | {med(0)} | {med(1)} | {len(rows_)} | "
                      f"{smp(0)} | {smp(1)} | {smp(2)} |")
        w("")
        n_s = {n: len(samples(n=n)) for n in NK}
        se = lambda p, m: 100 * np.sqrt(p * (1 - p) / m)  # noqa: E731
        wrong_n = {law: next((len(x["wrong"]) for r in recs if r["law"] == law for row in r["rows"] for x in row["K"].values() if "wrong" in x), None) for law in LAW_NAMES}
        w(f"Samples in the records: {', '.join(f'{n_s[n]} at n = {n:,} (design: {REPS_SIZE[n] * len(P2_CELLS) * len(LAW_NAMES)}, of which {REPS_POWER[n] * len(P2_CELLS) * len(LAW_NAMES)} with the power part)' for n in NK)}. "
          "Monte Carlo standard error of a rejection rate of 5% with the design's numbers: "
          + "; ".join(f"n = {n:,}: {se(0.05, 4 * REPS_SIZE[n]):.2f} percentage points for a design with the four laws pooled ({4 * REPS_SIZE[n]} samples), "
                      f"{se(0.05, REPS_SIZE[n]):.2f} for one law ({REPS_SIZE[n]})" for n in NK)
          + "; of a rate of 10%: " + "; ".join(f"n = {n:,}: {se(0.10, 4 * REPS_SIZE[n]):.2f}" for n in NK)
          + ". The rows above give the number of samples each rate is computed from. The pairs of the power table are not independent "
          "(the wrong forms of one sample share its data); the standard error of a share of samples with " + ", ".join(f"{4 * REPS_POWER[n]} samples (n = {n:,})" for n in NK)
          + " is at most " + " and ".join(f"{se(0.5, 4 * REPS_POWER[n]):.1f}" for n in NK) + " percentage points. Wrong forms by law (of eleven templates): "
          + "; ".join(f"{law}: {wrong_n[law] if wrong_n[law] is not None else 'no record'}" for law in LAW_NAMES) + ".\n")
        ts = [t for r in recs for t in r.get("secs_size", [])]
        tp = [t for r in recs for t in r.get("secs_power", [])]
        for n in NK:
            a = [t for r in recs if r["n"] == n for t in r.get("secs_size", [])]
            b = [t for r in recs if r["n"] == n for t in r.get("secs_power", [])]
            w(f"Seconds per sample at n = {n:,} (all its K): size only {statistics.mean(a) if a else float('nan'):.1f} ({len(a)} samples), "
              f"with the power part {statistics.mean(b) if b else float('nan'):.1f} ({len(b)}).")
        w(f"\nTotal {sum(r['secs'] for r in recs) / 3600:.2f} worker-hours for {len(ts) + len(tp)} samples. Calibrated quantiles computed by the simulated "
          f"fallback instead of Imhof's formula: {sum(r.get('quantile_fallbacks', 0) for r in recs)}.\n")
    (d / "stat.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["sets", "size", "report"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--n", type=int, default=None, choices=list(NK), help="Part 2: only this sample size")
    ap.add_argument("--trial", action="store_true")
    a = ap.parse_args()
    if a.part == "sets":
        run_sets(a.workers, a.limit, a.trial)
    elif a.part == "size":
        run_size(a.workers, a.limit, a.trial, a.n)
    else:
        report(a.trial)
