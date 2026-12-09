"""Phase 18, trial comparison of nonparametric IV baselines. NOT PRE-SPECIFIED: a trial on trial seeds, made to choose
which baselines enter the next evaluation and to measure what they cost. Nothing here is a result of the paper.

    python experiments/phase18_baselines_trial.py --part count                # prints the design; writes nothing
    python experiments/phase18_baselines_trial.py --part run --workers 2      # resumable -> phase18/trial/baselines.jsonl
    python experiments/phase18_baselines_trial.py --part report               # -> phase18/trial/baselines.md

Why. In Phase 17 kernel IV as coded (`symiv.baselines.npiv.fit_kiv`) was within 0.2 sd of the law in 61 of 960
runs, and three referee reports of the fourth round ask whether that is its tuning, and for a machine-learning IV
estimator in the main comparisons. `symiv.baselines.mliv` holds a tuned kernel IV, an RKHS minimax estimator and
DeepIV under one signature. This script compares them with the baselines of Phase 17 on trial data.

What is fixed here.
- Data: `symiv.dgp.simulate` on seeds of 910 and above only (the defaults of `mliv` were chosen on seeds 900-905 in
  the cells `strong` and `het`; this script uses other seeds, so that its table is not the tuning sample). The seeds
  500-504 of Phase 17 are not used, and no seed of any other evaluation.
- Cells, as in Phase 17: strong (D1, n = 2,000), het (D1 with het = 0.5, n = 2,000), strong8 (D1, n = 8,000).
- Laws: the four textbook laws (log, power, kink, saturation) and four laws of Phase 17 outside the formula class
  (p17_wave_100a, p17_level_5, p17_step_6, p17_bump_2). The first two of these four were among the laws looked at
  when the defaults of `mliv` were chosen; the last two were not. The laws of Phase 17 are public; its seeds are not
  touched.
- Estimators, each with its defaults: the cross-validated sieve (`fit_sieve_iv`), the penalized sieve
  (`phase14.fit_penalized_sieve`), the control-function spline (`phase17.fit_cf_spline`, which assumes the
  control-function condition), kernel IV as coded (`fit_kiv`), the tuned kernel IV (`mliv.fit_kiv_tuned`), the RKHS
  minimax estimator (`mliv.fit_rkhs_minimax`), DeepIV (`mliv.fit_deepiv_timed`, one thread).
- Runs: the table SEEDS below gives the number of seeds per cell and estimator, and SUBSET the laws of the costly
  fits. They were set from measured times (one fit on one thread: kernel IV as coded 10 s at n = 2,000 and 266 s
  at n = 8,000; DeepIV 20 s and 23 s; the two new kernel estimators about 1 s) with a run of about ten minutes
  with two workers in view: 323 fits. The run of 2026-12-09 took 15 minutes on a machine busy with other work, and
  its seconds per fit are larger than the figures above. The report gives the number of fits behind every figure;
  kernel IV as coded has one fit at n = 8,000.
- Outcome: the error of Phase 17, the root mean squared distance between the fitted function and the law over the
  sample points divided by the standard deviation of the law there; the same on a fresh sample (seed + 100000);
  the seconds of the fit alone. One record per (cell, law, seed, estimator); an exception is recorded, not raised.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase18" / "trial"
RECORDS, SUMMARY = OUT_DIR / "baselines.jsonl", OUT_DIR / "baselines.md"
SEED0 = 910
FRESH_OFFSET = 100000
CELLS = {"strong": ("D1", {}, 2000), "het": ("D1", {"het": 0.5}, 2000), "strong8": ("D1", {}, 8000)}
IN_LAWS = ("log", "power", "kink", "saturation")
OUT_LAWS = ("p17_wave_100a", "p17_level_5", "p17_step_6", "p17_bump_2")
LAWS = IN_LAWS + OUT_LAWS
ESTIMATORS = {"sieve": "sieve, cross-validated", "pen": "sieve, penalized", "cf": "control-function spline (assumes the condition)",
              "kiv": "kernel IV as coded", "kiv_tuned": "kernel IV, tuned", "mmr": "RKHS minimax (MMR-IV)", "deepiv": "DeepIV"}
# seeds per cell and estimator (from SEED0 upwards), set from measured times; see the docstring
SEEDS = {"strong": dict(sieve=3, pen=3, cf=3, kiv=2, kiv_tuned=3, mmr=3, deepiv=1),
         "het": dict(sieve=3, pen=3, cf=3, kiv=2, kiv_tuned=3, mmr=3, deepiv=1),
         "strong8": dict(sieve=1, pen=1, cf=1, kiv=1, kiv_tuned=1, mmr=1, deepiv=1)}
# laws for which the costly fits are made in a cell (None: all eight)
SUBSET = {("strong8", "kiv"): ("p17_wave_100a",), ("strong8", "deepiv"): ("log", "p17_wave_100a"),
          ("strong", "deepiv"): ("log", "kink", "p17_wave_100a", "p17_step_6"), ("het", "deepiv"): ("log", "kink", "p17_wave_100a", "p17_step_6")}


def key(r: dict) -> tuple:
    return (r["cell"], r["law"], r["seed"], r["estimator"])


def units():
    """The cheap estimators first, so that an interrupted run has every cell for them."""
    for est in ESTIMATORS:
        for cell in CELLS:
            for law in SUBSET.get((cell, est)) or LAWS:
                for i in range(SEEDS[cell][est]):
                    yield dict(cell=cell, law=law, seed=SEED0 + i, estimator=est)


def fit(est: str, s, seed: int):
    import phase14
    import phase17
    from phase4 import default_criterion

    from symiv.baselines import fit_sieve_iv
    from symiv.baselines.mliv import fit_deepiv_timed, fit_kiv_tuned, fit_rkhs_minimax
    from symiv.baselines.npiv import fit_kiv

    X, y, Z = s.X, s.y, s.Z
    t0 = time.time()
    crit = default_criterion(s) if est in ("sieve", "pen", "cf") else None
    crit_secs = time.time() - t0  # the instrument basis is part of what these three cost
    t0 = time.time()
    if est == "sieve":
        f = fit_sieve_iv(X, y, crit)
    elif est == "pen":
        f = phase14.fit_penalized_sieve(X, y, crit)[0]
    elif est == "cf":
        f = phase17.fit_cf_spline(X, y, crit)
    elif est == "kiv":
        f = fit_kiv(X, y, Z, seed=seed)
    elif est == "kiv_tuned":
        f = fit_kiv_tuned(X, y, Z, seed=seed)
    elif est == "mmr":
        f = fit_rkhs_minimax(X, y, Z, seed=seed)
    elif est == "deepiv":
        f = fit_deepiv_timed(X, y, Z, seed=seed)
    else:
        raise ValueError(est)
    return f, time.time() - t0 + crit_secs


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    try:
        import phase17  # noqa: F401  (registers the laws of Phase 17 by name)

        from symiv.dgp import simulate

        design, params, n = CELLS[u["cell"]]
        t0 = time.time()
        s = simulate(design, u["law"], n=n, seed=u["seed"], **params)
        fresh = simulate(design, u["law"], n=n, seed=u["seed"] + FRESH_OFFSET, **params)
        f, secs = fit(u["estimator"], s, u["seed"])

        def err(Xe):
            v, ref = f(Xe), s.law(Xe)
            return float(np.sqrt(np.mean((v - ref) ** 2)) / ref.std()) if np.all(np.isfinite(v)) else float("inf")

        out = dict(u, n=n, error=err(s.X), error_fresh=err(fresh.X), fit_secs=secs)
        info = getattr(f, "info", None)
        if u["estimator"] == "kiv":
            info = dict(lam=f.lam, xi=f.xi, lam_at_edge=f.lam in (1e-8, 1.0), xi_at_edge=f.xi in (1e-8, 1.0))
        if info:
            out["info"] = json.loads(json.dumps(info, default=float))
        out["secs"] = time.time() - t0
        return out
    except Exception:
        return dict(u, exception=traceback.format_exc())


def read() -> list[dict]:
    return [json.loads(line) for line in RECORDS.read_text().splitlines() if line.strip()] if RECORDS.exists() else []


def run(workers: int, limit: int | None) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in read() if "exception" not in r}
    todo = [u for u in units() if key(u) not in done][:limit]
    print(f"{len(done)} done, {len(todo)} to do", flush=True)
    with RECORDS.open("a") as out, ProcessPoolExecutor(workers) as pool:
        for k, fut in enumerate(as_completed([pool.submit(task, u) for u in todo]), 1):
            r = fut.result()
            out.write(json.dumps(r) + "\n")
            out.flush()
            tag = "EXCEPTION" if "exception" in r else f"error {r['error']:.3f}  fit {r['fit_secs']:.1f}s"
            print(f"{time.strftime('%H:%M:%S')}  {k}/{len(todo)}  {r['cell']} {r['law']} {r['seed']} {r['estimator']}: {tag}", flush=True)


def med(x) -> str:
    x = [v for v in x]
    return f"{statistics.median(x):.3f}" if x else "-"


def report() -> None:
    recs = {}
    for r in read():  # the last record of a unit counts (a rerun after an exception)
        recs[key(r)] = r
    bad = [r for r in recs.values() if "exception" in r]
    ok = [r for r in recs.values() if "exception" not in r]
    L = ["# Phase 18, trial: nonparametric IV baselines (NOT PRE-SPECIFIED; trial seeds 910 and above)", "",
         "Computed from `baselines.jsonl` only. Error: root mean squared distance to the law over the sample points, in",
         "standard deviations of the law. A trial to choose baselines and measure their cost; not a result of the paper.",
         f"Records: {len(ok)} fits, {len(bad)} exceptions.", ""]
    for cell, (design, params, n) in CELLS.items():
        L += [f"## Cell {cell} ({design}{' ' + json.dumps(params) if params else ''}, n = {n:,})", "",
              "| estimator | fits | laws | median error | 90th pct | within 0.2 | median, textbook laws | median, laws outside | median error, fresh sample | median seconds per fit |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        for est, label in ESTIMATORS.items():
            rr = [r for r in ok if r["cell"] == cell and r["estimator"] == est]
            if not rr:
                continue
            e = [r["error"] for r in rr]
            L.append(f"| {label} | {len(rr)} | {len({r['law'] for r in rr})} | {med(e)} | {np.quantile(e, 0.9):.3f} | {sum(v <= 0.2 for v in e)}/{len(e)} | "
                     f"{med(r['error'] for r in rr if r['law'] in IN_LAWS)} | {med(r['error'] for r in rr if r['law'] in OUT_LAWS)} | "
                     f"{med(r['error_fresh'] for r in rr)} | {statistics.median(r['fit_secs'] for r in rr):.2f} |")
        L += ["", "The rows do not all rest on the same samples: the columns `fits` and `laws` say what each rests on.", "",
              "Median error by law:", "", "| law | " + " | ".join(ESTIMATORS) + " |", "|---|" + "---|" * len(ESTIMATORS)]
        for law in LAWS:
            cells_ = []
            for est in ESTIMATORS:
                e = [r["error"] for r in ok if r["cell"] == cell and r["estimator"] == est and r["law"] == law]
                cells_.append(f"{med(e)} ({len(e)})" if e else "-")
            L.append(f"| {law} | " + " | ".join(cells_) + " |")
        L.append("")
    L += ["## Tuning at the edge of its grid", "",
          "| estimator | cell | penalties chosen | at an end of the grid |", "|---|---|---|---|"]
    for est in ("kiv", "kiv_tuned", "mmr"):
        for cell in CELLS:
            rr = [r for r in ok if r["cell"] == cell and r["estimator"] == est and "info" in r]
            if not rr:
                continue
            parts = [h for r in rr for h in r["info"].get("halves", [r["info"]])]
            n_pen = sum(("lam" in h) + ("xi" in h) for h in parts)
            n_edge = sum(bool(h.get("lam_at_edge")) + bool(h.get("xi_at_edge")) for h in parts)
            L.append(f"| {ESTIMATORS[est]} | {cell} | {n_pen} | {n_edge} |")
    L += ["", "## Seconds per fit (median; one fit at a time per process, on a machine that was busy with other work)", "",
          "| estimator | n = 2,000 | fits | n = 8,000 | fits |", "|---|---|---|---|---|"]
    for est, label in ESTIMATORS.items():
        row = []
        for n in (2000, 8000):
            t = [r["fit_secs"] for r in ok if r["n"] == n and r["estimator"] == est]
            row += [f"{statistics.median(t):.2f}" if t else "-", str(len(t))]
        L.append(f"| {label} | " + " | ".join(row) + " |")
    if bad:
        L += ["", "## Exceptions", ""] + [f"- {r['cell']} {r['law']} {r['seed']} {r['estimator']}: {r['exception'].strip().splitlines()[-1]}" for r in bad]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("count", "run", "report"), required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    if a.part == "count":
        us = list(units())
        for cell in CELLS:
            print(cell, {est: sum(u["cell"] == cell and u["estimator"] == est for u in us) for est in ESTIMATORS})
        print(len(us), "fits")
    elif a.part == "run":
        run(a.workers, a.limit)
    else:
        report()
