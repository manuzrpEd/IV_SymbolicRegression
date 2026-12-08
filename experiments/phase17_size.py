"""Phase 17: the size of the test behind the report, at the true form, with and without its two guards.

    python experiments/phase17_size.py --part run --workers 2     # no search; resumable -> phase17/size.jsonl
    python experiments/phase17_size.py --part report              # -> phase17/size.md

Why. The formula confidence set of the report keeps a form when its S statistic, the minimum over the constants of
an Anderson-Rubin statistic, is below the 95% point of a chi-square with K degrees of freedom. The statistic that is
run has two guards that the theory does not have: an envelope on the values of the formula (3 max|y|) and a
winsorization of the residuals inside the weight matrix (the cap). A referee asked for the rejection probability
of the true form under the statistic as it is run, apart from candidate generation, with each guard varied alone,
under heavy tails, heteroskedasticity and weak identification. This script measures it. No formula is searched: the
form is that of the law.

What is fixed (committed with the specification of `phase17.py`, before this script was run on the seeds below):

- The laws: log, power, kink, saturation, with their own forms and constants.
- The designs, at n = 2,000: D1; D1 with het = 0.5; D2; D5 (weak instrument); D7 (uniform instrument, t(5) shocks);
  D9. At n = 8,000: D1 and D7. Instruments and K as in the evaluations (`phase4.default_criterion`).
- 500 samples for each law and design, seeds 700000 + rep.
- For each sample: the constants are fitted by GMM as in the report (`fit_gmm`, bound 10); the cap is computed from
  the residuals of that fit as in `identification_report`. Four variants of the statistic: both guards (as run),
  the cap alone, the envelope alone, neither. For each variant, two statistics: the Anderson-Rubin statistic at the
  true constants, and the S statistic (its minimum over the constants from the GMM fit and two perturbed starts,
  as in the report).
- Outcome: the share of samples in which each statistic exceeds the 95% point of chi-square(K). For the
  Anderson-Rubin statistic at the true constants the nominal value is 5%; the S statistic is smaller by
  construction, so its rejection rate is at most that of the first and is the rate at which the true form is left
  out of the confidence set.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from phase4 import default_criterion  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.expressions import ParametricForm  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import ar_statistic, s_statistic  # noqa: E402

OUT = Path(__file__).parent / "phase17" / "size.jsonl"
REPORT = Path(__file__).parent / "phase17" / "size.md"
LAW_NAMES = ("log", "power", "kink", "saturation")
CELLS = {"D1": ("D1", {}, 2000), "het": ("D1", {"het": 0.5}, 2000), "D2": ("D2", {}, 2000), "D5": ("D5", {}, 2000),
         "D7": ("D7", {}, 2000), "D9": ("D9", {}, 2000), "D1, n = 8,000": ("D1", {}, 8000), "D7, n = 8,000": ("D7", {}, 8000)}
REPS, SEED0, BLOCK = 500, 700000, 25
BOUND, LEVEL, ENVELOPE, CAP = 10.0, 0.95, 3.0, 5.0
VARIANTS = ("both", "cap", "envelope", "none")


def true_form(name: str) -> ParametricForm:
    law = LAWS[name]
    variables = tuple(sorted(law.form.free_symbols - set(law.params), key=str))
    return ParametricForm(form=law.form, params=tuple(law.params), values=np.array(law.values, dtype=float), variables=variables)


def block(cell: str, law: str, b: int) -> dict:
    warnings.filterwarnings("ignore")
    try:
        design, params, n = CELLS[cell]
        form = true_form(law)
        rows = []
        for rep in range(b * BLOCK, (b + 1) * BLOCK):
            seed = SEED0 + rep
            s = simulate(design, law, n=n, seed=seed, **params)
            X, y = s.X, s.y
            crit = default_criterion(s)
            fit = fit_gmm(form, X, y, crit, bound=BOUND, seed=seed)
            a = np.abs(y - form(X, fit.theta))
            cap_n = max(CAP, float(np.sqrt(2 * np.log(n))))
            cap = max(cap_n * max(1.4826 * float(np.median(a)), 1e-8 * float(np.std(y))), float(np.quantile(a, 0.995)))
            env = ENVELOPE * float(np.max(np.abs(y)))
            kw = {"both": dict(envelope=env, cap=cap), "cap": dict(cap=cap), "envelope": dict(envelope=env), "none": {}}
            row = dict(K=int(crit.K))
            for v in VARIANTS:
                row[v] = [float(ar_statistic(form, X, y, crit, form.values, **kw[v])),
                          float(s_statistic(form, X, y, crit, fit.theta, BOUND, seed=seed, **kw[v])[0])]
            rows.append(row)
        return dict(cell=cell, law=law, block=b, rows=rows)
    except Exception:
        return dict(cell=cell, law=law, block=b, exception=traceback.format_exc())


def run(workers: int) -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    done = {(r["cell"], r["law"], r["block"]) for r in (json.loads(l) for l in OUT.open())} if OUT.exists() else set()
    todo = [(c, l, b) for b in range(REPS // BLOCK) for c in CELLS for l in LAW_NAMES if (c, l, b) not in done]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} blocks of {BLOCK} samples to do ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    t0 = time.time()
    with OUT.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(block, *t) for t in todo]), 1):
            out = fut.result()
            if "exception" in out:
                print("ERROR", out["cell"], out["law"], out["exception"].strip().splitlines()[-1], flush=True)
                continue
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if i % 20 == 0:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:.0f}s, about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


def report() -> None:
    recs = [json.loads(l) for l in OUT.open()]
    L = ["# Phase 17: rejection of the true form by the statistic of the report\n",
         "Share of samples, in percent, in which the statistic exceeds the 95% point of chi-square(K), for the form of the law. "
         "AR: the Anderson-Rubin statistic at the true constants (nominal 5%). S: its minimum over the constants, which is what the report "
         "compares with the same critical value (the rate at which the true form is left out of the confidence set). "
         "Variants: both guards (the statistic as run), the cap alone, the envelope alone, neither. "
         "Written by `experiments/phase17_size.py --part report`; the design is in the docstring of that file.\n"]

    def line(name, rows):
        n = len(rows)
        if not n:
            return None
        c = {k: float(chi2.ppf(LEVEL, k)) for k in {r["K"] for r in rows}}
        cells = []
        for j in (0, 1):
            for v in VARIANTS:
                cells.append(f"{100 * sum(r[v][j] > c[r['K']] for r in rows) / n:.1f}")
        return f"| {name} | {n} | {sorted({r['K'] for r in rows})[0]} | " + " | ".join(cells) + " |"

    head = "| Samples | N | K | AR: both | cap | envelope | neither | S: both | cap | envelope | neither |"
    L += ["## By design, the four laws pooled\n", head, "|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in CELLS:
        ln = line(c, [r for rec in recs if rec["cell"] == c for r in rec["rows"]])
        if ln:
            L.append(ln)
    L += ["", "## By design and law\n", head, "|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in CELLS:
        for l in LAW_NAMES:
            ln = line(f"{c}, {l}", [r for rec in recs if rec["cell"] == c and rec["law"] == l for r in rec["rows"]])
            if ln:
                L.append(ln)
    n_all = sum(len(rec["rows"]) for rec in recs)
    L.append(f"\n{n_all} samples of {REPS * len(CELLS) * len(LAW_NAMES)} in the design. With 2,000 samples a rate of 5% has a standard error of 0.5 "
             "percentage points, and with 500 of 1.0.\n")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["run", "report"], required=True)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    run(a.workers) if a.part == "run" else report()
