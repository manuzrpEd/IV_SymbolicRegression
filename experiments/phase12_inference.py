"""Phase 12: inference after selection, unconditional on the selection being right.

    python experiments/phase12_inference.py --workers 3     # resumable -> phase12/inference.jsonl
    python experiments/phase12_inference.py --report        # -> phase12/inference.md

The inference experiment of Phase 5 estimates the selected formula on fresh samples only when it has the true form.
What a user gets is unconditional: a formula is selected on sample A, right or wrong, and its constants, the
function and the elasticity are estimated with their intervals on an independent sample B. This script does that for
every one-regressor run of Phase 12, with the formula the primary method (arm c) selected on the run's sample (A).
B is a new sample of the same design, law and size (seed + 100,000), which is the split of Theorem 1(iii) with
halves of 2,000. Recorded, on B and, for comparison, on A itself: the two-step GMM estimate of the selected form,
and nominal 95% delta-method intervals for the function at the quartiles of X and for the elasticity at the
median, each compared with the value of the law (not of the formula's own pseudo-truth); Hansen's J test of the
selected form on B at 5%.

Written before any result of Phase 12 had been read.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase2_report import wilson  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase5_inference import Z95, _grad, _jacobian  # noqa: E402
from phase12 import ARMS_FILE, OUT_DIR, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402

OUT = OUT_DIR / "inference.jsonl"
REPORT = OUT_DIR / "inference.md"
QUANTILES = (0.25, 0.5, 0.75)
B_OFFSET = 100_000


def _elasticity(fun, x: float, h: float = 1e-4) -> float:
    lo, mid, hi = fun(np.array([[x * (1 - h)], [x], [x * (1 + h)]]))
    return float((hi - lo) / (2 * h * mid))


def infer(form, s, start, xq) -> dict | None:
    X, y, n = s.X, s.y, s.n
    crit = default_criterion(s)
    fit = fit_gmm(form, X, y, crit, theta0=start, n_starts=4)
    th = fit.theta
    r = y - form(X, th)
    if not np.all(np.isfinite(r)) or not np.isfinite(fit.J):
        return None
    A = crit.A
    Omega = (A * r[:, None] ** 2).T @ A
    G = A.T @ _jacobian(form, X, th) / np.sqrt(n)
    V = np.linalg.pinv(G.T @ np.linalg.pinv(Omega) @ G) / n
    out = {}
    targets = {f"f_q{int(100 * q)}": (lambda t, x=x: float(form(np.array([[x]]), t)[0]), float(s.law(np.array([[x]]))[0])) for q, x in xq.items()}
    xm = xq[0.5]
    targets["elasticity"] = (lambda t: _elasticity(lambda Xp: form(Xp, t), xm), _elasticity(s.law, xm))
    for name, (fun, truth) in targets.items():
        est = fun(th)
        g = _grad(fun, th) if len(th) else np.zeros(0)
        se = float(np.sqrt(max(g @ V @ g, 0.0))) if len(th) else 0.0
        out[name] = dict(est=est, truth=truth, se=se, cover=bool(np.isfinite(est) and abs(est - truth) <= Z95 * se))
    df = crit.K - form.n_constants
    out["J"] = dict(J=float(fit.J), df=df, reject=bool(fit.J > chi2.ppf(0.95, df)) if df > 0 else None)
    return out


def work(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    sel = r["arms"]["c"]
    form = parametrize(sel["expr"], 1)
    a = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    b = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"] + B_OFFSET, **r["params"])
    xq = {q: float(np.quantile(a.X[:, 0], q)) for q in QUANTILES}
    return dict({k: r[k] for k in ("grid", "design", "law", "n", "seed")}, recovered=sel["recovered"], rel_error=sel["rel_error"],
                verdict=r["diagnostic"]["verdict"], p=sel["p"], B=infer(form, b, form.values, xq), A=infer(form, a, form.values, xq))


def _safe(r: dict) -> dict:
    try:
        return work(r)
    except Exception:
        return dict({k: r[k] for k in ("grid", "design", "law", "n", "seed")}, error=traceback.format_exc())


def run(workers: int) -> None:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and "c" in r["arms"]]
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in rows if key(r) not in done]
    print(f"{len(todo)} runs to do ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            f.write(json.dumps(fut.result()) + "\n")
            f.flush()
            if i % 50 == 0 or i == len(todo):
                print(f"[{i}/{len(todo)}]", flush=True)
    print("inference done", flush=True)


def report() -> None:
    rows = [r for r in read(OUT) if "error" not in r and r["B"] and r["A"]]
    names = [f"f_q{int(100 * q)}" for q in QUANTILES] + ["elasticity"]
    out = ["# Phase 12: inference after selection, unconditional on the selected form\n",
           f"{len(rows)} one-regressor runs. The formula selected on sample A by the primary method is estimated on an independent sample B "
           "(and on A itself); the cells are the share of nominal 95% intervals that contain the value of the law.\n",
           "| Runs | n | Sample | " + " | ".join(names) + " | J rejects the selected form |", "|---|---|---|" + "---|" * (len(names) + 1)]
    groups = [("All", rows), ("Laws of the menu (fresh)", [r for r in rows if r["grid"] == "fresh"]),
              ("Laws off the menu (held + random)", [r for r in rows if r["grid"] != "fresh"]),
              ("Form recovered", [r for r in rows if r["recovered"]]), ("Form not recovered", [r for r in rows if not r["recovered"]]),
              ("Not recovered, within 0.1 sd of the law", [r for r in rows if not r["recovered"] and r["rel_error"] < 0.1]),
              ("Reported concordant", [r for r in rows if r["verdict"] == "identified"]),
              ("Reported discordant", [r for r in rows if r["verdict"] == "weakly identified"]),
              ("Reported rejected", [r for r in rows if r["verdict"] == "rejected"]),
              ("Weak instrument (D5)", [r for r in rows if r["design"] == "D5"]),
              ("Fresh, other designs", [r for r in rows if r["grid"] == "fresh" and r["design"] != "D5"])]
    for name, rs in groups:
        for sample in ("B", "A"):
            if rs:
                rej = [r[sample]["J"]["reject"] for r in rs if r[sample]["J"]["reject"] is not None]
                out.append(f"| {name} | {len(rs)} | {'independent (B)' if sample == 'B' else 'selection sample (A)'} | "
                           + " | ".join(wilson(sum(r[sample][t]["cover"] for r in rs), len(rs)) for t in names) + f" | {wilson(sum(rej), len(rej))} |")
    REPORT.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"wrote {REPORT}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    report() if args.report else run(args.workers)
