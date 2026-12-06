"""Phase 13: three fits of the selected form, compared on the 688 one-regressor runs of Phase 12.

The report of `symiv.identification.identification_report` takes as its reference function the two-step GMM refit of
the selected form, and compares with it the S-minimizing fit of every candidate of ANOTHER form that the S test does
not reject. Two comparisons are therefore not made by the report, and this script makes them, with no new search:

  1. the S-minimizing fit of the selected form itself against the report's reference function;
  2. the fit that the selection scored (pilot weight; the function whose error the tables report) against the
     report's reference function.

For each run the data are drawn again from the run's seed and the first lines of `identification_report` are repeated
for the selected formula of the method (arm c). Distances are those of the report: root mean square over the sample,
trimmed (the 5% largest squared differences dropped) and untrimmed, divided by the standard deviation of the reference
function floored at a tenth of that of y.

    python experiments/phase13_selfcheck.py --workers 2      # about 10 minutes; resumable
    python experiments/phase13_selfcheck.py --report         # writes experiments/phase13/selfcheck.md
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARMS_FILE, key, read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import s_statistic  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "selfcheck.jsonl"
REPORT = OUT_DIR / "selfcheck.md"
ARM = "c"
TAU = 0.2
IDS = ("grid", "design", "law", "n", "seed")


def dists(a: np.ndarray, b: np.ndarray, sd: float, keep: int) -> tuple[float, float]:
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        return float("inf"), float("inf")
    diff = np.sort((a - b) ** 2)
    return float(np.sqrt(diff[:keep].mean()) / sd), float(np.sqrt(diff.mean()) / sd)


def work(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    X, y = s.X, s.y
    crit = default_criterion(s)
    sel = r["arms"][ARM]
    # as in identification_report (defaults: bound 10, envelope factor 3, cap factor 5, sd floor 0.1)
    envelope = 3.0 * float(np.max(np.abs(y)))
    keep = int(np.ceil(0.95 * len(y)))
    floor = 1e-8 * float(np.std(y))
    cap_n = max(5.0, float(np.sqrt(2 * np.log(len(y)))))
    form = parametrize(sel["expr"], X.shape[1])
    fit = fit_gmm(form, X, y, crit, bound=10.0, seed=r["seed"])
    f_hat = form(X, fit.theta)
    finite = bool(np.all(np.isfinite(f_hat)))
    sd = max(float(f_hat.std()) if finite else 0.0, 0.1 * float(np.std(y)))
    resid = np.abs(y - f_hat if finite else y - y.mean())
    cap = max(cap_n * max(1.4826 * float(np.median(resid)), floor), float(np.quantile(resid, 0.995)))
    S, theta_s = s_statistic(form, X, y, crit, fit.theta, 10.0, seed=r["seed"], envelope=envelope, cap=cap)
    f_s = form(X, theta_s)
    f_scored = form(X)  # the constants as the selection fitted them
    out = {k: r[k] for k in IDS}
    d_trim, d_full = dists(f_s, f_hat, sd, keep)
    out.update(S_selected=float(S), S_phase12=r["diagnostic"]["S_selected"], verdict=r["diagnostic"]["verdict"],
               self_trimmed=d_trim, self_untrimmed=d_full, p=int(form.n_constants), secs=time.time() - t0)
    out["scored_trimmed"], out["scored_untrimmed"] = dists(f_scored, f_hat, sd, keep)
    return out


def _safe(r: dict) -> dict:
    try:
        return work(r)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and ARM in r["arms"] and r["diagnostic"]["arm"] == ARM]
    return list({key(r): r for r in rows}.values())


def run(workers: int, limit: int | None) -> None:
    OUT_DIR.mkdir(exist_ok=True)
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in rows_in() if key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 50 == 0 or i == len(todo) or "error" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s  about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  selfcheck done", flush=True)


def report() -> None:
    rows = list({key(r): r for r in read(OUT) if "error" not in r}.values())
    conc = [r for r in rows if r["verdict"] == "identified"]
    lines = ["# Phase 13: the selected form against its own S-minimizing fit", "",
             f"{len(rows)} runs with one regressor, method (squared-error front plus templates); {len(conc)} reported as concordant.",
             "Distance: between the S-minimizing fit of the selected form and the report's reference function (its two-step refit), "
             "in standard deviations of the latter.", ""]

    def block(name: str, sub: list[dict], k: str) -> None:
        v = np.array([r[k] for r in sub])
        lines.append(f"| {name} | {len(sub)} | {np.median(v):.4f} | {np.quantile(v, 0.95):.4f} | {v.max():.4f} | "
                     f"{int((v > 0.1).sum())} | {int((v > TAU).sum())} |")

    lines += ["| Runs | N | median | 95% quantile | max | farther than 0.1 | farther than 0.2 |", "|---|---|---|---|---|---|---|"]
    block("All, trimmed", rows, "self_trimmed")
    block("All, untrimmed", rows, "self_untrimmed")
    block("Concordant, trimmed", conc, "self_trimmed")
    block("Concordant, untrimmed", conc, "self_untrimmed")
    if rows:
        lines += ["", "Distance between the fit that the selection scored and the report's reference function:", "",
                  "| Runs | N | median | 95% quantile | max | farther than 0.1 | farther than 0.2 |", "|---|---|---|---|---|---|---|"]
        block("All, trimmed", rows, "scored_trimmed")
        block("All, untrimmed", rows, "scored_untrimmed")
        block("Concordant, trimmed", conc, "scored_trimmed")
        block("Concordant, untrimmed", conc, "scored_untrimmed")
    moved = [r for r in conc if r["self_trimmed"] > TAU]
    lines += ["", f"Concordant runs whose verdict would become discordant if the selected form's own S-minimizing fit were "
                  f"compared too (trimmed distance above {TAU}): {len(moved)}.", ""]
    diffS = [abs(r["S_selected"] - r["S_phase12"]) for r in rows]
    lines.append(f"Largest difference between the S statistic recomputed here and that stored by Phase 12: {max(diffS):.2e}.")
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    report() if a.report else run(a.workers, a.limit)
