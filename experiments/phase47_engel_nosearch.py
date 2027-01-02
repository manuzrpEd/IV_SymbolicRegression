"""Phase 47: the three Engel samples with the procedure as the paper defines it, without the searches.

NOT pre-specified. The three samples (BDP, E95, SHIW) and their results with the searches among the candidates are
known (Phases 41 and 42); this file is run so that the paper reports, for those samples, the procedure as defined
(library and templates, no searches) with its interval and the rivals' intervals, which the earlier record lacks:
`phase42.app_task` computed the arm without searches with `lite=True` (point estimates only, no resamples).

What is run. For each sample, the lines of the Engel branch of `phase42.app_task` (imported, not changed), with the
fronts of the searches left out (`fronts=[]`) and `estimators(..., boot=True, lite=False)`: D = G5_u2, I = B5_u2 and
the other intervals of that function, the rivals with their intervals. Everything else is as in Phase 42: the data
(`phase41.sample_arrays`), the evaluation points, the seeds (the work seed of Phase 41 and the seed of the resample
rows `phase42.seed("engel", s, "pairs")`, so the resamples are the same rows as those of the arm with searches), and
999 resamples. `--check` compares the point estimates with the arm `ns` of the committed record of Phase 42.

    python experiments/phase47_engel_nosearch.py            # the three units, one process; skips those on disk
    python experiments/phase47_engel_nosearch.py --check    # D of this file = arm ns of phase42/app.jsonl
    python experiments/phase47_engel_nosearch.py --trial BDP --reps 9     # a test of the code -> phase47/trial/

Records: `experiments/phase47/app.jsonl`, one line a sample, with the layout of the arms of `phase42/app.jsonl`.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import numpy as np  # noqa: E402

import phase42 as P  # noqa: E402

P41, P39, P26, D40 = P.P41, P.P39, P.P26, P.D40
OUT = Path(__file__).parent / "phase47"
REPS = 999


def unit(s: str, reps: int) -> dict:
    P.SET.update(reps=reps)
    out = dict(kind="app", data="engel", unit=s, arm="ns", reps=reps)
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        nothing = lambda g: dict(error=None, elast_rms=None, size_rms=None)  # noqa: E731
        d, X, y, Z, cl, _ = P41.sample_arrays(s)
        q = np.quantile(d["x"], P39.QUARTILES)[:, None]
        inn = np.exp(np.linspace(*np.quantile(np.log(d["x"]), [0.05, 0.95]), P41.N_INTERIOR))[:, None]
        exo, F = (), P41.make_functional(q, inn)
        ws = P41.seed(s, "median", False, "work")
        sd = dict(work=ws, pairs=P.seed("engel", s, "pairs"))
        base = P.first_and_library(X, y, Z, cl, ws, exo)
        out.update(n=len(y), d=X.shape[1], clusters=None if cl is None else int(len(np.unique(cl))), settings=dict(P.SET))
        with np.errstate(all="ignore"):
            fit = P.fit_formula(X, y, Z, seed=ws, fronts=[], library=base["library"], exogenous=exo, cluster=cl)
            a = P.estimators(X, y, Z, cl, fit, F, nothing, sd, True, exo, lite=False)
            keep = a["est"]["G5_u2"]
            forms = P.distinct_forms(fit.candidates, X, float(y.std()), top=5)
            if keep.get("rep"):
                by = {str(f.expr(th)): (c, f, th) for c, f, th in forms}
                parts = [by[e] for e in keep["forms"]]
                w = D40.weights([c.bic for c, _, _ in parts])
                a["shape"] = P.shape(D40.Average([(wi, f, th) for wi, (_, f, th) in zip(w, parts)]), X, X.shape[1])
            else:
                a["shape"] = P.shape(fit.first_step, X, X.shape[1])
            out["arms"] = {"ns": a | dict(fronts=[])}
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    rs = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            rs.append(json.loads(line))
        except json.JSONDecodeError:
            pass
    return rs


def p42_ns(s: str) -> dict | None:
    r = next((r for r in P26.read(P.OUT / "app.jsonl") if "error" not in r and r.get("data") == "engel" and r["unit"] == s), None)
    return None if r is None else r["arms"]["ns"]


def check() -> int:
    bad = 0
    for r in read(OUT / "app.jsonl"):
        if "error" in r:
            continue
        ref = p42_ns(r["unit"])
        if ref is None:
            print(f"{r['unit']}: no record of Phase 42")
            bad += 1
            continue
        same = {k: bool(np.allclose(np.array(ref["est"][k]["f"], float), np.array(r["arms"]["ns"]["est"][k]["f"], float), atol=1e-9, equal_nan=True))
                for k in ("G5_u2", "cf", "cf_u2")}
        forms = ref["est"]["G5_u2"].get("forms") == r["arms"]["ns"]["est"]["G5_u2"].get("forms")
        print(f"{r['unit']}: point estimates equal to arm ns of Phase 42: {same}; the same forms: {forms}")
        bad += not (all(same.values()) and forms)
    return bad


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--trial", default=None)
    ap.add_argument("--reps", type=int, default=REPS)
    a = ap.parse_args()
    if a.check:
        sys.exit(1 if check() else 0)
    od = OUT / "trial" if a.trial else OUT
    od.mkdir(parents=True, exist_ok=True)
    reps = a.reps if a.trial else REPS
    done = {(r["unit"], r["reps"]) for r in read(od / "app.jsonl") if "error" not in r}
    todo = [s for s in ([a.trial] if a.trial else list(P.ENGEL)) if (s, reps) not in done]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} units to do, {reps} resamples", flush=True)
    fail = 0
    for s in todo:
        r = unit(s, reps)
        with (od / "app.jsonl").open("a", encoding="utf-8") as f:
            f.write(json.dumps(r) + "\n")
        if "error" in r:
            fail += 1
            print(f"{s} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
        else:
            print(f"{s} n={r['n']} {r['secs']:.0f}s", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done: {len(todo) - fail} written, {fail} failed", flush=True)
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
