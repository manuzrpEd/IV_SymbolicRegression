"""Phase 36 (ENIGH), POST HOC: the effect of household size as a difference between whole sizes.

    python experiments/phase36_enigh_size.py --part run       # -> phase36/enigh/size.jsonl (resumable: one line per share)
    python experiments/phase36_enigh_size.py --part report    # -> phase36/enigh/size.md

`phase36_enigh_formula.py` records dw/dlog x1 at the median household, whose size is 4. Household size is a whole number, so
the data say nothing about the slope of the first step at a size of exactly 4: the spline is free between two sizes. This
program replaces the derivative by what the data identify, the change of the budget share from a household of k members to
one of k + 1 with the same per-capita expenditure, k = 2, ..., 5, at the median expenditure of the whole sample; and the
mean of the change from 4 to 5 over the expenditures of the interior households. In budget points. The intervals are those of
the procedure (`symiv.formula_boot`, resamples of the sampling units, the selection repeated), with the seeds of
`phase36_enigh_boot.py`: the resamples are the same.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase36_enigh_formula as F  # noqa: E402  (first: it sets the thread variables before NumPy loads)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.formula_boot import reselection_draws  # noqa: E402
from symiv.formula_cf import fit_formula  # noqa: E402

P28, P26 = F.P28, F.P26
PATH = F.OUT / "size.jsonl"
SIZES = (2, 3, 4, 5)


def changes(x0_med: float, x0_inner: np.ndarray):
    """g -> (w(x0_med, k + 1) - w(x0_med, k) for k in SIZES, the mean of w(., 5) - w(., 4) over x0_inner), in budget points."""
    k = np.array(SIZES, dtype=float)
    P = np.vstack([np.column_stack([np.full(len(k), x0_med), s]) for s in (k, k + 1)] + [np.column_stack([x0_inner, np.full(len(x0_inner), s)]) for s in (4.0, 5.0)])

    def f(g):
        with np.errstate(all="ignore"):
            w = 100 * np.asarray(g(P), dtype=float)
        a, b = w[: 2 * len(k)].reshape(2, -1), w[2 * len(k):].reshape(2, -1)
        return np.append(a[1] - a[0], (b[1] - b[0]).mean())

    return f


def task(share: str, ref: dict) -> dict:
    out = dict(share=share, sample="full")
    try:
        t0 = time.time()
        u = dict(share=share, sample="full", rows=None)
        r = next(x for x in P26.read(P28.OUT_DEFAULT / "runs.jsonl") if "error" not in x and P28.key(x) == (share, "full"))
        saved = {c["name"]: c for c in P26.read(P28.cache_file(P28.OUT_DEFAULT, u)) if "error" not in c}
        X, y, Z, psu = P28.arrays(u)
        fit = fit_formula(X, y, Z, seed=r["work_seed"], fronts=[saved[g]["exprs"] for g in P26.SRC_C], library=[c["expr"] for c in r["cands"] if "lib" in c["src"]],
                          exogenous=P28.EXOGENOUS, cluster=psu)
        G = changes(float(np.median(X[:, 0])), X[P28.points(X)[3], 0])
        d = reselection_draws(fit, X, y, Z, G, seed=derived_seed("phase36/enigh-boot", share), exogenous=P28.EXOGENOUS, cluster=psu)
        lo, hi = d.interval()
        out.update(same=fit.selected.expr == ref["selected"]["expr"], reported=fit.reported, est=F.num(d.estimate), lo=F.num(lo), hi=F.num(hi), first=F.num(G(fit.first_step)),
                   other=float(np.mean(d.picks > 0)), secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run() -> int:
    ref = {r["share"]: r for r in P26.read(F.OUT / "runs.jsonl") if "error" not in r and r["sample"] == "full"}
    done = {r["share"] for r in P26.read(PATH) if "error" not in r}
    todo, t0, bad = [s for s in P28.SHARES if s in ref and s not in done], time.time(), 0
    for i, s in enumerate(todo, 1):
        r = task(s, ref[s])
        with PATH.open("a", encoding="utf-8") as f:
            f.write(json.dumps(r) + "\n")
        bad += "error" in r
        print(f"[{i}/{len(todo)}] {s} " + (r["error"].strip().splitlines()[-1] if "error" in r else f"{r['secs']:.0f}s same formula {r['same']}") + f"  about {(time.time() - t0) / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    return 1 if bad or len(ref) < len(P28.SHARES) else 0


def report() -> None:
    R = [r for r in P26.read(PATH) if "error" not in r]
    cols = [f"{k} to {k + 1}" for k in SIZES] + ["4 to 5, mean over the interior"]
    L = ["# Phase 36, ENIGH 2022: one more member in the household (post hoc)", "", f"Written by `experiments/phase36_enigh_size.py --part report`; {len(R)} of 8 shares, all households; the selected formula is that of the run "
         f"records in {sum(r['same'] for r in R)}.", "Change of the budget share, in budget points, at the same per-capita expenditure (the median unless stated): selected formula [95% interval of the procedure]; first step.", "",
         "| share | reported | " + " | ".join(f"{c} | first step" for c in cols) + " |", "|" + "---|" * (2 + 2 * len(cols))]
    g = lambda v: "–" if v is None else f"{v:.2f}"  # noqa: E731
    L += [f"| {r['share']} | {'formula' if r['reported'] else 'first step'} | " + " | ".join(f"{g(e)} [{g(a)}, {g(b)}] | {g(s)}" for e, a, b, s in zip(r["est"], r["lo"], r["hi"], r["first"])) + " |" for r in R]
    (F.OUT / "size.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["run", "report"])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "run":
        sys.exit(run())
    report()
