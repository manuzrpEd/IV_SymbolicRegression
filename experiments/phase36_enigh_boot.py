"""Phase 36 (ENIGH), POST HOC: what `phase36_enigh_formula.py` does not record, for the eight shares on all households.

    python experiments/phase36_enigh_boot.py --part run       # -> phase36/enigh/boot.jsonl (resumable: one line per share)
    python experiments/phase36_enigh_boot.py --part report    # -> phase36/enigh/boot.md

  intervals  the 95% intervals of the procedure (`symiv.formula_boot`: the selection among five forms repeated in each of 199
             resamples of the primary sampling units) for the share, the expenditure elasticity and dw/dlog x1, at the median
             household and averaged over the interior, as `phase36_enigh_formula.functional` defines them;
  size       how far the selected formula, and the best textbook template, are from the first step: the root mean square of
             the difference over the households and over the interior households, in budget points and in standard deviations of
             the first step, each difference centred at zero, since the two estimates need not have the same mean. With 32,007
             households the lack-of-fit test finds small differences; this says how small.

The fit is the one of the run records: same samples, seeds, fronts and library; `same` records that the formula is the same.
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
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_boot import reselection_draws  # noqa: E402
from symiv.formula_cf import fit_formula  # noqa: E402

P28, P26 = F.P28, F.P26
PATH = F.OUT / "boot.jsonl"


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
        inner = P28.points(X)[3]
        h = fit.first_step(X)

        def size(c) -> dict:
            form = parametrize(c.expr, 2)
            D = form(X, c.theta) - h
            D = D - D.mean()
            return dict(expr=str(form.expr(c.theta)), points=100 * float(np.sqrt(np.mean(D**2))), sd=float(np.sqrt(np.mean(D**2)) / h.std()),
                        points_inner=100 * float(np.sqrt(np.mean(D[inner] ** 2))), sd_inner=float(np.sqrt(np.mean(D[inner] ** 2)) / h[inner].std()))

        text = min((c for c in fit.candidates if c.theta is not None and "template" in c.sources), key=lambda c: c.bic)
        G, left = F.functional(np.median(X, axis=0), X[inner], P28.FLOOR * float(y.std()), fit.selected)
        d = reselection_draws(fit, X, y, Z, G, seed=derived_seed("phase36/enigh-boot", share), exogenous=P28.EXOGENOUS, cluster=psu)
        lo, hi = d.interval()
        out.update(same=fit.selected.expr == ref["selected"]["expr"], reported=fit.reported, est=F.num(d.estimate), lo=F.num(lo), hi=F.num(hi), left_out=left,
                   other=float(np.mean(d.picks > 0)), forms=d.forms, picks=np.bincount(d.picks[d.picks >= 0], minlength=len(d.forms)).tolist(), selected=size(fit.candidate), textbook=size(text),
                   secs=time.time() - t0)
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
        print(f"[{i}/{len(todo)}] {s} " + (r["error"].strip().splitlines()[-1] if "error" in r else f"{r['secs']:.0f}s same formula {r['same']}, another form in {100 * r['other']:.0f}% of the resamples")
              + f"  about {(time.time() - t0) / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    return 1 if bad or len(ref) < len(P28.SHARES) else 0


def report() -> None:
    ref = {r["share"]: r for r in P26.read(F.OUT / "runs.jsonl") if "error" not in r and r["sample"] == "full"}
    R = [r for r in P26.read(PATH) if "error" not in r]
    g = lambda v: "–" if v is None else f"{v:.3f}"  # noqa: E731
    L = ["# Phase 36, ENIGH 2022: bootstrap intervals and the size of the misfit (post hoc)", "", f"Written by `experiments/phase36_enigh_boot.py --part report`; {len(R)} of 8 shares, all households; "
         f"the selected formula is that of the run records in {sum(r['same'] for r in R)}. Resamples of the sampling units, the selection repeated.", ""]
    for j, where in ((0, "at the median household"), (3, "averaged over the interior")):
        L += ["", f"## {where}", "", "| share | reported | budget share [95%] | first step | elasticity [95%] | first step | dw/dlog x1 [95%] | first step | resamples with another form |", "|" + "---|" * 9]
        L += [f"| {r['share']} | {'formula' if r['reported'] else 'first step'} | " + " | ".join(f"{g(r['est'][j + i])} [{g(r['lo'][j + i])}, {g(r['hi'][j + i])}] | {g(ref[r['share']]['spline'][j + i])}" for i in range(3))
              + f" | {100 * r['other']:.0f}% |" for r in R]
    L += ["", "## Distance from the first step (root mean square, centred)", "", "| share | selected formula: budget points | sd of the first step | interior: points | sd | best textbook form: budget points | sd | interior: points | sd |", "|" + "---|" * 9]
    L += [f"| {r['share']} | " + " | ".join(f"{r[w]['points']:.2f} | {r[w]['sd']:.3f} | {r[w]['points_inner']:.2f} | {r[w]['sd_inner']:.3f}" for w in ("selected", "textbook")) + " |" for r in R]
    (F.OUT / "boot.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["run", "report"])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "run":
        sys.exit(run())
    report()
