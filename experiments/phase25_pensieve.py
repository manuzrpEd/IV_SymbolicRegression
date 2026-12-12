"""Phase 25, a check of the penalized sieves of `symiv.baselines.multi` on TRIAL seed indices (1,990,100 and above).
Not an evaluation, not pre-specified, not evidence. No search; one process; a few minutes.

    python experiments/phase25_pensieve.py        # -> phase25/trial/pensieve.jsonl and pensieve.md

For d = 1: the P-spline (`pen_add`) against the penalized sieve of the paper's evaluations
(`phase14.fit_penalized_sieve`, `pen_p14`) and the cross-validated sieve (`sieve_add`). For d = 2, 3: `pen_add` and
`pen_tensor` against the cross-validated additive and tensor sieves. Errors: the function (RMS / sd of the law, in
the sample) and the partial derivatives in log x (pooled, relative; interior points).
"""
from __future__ import annotations

import json
import os
import statistics
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase25_common as C  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

OUT = Path(__file__).parent / "phase25" / "trial"
INDEX0, SEEDS = C.TRIAL_INDEX0 + 100, 3
NS = (250, 1000, 4000)
LAWS = {1: ("power", "log1p", "saturation", "wave_1", "step_1", "bump_1"), 2: ("cobb_douglas", "satpower", "ces", "leontief", "xstep_1", "wave_1"),
        3: ("cobb_douglas", "satpower", "ces", "leontief", "xstep_1", "wave_1")}
EST = {1: ("sieve_add", "pen_add", "pen_p14"), 2: ("sieve_add", "sieve_tensor", "pen_add", "pen_tensor"), 3: ("sieve_add", "sieve_tensor", "pen_add", "pen_tensor")}


def main() -> None:
    warnings.filterwarnings("ignore")
    rows = []
    t0 = time.time()
    for d in (1, 2, 3):
        fits = C.baseline_fits(d)
        for name in LAWS[d]:
            law, meta = C.get_law(d, name)
            for n in NS:
                for cell in ("hom", "het"):
                    for i in range(SEEDS if cell == "hom" else 1):
                        s, fresh = C.draw(law, n, INDEX0 + i, cell)
                        crit = multi_criterion(s.Z)
                        r = dict(d=d, law=name, group=meta["group"], n=n, cell=cell, index=INDEX0 + i, est={}, info={})
                        for e in EST[d]:
                            g = fits[e](s.X, s.y, s.Z, crit, INDEX0 + i)
                            m = multi_errors(g, s.law, s.X, fresh.X, meta["kind"])
                            r["est"][e] = dict(error=m["error"], deriv=m["deriv"])
                            if hasattr(g, "info"):
                                r["info"][e] = g.info
                        rows.append(r)
        print(d, f"{time.time() - t0:.0f}s", flush=True)
    (OUT / "pensieve.jsonl").write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    med = lambda v: statistics.median(v) if v else float("nan")  # noqa: E731
    L = ["# Phase 25 trial: the penalized sieves against the cross-validated sieves — trial seeds, not evidence", "",
         f"Written by `experiments/phase25_pensieve.py`. {len(rows)} trial samples (seed indices {INDEX0}+): laws {LAWS}, n in {NS}, "
         f"{SEEDS} samples per law and n in the homoskedastic cell and one in the heteroskedastic cell. Medians over the samples of a line.", ""]
    for field, title in (("error", "error of the function"), ("deriv", "error of the derivatives")):
        for d in (1, 2, 3):
            L += [f"## {title}, d = {d}", "", "| n | group | samples | " + " | ".join(EST[d]) + " | pen_add better than " + ("pen_p14" if d == 1 else "sieve_tensor") +
                  (" | pen_tensor better than sieve_tensor |" if d > 1 else " | pen_add better than sieve_add |"), "|" + "---|" * (5 + len(EST[d]))]
            for n in NS:
                for grp in ("in", "out"):
                    rs = [r for r in rows if r["d"] == d and r["n"] == n and r["group"] == grp]
                    ref = "pen_p14" if d == 1 else "sieve_tensor"
                    w1 = sum(r["est"]["pen_add"][field] < r["est"][ref][field] for r in rs)
                    w2 = sum(r["est"]["pen_tensor" if d > 1 else "pen_add"][field] < r["est"]["sieve_tensor" if d > 1 else "sieve_add"][field] for r in rs)
                    L.append(f"| {n:,} | {grp} | {len(rs)} | " + " | ".join(f"{med([r['est'][e][field] for r in rs]):.3f}" for e in EST[d]) + f" | {w1}/{len(rs)} | {w2}/{len(rs)} |")
            L.append("")
    edge = {e: sum(r["info"].get(e, {}).get("lam_at_edge", False) for r in rows) for e in ("pen_add", "pen_tensor")}
    L += [f"Penalty weight at an end of its grid: pen_add {edge['pen_add']} of {len(rows)} fits, pen_tensor {edge['pen_tensor']} of {sum(r['d'] > 1 for r in rows)}.", ""]
    (OUT / "pensieve.md").write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
