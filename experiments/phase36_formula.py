"""Phase 36 (formula), EXPLORATORY: the procedure `symiv.formula_cf.fit_formula` on USED samples (Phases 26, 27 and 34), with the search
fronts of the candidate records. Nothing here is evidence: it checks the released function against the records of the
exploration (`phase36_pcf.py`, whose library forms it takes from the record; it gave every candidate two starts) and looks at its tests and intervals before a test on
new samples is specified.

    python experiments/phase36_formula.py --part run --workers 2 --indices 4    # -> phase36/formula/formula.jsonl (resumable)
    python experiments/phase36_formula.py --part report                         # -> phase36/formula/exploratory.md

Intervals: the elasticities of `phase36_inference.py` (`make_points`, `functionals`): per regressor at the median point and
averaged over the interior points; nominal 95%, the target is the law's.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402  (imports phase26 first: thread variables before NumPy)

import argparse  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import json  # noqa: E402
import numpy as np  # noqa: E402

import phase36_inference as I  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.formula_cf import fit_formula  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

OUT = M.HERE / "phase36" / "formula"
RECORDS = OUT / "formula.jsonl"
IDS = ("phase", "d", "law", "group", "n", "cell", "index", "pi")


def units(indices: int) -> list[dict]:
    """Phase 26 (n >= 500, both cells), Phase 27 (pi 0.25, 0.4, 0.6) and the cells het25 and het50 of Phase 34, the first
    `indices` seed indices of each phase; the seed index is the outer loop."""
    ref = M.read_done(M.RECORDS)
    us, seen = [], defaultdict(set)
    for path in (M.SOURCES[29], M.SOURCES[34]):
        with M.open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r or M.key(r) not in ref:
                    continue
                if (r["phase"] == 26 and r["n"] < 500) or (r["phase"] == 27 and r["pi"] < 0.2) or (r["phase"] == 34 and r["cell"] == "hom"):
                    continue
                seen[r["phase"]].add(r["index"])
                g = ref[M.key(r)]
                b = g["sel"]["bic"]
                us.append({k: r.get(k) for k in IDS} | dict(
                    work_seed=r["work_seed"], fronts=[[c["expr"] for c in r["cands"] if s in c["src"]] for s in M.P26.SRC_C],
                    library=[c["expr"] for c in r["cands"] if "lib" in c["src"]],
                    exact=[c["expr"] for c in r["cands"] if c.get("exact")], rec=dict(error=b["error"], expr=b["expr"], cf=g["cf"]["error"], n_cands=g["n_cands"])))
    keep = {ph: sorted(v)[:indices] for ph, v in seen.items()}
    us = [u for u in us if u["index"] in keep[u["phase"]]]
    us.sort(key=lambda u: keep[u["phase"]].index(u["index"]))
    return us


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in IDS}
    try:
        t0 = time.time()
        law, meta = M.P26.get_law(u["d"], u["law"])
        tag, cell, par = M.draw_spec(u)
        s, fresh = (simulate_multi(law, u["n"], u["index"], cell, purpose=p, tag=tag, **par) for p in ("sample", "fresh"))
        r = fit_formula(s.X, s.y, s.Z, seed=u["work_seed"], fronts=u["fronts"], library=u["library"])
        t = r.tests
        fn = law.parametric
        e_sel = M.P26.clean(multi_errors(r.selected, fn, s.X, fresh.X, meta["kind"]))
        e_cf = M.P26.clean(multi_errors(r.first_step, fn, s.X, fresh.X, meta["kind"]))
        pts = I.make_points(law, meta["kind"], s.X)
        truth, _ = I.functionals(law, pts)
        est, lo, hi = r.interval(lambda g: I.functionals(g, pts)[0])
        bad = bool(I.nonpositive(r.selected, pts)) or not np.all(np.isfinite(np.r_[est, lo, hi]))
        num = lambda v: [float(x) for x in v]  # noqa: E731
        out.update(expr=r.selected.expr, found=r.candidate.expr, sources=list(r.candidate.sources), exact=r.candidate.expr in u["exact"], p=r.candidate.n_constants,
                   lof=t.lof, lof_df=t.lof_df, lof_p=t.lof_p, J=t.J, J_df=t.J_df, J_p=t.J_p, reported=r.reported, n_cands=len(r.candidates),
                   sel={k: e_sel.get(k) for k in M.METRICS}, cf={k: e_cf.get(k) for k in M.METRICS}, rec=u["rec"], bad=bad, med_defined=bool(pts["med_defined"]),
                   truth=num(truth), est=num(est), lo=num(lo), hi=num(hi), secs=dict(r.secs, total=time.time() - t0))
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run(workers: int, indices: int, limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    done = M.read_done(RECORDS)
    todo = [u for u in units(indices) if M.key(u) not in done][:limit]
    total, t0, k, bad, pending = len(todo), time.time(), 0, 0, {}
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(done)} done, {total} to do, {workers} workers", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        while todo or pending:
            while todo and len(pending) < 2 * workers:
                u = todo.pop(0)
                pending[pool.submit(task, u)] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                pending.pop(fut)
                r = fut.result()
                M.append(RECORDS, r)
                k += 1
                bad += "error" in r
                if "error" in r or k % 20 == 0 or k == total:
                    el = time.time() - t0
                    print(f"[{k}/{total}] {M.key(r)} {r['error'].strip().splitlines()[-1] if 'error' in r else ''} {el:.0f}s elapsed, about {el / k * (total - k) / 60:.0f} min left", flush=True)
    return 1 if bad else 0


def report() -> None:
    R = list(M.read_done(RECORDS).values())
    L = ["# Phase 36 (formula): the one-call procedure on USED samples — exploratory, not evidence", "",
         f"Written by `experiments/phase36_formula.py --part report`; {len(R)} samples.", ""]
    same = [abs(r["sel"]["error"] - r["rec"]["error"]) <= 0.01 for r in R]
    L += [f"- Function error of the selected formula within 0.01 of that of the two-start exploration: {sum(same)} of {len(R)}; of the first step within 1e-6: "
          f"{sum(abs(r['cf']['error'] - r['rec']['cf']) <= 1e-6 for r in R)}; the same number of candidates: {sum(r['n_cands'] == r['rec']['n_cands'] for r in R)}.", ""]
    cell = lambda r: {26: r["cell"], 27: "weak", 34: r["cell"]}[r["phase"]]  # noqa: E731
    err = lambda r, k="error": (r["sel"] if r["reported"] else r["cf"]).get(k)  # noqa: E731
    med = lambda v: f"{np.median([x for x in v if x is not None]):.3f}" if any(x is not None for x in v) else "–"  # noqa: E731
    L += ["| cell | group | samples | true form selected | reported | of which within 0.2 | median function error: reported estimate | selected formula | spline | elasticity error: reported estimate | formula | spline |", "|" + "---|" * 12]
    keys = sorted({(cell(r), r["group"]) for r in R})
    for c, g in keys:
        v = [r for r in R if (cell(r), r["group"]) == (c, g)]
        rep = [r for r in v if r["reported"]]
        L.append(f"| {c} | {g} | {len(v)} | {sum(r['exact'] for r in v)} | {len(rep)} | {sum(r['sel']['error'] <= 0.2 for r in rep)} | {med([err(r) for r in v])} | "
                 f"{med([r['sel']['error'] for r in v])} | {med([r['cf']['error'] for r in v])} | {med([err(r, 'elast_rms') for r in v])} | {med([r['sel']['elast_rms'] for r in v])} | {med([r['cf']['elast_rms'] for r in v])} |")
    L += ["", "## Coverage of the nominal 95% intervals for elasticities", "",
          "Counts of intervals (one per regressor). Samples with an undefined functional are left out and counted.", "",
          "| cell | group | samples | left out | median point: all | reported | reported, true form | reported, another form | average over the interior points: all | reported | reported, true form |", "|" + "---|" * 11]

    def cov(v, part):
        hit = tot = 0
        for r in v:
            d = r["d"]
            sl = slice(0, d) if part == "med" else slice(d, 2 * d)
            for t, a, b in zip(r["truth"][sl], r["lo"][sl], r["hi"][sl]):
                hit += a <= t <= b
                tot += 1
        return f"{hit} of {tot} ({100 * hit / tot:.0f}%)" if tot else "–"

    for c, g in keys + [(c, "AB") for c in sorted({k[0] for k in keys})]:
        v0 = [r for r in R if cell(r) == c and r["group"] in g]
        v = [r for r in v0 if not r["bad"] and r["med_defined"]]
        rep = [r for r in v if r["reported"]]
        L.append(f"| {c} | {g} | {len(v0)} | {len(v0) - len(v)} | {cov(v, 'med')} | {cov(rep, 'med')} | {cov([r for r in rep if r['exact']], 'med')} | {cov([r for r in rep if not r['exact']], 'med')} | "
                 f"{cov(v, 'avg')} | {cov(rep, 'avg')} | {cov([r for r in rep if r['exact']], 'avg')} |")
    L += ["", "## Levels of the two tests", "", "Formulas reported (and within 0.2) by group in the homoskedastic cells of Phase 26, and of the samples with another cell, for each pair of levels.", "",
          "| level of the lack-of-fit test | of J | hom A | hom B | hom C | weak A | weak B | weak C | het25+het50+het A | B | C |", "|" + "---|" * 11]
    for a in (0.10, 0.05, 0.01, 0.001):
        for b in (0.10, 0.05, 0.01, 0.0):
            row = []
            for cs in (("hom",), ("weak",), ("het", "het25", "het50")):
                for g in "ABC":
                    v = [r for r in R if cell(r) in cs and r["group"] == g and r["lof_p"] >= a and r["J_p"] >= b]
                    row.append(f"{len(v)} ({sum(r['sel']['error'] <= 0.2 for r in v)})")
            L.append(f"| {a:g} | {b:g} | " + " | ".join(row) + " |")
    (OUT / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "report"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--indices", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    sys.exit(run(min(a.workers, 2), a.indices, a.limit) if a.part == "run" else report())
