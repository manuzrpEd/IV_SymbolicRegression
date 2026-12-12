"""Phase 25, the SELECTION step on the candidate pools of `phase25_generation.py` (trial seeds; development only,
not pre-specified, not evidence). No search: the samples are drawn again from their seed indices and the candidates
are those of `phase25/trial/generation.jsonl`.

    python experiments/phase25_selection.py --part run      # one process; resumable -> trial/selection.jsonl
    python experiments/phase25_selection.py --part report   # -> trial/selection.md

Why. Where a generator has the true form among its candidates the paper's criterion often selects another formula.
Two questions: (1) is the J statistic of the true form itself too large (the true form with its constants estimated,
against the chi-square with K - p degrees of freedom)? (2) does a criterion that does not reuse the sample for the
constants and for the comparison select better? For the pool G5b (three searches on y, six on two distilled targets,
the library, the templates) of every sample, the 30 best candidates by the paper's score and every candidate with
the true form (at most 6 more) are compared under:
  paper     J + BIC + structure term (the records)
  nostruct  J + BIC
  cvJ       the held-out J: the sample is split in 5 folds; the constants are refitted by GMM on four folds (the
            instrument functions, the pilot weight and the refit of `symiv.selection.score`, all on those rows), and the
            statistic |W A'r|^2 is computed on the fifth with the instrument functions and the pilot weight of that
            fold; the five statistics are added. No penalty.
  cvJ+s     cvJ plus the structure term.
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

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase25_common as C  # noqa: E402
import phase25_generation as G  # noqa: E402
from symiv import selection  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import hansen_j, pilot_weight  # noqa: E402
from symiv.selection import score  # noqa: E402

OUT = G.OUT / "selection.jsonl"
POOL, TOP, FOLDS = "G5b", 30, 5


def cv_j(expr: str, s, folds: np.ndarray, cache: dict, index: int) -> float:
    d, total = s.X.shape[1], 0.0
    for k in range(FOLDS):
        tr, va = folds != k, folds == k
        if k not in cache:
            ctr, cva = multi_criterion(s.Z[tr]), multi_criterion(s.Z[va])
            cache[k] = (ctr, pilot_weight(s.X[tr], s.y[tr], ctr, kind=selection.WEIGHT), cva, pilot_weight(s.X[va], s.y[va], cva, kind=selection.WEIGHT))
        ctr, Wtr, cva, Wva = cache[k]
        c = score(expr, s.X[tr], s.y[tr], ctr, n_starts=2, seed=index, weight=Wtr)
        r = s.y[va] - parametrize(str(c.fitted_expr), d)(s.X[va])
        if not np.isfinite(c.fit.J) or not np.all(np.isfinite(r)):
            return float("inf")
        total += hansen_j(cva, r, Wva)
    return float(total)


def work(r: dict) -> dict:
    out = {k: r[k] for k in ("d", "law", "n", "cell", "index")}
    try:
        t0 = time.time()
        law, meta = G.get_law(r["d"], r["law"])
        s, _ = C.draw(law, r["n"], r["index"], r["cell"])
        mem = set(G.SETS[POOL]) | {"T"}
        pool = [c for c in r["cands"] if mem & set(c["src"]) and c["fitted"] and np.isfinite(c["score"])]
        pool.sort(key=lambda c: (c["score"], c["p"], c["nodes"]))
        pick = pool[:TOP] + [c for c in pool[TOP:] if c["exact"]][:6]
        folds = np.random.default_rng([r["index"], 5]).permutation(len(s.y)) % FOLDS
        cache: dict = {}
        rows = []
        for c in pick:
            rows.append(dict(expr=c["fitted"], p=c["p"], nodes=c["nodes"], J=c["J"], score=c["score"], structure=c["structure"], exact=c["exact"], error=c["error"],
                             cvJ=cv_j(c["fitted"], s, folds, cache, r["index"])))
        p_true = law.n_constants
        out.update(K=r["K"], p_true=p_true, oracle_J=r["oracle"]["J"], oracle_error=r["oracle"]["error"], critical=float(chi2.ppf(0.95, r["K"] - p_true)),
                   coverage=any(c["exact"] for c in pool), rows=rows, secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def read(path):
    return [json.loads(x) for x in path.read_text().splitlines() if x.strip()] if path.exists() else []


def run() -> None:
    warnings.filterwarnings("ignore")
    done = {G.key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in G.latest([r for r in read(G.GEN) if "error" not in r]) if G.key(r) not in done]
    print(len(todo), "samples to do", flush=True)
    with OUT.open("a") as f:
        for r in todo:
            o = work(r)
            f.write(json.dumps(o) + "\n")
            f.flush()
            print(o["d"], o["law"], o["n"], o.get("error", "")[-200:], f"{o.get('secs', 0):.0f}s", flush=True)


RULES = {"paper": lambda c: c["score"], "nostruct": lambda c: c["score"] - c["structure"], "cvJ": lambda c: c["cvJ"], "cvJ+s": lambda c: c["cvJ"] + c["structure"]}


def report() -> None:
    rows = {G.key(r): r for r in read(OUT) if "error" not in r}.values()
    med = lambda v: statistics.median(v) if v else float("nan")  # noqa: E731
    L = ["# Phase 25: the selection step on the pooled candidates — development on trial seeds, not evidence", "",
         f"Written by `experiments/phase25_selection.py --part report` from `phase25/trial/selection.jsonl` ({len(rows)} trial samples). The rules are defined in the "
         f"docstring of the script; each is applied to the {TOP} best candidates of the pool {POOL} by the paper's score and the candidates with the true form. "
         "**Nothing here is a result.**", "",
         "## 1. The J statistic of the true form with estimated constants", "",
         "Pilot robust weight, the instruments of `symiv.criteria.multi`. Under the conditions of the theory J is approximately chi-square with K - p degrees of freedom.", "",
         "| d | n | samples | J above the 95% critical value | median J / (K - p) |", "|---|---|---|---|---|"]
    for d in (1, 2, 3):
        for n in (250, 1000, 4000):
            rs = [r for r in rows if r["d"] == d and r["n"] == n]
            if rs:
                L.append(f"| {d} | {n:,} | {len(rs)} | {sum(r['oracle_J'] > r['critical'] for r in rs)} | {med([r['oracle_J'] / (r['K'] - r['p_true']) for r in rs]):.2f} |")
    for title, flt in (("samples in which the pool has the true form", lambda r: r["coverage"]), ("samples in which it does not", lambda r: not r["coverage"])):
        L += ["", f"## 2. What each rule selects: {title}", "", "| d | samples | rule | true form selected | median error of the selected | within 0.1 | median error of the best of the compared candidates |",
              "|---|---|---|---|---|---|---|"]
        for d in (1, 2, 3):
            rs = [r for r in rows if r["d"] == d and flt(r) and r["rows"]]
            for name, rule in RULES.items():
                sel = [min(r["rows"], key=lambda c: (rule(c), c["p"], c["nodes"])) for r in rs]
                if sel:
                    L.append(f"| {d} | {len(rs)} | {name} | {sum(c['exact'] for c in sel)} | {med([c['error'] for c in sel]):.3f} | {sum(c['error'] <= 0.1 for c in sel)} | "
                             f"{med([min(c['error'] for c in r['rows']) for r in rs]):.3f} |")
    L += ["", "## 3. By sample (pool with the true form): J and held-out J of the selected formula and of the best true form", "",
          "| d | n | cell | law | selected by the paper's rule: J, cvJ, error | best true form: J, cvJ, error | rank of the true form: paper, cvJ |", "|---|---|---|---|---|---|---|"]
    for r in sorted(rows, key=lambda r: (r["d"], r["n"], r["law"], r["index"])):
        tr = [c for c in r["rows"] if c["exact"]]
        if not tr:
            continue
        sel, t = min(r["rows"], key=RULES["paper"]), min(tr, key=RULES["paper"])
        rk = lambda rule: sorted(r["rows"], key=rule).index(min(tr, key=rule)) + 1  # noqa: E731
        L.append(f"| {r['d']} | {r['n']:,} | {r['cell']} | {r['law']} | {sel['J']:.1f}, {sel['cvJ']:.1f}, {sel['error']:.3f} | {t['J']:.1f}, {t['cvJ']:.1f}, {t['error']:.3f} | "
                 f"{rk(RULES['paper'])}, {rk(RULES['cvJ'])} |")
    (G.OUT / "selection.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "report"])
    a = ap.parse_args()
    run() if a.part == "run" else report()
