"""Before Phase 37, EXPLORATORY: the procedure without searches in the two designs that no earlier phase used (`skew`, `hfs` of
`symiv.dgp.multi_designs`), on the laws of PHASE 26 (groups A and C) and on pilot seeds (tag "phase37-pilot"). No law and no
sample of Phase 37 is used. It shows how the tests and the first step behave there before the expectations are written.

    python experiments/phase37_designs.py --part run --workers 1    # -> phase37/pilot/designs.jsonl (resumable)
    python experiments/phase37_designs.py --part report             # -> phase37/pilot/designs.md
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402  (imports phase26 first: thread variables before NumPy)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines.multi import as_2d, fit_sieve_additive, fit_sieve_tensor  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.multi_designs import simulate_design  # noqa: E402
from symiv.formula_cf import fit_formula  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402

P26 = M.P26
OUT = M.HERE / "phase37" / "pilot"
PATH = OUT / "designs.jsonl"
key = lambda r: (r["d"], r["law"], r["design"], r["index"])  # noqa: E731


def units(indices: int) -> list[dict]:
    return [dict(d=d, law=l["name"], group=l["group"], design=c, index=i) for i in range(indices) for c in ("skew", "hfs") for d in (1, 2, 3) for l in P26.laws(d) if l["group"] != "B"]


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = dict(u)
    try:
        t0 = time.time()
        d = u["d"]
        law, _ = P26.get_law(d, u["law"])
        s = simulate_design(law, 1000, u["index"], u["design"], tag="phase37-pilot")
        f0 = law(s.X)
        rel = lambda g: float(np.sqrt(np.mean((np.asarray(g(s.X), float) - f0) ** 2)) / f0.std())  # noqa: E731
        r = fit_formula(s.X, s.y, s.Z, seed=u["index"], n_searches=0)
        t, crit = r.tests, multi_criterion(s.Z)
        out.update(expr=r.selected.expr, error=rel(r.selected), cf=rel(r.first_step), sieve=rel((fit_sieve_tensor if d > 1 else fit_sieve_additive)(s.X, s.y, crit, seed=u["index"])),
                   reported=r.reported, p=(t.lof_p, t.J_p))
        if u["group"] == "A":
            ctrl, form = pcf.control(s.X, crit), law.parametric
            g = pcf.fit_pcf(form, s.X, s.y, ctrl, [form.values], max_nfev=400)
            o = formula_tests(form, g.theta, s.X, s.y, ctrl, crit, r.first_step.basis(np.log(as_2d(s.X))))
            out.update(oracle=rel(lambda X: form(X, g.theta)), p_O=(o.lof_p, o.J_p))
        out["secs"] = time.time() - t0
    except Exception:
        out["error_"] = traceback.format_exc()
    return out


def read() -> list[dict]:
    return [r for r in map(json.loads, open(PATH, encoding="utf-8")) if "error_" not in r] if PATH.exists() else []


def run(workers: int, indices: int) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in read()}
    todo, bad, t0 = [u for u in units(indices) if key(u) not in done], 0, time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for k, fut in enumerate(as_completed([pool.submit(task, u) for u in todo]), 1):
            r = fut.result()
            M.append(PATH, r)
            bad += "error_" in r
            if "error_" in r or k % 10 == 0 or k == len(todo):
                print(f"[{k}/{len(todo)}] {key(r)} {r.get('error_', '')[-200:]} {time.time() - t0:.0f}s", flush=True)
    return 1 if bad else 0


def report() -> None:
    R = read()
    L = ["# Before Phase 37: the two new designs on the laws of Phase 26, lists only — exploratory", "", f"{len(R)} samples, n = 1,000; `experiments/phase37_designs.py`.", "",
         "| design | group | d | samples | reported | beyond 0.2 of those | closer than the spline of those | median error: formula | spline | sieve | true form | true form rejected at 5%: lack of fit | J |", "|" + "---|" * 13]
    for c in ("skew", "hfs"):
        for g in "AC":
            for d in (0, 1, 2, 3):
                v = [r for r in R if r["design"] == c and r["group"] == g and d in (0, r["d"])]
                if not v:
                    continue
                q, m = [r for r in v if r["reported"]], lambda k: f"{np.median([r[k] for r in v]):.3f}" if k in v[0] else "–"
                o = [r["p_O"] for r in v if "p_O" in r]
                L.append(f"| {c} | {g} | {d or 'all'} | {len(v)} | {len(q)} | {sum(r['error'] > 0.2 for r in q)} | {sum(r['error'] < r['cf'] for r in q)} | {m('error')} | {m('cf')} | {m('sieve')} | {m('oracle')} | "
                         + (f"{sum(x[0] < 0.05 for x in o)} | {sum(x[1] < 0.05 for x in o)} |" if o else "– | – |"))
    (OUT / "designs.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "report"])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--indices", type=int, default=4)
    a = ap.parse_args()
    sys.exit(run(a.workers, a.indices) if a.part == "run" else report())
