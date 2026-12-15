"""Phase 29: every candidate of the procedure P in the finished runs of Phases 26 and 27, with its errors against the
true law — records for a study of the selection rule. Not part of either pre-registered evaluation: it draws no new
sample, runs no search and changes no record of those phases; it reads their records and recomputes.

    python experiments/phase29_candidates.py --part records --workers 3   # -> phase29/candidates.jsonl (resumable)
    python experiments/phase29_candidates.py --part verify --limit 12     # fit_p from the saved fronts against the run records -> phase29/verify.jsonl
    python experiments/phase29_candidates.py --part S --workers 3         # optional and slow: the S statistic of every candidate -> phase29/reports.jsonl
    add --limit N to any part (--spread: N samples spread over the design, not the first N); --phase 26 or 27 restricts it to one phase

What the run records already hold. `runs.jsonl` of both phases keeps, for every sample, every candidate that was
refitted (`cands`: the formula as proposed, its sources, nodes, constants, J, the criterion value, the formula at its
refitted constants, and for laws of the class whether it has the true form), not only the selected one. So the
candidates of P are not refitted here: they are read from the run record, restricted to P's sources (at n = 1,000 in
Phase 26 the record also holds the candidates that only the arm O proposed; they are left out, and the sources y1-y3
of a candidate that P shares with O are dropped). What the records do not hold, and this script computes on the
regenerated sample, is each candidate's error against the true law, and its distance from the first step.

`--part records`, one JSON line per sample:
  phase, d, law, group, n, cell, index, original, pi (Phase 27), kind, work_seed, K, first_stage_F, verdict of P
  (verdict, positive, amended, check_dev, S_selected, critical, max_distance, n_in_set), the recorded selection
  (sets.P: found, expr, p, nodes, J, score, exact, coverage, true_rank), the oracle (expr, p, nodes, J, score, errors),
  the errors of the control-function first step `cf` and of the sieve (`sieve`: the tensor sieve for d >= 2, the
  additive one for d = 1; fitted as the analysis fits them, with the work seed), sd_cf, sd_sieve, sd_f0, and
  cands: for every candidate of P, in the order of the run record,
      expr (as proposed), fitted (at its refitted constants), src (c1, c2, c3: the searches; lib; T: templates),
      p, nodes, J, score (as the run computed them), exact (None for group C), selected (by the original rule,
      recomputed here from the recorded scores: smallest (score, p, nodes) among the finite ones),
      error, fresh, deriv, elast_rms, elast_med (`symiv.metrics_multi.multi_errors` on `phase25_common.formula_function`
      of the fitted formula, as `analyse_task` of phase26.py computes the errors of a selected formula),
      dist_cf, dist_sieve: RMS over the sample of (candidate - first-step fit) / sd of the first-step fit, and the
      same with the sieve (inf when the candidate is not finite at some sample point).
  checks (`reproduced` is their conjunction):
      seed_ok       the regenerated sample has the seed text of the run record;
      selected_ok   the candidate selected here is sets.P of the run record (found, expr, and J within 1e-6 relative);
      P_error_ok    its function error computed here equals est.P.error of analysis.jsonl (1e-9 relative);
      cf_error_ok   the error of the first step fitted here equals est.cf.error of analysis.jsonl (1e-9 relative),
                    so the sample, the law and the first step are those of the original run and analysis.
`--part verify`: on a spread of samples (both phases, d, n), `symiv.fit_p` is run from the saved search fronts and
  the work seed, without report, and every candidate (formula, constants, nodes, J, score, fitted formula) and the
  selection are compared with the run record. This is the independent recomputation; `--part records` relies on it.
`--part S` (optional; about as long as the reports of the original runs, 50 worker-hours in all): reruns
  `identification_report` on the recorded selection and P's candidates and writes, for every candidate the report
  tests, S, whether it is rejected, its distance from the selected formula and the form at its S minimizer.

No PySR and no Julia: importing this file, phase26.py or phase27.py does not load them (only a search does).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase26 as P26  # noqa: E402  (first: it imports phase25_common, which sets the thread variables before NumPy loads)

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase25_common as C  # noqa: E402
import phase27 as P27  # noqa: E402  (imported, not run: it does not reconfigure phase26)
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase29"
RUNS = {26: P26.OUT_DIR / "runs.jsonl", 27: P27.OUT_DIR / "runs.jsonl"}
ANALYSIS = {26: P26.OUT_DIR / "analysis.jsonl", 27: P27.OUT_DIR / "analysis.jsonl"}
P_SOURCES = P26.SETS["P"]  # c1, c2, c3, lib, T
IDS = ("d", "law", "group", "n", "cell", "index", "original")
CAND_METRICS = ("error", "fresh", "deriv", "elast_rms", "elast_med")
REL_J, REL_ERR = 1e-6, 1e-9
CODE_SOURCES = {"lib": "library", "T": "template", "c1": "search1", "c2": "search2", "c3": "search3"}


# ------------------------------------------------------------------ records


def read(path: Path) -> list[dict]:
    """The complete JSON lines of a file (a line cut by a kill is skipped)."""
    out = []
    if path.exists():
        with path.open(encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    try:
                        out.append(json.loads(line))
                    except json.JSONDecodeError:
                        pass
    return out


def append(path: Path, rec: dict) -> None:
    """One line, on disk before the call returns. A file left without a final newline by a kill gets one first."""
    line = json.dumps(rec) + "\n"
    with path.open("ab+") as f:
        f.seek(0, os.SEEK_END)
        if f.tell() > 0:
            f.seek(-1, os.SEEK_END)
            if f.read(1) != b"\n":
                f.write(b"\n")
        f.write(line.encode("utf-8"))
        f.flush()
        os.fsync(f.fileno())


def key(phase: int, r: dict) -> tuple:
    return (phase, r["d"], r["law"], r["n"], r["cell"], r["index"], r.get("pi"))


def priority(phase: int, r: dict) -> int:
    """0: groups A and B at d >= 2 of Phase 26 and all of Phase 27; 1: the rest."""
    return 0 if phase == 27 or (r["d"] >= 2 and r["group"] in ("A", "B")) else 1


def load_runs(phases) -> list[tuple[int, dict, dict]]:
    """(phase, run record, analysis record) of every sample, the last successful record of each, the most informative
    samples first and otherwise in the order of the runs' designs."""
    out = []
    for ph in phases:
        runs = {key(ph, r): r for r in read(RUNS[ph]) if "error" not in r}
        ana = {key(ph, a): a for a in read(ANALYSIS[ph]) if "exception" not in a}
        mod = P26 if ph == 26 else P27
        order = [key(ph, u) for u in mod.units(False)]
        assert set(order) == set(runs), f"phase {ph}: the run records are not the design"
        out += [(ph, runs[k], ana.get(k)) for k in order]
    return sorted(out, key=lambda t: priority(t[0], t[1]))  # stable


def draw(phase: int, r: dict):
    return P26.draw(r) if phase == 26 else P27.draw(r)


def cache_file(phase: int, r: dict) -> Path:
    name = (f"d{r['d']}_{r['law']}_n{r['n']}_{r['cell']}_{r['index']}.jsonl" if phase == 26
            else f"d{r['d']}_{r['law']}_n{r['n']}_{r['cell']}_pi{P27.pi_text(r['pi'])}_{r['index']}.jsonl")
    return (P26.OUT_DIR if phase == 26 else P27.OUT_DIR) / "search_cache" / name


def ids(phase: int, r: dict) -> dict:
    out = dict(phase=phase, **{k: r[k] for k in IDS})
    if "pi" in r:
        out["pi"] = r["pi"]
    return out


def p_pool(r: dict) -> list[dict]:
    """The candidates of the set P in the run record, in its order (`run_task`: pool = the candidates with a source of the set)."""
    return [c for c in r["cands"] if P_SOURCES & set(c["src"])]


def select(pool: list[dict]) -> dict | None:
    """The rule of `run_task`: among the candidates with a finite score, the smallest (score, p, nodes); ties keep the order."""
    fin = [c for c in pool if np.isfinite(c["score"]) and c["fitted"] is not None]
    return sorted(fin, key=lambda c: (c["score"], c["p"], c["nodes"]))[0] if fin else None


def close(a, b, rel: float) -> bool:
    if a is None or b is None:
        return False
    a, b = float(a), float(b)
    if not (math.isfinite(a) and math.isfinite(b)):
        return a == b
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


def errors_of(g, law, X, Xf, kind) -> dict:
    return P26.clean(multi_errors(g, law, X, Xf, kind))


def dist(v: np.ndarray, ref: np.ndarray, sd: float) -> float:
    if not np.all(np.isfinite(v)) or not sd > 0:
        return float("inf")
    return float(np.sqrt(np.mean((v - ref) ** 2)) / sd)


# ------------------------------------------------------------------ one sample


def records_task(phase: int, r: dict, a: dict | None) -> dict:
    warnings.filterwarnings("ignore")
    out = ids(phase, r)
    try:
        t0 = time.time()
        d = r["d"]
        law, meta = P26.get_law(d, r["law"])
        s, fresh = draw(phase, r)
        X, y = s.X, s.y
        crit = multi_criterion(s.Z)
        ws = r["work_seed"]
        kind = meta["kind"]
        f0 = law(X)
        cf = B.fit_control_function(X, y, crit, seed=ws)  # as run_task (the first step) and as the analysis (the baseline cf)
        v_cf = np.asarray(cf(X), dtype=float)
        sieve_name = "sieve_tensor" if d > 1 else "sieve_add"
        sieve = (B.fit_sieve_tensor if d > 1 else B.fit_sieve_additive)(X, y, crit, seed=ws)
        v_sv = np.asarray(sieve(X), dtype=float)
        sd_cf, sd_sv = float(v_cf.std()), float(v_sv.std())
        e_cf, e_sv = errors_of(cf, law, X, fresh.X, kind), errors_of(sieve, law, X, fresh.X, kind)
        pool = p_pool(r)
        sel = select(pool)
        cands = []
        for c in pool:
            rec = dict(expr=c["expr"], fitted=c["fitted"], src=[g for g in c["src"] if g in P_SOURCES], p=c["p"], nodes=c["nodes"], J=c["J"],
                       score=c["score"], exact=c.get("exact"), selected=c is sel)
            if "failed" in c:
                rec["failed"] = c["failed"]
            if c["fitted"] is not None:
                try:
                    g = C.formula_function(c["fitted"], d)
                    m = errors_of(g, law, X, fresh.X, kind)
                    rec.update({k: m.get(k) for k in CAND_METRICS})
                    with np.errstate(all="ignore"):
                        v = np.broadcast_to(np.asarray(g(X), dtype=float).reshape(-1), (len(X),))
                    rec.update(dist_cf=dist(v, v_cf, sd_cf), dist_sieve=dist(v, v_sv, sd_sv))
                except Exception:
                    rec["metrics_error"] = traceback.format_exc().strip().splitlines()[-1][:300]
            cands.append(rec)
        P = r["sets"]["P"]
        oracle = None
        if r.get("oracle"):
            oracle = {k: r["oracle"].get(k) for k in ("expr", "p", "nodes", "J", "score")}
            if oracle["expr"]:
                try:
                    oracle["errors"] = errors_of(C.formula_function(oracle["expr"], d), law, X, fresh.X, kind)
                except Exception:
                    oracle["metrics_error"] = traceback.format_exc().strip().splitlines()[-1][:300]
        est = (a or {}).get("est", {})
        sel_rec = next((c for c in cands if c["selected"]), None)
        checks = dict(
            seed_ok=s.params["seed_text"] == r["seed_text"],
            selected_ok=bool(sel is not None and sel["expr"] == P.get("found") and sel["fitted"] == P.get("expr") and close(sel["J"], P.get("J"), REL_J)
                             and len(pool) == P["n_candidates"]),
            P_error_ok=bool(sel_rec is not None and close(sel_rec.get("error"), est.get("P", {}).get("error"), REL_ERR)),
            cf_error_ok=close(e_cf.get("error"), est.get("cf", {}).get("error"), REL_ERR),
            sieve_error_ok=close(e_sv.get("error"), est.get(sieve_name, {}).get("error"), REL_ERR),
            oracle_error_ok=(None if not (oracle and "errors" in oracle and "oracle" in est)
                             else close(oracle["errors"].get("error"), est["oracle"].get("error"), REL_ERR)))
        out.update(kind=kind, work_seed=ws, K=r["K"], first_stage_F=P.get("first_stage_F"), n_candidates=len(pool),
                   verdict=dict(verdict=P.get("verdict"), positive=P.get("positive"), amended=P.get("amended"), check_dev=P.get("check", {}).get("dev"),
                                S_selected=P.get("S_selected"), critical=P.get("critical"), max_distance=P.get("max_distance"), n_in_set=P.get("n_in_set")),
                   recorded={k: P.get(k) for k in ("found", "expr", "origin", "p", "nodes", "J", "score", "exact", "coverage", "true_rank")},
                   oracle=oracle, cf=e_cf, sieve=e_sv, sieve_name=sieve_name, sd_cf=sd_cf, sd_sieve=sd_sv, sd_f0=float(f0.std()), sd_y=float(y.std()),
                   cands=cands, checks=checks,
                   reproduced=bool(checks["seed_ok"] and checks["selected_ok"] and checks["P_error_ok"] and checks["cf_error_ok"]),
                   secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def verify_task(phase: int, r: dict, a: dict | None) -> dict:
    """`symiv.fit_p` from the saved fronts and the work seed, without report, against the candidates of the run record."""
    from symiv.procedure import fit_p

    warnings.filterwarnings("ignore")
    out = ids(phase, r)
    try:
        t0 = time.time()
        s, _ = draw(phase, r)
        cache = {c["name"]: c for c in P26.read(cache_file(phase, r)) if "error" not in c}
        fronts = [cache[g]["exprs"] for g in P26.SRC_C]
        res = fit_p(s.X, s.y, s.Z, seed=r["work_seed"], fronts=fronts, report=False)
        pool = {c["expr"]: c for c in p_pool(r)}
        P = r["sets"]["P"]
        mine = {c.expr: c for c in res.candidates}
        bad = []
        for e, c in mine.items():
            q = pool.get(e)
            if q is None:
                bad.append(dict(expr=e, why="not in the run record"))
            elif not ((c.nodes, c.n_constants, c.fitted) == (q["nodes"], q["p"], q["fitted"]) and close(c.J, q["J"], REL_J) and close(c.score, q["score"], REL_J)
                      and c.sources == tuple(sorted(CODE_SOURCES[g] for g in q["src"] if g in P_SOURCES))):
                bad.append(dict(expr=e, why="differs", mine=dict(p=c.n_constants, nodes=c.nodes, J=c.J, score=c.score, fitted=c.fitted, src=list(c.sources)),
                                run={k: q[k] for k in ("p", "nodes", "J", "score", "fitted", "src")}))
        bad += [dict(expr=e, why="not recomputed") for e in pool if e not in mine]
        out.update(seed_ok=s.params["seed_text"] == r["seed_text"], n_mine=len(mine), n_run=len(pool),
                   same_order=[c.expr for c in res.candidates] == [c["expr"] for c in p_pool(r)],
                   selected_ok=bool(res.found == P["found"] and res.formula == P["expr"] and close(res.J, P["J"], REL_J)),
                   selected=dict(mine=dict(found=res.found, expr=res.formula, J=res.J, score=res.score), run={k: P[k] for k in ("found", "expr", "J", "score")}),
                   n_different=len(bad), different=bad[:20], secs=time.time() - t0)
        out["reproduced"] = bool(out["seed_ok"] and out["selected_ok"] and not bad)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def s_task(phase: int, r: dict, a: dict | None) -> dict:
    """The report of the run again (`identification_report` on the recorded selection and P's candidates, the work seed),
    keeping what the run did not: S, the test and the distance of every candidate the report tests, and its form at
    the S minimizer. A candidate with the parametric form of the selected formula is not tested on its own."""
    from symiv.identification import identification_report
    from symiv.procedure import _capture_s

    warnings.filterwarnings("ignore")
    out = ids(phase, r)
    try:
        t0 = time.time()
        s, _ = draw(phase, r)
        crit = multi_criterion(s.Z)
        P = r["sets"]["P"]
        calls: list = []
        with _capture_s(calls):
            rep = identification_report(P["expr"], [c["expr"] for c in p_pool(r)], s.X, s.y, crit, seed=r["work_seed"])
        assert len(calls) == 1 + len(rep.candidates), "the S statistics and the candidates of the report do not match"
        form0, S0, th0 = calls[0]
        tested = [dict(expr=ch.expr, S=float(ch.S), in_set=bool(ch.in_set), distance=float(ch.distance), distance_full=float(ch.distance_full),
                       at_minimizer=str(form.expr(th))) for (form, S, th), ch in zip(calls[1:], rep.candidates)]
        out.update(verdict=rep.verdict, S_selected=float(rep.S_selected), critical=float(rep.critical), max_distance=float(rep.max_distance),
                   selected=P["expr"], selected_at_minimizer=str(form0.expr(th0)), n_in_set=sum(ch.in_set for ch in rep.candidates), tested=tested,
                   reproduced=bool(rep.verdict == P.get("verdict") and close(rep.S_selected, P.get("S_selected"), REL_J) and
                                   sum(ch.in_set for ch in rep.candidates) == P.get("n_in_set")),
                   secs=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()
    return out


PARTS = {"records": (records_task, "candidates.jsonl"), "verify": (verify_task, "verify.jsonl"), "S": (s_task, "reports.jsonl")}


# ------------------------------------------------------------------ the job


def spread(todo: list, m: int) -> list:
    """About m samples spread over the phases, d, n and the levels of Phase 27: three in four from Phase 26, from
    cells (d, n, cell) evenly spaced in the order of n then d, with other laws and seed indices from cell to cell;
    the others from Phase 27, at different levels."""
    m27 = min(m // 4, sum(t[0] == 27 for t in todo)) if any(t[0] == 26 for t in todo) else m
    cells: dict[tuple, list] = {}
    for t in todo:
        if t[0] == 26:
            cells.setdefault((t[1]["n"], t[1]["d"], t[1]["cell"]), []).append(t)
    names = sorted(cells)
    m26 = min(m - m27, len(names))
    at = sorted({round(i * (len(names) - 1) / max(1, m26 - 1)) for i in range(m26)})
    picked = [cells[names[j]][(5 * i) % len(cells[names[j]])] for i, j in enumerate(at)]
    p27 = [t for t in todo if t[0] == 27]
    by_pi: dict[float, list] = {}
    for t in p27:
        by_pi.setdefault(t[1]["pi"], []).append(t)
    for i in range(min(m27, len(p27))):
        g = by_pi[sorted(by_pi)[i % len(by_pi)]]
        picked.append(g[(7 * i + 3) % len(g)])
    return picked


def run(part: str, workers: int, limit: int | None, phases, spread_out: bool = False) -> int:
    task, name = PARTS[part]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    path = OUT_DIR / name
    done = {key(r["phase"], r) for r in read(path) if "error" not in r}
    todo = [t for t in load_runs(phases) if key(t[0], t[1]) not in done]
    if part == "verify" or spread_out:
        todo = spread(todo, limit or 12)
    elif limit is not None:
        todo = todo[:limit]
    total = len(todo)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {part}: {total} samples to do ({len(done)} done), {workers} workers", flush=True)
    t0, n_done, n_bad, n_err, pending = time.time(), 0, 0, 0, {}

    def record(t, out):
        nonlocal n_done, n_bad, n_err
        append(path, out)
        n_done += 1
        n_err += "error" in out
        n_bad += "error" not in out and not out["reproduced"]
        r = t[1]
        tag = f"phase {t[0]} d={r['d']} n={r['n']:5d} {r['cell']} {r['law']:12s} index={r['index']}" + (f" pi={r['pi']:g}" if "pi" in r else "")
        if "error" in out:
            print(f"[{n_done}/{total}] {tag} ERROR {out['error'].strip().splitlines()[-1]}", flush=True)
        elif not out["reproduced"] or part != "records" or n_done % 25 == 0 or n_done == total:
            print(f"[{n_done}/{total}] {tag} {out['secs']:5.1f}s reproduced={out['reproduced']}"
                  + ("" if out["reproduced"] else f" {out.get('checks', '')}") + f"  {time.time() - t0:6.0f}s elapsed", flush=True)

    if workers <= 1:
        for t in todo:
            record(t, task(*t))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            while todo or pending:
                while todo and len(pending) < 2 * workers:
                    t = todo.pop(0)
                    pending[pool.submit(task, *t)] = t
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for fut in finished:
                    t = pending.pop(fut)
                    try:
                        out = fut.result()
                    except Exception:  # a worker died: the sample is left for the next pass
                        out = ids(t[0], t[1]) | {"error": traceback.format_exc()}
                    record(t, out)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {part} done: {n_done} written, {n_err} errors, {n_bad} not reproduced, "
          f"{time.time() - t0:.0f}s", flush=True)
    return 1 if n_err else 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", choices=sorted(PARTS), default="records")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--phase", type=int, choices=(26, 27), default=None)
    ap.add_argument("--spread", action="store_true", help="--limit samples spread over the design instead of the first ones (always so for verify)")
    a = ap.parse_args()
    sys.exit(run(a.part, a.workers, a.limit, (a.phase,) if a.phase else (26, 27), a.spread))


if __name__ == "__main__":
    main()
