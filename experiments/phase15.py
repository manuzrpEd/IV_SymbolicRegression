"""Phase 15: a third evaluation, specified before any of its data were drawn. The report with a reduced-form check.

    python experiments/phase15.py --part laws                 # write the laws -> phase15/laws.json (done once)
    python experiments/phase15.py --part run --workers 3      # SEARCH and scoring; resumable -> runs.jsonl, arms.jsonl
    python experiments/phase15.py --part analyse --workers 3  # no search; resumable -> analysis.jsonl
    python experiments/phase15.py --part report               # -> phase15/summary.md

Why. In Phase 14, on laws that no formula of the class represents, 39 of the 200 runs that the report called
concordant had a selected function farther than 0.2 sd from the law. The report compares candidates with one
another and cannot see a feature that all of them miss. After Phase 14 was read we tried, on its runs and on those
of Phase 12, a check that uses the conditional mean of the outcome given the regressor under a control-function
condition (`symiv.reduced_form.control_function_deviation`). On those runs, requiring a deviation of at most 0.10
kept 113 of the 200 concordant runs of Phase 14, 111 of them within 0.2 sd, and 348 of the 371 of Phase 12, 343
of them within 0.2. That was an exploration on data that had been seen: the check, its spline dimensions and the
threshold 0.10 were chosen there. This script tests the rule on new laws and new samples.

What is fixed (this file, phase15/laws.json and src/symiv/reduced_form.py were committed before the first search
was run, and nothing below was changed afterwards; trial runs use seeds of 900 and above, are written to
phase15/trial/ and are not used):

- The method. As in Phase 14: candidate set (c), one plain search per run, selection and report unchanged
  (`phase14.search_task`, `phase14.score_task`).
- The check. `control_function_deviation(f_hat, X, y, Z)` with its defaults (6 spline columns in log x, 6 in the
  first-stage residual, 8 in the instrument), for the selected formula at its selected constants.
- The amended verdict. "Concordant" if the report of the method says concordant AND the deviation is at most
  0.10, half the report's threshold tau = 0.2. Otherwise the run is not concordant.
- The laws (`phase15/laws.json`), none used in any earlier experiment.
    out: twelve laws that no tree of the search can represent. Four are written down here (`OUT_FIXED`): a
         arctangent of log x (not that of Phase 14, which is of x), a log with a faster wave than Phase 14's, a ratio with a cosine wave, and a law that
         is piecewise linear in log x with two kinks. Eight are drawn from the family of Phase 14,
         a t + lam * sum_{k=1..3} b_k sin(0.8 k t + phi_k) with t = log x, two for each lam in (0.25, 0.5, 1.0, 1.5),
         from numpy default_rng(20261215).
    in:  the four one-regressor textbook laws of Phase 12 (`log`, `power`, `kink`, `saturation`), to measure what
         the check costs where the form of the law is among the candidates.
- The cells, all at n = 2,000, seeds 300-307 (no earlier experiment used a seed between 210 and 899):
    strong   D1
    het      D1 with het = 0.5 (the control-function condition fails: E[u | X, Z] depends on Z beyond V)
    D9       nonlinear confounding (the condition holds, with a nonlinear h)
    D2       heteroskedastic first stage (the condition fails by design)
  16 laws x 4 settings x 8 seeds = 512 runs.
- The outcomes. PRIMARY, for the laws `out`:
    (1) among the runs concordant under the amended verdict, the share whose selected function is within 0.2 sd
        of the law (and within 0.1), next to the same share among the runs concordant under the report alone;
    (2) the cost: the number of runs concordant under the report alone and within 0.2 sd that the amended verdict
        does not call concordant.
  SECONDARY: (1) and (2) by setting, by law and for the laws `in`; for the laws `in`, the share of runs in which
  the form is recovered and the amended verdict is withheld; the error of the selected function against that of
  the cross-validated sieve curve (share of runs and of laws in which the method is the closer), as a replication
  of the primary outcome of Phase 14; and the same amended verdict with the Wald test at the 5% level in place of
  the threshold on the deviation (p >= 0.05), which the exploration found too strict.
- Expectations written down beforehand. For the laws `out` we expect at least 95% of the runs concordant under
  the amended verdict to be within 0.2 sd, against 85% or less under the report alone, and the amended verdict to
  keep between half and three quarters of the report's concordant runs that are within 0.2. For the laws `in` we
  expect the amended verdict to keep at least 90% of the report's concordant runs in the settings strong and D9,
  and fewer in het and D2, where the condition behind the check fails; we do not know how many fewer. We expect
  the comparison with the sieve to show no clear advantage of either for the laws `out`, as in Phase 14.
- The report (`--part report`) is the function `report` below; its tables are fixed here.

Not fixed in advance, and to be marked as such if added: anything else.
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
from collections import deque  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase14  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase12 import ID_KEYS, law_from, read  # noqa: E402
from phase14 import sign_test  # noqa: E402

from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.reduced_form import control_function_deviation  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase15"
LAWS_FILE = OUT_DIR / "laws.json"
SEED0, SEEDS, N = 300, 8, 2000
LAW_SEED = 20261215
THRESHOLD = 0.10
SETTINGS = {"strong": ("D1", {}), "het": ("D1", {"het": 0.5}), "D9": ("D9", {}), "D2": ("D2", {})}
OUT_FIXED = {
    "atanlog": "1.5*atan(2*log(x0))",
    "fastwave": "log(x0) + 0.3*sin(4*log(x0))",
    "ratiowave": "2*x0/(1 + x0) + 0.3*cos(2*log(x0))",
    "twokinks": "0.8*log(x0) + 0.6*Max(log(x0) - 0.5, 0) - 0.9*Max(log(x0) + 1, 0)",
}
LAMS = (0.25, 0.5, 1.0, 1.5)
IN_LAWS = ("log", "power", "kink", "saturation")
VERDICT = phase14.VERDICT


def files(trial: bool) -> tuple[Path, Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "runs.jsonl", d / "arms.jsonl", d / "analysis.jsonl"


def write_laws() -> None:
    if LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} exists; the laws are written once")
    rng = np.random.default_rng(LAW_SEED)
    out = [dict(name=k, expr=v, lam=None, group="out") for k, v in OUT_FIXED.items()]
    for lam in LAMS:
        for tag in "ab":
            a = float(rng.uniform(0.5, 1.5))
            b = rng.standard_normal(3) / np.arange(1, 4)
            phi = rng.uniform(0.0, 2 * np.pi, 3)
            terms = " + ".join(f"{lam * b[k]:.3f}*sin({0.8 * (k + 1):.1f}*log(x0) + {phi[k]:.3f})" for k in range(3))
            out.append(dict(name=f"wave_{int(100 * lam):03d}{tag}", expr=f"{a:.3f}*log(x0) + {terms}", lam=lam, group="out"))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LAWS_FILE.write_text(json.dumps({"seed": LAW_SEED, "laws": out}, indent=1))
    print(len(out), "laws written")


def laws() -> list[dict]:
    drawn = json.loads(LAWS_FILE.read_text())["laws"] if LAWS_FILE.exists() else []
    return drawn + [dict(name=k, expr=None, lam=None, group="in") for k in IN_LAWS]


for _l in laws():  # registered at import, so that `simulate` and the worker processes know them by name
    if _l["group"] == "out":
        LAWS[_l["name"]] = law_from(_l["name"], _l["expr"])


def key(r: dict) -> tuple:
    return (r["grid"], r["setting"], r["law"], r["n"], r["seed"])


def units():
    """Seeds are the outer loop, so an interrupted job leaves the cells balanced."""
    for i in range(SEEDS):
        for l in laws():
            for setting, (design, params) in SETTINGS.items():
                yield dict(grid=l["group"], design=design, law=l["name"], n=N, seed=SEED0 + i, setting=setting,
                           params=dict(params), ops="default", gens=["plain"])


def search_task(u: dict) -> dict:  # defined here so that a worker process imports this file and its laws
    return phase14.search_task(u)


def score_task(rec: dict) -> dict:
    return phase14.score_task(rec)


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    RUNS, ARMS, _ = files(trial)
    todo_units = list(units())
    if trial:  # every 43rd run of the design, on a seed that the design does not use (900 and above)
        todo_units = [dict(u, seed=u["seed"] + 600) for u in todo_units[::43]]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo_units)} runs {'in the trial' if trial else 'in the design'}", flush=True)
    fronts = {key(r): r for r in read(RUNS) if not r["errors"]}
    scored = {key(r) for r in read(ARMS) if "error" not in r}
    jobs = [u for u in todo_units if key(u) not in scored][:limit]
    to_search = deque(u for u in jobs if key(u) not in fronts)
    to_score = deque(fronts[key(u)] for u in jobs if key(u) in fronts)
    print(f"{len(to_search)} searches and {len(jobs)} scorings to do ({len(scored)} scored)", flush=True)
    t0, n_done, pending = time.time(), 0, {}
    with ProcessPoolExecutor(max_workers=workers) as pool, RUNS.open("a") as fs, ARMS.open("a") as fa:
        while to_search or to_score or pending:
            while len(pending) < workers and (to_score or to_search):
                if to_score:
                    pending[pool.submit(score_task, to_score.popleft())] = "score"
                else:
                    pending[pool.submit(search_task, to_search.popleft())] = "search"
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                kind, out = pending.pop(fut), fut.result()
                tag = f"{out['grid']:3s} {out['setting']:6s} {out['law']:12s} seed={out['seed']}"
                if kind == "search":
                    fs.write(json.dumps(out) + "\n")
                    fs.flush()
                    if out["errors"]:
                        print(f"search  {tag} ERROR {out['errors']['plain'].strip().splitlines()[-1]}", flush=True)
                    else:
                        to_score.append(out)
                else:
                    fa.write(json.dumps(out) + "\n")
                    fa.flush()
                    n_done += 1
                    el = time.time() - t0
                    msg = "ERROR " + out["error"].strip().splitlines()[-1] if "error" in out else f"{out['diagnostic']['verdict']:17s} err {out['arms']['c']['rel_error']:.3f}"
                    print(f"[{n_done}/{len(jobs)}] {tag} {msg}  {el:6.0f}s, about {el / n_done * (len(jobs) - n_done) / 60:.0f} min left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  run done", flush=True)


def analyse_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    try:
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        f = parametrize(r["arms"]["c"]["expr"], 1)
        sieve = fit_sieve_iv(s.X, s.y, default_criterion(s))
        f0 = s.law(s.X)

        def err(g):
            v = g(s.X)
            return float(np.sqrt(np.mean((v - f0) ** 2)) / f0.std()) if np.all(np.isfinite(v)) else float("inf")

        c, dg = r["arms"]["c"], r["diagnostic"]
        out = {k: r[k] for k in ID_KEYS}
        out.update(verdict=dg["verdict"], first_stage_F=dg["first_stage_F"], coverage=bool(c["coverage"]), recovered=bool(c["recovered"]),
                   error=dict(method=err(f), sieve=err(sieve)), check=control_function_deviation(f, s.X, s.y, s.Z))
        return out
    except Exception:
        return {k: r[k] for k in ID_KEYS} | {"exception": traceback.format_exc()}


def analyse_all(workers: int, limit: int | None, trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    arms = {key(r): r for r in read(ARMS) if "error" not in r}
    done = {key(r) for r in read(ANALYSIS) if "exception" not in r}
    todo = [r for k, r in arms.items() if k not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to analyse ({len(done)} done)", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool, ANALYSIS.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(analyse_task, r) for r in todo]), 1):
            out = fut.result()
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if "exception" in out:
                print(f"[{i}/{len(todo)}] ERROR {out['exception'].strip().splitlines()[-1]}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  analysis done", flush=True)


def report(trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    rows = list({key(r): r for r in read(ANALYSIS) if "exception" not in r}.values())
    n_err = sum("exception" in r for r in read(ANALYSIS)) + sum("error" in r for r in read(ARMS))
    meta = {l["name"]: l for l in laws()}
    out: list[str] = []
    w = out.append

    def pct(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    def within(rs, t):
        return sum(r["error"]["method"] <= t for r in rs)

    def table(groups, label, amended):
        w(f"| {label} | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | "
          "Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for name, rs in groups:
            if not rs:
                continue
            c = [r for r in rs if r["verdict"] == "identified"]
            a = [r for r in c if amended(r)]
            w(f"| {name} | {len(rs)} | {len(c)} | {pct(within(c, .1), len(c))} | {pct(within(c, .2), len(c))} | {len(a)} | "
              f"{pct(within(a, .1), len(a))} | {pct(within(a, .2), len(a))} | {within(c, .2) - within(a, .2)} | "
              f"{(len(c) - within(c, .2)) - (len(a) - within(a, .2))} |")
        w("")

    by_dev = lambda r: r["check"]["dev"] <= THRESHOLD  # noqa: E731
    by_test = lambda r: r["check"]["p"] >= 0.05  # noqa: E731
    o = [r for r in rows if r["grid"] == "out"]
    i_ = [r for r in rows if r["grid"] == "in"]
    by_setting = lambda rs: [(f"Setting {s_}", [r for r in rs if r["setting"] == s_]) for s_ in SETTINGS]  # noqa: E731
    by_law = lambda rs, g: [(name + (f" (lam = {meta[name]['lam']})" if meta[name]["lam"] else ""), [r for r in rs if r["law"] == name])  # noqa: E731
                            for name in meta if meta[name]["group"] == g]
    w("# Phase 15: the report with a reduced-form check\n")
    w(f"{len(rows)} runs analysed of {len(list(units()))} in the design ({n_err} records with an error). Written by `experiments/phase15.py --part report`; "
      "the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample. The amended verdict is concordant when "
      f"the report is concordant and the control-function deviation of the selected formula is at most {THRESHOLD}.\n")
    w("## 1. Laws outside the class: the primary outcomes\n")
    table([("All", o)] + by_setting(o), "Runs", by_dev)
    table(by_law(o, "out"), "Law", by_dev)
    w("## 2. The textbook laws\n")
    table([("All", i_)] + by_setting(i_), "Runs", by_dev)
    table(by_law(i_, "in"), "Law", by_dev)
    w("Runs in which the form is recovered, and how many of them the amendment withholds among those the report calls concordant:\n")
    w("| Setting | Form recovered | of which concordant, report alone | of which withheld by the amendment |")
    w("|---|---|---|---|")
    for name, rs in by_setting(i_):
        rec = [r for r in rs if r["recovered"]]
        c = [r for r in rec if r["verdict"] == "identified"]
        w(f"| {name} | {len(rec)} | {len(c)} | {sum(not by_dev(r) for r in c)} |")
    w("")
    w("## 3. The method against the sieve\n")
    w("| Runs | N | Method closer than sieve | Laws with a majority of runs | Sign test over runs, p | Median error: method | sieve |")
    w("|---|---|---|---|---|---|---|")
    for name, rs in (("Laws outside the class", o), ("Textbook laws", i_)):
        if rs:
            k = sum(r["error"]["method"] < r["error"]["sieve"] for r in rs)
            bl = {}
            for r in rs:
                bl.setdefault(r["law"], []).append(r["error"]["method"] < r["error"]["sieve"])
            won = sum(sum(v) > len(v) / 2 for v in bl.values())
            w(f"| {name} | {len(rs)} | {pct(k, len(rs))} | {won} of {len(bl)} | {sign_test(k, len(rs)):.3g} | "
              f"{statistics.median(r['error']['method'] for r in rs):.3f} | {statistics.median(r['error']['sieve'] for r in rs):.3f} |")
    w("")
    w("## 4. The amendment with the Wald test at 5% in place of the threshold\n")
    table([("Laws outside the class", o)] + by_setting(o) + [("Textbook laws", i_)] + by_setting(i_), "Runs", by_test)
    w("## 5. The laws outside the class\n")
    w("| Name | Formula |")
    w("|---|---|")
    for l in laws():
        if l["group"] == "out":
            w(f"| {l['name']} | `{l['expr']}` |")
    (OUT_DIR / ("trial/summary.md" if trial else "summary.md")).write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["laws", "run", "analyse", "report", "count"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true", help="write to phase15/trial/ (test runs, not used)")
    a = ap.parse_args()
    if a.part == "laws":
        write_laws()
    elif a.part == "count":
        us = list(units())
        print(len(us), {g: sum(u["grid"] == g for u in us) for g in ("out", "in")})
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    else:
        report(a.trial)
