"""Phase 17: a fifth evaluation, specified before any of its data were drawn. The amended verdict on thirty-two new
laws outside the formula class, under seven settings of which three were never used for the check, with stronger
nonparametric IV baselines, other candidate sets and a second search per run.

    python experiments/phase17.py --part laws                 # draws the 32 laws once -> phase17/laws.json (seeded)
    python experiments/phase17.py --part count                # prints the design; writes nothing
    python experiments/phase17.py --part run --workers 3      # SEARCH and scoring; resumable -> runs.jsonl, arms.jsonl
    python experiments/phase17.py --part analyse --workers 3  # no search; resumable -> analysis.jsonl
    python experiments/phase17.py --part report               # -> phase17/summary.md

Why. Phases 15 and 16 tested the amended verdict (the report concordant AND a control-function deviation of at most
0.10) on the same twelve laws, eight of them from one family (waves in log x), against one nonparametric baseline
(the cross-validated sieve), with one candidate set and one search per run. Three referee reports on that version ask
for the same things: laws that played no part in any earlier evaluation, in larger number and of other kinds;
confounding mechanisms beyond the four used; a penalized sieve and a kernel estimator carried through; the candidate
sets compared outside the formula class; results by law and not only by run; the full table of verdicts against
errors with the rate of abstention; and the sensitivity of the output to a repetition of the search measured
prospectively. This evaluation is that test. Nothing in the method, the check or the threshold is changed for it.

What is fixed (this file and phase17/laws.json were committed before the first search was run, and nothing below
was changed afterwards; trial runs use seeds of 900 and above, are written to phase17/trial/ and are not used):

- The method, the check and the rule: those of Phases 15 and 16, unchanged, threshold 0.10 included (the search and
  the scoring of `phase4.run` and `phase12.compute`, `symiv.reduced_form.control_function_deviation` with its
  defaults). The verdict that is evaluated is the amended one, on candidate set (c), the plain front with the
  eleven templates.
- The laws outside the class: thirty-two, drawn once by `--part laws` with the generator seed 20261220 and no
  screening, eight from each of four families, each built on an operator that the search does not have (sin, cos,
  atan). With t = log x:
    wave    a t + sum_{k=1..3} lam b_k sin(0.8 k t + phi_k), two laws for each lam in {0.25, 0.5, 1, 1.5}
            (the family of Phases 14 and 15, new draws)
    step    a t + b_1 atan(s_1 (t - c_1)) + b_2 atan(s_2 (t - c_2))          (smooth steps in log x)
    level   a sqrt(x) + b atan(s (x - c))                                      (a step in x, not in log x)
    bump    a t + b cos(w t + phi) / (1 + (t - c)^2)                           (a local oscillation)
  with a, b, s, c, w, phi drawn as in `write_laws`. And the four textbook laws (log, power, kink, saturation), to
  measure what the check costs where the form of the law is among the candidates.
- The cells, on seeds 500-504, which no earlier experiment used. At n = 2,000:
    strong   D1                                   the control-function condition holds
    D9       nonlinear confounding                it holds with a nonlinear control function
    D7       uniform instrument, t(5) shocks      it holds; NEW for the check
    D8       first stage in Z^2, not in Z         it holds; NEW for the check
    het      D1 with het = 0.5                    it fails
    D2       heteroskedastic first stage          it fails
  and at n = 8,000:
    strong8  D1                                   NEW for these laws
  36 laws x 7 cells x 5 seeds = 1,260 runs (1,120 on the laws outside the class, 140 on the textbook laws).
- A second search. Every run of the cell `strong` on a law outside the class is searched and scored a second time
  on the same sample (grid `rep`, 160 runs), to measure what a repetition of the search changes.
- Other candidate sets. In the cells `strong` and `D9`, for the laws outside the class, a second front is searched
  by distilling the cross-validated sieve curve, as in Phase 12, so that the sets of Phase 12 can be compared:
  (c) plain + templates (the method), (b) templates alone, (e) distilled + templates, (a) the four sources pooled.
  The report and the amended verdict stay those of (c).
- The baselines, computed on the sample of each run: the cross-validated sieve 2SLS curve (`fit_sieve_iv`, as in
  every earlier evaluation); the penalized sieve of Phase 14 (`phase14.fit_penalized_sieve`); kernel IV (`fit_kiv`,
  Singh, Sahani and Gretton 2019, with its sample split and tuning grid as coded); and a control-function spline
  regression (`fit_cf_spline` below: y on a spline in log x and a spline in the first-stage residual), which
  assumes the control-function condition and is marked as doing so.
- The outcomes, for the laws outside the class.
  PRIMARY (P1): among the runs concordant under the amended verdict, pooled over the seven cells, the share whose
  selected function is within 0.2 sd of the law, next to the same share under the report alone.
  PRIMARY (P2): the same by law: the mean over the laws that have at least one amended positive verdict of each
  law's share within 0.2 (every law counts once), with the number of such laws and the number of laws with at
  least one amended positive verdict farther than 0.2.
  SECONDARY: the table of verdicts (amended positive; positive withheld by the check; discordant; rejected)
  against the error (within 0.1; between 0.1 and 0.2; farther), with the share of runs in which an amended verdict
  is given; P1 by cell, by family and by law, and within 0.1; the cost (runs concordant under the report alone and
  within 0.2 that the check withholds) by cell; the same for the textbook laws; the stricter verdict over the whole
  accepted set (`phase13_fullset.work`) with the check; the method against each baseline in the sample, on a fresh
  sample and for the derivative: runs in which it is closer, laws in which it is closer in a majority of runs,
  medians and 90th percentiles of the errors; the candidate sets against one another, and the smallest error among
  the candidates of (c) (what a selection that knew the law would reach); and for the second search: whether the
  two selected formulas have the same form, the distance between the two selected functions, and whether the report
  and the amended verdict agree.
- Expectations written down beforehand.
    (1) P1: at least 90% of the amended positive verdicts are within 0.2 sd, against 85% or less under the report
        alone. (Phases 15 and 16 gave 97% and 94% on twelve laws; the laws here are of more kinds.)
    (2) P2: the mean over laws is at least 85%.
    (3) Where the condition holds (strong, D9, D7, D8, strong8) the check keeps at least 80% of the report's
        positive verdicts that are within 0.2; in het and D2 it keeps fewer than 60%.
    (4) An amended positive verdict is given in fewer than half of the runs.
    (5) Against the cross-validated sieve at n = 2,000 neither estimate has a clear advantage (the method is the
        closer in between 40% and 60% of the runs pooled over the six cells); at n = 8,000 the sieve is the closer
        in a majority of runs. The penalized sieve is the closer than the method in at least half of the runs at
        n = 2,000. For kernel IV and for the control-function spline we make no prediction.
    (6) Textbook laws: the check keeps at least 90% of the report's positive verdicts where the condition holds.
    (7) Second search: the two selected functions are within 0.1 sd of each other in at least 70% of the runs,
        although the two formulas have the same form in fewer than half; the amended verdict is the same in at
        least 80%.
    For the candidate sets and for the whole-set verdict we make no prediction.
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

import phase12  # noqa: E402
import phase14  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase12 import ARM_SETS, ID_KEYS, law_from, read  # noqa: E402
from phase14 import sign_test  # noqa: E402

from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.npiv import _basis, fit_kiv  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.reduced_form import control_function_deviation  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase17"
LAWS_FILE = OUT_DIR / "laws.json"
SEED0, SEEDS = 500, 5
LAW_SEED = 20261220
THRESHOLD = 0.10
FRESH_OFFSET = phase14.FRESH_OFFSET
CELLS = {"strong": ("D1", {}, 2000), "D9": ("D9", {}, 2000), "D7": ("D7", {}, 2000), "D8": ("D8", {}, 2000),
         "het": ("D1", {"het": 0.5}, 2000), "D2": ("D2", {}, 2000), "strong8": ("D1", {}, 8000)}
HOLDS = ("strong", "D9", "D7", "D8", "strong8")  # the cells in which the control-function condition holds
DISTILL_CELLS = ("strong", "D9")
REP_CELL = "strong"
FAMILIES = ("wave", "step", "level", "bump")
LAMS = (0.25, 0.5, 1.0, 1.5)
IN_LAWS = ("log", "power", "kink", "saturation")
BASELINES = ("sieve", "pen", "kiv", "cf")
SETS = ("b", "e", "a")


def files(trial: bool) -> tuple[Path, Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "runs.jsonl", d / "arms.jsonl", d / "analysis.jsonl"


def write_laws() -> None:
    if LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} exists; the laws are drawn once")
    rng = np.random.default_rng(LAW_SEED)
    sign = lambda: float(rng.choice([-1.0, 1.0]))  # noqa: E731
    out = []
    for lam in LAMS:
        for tag in "ab":
            a = float(rng.uniform(0.5, 1.5))
            b = rng.standard_normal(3) / np.arange(1, 4)
            phi = rng.uniform(0.0, 2 * np.pi, 3)
            terms = " + ".join(f"{lam * b[k]:.3f}*sin({0.8 * (k + 1):.1f}*log(x0) + {phi[k]:.3f})" for k in range(3))
            out.append(dict(name=f"wave_{int(100 * lam):03d}{tag}", family="wave", expr=f"{a:.3f}*log(x0) + {terms}", lam=lam, group="out"))
    for i in range(8):
        a = float(rng.uniform(0.3, 1.2))
        terms = " + ".join(f"{sign() * rng.uniform(0.4, 1.2):.3f}*atan({rng.uniform(1.5, 5.0):.3f}*(log(x0) - {rng.uniform(-1.5, 1.5):.3f}))"
                           for _ in range(2))
        out.append(dict(name=f"step_{i + 1}", family="step", expr=f"{a:.3f}*log(x0) + {terms}", lam=None, group="out"))
    for i in range(8):
        a, b = float(rng.uniform(0.3, 1.0)), sign() * float(rng.uniform(0.5, 1.5))
        s, c = float(rng.uniform(0.8, 3.0)), float(rng.uniform(0.5, 3.0))
        out.append(dict(name=f"level_{i + 1}", family="level", expr=f"{a:.3f}*sqrt(x0) + {b:.3f}*atan({s:.3f}*(x0 - {c:.3f}))", lam=None, group="out"))
    for i in range(8):
        a, b = float(rng.uniform(0.5, 1.5)), sign() * float(rng.uniform(0.5, 1.5))
        w_, phi, c = float(rng.uniform(1.0, 4.0)), float(rng.uniform(0.0, 2 * np.pi)), float(rng.uniform(-1.0, 1.0))
        out.append(dict(name=f"bump_{i + 1}", family="bump",
                        expr=f"{a:.3f}*log(x0) + {b:.3f}*cos({w_:.3f}*log(x0) + {phi:.3f})/(1 + (log(x0) - {c:.3f})**2)", lam=None, group="out"))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    LAWS_FILE.write_text(json.dumps({"seed": LAW_SEED, "laws": out}, indent=1))
    print(len(out), "laws written")


def laws() -> list[dict]:
    drawn = json.loads(LAWS_FILE.read_text())["laws"] if LAWS_FILE.exists() else []
    return drawn + [dict(name=k, family="textbook", expr=None, lam=None, group="in") for k in IN_LAWS]


for _l in laws():  # registered at import, so that `simulate` and the worker processes know them by name
    if _l["group"] == "out":
        LAWS["p17_" + _l["name"]] = law_from("p17_" + _l["name"], _l["expr"])


def law_key(l: dict) -> str:
    """The name under which the law is registered: the drawn laws carry a prefix, so that a wave of this phase is
    not taken for a wave of Phase 15."""
    return "p17_" + l["name"] if l["group"] == "out" else l["name"]


def key(r: dict) -> tuple:
    return (r["grid"], r["setting"], r["law"], r["n"], r["seed"])


def units():
    """Seeds are the outer loop, so an interrupted job leaves the cells balanced. The second searches (grid `rep`)
    follow the runs of their seed."""
    for i in range(SEEDS):
        for l in laws():
            for setting, (design, params, n) in CELLS.items():
                gens = ["plain", "distill"] if l["group"] == "out" and setting in DISTILL_CELLS else ["plain"]
                yield dict(grid=l["group"], design=design, law=law_key(l), n=n, seed=SEED0 + i, setting=setting,
                           params=dict(params), ops="default", gens=gens)
        design, params, n = CELLS[REP_CELL]
        for l in laws():
            if l["group"] == "out":
                yield dict(grid="rep", design=design, law=law_key(l), n=n, seed=SEED0 + i, setting=REP_CELL,
                           params=dict(params), ops="default", gens=["plain"])


def search_task(u: dict) -> dict:  # defined here so that a worker process imports this file and, with it, the laws
    return phase14.search_task(u)


def score_task(rec: dict) -> dict:
    """The scoring of Phase 12. With a distilled front the six candidate sets of Phase 12 are formed; without one
    the sets reduce to (c), (b) and the plain front, as in Phases 14 to 16. The fitted formula of every candidate
    is kept, for the smallest error among the candidates."""
    store: dict[str, str] = {}
    orig, orig_library = phase12.score, phase12.library_path_candidates  # `phase14.score_task` empties the library

    def keeping(expr, *a, **k):
        cand = orig(expr, *a, **k)
        store[str(expr)] = str(cand.fitted_expr)
        return cand

    phase12.score = keeping
    try:
        if rec["fronts"].get("distill", {}).get("exprs"):
            out = phase12._safe(rec)
            if "error" not in out:
                assert out["diagnostic"]["arm"] == "c"
                out |= dict(pick=rec["fronts"]["plain"]["pick"], search_secs=rec["times"]["plain"])
        else:
            out = phase14.score_task(rec)
    finally:
        phase12.score, phase12.library_path_candidates = orig, orig_library
    if "error" not in out:
        out["fitted"] = store
    return out


def fit_cf_spline(X: np.ndarray, y: np.ndarray, crit, J: int = 8, Jv: int = 5):
    """A control-function regression: y on an intercept, a spline with J columns in log x and a spline with Jv
    columns in the residual of log x on the instrument basis, the latter centred so that it has mean zero in the
    sample. Returns the part in log x as a function of X. It is consistent only under the control-function
    condition, which the method does not assume."""
    t = np.log(X)
    A = crit.A
    v = t - A @ np.linalg.lstsq(A, t, rcond=None)[0]
    bt, bv = _basis(J, 1).fit(t), _basis(Jv, 1).fit(v)
    Bt, Bv = bt.transform(t), bv.transform(v)
    Bv = Bv - Bv.mean(axis=0)
    D = np.column_stack([np.ones(len(y)), Bt, Bv])
    beta = np.linalg.lstsq(D, y, rcond=None)[0]
    b0, b = beta[0], beta[1:1 + Bt.shape[1]]
    return lambda Xn: b0 + bt.transform(np.log(Xn)) @ b


def analyse_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        X, y = s.X, s.y
        f = parametrize(r["arms"]["c"]["expr"], 1)
        f0 = s.law(X)

        def err(g, Xe=X, ref=f0):
            v = g(Xe)
            return float(np.sqrt(np.mean((v - ref) ** 2)) / ref.std()) if np.all(np.isfinite(v)) else float("inf")

        c, dg = r["arms"]["c"], r["diagnostic"]
        out = {k: r[k] for k in ID_KEYS}
        out.update(verdict=dg["verdict"], first_stage_F=dg["first_stage_F"], n_in_set=dg["n_in_set"], coverage=bool(c["coverage"]),
                   recovered=bool(c["recovered"]), n_candidates=c["n_candidates"], expr=c["expr"], form=str(f.form),
                   check=control_function_deviation(f, X, y, s.Z))
        if r["grid"] == "rep":  # the second search: the selection, its error and its verdicts
            out.update(error=dict(method=err(f)), secs=time.time() - t0)
            return out
        crit = default_criterion(s)
        fresh = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"] + FRESH_OFFSET, **r["params"])
        tg = np.linspace(*np.log(np.quantile(X[:, 0], (0.05, 0.95))), 200)
        G = np.exp(tg)[:, None]
        d0 = np.gradient(s.law(G), tg)

        def derr(g):
            v = g(G)
            return float(np.sqrt(np.mean((np.gradient(v, tg) - d0) ** 2)) / np.sqrt(np.mean(d0**2))) if np.all(np.isfinite(v)) else float("inf")

        est = {"method": f, "sieve": fit_sieve_iv(X, y, crit), "pen": phase14.fit_penalized_sieve(X, y, crit)[0],
               "kiv": fit_kiv(X, y, s.Z, seed=r["seed"]), "cf": fit_cf_spline(X, y, crit)}
        for arm in SETS:
            if arm in r["arms"]:
                est[arm] = parametrize(r["arms"][arm]["expr"], 1)
        f0f = fresh.law(fresh.X)
        out.update(error={k: err(g) for k, g in est.items()}, error_fresh={k: err(g, fresh.X, f0f) for k, g in est.items()},
                   error_deriv={k: derr(g) for k, g in est.items()})
        members = [cd["expr"] for cd in r["candidates"] if ARM_SETS["c"] & set(cd["sets"])]
        best = float("inf")
        for e in members:
            try:
                best = min(best, err(parametrize(r["fitted"][e], 1)))
            except Exception:
                continue
        out["error"]["oracle"] = best
        if dg["verdict"] == "identified":  # the stricter verdict over the whole accepted set, where the report is positive
            try:
                import phase13_fullset

                fs = phase13_fullset.work(r, False)
                out["fullset"] = dict(verdict=fs["verdict_fullset"], diameter=fs["diameter"], n_forms=fs["n_forms"], at_bound=bool(fs["at_bound"]))
            except Exception:
                out["fullset"] = dict(verdict=None, error=traceback.format_exc().strip().splitlines()[-1])
        out["secs"] = time.time() - t0
        return out
    except Exception:
        return {k: r[k] for k in ID_KEYS} | {"exception": traceback.format_exc()}


def finish(pool: ProcessPoolExecutor, marker: str) -> None:
    """Every record is on disk when this is called, so the pool is not waited for (see `phase16.finish`)."""
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {marker}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    RUNS, ARMS, _ = files(trial)
    todo_units = list(units())
    if trial:  # every 97th run of the design, on a seed that the design does not use (900 and above)
        todo_units = [dict(u, seed=u["seed"] + 400) for u in todo_units[::97]]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo_units)} runs {'in the trial' if trial else 'in the design'}", flush=True)
    fronts = {key(r): r for r in read(RUNS) if not r["errors"]}
    scored = {key(r) for r in read(ARMS) if "error" not in r}
    jobs = [u for u in todo_units if key(u) not in scored][:limit]
    to_search = deque(u for u in jobs if key(u) not in fronts)
    to_score = deque(fronts[key(u)] for u in jobs if key(u) in fronts)
    print(f"{len(to_search)} searches and {len(jobs)} scorings to do ({len(scored)} scored)", flush=True)
    t0, n_done, pending = time.time(), 0, {}
    pool = ProcessPoolExecutor(max_workers=workers)
    with RUNS.open("a") as fs, ARMS.open("a") as fa:
        while to_search or to_score or pending:
            while len(pending) < workers and (to_score or to_search):
                if to_score:
                    pending[pool.submit(score_task, to_score.popleft())] = "score"
                else:
                    pending[pool.submit(search_task, to_search.popleft())] = "search"
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                kind, out = pending.pop(fut), fut.result()
                tag = f"{out['grid']:3s} {out['setting']:7s} {out['law']:14s} seed={out['seed']}"
                if kind == "search":
                    fs.write(json.dumps(out) + "\n")
                    fs.flush()
                    if out["errors"]:
                        print(f"search  {tag} ERROR {list(out['errors'].values())[0].strip().splitlines()[-1]}", flush=True)
                    else:
                        to_score.append(out)
                else:
                    fa.write(json.dumps(out) + "\n")
                    fa.flush()
                    n_done += 1
                    el = time.time() - t0
                    msg = "ERROR " + out["error"].strip().splitlines()[-1] if "error" in out else f"{out['diagnostic']['verdict']:17s} err {out['arms']['c']['rel_error']:.3f}"
                    print(f"[{n_done}/{len(jobs)}] {tag} {msg}  {el:6.0f}s, about {el / n_done * (len(jobs) - n_done) / 60:.0f} min left", flush=True)
    finish(pool, "run done")


def analyse_all(workers: int, limit: int | None, trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    arms = {key(r): r for r in read(ARMS) if "error" not in r}
    done = {key(r) for r in read(ANALYSIS) if "exception" not in r}
    todo = [r for k, r in arms.items() if k not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to analyse ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    with ANALYSIS.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(analyse_task, r) for r in todo]), 1):
            out = fut.result()
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if "exception" in out:
                print(f"[{i}/{len(todo)}] ERROR {out['exception'].strip().splitlines()[-1]}", flush=True)
            elif i % 25 == 0:
                print(f"[{i}/{len(todo)}] {time.strftime('%H:%M:%S')}", flush=True)
    finish(pool, "analysis done")


def report(trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    rows = list({key(r): r for r in read(ANALYSIS) if "exception" not in r}.values())
    n_err = sum("exception" in r for r in read(ANALYSIS)) + sum("error" in r for r in read(ARMS))
    out: list[str] = []
    w = out.append
    E = lambda r: r["error"]["method"]  # noqa: E731
    conc = lambda r: r["verdict"] == "identified"  # noqa: E731
    amend = lambda r: conc(r) and r["check"]["dev"] <= THRESHOLD  # noqa: E731

    def pct(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    def within(rs, t):
        return sum(E(r) <= t for r in rs)

    def table(groups):
        w("| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | "
          "Within 0.2 and withheld by the check | Farther than 0.2 and withheld |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for name, rs in groups:
            if not rs:
                continue
            c = [r for r in rs if conc(r)]
            a = [r for r in c if amend(r)]
            w(f"| {name} | {len(rs)} | {len(c)} | {pct(within(c, .1), len(c))} | {pct(within(c, .2), len(c))} | {len(a)} | "
              f"{pct(within(a, .1), len(a))} | {pct(within(a, .2), len(a))} | {within(c, .2) - within(a, .2)} | "
              f"{(len(c) - within(c, .2)) - (len(a) - within(a, .2))} |")
        w("")

    ls = laws()
    fam = {law_key(l): l["family"] for l in ls}
    o = [r for r in rows if r["grid"] == "out"]
    i_ = [r for r in rows if r["grid"] == "in"]
    rep = [r for r in rows if r["grid"] == "rep"]
    by_cell = lambda rs: [(f"Cell {c}", [r for r in rs if r["setting"] == c]) for c in CELLS]  # noqa: E731
    n_design = len(list(units()))
    w("# Phase 17: the amended verdict on thirty-two new laws, with other baselines, candidate sets and a second search\n")
    w(f"{len(rows)} runs analysed of {n_design} in the design ({n_err} records with an error). Written by `experiments/phase17.py --part report`; "
      "the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample or the derivative "
      f"is named. The amended verdict is positive when the report is concordant and the control-function deviation is at most {THRESHOLD}.\n")

    w("## 1. Primary outcomes, laws outside the class\n")
    table([("All (P1)", o)])
    per = {}
    for r in o:
        if amend(r):
            per.setdefault(r["law"], []).append(E(r) <= 0.2)
    if per:
        w(f"P2. Laws with at least one amended positive verdict: {len(per)} of {len({r['law'] for r in o})}. Mean over these laws of the share within "
          f"0.2: {100 * statistics.mean(sum(v) / len(v) for v in per.values()):.1f}%. Laws with at least one amended positive verdict farther than 0.2: "
          f"{sum(not all(v) for v in per.values())}.\n")

    w("## 2. Verdicts against errors, laws outside the class\n")

    def contingency(rs):
        cats = [("Amended positive", lambda r: amend(r)), ("Positive, withheld by the check", lambda r: conc(r) and not amend(r)),
                ("Discordant", lambda r: r["verdict"] == "weakly identified"), ("Rejected", lambda r: r["verdict"] == "rejected")]
        w("| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |")
        w("|---|---|---|---|---|")
        for name, fn in cats + [("All", lambda r: True)]:
            g = [r for r in rs if fn(r)]
            w(f"| {name} | {pct(len(g), len(rs))} | {within(g, .1)} | {within(g, .2) - within(g, .1)} | {len(g) - within(g, .2)} |")
        w("")

    contingency(o)
    for c in CELLS:
        w(f"Cell {c}:\n")
        contingency([r for r in o if r["setting"] == c])

    w("## 3. By cell, by family and by law\n")
    table(by_cell(o))
    table([(f"Family {f_}", [r for r in o if fam[r["law"]] == f_]) for f_ in FAMILIES])
    table([(law_key(l), [r for r in o if r["law"] == law_key(l)]) for l in ls if l["group"] == "out"])
    hold = [r for r in o if r["setting"] in HOLDS]
    fail = [r for r in o if r["setting"] not in HOLDS]
    for name, rs in (("the condition holds", hold), ("the condition fails", fail)):
        c = [r for r in rs if conc(r) and E(r) <= 0.2]
        w(f"Where {name}: the check keeps {pct(sum(amend(r) for r in c), len(c))} of the report's positive verdicts that are within 0.2.")
    w("")

    w("## 4. The stricter verdict over the whole accepted set, laws outside the class\n")
    fsr = [r for r in o if conc(r) and r.get("fullset", {}).get("verdict")]
    fs_pos = [r for r in fsr if r["fullset"]["verdict"] == "identified"]
    fs_am = [r for r in fs_pos if amend(r)]
    w(f"Computed for {len(fsr)} of the {sum(conc(r) for r in o)} runs that the report calls concordant. Positive over the whole set: {len(fs_pos)}, "
      f"of which within 0.2: {pct(within(fs_pos, .2), len(fs_pos))}. Positive over the whole set and passing the check: {len(fs_am)}, of which within 0.2: "
      f"{pct(within(fs_am, .2), len(fs_am))}.\n")

    w("## 5. The textbook laws\n")
    table([("All", i_)] + by_cell(i_))
    c = [r for r in i_ if r["setting"] in HOLDS and conc(r)]
    w(f"Where the condition holds the check keeps {pct(sum(amend(r) for r in c), len(c))} of the report's positive verdicts.\n")

    w("## 6. The method against the baselines, laws outside the class\n")
    names = {"sieve": "cross-validated sieve", "pen": "penalized sieve", "kiv": "kernel IV", "cf": "control-function spline (assumes the condition)"}

    def q(v, p):
        v = sorted(v)
        return v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")

    for field, label in (("error", "in the sample"), ("error_fresh", "on a fresh sample"), ("error_deriv", "derivative")):
        w(f"Error {label}:\n")
        w("| Runs | N | Baseline | Method closer | Sign test over runs, p | Laws with the method closer in a majority of runs | "
          "Median: method | baseline | 90th percentile: method | baseline |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        groups = [("n = 2,000, six cells", [r for r in o if r["n"] == 2000])] + by_cell(o)
        for gname, rs in groups:
            for b in BASELINES:
                rs_b = [r for r in rs if b in r.get(field, {})]
                if not rs_b:
                    continue
                k = sum(r[field]["method"] < r[field][b] for r in rs_b)
                law_ = {}
                for r in rs_b:
                    law_.setdefault(r["law"], []).append(r[field]["method"] < r[field][b])
                maj = sum(sum(v) > len(v) / 2 for v in law_.values())
                w(f"| {gname} | {len(rs_b)} | {names[b]} | {pct(k, len(rs_b))} | {sign_test(k, len(rs_b)):.3g} | {maj} of {len(law_)} | "
                  f"{statistics.median(r[field]['method'] for r in rs_b):.3f} | {statistics.median(r[field][b] for r in rs_b):.3f} | "
                  f"{q([r[field]['method'] for r in rs_b], .9):.3f} | {q([r[field][b] for r in rs_b], .9):.3f} |")
        w("")

    w("## 7. Candidate sets, laws outside the class, cells strong and D9\n")
    set_names = {"b": "(b) templates alone", "e": "(e) distilled + templates", "a": "(a) four sources"}
    ds = [r for r in o if r["setting"] in DISTILL_CELLS]
    w("| Set | N | Method (c) closer | Set closer | Same error | Median error: (c) | set | Median on a fresh sample: (c) | set |")
    w("|---|---|---|---|---|---|---|---|---|")
    for a_ in SETS:
        rs = [r for r in ds if a_ in r["error"]]
        if rs:
            k = sum(r["error"]["method"] < r["error"][a_] - 1e-9 for r in rs)
            k2 = sum(r["error"][a_] < r["error"]["method"] - 1e-9 for r in rs)
            w(f"| {set_names[a_]} | {len(rs)} | {k} | {k2} | {len(rs) - k - k2} | {statistics.median(r['error']['method'] for r in rs):.3f} | "
              f"{statistics.median(r['error'][a_] for r in rs):.3f} | {statistics.median(r['error_fresh']['method'] for r in rs):.3f} | "
              f"{statistics.median(r['error_fresh'][a_] for r in rs):.3f} |")
    w("")
    if o:
        w(f"Smallest error among the candidates of (c), all cells: median {statistics.median(r['error']['oracle'] for r in o):.3f}, against "
          f"{statistics.median(E(r) for r in o):.3f} for the selected formula; the best candidate is within 0.2 in {pct(sum(r['error']['oracle'] <= .2 for r in o), len(o))} "
          f"of runs and within 0.1 in {pct(sum(r['error']['oracle'] <= .1 for r in o), len(o))}; the selected formula in {pct(within(o, .2), len(o))} and "
          f"{pct(within(o, .1), len(o))}.\n")

    w("## 8. The second search, laws outside the class, cell strong\n")
    first = {(r["law"], r["seed"]): r for r in o if r["setting"] == REP_CELL}
    pairs = [(first[(r["law"], r["seed"])], r) for r in rep if (r["law"], r["seed"]) in first]
    if pairs:
        dist = []
        for a_, b_ in pairs:
            s = simulate(a_["design"], a_["law"], n=a_["n"], seed=a_["seed"], **a_["params"])
            va, vb = parametrize(a_["expr"], 1)(s.X), parametrize(b_["expr"], 1)(s.X)
            dist.append(float(np.sqrt(np.mean((va - vb) ** 2)) / s.f0.std()) if np.all(np.isfinite(va)) and np.all(np.isfinite(vb)) else float("inf"))
        n_ = len(pairs)
        w(f"{n_} pairs of searches on the same sample. Same form selected: {pct(sum(a_['form'] == b_['form'] for a_, b_ in pairs), n_)}. "
          f"The two selected functions within 0.1 sd of the law's sd of each other: {pct(sum(d <= .1 for d in dist), n_)}; within 0.2: {pct(sum(d <= .2 for d in dist), n_)}; "
          f"median distance {statistics.median(dist):.3f}. Same verdict of the report: {pct(sum(a_['verdict'] == b_['verdict'] for a_, b_ in pairs), n_)}. "
          f"Same amended verdict (positive or not): {pct(sum(amend(a_) == amend(b_) for a_, b_ in pairs), n_)}. Amended positive in both: "
          f"{sum(amend(a_) and amend(b_) for a_, b_ in pairs)}, in one: {sum(amend(a_) != amend(b_) for a_, b_ in pairs)}, in neither: "
          f"{sum(not amend(a_) and not amend(b_) for a_, b_ in pairs)}. Both within 0.2 of the law: {pct(sum(E(a_) <= .2 and E(b_) <= .2 for a_, b_ in pairs), n_)}; "
          f"one of the two: {sum((E(a_) <= .2) != (E(b_) <= .2) for a_, b_ in pairs)}.\n")

    w("## 9. First-stage F by cell\n")
    w("| Cell | N | Median first-stage F |")
    w("|---|---|---|")
    for name, rs in by_cell(o):
        if rs:
            w(f"| {name} | {len(rs)} | {statistics.median(r['first_stage_F'][0] for r in rs):.0f} |")
    (OUT_DIR / ("trial/summary.md" if trial else "summary.md")).write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["laws", "run", "analyse", "report", "count"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true", help="write to phase17/trial/ (test runs, not used)")
    a = ap.parse_args()
    if a.part == "laws":
        write_laws()
    elif a.part == "count":
        us = list(units())
        print(len(us), {g: sum(u["grid"] == g for u in us) for g in ("out", "in", "rep")}, {c: sum(u["setting"] == c for u in us) for c in CELLS},
              "with a distilled front:", sum("distill" in u["gens"] for u in us))
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    else:
        report(a.trial)
