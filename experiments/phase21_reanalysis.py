"""Phase 21: a re-analysis of the records of the five evaluations (Phases 12, 14, 15, 16 and 17). NOT PRE-SPECIFIED.

    python experiments/phase21_reanalysis.py --part check                  # the paper's headline counts, asserted
    python experiments/phase21_reanalysis.py --part metrics --workers 2   # no search; resumable -> phase21/metrics.jsonl
    python experiments/phase21_reanalysis.py --part tplreport --workers 3 # no search; resumable -> phase21/tplreport.jsonl
    python experiments/phase21_reanalysis.py --part verify --limit 6      # the report of arm (c) recomputed against the records
    python experiments/phase21_reanalysis.py --part report                # -> phase21/summary.md, phase21/bylaw.md

Status. Everything in this file was written and computed after the results of the five evaluations had been read.
Nothing here is an outcome of a specification, no expectation was written down, and every output file says so in
its first lines. No search is run and no new data are drawn: the samples are those of the evaluations, regenerated
from their seeds (and, for the error on a fresh sample, the fresh samples of Phases 14 and 17, seed + 100000).
No existing file is modified; the records of the evaluations are read only.

Why. Three referee reports of the fourth round ask for analyses that the records allow: the positive verdict read
as a selective procedure, with its coverage and its risk by class of law, by cell and by law, and with the
convention for laws without a positive verdict stated; intervals that treat the law, not the run, as the unit; the
eleven templates alone, selected by the same criterion, as an estimator of its own against the method; rules that
use the formula when the amended verdict is positive and a nonparametric estimate otherwise; the two distances of
the paper (that of the report and that of the evaluations) compared on the same runs, and the error by region of
the regressor; and one table of failures.

What is computed, and the conventions (fixed here before the numbers of this file were read, but after those of
the evaluations):

- The runs. Evaluation 1 = Phase 12, the 688 runs with one regressor (the 60 runs on the two-regressor law have no
  templates, no sieve of this kind and no check, and are left out, as in the paper's counts). Evaluation 2 = Phase
  14, 708 runs. Evaluation 3 = Phase 15, 512. Evaluation 4 = Phase 16, 384. Evaluation 5 = Phase 17, 1,260 runs of
  the design; its 160 second searches (grid `rep`) are on samples already counted and enter only the table of
  failures. The method is candidate set (c) of every evaluation; "templates alone" is candidate set (b) of the same
  records: the eleven templates refitted and selected by the same criterion in the same call of `phase12.compute`.
- Accuracy. RMS(f_hat - f0)/sd(f0) over the sample, as in every evaluation, "within t" meaning <= t. A positive
  verdict of the report is `identified`. The amended verdict is positive when the report is positive and the
  control-function deviation is at most 0.10. For Evaluations 3 to 5 the deviation is that of their records. For
  Evaluations 1 and 2 it is that of `phase15/exploration.jsonl`, the exploration in which the check and its
  threshold were CHOSEN; those rows are marked "development" and are not a test of the check.
- Part `metrics` (cheap, every run): for the selected function of (c) and of (b), the error over the sample, on a
  fresh sample and of the derivative (the definitions of `phase17.analyse_task`); the distance of the report
  between the selected function and the law (the 5% largest squared differences dropped, divided by the sd of the
  selected function floored at 0.1 sd(y), which is what `identification_report` does with the selected formula as
  its reference; here the function is the selected formula at the constants of the record, not the two-step refit
  that the report uses as reference); the same with 10% dropped (the statement of the paper's equation for the
  trimmed distance, without its factor 1.03); the same two with the sd of the law; the untrimmed distance with
  the sd of the selected function; the error below the 10th percentile of x, between the 10th and the 90th, and
  above the 90th (RMS over the observations of the region, divided by the sd of the law over the whole sample);
  the control-function deviation of the selection of (b); and the distance between the selections of (c) and (b).
- Part `tplreport` (slow, every run): the identification report for templates alone, that is, the call of
  `phase12.compute` with the selection of (b) and the eleven templates as candidates. Together with the deviation
  of part `metrics` it gives the verdicts that a user of the templates alone would have been given. Part `verify`
  makes the same call for (c) and compares it with the stored record, as a test of the calling convention.
- Intervals by law (part `report`): 2,000 resamples of the laws with replacement (numpy default_rng(20261221)),
  all runs of a drawn law taken together, the statistic recomputed as a ratio of sums; the 2.5th and 97.5th
  percentiles. Resamples in which the denominator is zero are dropped and counted. Next to it, the Wilson 95%
  interval that treats runs as independent. With fewer than fifteen laws the interval by law is printed and marked
  as not informative, and the values by law are in `phase21/bylaw.md`.
- The mean over laws of a share given a positive verdict is taken over the laws that have at least one positive
  verdict; the laws that have none are counted and listed, and do not enter the mean (the convention of P2 of
  Phase 17).
- Hybrid rules, Evaluation 5 only (the only one with the baselines in its records): the formula when the amended
  verdict is positive, otherwise (a) the penalized sieve, (b) the control-function spline, (c) the cross-validated
  sieve. A second version uses the deviation alone (formula when the deviation is at most 0.10, whatever the
  report says), which is the rule one referee wrote down.

What the numbers cannot show. The hybrid rules, the comparison with templates alone and the conventions above were
chosen with the results of the five evaluations known. A rule that looks good here has been selected on these
runs and needs new laws and new samples before it is a result.
"""
from __future__ import annotations

import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase12  # noqa: E402  (each import registers the laws of its evaluation, also in the worker processes)
import phase14  # noqa: E402
import phase15  # noqa: E402
import phase16  # noqa: E402
import phase17  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase12 import read  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.identification import identification_report  # noqa: E402
from symiv.reduced_form import control_function_deviation  # noqa: E402
from symiv.templates import TEMPLATES  # noqa: E402

ROOT = Path(__file__).parent
OUT_DIR = ROOT / "phase21"
NOTE = ("NOT PRE-SPECIFIED. Computed after the results of the five evaluations had been read, from their records "
        "(`experiments/phase21_reanalysis.py`; the conventions are in the docstring of that file).")
PHASE = {1: 12, 2: 14, 3: 15, 4: 16, 5: 17}
THRESHOLD = 0.10
BOOT, BOOT_SEED, FEW_LAWS = 2000, 20261221, 15
FRESH_OFFSET = phase14.FRESH_OFFSET
TEXTBOOK = ("log", "power", "kink", "saturation")
# whether the control-function condition holds in a cell, as the specifications of Phases 15 to 17 state it
HOLDS = {3: {"strong": True, "D9": True, "het": False, "D2": False},
         4: {"strong8": True, "medium2": True, "medium8": True, "het8": False},
         5: {c: c in phase17.HOLDS for c in phase17.CELLS}}
BASELINES = {"pen": "penalized sieve", "cf": "control-function spline", "sieve": "cross-validated sieve", "kiv": "kernel IV"}
CLASS = {"textbook": "textbook laws", "held": "held-out laws", "random": "random laws of the grammar (12)",
         "out": "laws outside the class", "new": "new random laws of the grammar (30)"}


def files(trial: bool) -> tuple[Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "metrics.jsonl", d / "tplreport.jsonl"


def src(ev: int, name: str, trial: bool) -> Path:
    d = ROOT / f"phase{PHASE[ev]}"
    return (d / "trial" if trial else d) / f"{name}.jsonl"


# ------------------------------------------------------------------ the records, in one layout


def load(ev: int, trial: bool = False, keep_arms: bool = False) -> list[dict]:
    """One row per run of the evaluation, read from its records only. `uid` identifies the run in the files of
    this phase. `err` is the error of the method (c), `err_b` that of templates alone (b)."""
    arms = [r for r in read(src(ev, "arms", trial)) if "error" not in r]
    if ev == 1:
        expl = {}
        if not trial:
            for e in read(ROOT / "phase15" / "exploration.jsonl"):
                expl[(e["phase"], e["grid"], e["design"], e["law"], e["n"], e["seed"], json.dumps(e["params"], sort_keys=True))] = e["check"]
        load.expl = expl
    expl = getattr(load, "expl", None)
    if expl is None:
        load(1, False)
        expl = load.expl
    analysis = {}
    if ev > 1:
        mod = {2: phase14, 3: phase15, 4: phase16, 5: phase17}[ev]
        analysis = {mod.key(r): r for r in read(src(ev, "analysis", trial)) if "exception" not in r}
    rows = []
    for r in arms:
        if r.get("d", 1) != 1 or "c" not in r["arms"] or "b" not in r["arms"]:
            continue
        c, b = r["arms"]["c"], r["arms"]["b"]
        cell = r["design"] if ev == 1 else r["setting"] + (", n = 8,000" if ev == 2 and r["n"] == 8000 else "")
        if ev == 1:
            cls = "textbook" if r["grid"] == "fresh" else r["grid"]
            a = None
        else:
            a = analysis.get((r["grid"], r["setting"], r["law"], r["n"], r["seed"]))
            if a is None:
                continue
            cls = {"in": "textbook", "rep": "rep"}.get(r["grid"], r["grid"])
        row = dict(ev=ev, uid=f"{ev}|{r['grid']}|{cell}|{r['law']}|{r['n']}|{r['seed']}", grid=r["grid"], cls=cls, law=r["law"], cell=cell,
                   n=r["n"], seed=r["seed"], design=r["design"], params=r["params"], verdict=r["diagnostic"]["verdict"],
                   err=(a["error"]["method"] if a else c["rel_error"]), err_b=b["rel_error"], src=list(c["sets"]),
                   recovered=bool(c["recovered"]), coverage=bool(c["coverage"]), expr=c["expr"], expr_b=b["expr"], dev=None, dev_dev=False,
                   base={}, deriv={}, fresh={}, hold=HOLDS.get(ev, {}).get(r.get("setting")))
        if ev == 1:
            row["base"]["sieve"] = r["sieve"]["rel_error"]
        else:
            row["base"] = {k: v for k, v in a["error"].items() if k in BASELINES}
            row["deriv"] = dict(a.get("error_deriv", {}))
            row["fresh"] = dict(a.get("error_fresh", {}))
        if a and "check" in a:
            row["dev"] = a["check"]["dev"]
        elif ev in (1, 2):
            ch = expl.get((PHASE[ev], r["grid"], r["design"], r["law"], r["n"], r["seed"], json.dumps(r["params"], sort_keys=True)))
            if ch:
                row["dev"], row["dev_dev"] = ch["dev"], True
        if keep_arms:
            row["templates"] = [cd["expr"] for cd in r["candidates"] if "templates" in cd["sets"]]
            row["pool_c"] = [cd["expr"] for cd in r["candidates"] if phase12.ARM_SETS["c"] & set(cd["sets"])]
            row["diagnostic"] = r["diagnostic"]
        rows.append(row)
    return list({r["uid"]: r for r in rows}.values())


def main_rows(ev: int, trial: bool = False, **kw) -> list[dict]:
    """The runs of the design that the tables use: without the second searches of Phase 17."""
    return [r for r in load(ev, trial, **kw) if r["grid"] != "rep"]


pos = lambda r: r["verdict"] == "identified"  # noqa: E731
amend = lambda r: pos(r) and r["dev"] is not None and r["dev"] <= THRESHOLD  # noqa: E731


# ------------------------------------------------------------------ part check


def check() -> None:
    """The counts of the paper that this file must reproduce before anything else is read from it."""
    got = {}
    r1 = main_rows(1)
    c1 = [r for r in r1 if pos(r)]
    got["ev1 closer than sieve"] = (sum(r["err"] < r["base"]["sieve"] for r in r1), len(r1))
    got["ev1 form recovered"] = (sum(r["recovered"] for r in r1), len(r1))
    got["ev1 concordant within 0.1"] = (sum(r["err"] <= .1 for r in c1), len(c1))
    got["ev1 concordant within 0.2"] = (sum(r["err"] <= .2 for r in c1), len(c1))
    r2 = [r for r in main_rows(2) if r["cls"] == "out" and r["n"] == 2000]
    c2 = [r for r in r2 if pos(r)]
    got["ev2 closer than sieve"] = (sum(r["err"] < r["base"]["sieve"] for r in r2), len(r2))
    got["ev2 concordant within 0.1"] = (sum(r["err"] <= .1 for r in c2), len(c2))
    got["ev2 concordant within 0.2"] = (sum(r["err"] <= .2 for r in c2), len(c2))
    for ev in (3, 4, 5):
        o = [r for r in main_rows(ev) if r["cls"] == "out"]
        c, a = [r for r in o if pos(r)], [r for r in o if amend(r)]
        got[f"ev{ev} report within 0.2"] = (sum(r["err"] <= .2 for r in c), len(c))
        got[f"ev{ev} amended within 0.2"] = (sum(r["err"] <= .2 for r in a), len(a))
    o5 = [r for r in main_rows(5) if r["cls"] == "out"]
    s2, s8 = [r for r in o5 if r["n"] == 2000], [r for r in o5 if r["n"] == 8000]
    got["ev5 closer than sieve, n=2000"] = (sum(r["err"] < r["base"]["sieve"] for r in s2), len(s2))
    got["ev5 closer than sieve, n=8000"] = (sum(r["err"] < r["base"]["sieve"] for r in s8), len(s8))
    h2 = [r for r in s2 if r["hold"]]
    got["ev5 closer than cf, holds, n=2000"] = (sum(r["err"] < r["base"]["cf"] for r in h2), len(h2))
    want = {"ev1 closer than sieve": (505, 688), "ev1 form recovered": (253, 688), "ev1 concordant within 0.1": (292, 371),
            "ev1 concordant within 0.2": (352, 371), "ev2 closer than sieve": (254, 440), "ev2 concordant within 0.1": (82, 200),
            "ev2 concordant within 0.2": (161, 200), "ev3 report within 0.2": (155, 201), "ev3 amended within 0.2": (98, 101),
            "ev4 report within 0.2": (70, 96), "ev4 amended within 0.2": (50, 53), "ev5 report within 0.2": (420, 637),
            "ev5 amended within 0.2": (301, 347), "ev5 closer than sieve, n=2000": (463, 960), "ev5 closer than sieve, n=8000": (46, 160),
            "ev5 closer than cf, holds, n=2000": (5, 640)}
    bad = 0
    for k, v in want.items():
        ok = got[k] == v
        bad += not ok
        print(f"{'ok ' if ok else 'DIFFERENT'} {k}: {got[k][0]} of {got[k][1]} (paper: {v[0]} of {v[1]})")
    assert not bad, "a headline count of the paper is not reproduced"
    print("all reproduced")


# ------------------------------------------------------------------ parts metrics, tplreport, verify


def _sample(r: dict, offset: int = 0):
    return simulate(r["design"], r["law"], n=r["n"], seed=r["seed"] + offset, **r["params"])


def _measures(g, s, f0: np.ndarray, y: np.ndarray) -> dict:
    X = s.X
    v = g(X)
    if not np.all(np.isfinite(v)):
        return dict(finite=False)
    n, x = len(y), X[:, 0]
    d2 = (v - f0) ** 2
    srt = np.sort(d2)
    sd_law, sd_ref = float(f0.std()), max(float(v.std()), 0.1 * float(np.std(y)))
    k05, k10 = int(np.ceil(0.95 * n)), int(np.ceil(0.90 * n))
    q10, q90 = np.quantile(x, (0.10, 0.90))
    reg = {"low": x < q10, "mid": (x >= q10) & (x <= q90), "high": x > q90}
    return dict(finite=True, err=float(np.sqrt(d2.mean()) / sd_law), full_ref=float(np.sqrt(d2.mean()) / sd_ref),
                trim05_ref=float(np.sqrt(srt[:k05].mean()) / sd_ref), trim10_ref=float(np.sqrt(srt[:k10].mean()) / sd_ref),
                trim05_law=float(np.sqrt(srt[:k05].mean()) / sd_law), trim10_law=float(np.sqrt(srt[:k10].mean()) / sd_law),
                sd_ratio=sd_ref / sd_law, **{f"err_{k}": float(np.sqrt(d2[m].mean()) / sd_law) for k, m in reg.items()})


_TEMPLATE_FORMS = None


def metrics_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    global _TEMPLATE_FORMS
    try:
        t0 = time.time()
        if _TEMPLATE_FORMS is None:
            _TEMPLATE_FORMS = {str(parametrize(t, 1).form) for t in TEMPLATES.values()}
        s = _sample(r)
        fresh = _sample(r, FRESH_OFFSET)
        X, y = s.X, s.y
        f0, f0f = s.law(X), fresh.law(fresh.X)
        tg = np.linspace(*np.log(np.quantile(X[:, 0], (0.05, 0.95))), 200)
        G = np.exp(tg)[:, None]
        d0 = np.gradient(s.law(G), tg)
        out = dict(uid=r["uid"], ev=r["ev"])
        fs = {}
        for arm, e in (("c", r["expr"]), ("b", r["expr_b"])):
            g = fs[arm] = parametrize(e, 1)
            m = _measures(g, s, f0, y)
            vf, vg = g(fresh.X), g(G)
            m["fresh"] = float(np.sqrt(np.mean((vf - f0f) ** 2)) / f0f.std()) if np.all(np.isfinite(vf)) else float("inf")
            m["deriv"] = float(np.sqrt(np.mean((np.gradient(vg, tg) - d0) ** 2)) / np.sqrt(np.mean(d0**2))) if np.all(np.isfinite(vg)) else float("inf")
            m["form"] = str(g.form)
            m["p"] = int(g.n_constants)
            out[arm] = m
        vc, vb = fs["c"](X), fs["b"](X)
        out["dist_cb"] = float(np.sqrt(np.mean((vc - vb) ** 2)) / f0.std()) if np.all(np.isfinite(vc)) and np.all(np.isfinite(vb)) else float("inf")
        out["c_form_is_template"] = out["c"]["form"] in _TEMPLATE_FORMS
        out["check_b"] = control_function_deviation(fs["b"], X, y, s.Z)
        out["secs"] = time.time() - t0
        return out
    except Exception:
        return dict(uid=r["uid"], ev=r["ev"], exception=traceback.format_exc())


def _report(sel: str, pool: list[str], r: dict) -> dict:
    s = _sample(r)
    rep = identification_report(sel, pool, s.X, s.y, default_criterion(s), seed=r["seed"])
    in_set = [ch for ch in rep.candidates if ch.in_set]
    return dict(verdict=rep.verdict, S_selected=rep.S_selected, critical=rep.critical, max_distance=rep.max_distance, n_in_set=len(in_set),
                n_checked=len(rep.candidates), max_untrimmed=float(max((ch.distance_full for ch in in_set), default=0.0)),
                ar_reaches_bound=bool(any(not b for b in rep.ar_bounded)))


def tplreport_task(r: dict) -> dict:
    """The report of the method's code for templates alone: the selection of (b), the eleven templates as candidates
    in the order and spelling in which `phase12.compute` scored them."""
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        return dict(uid=r["uid"], ev=r["ev"], n=r["n"], **_report(r["expr_b"], r["templates"], r), secs=time.time() - t0)
    except Exception:
        return dict(uid=r["uid"], ev=r["ev"], exception=traceback.format_exc())


def verify_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    o, d = _report(r["expr"], r["pool_c"], r), r["diagnostic"]
    close = lambda a, b: a == b or abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))  # noqa: E731
    same = o["verdict"] == d["verdict"] and o["n_in_set"] == d["n_in_set"] and close(o["S_selected"], d["S_selected"]) and close(o["max_distance"], d["max_distance"])
    return dict(uid=r["uid"], same=bool(same), now=(o["verdict"], o["n_in_set"], o["S_selected"]), record=(d["verdict"], d["n_in_set"], d["S_selected"]),
                secs=time.time() - t0)


def units(evs, trial: bool) -> list[dict]:
    """Interleaved over the evaluations and ordered by seed, so that an interrupted job leaves them balanced."""
    rows = [r for ev in evs for r in main_rows(ev, trial, keep_arms=True)]
    return sorted(rows, key=lambda r: (r["seed"] % 100, r["ev"], r["uid"]))


def run(part: str, workers: int, limit: int | None, trial: bool, evs) -> None:
    METRICS, TPL = files(trial)
    path, task = (METRICS, metrics_task) if part == "metrics" else (TPL, tplreport_task)
    done = {r["uid"] for r in read(path) if "exception" not in r}
    todo = [r for r in units(evs, trial) if r["uid"] not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {part}: {len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    pool = ProcessPoolExecutor(max_workers=workers)
    with path.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(task, r) for r in todo]), 1):
            out = fut.result()
            fo.write(json.dumps(out) + "\n")
            fo.flush()
            if "exception" in out:
                print(f"[{i}/{len(todo)}] {out['uid']} ERROR {out['exception'].strip().splitlines()[-1]}", flush=True)
            elif i % 50 == 0 or i == len(todo):
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s, about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {part} done", flush=True)
    for p in list((pool._processes or {}).values()):  # as `phase16.finish`: every record is on disk
        p.kill()
    os._exit(0)


def verify(limit: int, trial: bool, evs) -> None:
    rows = units(evs, trial)
    rows = rows[:: max(1, len(rows) // limit)][:limit]
    ok = True
    for r in rows:
        o = verify_task(r)
        ok &= o["same"]
        print(f"{'same     ' if o['same'] else 'DIFFERENT'} {o['uid']}  {o['secs']:.1f}s  now {o['now']}  record {o['record']}", flush=True)
    print("all reproduced" if ok else "NOT reproduced")


# ------------------------------------------------------------------ part report: helpers


def pct(k: int, n: int, d: int = 0) -> str:
    return f"{k}/{n} ({100 * k / n:.{d}f}%)" if n else "–"


def wilson(k: int, n: int) -> str:
    if not n:
        return "–"
    z, p = 1.959964, k / n
    c, h = (p + z * z / (2 * n)) / (1 + z * z / n), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return f"{100 * max(c - h, 0):.0f}% to {100 * min(c + h, 1):.0f}%"


def q(v, p: float) -> float:
    v = sorted(v)
    return v[min(len(v) - 1, int(p * len(v)))] if v else float("nan")


def med(v) -> str:
    v = list(v)
    return f"{statistics.median(v):.3f}" if v else "–"


def by(rows, field) -> dict:
    out: dict = {}
    for r in rows:
        out.setdefault(r[field], []).append(r)
    return out


def boot_ratio(rows, num, den, mean_over_laws: bool = False) -> tuple[str, int, int]:
    """The 95% interval of sum(num)/sum(den) (or of the mean over laws of each law's ratio) when LAWS are resampled.
    Returns the interval, the number of laws and the number of resamples dropped for a zero denominator."""
    laws = by(rows, "law")
    tab = np.array([[sum(bool(num(r)) for r in rs), sum(bool(den(r)) for r in rs)] for rs in laws.values()], dtype=float)
    L = len(tab)
    rng = np.random.default_rng(BOOT_SEED)
    vals, dropped = [], 0
    for _ in range(BOOT):
        t = tab[rng.integers(0, L, L)]
        if mean_over_laws:
            t = t[t[:, 1] > 0]
            if not len(t):
                dropped += 1
                continue
            vals.append(float(np.mean(t[:, 0] / t[:, 1])))
        elif t[:, 1].sum() == 0:
            dropped += 1
        else:
            vals.append(float(t[:, 0].sum() / t[:, 1].sum()))
    if not vals:
        return "–", L, dropped
    lo, hi = np.percentile(vals, (2.5, 97.5))
    return f"{100 * lo:.0f}% to {100 * hi:.0f}%", L, dropped


def law_shares(rows, num, den) -> tuple[list[float], list[str]]:
    """Each law's share num/den over the laws with den > 0, and the names of the laws with den = 0."""
    shares, none = [], []
    for law, rs in by(rows, "law").items():
        d = [r for r in rs if den(r)]
        if d:
            shares.append(sum(bool(num(r)) for r in d) / len(d))
        else:
            none.append(law)
    return shares, none


def groups_of(ev: int, rows) -> list[tuple[str, list]]:
    """The classes of law of an evaluation, in the paper's partition."""
    out = []
    for cls in ("textbook", "held", "random", "out", "new"):
        rs = [r for r in rows if r["cls"] == cls]
        if not rs:
            continue
        if ev == 2 and cls == "out":
            out.append((CLASS[cls] + ", n = 2,000", [r for r in rs if r["n"] == 2000]))
            out.append((CLASS[cls] + ", n = 8,000", [r for r in rs if r["n"] == 8000]))
        else:
            out.append((CLASS[cls], rs))
    return out


# ------------------------------------------------------------------ part report


def report(trial: bool) -> None:
    METRICS, TPL = files(trial)
    evs = [ev for ev in PHASE if src(ev, "arms", trial).exists()]
    R = {ev: main_rows(ev, trial) for ev in evs}
    M = {r["uid"]: r for r in read(METRICS) if "exception" not in r}
    T = {r["uid"]: r for r in read(TPL) if "exception" not in r}
    out: list[str] = []
    law_out: list[str] = []
    w, wl = out.append, law_out.append
    w("# Phase 21: a re-analysis of the records of the five evaluations\n")
    w(NOTE + "\n")
    w("Evaluation 1 is Phase 12 (the runs with one regressor), 2 is Phase 14, 3 is Phase 15, 4 is Phase 16, 5 is Phase 17 (without its second "
      "searches). Errors are RMS(f_hat - f0)/sd(f0) over the sample; \"within t\" is an error of at most t. Runs read: "
      + ", ".join(f"evaluation {ev}: {len(R[ev])}" for ev in evs) + f". Records of part `metrics`: {len(M)}; of part `tplreport`: {len(T)}.\n")
    wl("# Phase 21: the tables by law\n")
    wl(NOTE + "\n")

    # ---------------------------------------------------------------- 1. selective risk and coverage
    w("## 1. The positive verdict as a selective procedure: coverage and risk\n")
    w("For each group of runs: how often a positive verdict is given (coverage); among the positive verdicts, the share within 0.2 and within 0.1, "
      "pooled over runs; the mean over laws of each law's share within 0.2, over the laws with at least one positive verdict (the number of such laws "
      "and of laws with none is given; laws with none do not enter the mean); among the runs within 0.2, the share with no positive verdict "
      "(accurate, verdict withheld); and the share of all runs with a positive verdict that is within 0.2. \"Report\" is the report alone, "
      "\"amended\" the report with the control-function check at 0.10. The amended rows of Evaluations 1 and 2 are marked *development*: the check "
      "and its threshold were chosen on those runs (`phase15/exploration.jsonl`), so they are not a test.\n")
    head = ("| Evaluation | Runs | Verdict | N | Laws | Positive (coverage) | Positive within 0.2 (pooled) | Wilson 95%, runs independent | within 0.1 | "
            "Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with every positive verdict within 0.2 | with none within 0.2 | "
            "Runs within 0.2 | of which no positive verdict | All runs: positive and within 0.2 |")
    sep = "|" + "---|" * 16

    def risk_row(ev, name, rs, verdict, fn):
        p = [r for r in rs if fn(r)]
        acc = [r for r in rs if r["err"] <= .2]
        shares, none = law_shares(rs, lambda r: r["err"] <= .2, fn)
        nlaw = len(by(rs, "law"))
        return (f"| {ev} | {name} | {verdict} | {len(rs)} | {nlaw} | {pct(len(p), len(rs))} | {pct(sum(r['err'] <= .2 for r in p), len(p))} | "
                f"{wilson(sum(r['err'] <= .2 for r in p), len(p))} | {pct(sum(r['err'] <= .1 for r in p), len(p))} | {len(shares)} of {nlaw} | "
                f"{(f'{100 * statistics.mean(shares):.1f}%' if shares else '–')} | {sum(s == 1 for s in shares)} | {sum(s == 0 for s in shares)} | "
                f"{pct(len(acc), len(rs))} | {pct(sum(not fn(r) for r in acc), len(acc))} | {pct(sum(fn(r) and r['err'] <= .2 for r in rs), len(rs))} |")

    def verdicts_of(rs):
        v = [("report", pos)]
        if rs and all(r["dev"] is not None for r in rs):
            v.append(("amended (development)" if any(r["dev_dev"] for r in rs) else "amended", amend))
        return v

    w("### 1.1 By class of law\n")
    w(head)
    w(sep)
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            for verdict, fn in verdicts_of(rs):
                w(risk_row(ev, name, rs, verdict, fn))
    w("")
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            for verdict, fn in verdicts_of(rs):
                _, none = law_shares(rs, lambda r: r["err"] <= .2, fn)
                if none:
                    w(f"- Evaluation {ev}, {name}, {verdict}: laws with no positive verdict ({len(none)}): {', '.join(sorted(none))}.")
    w("")
    w("### 1.2 By cell\n")
    w(head.replace("| Runs |", "| Runs, cell |"))
    w(sep)
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            for cell, rc in by(rs, "cell").items():
                for verdict, fn in verdicts_of(rc):
                    w(risk_row(ev, f"{name}; {cell}", rc, verdict, fn))
    w("")
    w("### 1.3 By law\n")
    w("In `phase21/bylaw.md`, section 1: for every law of every evaluation, the runs, the positive verdicts of the report and of the amended verdict "
      "with those within 0.1 and 0.2, and the runs within 0.2 whatever the verdict.\n")
    wl("## 1. Verdicts and errors by law\n")
    wl("| Evaluation | Class | Law | N | Within 0.2 | Report positive | of which within 0.1 | within 0.2 | Amended positive | of which within 0.1 | within 0.2 | "
       "Within 0.2 with no amended positive verdict | Median error: method | templates alone |")
    wl("|" + "---|" * 14)
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            for law, rl in by(rs, "law").items():
                p = [r for r in rl if pos(r)]
                has = all(r["dev"] is not None for r in rl)
                a = [r for r in rl if amend(r)] if has else []
                acc = [r for r in rl if r["err"] <= .2]
                dash = lambda s: s if has else "–"  # noqa: E731
                wl(f"| {ev} | {name} | {law} | {len(rl)} | {len(acc)} | {len(p)} | {sum(r['err'] <= .1 for r in p)} | {sum(r['err'] <= .2 for r in p)} | "
                   f"{dash(str(len(a)) + (' (development)' if has and rl[0]['dev_dev'] else ''))} | {dash(str(sum(r['err'] <= .1 for r in a)))} | "
                   f"{dash(str(sum(r['err'] <= .2 for r in a)))} | {dash(str(sum(not amend(r) for r in acc)))} | {med(r['err'] for r in rl)} | {med(r['err_b'] for r in rl)} |")
    wl("")

    # ---------------------------------------------------------------- 2. intervals by law
    w("## 2. Intervals that resample laws\n")
    w(f"For each headline comparison: the count, the Wilson 95% interval that treats runs as independent, and the 2.5th to 97.5th percentiles over {BOOT:,} "
      f"resamples of the laws with replacement (seed {BOOT_SEED}; all runs of a drawn law are taken together). With fewer than {FEW_LAWS} laws the interval "
      "by law rests on too few units to be informative; it is printed and marked, and the values by law are in `phase21/bylaw.md`, section 2. "
      "The laws of an evaluation were not drawn from one population (the textbook laws and the laws fixed by hand were chosen, the others drawn from "
      "families), so the interval by law describes the spread across the laws used, not a population of laws.\n")
    w("| Evaluation | Comparison | Count | Runs independent | Laws | Laws resampled | Note |")
    w("|---|---|---|---|---|---|---|")
    wl("## 2. The headline comparisons by law\n")
    wl("Each cell is numerator/denominator for the law.\n")
    comps = []

    def comp(ev, name, rs, num, den=lambda r: True, mean_over_laws=False):
        comps.append((ev, name, rs, num, den))
        k, n_ = sum(bool(num(r)) for r in rs if den(r)), sum(bool(den(r)) for r in rs)
        iv, L, dropped = boot_ratio(rs, lambda r: den(r) and num(r), den, mean_over_laws)
        note = []
        if L < FEW_LAWS:
            note.append(f"{L} laws: not informative")
        if dropped:
            note.append(f"{dropped} resamples without a denominator dropped")
        if mean_over_laws:
            shares, none = law_shares(rs, num, den)
            count = f"mean over {len(shares)} laws: {100 * statistics.mean(shares):.1f}%" if shares else "–"
            indep = "–"
        else:
            count, indep = pct(k, n_, 1), wilson(k, n_)
        w(f"| {ev} | {name} | {count} | {indep} | {L} | {iv} | {'; '.join(note)} |")

    closer = lambda b: (lambda r: r["err"] < r["base"][b])  # noqa: E731
    w02, w01 = (lambda r: r["err"] <= .2), (lambda r: r["err"] <= .1)
    if 1 in R:
        rs = R[1]
        comp(1, "formula closer than the sieve, all one-regressor runs", rs, closer("sieve"))
        for name, g in groups_of(1, rs):
            comp(1, f"formula closer than the sieve, {name}", g, closer("sieve"))
        comp(1, "form recovered", rs, lambda r: r["recovered"])
        comp(1, "report positive: within 0.1", rs, w01, pos)
        comp(1, "report positive: within 0.2", rs, w02, pos)
    if 2 in R:
        rs = [r for r in R[2] if r["cls"] == "out" and r["n"] == 2000]
        comp(2, "formula closer than the sieve, laws outside the class, n = 2,000", rs, closer("sieve"))
        comp(2, "formula closer than the penalized sieve, same runs", rs, closer("pen"))
        comp(2, "report positive: within 0.1", rs, w01, pos)
        comp(2, "report positive: within 0.2", rs, w02, pos)
    for ev in (3, 4, 5):
        if ev not in R:
            continue
        rs = [r for r in R[ev] if r["cls"] == "out"]
        comp(ev, "report positive: within 0.2, laws outside the class", rs, w02, pos)
        comp(ev, "amended positive: within 0.2", rs, w02, amend)
        comp(ev, "amended positive: within 0.2, mean over laws (P2 of Phase 17)", rs, w02, amend, mean_over_laws=True)
        comp(ev, "amended positive verdict given", rs, amend)
        comp(ev, "right positive verdicts of the report that the check keeps", rs, amend, lambda r: pos(r) and r["err"] <= .2)
        if ev < 5:
            comp(ev, "formula closer than the sieve", rs, closer("sieve"))
        else:
            for label, g in (("n = 2,000", [r for r in rs if r["n"] == 2000]), ("n = 8,000", [r for r in rs if r["n"] == 8000]),
                             ("n = 2,000, the condition holds", [r for r in rs if r["n"] == 2000 and r["hold"]]),
                             ("n = 2,000, the condition fails", [r for r in rs if r["n"] == 2000 and not r["hold"]])):
                for b, bname in BASELINES.items():
                    comp(5, f"formula closer than the {bname}, {label}", g, closer(b))
    for ev in evs:  # the comparison of section 3, with its interval
        for name, g in groups_of(ev, R[ev]):
            comp(ev, f"method closer than templates alone (by more than 1e-9), {name}", g, lambda r: r["err"] < r["err_b"] - 1e-9)
            comp(ev, f"templates alone closer than the method, {name}", g, lambda r: r["err_b"] < r["err"] - 1e-9)
    w("")
    for ev, name, rs, num, den in comps:
        cells = [f"{law}: {sum(bool(num(r)) for r in rl if den(r))}/{sum(bool(den(r)) for r in rl)}" for law, rl in by(rs, "law").items()]
        wl(f"- Evaluation {ev}, {name}. " + "; ".join(cells) + ".")
    wl("")

    # ---------------------------------------------------------------- 3. templates alone
    w("## 3. The eleven templates alone as an estimator\n")
    w("Templates alone is candidate set (b) of the records: the eleven templates refitted by GMM with the pilot weight and one selected by the same "
      "criterion, in the same call that scored the method's candidates, so the two selections share the sample, the weight and the starting values. "
      "\"Method closer\" and \"templates closer\" need a difference of more than 1e-9 in the error; otherwise the two selections are the same function "
      "(\"same\"). \"Selected from the search\" counts the runs in which the method's selected candidate was proposed by the search and not by the "
      "template list (the record's `sets`); a formula of the search can still have the form of a template, which the next column counts where part "
      "`metrics` has been run (the canonical form of the selected formula is one of the eleven template forms).\n")
    w("### 3.1 Error over the sample (from the records of the evaluations)\n")
    w("| Evaluation | Runs | N | Selected from the search | Method closer | Templates closer | Same | Laws: method closer in a majority of runs | templates closer in a majority | "
      "Median error: method | templates | 90th percentile: method | templates | Within 0.2: method | templates | Within 0.1: method | templates | "
      "Closer than the sieve: method | templates |")
    w("|" + "---|" * 19)

    def tpl_row(ev, name, rs):
        k = sum(r["err"] < r["err_b"] - 1e-9 for r in rs)
        k2 = sum(r["err_b"] < r["err"] - 1e-9 for r in rs)
        laws = by(rs, "law")
        maj = sum(sum(r["err"] < r["err_b"] - 1e-9 for r in rl) > len(rl) / 2 for rl in laws.values())
        maj2 = sum(sum(r["err_b"] < r["err"] - 1e-9 for r in rl) > len(rl) / 2 for rl in laws.values())
        sv = [r for r in rs if "sieve" in r["base"]]
        return (f"| {ev} | {name} | {len(rs)} | {pct(sum('templates' not in r['src'] for r in rs), len(rs))} | {pct(k, len(rs))} | {pct(k2, len(rs))} | {len(rs) - k - k2} | "
                f"{maj} of {len(laws)} | {maj2} of {len(laws)} | {med(r['err'] for r in rs)} | {med(r['err_b'] for r in rs)} | "
                f"{q([r['err'] for r in rs], .9):.3f} | {q([r['err_b'] for r in rs], .9):.3f} | {pct(sum(r['err'] <= .2 for r in rs), len(rs))} | "
                f"{pct(sum(r['err_b'] <= .2 for r in rs), len(rs))} | {pct(sum(r['err'] <= .1 for r in rs), len(rs))} | {pct(sum(r['err_b'] <= .1 for r in rs), len(rs))} | "
                f"{pct(sum(r['err'] < r['base']['sieve'] for r in sv), len(sv))} | {pct(sum(r['err_b'] < r['base']['sieve'] for r in sv), len(sv))} |")

    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            w(tpl_row(ev, name, rs))
    w("")
    w("By cell:\n")
    w("| Evaluation | Runs, cell | N | Selected from the search | Method closer | Templates closer | Same | Median error: method | templates | Within 0.2: method | templates | "
      "Closer than the sieve: method | templates |")
    w("|" + "---|" * 13)
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            for cell, rc in by(rs, "cell").items():
                k = sum(r["err"] < r["err_b"] - 1e-9 for r in rc)
                k2 = sum(r["err_b"] < r["err"] - 1e-9 for r in rc)
                w(f"| {ev} | {name}; {cell} | {len(rc)} | {pct(sum('templates' not in r['src'] for r in rc), len(rc))} | {pct(k, len(rc))} | {pct(k2, len(rc))} | "
                  f"{len(rc) - k - k2} | {med(r['err'] for r in rc)} | {med(r['err_b'] for r in rc)} | {pct(sum(r['err'] <= .2 for r in rc), len(rc))} | "
                  f"{pct(sum(r['err_b'] <= .2 for r in rc), len(rc))} | {pct(sum(r['err'] < r['base']['sieve'] for r in rc), len(rc))} | "
                  f"{pct(sum(r['err_b'] < r['base']['sieve'] for r in rc), len(rc))} |")
    w("")
    w("The size of the difference, error of templates alone minus error of the method, over the runs in which the two selections differ:\n")
    w("| Evaluation | Runs | Selections differ | Median difference | 10th percentile | 90th percentile | Method better by more than 0.05 | Templates better by more than 0.05 | "
      "Method within 0.2 and templates not | Templates within 0.2 and method not |")
    w("|" + "---|" * 10)
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            df = [r["err_b"] - r["err"] for r in rs if abs(r["err_b"] - r["err"]) > 1e-9 and math.isfinite(r["err_b"]) and math.isfinite(r["err"])]
            w(f"| {ev} | {name} | {pct(len(df), len(rs))} | {med(df)} | {q(df, .1):.3f} | {q(df, .9):.3f} | {sum(d > .05 for d in df)} | {sum(d < -.05 for d in df)} | "
              f"{sum(r['err'] <= .2 < r['err_b'] for r in rs)} | {sum(r['err_b'] <= .2 < r['err'] for r in rs)} |")
    w("")
    w("Cost, from the records (seconds per run on the machine of the evaluations, which ran several jobs at once): the search that templates alone do not "
      "need, and the refit and scoring of all candidates of the run (the six candidate sets of Evaluation 1, the front and the templates elsewhere), of "
      "which the eleven templates are a part that the records do not time separately.\n")
    w("| Evaluation | n | Runs | Search, median | 90th percentile | Refit and scoring of all candidates, median | Report of the method, median |")
    w("|---|---|---|---|---|---|---|")
    for ev in evs:
        ar = [r for r in read(src(ev, "arms", trial)) if "error" not in r and r.get("d", 1) == 1]
        for n_ in sorted({r["n"] for r in ar}):
            g = [r for r in ar if r["n"] == n_]
            st_ = [r["times"]["plain"] for r in g if r.get("times") and "plain" in r["times"]]
            w(f"| {ev} | {n_:,} | {len(g)} | {med(st_)[:-4] if st_ else '–'} | {q(st_, .9):.0f} | {statistics.median(r['secs']['score'] for r in g):.0f} | "
              f"{statistics.median(r['secs']['S'] for r in g):.0f} |")
    w("")
    wl("## 3. The method against templates alone, by law\n")
    wl("| Evaluation | Class | Law | N | Selected from the search | Method closer | Templates closer | Same | Median error: method | templates | Within 0.2: method | templates |")
    wl("|" + "---|" * 12)
    for ev in evs:
        for name, rs in groups_of(ev, R[ev]):
            for law, rl in by(rs, "law").items():
                k = sum(r["err"] < r["err_b"] - 1e-9 for r in rl)
                k2 = sum(r["err_b"] < r["err"] - 1e-9 for r in rl)
                wl(f"| {ev} | {name} | {law} | {len(rl)} | {sum('templates' not in r['src'] for r in rl)} | {k} | {k2} | {len(rl) - k - k2} | {med(r['err'] for r in rl)} | "
                   f"{med(r['err_b'] for r in rl)} | {sum(r['err'] <= .2 for r in rl)} | {sum(r['err_b'] <= .2 for r in rl)} |")
    wl("")

    if M:
        w("### 3.2 Fresh sample, derivative and form (part `metrics`)\n")
        w("The error on a fresh sample of the design (seed + 100000) and of the derivative with respect to log x on 200 points between the 5th and 95th "
          "percentiles, RMS(f_hat' - f0')/RMS(f0'), recomputed here for both selections with one code path for all five evaluations. \"Functions within "
          "0.05\" counts the runs in which the two selected functions are within 0.05 sd of the law of each other.\n")
        w("| Evaluation | Runs | N with a record | Method's form is a template form | Functions within 0.01 | within 0.05 | Fresh sample, median: method | templates | "
          "method closer | templates closer | Derivative, median: method | templates | method closer | templates closer |")
        w("|" + "---|" * 14)
        for ev in evs:
            for name, rs in groups_of(ev, R[ev]):
                ms = [M[r["uid"]] for r in rs if r["uid"] in M]
                ok = [m for m in ms if m["c"]["finite"] and m["b"]["finite"]]
                if not ms:
                    continue
                w(f"| {ev} | {name} | {len(ms)} of {len(rs)} | {pct(sum(m['c_form_is_template'] for m in ms), len(ms))} | {pct(sum(m['dist_cb'] <= .01 for m in ms), len(ms))} | "
                  f"{pct(sum(m['dist_cb'] <= .05 for m in ms), len(ms))} | {med(m['c']['fresh'] for m in ok)} | {med(m['b']['fresh'] for m in ok)} | "
                  f"{pct(sum(m['c']['fresh'] < m['b']['fresh'] - 1e-9 for m in ok), len(ok))} | {pct(sum(m['b']['fresh'] < m['c']['fresh'] - 1e-9 for m in ok), len(ok))} | "
                  f"{med(m['c']['deriv'] for m in ok)} | {med(m['b']['deriv'] for m in ok)} | "
                  f"{pct(sum(m['c']['deriv'] < m['b']['deriv'] - 1e-9 for m in ok), len(ok))} | {pct(sum(m['b']['deriv'] < m['c']['deriv'] - 1e-9 for m in ok), len(ok))} |")
        w("")
    w("### 3.3 The verdicts of templates alone (parts `tplreport` and `metrics`)\n")
    if T:
        w("The report computed for templates alone (the selection of (b), the eleven templates as candidates, the code and defaults of the method) and the "
          "control-function deviation of that selection. A row is printed for the runs that have both records; where that is not every run of the group, "
          "the method's columns are restricted to the same runs.\n")
        w("| Evaluation | Runs | N with records | Report positive: method | within 0.2 | templates | within 0.2 | Amended positive: method | within 0.2 | templates | within 0.2 | "
          "Mean over laws, amended within 0.2: method | templates | All runs, amended positive and within 0.2: method | templates |")
        w("|" + "---|" * 15)
        for ev in evs:
            for name, rs in groups_of(ev, R[ev]):
                both = [r for r in rs if r["uid"] in T and r["uid"] in M]
                if not both:
                    continue
                tpos = lambda r: T[r["uid"]]["verdict"] == "identified"  # noqa: E731
                tam = lambda r: tpos(r) and M[r["uid"]]["check_b"]["dev"] <= THRESHOLD  # noqa: E731
                eb = lambda r: r["err_b"] <= .2  # noqa: E731
                p_c, p_b = [r for r in both if pos(r)], [r for r in both if tpos(r)]
                has = all(r["dev"] is not None for r in both)
                a_c, a_b = [r for r in both if amend(r)] if has else [], [r for r in both if tam(r)]
                sc, _ = law_shares(both, w02, amend) if has else ([], [])
                sb, _ = law_shares(both, eb, tam)
                mean = lambda s: f"{100 * statistics.mean(s):.1f}% ({len(s)} laws)" if s else "–"  # noqa: E731
                tag = " (development)" if has and any(r["dev_dev"] for r in both) else ""
                w(f"| {ev} | {name} | {len(both)} of {len(rs)} | {len(p_c)} | {pct(sum(map(w02, p_c)), len(p_c))} | {len(p_b)} | {pct(sum(map(eb, p_b)), len(p_b))} | "
                  f"{(str(len(a_c)) + tag) if has else '–'} | {pct(sum(map(w02, a_c)), len(a_c)) if has else '–'} | {len(a_b)}{tag if not has else ''} | {pct(sum(map(eb, a_b)), len(a_b))} | "
                  f"{mean(sc)} | {mean(sb)} | {pct(sum(map(w02, a_c)), len(both)) if has else '–'} | {pct(sum(map(eb, a_b)), len(both))} |")
        w("")
        secs = {}
        for t in T.values():
            secs.setdefault(t["n"], []).append(t["secs"])
        w("Time of the report for templates alone, seconds per run: " + "; ".join(f"n = {n_:,}: median {statistics.median(v):.1f}, 90th percentile {q(v, .9):.1f} ({len(v)} runs)"
                                                                                  for n_, v in sorted(secs.items())) + ".\n")
    else:
        w("Part `tplreport` has not been run: no record. The deviation of the template selection is in the records of part `metrics`; the report is not.\n")

    # ---------------------------------------------------------------- 4. hybrids
    if 5 in R:
        o5 = [r for r in R[5] if r["cls"] == "out"]
        w("## 4. Hybrid rules on the records of Evaluation 5 (laws outside the class)\n")
        w("A hybrid returns the selected formula when the amended verdict is positive and a fallback estimate otherwise. The table gives the error of each "
          "rule over the sample. \"Formula always\" is the method; \"X always\" is the fallback used in every run. The second block uses the deviation "
          "alone (the formula when the deviation is at most 0.10, whatever the report says). These rules were written after the results of Evaluation 5 "
          "were known and are evaluated on the runs that suggested them.\n")

        def hyb_table(rule, rule_name):
            w(f"Switch: {rule_name}.\n")
            w("| Runs | N | Formula used | Estimate | Median error | Mean | 90th percentile | Within 0.2 | Within 0.1 | Closer than the formula always | Farther | Same | "
              "Closer than its fallback always | Farther | Same |")
            w("|" + "---|" * 15)
            cells = [("All cells", o5), ("n = 2,000, the condition holds (strong, D9, D7, D8)", [r for r in o5 if r["n"] == 2000 and r["hold"]]),
                     ("n = 2,000, the condition fails (het, D2)", [r for r in o5 if r["n"] == 2000 and not r["hold"]]),
                     ("n = 8,000, the condition holds (strong8)", [r for r in o5 if r["n"] == 8000]),
                     ("n = 2,000, six cells", [r for r in o5 if r["n"] == 2000])] + [(f"Cell {c}", [r for r in o5 if r["cell"] == c]) for c in phase17.CELLS]
            for cname, rs in cells:
                if not rs:
                    continue
                used = sum(bool(rule(r)) for r in rs)

                def line(label, e, ref=None):
                    v = [e(r) for r in rs]
                    cmp_f = [(e(r), r["err"]) for r in rs]
                    c1 = f"{sum(a < b - 1e-9 for a, b in cmp_f)} | {sum(a > b + 1e-9 for a, b in cmp_f)} | {sum(abs(a - b) <= 1e-9 for a, b in cmp_f)}"
                    if ref is None:
                        c2 = "– | – | –"
                    else:
                        cmp_b = [(e(r), r["base"][ref]) for r in rs]
                        c2 = f"{sum(a < b - 1e-9 for a, b in cmp_b)} | {sum(a > b + 1e-9 for a, b in cmp_b)} | {sum(abs(a - b) <= 1e-9 for a, b in cmp_b)}"
                    fin = [x for x in v if math.isfinite(x)]
                    w(f"| {cname} | {len(rs)} | {pct(used, len(rs))} | {label} | {statistics.median(v):.3f} | {statistics.mean(fin):.3f}{'' if len(fin) == len(v) else f' ({len(v) - len(fin)} not finite left out)'} | "
                      f"{q(v, .9):.3f} | {pct(sum(x <= .2 for x in v), len(v))} | {pct(sum(x <= .1 for x in v), len(v))} | {c1} | {c2} |")

                line("formula always", lambda r: r["err"])
                for b in ("pen", "cf", "sieve"):
                    line(f"{BASELINES[b]} always", lambda r, b=b: r["base"][b])
                    line(f"hybrid: formula, else {BASELINES[b]}", lambda r, b=b: r["err"] if rule(r) else r["base"][b], b)
            w("")

        hyb_table(amend, "the amended verdict is positive (report concordant and deviation at most 0.10)")
        hyb_table(lambda r: r["dev"] <= THRESHOLD, "the deviation is at most 0.10, whatever the report says")
        w("The same on a fresh sample and for the derivative, switch on the amended verdict, all cells and by condition:\n")
        w("| Runs | N | Estimate | Fresh sample: median | 90th percentile | within 0.2 | Derivative: median | 90th percentile |")
        w("|" + "---|" * 8)
        for cname, rs in (("All cells", o5), ("The condition holds", [r for r in o5 if r["hold"]]), ("The condition fails", [r for r in o5 if not r["hold"]])):
            est = [("formula always", lambda r, f: r[f]["method"])]
            for b in ("pen", "cf", "sieve"):
                est.append((f"{BASELINES[b]} always", lambda r, f, b=b: r[f][b]))
                est.append((f"hybrid: formula, else {BASELINES[b]}", lambda r, f, b=b: r[f]["method"] if amend(r) else r[f][b]))
            for label, e in est:
                vf, vd = [e(r, "fresh") for r in rs], [e(r, "deriv") for r in rs]
                w(f"| {cname} | {len(rs)} | {label} | {statistics.median(vf):.3f} | {q(vf, .9):.3f} | {pct(sum(x <= .2 for x in vf), len(vf))} | {statistics.median(vd):.3f} | {q(vd, .9):.3f} |")
        w("")
        w("Where the formula is used and where it is not (switch on the amended verdict), error over the sample:\n")
        w("| Runs | Amended verdict | N | Formula within 0.2 | Median error: formula | penalized sieve | control-function spline | cross-validated sieve | "
          "Formula closer than: penalized sieve | control-function spline | cross-validated sieve |")
        w("|" + "---|" * 11)
        for cname, rs in (("All cells", o5), ("The condition holds", [r for r in o5 if r["hold"]]), ("The condition fails", [r for r in o5 if not r["hold"]])):
            for vname, g in (("positive", [r for r in rs if amend(r)]), ("not positive", [r for r in rs if not amend(r)]),
                             ("not positive: report positive, withheld by the check", [r for r in rs if pos(r) and not amend(r)]),
                             ("not positive: report discordant", [r for r in rs if r["verdict"] == "weakly identified"]),
                             ("not positive: selected formula rejected", [r for r in rs if r["verdict"] == "rejected"])):
                w(f"| {cname} | {vname} | {len(g)} | {pct(sum(r['err'] <= .2 for r in g), len(g))} | {med(r['err'] for r in g)} | {med(r['base']['pen'] for r in g)} | "
                  f"{med(r['base']['cf'] for r in g)} | {med(r['base']['sieve'] for r in g)} | " + " | ".join(pct(sum(r["err"] < r["base"][b] for r in g), len(g)) for b in ("pen", "cf", "sieve")) + " |")
        w("")

    # ---------------------------------------------------------------- 5. metrics
    if M:
        w("## 5. The distance of the report and the accuracy measure of the evaluations\n")
        w("For the selected function f_hat of the method against the law f0, on the sample of the run. A: the accuracy measure of the evaluations, "
          "RMS(f_hat - f0)/sd(f0), no trimming. B: the report's distance applied to the pair (f_hat, f0): the 5% largest squared differences dropped, divided "
          "by the sd of f_hat over the sample floored at 0.1 sd(y). C: as B with 10% dropped, the distance in the statement that the verdict carries in the "
          "theory (its factor 1.03 on the threshold is not applied). B' and C' use the sd of the law in place of that of f_hat, to separate the trimming from "
          "the normalization. The function is the selected formula at the constants of the record; the report's reference is a two-step refit of the same "
          "form, which can differ slightly. \"Disagree at 0.2\" counts the runs in which one measure is at most 0.2 and the other is not; since trimming "
          "can only lower a distance, nearly all disagreements are runs that the trimmed measure calls within 0.2 and the untrimmed does not.\n")
        w("| Evaluation | Runs | N | A within 0.2 | B within 0.2 | A and B disagree | B within, A not | A within, B not | C within 0.2 | A and C disagree | C within, A not | "
          "A within, C not | B' within 0.2 (5%, sd of the law) | C' within 0.2 (10%, sd of the law) | Median A | B | C | Median sd(f_hat)/sd(f0) |")
        w("|" + "---|" * 18)

        def metric_row(ev, name, rs):
            ms = [M[r["uid"]]["c"] for r in rs if r["uid"] in M]
            n_inf = sum(not m["finite"] for m in ms)
            ms = [m for m in ms if m["finite"]]
            if not ms:
                return
            A = lambda m: m["err"] <= .2  # noqa: E731
            B = lambda m: m["trim05_ref"] <= .2  # noqa: E731
            C = lambda m: m["trim10_ref"] <= .2  # noqa: E731
            w(f"| {ev} | {name} | {len(ms)}{f' ({n_inf} not finite left out)' if n_inf else ''} | {pct(sum(map(A, ms)), len(ms))} | {pct(sum(map(B, ms)), len(ms))} | "
              f"{pct(sum(A(m) != B(m) for m in ms), len(ms))} | {sum(B(m) and not A(m) for m in ms)} | {sum(A(m) and not B(m) for m in ms)} | {pct(sum(map(C, ms)), len(ms))} | "
              f"{pct(sum(A(m) != C(m) for m in ms), len(ms))} | {sum(C(m) and not A(m) for m in ms)} | {sum(A(m) and not C(m) for m in ms)} | "
              f"{pct(sum(m['trim05_law'] <= .2 for m in ms), len(ms))} | {pct(sum(m['trim10_law'] <= .2 for m in ms), len(ms))} | {med(m['err'] for m in ms)} | "
              f"{med(m['trim05_ref'] for m in ms)} | {med(m['trim10_ref'] for m in ms)} | {med(m['sd_ratio'] for m in ms)} |")

        for ev in evs:
            for name, rs in groups_of(ev, R[ev]):
                metric_row(ev, name, rs)
        if 5 in R:
            o5 = [r for r in R[5] if r["cls"] == "out"]
            for c in phase17.CELLS:
                metric_row(5, f"laws outside the class; cell {c}", [r for r in o5 if r["cell"] == c])
            metric_row(5, "laws outside the class; report positive", [r for r in o5 if pos(r)])
            metric_row(5, "laws outside the class; amended positive", [r for r in o5 if amend(r)])
        w("")
        w("The positive verdicts recounted with each measure of \"right\" (the verdict is unchanged; only the yardstick for the selected function changes):\n")
        w("| Evaluation | Runs | Verdict | Positive | Right by A (untrimmed, sd of the law) | by B (5%, sd of f_hat) | by C (10%, sd of f_hat) |")
        w("|" + "---|" * 7)
        for ev in evs:
            for name, rs in groups_of(ev, R[ev]):
                for verdict, fn in verdicts_of(rs):
                    ms = [M[r["uid"]]["c"] for r in rs if r["uid"] in M and fn(r) and M[r["uid"]]["c"]["finite"]]
                    if ms:
                        w(f"| {ev} | {name} | {verdict} | {len(ms)} | {pct(sum(m['err'] <= .2 for m in ms), len(ms))} | {pct(sum(m['trim05_ref'] <= .2 for m in ms), len(ms))} | "
                          f"{pct(sum(m['trim10_ref'] <= .2 for m in ms), len(ms))} |")
        w("")
        w("### 5.1 The error by region of the regressor\n")
        w("RMS(f_hat - f0) over the observations with x below the 10th percentile of the sample, between the 10th and the 90th, and above the 90th, each "
          "divided by the sd of the law over the whole sample (so the three are on the scale of A, and A squared is 0.1, 0.8 and 0.1 times their squares, summed).\n")
        w("| Evaluation | Runs | N | Median error: whole sample | below the 10th percentile | 10th to 90th | above the 90th | Within 0.2: whole sample | below the 10th | "
          "10th to 90th | above the 90th | Within 0.2 between the 10th and 90th but not on the whole sample | Largest of the three regions: below | middle | above |")
        w("|" + "---|" * 15)

        def region_row(ev, name, rs):
            ms = [M[r["uid"]]["c"] for r in rs if r["uid"] in M and M[r["uid"]]["c"]["finite"]]
            if not ms:
                return
            big = [max(("low", "mid", "high"), key=lambda k: m[f"err_{k}"]) for m in ms]
            w(f"| {ev} | {name} | {len(ms)} | {med(m['err'] for m in ms)} | {med(m['err_low'] for m in ms)} | {med(m['err_mid'] for m in ms)} | {med(m['err_high'] for m in ms)} | "
              f"{pct(sum(m['err'] <= .2 for m in ms), len(ms))} | {pct(sum(m['err_low'] <= .2 for m in ms), len(ms))} | {pct(sum(m['err_mid'] <= .2 for m in ms), len(ms))} | "
              f"{pct(sum(m['err_high'] <= .2 for m in ms), len(ms))} | {sum(m['err_mid'] <= .2 < m['err'] for m in ms)} | {big.count('low')} | {big.count('mid')} | {big.count('high')} |")

        for ev in evs:
            for name, rs in groups_of(ev, R[ev]):
                region_row(ev, name, rs)
        if 5 in R:
            o5 = [r for r in R[5] if r["cls"] == "out"]
            for fam in phase17.FAMILIES:
                region_row(5, f"laws outside the class; family {fam}", [r for r in o5 if r["law"].startswith("p17_" + fam)])
            region_row(5, "laws outside the class; report positive", [r for r in o5 if pos(r)])
            region_row(5, "laws outside the class; amended positive", [r for r in o5 if amend(r)])
            region_row(5, "laws outside the class; amended positive and farther than 0.2", [r for r in o5 if amend(r) and r["err"] > .2])
        w("")

    # ---------------------------------------------------------------- 7. failures
    w("## 7. Failures that the records show\n")
    w("Counted from the records of each evaluation, all runs included (for Evaluation 1 the 60 runs with two regressors, for Evaluation 5 the 160 second "
      "searches). A search or a scoring that fails is written to the record with its error and is tried again when the job is resumed, so a failure that "
      "was later repaired still shows as a record with an error.\n")
    w("| Evaluation (phase) | Search records | with an error | Scoring records | with an error | Analysis records | with an exception | Candidates scored | "
      "with a J that is not finite (refit failed or formula undefined) | Runs with at least one such candidate | Selected formula not finite on the sample | "
      "on the extrapolation grid | on the fresh sample | Errors of the other estimates not finite (baselines and other candidate sets; sample, fresh sample, "
      "derivative) | Check not computable (deviation not finite) | Whole-set verdict failed |")
    w("|" + "---|" * 16)
    bad_exprs: dict = {}
    for ev in evs:
        runs_, arms_ = read(src(ev, "runs", trial)), read(src(ev, "arms", trial))
        an = read(src(ev, "analysis", trial)) if ev > 1 else []
        ok = [r for r in arms_ if "error" not in r]
        cands = [c for r in ok for c in r["candidates"]]
        badJ = lambda c: c["J"] is None or not math.isfinite(c["J"])  # noqa: E731
        sel = [r["arms"][r["diagnostic"]["arm"]] for r in ok]
        an_ok = [r for r in an if "exception" not in r]
        base_bad = {}
        for r in ok:
            for c in r["candidates"]:
                if badJ(c):
                    k = (ev, "template " + c["expr"] if "templates" in c["sets"] else "a formula of a search", r["design"])
                    bad_exprs[k] = bad_exprs.get(k, 0) + 1
        for r in an_ok:
            for f in ("error", "error_fresh", "error_deriv"):
                for k, v in r.get(f, {}).items():
                    if k != "method" and (v is None or not math.isfinite(v)):
                        base_bad[k] = base_bad.get(k, 0) + 1
        w(f"| {ev} ({PHASE[ev]}) | {len(runs_)} | {sum(bool(r['errors']) for r in runs_)} | {len(arms_)} | {len(arms_) - len(ok)} | {len(an) if ev > 1 else 'none kept'} | "
          f"{len(an) - len(an_ok) if ev > 1 else '–'} | {len(cands)} | {sum(map(badJ, cands))} | {sum(any(map(badJ, r['candidates'])) for r in ok)} | "
          f"{sum(not math.isfinite(s['rel_error']) for s in sel)} | {sum(not math.isfinite(s['extrap_error']) for s in sel)} | "
          f"{sum(not math.isfinite(r['error_fresh']['method']) for r in an_ok if 'method' in r.get('error_fresh', {})) if any('error_fresh' in r for r in an_ok) else 'not computed'} | "
          f"{', '.join(f'{k}: {v}' for k, v in sorted(base_bad.items())) or ('0' if ev > 1 else '–')} | "
          f"{sum(not math.isfinite(r['check']['dev']) for r in an_ok if 'check' in r) if any('check' in r for r in an_ok) else '–'} | "
          f"{sum('error' in r.get('fullset', {}) for r in an_ok) if any('fullset' in r for r in an_ok) else '–'} |")
    w("")
    if bad_exprs:
        w("The candidates with a J that is not finite, by evaluation, candidate and design: "
          + "; ".join(f"evaluation {ev}, {what}, {design}: {k}" for (ev, what, design), k in sorted(bad_exprs.items(), key=lambda kv: (kv[0][0], -kv[1]))) + ". "
          "In the designs listed for the exponential template, templates alone therefore select among ten forms, and so does the template part of the method.\n")
    if M or T:
        bad_m = [r for r in read(METRICS) if "exception" in r]
        bad_t = [r for r in read(TPL) if "exception" in r]
        nf = sum(not m["b"]["finite"] for m in M.values())
        w(f"This phase: part `metrics`, {len(M)} records and {len(bad_m)} exceptions; the selection of templates alone is not finite on the sample in {nf} runs and its "
          f"deviation is not finite in {sum(not math.isfinite(m['check_b']['dev']) for m in M.values())}. Part `tplreport`, {len(T)} records and {len(bad_t)} exceptions; "
          f"templates left out of the report because their refit is not finite on the sample (10 expected per run, fewer checked): "
          f"{sum(t['n_checked'] < 10 for t in T.values())} runs.\n")
    w("What the records do not show. (i) A candidate whose refit fails in every start is scored with J = infinity and counted above, but a start that "
      "fails while another succeeds leaves no trace (`fit_gmm` keeps the best of the starts that return). (ii) A weight matrix that is singular or nearly so "
      "raises nothing: `inverse_sqrt` drops the directions with eigenvalues below 1e-10 of the largest, and the S statistic falls back to a pseudo-inverse "
      "when the solve fails; neither event is counted or logged. (iii) In the report, a candidate that cannot be parsed or whose refit is not finite on the "
      "sample is skipped without a record; the records of the evaluations keep the number of candidates in the confidence set (`n_in_set`), not the number "
      "tested. (iv) A formula that is finite on the sample but not at the trial constants of the S minimisation is given S = infinity at those constants; "
      "how often is not recorded. (v) Phase 12 kept no analysis file, so its exceptions, if any, would show only as scoring errors. (vi) The run logs "
      "(`logs/phase14_run.log` to `logs/phase17_run.log`, `logs/phase12-search.log`, `logs/phase12-compute.log`) contain no line marked ERROR.\n")

    d = OUT_DIR / "trial" if trial else OUT_DIR
    (d / "summary.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    (d / "bylaw.md").write_text("\n".join(law_out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["check", "metrics", "tplreport", "verify", "report"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--evals", default="1,2,3,4,5", help="the evaluations to compute, e.g. 5 or 3,4")
    ap.add_argument("--trial", action="store_true", help="read the trial records of Phases 14 to 17 (seeds of 900 and above) and write to phase21/trial/")
    a = ap.parse_args()
    evs_ = [int(e) for e in a.evals.split(",") if src(int(e), "arms", a.trial).exists()]
    if a.part == "check":
        check()
    elif a.part in ("metrics", "tplreport"):
        run(a.part, a.workers, a.limit, a.trial, evs_)
    elif a.part == "verify":
        verify(a.limit or 6, a.trial, evs_)
    else:
        report(a.trial)
