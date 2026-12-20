"""Phase 37: one procedure (`symiv.formula_cf.fit_formula`) on new laws and new designs.

DRAFT, NOT YET THE SPECIFICATION: the thresholds are settled; the laws for d = 3 and the trial are missing. [remove when fixed]

    python experiments/phase37.py --part count      # the design and its seeds; draws nothing
    python experiments/phase37.py --part check      # draws the samples and checks them -> phase37/draws_check.md
    python experiments/phase37.py --part run --workers 3    # resumable -> phase37/{runs,analysis,candidates,formula}.jsonl
    python experiments/phase37.py --part analysis   # -> phase37/expectations.md, phase37/summary.md
    --trial: 12 samples on another seed index, in phase37/trial/; a test of the code, never read by the analysis

To be committed before any sample of the design is drawn. The laws come from a program that was committed before it ran
(experiments/phase37_laws.py); this text is fixed after they are drawn and before any sample of the design is. The thresholds were
settled before the trial, which uses some of the same laws on a seed index that the design does not have; eight of its samples
were run once before, while the laws for d = 3 were being drawn, to test the code. No threshold was changed after that.

Design. 54 laws: for each d = 1, 2, 3, six listed (A), six of the formula class on no list (B), six outside the class (C).
Six cells: base500, base1000, base2000 (the design of `symiv.dgp.multi`, pi = 1), weak (the same at n = 1,000 with pi = 0.4,
a first-stage R^2 of 0.14), skew and hfs at n = 1,000 (`symiv.dgp.multi_designs`). The control-function condition holds in
the first five and fails in hfs, where the instruments are valid. Three seed indices: 972 samples, each an independent draw.

The procedure (F) is `fit_formula` as committed, with both tests at 5%: the formula if neither rejects, otherwise the
control-function spline. The 95% intervals for elasticities are those of the bootstrap of `symiv.formula_boot`, which repeats
the selection among five forms; the delta method is a comparison. Also recorded: the same procedure without the searches (L);
the true form with constants estimated in the same way (groups A and B); the spline; the sieve, penalized sieve, kernel IV,
RKHS minimax, Cobb-Douglas and translog 2SLS of Phase 26; the adaptive sieve of `symiv.baselines.adaptive_npiv`; the GMM
selection P; the distance rule R2 of `symiv.selection2`.

Where the numbers below come from: USED samples, on which the procedure was built (experiments/phase36/formula: the 360 of the
rehearsal with n = 500, 1,000 or 2,000 at pi = 1, or pi = 0.4 at d = 2; 27 laws). Those of E8 are from all 3,024 used samples.
The adaptive sieve was not run on them. The designs skew and hfs had a pilot (experiments/phase37_designs.py: groups A and C of
Phase 26, lists only, 72 samples each): skew, a formula in 35 of 36 (A) and 0 of 36 (C), none beyond 0.2, median error 0.025
against 0.078 for the spline in A, the true form rejected in 0 and 1 of 36; hfs, a formula in 3 of 36 and 0 of 36.

Expectations, in the five cells where the condition holds unless stated. "Closer" is a smaller function error by more than TIE.
  E1   A: closer than the spline in >= 65% of the samples, and median error at most 0.70 x its median. (Used: 84%, 0.40.)
  E2   B: the same with 50% and 0.80. (Used: 72%, 0.40.)
  E3   C: a formula reported in <= 15%, and median error at most 1.05 x the spline's. (Used: 5%, 1.00.)
  E4   of the reported formulas, >= 85% within 0.2 of the law. (Used: 199 of 212, 94%.)
  E5   A and B: median elasticity error at most 0.70 x that of the spline and of the sieve.
       (Used: spline 0.21 and 0.37, sieve 0.08 and 0.18.)
  E6   A and B, each d: median error below that of every one of eight rivals. (Used: in all six, against seven rivals.)
  E7   all groups: closer at least twice as often as farther, against P and against R2. (Used: 318 to 42 and 195 to 36.)
  E8   the true form is rejected in <= 8% by each test. (Used, lack of fit 4.4% and 2.6%, J 3.5% and 3.1% for A and B.)
  E9   nominal 95% bootstrap intervals for the elasticities at the median point, over the reported formulas: cover in >= 90%
       for A and >= 80% for B. (Used, 227 intervals: 98% and 91%; the delta method 93% and 70%.)
  E10  hfs: a formula farther than 0.2 from the law is reported in <= 10% of the samples. (Pilot: 1 of 72, without group B; in
       the rehearsal's cells with a heteroskedastic first stage 8 of 108 where it is weak and 0 of 216 where it is strong.)
An expectation is met if all its parts are. Everything else in summary.md is description.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase26 as P26  # noqa: E402  (first: it imports phase25_common, which sets the thread variables)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase29_candidates as P29  # noqa: E402
import phase36_inference as I  # noqa: E402  (the points and the elasticities of the intervals)
from symiv import pcf  # noqa: E402
from symiv.baselines.adaptive_npiv import fit_adaptive_npiv  # noqa: E402
from symiv.baselines.multi import as_2d  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.multi import hashed_seed  # noqa: E402
from symiv.dgp.multi_designs import simulate_design  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_boot import reselection_draws  # noqa: E402
from symiv.formula_cf import ALPHA_J, ALPHA_LOF, BOUND, FormulaFit, decide, fit_formula  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.procedure import Formula  # noqa: E402
from symiv.selection2 import select2, verdict2  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase37"
TAG = "phase37"
DS = (1, 2, 3)
GROUPS = P26.GROUPS
# name -> (design of `symiv.dgp.multi_designs`, n, parameters)
CELLS = {"base500": ("base", 500, {}), "base1000": ("base", 1000, {}), "base2000": ("base", 2000, {}),
         "weak": ("base", 1000, {"pi": 0.4}), "skew": ("skew", 1000, {}), "hfs": ("hfs", 1000, {})}
HOLDS = ("base500", "base1000", "base2000", "weak", "skew")  # the control-function condition holds
INDICES = (0, 1, 2)
TRIAL_INDEX = P26.TRIAL_INDEX0 + 37
WITHIN, TIE = 0.2, P26.TIE
METRICS = ("error", "fresh", "deriv", "elast_rms", "elast_med")
INF = float("inf")
BOOT, BOOT_SEED = 2000, 20261220

_P26 = dict(run_task=P26.run_task, analyse_task=P26.analyse_task)


# ------------------------------------------------------------------ the design (what replaces Phase 26's)


def unit(d: int, l: dict, cell: str, index: int) -> dict:
    return dict(d=d, law=l["name"], group=l["group"], n=CELLS[cell][1], cell=cell, index=index, original=False)


def units(trial: bool = False) -> list[dict]:
    """The seed index is the outer loop, then the cells, so an interrupted job leaves the laws and d balanced. The trial:
    one law per cell and d in the first two cells, the group changing from one to the next, and one law in each other cell."""
    laws = {d: P26.laws(d) for d in DS}
    if trial:
        pick = lambda d, g: next(l for l in laws[d] if l["group"] == g)  # noqa: E731
        plan = [(1, "A", "base500"), (2, "B", "base500"), (3, "C", "base500"), (1, "B", "base2000"), (2, "A", "base2000"), (3, "A", "base2000"),
                (2, "A", "weak"), (1, "C", "skew"), (3, "B", "skew"), (2, "B", "hfs"), (1, "A", "hfs"), (3, "B", "base1000")]
        return [unit(d, pick(d, g), c, TRIAL_INDEX) for d, g, c in plan]
    return [unit(d, l, c, i) for i in INDICES for c in CELLS for d in DS for l in laws[d]]


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["n"], u["cell"], u["index"])


def tag(u: dict) -> str:
    return f"{TAG}-{u['cell']}"


def draw(u: dict):
    law, _ = P26.get_law(u["d"], u["law"])
    design, n, par = CELLS[u["cell"]]
    return tuple(simulate_design(law, n, u["index"], design, purpose=p, tag=tag(u), **par) for p in ("sample", "fresh"))


def work_seed(u: dict) -> int:
    return derived_seed("phase37/work", u["index"], u["law"], u["cell"], u["d"], u["n"])


def boot_seed(u: dict) -> int:
    return derived_seed("phase37/boot", u["index"], u["law"], u["cell"], u["d"], u["n"])


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase37/search", u["index"], u["law"], u["cell"], u["d"], u["n"], name)


def cache_file(u: dict, trial: bool) -> Path:
    p = P26.out_dir(trial) / "search_cache"
    p.mkdir(exist_ok=True)
    return p / f"d{u['d']}_{u['law']}_{u['cell']}_{u['index']}.jsonl"


def configure() -> None:
    """Points Phase 26's functions at this design; called at import when this file is the main program, so that the spawned
    workers are configured too."""
    P26.OUT_DIR, P26.LAWS_FILE, P26.TAG = OUT_DIR, OUT_DIR / "laws.json", None
    P26.units, P26.key, P26.draw, P26.work_seed, P26.search_seed, P26.cache_file = units, key, draw, work_seed, search_seed, cache_file
    P26.REPORT_SETS = ()  # the identification report of P is not run: nothing here uses it


if __name__ in ("__main__", "__mp_main__"):
    configure()


# ------------------------------------------------------------------ count and check


def count(trial: bool) -> None:
    us = units(trial)
    print(f"{len(us)} samples ({'trial' if trial else 'design'}), {3 * len(us)} searches; laws per d: {[len(P26.laws(d)) for d in DS]}; seed indices {sorted({u['index'] for u in us})}")
    for c in CELLS:
        print(f"  {c:9s}", {f"d={d}": {g: sum(u["cell"] == c and u["d"] == d and u["group"] == g for u in us) for g in GROUPS} for d in DS})
    both = units(False) + units(True)
    hs = [hashed_seed(tag(u), u["law"], CELLS[u["cell"]][0] if CELLS[u["cell"]][0] != "base" else "hom", u["d"], u["n"], u["index"], p)[0] for u in both for p in ("sample", "fresh")]
    ds = [s for u in both for s in (work_seed(u), boot_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    print(f"hashed seeds {len(hs)}, distinct {all_distinct(hs)}; derived seeds {len(ds)}, distinct {all_distinct(ds)}")
    if not (all_distinct(hs) and all_distinct(ds)):
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")


def check_draws(trial: bool) -> None:
    """Draws every sample and its fresh sample: no two share an array; instruments and errors of different samples are
    uncorrelated; the mean of u given the sign of each instrument is near zero (valid instruments) in every cell."""
    us, h = units(trial), lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    sig, m, moments, r2 = {k: set() for k in ("X", "Z", "v", "u")}, 0, defaultdict(list), defaultdict(list)
    first = defaultdict(lambda: {"Z": [], "u": []})
    for u in us:
        for s in draw(u):
            m += 1
            for k, a in (("X", s.X), ("Z", s.Z), ("v", s.hidden["v"]), ("u", s.hidden["u"])):
                sig[k].add(h(a))
            Z, e = as_2d(s.Z), s.hidden["u"]
            first[u["n"]]["Z"].append(Z[:, 0])
            first[u["n"]]["u"].append(e)
            moments[u["cell"]].append(np.sqrt(len(e)) * np.array([np.mean(e * np.sign(Z[:, 0])), np.mean(e * (Z[:, 0] ** 2 - 1))]) / e.std())
            t, D = np.log(as_2d(s.X)[:, 0]), np.vander(Z[:, 0], 4)
            r2[u["cell"]].append(1 - (t - D @ np.linalg.lstsq(D, t, rcond=None)[0]).var() / t.var())
    ok = all(len(v) == m for v in sig.values())
    L = [f"# Phase 37: the draws of the {'trial' if trial else 'design'}", "", "Written by `experiments/phase37.py --part check`; no search and no estimate.", "",
         f"- Distinct arrays among {m} samples and fresh samples: " + ", ".join(f"{k} {len(v)}" for k, v in sig.items()) + f": **{ok}**."]
    for n, g in sorted(first.items()):
        off = ~np.eye(len(g["Z"]), dtype=bool)
        mz, mu = (float(np.abs(np.corrcoef(np.array(g[a]))[off]).max()) for a in ("Z", "u"))
        fine = max(mz, mu) < 6.5 / np.sqrt(n)
        ok &= fine
        L.append(f"- n = {n:,}: largest absolute correlation between two samples, first instrument {mz:.3f}, error {mu:.3f} (bound {6.5 / np.sqrt(n):.3f}): **{fine}**.")
    for c, v in moments.items():
        z = np.abs(np.mean(v, axis=0)) * np.sqrt(len(v)) / np.std(v, axis=0)
        fine = bool(np.all(z < 4.0))
        ok &= fine
        L.append(f"- cell {c}: t ratios over {len(v)} draws of the mean of u sign(z) and u (z^2 - 1): {z[0]:.2f}, {z[1]:.2f}: **{fine}**; first-stage R^2 of log x0 on a cubic in its instrument, mean {np.mean(r2[c]):.3f}.")
    (P26.out_dir(trial) / "draws_check.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    if not ok:
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")


# ------------------------------------------------------------------ one sample


def describe(fit: FormulaFit, errs, pts, truth) -> dict:
    """What is recorded for a formula estimated by the parametric control function."""
    t, c = fit.tests, fit.candidate
    est, lo, hi = fit.interval(lambda g: I.functionals(g, pts)[0])
    num = lambda v: [float(x) for x in v]  # noqa: E731
    return dict(expr=fit.selected.expr, found=c.expr, sources=list(c.sources), p=c.n_constants, nodes=c.nodes, bic=c.bic, rss=c.rss, capped=bool(c.capped),
                theta=num(c.theta), errors=errs(fit.selected), lof=t.lof, lof_df=t.lof_df, lof_p=t.lof_p, J=t.J, J_df=t.J_df, J_p=t.J_p,
                naive_p=t.naive_p, reported=decide(t.lof_p, t.J_p), est=num(est), lo=num(lo), hi=num(hi),
                undefined=bool(I.nonpositive(fit.selected, pts)) or not np.all(np.isfinite(np.r_[est, lo, hi])))


def formula_task(u: dict, r: dict, trial: bool) -> dict:
    """The procedure on the sample, with the fronts and the library forms of the run record `r`; the same selection among the
    listed candidates; the true form (groups A and B); the adaptive NPIV estimator."""
    out = {k: u[k] for k in ("d", "law", "group", "n", "cell", "index")}
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        law, meta = P26.get_law(u["d"], u["law"])
        s, fresh = draw(u)
        fn = law.parametric
        errs = lambda g: {k: v for k, v in P26.clean(multi_errors(g, fn, s.X, fresh.X, meta["kind"])).items() if k in METRICS}  # noqa: E731
        cache = {c["name"]: c for c in P26.read(cache_file(u, trial)) if "error" not in c}
        library = [c["expr"] for c in r["cands"] if "lib" in c["src"]]
        fit = fit_formula(s.X, s.y, s.Z, seed=work_seed(u), fronts=[cache[g]["exprs"] for g in P26.SRC_C], library=library)
        pts = I.make_points(law, meta["kind"], s.X)
        truth, _ = I.functionals(law, pts)
        exact = {c["expr"] for c in r["cands"] if c.get("exact")}
        crit = multi_criterion(s.Z)
        ctrl = pcf.control(s.X, crit)
        basis = fit.first_step.basis(np.log(as_2d(s.X)))

        def refit(form, cand) -> FormulaFit:
            t = formula_tests(form, cand.theta, s.X, s.y, ctrl, crit, basis, BOUND)
            return FormulaFit(u["d"], u["n"], fit.seed, Formula(str(form.expr(cand.theta)), u["d"]), cand, t, decide(t.lof_p, t.J_p), fit.first_step, [], [], [])

        out.update(kind=meta["kind"], seed_text=s.params["seed_text"], n_candidates=len(fit.candidates), same_candidates={c.expr for c in fit.candidates} == {c["expr"] for c in r["cands"]},
                   truth=[float(x) for x in truth], med_defined=bool(pts["med_defined"]), cf=errs(fit.first_step), F=describe(fit, errs, pts, truth) | dict(exact=fit.candidate.expr in exact))
        t = time.time()
        draws = reselection_draws(fit, s.X, s.y, s.Z, lambda g: np.full(2 * u["d"], np.nan) if I.nonpositive(g, pts) else I.functionals(g, pts)[0], seed=boot_seed(u))
        lo, hi = draws.interval()
        out["B"] = dict(lo=[float(x) for x in lo], hi=[float(x) for x in hi], other=float(np.mean(draws.picks > 0)), forms=len(draws.forms), undefined=not np.all(np.isfinite(np.r_[lo, hi])),
                        secs=time.time() - t)
        listed = [c for c in fit.candidates if c.listed and c.theta is not None]
        best = min(listed, key=lambda c: (c.bic, c.n_constants, c.nodes))
        out["L"] = describe(refit(parametrize(best.expr, u["d"]), best), errs, pts, truth) | dict(exact=best.expr in exact)
        if u["group"] in "AB":
            form = law.parametric
            g = pcf.fit_pcf(form, s.X, s.y, ctrl, [form.values], bound=BOUND, max_nfev=400)
            c = type(best)(str(law.expr), ("true",), 0, form.n_constants, g.rss, g.bic, np.asarray(g.theta, float), g.capped)
            out["O"] = describe(refit(form, c), errs, pts, truth)
        a = fit_adaptive_npiv(s.X, s.y, s.Z, seed=work_seed(u))
        out["adaptive"] = errs(a) | dict(J=a.info["J"])
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def sample_task(u: dict, trial: bool, have: dict) -> dict:
    """The stages of a sample that are not on disk yet: Phase 26's run and analysis, Phase 29's candidate records and the
    formula stage. Returns the new records; a stage that fails ends the task."""
    new: dict = {}

    def stage(name, make, bad):
        if name not in have:
            have[name] = new[name] = make()
        return bad not in have[name]

    if stage("runs", lambda: _P26["run_task"](u, trial), "error") and stage("analysis", lambda: _P26["analyse_task"](have["runs"], trial), "exception"):
        if stage("candidates", lambda: P29.records_task(26, have["runs"], have["analysis"]) | dict(phase=37), "error"):
            stage("formula", lambda: formula_task(u, have["runs"], trial), "error")
    return new


STAGES = {"runs": "error", "analysis": "exception", "candidates": "error", "formula": "error"}


def read_stage(od: Path, name: str) -> dict:
    return {key(r): r for r in P29.read(od / f"{name}.jsonl") if STAGES[name] not in r}


def run_all(workers: int, limit: int | None, trial: bool) -> int:
    od = P26.out_dir(trial)
    disk = {name: read_stage(od, name) for name in STAGES}
    todo = [u for u in units(trial) if key(u) not in disk["formula"]][:limit]
    total, n_done, n_fail, crashed, retries, pending, t0 = len(todo), 0, 0, False, defaultdict(int), {}, time.time()
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do ({len(disk['formula'])} done), {workers} workers", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(sample_task, u, trial, {n: disk[n][key(u)] for n in STAGES if key(u) in disk[n]})] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                out = fut.result()  # raises if a worker died: the pass ends and the next one resumes
                err = None
                for name, r in out.items():
                    P29.append(od / f"{name}.jsonl", r)
                    if STAGES[name] in r:
                        err = r[STAGES[name]].strip().splitlines()[-1]
                    else:
                        disk[name][key(u)] = r
                label = f"d={u['d']} {u['law']} {u['cell']} index={u['index']}"
                if err:
                    retries[key(u)] += 1
                    if retries[key(u)] < 2:
                        todo.append(u)
                    else:
                        n_fail += 1
                    print(f"[{n_done}/{total}] {label} ERROR {err[:200]}", flush=True)
                    continue
                n_done += 1
                f, el = out["formula"], time.time() - t0
                print(f"[{n_done}/{total}] {label} run {out['runs']['run_secs'] if 'runs' in out else 0:.0f}s formula {f['secs']:.0f}s  {'reported' if f['F']['reported'] else 'first step'}  "
                      f"{f['F']['expr'][:60]}  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):  # every record is on disk; Julia can hang at exit
        p.kill()
    return 1 if (crashed or n_fail) else 0


# ------------------------------------------------------------------ one row per sample


def evaluate(f: dict, a: dict, c: dict) -> dict:
    """The records of a sample -> the errors of every estimator, the verdicts and the interval hits."""
    est = {k: v for k, v in a["est"].items()}
    s2 = select2(c["cands"], c["n"])
    v2 = bool(s2 is not None and verdict2(s2, c["K"]))
    E = {"F": f["F"]["errors"] if f["F"]["reported"] else f["cf"], "sel": f["F"]["errors"], "L": f["L"]["errors"] if f["L"]["reported"] else f["cf"], "Lsel": f["L"]["errors"],
         "cf": f["cf"], "adaptive": f["adaptive"], "P": est.get("P", {}), "R2": (s2 if v2 else c["cf"]), "oracle": f.get("O", {}).get("errors", {}),
         "oracle_gmm": est.get("oracle", {})}
    for k in ("sieve_add", "sieve_tensor", "pen", "kiv", "rkhs", "loglin", "translog"):
        E[k] = est.get(k, {})
    E["sieve"] = est.get("sieve_tensor" if f["d"] > 1 else "sieve_add", {})
    row = {k: f[k] for k in ("d", "law", "group", "n", "cell", "index")}
    row.update(E={k: {m: (INF if m == "error" and v.get(m) is None else v.get(m)) for m in METRICS} for k, v in E.items()}, reported=f["F"]["reported"],
               L_reported=f["L"]["reported"], exact=f["F"]["exact"], L_exact=f["L"]["exact"], V2=v2, defined=f["med_defined"], secs=f["secs"])
    for w in ("F", "L", "O"):
        if w in f:
            d, q = f["d"], f[w]
            hit = None if q["undefined"] or not f["med_defined"] else [bool(lo <= t <= hi) for t, lo, hi in zip(f["truth"], q["lo"], q["hi"])]
            row[f"hit_{w}"] = None if hit is None else dict(med=hit[:d], avg=hit[d:])
            row[f"p_{w}"] = (q["lof_p"], q["J_p"])
    q = f["B"]
    row["hit_B"] = None if q["undefined"] or f["F"]["undefined"] or not f["med_defined"] else (
        lambda h: dict(med=h[:f["d"]], avg=h[f["d"]:]))([bool(lo <= t <= hi) for t, lo, hi in zip(f["truth"], q["lo"], q["hi"])])
    width = lambda q: None if q["undefined"] else float(np.mean(np.subtract(q["hi"], q["lo"])[:f["d"]]))  # noqa: E731
    row["width"] = (width(f["F"]), width(f["B"]))
    return row


def load(trial: bool) -> list[dict]:
    od = P26.out_dir(trial)
    disk = {n: read_stage(od, n) for n in STAGES}
    return [evaluate(disk["formula"][key(u)], disk["analysis"][key(u)], disk["candidates"][key(u)]) for u in units(trial) if all(key(u) in disk[n] for n in STAGES)]


def sub(R, cells=HOLDS, group="ABC", d=DS) -> list[dict]:
    return [r for r in R if r["cell"] in cells and r["group"] in group and r["d"] in d]


def err(R, est: str, metric: str = "error") -> np.ndarray:
    return np.array([np.nan if r["E"][est].get(metric) is None else r["E"][est][metric] for r in R], dtype=float)


def med(R, est: str, metric: str = "error") -> float:
    v = err(R, est, metric)
    v = v[~np.isnan(v)]
    return float(np.median(v)) if len(v) else float("nan")


def closer(R, a: str, b: str, metric: str = "error") -> tuple[int, int, int]:
    """(a closer than b, farther, samples with both)."""
    x, y = err(R, a, metric), err(R, b, metric)
    ok = ~(np.isnan(x) | np.isnan(y))
    return int(np.sum(x[ok] < y[ok] - TIE)), int(np.sum(x[ok] > y[ok] + TIE)), int(ok.sum())


def coverage(R, which: str, part: str = "med") -> tuple[int, int]:
    h = [x for r in R if r.get(f"hit_{which}") for x in r[f"hit_{which}"][part]]
    return sum(h), len(h)


def law_interval(R, stat, reps: int = BOOT) -> tuple[float, float]:
    """The 95% percentile interval of a statistic when the laws (d, name) are drawn with replacement, all samples of a law
    together: the uncertainty over laws."""
    by = defaultdict(list)
    for r in R:
        by[r["d"], r["law"]].append(r)
    groups, rng, v = list(by.values()), np.random.default_rng(BOOT_SEED), []
    for _ in range(reps):
        x = stat([r for i in rng.integers(0, len(groups), len(groups)) for r in groups[i]])
        if np.isfinite(x):
            v.append(x)
    return (float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))) if v else (float("nan"), float("nan"))


# ------------------------------------------------------------------ the expectations (thresholds: the module docstring)


def _share(k: int, n: int, frac: float, at_least: bool = True):
    return None if not n else (k >= frac * n if at_least else k <= frac * n)


def _ratio(v, a: str, b: str, most: float, metric: str = "error") -> tuple[str, bool | None]:
    x, y = med(v, a, metric), med(v, b, metric)
    n = dict(NAMES)
    return f"median of the {n[a]} {fmt(x)} at most {most:g} x that of the {n[b]} {fmt(y)}", (None if not (np.isfinite(x) and np.isfinite(y)) else x <= most * y)


def _closer(v, rival: str, frac: float) -> tuple[str, bool | None]:
    k = closer(v, "F", rival)[0]
    return f"closer than the {dict(NAMES)[rival]} in >= {100 * frac:g}%: {pct(k, len(v))}", _share(k, len(v), frac)


def E1(R):
    v = sub(R, group="A")
    return [_closer(v, "cf", 0.65), _ratio(v, "F", "cf", 0.70)]


def E2(R):
    v = sub(R, group="B")
    return [_closer(v, "cf", 0.50), _ratio(v, "F", "cf", 0.80)]


def E3(R):
    v = sub(R, group="C")
    k = sum(r["reported"] for r in v)
    return [(f"formula reported in <= 15%: {pct(k, len(v))}", _share(k, len(v), 0.15, False)), _ratio(v, "F", "cf", 1.05)]


def E4(R):
    v = [r for r in sub(R) if r["reported"]]
    k = sum(r["E"]["sel"]["error"] <= WITHIN for r in v)
    return [(f"reported formulas within 0.2 in >= 85%: {pct(k, len(v))}", _share(k, len(v), 0.85))]


def E5(R):
    return [(f"group {g}: " + t, ok) for g in "AB" for t, ok in (_ratio(sub(R, group=g), "F", e, 0.70, "elast_rms") for e in ("cf", "sieve"))]


def E6(R):
    out = []
    for g in "AB":
        for d in DS:
            v = sub(R, group=g, d=(d,))
            m = {e: med(v, e) for e in ("cf", "sieve", "pen", "kiv", "rkhs", "adaptive", "translog", "loglin")}
            m = {e: x for e, x in m.items() if np.isfinite(x)}
            if not v or not m:
                out.append((f"group {g}, d = {d}", None))
                continue
            b = min(m, key=m.get)
            out.append((f"group {g}, d = {d}: median of the procedure {fmt(med(v, 'F'))} below the smallest of the eight rivals, {dict(NAMES)[b]} {fmt(m[b])}", med(v, "F") < m[b]))
    return out


def E7(R):
    out = []
    for e in ("P", "R2"):
        a, b, n = closer(sub(R), "F", e)
        out.append((f"all groups: closer than the {dict(NAMES)[e]} in {a}, farther in {b}; closer >= 2 x farther", None if not n else a >= 2 * b))
    return out


def E8(R):
    v = [r for r in sub(R, group="AB") if "p_O" in r]
    return [(f"true form rejected by the {t} at 5% in <= 8%: {pct(k, len(v))}", _share(k, len(v), 0.08, False))
            for t, k in (("lack-of-fit test", sum(r["p_O"][0] < 0.05 for r in v)), ("J test", sum(r["p_O"][1] < 0.05 for r in v)))]


def E9(R):
    out = []
    for g, least in (("A", 0.90), ("B", 0.80)):
        k, n = coverage([r for r in sub(R, group=g) if r["reported"]], "B")
        out.append((f"group {g}, reported: bootstrap intervals that cover in >= {100 * least:g}%: {pct(k, n)}", _share(k, n, least)))
    return out


def E10(R):
    v = sub(R, cells=("hfs",))
    k = sum(r["reported"] and r["E"]["sel"]["error"] > WITHIN for r in v)
    return [(f"condition fails: a formula farther than 0.2 reported in <= 10% of the samples: {pct(k, len(v))}", _share(k, len(v), 0.10, False))]


EXPECTATIONS = (E1, E2, E3, E4, E5, E6, E7, E8, E9, E10)


# ------------------------------------------------------------------ the report

NAMES = (("F", "procedure"), ("sel", "its formula, verdict ignored"), ("L", "procedure, lists only"), ("cf", "control-function spline"), ("sieve", "sieve"), ("pen", "penalized sieve"),
         ("kiv", "kernel IV"), ("rkhs", "RKHS minimax"), ("adaptive", "adaptive sieve"), ("translog", "translog 2SLS"), ("loglin", "Cobb-Douglas 2SLS"), ("P", "GMM selection"),
         ("R2", "distance rule"), ("oracle", "true form, control function"), ("oracle_gmm", "true form, GMM"))
RIVALS = ("cf", "sieve", "pen", "kiv", "rkhs", "adaptive", "translog", "loglin", "P", "R2")


def fmt(x: float) -> str:
    return "–" if not np.isfinite(x) else f"{x:.3f}"


def pct(k: int, n: int) -> str:
    return "–" if not n else f"{k} of {n} ({100 * k / n:.0f}%)"


def blocks(R) -> list[tuple[str, list[dict]]]:
    out = [(f"group {g}, condition holds (5 cells)", sub(R, group=g)) for g in GROUPS]
    out += [(f"group {g}, d = {d}", sub(R, group=g, d=(d,))) for g in GROUPS for d in DS]
    out += [(f"group {g}, {c}", sub(R, cells=(c,), group=g)) for c in CELLS for g in GROUPS]
    return out


def verdict_row(v) -> str:
    rep = [r for r in v if r["reported"]]
    ab = v and v[0]["group"] in "AB"
    return (f"{len(v)} | {pct(sum(bool(r['exact']) for r in v), len(v)) if ab else '–'} | {pct(len(rep), len(v))} | {pct(sum(r['E']['sel']['error'] <= WITHIN for r in rep), len(rep))} | "
            f"{pct(sum(bool(r['exact']) for r in rep), len(rep)) if ab else '–'} | {pct(sum(r['E']['sel']['error'] < r['E']['cf']['error'] - TIE for r in rep), len(rep))}")


def tables(R) -> list[str]:
    B = [(n, v) for n, v in blocks(R) if v]
    L = ["## The formula and its verdict", "", "| samples of | samples | true form selected | formula reported | of which within 0.2 | of which the true form | of which closer than the spline |", "|" + "---|" * 7]
    L += [f"| {n} | {verdict_row(v)} |" for n, v in B]
    for metric, label in (("error", "function error RMS(f_hat - f0)/sd(f0) in the sample"), ("deriv", "derivative error in log x"), ("elast_rms", "elasticity error, RMS over the interior points")):
        L += ["", f"## Median {label}", "", "| samples of | " + " | ".join(x for _, x in NAMES) + " |", "|" + "---|" * (len(NAMES) + 1)]
        L += [f"| {n} | " + " | ".join(fmt(med(v, e, metric)) for e, _ in NAMES) + " |" for n, v in B]
    for metric, label in (("error", "function error"), ("elast_rms", "elasticity error")):
        L += ["", f"## The procedure closer / farther than each rival, {label}", "", "| samples of | " + " | ".join(dict(NAMES)[e] for e in RIVALS) + " |", "|" + "---|" * (len(RIVALS) + 1)]
        L += [f"| {n} | " + " | ".join("{} / {}".format(*closer(v, "F", e, metric)[:2]) for e in RIVALS) + " |" for n, v in B]
    L += ["", "## Uncertainty over laws", "", f"95% percentile intervals of {BOOT:,} draws of the laws with replacement, the samples of a law together.", "",
          "| samples of | laws | ratio of medians, procedure / spline | interval | procedure / sieve | interval | share closer than the spline | interval | share reported | interval |", "|" + "---|" * 10]
    for n, v in B[:12]:
        st = [lambda x: med(x, "F") / med(x, "cf"), lambda x: med(x, "F") / med(x, "sieve"), lambda x: closer(x, "F", "cf")[0] / max(1, len(x)), lambda x: float(np.mean([r["reported"] for r in x]))]
        L.append(f"| {n} | {len({(r['d'], r['law']) for r in v})} | " + " | ".join(f"{f(v):.3f} | {a:.3f} to {b:.3f}" for f in st for a, b in [law_interval(v, f)]) + " |")
    for which, label in (("F", "delta method, the form taken as given"), ("B", "bootstrap with the selection repeated")):
        L += ["", f"## Coverage of the nominal 95% intervals for elasticities: {label}", "", "One interval per regressor; samples in which the elasticity is not defined are left out. Length: the median over samples of the mean length at the median point.", "",
              "| samples of | reported formula, median point | the same, average | true form selected | another form selected | all selected formulas | length, reported |" + (" true form estimated |" if which == "F" else ""), "|" + "---|" * (8 if which == "F" else 7)]
        for n, v in B:
            rep = [r for r in v if r["reported"]]
            w = [x for x in (r["width"][which == "B"] for r in rep) if x is not None]
            cells = [coverage(rep, which), coverage(rep, which, "avg"), coverage([r for r in rep if r["exact"]], which), coverage([r for r in rep if not r["exact"]], which), coverage(v, which)]
            L.append(f"| {n} | " + " | ".join(pct(*c) for c in cells) + f" | {fmt(float(np.median(w)) if w else float('nan'))} |" + (f" {pct(*coverage(v, 'O'))} |" if which == "F" else ""))
    L += ["", "## Rejections of the true form (nominal 5%) and of the selected formula", "", "| samples of | true form: lack of fit | J | either | selected: lack of fit | J |", "|" + "---|" * 6]
    for n, v in B:
        o, f = [r["p_O"] for r in v if "p_O" in r], [r["p_F"] for r in v]
        L.append(f"| {n} | " + " | ".join(pct(sum(g(x) for x in q), len(q)) for q, g in ((o, lambda x: x[0] < 0.05), (o, lambda x: x[1] < 0.05), (o, lambda x: min(x) < 0.05), (f, lambda x: x[0] < 0.05), (f, lambda x: x[1] < 0.05))) + " |")
    L += ["", "## By law (cells where the condition holds)", "", "| d | law | group | samples | true form selected | reported | within 0.2 of those | procedure | spline | sieve |", "|" + "---|" * 10]
    by = defaultdict(list)
    for r in sub(R):
        by[r["d"], r["law"], r["group"]].append(r)
    for (d, l, g), v in sorted(by.items()):
        rep = [r for r in v if r["reported"]]
        L.append(f"| {d} | {l} | {g} | {len(v)} | {sum(bool(r['exact']) for r in v)} | {len(rep)} | {sum(r['E']['sel']['error'] <= WITHIN for r in rep)} | {fmt(med(v, 'F'))} | {fmt(med(v, 'cf'))} | {fmt(med(v, 'sieve'))} |")
    return L


def analysis(trial: bool) -> None:
    od, R, n = P26.out_dir(trial), load(trial), len(units(trial))
    mark = " — TRIAL seeds, not evidence" if trial else ""
    state = f"{len(R)} of the {n} samples of the {'trial' if trial else 'design'} have all their records" + ("." if len(R) == n else "; **the records are incomplete**.")
    X = [f"# Phase 37: the expectations{mark}", "", f"Scored by `experiments/phase37.py --part analysis{' --trial' if trial else ''}`. {state} Levels of the two tests: {ALPHA_LOF:g} and {ALPHA_J:g}.", ""]
    for f in EXPECTATIONS:
        parts = f(R)
        met = None if any(ok is None for _, ok in parts) else all(ok for _, ok in parts)
        X += [f"## {f.__name__}: {'no verdict' if met is None else 'MET' if met else 'NOT MET'}"] + [f"- {t}: {'not scored' if ok is None else 'yes' if ok else 'no'}" for t, ok in parts] + [""]
    (od / "expectations.md").write_text("\n".join(X) + "\n", encoding="utf-8")
    S = [f"# Phase 37: one procedure on new laws and designs{mark}", "", f"Written by `experiments/phase37.py --part analysis`. {state} The expectations are in expectations.md; the tables below are not expectations.", ""] + tables(R)
    raw = {name: P29.read(od / f"{name}.jsonl") for name in STAGES}
    S += ["", "## Records", ""] + [f"- {name}: {len(v)} lines, {sum(STAGES[name] in r for r in v)} with an error" for name, v in raw.items()]
    fr = list(read_stage(od, "formula").values())
    S += [f"- samples in which the procedure had exactly the candidates of the run record: {sum(r['same_candidates'] for r in fr)} of {len(fr)}", ""]
    (od / "summary.md").write_text("\n".join(S) + "\n", encoding="utf-8")
    print("\n".join(X))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "check", "run", "analysis"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "run":
        code = run_all(a.workers, a.limit, a.trial)
        sys.stdout.flush()
        os._exit(code)
    {"count": count, "check": check_draws, "analysis": analysis}[a.part](a.trial)
