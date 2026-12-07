"""Phase 14: a second evaluation, specified before any of its data were drawn. Laws outside the formula class, an
intermediate instrument strength, a heteroskedastic error, a second sample size, and thirty new random laws.

    python experiments/phase14.py --part laws                 # draw the laws -> phase14/laws.json (done once)
    python experiments/phase14.py --part run --workers 3      # SEARCH and scoring; resumable -> runs.jsonl, arms.jsonl
    python experiments/phase14.py --part analyse --workers 3  # no search; resumable -> analysis.jsonl
    python experiments/phase14.py --part report               # -> phase14/summary.md

Why. Every law of the evaluation of Phase 12 is a short formula of the search's grammar, so the class is correctly
specified in every run; it has two instrument strengths, homoskedastic errors and one sample size; its twelve random
laws all have two constants; its primary outcome is recovery of the form, while the paper's claim is about the
function; and its only nonparametric comparison is the cross-validated sieve curve. Three external referee reports
(review/responses/round2/) ask for an evaluation without these limits. This script is that evaluation.

What is fixed (this file and phase14/laws.json were committed before the first search was run, and nothing below
was changed afterwards; trial runs made to test the code use seeds of 900 and above, which are not in the design,
are written to phase14/trial/ and are not used):

- The method. Candidate set (c) of Phase 12, unchanged: the plain PySR front plus the eleven templates, refit by GMM
  with the pilot robust weight, selection by J + BIC + structure term with w = 0.5, the identification report with
  tau = 0.2 and the trimmed distance (`phase12.compute` with the distilled front and the library path empty, the
  call of `phase13_reruns.py`). The search is `phase4.run` with the plain generator (niterations 40, maxsize 15, no
  random_state), one search per run.
- The laws (`phase14/laws.json`).
    out: eleven laws that no tree of the search can represent. Five are written down here: `arctan`, `wave`,
         `cosroot`, `localwave` use functions that are not operators of the search (atan, sin, cos); `threeknots`
         is a piecewise-linear law with three knots, which needs more nodes than the maximal size. Six are drawn:
         a t + lam * sum_{k=1..3} b_k sin(0.8 k t + phi_k) with t = log x, a ~ U(0.5, 1.5), b_k ~ N(0, 1)/k,
         phi_k ~ U(0, 2 pi), two laws for each lam in (0.25, 0.5, 1.0) (`smooth_025a` ... `smooth_100b`), from
         numpy default_rng(20261207). lam is a measure of how far the law is from a line in log x.
    new: thirty laws drawn from the grammar by the generator and the filter of Phase 12 (`phase12._tree`,
         `phase12._admissible`: depth 3; two or three constants; at most 12 nodes; finite; scale; not affine;
         constants identified; not the form of an earlier law, of a random law of Phase 12 or of a law already kept),
         from default_rng(20261208), the first fifteen kept with two constants and the first fifteen with three.
- The cells. Seeds start at 200; no earlier experiment used a seed above 119.
    out, n = 2,000, 10 seeds (200-209), in four settings:
        strong   D1 as in Phase 12 (pi = 1)
        medium   D1 with pi = 0.3: an intermediate instrument (first-stage F of the 13 instruments of about 10-20)
        het      D1 with het = 0.5: Var(u | Z) proportional to exp(Z), a heteroskedastic structural error
        D9       the nonlinear confounding of Phase 12
      = 11 x 4 x 10 = 440 runs.
    out, n = 8,000, setting strong, 8 seeds (200-207) = 88 runs.
    new, n = 2,000, setting strong, 6 seeds (200-205) = 180 runs.
  708 runs in all.
- The outcomes. PRIMARY, for the laws `out` (the form cannot be recovered, so recovery is not an outcome):
    (1) the error of the selected function, RMS(f_hat - f0)/sd(f0) over the sample, against that of the
        cross-validated sieve 2SLS curve of the same sample: the share of runs in which the method's is smaller
        (an exact two-sided sign test over runs, and the same count by law, since runs are clustered in laws), and
        the medians;
    (2) false concordance: among the runs that the report calls concordant, the share whose selected function is
        farther than 0.1 and farther than 0.2 sd from the law; and the share of runs called concordant.
  SECONDARY, all cells:
    (3) the same errors on a fresh sample of the design (seed + 100000), and the error of the derivative with
        respect to log x on 200 points between the 5th and 95th percentiles, RMS(f_hat' - f0')/RMS(f0');
    (4) the error of three other estimates: the formula that the search picks by its own rule (symbolic regression
        without instruments); the templates alone (candidate set b); and a penalized sieve, a second nonparametric
        IV estimate defined below;
    (5) coverage of the law on the grid of `phase13_band.py`, and mean half-width, of the sup-t sieve band at the
        cross-validated dimension and with two more terms (`phase13_band.work`), and of the band of the formula
        confidence set (`phase13_formulaband.work`, a sampled inner approximation);
    (6) for the laws `new`: whether a candidate has the true form, recovery of the form, and (1)-(5), by number
        of constants.
- The penalized sieve (`fit_penalized_sieve` below): cubic B-splines in log x with J = min(K, 12) columns, the
  instruments of the run, beta = argmin ||A'(y - Psi beta)||^2 + lam ||D2 beta||^2 with D2 the second-difference
  matrix, lam chosen on the grid 10^-4, 10^-3, ..., 10^3 times trace(M'M)/J by the held-out moment loss of
  `fit_sieve_iv` (5 folds, seed 0). It was written for this evaluation and has been tuned on no run.
- Expectations written down beforehand. On the laws `out` the method should lose its advantage over the sieve as
  the law moves away from short formulas: we expect the method to be the closer in fewer than half of the runs for
  lam = 1.0, `cosroot` and `localwave`, and in more than half for lam = 0.25 and `arctan`. We expect the share of
  concordant runs within 0.2 to be below the 95% of Phase 12, and do not know by how much. For the laws `new` we
  expect a recovery rate near the 6% of Phase 12, lower for three constants than for two.
- The report (`--part report`) is the function `report` below; its tables are fixed here.

Not fixed in advance, and to be marked as such if added: anything else.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHON_JULIACALL_THREADS", "2")

import argparse  # noqa: E402
import json  # noqa: E402
import statistics  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import deque  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, as_completed, wait  # noqa: E402
from math import comb  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402
from phase4 import default_criterion  # noqa: E402
from phase12 import ID_KEYS, law_from, read  # noqa: E402

from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.npiv import _basis  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.dgp.laws import LAWS  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase14"
LAWS_FILE = OUT_DIR / "laws.json"
SEED0 = 200
OUT_LAW_SEED, NEW_LAW_SEED = 20261207, 20261208
N_NEW_PER_COUNT = 15
SETTINGS = {"strong": ("D1", {}), "medium": ("D1", {"pi": 0.3}), "het": ("D1", {"het": 0.5}), "D9": ("D9", {})}
OUT_SEEDS, OUT_SEEDS_LARGE, NEW_SEEDS = 10, 8, 6
N, N_LARGE = 2000, 8000
FRESH_OFFSET = 100000
FIXED_OUT = {
    "arctan": "2*atan(x0 - 1) + 1",
    "wave": "log(x0) + 0.5*sin(2*log(x0))",
    "cosroot": "sqrt(x0) + 0.4*cos(3*sqrt(x0))",
    "localwave": "log(x0) + 0.6*sin(3*log(x0))/(1 + log(x0)**2)",
    "threeknots": "0.5*log(x0) + 0.5*Max(x0 - 0.5, 0) - 0.4*Max(x0 - 2, 0) - 0.3*Max(x0 - 4, 0)",
}
LAMS = (0.25, 0.5, 1.0)
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def files(trial: bool) -> tuple[Path, Path, Path]:
    d = OUT_DIR / "trial" if trial else OUT_DIR
    d.mkdir(parents=True, exist_ok=True)
    return d / "runs.jsonl", d / "arms.jsonl", d / "analysis.jsonl"


# ------------------------------------------------------------------ the laws


def smooth_laws() -> list[dict]:
    rng = np.random.default_rng(OUT_LAW_SEED)
    out = []
    for lam in LAMS:
        for tag in "ab":
            a = float(rng.uniform(0.5, 1.5))
            b = rng.standard_normal(3) / np.arange(1, 4)
            phi = rng.uniform(0.0, 2 * np.pi, 3)
            terms = " + ".join(f"{lam * b[k]:.3f}*sin({0.8 * (k + 1):.1f}*log(x0) + {phi[k]:.3f})" for k in range(3))
            out.append(dict(name=f"smooth_{int(100 * lam):03d}{tag}", expr=f"{a:.3f}*log(x0) + {terms}", lam=lam, group="out"))
    return out


def _reference_X() -> np.ndarray:
    ref = np.random.default_rng(NEW_LAW_SEED + 1)
    return np.exp(ref.standard_normal((20000, 1)) + ref.standard_normal((20000, 1)))  # the regressor of D1


_X_REF = None


def _tree_check(text: str) -> tuple:
    """The checks of a drawn tree that do not depend on the laws already kept: the number of constants, and
    `phase12._admissible` with an empty list of kept laws (run only for two or three constants)."""
    global _X_REF
    warnings.filterwarnings("ignore")
    if _X_REF is None:
        _X_REF = _reference_X()
    try:
        p = parametrize(sp.sympify(text), 1).n_constants
    except Exception:
        p = None
    if p not in (2, 3):
        return p, False, None
    ok, why = phase12._admissible(text, _X_REF, [])
    return p, ok, why


def draw_laws(workers: int = 4, chunk: int = 400) -> None:
    """Trees are drawn in sequence from one generator; a tree is kept if the quota of its number of constants is not
    full, it passes `phase12._admissible`, and it does not have the form of a law already kept. The checks that do
    not depend on the kept laws are run in parallel, a chunk of trees at a time, and the trees are then taken in
    their order of drawing, so the laws are those of a loop that takes one tree at a time."""
    if LAWS_FILE.exists():
        raise SystemExit(f"{LAWS_FILE} exists: the laws are drawn once")
    warnings.filterwarnings("ignore")
    laws = [dict(name=k, expr=v, lam=None, group="out") for k, v in FIXED_OUT.items()] + smooth_laws()
    X = _reference_X()
    for l in laws:
        v = law_from(l["name"], l["expr"])(X)
        l.update(sd=float(v.std()), finite=bool(np.all(np.isfinite(v))))
    rng = np.random.default_rng(NEW_LAW_SEED)
    kept = [dict(name=l["name"], expr=l["expr"]) for l in phase12.random_laws()]  # not to be drawn again
    n0, counts, reasons, tried, new = len(kept), {2: 0, 3: 0}, {}, 0, []

    def note(why):
        reasons[why] = reasons.get(why, 0) + 1

    with ProcessPoolExecutor(max_workers=workers) as pool:
        while min(counts.values()) < N_NEW_PER_COUNT:
            texts = [phase12._tree(rng, 3) for _ in range(chunk)]
            open_at_start = {p for p in counts if counts[p] < N_NEW_PER_COUNT}
            # a quota that is full when the chunk starts stays full: such trees need no check
            checks = list(pool.map(_tree_check_open, [(t, tuple(sorted(open_at_start))) for t in texts], chunksize=10))
            for text, (p, ok, why) in zip(texts, checks):
                tried += 1
                if p in counts and counts[p] >= N_NEW_PER_COUNT:
                    note(f"quota of {p} constants full")
                    continue
                if p not in counts:
                    note("constants or not parsed")
                    continue
                if ok:
                    e = sp.sympify(text)
                    for k in kept:
                        if phase12._same_form(str(e), law_from(k["name"], k["expr"]), X[:2000]):
                            ok, why = False, f"form of {k['name']}"
                            break
                note(why)
                if not ok:
                    continue
                e = str(sp.sympify(text))
                counts[p] += 1
                name = f"q{len(kept) - n0 + 1:02d}"
                kept.append(dict(name=name, expr=e))
                new.append(dict(name=name, expr=e, drawn=text, constants=p, nodes=n_nodes(e), sd=float(law_from(name, e)(X).std()),
                                draw=tried, group="new", lam=None))
                print(new[-1], flush=True)
                if min(counts.values()) >= N_NEW_PER_COUNT:
                    break
            print(f"# {tried} trees, {counts}", flush=True)
    OUT_DIR.mkdir(exist_ok=True)
    LAWS_FILE.write_text(json.dumps(dict(out_seed=OUT_LAW_SEED, new_seed=NEW_LAW_SEED, tried=tried, reasons=reasons, laws=laws + new), indent=1))
    print(f"{tried} trees drawn; {reasons}")


def _tree_check_open(arg: tuple) -> tuple:
    """`_tree_check`, skipping the admissibility check for a number of constants whose quota is already full."""
    text, open_counts = arg
    warnings.filterwarnings("ignore")
    try:
        p = parametrize(sp.sympify(text), 1).n_constants
    except Exception:
        p = None
    if p not in open_counts:
        return p, False, None
    return _tree_check(text)


def laws() -> list[dict]:
    return json.loads(LAWS_FILE.read_text())["laws"] if LAWS_FILE.exists() else []


for _l in laws():  # registered at import, so that `simulate` and the worker processes know them by name
    LAWS[_l["name"]] = law_from(_l["name"], _l["expr"])


# ------------------------------------------------------------------ the runs


def unit(grid, setting, law, n, seed) -> dict:
    design, params = SETTINGS[setting]
    return dict(grid=grid, design=design, law=law, n=n, seed=seed, setting=setting, params=dict(params), ops="default", gens=["plain"])


def key(r: dict) -> tuple:
    return (r["grid"], r["setting"], r["law"], r["n"], r["seed"])


def units():
    """Seeds are the outer loop, so an interrupted job leaves the cells balanced. The large samples come last."""
    ls = laws()
    for i in range(OUT_SEEDS):
        for l in ls:
            if l["group"] == "out":
                for setting in SETTINGS:
                    yield unit("out", setting, l["name"], N, SEED0 + i)
            elif i < NEW_SEEDS:
                yield unit("new", "strong", l["name"], N, SEED0 + i)
    for i in range(OUT_SEEDS_LARGE):
        for l in ls:
            if l["group"] == "out":
                yield unit("out", "strong", l["name"], N_LARGE, SEED0 + i)


def search_task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    from phase4 import run

    return run(u)


def score_task(rec: dict) -> dict:
    """Candidate set (c) of `phase12.compute` on the plain front: the same code with the other sources empty."""
    try:
        phase12.library_path_candidates = lambda *a, **k: []
        out = phase12.compute(dict(rec, fronts={"plain": rec["fronts"]["plain"], "distill": {"exprs": []}}))
        assert out["diagnostic"]["arm"] == "c"
        return out | dict(pick=rec["fronts"]["plain"]["pick"], search_secs=rec["times"]["plain"])
    except Exception:
        return {k: rec[k] for k in ID_KEYS} | {"error": traceback.format_exc()}


def run_all(workers: int, limit: int | None, trial: bool) -> None:
    RUNS, ARMS, _ = files(trial)
    todo_units = list(units())
    if trial:  # every 61st run of the design, on a seed that the design does not use (900 and above)
        todo_units = [dict(u, seed=u["seed"] + 700) for u in todo_units[::61]]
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
                tag = f"{out['grid']:3s} {out['setting']:6s} {out['law']:12s} n={out['n']} seed={out['seed']}"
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


# ------------------------------------------------------------------ the analysis


def fit_penalized_sieve(X: np.ndarray, y: np.ndarray, crit, folds: int = 5, seed: int = 0):
    """A penalized sieve 2SLS curve: see the specification at the top of the file. Returns a function of X."""
    t = np.log(X)
    J = min(crit.K, 12)
    A = crit.A
    D2 = np.diff(np.eye(J), n=2, axis=0)
    P = D2.T @ D2

    def solve(Psi, yy, AA, lam):
        M = AA.T @ Psi
        return np.linalg.solve(M.T @ M + lam * np.trace(M.T @ M) / J * P + 1e-12 * np.eye(J), M.T @ (AA.T @ yy))

    fold = np.random.default_rng(seed).permutation(len(y)) % folds
    grid = [10.0**k for k in range(-4, 4)]

    def loss(lam):
        total = 0.0
        for k in range(folds):
            tr, va = fold != k, fold == k
            basis = _basis(J, 1).fit(t[tr])
            beta = solve(basis.transform(t[tr]), y[tr], A[tr], lam)
            g = A[va].T @ (y[va] - basis.transform(t[va]) @ beta)
            total += g @ g / va.sum()
        return total

    lam = min(grid, key=loss)
    basis = _basis(J, 1).fit(t)
    beta = solve(basis.transform(t), y, A, lam)
    return (lambda Xn: basis.transform(np.log(Xn)) @ beta), lam, J


def analyse_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    try:
        import phase13_band
        import phase13_formulaband

        t0 = time.time()
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        fresh = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"] + FRESH_OFFSET, **r["params"])
        crit = default_criterion(s)
        X = s.X
        tg = np.linspace(*np.log(np.quantile(X[:, 0], (0.05, 0.95))), 200)
        G = np.exp(tg)[:, None]
        d0 = np.gradient(s.law(G), tg)
        sieve = fit_sieve_iv(X, s.y, crit)
        pen, lam, Jp = fit_penalized_sieve(X, s.y, crit)
        est = {"method": parametrize(r["arms"]["c"]["expr"], 1), "pick": parametrize(r["pick"], 1), "sieve": sieve, "pen": pen}
        if "b" in r["arms"]:
            est["templates"] = parametrize(r["arms"]["b"]["expr"], 1)

        def err(f, Xe, law):
            v, f0 = f(Xe), law(Xe)
            return float(np.sqrt(np.mean((v - f0) ** 2)) / f0.std()) if np.all(np.isfinite(v)) else float("inf")

        def derr(f):
            v = f(G)
            return float(np.sqrt(np.mean((np.gradient(v, tg) - d0) ** 2)) / np.sqrt(np.mean(d0**2))) if np.all(np.isfinite(v)) else float("inf")

        out = {k: r[k] for k in ID_KEYS}
        c, dg = r["arms"]["c"], r["diagnostic"]
        out.update(verdict=dg["verdict"], first_stage_F=dg["first_stage_F"], n_in_set=dg["n_in_set"], coverage=bool(c["coverage"]),
                   recovered=bool(c["recovered"]), n_candidates=c["n_candidates"], sieve_J=int(sieve.J), pen_lam=lam, pen_J=Jp,
                   error={k: err(f, X, s.law) for k, f in est.items()},
                   error_fresh={k: err(f, fresh.X, fresh.law) for k, f in est.items()},
                   error_deriv={k: derr(f) for k, f in est.items()})
        for variant in ("cv", "Jplus2"):
            b = phase13_band.work(r, variant)
            out[f"band_{variant}"] = dict(covers=bool(b["f0_in_uniform"]), half=b["half_mean_sdf0"], J=b["J"])
        fb = phase13_formulaband.work(r)
        out["band_formula"] = dict(covers=bool((not fb["empty"]) and fb.get("f0_in_band", False)), empty=bool(fb["empty"]),
                                   half=fb.get("half_mean_sdf0"), n_in_set=fb["n_in_set"])
        out["secs"] = time.time() - t0
        return out
    except Exception:
        return {k: r[k] for k in ID_KEYS} | {"exception": traceback.format_exc()}


def analyse_all(workers: int, limit: int | None, trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    arms = {key(r): r for r in read(ARMS) if "error" not in r}
    done = {key(r) for r in read(ANALYSIS) if "exception" not in r}
    todo = [r for k, r in arms.items() if k not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to analyse ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, ANALYSIS.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(analyse_task, r) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 20 == 0 or i == len(todo) or "exception" in out:
                el = time.time() - t0
                print(f"[{i}/{len(todo)}] {el:6.0f}s, about {el / i * (len(todo) - i) / 60:.0f} min left"
                      f"{' ERROR ' + out["exception"].strip().splitlines()[-1] if "exception" in out else ''}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  analysis done", flush=True)


# ------------------------------------------------------------------ the report


def sign_test(k: int, n: int) -> float:
    """Exact two-sided binomial test of k successes in n against 1/2."""
    if n == 0:
        return float("nan")
    tail = sum(comb(n, j) for j in range(0, min(k, n - k) + 1)) / 2**n
    return min(1.0, 2 * tail)


def report(trial: bool) -> None:
    _, ARMS, ANALYSIS = files(trial)
    rows = list({key(r): r for r in read(ANALYSIS) if "exception" not in r}.values())
    n_err = sum("exception" in r for r in read(ANALYSIS)) + sum("error" in r for r in read(ARMS))
    meta = {l["name"]: l for l in laws()}
    out: list[str] = []
    w = out.append

    def med(xs):
        xs = [x for x in xs if x is not None]
        return f"{statistics.median(xs):.3f}" if xs else "–"

    def pct(k, n):
        return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"

    def table(groups, label):
        w(f"| {label} | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | "
          "Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for name, rs in groups:
            if not rs:
                continue
            e = lambda k: med([r["error"].get(k) for r in rs])  # noqa: E731
            closer = sum(r["error"]["method"] < r["error"]["sieve"] for r in rs)
            conc = [r for r in rs if r["verdict"] == "identified"]
            w(f"| {name} | {len(rs)} | {pct(closer, len(rs))} | {e('method')} | {e('sieve')} | {e('pen')} | {e('pick')} | {e('templates')} | "
              f"{pct(sum(r['error']['method'] <= 0.2 for r in rs), len(rs))} | {pct(len(conc), len(rs))} | "
              f"{pct(sum(r['error']['method'] <= 0.1 for r in conc), len(conc))} | {pct(sum(r['error']['method'] <= 0.2 for r in conc), len(conc))} |")
        w("")

    def table2(groups, label):
        w(f"| {label} | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | "
          "Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |")
        w("|---|---|---|---|---|---|---|---|---|---|---|")
        for name, rs in groups:
            if not rs:
                continue
            f = lambda k: med([r["error_fresh"].get(k) for r in rs])  # noqa: E731
            d = lambda k: med([r["error_deriv"].get(k) for r in rs])  # noqa: E731
            b = lambda k: f"{pct(sum(r[k]['covers'] for r in rs), len(rs))}; {med([r[k]['half'] for r in rs])}"  # noqa: E731
            w(f"| {name} | {len(rs)} | {f('method')} | {f('sieve')} | {f('pen')} | {d('method')} | {d('sieve')} | {d('pen')} | "
              f"{b('band_cv')} | {b('band_Jplus2')} | {b('band_formula')} |")
        w("")

    o = [r for r in rows if r["grid"] == "out"]
    o2 = [r for r in o if r["n"] == N]
    new = [r for r in rows if r["grid"] == "new"]
    w("# Phase 14: laws outside the formula class, and thirty new random laws\n")
    w(f"{len(rows)} runs analysed of {len(list(units()))} in the design ({n_err} records with an error). Written by `experiments/phase14.py --part report`; "
      "the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample.\n")
    w("## 1. Laws outside the class: the primary outcomes\n")
    k, n = sum(r["error"]["method"] < r["error"]["sieve"] for r in o2), len(o2)
    by_law = {}
    for r in o2:
        by_law.setdefault(r["law"], []).append(r["error"]["method"] < r["error"]["sieve"])
    laws_won = sum(sum(v) > len(v) / 2 for v in by_law.values())
    w(f"n = 2,000, the four settings pooled: the method's error is below the sieve's in {pct(k, n)} of runs (exact two-sided sign test over runs, "
      f"p = {sign_test(k, n):.3g}); in a majority of the runs of {laws_won} of {len(by_law)} laws (sign test over laws, p = {sign_test(laws_won, len(by_law)):.3g}).\n")
    settings = [(f"Setting {s_}", [r for r in o2 if r["setting"] == s_]) for s_ in SETTINGS]
    table([("All, n = 2,000", o2)] + settings + [("Strong, n = 8,000", [r for r in o if r["n"] == N_LARGE])], "Runs")
    w("By law (n = 2,000, four settings pooled; `lam` is the size of the part of a drawn law that is not a line in log x):\n")
    table([(f"{name}" + (f" (lam = {meta[name]['lam']})" if meta[name]["lam"] else ""), [r for r in o2 if r["law"] == name])
           for name in meta if meta[name]["group"] == "out"], "Law")
    w("## 2. Laws outside the class: secondary outcomes\n")
    table2([("All, n = 2,000", o2)] + settings + [("Strong, n = 8,000", [r for r in o if r["n"] == N_LARGE])], "Runs")
    table2([(name, [r for r in o2 if r["law"] == name]) for name in meta if meta[name]["group"] == "out"], "Law")
    verdicts = {v: [r for r in o2 if r["verdict"] == v] for v in VERDICT}
    w("Verdict against the error of the selected function (n = 2,000):\n")
    w("| Verdict | N | Median error | Within 0.1 | Within 0.2 |")
    w("|---|---|---|---|---|")
    for v, rs in verdicts.items():
        w(f"| {VERDICT[v]} | {len(rs)} | {med([r['error']['method'] for r in rs])} | {pct(sum(r['error']['method'] <= 0.1 for r in rs), len(rs))} | "
          f"{pct(sum(r['error']['method'] <= 0.2 for r in rs), len(rs))} |")
    w("")
    w("## 3. Thirty new random laws of the grammar\n")
    groups = [("All", new), ("Two constants", [r for r in new if meta[r["law"]]["constants"] == 2]),
              ("Three constants", [r for r in new if meta[r["law"]]["constants"] == 3])]
    w("| Laws | N | A candidate has the true form | Form recovered | Laws recovered in at least one run |")
    w("|---|---|---|---|---|")
    for name, rs in groups:
        if rs:
            w(f"| {name} | {len(rs)} | {pct(sum(r['coverage'] for r in rs), len(rs))} | {pct(sum(r['recovered'] for r in rs), len(rs))} | "
              f"{len({r['law'] for r in rs if r['recovered']})} of {len({r['law'] for r in rs})} |")
    w("")
    table(groups, "Laws")
    table2(groups, "Laws")
    w("## 4. The laws\n")
    w("| Name | Group | Formula | sd over the regressor of D1 |")
    w("|---|---|---|---|")
    for l in laws():
        w(f"| {l['name']} | {l['group']} | `{l['expr']}` | {l['sd']:.2f} |")
    (OUT_DIR / ("trial/summary.md" if trial else "summary.md")).write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["laws", "run", "analyse", "report", "count"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true", help="write to phase14/trial/ (test runs, not used)")
    a = ap.parse_args()
    if a.part == "laws":
        draw_laws()
    elif a.part == "count":
        us = list(units())
        print(len(us), {g: sum(u["grid"] == g for u in us) for g in ("out", "new")})
    elif a.part == "run":
        run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        analyse_all(a.workers, a.limit, a.trial)
    else:
        report(a.trial)
