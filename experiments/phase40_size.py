"""Phase 40, size and power of the tests of the procedure at FIXED forms: no search, no selection.

    python experiments/phase40_size.py --part count            # the cells, the replications, the seeds
    python experiments/phase40_size.py --part time             # seconds per replication by (d, n) on a few replications
    python experiments/phase40_size.py --part run              # resumable, one process -> phase40/size/records.jsonl
    python experiments/phase40_size.py --part report           # -> phase40/size/report.md

Why. The evaluations of the procedure (Phases 37 and 38) draw two or three samples per law and pool laws, so their rejection
rates of true forms mix the tests with the selection and rest on 36 to 108 samples per design. This study fixes the form that
is fitted, draws R samples per cell, and reports the rejection rates of each test with their Monte Carlo standard errors.
Specified here, committed and pushed, before the run. Nothing of the procedure is changed and no existing module is edited.

What is computed in every replication (the same in all cells):

  sample      `symiv.dgp.designs38.simulate38` with the tag `phase40size-<cell>`, the replication number as the seed index
              and the law of the cell. One instrument per regressor; x = exp(pi z + v); u = rho conf + sigma eps, rho = 0.8.
  first step  `symiv.baselines.multi.fit_control_function(X, y, crit, seed=0)`: the control-function spline with (J, q)
              chosen by five-fold cross-validation, as in `symiv.formula_cf.fit_formula`; crit = `multi_criterion(Z)`.
  the form    the FITTED form of the cell, estimated as the procedure estimates a candidate: `symiv.pcf.fit_pcf` with the
              control columns `symiv.pcf.control(X, crit)`, one start (the constants given below for the cell), |c| <= 10,
              at most 100 function evaluations.
  LF          the lack-of-fit test of `symiv.lackfit.formula_tests` against the basis of the first step (the procedure's).
  LF2         the same test against a richer basis: the basis of the first step with its number of spline columns per
              regressor raised by two steps of the grid (1, 4, 6, 8, 10, 12), the interaction order q held, as the spline "u2"
              of `experiments/phase37_splineci.py` (1 -> 6, 4 -> 8, 6 -> 10, 8 -> 12); if that basis and the control columns
              have more than n / 4 columns the largest smaller step that fits is taken. `symiv.baselines.multi._Basis.fit`.
  J           the J test of `formula_tests` (the moments of the instruments, with the estimation of the first stage).
  check       `symiv.cfcheck.spline_j`: the check of the control-function condition at the first step.
  error       the function error of the fitted form at its estimate: RMS(f_hat - f0) / sd(f0) over the sample.
  elasticity  e = d log f / d log x_1 at the point x = (1, ..., 1), the population median of every regressor: the estimate,
              its delta-method standard error from `theta_cov` (the variance of the tests), and the truth at f0. "Covers":
              |estimate - truth| <= 1.96 se. Not defined when the fitted form is not positive at the point.
  bootstrap   in the cells marked so, in the first BOOT_R replications: 199 resamples of the rows; in each the instrument
              matrix, the control columns and the constants are computed again (the form held, the start at the estimate);
              the 95% percentile interval of e. This is the pairs bootstrap of the procedure (`symiv.formula_boot`) without
              the repetition of the selection, which a fixed form does not have.

"Passes": LF and J both have p >= 0.05 (step 6 of the procedure). "Passes with LF2": LF2 and J.

Designs. First-stage strength pi in {1.0, 0.4685, 0.2}: the first-stage R^2 of log x on z is pi^2 / (1 + pi^2) = 0.50 (the
base design of the evaluations), 0.18 (as the two British samples of Phase 39, whose first-stage F of 363 and 326 at
n = 1,655 and 1,519 give 0.18) and 0.038 (the weak design of Phase 38; the Italian sample of Phase 39 has 0.045). Error scale
sigma in {0.5, 1.5} (base, noisy). n in {500, 1000, 2000, 4000}.

Forms (name: formula; constants; start of the fit = these constants):

  wl      a + b log x                      (3, 1)            Working-Leser
  power   a x^t                            (2, 0.7)
  hyper   a / (b + x)                      (6, 1)
  kink    a x + b max(x - c, 0)            (1, -0.8, 1.5)    not differentiable in c: outside assumption (B3)
  cd      A x1^al x2^be                    (1.5, 0.3, 0.5)   two regressors, a form of the library

Cells:

  size    truth = fitted form, each of the five forms; n in all four; pi in all three; sigma = 0.5; and sigma = 1.5 at
          n in {1000, 2000}. R_SIZE = 1,000 replications for the forms with one regressor and R_SIZE_D2 = 800 for cd (its
          replications take four times longer). 5 x (4 x 3 + 2 x 3) = 90 cells.
  quad    the fitted form is wl; the truth is a + b t + c t^2, t = log x, with c set so that the best line is at the
          distance r from the truth in the population, r = c s^2 sqrt(2) / sqrt(b^2 s^2 + 2 c^2 s^4), s^2 = 1 + pi^2:
          r in {0, 0.05, 0.1, 0.2, 0.3, 0.5}. n in all four, pi in all three, sigma = 0.5. R_POWER replications. 72 cells.
          Bootstrap at n = 1000 and pi in {1.0, 0.4685}.
  mix     the fitted form is hyper; the truth is (1 - lam) 6 / (1 + x) + lam 3 x^(-1/2), lam in {0, 0.1, 0.2, 0.35, 0.5, 1}.
          n in all four, pi in {1.0, 0.4685}, sigma = 0.5. R_POWER replications. 48 cells.
  fail    the control-function condition fails (the designs of Phase 38): hfs with a = 0.2 and a = 0.5, zdep (b = 0.8), and
          inter (b = 1; two regressors only); truth = fitted form: wl (hfs, zdep) and cd (all four). n in all four, pi = 1,
          sigma = 0.5. R_POWER replications. 28 cells. The check should reject here; LF and J of a true form are recorded too.

The realized distance of a cell is the median of `error` over its replications; the report gives the rejection rates against
it ("what departure is detectable at this n and first stage"), the share of forms that pass at each distance, and the coverage
of the delta-method interval (and of the bootstrap interval where computed) over all replications, over those that pass, and
over those that do not: the effect of reporting an interval only after the two tests.

Levels 1%, 5%, 10%. Standard error of a rate p over R replications: sqrt(p (1 - p) / R). When the fitted form spans the basis
of the first step the lack-of-fit test has no degree of freedom and its p-value is 1 (never a rejection); the report gives the
share of such replications and the rejection rate of LF at 5% among the others, and, in the size tables, the coverage of the
delta-method interval of the elasticity at the true form.

Records: one line per chunk of CHUNK replications of a cell, with the p-values to four decimals, the degrees of freedom of LF
and LF2, the errors, the elasticities and the cover flags. A replication that fails (an exception, or a fit that is not
finite) is recorded as failed and left out of the rates; the report counts them.

Seeds: `simulate38` hashes `phase40size-<cell>|law|design|d|n|replication|sample` by SHA-256, so cells do not share draws.
The bootstrap resamples with `derived_seed("phase40_size/boot", cell, replication)`.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.cfcheck import spline_j  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.dgp.designs38 import simulate38  # noqa: E402
from symiv.dgp.laws import Law  # noqa: E402
from symiv.expressions import variables  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402

OUT = Path(__file__).resolve().parent / "phase40" / "size"
REC = OUT / "records.jsonl"
REPORT = OUT / "report.md"

R_SIZE, R_SIZE_D2, R_POWER, BOOT_R, BOOT_REPS, CHUNK = 1000, 800, 500, 200, 199, 50
NS = (500, 1000, 2000, 4000)
PIS = (1.0, 0.4685, 0.2)
SIGMA, SIGMA_NOISY = 0.5, 1.5
GRID = (1, 4, 6, 8, 10, 12)
BOUND, MAX_NFEV = 10.0, 100
LEVELS = (0.01, 0.05, 0.10)
QUAD_R = (0.0, 0.05, 0.1, 0.2, 0.3, 0.5)
MIX_LAM = (0.0, 0.1, 0.2, 0.35, 0.5, 1.0)

_x0, _x1 = variables(2)
_a, _b, _c, _t, _A, _al, _be = sp.symbols("a b c theta A alpha beta")
FORMS = {
    "wl": Law("s40_wl", 1, _a + _b * sp.log(_x0), (_a, _b), (3.0, 1.0)),
    "power": Law("s40_power", 1, _a * _x0**_t, (_a, _t), (2.0, 0.7)),
    "hyper": Law("s40_hyper", 1, _a / (_b + _x0), (_a, _b), (6.0, 1.0)),
    "kink": Law("s40_kink", 1, _a * _x0 + _b * sp.Max(_x0 - _c, 0), (_a, _b, _c), (1.0, -0.8, 1.5)),
    "cd": Law("s40_cd", 2, _A * _x0**_al * _x1**_be, (_A, _al, _be), (1.5, 0.3, 0.5)),
}


def quad_c(r: float, pi: float) -> float:
    s = np.sqrt(1.0 + pi**2)
    return float(r * 1.0 / (s * np.sqrt(2.0) * np.sqrt(1.0 - r**2)))


def truth_of(cell: dict) -> Law:
    k = cell["kind"]
    if k in ("size", "fail"):
        return FORMS[cell["form"]]
    if k == "quad":
        c = quad_c(cell["r"], cell["pi"])
        return Law(f"s40_quad_{cell['r']}", 1, _a + _b * sp.log(_x0) + _c * sp.log(_x0) ** 2, (_a, _b, _c), (3.0, 1.0, c))
    lam = cell["lam"]
    return Law(f"s40_mix_{lam}", 1, (1 - _c) * _a / (_b + _x0) + _c * 3.0 * _x0 ** sp.Rational(-1, 2), (_a, _b, _c), (6.0, 1.0, lam))


def cells() -> list[dict]:
    out = []
    for f in FORMS:
        for pi in PIS:
            for n in NS:
                out.append(dict(kind="size", form=f, n=n, pi=pi, sigma=SIGMA, design="base", R=R_SIZE if FORMS[f].dim == 1 else R_SIZE_D2))
            for n in (1000, 2000):
                out.append(dict(kind="size", form=f, n=n, pi=pi, sigma=SIGMA_NOISY, design="base", R=R_SIZE if FORMS[f].dim == 1 else R_SIZE_D2))
    for pi in PIS:
        for n in NS:
            for r in QUAD_R:
                out.append(dict(kind="quad", form="wl", r=r, n=n, pi=pi, sigma=SIGMA, design="base", R=R_POWER,
                                boot=bool(n == 1000 and pi in PIS[:2])))
    for pi in PIS[:2]:
        for n in NS:
            for lam in MIX_LAM:
                out.append(dict(kind="mix", form="hyper", lam=lam, n=n, pi=pi, sigma=SIGMA, design="base", R=R_POWER))
    for design, par in (("hfs", dict(a=0.2)), ("hfs", dict(a=0.5)), ("zdep", {}), ("inter", {})):
        for f in ("wl", "cd"):
            if design == "inter" and f == "wl":
                continue
            for n in NS:
                out.append(dict(kind="fail", form=f, n=n, pi=1.0, sigma=SIGMA, design=design, par=par, R=R_POWER))
    for c in out:
        c["key"] = key(c)
    return out


def key(c: dict) -> str:
    extra = {"size": "", "quad": f"-r{c.get('r')}", "mix": f"-lam{c.get('lam')}", "fail": "-" + c["design"] + "".join(f"{k}{v}" for k, v in c.get("par", {}).items())}[c["kind"]]
    return f"{c['kind']}-{c['form']}{extra}-n{c['n']}-pi{c['pi']}-s{c['sigma']}"


def elasticity(f, d: int) -> float:
    """d log f / d log x_1 at x = (1, ..., 1); nan when f is not positive there."""
    h = 1e-4
    P = np.ones((3, d))
    P[1, 0], P[2, 0] = np.exp(h), np.exp(-h)
    v = np.asarray(f(P), dtype=float)
    if not np.all(np.isfinite(v)) or np.any(v <= 0):
        return float("nan")
    return float((np.log(v[1]) - np.log(v[2])) / (2 * h))


def richer(first, T: np.ndarray, n: int):
    J, q = int(first.info["J"]), int(first.info["q"])
    d = T.shape[1]
    i = min(GRID.index(J) + 2, len(GRID) - 1)
    while i > GRID.index(J) and B.n_basis_columns(d, GRID[i], q) + d * (B.CF_JV - 1) > n // 4:
        i -= 1
    return B._Basis.fit(T, GRID[i], q)(T), GRID[i]


def one(cell: dict, law: Law, form, start: np.ndarray, r: int) -> dict:
    d, n = law.dim, cell["n"]
    par = dict(pi=cell["pi"], sigma=cell["sigma"]) | cell.get("par", {})
    s = simulate38(law, n, r, cell["design"], tag=f"phase40size-{cell['key']}", **par)
    X, y, Z = B.as_2d(s.X), np.asarray(s.y, dtype=float), B.as_2d(s.Z)
    crit = multi_criterion(Z)
    first = B.fit_control_function(X, y, crit, seed=0)
    ctrl = pcf.control(X, crit)
    fit = pcf.fit_pcf(form, X, y, ctrl, [start], bound=BOUND, max_nfev=MAX_NFEV)
    if not fit.ok:
        raise RuntimeError("the fit is not finite")
    th = np.asarray(fit.theta, dtype=float)
    T = np.log(X)
    t1 = formula_tests(form, th, X, y, ctrl, crit, first.basis(T), BOUND)
    Bu, Ju = richer(first, T, n)
    t2 = formula_tests(form, th, X, y, ctrl, crit, Bu, BOUND)
    chk = spline_j(X, y, first, ctrl, crit)
    f0 = law(X)
    err = float(np.sqrt(np.mean((form(X, th) - f0) ** 2)) / f0.std())
    e0 = elasticity(lambda P: law(P), d)
    est = elasticity(lambda P: form(P, th), d)
    se = float("nan")
    if np.isfinite(est):
        g = np.zeros(len(th))
        for j in range(len(th)):
            h = np.zeros(len(th))
            h[j] = 1e-5 * (1.0 + abs(th[j]))
            g[j] = (elasticity(lambda P: form(P, th + h), d) - elasticity(lambda P: form(P, th - h), d)) / (2 * h[j])
        if np.all(np.isfinite(g)):
            se = float(np.sqrt(max(g @ t1.theta_cov @ g, 0.0)))
    out = dict(lof=t1.lof_p, df=t1.lof_df, lof2=t2.lof_p, df2=t2.lof_df, J=t1.J_p, chk=chk.p, J1=int(first.info["J"]), J2=int(Ju),
               err=err, e0=e0, est=est, se=se, capped=bool(fit.capped))
    if cell.get("boot") and r < BOOT_R:
        rng = np.random.default_rng(derived_seed("phase40_size/boot", cell["key"], r))
        draws = []
        for _ in range(BOOT_REPS):
            idx = rng.integers(0, n, n)
            try:
                cb = multi_criterion(Z[idx])
                fb = pcf.fit_pcf(form, X[idx], y[idx], pcf.control(X[idx], cb), [th], bound=BOUND, max_nfev=MAX_NFEV)
                v = elasticity(lambda P: form(P, fb.theta), d) if fb.ok else float("nan")
            except Exception:
                v = float("nan")
            draws.append(v)
        draws = np.array(draws)
        good = np.isfinite(draws)
        if good.mean() >= 0.9:
            out["blo"], out["bhi"] = float(np.quantile(draws[good], 0.025)), float(np.quantile(draws[good], 0.975))
        else:
            out["blo"] = out["bhi"] = float("nan")
    return out


FIELDS = ("lof", "df", "lof2", "df2", "J", "chk", "J1", "J2", "err", "e0", "est", "se", "capped", "blo", "bhi")


def run_chunk(cell: dict, r0: int, r1: int) -> dict:
    law = truth_of(cell)
    fl = FORMS[cell["form"]]
    form, start = fl.parametric, np.array(fl.values, dtype=float)
    rows, failed, t0 = [], [], time.time()
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        for r in range(r0, r1):
            try:
                rows.append((r, one(cell, law, form, start, r)))
            except Exception:
                failed.append([r, traceback.format_exc().strip().splitlines()[-1][:200]])

    def col(k):
        v = [row.get(k) for _, row in rows]
        if all(x is None for x in v):
            return None
        return [None if x is None or (isinstance(x, float) and not np.isfinite(x)) else (int(x) if isinstance(x, (bool, int, np.integer)) else round(float(x), 4)) for x in v]

    rec = dict(cell=cell["key"], r0=r0, r1=r1, reps=[r for r, _ in rows], failed=failed, secs=round(time.time() - t0, 2))
    for k in FIELDS:
        c = col(k)
        if c is not None:
            rec[k] = c
    return rec


def read() -> list[dict]:
    return [json.loads(x) for x in REC.read_text(encoding="utf-8").splitlines() if x.strip()] if REC.exists() else []


def chunks(cell: dict) -> list[tuple[int, int]]:
    return [(a, min(a + CHUNK, cell["R"])) for a in range(0, cell["R"], CHUNK)]


def count() -> None:
    C = cells()
    keys = [c["key"] for c in C]
    assert len(set(keys)) == len(keys)
    by = {}
    for c in C:
        by.setdefault(c["kind"], []).append(c)
    for k, v in by.items():
        print(f"{k}: {len(v)} cells, {sum(c['R'] for c in v)} replications, bootstraps in {sum(bool(c.get('boot')) for c in v)} cells")
    print(f"all: {len(C)} cells, {sum(c['R'] for c in C)} replications, {sum(len(chunks(c)) for c in C)} chunks")
    for pi in PIS:
        print(f"pi = {pi}: first-stage R2 = {pi**2 / (1 + pi**2):.3f}; quad c = " + ", ".join(f"{quad_c(r, pi):.4f}" for r in QUAD_R))


def timing() -> None:
    C = cells()
    for f, n in [(f, n) for f in ("wl", "kink", "cd") for n in NS]:
        c = next(x for x in C if x["kind"] == "size" and x["form"] == f and x["n"] == n and x["pi"] == 1.0 and x["sigma"] == SIGMA)
        rec = run_chunk(c, 0, 10)
        print(f"{f} n={n}: {rec['secs'] / 10:.3f} s per replication, failed {len(rec['failed'])}", flush=True)
    c = next(x for x in C if x.get("boot"))
    rec = run_chunk(c, 0, 3)
    print(f"bootstrap cell {c['key']}: {rec['secs'] / 3:.2f} s per replication", flush=True)


def run(limit: int | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    done = {(r["cell"], r["r0"]) for r in read()}
    todo = [(c, a, b) for c in cells() for a, b in chunks(c) if (c["key"], a) not in done][:limit]
    total, t0, fails = len(todo), time.time(), 0
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} chunks to do ({len(done)} done)", flush=True)
    for i, (c, a, b) in enumerate(todo, 1):
        try:
            rec = run_chunk(c, a, b)
        except Exception:
            fails += 1
            print(f"{c['key']} [{a}, {b}) ERROR {traceback.format_exc().strip().splitlines()[-1][:200]}", flush=True)
            continue
        with REC.open("a", encoding="utf-8") as f:
            f.write(json.dumps(rec) + "\n")
        el = time.time() - t0
        if i % 10 == 0 or i == total:
            print(f"[{i}/{total}] {c['key']} [{a}, {b}) {rec['secs']:.0f}s, failed {len(rec['failed'])}  {el:.0f}s elapsed, about {el / i * (total - i) / 3600:.2f} h left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {total - fails} chunks written, {fails} failed", flush=True)
    return 1 if fails else 0


# ------------------------------------------------------------------ the report


def gather() -> dict[str, dict]:
    by: dict[str, dict] = {}
    for r in read():
        g = by.setdefault(r["cell"], {k: [] for k in FIELDS} | {"failed": 0, "secs": 0.0, "n": 0})
        m = len(r["reps"])
        g["n"] += m
        g["failed"] += len(r["failed"])
        g["secs"] += r["secs"]
        for k in FIELDS:
            g[k] += r.get(k) or [None] * m
    for g in by.values():
        for k in FIELDS:
            g[k] = np.array([np.nan if x is None else x for x in g[k]], dtype=float)
    return by


def rate(p: np.ndarray, level: float) -> tuple[float, float, int]:
    p = p[np.isfinite(p)]
    if not len(p):
        return float("nan"), float("nan"), 0
    x = float(np.mean(p < level))
    return x, float(np.sqrt(x * (1 - x) / len(p))), len(p)


def fr(x: tuple) -> str:
    return "-" if not x[2] else f"{100 * x[0]:.1f} ({100 * x[1]:.1f})"


def cover(g: dict, mask: np.ndarray, boot: bool = False) -> str:
    if boot:
        ok = mask & np.isfinite(g["blo"]) & np.isfinite(g["bhi"]) & np.isfinite(g["e0"])
        hit = (g["blo"] <= g["e0"]) & (g["e0"] <= g["bhi"])
    else:
        ok = mask & np.isfinite(g["est"]) & np.isfinite(g["se"]) & np.isfinite(g["e0"])
        hit = np.abs(g["est"] - g["e0"]) <= 1.96 * g["se"]
    return f"{100 * hit[ok].mean():.0f}% of {int(ok.sum())}" if ok.sum() else "-"


def report() -> None:
    by, C = gather(), cells()
    have = [c for c in C if c["key"] in by]
    L = ["# Phase 40: size and power of the tests at fixed forms", "",
         f"Written by `experiments/phase40_size.py --part report` from {len(have)} of {len(C)} cells "
         f"({sum(by[c['key']]['n'] for c in have)} replications, {sum(by[c['key']]['failed'] for c in have)} failed; "
         f"{sum(by[c['key']]['secs'] for c in have) / 3600:.1f} hours of one process). Rates in percent with the Monte Carlo standard error "
         "in parentheses. LF: lack of fit against the basis of the first step; LF2: against the richer basis; J; check: the check of the "
         "control-function condition; 'not passed': LF or J rejects at 5%.", ""]

    def size_table(title: str, rows: list[dict], label) -> None:
        L.extend([f"## {title}", "", "| cell | R | LF 1% | LF 5% | LF 10% | LF df = 0 | LF 5%, df > 0 | LF2 1% | LF2 5% | LF2 10% | J 1% | J 5% | J 10% | not passed | not passed, LF2 | check 1% | check 5% | check 10% | coverage (delta) |",
                  "|---|---:|" + "---:|" * 17])
        for c in rows:
            g = by[c["key"]]
            notp = rate(np.where(np.isfinite(g["lof"]) & np.isfinite(g["J"]), np.minimum(g["lof"], g["J"]), np.nan), 0.05)
            notp2 = rate(np.where(np.isfinite(g["lof2"]) & np.isfinite(g["J"]), np.minimum(g["lof2"], g["J"]), np.nan), 0.05)
            L.append(f"| {label(c)} | {g['n']} | " + " | ".join(fr(rate(g["lof"], a)) for a in LEVELS) + f" | {100 * np.mean(g['df'] == 0):.0f}% | {fr(rate(g['lof'][g['df'] > 0], 0.05))} | "
                     + " | ".join(fr(rate(g["lof2"], a)) for a in LEVELS) + " | " + " | ".join(fr(rate(g["J"], a)) for a in LEVELS)
                     + f" | {fr(notp)} | {fr(notp2)} | " + " | ".join(fr(rate(g["chk"], a)) for a in LEVELS) + f" | {cover(g, np.isfinite(g['lof']))} |")
        L.append("")

    for f in FORMS:
        rows = [c for c in have if c["kind"] == "size" and c["form"] == f]
        if rows:
            size_table(f"Size: the true form `{f}` is fitted", rows, lambda c: f"n = {c['n']}, pi = {c['pi']}, sigma = {c['sigma']}")
    rows = [c for c in have if c["kind"] == "fail"]
    if rows:
        size_table("The control-function condition fails: the true form is fitted", rows,
                   lambda c: f"{c['design']} {c.get('par') or ''} {c['form']}, n = {c['n']}")

    def power_table(title: str, kind: str, step: str) -> None:
        rows = [c for c in have if c["kind"] == kind]
        if not rows:
            return
        L.extend([f"## {title}", "", f"| pi | n | {step} | R | median error | LF 5% | LF2 5% | J 5% | passes | passes, LF2 | within 0.1-0.3 and passes | "
                  "coverage (delta): all | passed | not passed | coverage (bootstrap): all | passed | not passed |", "|---:|---:|---:|---:|---:|" + "---:|" * 12])
        for c in rows:
            g = by[c["key"]]
            ok = np.isfinite(g["lof"]) & np.isfinite(g["J"])
            passed = ok & (g["lof"] >= 0.05) & (g["J"] >= 0.05)
            passed2 = ok & np.isfinite(g["lof2"]) & (g["lof2"] >= 0.05) & (g["J"] >= 0.05)
            band = ok & (g["err"] >= 0.1) & (g["err"] <= 0.3)
            L.append(f"| {c['pi']} | {c['n']} | {c.get('r', c.get('lam'))} | {g['n']} | {np.nanmedian(g['err']):.3f} | {fr(rate(g['lof'], 0.05))} | {fr(rate(g['lof2'], 0.05))} | "
                     f"{fr(rate(g['J'], 0.05))} | {100 * passed[ok].mean():.1f} | {100 * passed2[ok].mean():.1f} | "
                     + (f"{100 * passed[band].mean():.0f}% of {int(band.sum())}" if band.sum() else "-")
                     + f" | {cover(g, ok)} | {cover(g, passed)} | {cover(g, ok & ~passed)} | {cover(g, ok, True)} | {cover(g, passed, True)} | {cover(g, ok & ~passed, True)} |")
        L.append("")

    power_table("Power: Working-Leser is fitted, the truth has a term in (log x)^2 (r: the population distance of the best line)", "quad", "r")
    power_table("Power: the hyperbola is fitted, the truth is a mixture with a power law (lam: the weight of the power law)", "mix", "lam")
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[:6]))
    print(f"-> {REPORT}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("count", "time", "run", "report"), required=True)
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.part == "count":
        count()
    elif a.part == "time":
        timing()
    elif a.part == "run":
        sys.exit(run(a.limit))
    else:
        report()
