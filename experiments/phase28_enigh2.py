"""Phase 28: Engel curves with two regressors on ENIGH 2022, budget share = f(per-capita expenditure, household size)
+ u, by the procedure P of Phase 26, with per-capita expenditure endogenous and household size exogenous.

    python experiments/phase28_enigh2.py --part count                 # prints the design; writes nothing
    python experiments/phase28_enigh2.py --part run --workers 1       # P on the sample and on each half; resumable -> phase28/runs.jsonl
    python experiments/phase28_enigh2.py --part analyse --workers 1   # baselines, functionals, hold-out; resumable -> phase28/analysis.jsonl
    python experiments/phase28_enigh2.py --part report                # -> phase28/summary.md
    --shares food_home ...   only these shares (default: the eight of phase10_enigh.SHARES)
    --rows N                 a seeded random subsample of N households (a test of the code; needs --out)
    --out DIR                the output folder (default experiments/phase28)

The smoke test of the code: parts run, analyse and report with --rows 3000 --shares food_home --workers 1
--out experiments/phase28/smoke2. Its records test the code; they are not evidence and nothing reads them.

Why. The applications of the paper have one regressor (phase10_enigh.py and its successors: a budget share as a
function of log total expenditure). With two regressors the same survey gives two economic quantities: the
expenditure elasticity of a good at fixed household size, and the effect of household size on its budget share at
fixed per-capita expenditure, the quantity studied by Deaton and Paxson (1998, Journal of Political Economy,
"Economies of scale, household size, and the demand for food"). Phase 26 measures the procedure for d = 2 on
simulated laws; this is the real case.

WHAT IS FIXED (this file is committed before the run on the full sample; the smoke test on a subsample of 3,000
households, written to phase28/smoke2/, is a test of the code and is not read by the analysis):

Sample        `phase10_enigh.load()`, called, not copied: nuclear households whose head is aged 25 to 55, with positive
              wage and salary income and positive monetary expenditure; 32,007 households in 9,003 primary sampling
              units. The survey weights are not used.
Outcomes      the eight budget shares of `phase10_enigh.SHARES` (a category's share of quarterly monetary expenditure).
Regressors    in formulas x0 and x1 (PySR's names):
                x0  per-capita quarterly monetary expenditure in tens of thousands of pesos,
                    gasto_mon / tot_integ / 10,000 (median 0.93 on the full sample): endogenous (measurement error and
                    infrequent purchases, as in phase10_enigh.py);
                x1  household size, tot_integ (2 to 12): exogenous.
              Why this unit: the elasticity and dw/dlog x1 of a function do not depend on the units of its regressors,
              but the bound |c| <= 10 on the constants (the default bound of symiv.selection.score, symiv.gmm.fit_gmm
              and identification_report, used for the refits, the S statistics and the AR intervals) does: a shift
              x0 + c or a factor c*x0 means one thing when x0 is near 1 and another when it is near 100. With x0 in tens
              of thousands of pesos its median is about 1, as the regressors of the simulations of Phase 26 are, so the
              bound has the meaning it has there. In a first smoke test, with x0 in hundreds of pesos (median about
              93; records in phase28/smoke/, written by the version of this file before the unit was changed), 26 of
              the 75 refitted candidates ended with a constant at the bound (shifts x0 + 10, and powers
              10/x0**0.02 standing in for a logarithm); with x0 in tens of thousands of pesos, 8 of 79 did (mostly
              the powers, which no unit removes).
Instruments   Z = (log of per-capita quarterly wages and salaries in the unit of x0, log(sueldos / tot_integ / 10,000);
              log household size). Instrument basis `symiv.criteria.multi.multi_criterion(Z)` (K = 36 on the full
              sample; the size column has eleven values and enters as dummies). Household size is its own instrument:
              the first-stage residual of log x1 is zero up to rounding. The unit of the wages adds a constant to the
              first column of Z; multi_criterion standardizes each column before it places the quantile knots, so the
              basis spans the same space up to rounding, though not bitwise (checked against hundreds of pesos: on the
              full sample K = 36 in both, the cosines of the principal angles between the two bases are within 1e-13 of
              1, and ||A'r||^2 at a random vector r agrees to 12 digits; on the first 1,500 rows the orthonormalized
              basis came out rotated within the same column space, which changes no statistic).
Dependence    the criterion is `symiv.criteria.clustered(multi_criterion(Z), upm)`: every moment variance of P (the
              pilot weight, the J of the refits, the two-step fits, S statistics, AR intervals and Wald standard errors
              of the identification report) and of the hold-out AR statistics is the cluster-robust one by primary
              sampling unit, as in phase10_enigh.py. The functions of symiv take any criterion and compute these
              variances by `MomentCriterion.variance`, which sums within clusters when the criterion is clustered.
              Phase 26 uses the robust (independent-observations) weight; this is the one difference in P's statistics.
              The baselines use only the instrument matrix A or Z, so clustering does not enter them.
First step    `symiv.baselines.multi_exog.fit_control_function_exog(X, y, crit, exogenous=[1], seed=work seed)`: the
              control-function spline of `symiv.baselines.multi.fit_control_function` with a residual spline for log x0
              only (the spline in the residual of log x1 would be built on rounding noise). Its fitted values at the
              sample points are the target of the library and of the searches.
Procedure P   `phase26.run_task` at d = 2 without what needs a known law (the test of the true form, the oracle),
              using phase26's functions and constants:
                pilot      `symiv.gmm.pilot_weight(X, y, crit, kind=selection.WEIGHT)` (kind "robust": with the
                           clustered criterion, the cluster-robust weight of the sieve-2SLS pilot residuals);
                library    `phase26.library(2, X, target, work seed)`: the 40 best of the 245 forms of
                           `symiv.library_compose` by least squares to the target (at most 1,000 random rows);
                searches   three squared-error PySR searches on (X, target), `phase25_common.search_front` with
                           phase26.MAXSIZE = 15 and phase26.NITERATIONS = 40, named c1, c2, c3, each with
                           random_state = derived_seed("phase28/search", share, sample, name); not reproducible from
                           the seed (PySR is multithreaded), so the fronts are saved (search_cache/);
                candidates the templates `symiv.templates_multi.templates_for(2)` + the 40 library forms + the three
                           fronts, identical SymPy strings merged;
                refit      each candidate by `symiv.selection.score(expr, X, y, crit, n_starts=4, seed=work seed,
                           weight=pilot weight, structure=selection.STRUCTURE)`;
                selection  the smallest score (ties: fewer constants, then fewer nodes) among the finite scores;
                report     `symiv.identification.identification_report(selected formula, all candidates, X, y, crit,
                           seed=work seed)` with its defaults; the verdict is the report's (for d > 1 phase26 counts
                           "identified" as positive). The S minimizer of each candidate, which the report does not
                           return, is kept by wrapping `symiv.identification.s_statistic` during the call, as
                           phase17_enigh.py does (the wrapper returns what the function returns).
                check      `symiv.reduced_form_multi.control_function_deviation_multi`, recorded only, as phase26 does
                           for d > 1 (not clustered); here its residual spline for household size is also built on
                           rounding noise, so it is not interpreted.
              Arms recorded as phase26 does (`phase26.SETS`; their candidates are scored once, in the refit of P):
                T templates, LT library + templates, ST the three searches + templates; selection only, no report.
              The arm O and the oracle of phase26 are not computed.
Samples of P  the whole sample ("full"), and each half of the hold-out ("half1", "half2"): the run units. On the halves
              P is run up to its selection (first step, library, searches, refits, selection, arms); the report and
              the check are not run there, because the hold-out uses the selected formula only.
Seeds         derived_seed("phase28/work", share, sample): the first step, library, refits and report of a run unit
              (the pilot weight keeps its default seed, as in phase26.run_task), and the baselines fitted on that
              sample; derived_seed("phase28/search", share, sample, name);
              derived_seed("phase28/split") for the hold-out; derived_seed("phase28/rows", N) for --rows. All recorded;
              --part count checks that they are distinct.
Baselines     fitted on the whole sample and on each half, with the same criterion (or Z), by the functions of
              `phase26.baseline_fits(2)`: sieve_tensor (cross-validated tensor sieve), pen (penalized P-spline sieve,
              kind "tensor"), kiv and rkhs (tuned kernel IV and RKHS minimax, whose instrument kernel is on the two
              columns of Z: they do not use the sieve basis), loglin (2SLS of w on 1, log x0, log x1: the Working-Leser
              form with a household-size shift) and translog (2SLS, quadratic in the logs with the cross term); and cf,
              the first step of P above (in place of phase26's cf).
Functionals   for P (its selected formula with the constants of the selection step), the arms T, LT, ST and each
              baseline: the fitted share w, dw/dlog x0 and dw/dlog x1 (central differences in log x with step 1e-3,
              `symiv.metrics_multi.log_gradient`), the expenditure elasticity 1 + (dw/dlog x0)/w, and dw/dlog x1 (the
              effect of household size at fixed per-capita expenditure). At the median point (the sample medians of x0
              and x1) and averaged over the interior points (the households whose two regressors are both between
              their 5th and 95th sample percentiles, inclusive: the definitions of `symiv.metrics_multi`). The
              elasticity is defined where the fitted share is above 5% of the sample sd of the share (the floor of
              metrics_multi for laws in levels, with the outcome's sd in place of the law's): interior points below
              it are left out of its mean and their share is recorded; if they are more than half, no mean is given;
              at the median point a share below the floor gives no elasticity. A non-finite value at an interior point
              leaves the means of w and of the derivatives undefined.
Set range     the forms the report does not reject: the selected form if its S test does not reject it, and every
              other candidate with S <= critical value; each at the constants that minimise its S statistic (the fit
              the report tests and measures distances with, as in phase17_enigh.py). Reported: each form, and the
              range (minimum to maximum over the forms) of w, the elasticity and dw/dlog x1 at the median point.
              Two counts: the forms not rejected, and the distinct functions in the set. One function can be written
              as several forms (the template addlog and the library's form sum(log,log) are both a + b log x0 +
              c log x1, with the constants in another order, and both can be candidates), so the forms are merged
              greedily: in increasing order of S, a form is counted unless its fit (at its S minimizer) is within 0.01
              of a form already counted, and then it is recorded as the same function as the nearest such form. The
              distance between two fits is the root mean square of their difference over the sample (every point,
              none trimmed) divided by the sample sd of the share. A form whose values are not all finite on the
              sample is counted and not merged. This is not the identification report's distance, which is measured
              from the selected formula only (at its two-step fit), in sd of the selected function (floored at 0.1 sd
              of the share), leaving out the 5% largest differences; a distance between every pair is needed here,
              and the sd of the share is a scale common to all pairs.
Hold-out      the primary sampling units of the sample are split at random into two halves (phase10_enigh.holdout's
              rule: the first half of a permutation of the sorted unit labels, with the split seed). Each estimator
              fitted on one half (P: the selected formula with its constants from that half; the arms likewise; the
              baselines) is tested on the other half by the Anderson-Rubin statistic of its moment conditions,
              `symiv.identification.ar_statistic` at the fitted function, with that half's criterion
              `clustered(multi_criterion(Z_half), upm_half)`, against the 5% critical value of chi-squared with that
              K; then the halves swap. As in phase10_enigh.py, the estimation error of the constants or of the fitted
              function makes the test reject somewhat too often, so passing it is the conservative outcome.
Report        `--part report`: summary.md with the samples, P (selection, verdict, set with its two counts, and
              range), the functionals at the median point and over the interior, the hold-out statistics,
              worker-seconds and failures; and, for each run on the whole sample, the candidates with a refitted
              constant at the bound (|c| >= 10 - 1e-6 at the constants of the refit) and the forms of the set with
              one at their S minimizer.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase25_common as C  # noqa: E402  (sets the thread variables before NumPy and Julia load)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from contextlib import contextmanager  # noqa: E402
from functools import lru_cache  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase10_enigh as E  # noqa: E402
import phase26 as P26  # noqa: E402
from symiv import selection  # noqa: E402
from symiv.baselines.multi_exog import fit_control_function_exog  # noqa: E402
from symiv.criteria import clustered  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.identification import ar_statistic, identification_report  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402
from symiv.reduced_form_multi import control_function_deviation_multi  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

OUT_DEFAULT = Path(__file__).parent / "phase28"
SHARES = tuple(E.SHARES)
SAMPLES = ("full", "half1", "half2")
D = 2
EXOGENOUS = (1,)  # household size
ARMS = ("P", "T", "LT", "ST")
SETS = {name: P26.SETS[name] for name in ARMS}
BASELINES = ("sieve_tensor", "pen", "kiv", "rkhs", "cf", "loglin", "translog")
PESOS = 10_000.0  # the unit of per-capita expenditure and of per-capita wages (module docstring, Regressors)
BOUND = 10.0  # the bound on the constants: the default of selection.score, gmm.fit_gmm and identification_report
AT_BOUND = 1e-6  # a constant is at the bound when |c| >= BOUND - AT_BOUND
MERGE = 0.01  # two forms of the set are one function when their fits are within MERGE sd of the share (Set range)
H = 1e-3  # step of the central differences in log x (the default of metrics_multi.log_gradient)
FLOOR = 0.05  # the elasticity is defined where the fitted share is above FLOOR x the sample sd of the share
LEVEL = 0.95
MAX_REASONS = 20
LABEL = {"P": "P: library + 3 searches on the first step + templates", "T": "T: templates", "LT": "LT: library + templates",
         "ST": "ST: 3 searches + templates", "sieve_tensor": "tensor sieve (CV)", "pen": "penalized P-spline sieve", "kiv": "kernel IV (tuned)",
         "rkhs": "RKHS minimax", "cf": "control-function spline (P's first step)", "loglin": "Working-Leser + size shift (2SLS)",
         "translog": "quadratic in logs (2SLS translog)"}
FNAMES = (("share", "w"), ("d_logexp", "dw/dlog x0"), ("elasticity", "elasticity"), ("d_logsize", "dw/dlog x1"))


# ------------------------------------------------------------------ data, units and seeds


def split_seed() -> int:
    return derived_seed("phase28/split")


def rows_seed(rows: int) -> int:
    return derived_seed("phase28/rows", int(rows))


def work_seed(u: dict) -> int:
    return derived_seed("phase28/work", u["share"], u["sample"])


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase28/search", u["share"], u["sample"], name)


@lru_cache(maxsize=None)
def sample(rows: int | None) -> dict:
    """The arrays of the sample (or of the seeded subsample of `rows` households) and the masks of its halves."""
    d = E.load()
    n_all = len(d)
    if rows:
        if not 0 < rows < n_all:
            raise SystemExit(f"--rows must be between 1 and {n_all - 1}")
        idx = np.sort(np.random.default_rng(rows_seed(rows)).choice(n_all, size=rows, replace=False))
        d = d.iloc[idx].reset_index(drop=True)
    size = d["tot_integ"].to_numpy(float)
    X = np.column_stack([d["gasto_mon"].to_numpy(float) / size / PESOS, size])
    Z = np.column_stack([np.log(d["sueldos"].to_numpy(float) / size / PESOS), np.log(size)])
    psus = np.unique(d["upm"].to_numpy())  # the rule of phase10_enigh.holdout, with the split seed
    first = set(np.random.default_rng(split_seed()).permutation(psus)[: len(psus) // 2])
    half1 = d["upm"].isin(first).to_numpy()
    return dict(X=X, Z=Z, psu=d["upm"].to_numpy(), Y={s: d[s].to_numpy(float) for s in SHARES}, n_all=n_all,
                masks={"full": np.ones(len(d), bool), "half1": half1, "half2": ~half1})


def arrays(u: dict):
    s = sample(u["rows"])
    m = s["masks"][u["sample"]]
    return s["X"][m], s["Y"][u["share"]][m], s["Z"][m], s["psu"][m]


def criterion(Z: np.ndarray, psu: np.ndarray):
    return clustered(multi_criterion(Z), psu)


def units(shares, rows) -> list[dict]:
    """The whole-sample units first (they carry the results), then the halves of the hold-out."""
    return ([dict(share=s, sample="full", rows=rows) for s in shares]
            + [dict(share=s, sample=h, rows=rows) for s in shares for h in ("half1", "half2")])


def key(r: dict) -> tuple:
    return (r["share"], r["sample"])


def check_rows(records: list[dict], rows, path: Path) -> None:
    other = {r.get("rows") for r in records} - {rows}
    if other:
        raise SystemExit(f"{path} holds records with rows = {sorted(other, key=str)}, this call has rows = {rows}: use another --out")


def points(X: np.ndarray):
    """The median point and the interior points of `symiv.metrics_multi`."""
    med = np.median(X, axis=0)
    lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
    return med, lo, hi, np.all((X >= lo) & (X <= hi), axis=1)


def jsonable(v):
    if isinstance(v, dict):
        return {str(k): jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, np.ndarray)):
        return [jsonable(x) for x in v]
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v)
    return v


def num(v) -> float | None:
    v = float(v)
    return v if np.isfinite(v) else None


def at_bound(theta) -> bool:
    """Whether one of the constants is at the bound |c| = BOUND (None, a failed refit: no)."""
    return theta is not None and any(abs(t) >= BOUND - AT_BOUND for t in theta)


# ------------------------------------------------------------------ the count


def count(shares, rows) -> None:
    s = sample(rows)
    X, Z, psu = s["X"], s["Z"], s["psu"]
    print(f"Phase 28 design: {'a seeded random subsample of ' + format(rows, ',') + ' of the ' if rows else 'all '}{s['n_all']:,} households of "
          f"phase10_enigh.load(); shares: {', '.join(shares)}")
    print("regressors: x0 = per-capita quarterly monetary expenditure (tens of thousands of pesos), endogenous; x1 = household size, exogenous")
    print(f"  x0: 5th, 50th, 95th percentiles {np.quantile(X[:, 0], [0.05, 0.5, 0.95]).round(3).tolist()}, range {X[:, 0].min():.4f} to {X[:, 0].max():.2f}")
    vals, cnt = np.unique(X[:, 1], return_counts=True)
    print("  x1: " + ", ".join(f"{int(v)}: {c}" for v, c in zip(vals, cnt)))
    print("instruments: log per-capita wages and salaries (tens of thousands of pesos), log household size; basis multi_criterion, clustered by upm")
    for h in SAMPLES:
        m = s["masks"][h]
        crit = multi_criterion(Z[m])
        T = np.log(X[m])
        V = T - crit.A @ (crit.A.T @ T)
        r2 = 1 - V.var(axis=0) / T.var(axis=0)
        print(f"  {h:5s}: {int(m.sum()):6,} households, {len(np.unique(psu[m])):5,} PSUs, K = {crit.K}; first-stage R^2 of log x0 {r2[0]:.3f}; "
              f"residual sd of log x1 {V[:, 1].std():.1e} (zero up to rounding: household size is its own instrument)")
    med, lo, hi, inner = points(X)
    print(f"median point (x0, x1) = ({med[0]:.4f}, {med[1]:.0f}); interior box x0 in [{lo[0]:.4f}, {hi[0]:.4f}], x1 in [{lo[1]:.0f}, {hi[1]:.0f}]: "
          f"{int(inner.sum()):,} households")
    for sh in shares:
        y = s["Y"][sh]
        print(f"  {sh:17s} mean share {y.mean():.4f}, sd {y.std():.4f}, zero in {100 * (y == 0).mean():.1f}%")
    us = units(shares, rows)
    print(f"run units: {len(us)} ({len(shares)} whole-sample, {2 * len(shares)} halves); PySR searches: {3 * len(us)}; identification reports: "
          f"{len(shares)} (whole sample only)")
    print(f"analysis units: {2 * len(shares)} ({len(shares)} whole-sample: baselines and functionals; {len(shares)} hold-out: baselines on each half, "
          "AR statistics on the other)")
    seeds = [split_seed()] + ([rows_seed(rows)] if rows else []) + [x for u in us for x in (work_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    print(f"derived seeds: {len(seeds)}, distinct: {all_distinct(seeds)}")


# ------------------------------------------------------------------ one run unit: P on one sample

_FIRST = True  # the first search of a process compiles Julia's code; its time is recorded as such


def cache_file(out: Path, u: dict) -> Path:
    p = Path(out) / "search_cache"
    p.mkdir(parents=True, exist_ok=True)
    return p / f"{u['share']}_{u['sample']}.jsonl"


@contextmanager
def capture_s(calls: list):
    """For the duration of an identification report: keep (form, S, S minimizer) of every S statistic it computes."""
    import symiv.identification as I

    orig = I.s_statistic

    def recording(form, X, y, crit, theta0, *a, **k):
        out = orig(form, X, y, crit, theta0, *a, **k)
        calls.append((form, float(out[0]), np.array(out[1], dtype=float)))
        return out

    I.s_statistic = recording
    try:
        yield
    finally:
        I.s_statistic = orig


def screened_set(calls: list, rep, sel: dict) -> list[dict]:
    """The forms the report does not reject, each at its S minimizer (module docstring)."""
    if len(calls) != 1 + len(rep.candidates) or abs(calls[0][1] - rep.S_selected) > 1e-9:
        raise RuntimeError(f"{len(calls)} S statistics for {len(rep.candidates)} candidates and the selected formula")
    members = []
    form0, S0, th0 = calls[0]
    if S0 <= rep.critical:
        members.append(dict(role="selected", candidate=sel["expr"], form=str(form0.form), fitted=str(form0.expr(th0)), theta=th0.tolist(), S=S0,
                            distance=0.0))
    for (form, S, th), ch in zip(calls[1:], rep.candidates):
        if abs(S - ch.S) > 1e-9:
            raise RuntimeError("the S statistics and the candidates of the report do not match")
        if ch.in_set:
            members.append(dict(role="candidate", candidate=ch.expr, form=str(form.form), fitted=str(form.expr(th)), theta=th.tolist(), S=S,
                                distance=float(ch.distance)))
    return members


def run_task(u: dict, out: str) -> dict:
    """`phase26.run_task` for d = 2 on one sample of the application, without the test of the true form and the
    oracle (module docstring)."""
    global _FIRST
    warnings.filterwarnings("ignore")
    rec = dict(u, pid=os.getpid())
    try:
        t0 = time.time()
        X, y, Z, psu = arrays(u)
        ws = work_seed(u)
        full = u["sample"] == "full"
        secs = {}
        t = time.time()
        crit = criterion(Z, psu)
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        secs["pilot"] = time.time() - t
        t = time.time()
        cf = fit_control_function_exog(X, y, crit, EXOGENOUS, seed=ws)
        target = cf(X)
        secs["cf"] = time.time() - t
        t = time.time()
        lib = P26.library(D, X, target, ws)
        secs["library"] = time.time() - t
        cfile = cache_file(Path(out), u)
        done = {r["name"]: r for r in P26.read(cfile) if "error" not in r}
        searches = {}
        for name in P26.SRC_C:
            if name not in done:
                t = time.time()
                r = dict(name=name, kind="c", random_state=search_seed(u, name), first_in_process=_FIRST)
                try:
                    r.update(C.search_front(X, target, P26.MAXSIZE, P26.NITERATIONS, random_state=r["random_state"]))
                except Exception:
                    r.update(exprs=[], error=traceback.format_exc())
                _FIRST = False
                r["secs"] = time.time() - t
                with cfile.open("a") as f:
                    f.write(json.dumps(r) + "\n")
                done[name] = r
            searches[name] = done[name]
        failed = [g for g in searches if "error" in searches[g]]
        if failed:
            raise RuntimeError(f"searches failed: {failed}: " + searches[failed[0]]["error"].strip().splitlines()[-1])
        sources: dict[str, set] = {}
        for name, r in searches.items():
            for e in r["exprs"]:
                sources.setdefault(C.canon(e), set()).add(name)
        for r in lib:
            sources.setdefault(C.canon(r["expr"]), set()).add("lib")
        for e in templates_for(D).values():
            sources.setdefault(C.canon(e), set()).add("T")
        cands = []
        for expr, src in sources.items():
            c = dict(expr=expr, src=sorted(src), nodes=n_nodes(expr))
            t = time.time()
            try:
                sc = score(expr, X, y, crit, n_starts=4, seed=ws, weight=W, structure=selection.STRUCTURE)
                c.update(p=sc.n_constants, J=float(sc.fit.J), score=float(sc.mmsc), structure=float(sc.structure), fitted=str(sc.fitted_expr),
                         theta=[float(v) for v in sc.fit.theta])
            except Exception as ex:
                c.update(p=-1, J=float("inf"), score=float("inf"), structure=0.0, fitted=None, theta=None, failed=repr(ex)[:300])
            c["refit_secs"] = time.time() - t
            cands.append(c)
        sets = {}
        for name, members in SETS.items():
            pool = [c for c in cands if members & set(c["src"])]
            fin = [c for c in pool if np.isfinite(c["score"]) and c["fitted"] is not None]
            st = dict(n_candidates=len(pool), n_finite=len(fin))
            arm = secs["pilot"] + sum(c["refit_secs"] for c in pool)
            if members & ({"lib"} | set(P26.SRC_C)):
                arm += secs["cf"]
            if "lib" in members:
                arm += secs["library"]
            arm += sum(searches[g]["secs"] for g in members if g in searches)
            if fin:
                sel = sorted(fin, key=lambda c: (c["score"], c["p"], c["nodes"]))[0]
                st.update(found=sel["expr"], expr=sel["fitted"], origin=sel["src"], p=sel["p"], nodes=sel["nodes"], J=sel["J"], score=sel["score"])
                if name == "P" and full:
                    t = time.time()
                    calls: list = []
                    try:
                        with capture_s(calls):
                            rep = identification_report(sel["fitted"], [c["expr"] for c in pool], X, y, crit, seed=ws)
                        st.update(verdict=rep.verdict, S_selected=float(rep.S_selected), critical=float(rep.critical), max_distance=float(rep.max_distance),
                                  n_in_set=sum(ch.in_set for ch in rep.candidates), n_checked=len(rep.candidates),
                                  first_stage_F=[float(f) for f in np.atleast_1d(rep.first_stage.F)],
                                  first_stage_r2=[float(v) for v in np.atleast_1d(rep.first_stage.r2)],
                                  theta=[float(v) for v in rep.theta], se=[float(v) for v in rep.se], ar_intervals=jsonable(rep.ar_intervals),
                                  ar_bounded=jsonable(rep.ar_bounded), reasons=rep.reasons[:MAX_REASONS], n_reasons=len(rep.reasons),
                                  checks=[dict(expr=ch.expr, S=float(ch.S), in_set=bool(ch.in_set), distance=float(ch.distance)) for ch in rep.candidates])
                        st["screened"] = screened_set(calls, rep, sel)
                    except Exception:
                        st["report_error"] = traceback.format_exc()[-2000:]
                    st["report_secs"] = time.time() - t
                    t = time.time()
                    try:
                        chk = control_function_deviation_multi(parametrize(sel["fitted"], D), X, y, Z)
                        st["check"] = {k: float(v) for k, v in chk.items()}
                    except Exception:
                        st["check_error"] = traceback.format_exc()[-2000:]
                    st["check_secs"] = time.time() - t
                    st["amended"] = bool(st.get("verdict") == "identified" and st.get("check", {}).get("dev", np.inf) <= P26.THRESHOLD)
                    st["positive"] = st.get("verdict") == "identified"
                    arm += st["report_secs"] + st["check_secs"]
            st["worker_secs"] = arm
            sets[name] = st
        rec.update(n=len(y), psus=int(len(np.unique(psu))), K=crit.K, clustered=crit.cluster_sum is not None, work_seed=ws,
                   weight_rank=int(np.linalg.matrix_rank(W)), cf_info=jsonable(cf.info),
                   searches={g: dict(secs=r["secs"], n=len(r["exprs"]), random_state=r["random_state"], first_in_process=r["first_in_process"],
                                     pick=r.get("pick")) for g, r in searches.items()},
                   lib_top=[r["name"] for r in lib[:10]], secs=secs, n_candidates=len(cands), n_not_finite=sum(not np.isfinite(c["score"]) for c in cands),
                   sets=sets, cands=[{k: v for k, v in c.items() if k != "structure"} for c in cands], run_secs=time.time() - t0)
    except Exception:
        rec["error"] = traceback.format_exc()
    return rec


def run_all(out: Path, shares, rows, workers: int) -> None:
    out.mkdir(parents=True, exist_ok=True)
    runs = out / "runs.jsonl"
    existing = P26.read(runs)
    check_rows(existing, rows, runs)
    done = {key(r) for r in existing if "error" not in r}
    todo = [u for u in units(shares, rows) if key(u) not in done]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} units to run ({len(done)} done), {workers} workers, rows = {rows or 'all'}, -> {runs}", flush=True)
    retries: dict[tuple, int] = {}
    t0, pending, n_done = time.time(), {}, 0
    pool = ProcessPoolExecutor(max_workers=workers)
    with runs.open("a") as f:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(run_task, u, str(out))] = u
            finished, _ = wait(pending, return_when=FIRST_COMPLETED)
            for fut in finished:
                u = pending.pop(fut)
                rec = fut.result()
                f.write(json.dumps(rec) + "\n")
                f.flush()
                n_done += 1
                tag = f"{u['share']:17s} {u['sample']:5s}"
                if "error" in rec:
                    retries[key(u)] = retries.get(key(u), 0) + 1
                    if retries[key(u)] <= 1:
                        todo.append(u)  # one more try in this pass; the next pass tries again
                    print(f"[{n_done}] {tag} ERROR {rec['error'].strip().splitlines()[-1]}", flush=True)
                else:
                    p = rec["sets"]["P"]
                    print(f"[{n_done}] {tag} {rec['run_secs']:5.0f}s  P {str(p.get('found', '-'))[:70]} {p.get('verdict', '')}  "
                          f"{time.time() - t0:6.0f}s elapsed", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  run done", flush=True)
    for p in list((pool._processes or {}).values()):  # every record is on disk; Julia can hang at exit
        p.kill()
    os._exit(0)


# ------------------------------------------------------------------ the analysis: baselines, functionals, hold-out


def baseline_fits() -> dict:
    """phase26's baselines at d = 2 (sieve_tensor, pen, kiv, rkhs, loglin, translog) and P's first step as cf."""
    fits = {k: v for k, v in P26.baseline_fits(D).items() if k in BASELINES}
    fits["cf"] = lambda X, y, Z, crit, seed: fit_control_function_exog(X, y, crit, EXOGENOUS, seed=seed)
    return {k: fits[k] for k in BASELINES}


def at_point(w: float, dv: np.ndarray, floor: float) -> dict:
    ok = bool(np.isfinite(w) and np.all(np.isfinite(dv)))
    return dict(share=num(w), d_logexp=num(dv[0]), d_logsize=num(dv[1]), elasticity=num(1 + dv[0] / w) if ok and w > floor else None)


def values(g, P: np.ndarray):
    with np.errstate(all="ignore"):
        return np.asarray(g(P), dtype=float).reshape(-1), log_gradient(g, P, H)


def functionals(g, X: np.ndarray, med: np.ndarray, inner: np.ndarray, floor: float) -> dict:
    """At the median point and averaged over the interior points (module docstring)."""
    w, Dv = values(g, np.vstack([med[None, :], X[inner]]))
    wi, Di = w[1:], Dv[1:]
    fin = np.isfinite(wi) & np.all(np.isfinite(Di), axis=1)
    keep = fin & (wi > floor)
    every = bool(fin.all())
    interior = dict(share=num(wi.mean()) if every else None, d_logexp=num(Di[:, 0].mean()) if every else None,
                    d_logsize=num(Di[:, 1].mean()) if every else None,
                    elasticity=num(np.mean(1 + Di[keep, 0] / wi[keep])) if keep.sum() >= 0.5 * len(wi) else None,
                    elast_undefined=float(1 - keep.mean()), not_finite=float(1 - fin.mean()))
    return dict(median=at_point(w[0], Dv[0], floor), interior=interior)


def distinct_functions(members: list[dict], X: np.ndarray, sd_y: float) -> int:
    """The number of distinct functions among the forms of the set, merged greedily (module docstring, Set range).
    `members` must be in increasing order of S; each gets `same_as` (the position in `members` of the counted form
    it is merged into, None if it is counted itself) and `same_distance` (the distance to that form)."""
    vals = []
    for m in members:
        try:
            with np.errstate(all="ignore"):
                v = np.broadcast_to(np.asarray(C.formula_function(m["fitted"], D)(X), dtype=float).reshape(-1), (len(X),))
            vals.append(v if np.all(np.isfinite(v)) else None)
        except Exception:
            vals.append(None)
    counted: list[int] = []
    for i, m in enumerate(members):
        near = None
        if vals[i] is not None:
            for j in counted:
                if vals[j] is not None:
                    dist = float(np.sqrt(np.mean((vals[i] - vals[j]) ** 2)) / sd_y)
                    if dist <= MERGE and (near is None or dist < near[1]):
                        near = (j, dist)
        m["finite"] = vals[i] is not None
        if near is None:
            counted.append(i)
            m["same_as"], m["same_distance"] = None, None
        else:
            m["same_as"], m["same_distance"] = near
    return len(counted)


def set_range(members: list[dict], distinct: int) -> dict | None:
    if not members:
        return None
    out = dict(forms=len(members), distinct=distinct)
    for name, _ in FNAMES:
        v = [m["median"][name] for m in members if m.get("median") and m["median"].get(name) is not None]
        out[name] = [min(v), max(v)] if v else None
        out[f"{name}_forms"] = len(v)
    return out


def last_line() -> str:
    return traceback.format_exc().strip().splitlines()[-1]


def analyse_full(share: str, r: dict, rows) -> dict:
    X, y, Z, psu = arrays(dict(share=share, sample="full", rows=rows))
    crit = criterion(Z, psu)
    med, lo, hi, inner = points(X)
    floor = FLOOR * float(y.std())
    est, info, times, fail = {}, {}, {}, {}
    for arm in ARMS:
        expr = r["sets"].get(arm, {}).get("expr")
        if expr:
            try:
                est[arm] = functionals(C.formula_function(expr, D), X, med, inner, floor)
            except Exception:
                fail[arm] = last_line()
    for name, fit in baseline_fits().items():
        t = time.time()
        try:
            g = fit(X, y, Z, crit, r["work_seed"])
            times[name] = time.time() - t
            est[name] = functionals(g, X, med, inner, floor)
            if hasattr(g, "info"):
                info[name] = jsonable(g.info)
        except Exception:
            times[name] = time.time() - t
            fail[name] = last_line()
    P = r["sets"]["P"]
    members = []
    for m in sorted(P.get("screened", []), key=lambda m: m["S"]):  # in increasing order of S (a stable sort: ties keep the report's order)
        mm = dict(m)
        try:
            w, Dv = values(C.formula_function(m["fitted"], D), med[None, :])
            mm["median"] = at_point(w[0], Dv[0], floor)
        except Exception:
            mm["median"] = None
        members.append(mm)
    distinct = distinct_functions(members, X, float(y.std()))
    return dict(n=len(y), psus=int(len(np.unique(psu))), K=crit.K, median_point=med.tolist(), interior_box=[lo.tolist(), hi.tolist()],
                n_interior=int(inner.sum()), share_mean=float(y.mean()), share_sd=float(y.std()), floor=floor, est=est, baseline_info=info,
                baseline_secs=times, failures=fail, screened=members, set_range=set_range(members, distinct),
                P={k: P.get(k) for k in ("found", "expr", "origin", "p", "nodes", "verdict", "S_selected", "critical", "max_distance", "n_in_set",
                                         "n_checked", "first_stage_F", "first_stage_r2", "positive", "report_error")},
                arms={a: {k: r["sets"].get(a, {}).get(k) for k in ("found", "expr", "origin", "p", "nodes", "n_candidates")} for a in ARMS},
                cf_info=r.get("cf_info"), run_secs=r["run_secs"], gen_secs=r["secs"], search_secs={g: x["secs"] for g, x in r["searches"].items()},
                first_search={g: x["first_in_process"] for g, x in r["searches"].items()}, report_secs=P.get("report_secs"))


class _Fitted:
    """A fitted function as a form without constants, for `ar_statistic`."""

    def __init__(self, g):
        self.g = g

    def __call__(self, X, theta=None):
        return np.asarray(self.g(X), dtype=float)


def analyse_holdout(share: str, r1: dict, r2: dict, rows) -> dict:
    from scipy.stats import chi2

    dirs = []
    for rf, fit_name, test_name in ((r1, "half1", "half2"), (r2, "half2", "half1")):
        Xf, yf, Zf, pf = arrays(dict(share=share, sample=fit_name, rows=rows))
        Xt, yt, Zt, pt = arrays(dict(share=share, sample=test_name, rows=rows))
        crit_f, crit_t = criterion(Zf, pf), criterion(Zt, pt)
        critical = float(chi2.ppf(LEVEL, crit_t.K))
        ar, selected, times, fail = {}, {}, {}, {}
        for arm in ARMS:
            expr = rf["sets"].get(arm, {}).get("expr")
            if not expr:
                continue
            selected[arm] = expr
            try:
                f = parametrize(expr, D)
                ar[arm] = float(ar_statistic(f, Xt, yt, crit_t, f.values))
            except Exception:
                fail[arm] = last_line()
        for name, fit in baseline_fits().items():
            t = time.time()
            try:
                g = fit(Xf, yf, Zf, crit_f, rf["work_seed"])
                times[name] = time.time() - t
                ar[name] = float(ar_statistic(_Fitted(g), Xt, yt, crit_t, np.empty(0)))
            except Exception:
                times[name] = time.time() - t
                fail[name] = last_line()
        dirs.append(dict(fit=fit_name, test=test_name, n_fit=int(len(yf)), n_test=int(len(yt)), psus_fit=int(len(np.unique(pf))),
                         psus_test=int(len(np.unique(pt))), K_fit=crit_f.K, K_test=crit_t.K, critical=critical, ar=ar,
                         rejected={k: bool(v > critical) for k, v in ar.items()}, selected=selected, origin_P=rf["sets"]["P"].get("origin"),
                         run_secs_fit=rf["run_secs"], search_secs_fit={g: x["secs"] for g, x in rf["searches"].items()},
                         first_search_fit={g: x["first_in_process"] for g, x in rf["searches"].items()}, baseline_secs=times, failures=fail))
    return dict(directions=dirs)


def analyse_task(part: str, share: str, recs: dict, rows) -> dict:
    warnings.filterwarnings("ignore")
    ids = dict(share=share, part=part, rows=rows)
    try:
        t0 = time.time()
        res = analyse_full(share, recs["full"], rows) if part == "full" else analyse_holdout(share, recs["half1"], recs["half2"], rows)
        return ids | res | dict(analysis_secs=time.time() - t0)
    except Exception:
        return ids | {"exception": traceback.format_exc()}


def analyse_all(out: Path, shares, rows, workers: int) -> None:
    runs = {key(r): r for r in P26.read(out / "runs.jsonl") if "error" not in r}
    path = out / "analysis.jsonl"
    existing = P26.read(path)
    check_rows(existing, rows, path)
    check_rows(list(runs.values()), rows, out / "runs.jsonl")
    done = {(r["share"], r["part"]) for r in existing if "exception" not in r}
    todo = []
    for part in ("full", "holdout"):
        need = ("full",) if part == "full" else ("half1", "half2")
        for s in shares:
            if (s, part) in done:
                continue
            if all((s, h) in runs for h in need):
                todo.append((part, s, {h: runs[(s, h)] for h in need}))
            else:
                print(f"{s} {part}: run records missing for {[h for h in need if (s, h) not in runs]}; run --part run first", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} analysis units ({len(done)} done), {workers} workers -> {path}", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool, path.open("a") as f:
        futs = {pool.submit(analyse_task, part, s, recs, rows): (part, s) for part, s, recs in todo}
        for i, fut in enumerate(futs, 1):
            res = fut.result()
            f.write(json.dumps(res) + "\n")
            f.flush()
            part, s = futs[fut]
            if "exception" in res:
                print(f"[{i}/{len(todo)}] {s} {part} ERROR {res['exception'].strip().splitlines()[-1]}", flush=True)
            else:
                print(f"[{i}/{len(todo)}] {s} {part} {res['analysis_secs']:.0f}s {time.strftime('%H:%M:%S')}", flush=True)
    print("analysis done", flush=True)


# ------------------------------------------------------------------ the report


def f4(v) -> str:
    return "–" if v is None or v != v else ("inf" if abs(v) > 1e6 else f"{v:.4f}")


def f3(v) -> str:
    return "–" if v is None or v != v else ("inf" if abs(v) > 1e6 else f"{v:.3f}")


def f1(v) -> str:
    return "–" if v is None or v != v else ("inf" if abs(v) > 1e9 else f"{v:.1f}")


def short(e) -> str:
    """The formula with every constant shown to 4 significant digits."""
    import sympy as sp

    try:
        x = sp.sympify(e)
        return f"`{x.xreplace({c: sp.Float(c, 4) for c in x.atoms(sp.Float)})}`"
    except Exception:
        return f"`{e}`"


def report(out: Path, shares, rows) -> None:
    runs_all = P26.read(out / "runs.jsonl")
    an_all = P26.read(out / "analysis.jsonl")
    check_rows(runs_all + an_all, rows, out)
    runs = {key(r): r for r in runs_all if "error" not in r}
    an = {(r["share"], r["part"]): r for r in an_all if "exception" not in r}
    shares = [s for s in shares if (s, "full") in runs or (s, "full") in an]
    L: list[str] = []
    w = L.append
    smoke = f" — SMOKE TEST on a seeded subsample of {rows:,} households: a test of the code, not evidence" if rows else ""
    w(f"# Phase 28: Engel curves with two regressors on ENIGH 2022{smoke}\n")
    w(f"Written by `experiments/phase28_enigh2.py --part report` from {len(runs)} run records and {len(an)} analysis records "
      f"(shares: {', '.join(shares) or 'none'}). The specification is the docstring of the script. Model: budget share w = f(x0, x1) + u, "
      "x0 = per-capita quarterly monetary expenditure in tens of thousands of pesos (endogenous), x1 = household size (exogenous); instruments: log "
      "per-capita wages and salaries and log household size; every moment variance clustered by primary sampling unit. Elasticity: "
      "1 + (dw/dlog x0)/w, the expenditure elasticity at fixed household size; dw/dlog x1: the effect of household size at fixed per-capita "
      "expenditure.\n")

    w("## 0. Samples\n")
    w("| Share | Sample | Households | Sampling units | K | First step (J, q) | Median point (x0, x1) | Interior households |")
    w("|---|---|---|---|---|---|---|---|")
    for s in shares:
        for h in SAMPLES:
            r = runs.get((s, h))
            if not r:
                continue
            a = an.get((s, "full")) if h == "full" else None
            mp = f"({a['median_point'][0]:.4f}, {a['median_point'][1]:.0f})" if a else "–"
            ni = f"{a['n_interior']:,}" if a else "–"
            w(f"| {s} | {h} | {r['n']:,} | {r['psus']:,} | {r['K']} | ({r['cf_info']['J']}, {r['cf_info']['q']}) | {mp} | {ni} |")
    w("")

    w("## 1. The procedure P on the whole sample\n")
    w("| Share | Selected formula (sources) | p | nodes | S (5% critical value) | Verdict | Candidates (finite) | Forms not rejected | "
      "Distinct functions in the set | Farthest not rejected (sd) | First-stage R² of log x0 |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for s in shares:
        r = runs.get((s, "full"))
        if not r:
            continue
        P = r["sets"]["P"]
        a = an.get((s, "full"))
        nset = len(P.get("screened", [])) if "screened" in P else None
        ndis = "–" if nset is None or a is None else (a["set_range"] or {}).get("distinct", 0)
        w(f"| {s} | {short(P.get('expr'))} ({'+'.join(P.get('origin', []))}) | {P.get('p')} | {P.get('nodes')} | {f1(P.get('S_selected'))} "
          f"({f1(P.get('critical'))}) | {P.get('verdict', 'report failed' if 'report_error' in P else '–')} | {P['n_candidates']} ({P['n_finite']}) | "
          f"{nset if nset is not None else '–'} | {ndis} | {f3(P.get('max_distance'))} | {f3((P.get('first_stage_r2') or [None])[0])} |")
    w("")
    w(f"\"Forms not rejected\" counts the selected form when its S test does not reject it. \"Distinct functions in the set\" merges forms "
      f"greedily: in increasing order of S, a form is counted unless its fit is within {MERGE:g} of a form already counted (root mean square "
      "of the difference over the sample, in sd of the share). The forms, in increasing order of S, each at the constants that minimise its "
      "S statistic, with its S, its distance from the selected formula (the identification report's: sd of the selected function, the 5% "
      "largest differences left out), at the median point the share, the elasticity and dw/dlog x1, and, for a merged form, the counted "
      "form it is merged into:\n")
    for s in shares:
        a = an.get((s, "full"))
        r = runs.get((s, "full"))
        if not r:
            continue
        members = a["screened"] if a else sorted(r["sets"]["P"].get("screened", []), key=lambda m: m["S"])
        if not members:
            w(f"- {s}: none" + (" (the report failed)" if "report_error" in r["sets"]["P"] else ""))
            continue
        w(f"- {s}:")
        for k, m in enumerate(members, 1):
            md = m.get("median") or {}
            same = ("" if m.get("same_as") is None else f"; the same function as [{m['same_as'] + 1}], {m['same_distance']:.4f} sd of the share away")
            same += "; values not all finite on the sample: not compared" if m.get("finite") is False else ""
            w(f"  - [{k}] {short(m['fitted'])} (S {f1(m['S'])}" + (", the selected form" if m["role"] == "selected" else f", {f3(m['distance'])} sd away")
              + (f"; w {f4(md.get('share'))}, elasticity {f3(md.get('elasticity'))}, dw/dlog x1 {f4(md.get('d_logsize'))}" if md else "") + same + ")")
    w("")
    w("Arms (selection only; their candidates are refitted once, with P's):\n")
    w("| Share | T: templates | LT: library + templates | ST: searches + templates |")
    w("|---|---|---|---|")
    for s in shares:
        r = runs.get((s, "full"))
        if r:
            w(f"| {s} | " + " | ".join(f"{short(r['sets'][a].get('expr'))} ({'+'.join(r['sets'][a].get('origin', []))})" for a in ("T", "LT", "ST")) + " |")
    w("")
    w(f"Details: the constants at the bound |c| = {BOUND:g} (a refitted candidate with one of its constants from the refit at the bound; a "
      "form not rejected with one at its S minimizer); the AR intervals of the selected formula's constants and the first reasons of the "
      "report; the reduced-form check (recorded only: its residual spline for household size is built on rounding noise).\n")
    for s in shares:
        r = runs.get((s, "full"))
        if not r:
            continue
        P = r["sets"]["P"]
        refit = [c for c in r["cands"] if c.get("theta") is not None]
        nb = f"{sum(at_bound(c['theta']) for c in refit)} of {len(refit)} refitted candidates" if refit else "–"
        if "screened" in P:
            nb += f", {sum(at_bound(m.get('theta')) for m in P['screened'])} of {len(P['screened'])} forms not rejected"
        if "report_error" in P:
            w(f"- **{s}**: constants at the bound: {nb}; the report failed: {P['report_error'].strip().splitlines()[-1]}")
            continue
        ars = "; ".join(f"[{lo:.3g}, {hi:.3g}]" + ("" if b else " unbounded") for (lo, hi), b in zip(P.get("ar_intervals", []), P.get("ar_bounded", [])))
        w(f"- **{s}**: constants at the bound: {nb}; AR intervals {ars or '– (the selected formula is rejected)'}; check deviation "
          f"{f3(P.get('check', {}).get('dev'))}; {P.get('n_reasons', 0)} reasons" + (":" if P.get("reasons") else "."))
        for reason in P.get("reasons", [])[:3]:
            w(f"  - {reason[:160]}")
    w("")

    for sec, where, title in ((2, "median", "Functionals at the median point"), (3, "interior", "Functionals averaged over the interior points")):
        w(f"## {sec}. {title}\n")
        if where == "interior":
            w("Means over the households whose two regressors are both between their 5th and 95th percentiles; the elasticity's mean leaves out the "
              "points where the fitted share is not above 5% of the share's sd (their percentage in brackets).\n")
        else:
            w("\"P: forms not rejected\": minimum to maximum over the forms the report does not reject, each at its S minimizer.\n")
        w("| Share | Estimator | w | dw/dlog x0 | Elasticity | dw/dlog x1 |")
        w("|---|---|---|---|---|---|")
        for s in shares:
            a = an.get((s, "full"))
            if not a:
                continue
            for name in ("P",) + ("set",) * (where == "median") + ARMS[1:] + BASELINES:
                if name == "set":
                    rg = a["set_range"]
                    if rg:
                        cell = lambda n, fm: f"{fm(rg[n][0])} to {fm(rg[n][1])}" if rg.get(n) else "–"  # noqa: E731
                        w(f"| {s} | P: forms not rejected ({rg['forms']} forms, {rg['distinct']} distinct functions) | {cell('share', f4)} | "
                          f"{cell('d_logexp', f4)} | {cell('elasticity', f3)} | {cell('d_logsize', f4)} |")
                    else:
                        w(f"| {s} | P: forms not rejected (0) | – | – | – | – |")
                    continue
                e = a["est"].get(name)
                if e is None:
                    w(f"| {s} | {LABEL[name]} | failed: {a['failures'].get(name, 'no formula')[:60]} | | | |")
                    continue
                v = e[where]
                el = f3(v["elasticity"]) + (f" ({100 * v['elast_undefined']:.0f}%)" if where == "interior" and v.get("elast_undefined") else "")
                w(f"| {s} | {LABEL[name]} | {f4(v['share'])} | {f4(v['d_logexp'])} | {el} | {f4(v['d_logsize'])} |")
        w("")

    w("## 4. Hold-out: each estimator fitted on one half of the sampling units, tested on the other\n")
    w("Anderson–Rubin statistic of the estimator's moment conditions on the other half, clustered by sampling unit; **bold** when above the 5% "
      "critical value of chi-squared with that half's K. P and the arms: the selected formula of the run on the fitting half, with its "
      "constants from there.\n")
    for s in shares:
        a = an.get((s, "holdout"))
        if not a:
            continue
        d1, d2 = a["directions"]
        w(f"### {s}\n")
        w(f"half1 → half2: fitted on {d1['n_fit']:,} households ({d1['psus_fit']:,} units), tested on {d1['n_test']:,} ({d1['psus_test']:,} units), "
          f"K = {d1['K_test']}, critical value {d1['critical']:.1f}. half2 → half1: K = {d2['K_test']}, critical value {d2['critical']:.1f}.\n")
        w("| Estimator | half1 → half2 | half2 → half1 |")
        w("|---|---|---|")
        for name in ARMS + BASELINES:
            cells = []
            for dd in (d1, d2):
                v = dd["ar"].get(name)
                cells.append("failed" if v is None else (f"**{f1(v)}**" if dd["rejected"][name] else f1(v)))
            w(f"| {LABEL[name]} | " + " | ".join(cells) + " |")
        w("")
        w(f"Selected by P on half1: {short(d1['selected'].get('P'))} ({'+'.join(d1.get('origin_P') or [])}); on half2: {short(d2['selected'].get('P'))} "
          f"({'+'.join(d2.get('origin_P') or [])}).\n")

    w("## 5. Worker-seconds\n")
    w("Run units: the whole run, and its parts (pilot weight, first step, library, each search — `*` marks the first search of a worker "
      "process, which includes Julia's compilation —, the refits of all candidates, the report and the check). Analysis units: the whole "
      "unit and each baseline fit (for the hold-out, the sum of the two halves).\n")
    w("| Share | Sample | Run | Pilot | First step | Library | Searches | Refits (candidates) | Report | Check |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for s in shares:
        for h in SAMPLES:
            r = runs.get((s, h))
            if not r:
                continue
            ss = ", ".join(f"{x['secs']:.0f}{'*' if x['first_in_process'] else ''}" for x in r["searches"].values())
            P = r["sets"]["P"]
            w(f"| {s} | {h} | {r['run_secs']:.0f} | {r['secs']['pilot']:.1f} | {r['secs']['cf']:.1f} | {r['secs']['library']:.0f} | {ss} | "
              f"{sum(c['refit_secs'] for c in r['cands']):.0f} ({r['n_candidates']}) | {f1(P.get('report_secs'))} | {f1(P.get('check_secs'))} |")
    w("")
    w("| Share | Analysis unit | Seconds | " + " | ".join(BASELINES) + " |")
    w("|---|---|---|" + "---|" * len(BASELINES))
    for s in shares:
        for part in ("full", "holdout"):
            a = an.get((s, part))
            if not a:
                continue
            bs = a["baseline_secs"] if part == "full" else {b: sum(dd["baseline_secs"].get(b, 0.0) for dd in a["directions"]) for b in BASELINES}
            w(f"| {s} | {part} | {a['analysis_secs']:.0f} | " + " | ".join(f1(bs.get(b)) for b in BASELINES) + " |")
    w("")

    w("## 6. Failures\n")
    w(f"- run records with an error: {sum('error' in r for r in runs_all)} of {len(runs_all)}; units never run successfully: "
      f"{len({key(u) for u in units(shares, rows)} - set(runs))}")
    w(f"- analysis records with an exception: {sum('exception' in r for r in an_all)} of {len(an_all)}")
    fails = {}
    for a in an.values():
        for k in a.get("failures", {}):
            fails[k] = fails.get(k, 0) + 1
        for dd in a.get("directions", []):
            for k in dd["failures"]:
                fails[k] = fails.get(k, 0) + 1
    w(f"- estimators that raised: {fails or 'none'}")
    errs = [f"{s}: {runs[(s, 'full')]['sets']['P']['report_error'].strip().splitlines()[-1]}" for s in shares
            if (s, "full") in runs and "report_error" in runs[(s, "full")]["sets"]["P"]]
    w(f"- identification reports that raised: {'; '.join(errs) or 'none'}")
    w("")
    path = out / "summary.md"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(L)} lines -> {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "run", "analyse", "report"])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--shares", nargs="+", default=list(SHARES), choices=list(SHARES))
    ap.add_argument("--rows", type=int, default=None, help="a seeded random subsample of this many households (needs --out)")
    ap.add_argument("--out", type=Path, default=OUT_DEFAULT, help="output folder (default experiments/phase28)")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    if a.rows and a.out.resolve() == OUT_DEFAULT.resolve():
        raise SystemExit("a subsample (--rows) is written to its own folder: give --out, e.g. experiments/phase28/smoke2")
    shares = [s for s in SHARES if s in a.shares]
    if a.part == "count":
        count(shares, a.rows)
    elif a.part == "run":
        run_all(a.out, shares, a.rows, a.workers)
    elif a.part == "analyse":
        analyse_all(a.out, shares, a.rows, a.workers)
    else:
        report(a.out, shares, a.rows)
