"""Phase 40, DEVELOPMENT (post hoc): what the procedure should deliver. Averages of formulas gated by the two tests, a lack-of-fit
test against a richer basis, rivals that use the same control function, and the searches pooled, on the samples of Phases 37 and 38.

Everything here is computed after the results of Phases 37 and 38 were known, on their samples (regenerated from their seeds, with
the saved fronts of their searches and the library forms of their run records; no search is run). Nothing it finds is evidence
for what it suggests: it decides what a later evaluation, specified before its samples are drawn, should test. No earlier record
and no earlier file is changed.

    python experiments/phase40_dev.py --design 37 --part run --workers 2 [--limit N]   # resumable -> phase40/dev/records_37.jsonl
    python experiments/phase40_dev.py --design 38 --part run --workers 2               # -> phase40/dev/records_38.jsonl
    python experiments/phase40_dev.py --design 37 --part pooled --workers 2            # -> phase40/dev/pooled.jsonl
    python experiments/phase40_dev.py --part report                                    # -> phase40/dev/report.md

Samples: the 971 of Phase 37 and the 791 of Phase 38 that have a formula record. The bootstraps (99 resamples) are run on the
samples with seed index 0 only (BOOT_INDICES), a subset fixed by this rule before any result of this file was read.

Per sample. The procedure is fitted again (`fit_formula` with the saved fronts and library forms; `same`: it selects the formula
of the record). Its distinct estimated candidates (`symiv.formula_boot.distinct_forms`: two candidates with the same RSS and
fitted values are one form) are ordered by BIC. Every one is tested by `symiv.gated.Tester` (the lack of fit and the J test of
`symiv.lackfit`, same computation; `tests_same` checks it at the selected formula) against two bases:
  cv   the basis in log x that cross-validation chose for the first step (the test of the procedure);
  u2   the same kind of basis with the number of columns per regressor two steps up the grid {1, 4, 6, 8, 10, 12}, the
       interactions as chosen ("the spline with less smoothing" of `phase37_splineci.py`).
A gate g in {cv, u2} passes a candidate if neither its lack of fit against g nor its J test rejects at 5%.

Estimators (errors by `symiv.metrics_multi.multi_errors`; "reported": not the spline):
  cf, cf_u2        the control-function spline of the first step, and the spline with the basis u2.
  F_g, L_g, Lib_g, T_g
                   the candidate with the smallest BIC among all candidates (F), the listed ones (L: library and templates), the
                   library forms (Lib), the templates (T); the formula if it passes gate g, otherwise cf. F_cv is the procedure.
                   `*_sel`: the formula, verdict ignored.
  G5_g, G10_g, Gall_g
                   the gated average: among the 5, the 10, or all distinct candidates with the smallest BIC, those that pass
                   gate g, averaged with weights proportional to exp(-(BIC - BIC_min) / 2), BIC_min the smallest among those
                   that pass; cf if none passes.
  GL5_g, GL10_g    the same among the listed candidates only: no search enters.
  A5, AL5, Aall    averages that are not gated: of the 5 best, of the 5 best listed, of all (weights below 1e-6 of the sum
                   dropped; the "average by BIC" of `phase37_cfdev.py`).
  pl, plt, fp, sw  rivals that are linear in their coefficients, each fitted by least squares of y on its columns and the centred
                   control columns of the procedure (`symiv.pcf.control`), the part in x kept:
                   pl   a polynomial in log x_j, additive over the regressors, the same degree 1 to 4 for all, by BIC;
                   plt  the smallest BIC among those four and the translog (all products of two logs);
                   fp   fractional polynomials (Royston and Altman 1994): per regressor one power (FP1) or two (FP2) from
                        {-2, -1, -0.5, 0, 0.5, 1, 2, 3} (0: log x; a repeated power p: x^p and x^p log x), additive; start at
                        log x for every regressor, then two cycles over the regressors, each choosing among the 8 + 36 models
                        of that regressor by BIC with the others held; a power counts as a constant (2 per term);
                   sw   forward selection by BIC, at most 10 terms, from a dictionary of the library's blocks at fixed
                        constants: per regressor log x; x^b, b in {-1, -0.5, 0.5, 1, 2}; log(x + c), x / (x + c), (x + c)^0.5,
                        c in {0.5, 1.5, 5}; exp(b x), b in {-1, -0.3, 0.1}; for two regressors, the 16 products of
                        {log x, x, x^0.5, x / (x + 1.5)} of each. BIC = n ln(RSS / n) + (1 + terms) ln n.
                   `X_g`: the rival if it passes gate g (tests with its design matrix as the gradient), otherwise cf.
  true form        (groups A and B) the law's form estimated as a candidate: its p-values against cv and u2 and of J.

Bootstraps (seed index 0; 99 resamples of the rows, fewer than the 199 of the procedure, to keep this development run short; in each the instrument basis, the first-stage residuals and the control
spline are computed again, the forms are estimated again from their estimates in the sample, and the tests are computed again
with the bases cv and u2 of the sample evaluated at the resampled rows; the library ranking and the searches are not
repeated; when a draw falls back on the spline, the spline is fitted on the resample with the tuning of the sample).
95% percentile intervals of the 2d elasticities of `phase36_inference` (at the median point, then averaged over the interior):
  R5               the selection repeated among the 5 best, no test (the bootstrap of the procedure; compare record `B`).
  Fp_g             the selection repeated among the 5 best and the gate g repeated: the formula of the draw or the spline.
  G5_g, G10_g, GL5_g, GL10_g, A5
                   the average recomputed in each resample (gate and weights repeated).
  W5_g, W10_g, WL5_g, WL10_g
                   the same averages with the gate not repeated: the candidates that pass in the sample are averaged in every
                   resample with the weights of the resample (the spline of the resample if none passes in the sample). The
                   statistics of a resample are not recentred, so a test repeated in a resample rejects more often than its
                   level even when the formula is true (the resample's population is the sample, in which the moments are not
                   exactly zero); the intervals G and Fp, which repeat the gate, therefore fall back on the spline too often.
  pl, plt, fp      the rival's selection repeated in each resample.
An interval is undefined when fewer than 95% of its draws are finite.

`--part pooled` (design 37): on the 54 samples of `phase37_seeds.py` (cell base1000, seed index 0), which have the fronts of
three runs of the three searches (run 0: the run of Phase 37; runs 1 and 2: `phase37/seeds/cache`), the estimators F_g, G5_g
and G10_g with the fronts of each run and with the nine fronts of the three runs pooled; the listed estimators do not depend
on the run.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

DESIGN = os.environ.get("PHASE40_DESIGN") or (sys.argv[sys.argv.index("--design") + 1] if "--design" in sys.argv else "37")
os.environ["PHASE40_DESIGN"] = DESIGN
if DESIGN == "38":
    import phase38 as _P38  # noqa: E402  (configures Phases 26 and 37 for its design at import)

    DEV, SCI = _P38.DEV, _P38.SCI
else:
    import phase37_cfdev as DEV  # noqa: E402  (first: through phase37 and phase26 it sets the thread variables)
    import phase37_splineci as SCI  # noqa: E402

P37, P26, I = DEV.P37, DEV.P26, DEV.I

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.formula_boot import distinct_forms  # noqa: E402
from symiv.formula_cf import BOUND, MAX_NFEV, fit_formula  # noqa: E402
from symiv.gated import Tester, form_tests, passes  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.metrics_multi import log_gradient, multi_errors  # noqa: E402
from symiv.procedure import LIBRARY, TEMPLATE  # noqa: E402

OUT = Path(__file__).parent / "phase40" / "dev"
REC = OUT / f"records_{DESIGN}.jsonl"
POOLED = OUT / "pooled.jsonl"
GATES = ("cv", "u2")
BOOT_INDICES = (0,)
REPS, MIN_DEFINED, FLOOR_W = int(os.environ.get("PHASE40_REPS", 99)), 0.95, 1e-6
KEYS = ("d", "law", "group", "n", "cell", "index")
POWERS = (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0)
FP_CHOICES = [(p,) for p in POWERS] + [(p, q) for i, p in enumerate(POWERS) for q in POWERS[i:]]
SW_MAX = 10


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            pass
    return out


def num(v) -> list:
    return [float(x) if np.isfinite(x) else None for x in np.atleast_1d(np.asarray(v, dtype=float))]


def key(r: dict) -> tuple:
    return tuple(r[k] for k in ("d", "law", "n", "cell", "index"))


# ------------------------------------------------------------------ functionals from values and log-gradients


def pieces(g, pts: dict) -> tuple[np.ndarray, np.ndarray]:
    """The values and the log-gradients of g at the median point (row 0) and at the interior points."""
    P = np.vstack([pts["med"][None, :], pts["Xin"]])
    with np.errstate(all="ignore"):
        v = np.broadcast_to(np.asarray(g(P), dtype=float).reshape(-1), (len(P),)).astype(float)
        return v, log_gradient(g, P)


def functional(v: np.ndarray, D: np.ndarray, kind: str) -> np.ndarray:
    """The 2d elasticities of `phase36_inference.functionals` (nan where `nonpositive` holds), from `pieces`. Values and
    gradients are linear in the function, so those of an average are the averages."""
    d = D.shape[1]
    with np.errstate(all="ignore"):
        if kind == "level":
            if not (np.all(np.isfinite(v)) and np.all(v > 0)):
                return np.full(2 * d, np.nan)
            return np.concatenate([D[0] / v[0], (D[1:] / v[1:, None]).mean(axis=0)])
        return np.concatenate([D[0], D[1:].mean(axis=0)])


def interval(D: np.ndarray, level: float = 0.95) -> tuple[np.ndarray, np.ndarray]:
    """As `symiv.formula_boot.ReselectionDraws.interval`."""
    lo, hi = np.full(D.shape[1], np.nan), np.full(D.shape[1], np.nan)
    for j in range(D.shape[1]):
        v = np.sort(D[np.isfinite(D[:, j]), j])
        if len(v) and len(v) >= MIN_DEFINED * len(D):
            k = max(1, int(np.floor((len(v) + 1) * (1 - level) / 2 + 1e-9)))
            lo[j], hi[j] = v[k - 1], v[len(v) - k]
    return lo, hi


class Average:
    def __init__(self, parts):
        self.parts = parts  # (weight, form, theta)

    def __call__(self, X) -> np.ndarray:
        X = B.as_2d(np.asarray(X, dtype=float))
        return sum(w * form(X, th) for w, form, th in self.parts)


def weights(bics) -> np.ndarray:
    b = np.asarray(bics, dtype=float)
    w = np.exp(-(b - b.min()) / 2)
    return w / w.sum()


# ------------------------------------------------------------------ rivals that are linear in their coefficients


class Lin:
    def __init__(self, cols, beta: np.ndarray, p: int, label: str):
        self.cols, self.beta, self.p, self.label = cols, beta, p, label

    def __call__(self, X) -> np.ndarray:
        with np.errstate(all="ignore"):
            return self.cols(B.as_2d(np.asarray(X, dtype=float))) @ self.beta


def ls(D: np.ndarray, My: np.ndarray, M) -> tuple[np.ndarray, float]:
    """Coefficients and RSS of y on the columns D and the control columns (M: the projection off the control columns)."""
    sc = np.maximum(np.abs(D).max(axis=0), 1e-300)
    Dm = np.column_stack([M(c) for c in (D / sc).T])
    beta = np.linalg.lstsq(Dm, My, rcond=None)[0]
    r = My - Dm @ beta
    return beta / sc, float(r @ r)


def bic(rss: float, n: int, p: int) -> float:
    return n * np.log(max(rss, 1e-300) / n) + p * np.log(n)


def polylog_cols(m: int):
    return lambda X: np.column_stack([np.ones(len(X))] + [np.log(X[:, j]) ** k for j in range(X.shape[1]) for k in range(1, m + 1)])


def translog_cols(X):
    return B.LinearInLogs.design(X, True)


def fit_polylog(X, My, M, n, with_translog: bool) -> Lin:
    best = None
    choices = [(f"pl{m}", polylog_cols(m)) for m in (1, 2, 3, 4)] + ([("translog", translog_cols)] if with_translog and X.shape[1] > 1 else [])
    for label, cols in choices:
        D = cols(X)
        beta, rss = ls(D, My, M)
        b = bic(rss, n, D.shape[1])
        if np.isfinite(b) and (best is None or b < best[0]):
            best = (b, Lin(cols, beta, D.shape[1], label))
    return best[1]


def fp_term(x: np.ndarray, pw: tuple) -> list[np.ndarray]:
    one = lambda p: np.log(x) if p == 0 else x**p  # noqa: E731
    if len(pw) == 1:
        return [one(pw[0])]
    p, q = pw
    return [one(p), one(p) * np.log(x)] if p == q else [one(p), one(q)]


def fp_cols(state: list[tuple]):
    return lambda X: np.column_stack([np.ones(len(X))] + [c for j, pw in enumerate(state) for c in fp_term(X[:, j], pw)])


def fit_fp(X, My, M, n) -> Lin:
    d = X.shape[1]
    state = [(0.0,)] * d
    with np.errstate(all="ignore"):
        for _ in range(2):
            for j in range(d):
                best = None
                for pw in FP_CHOICES:
                    trial = state[:j] + [pw] + state[j + 1:]
                    D = fp_cols(trial)(X)
                    if not np.all(np.isfinite(D)):
                        continue
                    _, rss = ls(D, My, M)
                    b = bic(rss, n, 1 + 2 * sum(len(t) for t in trial))
                    if np.isfinite(b) and (best is None or b < best[0]):
                        best = (b, pw)
                if best is not None:
                    state[j] = best[1]
        D = fp_cols(state)(X)
        beta, _ = ls(D, My, M)
    return Lin(fp_cols(list(state)), beta, 1 + 2 * sum(len(t) for t in state), "fp " + " | ".join(",".join(f"{p:g}" for p in t) for t in state))


def dictionary(X: np.ndarray) -> tuple[list[str], np.ndarray]:
    names, cols = [], []
    d = X.shape[1]
    with np.errstate(all="ignore"):
        for j in range(d):
            x = X[:, j]
            names.append(f"log(x{j})"), cols.append(np.log(x))
            for b in (-1.0, -0.5, 0.5, 1.0, 2.0):
                names.append(f"x{j}^{b:g}"), cols.append(x**b)
            for c in (0.5, 1.5, 5.0):
                names.append(f"log(x{j}+{c:g})"), cols.append(np.log(x + c))
                names.append(f"x{j}/(x{j}+{c:g})"), cols.append(x / (x + c))
                names.append(f"(x{j}+{c:g})^0.5"), cols.append(np.sqrt(x + c))
            for b in (-1.0, -0.3, 0.1):
                names.append(f"exp({b:g}x{j})"), cols.append(np.exp(b * x))
        blocks = lambda x: (("log", np.log(x)), ("lin", x), ("sqrt", np.sqrt(x)), ("sat", x / (x + 1.5)))  # noqa: E731
        for i in range(d):
            for j in range(i + 1, d):
                for a, u in blocks(X[:, i]):
                    for b, w in blocks(X[:, j]):
                        names.append(f"{a}(x{i})*{b}(x{j})"), cols.append(u * w)
    return names, np.column_stack(cols)


def fit_stepwise(X, My, M, n) -> Lin:
    names, D = dictionary(X)
    ok = np.flatnonzero(np.all(np.isfinite(D), axis=0))
    sc = np.maximum(np.abs(D[:, ok]).max(axis=0), 1e-300)
    C = np.column_stack([M(c) for c in (D[:, ok] / sc).T])
    one = np.ones(n) / np.sqrt(n)
    Q, r, chosen = [one], My - one * (one @ My), []
    C = C - np.outer(one, one @ C)
    norms = (C**2).sum(axis=0)
    rss = float(r @ r)
    for _ in range(SW_MAX):
        left = (C**2).sum(axis=0)
        gain = np.where(left > 1e-10 * norms, (C.T @ r) ** 2 / np.maximum(left, 1e-300), 0.0)
        gain[chosen] = 0.0
        k = int(np.argmax(gain))
        new = rss - float(gain[k])
        if gain[k] <= 0 or bic(new, n, len(chosen) + 2) >= bic(rss, n, len(chosen) + 1):
            break
        qk = C[:, k] / np.sqrt(left[k])
        r, rss = r - qk * (qk @ r), new
        C = C - np.outer(qk, qk @ C)
        chosen.append(k)
    sel = [int(ok[k]) for k in chosen]

    def cols(Xn, sel=tuple(sel)):
        Dn = dictionary(Xn)[1]
        return np.column_stack([np.ones(len(Xn))] + [Dn[:, k] for k in sel])

    beta, _ = ls(cols(X), My, M)
    return Lin(cols, beta, 1 + len(sel), "sw " + " + ".join(names[k] for k in sel))


RIVALS = {"pl": lambda X, My, M, n: fit_polylog(X, My, M, n, False), "plt": lambda X, My, M, n: fit_polylog(X, My, M, n, True),
          "fp": fit_fp, "sw": fit_stepwise}
BOOT_RIVALS = ("pl", "plt", "fp")


# ------------------------------------------------------------------ one sample


def setup(u: dict):
    d = u["d"]
    law, meta = P26.get_law(d, u["law"])
    s, fresh = P37.draw(u)
    X, y, Z = B.as_2d(s.X), np.asarray(s.y, dtype=float), B.as_2d(s.Z)
    errs = lambda g: {k: v for k, v in P26.clean(multi_errors(g, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in ("error", "elast_rms")}  # noqa: E731
    pts = I.make_points(law, meta["kind"], s.X)
    return d, law, meta, s, X, y, Z, errs, pts


def estimators(fit, X, y, Z, d, kind, errs, pts, with_listed: bool = True) -> tuple[dict, dict]:
    """The estimators of the module docstring that come from the candidates of `fit`: (records by name, the working objects)."""
    crit = multi_criterion(Z)
    ctrl = pcf.control(X, crit)
    J, q = int(fit.first_step.info["J"]), int(fit.first_step.info["q"])
    Ju = SCI.raised(J, 2)
    cf_u2 = DEV.cf_fixed(X, y, Z, Ju, q)
    T = np.log(X)
    tester = Tester(ctrl, crit, {"cv": fit.first_step.basis(T), "u2": cf_u2.basis(T)})
    forms = distinct_forms(fit.candidates, X, float(y.std()), top=10**6)
    tests = [form_tests(tester, form, th, X, y, BOUND) for _, form, th in forms]
    ok = {g: [passes(t, g) for t in tests] for g in GATES}
    pcs = [pieces(lambda Xn, form=form, th=th: form(Xn, th), pts) for _, form, th in forms]
    cf_e, cf_pc = errs(fit.first_step), pieces(fit.first_step, pts)
    cf_f = functional(*cf_pc, kind)
    est: dict = {"cf": dict(E=cf_e, f=num(cf_f)), "cf_u2": dict(E=errs(cf_u2), f=num(functional(*pieces(cf_u2, pts), kind)), J=Ju)}
    listed = [k for k, (c, _, _) in enumerate(forms) if c.listed]
    sets = {"5": list(range(min(5, len(forms)))), "10": list(range(min(10, len(forms)))), "all": list(range(len(forms)))}
    if with_listed:
        sets |= {"L5": listed[:5], "L10": listed[:10]}
    memo: dict = {}

    def average(idx: list[int]) -> dict:
        tk = tuple(idx)
        if tk not in memo:
            w = weights([forms[k][0].bic for k in idx])
            keep = [(wi, k) for wi, k in zip(w, idx) if wi > FLOOR_W]
            tot = sum(wi for wi, _ in keep)
            keep = [(wi / tot, k) for wi, k in keep]
            g = Average([(wi, forms[k][1], forms[k][2]) for wi, k in keep])
            v, D = sum(wi * pcs[k][0] for wi, k in keep), sum(wi * pcs[k][1] for wi, k in keep)
            memo[tk] = dict(E=errs(g), f=num(functional(v, D, kind)), k=len(keep), top=float(max(wi for wi, _ in keep)))
        return memo[tk]

    def single(k: int | None, name: str) -> None:
        if k is None:
            return
        c, form, th = forms[k]
        e = errs(lambda Xn: form(B.as_2d(np.asarray(Xn, dtype=float)), th))
        f = num(functional(*pcs[k], kind))
        est[f"{name}_sel"] = dict(E=e, f=f, expr=c.expr, p=c.n_constants, src=list(c.sources),
                                  t={g: [float(tests[k][g][0]), int(tests[k][g][1]), float(tests[k][g][2])] for g in (*GATES, "J")})
        for g in GATES:
            est[f"{name}_{g}"] = dict(E=e, f=f, rep=True) if ok[g][k] else dict(E=cf_e, f=num(cf_f), rep=False)

    single(0, "F")
    if with_listed:
        single(listed[0] if listed else None, "L")
        single(next((k for k, (c, _, _) in enumerate(forms) if LIBRARY in c.sources), None), "Lib")
        single(next((k for k, (c, _, _) in enumerate(forms) if TEMPLATE in c.sources), None), "T")
    for name, idx in sets.items():
        for g in GATES:
            keep = [k for k in idx if ok[g][k]]
            est[f"G{name}_{g}"] = (average(keep) | dict(rep=True)) if keep else dict(E=cf_e, f=num(cf_f), rep=False, k=0)
    est["A5"] = average(sets["5"])
    est["Aall"] = average(sets["all"])
    if with_listed and listed:
        est["AL5"] = average(sets["L5"])
    work = dict(crit=crit, ctrl=ctrl, tuning=(J, q), cf_u2=cf_u2, tester=tester, forms=forms, sets=sets, cf_e=cf_e, cf_f=cf_f, tests=tests)
    return est, work


def task(u: dict, run: dict, record: dict, boot: bool) -> dict:
    out = {k: u[k] for k in KEYS} | dict(design=DESIGN, boot=boot)
    warnings.filterwarnings("ignore")
    secs = {}
    try:
        t0 = t = time.time()
        d, law, meta, s, X, y, Z, errs, pts = setup(u)
        kind, n = meta["kind"], len(y)
        cache = {c["name"]: c for c in P26.read(P37.cache_file(u, False)) if "error" not in c}
        fronts = [cache[g]["exprs"] for g in P26.SRC_C]
        library = [c["expr"] for c in run["cands"] if "lib" in c["src"]]
        truth = I.functionals(law, pts)[0]
        out.update(kind=kind, truth=num(truth), med_defined=bool(pts["med_defined"]))
        with np.errstate(all="ignore"):
            fit = fit_formula(s.X, s.y, s.Z, seed=P37.work_seed(u), fronts=fronts, library=library)
            secs["refit"], t = time.time() - t, time.time()
            est, w = estimators(fit, X, y, Z, d, kind, errs, pts)
            crit, ctrl, tester, forms, sets = w["crit"], w["ctrl"], w["tester"], w["forms"], w["sets"]
            J, q = w["tuning"]
            ref = formula_tests(forms[0][1], forms[0][2], X, y, ctrl, crit, fit.first_step.basis(np.log(X)), BOUND)
            mine = est["F_sel"]["t"]
            out.update(same=fit.candidate.expr == record["F"]["found"] and forms[0][0].expr == fit.candidate.expr, tuning=[J, q], n_forms=len(forms),
                       tests_same=bool(np.allclose([ref.lof, ref.lof_p, ref.J, ref.J_p], [mine["cv"][0], mine["cv"][2], mine["J"][0], mine["J"][2]], rtol=1e-6, atol=1e-9)
                                       and ref.lof_df == mine["cv"][1] and ref.J_df == mine["J"][1]),
                       reported_record=bool(record["F"]["reported"]))
            secs["candidates"], t = time.time() - t, time.time()

            # the true form (groups A and B)
            if u["group"] in "AB":
                form = law.parametric
                g = pcf.fit_pcf(form, s.X, s.y, ctrl, [form.values], bound=BOUND, max_nfev=400)
                tt = form_tests(tester, form, np.asarray(g.theta, float), X, y, BOUND)
                out["true"] = {k: [float(tt[k][0]), int(tt[k][1]), float(tt[k][2])] for k in (*GATES, "J")} | dict(bic=float(g.bic))

            # the rivals
            My, M = ctrl.M(y), ctrl.M
            rivals = {}
            for name, make in RIVALS.items():
                r = rivals[name] = make(X, My, M, n)
                D = r.cols(X)
                tt = tester(y - D @ r.beta, D)
                e, f = errs(r), num(functional(*pieces(r, pts), kind))
                est[name] = dict(E=e, f=f, label=r.label, p=r.p, t={k: [float(tt[k][0]), int(tt[k][1]), float(tt[k][2])] for k in (*GATES, "J")})
                for g in GATES:
                    est[f"{name}_{g}"] = dict(E=e, f=f, rep=True) if passes(tt, g) else dict(E=w["cf_e"], f=num(w["cf_f"]), rep=False)
            secs["rivals"], t = time.time() - t, time.time()
            out["est"] = est

            if boot:
                U = sorted(set(sets["10"]) | set(sets["L10"]))
                rng = np.random.default_rng(derived_seed("phase40_dev/boot", DESIGN, u["index"], u["law"], u["cell"], u["d"], u["n"]))
                names = (["R5", "A5"] + [f"Fp_{g}" for g in GATES] + [f"{h}{a}_{g}" for h in "GW" for a in ("5", "10", "L5", "L10") for g in GATES] + list(BOOT_RIVALS))
                okS = {g: {k for k in U if passes(w["tests"][k], g)} for g in GATES}
                draws = {k: np.full((REPS, 2 * d), np.nan) for k in names}
                fell = {k: 0 for k in names}
                basis_cv, basis_u2 = fit.first_step.basis, w["cf_u2"].basis
                for b in range(REPS):
                    idx = rng.integers(0, n, n)
                    try:
                        Xb, yb, Zb = X[idx], y[idx], Z[idx]
                        cb = multi_criterion(Zb)
                        ctb = pcf.control(Xb, cb)
                        Tb = np.log(Xb)
                        tb = Tester(ctb, cb, {"cv": basis_cv(Tb), "u2": basis_u2(Tb)})
                        fb: dict = {}
                        for k in U:
                            _, form, th = forms[k]
                            try:
                                g = pcf.fit_pcf(form, Xb, yb, ctb, [th], bound=BOUND, max_nfev=MAX_NFEV)
                                if np.isfinite(g.bic):
                                    thb = np.asarray(g.theta, float)
                                    tt = form_tests(tb, form, thb, Xb, yb, BOUND)
                                    fb[k] = (float(g.bic), {gt: passes(tt, gt) for gt in GATES}, pieces(lambda Xn, form=form, thb=thb: form(Xn, thb), pts))
                            except Exception:
                                pass
                        spl = []

                        def spline():
                            if not spl:
                                spl.append(functional(*pieces(DEV.cf_fixed(Xb, yb, Zb, J, q), pts), kind))
                            return spl[0]

                        def avg(ks):
                            ww = weights([fb[k][0] for k in ks])
                            return functional(sum(wi * fb[k][2][0] for wi, k in zip(ww, ks)), sum(wi * fb[k][2][1] for wi, k in zip(ww, ks)), kind)

                        top5 = [k for k in sets["5"] if k in fb]
                        if top5:
                            kb = min(top5, key=lambda k: fb[k][0])
                            draws["R5"][b] = functional(*fb[kb][2], kind)
                            draws["A5"][b] = avg(top5)
                            for g in GATES:
                                if fb[kb][1][g]:
                                    draws[f"Fp_{g}"][b] = draws["R5"][b]
                                else:
                                    draws[f"Fp_{g}"][b], fell[f"Fp_{g}"] = spline(), fell[f"Fp_{g}"] + 1
                        for a in ("5", "10", "L5", "L10"):
                            for g in GATES:
                                ks = [k for k in sets[a] if k in fb and fb[k][1][g]]
                                if ks:
                                    draws[f"G{a}_{g}"][b] = avg(ks)
                                else:
                                    draws[f"G{a}_{g}"][b], fell[f"G{a}_{g}"] = spline(), fell[f"G{a}_{g}"] + 1
                                ks = [k for k in sets[a] if k in fb and k in okS[g]]
                                if ks:
                                    draws[f"W{a}_{g}"][b] = avg(ks)
                                elif not any(k in okS[g] for k in sets[a]):
                                    draws[f"W{a}_{g}"][b], fell[f"W{a}_{g}"] = spline(), fell[f"W{a}_{g}"] + 1
                        Myb, Mb = ctb.M(yb), ctb.M
                        for name in BOOT_RIVALS:
                            try:
                                draws[name][b] = functional(*pieces(RIVALS[name](Xb, Myb, Mb, n), pts), kind)
                            except Exception:
                                pass
                    except Exception:
                        continue
                out["ci"] = {}
                for k in names:
                    lo, hi = interval(draws[k])
                    out["ci"][k] = dict(lo=num(lo), hi=num(hi), fell=fell[k] / REPS, defined=int(np.all(np.isfinite(draws[k]), axis=1).sum()))
                secs["boot"] = time.time() - t
        out["secs"] = secs | dict(total=time.time() - t0)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def pooled_task(u: dict, run: dict, record: dict) -> dict:
    out = {k: u[k] for k in KEYS}
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        d, law, meta, s, X, y, Z, errs, pts = setup(u)
        library = [c["expr"] for c in run["cands"] if "lib" in c["src"]]
        out.update(kind=meta["kind"], truth=num(I.functionals(law, pts)[0]), med_defined=bool(pts["med_defined"]), B=dict(lo=record["B"]["lo"], hi=record["B"]["hi"], undefined=record["B"]["undefined"]))
        by_run = {}
        c0 = {c["name"]: c for c in P26.read(P37.cache_file(u, False)) if "error" not in c}
        by_run[0] = [c0[g]["exprs"] for g in P26.SRC_C]
        for k in (1, 2):
            ck = {c["name"]: c for c in read(P37.OUT_DIR / "seeds" / "cache" / f"d{d}_{u['law']}_{u['cell']}_{u['index']}_run{k}.jsonl") if "error" not in c}
            by_run[k] = [ck[g]["exprs"] for g in P26.SRC_C]
        by_run["pool"] = by_run[0] + by_run[1] + by_run[2]
        keep = ("cf", "F_sel") + tuple(f"{a}_{g}" for a in ("F", "G5", "G10", "Gall") for g in GATES) + ("A5", "Aall")
        with np.errstate(all="ignore"):
            for name, fr in by_run.items():
                fit = fit_formula(s.X, s.y, s.Z, seed=P37.work_seed(u), fronts=fr, library=library)
                est, _ = estimators(fit, X, y, Z, d, meta["kind"], errs, pts, with_listed=False)
                out[f"run{name}"] = {k: est[k] for k in keep if k in est}
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


# ------------------------------------------------------------------ running


def run_pool(todo: list, submit, path: Path, label, workers: int) -> int:
    total, n_done, n_fail, t0, pending, crashed = len(todo), 0, 0, time.time(), {}, False
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do, {workers} workers, {path.name}", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[submit(pool, u)] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                r = fut.result()
                with open(path, "a", encoding="utf-8") as f:
                    f.write(json.dumps(r) + "\n")
                if "error" in r:
                    n_fail += 1
                    print(f"{label(u)} ERROR {r['error'].strip().splitlines()[-1][:200]}", flush=True)
                    continue
                n_done += 1
                el = time.time() - t0
                sec = r["secs"]["total"] if isinstance(r["secs"], dict) else r["secs"]
                print(f"[{n_done}/{total}] {label(u)} {sec:.0f}s  {el:.0f}s elapsed, about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


def records():
    od = P26.out_dir(False)
    formula = {P37.key(r): r for r in P26.read(od / "formula.jsonl") if "error" not in r}
    runs = {P37.key(r): r for r in P26.read(od / "runs.jsonl") if "error" not in r}
    return formula, runs


def part_run(workers: int, limit: int | None, no_boot: bool) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    formula, runs = records()
    got = read(REC)
    done = {key(r) for r in got if "error" not in r}
    failed: dict = {}
    for r in got:
        if "error" in r:
            failed[key(r)] = failed.get(key(r), 0) + 1
    todo = [u for u in P37.units(False) if P37.key(u) in formula and P37.key(u) not in done and failed.get(P37.key(u), 0) < 2]
    todo.sort(key=lambda u: u["index"] not in BOOT_INDICES)  # the samples with bootstraps first (stable)
    todo = todo[:limit]
    label = lambda u: f"d={u['d']} {u['law']} {u['cell']} index={u['index']}"  # noqa: E731
    return run_pool(todo, lambda pool, u: pool.submit(task, u, runs[P37.key(u)], formula[P37.key(u)], (u["index"] in BOOT_INDICES) and not no_boot), REC, label, workers)


def part_pooled(workers: int, limit: int | None) -> int:
    if DESIGN != "37":
        raise SystemExit("--part pooled is for --design 37")
    OUT.mkdir(parents=True, exist_ok=True)
    formula, runs = records()
    done = {key(r) for r in read(POOLED) if "error" not in r}
    todo = [u for u in P37.units(False) if u["cell"] == "base1000" and u["index"] == 0 and P37.key(u) in formula and P37.key(u) not in done][:limit]
    label = lambda u: f"d={u['d']} {u['law']} pooled"  # noqa: E731
    return run_pool(todo, lambda pool, u: pool.submit(pooled_task, u, runs[P37.key(u)], formula[P37.key(u)]), POOLED, label, workers)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", choices=("37", "38"), default="37")
    ap.add_argument("--part", choices=("run", "pooled", "report"), required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--no-boot", action="store_true")
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(part_run(a.workers, a.limit, a.no_boot))
    if a.part == "pooled":
        sys.exit(part_pooled(a.workers, a.limit))
    from phase40_dev_report import report

    report()
