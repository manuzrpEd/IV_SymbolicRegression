"""Phase 36, part B, EXPLORATORY: split-sample confidence intervals for elasticities after the selection of a form.

Everything here is computed on USED samples (the samples of Phases 26 and 27, regenerated from their seeds; the
candidate records of phase29/). Nothing it finds is evidence: it decides what a later pre-registered test on new
samples should test. No search is run, no existing file is edited, no record of an earlier phase is changed.

    python experiments/phase36_inference.py --part verify                  # the variance formula against the spread of the estimator
                                                                           # over new draws -> phase36/inference/verify.jsonl (resumable)
    python experiments/phase36_inference.py --part run --workers 2 --blocks 5   # the split-sample intervals -> split.jsonl (resumable)
    python experiments/phase36_inference.py --part pseudo                  # pseudo-true values of the wrong forms selected -> pseudo.jsonl (resumable)
    python experiments/phase36_inference.py --part boot                    # pairs bootstrap of the control-function spline on a
                                                                           # small subset -> boot.jsonl (resumable)
    python experiments/phase36_inference.py --part flags                   # where a stored fit of a law in levels is not positive at a
                                                                           # point (no elasticity) -> flags.jsonl; before the report
    python experiments/phase36_inference.py --part report                  # -> phase36/inference/results.md

The procedure explored (per sample; "S" the selection half, "E" the estimation half; a seeded random split in halves):

  selection on S   the rule of P on S alone: instrument basis `multi_criterion(Z_S)`, pilot robust weight, the
                   control-function spline of S as the target of the library pre-screen (`phase26.library`, the 40 best
                   forms), the templates; every candidate refitted by GMM with the pilot weight (`symiv.selection.score`;
                   4 starts for the templates, 2 for the library forms and the search formulas, where P uses 4
                   throughout: a deviation, to halve the cost); the smallest J + p ln n + 0.5 nodes ln(9 + d).
                   Two candidate sets:
                     L  "listed": library + templates. Nothing of E enters: the split is clean. (The library short list
                        is itself chosen on data, by least squares on the first-step fit, so it is redone on S here; the
                        short list of the record was chosen on the full sample and is NOT used.)
                     A  "all": L and the formulas of the three searches of the record. FLAGGED: those searches were run on
                        the first step of the FULL sample, so E contaminates the candidates of S. (The library part of
                        this set is the short list of S, not that of the record.)
  estimation on E  the selected form's constants by nonlinear 2SLS on E: the minimiser of ||A_E' r||^2, i.e. one-step
                   GMM with the weight (B'B/n)^{-1}, constants within +-10, started at the constants of S and at two
                   perturbations of them. Two instrument sets: "P", the basis of P for the size of E; "poly", all monomials
                   of the standardised instruments up to the smallest total degree D >= 2 with at least p + 2 columns
                   (a small basis: fewer moments, less many-instrument bias).
  variance         with f_i = f(X_i, theta), r = y - f, F = df/dtheta' (n x p), P = A A', m = P r (the part of the residual
                   that the instruments explain: zero in the limit iff the form satisfies the moments), e = r - m:
                     standard (correct form, heteroskedasticity-robust):
                         V_std = (F'PF)^{-1} [sum_i (PF)_i (PF)_i' r_i^2] (F'PF)^{-1}
                     robust to misspecification of the form and to heteroskedasticity (Hall and Inoue 2003, the one-step
                     estimator with W = (Z'Z/n)^{-1}; Hansen and Lee 2021):
                         H = F'PF - sum_i m_i d2f_i/dtheta dtheta',   psi_i = (PF)_i e_i + F_i m_i,
                         V_rob = H^{-1} [sum_i psi_i psi_i'] H^{-1}'
                     (the influence function of the estimator when E[z r] != 0: the extra terms are the variation of the
                     Jacobian and of the weight (Z'Z/n)^{-1}, which multiply the nonzero moment). Both times n/(n - p).
                     Derivatives are central differences. V_rob is centred at the PSEUDO-TRUE constants of the form for
                     this instrument set; it does not make the interval cover the law when the form is wrong.
  functionals      the elasticity of the quantity in each regressor (for a law in levels g_j / g, for a law in logs g_j;
                   `symiv.metrics_multi`) at the median point of the regressors of the full sample ("med"), and its average
                   over the interior points of the full sample ("avg": every regressor between its 5th and 95th
                   percentile; for a law in levels the points where the law is above 5% of its sd). The points are held
                   fixed; the target is the same functional of the law f0 at the same points. Delta method, numerical
                   gradient. d functionals of each kind per sample.
  interval         estimate +- z se, nominal 95% and 90%.
  cross-fitting    the halves are swapped; the two estimates are averaged and the variance of the average is taken as
                   (V_1 + V_2) / 4, as if the two were independent (they are when the same true form is selected twice;
                   otherwise the form estimated on one half was chosen on the other and the formula is a working one).
Also recorded: the true form estimated on each half without selection ("oracle"; laws of the class); the same-sample
interval of the form that the record's selection chose on the full sample, estimated on the full sample ("naive": LT =
listed candidates of the record, P = all); Hansen's J of the selected form on E (two-step GMM, P's basis).

Order of the run (`--blocks`): blocks of seed indices, so that an interrupted run is balanced. Tier 1: group A, d = 1, 2, 3,
n = 1,000, 2,000, 4,000 (Phase 26, homoskedastic). Tier 2: group B, the same cells. Tier 3: Phase 27 (d = 2, n = 1,000,
pi = 0.6, 0.4, 0.25, 0.15), group A. Tier 4: group C at n = 2,000. Block 1: tier 1, seed indices 0, 6. Block 2: tier 2,
index 0. Block 3: tier 3, indices 0, 6. Block 4: tier 4, index 0. Block 5: tier 1, indices 3, 9. Block 6: tier 2, index 6;
tier 3, indices 3, 9; tier 4, index 6. Block 7: tier 1, indices 1, 7. Block 8: tier 2, indices 3, 9. ...
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase26 as P26  # noqa: E402  (first: sets the thread variables before NumPy loads; loads no PySR/Julia)

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

import phase25_common as C  # noqa: E402
from phase25_generation import exact_form  # noqa: E402
from phase36_strength import regenerate  # noqa: E402

from symiv import selection  # noqa: E402
from symiv._lsq import robust_least_squares  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria import MomentCriterion  # noqa: E402
from symiv.criteria.instruments import orthonormalize, polynomial_basis  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm, pilot_weight  # noqa: E402
from symiv.metrics_multi import log_gradient  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

HERE = Path(__file__).parent
OUT = HERE / "phase36" / "inference"
SPLIT = OUT / "split.jsonl"
VERIFY = OUT / "verify.jsonl"
PSEUDO = OUT / "pseudo.jsonl"
BOOT = OUT / "boot.jsonl"
RECORDS = HERE / "phase29" / "candidates.jsonl"
KEYS = ("phase", "d", "law", "n", "cell", "index", "pi")
BOUND = 10.0
AT_BOUND = 1e-6
FLOOR = 0.05
SEED_ORDER = (0, 6, 3, 9, 1, 7, 4, 10, 2, 8, 5, 11)
MAIN_NS = (1000, 2000, 4000)
BASES = ("P", "poly")
Z95, Z90 = 1.959964, 1.644854


def key(r: dict) -> tuple:
    return tuple(r.get(k) for k in KEYS)


def read(path: Path) -> list[dict]:
    out = []
    if path.exists():
        for line in open(path, encoding="utf-8"):
            line = line.strip()
            if line:
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    continue
    return out


def labels(u: dict) -> tuple:
    return (u["phase"], u["d"], u["law"], u["n"], u["cell"], u["index"], str(u.get("pi")))


# ------------------------------------------------------------------ numerical derivatives


def jac(fun, theta: np.ndarray, rel: float = 1e-6) -> np.ndarray:
    """d fun / d theta' by central differences: (len(fun), p)."""
    theta = np.asarray(theta, dtype=float)
    cols = []
    for k in range(len(theta)):
        e = np.zeros_like(theta)
        e[k] = rel * max(1.0, abs(theta[k]))
        with np.errstate(all="ignore"):
            cols.append((np.asarray(fun(theta + e), dtype=float) - np.asarray(fun(theta - e), dtype=float)) / (2 * e[k]))
    return np.column_stack(cols) if cols else np.zeros((len(np.atleast_1d(fun(theta))), 0))


def hess(fun, theta: np.ndarray, rel: float = 1e-4) -> np.ndarray:
    """The Hessian of a scalar function by central differences."""
    theta = np.asarray(theta, dtype=float)
    p = len(theta)
    h = rel * np.maximum(1.0, np.abs(theta))
    E = np.diag(h)
    H = np.empty((p, p))
    with np.errstate(all="ignore"):
        f0 = fun(theta)
        for i in range(p):
            H[i, i] = (fun(theta + E[i]) - 2 * f0 + fun(theta - E[i])) / h[i] ** 2
            for j in range(i + 1, p):
                H[i, j] = H[j, i] = (fun(theta + E[i] + E[j]) - fun(theta + E[i] - E[j]) - fun(theta - E[i] + E[j]) + fun(theta - E[i] - E[j])) / (4 * h[i] * h[j])
    return H


# ------------------------------------------------------------------ the functionals


def make_points(law, kind: str, X: np.ndarray) -> dict:
    """The median point and the interior points of a sample, and the floor of a law in levels."""
    f0 = np.asarray(law(X), dtype=float)
    sd = float(f0.std())
    lo, hi = np.quantile(X, (0.05, 0.95), axis=0)
    inner = np.all((X >= lo) & (X <= hi), axis=1)
    if kind == "level":
        inner &= f0 > FLOOR * sd
    med = np.median(X, axis=0)
    return dict(kind=kind, med=med, Xin=X[inner], floor=FLOOR * sd, sd=sd,
                med_defined=bool(kind != "level" or float(law(med[None, :])[0]) > FLOOR * sd), n_in=int(inner.sum()))


def functionals(g, pts: dict) -> tuple[np.ndarray, bool]:
    """(the 2 d functionals: the elasticities at the median point, then their averages over the interior points; whether
    a law in levels is at or below the floor at one of the points, where its elasticity is not defined)."""
    kind, med, Xin = pts["kind"], pts["med"], pts["Xin"]
    with np.errstate(all="ignore"):
        Dm = log_gradient(g, med[None, :])[0]
        Di = log_gradient(g, Xin)
        low = False
        if kind == "level":
            gm = float(np.asarray(g(med[None, :]), dtype=float).reshape(-1)[0])
            gi = np.broadcast_to(np.asarray(g(Xin), dtype=float).reshape(-1), (len(Xin),))
            low = not (np.isfinite(gm) and gm > pts["floor"] and bool(np.all(np.isfinite(gi))) and bool(np.all(gi > pts["floor"])))
            Em, avg = Dm / gm, (Di / gi[:, None]).mean(axis=0)
        else:
            Em, avg = Dm, Di.mean(axis=0)
    return np.concatenate([Em, avg]), low


# ------------------------------------------------------------------ nonlinear 2SLS and its variances


def small_basis(Z: np.ndarray, p: int) -> np.ndarray:
    q, D = Z.shape[1], 2
    while math.comb(q + D, D) < p + 2:
        D += 1
    return orthonormalize(polynomial_basis(Z, D))


def basis_for(Z: np.ndarray, name: str, p: int) -> np.ndarray:
    return multi_criterion(Z).A if name == "P" else small_basis(Z, p)


def nl2sls(form, X, y, A, start, n_starts: int, seed: int):
    """The minimiser of ||A'r||^2 over the constants within +-BOUND (the first step of `symiv.gmm.fit_gmm`)."""
    p = form.n_constants
    if p == 0:
        return np.empty(0)

    def mom(theta):
        r = y - form(X, theta)
        return A.T @ r if np.all(np.isfinite(r)) else np.full(A.shape[1], 1e6)

    rng = np.random.default_rng(seed)
    start = np.asarray(start, dtype=float)
    starts = [start] + [start * (1 + 0.5 * rng.standard_normal(p)) + 0.1 * rng.standard_normal(p) for _ in range(n_starts - 1)]
    eps = 1e-9 * BOUND
    fits = [robust_least_squares(mom, np.clip(s, -BOUND + eps, BOUND - eps), bounds=(-BOUND, BOUND)) for s in starts]
    fits = [f for f in fits if f is not None and np.all(np.isfinite(y - form(X, f.x)))]
    return min(fits, key=lambda f: f.cost).x if fits else None


def variances(form, X, y, A, theta):
    """(V_std, V_rob, diagnostics) of the module docstring."""
    n, p = len(y), len(theta)
    r = y - form(X, theta)
    F = jac(lambda th: form(X, th), theta)
    if not np.all(np.isfinite(F)):
        return None
    PF = A @ (A.T @ F)
    m = A @ (A.T @ r)
    e = r - m
    G = F.T @ PF
    H = G - hess(lambda th: float(m @ form(X, th)), theta)
    if not np.all(np.isfinite(H)):
        return None
    c = n / max(n - p, 1)
    Gi = np.linalg.pinv(G, rcond=1e-12, hermitian=True)
    Hi = np.linalg.pinv(H, rcond=1e-12)
    s_std = PF * r[:, None]
    psi = PF * e[:, None] + F * m[:, None]
    V_std = c * Gi @ (s_std.T @ s_std) @ Gi
    V_rob = c * Hi @ (psi.T @ psi) @ Hi.T
    ev = np.linalg.eigvalsh(G)
    Om = (A * r[:, None] ** 2).T @ A
    g = A.T @ r
    diag = dict(cond=float(ev[-1] / max(ev[0], 1e-300)), H_pd=bool(np.linalg.eigvalsh((H + H.T) / 2)[0] > 0),
                m_share=float(m @ m / (r @ r)), J_at=float(g @ np.linalg.lstsq(Om, g, rcond=None)[0]))
    return V_std, V_rob, diag


def infer(form, start, X, y, A, pts: dict, n_starts: int, seed: int, j_test: bool = False) -> dict:
    """The form estimated on (X, y) with the instruments A, and the delta-method standard errors of the functionals."""
    p, K = form.n_constants, A.shape[1]
    out = dict(p=p, K=int(K), ok=False)
    if K < p:
        out["why"] = "fewer moments than constants"
        return out
    theta = nl2sls(form, X, y, A, start, n_starts, seed)
    if theta is None:
        out["why"] = "no finite fit"
        return out
    g = lambda th: (lambda Xn: form(Xn, th))  # noqa: E731
    est, low = functionals(g(theta), pts)
    out.update(theta=[float(t) for t in theta], at_bound=bool(np.any(np.abs(theta) >= BOUND - AT_BOUND)), est=est.tolist(), low=bool(low))
    if not np.all(np.isfinite(est)):
        out["why"] = "functional not finite"
        return out
    if p == 0:
        out.update(ok=True, se_std=[0.0] * len(est), se_rob=[0.0] * len(est))
        return out
    v = variances(form, X, y, A, theta)
    if v is None:
        out["why"] = "derivatives not finite"
        return out
    V_std, V_rob, diag = v
    D = jac(lambda th: functionals(g(th), pts)[0], theta)
    if not np.all(np.isfinite(D)):
        out["why"] = "gradient of the functional not finite"
        return out
    with np.errstate(all="ignore"):
        se_std = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", D, V_std, D), 0.0))
        se_rob = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", D, V_rob, D), 0.0))
    out.update(diag, se_std=se_std.tolist(), se_rob=se_rob.tolist(), ok=bool(np.all(np.isfinite(se_std)) and np.all(np.isfinite(se_rob))))
    if j_test and K > p:
        try:
            fit = fit_gmm(form, X, y, MomentCriterion(A, "gmm"), theta0=theta, n_starts=1, seed=seed)
            out["J2"], out["J2_p"] = float(fit.J), float(chi2.sf(fit.J, K - p))
        except Exception:
            pass
    return out


# ------------------------------------------------------------------ selection on a half


def select_half(d: int, X, y, Z, seed: int, search: list[str]) -> dict:
    """The rule of P on one half (module docstring): the selections among the listed candidates (L) and among them and
    the search formulas of the record (A)."""
    t0 = time.time()
    crit = multi_criterion(Z)
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    cf = B.fit_control_function(X, y, crit, seed=seed)
    target = cf(X)
    t1 = time.time()
    lib = P26.library(d, X, target, seed)
    t2 = time.time()
    sources: dict[str, set] = {}
    for r in lib:
        sources.setdefault(C.canon(r["expr"]), set()).add("lib")
    for e in templates_for(d).values():
        sources.setdefault(C.canon(e), set()).add("T")
    for e in search:
        sources.setdefault(e, set()).add("c")
    cands = []
    for expr, src in sources.items():
        try:
            sc = score(expr, X, y, crit, n_starts=4 if "T" in src else 2, seed=seed, weight=W, structure=selection.STRUCTURE)
            if np.isfinite(sc.mmsc):
                cands.append(dict(expr=expr, src=sorted(src), p=sc.n_constants, nodes=n_nodes(expr), J=float(sc.fit.J), score=float(sc.mmsc),
                                  fitted=str(sc.fitted_expr)))
        except Exception:
            pass
    rank = lambda c: (c["score"], c["p"], c["nodes"])  # noqa: E731
    listed = [c for c in cands if set(c["src"]) & {"lib", "T"}]
    out = dict(K=int(crit.K), n_listed=len(listed), n_all=len(cands), secs=dict(first=t1 - t0, library=t2 - t1, refit=time.time() - t2))
    out["L"] = min(listed, key=rank) if listed else None
    out["A"] = min(cands, key=rank) if cands else None
    return out


# ------------------------------------------------------------------ the task of a sample


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in KEYS}
    out["group"] = u["group"]
    try:
        t0 = time.time()
        d = u["d"]
        law, meta = P26.get_law(d, u["law"])
        kind = meta["kind"]
        inclass = u["group"] in ("A", "B")
        s = regenerate(u)
        X, y, Z = s.X, s.y, s.Z
        n = len(y)
        pts = make_points(law, kind, X)
        truth, _ = functionals(law, pts)
        out.update(kind=kind, n_in=pts["n_in"], med_defined=pts["med_defined"], truth=truth.tolist(), sd_f0=pts["sd"])
        perm = np.random.default_rng(derived_seed("phase36/split", *labels(u))).permutation(n)
        halves = [np.sort(perm[: n // 2]), np.sort(perm[n // 2:])]
        ws = derived_seed("phase36/work", *labels(u))
        true_form = parametrize(str(law.expr), d) if inclass else None

        def is_exact(expr: str) -> bool:
            if not inclass:
                return False
            try:
                return bool(exact_form(expr, law, X, n_starts=P26.EXACT_STARTS, max_points=P26.EXACT_POINTS)[0])
            except Exception:
                return False

        out["dirs"] = []
        for a in (0, 1):
            S, E = halves[a], halves[1 - a]
            sel = select_half(d, X[S], y[S], Z[S], ws + a, u["search"])
            rec = dict(sel=a, K_S=sel["K"], n_listed=sel["n_listed"], n_all=sel["n_all"], secs=sel["secs"])
            t = time.time()
            bases = {}

            def basis(b: str, p: int, E=E, bases=bases) -> np.ndarray:
                k = (b, p if b == "poly" else 0)
                if k not in bases:
                    bases[k] = basis_for(Z[E], b, p)
                return bases[k]

            for name in ("L", "A"):
                c = sel[name]
                if c is None:
                    rec[name] = None
                    continue
                if name == "A" and sel["L"] is not None and c["expr"] == sel["L"]["expr"]:
                    rec["A"] = dict(same_as_L=True)
                    continue
                form = parametrize(c["fitted"], d)
                r_ = dict(expr=c["expr"], fitted=c["fitted"], src=c["src"], p=c["p"], nodes=c["nodes"], J_S=c["J"], exact=is_exact(c["fitted"]))
                for b in BASES:
                    r_[b] = infer(form, form.values, X[E], y[E], basis(b, form.n_constants), pts, 3, ws + 10 + a, j_test=(b == "P"))
                rec[name] = r_
            if inclass:
                r_ = {}
                for b in BASES:
                    r_[b] = infer(true_form, true_form.values, X[E], y[E], basis(b, true_form.n_constants), pts, 3, ws + 20 + a, j_test=(b == "P"))
                rec["oracle"] = r_
            rec["secs"]["infer"] = time.time() - t
            out["dirs"].append(rec)
        # the same-sample interval of the selection of the record (no split), with P's basis on the full sample
        t = time.time()
        A_full = multi_criterion(Z).A
        out["naive"] = {}
        for name in ("LT", "P"):
            c = u["naive"].get(name)
            if c:
                form = parametrize(c["fitted"], d)
                out["naive"][name] = dict(infer(form, form.values, X, y, A_full, pts, 3, ws + 30), exact=bool(c.get("exact", False)), fitted=c["fitted"])
        if inclass:
            out["naive"]["oracle"] = infer(true_form, true_form.values, X, y, A_full, pts, 3, ws + 31)
        out["secs_naive"] = time.time() - t
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()
    return out


# ------------------------------------------------------------------ the plan of the run


def tier_of(r: dict) -> int | None:
    if r["phase"] == 26 and r["cell"] == "hom" and r["n"] in MAIN_NS:
        if r["group"] == "A":
            return 1
        if r["group"] == "B":
            return 2
        if r["n"] == 2000:
            return 4
    if r["phase"] == 27 and r["group"] == "A":
        return 3
    return None


def block_of(tier: int, index: int) -> int:
    """The block of the run (module docstring) of a sample of `tier` with the seed index `index`."""
    k = SEED_ORDER.index(index)
    if tier == 1:  # indices in pairs: blocks 1, 5, 7, 9, 11, 13
        return (1, 5, 7, 9, 11, 13)[k // 2]
    if tier == 2:  # blocks 2, 6, then pairs 8, 10, ...
        return 2 if k == 0 else 6 if k == 1 else 8 + 2 * ((k - 2) // 2)
    if tier == 3:  # pairs: blocks 3, 6, 8, 10, ...
        return 3 if k // 2 == 0 else 6 + 2 * (k // 2 - 1)
    return 4 if k == 0 else 6 if k == 1 else 8 + 2 * ((k - 2) // 2)


def units() -> list[dict]:
    us = []
    with open(RECORDS, encoding="utf-8") as f:
        for line in f:
            if '"cands"' not in line:
                continue
            head = line[:400]
            if '"phase": 26' in head and '"cell": "het"' in head:
                continue
            r = json.loads(line)
            if "error" in r:
                continue
            tier = tier_of(r)
            if tier is None:
                continue
            u = {k: r.get(k) for k in KEYS}
            fin = [c for c in r["cands"] if c.get("score") is not None and math.isfinite(c["score"]) and c.get("fitted") is not None]
            rank = lambda c: (c["score"], c["p"], c["nodes"])  # noqa: E731
            listed = [c for c in fin if set(c["src"]) & {"lib", "T"}]
            naive = {}
            if listed:
                c = min(listed, key=rank)
                naive["LT"] = dict(fitted=c["fitted"], exact=bool(c.get("exact", False)))
            if fin:
                c = min(fin, key=rank)
                naive["P"] = dict(fitted=c["fitted"], exact=bool(c.get("exact", False)))
            u.update(group=r["group"], tier=tier, block=block_of(tier, r["index"]), naive=naive,
                     search=[c["expr"] for c in r["cands"] if set(c["src"]) & set(P26.SRC_C)])
            us.append(u)
    us.sort(key=lambda u: (u["block"], u["tier"], SEED_ORDER.index(u["index"]), u["n"], -(u.get("pi") or 0), u["d"], u["law"]))
    return us


def part_run(workers: int, blocks: int, limit: int | None) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in read(SPLIT) if "error" not in r}
    plan = [u for u in units() if u["block"] <= blocks]
    todo = [u for u in plan if key(u) not in done]
    if limit:
        todo = todo[:limit]
    print(f"split: blocks 1 to {blocks}: {len(plan)} samples, {len(plan) - len([u for u in plan if key(u) not in done])} done, {len(todo)} to do now", flush=True)
    t0 = time.time()
    failed = 0
    with open(SPLIT, "a", encoding="utf-8") as f:
        if workers <= 1:
            results = (task(u) for u in todo)
        else:
            ex = ProcessPoolExecutor(max_workers=workers)
            results = (fu.result() for fu in as_completed([ex.submit(task, u) for u in todo]))
        for i, r in enumerate(results, 1):
            failed += "error" in r
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s  d={r['d']} {r['law']} n={r['n']} pi={r.get('pi')} index={r['index']}  "
                  f"{r.get('secs', float('nan')):.0f} s{'  ERROR' if 'error' in r else ''}", flush=True)
    if failed:
        raise SystemExit(f"{failed} samples ended with an error")


# ------------------------------------------------------------------ part verify: the variance against the spread

VERIFY_R = 300
VERIFY_N = 1000
VERIFY_CONFIGS = (
    dict(name="d = 1, law power, true form", d=1, law="power", form=None),
    dict(name="d = 1, law saturation, form a x^b (wrong)", d=1, law="saturation", form="2.0*x0**0.7"),
    dict(name="d = 2, law ces, true form", d=2, law="ces", form=None),
    dict(name="d = 2, law ces, form Cobb-Douglas (wrong)", d=2, law="ces", form="1.5*x0**0.5*x1**0.5"),
    dict(name="d = 3, law cobb_douglas, true form", d=3, law="cobb_douglas", form=None),
)


def part_verify(reps: int) -> None:
    """For a fixed form, `reps` new samples of n = 1,000 (tag "phase36-verify", never used elsewhere): the estimate of
    the functionals at fixed points (the median point and the interior points of one reference draw) and both standard
    errors, with P's basis and with the small basis. The report compares the standard deviation of the estimates over
    the samples with the standard errors."""
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    done = {(r["config"], r["rep"]) for r in read(VERIFY)}
    t0 = time.time()
    with open(VERIFY, "a", encoding="utf-8") as f:
        for ci, cfg in enumerate(VERIFY_CONFIGS):
            d = cfg["d"]
            law, meta = P26.get_law(d, cfg["law"])
            form = parametrize(cfg["form"] or str(law.expr), d)
            ref = simulate_multi(law, 2000, 0, "hom", tag="phase36-verify-points")
            pts = make_points(law, meta["kind"], ref.X)
            truth, _ = functionals(law, pts)
            start = form.values
            for rep in range(reps):
                if (ci, rep) in done:
                    continue
                s = simulate_multi(law, VERIFY_N, rep, "hom", tag="phase36-verify")
                rec = dict(config=ci, name=cfg["name"], rep=rep, truth=truth.tolist(), wrong=cfg["form"] is not None)
                for b in BASES:
                    r_ = infer(form, start, s.X, s.y, basis_for(s.Z, b, form.n_constants), pts, 3, rep, j_test=(b == "P"))
                    rec[b] = {k: r_.get(k) for k in ("ok", "est", "se_std", "se_rob", "at_bound", "m_share", "K", "p", "J2_p")}
                f.write(json.dumps(rec) + "\n")
                if rep % 50 == 49:
                    f.flush()
                    print(f"  {cfg['name']}: {rep + 1}/{reps}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part pseudo: pseudo-true values of wrong forms

PSEUDO_N = 60000
_BIG: dict = {}


def big_sample(u: dict, n_e: int, name: str, p: int):
    """A large noise-free sample of the design of `u` and the instrument set `name` built on it as for a half of n_e
    observations (P's basis: the number of columns of that size; knots at the quantiles of the large sample)."""
    from symiv.criteria.criterion import gmm_criterion
    from symiv.criteria.instruments import spline_basis
    from symiv.criteria.multi import columns_per_instrument, interaction_columns

    d, pi = u["d"], u.get("pi")
    law, _ = P26.get_law(d, u["law"])
    ks = (d, pi, u["law"])
    if ks not in _BIG:
        for k in [k for k in _BIG if isinstance(k, tuple) and len(k) == 3]:
            del _BIG[k]
        par = {} if pi is None else {"pi": pi}
        s = simulate_multi(law, PSEUDO_N, 0, "hom", tag="phase36-pseudo", **par)
        _BIG.clear()
        _BIG[ks] = (s.X, np.asarray(law(s.X), dtype=float), s.Z)
    X, f0, Z = _BIG[ks]
    kb = (name, n_e, p if name == "poly" else 0, "basis")
    if kb not in _BIG:
        if name == "poly":
            A = small_basis(Z, p)
        elif d == 1:
            from symiv.criteria.instruments import default_n_instruments

            A = gmm_criterion(Z, K=default_n_instruments(n_e)).A
        else:
            A = orthonormalize(np.hstack([spline_basis(Z, d * columns_per_instrument(n_e, d)), interaction_columns(Z, n_e >= 1000)]))
        _BIG[kb] = A
    return X, f0, _BIG[kb]


def part_pseudo(limit: int | None) -> None:
    """For every selection of a form that is not the true form (sets L and A, both directions, both instrument sets):
    the constants that minimise the population criterion of the form, approximated on a noise-free sample of 60,000
    draws (E[z u] = 0, so the outcome can be replaced by the law), and the functionals at them at the points of the
    sample: the pseudo-true values at which V_rob is centred."""
    warnings.filterwarnings("ignore")
    done = {(key(r), r["sel"], r["set"], r["basis"]) for r in read(PSEUDO)}
    rows = [r for r in read(SPLIT) if "error" not in r]
    rows.sort(key=lambda r: (r["d"], str(r.get("pi")), r["law"], r["n"]))
    todo = []
    for r in rows:
        for dr in r["dirs"]:
            for name in ("L", "A"):
                c = dr.get(name)
                if not c or c.get("same_as_L") or c["exact"]:
                    continue
                for b in BASES:
                    if c[b].get("ok") and (key(r), dr["sel"], name, b) not in done:
                        todo.append((r, dr["sel"], name, b, c))
    if limit:
        todo = todo[:limit]
    print(f"pseudo: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with open(PSEUDO, "a", encoding="utf-8") as f:
        for i, (r, a, name, b, c) in enumerate(todo, 1):
            rec = {k: r.get(k) for k in KEYS}
            rec.update(sel=a, set=name, basis=b)
            try:
                d = r["d"]
                law, meta = P26.get_law(d, r["law"])
                form = parametrize(c["fitted"], d)
                n_e = r["n"] - r["n"] // 2 if a == 0 else r["n"] // 2
                X, f0, A = big_sample(r, n_e, b, form.n_constants)
                theta = nl2sls(form, X, f0, A, np.array(c[b]["theta"]), 2, 0)
                s = regenerate(r)
                pts = make_points(law, meta["kind"], s.X)
                val, _ = functionals(lambda Xn: form(Xn, theta), pts)
                rec.update(theta=[float(t) for t in theta], pseudo=val.tolist(), low=nonpositive(lambda Xn: form(Xn, theta), pts))
            except Exception:
                rec["error"] = traceback.format_exc()[-1500:]
            f.write(json.dumps(rec) + "\n")
            if i % 20 == 0 or i == len(todo):
                f.flush()
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part boot: a nonparametric benchmark

BOOT_REPS = 60


def part_boot(reps: int, limit: int | None) -> None:
    """Pairs bootstrap of the control-function spline (P's first step, re-tuned on every resample) on the full sample
    of a small subset: group A, n = 2,000, d = 1, 2, 3, seed index 0 (9 samples). The functionals at the points of the
    sample; the percentile interval and the bootstrap standard deviation."""
    warnings.filterwarnings("ignore")
    done = {key(r) for r in read(BOOT) if "error" not in r}
    rows = [r for r in read(SPLIT) if "error" not in r and r["group"] == "A" and r["phase"] == 26 and r["n"] == 2000 and r["index"] == 0]
    rows.sort(key=lambda r: (r["d"], r["law"]))
    todo = [r for r in rows if key(r) not in done]
    if limit:
        todo = todo[:limit]
    print(f"boot: {len(done)} done, {len(todo)} to do, {reps} resamples each", flush=True)
    with open(BOOT, "a", encoding="utf-8") as f:
        for r in todo:
            t0 = time.time()
            rec = {k: r.get(k) for k in KEYS}
            try:
                d = r["d"]
                law, meta = P26.get_law(d, r["law"])
                s = regenerate(r)
                X, y, Z = s.X, s.y, s.Z
                n = len(y)
                pts = make_points(law, meta["kind"], X)
                ws = derived_seed("phase36/boot", *labels(r))
                est, low = functionals(B.fit_control_function(X, y, multi_criterion(Z), seed=ws), pts)
                rng = np.random.default_rng(ws)
                draws = []
                for b in range(reps):
                    idx = rng.integers(0, n, n)
                    try:
                        v, lw = functionals(B.fit_control_function(X[idx], y[idx], multi_criterion(Z[idx]), seed=ws + 1 + b), pts)
                        if np.all(np.isfinite(v)):
                            draws.append(v)
                    except Exception:
                        pass
                D = np.array(draws)
                rec.update(truth=r["truth"], est=est.tolist(), low=bool(low), reps=len(draws), sd=D.std(axis=0, ddof=1).tolist(),
                           q025=np.quantile(D, 0.025, axis=0).tolist(), q975=np.quantile(D, 0.975, axis=0).tolist(), secs=time.time() - t0)
            except Exception:
                rec["error"] = traceback.format_exc()[-1500:]
            f.write(json.dumps(rec) + "\n")
            f.flush()
            print(f"  d={r['d']} {r['law']}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part flags: where an elasticity is not defined

FLAGS = OUT / "flags.jsonl"


def nonpositive(g, pts: dict) -> bool:
    """A law in levels has no elasticity where the function is not positive: whether the estimate g is non-finite or
    not positive at the median point or at one of the interior points. (The flag `low` of the run records is stricter:
    it also marks an estimate that is positive and at or below 5% of the sd of the law at one point, which happens to
    the true form itself at points where the law is just above that floor; the report uses this flag instead.)"""
    if pts["kind"] != "level":
        return False
    with np.errstate(all="ignore"):
        v = np.concatenate([np.asarray(g(pts["med"][None, :]), dtype=float).reshape(-1),
                            np.broadcast_to(np.asarray(g(pts["Xin"]), dtype=float).reshape(-1), (len(pts["Xin"]),))])
    return not bool(np.all(np.isfinite(v)) and np.all(v > 0))


def part_flags() -> None:
    """For every stored fit of `split.jsonl`: `nonpositive` at the stored constants (no fit is redone)."""
    warnings.filterwarnings("ignore")
    done = {key(r) for r in read(FLAGS)}
    todo = [r for r in read(SPLIT) if "error" not in r and key(r) not in done]
    print(f"flags: {len(done)} done, {len(todo)} to do", flush=True)
    with open(FLAGS, "a", encoding="utf-8") as f:
        for r in todo:
            rec = {k: r.get(k) for k in KEYS}
            rec["flags"] = {}
            if r["kind"] == "level":
                d = r["d"]
                law, meta = P26.get_law(d, r["law"])
                pts = make_points(law, meta["kind"], regenerate(r).X)
                forms = {}

                def flag(expr: str, q: dict) -> bool | None:
                    if "theta" not in q:
                        return None
                    form = forms.setdefault(expr, parametrize(expr, d))
                    th = np.array(q["theta"], dtype=float)
                    return nonpositive(lambda Xn: form(Xn, th), pts)

                for dr in r["dirs"]:
                    for name in ("L", "A", "oracle"):
                        c = dr.get(name)
                        if not c or c.get("same_as_L"):
                            continue
                        expr = str(law.expr) if name == "oracle" else c["fitted"]
                        for b in BASES:
                            rec["flags"][f"{dr['sel']}/{name}/{b}"] = flag(expr, c[b])
                for name, c in r["naive"].items():
                    rec["flags"][f"naive/{name}"] = flag(str(law.expr) if name == "oracle" else c["fitted"], c)
            f.write(json.dumps(rec) + "\n")
            f.flush()


def apply_flags(rows: list[dict]) -> int:
    """Replaces the flag `low` of every stored fit by `nonpositive` where `--part flags` has computed it; returns the
    number of samples without flags."""
    fl = {key(r): r["flags"] for r in read(FLAGS)}
    missing = 0
    for r in rows:
        g = fl.get(key(r))
        if g is None:
            missing += 1
            continue
        for dr in r["dirs"]:
            for name in ("L", "A", "oracle"):
                c = dr.get(name)
                if not c or c.get("same_as_L"):
                    continue
                for b in BASES:
                    v = g.get(f"{dr['sel']}/{name}/{b}")
                    c[b]["low"] = bool(v) if v is not None else (False if r["kind"] != "level" else c[b].get("low", False))
        for name, c in r["naive"].items():
            v = g.get(f"naive/{name}")
            c["low"] = bool(v) if v is not None else (False if r["kind"] != "level" else c.get("low", False))
    return missing


# ------------------------------------------------------------------ part report

RESULTS = OUT / "results.md"
SETS = {"L": "listed candidates (clean split)", "A": "all candidates (FLAGGED: searches on the full sample)", "oracle": "the true form, no selection"}


def _q(dr: dict, setname: str):
    """(the record of the selected form of a direction, its inference by instrument set)."""
    c = dr.get(setname)
    if setname == "A" and c and c.get("same_as_L"):
        c = dr.get("L")
    if not c:
        return None
    if setname == "oracle":
        return dict(exact=True, P=c["P"], poly=c["poly"], src=["oracle"])
    return c


def kinked(c: dict, r: dict) -> bool:
    """The form has a max or a min (the true form of the law `leontief`): its elasticities are not smooth in the constants."""
    f = c.get("fitted")
    return (r["law"] == "leontief") if f is None else ("Max(" in f or "Min(" in f)


def items(r: dict, setname: str, basis: str, var: str, kind: str, mode: str = "single") -> list[dict]:
    """The intervals of a sample: one per direction and regressor ("single"), or one per regressor from the two
    directions averaged ("cross"), or the same-sample interval of the record's selection ("naive"; setname LT, P or
    oracle). An interval is undefined when the fit failed, a law in levels is not above its floor at a point, or the
    functional is not defined for the law."""
    d = r["d"]
    idx = range(d) if kind == "med" else range(d, 2 * d)
    base = dict(key=key(r), group=r["group"], d=d, n=r["n"], pi=r.get("pi"), law=r["law"])
    out = []

    def one(q: dict, i: int):
        if not (q.get("ok") and not q.get("low") and (kind != "med" or r["med_defined"])):
            return None
        se = q["se_" + var][i]
        return q["est"][i], se

    if mode == "naive":
        c = r["naive"].get(setname)
        if not c:
            return out
        for i in idx:
            v = one(c, i)
            it = dict(base, exact=bool(c.get("exact", setname == "oracle")), defined=v is not None, at_bound=bool(c.get("at_bound")), jp=None)
            if v:
                it.update(est=v[0], se=v[1], truth=r["truth"][i])
            out.append(it)
        return out
    cs = [_q(dr, setname) for dr in r["dirs"]]
    if mode == "single":
        for c in cs:
            if not c:
                continue
            for i in idx:
                v = one(c[basis], i)
                it = dict(base, exact=bool(c["exact"]), defined=v is not None, at_bound=bool(c[basis].get("at_bound")), jp=c["P"].get("J2_p"),
                          p=c[basis].get("p"), kink=kinked(c, r))
                if v:
                    it.update(est=v[0], se=v[1], truth=r["truth"][i])
                out.append(it)
        return out
    if len(cs) != 2 or not all(cs):
        return out
    for i in idx:
        v = [one(c[basis], i) for c in cs]
        it = dict(base, exact=bool(cs[0]["exact"] and cs[1]["exact"]), n_exact=int(cs[0]["exact"]) + int(cs[1]["exact"]), defined=all(x is not None for x in v),
                  at_bound=bool(cs[0][basis].get("at_bound") or cs[1][basis].get("at_bound")), jp=None)
        if it["defined"]:
            it.update(est=0.5 * (v[0][0] + v[1][0]), se=0.5 * math.sqrt(v[0][1] ** 2 + v[1][1] ** 2), truth=r["truth"][i])
        out.append(it)
    return out


def cover(its: list[dict], z: float = Z95, target: str = "truth") -> tuple[float, float, int, int]:
    """(coverage rate, its standard error with the samples as clusters, intervals, samples) over the defined intervals."""
    its = [it for it in its if it["defined"] and it.get(target) is not None]
    by = {}
    for it in its:
        c = by.setdefault(it["key"], [0, 0])
        c[0] += abs(it["est"] - it[target]) <= z * it["se"]
        c[1] += 1
    N, S = sum(c[1] for c in by.values()), len(by)
    if not N:
        return float("nan"), float("nan"), 0, 0
    p = sum(c[0] for c in by.values()) / N
    se = math.sqrt(S / (S - 1) * sum((c[0] - p * c[1]) ** 2 for c in by.values())) / N if S > 1 else float("nan")
    return p, se, N, S


def pc(its, z=Z95, target="truth") -> str:
    p, se, N, S = cover(its, z, target)
    return "–" if not N else f"{100 * p:.0f} ({100 * se:.0f})" if se == se else f"{100 * p:.0f}"


def length(its) -> str:
    v = [2 * Z95 * it["se"] for it in its if it["defined"]]
    return f"{np.median(v):.3f}" if v else "–"


def nint(its) -> str:
    d_ = sum(it["defined"] for it in its)
    return f"{d_}" + (f" (+{len(its) - d_} undefined)" if len(its) > d_ else "")


def share(its, f) -> str:
    v = [bool(f(it)) for it in its]
    return f"{sum(v)}/{len(v)}" if v else "–"


def zstats(its) -> str:
    z = np.array([(it["est"] - it["truth"]) / it["se"] for it in its if it["defined"] and it["se"] > 0])
    return f"{np.mean(z):+.2f} / {np.std(z, ddof=1):.2f}" if len(z) > 1 else "–"


def gather(rows, setname, basis, var, kind, mode="single") -> list[dict]:
    return [it for r in rows for it in items(r, setname, basis, var, kind, mode)]


def cells_dn(rows) -> list[tuple[str, list[dict]]]:
    out = []
    for d in (1, 2, 3):
        for n in MAIN_NS:
            rs = [r for r in rows if r["d"] == d and r["n"] == n]
            if rs:
                out.append((f"{d} | {n:,}", rs))
        rs = [r for r in rows if r["d"] == d]
        if rs:
            out.append((f"{d} | all", rs))
    out.append(("all | all", rows))
    return out


def headline(rows, setname: str, basis: str, kind: str, first: str = "d | n") -> list[str]:
    """One table: single split (robust and standard variance), cross-fitted, lengths, share of true forms."""
    L = [f"| {first} | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | "
         "cross-fit median length |", "|" + "---|" * (10 + first.count("|") + 1)]
    for label, rs in (cells_dn(rows) if first == "d | n" else rows):
        s_r, s_s = gather(rs, setname, basis, "rob", kind), gather(rs, setname, basis, "std", kind)
        x_r = gather(rs, setname, basis, "rob", kind, "cross")
        L.append(f"| {label} | {len(rs)} | {nint(s_r)} | {share(s_r, lambda it: it['exact'])} | {pc(s_r)} | {pc(s_s)} | {pc(s_r, Z90)} | {length(s_r)} | "
                 f"{pc(x_r)} | {pc(x_r, Z90)} | {length(x_r)} |")
    return L


SUMMARY_SAMPLES = 168  # the reading below was written for this many samples; it is printed only for them
SUMMARY = """## 0. What the tables say (written for the 168 samples of blocks 1 to 5; exploratory)

1. **The variance formula is right; the interval is an interval for the pseudo-true value of the selected form.** Over new draws the robust standard error is 0.95 to 1.08 of the spread of the estimator for true forms and for a wrong form with one regressor (section 11); for a wrong form with two regressors it is 0.78 of it where the standard sandwich is 0.55. Where a wrong form was selected, the robust interval for the elasticity at the median point covers the pseudo-true value in 93 (2)% of the 312 intervals of the listed candidates and the law in 49 (4)%; for the average elasticity, 93 (2)% and 74 (3)% (section 9).
2. **True and smooth form selected: nominal.** Group A, listed candidates: 94 (2)% at nominal 95% and 90 (2)% at 90% for both functionals (199 intervals; section 2). The true form without selection gives 90 to 97% at one and two regressors (section 3).
3. **Forms with max or min (the Leontief law): the delta method fails.** The elasticity at a point jumps with the constants and its interval has length zero in most cases (covered when the estimated arm is the right one, 91 (3)%); for the average elasticity the numerical gradient misses the movement of the kink and the true form itself covers 71 (8)% at three regressors (section 5).
4. **Wrong form selected: the interval misses the law**, 66 (5)% for the elasticity at the median point and 74 (5)% for the average in group A (section 2). On a half the listed selection is the true form in 317 of 432 intervals, so the unconditional coverage in group A is 86 (2)% for both functionals (cross-fit 83 (3)% and 88 (2)%), and for the elasticity at the median point from 72 to 75% at n = 1,000 with one and three regressors to 88 to 92% at n = 4,000 (section 1).
5. **Off the lists the interval is not valid**: laws of the class on no list 33 (5)% and 64 (7)% (median point, average); laws outside the class 17 (10)% and 72 (6)% (section 6).
6. **Weaker instruments**: 91 (9)% at π = 0.6 and 67 to 73% at π = 0.4, 0.25 and 0.15 for the elasticity at the median point, with intervals two to six times as long; the true form itself covers 90 (3)% at nominal 95% and 85 (3)% at nominal 90% there, and has a constant at the bound in 10 of 96 fits (sections 3 and 6).
7. **The search formulas (flagged set) make it worse**: group A, 63 (4)% and 67 (3)%, with intervals half as long; a search formula is selected in 123 of 216 directions (section 4).
8. **The split costs more than it buys on listed laws.** The same-sample interval of the listed selection of the full sample covers 91 (2)% and 92 (2)% in group A with a median length of 0.052 and 0.058, against 86 (2)% and 0.075, 0.080 for the single split: on the full sample the listed selection is the true form in 197 of 216 intervals, on a half in 317 of 432 (section 7). With all candidates the same-sample interval covers 71 (4)% and 73 (4)%.
9. **A gate on Hansen's J of the estimation half helps and does not restore the level**: 84 (2)% where it does not reject against 49 (4)% where it does, all samples; 88 (2)% against 69 (7)% in group A (section 8). Constants at the bound occurred in 26 intervals of the selected forms (22 in group B, 4 under weaker instruments); nothing can be said from them.
10. **The two variances and the two instrument sets give the same coverage of the law** to within the Monte Carlo error; the small instrument set is not needed for the level (the many-instrument bias is small here: the mean of (estimate − law)/se of the true form is +0.1 to +0.2 with P's basis and 0.0 with the small one at one and two regressors).
11. **Length**: for the elasticity at the median point the split-sample interval is shorter than a pairs-bootstrap interval of the control-function spline on the full sample at two and three regressors (0.075 and 0.058 against 0.214 and 0.209), not at one (0.120 against 0.133); for the average elasticity it is not shorter (0.104, 0.096, 0.123 against 0.087, 0.100, 0.106); nine samples (section 10).

Not run (cut for time): seed indices other than 0, 3, 6, 9 in group A, other than 0 in groups B and C, other than 0 and 6 in Phase 27; n = 250 and 500; the heteroskedastic cells; group C at n = 1,000 and 4,000; groups B and C under weaker instruments; the samples of Phases 30, 31 and 34.
"""


def report() -> None:
    allrows = read(SPLIT)
    rows = [r for r in allrows if "error" not in r]
    errors = [r for r in allrows if "error" in r]
    no_flags = apply_flags(rows)
    A = [r for r in rows if r["phase"] == 26 and r["group"] == "A"]
    Bg = [r for r in rows if r["phase"] == 26 and r["group"] == "B"]
    Cg = [r for r in rows if r["phase"] == 26 and r["group"] == "C"]
    Wk = [r for r in rows if r["phase"] == 27]
    kinds = (("med", "the elasticity at the median point"), ("avg", "the average elasticity over the interior points"))
    L = ["# EXPLORATORY — Phase 36, part B: split-sample confidence intervals for elasticities after the selection of a form", "",
         "**Exploratory, on used samples.** Every number below is computed on samples of Phases 26 and 27 that had already been analysed "
         "(regenerated from their seeds). Nothing here is evidence; it decides what a pre-registered test on new samples should test. "
         "The procedure, the variance formulas and the two candidate sets are defined in the docstring of `experiments/phase36_inference.py`.", "",
         f"Samples in `split.jsonl`: {len(rows)} ({len(errors)} with an error, left out): group A {len(A)}, group B {len(Bg)}, group C {len(Cg)}, "
         f"weaker instruments (Phase 27, group A) {len(Wk)}. Seed indices by group: A {sorted({r['index'] for r in A})}, B {sorted({r['index'] for r in Bg})}, "
         f"C {sorted({r['index'] for r in Cg})}, Phase 27 {sorted({r['index'] for r in Wk})}.", "",
         ("" if not no_flags else f"**{no_flags} samples have no record in `flags.jsonl` (run `--part flags`): for them the stricter flag of the run is used.** ")
         + "Reading the tables. An interval is one regressor's elasticity in one direction of the split (single split) or the average of the two "
         "directions (cross-fit); a sample with d regressors gives 2 d single-split intervals and d cross-fitted ones. Coverage is of the functional of "
         "the LAW f0, in percent, with its Monte Carlo standard error in parentheses (samples as clusters). \"Robust\": the variance robust to "
         "misspecification of the form and heteroskedasticity; \"standard\": the heteroskedasticity-robust sandwich that assumes the form. Length: "
         "of the nominal 95% robust interval, in units of the elasticity. \"True form selected\": directions (times regressors) in which the form "
         "selected on the selection half reproduces the law (`exact_form`). Instrument set of the estimation: \"P\" is P's basis for the size of the "
         "estimation half, \"poly\" the small polynomial set.", ""]

    L += SUMMARY.split("\n") if len(rows) == SUMMARY_SAMPLES else [f"(The reading of the tables in the script was written for {SUMMARY_SAMPLES} samples and "
                                                                      f"is not printed for {len(rows)}.)", ""]
    # 1. headline: group A, listed candidates
    L += ["## 1. Listed laws (group A), listed candidates, clean split", ""]
    for b in BASES:
        for k, kname in kinds:
            L += [f"**{kname}; estimation with the instrument set \"{b}\"**", ""] + headline(A, "L", b, k) + [""]

    # 2. true form selected or not
    L += ["## 2. By whether the selected form is the true form (single split, listed candidates, robust variance; standard in brackets)", "",
          "| samples | functional | instruments | form | intervals | 95% | [standard] | 90% | median length | mean / sd of (estimate − law)/se |", "|" + "---|" * 10]
    for gname, rs in (("group A", A), ("group B", Bg), ("Phase 27, group A", Wk)):
        for k, _ in kinds:
            for b in BASES:
                its, its_s = gather(rs, "L", b, "rob", k), gather(rs, "L", b, "std", k)
                for lab, f in (("true", lambda it: it["exact"]), ("true, smooth", lambda it: it["exact"] and not it["kink"]),
                               ("true, with max or min", lambda it: it["exact"] and it["kink"]), ("not true", lambda it: not it["exact"]),
                               ("not true, smooth", lambda it: not it["exact"] and not it["kink"])):
                    a, a_s = [it for it in its if f(it)], [it for it in its_s if f(it)]
                    if a:
                        L.append(f"| {gname} | {k} | {b} | {lab} | {nint(a)} | {pc(a)} | [{pc(a_s)}] | {pc(a, Z90)} | {length(a)} | {zstats(a)} |")
    L.append("")

    # 3. the oracle: the true form without selection
    L += ["## 3. The true form estimated on a half, no selection (laws of groups A and B): what the variance and the instrument set give by themselves", "",
          "| group | d | n | functional | instruments | intervals | 95%: robust | 95%: standard | 90%: robust | median length | mean / sd of (estimate − law)/se | constants at the bound |",
          "|" + "---|" * 12]
    for gname, rs0 in (("A", A), ("B", Bg), ("A, Phase 27", Wk)):
        for d in (1, 2, 3):
            for n in MAIN_NS + ("all",):
                rs = [r for r in rs0 if r["d"] == d and (n == "all" or r["n"] == n)]
                if not rs or (n == "all" and len({r["n"] for r in rs}) == 1):
                    continue
                for k, _ in kinds:
                    for b in BASES:
                        its, its_s = gather(rs, "oracle", b, "rob", k), gather(rs, "oracle", b, "std", k)
                        L.append(f"| {gname} | {d} | {n if n == 'all' else format(n, ',')} | {k} | {b} | {nint(its)} | {pc(its)} | {pc(its_s)} | {pc(its, Z90)} | "
                                 f"{length(its)} | {zstats(its)} | {share(its, lambda it: it['at_bound'])} |")
    L.append("")

    # 4. the flagged set
    L += ["## 4. Listed laws (group A), ALL candidates — FLAGGED: the search formulas were found on the full sample", ""]
    for k, kname in kinds:
        L += [f"**{kname}; instrument set \"P\"**", ""] + headline(A, "A", "P", k) + [""]
    L += ["Where the selection on a half is a search formula (directions): "
          + "; ".join(f"d = {d}: {sum(1 for r in A if r['d'] == d for dr in r['dirs'] if dr.get('A') and not dr['A'].get('same_as_L') and 'c' in dr['A']['src'])} of "
                      f"{sum(1 for r in A if r['d'] == d for dr in r['dirs'])}" for d in (1, 2, 3)) + ".", ""]

    # 5. by law
    L += ["## 5. Group A by law (listed candidates, instrument set \"P\", robust variance)", "",
          "| d | law | n | samples | functional | true form selected | single split 95% | cross-fit 95% | oracle form 95% | median length |", "|" + "---|" * 10]
    for d in (1, 2, 3):
        for law in sorted({r["law"] for r in A if r["d"] == d}):
            for n in MAIN_NS + ("all",):
                rs = [r for r in A if r["d"] == d and r["law"] == law and (n == "all" or r["n"] == n)]
                if not rs:
                    continue
                for k, _ in kinds:
                    its = gather(rs, "L", "P", "rob", k)
                    L.append(f"| {d} | {law} | {n if n == 'all' else format(n, ',')} | {len(rs)} | {k} | {share(its, lambda it: it['exact'])} | {pc(its)} | "
                             f"{pc(gather(rs, 'L', 'P', 'rob', k, 'cross'))} | {pc(gather(rs, 'oracle', 'P', 'rob', k))} | {length(its)} |")
    L.append("")

    # 6. the other groups
    L += ["## 6. Laws of the class on no list (group B), weaker instruments (Phase 27, group A), laws outside the class (group C)", ""]
    for b in BASES:
        for k, kname in kinds:
            L += [f"**{kname}; listed candidates; instrument set \"{b}\"**", ""]
            blocks = []
            for d in (1, 2, 3):
                for n in MAIN_NS:
                    rs = [r for r in Bg if r["d"] == d and r["n"] == n]
                    if rs:
                        blocks.append((f"B, d = {d}, n = {n:,}", rs))
                rs = [r for r in Bg if r["d"] == d]
                if rs:
                    blocks.append((f"B, d = {d}, all n", rs))
            if Bg:
                blocks.append(("B, all", Bg))
            for pi in (0.6, 0.4, 0.25, 0.15):
                rs = [r for r in Wk if r.get("pi") == pi]
                if rs:
                    blocks.append((f"A, d = 2, n = 1,000, π = {pi:g}", rs))
            for d in (1, 2, 3):
                rs = [r for r in Cg if r["d"] == d]
                if rs:
                    blocks.append((f"C, d = {d}, n = 2,000", rs))
            if Cg:
                blocks.append(("C, all", Cg))
            L += headline(blocks, "L", b, k, first="samples of") + [""]
    L += ["**All candidates (FLAGGED), instrument set \"P\", the elasticity at the median point**", ""]
    blocks = [(nm, rs) for nm, rs in (("B, all", Bg), ("Phase 27, π = 0.6 and 0.4", [r for r in Wk if r.get("pi") in (0.6, 0.4)]),
                                      ("Phase 27, π = 0.25 and 0.15", [r for r in Wk if r.get("pi") in (0.25, 0.15)]), ("C, all", Cg)) if rs]
    L += headline(blocks, "A", "P", "med", first="samples of") + [""]

    # 7. the same-sample interval
    L += ["## 7. No split: the form selected on the full sample by the record, estimated on the same full sample (instrument set \"P\", robust variance)", "",
          "LT: the selection among the listed candidates of the record; P: among all its candidates; oracle: the true form. The last columns repeat "
          "the split-sample lengths of the listed candidates for the same samples.", "",
          "| samples of | functional | selection | intervals | true form | 95% | 90% | median length | single-split median length | cross-fit median length |",
          "|" + "---|" * 10]
    for gname, rs in (("A, d = 1", [r for r in A if r["d"] == 1]), ("A, d = 2", [r for r in A if r["d"] == 2]), ("A, d = 3", [r for r in A if r["d"] == 3]),
                      ("A, all", A), ("B, all", Bg), ("Phase 27, all", Wk), ("C, all", Cg)):
        if not rs:
            continue
        for k, _ in kinds:
            for nm in ("LT", "P", "oracle"):
                its = gather(rs, nm, "P", "rob", k, "naive")
                if its:
                    L.append(f"| {gname} | {k} | {nm} | {nint(its)} | {share(its, lambda it: it['exact'])} | {pc(its)} | {pc(its, Z90)} | {length(its)} | "
                             f"{length(gather(rs, 'L', 'P', 'rob', k))} | {length(gather(rs, 'L', 'P', 'rob', k, 'cross'))} |")
    L.append("")

    # 8. gates: the J test on the estimation half, constants at the bound
    L += ["## 8. Two things a user can see: Hansen's J of the selected form on the estimation half, and constants at the bound", "",
          "Single split, listed candidates, instrument set \"P\", robust variance, both functionals pooled. J: two-step GMM on the estimation half, "
          "5% level.", "",
          "| samples of | condition | intervals | true form | 95% | 90% | median length |", "|" + "---|" * 7]
    for gname, rs in (("A", A), ("B", Bg), ("Phase 27, π = 0.6 and 0.4", [r for r in Wk if r.get("pi") in (0.6, 0.4)]),
                      ("Phase 27, π = 0.25 and 0.15", [r for r in Wk if r.get("pi") in (0.25, 0.15)]), ("C", Cg), ("all", rows)):
        if not rs:
            continue
        its = gather(rs, "L", "P", "rob", "med") + gather(rs, "L", "P", "rob", "avg")
        for lab, f in (("all", lambda it: True), ("J does not reject", lambda it: it["jp"] is not None and it["jp"] >= 0.05),
                       ("J rejects", lambda it: it["jp"] is not None and it["jp"] < 0.05),
                       ("no constant at the bound", lambda it: not it["at_bound"]), ("a constant at the bound", lambda it: it["at_bound"]),
                       ("J does not reject and no constant at the bound", lambda it: it["jp"] is not None and it["jp"] >= 0.05 and not it["at_bound"])):
            a = [it for it in its if f(it)]
            if a:
                L.append(f"| {gname} | {lab} | {nint(a)} | {share(a, lambda it: it['exact'])} | {pc(a)} | {pc(a, Z90)} | {length(a)} |")
    L.append("")
    orc = [(dr["oracle"]["P"].get("J2_p")) for r in rows for dr in r["dirs"] if dr.get("oracle")]
    orc = [p for p in orc if p is not None]
    if orc:
        L += [f"The J test of the true form on the estimation half rejects at 5% in {sum(p < 0.05 for p in orc)} of {len(orc)} directions "
              f"({100 * np.mean(np.array(orc) < 0.05):.1f}%).", ""]

    # 9. pseudo-true values
    ps = {(key(r), r["sel"], r["set"], r["basis"]): r for r in read(PSEUDO) if "error" not in r}
    L += ["## 9. Coverage of the pseudo-true value where the selected form is not the true form", ""]
    if ps:
        L += ["The pseudo-true constants of the selected form minimise the population criterion of the instrument set (approximated on a noise-free "
              f"sample of {PSEUDO_N:,} draws; `--part pseudo`). Single split.", "",
              "| samples of | candidates | instruments | functional | intervals | pseudo-true value: 95% robust | 95% standard | the law: 95% robust | "
              "median abs(pseudo-true − law) | median length |", "|" + "---|" * 10]
        for gname, rs in (("A", A), ("B", Bg), ("Phase 27", Wk), ("C", Cg), ("all", rows)):
            for setname in ("L", "A"):
                for b in BASES:
                    for k, _ in kinds:
                        both = {}
                        for var in ("rob", "std"):
                            its = []
                            for r in rs:
                                d = r["d"]
                                idx = range(d) if k == "med" else range(d, 2 * d)
                                for dr in r["dirs"]:
                                    c = dr.get(setname)
                                    pr = ps.get((key(r), dr["sel"], setname, b))
                                    if not c or c.get("same_as_L") or c["exact"] or pr is None or pr.get("low"):
                                        continue
                                    q = c[b]
                                    if not (q.get("ok") and not q.get("low")):
                                        continue
                                    for i in idx:
                                        its.append(dict(key=key(r), defined=True, est=q["est"][i], se=q["se_" + var][i], truth=r["truth"][i], pseudo=pr["pseudo"][i]))
                            both[var] = its
                        its = both["rob"]
                        if its:
                            gap = np.median([abs(it["pseudo"] - it["truth"]) for it in its])
                            L.append(f"| {gname} | {setname} | {b} | {k} | {len(its)} | {pc(its, Z95, 'pseudo')} | {pc(both['std'], Z95, 'pseudo')} | {pc(its)} | "
                                     f"{gap:.3f} | {length(its)} |")
        L.append("")
    else:
        L += ["Not computed (`--part pseudo` has not been run).", ""]

    # 10. the bootstrap benchmark
    bt = [r for r in read(BOOT) if "error" not in r]
    L += ["## 10. A nonparametric benchmark: pairs bootstrap of the control-function spline on the full sample", ""]
    if bt:
        byk = {key(r): r for r in rows}
        L += [f"Group A, n = 2,000, seed index 0, {len(bt)} samples; the spline is re-tuned on every resample ({bt[0]['reps']} resamples). Lengths of nominal 95% "
              "intervals for the elasticity at the median point and the average elasticity, medians over the regressors and samples of the row. "
              "The bootstrap intervals are not known to be valid; the column is a yardstick of length only.", "",
              "| d | samples | functional | spline: percentile length | spline: 2 × 1.96 × bootstrap sd | spline percentile covers the law | split, listed, single | "
              "split, listed, cross-fit | no split, true form |", "|" + "---|" * 9]
        for d in (1, 2, 3):
            bs = [b_ for b_ in bt if b_["d"] == d and key(b_) in byk]
            if not bs:
                continue
            rs = [byk[key(b_)] for b_ in bs]
            for k, _ in kinds:
                idx = range(d) if k == "med" else range(d, 2 * d)
                pl = [b_["q975"][i] - b_["q025"][i] for b_ in bs for i in idx]
                sl = [2 * Z95 * b_["sd"][i] for b_ in bs for i in idx]
                cv = [b_["q025"][i] <= b_["truth"][i] <= b_["q975"][i] for b_ in bs for i in idx]
                L.append(f"| {d} | {len(bs)} | {k} | {np.median(pl):.3f} | {np.median(sl):.3f} | {sum(cv)}/{len(cv)} | {length(gather(rs, 'L', 'P', 'rob', k))} | "
                         f"{length(gather(rs, 'L', 'P', 'rob', k, 'cross'))} | {length(gather(rs, 'oracle', 'P', 'rob', k, 'naive'))} |")
        L.append("")
    else:
        L += ["Not computed (`--part boot` has not been run).", ""]

    # 11. the verification of the variance
    vr = read(VERIFY)
    L += ["## 11. The variance formulas against the spread of the estimator over new draws", ""]
    if vr:
        L += [f"For a fixed form, new samples of n = {VERIFY_N:,} (tag `phase36-verify`; not samples of any evaluation), the functionals at fixed points. "
              "sd: the standard deviation of the estimate over the samples; the ratios are the mean standard error over that sd. \"Centre\": the Monte "
              "Carlo mean of the estimates, a stand-in for the pseudo-true value.", "",
              "| form | instruments (K, p) | samples | functional | law | mean estimate | sd | robust se / sd | standard se / sd | covers the law: robust | "
              "standard | covers the centre: robust | standard | J rejects at 5% |", "|" + "---|" * 14]
        names = []
        for r in vr:
            if r["name"] not in names:
                names.append(r["name"])
        for nm in names:
            rs = [r for r in vr if r["name"] == nm]
            for b in BASES:
                ok = [r for r in rs if r[b]["ok"]]
                if len(ok) < 3:
                    continue
                est, sr, ss = (np.array([r[b][q] for r in ok]) for q in ("est", "se_rob", "se_std"))
                tr = np.array(ok[0]["truth"])
                d = est.shape[1] // 2
                jp = [r[b]["J2_p"] for r in ok if r[b].get("J2_p") is not None]
                for i, k in ((0, "med"), (d, "avg")):
                    sd, mean = est[:, i].std(ddof=1), est[:, i].mean()
                    cov_ = lambda c, s: f"{100 * np.mean(np.abs(est[:, i] - c) <= Z95 * s[:, i]):.1f}"  # noqa: E731
                    L.append(f"| {nm} | {b} ({ok[0][b]['K']}, {ok[0][b]['p']}) | {len(ok)} | {k} | {tr[i]:.3f} | {mean:.4f} | {sd:.4f} | {sr[:, i].mean() / sd:.2f} | "
                             f"{ss[:, i].mean() / sd:.2f} | {cov_(tr[i], sr)} | {cov_(tr[i], ss)} | {cov_(mean, sr)} | {cov_(mean, ss)} | "
                             f"{(format(100 * np.mean(np.array(jp) < 0.05), '.1f') + '%') if jp else '–'} |")
        L.append("")
    else:
        L += ["Not computed (`--part verify` has not been run).", ""]

    # 12. what was selected, failures, time
    L += ["## 12. Selections, failures and time", ""]
    und = {}
    for r in rows:
        for dr in r["dirs"]:
            for setname in ("L", "A", "oracle"):
                c = _q(dr, setname)
                if not c:
                    und[(setname, "no selection")] = und.get((setname, "no selection"), 0) + 1
                    continue
                for b in BASES:
                    q = c[b]
                    if not q.get("ok"):
                        und[(setname, b, q.get("why", "standard error not finite"))] = und.get((setname, b, q.get("why", "standard error not finite")), 0) + 1
                    elif q.get("low"):
                        und[(setname, b, "a law in levels not positive at a point")] = und.get((setname, b, "a law in levels not positive at a point"), 0) + 1
    L += ["Undefined intervals (directions): " + ("; ".join(f"{' / '.join(k)}: {v}" for k, v in sorted(und.items())) if und else "none") + ".", ""]
    secs = np.array([r["secs"] for r in rows]) if rows else np.zeros(1)
    L += [f"Worker-seconds per sample: median {np.median(secs):.0f}, total {secs.sum() / 3600:.2f} worker-hours over {len(rows)} samples; by d: "
          + ", ".join(f"d = {d}: median {np.median([r['secs'] for r in rows if r['d'] == d]):.0f} s" for d in (1, 2, 3) if any(r["d"] == d for r in rows)) + ".", ""]
    RESULTS.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {RESULTS} ({len(rows)} samples)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=("run", "verify", "pseudo", "boot", "flags", "report", "count"))
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--blocks", type=int, default=5)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--reps", type=int, default=None)
    a = ap.parse_args()
    if a.part == "run":
        part_run(a.workers, a.blocks, a.limit)
    elif a.part == "count":
        us = units()
        for b in sorted({u["block"] for u in us}):
            ub = [u for u in us if u["block"] == b]
            print(f"block {b}: {len(ub)} samples; tiers {sorted({u['tier'] for u in ub})}; seed indices {sorted({u['index'] for u in ub})}; "
                  f"by d: { {d: sum(u['d'] == d for u in ub) for d in (1, 2, 3)} }")
    elif a.part == "verify":
        part_verify(a.reps or VERIFY_R)
    elif a.part == "pseudo":
        part_pseudo(a.limit)
    elif a.part == "boot":
        part_boot(a.reps or BOOT_REPS, a.limit)
    elif a.part == "flags":
        part_flags()
    else:
        report()
