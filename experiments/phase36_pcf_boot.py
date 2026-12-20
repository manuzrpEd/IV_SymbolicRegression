"""Phase 36 (pcf), EXPLORATORY: bootstrap intervals for the elasticities of the formula that the parametric
control-function arm selects. On USED samples (Phases 26 and 27); nothing here is evidence.

    python experiments/phase36_pcf_boot.py --part run --workers 2 --indices 12   # -> phase36/inference/boot_pcf.jsonl (resumable)
    python experiments/phase36_pcf_boot.py --part report                         # -> phase36/inference/boot_pcf.md
    python experiments/phase36_pcf_boot.py --part count --indices 12             # the plan, nothing computed
    --limit N [--out trial.jsonl]: N samples spread evenly over the samples still to do (timing, trials)

Reads `phase36/pcf/pcf.jsonl` and the candidate records in phase29/; changes neither. The samples are regenerated from
their seeds. Everything uses the full sample: no split.

Per sample. The selected form is the one of `sel.bic` of pcf.jsonl (smallest BIC = n ln(RSS/n) + p ln n over all the
candidates), at its stored constants. The functionals and the points are those of `phase36_inference.py` (`make_points`,
`functionals`): the elasticity in each regressor at the median point ("med") and its average over the interior points
("avg"), at the points of the ORIGINAL sample; the target is the same functional of the LAW.

  resample   pairs bootstrap: n rows of (y, X, Z) drawn with replacement; `multi_criterion(Z*)`, `pcf.control(X*, crit*)`
             (first-stage residuals, spline knots, centring), as the estimator does on a sample. B = 199 (REPS). The
             generator of a sample is seeded with `derived_seed("phase36/pcf-boot", labels)`.
  BF         the form fixed: its constants refitted in the resample from the full-sample estimate (one start, at most 100
             function evaluations, `pcf.fit_pcf`). Percentile interval: the order statistics (B + 1) a/2 and
             (B + 1)(1 - a/2) (5 and 195 for 95%, 10 and 190 for 90%); normal interval: estimate +- z sd of the draws.
  BS         selection repeated: the TOP = 5 distinct forms with the lowest full-sample BIC are refitted in the resample in
             the same way and the form with the lowest BIC in the resample gives the draw. Two candidates are the same form
             when their RSS agree to 1e-6 (relative) and their fitted values to 1e-4 sd of y (RMS); the one with the lower
             BIC stays.
             The searches and the library are not run again: the candidate set is held fixed.
  SW         the sandwich that ignores the estimation of the first stage: with F the derivatives of f in theta, projected off
             the control columns, and e the residual, V = n/(n - p - k) (F'F)^-1 [sum F_i F_i' e_i^2] (F'F)^-1, constants at
             the bound held fixed; delta method (numerical gradient of the functionals).
  CF         the control-function spline from the same resamples, with its tuning (J, q) FIXED at the full-sample choice of
             P's cross-validation; the basis (knots, scaling) is refitted in each resample. Percentile and normal.

Undefined: a law in levels has no elasticity where the function is not positive; a fit that is non-finite or not positive
at the median point or at an interior point has no functional (`phase36_inference.nonpositive`). Such a draw is recorded
as null. An interval is UNDEFINED when the full-sample functional is, when the law's elasticity at the median point is not
defined (`med_defined`), or when fewer than MIN_OK = 95% of the draws are defined; the report counts them.

Checks in every sample (recorded): the sd of the spline refitted here against the record; the RSS and the error of the
selected form at its stored constants against the record; the resample routine run on the identity resample against the
full-sample estimate.

Order: the seed index is the outer loop, so an interrupted run is balanced over the cells.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402  (imports phase26 first: thread variables before NumPy)

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402

import numpy as np  # noqa: E402

import phase36_inference as I  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import derived_seed  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402

OUT = M.HERE / "phase36" / "inference"
RECORDS = OUT / "boot_pcf.jsonl"
LF_DONE = [M.OUT / "logs" / f for f in ("lf_chain_done.txt", "lf_chain_failed.txt")]
IDS = ("phase", "d", "law", "group", "n", "cell", "index", "pi")
REPS = 199
TOP = 5
BOUND = 10.0
INDEX_ORDER = I.SEED_ORDER


# ------------------------------------------------------------------ the samples


def wanted(r: dict) -> bool:
    if r["phase"] == 26 and r["cell"] == "hom":
        return r["n"] in (1000, 2000, 4000)
    if r["phase"] == 26 and r["cell"] == "het":
        return r["n"] == 1000 and r["group"] == "A"
    return r["phase"] == 27 and r["group"] in ("A", "B")


def units(indices: int, skip=()) -> list[dict]:
    """The samples of the first `indices` seed indices of INDEX_ORDER, without those whose key is in `skip`."""
    keep = set(INDEX_ORDER[:indices])
    recs = {}
    with M.open_records(M.RECORDS) as f:
        for line in f:
            r = json.loads(line)
            if "error" not in r and wanted(r) and r["index"] in keep and M.key(r) not in skip:
                recs[M.key(r)] = r
    us = []
    with M.open_records(M.SOURCES[29]) as f:
        for line in f:
            r = json.loads(line)
            if "cands" not in r or M.key(r) not in recs:
                continue
            g = recs[M.key(r)]
            cs = g["cands"]
            j0 = g["sel"]["bic"]["j"]
            ok = [j for j, o in enumerate(cs["ok"]) if o]
            cand = []
            for j in ok:
                c = r["cands"][j]
                b = pcf.bic(cs["rss"][j], r["n"], c["p"])
                cand.append(dict(j=j, string=c["fitted"] if cs["src_form"][j] == "fitted" else c["expr"], p=c["p"], nodes=c["nodes"], theta=cs["theta"][j],
                                 rss=cs["rss"][j], bic=b, exact=bool(c.get("exact")), capped=bool(cs["capped"][j])))
            cand.sort(key=lambda c: (c["bic"], c["p"], c["nodes"], c["j"]))
            if cand[0]["j"] != j0:
                raise ValueError(f"{M.key(r)}: the smallest BIC is candidate {cand[0]['j']}, the record selects {j0}")
            us.append({k: r.get(k) for k in IDS} | dict(work_seed=r["work_seed"], sd_cf=g["sd_cf"], K=g["K"], cands=cand[:40],
                                                         sel={k: g["sel"]["bic"][k] for k in ("error", "J_pcf", "dist_cf", "expr")}))
    us.sort(key=lambda u: (INDEX_ORDER.index(u["index"]), u["phase"], u["cell"] != "hom", u["n"], u["d"], u["group"], -(u["pi"] or 0), u["law"]))
    missing = len(recs) - len(us)
    if missing:
        raise ValueError(f"{missing} samples of pcf.jsonl have no candidate record")
    return us


# ------------------------------------------------------------------ one sample


def sig(v, k: int = 7):
    return [float(f"{x:.{k}g}") for x in v]


def sandwich(form, th, X, y, ctrl) -> tuple[np.ndarray, np.ndarray] | None:
    """(V of the free constants, their indices) of the module docstring."""
    n = len(y)
    free = np.flatnonzero(np.abs(th) < BOUND - 1e-6)
    F = I.jac(lambda t: form(X, t), th)[:, free]
    if not np.all(np.isfinite(F)):
        return None
    e = ctrl.M(y - form(X, th))
    Ft = F - ctrl.Q @ (ctrl.Q.T @ F)
    Gi = np.linalg.pinv(Ft.T @ Ft, rcond=1e-12, hermitian=True)
    S = Ft * e[:, None]
    return n / (n - len(th) - ctrl.k) * Gi @ (S.T @ S) @ Gi, free


def task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in IDS}
    try:
        t0 = time.time()
        d, n = u["d"], u["n"]
        law, meta = M.P26.get_law(d, u["law"])
        kind = meta["kind"]
        law_fn = law.parametric
        tag, cell, par = M.draw_spec(u)
        s = simulate_multi(law, n, u["index"], cell, tag=tag, **par)
        fresh = simulate_multi(law, n, u["index"], cell, purpose="fresh", tag=tag, **par)
        X, y, Z = s.X, s.y, s.Z
        crit = multi_criterion(Z)
        cf = B.fit_control_function(X, y, crit, seed=u["work_seed"])
        J, q = int(cf.info["J"]), int(cf.info["q"])
        ctrl = pcf.control(X, crit)
        pts = I.make_points(law, kind, X)
        truth, _ = I.functionals(law, pts)

        def func(g):
            """The 2 d functionals, or None where they are not defined (module docstring)."""
            v, _ = I.functionals(g, pts)
            return None if not np.all(np.isfinite(v)) or I.nonpositive(g, pts) else v

        # the distinct forms with the lowest BIC
        top, n_dup, n_bad, sdy = [], 0, 0, float(y.std())
        for c in u["cands"]:
            if len(top) == TOP:
                break
            form = parametrize(c["string"], d)
            th = np.asarray(c["theta"], float)
            if form.n_constants != len(th):
                n_bad += 1
                continue
            v = form(X, th)
            if any(abs(c["rss"] - o["rss"]) <= 1e-6 * o["rss"] and np.sqrt(np.mean((v - o["v"]) ** 2)) <= 1e-4 * sdy for o in top):
                n_dup += 1
                continue
            top.append(c | dict(form=form, th=th, v=v, kink=bool("Max(" in str(form.form) or "Min(" in str(form.form))))
        sel = top[0]
        form, th = sel["form"], sel["th"]
        r0 = ctrl.M(y - sel["v"])
        err = M.P26.clean(multi_errors(lambda Xn: form(Xn, th), law_fn, X, fresh.X, kind))["error"]
        est = func(lambda Xn: form(Xn, th))
        cf_est = func(cf)
        out.update(kind=kind, K=u["K"], J_pcf=u["sel"]["J_pcf"], dist_cf=u["sel"]["dist_cf"], error_sel=u["sel"]["error"], n_in=pts["n_in"], med_defined=pts["med_defined"],
                   truth=sig(truth, 10), expr=u["sel"]["expr"], p=sel["p"], exact=sel["exact"], kink=sel["kink"], capped=sel["capped"],
                   at_bound=bool(np.any(np.abs(th) >= BOUND - 1e-6)), theta=[float(x) for x in th], cf_J=J, cf_q=q,
                   top=[dict(j=c["j"], p=c["p"], bic=c["bic"], exact=c["exact"], kink=c["kink"], form=str(c["form"].form)) for c in top], n_dup=n_dup, n_bad=n_bad,
                   est=None if est is None else sig(est, 10), cf_est=None if cf_est is None else sig(cf_est, 10))

        # the sandwich
        se, why = None, None
        if est is None:
            why = "functional not defined"
        elif len(th) == 0:
            se = np.zeros(2 * d)
        else:
            w = sandwich(form, th, X, y, ctrl)
            D = I.jac(lambda t: I.functionals(lambda Xn: form(Xn, t), pts)[0], th)
            if w is None or not np.all(np.isfinite(D)):
                why = "derivatives not finite"
            else:
                V, free = w
                se = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", D[:, free], V, D[:, free]), 0.0))
                if not np.all(np.isfinite(se)):
                    se, why = None, "standard error not finite"
        out.update(se_sw=None if se is None else sig(se), se_why=why)

        lnn = math.log(n)

        def resample(idx):
            """(thetas, BICs of the forms of `top`, the spline's coefficients and basis) in the rows idx."""
            Xb, yb, Zb = X[idx], y[idx], Z[idx]
            cb = multi_criterion(Zb)
            kb = pcf.control(Xb, cb)
            ths, bics = [], []
            for c in top:
                f = pcf.fit_pcf(c["form"], Xb, yb, kb, [c["th"]], max_nfev=M.MAX_NFEV)
                ths.append(f.theta)
                bics.append(n * math.log(f.rss / n) + c["p"] * lnn if f.ok else float("inf"))
            Tb = np.log(B.as_2d(Xb))
            basis = B._Basis.fit(Tb, J, q)
            Bt = basis(Tb)
            beta = np.linalg.lstsq(np.hstack([Bt, kb.C]), yb, rcond=None)[0][: Bt.shape[1]]
            return ths, bics, (lambda Xn: basis(np.log(B.as_2d(Xn))) @ beta)

        # checks
        ths, bics, g_cf = resample(np.arange(n))
        chk = dict(sd_dev=abs(float(np.asarray(cf(X), float).std()) / u["sd_cf"] - 1), rss_dev=abs(float(r0 @ r0) / sel["rss"] - 1),
                   err_dev=abs(err - u["sel"]["error"]) / max(1e-12, abs(u["sel"]["error"])), id_pick=int(np.argmin(bics)),
                   id_bic_dev=float(max(abs(b - c["bic"]) for b, c in zip(bics, top))), id_bic_dev0=float(abs(bics[0] - top[0]["bic"])))
        e1, c1 = func(lambda Xn: form(Xn, ths[0])), func(g_cf)
        chk["id_est_dev"] = float(np.max(np.abs(e1 - est))) if e1 is not None and est is not None else None
        chk["id_cf_dev"] = float(np.max(np.abs(c1 - cf_est))) if c1 is not None and cf_est is not None else None
        out["checks"] = chk
        t1 = time.time()

        rng = np.random.default_rng(derived_seed("phase36/pcf-boot", *I.labels(u)))
        bf, bs, cfd, picks, n_exc = [], {}, [], [], 0
        for b in range(REPS):
            idx = rng.integers(0, n, n)
            try:
                ths, bics, g_cf = resample(idx)
            except Exception:
                n_exc += 1
                bf.append(None), cfd.append(None), picks.append(-1)
                continue
            v = func(lambda Xn: form(Xn, ths[0])) if math.isfinite(bics[0]) else None
            bf.append(None if v is None else sig(v))
            k = min(range(len(top)), key=lambda i: (bics[i], i))
            if not math.isfinite(bics[k]):
                k = -1
            picks.append(k)
            if k > 0:
                w = func(lambda Xn: top[k]["form"](Xn, ths[k]))
                bs[b] = None if w is None else sig(w)
            c = func(g_cf)
            cfd.append(None if c is None else sig(c))
        out.update(reps=REPS, n_exc=n_exc, picks=picks, bf=bf, bs=bs, cf_draws=cfd, secs=dict(total=time.time() - t0, setup=t1 - t0))
    except Exception:
        out["error"] = traceback.format_exc()
    return out


# ------------------------------------------------------------------ the job


def part_run(workers: int, indices: int, limit: int | None, out_name: str | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / out_name if out_name else RECORDS
    done = set(M.read_done(path))
    todo = units(indices, done)
    if limit:
        step = max(1, len(todo) // limit)
        todo = todo[step // 2::step][:limit]
    total = len(todo)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  boot run: {len(done)} done, {total} to do ({indices} seed indices), {workers} workers -> {path}", flush=True)
    t0, n_done, n_err, pending = time.time(), 0, 0, {}

    def record(u, r):
        nonlocal n_done, n_err
        M.append(path, r)
        n_done += 1
        n_err += "error" in r
        if "error" in r:
            print(f"[{n_done}/{total}] {M.key(u)} ERROR {r['error'].strip().splitlines()[-1]}", flush=True)
        elif n_done % 10 == 0 or n_done == total or limit:
            c = r["checks"]
            print(f"[{n_done}/{total}] {M.key(u)} {r['secs']['total']:.1f}s (setup {r['secs']['setup']:.1f}) sd {c['sd_dev']:.0e} rss {c['rss_dev']:.0e} err {c['err_dev']:.0e} "
                  f"id: pick {c['id_pick']} est {c['id_est_dev']} cf {c['id_cf_dev']}  differ {sum(k != 0 for k in r['picks'])}/{REPS}  {time.time() - t0:.0f}s elapsed", flush=True)

    if workers <= 1:
        for u in todo:
            record(u, task(u))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            while todo or pending:
                # one sample at a time while the lack-of-fit run, which uses two workers, is on
                slots = 2 * workers if any(p.exists() for p in LF_DONE) else 1
                while todo and len(pending) < slots:
                    u = todo.pop(0)
                    pending[pool.submit(task, u)] = u
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for fut in finished:
                    u = pending.pop(fut)
                    try:
                        r = fut.result()
                    except Exception:  # a worker died: the sample is left for the next pass
                        r = {k: u.get(k) for k in IDS} | {"error": traceback.format_exc()}
                    record(u, r)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  boot run done: {n_done} written, {n_err} errors, {time.time() - t0:.0f}s", flush=True)
    return 1 if n_err else 0


# ------------------------------------------------------------------ the report

REPORT = OUT / "boot_pcf.md"
MIN_OK = 0.95
TOL = 1e-6  # an interval of length zero (a form with max or min, a form without constants) covers a value within TOL
METHODS = ("BFp", "BFn", "BS", "SW", "CFp", "CFn")
KINDS = (("med", "the elasticity at the median point"), ("avg", "the average elasticity over the interior points"))
Z = {95: I.Z95, 90: I.Z90}


def percentile(v: np.ndarray, level: int) -> tuple[float, float]:
    a = (1 - level / 100) / 2
    return tuple(np.quantile(v, (a, 1 - a), method="weibull"))


def items(r: dict) -> list[dict]:
    """One entry per method, functional and regressor of a sample: the two intervals, or the reason why there is none."""
    d = r["d"]
    bf = r["bf"]
    bs = [bf[b] if k == 0 else r["bs"].get(str(b)) if k > 0 else None for b, k in enumerate(r["picks"])]
    est = {"BF": r["est"], "BS": r["est"], "SW": r["est"], "CF": r["cf_est"]}
    draws = {}
    for m, v in (("BF", bf), ("BS", bs), ("CF", r["cf_draws"])):
        ok = [x for x in v if x is not None]
        draws[m] = (np.array(ok) if ok else np.empty((0, 2 * d)), len(v))
    base = dict(key=M.key(r), r=r)
    out = []
    for m in METHODS:
        src = m[:2]
        for kind, _ in KINDS:
            for i in range(d):
                c = i if kind == "med" else d + i
                it = dict(base, m=m, kind=kind, i=i, truth=r["truth"][c], why=None)
                if kind == "med" and not r["med_defined"]:
                    it["why"] = "the law has no elasticity at the median point"
                elif est[src] is None:
                    it["why"] = "estimate not positive or not finite at a point"
                elif m == "SW":
                    if r["se_sw"] is None:
                        it["why"] = "sandwich: " + str(r["se_why"])
                    else:
                        for lv in (95, 90):
                            h = Z[lv] * r["se_sw"][c]
                            it[lv] = (est[src][c] - h, est[src][c] + h)
                else:
                    D, tot = draws[src]
                    it["n_lost"] = tot - len(D)
                    if len(D) < MIN_OK * tot:
                        it["why"] = "more than 5% of the draws undefined"
                    else:
                        for lv in (95, 90):
                            if m.endswith("n"):
                                h = Z[lv] * float(D[:, c].std(ddof=1))
                                it[lv] = (est[src][c] - h, est[src][c] + h)
                            else:
                                it[lv] = percentile(D[:, c], lv)
                out.append(it)
    return out


def cover(its: list[dict], level: int) -> tuple[float, float, int]:
    by = {}
    for it in its:
        if it["why"] is None:
            c = by.setdefault(it["key"], [0, 0])
            c[0] += it[level][0] - TOL <= it["truth"] <= it[level][1] + TOL
            c[1] += 1
    N, S = sum(c[1] for c in by.values()), len(by)
    if not N:
        return float("nan"), float("nan"), 0
    p = sum(c[0] for c in by.values()) / N
    return p, (math.sqrt(S / (S - 1) * sum((c[0] - p * c[1]) ** 2 for c in by.values())) / N if S > 1 else float("nan")), N


def pc(its, level) -> str:
    p, se, N = cover(its, level)
    return "–" if not N else f"{100 * p:.0f} ({100 * se:.1f})" if se == se else f"{100 * p:.0f}"


def med_len(its, level=95) -> str:
    v = [it[level][1] - it[level][0] for it in its if it["why"] is None]
    return f"{np.median(v):.3f}" if v else "–"


SHOW = ("BFp", "BFn", "BS", "SW", "CFp")


def table(rows: list[tuple[str, list[dict]]], cache: dict, kind: str, first: str, keep=lambda r: True) -> list[str]:
    L = [f"| {first} | samples | intervals | undefined (BF, BS, SW, CF) | 95%: BF perc. | BF normal | BS | SW | spline | 90%: BF perc. | BF normal | BS | SW | spline | "
         "length 95%: BF perc. | BS | SW | spline |", "|" + "---|" * (first.count("|") + 18)]
    for label, rs in rows:
        rs = [r for r in rs if keep(r)]
        if not rs:
            continue
        its = {m: [it for r in rs for it in cache[M.key(r)] if it["m"] == m and it["kind"] == kind] for m in SHOW}
        und = [sum(it["why"] is not None for it in its[m]) for m in ("BFp", "BS", "SW", "CFp")]
        L.append(f"| {label} | {len(rs)} | {len(its['BFp'])} | {'0' if not any(und) else ', '.join(map(str, und))} | "
                 + " | ".join(pc(its[m], 95) for m in SHOW) + " | " + " | ".join(pc(its[m], 90) for m in SHOW) + " | "
                 + " | ".join(med_len(its[m]) for m in ("BFp", "BS", "SW", "CFp")) + " |")
    return L + [""]


def vp(r) -> bool:
    from scipy.stats import chi2

    return bool(chi2.sf(r["J_pcf"], r["K"]) >= 0.05 and r["dist_cf"] <= 0.1)


def same(r) -> float:
    return sum(k == 0 for k in r["picks"]) / len(r["picks"])


def report() -> None:
    import time as _t

    recs = list(M.read_done(RECORDS).values())
    lf = {k: v for k, v in M.read_done(M.OUT / "lf.jsonl").items()} if (M.OUT / "lf.jsonl").exists() else {}
    for r in recs:
        r["vp"], r["same"] = vp(r), same(r)
        f = (lf.get(M.key(r)) or {}).get("forms", {}).get("pcf") or {}
        r["lf_p"], r["lfr_p"], r["lf_df"] = f.get("LF_p"), f.get("LFr_p"), f.get("df")
    cache = {M.key(r): items(r) for r in recs}
    main = [r for r in recs if r["phase"] == 26 and r["cell"] == "hom"]
    weak = [r for r in recs if r["phase"] == 27]
    het = [r for r in recs if r["cell"] == "het"]
    G = {g: [r for r in main if r["group"] == g] for g in "ABC"}
    smooth, kink = (lambda r: not r["kink"]), (lambda r: r["kink"])
    L = ["# EXPLORATORY — Phase 36 (pcf): bootstrap intervals for the elasticities of the formula selected by the parametric control function", ""]
    L += ["**Exploratory, on used samples** (Phases 26 and 27, regenerated from their seeds). Nothing here is evidence; it decides what a pre-registered test on new "
          "samples should test. Definitions: the docstring of `experiments/phase36_pcf_boot.py`. Written " + _t.strftime("%Y-%m-%d %H:%M") + ".", ""]
    L += [f"Samples: {len(recs)}. Seed indices: {sorted({r['index'] for r in recs})}. Main cells (Phase 26, homoskedastic, n = 1,000, 2,000, 4,000): group A {len(G['A'])}, "
          f"B {len(G['B'])}, C {len(G['C'])}; weaker instruments (Phase 27, d = 2, n = 1,000) {len(weak)}; heteroskedastic (Phase 26, n = 1,000, group A) {len(het)}.", ""]
    L += ["Reading the tables. An interval is for one regressor's elasticity; a sample with d regressors gives d of each kind. Coverage is of the LAW's elasticity, in percent, "
          "Monte Carlo standard error in parentheses (samples as clusters). **BF**: form fixed, constants refitted in 199 resamples (percentile; normal = estimate ± z × "
          "bootstrap sd). **BS**: the selection among the 5 forms with the lowest BIC repeated in each resample, percentile. **SW**: the sandwich that ignores the first "
          "stage, delta method. **spline**: percentile interval of the control-function spline from the same resamples, its tuning (J, q) fixed at the full-sample choice. Lengths: medians over "
          "the defined intervals, nominal 95%, in units of the elasticity. \"Undefined\": counts of intervals that do not exist (section 8), left out of coverage and length.", ""]
    L += ["Monte Carlo error of B = 199: the end points are the 5th and 195th (10th and 190th) ordered draws, so the mass of the bootstrap distribution between them is "
          "Beta(190, 10) (Beta(180, 20)): mean 95% (90%), standard deviation 1.5 (2.1) points; an end point of the 95% interval has a simulation error of about 0.19 bootstrap standard "
          "deviations (normal approximation). The simulation error does not bias the average coverage.", ""]
    if SUMMARY and len(recs) == SUMMARY_SAMPLES:
        L += SUMMARY.strip().split("\n") + [""]

    def by_cells(rs, pre=""):
        out = []
        for d in (1, 2, 3):
            for n in (1000, 2000, 4000):
                out.append((f"{pre}d = {d}, n = {n:,}", [r for r in rs if r["d"] == d and r["n"] == n]))
        return out

    def blocks():
        rows = [("all samples", recs), ("main cells", main)]
        for g in "ABC":
            rows.append((f"**{g}**, main cells", G[g]))
            rows += [(f"{g}, d = {d}", [r for r in G[g] if r["d"] == d]) for d in (1, 2, 3)]
            rows += [(f"{g}, n = {n:,}", [r for r in G[g] if r["n"] == n]) for n in (1000, 2000, 4000)]
        for g in "AB":
            rows.append((f"**{g}, weaker instruments**", [r for r in weak if r["group"] == g]))
            rows += [(f"{g}, π = {pi:g}", [r for r in weak if r["group"] == g and r["pi"] == pi]) for pi in (0.6, 0.4, 0.25, 0.15)]
        rows.append(("**A, heteroskedastic**", het))
        rows += [(f"A, heteroskedastic, d = {d}", [r for r in het if r["d"] == d]) for d in (1, 2, 3)]
        return rows

    for sec, title, cond in ((1, "All samples", lambda r: True), (2, "Samples with the verdict Vp positive", lambda r: r["vp"])):
        L += [f"## {sec}. {title}", ""]
        if sec == 2:
            L += [f"Vp: chi2.sf(J_pcf, K) ≥ 0.05 and dist_cf ≤ 0.1. Positive in {sum(r['vp'] for r in recs)} of {len(recs)} samples (group A main {sum(r['vp'] for r in G['A'])}/{len(G['A'])}, "
                  f"B {sum(r['vp'] for r in G['B'])}/{len(G['B'])}, C {sum(r['vp'] for r in G['C'])}/{len(G['C'])}, weaker instruments {sum(r['vp'] for r in weak)}/{len(weak)}, heteroskedastic {sum(r['vp'] for r in het)}/{len(het)}).", ""]
        for kind, kname in KINDS:
            L += [f"**{kname}; selected forms without max or min**", ""] + table(blocks(), cache, kind, "samples of", lambda r: cond(r) and smooth(r))
            L += [f"**{kname}; selected forms with max or min**", ""] + table(blocks()[:1] + [(nm, rs) for nm, rs in blocks()[1:] if nm.startswith("**") or nm == "main cells"], cache, kind,
                                                                             "samples of", lambda r: cond(r) and kink(r))
        if sec == 1:
            for kind, kname in KINDS:
                L += [f"**{kname}; by d and n, every form**", ""] + table([x for g in "ABC" for x in by_cells(G[g], f"{g}, ")], cache, kind, "samples of")
        else:
            for kind, kname in KINDS:
                L += [f"**{kname}; Vp NOT positive, every form**", ""] + table([(nm, rs) for nm, rs in blocks() if nm.startswith("**") or nm in ("all samples", "main cells")], cache, kind,
                                                                             "samples of", lambda r: not r["vp"])

    L += ["## 3. By whether the selected form is the true form (laws of the class, groups A and B)", ""]
    inc = [r for r in recs if r["group"] in "AB"]
    sets = [("all", inc), ("A, main cells", G["A"]), ("B, main cells", G["B"])] + [(f"A and B, main, d = {d}", [r for r in G["A"] + G["B"] if r["d"] == d]) for d in (1, 2, 3)] \
        + [(f"A and B, main, n = {n:,}", [r for r in G["A"] + G["B"] if r["n"] == n]) for n in (1000, 2000, 4000)] + [("weaker instruments", weak), ("heteroskedastic (A)", het)]
    rows = []
    for nm, rs in sets:
        for lab, f in (("true, smooth", lambda r: r["exact"] and not r["kink"]), ("true, max or min", lambda r: r["exact"] and r["kink"]),
                       ("not true, smooth", lambda r: not r["exact"] and not r["kink"]), ("not true, max or min", lambda r: not r["exact"] and r["kink"])):
            rows.append((f"{nm} | {lab}", [r for r in rs if f(r)]))
            if nm == "all":
                rows.append((f"{nm} | {lab}, Vp positive", [r for r in rs if f(r) and r["vp"]]))
    for kind, kname in KINDS:
        L += [f"**{kname}**", ""] + table(rows, cache, kind, "samples of | selected form")

    L += ["## 4. By law", ""]
    for kind, kname in KINDS:
        rows = []
        for g in "ABC":
            for d in (1, 2, 3):
                for law in sorted({r["law"] for r in G[g] if r["d"] == d}):
                    rs = [r for r in G[g] if r["d"] == d and r["law"] == law]
                    ex = f"{sum(r['exact'] for r in rs)}" if g != "C" else "–"
                    rows.append((f"{g} | {d} | {law} | all | {ex}", rs))
                    v = [r for r in rs if r["vp"]]
                    rows.append((f"{g} | {d} | {law} | Vp positive | {sum(r['exact'] for r in v) if g != 'C' else '–'}", v))
        L += [f"**{kname}; main cells, every form**", ""] + table(rows, cache, kind, "group | d | law | verdict | true form")
    for kind, kname in KINDS:
        rows = [(f"{g} | {law} | {sum(r['exact'] for r in rs)}", rs) for g in "AB" for law in sorted({r["law"] for r in weak if r["group"] == g}) for rs in [[r for r in weak if r["group"] == g and r["law"] == law]]]
        L += [f"**{kname}; weaker instruments, every form**", ""] + table(rows, cache, kind, "group | law | true form")

    L += ["## 5. Against the spline's interval", "",
          "Pairs: the intervals for the same elasticity in the same sample where both exist. Ratio: length of the interval of the formula over that of the spline (95%, percentile), median; "
          "\"shorter\": pairs in which the formula's is shorter. Coverage at nominal 95% on the same pairs.", "",
          "| samples | functional | pairs BF | ratio BF | shorter BF | BF covers | spline covers | pairs BS | ratio BS | shorter BS | BS covers | spline covers |", "|" + "---|" * 12]
    sets5 = [("main cells", main)] + [(f"{g}, main", G[g]) for g in "ABC"] + [(f"A and B, d = {d}", [r for r in G["A"] + G["B"] if r["d"] == d]) for d in (1, 2, 3)] \
        + [("A and B, Vp positive", [r for r in G["A"] + G["B"] if r["vp"]]), ("main cells, Vp positive", [r for r in main if r["vp"]]), ("weaker instruments", weak),
           ("weaker instruments, Vp positive", [r for r in weak if r["vp"]]), ("heteroskedastic", het)]
    for nm, rs in sets5:
        for kind, _ in KINDS:
            cells = []
            for m in ("BFp", "BS"):
                a = [it for r in rs for it in cache[M.key(r)] if it["m"] == m and it["kind"] == kind]
                b = [it for r in rs for it in cache[M.key(r)] if it["m"] == "CFp" and it["kind"] == kind]
                pr = [(x, y_) for x, y_ in zip(a, b) if x["why"] is None and y_["why"] is None]
                if not pr:
                    cells += ["0", "–", "–", "–", "–"]
                    continue
                q = np.array([(x[95][1] - x[95][0]) / max(1e-12, y_[95][1] - y_[95][0]) for x, y_ in pr])
                cells += [str(len(pr)), f"{np.median(q):.2f}", str(int((q < 1).sum())), pc([x for x, _ in pr], 95), pc([y_ for _, y_ in pr], 95)]
            if rs:
                L.append(f"| {nm} | {kind} | " + " | ".join(cells) + " |")
    L.append("")

    L += ["## 6. Conditions that a user can observe", ""] + (PREREG.strip().split("\n") + [""] if len(recs) == SUMMARY_SAMPLES else [])
    L += [
          "Groups A, B and C together unless stated (in an application the group is not known). \"same ≥ x\": the share of the 199 resamples in which the form with the lowest BIC is that of the "
          "full sample; \"LF\": the lack-of-fit test of the selected form against the spline (`phase36_pcf_lf.py`) does not reject at 5% (a test without degrees of freedom counts as not "
          f"rejected; {sum(1 for r in recs if r['lf_df'] is None)} samples have no record and count as failing).", ""]
    lfok = lambda r: r["lf_df"] is not None and (r["lf_p"] is None or not (r["lf_p"] < 0.05))  # noqa: E731
    sm = lambda r: not r["kink"]  # noqa: E731
    nb = lambda r: not r["at_bound"]  # noqa: E731
    conds = [("none", lambda r: True), ("no max or min", sm), ("Vp", lambda r: r["vp"]), ("Vp, no max or min", lambda r: r["vp"] and sm(r)),
             ("Vp, no max or min, no constant at the bound", lambda r: r["vp"] and sm(r) and nb(r)),
             ("LF", lfok), ("LF, no max or min", lambda r: lfok(r) and sm(r)), ("Vp and LF", lambda r: r["vp"] and lfok(r)), ("Vp and LF, no max or min", lambda r: r["vp"] and lfok(r) and sm(r)),
             ("same ≥ 0.5, no max or min", lambda r: r["same"] >= 0.5 and sm(r)), ("same ≥ 0.8, no max or min", lambda r: r["same"] >= 0.8 and sm(r)),
             ("Vp, same ≥ 0.5, no max or min", lambda r: r["vp"] and r["same"] >= 0.5 and sm(r)), ("Vp, same ≥ 0.8, no max or min", lambda r: r["vp"] and r["same"] >= 0.8 and sm(r)),
             ("Vp, same < 0.5, no max or min", lambda r: r["vp"] and r["same"] < 0.5 and sm(r)),
             ("Vp, LF, same ≥ 0.8, no max or min", lambda r: r["vp"] and lfok(r) and r["same"] >= 0.8 and sm(r)),
             ("Vp, n ≥ 2,000, no max or min", lambda r: r["vp"] and r["n"] >= 2000 and sm(r)), ("Vp, same ≥ 0.8, n ≥ 2,000, no max or min", lambda r: r["vp"] and r["same"] >= 0.8 and r["n"] >= 2000 and sm(r))]
    for pool, rs in (("main cells, A, B and C", main), ("main cells, A and B", G["A"] + G["B"]), ("main cells, B", G["B"]), ("weaker instruments, A and B", weak), ("heteroskedastic, A", het)):
        for kind, kname in KINDS:
            rows = [(f"{nm} | {sum(r['group'] == 'C' for r in x)} | {sum(r['exact'] for r in x)}", x) for nm, f in conds for x in [[r for r in rs if f(r)]]]
            L += [f"**{pool}; {kname}**", ""] + table(rows, cache, kind, "condition | of group C | true form")

    L += ["**The same conditions with the laws as clusters** (nominal 95%; main cells, weaker instruments and heteroskedastic cells). A prediction for NEW laws has the uncertainty of the second standard "
          "error, not of the first. \"Laws below 80%\": laws (a law of one d) whose own coverage is below 80%, of those with at least one interval.", "",
          "| samples | condition | functional | interval | laws | samples | intervals | coverage (se, samples) | se, laws | mean over laws | laws below 80% |", "|" + "---|" * 11]
    for pool, rs in (("main, A, B, C", main), ("weaker instruments", weak), ("heteroskedastic", het), ("all samples", recs)):
        for nm, f in conds:
            if nm not in ("none", "Vp", "LF", "Vp and LF", "Vp, no max or min", "LF, no max or min", "Vp and LF, no max or min"):
                continue
            x = [r for r in rs if f(r)]
            for kind, _ in KINDS:
                for m in ("BFp", "BS", "CFp"):
                    its = [it for r in x for it in cache[M.key(r)] if it["m"] == m and it["kind"] == kind and it["why"] is None]
                    if not its:
                        continue
                    by = {}
                    for it in its:
                        by.setdefault((it["r"]["group"], it["r"]["d"], it["r"]["law"]), []).append(it[95][0] - TOL <= it["truth"] <= it[95][1] + TOL)
                    p, N, K_ = cover(its, 95)[0], len(its), len(by)
                    se_l = math.sqrt(K_ / (K_ - 1) * sum((sum(v) - p * len(v)) ** 2 for v in by.values())) / N if K_ > 1 else float("nan")
                    low = sorted(f"{k[2]} (d = {k[1]}) {sum(v)}/{len(v)}" for k, v in by.items() if np.mean(v) < 0.8)
                    L.append(f"| {pool} | {nm} | {kind} | {m} | {K_} | {len(x)} | {N} | {pc(its, 95)} | {100 * se_l:.1f} | {100 * np.mean([np.mean(v) for v in by.values()]):.0f} | "
                             f"{len(low)}{': ' + ', '.join(low) if low and len(low) <= 6 else ''} |")
    L.append("")

    L += ["## 7. How often the selection changes in a resample", "",
          "Share of the 199 resamples whose lowest BIC among the 5 forms is not the full sample's form.", "",
          "| samples of | samples | mean share | median | samples with 0 | samples above 0.5 | mean share, true form selected | mean share, other |", "|" + "---|" * 8]
    for nm, rs in [("all samples", recs)] + [(f"{g}, {a}", [r for r in G[g] if f(r)]) for g in "ABC" for a, f in
                                             [("main cells", lambda r: True)] + [(f"d = {d}", lambda r, d=d: r["d"] == d) for d in (1, 2, 3)] + [(f"n = {n:,}", lambda r, n=n: r["n"] == n) for n in (1000, 2000, 4000)]] \
            + [("weaker instruments", weak), ("heteroskedastic", het), ("Vp positive, main cells", [r for r in main if r["vp"]])]:
        if not rs:
            continue
        v = np.array([1 - r["same"] for r in rs])
        ex, ne = [1 - r["same"] for r in rs if r["exact"]], [1 - r["same"] for r in rs if not r["exact"]]
        L.append(f"| {nm} | {len(rs)} | {v.mean():.2f} | {np.median(v):.2f} | {(v == 0).sum()} | {(v > 0.5).sum()} | {f'{np.mean(ex):.2f} ({len(ex)})' if ex else '–'} | {f'{np.mean(ne):.2f} ({len(ne)})' if ne else '–'} |")
    L.append("")

    L += ["## 8. Undefined and degenerate intervals, constants at the bound, checks, time", "",
          "Counts of intervals (one per method, functional and regressor).", "", "| method | functional | intervals | " + "reason | undefined |", "|" + "---|" * 5]
    for m in METHODS:
        for kind, _ in KINDS:
            a = [it for r in recs for it in cache[M.key(r)] if it["m"] == m and it["kind"] == kind]
            why = {}
            for it in a:
                if it["why"]:
                    why[it["why"]] = why.get(it["why"], 0) + 1
            for w, k in sorted(why.items()) or [("none undefined", 0)]:
                L.append(f"| {m} | {kind} | {len(a)} | {w} | {k} |")
    part = {m: sum(1 for r in recs for it in cache[M.key(r)] if it["m"] == m and it["kind"] == "avg" and it["i"] == 0 and it["why"] is None and it.get("n_lost")) for m in ("BFp", "BS", "CFp")}
    zero = {(m, k): sum(1 for r in recs for it in cache[M.key(r)] if it["m"] == m and it["kind"] == k and it["why"] is None and it[95][1] - it[95][0] <= TOL) for m in ("BFp", "BS", "SW") for k in ("med", "avg")}
    c = [r["checks"] for r in recs]
    mx = lambda k: max((x[k] for x in c if x[k] is not None), default=float("nan"))  # noqa: E731
    L += ["", f"Samples whose interval is defined with some draws lost (at most 5%, left out of the percentiles): BF {part['BFp']}, BS {part['BS']}, spline {part['CFp']}. Resamples in which a step raised an "
          f"exception (all methods lose the draw): {sum(r['n_exc'] for r in recs)} of {len(recs) * REPS}.",
          "", "Intervals of length zero (kept, counted as covering only the exact value): " + ", ".join(f"{m} {k} {v}" for (m, k), v in zero.items()) + ".",
          "", f"Selected forms with a constant at the bound: {sum(r['at_bound'] for r in recs)}; with max or min: {sum(r['kink'] for r in recs)}; without constants: {sum(r['p'] == 0 for r in recs)}; "
          f"whose full-sample fit had stopped at 100 evaluations: {sum(r['capped'] for r in recs)}. Samples with fewer than {TOP} distinct forms: {sum(len(r['top']) < TOP for r in recs)}; candidates skipped as duplicates: "
          f"{sum(r['n_dup'] for r in recs)}; candidates skipped because the string does not give the recorded number of constants: {sum(r['n_bad'] for r in recs)}.",
          "", f"Checks, largest deviation over the {len(recs)} samples: sd of the spline {mx('sd_dev'):.1e} (relative), RSS of the selected form at its stored constants {mx('rss_dev'):.1e}, its error {mx('err_dev'):.1e}; "
          f"identity resample: BIC of the selected form {mx('id_bic_dev0'):.1e}, its functionals {mx('id_est_dev'):.1e} (above 1e-4 in {sum((x['id_est_dev'] or 0) > 1e-4 for x in c)}), the spline's {mx('id_cf_dev'):.1e}; "
          f"the identity resample selects another form in {sum(x['id_pick'] != 0 for x in c)} samples."]
    secs = np.array([r["secs"]["total"] for r in recs])
    L += ["", f"Time: {secs.sum() / 3600:.2f} worker-hours, median {np.median(secs):.1f} s per sample, largest {secs.max():.0f} s.", ""]
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {REPORT} ({len(recs)} samples)")


SUMMARY_SAMPLES = 456  # the reading below was written for this many samples; it is printed only for them
SUMMARY = """## 0. What the tables say (written for the 456 samples of seed indices 0, 3, 6 and 9; exploratory)

Pairs of figures are the elasticity at the median point, then the average elasticity. Main cells unless stated.

1. **Not without a condition.** At nominal 95% the interval that repeats the selection (BS) covers the law in 69 (2.5)% and 83 (1.7)% of the main cells: 97% and 96% on listed laws (group A), 79% and 84% on laws of the class on no list (B), 29% and 68% outside the class (C). With the form held fixed (BF): 57% and 73%.
2. **With Vp positive, BS covers 92 (2.2)% and 93 (1.9)%** at nominal 95%, 85 (2.9)% and 87% at nominal 90% (129 samples, 226 intervals, 14 laws); BF covers 78% and 84%. Repeating the selection is what helps where the selected form is not the true one: with Vp positive and a wrong form without max or min (all cells pooled), BS covers 93 (3.4)% at the median point, BF 67 (5.0)%.
3. **True form selected, no max or min** (all cells pooled, median point): BS 95 (1.9)%, BF percentile 90 (2.5)%, BF normal 92 (2.3)%, **the sandwich 70 (3.6)%**. The sandwich is not usable: its standard error is 0.62 of the bootstrap standard deviation (median, main cells), and the estimates of the true form are spread over 1.9 of its standard errors against 1.13 bootstrap standard deviations. It leaves out the estimation of the first stage. The bootstrap with the form fixed is itself slightly short.
4. **Adding the lack-of-fit test (LF) to Vp** brings BS to 96 (2.1)% and 96 (2.1)% at nominal 95% and to 89% and 90% at nominal 90% (87 samples, 146 intervals, 12 laws, 2 samples of group C left). BF stays at 85% and 88%. This condition was picked after looking at 17 conditions on these samples, so the figures are optimistic.
5. **The stability of the selection is not a useful condition.** The selection changes in a third of the resamples on average, as often when the true form is selected (0.34) as when it is not (0.33), and least outside the class (0.19). Asking for a share of at least 0.8 on top of Vp does not raise coverage (89% and 91%, no max or min).
6. **Weaker instruments** (d = 2, n = 1,000): BS 81 (3.7)% and 80 (3.7)%; with Vp positive 93 (3.7)% and 89 (4.6)%, on three laws, with 22 of 66 intervals undefined. **Heteroskedastic errors**, where the control-function condition fails: BS 64 (6.2)% and 68 (6.2)%, with Vp positive 67 (11.5)% and 63 (11.0)% (12 samples): Vp does not protect there.
7. **Against the spline** (tuning fixed at the full-sample choice), on the same elasticities with Vp positive: at the median point BS is 0.70 as long and covers 90% against 71%; for the average elasticity it is 0.82 as long and covers 91% against 95%. So the gain at the median point is in both length and coverage, while for the average elasticity the spline's interval is a little longer and at least as reliable. The spline's is undefined more often (159 of 912 intervals against 44 for BS, 28 for BF), because the fitted spline is not positive at some point for laws in levels.
8. **Max or min** (the Leontief law and search formulas): at the median point the interval often has length zero (88 of 912 for BF, 62 for BS). On the Leontief law this is right, as the elasticity is constant on each side of the kink (BS 96% and 100% at d = 2 and 3), but outside the class BS covers 32% at the median point where the selected form has a max or min.
"""
PREREG = """**What I would pre-register.** The percentile interval that repeats the selection (BS, nominal 95%), reported only when Vp is positive and the lack-of-fit test does not reject at 5%, on new laws in the main design (homoskedastic, strong instruments, n from 1,000 to 4,000). Expectation: pooled coverage of at least **90%** for each of the two functionals. The value here is 96% for both; its standard error with the laws as clusters is 1.9 and 1.7 points on 12 laws, and the condition was chosen on these samples, so the threshold is set about three such standard errors below. I would not set 95% as the threshold, nor claim nominal coverage. With Vp alone the figures are 92% and 93% (standard errors over laws 2.7 and 2.1) and support a threshold of 85%. No threshold near nominal is supported for the interval with the form fixed or for the sandwich.

**Where it will fail.** (a) Heteroskedastic errors that depend on the instruments: the control-function condition is false and neither check detects it reliably. (b) Instruments with π below 0.4: 75 (14)% on 8 defined intervals for both functionals, and 12 of 20 undefined. (c) Laws outside the class that pass both checks: 2 of 108 samples here, both of the one-regressor step law, so the rate for other such laws is unknown. (d) Laws of the class for which no near-true form is among the candidates: the median-point elasticity of `rand2` (d = 1) is covered in 7 of 10 samples with Vp positive, and `rand1` and `rand2` at d = 2 are covered in 38% and 71% without a verdict and never have Vp positive, so nothing is known about them under the condition. (e) The candidate set is held fixed in the resamples, so the variability of the searches and of the library pre-screen is not in the interval. (f) Coverage under the condition rests mostly on listed laws (63 of the 87 samples); only 22 samples, from 4 laws, are of group B (all 35 of their intervals covered, at both functionals).
"""


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "report", "count"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--indices", type=int, default=12)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.part == "run":
        sys.exit(part_run(min(a.workers, 2), a.indices, a.limit, a.out))
    elif a.part == "count":
        us = units(a.indices, set(M.read_done(RECORDS)))
        print(len(us), "samples to do")
    else:
        report()
