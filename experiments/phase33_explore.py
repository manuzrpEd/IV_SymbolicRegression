"""Phase 33, EXPLORATORY: which estimate to report when the distance verdict V2 is not positive.

Everything here is computed on USED samples (the candidate records of Phases 26/27 in phase29/, of Phase 30 and of
Phase 31). Nothing it finds is evidence; a rule found here needs a new pre-registered test on new samples.
No search is run, no existing file is edited, no record of an earlier phase is changed.

    python experiments/phase33_explore.py --part diag --workers 2     # regenerates each sample from its seed, refits the
                                                                      # control-function spline and the sieve, and writes
                                                                      # data-only diagnostics -> phase33/diag.jsonl (resumable)
    python experiments/phase33_explore.py --part lm2 --workers 2      # one more test statistic per sample -> phase33/lm2.jsonl (resumable)
    python experiments/phase33_explore.py --part nonpar --workers 2   # the first step alone on 756 new exploratory draws under
                                                                      # other failures of the condition -> phase33/nonpar.jsonl
    python experiments/phase33_explore.py --part rules                # the rules, from the candidate records and diag.jsonl
                                                                      # -> phase33/exploratory.md

Diagnostics of `--part diag` (none uses the law), per sample:
  d_cs      RMS over the sample of (control-function spline - sieve) / sd of the control-function fit
  J_cf      the robust J statistic of the control-function spline as a function: e = y - cf(X),
            (A'e)' (A' diag(e^2) A)^{-1} (A'e) with A the orthonormal instrument matrix of P (K columns).
            E[y - f0(X) | Z] = 0 holds for the law whether or not the control-function condition holds, so a large
            value says that the spline is not the law. (Not chi-square: the spline is estimated; used with a threshold.)
  J_sv      the same for the sieve (small by construction: the sieve minimises the 2SLS criterion)
  LM_vz     LM test of the control-function condition: the residual r of the control-function regression on the
            products v_j z_k (v: first-stage residuals), partialling out the regression's own design; n R^2, df = d q
  W_vz      its heteroskedasticity-robust form (HC0 Wald on the partialled products)
  BP        Koenker's n R^2 of r^2 on (1, Z), df = q; BP_sv the same with the sieve residual y - sieve(X)
  LM2       (`--part lm2`, a second pass of about 12 minutes -> phase33/lm2.jsonl) as LM_vz with the products v_j z_k
            and v_j (z_k^2 - 1), df = 2 d q
and three further nonparametric estimates, with their errors against the law (for scoring only) and every candidate's
distance from each (in sd of the estimate):
  x1        the extended control function: the control-function regression of P's first step, at the basis its
            cross-validation chose, with the products v_j z_k (standardised) added to the controls; the estimate is
            the part in t. It allows E[u | X, Z] = sum_j g_j(v_j) + sum_jk c_jk v_j z_k.
  x2        the same with v_j (z_k^2 - 1) added as well
  avg       the mean of the control-function spline and the sieve
The run of `--part diag` on the 3,384 samples took about 50 minutes with 2 workers on a shared machine (0.5 to 4 s
per sample; most of it is the evaluation of every candidate formula).

`--part rules`: the samples are split by the parity of the seed index; the constants of every rule are chosen on the
even half and the tables are on the odd half. Every rule tried is in the output, the ones that fail included.
Regimes: hom (homoskedastic, n = 500, 1,000, 2,000), weak (pi = 0.4, 0.6), het (heteroskedastic), homx (n = 250,
4,000), vweak (pi = 0.15, 0.25). A difference in error below 1e-6 is a tie.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase26 as P26  # noqa: E402  (first: sets the thread variables before NumPy loads; loads no PySR/Julia)

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

import phase25_common as C  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from symiv.baselines import multi as B  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402

HERE = Path(__file__).parent
OUT = HERE / "phase33"
DIAG = OUT / "diag.jsonl"
SOURCES = {29: HERE / "phase29" / "candidates.jsonl", 30: HERE / "phase30" / "candidates.jsonl", 31: HERE / "phase31" / "candidates.jsonl"}


def key(r: dict) -> tuple:
    return (r["phase"], r["d"], r["law"], r["n"], r["cell"], r["index"], r.get("pi"))


def open_records(path: Path):
    return open(path, encoding="utf-8") if path.exists() else gzip.open(str(path) + ".gz", "rt", encoding="utf-8")


def tag_of(r: dict) -> tuple[str, dict]:
    ph, pi = r["phase"], r.get("pi")
    if ph == 26:
        return "phase26", {}
    if ph == 27:
        return f"phase27-pi{pi:g}", {"pi": pi}
    if ph == 30:
        return ("phase30", {}) if pi is None else (f"phase30-pi{pi:g}", {"pi": pi})
    if ph == 31:
        return "phase31", {}
    raise ValueError(ph)


# ------------------------------------------------------------------ part diag


def _robust_j(A: np.ndarray, e: np.ndarray) -> float:
    g = A.T @ e
    Om = (A * (e ** 2)[:, None]).T @ A
    return float(g @ np.linalg.lstsq(Om, g, rcond=None)[0])


def _nr2(resp: np.ndarray, W: np.ndarray) -> float:
    resp = resp - resp.mean()
    fit = W @ np.linalg.lstsq(W, resp, rcond=None)[0]
    return float(len(resp) * (fit @ fit) / (resp @ resp))


def diag_task(u: dict) -> dict:
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in ("phase", "d", "law", "n", "cell", "index", "pi")}
    try:
        t0 = time.time()
        d = u["d"]
        law, _ = P26.get_law(d, u["law"])
        tag, par = tag_of(u)
        s = simulate_multi(law, u["n"], u["index"], u["cell"], tag=tag, **par)
        X, y, Z = s.X, s.y, s.Z
        n = len(y)
        crit = multi_criterion(Z)
        A = crit.A
        ws = u["work_seed"]
        cf = B.fit_control_function(X, y, crit, seed=ws)
        sv = (B.fit_sieve_tensor if d > 1 else B.fit_sieve_additive)(X, y, crit, seed=ws)
        v_cf, v_sv = np.asarray(cf(X), float), np.asarray(sv(X), float)
        sd_cf, sd_sv = float(v_cf.std()), float(v_sv.std())
        out["sd_ok"] = bool(abs(sd_cf - u["sd_cf"]) <= 1e-9 * abs(u["sd_cf"]) and abs(sd_sv - u["sd_sieve"]) <= 1e-9 * abs(u["sd_sieve"]))
        out["d_cs"] = float(np.sqrt(np.mean((v_cf - v_sv) ** 2)) / sd_cf)
        out["d_cs_sv"] = float(np.sqrt(np.mean((v_cf - v_sv) ** 2)) / sd_sv)
        out["J_cf"] = _robust_j(A, y - v_cf)
        out["J_sv"] = _robust_j(A, y - v_sv)
        out["K"] = int(A.shape[1])
        # the control-function regression, refitted at the chosen (J, q) to get its residual
        T = np.log(B.as_2d(X))
        V = T - A @ (A.T @ T)
        basis, vb = B._Basis.fit(T, cf.info["J"], cf.info["q"]), B._v_basis(V, B.CF_JV)
        Bt, Bv = basis(T), vb(V)
        D = np.hstack([Bt, Bv - Bv.mean(axis=0)])
        beta = np.linalg.lstsq(D, y, rcond=None)[0]
        out["beta_ok"] = bool(np.allclose(beta[: Bt.shape[1]], cf.beta, rtol=1e-8, atol=1e-10))
        r = y - D @ beta
        Zc = (Z - Z.mean(axis=0)) / Z.std(axis=0)
        Vc = V / V.std(axis=0)
        W = np.column_stack([Vc[:, j] * Zc[:, k] for j in range(V.shape[1]) for k in range(Z.shape[1])])
        W = W - D @ np.linalg.lstsq(D, W, rcond=None)[0]  # partial out the design of the regression
        m = W.shape[1]
        out["df_vz"] = m
        out["LM_vz"] = _nr2(r, W)
        g = W.T @ r
        Om = (W * (r ** 2)[:, None]).T @ W
        out["W_vz"] = float(g @ np.linalg.lstsq(Om, g, rcond=None)[0])
        Z1 = np.column_stack([np.ones(n), Zc])
        out["df_bp"] = int(Z.shape[1])
        out["BP"] = _nr2(r ** 2, Z1)
        out["BP_sv"] = _nr2((y - v_sv) ** 2, Z1)
        out["cf_J"], out["cf_q"] = int(cf.info["J"]), int(cf.info["q"])
        # the extended control function: the same regression with the products v_j z_k (x1) and also v_j z_k^2 (x2)
        # among the controls, so that E[u | X, Z] may be g(v) times a function of z; the estimate is the part in t
        f0 = np.asarray(law(X), float)
        sd0 = float(f0.std())

        def err(v):
            return float(np.sqrt(np.mean((v - f0) ** 2)) / sd0)

        P1 = np.column_stack([Vc[:, j] * Zc[:, k] for j in range(V.shape[1]) for k in range(Z.shape[1])])
        P2 = np.column_stack([Vc[:, j] * (Zc[:, k] ** 2 - 1.0) for j in range(V.shape[1]) for k in range(Z.shape[1])])
        refs = {"cf": v_cf, "sv": v_sv, "avg": 0.5 * (v_cf + v_sv)}
        for name, extra in (("x1", P1), ("x2", np.hstack([P1, P2]))):
            E = extra - extra.mean(axis=0)
            Dx = np.hstack([D, E])
            bx = np.linalg.lstsq(Dx, y, rcond=None)[0]
            refs[name] = Bt @ bx[: Bt.shape[1]]
        for name, v in refs.items():
            out["err_" + name] = err(v)
            out["sd_" + name] = float(v.std())
            if name not in ("cf", "sv"):
                out["J_" + name] = _robust_j(A, y - v)
                out["d_c_" + name] = float(np.sqrt(np.mean((v - v_cf) ** 2)) / sd_cf)
                out["d_s_" + name] = float(np.sqrt(np.mean((v - v_sv) ** 2)) / sd_sv)
        out["err_ok"] = bool(abs(out["err_cf"] - u["err_cf"]) <= 1e-6 * max(1e-12, abs(u["err_cf"])))
        # every candidate's distance from the three new references (in sd of each reference), in the order of the record
        dx = {k: [] for k in ("avg", "x1", "x2")}
        chk = 0.0
        for fitted, dcf in zip(u["fitted"], u["dist_cf"]):
            vals = None
            if fitted is not None:
                try:
                    with np.errstate(all="ignore"):
                        vals = np.broadcast_to(np.asarray(C.formula_function(fitted, d)(X), dtype=float).reshape(-1), (n,))
                    if not np.all(np.isfinite(vals)):
                        vals = None
                except Exception:
                    vals = None
            for k in dx:
                dx[k].append(None if vals is None else float(np.sqrt(np.mean((vals - refs[k]) ** 2)) / out["sd_" + k]))
            if vals is not None and dcf is not None and math.isfinite(dcf):
                chk = max(chk, abs(float(np.sqrt(np.mean((vals - v_cf) ** 2)) / sd_cf) - dcf) / max(1e-9, dcf))
        out["dist_chk"] = chk
        out["dist"] = dx
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def light_units() -> list[dict]:
    us = {}
    for ph, path in SOURCES.items():
        with open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r:
                    continue
                u = {k: r.get(k) for k in ("phase", "d", "law", "n", "cell", "index", "pi", "work_seed", "sd_cf", "sd_sieve")}
                u["err_cf"] = r["cf"]["error"]
                u["fitted"] = [c.get("fitted") for c in r["cands"]]
                u["dist_cf"] = [c.get("dist_cf") for c in r["cands"]]
                us[key(r)] = u
    return list(us.values())


def read_diag() -> dict:
    out = {}
    if DIAG.exists():
        for line in open(DIAG, encoding="utf-8"):
            line = line.strip()
            if line:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if "error" not in r:
                    out[key(r)] = r
    return out


def part_diag(workers: int, limit: int | None) -> None:
    OUT.mkdir(exist_ok=True)
    done = read_diag()
    todo = [u for u in light_units() if key(u) not in done]
    # the heteroskedastic samples first, then Phase 30, then the main cells of Phase 26, then the rest (stable)
    todo.sort(key=lambda u: 0 if u["cell"] == "het" else 1 if u["phase"] == 30 else 2 if (u["phase"] == 26 and u["n"] in (500, 1000, 2000)) else 3)
    if limit:
        step = max(1, len(todo) // limit)
        todo = todo[::step][:limit]
    print(f"diag: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex, open(DIAG, "a", encoding="utf-8") as f:
        futs = [ex.submit(diag_task, u) for u in todo]
        for i, fu in enumerate(as_completed(futs), 1):
            f.write(json.dumps(fu.result()) + "\n")
            f.flush()
            if i % 100 == 0 or i == len(futs):
                print(f"  {i}/{len(futs)}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part lm2: one more test statistic per used sample

LM2_FILE = OUT / "lm2.jsonl"


def lm2_task(u: dict) -> dict:
    """LM2: as LM_vz with the products v_j z_k and v_j (z_k^2 - 1) (df = 2 d q), on the regenerated sample."""
    warnings.filterwarnings("ignore")
    out = {k: u.get(k) for k in ("phase", "d", "law", "n", "cell", "index", "pi")}
    try:
        d = u["d"]
        law, _ = P26.get_law(d, u["law"])
        tag, par = tag_of(u)
        s = simulate_multi(law, u["n"], u["index"], u["cell"], tag=tag, **par)
        X, y, Z = s.X, s.y, s.Z
        crit = multi_criterion(Z)
        A = crit.A
        cf = B.fit_control_function(X, y, crit, seed=u["work_seed"])
        out["sd_ok"] = bool(abs(float(np.asarray(cf(X), float).std()) - u["sd_cf"]) <= 1e-9 * abs(u["sd_cf"]))
        T = np.log(B.as_2d(X))
        V = T - A @ (A.T @ T)
        basis, vb = B._Basis.fit(T, cf.info["J"], cf.info["q"]), B._v_basis(V, B.CF_JV)
        Bt, Bv = basis(T), vb(V)
        D = np.hstack([Bt, Bv - Bv.mean(axis=0)])
        r = y - D @ np.linalg.lstsq(D, y, rcond=None)[0]
        Zc = (Z - Z.mean(axis=0)) / Z.std(axis=0)
        Vc = V / V.std(axis=0)
        W = np.column_stack([Vc[:, j] * Zc[:, k] for j in range(d) for k in range(Z.shape[1])]
                            + [Vc[:, j] * (Zc[:, k] ** 2 - 1.0) for j in range(d) for k in range(Z.shape[1])])
        W = W - D @ np.linalg.lstsq(D, W, rcond=None)[0]
        out["LM2"], out["df2"] = _nr2(r, W), int(W.shape[1])
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def read_lm2() -> dict:
    out = {}
    if LM2_FILE.exists():
        for line in open(LM2_FILE, encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                if "error" not in r:
                    out[key(r)] = r
    return out


def part_lm2(workers: int) -> None:
    OUT.mkdir(exist_ok=True)
    done = read_lm2()
    todo = [u for u in light_units() if key(u) not in done]
    for u in todo:
        u.pop("fitted", None), u.pop("dist_cf", None)
    print(f"lm2: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex, open(LM2_FILE, "a", encoding="utf-8") as f:
        for i, fu in enumerate(as_completed([ex.submit(lm2_task, u) for u in todo]), 1):
            f.write(json.dumps(fu.result()) + "\n")
            f.flush()
            if i % 200 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ the samples, for the rules

TIE = 1e-6


def regime_of(r: dict) -> str:
    if r["cell"] == "het":
        return "het"
    if r.get("pi") is not None:
        return "weak" if r["pi"] >= 0.4 else "vweak"
    return "hom" if r["n"] in (500, 1000, 2000) else "homx"


def _f(x) -> float:
    return float(x) if x is not None and math.isfinite(float(x)) else float("nan")


def load_samples() -> list[dict]:
    """One dict per sample: the data-only quantities of every selectable candidate (arrays), the selections of P and
    of S2 and the verdict V2 (by `symiv.selection2`), the errors against the law (used for scoring only), the diagnostics."""
    from symiv.selection2 import select2, select_original, verdict2

    diag = read_diag()
    lm2 = read_lm2()
    out = {}
    for ph, path in SOURCES.items():
        with open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r:
                    continue
                cs = r["cands"]
                n, K, d = r["n"], r["K"], r["d"]
                o, c = select_original(cs), select2(cs, n)
                ok = [j for j, q in enumerate(cs) if q.get("score") is not None and math.isfinite(q["score"]) and q.get("fitted") is not None
                      and q.get("dist_cf") is not None and math.isfinite(q["dist_cf"]) and q.get("error") is not None and math.isfinite(q["error"])]
                pos_in = {j: i for i, j in enumerate(ok)}
                oi = next((pos_in.get(j) for j, q in enumerate(cs) if q is o), None)
                ci = next((pos_in.get(j) for j, q in enumerate(cs) if q is c), None)
                if oi is None or ci is None:
                    continue
                J = np.array([cs[j]["J"] for j in ok], float)
                pp = np.array([cs[j]["p"] for j in ok], int)
                df = K - pp
                pv = np.where(df > 0, chi2.sf(J, np.maximum(df, 1)), 1.0)
                v = r.get("verdict") or {}
                S = dict(phase=r["phase"], d=d, law=r["law"], group=r["group"], n=n, cell=r["cell"], index=r["index"], pi=r.get("pi"), K=K,
                         regime=regime_of(r), half=r["index"] % 2, J=J, p=pp, nodes=np.array([cs[j]["nodes"] for j in ok], int),
                         score=np.array([cs[j]["score"] for j in ok], float), pv=pv,
                         dcf=np.array([cs[j]["dist_cf"] for j in ok], float), dsv=np.array([_f(cs[j].get("dist_sieve")) for j in ok], float),
                         err=np.array([cs[j]["error"] for j in ok], float), o=oi, c=ci, pos=bool(verdict2(c, K)),
                         e_cf=r["cf"]["error"], e_sv=r["sieve"]["error"], e_or=_f(((r.get("oracle") or {}).get("errors") or {}).get("error")),
                         sd_cf=r["sd_cf"], sd_sv=r["sd_sieve"], Ppos=bool(v.get("positive")), check_dev=_f(v.get("check_dev")),
                         n_in_set=v.get("n_in_set"), F=min(r["first_stage_F"]) if r.get("first_stage_F") else float("nan"))
                g = diag.get(key(r))
                if g is not None:
                    for k_, val in g.items():
                        if k_ == "dist":
                            for nm, arr in val.items():
                                S["d" + nm] = np.array([_f(arr[j]) for j in ok], float)
                        elif k_ not in S:
                            S[k_] = val
                    S["has_diag"] = key(r) in lm2
                    if S["has_diag"]:
                        S["LM2"], S["df2"] = lm2[key(r)]["LM2"], lm2[key(r)]["df2"]
                else:
                    S["has_diag"] = False
                out[key(r)] = S
    return list(out.values())


# ------------------------------------------------------------------ part rules

NONPAR = {"cf": "e_cf", "sv": "e_sv", "x1": "err_x1", "x2": "err_x2", "avg": "err_avg"}
REGIMES = (("hom", "homoskedastic, main cells (n = 500, 1,000, 2,000)"), ("weak", "weak instruments (pi = 0.4, 0.6; d = 2)"),
           ("het", "heteroskedastic (n = 1,000)"), ("homx", "homoskedastic, n = 250 and 4,000"), ("vweak", "weakest instruments (pi = 0.15, 0.25; d = 2)"))
LAM = 50.0


def err_of(s: dict, ch) -> tuple[float, bool]:
    """(function error of the reported estimate, whether it is a formula). `ch`: a candidate index or a name of NONPAR."""
    if isinstance(ch, str):
        return float(s[NONPAR[ch]]), False
    return float(s["err"][ch]), True


def flag(s: dict, test: str, level: float) -> bool:
    """A test of the control-function condition rejects at `level` (chi-square reference)."""
    stat, df = {"LM": ("LM_vz", "df_vz"), "LM2": ("LM2", "df2"), "W": ("W_vz", "df_vz"), "BP": ("BP", "df_bp"), "BPsv": ("BP_sv", "df_bp")}[test]
    return bool(chi2.sf(s[stat], s[df]) < level)


def sel_dist(s: dict, dist: str) -> int:
    """S2 with another reference: the smallest score + 50 ln(n) dist^2 (ties: fewer constants, fewer nodes, order)."""
    v = s["score"] + LAM * math.log(s["n"]) * s[dist] ** 2
    v = np.where(np.isfinite(v), v, np.inf)
    return int(np.lexsort((np.arange(len(v)), s["nodes"], s["p"], v))[0])


def jpass(s: dict, i: int, alpha: float = 0.05) -> bool:
    return bool(s["pv"][i] >= alpha)


# every rule: (s, **constants) -> a candidate index (the formula is reported) or a name of NONPAR.
# All but the three marked "replaces V2" keep the paper's rule where V2 is positive: the S2 formula is reported there.

def r_spline(s):
    return s["c"] if s["pos"] else "cf"


def r_sieve(s):
    return s["c"] if s["pos"] else "sv"


def r_P(s):
    return s["c"] if s["pos"] else s["o"]


def r_S2(s):
    return s["c"]


def r_J(s, alpha):
    return s["c"] if s["pos"] else (s["o"] if jpass(s, s["o"], alpha) else "cf")


def r_JS2(s, alpha):
    return s["c"] if s["pos"] else (s["c"] if jpass(s, s["c"], alpha) else "cf")


def r_either(s, tau):
    o = s["o"]
    return s["c"] if s["pos"] else (o if jpass(s, o) and min(s["dcf"][o], s["dsv"][o]) <= tau else "cf")


def r_both(s, tau):
    o = s["o"]
    return s["c"] if s["pos"] else (o if jpass(s, o) and max(s["dcf"][o], s["dsv"][o]) <= tau else "cf")


def r_Pverdict(s):
    return s["c"] if s["pos"] else (s["o"] if s["Ppos"] else "cf")


def r_share(s, smax):
    o = s["o"]
    return s["c"] if s["pos"] else (o if jpass(s, o) and float(np.mean(s["pv"] >= 0.05)) <= smax else "cf")


def r_dcs(s, kappa, alpha):
    o = s["o"]
    return s["c"] if s["pos"] else (o if s["d_cs"] > kappa and jpass(s, o, alpha) else "cf")


def r_rel(s, rho):
    """The formula of P is closer to the sieve than the spline is, by the factor rho: the spline is the one apart."""
    o = s["o"]
    return s["c"] if s["pos"] else (o if jpass(s, o) and s["dsv"][o] <= rho * s["d_cs_sv"] else "cf")


def r_Jcf(s, level, alpha):
    """Gate: the spline itself fails the moments (robust J of the spline against chi2(K) at `level`)."""
    o = s["o"]
    return s["c"] if s["pos"] else (o if chi2.sf(s["J_cf"], s["K"]) < level and jpass(s, o, alpha) else "cf")


def r_flagJ(s, test, level, alpha):
    o = s["o"]
    return s["c"] if s["pos"] else (o if flag(s, test, level) and jpass(s, o, alpha) else "cf")


def r_flag_np(s, test, level, to):
    """Gate, no formula beyond V2: another nonparametric estimate where the test rejects."""
    return s["c"] if s["pos"] else (to if flag(s, test, level) else "cf")


def r_np(s, to):
    return s["c"] if s["pos"] else to


def r_x_rule(s, ref, tau):
    """Replaces V2: the distance rule with the extended control function as the first step, in every sample."""
    i = sel_dist(s, "d" + ref)
    return i if jpass(s, i) and s["d" + ref][i] <= tau else ref


def r_flag_x_rule(s, test, level, ref, tau):
    """Replaces V2 where the test rejects: there the distance rule with the extended control function; elsewhere the paper's rule."""
    return r_x_rule(s, ref, tau) if flag(s, test, level) else r_spline(s)


def r_flag_x_P(s, test, level, ref, tau, alpha):
    """Where V2 is not positive and the test rejects: the formula of P if its J passes at alpha and it is within tau of
    the extended control function, otherwise the extended control function. Elsewhere the paper's rule."""
    if s["pos"]:
        return s["c"]
    if not flag(s, test, level):
        return "cf"
    o = s["o"]
    return o if jpass(s, o, alpha) and s["d" + ref][o] <= tau else ref


def r_union(s, test, level, ref, tau):
    """V2 positive -> the S2 formula; else the distance verdict on the extended control function positive -> its formula;
    else the extended control function if the test rejects, the spline if not."""
    if s["pos"]:
        return s["c"]
    i = sel_dist(s, "d" + ref)
    if jpass(s, i) and s["d" + ref][i] <= tau:
        return i
    return ref if flag(s, test, level) else "cf"


def grid(**kw):
    keys = list(kw)
    out = [{}]
    for k in keys:
        out = [dict(o, **{k: v}) for o in out for v in kw[k]]
    return out


LEVELS = (1e-2, 1e-3, 1e-4, 1e-6)
RULES = [
    ("R0", "the paper's rule: the spline where V2 is not positive", r_spline, [{}]),
    ("P-always", "the formula of P where V2 is not positive", r_P, [{}]),
    ("S2-always", "the S2 formula in every sample", r_S2, [{}]),
    ("sieve", "the sieve where V2 is not positive", r_sieve, [{}]),
    ("J(alpha)", "the formula of P if its J test does not reject at level alpha, else the spline", r_J, grid(alpha=(0.05, 0.1, 0.2, 0.3, 0.5, 0.7))),
    ("J-S2(alpha)", "the S2 formula if its J test does not reject at level alpha, else the spline", r_JS2, grid(alpha=(0.05, 0.1, 0.2, 0.3, 0.5, 0.7))),
    ("either(tau)", "the formula of P if J passes at 5% and it is within tau of the spline OR of the sieve, else the spline", r_either,
     grid(tau=(0.1, 0.15, 0.2, 0.25, 0.3))),
    ("both(tau)", "the formula of P if J passes at 5% and it is within tau of the spline AND of the sieve, else the spline", r_both,
     grid(tau=(0.1, 0.15, 0.2, 0.25, 0.3))),
    ("P-verdict", "the formula of P if the verdict of P is positive, else the spline", r_Pverdict, [{}]),
    ("share(smax)", "the formula of P if J passes at 5% and at most the share smax of the candidates pass J, else the spline", r_share,
     grid(smax=(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6))),
    ("d_cs(kappa, alpha)", "the formula of P if spline and sieve are more than kappa apart and J passes at alpha, else the spline", r_dcs,
     grid(kappa=(0.15, 0.2, 0.3, 0.4, 0.5), alpha=(0.05, 0.2, 0.5))),
    ("rel(rho)", "the formula of P if J passes at 5% and it is closer to the sieve than rho times the distance spline-sieve, else the spline", r_rel,
     grid(rho=(0.25, 0.5, 0.75, 1.0))),
    ("J_cf(level, alpha)", "the formula of P if the spline itself fails the moments at `level` and J of the formula passes at alpha, else the spline",
     r_Jcf, grid(level=(0.05, 0.01, 0.001), alpha=(0.05, 0.2, 0.5))),
    ("flag+J(test, level, alpha)", "the formula of P if a test of the control-function condition rejects at `level` and J passes at alpha, else the spline",
     r_flagJ, grid(test=("LM", "W", "BP"), level=LEVELS, alpha=(0.05, 0.2, 0.5))),
    ("flag->sieve(test, level)", "the sieve where the test rejects, else the spline; no formula beyond V2", r_flag_np,
     grid(test=("LM", "W", "BP"), level=LEVELS, to=("sv",))),
    ("xcf", "the extended control function (x1: products v z; x2: also v z^2) where V2 is not positive, in every sample", r_np, grid(to=("x1", "x2", "avg"))),
    ("flag->xcf(test, level)", "the extended control function where the test rejects, else the spline; no formula beyond V2", r_flag_np,
     grid(test=("LM", "LM2", "W", "BP"), level=LEVELS, to=("x1", "x2"))),
    ("xcf-rule(ref, tau)", "REPLACES V2: the distance rule (lambda 50, J at 5%, threshold tau) with the extended control function as first step, in every sample",
     r_x_rule, grid(ref=("x1", "x2"), tau=(0.075, 0.1, 0.125, 0.15))),
    ("flag->xcf-rule(test, level, ref, tau)", "REPLACES V2 where the test rejects: there the distance rule on the extended control function; elsewhere the paper's rule",
     r_flag_x_rule, grid(test=("LM", "LM2", "W", "BP"), level=LEVELS, ref=("x1", "x2"), tau=(0.075, 0.1, 0.125, 0.15))),
    ("flag->P-near-xcf(test, level, ref, tau, alpha)", "where V2 is not positive and the test rejects: the formula of P if J passes at alpha and it is within tau of the "
     "extended control function, else the extended control function; elsewhere the paper's rule", r_flag_x_P,
     grid(test=("LM",), level=LEVELS, ref=("x1", "x2"), tau=(0.1, 0.15, 0.2, 0.25), alpha=(0.05, 0.2, 0.5))),
    ("union(test, level, ref, tau)", "V2 positive: the S2 formula; else the distance verdict on the extended control function positive: its formula; "
     "else the extended control function if the test rejects, the spline if not", r_union, grid(test=("LM",), level=LEVELS, ref=("x1", "x2"), tau=(0.075, 0.1, 0.125))),
]


def stats(S: list[dict], rule, kw: dict) -> dict:
    """The columns of one row of a table, for the samples S."""
    if not S:
        return {}
    e, form = np.array([err_of(s, rule(s, **kw)) for s in S]).T
    form = form.astype(bool)
    cf = np.array([s["e_cf"] for s in S])
    P = np.array([s["err"][s["o"]] for s in S])
    return dict(n=len(S), form=int(form.sum()), within=int((form & (e <= 0.2)).sum()), med=float(np.median(e)), med_cf=float(np.median(cf)),
                med_P=float(np.median(P)), med_best=float(np.median(np.minimum(cf, P))), c_cf=int((e < cf - TIE).sum()), f_cf=int((e > cf + TIE).sum()),
                c_P=int((e < P - TIE).sum()), f_P=int((e > P + TIE).sum()), far=int((form & (e > 0.2)).sum()))


def sub(S, regime=None, group=None, d=None, half=None):
    return [s for s in S if (regime is None or s["regime"] == regime) and (group is None or s["group"] in group) and (d is None or s["d"] == d)
            and (half is None or s["half"] == half)]


def criteria(S: list[dict], rule, kw: dict) -> dict:
    """The three requirements, on the samples S.
    c1: homoskedastic main cells, all groups: median error of the report minus that of the spline (and closer - farther).
    c2: heteroskedastic, group A: the share of the gap between the spline's median and P's median that the report recovers.
    c3: group C: the largest share over hom / weak / het of samples in which a formula farther than 0.2 is reported, and the
        largest ratio of the report's median to the spline's median in group C over the same three."""
    h = stats(sub(S, "hom"), rule, kw)
    a = stats(sub(S, "het", "A"), rule, kw)
    cs = [stats(sub(S, r, "C"), rule, kw) for r in ("hom", "weak", "het")]
    gap = a["med_cf"] - a["med_P"]
    return dict(c1=h["med"] - h["med_cf"], c1_net=h["c_cf"] - h["f_cf"], c2=(a["med_cf"] - a["med"]) / gap if gap > 0 else float("nan"), hetA=a["med"],
                c3_far=max(c["far"] / c["n"] for c in cs), c3_ratio=max(c["med"] / c["med_cf"] for c in cs))


C1_TOL, C2_MIN, C3_FAR, C3_RATIO = 0.01, 0.5, 0.05, 1.10


def passes(c: dict) -> tuple[bool, bool, bool]:
    return (c["c1"] <= C1_TOL and c["c1_net"] >= 0), c["c2"] >= C2_MIN, (c["c3_far"] <= C3_FAR and c["c3_ratio"] <= C3_RATIO)


def choose(S_train: list[dict], rule, grid_: list[dict]) -> dict:
    """The constants, on the training half: among the settings that meet requirements 1 and 3 there, the one with the lowest
    median error in the heteroskedastic group A; if none meets them, the smallest violation first."""
    best, bkey = None, None
    for kw in grid_:
        c = criteria(S_train, rule, kw)
        viol = max(0.0, c["c1"] - C1_TOL) * 10 + max(0, -c["c1_net"]) / 1000 + max(0.0, c["c3_far"] - C3_FAR) + max(0.0, c["c3_ratio"] - C3_RATIO)
        k = (round(viol, 9), round(c["hetA"], 9))
        if bkey is None or k < bkey:
            best, bkey = kw, k
    return best


def kwtxt(kw: dict) -> str:
    return ", ".join(f"{k} = {v:g}" if isinstance(v, float) else f"{k} = {v}" for k, v in kw.items()) or "no constant"


def row(name: str, st: dict) -> str:
    if not st:
        return ""
    w = f"{st['within']}/{st['form']}" if st["form"] else "–"
    return (f"| {name} | {st['n']} | {st['form']} ({100 * st['form'] / st['n']:.0f}%) | {w} | {st['far']} | {st['med']:.3f} | {st['med_cf']:.3f} | {st['med_P']:.3f} | "
            f"{st['med_best']:.3f} | {st['c_cf']} / {st['f_cf']} | {st['c_P']} / {st['f_P']} |")


HEAD = ["| samples | n | formula reported | of which within 0.2 | formula reported beyond 0.2 | median error: report | spline | formula of P | best of the two "
        "| report closer / farther than spline | closer / farther than formula of P |", "|" + "---|" * 11]


def table(S: list[dict], rule, kw: dict, by_d: bool) -> list[str]:
    L = list(HEAD)
    for reg, _ in REGIMES:
        for g in "ABC":
            L.append(row(f"{reg} {g}", stats(sub(S, reg, g), rule, kw)))
            if by_d and reg in ("hom", "het"):
                for d in (1, 2, 3):
                    L.append(row(f"{reg} {g}, d = {d}", stats(sub(S, reg, g, d), rule, kw)))
        L.append(row(f"**{reg}, all groups**", stats(sub(S, reg), rule, kw)))
    return [l for l in L if l]


def crit_txt(c: dict) -> str:
    p = passes(c)
    return (f"(1) hom: median report - median spline = {c['c1']:+.4f}, closer - farther = {c['c1_net']:+d} [{'ok' if p[0] else 'FAILS'}]; "
            f"(2) het A: median {c['hetA']:.3f}, recovers {100 * c['c2']:.0f}% of the gap spline - P [{'ok' if p[1] else 'FAILS'}]; "
            f"(3) group C: formula beyond 0.2 in at most {100 * c['c3_far']:.1f}% of samples, median at most {c['c3_ratio']:.2f} x spline [{'ok' if p[2] else 'FAILS'}]")


def part_rules() -> None:
    S_all = load_samples()
    S = [s for s in S_all if s["has_diag"]]
    tr, te = sub(S, half=0), sub(S, half=1)
    L = ["# Phase 33 (EXPLORATORY): which estimate to report when the distance verdict is not positive", "",
         "**Everything below is computed on USED samples** (the candidate records of Phases 26 and 27 in phase29/, of Phase 30 and of Phase 31, which were "
         "read when the distance rule was chosen or tested). Nothing here is evidence for any rule. A rule that looks good here needs a new pre-registered "
         "test on samples that no phase has drawn. Written by `experiments/phase33_explore.py --part rules`; no search was run and no earlier record changed.", "",
         f"Samples: {len(S_all)} with a candidate record, {len(S)} with diagnostics (`--part diag`). Split by the parity of the seed index: constants are chosen on "
         f"the even half ({len(tr)} samples) and every table is on the odd half ({len(te)} samples) unless it says otherwise. Regimes: "
         + "; ".join(f"`{k}`: {v}" for k, v in REGIMES) + ". Groups: A listed laws, B laws of the class on no list, C laws outside the class. "
         "Errors: function error RMS(f_hat - f0)/sd(f0) in the sample. Closer / farther: by more than 1e-6. 'Best of the two': per sample the smaller of the "
         "errors of the spline and of the formula of P (an oracle).", "",
         f"Requirements, as scored here: (1) homoskedastic main cells, all groups pooled: median error of the report at most that of the spline + {C1_TOL}, and the report closer "
         f"to the law than the spline in at least as many samples as it is farther (the paper's rule R0 is itself 0.005 above the spline in medians, and "
         f"closer more often than farther); (2) heteroskedastic, group A: the report recovers at least {100 * C2_MIN:.0f}% of the gap "
         f"between the spline's median and the median of the formula of P; (3) group C, in each of hom / weak / het: a formula farther than 0.2 from the law is "
         f"reported in at most {100 * C3_FAR:.0f}% of the samples and the median of the report is at most {C3_RATIO} times the spline's. "
         "These thresholds are ours and were set after a first look at the tables (R0 sat on the first thresholds tried); the tables give the numbers behind them. "
         "Constants: on the even half, among the settings of a rule's grid that meet (1) and (3) there, the one with the lowest median in het A "
         "(if none meets them, the smallest violation).", ""]
    # the diagnostics
    L += ["## Diagnostics of the control-function condition (all samples with diagnostics, both halves)", "",
          "Share of samples in which each test rejects at 1%, 0.1% and 0.01% (chi-square reference), and the median errors of the nonparametric estimates. "
          "LM: n R^2 of the control-function residual on the products v_j z_k; W: its robust form; BP: Koenker's test of the squared residual on Z; "
          "J_cf: the robust J of the spline against chi2(K). x1, x2: the extended control function (the control-function regression with the products "
          "v_j z_k, and also v_j (z_k^2 - 1), among its controls); avg: the mean of spline and sieve.", "",
          "| regime | group | d | n | LM 1% / 0.1% / 0.01% | W | BP | J_cf at 5% / 1% | median d(spline, sieve) | median error: spline | sieve | avg | x1 | x2 | formula of P | x1 closer than spline |",
          "|" + "---|" * 16]
    for reg, _ in REGIMES:
        for g in "ABC":
            for d in (1, 2, 3):
                X = sub(S, reg, g, d)
                if not X:
                    continue
                rj = lambda t: " / ".join(f"{100 * np.mean([flag(s, t, lv) for s in X]):.0f}%" for lv in LEVELS)
                jc = " / ".join(f"{100 * np.mean([chi2.sf(s['J_cf'], s['K']) < lv for s in X]):.0f}%" for lv in (0.05, 0.01))
                m = lambda k: f"{np.median([s[k] for s in X]):.3f}"
                L.append(f"| {reg} | {g} | {d} | {len(X)} | {rj('LM')} | {rj('W')} | {rj('BP')} | {jc} | {m('d_cs')} | {m('e_cf')} | {m('e_sv')} | {m('err_avg')} | "
                         f"{m('err_x1')} | {m('err_x2')} | {np.median([s['err'][s['o']] for s in X]):.3f} | {sum(s['err_x1'] < s['e_cf'] - TIE for s in X)}/{len(X)} |")
    L.append("")
    # the rules
    summary = ["| rule | constants (even half) | (1) hom: median report - spline | closer - farther | (2) het A: median | gap recovered | (3) C: formula beyond 0.2, max share | "
               "C: max median / spline | meets 1 / 2 / 3 on the odd half |", "|" + "---|" * 9]
    body = []
    chosen = {}
    for name, desc, rule, g_ in RULES:
        kw = choose(tr, rule, g_)
        chosen[name] = kw
        c = criteria(te, rule, kw)
        p = passes(c)
        summary.append(f"| {name} | {kwtxt(kw)} | {c['c1']:+.4f} | {c['c1_net']:+d} | {c['hetA']:.3f} | {100 * c['c2']:.0f}% | {100 * c['c3_far']:.1f}% | {c['c3_ratio']:.2f} | "
                       f"{' / '.join('yes' if x else 'NO' for x in p)}{' **ALL**' if all(p) else ''} |")
        body += [f"### {name}", "", f"{desc}. Constants chosen on the even half: {kwtxt(kw)}.", "", "Odd half: " + crit_txt(c) + ".", "",
                 "Even half (where the constants were chosen): " + crit_txt(criteria(tr, rule, kw)) + ".", ""]
        body += table(te, rule, kw, by_d=True) + [""]
        if all(p):
            body += ["The same rule and constants on both halves (the even half chose the constants):", ""] + table(S, rule, kw, by_d=False) + [""]
        if len(g_) > 1:
            body += ["Every setting of the grid, on the odd half (fragility):", "",
                     "| constants | (1) median report - spline | closer - farther | (2) het A median | gap recovered | (3) C: beyond 0.2, max share | C: max median / spline | meets 1 / 2 / 3 |",
                     "|" + "---|" * 8]
            for k2 in g_:
                c2 = criteria(te, rule, k2)
                body.append(f"| {kwtxt(k2)}{' (chosen)' if k2 == kw else ''} | {c2['c1']:+.4f} | {c2['c1_net']:+d} | {c2['hetA']:.3f} | {100 * c2['c2']:.0f}% | {100 * c2['c3_far']:.1f}% | "
                            f"{c2['c3_ratio']:.2f} | {' / '.join('yes' if x else 'NO' for x in passes(c2))} |")
            body.append("")
    L += ["## Summary: every rule tried, at the constants chosen on the even half, scored on the odd half", ""] + summary + [""]
    # the candidates for a pre-registered test, at constants fixed by hand (round values inside the region that passes)
    L += ["## Candidates for a pre-registered test, at fixed constants", "",
          "Q1: where V2 is not positive and the LM test of the control-function condition rejects at 0.01%, the extended control function x1 is reported "
          "in place of the spline; nothing else changes (no formula is reported that V2 does not report). Q2: Q1, and in the samples where the LM test rejects the "
          "distance rule is applied with x1 as the first step and the paper's constants (lambda 50, J at 5%, threshold 0.1), replacing S2 and V2 there. "
          "Q2': Q2 with the threshold 0.15. Q3 and Q4: Q1 and Q2 with the test LM2 (products v z and v (z^2 - 1)) and the extended control function x2 "
          "(the same products among its controls), which also covers a variance that is even in the instruments (last section). The level 0.01% and x1 are not the settings the even half chose (it chose 0.1% and x2); they are the plainer "
          "choice, and the fragility tables below show the neighbours.", ""]
    for nm, rule, kw in (("Q1", r_flag_np, dict(test="LM", level=1e-4, to="x1")), ("Q2", r_flag_x_rule, dict(test="LM", level=1e-4, ref="x1", tau=0.1)),
                         ("Q2'", r_flag_x_rule, dict(test="LM", level=1e-4, ref="x1", tau=0.15)),
                         ("Q3", r_flag_np, dict(test="LM2", level=1e-4, to="x2")), ("Q4", r_flag_x_rule, dict(test="LM2", level=1e-4, ref="x2", tau=0.1))):
        L += [f"### {nm}", "", "Odd half: " + crit_txt(criteria(te, rule, kw)) + ".", "", "Even half: " + crit_txt(criteria(tr, rule, kw)) + ".", "",
              "Odd half:", ""] + table(te, rule, kw, by_d=True) + ["", "Both halves:", ""] + table(S, rule, kw, by_d=True) + [""]
        L += ["By source, both halves (Phase 30: the new homoskedastic and weak samples of the first test; Phase 31: the new heteroskedastic samples of the second "
              "test; Phase 26: the heteroskedastic samples of the first evaluation):", ""] + list(HEAD)
        for lab, ph, reg in (("Phase 30, hom", 30, "hom"), ("Phase 30, weak", 30, "weak"), ("Phase 31, het", 31, "het"), ("Phase 26, het", 26, "het")):
            for g in "ABC":
                L.append(row(f"{lab} {g}", stats([x for x in sub(S, reg, g) if x["phase"] == ph], rule, kw)))
            L.append(row(f"**{lab}, all groups**", stats([x for x in sub(S, reg) if x["phase"] == ph], rule, kw)))
        fl = [x for x in S if flag(x, kw["test"], 1e-4)]
        L += ["", f"The {kw['test']} test rejects at 0.01% in {sum(x['regime'] == 'het' for x in fl)} of {len(sub(S, 'het'))} heteroskedastic samples and in "
              f"{sum(x['regime'] != 'het' for x in fl)} of {len(S) - len(sub(S, 'het'))} others "
              f"(hom {sum(x['regime'] == 'hom' for x in fl)}/{len(sub(S, 'hom'))}, weak {sum(x['regime'] == 'weak' for x in fl)}/{len(sub(S, 'weak'))}, "
              f"homx {sum(x['regime'] == 'homx' for x in fl)}/{len(sub(S, 'homx'))}, vweak {sum(x['regime'] == 'vweak' for x in fl)}/{len(sub(S, 'vweak'))}).", ""]
    L += nonpar_section()
    L += ["## The rules, one by one (odd half)", ""] + body
    OUT.mkdir(exist_ok=True)
    (OUT / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(summary))


# ------------------------------------------------------------------ part nonpar: the first step alone, on other failures

NONPAR_FILE = OUT / "nonpar.jsonl"
NONPAR_TAG = "phase33-explore"  # a tag no other phase uses; these draws are exploratory and must not be reused as a test
NONPAR_FORMS = ("het0", "het0.1", "het0.25", "het0.5", "het0.75", "even", "sign")
NONPAR_SEEDS = range(4)


def nonpar_task(u: dict) -> dict:
    """One new sample (n = 1,000) with the error of the homoskedastic draw rescaled by a function of the instruments:
    het<h>: the design's own form, u exp(h zbar - h^2); even: u sqrt((1 + 2 zbar^2) / 3) (the variance depends on zbar^2
    only, so no product v z is correlated with the error); sign: u tanh(2 zbar) / sd (the confounding changes sign with
    zbar). E[u | Z] = 0 holds in all. No formula and no search: the spline, the sieve and the extended control functions."""
    warnings.filterwarnings("ignore")
    out = dict(u)
    try:
        d, form = u["d"], u["form"]
        law, _ = P26.get_law(d, u["law"])
        s = simulate_multi(law, 1000, u["index"], "hom", tag=NONPAR_TAG)
        X, Z, u0 = s.X, s.Z, s.hidden["u"]
        n = len(u0)
        m = Z.shape[1]
        zbar = Z.sum(axis=1) / np.sqrt(m * (1.0 + (m - 1) * 0.3))
        if form.startswith("het"):
            h = float(form[3:])
            e = u0 * np.exp(h * zbar - h ** 2)
        elif form == "even":
            e = u0 * np.sqrt((1.0 + 2.0 * zbar ** 2) / 3.0)
        else:
            e = u0 * np.tanh(2.0 * zbar) / np.sqrt(np.mean(np.tanh(2.0 * zbar) ** 2))
        f0 = np.asarray(law(X), float)
        y = f0 + e
        crit = multi_criterion(Z)
        A = crit.A
        ws = 330000 + u["index"]
        cf = B.fit_control_function(X, y, crit, seed=ws)
        sv = (B.fit_sieve_tensor if d > 1 else B.fit_sieve_additive)(X, y, crit, seed=ws)
        T = np.log(B.as_2d(X))
        V = T - A @ (A.T @ T)
        basis, vb = B._Basis.fit(T, cf.info["J"], cf.info["q"]), B._v_basis(V, B.CF_JV)
        Bt, Bv = basis(T), vb(V)
        D = np.hstack([Bt, Bv - Bv.mean(axis=0)])
        beta = np.linalg.lstsq(D, y, rcond=None)[0]
        r = y - D @ beta
        Zc = (Z - Z.mean(axis=0)) / Z.std(axis=0)
        Vc = V / V.std(axis=0)
        P1 = np.column_stack([Vc[:, j] * Zc[:, k] for j in range(d) for k in range(m)])
        P2 = np.column_stack([Vc[:, j] * (Zc[:, k] ** 2 - 1.0) for j in range(d) for k in range(m)])
        W = P1 - D @ np.linalg.lstsq(D, P1, rcond=None)[0]
        W2 = np.hstack([P1, P2])
        W2 = W2 - D @ np.linalg.lstsq(D, W2, rcond=None)[0]
        sd0 = float(f0.std())
        err = lambda v: float(np.sqrt(np.mean((v - f0) ** 2)) / sd0)
        out.update(group=next(l["group"] for l in P26.laws(d) if l["name"] == u["law"]), err_cf=err(np.asarray(cf(X), float)), err_sv=err(np.asarray(sv(X), float)),
                   LM_vz=_nr2(r, W), df_vz=W.shape[1], LM2=_nr2(r, W2), df2=W2.shape[1])
        for name, extra in (("x1", P1), ("x2", np.hstack([P1, P2]))):
            E_ = extra - extra.mean(axis=0)
            bx = np.linalg.lstsq(np.hstack([D, E_]), y, rcond=None)[0]
            out["err_" + name] = err(Bt @ bx[: Bt.shape[1]])
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def part_nonpar(workers: int) -> None:
    OUT.mkdir(exist_ok=True)
    done = set()
    if NONPAR_FILE.exists():
        for line in open(NONPAR_FILE, encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                if "error" not in r:
                    done.add((r["d"], r["law"], r["index"], r["form"]))
    todo = [dict(d=d, law=l["name"], index=i, form=f) for i in NONPAR_SEEDS for d in (1, 2, 3) for l in P26.laws(d) for f in NONPAR_FORMS
            if (d, l["name"], i, f) not in done]
    print(f"nonpar: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex, open(NONPAR_FILE, "a", encoding="utf-8") as f:
        for i, fu in enumerate(as_completed([ex.submit(nonpar_task, u) for u in todo]), 1):
            f.write(json.dumps(fu.result()) + "\n")
            f.flush()
            if i % 100 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)


def nonpar_section() -> list[str]:
    if not NONPAR_FILE.exists():
        return []
    R = [json.loads(l) for l in open(NONPAR_FILE, encoding="utf-8") if l.strip()]
    R = [r for r in R if "error" not in r]
    L = ["## The first step alone under other failures of the control-function condition (new exploratory draws, no formula)", "",
         f"`--part nonpar`: {len(R)} samples drawn for this exploration (tag `{NONPAR_TAG}`, n = 1,000, the 27 laws, {len(NONPAR_SEEDS)} seed indices, the same "
         "regressors, instruments and shocks under every form). The error of the homoskedastic draw is rescaled by a function of the instruments: `het<h>`: the "
         "design's form exp(h zbar - h^2) (h = 0.5 is the heteroskedastic cell); `even`: sqrt((1 + 2 zbar^2)/3); `sign`: tanh(2 zbar), normalised. Gated: x1 where "
         "the LM test rejects at 0.01%, the spline elsewhere. LM2: the LM test with the products v z and v (z^2 - 1).", "",
         "| form | d | n | LM rejects at 0.01% | LM2 rejects at 0.01% | median error: spline | sieve | x1 | x2 | gated (LM, x1) | gated (LM2, x2) | x1 closer / farther than spline | gated closer / farther |",
         "|" + "---|" * 13]
    for form in NONPAR_FORMS:
        for d in (1, 2, 3, None):
            X = [r for r in R if r["form"] == form and (d is None or r["d"] == d)]
            if not X:
                continue
            fl = np.array([chi2.sf(r["LM_vz"], r["df_vz"]) < 1e-4 for r in X])
            fl2 = np.array([chi2.sf(r["LM2"], r["df2"]) < 1e-4 for r in X])
            a = lambda k: np.array([r[k] for r in X])
            g1, g2 = np.where(fl, a("err_x1"), a("err_cf")), np.where(fl2, a("err_x2"), a("err_cf"))
            md = lambda v: f"{np.median(v):.3f}"
            L.append(f"| {form} | {'all' if d is None else d} | {len(X)} | {100 * fl.mean():.0f}% | {100 * fl2.mean():.0f}% | {md(a('err_cf'))} | {md(a('err_sv'))} | "
                     f"{md(a('err_x1'))} | {md(a('err_x2'))} | {md(g1)} | {md(g2)} | {int((a('err_x1') < a('err_cf') - TIE).sum())} / {int((a('err_x1') > a('err_cf') + TIE).sum())} | "
                     f"{int((g1 < a('err_cf') - TIE).sum())} / {int((g1 > a('err_cf') + TIE).sum())} |")
    return L + [""]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["diag", "lm2", "rules", "nonpar"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    if a.part == "diag":
        part_diag(min(a.workers, 2), a.limit)
    elif a.part == "lm2":
        part_lm2(min(a.workers, 2))
    elif a.part == "nonpar":
        part_nonpar(min(a.workers, 2))
    else:
        part_rules()
