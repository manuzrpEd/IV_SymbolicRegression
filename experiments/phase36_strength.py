"""Phase 36, part A: the strength of the instruments of the simulations in conventional units. DESCRIPTIVE.

    python experiments/phase36_strength.py --part run       # regenerates every sample of Phases 26, 27, 30, 31 and 34
                                                            # from its seed -> phase36/strength/samples.jsonl (resumable)
    python experiments/phase36_strength.py --part enigh     # the two-regressor Engel-curve sample of Phase 28
                                                            # -> phase36/strength/enigh.jsonl (skipped if the survey file is missing)
    python experiments/phase36_strength.py --part report    # -> phase36/strength/strength.md, cells.jsonl

No estimate of a structural function is computed and no existing record is changed; only X and Z of each sample are
used (the first stage does not depend on the law, the error or the heteroskedasticity of the outcome).

The paper reports "the first-stage F": the homoskedastic F of log X_j on the whole instrument basis of P (K columns
with the intercept, K - 1 degrees of freedom; `symiv.identification.first_stage`). A basis of 15 to 34 columns of
which one carries the signal divides the conventional F by that number. Per sample, with t_j = log X_j, a constant
partialled out everywhere, and three sets of instruments -- "own" (the one linear instrument Z_j of the regressor),
"lin" (the d linear instruments Z_1..Z_d), "basis" (P's spline basis, K - 1 columns):

  r2_*      R^2 of t_j on the set
  F_*       homoskedastic F of t_j on the set: (R^2 / k) / ((1 - R^2) / (n - k - 1)), k columns. F_basis is the number
            of the paper and is compared with `first_stage_F` of the candidate records (`rec_diff`)
  conc      the concentration parameter per regressor, estimated: t_j' P_own t_j / s^2_v = F_own (one instrument);
            population value n pi^2 (the first-stage shock has unit variance)
  cd_*      (d >= 2; for d = 1 it is F) Cragg-Donald: the smallest eigenvalue of S_vv^{-1/2} T' P T S_vv^{-1/2} / k,
            S_vv = T' M T / (n - k - 1)                                      (Cragg and Donald 1993; Stock and Yogo 2005)
  sw_*      (d >= 2; for d = 1 it is F) Sanderson-Windmeijer conditional F of t_j: the residual of the 2SLS regression
            of t_j on the other regressors, regressed on the set; (e' P e / (k - d + 1)) / (e' M e / (n - k - 1))
                                                                             (Sanderson and Windmeijer 2016)
  mop_*     Montiel Olea-Pflueger effective F of t_j (heteroskedasticity-robust): t_j' P t_j / tr(W2), W2 the
            heteroskedasticity-robust (HC, degrees of freedom n - k - 1) variance of Q' v_j with Q an orthonormal basis
            of the set; equal to F_* when the first stage is homoskedastic  (Montiel Olea and Pflueger 2013)

Population values of the design (`symiv.dgp.multi`: log X_j = pi Z_j + v_j, Var v_j = 1, the instruments and the
shocks both equicorrelated at 0.3): R^2 = pi^2 / (pi^2 + 1); the concentration matrix is n pi^2 times the identity,
so the concentration parameter per regressor, the smallest eigenvalue of the concentration matrix and the
conditional concentration of Sanderson and Windmeijer are all n pi^2, and each F-type statistic is about
1 + n pi^2 / (its numerator degrees of freedom): 1 (own), d (lin; CD), 1 (SW with d linear instruments),
K - 1 (basis; CD), K - d (SW with the basis).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase26 as P26  # noqa: E402  (first: sets the thread variables before NumPy loads)

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.dgp.multi import simulate_multi  # noqa: E402

HERE = Path(__file__).parent
OUT = HERE / "phase36" / "strength"
SAMPLES = OUT / "samples.jsonl"
ENIGH = OUT / "enigh.jsonl"
CELLS = OUT / "cells.jsonl"
REPORT = OUT / "strength.md"
SOURCES = {29: HERE / "phase29" / "candidates.jsonl", 30: HERE / "phase30" / "candidates.jsonl", 31: HERE / "phase31" / "candidates.jsonl",
           34: HERE / "phase34" / "candidates.jsonl"}
HET34 = {"hom": 0.0, "het25": 0.25, "het50": 0.5}
KEYS = ("phase", "d", "law", "n", "cell", "index", "pi")


def key(r: dict) -> tuple:
    return tuple(r.get(k) for k in KEYS)


def open_records(path: Path):
    return open(path, encoding="utf-8") if path.exists() else gzip.open(str(path) + ".gz", "rt", encoding="utf-8")


def regenerate(u: dict):
    """The sample of a record, from its seed (the tags of the phases; `phase33_explore.tag_of` for 26 to 31)."""
    law, _ = P26.get_law(u["d"], u["law"])
    ph, pi, cell = u["phase"], u.get("pi"), u["cell"]
    if ph == 26:
        return simulate_multi(law, u["n"], u["index"], cell, tag="phase26")
    if ph == 27:
        return simulate_multi(law, u["n"], u["index"], cell, tag=f"phase27-pi{pi:g}", pi=pi)
    if ph == 30:
        return simulate_multi(law, u["n"], u["index"], cell, tag="phase30") if pi is None else \
            simulate_multi(law, u["n"], u["index"], cell, tag=f"phase30-pi{pi:g}", pi=pi)
    if ph == 31:
        return simulate_multi(law, u["n"], u["index"], cell, tag="phase31")
    if ph == 34:
        if cell == "hom":
            return simulate_multi(law, u["n"], u["index"], "hom", tag="phase34-F-hom")
        return simulate_multi(law, u["n"], u["index"], "het", tag=f"phase34-F-{cell}", het=HET34[cell])
    raise ValueError(ph)


# ------------------------------------------------------------------ the statistics


def ortho(M: np.ndarray, rtol: float = 1e-8) -> np.ndarray:
    """An orthonormal basis of the columns of M after the column means are removed."""
    M = M - M.mean(axis=0)
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    return U[:, s > rtol * s[0]]


def set_stats(T: np.ndarray, Q: np.ndarray, cols=None) -> dict:
    """The statistics of the module docstring for the centred regressors T (n, d) and an orthonormal instrument set Q
    (n, k) that is orthogonal to the constant. `cols`: the regressors for which per-regressor numbers are returned."""
    n, d = T.shape
    k = Q.shape[1]
    dfr = n - k - 1
    QT = Q.T @ T
    TPT = QT.T @ QT
    TMT = T.T @ T - TPT
    lev = np.sum(Q**2, axis=1)
    cols = range(d) if cols is None else cols
    out = dict(k=k, r2=[], F=[], sw=[], mop=[])
    for j in cols:
        out["r2"].append(float(TPT[j, j] / (TPT[j, j] + TMT[j, j])))
        out["F"].append(float((TPT[j, j] / k) / (TMT[j, j] / dfr)))
        v = T[:, j] - Q @ QT[:, j]
        out["mop"].append(float(TPT[j, j] / ((n / dfr) * np.sum(lev * v**2))))
        if d > 1 and k >= d:
            o = [i for i in range(d) if i != j]
            c = np.zeros(d)
            c[j] = 1.0
            c[o] = -np.linalg.solve(TPT[np.ix_(o, o)], TPT[o, j])
            out["sw"].append(float((c @ TPT @ c / (k - d + 1)) / (c @ TMT @ c / dfr)))
        else:
            out["sw"].append(out["F"][-1] if d == 1 else None)
    if d > 1 and k >= d:
        L = np.linalg.cholesky(TMT / dfr)
        Li = np.linalg.inv(L)
        out["cd"] = float(np.linalg.eigvalsh(Li @ TPT @ Li.T).min() / k)
    else:
        out["cd"] = out["F"][0] if d == 1 else None
    return out


def sample_stats(X: np.ndarray, Z: np.ndarray, A: np.ndarray) -> dict:
    T = np.log(X)
    T = T - T.mean(axis=0)
    d = T.shape[1]
    lin = set_stats(T, ortho(Z))
    bas = set_stats(T, ortho(A))
    own = [set_stats(T, ortho(Z[:, [j]]), cols=[j]) for j in range(d)]
    out = dict(K=int(A.shape[1]), k_basis=bas["k"],
               r2_own=[o["r2"][0] for o in own], F_own=[o["F"][0] for o in own], mop_own=[o["mop"][0] for o in own])
    for name, s in (("lin", lin), ("basis", bas)):
        for q in ("r2", "F", "sw", "mop"):
            out[f"{q}_{name}"] = s[q]
        out[f"cd_{name}"] = s["cd"]
    return out


# ------------------------------------------------------------------ part run


def units() -> list[dict]:
    us = {}
    for ph, path in SOURCES.items():
        with open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r:
                    continue
                u = {k: r.get(k) for k in KEYS}
                u["group"], u["rec_F"], u["rec_K"] = r.get("group"), r.get("first_stage_F"), r.get("K")
                us[key(u)] = u
    return list(us.values())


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


def part_run(limit: int | None) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    done = {key(r) for r in read(SAMPLES) if "error" not in r}
    todo = [u for u in units() if key(u) not in done]
    if limit:
        todo = todo[:: max(1, len(todo) // limit)][:limit]
    print(f"strength: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with open(SAMPLES, "a", encoding="utf-8") as f:
        for i, u in enumerate(todo, 1):
            out = dict(u)
            try:
                s = regenerate(u)
                crit = multi_criterion(s.Z)
                out.update(sample_stats(s.X, s.Z, crit.A))
                out["pi_used"] = float(s.params["pi"])
                if u["rec_F"]:
                    out["rec_diff"] = float(np.max(np.abs(np.array(out["F_basis"]) - np.array(u["rec_F"]))))
            except Exception:
                out["error"] = traceback.format_exc()
            f.write(json.dumps(out) + "\n")
            if i % 200 == 0 or i == len(todo):
                f.flush()
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part enigh


def part_enigh() -> None:
    """The application of Phase 28: log per-capita expenditure (endogenous) instrumented by log per-capita wages;
    household size exogenous. One endogenous regressor, so the conventional statistics are those of its first stage
    with the exogenous regressor partialled out: (a) controls 1 and log household size, excluded instrument log wages
    (one column): F, heteroskedasticity-robust and cluster-robust (primary sampling unit) F; with one excluded
    instrument the effective F of Montiel Olea and Pflueger is the robust F. (b) P's basis: controls = the part of the
    basis that is a function of household size alone (the dummies of size), excluded = the rest of the basis: F,
    effective F (heteroskedasticity-robust and cluster-robust). (c) the number computed as the paper computes it:
    the F of log x0 on the whole basis, K - 1 degrees of freedom, household size not partialled out."""
    OUT.mkdir(parents=True, exist_ok=True)
    try:
        import phase28_enigh2 as P28

        s = P28.sample(None)
    except (FileNotFoundError, SystemExit, OSError) as ex:
        print(f"the survey file is not available ({ex!r}): the application is skipped")
        return
    rows = []
    for h in P28.SAMPLES:
        m = s["masks"][h]
        X, Z, psu = s["X"][m], s["Z"][m], s["psu"][m]
        n = len(X)
        t = np.log(X[:, 0])
        A = multi_criterion(Z).A
        size = X[:, 1]
        dummies = np.column_stack([(size == v).astype(float) for v in np.unique(size)])
        _, inv = np.unique(psu, return_inverse=True)
        G = int(inv.max()) + 1

        def excluded(controls: np.ndarray, instr: np.ndarray) -> dict:
            C = np.linalg.svd(controls, full_matrices=False)[0]
            C = C[:, np.linalg.svd(controls, compute_uv=False) > 1e-8 * np.linalg.svd(controls, compute_uv=False)[0]]
            tt = t - C @ (C.T @ t)
            E = instr - C @ (C.T @ instr)
            U, sv, _ = np.linalg.svd(E, full_matrices=False)
            Q = U[:, sv > 1e-8 * sv[0]]
            k, c = Q.shape[1], C.shape[1]
            dfr = n - k - c
            g = Q.T @ tt
            v = tt - Q @ g
            F = float((g @ g / k) / (v @ v / dfr))
            r2p = float(g @ g / (tt @ tt))
            hc = float(g @ g / ((n / dfr) * np.sum(np.sum(Q**2, axis=1) * v**2)))
            S = np.zeros((G, k))
            np.add.at(S, inv, Q * v[:, None])
            cl = float(g @ g / ((G / (G - 1)) * np.sum(S**2)))
            return dict(k=k, controls=c, partial_r2=r2p, F=F, F_eff_hc=hc, F_eff_cluster=cl, concentration=float(g @ g / (v @ v / dfr)))

        a = excluded(np.column_stack([np.ones(n), Z[:, 1]]), Z[:, [0]])
        b = excluded(dummies, A)
        tc = t - t.mean()
        fit = A @ (A.T @ tc)
        r2 = float(fit @ fit / (tc @ tc))
        K = A.shape[1]
        rows.append(dict(sample=h, n=n, psus=G, K=int(K), linear=a, basis=b, paper=dict(r2=r2, F=float((r2 / (K - 1)) / ((1 - r2) / (n - K))))))
        print(json.dumps(rows[-1]), flush=True)
    with open(ENIGH, "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")


# ------------------------------------------------------------------ part report


def med(v) -> float:
    v = [x for x in v if x is not None]
    return float(np.median(v)) if v else float("nan")


def fm(x, nd=1) -> str:
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "–"
    return f"{x:,.{nd}f}"


def flat(rs, name):
    return [x for r in rs for x in (r[name] if isinstance(r[name], list) else [r[name]])]


def cell_row(rs: list[dict]) -> dict:
    r0 = rs[0]
    pi, n, d = r0["pi_used"], r0["n"], r0["d"]
    K = r0["K"]
    out = dict(pi=pi, d=d, n=n, samples=len(rs), K=K, r2_pop=pi**2 / (pi**2 + 1), conc_pop=n * pi**2,
               F_basis_pop=1 + n * pi**2 / (K - 1), cd_lin_pop=1 + n * pi**2 / d, sw_lin_pop=1 + n * pi**2,
               K_all_equal=len({r["K"] for r in rs}) == 1)
    for name in ("r2_own", "F_own", "mop_own", "r2_lin", "F_lin", "sw_lin", "mop_lin", "cd_lin", "r2_basis", "F_basis", "sw_basis", "mop_basis", "cd_basis"):
        out[name] = med(flat(rs, name))
    recs = [x for r in rs if r.get("rec_F") for x in r["rec_F"]]
    out["F_records"] = med(recs)
    out["rec_max_diff"] = max((r["rec_diff"] for r in rs if "rec_diff" in r), default=None)
    return out


HEAD = ("| π | d | n | samples | K | R², pop. | R², own | conc. nπ², pop. | F own (= conc., est.) | F, d linear | F, basis (paper) | records | "
        "CD, linear | CD, basis | SW, linear | SW, basis | MOP own | MOP, d linear | MOP, basis |")


def table(rows: list[dict], first=()) -> list[str]:
    out = [("| " + " | ".join(first) + " " if first else "") + HEAD, "|" + "---|" * (len(first) + 19)]
    for c in rows:
        lead = ("| " + " | ".join(str(c[k]) for k in first) + " ") if first else ""
        out.append(lead + f"| {c['pi']:g} | {c['d']} | {c['n']:,} | {c['samples']} | {c['K']} | {c['r2_pop']:.3f} | {c['r2_own']:.3f} | {fm(c['conc_pop'])} | "
                   f"{fm(c['F_own'])} | {fm(c['F_lin'])} | {fm(c['F_basis'])} | {fm(c['F_records'])} | {fm(c['cd_lin'])} | {fm(c['cd_basis'])} | "
                   f"{fm(c['sw_lin'])} | {fm(c['sw_basis'])} | {fm(c['mop_own'])} | {fm(c['mop_lin'])} | {fm(c['mop_basis'])} |")
    return out


def part_report() -> None:
    rs = [r for r in read(SAMPLES) if "error" not in r]
    errors = [r for r in read(SAMPLES) if "error" in r]
    by_design, by_phase = {}, {}
    for r in rs:
        by_design.setdefault((-r["pi_used"], r["d"], r["n"]), []).append(r)
        by_phase.setdefault((r["phase"], r["cell"], -r["pi_used"], r["d"], r["n"]), []).append(r)
    design = [cell_row(by_design[k]) for k in sorted(by_design)]
    phase = []
    for k in sorted(by_phase):
        c = cell_row(by_phase[k])
        c.update(phase=k[0], cell=k[1])
        phase.append(c)
    with open(CELLS, "w", encoding="utf-8") as f:
        for c in design:
            f.write(json.dumps(dict(c, table="design")) + "\n")
        for c in phase:
            f.write(json.dumps(dict(c, table="phase")) + "\n")
    diffs = [r["rec_diff"] for r in rs if "rec_diff" in r]
    L = ["# Phase 36, part A: the strength of the instruments of the simulations in conventional units", "",
         "Descriptive. Every sample of the candidate records of Phases 26, 27, 30, 31 and 34 is regenerated from its seed and the first-stage "
         "statistics are computed from its regressors and instruments alone (`experiments/phase36_strength.py`; definitions in its docstring).", "",
         f"Samples: {len(rs)} ({len(errors)} with an error). The F on P's basis recomputed here equals `first_stage_F` of the records in "
         f"{sum(d <= 1e-8 for d in diffs)} of {len(diffs)} samples that record it (largest absolute difference {max(diffs):.2e}): the samples are the "
         "samples of the records.", "",
         "Each cell is the median over the samples of the row and over the regressors. t = log X, a constant partialled out. "
         "\"own\": the one linear instrument of the regressor; \"d linear\": the d linear instruments; \"basis\": P's instrument basis (K columns "
         "with the intercept), the set of the F that the paper reports. CD: Cragg–Donald minimum-eigenvalue statistic; SW: Sanderson–Windmeijer "
         "conditional F; MOP: Montiel Olea–Pflueger effective F (heteroskedasticity-robust). For d = 1, CD and SW are the F of the same column set. "
         "Population values: R² = π²/(π² + 1); the concentration parameter per regressor, the smallest eigenvalue of the concentration matrix "
         "and the conditional concentration are all nπ² (the first-stage shocks have unit variance and the correlation of the instruments, 0.3); "
         "an F-type statistic is about 1 + nπ²/(numerator degrees of freedom).", "",
         "## 1. By strength, number of regressors and sample size (all phases and error forms pooled: the first stage is the same)", ""]
    L += table(design)
    L += ["", "## 2. By phase and cell (the check against the records)", ""]
    L += table(phase, first=("phase", "cell"))
    L += ["", "Largest absolute difference between the F on the basis and the record, by phase: "
          + "; ".join(f"Phase {ph}: {max((r['rec_diff'] for r in rs if r['phase'] == ph and 'rec_diff' in r), default=float('nan')):.2e}"
                      for ph in sorted({r['phase'] for r in rs})) + "."]
    en = read(ENIGH)
    L += ["", "## 3. The application: Engel curves with two regressors (Phase 28)", ""]
    if en:
        L += ["One endogenous regressor (log per-capita expenditure, instrumented by log per-capita wages and salaries); household size is exogenous "
              "and is partialled out. \"Linear\": controls 1 and log household size, one excluded instrument; with one excluded instrument the "
              "robust F is the effective F of Montiel Olea and Pflueger. \"Basis\": controls the dummies of household size, excluded the rest of "
              "P's basis. \"As the paper\": the F of log expenditure on the whole basis, K − 1 degrees of freedom, size not partialled out.", "",
              "| sample | n | sampling units | linear: partial R² | F | robust F (= MOP) | cluster-robust F | basis: excluded columns | partial R² | F | "
              "MOP | MOP, clustered | as the paper: K | R² | F |", "|" + "---|" * 15]
        for r in en:
            a, b, p = r["linear"], r["basis"], r["paper"]
            L.append(f"| {r['sample']} | {r['n']:,} | {r['psus']:,} | {a['partial_r2']:.3f} | {fm(a['F'])} | {fm(a['F_eff_hc'])} | {fm(a['F_eff_cluster'])} | "
                     f"{b['k']} | {b['partial_r2']:.3f} | {fm(b['F'])} | {fm(b['F_eff_hc'])} | {fm(b['F_eff_cluster'])} | {r['K']} | {p['r2']:.3f} | {fm(p['F'])} |")
    else:
        L.append("Not computed: `--part enigh` has not been run, or the survey file is not on this machine.")
    c = {(x["pi"], x["d"], x["n"]): x for x in design}
    if all(k in c for k in ((1.0, 2, 1000), (1.0, 3, 1000), (0.6, 2, 1000), (1.0, 2, 250), (1.0, 2, 500))):
        s, t, w, a, b = c[(1.0, 2, 1000)], c[(1.0, 3, 1000)], c[(0.6, 2, 1000)], c[(1.0, 2, 250)], c[(1.0, 2, 500)]
        L += ["", "## 4. The strength at which the procedure worked and at which it failed, in conventional units", "",
              "The outcomes are those of README §12.23 (Phase 26) and §12.24 (Phase 27); the units are those of table 1.", "",
              f"**In one sentence.** With 1,000 observations the procedure was shown to work on listed laws (the lowest elasticity error of all "
              f"estimates, a function closer than its own first step in 41 of 72 samples with two and three regressors) at a first-stage R² of {s['r2_pop']:.2f}, a concentration "
              f"parameter of {fm(s['conc_pop'], 0)} per regressor, an F of {fm(s['F_own'], 0)} on the regressor's own instrument and a Cragg–Donald statistic of "
              f"{fm(s['cd_lin'], 0)} on the two linear instruments ({fm(t['cd_lin'], 0)} with three regressors), which the paper reports as an F of {fm(s['F_basis'], 0)} "
              f"on its {s['K'] - 1}-column basis; and with two regressors and 1,000 observations it failed (the true form among the candidates and selected in 5 of 36 samples at that strength and in none below it, the "
              f"control-function spline closer in 130 of 144 over the four levels, a positive verdict in 3 of 432) at an R² of {w['r2_pop']:.3f} or less, a concentration parameter of {fm(w['conc_pop'], 0)} or "
              f"less per regressor, an own-instrument F of {fm(w['F_own'], 0)}, a Sanderson–Windmeijer conditional F of {fm(w['sw_lin'], 0)}, a Cragg–Donald "
              f"statistic of {fm(w['cd_lin'], 0)} and an effective F of {fm(w['mop_own'], 0)}, which the paper reports as \"a first-stage F of about 25\" "
              f"({fm(w['F_basis'], 1)} on the basis): a strength at which a linear IV regression would pass every conventional weak-instrument threshold by a "
              "factor of ten or more.", "",
              f"Two qualifications. (1) The concentration parameter and not the R² alone orders the results: at R² = 0.5 with 250 and 500 observations "
              f"(concentration {fm(a['conc_pop'], 0)} and {fm(b['conc_pop'], 0)}; Cragg–Donald {fm(a['cd_lin'], 0)} and {fm(b['cd_lin'], 0)} at d = 2) the function "
              "of P was also behind its first step (closer in 12 and 19 of 72 samples at d = 2 and 3), as it was at R² = 0.265 with 1,000 observations "
              f"(concentration {fm(w['conc_pop'], 0)}); no design lies between a concentration of 500 and 1,000 at d = 2, so the boundary for the function is "
              "somewhere in that range. (2) The elasticity error of P was the lowest of all estimates at every sample size of Phase 26 (concentration 250 and "
              "more) and at π = 0.25, 0.4 and 0.6 in Phase 27 (concentration 62.5 and more, by small margins at the last two), and not at π = 0.15 "
              "(concentration 22.5, Cragg–Donald "
              f"{fm(c[(0.15, 2, 1000)]['cd_lin'], 1) if (0.15, 2, 1000) in c else '–'}).",
              "",
              "The same F on the basis means different conventional strengths at different K: the paper's F divides the concentration parameter by K − 1 "
              "(7 to 34 here), so it should be reported with the R², the concentration parameter or the F on the linear instruments beside it."]
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=("run", "enigh", "report"))
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    {"run": lambda: part_run(a.limit), "enigh": part_enigh, "report": part_report}[a.part]()
