"""Phase 13: a uniform confidence band for the sieve-2SLS curve of every one-regressor run of Phase 12.

    python experiments/phase13_band.py --workers 3     # resumable -> phase13/band.jsonl
    python experiments/phase13_band.py --check 6       # reproduces sieve.rel_error of runs.jsonl for a few runs
    python experiments/phase13_band.py --variant Jplus2 --workers 2   # -> phase13/band_Jplus2.jsonl
    python experiments/phase13_band.py --variant J10 --workers 2      # -> phase13/band_J10.jsonl
    python experiments/phase13_band.py --report        # -> phase13/band.md

Variants (added after the first results were read: the band at the cross-validated J covers the law in 60% of runs).
"Jplus2" undersmooths: J = min(J_cv + 2, 10). "J10" takes J = 10 in every run. Both multiply the variance by
n / (n - J) (HC1); the original (`band.jsonl`) is HC0 and was left as it was.

For each one-regressor run of Phase 12 the data are drawn again from the run's seed, the sieve-2SLS curve of
Phase 12 is computed again (`symiv.baselines.fit_sieve_iv` with the run's criterion: cubic B-splines in log x, the
instruments of the criterion, the dimension J chosen by the cross-validated moment criterion), and a 95% uniform
(sup-t) band is built for it on a grid of x, in the manner of Chen and Christensen (2018): heteroskedasticity-robust
sandwich variance of the sieve coefficients, pointwise standard errors, and the critical value from Gaussian draws
of the coefficients. J is the cross-validated one and is treated as fixed: there is no undersmoothing and no
correction for the choice of J, so the band is centred on the sieve's pseudo-truth and need not cover the law at
its nominal rate. The band is compared with the law and with the formulas selected by arms c and a of Phase 12.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
import zlib  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import phase12  # noqa: E402,F401  (registers the random laws)
from phase4 import default_criterion  # noqa: E402
from phase12 import ARMS_FILE, key, read  # noqa: E402

from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase13"
OUT = OUT_DIR / "band.jsonl"
REPORT = OUT_DIR / "band.md"

GRID_POINTS = 100
GRID_Q = (0.05, 0.95)
DRAWS = 2000
LEVEL = 0.95
Z_POINT = 1.959963984540054
BAND_SEED = 20261213
WITHIN = 0.2
WEAK_DESIGNS = ("D5",)
VARIANTS = {"cv": OUT, "Jplus2": OUT_DIR / "band_Jplus2.jsonl", "J10": OUT_DIR / "band_J10.jsonl"}
J_MAX = 10
IDS = ("grid", "design", "law", "n", "seed")
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def draw_rng(r: dict) -> np.random.Generator:
    """The generator of the Gaussian draws of a run: a function of BAND_SEED and of the run's identity only."""
    return np.random.default_rng([BAND_SEED, zlib.crc32(f"{r['grid']}|{r['design']}|{r['law']}".encode()), int(r["seed"])])


def sieve_band(s, r: dict, variant: str = "cv") -> dict:
    X, y = s.X, s.y
    crit = default_criterion(s)
    curve = fit_sieve_iv(X, y, crit)  # the call of Phase 12 (phase4.run): default grid of J, 5 folds, seed 0
    J_cv = curve.J
    if variant != "cv":
        J = min(J_cv + 2, J_MAX) if variant == "Jplus2" else J_MAX
        if J > crit.K:
            raise ValueError(f"J = {J} exceeds the number of instruments K = {crit.K}")
        curve = fit_sieve_iv(X, y, crit, J=J)
    A = crit.A
    Psi = curve.basis.transform(np.log(X))
    resid = y - Psi @ curve.beta
    M = A.T @ Psi  # K x J; beta = argmin ||A'y - M beta||^2
    bread = np.linalg.pinv(M.T @ M)
    Omega = (A * resid[:, None] ** 2).T @ A  # variance of the moments A'u, robust to heteroskedasticity (HC0)
    V = bread @ M.T @ Omega @ M @ bread  # sandwich variance of beta
    V = (V + V.T) / 2
    if variant != "cv":
        V = V * len(y) / (len(y) - curve.J)  # HC1

    x = np.linspace(*np.quantile(X[:, 0], GRID_Q), GRID_POINTS)
    G = x[:, None]
    P = curve.basis.transform(np.log(G))
    fit = P @ curve.beta
    se = np.sqrt(np.einsum("ij,jk,ik->i", P, V, P).clip(0.0))
    w, U = np.linalg.eigh(V)
    root = U * np.sqrt(w.clip(0.0))
    Zb = draw_rng(r).standard_normal((DRAWS, len(w))) @ root.T  # draws of beta_hat - beta
    crit_value = float(np.quantile(np.max(np.abs(Zb @ P.T) / se, axis=1), LEVEL))
    return dict(curve=curve, crit=crit, J_cv=J_cv, G=G, fit=fit, se=se, c=crit_value, cond=float(np.linalg.cond(M)),
                rel_error=float(np.sqrt(np.mean((curve(X) - s.f0) ** 2)) / s.f0.std()))


def work(r: dict, variant: str = "cv") -> dict:
    warnings.filterwarnings("ignore")
    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    b = sieve_band(s, r, variant)
    G, fit, se, c = b["G"], b["fit"], b["se"], b["c"]
    f0 = s.law(G)
    sd_f0, sd_y = float(s.f0.std()), float(s.y.std())
    half = c * se
    out = {k: r[k] for k in IDS}
    stored = (r.get("sieve") or {})
    out.update(J=int(b["curve"].J), K=int(b["crit"].K), crit=c, cond=b["cond"], sd_f0=sd_f0, sd_y=sd_y,
               sieve_rel_error=b["rel_error"], sieve_rel_error_phase12=stored.get("rel_error"), J_phase12=stored.get("J"),
               f0_in_uniform=bool(np.all(np.abs(fit - f0) <= half)),
               f0_share_uniform=float(np.mean(np.abs(fit - f0) <= half)),
               f0_share_pointwise=float(np.mean(np.abs(fit - f0) <= Z_POINT * se)),
               half_mean_sdy=float(half.mean() / sd_y), half_max_sdy=float(half.max() / sd_y),
               half_mean_sdf0=float(half.mean() / sd_f0), half_max_sdf0=float(half.max() / sd_f0),
               point_half_mean_sdf0=float(Z_POINT * se.mean() / sd_f0),
               sieve_rms_sdf0=float(np.sqrt(np.mean((fit - f0) ** 2)) / sd_f0),
               sieve_rms_sdy=float(np.sqrt(np.mean((fit - f0) ** 2)) / sd_y),
               verdict=r["diagnostic"]["verdict"], diagnostic_arm=r["diagnostic"]["arm"],
               first_stage_F=r["diagnostic"]["first_stage_F"],
               strength="weak" if r["design"] in WEAK_DESIGNS else "strong",
               undersmoothing=variant != "cv", J_treated_as_fixed=True, arms={})
    if variant != "cv":
        out.update(variant=variant, J_cv=int(b["J_cv"]), variance="HC1")
    for arm in ("c", "a"):
        sel = r["arms"].get(arm)
        if sel is None:
            continue
        fh = parametrize(sel["expr"], 1)(G)
        ok = np.isfinite(fh)
        inside = ok & (np.abs(np.where(ok, fh, 0.0) - fit) <= half)
        out["arms"][arm] = dict(expr=sel["expr"], recovered=bool(sel["recovered"]), rel_error=sel["rel_error"],
                                finite=bool(ok.all()), in_uniform=bool(inside.all()), share_uniform=float(inside.mean()),
                                share_pointwise=float(np.mean(ok & (np.abs(np.where(ok, fh, 0.0) - fit) <= Z_POINT * se))),
                                rms_sdf0=float(np.sqrt(np.mean((fh - f0) ** 2)) / sd_f0) if ok.all() else None,
                                rms_sdy=float(np.sqrt(np.mean((fh - f0) ** 2)) / sd_y) if ok.all() else None)
    return out


def _safe(r: dict, variant: str = "cv") -> dict:
    try:
        return work(r, variant)
    except Exception:
        return {k: r[k] for k in IDS} | {"error": traceback.format_exc()}


def rows_in() -> list[dict]:
    rows = [r for r in read(ARMS_FILE) if "error" not in r and r["d"] == 1 and "c" in r["arms"]]
    return list({key(r): r for r in rows}.values())


def run(workers: int, limit: int | None, variant: str = "cv") -> None:
    OUT_DIR.mkdir(exist_ok=True)
    OUT = VARIANTS[variant]
    done = {key(r) for r in read(OUT) if "error" not in r}
    todo = [r for r in rows_in() if key(r) not in done][:limit]
    print(f"{len(todo)} runs to do ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool, OUT.open("a") as f:
        for i, fut in enumerate(as_completed([pool.submit(_safe, r, variant) for r in todo]), 1):
            out = fut.result()
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 50 == 0 or i == len(todo) or "error" in out:
                print(f"[{i}/{len(todo)}] {time.time() - t0:6.0f}s{' ERROR ' + out['error'].strip().splitlines()[-1] if 'error' in out else ''}", flush=True)
    print("band done", flush=True)


def check(k: int) -> None:
    """The sieve of a few runs (spread over the file) against the error and the J stored by Phase 12."""
    warnings.filterwarnings("ignore")
    rows = rows_in()
    for r in rows[:: max(1, len(rows) // k)][:k]:
        t = time.time()
        s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
        b = sieve_band(s, r)
        st = r.get("sieve") or {}
        print(f"{r['grid']:6s} {r['design']} {r['law']:11s} seed={r['seed']}  J {b['curve'].J} (stored {st.get('J')})  "
              f"rel_error {b['rel_error']:.12f} (stored {st.get('rel_error'):.12f})  diff {abs(b['rel_error'] - st.get('rel_error')):.1e}  "
              f"crit {b['c']:.3f}  {time.time() - t:.2f}s", flush=True)


# ------------------------------------------------------------------ report


def cnt(xs) -> str:
    xs = [bool(x) for x in xs]
    return f"{sum(xs)}/{len(xs)} ({100 * sum(xs) / len(xs):.1f}%)" if xs else "–"


def med(xs) -> str:
    xs = [np.inf if x is None or not np.isfinite(x) else x for x in xs]
    if not xs:
        return "–"
    v = float(np.median(xs))
    return "inf" if not np.isfinite(v) else f"{v:.3f}"


def mean(xs) -> str:
    xs = list(xs)
    return f"{100 * float(np.mean(xs)):.1f}%" if xs else "–"


def report() -> None:
    allrows = read(OUT)
    errors = [r for r in allrows if "error" in r]
    rows = list({key(r): r for r in allrows if "error" not in r}.values())
    designs = sorted({r["design"] for r in rows})
    groups = [("All", rows)] + [(f"Design {d}", [r for r in rows if r["design"] == d]) for d in designs] \
        + [(f"Grid {g}", [r for r in rows if r["grid"] == g]) for g in ("fresh", "held", "random")] \
        + [("Strong instruments (all but D5)", [r for r in rows if r["strength"] == "strong"]),
           ("Weak instrument (D5)", [r for r in rows if r["strength"] == "weak"])]
    groups = [(n, rs) for n, rs in groups if rs]
    out: list[str] = []
    w = out.append
    dev = [abs(r["sieve_rel_error"] - r["sieve_rel_error_phase12"]) for r in rows if r["sieve_rel_error_phase12"] is not None]
    sameJ = sum(r["J"] == r["J_phase12"] for r in rows if r["J_phase12"] is not None)

    w("# Phase 13: a uniform confidence band for the sieve-2SLS curve, against the law and the selected formula\n")
    w(f"{len(rows)} one-regressor runs of Phase 12 ({len(errors)} errors). Written by `experiments/phase13_band.py --report` from `phase13/band.jsonl`.\n")
    w("## What was computed\n")
    w("- Data: each run's sample drawn again by `symiv.dgp.simulate` with the run's design, law, seed and n = 2,000.")
    w("- Estimate: the sieve 2SLS of Phase 12, by the same call (`fit_sieve_iv(X, y, default_criterion(sample))`): J cubic B-splines in log x "
      "with knots at quantiles, the instruments of the run's criterion (the orthonormalised matrix A, K columns), "
      "beta = argmin ||A'(y − Psi beta)||², J chosen in 4–10 (J ≤ K) by the moment criterion on 5 held-out folds (fold seed 0).")
    w(f"- Check: the in-sample error of the curve, RMS(f_hat − f0)/sd(f0), computed again, differs from `sieve.rel_error` of `phase12/runs.jsonl` by at most "
      f"{max(dev):.1e} over the {len(dev)} runs (median {float(np.median(dev)):.1e}); J equals the stored J in {sameJ}/{len(dev)} runs.")
    w("- Variance: Var(beta) = (M'M)⁻¹ M' Ω M (M'M)⁻¹ with M = A'Psi and Ω = A' diag(û²) A, û = y − Psi beta "
      "(heteroskedasticity-robust, HC0, no degrees-of-freedom correction). Pointwise standard error s(x) = sqrt(psi(x)' Var(beta) psi(x)).")
    w(f"- Grid: {GRID_POINTS} points equally spaced in x (not in log x) between the {int(100 * GRID_Q[0])}th and {int(100 * GRID_Q[1])}th sample percentiles of x.")
    w(f"- Uniform band: f_hat(x) ± c·s(x), c = the {LEVEL} quantile over {DRAWS} draws Z ~ N(0, Var(beta)) of max over the grid of |psi(x)'Z|/s(x) "
      "(the sup-t construction of Chen and Christensen 2018). Pointwise band: f_hat(x) ± 1.96·s(x).")
    w(f"- Draws: `numpy.random.default_rng([{BAND_SEED}, crc32('grid|design|law'), seed])`, so a run's draws depend only on its identity.")
    w("- J is the cross-validated J and is treated as fixed: no undersmoothing, no bias correction, no allowance for the choice of J. "
      "The band is therefore a band for the sieve's pseudo-truth at that J; its coverage of the law is not guaranteed at 95%.")
    w("- Scale: half-widths and RMS errors are divided by sd(f0(X)) in the sample, the scale of `rel_error` in Phase 12 "
      "(`band.jsonl` also holds them divided by sd(y)). RMS errors in this report are on the grid above, not on the sample points.")
    w("- \"Covers\" / \"inside\": at every one of the grid points. A formula that is not finite at a grid point is outside there.")
    w(f"- \"Within {WITHIN} sd\": the selected formula's `rel_error` stored by Phase 12 (RMS(f_hat − f0)/sd(f0) on the sample points) is below {WITHIN}, "
      "the definition of the column of `phase12_tables.py`.")
    w("- The selected formulas are those of `phase12/arms.jsonl` with their fitted constants: arm c (plain front + templates, the method) and arm a (the four sources). "
      "The verdict is that of the identification report of arm c.")
    w("- Strong / weak instruments: D5 is the weak-instrument design; every other design counts as strong.\n")

    w("## 1. Coverage of the law by the 95% uniform band\n")
    w("| Runs | n | Uniform band covers f0 on the whole grid | Mean share of grid points covered, uniform | Mean share of grid points covered, pointwise | Median critical value | Median J |")
    w("|---|---|---|---|---|---|---|")
    for name, rs in groups:
        w(f"| {name} | {len(rs)} | {cnt(r['f0_in_uniform'] for r in rs)} | {mean(r['f0_share_uniform'] for r in rs)} | "
          f"{mean(r['f0_share_pointwise'] for r in rs)} | {med([r['crit'] for r in rs])} | {med([r['J'] for r in rs])} |")
    w("")
    w("Coverage by the cross-validated J:\n")
    w("| J | n | Uniform band covers f0 on the whole grid |")
    w("|---|---|---|")
    for j in sorted({r["J"] for r in rows}):
        rs = [r for r in rows if r["J"] == j]
        w(f"| {j} | {len(rs)} | {cnt(r['f0_in_uniform'] for r in rs)} |")
    w("")

    w("## 2. Width of the band and errors on the grid, in units of sd(f0)\n")
    w("| Runs | n | Median mean half-width, uniform | Median max half-width, uniform | Median mean half-width, pointwise | Median RMS error, sieve | Median RMS error, formula of arm c | Median RMS error, formula of arm a |")
    w("|---|---|---|---|---|---|---|---|")
    for name, rs in groups:
        w(f"| {name} | {len(rs)} | {med([r['half_mean_sdf0'] for r in rs])} | {med([r['half_max_sdf0'] for r in rs])} | {med([r['point_half_mean_sdf0'] for r in rs])} | "
          f"{med([r['sieve_rms_sdf0'] for r in rs])} | {med([r['arms']['c']['rms_sdf0'] for r in rs])} | {med([r['arms']['a']['rms_sdf0'] for r in rs if 'a' in r['arms']])} |")
    w("")
    w("The same in units of sd(y):\n")
    w("| Runs | n | Median mean half-width, uniform | Median max half-width, uniform | Median RMS error, sieve | Median RMS error, formula of arm c |")
    w("|---|---|---|---|---|---|")
    for name, rs in groups:
        w(f"| {name} | {len(rs)} | {med([r['half_mean_sdy'] for r in rs])} | {med([r['half_max_sdy'] for r in rs])} | "
          f"{med([r['sieve_rms_sdy'] for r in rs])} | {med([r['arms']['c']['rms_sdy'] for r in rs])} |")
    w("")

    def inside_table(arm):
        w("| Runs | n | Formula inside the uniform band on the whole grid | Mean share of grid points inside | Form recovered | Within 0.2 sd of f0 |")
        w("|---|---|---|---|---|---|")
        for name, rs in groups:
            sel = [r["arms"][arm] for r in rs if arm in r["arms"]]
            w(f"| {name} | {len(sel)} | {cnt(s['in_uniform'] for s in sel)} | {mean(s['share_uniform'] for s in sel)} | "
              f"{cnt(s['recovered'] for s in sel)} | {cnt(s['rel_error'] < WITHIN for s in sel)} |")
        w("")

    def two_by_two(arm, vgroups):
        w("| Runs | n | Inside, within 0.2 sd | Inside, not within | Outside, within 0.2 sd | Outside, not within | Within 0.2 sd among inside | Within 0.2 sd among outside | Within 0.2 sd, all |")
        w("|---|---|---|---|---|---|---|---|---|")
        for name, rs in vgroups:
            sel = [r["arms"][arm] for r in rs if arm in r["arms"]]
            if not sel:
                continue
            i = [s["in_uniform"] for s in sel]
            g = [s["rel_error"] < WITHIN for s in sel]
            n = len(sel)
            cell = lambda a, b: f"{sum(1 for x, y in zip(i, g) if x == a and y == b)} ({100 * sum(1 for x, y in zip(i, g) if x == a and y == b) / n:.1f}%)"  # noqa: E731
            w(f"| {name} | {n} | {cell(True, True)} | {cell(True, False)} | {cell(False, True)} | {cell(False, False)} | "
              f"{cnt(y for x, y in zip(i, g) if x)} | {cnt(y for x, y in zip(i, g) if not x)} | {cnt(g)} |")
        w("")

    vg = [("All", rows)] + [(f"Verdict {VERDICT[v]}", [r for r in rows if r["verdict"] == v]) for v in VERDICT]
    vg += [(f"Strong instruments, verdict {VERDICT[v]}", [r for r in rows if r["verdict"] == v and r["strength"] == "strong"]) for v in VERDICT]
    vg = [("All", rows), ("Strong instruments", [r for r in rows if r["strength"] == "strong"]),
          ("Weak instrument (D5)", [r for r in rows if r["strength"] == "weak"])] + vg[1:]

    w("## 3. The formula selected by the method (arm c) and the band\n")
    inside_table("c")
    w("### Inside the band × within 0.2 sd of the law, overall and by verdict of the identification report\n")
    w("Percentages in the four cells are of the row's runs.\n")
    two_by_two("c", vg)
    w("### The same with the form recovered in place of within 0.2 sd\n")
    w("| Runs | n | Inside, recovered | Inside, not recovered | Outside, recovered | Outside, not recovered |")
    w("|---|---|---|---|---|---|")
    for name, rs in vg[:1] + vg[3:6]:
        sel = [r["arms"]["c"] for r in rs]
        if sel:
            c4 = lambda a, b: f"{sum(1 for s in sel if s['in_uniform'] == a and s['recovered'] == b)} ({100 * sum(1 for s in sel if s['in_uniform'] == a and s['recovered'] == b) / len(sel):.1f}%)"  # noqa: E731
            w(f"| {name} | {len(sel)} | {c4(True, True)} | {c4(True, False)} | {c4(False, True)} | {c4(False, False)} |")
    w("")

    w("## 4. The formula selected from the four sources (arm a) and the band\n")
    w("The verdict in the rows is that of arm c's report (no report was computed for arm a).\n")
    two_by_two("a", vg[:1] + vg[1:3] + vg[3:6])
    variants_section(w)
    REPORT.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"wrote {REPORT} ({len(rows)} runs)")


def variants_section(w) -> None:
    data = {v: list({key(r): r for r in read(f) if "error" not in r}.values()) for v, f in VARIANTS.items() if f.exists()}
    if len(data) < 2:
        return
    label = {"cv": "Original: cross-validated J, HC0", "Jplus2": "J = min(J_cv + 2, 10), HC1", "J10": "J = 10, HC1"}
    w("## 5. The band at a larger J\n")
    w("Added after the tables above were read. The band is built in the same way (same grid, same draws) with a sieve of larger dimension: "
      "J = min(J_cv + 2, 10), where J_cv is the cross-validated J, and J = 10 in every run. In these two variants the variance is multiplied by "
      "n/(n − J) (HC1; at n = 2,000 and J ≤ 10 this widens the band by at most 0.25%); the original is as in sections 1–4 (HC0). "
      "J is still treated as fixed. \"Inside\" is the formula of arm c inside the uniform band on the whole grid; half-widths and errors in units of sd(f0), on the grid.\n")
    w("| Band | n | Median J | Covers f0: all | strong | weak (D5) | fresh | held | random | Median mean half-width | Median RMS error, sieve | Formula inside: all | Formula inside, among formulas within 0.2 sd |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for v, rs in data.items():
        cov = lambda sub: cnt(r["f0_in_uniform"] for r in sub)  # noqa: E731
        w(f"| {label[v]} | {len(rs)} | {med([r['J'] for r in rs])} | {cov(rs)} | {cov([r for r in rs if r['strength'] == 'strong'])} | {cov([r for r in rs if r['strength'] == 'weak'])} | "
          + " | ".join(cov([r for r in rs if r["grid"] == g]) for g in ("fresh", "held", "random"))
          + f" | {med([r['half_mean_sdf0'] for r in rs])} | {med([r['sieve_rms_sdf0'] for r in rs])} | {cnt(r['arms']['c']['in_uniform'] for r in rs)} | "
          f"{cnt(r['arms']['c']['in_uniform'] for r in rs if r['arms']['c']['rel_error'] < WITHIN)} |")
    w("")
    w("Strong instruments only (all designs but D5):\n")
    w("| Band | n | Formula inside | Within 0.2 sd among inside | Within 0.2 sd among outside | Mean share of grid points where the pointwise band covers f0 |")
    w("|---|---|---|---|---|---|")
    for v, rs in data.items():
        st = [r for r in rs if r["strength"] == "strong"]
        w(f"| {label[v]} | {len(st)} | {cnt(r['arms']['c']['in_uniform'] for r in st)} | {cnt(r['arms']['c']['rel_error'] < WITHIN for r in st if r['arms']['c']['in_uniform'])} | "
          f"{cnt(r['arms']['c']['rel_error'] < WITHIN for r in st if not r['arms']['c']['in_uniform'])} | {mean(r['f0_share_pointwise'] for r in st)} |")
    w("")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--check", type=int, default=0)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--variant", choices=list(VARIANTS), default="cv")
    args = parser.parse_args()
    if args.report:
        report()
    elif args.check:
        check(args.check)
    else:
        run(args.workers, args.limit, args.variant)
