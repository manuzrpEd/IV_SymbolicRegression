"""Phase 20, part 8: uncertainty summaries for the share and the elasticity of food at home at median expenditure.

    python experiments/phase20_uncertainty.py --part run --workers 2     # resumable -> phase20/uncertainty.jsonl
    python experiments/phase20_uncertainty.py --part report               # -> phase20/uncertainty.md
    (--only alt env:S0 ... restricts the units by prefix; --boot N: a trial with N replications, stored apart)

NOT PRE-SPECIFIED: the functionals of phase17_enigh.py had been seen. Fixed here before any run: the summaries,
the estimators, the resampling and its seeds.

For the eight cells of phase17_enigh.py (all households and the compositions of two, three and four members;
unweighted U and with the expansion factors W), and for the two functionals of Table "enigh-use" of the paper, the
share at the median of expenditure and the elasticity 1 + f'/f there, four summaries side by side (ChatGPT M14,
M21):

 (a) sampling uncertainty within the selected form: the bootstrap over sampling units of phase17 (2.5th and 97.5th
     percentiles; read from phase17/enigh_use.json). Conditional on the form.
 (b) variation across the non-rejected forms, each at one representative fit, its S minimizer: the range of
     phase17 (read from the same file).
 (c) the range over ALL accepted constants of all non-rejected forms: for each form of the set, the minimum and
     maximum of the functional over the constants in the cube [-10, 10]^p whose Anderson-Rubin statistic, with the
     guards of the report, is at most the critical value; then the union over the forms. Computed with
     `symiv.envelope` through the adapter `envelope_range` below, which is the only place that knows that module's
     interface (accepted_starts, functional_range, value_at, elasticity_at, report_guards, ar_objective). The
     module returns an inner approximation with flags (an end at the bound of the cube; an end on which its two
     computations disagree); the flags are carried to the report. If the module is missing or its interface has
     changed the unit records the error and the report says "not available".
     The statistic is the report's: criterion of the cell (weighted moments under W), clustered by sampling unit,
     envelope 3 max|y|, the residual cap computed from the form's two-step GMM fit as `identification_report`
     does (n_starts 4 for the selected form and 2 for the others, seed 0). The unit checks that the statistic at
     the saved S minimizer equals the saved S and records the difference.
 (d) the alternative estimators with their own bootstrap intervals by the same resampling as (a): the
     cross-validated sieve 2SLS (`symiv.baselines.fit_sieve_iv`), the penalized sieve
     (`phase14.fit_penalized_sieve`) and the control-function spline (`phase17.fit_cf_spline`; consistent only
     under the control-function condition). Each replication draws the sampling units with replacement with the
     generator and seed of phase17's bootstrap of the same cell (20261208 + 10 * sample index + weighting index),
     so replication b here is the resample b of (a); it rebuilds the instruments, repeats the cross-validation of
     the estimator, and recomputes the quantiles. Percentile intervals, 200 replications. Under W the sieves use
     the weighted criterion of phase17 and the control-function spline is the weighted least-squares version
     written here (`cf_spline`; with unit weights it is phase17.fit_cf_spline). These intervals describe the
     sampling variability of each estimator, tuning included; the sieve estimators are biased by regularization
     and their intervals are not confidence intervals for the structural function either.

None of the four accounts for forms that the search did not propose.
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings

import numpy as np

import phase20_common as C

PATH = C.OUT / "uncertainty.jsonl"
MD = C.OUT / "uncertainty.md"
SAMPLES = ("S0", "c2k0", "c3k1", "c4k2")
P17_INDEX = {"S0": 0, "c2k0": 1, "c3k1": 2, "c4k2": 3}  # the position of the sample in phase17_enigh.samples()
FUNCS = ("share_q50", "elast_q50")
ALT = {"sieve": "sieve 2SLS (cross-validated)", "pen": "penalized sieve", "cf": "control-function spline"}
BOOT_SEED = 20261208


def units(B: int) -> list[dict]:
    tag = "" if B == 200 else f":B{B}"
    return ([dict(unit=f"alt:{k}:{wt}{tag}", sample=k, weighting=wt, B=B) for k in SAMPLES for wt in "UW"]
            + [dict(unit=f"env:{k}:{wt}", sample=k, weighting=wt) for k in SAMPLES for wt in "UW"])


def cf_spline(X: np.ndarray, y: np.ndarray, A: np.ndarray, w: np.ndarray | None, J: int = 8, Jv: int = 5):
    """phase17.fit_cf_spline with weights: the first stage of log x on the columns of A (an unweighted basis of the
    instrument space) and the regression of y on the splines are weighted least squares; the spline in the first-stage
    residual is centred at its weighted mean."""
    from symiv.baselines.npiv import _basis

    w = np.ones(len(y)) if w is None else w / w.mean()
    sw = np.sqrt(w)
    t = np.log(X)
    v = t - A @ np.linalg.lstsq(sw[:, None] * A, sw[:, None] * t, rcond=None)[0]
    bt, bv = _basis(J, 1).fit(t), _basis(Jv, 1).fit(v)
    Bt, Bv = bt.transform(t), bv.transform(v)
    Bv = Bv - np.average(Bv, axis=0, weights=w)
    D = np.column_stack([np.ones(len(y)), Bt, Bv])
    beta = np.linalg.lstsq(sw[:, None] * D, sw * y, rcond=None)[0]
    b0, b = beta[0], beta[1:1 + Bt.shape[1]]
    return lambda Xn: b0 + bt.transform(np.log(Xn)) @ b


def estimates(y, X, Z, w, K_arg) -> dict:
    """The three alternative estimators on one sample; functionals at the (weighted) quantiles of that sample."""
    import phase14
    import phase17_enigh as P17
    from symiv.baselines import fit_sieve_iv
    from symiv.criteria import gmm_criterion

    base = gmm_criterion(Z, K_arg)
    crit = base if w is None else P17.weighted_criterion(Z, w, K_arg)
    q = P17.quantiles(X[:, 0], None if w is None else w / w.mean())
    curves = dict(sieve=fit_sieve_iv(X, y, crit), pen=phase14.fit_penalized_sieve(X, y, crit)[0], cf=cf_spline(X, y, base.A, w))
    return {name: P17.functionals(P17.of_curve(c), q) for name, c in curves.items()}


def alt(u: dict) -> dict:
    import phase17_enigh as P17

    s = C.enigh((u["sample"],))[u["sample"]]
    y, X, Z, psu = s["y"], s["X"], s["Z"], s["psu"]
    wt = None if u["weighting"] == "U" else s["w"]
    K_arg = P17.k_argument(len(y))
    point = estimates(y, X, Z, wt, K_arg)
    _, codes = np.unique(psu, return_inverse=True)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(codes.max() + 2))
    groups = [order[bounds[g]:bounds[g + 1]] for g in range(codes.max() + 1)]
    G = len(groups)
    seed = BOOT_SEED + 10 * P17_INDEX[u["sample"]] + "UW".index(u["weighting"])
    rng = np.random.default_rng(seed)
    draws = {name: [] for name in ALT}
    failed, t0 = 0, time.time()
    for _ in range(u["B"]):
        pick = rng.integers(0, G, G)  # the draw of phase17_enigh.bootstrap_one
        idx = np.concatenate([groups[g] for g in pick])
        try:
            e = estimates(y[idx], X[idx], Z[idx], None if wt is None else wt[idx], K_arg)
            for name in ALT:
                draws[name].append([e[name][f] for f in P17.FNAMES])
        except Exception:
            failed += 1
    out = dict(point={n: point[n] for n in ALT}, failed=failed, seed=seed, boot_seconds=time.time() - t0, interval={}, sd={}, used={})
    for name in ALT:
        F = np.array(draws[name], float)
        ok = np.all(np.isfinite(F), axis=1)
        out["used"][name] = int(ok.sum())
        out["interval"][name] = {f: [float(np.quantile(F[ok, j], 0.025)), float(np.quantile(F[ok, j], 0.975))] for j, f in enumerate(P17.FNAMES)}
        out["sd"][name] = {f: float(F[ok, j].std(ddof=1)) for j, f in enumerate(P17.FNAMES)}
    return out


def envelope_range(form, theta_min, X, y, crit, critical: float, guards: dict, q50: float, seed: int = 0) -> dict:
    """ADAPTER for `symiv.envelope`: the ranges of the share and of the elasticity at q50 over the accepted constants of
    one form. Everything that depends on that module's interface is in this function."""
    from dataclasses import asdict

    import symiv.envelope as E

    stat = E.ar_objective(form, X, y, crit, guards["envelope"], guards["cap"])
    starts = E.accepted_starts(stat, theta_min, critical, 10.0, seed=seed)
    out = dict(n_starts=len(starts.points), stat_min=float(starts.stat_min), lower_min_found=bool(starts.lower_min_found), empty=bool(starts.empty))
    for name, g in (("share_q50", E.value_at(form, q50)), ("elast_q50", E.elasticity_at(form, q50, kind="share"))):
        r = asdict(E.functional_range(stat, g, starts))
        out[name] = {k: r[k] for k in ("empty", "lo", "hi", "value_at_min", "lo_at_bound", "hi_at_bound", "lo_uncertain", "hi_uncertain", "evals")}
    return out


def env(u: dict) -> dict:
    import phase17_enigh as P17
    from symiv.envelope import report_guards
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm
    from symiv.identification import ar_statistic

    a = C.phase17()["analysis"][f"{u['sample']}|{u['weighting']}"]
    s = C.enigh((u["sample"],))[u["sample"]]
    y, X = s["y"], s["X"]
    crit = P17.criterion(s, u["weighting"])
    q50 = float(a["quantiles"][1])
    forms = []
    for m in a["set"]:
        t0 = time.time()
        start = parametrize(m["candidate"], 1)  # the expression the report was given: its two-step fit sets the cap
        fit = fit_gmm(start, X, y, crit, n_starts=4 if m["role"] == "selected" else 2, seed=0)
        guards = report_guards(y, y - start(X, fit.theta))
        form = parametrize(m["fitted"], 1)  # constants: the saved S minimizer
        S_here = float(ar_statistic(form, X, y, crit, form.values, guards["envelope"], None, guards["cap"]))
        rec = dict(fitted=m["fitted"], role=m["role"], p=form.n_constants, S_saved=m["S"], S_recomputed=S_here)
        try:
            rec.update(envelope_range(form, form.values, X, y, crit, a["critical"], guards, q50))
        except Exception as exc:
            rec["envelope_error"] = f"{type(exc).__name__}: {exc}"
        rec["seconds"] = time.time() - t0
        forms.append(rec)
    out = dict(forms=forms, critical=a["critical"], q50=q50)
    good = [f for f in forms if "envelope_error" not in f and not f["empty"]]
    for name in FUNCS:
        gg = [f for f in good if not f[name]["empty"]]
        out[name] = dict(lo=min(f[name]["lo"] for f in gg), hi=max(f[name]["hi"] for f in gg), forms=len(gg),
                         at_bound=any(f[name]["lo_at_bound"] or f[name]["hi_at_bound"] for f in gg),
                         uncertain=any(f[name]["lo_uncertain"] or f[name]["hi_uncertain"] for f in gg)) if gg else None
    return out


def task(u: dict) -> dict:
    return alt(u) if u["unit"].startswith("alt") else env(u)


def report() -> None:
    rows = C.records(PATH)
    p17 = C.phase17()
    L: list[str] = []
    w = L.append
    w("# Phase 20: uncertainty summaries for the share and the elasticity of food at home at median expenditure (not pre-specified)\n")
    w("Written by `experiments/phase20_uncertainty.py`, whose docstring defines the four summaries. (a) bootstrap over sampling units within the selected form; "
      "(b) range over the non-rejected forms at their S minimizers; (c) range over all accepted constants of all non-rejected forms (an inner approximation; "
      "\"B\": an end is at the bound of the parameter cube; \"?\": the two computations of an end disagree); (d) alternative estimators with percentile intervals "
      "from the same resamples as (a). None accounts for forms that the search did not propose; (a) is conditional on the selected form.\n")
    for name, title in (("share_q50", "Share at median expenditure"), ("elast_q50", "Expenditure elasticity at median expenditure")):
        w(f"## {title}\n")
        w("| Sample | Weighting | Verdict | Selected | (a) within the form | Forms | (b) across forms | (c) all accepted constants | (d) sieve | penalized sieve | control-function spline | "
          "Hull of (a)–(c) | Hull of (a)–(d) |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for k in SAMPLES:
            for wt in "UW":
                a, b = p17["analysis"].get(f"{k}|{wt}"), p17["bootstrap"].get(f"{k}|{wt}")
                if not a:
                    continue
                sel = a["selected"]["functionals"][name]
                lo, hi = [sel], [sel]
                ia = f"[{b['interval'][name][0]:.3f}, {b['interval'][name][1]:.3f}]" if b else "–"
                if b:
                    lo.append(b["interval"][name][0]), hi.append(b["interval"][name][1])
                rg = a["set_range"]
                ib = f"{rg[name][0]:.3f} to {rg[name][1]:.3f}" if rg else "–"
                if rg:
                    lo.append(rg[name][0]), hi.append(rg[name][1])
                e = rows.get(f"env:{k}:{wt}")
                if e and e.get(name):
                    c = e[name]
                    ic = f"{c['lo']:.3f} to {c['hi']:.3f}" + (" B" if c["at_bound"] else "") + (" ?" if c["uncertain"] else "") + (f" ({c['forms']} of {len(a['set'])} forms)" if c["forms"] != len(a["set"]) else "")
                    lo.append(c["lo"]), hi.append(c["hi"])
                else:
                    ic = "not available" if e else "not run"
                hull3 = f"{min(lo):.3f} to {max(hi):.3f}"
                d = rows.get(f"alt:{k}:{wt}")
                cells = []
                for est in ALT:
                    if d:
                        cells.append(f"{d['point'][est][name]:.3f} [{d['interval'][est][name][0]:.3f}, {d['interval'][est][name][1]:.3f}]")
                        lo.append(d["interval"][est][name][0]), hi.append(d["interval"][est][name][1])
                    else:
                        cells.append("not run")
                tag = " (rejected by its S test)" if a["verdict"] == "rejected" else ""
                w(f"| {k}: {C.LABEL[k]} | {wt} | {a['amended_verdict']} | {sel:.3f}{tag} | {ia} | {len(a['set'])} | {ib} | {ic} | " + " | ".join(cells)
                  + f" | {hull3} | {min(lo):.3f} to {max(hi):.3f} |")
        w("")
    envs = {k: r for k, r in rows.items() if k.startswith("env:")}
    if envs:
        w("## (c) by form\n")
        w("| Cell | Form at its S minimizer | Constants | S saved | S recomputed | Accepted starts | Share: range | Elasticity: range | Seconds |")
        w("|---|---|---|---|---|---|---|---|---|")
        for k, r in envs.items():
            for f in r["forms"]:
                if "envelope_error" in f:
                    w(f"| {k[4:]} | {C.short(f['fitted'])} | {f['p']} | {f['S_saved']:.2f} | {f['S_recomputed']:.2f} | – | not available: {f['envelope_error'][:80]} | | {f['seconds']:.0f} |")
                    continue
                cell = lambda n: ("empty" if f[n]["empty"] else f"{f[n]['lo']:.3f} to {f[n]['hi']:.3f}" + (" B" if f[n]["lo_at_bound"] or f[n]["hi_at_bound"] else "")  # noqa: E731
                                  + (" ?" if f[n]["lo_uncertain"] or f[n]["hi_uncertain"] else ""))
                w(f"| {k[4:]} | {C.short(f['fitted'])} | {f['p']} | {f['S_saved']:.2f} | {f['S_recomputed']:.2f} | {f['n_starts']} | {cell('share_q50')} | {cell('elast_q50')} | {f['seconds']:.0f} |")
        w("")
    alts = {k: r for k, r in rows.items() if k.startswith("alt:") and k.count(":") == 2}
    if alts:
        w("## (d) replications\n")
        for k, r in alts.items():
            w(f"- {k[4:]}: used " + ", ".join(f"{ALT[e]} {r['used'][e]}" for e in ALT) + f" of {r['B']}; {r['failed']} failed; {r['seconds']:.0f} s.")
        w("")
    w("## Timings\n")
    w("; ".join(f"{k}: {r['seconds']:.0f} s" for k, r in rows.items()) + ".")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", nargs="+", default=None)
    parser.add_argument("--boot", type=int, default=200)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    if args.part == "run":
        us = [u for u in units(args.boot) if not args.only or any(u["unit"].startswith(p) for p in args.only)]
        C.run_units(us, task, PATH, args.workers, args.limit)
    else:
        report()


if __name__ == "__main__":
    main()
