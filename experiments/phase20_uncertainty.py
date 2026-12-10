"""Phase 20, part 8: uncertainty summaries for the share and the elasticity of food at home at median expenditure.

    python experiments/phase20_uncertainty.py --part run --workers 2     # resumable -> phase20/uncertainty.jsonl
    python experiments/phase20_uncertainty.py --part report               # -> phase20/uncertainty.md
    (--only alt env:S0 envp sievej ... restricts the units by prefix; --boot N: a trial with N replications, stored
     apart; --limit N runs the first N units not yet done)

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

Added after the first report had been read (the two additions below were not in the list fixed above):

 Pooled set (units envp:<i>:...). Summary (c) for the eight non-rejected forms of the pooled five-search analysis
     of `phase20_stability.py` (unit analyse:pooled; all households, unweighted): the same statistic, guards, cube
     and module as (c) above. One form on all households takes from minutes to an hour under load, so the
     computation of a form is cut into five resumable units: "starts" (the guards, the check of the saved S and
     `accepted_starts`, whose points are stored in the record) and one unit for each end of each functional
     (`functional_range` with sides = ("lo",) or ("hi",) from the stored starts). The ends are the same
     computation as in one call with both sides. The numerical-uncertainty flag differs in one respect: the module
     sets its tolerance from the width of the range it has, and a one-sided call knows the other end only from the
     starts, so its count of agreeing starts uses a tolerance that is at most that of the two-sided call. The
     report recomputes the comparison of the two computations of an end (multistart against continuation) with the
     final width and keeps the module's count of agreeing starts: the flag is raised at least as often as the
     two-sided call would raise it.
 Sieve by dimension (units sievej:<cell>). The sieve 2SLS of (d) chooses its number of splines J in 4..10 by
     cross-validation, on the sample and again on every resample. For each cell: the functionals and the
     cross-validation loss at every J on the sample, the J chosen, and over the same 200 resamples as (d) the J
     chosen on each and the elasticity at the median (the percentile interval must equal that of (d); the report
     checks it). This explains a point estimate that lies outside its own percentile interval.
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


STABILITY = C.OUT / "stability.jsonl"
SIDES = [(f, side) for f in FUNCS for side in ("lo", "hi")]


def pooled_analysis() -> dict | None:
    r = C.records(STABILITY).get("analyse:pooled")
    return r["analysis"] if r else None


def pooled_units() -> list[dict]:
    """Five units per non-rejected form of the pooled five-search set, in the order of the set: starts, then each end."""
    a = pooled_analysis()
    out = []
    for i in range(len(a["set"]) if a else 0):
        out.append(dict(unit=f"envp:{i}:starts", index=i, stage="starts"))
        out += [dict(unit=f"envp:{i}:{f}:{side}", index=i, stage="side", functional=f, side=side) for f, side in SIDES]
    return out


def units(B: int) -> list[dict]:
    tag = "" if B == 200 else f":B{B}"
    return ([dict(unit=f"alt:{k}:{wt}{tag}", sample=k, weighting=wt, B=B) for k in SAMPLES for wt in "UW"]
            + [dict(unit=f"env:{k}:{wt}", sample=k, weighting=wt) for k in SAMPLES for wt in "UW"]
            + pooled_units()
            + [dict(unit=f"sievej:{k}:{wt}{tag}", sample=k, weighting=wt, B=B) for k in SAMPLES for wt in "UW"])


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


def envelope_starts(form, theta_min, X, y, crit, critical: float, guards: dict, seed: int = 0) -> dict:
    """ADAPTER for `symiv.envelope.accepted_starts`: the accepted starting points of one form, as plain lists."""
    import symiv.envelope as E

    stat = E.ar_objective(form, X, y, crit, guards["envelope"], guards["cap"])
    st = E.accepted_starts(stat, theta_min, critical, 10.0, seed=seed)
    return dict(p=int(st.p), critical=float(st.critical), bound=float(st.bound), theta_min=[float(v) for v in st.theta_min], stat_min=float(st.stat_min),
                points=[[float(v) for v in x] for x in st.points], kinds=list(st.kinds), n_random=int(st.n_random), n_random_finite=int(st.n_random_finite),
                n_random_accepted=int(st.n_random_accepted), lower_min_found=bool(st.lower_min_found), evals=int(st.evals))


def envelope_side(form, X, y, crit, guards: dict, starts: dict, functional: str, side: str, q50: float) -> dict:
    """ADAPTER for `symiv.envelope.functional_range` on one side, from stored starts (`envelope_starts`)."""
    import symiv.envelope as E

    stat = E.ar_objective(form, X, y, crit, guards["envelope"], guards["cap"])
    st = E.Starts(starts["p"], starts["critical"], starts["bound"], np.array(starts["theta_min"], float), starts["stat_min"],
                  [np.array(x, float) for x in starts["points"]], list(starts["kinds"]), starts["n_random"], starts["n_random_finite"],
                  starts["n_random_accepted"], starts["lower_min_found"], starts["evals"])
    g = E.value_at(form, q50) if functional == "share_q50" else E.elasticity_at(form, q50, kind="share")
    r = E.functional_range(stat, g, st, sides=(side,))
    if r.empty:
        return dict(empty=True)
    return dict(empty=False, value=float(getattr(r, side)), theta=list(getattr(r, f"theta_{side}")), at_bound=bool(getattr(r, f"{side}_at_bound")),
                uncertain_one_sided=bool(getattr(r, f"{side}_uncertain")), by=dict(getattr(r, f"{side}_by")), agree=int(getattr(r, f"{side}_agree")),
                other_end_from_starts=float(r.hi if side == "lo" else r.lo), value_at_min=float(r.value_at_min), n_starts=int(r.n_starts),
                evals=int(r.evals - starts["evals"]))


def envp(u: dict) -> dict:
    """One unit of summary (c) for a form of the pooled five-search set (module docstring)."""
    import phase17_enigh as P17
    from symiv.envelope import report_guards
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm
    from symiv.identification import ar_statistic

    a = pooled_analysis()
    m = a["set"][u["index"]]
    s = C.enigh(("S0",))["S0"]
    y, X = s["y"], s["X"]
    crit = P17.criterion(s, "U")
    q50 = float(a["quantiles"][1])
    form = parametrize(m["fitted"], 1)  # constants: the saved S minimizer
    if u["stage"] == "starts":
        start = parametrize(m["candidate"], 1)  # the expression the report was given: its two-step fit sets the cap
        fit = fit_gmm(start, X, y, crit, n_starts=4 if m["role"] == "selected" else 2, seed=0)
        guards = report_guards(y, y - start(X, fit.theta))
        S_here = float(ar_statistic(form, X, y, crit, form.values, guards["envelope"], None, guards["cap"]))
        return dict(fitted=m["fitted"], role=m["role"], p=form.n_constants, S_saved=m["S"], S_recomputed=S_here, guards=guards, critical=a["critical"], q50=q50,
                    starts=envelope_starts(form, form.values, X, y, crit, a["critical"], guards))
    st = C.records(PATH).get(f"envp:{u['index']}:starts")
    if st is None:
        raise RuntimeError(f"run the unit envp:{u['index']}:starts first")
    if st["fitted"] != m["fitted"]:
        raise RuntimeError("the stored starts belong to another formula")
    return dict(fitted=m["fitted"], **envelope_side(form, X, y, crit, st["guards"], st["starts"], u["functional"], u["side"], q50))


def sievej(u: dict) -> dict:
    """The sieve 2SLS of (d) at every J on the sample, and the J chosen on the sample and on each resample of (d)."""
    import phase17_enigh as P17
    from symiv.baselines import fit_sieve_iv
    from symiv.baselines.npiv import _cv_moment_loss
    from symiv.criteria import gmm_criterion

    s = C.enigh((u["sample"],))[u["sample"]]
    y, X, Z, psu = s["y"], s["X"], s["Z"], s["psu"]
    wt = None if u["weighting"] == "U" else s["w"]
    K_arg = P17.k_argument(len(y))

    def crit_q(yb, Xb, Zb, wb):
        crit = gmm_criterion(Zb, K_arg) if wb is None else P17.weighted_criterion(Zb, wb, K_arg)
        return crit, P17.quantiles(Xb[:, 0], None if wb is None else wb / wb.mean())

    crit, q = crit_q(y, X, Z, wt)
    t = np.log(X)
    by_J = {}
    for J in range(4, 11):
        if J > crit.K:
            continue
        curve = fit_sieve_iv(X, y, crit, J=J)
        f = P17.functionals(P17.of_curve(curve), q)
        by_J[str(J)] = dict(cv=float(_cv_moment_loss(t, y, crit.A, J, 5, 0)), **{n: f[n] for n in P17.FNAMES})
    chosen = int(fit_sieve_iv(X, y, crit).J)
    _, codes = np.unique(psu, return_inverse=True)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(codes.max() + 2))
    groups = [order[bounds[g]:bounds[g + 1]] for g in range(codes.max() + 1)]
    G = len(groups)
    seed = BOOT_SEED + 10 * P17_INDEX[u["sample"]] + "UW".index(u["weighting"])
    rng = np.random.default_rng(seed)
    Js, draws, failed, t0 = [], [], 0, time.time()
    for _ in range(u["B"]):
        pick = rng.integers(0, G, G)  # the draw of `alt` and of phase17_enigh.bootstrap_one
        idx = np.concatenate([groups[g] for g in pick])
        try:
            cb, qb = crit_q(y[idx], X[idx], Z[idx], None if wt is None else wt[idx])
            curve = fit_sieve_iv(X[idx], y[idx], cb)
            f = P17.functionals(P17.of_curve(curve), qb)
            Js.append(int(curve.J))
            draws.append([f["share_q50"], f["elast_q50"]])
        except Exception:
            failed += 1
    D = np.array(draws, float)
    ok = np.all(np.isfinite(D), axis=1)
    return dict(by_J=by_J, chosen=chosen, K=int(crit.K), seed=seed, failed=failed, used=int(ok.sum()), boot_J=Js, boot_share=D[:, 0].tolist(), boot_elast=D[:, 1].tolist(),
                interval={n: [float(np.quantile(D[ok, j], 0.025)), float(np.quantile(D[ok, j], 0.975))] for j, n in enumerate(FUNCS)}, boot_seconds=time.time() - t0)


def task(u: dict) -> dict:
    kind = u["unit"].split(":")[0]
    return dict(alt=alt, env=env, envp=envp, sievej=sievej)[kind](u)


def pooled_summary(rows: dict) -> dict | None:
    """Summary (c) of the pooled five-search set from the units envp:*: per form and over the forms that are complete."""
    a = pooled_analysis()
    if not a:
        return None
    forms = []
    for i, m in enumerate(a["set"]):
        st = rows.get(f"envp:{i}:starts")
        f = dict(index=i, fitted=m["fitted"], role=m["role"], S_saved=m["S"], at_min={n: m["functionals"][n] for n in FUNCS}, starts=st, seconds=st["seconds"] if st else 0.0,
                 units_done=int(bool(st)), complete=bool(st))
        for name in FUNCS:
            lo, hi = rows.get(f"envp:{i}:{name}:lo"), rows.get(f"envp:{i}:{name}:hi")
            f["units_done"] += int(bool(lo)) + int(bool(hi))
            f["seconds"] += sum(r["seconds"] for r in (lo, hi) if r)
            if not (lo and hi) or lo.get("empty") or hi.get("empty"):
                f[name] = None
                f["complete"] = f["complete"] and bool(lo and hi)
                continue
            width = hi["value"] - lo["value"]
            tol = 0.05 * max(width, 1e-8 * max(1.0, abs(lo["value_at_min"])))
            unc = lambda r: bool((r["n_starts"] >= 2 and r["agree"] < 2) or abs(r["by"]["continuation"] - r["by"]["multistart"]) > tol)  # noqa: E731
            f[name] = dict(lo=lo["value"], hi=hi["value"], at_bound=bool(lo["at_bound"] or hi["at_bound"]), uncertain=bool(unc(lo) or unc(hi)),
                           lo_by=lo["by"], hi_by=hi["by"])
        forms.append(f)
    done = [f for f in forms if f["complete"] and all(f[n] for n in FUNCS)]
    union = {n: dict(lo=min(f[n]["lo"] for f in done), hi=max(f[n]["hi"] for f in done), at_bound=any(f[n]["at_bound"] for f in done),
                     uncertain=any(f[n]["uncertain"] for f in done)) for n in FUNCS} if done else None
    return dict(analysis=a, forms=forms, n_done=len(done), union=union)


def report_pooled(w, rows: dict) -> None:
    ps = pooled_summary(rows)
    w("## The pooled five-search set: summaries (b) and (c)\n")
    if not ps:
        w("The pooled analysis of `phase20_stability.py` has not been run.\n")
        return
    a, forms = ps["analysis"], ps["forms"]
    cell = lambda c: f"{c['lo']:.3f} to {c['hi']:.3f}" + (" B" if c["at_bound"] else "") + (" ?" if c["uncertain"] else "")  # noqa: E731
    w(f"All households, unweighted: the {len(forms)} forms of the 36 pooled candidates of five searches that the S test does not reject (`stability.md`), the first being the "
      f"selection. (b) is the range over the forms at their S minimizers; (c) the range over all their accepted constants, computed as for the cells above but in five resumable "
      f"units per form (the module docstring states the one difference, in the tolerance of the flag \"?\"). A form enters the union of (c) when its five units are done.\n")
    w("| Summary | Forms | Share at the median | Elasticity at the median |")
    w("|---|---|---|---|")
    sel = a["selected"]["functionals"]
    w(f"| Selected formula (constants of the selection step) | 1 | {sel['share_q50']:.3f} | {sel['elast_q50']:.3f} |")
    rg = a["set_range"]
    w(f"| (b) across the non-rejected forms at their S minimizers | {len(forms)} | {rg['share_q50'][0]:.3f} to {rg['share_q50'][1]:.3f} | {rg['elast_q50'][0]:.3f} to {rg['elast_q50'][1]:.3f} |")
    f0 = forms[0]
    if f0["complete"] and all(f0[n] for n in FUNCS):
        w(f"| (c) all accepted constants of the selected form | 1 | {cell(f0['share_q50'])} | {cell(f0['elast_q50'])} |")
    if ps["union"]:
        label = "(c) all accepted constants of all the non-rejected forms" if ps["n_done"] == len(forms) else \
            f"(c) all accepted constants, INCOMPLETE: the {ps['n_done']} forms computed so far of {len(forms)}"
        w(f"| {label} | {ps['n_done']} | {cell(ps['union']['share_q50'])} | {cell(ps['union']['elast_q50'])} |")
    w("")
    if ps["n_done"] < len(forms):
        left = sum(5 - f["units_done"] for f in forms)
        w(f"{left} of the {5 * len(forms)} units remain; the range over the forms computed so far is not the range over the set and can only widen as forms are added. "
          "To continue: `python experiments/phase20_uncertainty.py --part run --only envp` (resumable; add `--limit N` to run N units), then `--part report`.\n")
    w("| Form at its S minimizer | Constants | S saved | S recomputed | Accepted starts | Lower minimum found | Share: at the minimizer | range | Elasticity: at the minimizer | range | "
      "Units done | Seconds |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for f in forms:
        st = f["starts"]
        c = lambda n: cell(f[n]) if f.get(n) else "not computed"  # noqa: E731
        w(f"| {C.short(f['fitted'])} | {st['p'] if st else '–'} | {f['S_saved']:.2f} | " + (f"{st['S_recomputed']:.2f} | {len(st['starts']['points'])} | {'yes' if st['starts']['lower_min_found'] else 'no'}" if st else "– | – | –")
          + f" | {f['at_min']['share_q50']:.3f} | {c('share_q50')} | {f['at_min']['elast_q50']:.3f} | {c('elast_q50')} | {f['units_done']} of 5 | {f['seconds']:.0f} |")
    w("")


def report_sieve(w, rows: dict) -> None:
    sj = {}
    for k, r in rows.items():  # a cell run with fewer replications (--boot N: the first N resamples of (d)) is used when the run with 200 does not exist
        if k.startswith("sievej:"):
            cell = ":".join(k.split(":")[:3])
            if cell not in sj or r["B"] > sj[cell]["B"]:
                sj[cell] = r
    w("## The sieve 2SLS by its number of splines\n")
    if not sj:
        w("Not run (`--only sievej`).\n")
        return
    w("The sieve 2SLS of (d) chooses the number J of cubic B-splines in log expenditure among 4 to 10 by the moment criterion on five held-out folds, on the sample and again on "
      "every resample. The table gives its elasticity at the median for every J on the sample (the J chosen in bold), the cross-validation loss of the chosen J over the second "
      "smallest loss, and how often each J is chosen over the resamples of (d) (all 200, or the first 100 where the table says so: the generator and seed are those of (d), so "
      "the first N resamples are the same).\n")
    Js = [str(j) for j in range(4, 11)]
    w("| Cell | J chosen on the sample | Elasticity at the median, J = " + ", ".join(Js) + " | Share at the median, J = 4 to 10: minimum to maximum | Loss of the chosen J over the next | "
      "Resamples choosing J = " + ", ".join(Js) + " | Resamples with the J of the sample | Percentile interval of the elasticity | equals that of (d) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for k in SAMPLES:
        for wt in "UW":
            r = sj.get(f"sievej:{k}:{wt}")
            if not r:
                continue
            b = r["by_J"]
            ch = str(r["chosen"])
            els = ", ".join((f"**{b[j]['elast_q50']:.3f}**" if j == ch else f"{b[j]['elast_q50']:.3f}") for j in Js if j in b)
            sh = [b[j]["share_q50"] for j in Js if j in b]
            cv = sorted(b[j]["cv"] for j in b)
            counts = [r["boot_J"].count(int(j)) for j in Js]
            d = rows.get(f"alt:{k}:{wt}")
            same = f"not comparable ({r['B']} resamples)"
            if d and r["B"] == d["B"]:
                same = "yes" if np.allclose(d["interval"]["sieve"]["elast_q50"], r["interval"]["elast_q50"], atol=1e-9) else "no"
            w(f"| {k}:{wt} | {ch} | {els} | {min(sh):.3f} to {max(sh):.3f} | {b[ch]['cv'] / cv[1]:.2f} | {', '.join(map(str, counts))} | {counts[Js.index(ch)]} of {len(r['boot_J'])} | "
              f"[{r['interval']['elast_q50'][0]:.3f}, {r['interval']['elast_q50'][1]:.3f}] | {same} |")
    w("")
    w("Reading. The point estimate of (d) is the sieve at the J chosen on the sample; the percentile interval mixes the J chosen on each resample. Where the J of the sample "
      "is chosen in few resamples and the estimate at that J is far from the estimates at the J that the resamples choose, the point estimate lies outside its own percentile "
      "interval. The loss is nearly flat in J (the chosen J wins by the ratio in the table), the sieve 2SLS oscillates at the median for J of 8 or more in the compositions, "
      "and in every composition the resamples choose J = 4 at least as often as any other J.")
    for k, wt in (("c3k1", "W"), ("c4k2", "W")):
        r = sj.get(f"sievej:{k}:{wt}")
        u = sj.get(f"sievej:{k}:U")
        if r and u:
            ch = str(r["chosen"])
            w(f"- {k}:{wt}: the sample chooses J = {ch} (elasticity {r['by_J'][ch]['elast_q50']:.3f}), which {r['boot_J'].count(int(ch))} of {len(r['boot_J'])} resamples choose; "
              f"{r['boot_J'].count(4) + r['boot_J'].count(5)} choose 4 or 5, at which the weighted sieve gives {r['by_J']['4']['elast_q50']:.3f} and {r['by_J']['5']['elast_q50']:.3f} on the "
              f"sample and the unweighted one {u['by_J']['4']['elast_q50']:.3f} and {u['by_J']['5']['elast_q50']:.3f}.")
    w("")
    w("So the two point estimates outside their intervals are neither an error of the weighted sieve nor a derivative taken at a knot (the curve is a cubic spline, twice "
      "differentiable at its knots; the weighted median is a sample point, not a knot): they are the sieve at a dimension that cross-validation chooses on the sample by a "
      "small margin and almost never on a resample, where the fit oscillates.")
    for wt, label in (("U", "without weights"), ("W", "with weights")):
        r = sj.get(f"sievej:S0:{wt}")
        if r:
            b = r["by_J"]
            ch = str(r["chosen"])
            low = [b[str(j)]["elast_q50"] for j in range(4, 9)]
            w(f"- All households, {label}: J = {ch} is chosen on the sample (elasticity {b[ch]['elast_q50']:.3f}) and in {r['boot_J'].count(int(ch))} of {len(r['boot_J'])} resamples; "
              f"for J of 4 to 8 the elasticity at the median is {min(low):.3f} to {max(low):.3f} and the share {min(b[str(j)]['share_q50'] for j in range(4, 9)):.3f} to "
              f"{max(b[str(j)]['share_q50'] for j in range(4, 9)):.3f}; at J = 4 and 5, which {r['boot_J'].count(4) + r['boot_J'].count(5)} resamples choose, the elasticity is "
              f"{b['4']['elast_q50']:.3f} and {b['5']['elast_q50']:.3f}.")
    w("")
    w("The point estimate of the sieve's elasticity on all households is therefore not determined to better than the range over J of 4 to 8, without weights as with them; "
      "the difference between the unweighted and the weighted point estimate is a difference in the J chosen (at equal J the two differ by at most 0.05 for J of 4 to 7), and "
      "the percentile interval of (d), which includes the choice of J, is the summary to read. The share at the median is not sensitive to J below 9.\n")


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
    report_pooled(w, rows)
    report_sieve(w, rows)
    alts = {k: r for k, r in rows.items() if k.startswith("alt:") and k.count(":") == 2}
    if alts:
        w("## (d) replications\n")
        for k, r in alts.items():
            w(f"- {k[4:]}: used " + ", ".join(f"{ALT[e]} {r['used'][e]}" for e in ALT) + f" of {r['B']}; {r['failed']} failed; {r['seconds']:.0f} s.")
        w("")
    w("## Timings\n")
    w("; ".join(f"{k}: {r['seconds']:.0f} s" for k, r in rows.items() if not k.startswith("envp:")) + ".")
    ep = [r["seconds"] for k, r in rows.items() if k.startswith("envp:")]
    if ep:
        w(f"\nUnits of the pooled set (envp): {len(ep)} done, {sum(ep) / 60:.0f} minutes in all; by form in the table of that section.")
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
