"""Phase 20, part 2: the food-at-home application with the survey weights used coherently.

    python experiments/phase20_weighted.py --part search                 # one weighted PySR search -> phase20/weighted_front.json
    python experiments/phase20_weighted.py --part run --workers 2        # analyses and bootstraps, resumable -> phase20/weighted.jsonl
    python experiments/phase20_weighted.py --part report                 # -> phase20/weighted.md
    (--only analyse boot:WW ... restricts the units by prefix; --boot N sets the replications, default 200; a run
     with another N is a trial, stored under the unit name "boot:<cell>:<scheme>:BN" and not used by the report)

NOT PRE-SPECIFIED: the weighted and unweighted results of phase17_enigh.py had been seen. Fixed here before any
run: the four cells, the weighted check, the two bootstrap schemes and their seeds.

Phase 17 put the expansion factors of the survey (`factor`) in the moments, the quantiles and the bootstrap, and
left the search and the reduced-form check unweighted (ChatGPT M16). Here, on all 32,007 households:

Search. One squared-error PySR search with the weights passed to PySR (`PySRRegressor.fit(X, y, weights=w)`, PySR
2.6: the default elementwise loss becomes the weighted squared error), w = factor normalized to mean one, the
settings of the application (phase4.SEARCH, random_state 0). It is one draw of a stochastic search, as the saved
unweighted front is; a difference between the two fronts mixes the effect of the weights with search randomness,
and `phase20_stability.py` measures the latter.

Cells, named by (search, moments): UU and UW are the saved analyses of phase17 (S0|U and S0|W: unweighted front);
WW is the weighted front with weighted moments, the coherent weighted procedure; WU is the weighted front with
unweighted moments, which completes the table. WW and WU are computed by `phase17_enigh.analyse_one` itself with
the weighted front in place of the saved one (candidates: that front and the eleven templates).

Check. For the selected formula of every cell, the reduced-form check without weights
(`symiv.reduced_form.control_function_deviation`) and with them
(`symiv.reduced_form_weighted.weighted_control_function_deviation`: weighted projections and weighted means, its
Wald statistic clustered by sampling unit). The verdict after the check uses the check of the cell's moments
(weighted for UW and WW) with the threshold 0.10, which was set for the unweighted check.

Bootstrap of the selected formula's functionals, conditional on its form, as `phase17_enigh.bootstrap_one` (the
constants refitted by pilot-weight GMM on each replication, the quantiles recomputed, the weights renormalized),
under two resampling schemes:
  psu:        the scheme of phase17. The G primary sampling units (`upm`) of the sample are drawn G times with
              replacement from the whole sample, ignoring the design strata; a drawn unit brings all its sampled
              households with their expansion factors. The strata are NOT respected.
  stratified: within each design stratum (`est_dis`) that has n_h >= 2 sampling units in the sample, n_h units are
              drawn with replacement from the units of that stratum; a stratum with one unit in the sample is kept
              as it is (it contributes no variance). Each stratum then keeps its number of units in every
              replication. This is the with-replacement bootstrap of units within strata; it does not apply the
              Rao-Wu rescaling (n_h - 1 draws with rescaled weights), so with few units per stratum it understates
              the variance by a factor of about (n_h - 1)/n_h in that stratum; the report gives the distribution
              of n_h. Neither scheme redoes the calibration of the expansion factors, and neither accounts for the
              selection of the form or for the search.
Seeds: generator seed 20261209 + 10 * (index of the cell in UU, UW, WU, WW) + (0 for psu, 1 for stratified).
The estimation sample is a subpopulation of the survey (nuclear households, head aged 25-55, with wages); a unit
or stratum is counted when it has at least one household of the subpopulation.

Measured times are in the report.

Added to the report after it had first been read (no new computation; from the saved records): the p-value of
the Wald statistic of the unweighted check beside that of the weighted one, with the reading of a small deviation
with a small p-value; and the interval of phase17's bootstrap of the cell UW beside the psu bootstrap of this
script, which is the same scheme with another seed, with the Monte Carlo standard deviation of the ends of a
percentile interval from 200 replications (from the saved draws of phase17, resampled 2,000 times, seed 0).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings

import numpy as np

import phase20_common as C

PATH = C.OUT / "weighted.jsonl"
FRONT = C.OUT / "weighted_front.json"
MD = C.OUT / "weighted.md"
CELLS = ("UU", "UW", "WU", "WW")
SCHEMES = ("psu", "stratified")
BOOT_SEED = 20261209


def search() -> None:
    from phase4 import SEARCH
    from symiv.search import pareto_front, plain_regressor

    if FRONT.exists():
        print(f"{FRONT} exists; delete it to search again")
        return
    s = C.enigh()["S0"]
    w = s["w"] / s["w"].mean()
    t0 = time.time()
    model = plain_regressor(**SEARCH, random_state=0)
    model.fit(s["X"], s["y"], weights=w)
    exprs, _ = pareto_front(model)
    out = dict(plain=[str(e) for e in exprs], plain_pick=str(model.sympy()), seconds=time.time() - t0, started=C.stamp(),
               origin="phase20_weighted.py --part search (phase4.SEARCH, random_state 0, weights = factor / mean)")
    C.OUT.mkdir(exist_ok=True)
    FRONT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"{C.stamp()} weighted search: {len(exprs)} formulas on the front, {out['seconds']:.0f} s")


def units(B: int) -> list[dict]:
    return [dict(unit=f"analyse:{c}", cell=c) for c in CELLS] + [dict(unit=f"boot:{c}:{sch}" + ("" if B == 200 else f":B{B}"), cell=c, scheme=sch, B=B) for c in CELLS for sch in SCHEMES]


def checks(expr: str, s: dict) -> dict:
    from symiv.expressions import parametrize
    from symiv.reduced_form import control_function_deviation
    from symiv.reduced_form_weighted import weighted_control_function_deviation

    f = parametrize(expr, 1)
    u = control_function_deviation(f, s["X"], s["y"], s["Z"])
    wt = weighted_control_function_deviation(f, s["X"], s["y"], s["Z"], s["w"], clusters=s["psu"])
    return dict(unweighted=dict(dev=u["dev"], stat=u["stat"], df=u["df"]), weighted=dict(dev=wt["dev"], stat=wt["stat"], df=wt["df"], p=wt["p"]))


def analyse(u: dict) -> dict:
    import phase17_enigh as P17

    s = C.enigh()["S0"]
    cell = u["cell"]
    if cell[0] == "U":
        a = C.phase17()["analysis"][f"S0|{cell[1]}"]
        origin = "phase17/enigh_use.json (saved analysis)"
    else:
        a = P17.analyse_one("S0", cell[1], s, json.loads(FRONT.read_text(encoding="utf-8")))
        origin = "computed here with the weighted front"
    q = np.array(a["quantiles"])
    a["selected"]["curvature_quartiles"] = C.curvature(P17.of_expr(a["selected"]["expr"]), q)
    for m in a["set"]:
        m["curvature_quartiles"] = C.curvature(P17.of_expr(m["fitted"]), q)
    ck = checks(a["selected"]["expr"], s)
    dev = ck["weighted" if cell[1] == "W" else "unweighted"]["dev"]
    amended = "withheld (deviation above 0.10)" if a["verdict"] == "identified" and dev > 0.10 else C.VERDICT[a["verdict"]]
    return dict(analysis=a, origin=origin, checks=ck, amended=amended)


def design(s: dict) -> dict:
    """Sampling units and strata of the sample: groups of rows by unit, the stratum of each unit, units by stratum."""
    _, codes = np.unique(s["psu"], return_inverse=True)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(codes.max() + 2))
    groups = [order[bounds[g]:bounds[g + 1]] for g in range(codes.max() + 1)]
    stratum = np.array([s["stratum"][g[0]] for g in groups])
    assert all(len(set(s["stratum"][g])) == 1 for g in groups[:500]), "a sampling unit in two strata"
    by = [np.flatnonzero(stratum == h) for h in np.unique(stratum)]
    return dict(groups=groups, by_stratum=by)


def boot(u: dict) -> dict:
    import phase17_enigh as P17
    from symiv import selection
    from symiv.criteria import clustered, gmm_criterion
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm, pilot_weight

    rows = C.records(PATH)
    if f"analyse:{u['cell']}" not in rows:
        raise RuntimeError(f"run the unit analyse:{u['cell']} first")
    a = rows[f"analyse:{u['cell']}"]["analysis"]
    s = C.enigh()["S0"]
    y, X, Z, wt = s["y"], s["X"], s["Z"], s["w"]
    weighting = u["cell"][1]
    form = parametrize(a["selected"]["expr"], 1)
    theta0 = np.asarray(form.values, float)
    d = design(s)
    groups, by = d["groups"], d["by_stratum"]
    G, K_arg = len(groups), P17.k_argument(len(y))
    seed = BOOT_SEED + 10 * CELLS.index(u["cell"]) + SCHEMES.index(u["scheme"])
    rng = np.random.default_rng(seed)
    draws, failed, t0 = [], 0, time.time()
    for b in range(u["B"]):
        if u["scheme"] == "psu":
            pick = rng.integers(0, G, G)
        else:
            pick = np.concatenate([h if len(h) < 2 else rng.choice(h, size=len(h), replace=True) for h in by])
        idx = np.concatenate([groups[g] for g in pick])
        labels = np.repeat(np.arange(len(pick)), [len(groups[g]) for g in pick])
        yb, Xb, Zb = y[idx], X[idx], Z[idx]
        try:
            if weighting == "U":
                crit, wb = clustered(gmm_criterion(Zb, K_arg), labels), None
            else:
                wb = wt[idx] / wt[idx].mean()
                crit = clustered(P17.weighted_criterion(Zb, wt[idx], K_arg), labels)
            W = pilot_weight(Xb, yb, crit, kind=selection.WEIGHT)
            fit = fit_gmm(form, Xb, yb, crit, n_starts=2, weight=W, theta0=theta0)
            if not np.isfinite(fit.J):
                raise FloatingPointError("J not finite")
            f = P17.functionals(P17.of_form(form, fit.theta), P17.quantiles(Xb[:, 0], wb))
            draws.append([f[name] for name in P17.FNAMES])
        except Exception:
            failed += 1
    F = np.array(draws, float)
    ok = np.all(np.isfinite(F), axis=1)
    sizes = np.array([len(h) for h in by])
    return dict(form=str(form.form), failed=failed, nonfinite=int((~ok).sum()), seed=seed, used=int(ok.sum()),
                interval={n: [float(np.quantile(F[ok, j], 0.025)), float(np.quantile(F[ok, j], 0.975))] for j, n in enumerate(P17.FNAMES)},
                sd={n: float(F[ok, j].std(ddof=1)) for j, n in enumerate(P17.FNAMES)},
                design=dict(units=G, strata=len(by), strata_with_one_unit=int((sizes == 1).sum()), strata_with_two=int((sizes == 2).sum()),
                            median_units_per_stratum=float(np.median(sizes)), max_units_per_stratum=int(sizes.max()),
                            households_in_single_unit_strata=int(sum(len(groups[g]) for h in by if len(h) == 1 for g in h))),
                boot_seconds=time.time() - t0)


def task(u: dict) -> dict:
    return analyse(u) if u["unit"].startswith("analyse") else boot(u)


def report() -> None:
    rows = C.records(PATH)
    L: list[str] = []
    w = L.append
    w("# Phase 20: the food-at-home application with coherent survey weighting (not pre-specified)\n")
    w("Written by `experiments/phase20_weighted.py`, whose docstring is the specification. All 32,007 households. Cells are named by (search, moments): "
      "U unweighted, W with the expansion factors. UU and UW are the saved analyses of Phase 17; WW is the coherent weighted procedure.\n")
    if FRONT.exists():
        fr = json.loads(FRONT.read_text(encoding="utf-8"))
        un = C.phase17()["fronts"]["S0"]
        from symiv.expressions import parametrize

        forms = lambda xs: {str(parametrize(e, 1).form) for e in xs}  # noqa: E731
        common = forms(fr["plain"]) & forms(un["plain"])
        w(f"Weighted search: {len(fr['plain'])} formulas on the front in {fr['seconds']:.0f} s; the unweighted front has {len(un['plain'])}; "
          f"{len(common)} forms are on both.\n")
        w("- Weighted front: " + "; ".join(C.short(e) for e in fr["plain"]))
        w("- Unweighted front (saved): " + "; ".join(C.short(e) for e in un["plain"]))
        w("")
    an = {c: rows[f"analyse:{c}"] for c in CELLS if f"analyse:{c}" in rows}
    w("## Selection, report and check\n")
    from scipy.stats import chi2

    pf = lambda p: "<0.0001" if p < 1e-4 else f"{p:.4f}"  # noqa: E731
    w("| Cell (search, moments) | Selected formula | S (critical) | Verdict | Forms not rejected | Check, unweighted: deviation (Wald statistic, p; not clustered) | "
      "Check, weighted: deviation (Wald statistic, p; clustered by sampling unit) | Verdict after the check of the cell |")
    w("|---|---|---|---|---|---|---|---|")
    for c, r in an.items():
        a, ck = r["analysis"], r["checks"]
        w(f"| {c} | {C.short(a['selected']['expr'])} | {a['S_selected']:.1f} ({a['critical']:.1f}) | {C.VERDICT[a['verdict']]} | {len(a['set'])} of {a['n_candidates'] + 1} | "
          f"{ck['unweighted']['dev']:.3f} ({ck['unweighted']['stat']:.1f}, {pf(chi2.sf(ck['unweighted']['stat'], ck['unweighted']['df']))}) | "
          f"{ck['weighted']['dev']:.3f} ({ck['weighted']['stat']:.1f}, {pf(ck['weighted']['p'])}) | {r['amended']} |")
    w("")
    if an:
        df = next(iter(an.values()))["checks"]["unweighted"]["df"]
        w(f"The deviation is the root mean square of what a spline in log expenditure still explains of the residual, in standard deviations of the fitted function; the Wald "
          f"statistic tests that it is zero (chi-squared with {df} degrees of freedom). With 32,007 households the Wald test rejects deviations of about 0.03 standard deviations "
          f"with and without weights (p below 0.01 in every row, for both versions): the small p-values are not particular to the weighted check. The rule of the method does not "
          f"use the Wald test; it withholds a positive verdict when the deviation exceeds 0.10, the threshold of the simulations, and no deviation here is above 0.04. A deviation "
          f"that is statistically distinguishable from zero and far below the threshold is what the rule is meant to let pass at this sample size; it also means that none of these "
          f"formulas is the conditional mean exactly under the control-function condition.\n")
    for c, r in an.items():
        w(f"- {c}, forms not rejected at their S minimizers: " + ("; ".join(f"{C.short(m['fitted'])} (S {m['S']:.1f})" for m in r["analysis"]["set"]) or "none"))
    w("")
    w("## Functionals of the selected formula and of the non-rejected forms\n")
    w("Brackets: 2.5th and 97.5th percentiles of the bootstrap of the scheme, conditional on the selected form.\n")
    w("| Cell | Share at the median | psu bootstrap | stratified bootstrap | range over the non-rejected forms | Elasticity at the median | psu bootstrap | stratified bootstrap | "
      "range over the non-rejected forms | f'' at p25, p50, p75 (selected) | Sieve: share, elasticity |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    iv = lambda c, sch, n: (lambda b: f"[{b['interval'][n][0]:.3f}, {b['interval'][n][1]:.3f}] ({b['used']})" if b else "–")(rows.get(f"boot:{c}:{sch}"))  # noqa: E731
    for c, r in an.items():
        a = r["analysis"]
        fs, rg = a["selected"]["functionals"], a["set_range"]
        rng_ = lambda n: f"{rg[n][0]:.3f} to {rg[n][1]:.3f}" if rg else "–"  # noqa: E731
        sv = a["estimators"]["sieve"]["functionals"]
        w(f"| {c} | {fs['share_q50']:.3f} | {iv(c, 'psu', 'share_q50')} | {iv(c, 'stratified', 'share_q50')} | {rng_('share_q50')} | {fs['elast_q50']:.3f} | "
          f"{iv(c, 'psu', 'elast_q50')} | {iv(c, 'stratified', 'elast_q50')} | {rng_('elast_q50')} | {', '.join(a['selected']['curvature_quartiles']['signs'])} | "
          f"{sv['share_q50']:.3f}, {sv['elast_q50']:.3f} |")
    w("")
    w("The number in parentheses is the number of replications used.\n")
    b17, b20 = C.phase17()["bootstrap"].get("S0|W"), rows.get("boot:UW:psu")
    if b17 and b20:
        D = np.array(b17["draws"], float)
        rng = np.random.default_rng(0)
        mc = {}
        for n in ("share_q50", "elast_q50"):
            j = b17["columns"].index(n)
            ends = np.array([np.quantile(rng.choice(D[:, j], len(D)), [0.025, 0.975]) for _ in range(2000)])
            mc[n] = ends.std(axis=0)
        w(f"Two bootstraps of the cell UW with the same scheme (sampling units drawn from the whole sample, the constants of the selected form refitted) exist and differ only "
          f"in their random draws: that of `phase17_enigh.py` (generator seed {b17['seed']}, {b17['B']} replications; the one that `uncertainty.md` and the tables of the "
          f"functionals quote) gives the share [{b17['interval']['share_q50'][0]:.3f}, {b17['interval']['share_q50'][1]:.3f}] and the elasticity "
          f"[{b17['interval']['elast_q50'][0]:.3f}, {b17['interval']['elast_q50'][1]:.3f}]; the psu bootstrap of this script (seed {b20['seed']}, {b20['used']} replications; "
          f"drawn so that the stratified scheme has a comparison made by the same code) gives [{b20['interval']['share_q50'][0]:.3f}, {b20['interval']['share_q50'][1]:.3f}] and "
          f"[{b20['interval']['elast_q50'][0]:.3f}, {b20['interval']['elast_q50'][1]:.3f}]. The Monte Carlo standard deviation of an end of a percentile interval from 200 "
          f"replications is {mc['share_q50'][0]:.4f} and {mc['share_q50'][1]:.4f} for the share and {mc['elast_q50'][0]:.3f} and {mc['elast_q50'][1]:.3f} for the elasticity "
          f"(lower and upper end), so the two intervals agree to within the noise of 200 draws.\n")
    bt = {k: r for k, r in rows.items() if k.startswith("boot:") and k.count(":") == 2}
    if bt:
        d = next(iter(bt.values()))["design"]
        w(f"Design in the sample: {d['units']} sampling units in {d['strata']} strata; units per stratum: median {d['median_units_per_stratum']:.0f}, maximum "
          f"{d['max_units_per_stratum']}; {d['strata_with_one_unit']} strata have one unit ({d['households_in_single_unit_strata']} households; kept fixed by the stratified "
          f"scheme) and {d['strata_with_two']} have two.\n")
        w("Ratio of the bootstrap standard deviations, stratified / psu:\n")
        for c in CELLS:
            a_, b_ = rows.get(f"boot:{c}:psu"), rows.get(f"boot:{c}:stratified")
            if a_ and b_:
                w(f"- {c}: share at the median {b_['sd']['share_q50'] / a_['sd']['share_q50']:.2f}, elasticity at the median {b_['sd']['elast_q50'] / a_['sd']['elast_q50']:.2f}, "
                  f"p75 − p25 {b_['sd']['diff_75_25'] / a_['sd']['diff_75_25']:.2f} ({a_['B']} and {b_['B']} replications).")
        w("")
    if "UW" in an and "WW" in an:
        a, b = an["UW"]["analysis"], an["WW"]["analysis"]
        w("## Weighted search against unweighted search (both with weighted moments)\n")
        w(f"- Same selected form: {a['selected']['form'] == b['selected']['form']}; verdicts: {C.VERDICT[a['verdict']]} (UW), {C.VERDICT[b['verdict']]} (WW); after the weighted "
          f"check: {an['UW']['amended']} (UW), {an['WW']['amended']} (WW).")
        for n, lab in (("share_q50", "share at the median"), ("elast_q50", "elasticity at the median"), ("diff_75_25", "p75 − p25")):
            w(f"- {lab}: {a['selected']['functionals'][n]:.3f} (UW), {b['selected']['functionals'][n]:.3f} (WW), difference {b['selected']['functionals'][n] - a['selected']['functionals'][n]:+.3f}.")
        w("")
    w("## Timings\n")
    for k, r in rows.items():
        w(f"- {k}: {r['seconds']:.0f} s" + (f" ({r['B']} replications)" if "B" in r else ""))
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["search", "run", "report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", nargs="+", default=None, help="prefixes of unit names, e.g. analyse boot:WW")
    parser.add_argument("--boot", type=int, default=200)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    if args.part == "search":
        search()
    elif args.part == "run":
        us = [u for u in units(args.boot) if not args.only or any(u["unit"].startswith(p) for p in args.only)]
        us.sort(key=lambda u: not u["unit"].startswith("analyse"))  # analyses first: the bootstraps need them
        if args.workers > 1 and any(u["unit"].startswith("boot") for u in us):
            C.run_units([u for u in us if u["unit"].startswith("analyse")], task, PATH, args.workers, args.limit)
            us = [u for u in us if u["unit"].startswith("boot")]
        C.run_units(us, task, PATH, args.workers, args.limit)
    else:
        report()


if __name__ == "__main__":
    main()
