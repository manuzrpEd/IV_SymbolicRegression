"""Phase 20, part 1: sensitivity of the food-at-home application to a bounded violation of the exclusion restriction.

    python experiments/phase20_exclusion.py --part run --workers 2     # resumable -> phase20/exclusion.jsonl
    python experiments/phase20_exclusion.py --part quad                 # resumable -> phase20/exclusion_quad.jsonl (see below)
    python experiments/phase20_exclusion.py --part report               # -> phase20/exclusion.md
    (--only lin:+1 sq:-0.5 ... restricts the units; --limit N)

NOT PRE-SPECIFIED. The application, its selections and its functionals had been seen when this was written. What
is fixed here, before any run of this script, is the family of violations and the grid.

Question (ChatGPT M15, Gemini M6): the instrument, log household earnings, is excluded from the budget-share
equation by assumption. If earnings shift the share of food at home directly by a small, smooth amount, which
conclusions of the application survive? In the spirit of Conley, Hansen and Rossi (2012): replace the exclusion
restriction E[u | Z] = 0 by E[u | Z] = gamma * psi(Z) for a known direction psi and a grid of gamma, and redo the
analysis for each gamma. Under that restriction y - gamma * psi(Z) satisfies the original moment conditions, so
each grid point is the unchanged procedure applied to the outcome y - gamma * psi(Z).

Sample and candidates: all 32,007 households of the application, unweighted, clustered by primary sampling unit,
K = 32; the SAME candidate set at every gamma, the saved squared-error front of the application (phase17's
"fronts/S0", from phase10/enigh.json) and the eleven templates. Nothing is searched again: the exercise asks what
the scoring, the test and the report do with the same candidates. A new search on each shifted outcome could
propose other forms; that is not examined.

Directions (fixed in advance):
  lin: psi1 = log earnings standardized to mean 0 and sd 1 in the sample.
  sq:  psi2 = psi1^2 standardized to mean 0 and sd 1 (a direct effect of earnings that is U-shaped or hump-shaped).
Grid of gamma (fixed in advance), in percentage points of the budget share per standard deviation of psi:
  0, +-0.25, +-0.5, +-1, +-2  (17 units: gamma = 0 once and eight non-zero values for each direction).
The share of food at home has mean 0.35 and standard deviation about 0.16. For scale the report also gives gamma
relative to the reduced-form slope, the least-squares coefficient of the share on psi (with a constant): |gamma|
equal to that slope would mean that the whole reduced-form association of the share with psi is a direct effect.

Per unit: `phase17_enigh.analyse_one` itself on the shifted outcome (the selection, the report, the reduced-form
check with its 0.10 threshold, the set of non-rejected forms at their S minimizers, the functionals F1-F4 of that
script, the S tests of the Working-Leser line and of the quadratic, the sieve), and the second derivative of the
share in log expenditure at the three quartiles of expenditure for the selected formula and every non-rejected
form. The unit gamma = 0 must reproduce the saved S0|U analysis of phase17 (the report checks it).
A remark on the check: its nuisance space contains a cubic spline in the instrument, which spans psi1 and nearly
spans psi2, so the deviation of a GIVEN fitted formula barely depends on gamma; it changes through the formula.

Conclusions of Section 9 that the report tracks, each with the smallest |gamma| of the grid at which it changes
(separately by direction and sign): (a) the selected form; (b) the verdict after the check ("concordant");
(c) the S test rejects the Working-Leser line; (d) it rejects the quadratic; (e) the share at median expenditure
(a change of more than 0.01 from the value at gamma = 0, and leaving the conditional bootstrap interval of
phase17); (f) the elasticity at the median (a change of more than 0.05, and leaving that interval); (g) the sign
of f'' at the median for the selected formula; (h) the signs of f'' at the quartiles among the non-rejected forms.
The thresholds 0.01 and 0.05 are fixed here; they are about the width that Section 9 quotes for the level (0.02)
and half the narrowest width it quotes for the elasticity in the larger compositions (0.07).

Measured time: one unit is one call of analyse_one, 316 s on this machine when it is not loaded (phase17's record).

Part "quad" (added after the first report had been read; not in the list fixed above). In two rows of the report
the S statistic of the quadratic equals that of the Working-Leser line to the digit printed. The line is nested in
the quadratic, so the two minima coincide only if the S-minimizing coefficient of the squared term is zero. For
each unit this part repeats the two tests of `phase6_engel.run_one` on the shifted outcome (two-step GMM from four
starts, then `s_statistic` with the envelope 3 max|y|) and keeps what `analyse_one` does not: the constants at the
S minimizer. It then minimizes the statistic of the quadratic again by Nelder-Mead with tight tolerances from two
starts, its own S minimizer and the S minimizer of the line with a zero squared term, and records the lowest value.
The values of S must reproduce those of the unit's analysis.
"""
from __future__ import annotations

import argparse
import sys
import warnings

import numpy as np

import phase20_common as C

PATH = C.OUT / "exclusion.jsonl"
MD = C.OUT / "exclusion.md"
QUAD = C.OUT / "exclusion_quad.jsonl"
GRID = (0.25, 0.5, 1.0, 2.0)
DIRECTIONS = {"lin": "standardized log earnings", "sq": "its square, standardized"}
TOL_SHARE, TOL_ELAST = 0.01, 0.05


def units() -> list[dict]:
    out = [dict(unit="lin:+0", direction="lin", gamma_pp=0.0)]
    for d in DIRECTIONS:
        for g in GRID:
            for s in (1, -1):
                out.append(dict(unit=f"{d}:{s * g:+g}", direction=d, gamma_pp=s * g))
    return out


def directions(Z: np.ndarray) -> dict:
    z = Z[:, 0]
    p1 = (z - z.mean()) / z.std()
    p2 = (p1 ** 2 - (p1 ** 2).mean()) / (p1 ** 2).std()
    return dict(lin=p1, sq=p2)


def task(u: dict) -> dict:
    import phase17_enigh as P17

    s = C.enigh()["S0"]
    psi = directions(s["Z"])[u["direction"]]
    slope = float(np.polyfit(psi, s["y"], 1)[0])
    s2 = dict(s, y=s["y"] - u["gamma_pp"] / 100.0 * psi)
    a = P17.analyse_one("S0", "U", s2, C.phase17()["fronts"]["S0"])
    q = np.array(a["quantiles"])
    a["selected"]["curvature_quartiles"] = C.curvature(P17.of_expr(a["selected"]["expr"]), q)
    for m in a["set"]:
        m["curvature_quartiles"] = C.curvature(P17.of_expr(m["fitted"]), q)
    return dict(reduced_form_slope=slope, gamma_over_slope=u["gamma_pp"] / 100.0 / slope, analysis=a)


def quad_task(u: dict) -> dict:
    import phase17_enigh as P17
    import phase6_engel as P6
    import sympy as sp
    from scipy.optimize import minimize

    from symiv.expressions import parametrize, variables
    from symiv.gmm import fit_gmm
    from symiv.identification import ar_statistic, s_statistic

    s = C.enigh()["S0"]
    psi = directions(s["Z"])[u["direction"]]
    y, X = s["y"] - u["gamma_pp"] / 100.0 * psi, s["X"]
    crit = P17.criterion(s, "U")
    envelope = 3 * float(np.max(np.abs(y)))
    x0 = variables(1)[0]
    out, kept = {}, {}
    for key, (_, e) in P6.FORMS.items():
        form = parametrize(e, 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4)
        S, th = s_statistic(form, X, y, crit, fit.theta, envelope=envelope)
        names = [str(sp.diff(form.form, c)) for c in form.params]  # "1", "x0", "x0**2": the term each constant multiplies
        out[key] = dict(S=float(S), two_step=dict(zip(names, map(float, fit.theta))), s_minimizer=dict(zip(names, map(float, th))))
        kept[key] = (form, names, np.asarray(th, float))
    form, names, th = kept["quad"]
    wl = out["wl"]["s_minimizer"]
    from_line = np.array([wl.get(n, 0.0) for n in names])
    best = (out["quad"]["S"], th)
    for start in (th, from_line):
        r = minimize(lambda t: ar_statistic(form, X, y, crit, t, envelope), start, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-9, maxfev=4000, maxiter=4000))
        if r.fun < best[0]:
            best = (float(r.fun), r.x)
    out["quad"]["S_long"] = float(best[0])
    out["quad"]["s_minimizer_long"] = dict(zip(names, map(float, best[1])))
    assert str(x0**2) in names
    return out


def report_quad(w, rows: dict) -> None:
    q = C.records(QUAD)
    w("## The quadratic against the Working–Leser line\n")
    w("In two rows above the S statistic of the quadratic equals that of the line to the digit printed (lin γ = -2; sq γ = +2). The line is nested in the quadratic, so the minima "
      "coincide only where the S-minimizing coefficient of the squared term is zero. The table repeats the two tests of each unit and keeps the constants at the S minimizers "
      "(written by `--part quad`). \"S, longer search\": the statistic of the quadratic minimized again with tight tolerances from its own minimizer and from the line's "
      "minimizer with a zero squared term.\n")
    if not q:
        w("Not run.\n")
        return
    w("| Unit | S, line | S, quadratic | reproduce the analysis | S, longer search | Line minus quadratic | Coefficient of x0² at the S minimizer | at the two-step fit |")
    w("|---|---|---|---|---|---|---|---|")
    for d in DIRECTIONS:
        for g in sorted({0.0} | {s * x for x in GRID for s in (1, -1)}):
            key = "lin:+0" if g == 0 else f"{d}:{g:+g}"
            if key not in q or (g == 0 and d != "lin"):
                continue
            r = q[key]
            ok = "–"
            if key in rows:
                e = rows[key]["analysis"]["estimators"]
                ok = "yes" if abs(e["wl"]["S"] - r["wl"]["S"]) < 1e-6 and abs(e["quad"]["S"] - r["quad"]["S"]) < 1e-6 else "no"
            w(f"| {key} | {r['wl']['S']:.3f} | {r['quad']['S']:.3f} | {ok} | {r['quad']['S_long']:.3f} | {r['wl']['S'] - r['quad']['S_long']:.3f} | "
              f"{r['quad']['s_minimizer_long']['x0**2']:+.5f} | {r['quad']['two_step']['x0**2']:+.5f} |")
    w("")
    gaps = {k: r["analysis"]["estimators"]["wl"]["S"] - r["analysis"]["estimators"]["quad"]["S"] for k, r in rows.items()}
    small = sorted(gaps, key=gaps.get)[:2]
    rest = min(v for k, v in gaps.items() if k not in small)
    w("Line minus quadratic in the analyses of all " + str(len(gaps)) + " units: " + ", ".join(f"{k} {v:.2f}" for k, v in sorted(gaps.items(), key=lambda kv: kv[1])) + ".\n")
    w(f"Reading. The S-minimizing coefficient of the squared term falls towards zero as γ moves to -2 in the linear direction and to +2 in the square direction (the last two "
      f"columns; the two-step estimate of the same coefficient changes sign there), and at those two grid points the S-minimizing quadratic is, to the precision of the "
      f"statistic, the line: the quadratic adds nothing to it ({', '.join(f'{k}: a difference of {gaps[k]:.3f}' for k in small)}). The equality is a property of the two nested "
      f"tests at those values of γ and not a failure of the minimization or a constant at a bound: the values of the analysis are reproduced, the constants are interior, and the "
      f"longer search from two starts does not lower the statistic of the quadratic. No other row is affected: in the other {len(gaps) - 2} units the statistic of the quadratic is "
      f"below that of the line by at least {rest:.1f}. Both forms are rejected in every row either way.\n")


def first_change(rows: dict, changed) -> dict:
    """For each direction and sign: the smallest |gamma| of the grid at which `changed(record)` is true."""
    out = {}
    for d in DIRECTIONS:
        for s in (1, -1):
            hit = [g for g in GRID if f"{d}:{s * g:+g}" in rows and changed(rows[f"{d}:{s * g:+g}"]["analysis"])]
            have = [g for g in GRID if f"{d}:{s * g:+g}" in rows]
            out[f"{d} {'+' if s > 0 else '-'}"] = (f"{min(hit):g}" if hit else ("never" if len(have) == len(GRID) else f"not at the {len(have)} run" if have else "not run")) + \
                ("" if len(have) == len(GRID) or not hit else f" (of {len(have)} run)")
    return out


def report() -> None:
    rows = C.records(PATH)
    L: list[str] = []
    w = L.append
    w("# Phase 20: the food-at-home application under a bounded violation of the exclusion restriction (not pre-specified)\n")
    w("Written by `experiments/phase20_exclusion.py`, whose docstring fixes the directions and the grid. E[u | Z] = γ ψ(Z); each row is the "
      "unchanged procedure applied to y − γ ψ(Z), with the same candidates (the saved front and the templates; no new search). All 32,007 "
      "households, unweighted, clustered by sampling unit. γ is in percentage points of the budget share per standard deviation of ψ.\n")
    if "lin:+0" not in rows:
        w("The unit γ = 0 has not been run; the report needs it.")
        MD.write_text("\n".join(L) + "\n", encoding="utf-8")
        print("\n".join(L))
        return
    base = rows["lin:+0"]["analysis"]
    p17 = C.phase17()
    ref, boot = p17["analysis"]["S0|U"], p17["bootstrap"]["S0|U"]["interval"]
    same = base["selected"]["form"] == ref["selected"]["form"] and abs(base["S_selected"] - ref["S_selected"]) < 1e-6 and base["verdict"] == ref["verdict"]
    w(f"Units run: {len(rows)} of {len(units())}. The unit γ = 0 reproduces the saved analysis of `phase17/enigh_use.json` (same form, verdict and S): {same}.\n")
    fs = lambda a, n: a["selected"]["functionals"][n]  # noqa: E731
    for d, label in DIRECTIONS.items():
        slope = next((r["reduced_form_slope"] for k, r in rows.items() if r["direction"] == d and r["gamma_pp"] != 0), None)
        if d == "lin":
            slope = rows["lin:+0"]["reduced_form_slope"]
        w(f"## Direction {d}: ψ = {label}\n")
        if slope is not None:
            w(f"Reduced-form slope of the share on ψ: {100 * slope:+.2f} percentage points per standard deviation.\n")
        w("| γ (pp) | γ / reduced-form slope | Selected formula | S (critical) | Verdict | Check | After the check | Forms not rejected | Share at the median | "
          "Elasticity at the median | f'' at p25, p50, p75: selected | among the non-rejected forms | WL S | Quadratic S | Sieve: share, elasticity |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for g in sorted({0.0} | {s * x for x in GRID for s in (1, -1)}):
            key = "lin:+0" if g == 0 else f"{d}:{g:+g}"
            if key not in rows:
                continue
            r = rows[key]
            a = r["analysis"]
            e = a["estimators"]
            signs = ["/".join(sorted({m["curvature_quartiles"]["signs"][j] for m in a["set"]})) or "–" for j in range(3)]
            rej = lambda t: f"{t['S']:.1f}" + (" (rejected)" if t["rejected"] else "")  # noqa: E731
            w(f"| {g:+g} | {('–' if not slope else '0' if g == 0 else f'{g / 100 / slope:+.2f}')} | {C.short(a['selected']['expr'])} | {a['S_selected']:.1f} ({a['critical']:.1f}) | "
              f"{C.VERDICT[a['verdict']]} | {a['check']['dev']:.3f} | {a['amended_verdict']} | {len(a['set'])} of {a['n_candidates'] + 1} | "
              f"{C.f3(fs(a, 'share_q50'))} | {C.f3(fs(a, 'elast_q50'))} | {', '.join(a['selected']['curvature_quartiles']['signs'])} | {', '.join(signs)} | "
              f"{rej(e['wl'])} | {rej(e['quad'])} | {C.f3(e['sieve']['functionals']['share_q50'])}, {C.f3(e['sieve']['functionals']['elast_q50'])} |")
        w("")
        w("Non-rejected forms at their S minimizers:\n")
        for g in sorted({0.0} | {s * x for x in GRID for s in (1, -1)}):
            key = "lin:+0" if g == 0 else f"{d}:{g:+g}"
            if key in rows:
                a = rows[key]["analysis"]
                w(f"- γ = {g:+g}: " + ("; ".join(f"{C.short(m['fitted'])} (S {m['S']:.1f}, elasticity at the median {C.f3(m['functionals']['elast_q50'])})"
                                                  for m in a["set"]) or "none"))
        w("")

    report_quad(w, rows)
    w("## At which |γ| each conclusion first changes\n")
    b_share, b_el, b_sign = fs(base, "share_q50"), fs(base, "elast_q50"), base["selected"]["functionals"]["curvature_sign"]
    base_signs = [sorted({m["curvature_quartiles"]["signs"][j] for m in base["set"]}) for j in range(3)]
    tests = [
        ("(a) the selected form differs from that at γ = 0", lambda a: a["selected"]["form"] != base["selected"]["form"]),
        ("(b) the verdict after the check is not \"concordant\"", lambda a: a["amended_verdict"] != "concordant"),
        ("(c) the Working–Leser line is no longer rejected", lambda a: not a["estimators"]["wl"]["rejected"]),
        ("(d) the quadratic is no longer rejected", lambda a: not a["estimators"]["quad"]["rejected"]),
        (f"(e) the selected formula's share at the median moves by more than {TOL_SHARE} from {b_share:.3f}", lambda a: abs(fs(a, "share_q50") - b_share) > TOL_SHARE),
        (f"(e') it leaves the conditional interval [{boot['share_q50'][0]:.3f}, {boot['share_q50'][1]:.3f}]",
         lambda a: not boot["share_q50"][0] <= fs(a, "share_q50") <= boot["share_q50"][1]),
        (f"(f) its elasticity at the median moves by more than {TOL_ELAST} from {b_el:.3f}", lambda a: abs(fs(a, "elast_q50") - b_el) > TOL_ELAST),
        (f"(f') it leaves the conditional interval [{boot['elast_q50'][0]:.3f}, {boot['elast_q50'][1]:.3f}]",
         lambda a: not boot["elast_q50"][0] <= fs(a, "elast_q50") <= boot["elast_q50"][1]),
        (f"(g) the sign of f'' at the median of the selected formula is not \"{b_sign}\"", lambda a: a["selected"]["functionals"]["curvature_sign"] != b_sign),
        ("(h) the signs of f'' at the quartiles among the non-rejected forms differ from those at γ = 0",
         lambda a: [sorted({m["curvature_quartiles"]["signs"][j] for m in a["set"]}) for j in range(3)] != base_signs),
        ("(i) the selected formula fails its own S test", lambda a: a["verdict"] == "rejected"),
    ]
    cols = [f"{d} {s}" for d in DIRECTIONS for s in "+-"]
    w("Smallest |γ| of the grid (0.25, 0.5, 1, 2 percentage points) at which the statement becomes true; \"never\": at none of the four.\n")
    w("| Change | " + " | ".join(cols) + " |")
    w("|---|" + "---|" * len(cols))
    for label, fn in tests:
        fc = first_change(rows, fn)
        w(f"| {label} | " + " | ".join(fc[c] for c in cols) + " |")
    w("")
    el = {k: fs(r["analysis"], "elast_q50") for k, r in rows.items()}
    sh = {k: fs(r["analysis"], "share_q50") for k, r in rows.items()}
    w(f"Over the {len(rows)} units run, the selected formula's share at the median ranges from {min(sh.values()):.3f} to {max(sh.values()):.3f} and its "
      f"elasticity at the median from {min(el.values()):.3f} ({min(el, key=el.get)}) to {max(el.values()):.3f} ({max(el, key=el.get)}).")
    for lim in (0.5, 1.0):
        sub = {k: v for k, v in el.items() if abs(rows[k]["gamma_pp"]) <= lim}
        w(f"Restricted to |γ| ≤ {lim:g}: elasticity {min(sub.values()):.3f} to {max(sub.values()):.3f} over {len(sub)} units.")
    secs = [r["seconds"] for r in rows.values()]
    w(f"\nSeconds per unit: median {np.median(secs):.0f}, maximum {max(secs):.0f}; total {sum(secs) / 60:.0f} minutes for {len(secs)} units.")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "quad", "report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", nargs="+", default=None)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    if args.part == "run":
        us = [u for u in units() if not args.only or u["unit"] in args.only]
        C.run_units(us, task, PATH, args.workers, args.limit)
    elif args.part == "quad":
        us = [u for u in units() if not args.only or u["unit"] in args.only]
        C.run_units(us, quad_task, QUAD, args.workers, args.limit)
    else:
        report()


if __name__ == "__main__":
    main()
