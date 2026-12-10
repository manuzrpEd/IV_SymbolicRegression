"""Phase 20, part 6: the orange-juice application with a covariance of the moments that allows dependence across weeks.

    python experiments/phase20_oj.py --part run --workers 2      # resumable -> phase20/oj.jsonl (110 units)
    python experiments/phase20_oj.py --part audit                 # resumable -> phase20/oj_audit.jsonl (see AUDIT below)
    python experiments/phase20_oj.py --part report                # -> phase20/oj.md
    (--brands 1 5 --specs promo --cov week hac8 restrict the units; --limit N)

NOT PRE-SPECIFIED: the application had been read with independent store-weeks and with week clusters. Fixed here
before any run: the estimators, the lags 4, 8 and 13 (a month, two months and a quarter of weekly data) and the
block lengths of the cross-check, the same three numbers.

Data, model, instruments (K = 6) and candidates: those of the saved runs of `phase11_oj.py` (phase11/oj.jsonl; 11
products, the controls "promo" and "cross", 22 runs); the candidates are the method's, the plain front and the
templates of each saved run, as `phase12_apps._oj` takes them. Nothing is searched again.

Covariances of the moments. With a_i the row of the orthonormal instrument matrix and r_i the residual, the
moment vector is g = sum_i a_i r_i. Its variance is estimated by
  indep:  sum_i (a_i r_i)(a_i r_i)'                                   (independent store-weeks);
  week:   Gamma_0 = sum_t s_t s_t',  s_t = sum of a_i r_i over the store-weeks of week t   (clusters = weeks);
  hacL:   Gamma_0 + sum_{l=1..L} (1 - l/(L+1)) (Gamma_l + Gamma_l'),  Gamma_l = sum_t s_t s_{t-l}',  L = 4, 8, 13:
          the Newey-West (1987) estimator with the Bartlett kernel applied to the week sums. Weeks are placed on
          the calendar (a week without data has s_t = 0), so a lag is a number of calendar weeks. The sums are not
          centred, as in the two estimators above (the moments have mean zero under the hypothesis tested). It is
          positive semi-definite by construction and allows any dependence within a week and dependence across
          weeks that dies out within L weeks. With about 120 weeks and K = 6, L = 13 is a noisy estimate.
Everything that uses the variance uses the chosen one: the pilot weight common to the candidates, the J statistics
of the selection, the S statistics, the AR intervals and the report. The first step of each GMM fit and the search
do not use it.

Per unit (product, controls, covariance): every candidate rescored as `phase11_oj.run` does (score, n_starts = 4,
seed 0, pilot weight), the selection with ln n (the method) and with ln(number of weeks) in the BIC term (the two
conventions the paper reports), the identification report of each, and the S tests of the two textbook forms
(constant elasticity and semi-log) against chi2(K). The unit "week" must reproduce the saved selection and verdict
of phase12/apps_oj.jsonl; the report counts it.

Cross-check by a moving-block bootstrap of weeks (in the "week" units). For the two textbook forms and the
selection (ln n), at the constants that minimize their S statistic under week clustering, the week sums s_t are
resampled in overlapping blocks of b = 4, 8, 13 calendar weeks (ceil(T/b) blocks drawn with replacement from the
T - b + 1 blocks, truncated to T weeks; 999 draws, generator seed 20261209 + 100 brand + b); the variance of the
resampled total about the mean of the resampled totals is a block-bootstrap estimate of the variance of g. The
Anderson-Rubin statistic g' V^{-1} g at those fixed constants is reported with V from the bootstrap, beside the
same statistic with the week and the hacL estimates. At fixed constants this is an upper bound of the S statistic
under each V, so "not rejected" here implies not rejected by the S test under that V, and "rejected" does not
imply the converse. The residual caps of the report are not used in this cross-check.

Measured time is in the report (seconds per unit).

AUDIT (added after the first report had been read; not in the list fixed above). In some units the S statistic of
the selection is far above its J statistic, and one selection is "rejected" under 4 lags while it passes under
week clustering and under 8 and 13 lags. J and S are computed with the same criterion object, hence the same
covariance estimator, but they are different statistics: J is evaluated at the constants of the selection step
with the pilot weight, the variance of the moments at the residuals of the cross-validated sieve 2SLS fit, common
to all candidates; S is the minimum over the constants of the statistic whose variance is evaluated at the
formula's own residuals, winsorized inside the variance at the report's cap, over constants whose fitted values
stay within the report's envelope, and the minimum is searched by Nelder-Mead from three starts around the
formula's two-step GMM fit. For every unit in which a selection (either BIC convention) is reported as rejected,
the part "audit" recomputes, with the unit's covariance: the J statistic; the statistic with the formula's own
residuals at the same constants, without and with the report's guards; the standard deviation of the sieve
residuals that the pilot weight uses, beside that of the outcome; the S statistic as the report computes it (it
must reproduce the saved one); and the S statistic minimized again with the same guards from 8 starts around each
of three points (the constants of the selection step, the two-step fit, the report's minimizer; generator seed 1).
The smallest value found is an upper bound of the minimum, so a "rejected" that it overturns was a failure of
the minimization and not a rejection; one that it confirms is still only as good as this larger search.
The non-rejected candidates of the report are not audited: a lower minimum cannot remove one from the set.
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from dataclasses import dataclass

import numpy as np

import phase20_common as C
from symiv.criteria import MomentCriterion

PATH = C.OUT / "oj.jsonl"
MD = C.OUT / "oj.md"
AUDIT = C.OUT / "oj_audit.jsonl"
DOMAIN = C.OUT / "domain.jsonl"
RULES = (("score_n", "ln n"), ("score_weeks", "ln weeks"))
TAU = 0.2  # the report's tolerance for "a different formula" (identification_report)
COVS = ("indep", "week", "hac4", "hac8", "hac13")
COV_LABEL = dict(indep="independent store-weeks", week="clusters = weeks", hac4="Bartlett, 4 lags", hac8="Bartlett, 8 lags", hac13="Bartlett, 13 lags")
BLOCKS = (4, 8, 13)
NEW = ("plain", "templates")
MBB_DRAWS, MBB_SEED = 999, 20261209


def bartlett(F: np.ndarray, lags: int) -> np.ndarray:
    """Gamma_0 + sum_l (1 - l/(L+1)) (Gamma_l + Gamma_l') for the rows of F in calendar order (not centred)."""
    V = F.T @ F
    for lag in range(1, min(lags, len(F) - 1) + 1):
        G = F[lag:].T @ F[:-lag]
        V += (1.0 - lag / (lags + 1.0)) * (G + G.T)
    return V


@dataclass(frozen=True)
class HACCriterion(MomentCriterion):
    """A criterion clustered by period whose variance of the moments is the Bartlett-kernel estimator over periods.
    `slots`: for each row of `cluster_sum` (a period), its position on the calendar; `T`: the calendar's length."""
    lags: int = 0
    slots: object = None
    T: int = 0

    def week_sums(self, residuals: np.ndarray) -> np.ndarray:
        F = np.zeros((self.T, self.A.shape[1]))
        F[self.slots] = self.cluster_sum @ (self.A * residuals[:, None])
        return F

    def variance(self, residuals: np.ndarray) -> np.ndarray:
        return bartlett(self.week_sums(residuals), self.lags)


def criterion(s: dict, cov: str) -> MomentCriterion:
    import phase10_oj as OJ

    base = OJ.criterion(s["log_cost"], s["D"], s["week"])  # clustered by week; rows of cluster_sum in increasing week
    if cov == "week":
        return base
    if cov == "indep":
        return MomentCriterion(base.A, "gmm")
    weeks = np.unique(s["week"])
    return HACCriterion(base.A, "gmm", base.cluster_sum, lags=int(cov[3:]), slots=(weeks - weeks.min()).astype(int), T=int(weeks.max() - weeks.min() + 1))


def units(brands=None, specs=None, covs=None) -> list[dict]:
    import phase10_oj as OJ

    return [dict(unit=f"{b}|{s}|{c}", brand=b, spec=s, cov=c) for s in (specs or ("promo", "cross")) for b in (brands or list(OJ.BRANDS))
            for c in (covs or COVS)]


def mbb_variance(F: np.ndarray, b: int, seed: int) -> np.ndarray:
    T = len(F)
    rng = np.random.default_rng(seed)
    csum = np.vstack([np.zeros(F.shape[1]), np.cumsum(F, axis=0)])
    k = int(np.ceil(T / b))
    totals = np.empty((MBB_DRAWS, F.shape[1]))
    for d in range(MBB_DRAWS):
        starts = rng.integers(0, T - b + 1, k)
        lengths = np.full(k, b)
        lengths[-1] = T - b * (k - 1)  # truncate the last block so that T weeks are drawn
        totals[d] = (csum[starts + lengths] - csum[starts]).sum(axis=0)
    return np.cov(totals, rowvar=False, ddof=1)


def task(u: dict) -> dict:
    import phase10_oj as OJ
    import phase11_oj as P11
    from scipy.stats import chi2

    from symiv import selection
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm, pilot_weight
    from symiv.identification import s_statistic
    from symiv.selection import n_nodes, score

    saved = next(r for r in P11.read() if (r["brand"], r["spec"]) == (u["brand"], u["spec"]))
    s = OJ.load(u["brand"], u["spec"])
    X, y, n = s["X"], s["y"], len(s["y"])
    G = int(len(np.unique(s["week"])))
    crit = criterion(s, u["cov"])
    assert (n, crit.K) == (saved["n"], saved["K"])
    seed = 0
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    cands = []
    for c in saved["candidates"]:
        if not set(c["sets"]) & set(NEW):
            continue
        cand = score(c["expr"], X, y, crit, n_starts=4, seed=seed, weight=W, structure=selection.STRUCTURE)
        if not np.isfinite(cand.fit.J):
            continue
        cands.append(dict(expr=c["expr"], form=c["form"], p=cand.n_constants, nodes=n_nodes(c["expr"]), J=float(cand.fit.J), fitted=str(cand.fitted_expr),
                          score_n=float(cand.mmsc), score_weeks=float(cand.fit.J - cand.fit.df * np.log(G) + cand.structure)))
    out = dict(n=n, weeks=G, K=crit.K, critical=float(chi2.ppf(0.95, crit.K)), n_candidates=len(cands), candidates=cands)
    exprs = [c["expr"] for c in cands]
    for rule in ("score_n", "score_weeks"):
        best = min(cands, key=lambda c: (c[rule], c["p"], c["nodes"]))
        out[rule] = dict(expr=best["expr"], fitted=best["fitted"], form=best["form"], p=best["p"], J=best["J"], shape=OJ.shape(best["fitted"], X[:, 0]))
    out["changed"] = out["score_n"]["form"] != out["score_weeks"]["form"]
    out["score_n"]["diagnostic"] = P11.diagnostic(out["score_n"]["fitted"], exprs, X, y, crit, seed)
    out["score_weeks"]["diagnostic"] = P11.diagnostic(out["score_weeks"]["fitted"], exprs, X, y, crit, seed) if out["changed"] else out["score_n"]["diagnostic"]
    out["benchmarks"] = {}
    fixed = {}
    for name, expr in OJ.BENCHMARKS.items():
        form = parametrize(expr, 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=seed, weight=W)
        S, th = s_statistic(form, X, y, crit, fit.theta, seed=seed)
        out["benchmarks"][name] = dict(S=float(S), p=form.n_constants, rejected=bool(S > out["critical"]), fitted=str(form.expr(th)),
                                       shape=OJ.shape(str(form.expr(th)), X[:, 0]))
        fixed[name] = (form, th)
    if u["cov"] == "week":  # the block-bootstrap cross-check
        form = parametrize(out["score_n"]["fitted"], 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=seed, weight=W)
        _, th = s_statistic(form, X, y, crit, fit.theta, seed=seed)
        fixed["selected"] = (form, th)
        hacs = {L: criterion(s, f"hac{L}") for L in BLOCKS}
        out["mbb"] = {}
        for name, (form, th) in fixed.items():
            r = y - form(X, th)
            g = crit.moments(r)
            F = hacs[BLOCKS[0]].week_sums(r)
            ar = lambda V: float(g @ np.linalg.solve(V, g))  # noqa: E731
            row = dict(week=ar(crit.variance(r)))
            for L in BLOCKS:
                row[f"hac{L}"] = ar(hacs[L].variance(r))
                row[f"mbb{L}"] = ar(mbb_variance(F, L, MBB_SEED + 100 * u["brand"] + L))
            out["mbb"][name] = row
    return out


def audit_units() -> list[dict]:
    out = []
    for name, r in C.records(PATH).items():
        rules = [rule for rule, _ in RULES if r[rule]["diagnostic"]["verdict"] == "rejected"]
        if rules:
            out.append(dict(unit=f"audit|{name}", source=name, brand=r["brand"], spec=r["spec"], cov=r["cov"], rules=rules))
    return out


def audit(u: dict) -> dict:
    import phase10_oj as OJ
    from symiv import selection
    from symiv.baselines import fit_sieve_iv
    from symiv.envelope import report_guards
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm, hansen_j, pilot_weight
    from symiv.identification import ar_statistic, s_statistic

    r = C.records(PATH)[u["source"]]
    s = OJ.load(u["brand"], u["spec"])
    X, y = s["X"], s["y"]
    crit = criterion(s, u["cov"])
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    sieve = fit_sieve_iv(X, y, crit)
    out = dict(sd_y=float(y.std()), sd_pilot_residual=float((y - sieve(X)).std()), sieve_J=int(sieve.J), price_range=[float(X[:, 0].min()), float(X[:, 0].max())], rules={})
    done: dict[str, dict] = {}
    for rule in u["rules"]:
        sel = r[rule]
        if sel["fitted"] in done:
            out["rules"][rule] = done[sel["fitted"]]
            continue
        form = parametrize(sel["fitted"], 1)
        th_sel = np.asarray(form.values, float)
        fit = fit_gmm(form, X, y, crit, seed=0)  # as identification_report
        f_hat = form(X, fit.theta)
        guards = report_guards(y, y - f_hat if np.all(np.isfinite(f_hat)) else y - y.mean())
        S_rep, th_rep = s_statistic(form, X, y, crit, fit.theta, 10.0, seed=0, **guards)
        best_S, best_th, best_from = float(S_rep), np.asarray(th_rep, float), "the report's search"
        for label, start in (("the constants of the selection step", th_sel), ("the two-step fit", fit.theta), ("the report's minimizer", th_rep)):
            S2, th2 = s_statistic(form, X, y, crit, start, 10.0, n_starts=8, seed=1, **guards)
            if S2 < best_S - 1e-9:
                best_S, best_th, best_from = float(S2), np.asarray(th2, float), label
        vals = form(X, th_sel)
        d = sel["diagnostic"]
        after = "rejected" if best_S > d["critical"] else ("weakly identified" if d["max_distance"] > TAU else "passes; verdict needs the AR intervals, not computed")
        rec = dict(fitted=sel["fitted"], p=int(form.n_constants), J_saved=sel["J"], J_pilot=float(hansen_j(crit, y - vals, W)),
                   own_weight_no_guards=float(ar_statistic(form, X, y, crit, th_sel)), own_weight_guards=float(ar_statistic(form, X, y, crit, th_sel, guards["envelope"], None, guards["cap"])),
                   max_abs_fitted=float(np.max(np.abs(vals))), envelope=guards["envelope"], cap=guards["cap"], S_saved=d["S_selected"], S_reproduced=float(S_rep),
                   theta_report=[float(v) for v in th_rep], at_bound_report=bool(np.any(np.abs(th_rep) >= 10 * (1 - 1e-6))), S_audit=best_S,
                   theta_audit=[float(v) for v in best_th], audit_from=best_from, critical=d["critical"], verdict_saved=d["verdict"], verdict_audit=after)
        out["rules"][rule] = done[sel["fitted"]] = rec
    return out


def report_audit(w, rows: dict) -> dict:
    """The audit section of the report; returns {(source unit, rule): verdict after the audit}."""
    import phase10_oj as OJ

    aud = C.records(AUDIT)
    todo = audit_units()
    w("## Audit: J against S, and the rejections minimized again\n")
    w("J and S use the same covariance estimator (one criterion object per unit) and are different statistics: J is evaluated at the constants of the selection step with the pilot "
      "weight (the variance of the moments at the residuals of the cross-validated sieve 2SLS fit, one weight for every candidate); S is the minimum over the constants of the statistic "
      "whose variance is evaluated at the formula's own residuals, with the report's guards (fitted values within 3 max|y|; residuals winsorized inside the variance), searched from "
      "three starts. For every unit in which a selection is reported as rejected, the table gives both, the statistic with the formula's own residuals at the constants of the "
      "selection step (without and with the guards), and S minimized again from 24 more starts with the same guards. \"sd\": the standard deviation of the sieve residuals that the "
      "pilot weight uses, over that of the outcome.\n")
    if not aud:
        w(f"Not run ({len(todo)} units).\n")
        return {}
    w(f"Units audited: {len(aud)} of {len(todo)}.\n")
    w("| Product | Controls | Covariance | BIC term | Selected | sd | J (pilot weight) | Own residuals, same constants: no guards | with guards | S of the report | reproduced | "
      "a constant at the bound | S from more starts | Verdict of the report | after the audit |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    after = {}
    for u in todo:
        a = aud.get(u["unit"])
        if not a:
            continue
        shown = set()
        for rule, label in RULES:
            x = a["rules"].get(rule)
            if not x:
                continue
            after[(u["source"], rule)] = x["verdict_audit"]
            if x["fitted"] in shown:
                continue
            both = [lab for ru, lab in RULES if a["rules"].get(ru, {}).get("fitted") == x["fitted"]]
            shown.add(x["fitted"])
            g = lambda v: "inf" if not np.isfinite(v) else f"{v:.1f}"  # noqa: E731
            va = x["verdict_audit"]
            repro = "yes" if abs(x["S_reproduced"] - x["S_saved"]) < 1e-6 else f"no ({x['S_reproduced']:.1f})"
            w(f"| {OJ.BRANDS[u['brand']]} | {u['spec']} | {u['cov']} | {', '.join(both)} | {C.short(x['fitted'], 3)} | {a['sd_pilot_residual'] / a['sd_y']:.2f} | {x['J_pilot']:.1f} | "
              f"{g(x['own_weight_no_guards'])} | {g(x['own_weight_guards'])} | {x['S_saved']:.1f} | {repro} | "
              f"{'yes' if x['at_bound_report'] else 'no'} | {x['S_audit']:.1f} | {C.VERDICT[x['verdict_saved']]} | {C.VERDICT.get(va, va)} |")
    w("")
    w("Counts of the verdicts after the audit (a rejection that the larger search overturns becomes the verdict that the other statistics of the report give):\n")
    w("| Covariance | BIC term | Rejected in the report | Still rejected after the audit | Overturned |")
    w("|---|---|---|---|---|")
    for c in COVS:
        for rule, label in RULES:
            rej = [k for k, r in rows.items() if r["cov"] == c and r[rule]["diagnostic"]["verdict"] == "rejected"]
            got = [k for k in rej if (k, rule) in after]
            still = sum(after[(k, rule)] == "rejected" for k in got)
            w(f"| {COV_LABEL[c]} | {label} | {len(rej)} | {still}" + (f" (of {len(got)} audited)" if len(got) != len(rej) else "") + f" | {len(got) - still} |")
    w("")
    over = [(k, rule) for (k, rule), v in after.items() if v != "rejected"]
    if over:
        name = lambda k: f"{OJ.BRANDS[rows[k]['brand']]}, {rows[k]['spec']}, {COV_LABEL[rows[k]['cov']]}"  # noqa: E731
        w("Overturned: " + "; ".join(f"{name(k)} ({dict(RULES)[rule]}): {C.VERDICT.get(after[(k, rule)], after[(k, rule)])}" for k, rule in over)
          + ". In these the report's search had stopped with a constant at the bound of the cube; the verdict after the audit is the one the report gives when the selection "
          "passes and a non-rejected candidate is more than 0.2 standard deviations away.\n")
    return after


def report_domain(w, rows: dict) -> None:
    """The domain check of the selections under every covariance (records written by phase20_domain.py)."""
    recs = [r for r in C.read(DOMAIN) if r.get("source") == "orange juice, covariances of Phase 20"] if DOMAIN.exists() else []
    w("## Domain of the selections under each covariance\n")
    if not recs:
        w("Not run (`phase20_domain.py --part run` adds these formulas when `oj.jsonl` exists).\n")
        return
    w("`symiv.domain.check_domain` on the selection of every unit (both BIC conventions), on the central interval of prices (1st to 99th percentile), on the range of the sample "
      "and on that range extended by 10% on each side; written by `phase20_domain.py`. A violation is a pole, an invalid operation or a non-finite value.\n")
    w("| Covariance | Selections checked | Violation on the central interval | on the sample range | on the extended range | With an active kink |")
    w("|---|---|---|---|---|---|")
    cov_of = lambda r: r["label"].split(", ")[2]  # noqa: E731
    for c in COVS:
        rs = [r for r in recs if cov_of(r) == c]
        bad = lambda name: sum(not r["reports"][name]["ok"] for r in rs)  # noqa: E731
        w(f"| {COV_LABEL[c]} | {len(rs)} | {bad('central')} | {bad('sample')} | {bad('wide')} | {sum(bool(r['kinks']) for r in rs)} |")
    w("")
    bad = [r for r in recs if not r["reports"]["wide"]["ok"]]
    if bad:
        w("| Run | Formula | Prices: minimum, 1st percentile, 99th percentile, maximum | Smallest interval with a violation | Violations | Store-weeks with a price below the pole / within 0.05 of it |")
        w("|---|---|---|---|---|---|")
        for r in bad:
            name = next(n for n in ("central", "sample", "wide") if not r["reports"][n]["ok"])
            iv = r["intervals"]
            pole = r.get("poles_in_sample")
            w(f"| {r['label']} | {C.short(r['expr'])} | {iv['sample'][0]:.3g}, {iv['central'][0]:.3g}, {iv['central'][1]:.3g}, {iv['sample'][1]:.3g} | {name} | "
              f"{'; '.join(r['reports'][name]['violations'])} | " + ("; ".join(f"pole at {q['at']:.4g} ({'inside' if q['inside'] else 'outside'} the range of the sample): {q['below']} below, {q['near']} within 0.05 (of {r['n']})"
                                                    + (f", largest |fitted value| among these {q['max_abs_fitted_near']:.3g}" if q.get("max_abs_fitted_near") is not None else "") for q in pole) if pole else "–") + " |")
        w("")
    else:
        w("No selection has a violation on any of the three intervals.\n")


def report() -> None:
    import phase10_oj as OJ

    rows = C.records(PATH)
    L: list[str] = []
    w = L.append
    w("# Phase 20: orange juice with a covariance that allows dependence across weeks (not pre-specified)\n")
    w("Written by `experiments/phase20_oj.py`, whose docstring states the estimators. 11 products × the controls \"promo\" and \"cross\"; K = 6; the "
      "candidates of the method (plain front and templates) of the saved runs, rescored under each covariance of the moments. HAC: the Bartlett-kernel "
      "estimator over the week sums of the moment contributions, 4, 8 and 13 lags.\n")
    w(f"Units run: {len(rows)} of {len(units())}.\n")
    by = {c: [r for r in rows.values() if r["cov"] == c] for c in COVS}
    saved = {(r["brand"], r["spec"]): r for r in (json.loads(l) for l in (C.HERE / "phase12" / "apps_oj.jsonl").open(encoding="utf-8"))}
    wk = by["week"]
    if wk:
        same_f = sum(r["score_n"]["form"] == saved[(r["brand"], r["spec"])]["new"]["form"] for r in wk)
        same_v = sum(r["score_n"]["diagnostic"]["verdict"] == saved[(r["brand"], r["spec"])]["new"]["diagnostic"]["verdict"] for r in wk)
        w(f"Reproduction: under week clustering the selected form equals the saved one of `phase12/apps_oj.jsonl` in {same_f} of {len(wk)} runs and the verdict in {same_v}.\n")
    w("## Selection and report by covariance\n")
    for rule, label in (("score_n", "BIC term with ln n (the method)"), ("score_weeks", "BIC term with ln(number of weeks)")):
        w(f"### {label}\n")
        w("| Covariance | Runs | Concordant | Discordant | Rejected | Median number of other candidates not rejected (of the median number checked) | "
          "Same selected form as under week clustering | Constant elasticity rejected | Semi-log rejected |")
        w("|---|---|---|---|---|---|---|---|---|")
        for c in COVS:
            rs = by[c]
            if not rs:
                continue
            v = [r[rule]["diagnostic"]["verdict"] for r in rs]
            ref = {(r["brand"], r["spec"]): r[rule]["form"] for r in wk}
            both = [r for r in rs if (r["brand"], r["spec"]) in ref]
            same = sum(r[rule]["form"] == ref[(r["brand"], r["spec"])] for r in both)
            w(f"| {COV_LABEL[c]} | {len(rs)} | {v.count('identified')} | {v.count('weakly identified')} | {v.count('rejected')} | "
              f"{np.median([r[rule]['diagnostic']['n_in_set'] for r in rs]):.0f} (of {np.median([r[rule]['diagnostic']['n_checked'] for r in rs]):.0f}) | "
              f"{same} of {len(both)} | {sum(r['benchmarks']['constant elasticity']['rejected'] for r in rs)} | {sum(r['benchmarks']['semi-log']['rejected'] for r in rs)} |")
        w("")
    w("Runs in which the two BIC conventions select different forms: " + "; ".join(f"{COV_LABEL[c]} {sum(r['changed'] for r in by[c])} of {len(by[c])}" for c in COVS if by[c]) + ".\n")
    w("## Per run (BIC term with ln n)\n")
    w("| Product | Controls | Covariance | Selected | J | S (critical) | Verdict | Others not rejected | Farthest (sd) | Elasticity at the median price | "
      "S: constant elasticity | S: semi-log |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for spec in ("promo", "cross"):
        for b in OJ.BRANDS:
            for c in COVS:
                r = rows.get(f"{b}|{spec}|{c}")
                if not r:
                    continue
                a, d = r["score_n"], r["score_n"]["diagnostic"]
                bm = r["benchmarks"]
                mark = lambda t: f"{t['S']:.1f}" + (" (rejected)" if t["rejected"] else "")  # noqa: E731
                w(f"| {OJ.BRANDS[b]} | {spec} | {c} | {C.short(a['fitted'], 3)} | {a['J']:.1f} | {d['S_selected']:.1f} ({d['critical']:.1f}) | {C.VERDICT[d['verdict']]} | "
                  f"{d['n_in_set']} of {d['n_checked']} | {d['max_distance']:.2f} | {a['shape']['elasticity'][1]:.2f} | {mark(bm['constant elasticity'])} | {mark(bm['semi-log'])} |")
    w("")
    report_audit(w, rows)
    report_domain(w, rows)
    mb = [r for r in wk if "mbb" in r]
    w("## Cross-check: moving-block bootstrap of weeks\n")
    if mb:
        crit = mb[0]["critical"]
        w(f"Anderson–Rubin statistic at the constants that minimize S under week clustering, with the variance of the moments from each estimator; "
          f"rejections at the 5% level (critical value {crit:.1f}) over {len(mb)} runs. At fixed constants the statistic bounds the S statistic from above.\n")
        cols = ["week"] + [f"hac{b}" for b in BLOCKS] + [f"mbb{b}" for b in BLOCKS]
        w("| Form | " + " | ".join(cols) + " | Median ratio mbb8 / hac8 | Median ratio hac8 / week |")
        w("|---|" + "---|" * (len(cols) + 2))
        for name in ("constant elasticity", "semi-log", "selected"):
            w(f"| {name} | " + " | ".join(str(sum(r["mbb"][name][c] > crit for r in mb)) for c in cols)
              + f" | {np.median([r['mbb'][name]['mbb8'] / r['mbb'][name]['hac8'] for r in mb]):.2f} | {np.median([r['mbb'][name]['hac8'] / r['mbb'][name]['week'] for r in mb]):.2f} |")
        w("")
    else:
        w("Not run.\n")
    secs = {c: [r["seconds"] for r in by[c]] for c in COVS if by[c]}
    w("## Timings\n")
    w("Seconds per unit, median (maximum): " + "; ".join(f"{c} {np.median(v):.0f} ({max(v):.0f})" for c, v in secs.items())
      + f". Total of the units run: {sum(sum(v) for v in secs.values()) / 60:.0f} minutes.")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "audit", "report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--brands", nargs="+", type=int, default=None)
    parser.add_argument("--specs", nargs="+", default=None, choices=["promo", "cross"])
    parser.add_argument("--cov", nargs="+", default=None, choices=COVS)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    if args.part == "run":
        C.run_units(units(args.brands, args.specs, args.cov), task, PATH, args.workers, args.limit)
    elif args.part == "audit":
        C.run_units(audit_units(), audit, AUDIT, args.workers, args.limit)
    else:
        report()


if __name__ == "__main__":
    main()
