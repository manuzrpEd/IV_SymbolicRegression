"""Phase 20, part 6: the orange-juice application with a covariance of the moments that allows dependence across weeks.

    python experiments/phase20_oj.py --part run --workers 2      # resumable -> phase20/oj.jsonl (110 units)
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
    parser.add_argument("--part", required=True, choices=["run", "report"])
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
    else:
        report()


if __name__ == "__main__":
    main()
