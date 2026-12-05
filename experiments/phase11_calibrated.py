"""Phase 11: a simulation calibrated to the ENIGH application (size and power of the clustered S test, and the verdict).

    python experiments/phase11_calibrated.py --part A [--shard i --of k]   # tests only; -> phase11/calibrated-A.jsonl
    python experiments/phase11_calibrated.py --part B [--shard i --of k]   # the whole method; -> phase11/calibrated-B.jsonl
    python experiments/phase11_calibrated.py --report                      # -> phase11/calibrated.md

Both parts are resumable: one json line is appended per finished replication, and finished ones are skipped.

Design (fixed before any replication was run).

Population. The food-at-home sample of phase10_enigh.py, all households (n = 32,007; share of food at home y,
X = log expenditure, Z = log wages, clusters = primary sampling units `upm`). For a planted law f_P:
  1. its constants are fitted on the real data by the application's GMM (`fit_gmm`, two-step, n_starts = 4, with the
     application's criterion: K = 32 spline instruments in Z, moment variances clustered by `upm`);
  2. residuals u = y - f_P(X);
  3. recentring: u_c = u - A A'u, where A is the orthonormal instrument basis of the criterion on the real sample
     (the OLS residual of u on b_K(Z)). The sample moments A'u_c are then exactly zero, so in the population that
     the resampling draws from, f_P satisfies the K moment conditions of that basis exactly. u_c stays correlated
     with X, heteroskedastic and dependent within a sampling unit as in the data.
A replication r draws primary sampling units with replacement (numpy seed 1000 + r; as many draws as there are
units), keeps each drawn unit's rows (X, Z, u_c) together, gives each drawn copy its own cluster label, and sets
y* = f_P(X*) + u_c*. The number of households therefore varies a little across replications. The criterion of a
replication is rebuilt from Z* as the application would (K from n*, quantile knots of Z*), so its basis differs
slightly from the one used for the recentring.

Planted laws: (WL) the Working-Leser line a + b x; (Q) the quadratic a + b x + c x^2; (K) the formula the application
selected for food at home in the full sample, a + b / Max(c, x) (expression from experiments/phase10/enigh.json).

Part A (tests only, no searches): R = 500 replications per planted law. In each, the three forms WL, Q and K are
fitted and S-tested as the application does. WL and Q: the code of `run_one`'s tests (fit_gmm with n_starts = 4 from
the constants of `FORMS`; `s_statistic` with envelope 3 max|y|, no cap). K is not among `FORMS`, so it is tested the
way `identification_report` tests the selected formula (fit_gmm with the default starts from the expression's
constants, here the planted K constants; `s_statistic` with the same envelope and the report's winsorizing cap in
the weight). Critical value: chi-squared, K degrees of freedom, 5% (the application's); the rejection with K - p
degrees of freedom is reported next to it.

Part B (the whole method): 20 replications per planted law, each a call of `run_one(y*, X*, Z*, seed=r,
clusters=labels*)`, the application's call with the search seed r. Recorded: the verdict; the selected formula
(BIC + structure, `selected["s05"]`); whether it has the planted form (`symiv.recovery.form_recovered` against the
planted law: its constants refitted to the noise-free f_P reproduce it to 1e-4 sd with no more constants); the RMS
distance between the selected function and f_P over the real sample's X, in units of sd(f_P(X)); the run's own S
tests of WL and Q.

Seeds: replication r uses numpy seed 1000 + r for the resampling in both parts (so replication r of Part B is the
same sample as replication r of Part A); the searches get seed r; the optimizers of Part A use the application's
default seed 0.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).parent))
from phase6_engel import FORMS, run_one  # noqa: E402
from phase10_enigh import load  # noqa: E402

from symiv.criteria import clustered, gmm_criterion  # noqa: E402
from symiv.dgp.laws import Law  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import s_statistic  # noqa: E402
from symiv.recovery import form_recovered  # noqa: E402

HERE = Path(__file__).parent
OUT_DIR = HERE / "phase11"
SHARE = "food_home"
LAWS = ("wl", "quad", "kink")
LABEL = {"wl": "WL", "quad": "Q", "kink": "K"}
R_A, R_B = 500, 20
SEED0 = 1000
CAP_FACTOR = 5.0  # identification_report's default


def start_exprs() -> dict[str, str]:
    """The expressions whose constants are fitted on the real data: FORMS for WL and Q, the application's selection for K."""
    selected = json.loads((HERE / "phase10" / "enigh.json").read_text())[f"{SHARE}|all"]["selected"]["s05"]["expr"]
    return {"wl": FORMS["wl"][1], "quad": FORMS["quad"][1], "kink": selected}


def population() -> dict:
    """The real sample, the planted laws with their constants fitted on it, and the recentred residuals of each."""
    d = load()
    y, X, Z, psu = d[SHARE].to_numpy(float), d[["logexp"]].to_numpy(float), d[["logwages"]].to_numpy(float), d["upm"].to_numpy()
    crit = clustered(gmm_criterion(Z), psu)
    path = OUT_DIR / "population.json"
    saved = json.loads(path.read_text()) if path.exists() else {}
    laws = {}
    for key, e in start_exprs().items():
        if key not in saved:
            form = parametrize(e, 1)
            fit = fit_gmm(form, X, y, crit, n_starts=4)
            u = y - form(X, fit.theta)
            u_c = u - crit.A @ (crit.A.T @ u)
            fP = form(X, fit.theta)
            saved[key] = dict(start=e, expr=str(form.expr(fit.theta)), theta=fit.theta.tolist(), J=fit.J, K=crit.K, n=len(y),
                              sd_f=float(fP.std()), sd_u=float(u.std()), sd_u_c=float(u_c.std()), sd_projection=float((u - u_c).std()),
                              corr_u_c_x=float(np.corrcoef(u_c, X[:, 0])[0, 1]), n_psu=int(len(np.unique(psu))))
            path.write_text(json.dumps(saved, indent=1))
        form = parametrize(saved[key]["start"], 1)
        theta = np.array(saved[key]["theta"])
        fP = form(X, theta)
        u = y - fP
        laws[key] = dict(form=form, theta=theta, expr=saved[key]["expr"], fP=fP, u_c=u - crit.A @ (crit.A.T @ u),
                         law=Law(key, 1, form.form, form.params, tuple(float(t) for t in theta)))
    _, codes = np.unique(psu, return_inverse=True)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(codes.max() + 2))
    rows = [order[bounds[g]:bounds[g + 1]] for g in range(codes.max() + 1)]
    return dict(y=y, X=X, Z=Z, rows=rows, laws=laws, info=saved)


def draw(pop: dict, key: str, r: int):
    """Replication r of planted law `key`: a cluster bootstrap of (X, Z, u_c), with y* = f_P(X*) + u_c*."""
    rng = np.random.default_rng(SEED0 + r)
    G = len(pop["rows"])
    picks = rng.integers(0, G, G)
    idx = np.concatenate([pop["rows"][g] for g in picks])
    labels = np.repeat(np.arange(G), [len(pop["rows"][g]) for g in picks])
    law = pop["laws"][key]
    return law["fP"][idx] + law["u_c"][idx], pop["X"][idx], pop["Z"][idx], labels


def cap_for(resid: np.ndarray, y: np.ndarray) -> float:
    """The winsorizing cap of identification_report (its default cap_factor)."""
    cap_n = max(CAP_FACTOR, float(np.sqrt(2 * np.log(len(y)))))
    r = np.abs(resid)
    return max(cap_n * max(1.4826 * float(np.median(r)), 1e-8 * float(np.std(y))), float(np.quantile(r, 0.995)))


def tests(y, X, Z, labels, kink_expr: str) -> dict:
    """The S tests of the three forms, as the application computes them (module docstring)."""
    crit = clustered(gmm_criterion(Z), labels)
    envelope = 3 * float(np.max(np.abs(y)))
    out = dict(n=len(y), K=crit.K)
    for key, (_, e) in FORMS.items():  # run_one's tests
        form = parametrize(e, 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4)
        S, theta_s = s_statistic(form, X, y, crit, fit.theta, envelope=envelope)
        out[key] = dict(S=float(S), J=float(fit.J), p=form.n_constants, theta=np.asarray(theta_s).tolist())
    form = parametrize(kink_expr, 1)  # identification_report's test of the selected formula
    fit = fit_gmm(form, X, y, crit, bound=10.0, seed=0)
    f_hat = form(X, fit.theta)
    cap = cap_for(y - f_hat if np.all(np.isfinite(f_hat)) else y - y.mean(), y)
    S, theta_s = s_statistic(form, X, y, crit, fit.theta, 10.0, seed=0, envelope=envelope, cap=cap)
    out["kink"] = dict(S=float(S), J=float(fit.J), p=form.n_constants, theta=np.asarray(theta_s).tolist())
    return out


def done(path: Path) -> set:
    if not path.exists():
        return set()
    return {(rec["law"], rec["r"]) for line in path.read_text(encoding="utf-8").splitlines() if line.strip() for rec in [json.loads(line)]}


def append(path: Path, rec: dict) -> None:
    with path.open("ab", buffering=0) as fh:  # one write per record, so shards appending to the same file do not interleave
        fh.write((json.dumps(rec) + "\n").encode("utf-8"))


def run(part: str, shard: int, of: int, limit: int | None) -> None:
    pop = population()
    path = OUT_DIR / f"calibrated-{part}.jsonl"
    R = R_A if part == "A" else R_B
    tasks = [(r, key) for r in range(R) for key in LAWS]
    tasks = [t for i, t in enumerate(tasks) if i % of == shard]
    n_run = 0
    for r, key in tasks:
        if (key, r) in done(path):
            continue
        if limit is not None and n_run >= limit:
            break
        t = time.time()
        y, X, Z, labels = draw(pop, key, r)
        law = pop["laws"][key]
        if part == "A":
            rec = dict(law=key, r=r, **tests(y, X, Z, labels, pop["laws"]["kink"]["expr"]))
            msg = "  ".join(f"{LABEL[k]} {rec[k]['S']:6.1f}" for k in LAWS)
        else:
            res = run_one(y, X, Z, seed=r, clusters=labels)
            sel = res["selected"]["s05"]["expr"]
            rec_form = form_recovered(sel, law["law"], pop["X"])
            f_sel = parametrize(sel, 1)(pop["X"])
            dist = float(np.sqrt(np.mean((f_sel - law["fP"]) ** 2)) / law["fP"].std())
            rec = dict(law=key, r=r, verdict=res["verdict"], selected=sel, form_recovered=bool(rec_form.recovered),
                       rel_error=float(rec_form.rel_error), p_selected=int(rec_form.n_constants), distance=dist,
                       wl_rejected=res["tests"]["wl"]["rejected"], quad_rejected=res["tests"]["quad"]["rejected"], run=res)
            msg = f"{res['verdict']:18s} form {'yes' if rec['form_recovered'] else 'no '} dist {dist:.3f}  {sel[:70]}"
        rec["seconds"] = time.time() - t
        append(path, rec)
        n_run += 1
        print(f"{part} {LABEL[key]:2s} r={r:3d} n={len(y)} {msg}  {rec['seconds']:.0f}s", flush=True)
    print(f"part {part} shard {shard}/{of} done", flush=True)


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return np.nan, np.nan
    z = 1.959964
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(c - h, 0.0), min(c + h, 1.0)


def rate(k: int, n: int) -> str:
    if n == 0:
        return "–"
    lo, hi = wilson(k, n)
    return f"{k / n:.3f} [{lo:.3f}, {hi:.3f}]"


def frac(k: int, n: int) -> str:
    return f"{k}/{n}" if n else "–"


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()] if path.exists() else []


def report() -> str:
    info = json.loads((OUT_DIR / "population.json").read_text())
    A, B = read(OUT_DIR / "calibrated-A.jsonl"), read(OUT_DIR / "calibrated-B.jsonl")
    i0 = info["wl"]
    L = ["# Phase 11: a simulation calibrated to the ENIGH application (food at home)\n",
         "Design. The population is the application's own sample of food at home, all households "
         f"(n = {i0['n']}, {i0['n_psu']} primary sampling units, K = {i0['K']} spline instruments in log wages, tests clustered by "
         "sampling unit). For each planted law f_P its constants are fitted on the real data by the application's two-step "
         "GMM, the residuals u = y − f_P(X) are recentred by removing their projection on the criterion's instrument basis "
         "on the real sample (the OLS residual u_c of u on b_K(Z)), and a replication draws sampling units with "
         "replacement (as many as in the sample), keeps each unit's rows (X, Z, u_c) together under a new cluster label, "
         "and sets y* = f_P(X*) + u_c*. The recentring makes the K sample moments of f_P exactly zero, so f_P is the "
         "structural law of the population the replications are drawn from. It preserves the real regressor, instrument "
         "and first stage, the dependence of the error on X (endogeneity), its heteroskedasticity and skewness, "
         "and its dependence within a sampling unit; n varies slightly across replications because the "
         "units differ in size. It does not preserve whatever misspecification of f_P the K moments detected in the data "
         "(that is what is removed), nor the stratification of the survey (units are drawn from one urn); the moments "
         "hold exactly for the basis built on the real sample, while each replication rebuilds its basis from the "
         "quantiles of its own Z*, so a remainder of E[u_c | Z] outside the original spline space is not excluded; and "
         "the errors are those of the fitted law, so y* is not confined to [0, 1]. Replication r uses numpy seed "
         f"{SEED0} + r for the resampling in both parts; searches get seed r.\n",
         "| Planted law | Formula with the constants fitted on the data | J on the data | sd f_P(X) | sd u | sd of the removed projection | sd u_c | corr(u_c, X) |",
         "|---|---|---|---|---|---|---|---|"]
    for key in LAWS:
        i = info[key]
        L.append(f"| {LABEL[key]} | `{i['expr']}` | {i['J']:.1f} | {i['sd_f']:.4f} | {i['sd_u']:.4f} | {i['sd_projection']:.4f} | "
                 f"{i['sd_u_c']:.4f} | {i['corr_u_c_x']:.3f} |")
    L.append("")

    L.append("## Part A: size and power of the clustered S tests (no searches)\n")
    nA = {key: sum(a["law"] == key for a in A) for key in LAWS}
    Ks = sorted({a["K"] for a in A})
    L.append(f"Replications finished per planted law: {', '.join(f'{LABEL[k]} {nA[k]}' for k in LAWS)} of {R_A}. In each, the three "
             "forms are fitted and tested as in the application: WL and Q by the code of `run_one`'s tests; K, which is not "
             "among `FORMS`, as `identification_report` tests the selected formula (with its winsorizing cap in the weight), "
             f"starting from the planted K constants. K of the criterion across replications: {Ks}. Rejection rates at the 5% level "
             "with 95% Wilson intervals; the diagonal is size, the rest is power.\n")
    for title, df_of in (("Critical value of the application: χ² with K degrees of freedom", lambda a, f: a["K"]),
                         ("Critical value χ² with K − p degrees of freedom (p = constants of the tested form)", lambda a, f: a["K"] - a[f]["p"])):
        L += [f"### {title}\n", "| Planted law | Rejects WL | Rejects Q | Rejects K |", "|---|---|---|---|"]
        for key in LAWS:
            rows = [a for a in A if a["law"] == key]
            cells = [rate(sum(a[f]["S"] > chi2.ppf(0.95, df_of(a, f)) for a in rows), len(rows)) for f in LAWS]
            L.append(f"| {LABEL[key]} | " + " | ".join(cells) + " |")
        L.append("")
    if A:
        K0 = Ks[0]
        L += [f"### Distribution of the S statistics: median (5%, 95%)\n",
              f"For reference, χ² with {K0} degrees of freedom has median {chi2.ppf(0.5, K0):.1f} (5% {chi2.ppf(0.05, K0):.1f}, 95% {chi2.ppf(0.95, K0):.1f}); "
              f"with {K0 - 2}: {chi2.ppf(0.5, K0 - 2):.1f} ({chi2.ppf(0.05, K0 - 2):.1f}, {chi2.ppf(0.95, K0 - 2):.1f}); "
              f"with {K0 - 3}: {chi2.ppf(0.5, K0 - 3):.1f} ({chi2.ppf(0.05, K0 - 3):.1f}, {chi2.ppf(0.95, K0 - 3):.1f}).\n",
              "| Planted law | S of WL | S of Q | S of K |", "|---|---|---|---|"]
        for key in LAWS:
            rows = [a for a in A if a["law"] == key]
            cells = []
            for f in LAWS:
                s = np.array([a[f]["S"] for a in rows], float)
                n_inf = int(np.sum(~np.isfinite(s)))
                q = np.quantile(s, [0.5, 0.05, 0.95]) if len(s) else [np.nan] * 3
                cells.append(f"{q[0]:.1f} ({q[1]:.1f}, {q[2]:.1f})" + (f"; {n_inf} not finite" if n_inf else ""))
            L.append(f"| {LABEL[key]} | " + " | ".join(cells) + " |")
        L.append("")

    L.append("## Part B: the whole method, searches included\n")
    nB = {key: sum(b["law"] == key for b in B) for key in LAWS}
    L.append(f"Runs finished per planted law: {', '.join(f'{LABEL[k]} {nB[k]}' for k in LAWS)} of {R_B}. Each is `run_one` on a replication, "
             "with the clusters, as in the application. \"Planted form\": `symiv.recovery.form_recovered` (the selected formula, with its "
             "constants refitted to the noise-free f_P, reproduces it to 1e-4 sd and has no more constants). Distance: RMS of the "
             "selected function minus f_P over the real sample's X, in units of sd(f_P(X)).\n")
    L += ["| Planted law | Runs | Identified | Weakly identified | Rejected | Planted form selected | Distance: median | max | WL rejected | Q rejected | "
          "Among identified: planted form | distance: median | max |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for key in LAWS:
        rows = [b for b in B if b["law"] == key]
        if not rows:
            continue
        n = len(rows)
        ident = [b for b in rows if b["verdict"] == "identified"]
        dist = np.array([b["distance"] for b in rows])
        di = np.array([b["distance"] for b in ident])
        L.append(f"| {LABEL[key]} | {n} | {frac(len(ident), n)} | {frac(sum(b['verdict'] == 'weakly identified' for b in rows), n)} | "
                 f"{frac(sum(b['verdict'] == 'rejected' for b in rows), n)} | {frac(sum(b['form_recovered'] for b in rows), n)} | "
                 f"{np.median(dist):.3f} | {dist.max():.3f} | {frac(sum(b['wl_rejected'] for b in rows), n)} | {frac(sum(b['quad_rejected'] for b in rows), n)} | "
                 f"{frac(sum(b['form_recovered'] for b in ident), len(ident))} | "
                 + (f"{np.median(di):.3f} | {di.max():.3f} |" if len(di) else "– | – |"))
    L.append("")
    if B:
        L += ["Runs, one per line: planted law, replication, verdict (candidates not rejected / candidates, farthest in sd of the selected "
              "formula), S of the selection against the critical value, planted form or not, distance, the selected formula and its sources, seconds.\n"]
        for b in sorted(B, key=lambda b: (LAWS.index(b["law"]), b["r"])):
            run_ = b["run"]
            L.append(f"- {LABEL[b['law']]} r={b['r']}: {b['verdict']} ({run_['n_in_set']}/{run_['n_candidates']}, {run_['max_distance']:.2f} sd); "
                     f"S {run_['S_selected']:.1f} vs {run_['critical']:.1f}; WL {'rej' if b['wl_rejected'] else 'ok'}, Q {'rej' if b['quad_rejected'] else 'ok'}; "
                     f"form {'yes' if b['form_recovered'] else 'no'}; {b['distance']:.3f}; `{b['selected']}` "
                     f"({'+'.join(run_['selected']['s05']['sources'])}); {b['seconds']:.0f} s")
        L.append("")
    text = "\n".join(L) + "\n"
    (OUT_DIR / "calibrated.md").write_text(text, encoding="utf-8")
    return text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", choices=("A", "B"))
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--of", type=int, default=1)
    parser.add_argument("--limit", type=int, default=None, help="stop after this many new replications (for timing)")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    OUT_DIR.mkdir(exist_ok=True)
    if args.part:
        run(args.part, args.shard, args.of, args.limit)
    if args.report:
        print(report())


if __name__ == "__main__":
    main()
