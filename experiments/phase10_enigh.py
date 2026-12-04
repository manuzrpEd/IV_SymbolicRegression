"""Phase 10: Engel curves on Mexico's household income and expenditure survey, ENIGH 2022 (README §8.3, §12.9).

    python experiments/fetch_data.py --only enigh        # data/enigh2022.csv (INEGI open microdata)
    python experiments/phase10_enigh.py                   # resumable; -> experiments/phase10/enigh.json, enigh.md
    python experiments/phase10_enigh.py --reanalyze       # the selection, tests and report again from the saved searches
    python experiments/phase10_enigh.py --holdout         # -> enigh_holdout.json, enigh_holdout.md

The Engel application of phase6_engel.py on a sample twenty times larger: the design of Blundell, Chen & Kristensen
(2007), budget share = f0(log total expenditure) + u with log earnings as the instrument, on a survey they did not
use. The purpose is a real case in which the instrument is strong and the sample is large enough for the report to
say more than "weakly identified".

Sample (fixed before any run): nuclear households (`clase_hog` = 2) whose head is aged 25 to 55, with positive wage
and salary income and positive monetary expenditure; 32,007 of the survey's 90,102 households. Outcome: the share of
a category in quarterly current monetary expenditure (`gasto_mon`). Regressor: log of that expenditure in hundreds of
pesos. Instrument: log of the household's quarterly wages and salaries (`sueldos`) in hundreds of pesos. Subsamples:
all, without and with members under 18 (`menores`). The survey weights are not used.

The method is that of phase6_engel.py (plain PySR, PySR distilled from the sieve-2SLS curve, the library path and the
templates; pilot-weight J, BIC and the structure term; the identification report; the S tests of the Working-Leser
and quadratic forms), with one difference: the weights and the S tests are clustered by primary sampling unit
(`upm`; 9,003 of them), since households of one unit are sampled together.

Hold-out check (--holdout). The primary sampling units are split at random into two halves. The whole method, search
included, is run on the first half; the selected formula, with the constants estimated on the first half, is then
tested on the second by the Anderson-Rubin statistic of its moment conditions (chi-squared with K degrees of freedom
if the formula and its constants are right; the estimation error of the constants makes the test reject somewhat too
often, so passing it is the conservative outcome). The Working-Leser and quadratic forms are fitted and tested the
same way.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from phase6_engel import FORMS, run_one, write_report  # noqa: E402

from symiv.criteria import clustered, gmm_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm  # noqa: E402
from symiv.identification import ar_statistic  # noqa: E402

HERE = Path(__file__).parent
DATA = HERE.parent / "data" / "enigh2022.csv"
OUT_DIR = HERE / "phase10"
SHARES = {"food_home": "ali_dentro", "food_away": "ali_fuera", "clothing": "vesti_calz", "energy": "energia",
          "public_transport": "publico", "vehicle_fuel": "combus", "communications": "comunica", "leisure": "esparci"}
SUBSAMPLES = ("all", "nokids", "kids")


def load() -> pd.DataFrame:
    df = pd.read_csv(DATA, dtype={"folioviv": str, "upm": str, "est_dis": str})
    d = df[(df["clase_hog"] == 2) & df["edad_jefe"].between(25, 55) & (df["sueldos"] > 0) & (df["gasto_mon"] > 0)].reset_index(drop=True)
    d["logexp"] = np.log(d["gasto_mon"] / 100.0)
    d["logwages"] = np.log(d["sueldos"] / 100.0)
    for name, col in SHARES.items():
        d[name] = d[col] / d["gasto_mon"]
    return d


def holdout(d: pd.DataFrame, shares: list[str], seed: int = 0) -> None:
    from scipy.stats import chi2

    psus = np.unique(d["upm"].to_numpy())
    first = set(np.random.default_rng(seed).permutation(psus)[: len(psus) // 2])
    a = d["upm"].isin(first).to_numpy()
    b = ~a
    X, Z, psu = d[["logexp"]].to_numpy(float), d[["logwages"]].to_numpy(float), d["upm"].to_numpy()
    crit_b = clustered(gmm_criterion(Z[b]), psu[b])
    critical = float(chi2.ppf(0.95, crit_b.K))
    path = OUT_DIR / "enigh_holdout.json"
    results = json.loads(path.read_text()) if path.exists() else {}
    for share in shares:
        if share in results:
            continue
        y = d[share].to_numpy(float)
        r = run_one(y[a], X[a], Z[a], clusters=psu[a], seed=seed)
        crit_a = clustered(gmm_criterion(Z[a]), psu[a])
        out = dict(n_fit=int(a.sum()), n_test=int(b.sum()), K=crit_b.K, critical=critical, verdict=r["verdict"],
                   selected=r["selected"]["s05"]["expr"], sources=r["selected"]["s05"]["sources"], S_fit=r["S_selected"],
                   critical_fit=r["critical"], n_in_set=r["n_in_set"], n_candidates=r["n_candidates"], max_distance=r["max_distance"])
        f = parametrize(out["selected"], 1)
        out["AR_test"] = float(ar_statistic(f, X[b], y[b], crit_b, f.values))
        for key, (_, e) in FORMS.items():
            form = parametrize(e, 1)
            fit = fit_gmm(form, X[a], y[a], crit_a, n_starts=4)
            out[key] = dict(expr=str(form.expr(fit.theta)), AR_test=float(ar_statistic(form, X[b], y[b], crit_b, fit.theta)))
        results[share] = out
        path.write_text(json.dumps(results, indent=1))
        print(f"{share:18s} {out['verdict']:18s} AR on the other half: selected {out['AR_test']:.1f}, WL {out['wl']['AR_test']:.1f}, "
              f"quadratic {out['quad']['AR_test']:.1f} (critical {critical:.1f})  {out['selected'][:70]}", flush=True)
    L = ["# Phase 10: hold-out check of the ENIGH Engel curves\n",
         f"The primary sampling units are split at random into two halves ({next(iter(results.values()))['n_fit']} and "
         f"{next(iter(results.values()))['n_test']} households). The method, search included, is run on the first half. Each formula, "
         "with the constants estimated on the first half, is tested on the second by the Anderson–Rubin statistic of its moment "
         f"conditions, clustered by primary sampling unit (K = {crit_b.K}; 5% critical value {critical:.1f}).\n",
         "| Share | Selected on the first half | Verdict there | AR on the second half: selected | Working–Leser | Quadratic |", "|---|---|---|---|---|---|"]
    mark = lambda v: f"{v:.1f}" + (" **rejected**" if v > critical else "")  # noqa: E731
    for share in SHARES:
        if share in results:
            o = results[share]
            L.append(f"| {share} | `{o['selected']}` ({'+'.join(o['sources'])}) | {o['verdict']} ({o['n_in_set']}/{o['n_candidates']} not rejected, "
                     f"farthest {o['max_distance']:.2f} sd) | {mark(o['AR_test'])} | {mark(o['wl']['AR_test'])} | {mark(o['quad']['AR_test'])} |")
    (OUT_DIR / "enigh_holdout.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print("holdout done", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--shares", nargs="+", default=list(SHARES), choices=list(SHARES))
    parser.add_argument("--subsamples", nargs="+", default=list(SUBSAMPLES), choices=SUBSAMPLES)
    parser.add_argument("--reanalyze", action="store_true")
    parser.add_argument("--holdout", action="store_true")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    OUT_DIR.mkdir(exist_ok=True)

    d = load()
    if args.holdout:
        holdout(d, args.shares)
        return
    kids = d["menores"].to_numpy()
    masks = {"all": np.ones(len(d), bool), "nokids": kids == 0, "kids": kids > 0}
    X_all, Z_all, psu = d[["logexp"]].to_numpy(float), d[["logwages"]].to_numpy(float), d["upm"].to_numpy()
    json_path = OUT_DIR / "enigh.json"
    results = json.loads(json_path.read_text()) if json_path.exists() else {}
    for sub in args.subsamples:
        for share in args.shares:
            k = f"{share}|{sub}"
            if k in results and not args.reanalyze:
                continue
            m = masks[sub]
            t = time.time()
            searched = results[k].get("searched") if k in results else None
            r = results[k] = run_one(d[share].to_numpy(float)[m], X_all[m], Z_all[m], searched=searched, clusters=psu[m])
            r["zero_share"] = float((d[share].to_numpy()[m] == 0).mean())
            json_path.write_text(json.dumps(results, indent=1))
            print(f"{k:24s} n={r['n']:5d} F={r['first_stage_F']:5.0f} {r['verdict']:18s} pick={r['selected']['s05']['expr'][:60]:60s} "
                  f"WL {'rej' if r['tests']['wl']['rejected'] else 'ok '}  quad {'rej' if r['tests']['quad']['rejected'] else 'ok '}  {time.time() - t:4.0f}s", flush=True)
    source = (f"`data/enigh2022.csv`: ENIGH 2022 (INEGI), {len(d)} nuclear households with a head aged 25–55 and wage income, "
              f"{int((kids == 0).sum())} without members under 18 and {int((kids > 0).sum())} with; {d['upm'].nunique()} primary sampling "
              "units, by which the weights and the S tests are clustered; instrument: log household wages and salaries")
    ordered = {k: results[k] for sub in SUBSAMPLES for s in SHARES if (k := f"{s}|{sub}") in results}
    print(write_report(ordered, source, OUT_DIR / "enigh.md", shares=tuple(SHARES), instrument="the household's log wages and salaries",
                       labels={"all": "all households", "nokids": "no members under 18", "kids": "with members under 18"},
                       title="Phase 10: Engel curves on ENIGH 2022 (Mexico), 32,007 households"))
    print("enigh done", flush=True)


if __name__ == "__main__":
    main()
