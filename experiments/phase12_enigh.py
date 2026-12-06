"""Phase 12: the ENIGH food-at-home Engel curve across instrument sets and household sizes.

    python experiments/phase12_enigh.py            # resumable -> experiments/phase12/enigh_bases.json, enigh_bases.md

The application of `phase10_enigh.py` selects with K = 32 spline instruments in the log of household wages. On real
data the law is unlikely to be exactly in the formula class, and the selected formula then depends on the instrument
set. This script scores the saved candidates of the full-sample run again (no new search) with K = 8, 16, 24 and 48
instruments, and, with the default K of each subsample, within three groups of household size (three members or
fewer, four, five or more), since household size shifts the food share and is not a regressor of the formula.

For each variant: the selected formula, the verdict, the S tests of the Working-Leser and quadratic forms, the S
test of the form selected in the baseline (its constants refitted under the variant), and the distance between the
selected function and the baseline's, RMS over the households of the variant in standard deviations of the baseline
function. Everything else (the rule, the clustering by primary sampling unit, the report) is that of Phase 10.
"""

from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import phase10_enigh as E  # noqa: E402
from phase6_engel import run_one  # noqa: E402
from phase11_checks import selection_s_test  # noqa: E402

from symiv.criteria import clustered, gmm_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402

OUT = Path(__file__).parent / "phase12"
SHARE = "food_home"
KS = (8, 16, 24, 48)
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def main() -> None:
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(exist_ok=True)
    d = E.load()
    base = json.loads((E.OUT_DIR / "enigh.json").read_text())[f"{SHARE}|all"]
    y, X, Z, psu = d[SHARE].to_numpy(float), d[["logexp"]].to_numpy(float), d[["logwages"]].to_numpy(float), d["upm"].to_numpy()
    size = d["tot_integ"].to_numpy()
    everyone = np.ones(len(d), bool)
    variants = [(f"K = {K}", everyone, K) for K in KS] + [("three members or fewer", size <= 3, None), ("four members", size == 4, None),
                                                          ("five members or more", size >= 5, None)]
    path = OUT / "enigh_bases.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    f_base = parametrize(base["selected"]["s05"]["expr"], 1)
    for name, m, K in variants:
        if name in res:
            continue
        t = time.time()
        r = run_one(y[m], X[m], Z[m], searched=base["searched"], clusters=psu[m], K=K)
        crit = clustered(gmm_criterion(Z[m], K), psu[m])
        S, critical = selection_s_test(base["selected"]["s05"]["expr"], X[m], y[m], crit)
        f_sel = parametrize(r["selected"]["s05"]["expr"], 1)
        fb = f_base(X[m])
        r.update(households=int(m.sum()), baseline_form=dict(S=S, critical=critical, rejected=bool(S > critical)),
                 distance=float(np.sqrt(np.mean((f_sel(X[m]) - fb) ** 2)) / fb.std()))
        res[name] = r
        path.write_text(json.dumps(res, indent=1, default=float))
        print(f"{name:24s} n={r['n']:5d} K={r['K']:2d} {r['verdict']:18s} {r['selected']['s05']['expr'][:70]:70s} dist={r['distance']:.3f} {time.time() - t:4.0f}s", flush=True)

    rows = [("K = 32 (the application)", dict(base, households=base["n"], distance=0.0,
                                               baseline_form=dict(S=base["S_selected"], critical=base["critical"], rejected=base["S_selected"] > base["critical"])))]
    rows += [(name, res[name]) for name, _, _ in variants if name in res]
    out = ["# Phase 12: the food-at-home Engel curve of ENIGH 2022 across instrument sets and household sizes\n",
           "The candidates are those of the full-sample run of Phase 10; nothing is searched again. Distances are RMS over the "
           "households of the row, in standard deviations of the baseline function.\n",
           "| Variant | Households | K | First-stage F | Selected formula | Verdict | S of the selection (critical) | Distance from the baseline function | "
           "Baseline form refitted: S | Working–Leser: S | Quadratic: S |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for name, r in rows:
        mark = lambda t: f"{t['S']:.1f}{' (rejected)' if t['rejected'] else ''}"  # noqa: E731
        out.append(f"| {name} | {r['households']} | {r['K']} | {r['first_stage_F']:.0f} | `{r['selected']['s05']['expr']}` | {VERDICT[r['verdict']]} | "
                   f"{r['S_selected']:.1f} ({r['critical']:.1f}) | {r['distance']:.3f} | {mark(r['baseline_form'])} | {mark(r['tests']['wl'])} | {mark(r['tests']['quad'])} |")
    (OUT / "enigh_bases.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("done", flush=True)


if __name__ == "__main__":
    main()
