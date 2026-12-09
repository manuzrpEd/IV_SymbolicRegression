"""Phase 20, part 3: search stability in the food-at-home application; the multi-search protocol applied.

    python experiments/phase20_stability.py --part search                # five searches, one after another -> phase20/stability_fronts.json
    python experiments/phase20_stability.py --part run --workers 2       # analyses, resumable -> phase20/stability.jsonl
    python experiments/phase20_stability.py --part report                # -> phase20/stability.md
    (--only analyse:1 analyse:pooled compare restricts the units by prefix)

NOT PRE-SPECIFIED: the application had been read. Fixed here before any run: the number of searches, their
settings, the pooling rule and what is compared.

The search is stochastic. The application reported one search (the saved front of phase10/enigh.json). Protocol,
on all 32,007 households, unweighted, clustered by sampling unit, K = 32:
  1. Five independent squared-error PySR searches with the settings of the application (phase4.SEARCH) and no seed
     (`random_state` not set: each search draws its own). They are run one after another in one process; a search
     uses all the cores.
  2. Each front, with the eleven templates, is analysed by `phase17_enigh.analyse_one` (selection, report, check,
     non-rejected forms at their S minimizers, functionals): units analyse:1 ... analyse:5.
  3. The five fronts are pooled with the templates into one candidate set, analysed the same way: analyse:pooled.
     The scoring keeps one candidate per distinct form, so a form found by several searches enters once. The pooled
     analysis is the output of the protocol; the five single-search analyses measure what one search would have
     given. The saved search of the application is not among the five; its analysis (phase17, S0|U) is shown for
     reference and is not pooled.
  4. Unit compare: the root-mean-square difference over the sample between every pair of selected functions, in
     standard deviations of the pooled selection's fitted values, and the largest absolute difference between
     the 1st and 99th percentiles of expenditure.
Reported: the selected form and verdict of each search and of the pool, how many of the five agree with the pool in
form, in verdict and to within 0.1 standard deviations, and the share and elasticity at the median, the signs of
f'' at the quartiles and the range over the non-rejected forms from each.

Measured times are in the report. The pooled analysis scores more candidates and takes longer than a single one.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings

import numpy as np

import phase20_common as C

PATH = C.OUT / "stability.jsonl"
FRONTS = C.OUT / "stability_fronts.json"
MD = C.OUT / "stability.md"
N_SEARCH = 5


def load_fronts() -> dict:
    return json.loads(FRONTS.read_text(encoding="utf-8")) if FRONTS.exists() else {}


def search(limit: int | None) -> None:
    from phase4 import SEARCH
    from symiv.search import pareto_front, plain_regressor

    s = C.enigh()["S0"]
    fronts = load_fronts()
    C.OUT.mkdir(exist_ok=True)
    todo = [k for k in range(1, N_SEARCH + 1) if str(k) not in fronts][:limit]
    for k in todo:
        t0 = time.time()
        model = plain_regressor(**SEARCH)
        model.fit(s["X"], s["y"])
        exprs, _ = pareto_front(model)
        fronts[str(k)] = dict(plain=[str(e) for e in exprs], plain_pick=str(model.sympy()), seconds=time.time() - t0, finished=C.stamp())
        FRONTS.write_text(json.dumps(fronts, indent=1), encoding="utf-8")
        print(f"{C.stamp()} search {k}: {len(exprs)} formulas on the front, {time.time() - t0:.0f} s (the first includes the start of Julia)", flush=True)


def units() -> list[dict]:
    return [dict(unit=f"analyse:{k}") for k in range(1, N_SEARCH + 1)] + [dict(unit="analyse:pooled"), dict(unit="compare")]


def task(u: dict) -> dict:
    import phase17_enigh as P17

    s = C.enigh()["S0"]
    fronts = load_fronts()
    if u["unit"] == "compare":
        rows = C.records(PATH)
        sel = {k.split(":")[1]: r["analysis"]["selected"]["expr"] for k, r in rows.items() if k.startswith("analyse:")}
        sel["saved"] = C.phase17()["analysis"]["S0|U"]["selected"]["expr"]
        if "pooled" not in sel:
            raise RuntimeError("run analyse:pooled first")
        x = s["X"][:, 0]
        vals = {k: P17.of_expr(e)(x) for k, e in sel.items()}
        sd = float(vals["pooled"].std())
        grid = np.linspace(*np.quantile(x, [0.01, 0.99]), 400)
        gv = {k: P17.of_expr(e)(grid) for k, e in sel.items()}
        names = list(sel)
        return dict(sd=sd, names=names, rms={a: {b: float(np.sqrt(np.mean((vals[a] - vals[b]) ** 2)) / sd) for b in names} for a in names},
                    max_abs_central={a: {b: float(np.max(np.abs(gv[a] - gv[b]))) for b in names} for a in names})
    key = u["unit"].split(":")[1]
    if key == "pooled":
        missing = [k for k in range(1, N_SEARCH + 1) if str(k) not in fronts]
        if missing:
            raise RuntimeError(f"searches {missing} have not been run")
        front = dict(plain=[e for k in range(1, N_SEARCH + 1) for e in fronts[str(k)]["plain"]], plain_pick=fronts["1"]["plain_pick"])
    else:
        front = fronts[key]
    a = P17.analyse_one("S0", "U", s, front)
    q = np.array(a["quantiles"])
    a["selected"]["curvature_quartiles"] = C.curvature(P17.of_expr(a["selected"]["expr"]), q)
    for m in a["set"]:
        m["curvature_quartiles"] = C.curvature(P17.of_expr(m["fitted"]), q)
    return dict(analysis=a, n_front=len(front["plain"]))


def report() -> None:
    rows, fronts = C.records(PATH), load_fronts()
    L: list[str] = []
    w = L.append
    w("# Phase 20: search stability in the food-at-home application (not pre-specified)\n")
    w("Written by `experiments/phase20_stability.py`, whose docstring is the protocol: five independent unseeded searches on all 32,007 households, each analysed "
      "with the templates, and the five fronts pooled with the templates. Unweighted, clustered by sampling unit.\n")
    w(f"Searches run: {len(fronts)} of {N_SEARCH}" + (": " + ", ".join(f"{k}: {v['seconds']:.0f} s, {len(v['plain'])} formulas" for k, v in sorted(fronts.items())) if fronts else "") + ".\n")
    an = {k.split(":")[1]: r for k, r in rows.items() if k.startswith("analyse:")}
    ref = C.phase17()["analysis"]["S0|U"]
    table = [("saved search (reference)", ref, None)] + [(f"search {k}", an[k]["analysis"], an[k]) for k in map(str, range(1, N_SEARCH + 1)) if k in an]
    if "pooled" in an:
        table.append(("five fronts pooled", an["pooled"]["analysis"], an["pooled"]))
    w("| Candidates | Selected formula | S (critical) | Verdict | Check | After the check | Forms not rejected | Share at the median | range over the non-rejected | "
      "Elasticity at the median | range over the non-rejected | f'' at p25, p50, p75: selected | non-rejected forms |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for label, a, _ in table:
        fs, rg = a["selected"]["functionals"], a["set_range"]
        rr = lambda n: f"{rg[n][0]:.3f} to {rg[n][1]:.3f}" if rg else "–"  # noqa: E731
        cq = a["selected"].get("curvature_quartiles")
        signs = ", ".join("/".join(sorted({m["curvature_quartiles"]["signs"][j] for m in a["set"]})) for j in range(3)) if cq and a["set"] else "–"
        w(f"| {label} | {C.short(a['selected']['expr'])} | {a['S_selected']:.1f} ({a['critical']:.1f}) | {C.VERDICT[a['verdict']]} | {a['check']['dev']:.3f} | "
          f"{a['amended_verdict']} | {len(a['set'])} of {a['n_candidates'] + 1} | {fs['share_q50']:.3f} | {rr('share_q50')} | {fs['elast_q50']:.3f} | {rr('elast_q50')} | "
          f"{', '.join(cq['signs']) if cq else fs['curvature_sign'] + ' (median only)'} | {signs} |")
    w("")
    for label, a, _ in table:
        w(f"- {label}, forms not rejected: " + ("; ".join(f"{C.short(m['fitted'])} (S {m['S']:.1f}, elasticity {C.f3(m['functionals']['elast_q50'])})" for m in a["set"]) or "none"))
    w("")
    singles = [an[k]["analysis"] for k in map(str, range(1, N_SEARCH + 1)) if k in an]
    if singles:
        forms = [a["selected"]["form"] for a in singles]
        el = [a["selected"]["functionals"]["elast_q50"] for a in singles]
        sh = [a["selected"]["functionals"]["share_q50"] for a in singles]
        w("## Agreement\n")
        w(f"- Distinct selected forms among the {len(singles)} single searches: {len(set(forms))}; verdicts after the check: "
          + ", ".join(f"{v}: {[a['amended_verdict'] for a in singles].count(v)}" for v in sorted({a['amended_verdict'] for a in singles})) + ".")
        w(f"- Selected formula's share at the median over the single searches: {min(sh):.3f} to {max(sh):.3f}; elasticity at the median: {min(el):.3f} to {max(el):.3f}; "
          f"signs of f'' at the median: {', '.join(sorted({a['selected']['functionals']['curvature_sign'] for a in singles}))}.")
        w(f"- Same form as the saved search's selection: {sum(f == ref['selected']['form'] for f in forms)} of {len(singles)}.")
        if "pooled" in an:
            p = an["pooled"]["analysis"]
            w(f"- Same form as the pooled selection: {sum(f == p['selected']['form'] for f in forms)} of {len(singles)}; same verdict after the check: "
              f"{sum(a['amended_verdict'] == p['amended_verdict'] for a in singles)} of {len(singles)}.")
        cmp_ = rows.get("compare")
        if cmp_:
            r = cmp_["rms"]["pooled"]
            ks = [k for k in cmp_["names"] if k not in ("pooled", "saved")]
            w(f"- Distance from the pooled selection (root mean square over the sample, in standard deviations of its fitted values): "
              + ", ".join(f"search {k} {r[k]:.3f}" for k in ks) + f", saved search {r['saved']:.3f}; within 0.1: {sum(r[k] <= 0.1 for k in ks)} of {len(ks)}.")
            m = cmp_["max_abs_central"]
            w(f"- Largest absolute difference of the share between two selections between the 1st and 99th percentiles of expenditure: "
              f"{max(m[a][b] for a in cmp_['names'] for b in cmp_['names']):.3f}.")
        w("")
    w("## Timings\n")
    for k, r in rows.items():
        w(f"- {k}: {r['seconds']:.0f} s" + (f" ({r['n_front']} front members)" if "n_front" in r else ""))
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["search", "run", "report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", nargs="+", default=None)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    if args.part == "search":
        search(args.limit)
    elif args.part == "run":
        us = [u for u in units() if not args.only or any(u["unit"].startswith(p) for p in args.only)]
        C.run_units([u for u in us if u["unit"] != "compare"], task, PATH, args.workers, args.limit)
        if any(u["unit"] == "compare" for u in us):
            C.run_units([dict(unit="compare")], task, PATH, 1)
    else:
        report()


if __name__ == "__main__":
    main()
