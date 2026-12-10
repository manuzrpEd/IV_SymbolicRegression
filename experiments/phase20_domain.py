"""Phase 20, part 4: domain and economic-restriction checks of every formula reported in the applications.

    python experiments/phase20_domain.py --part run       # seconds -> phase20/domain.jsonl (rewritten each time)
    python experiments/phase20_domain.py --part report    # -> phase20/domain.md

NOT PRE-SPECIFIED: the formulas are those already reported. Fixed here before running: the intervals and the
tolerance.

For each formula, `symiv.domain.check_domain` on three intervals of its regressor in the sample of its run:
  central: the 1st to the 99th percentile (the range over which the paper draws and reads the Engel curves);
  sample:  the minimum to the maximum;
  wide:    the sample range extended by 10% of its length on each side (a stated extrapolation).
Reported: non-finite values, zeros of denominators, non-positive arguments of logarithms and of non-integer powers,
the active kinks of max/min terms with the percentile of the sample at which they fall, and for a budget share
whether the fitted share stays in [0, 1], with the number of households whose fitted share is outside.
Derivatives at kinks follow the convention of `symiv.domain.derivative` (tolerance 0.01 in the regressor): for
every formula with an active kink, the report says whether a quartile of the regressor, at which Section 9
evaluates elasticities, is within the tolerance of a kink, and gives both one-sided elasticities when it is.

Formulas covered (all read from saved records; none is refitted):
  ENIGH (budget shares; x = log expenditure): the 24 selections of the method and of the pool
    (phase12/apps_enigh.jsonl), the first-half selections of the hold-out (apps_holdout.jsonl), and for food at
    home every selected formula, every non-rejected form at its S minimizer and the pool's formula in the eight
    cells of phase17/enigh_use.json;
  FES (budget shares): the 21 selections of the method and of the pool (phase12/apps_fes.jsonl);
  orange juice (log quantity; x = price in cents per ounce): the 22 selections of both sets (apps_oj.jsonl);
  schooling (log wage; x = years + 1): the selections and all scored candidates (ak_method.json, apps_ak.jsonl);
  and, when their records exist, the selections and non-rejected forms of the other Phase 20 parts, and the
    orange-juice selections of `phase20_oj.py` under each of its five covariances and both BIC conventions (source
    "orange juice, covariances of Phase 20"; added after the first report, which had left them out). For a formula
    with a pole inside the range of its sample the record also counts the observations below the pole and within
    0.05 of it in the regressor. For every pole on the extended range the record gives whether it is inside the range
    of the sample, those two counts and the largest absolute fitted value among the observations within 0.05 of it.
The non-rejected candidates of the 24 ENIGH runs, the FES runs and the orange-juice runs other than the selection
were not saved at their S minimizers and are not covered; the food-at-home cells of phase17 are.
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings

import numpy as np

import phase20_common as C

PATH = C.OUT / "domain.jsonl"
MD = C.OUT / "domain.md"
TOL = 0.01


def formulas() -> list[dict]:
    """dict(source, label, expr, x (the regressor in the run's sample), share)."""
    import pandas as pd

    import phase10_enigh as E
    import phase10_oj as OJ
    import phase6_ak as AK

    P12 = C.HERE / "phase12"
    rd = lambda name: [json.loads(l) for l in (P12 / name).open(encoding="utf-8")]  # noqa: E731
    out = []
    d = E.load()
    t = d["logexp"].to_numpy(float)
    kids = d["menores"].to_numpy()
    em = {"all": np.ones(len(d), bool), "nokids": kids == 0, "kids": kids > 0}
    for r in rd("apps_enigh.jsonl"):
        share, sub = r["key"].split("|")
        for tag, name in (("new", "method"), ("old", "pool")):
            out.append(dict(source="ENIGH, 24 runs", label=f"{share}, {sub}, {name} ({C.VERDICT[r[tag]['verdict']]})", expr=r[tag]["expr"], x=t[em[sub]], share=True))
    for r in rd("apps_holdout.jsonl"):
        for tag, name in (("new", "method"), ("old", "pool")):
            if not r.get(tag):  # the method's first-half selection is not determined from what was saved
                continue
            out.append(dict(source="ENIGH, hold-out", label=f"{r['key']}, first half, {name}", expr=r[tag]["expr"], x=t, share=True))
    p17 = C.phase17()
    data = C.enigh(("S0", *C.STRATA))
    for cell, a in p17["analysis"].items():
        x = data[a["sample"]]["X"][:, 0]
        out.append(dict(source="ENIGH food at home, phase17", label=f"{cell}, selected ({C.VERDICT[a['verdict']]})", expr=a["selected"]["expr"], x=x, share=True))
        for m in a["set"]:
            out.append(dict(source="ENIGH food at home, phase17", label=f"{cell}, non-rejected form at its S minimizer", expr=m["fitted"], x=x, share=True))
        for name in ("wl", "quad", "pooled"):
            if name in a["estimators"]:
                out.append(dict(source="ENIGH food at home, phase17", label=f"{cell}, {name}", expr=a["estimators"][name]["expr"], x=x, share=True))
    fes = pd.read_csv(C.HERE.parent / "data" / "engel95.csv")
    fx, fk = fes["logexp"].to_numpy(float), fes["nkids"].to_numpy(float)
    fm = {"all": np.ones(len(fes), bool), "nokids": fk == 0, "kids": fk > 0}
    for r in rd("apps_fes.jsonl"):
        share, sub = r["key"].split("|")
        for tag, name in (("new", "method"), ("old", "pool")):
            out.append(dict(source="FES", label=f"{share}, {sub}, {name} ({C.VERDICT[r[tag]['verdict']]})", expr=r[tag]["expr"], x=fx[fm[sub]], share=True))
    for r in rd("apps_oj.jsonl"):
        x = OJ.load(r["brand"], r["spec"])["X"][:, 0]
        for tag, name in (("new", "method"), ("old", "pool")):
            out.append(dict(source="orange juice", label=f"product {r['brand']}, {r['spec']}, {name}", expr=r[tag]["fitted"], x=x, share=False))
    _, X, _, _ = AK.load()
    ak = json.loads((P12 / "ak_method.json").read_text())
    for name, v in ak["sets"].items():
        for i, c in enumerate(v["scored"]):
            out.append(dict(source="schooling", label=f"{name}: " + ("selected" if i == 0 else f"candidate {i + 1}"), expr=c["expr"], x=X[:, 0], share=False))
    for r in rd("apps_ak.jsonl"):
        out.append(dict(source="schooling", label=f"{r['set']}: pool's selection", expr=r["old"]["expr"], x=X[:, 0], share=False))
    # the other parts of Phase 20, when run
    x0 = data["S0"]["X"][:, 0]
    for fname in ("exclusion.jsonl", "weighted.jsonl", "stability.jsonl"):
        for unit, r in C.records(C.OUT / fname).items():
            for key, a in ([("", r["analysis"])] if "analysis" in r else list(r.get("analyses", {}).items())):
                if not isinstance(a, dict) or "selected" not in a:
                    continue
                tag = f"{unit} {key}".strip()
                out.append(dict(source=f"Phase 20, {fname[:-6]}", label=f"{tag}, selected ({C.VERDICT[a['verdict']]})", expr=a["selected"]["expr"], x=x0, share=True))
                for m in a["set"]:
                    out.append(dict(source=f"Phase 20, {fname[:-6]}", label=f"{tag}, non-rejected form", expr=m["fitted"], x=x0, share=True))
    import phase20_oj as O20

    xs: dict = {}
    for unit, r in C.records(O20.PATH).items():
        key = (r["brand"], r["spec"])
        if key not in xs:
            xs[key] = OJ.load(*key)["X"][:, 0]
        for rule, name in O20.RULES:
            if rule == "score_weeks" and not r["changed"]:
                continue
            a = r[rule]
            out.append(dict(source="orange juice, covariances of Phase 20", expr=a["fitted"], x=xs[key], share=False,
                            label=f"product {r['brand']}, {r['spec']}, {r['cov']}, {name} ({C.VERDICT[a['diagnostic']['verdict']]})"))
    return out


def check(f: dict) -> dict:
    from symiv.domain import check_domain, derivative, _fn, _canon

    x = f["x"]
    lo, hi = float(x.min()), float(x.max())
    p1, p99 = (float(v) for v in np.quantile(x, [0.01, 0.99]))
    pad = 0.1 * (hi - lo)
    iv = dict(central=(p1, p99), sample=(lo, hi), wide=(max(lo - pad, 1e-9) if lo > 0 else lo - pad, hi + pad))
    rec = dict(source=f["source"], label=f["label"], expr=f["expr"], share=f["share"], n=int(len(x)), intervals=iv, reports={})
    for name, (a, b) in iv.items():
        try:
            rec["reports"][name] = check_domain(f["expr"], a, b, share=f["share"]).to_dict()
        except Exception as exc:
            rec["reports"][name] = dict(violations=[f"the check failed: {type(exc).__name__}: {exc}"], ok=False, kinks=[])
    g = _fn(_canon(f["expr"]))
    vals = g(x)
    rec["sample_nonfinite"] = int((~np.isfinite(vals)).sum())
    if f["share"]:
        rec["households_below_0"], rec["households_above_1"] = int((vals < 0).sum()), int((vals > 1).sum())
    with np.errstate(all="ignore"):
        fitted = np.abs(_fn(_canon(f["expr"]))(x))
    rec["poles_in_sample"] = [dict(at=float(q["at"]), inside=bool(lo <= q["at"] <= hi), below=int((x < q["at"]).sum()), near=int((np.abs(x - q["at"]) <= 0.05).sum()),
                                   max_abs_fitted_near=float(np.nanmax(fitted[np.abs(x - q["at"]) <= 0.05])) if (np.abs(x - q["at"]) <= 0.05).any() else None)
                              for q in rec["reports"]["wide"].get("poles", [])]  # the poles on the extended range; "inside": within the range of the sample
    kinks = [k for k in rec["reports"]["sample"].get("kinks", []) if k["active"]]
    rec["kinks"] = [dict(at=k["at"], percentile=float(100 * np.mean(x <= k["at"])), left=k["left"], right=k["right"]) for k in kinks]
    rec["quartiles_near_kink"] = []
    for level, q in zip((25, 50, 75), np.quantile(x, [0.25, 0.5, 0.75])):
        dr = derivative(f["expr"], float(q), kinks=[k["at"] for k in kinks], tol=TOL)
        if dr["near_kink"]:
            lev = float(g(np.array([dr["kink"]]))[0])
            rec["quartiles_near_kink"].append(dict(level=level, at=float(q), kink=dr["kink"], left=dr["left"], right=dr["right"],
                                                   elasticity_left=1 + dr["left"] / lev, elasticity_right=1 + dr["right"] / lev))
    return rec


def run() -> None:
    C.OUT.mkdir(exist_ok=True)
    fs = formulas()
    seen, recs = set(), []
    for f in fs:
        k = (f["source"], f["label"], f["expr"])
        if k in seen:
            continue
        seen.add(k)
        recs.append(check(f))
    PATH.write_text("\n".join(json.dumps(r, default=float) for r in recs) + "\n", encoding="utf-8")
    print(f"{len(recs)} formulas checked -> {PATH}")


def report() -> None:
    recs = C.read(PATH)
    L: list[str] = []
    w = L.append
    w("# Phase 20: domain and economic-restriction checks of the reported formulas (not pre-specified)\n")
    w("Written by `experiments/phase20_domain.py` with `symiv.domain`. Intervals of the regressor in the sample of each run: central (1st–99th "
      "percentile), sample (minimum to maximum), wide (the sample range extended by 10% of its length on each side). A budget share is also "
      "required to stay in [0, 1]. The check is numerical (a grid of 4,001 points and bisection).\n")
    w("## Counts\n")
    w("| Source | Formulas | Violation on the central interval | on the sample range | on the wide interval | With an active kink in the sample range | "
      "Fitted share outside [0, 1] for at least one household |")
    w("|---|---|---|---|---|---|---|")
    sources = list(dict.fromkeys(r["source"] for r in recs))
    for s in sources + ["all"]:
        rs = [r for r in recs if s == "all" or r["source"] == s]
        bad = lambda name: sum(not r["reports"][name]["ok"] for r in rs)  # noqa: E731
        out01 = sum(bool(r.get("households_below_0", 0) or r.get("households_above_1", 0)) for r in rs)
        w(f"| {s} | {len(rs)} | {bad('central')} | {bad('sample')} | {bad('wide')} | {sum(bool(r['kinks']) for r in rs)} | {out01 if any(r['share'] for r in rs) else '–'} |")
    w("")
    for name, title in (("central", "Violations on the central interval (1st–99th percentile)"), ("sample", "Violations on the sample range that are not on the central interval"),
                        ("wide", "Violations on the wide interval that are not on the sample range")):
        w(f"## {title}\n")
        prev = {"central": None, "sample": "central", "wide": "sample"}[name]
        rows = [r for r in recs if not r["reports"][name]["ok"] and (prev is None or r["reports"][prev]["ok"])]
        if not rows:
            w("None.\n")
            continue
        w("| Source | Run | Formula | Interval | Violations | Households outside [0, 1] or non-finite |")
        w("|---|---|---|---|---|---|")
        for r in rows:
            a, b = r["intervals"][name]
            hh = f"{r.get('households_below_0', 0)} below 0, {r.get('households_above_1', 0)} above 1, {r['sample_nonfinite']} non-finite of {r['n']}" if r["share"] \
                else f"{r['sample_nonfinite']} non-finite of {r['n']}"
            w(f"| {r['source']} | {r['label']} | {C.short(r['expr'])} | [{a:.3g}, {b:.3g}] | {'; '.join(r['reports'][name]['violations'])} | {hh} |")
        w("")
    w("## Active kinks of max/min terms\n")
    w("The percentile is the share of the run's sample at or below the kink. Left and right: the one-sided derivatives of the formula at the kink.\n")
    w("| Source | Run | Formula | Kink at (percentile) | Left derivative | Right derivative |")
    w("|---|---|---|---|---|---|")
    for r in recs:
        for k in r["kinks"]:
            w(f"| {r['source']} | {r['label']} | {C.short(r['expr'])} | {k['at']:.4g} ({k['percentile']:.1f}) | {k['left']:.4g} | {k['right']:.4g} |")
    w("")
    near = [r for r in recs if r["quartiles_near_kink"]]
    w(f"## Quartiles within {TOL} of an active kink\n")
    w(f"{len(near)} of {len(recs)} formulas have a quartile of the regressor within {TOL} of an active kink; for these the derivative and the elasticity at that "
      "quartile are not defined, and the two one-sided values are:\n")
    for r in near:
        for qk in r["quartiles_near_kink"]:
            w(f"- {r['source']}, {r['label']}, {C.short(r['expr'])}: the {qk['level']}th percentile ({qk['at']:.4f}) is {abs(qk['at'] - qk['kink']):.4f} from the kink at "
              f"{qk['kink']:.4f}; derivative {qk['left']:.4g} (left) and {qk['right']:.4g} (right)"
              + (f"; elasticity {qk['elasticity_left']:.3f} and {qk['elasticity_right']:.3f}" if r["share"] else "") + ".")
    w("")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "report"])
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    run() if args.part == "run" else report()


if __name__ == "__main__":
    main()
