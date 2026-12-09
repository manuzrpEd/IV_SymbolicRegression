"""Summary of defect_a_rows_v2.jsonl (written by defect_a_cf_deviation.py --part run). Prints; writes nothing.

    python experiments/phase22_checks/defect_a_report.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T = 0.10
R_all = [json.loads(l) for l in (HERE / "defect_a_rows_v2.jsonl").open()]
deg = [r for r in R_all if r["fx_sd"] < 1e-8 * r["y_sd"] or not np.isfinite(r["coded"]["dev"])]
R = [r for r in R_all if r not in deg]
by, seeds = {}, {}
for r in R_all:
    by[r["stratum"]] = by.get(r["stratum"], 0) + 1
    seeds[r["seed"]] = seeds.get(r["seed"], 0) + 1
conc = [r for r in R if r["verdict"] == "identified"]
print(f"{len(R_all)} runs; by stratum {by}; by seed {seeds}; laws {len({r['law'] for r in R_all})}")
print(f"degenerate (the formula is constant on the sample up to rounding, or its values are not finite; dev is astronomically large or inf in every variant): {len(deg)}: "
      f"{[(r['stratum'], r['law'], r['form'], r['verdict'], r['coded']['dev']) for r in deg]}")
print(f"used below: {len(R)} runs, of which the report is concordant in {len(conc)}; amended positive as coded: {sum(r['coded']['dev'] <= T for r in conc)}")
print(f"coded now against the saved record: max |dev - saved| = {max(abs(r['coded']['dev'] - r['saved']['dev']) for r in R):.3g}; df differs in "
      f"{sum(r['coded']['df'] != r['saved']['df'] for r in R)}")
print(f"analytic gradient not available (sympy derivative not evaluable): {sum(r['an'] is None for r in R)} runs")

C6 = "1e-06"
VARS = [("coded, rows permuted", lambda r: r["perm"]), ("fd lstsq cut 1e-8", lambda r: r["fd"]["by_cut"]["1e-08"]),
        ("fd lstsq cut 1e-6 (reimpl.)", lambda r: r["fd"]["by_cut"][C6]), ("fd lstsq cut 1e-4", lambda r: r["fd"]["by_cut"]["0.0001"]),
        ("fd QR all dirs, cut 1e-6", lambda r: r["fd_qr"]["by_cut"][C6]), ("fd QR all dirs, cut 1e-4", lambda r: r["fd_qr"]["by_cut"]["0.0001"]),
        ("fd svd8 (noise dropped) 1e-6", lambda r: r["fd_svd8"]["by_cut"][C6]), ("fd svd8 cut 1e-4", lambda r: r["fd_svd8"]["by_cut"]["0.0001"]),
        ("fd svd8 cut 1e-8", lambda r: r["fd_svd8"]["by_cut"]["1e-08"]),
        ("analytic lstsq cut 1e-6", lambda r: r["an"]["by_cut"][C6] if r["an"] else None), ("analytic lstsq cut 1e-4", lambda r: r["an"]["by_cut"]["0.0001"] if r["an"] else None),
        ("analytic lstsq cut 1e-8", lambda r: r["an"]["by_cut"]["1e-08"] if r["an"] else None),
        ("analytic svd8 cut 1e-6", lambda r: r["an_svd8"]["by_cut"][C6] if r["an_svd8"] else None)]


def compare(name, get, ref=lambda r: r["coded"], show=True):
    rs = [r for r in R if get(r) is not None and ref(r) is not None]
    dd = np.array([abs(get(r)["dev"] - ref(r)["dev"]) for r in rs])
    fl = [r for r in rs if (get(r)["dev"] <= T) != (ref(r)["dev"] <= T)]
    flc = [r for r in fl if r["verdict"] == "identified"]
    nc = sum(r["verdict"] == "identified" for r in rs)
    print(f"  {name:30s} N {len(rs)}: dev<=0.10 changes in {len(fl)}; amended verdict changes {len(flc)} of {nc} concordant "
          f"(to positive {sum(get(r)['dev'] <= T for r in flc)}, to withheld {sum(get(r)['dev'] > T for r in flc)}); max |d dev| {dd.max():.4f}; "
          f"> 1e-6: {int(np.sum(dd > 1e-6))}, > 0.001: {int(np.sum(dd > 1e-3))}, > 0.005: {int(np.sum(dd > 5e-3))}, > 0.01: {int(np.sum(dd > 1e-2))}, > 0.02: {int(np.sum(dd > 2e-2))}; "
          f"df differs in {sum(get(r)['df'] != ref(r)['df'] for r in rs)}")
    if show:
        for r in fl:
            print(f"        flip: {r['stratum']} {r['law']} {r['seed']} {r['form']} [{r['verdict']}] {ref(r)['dev']:.4f} -> {get(r)['dev']:.4f}, error of the formula {r['error']:.3f}")


print("\nA. Each variant against the check as coded:")
for nm, g in VARS:
    compare(nm, g)
print("\nB. The robust variants against one another (reference: fd gradient, nuisance basis orthonormalized with the rounding-noise directions dropped, cut 1e-6):")
ref = VARS[6][1]
for nm, g in VARS[7:] + VARS[4:5]:
    compare(nm, g, ref, show=False)

print("\nC. Relative singular values of the residualized spline in log X, as coded (fd gradient, lstsq), 5 per run:")
edges = [0, 1e-14, 1e-12, 1e-10, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0000001]
for key, label in (("fd", "as coded"), ("fd_svd8", "fd, noise directions dropped")):
    allrel = np.array([a for r in R for a in r[key]["rel"]])
    h, _ = np.histogram(allrel, bins=edges)
    print(f"  {label}: " + ", ".join(f"[{edges[i]:g},{edges[i + 1]:.0e}): {h[i]}" for i in range(len(h))))
    km = np.array([min((a for a in r[key]["rel"] if a > 1e-6), default=np.nan) for r in R])
    print(f"    smallest kept value per run: min {np.nanmin(km):.3g}, 5th pct {np.nanquantile(km, .05):.3g}, 25th {np.nanquantile(km, .25):.3g}, median {np.nanmedian(km):.3g}; "
          f"in (1e-6, 1e-5]: {int(np.sum(km <= 1e-5))}; in (1e-6, 1e-4]: {int(np.sum(km <= 1e-4))} of {len(R)}; runs with any value in [1e-7, 1e-4]: "
          f"{sum(any(1e-7 <= a <= 1e-4 for a in r[key]['rel']) for r in R)}; in [1e-7, 1e-6] (just below the cut): {sum(any(1e-7 <= a <= 1e-6 for a in r[key]['rel']) for r in R)}; "
          f"df: {dict(zip(*[x.tolist() for x in np.unique([sum(a > 1e-6 for a in r[key]['rel']) for r in R], return_counts=True)]))}")
sp = [r for r in R if r["coded"]["df"] != ref(r)["df"]]
print(f"\nD. Runs in which the coded check keeps a direction that the robust variant does not have (df differs): {len(sp)} of {len(R)}; of the concordant {sum(r['verdict'] == 'identified' for r in sp)} of {len(conc)}")
fm = {}
for r in sp:
    fm[r["form"]] = fm.get(r["form"], 0) + 1
print("   forms:", dict(sorted(fm.items(), key=lambda t: -t[1])[:12]))
d = np.array([ref(r)["dev"] - r["coded"]["dev"] for r in sp])
if len(d):
    print(f"   robust minus coded deviation in these runs: mean {d.mean():+.4f}, median {np.median(d):+.4f}, min {d.min():+.4f}, max {d.max():+.4f}; robust larger in {int(np.sum(d > 1e-6))}, smaller in {int(np.sum(d < -1e-6))}")
d2 = np.array([ref(r)["dev"] - r["coded"]["dev"] for r in R if r not in sp])
print(f"   in the other {len(d2)} runs: max |robust - coded| = {np.abs(d2).max():.2g}")
a_c = sum(r["coded"]["dev"] <= T for r in conc)
a_r = sum(ref(r)["dev"] <= T for r in conc)
w = lambda rs: sum(r["error"] <= 0.2 for r in rs)  # noqa: E731
pc, pr = [r for r in conc if r["coded"]["dev"] <= T], [r for r in conc if ref(r)["dev"] <= T]
print(f"\nE. Amended positive verdicts in the sample: coded {a_c} (within 0.2 sd of the law: {w(pc)}), robust {a_r} (within 0.2: {w(pr)}); grid 'out' only: coded "
      f"{sum(r['grid'] == 'out' for r in pc)} (within 0.2: {w([r for r in pc if r['grid'] == 'out'])}), robust {sum(r['grid'] == 'out' for r in pr)} (within 0.2: {w([r for r in pr if r['grid'] == 'out'])})")
m = sorted(abs(r["coded"]["dev"] - T) for r in R)
print(f"   coded deviation within 0.005 of the threshold: {sum(x < 0.005 for x in m)} runs; within 0.02: {sum(x < 0.02 for x in m)}; within 0.04: {sum(x < 0.04 for x in m)}")
