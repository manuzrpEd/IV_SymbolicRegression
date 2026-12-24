"""Phase 40, DEVELOPMENT (post hoc): the report of `phase40_dev.py` (-> phase40/dev/report.md). Reads the records only."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).parent / "phase40" / "dev"
TIE, WITHIN = 1e-9, 0.2
HOLDS = {"37": ("base500", "base1000", "base2000", "weak", "skew"), "38": ("base", "noisy", "weak")}
FAILS = {"37": ("hfs",), "38": ("hfs2", "hfs5", "zdep", "inter")}
NAME = {"37": "Phase 37 (first evaluation)", "38": "Phase 38 (second evaluation)"}
MAIN = ["cf", "cf_u2", "F_cv", "F_u2", "L_cv", "L_u2", "Lib_cv", "Lib_u2", "T_cv", "T_u2", "G5_cv", "G5_u2", "G10_cv", "G10_u2", "Gall_cv", "Gall_u2",
        "GL5_cv", "GL5_u2", "GL10_cv", "GL10_u2", "A5", "Aall", "AL5", "FA_cv", "FA_u2", "pl", "pl_cv", "pl_u2", "plt", "plt_cv", "plt_u2",
        "fp", "fp_cv", "fp_u2", "sw", "sw_cv", "sw_u2"]
SHORT = ["cf", "F_cv", "F_u2", "L_u2", "G5_cv", "G5_u2", "G10_u2", "GL5_u2", "GL10_u2", "Aall", "pl", "fp", "fp_u2", "sw"]
CIS = (["R5", "Fp_cv", "Fp_u2"] + [f"{h}{a}_{g}" for h in "GW" for a in ("5", "10", "L5", "L10") for g in ("cv", "u2")] + ["A5", "pl", "plt", "fp"])
GATE_OF = {"R5": "F_cv", "Fp_cv": "F_cv", "Fp_u2": "F_u2"} | {f"W{a}_{g}": f"G{a}_{g}" for a in ("5", "10", "L5", "L10") for g in ("cv", "u2")}


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        try:
            out.append(json.loads(line))
        except json.JSONDecodeError:
            pass
    return out


def load(design: str) -> list[dict]:
    seen, R = set(), []
    for r in read(OUT / f"records_{design}.jsonl"):
        k = (r["d"], r["law"], r["n"], r["cell"], r["index"])
        if "error" in r or k in seen:
            continue
        seen.add(k)
        e = r["est"]
        for g in ("cv", "u2"):  # the average of all candidates where the selected formula passes the gate, the spline elsewhere
            e[f"FA_{g}"] = dict(E=e["Aall"]["E"], f=e["Aall"]["f"], rep=True) if e[f"F_{g}"]["rep"] else dict(E=e["cf"]["E"], f=e["cf"]["f"], rep=False)
        R.append(r)
    return R


def val(r: dict, name: str, metric: str = "error"):
    e = r["est"].get(name)
    v = None if e is None else e["E"].get(metric)
    return None if v is None or not np.isfinite(v) else float(v)


def med(v) -> str:
    v = [x for x in v if x is not None]
    return "-" if not v else f"{np.median(v):.3f}"


def pct(k: int, n: int) -> str:
    return "-" if not n else f"{k} of {n} ({100 * k / n:.0f}%)"


def paired(R, a: str, b: str) -> str:
    x = [(val(r, a), val(r, b)) for r in R]
    x = [(p, q) for p, q in x if p is not None and q is not None]
    return f"{sum(p < q - TIE for p, q in x)} / {sum(p > q + TIE for p, q in x)}"


def accuracy(R, names) -> list[str]:
    L = ["| estimator | samples | reported | reported within 0.2 | function | elasticity | closer / farther than F_cv | than cf |", "|---|---:|---|---|---:|---:|---|---|"]
    for a in names:
        rs = [r for r in R if a in r["est"]]
        if not rs:
            continue
        gated = "rep" in rs[0]["est"][a]
        rep = [r for r in rs if r["est"][a].get("rep")]
        L.append(f"| {a} | {len(rs)} | {pct(len(rep), len(rs)) if gated else ''} | {pct(sum((val(r, a) or 9) <= WITHIN for r in rep), len(rep)) if gated else ''} | "
                 f"{med([val(r, a) for r in rs])} | {med([val(r, a, 'elast_rms') for r in rs])} | {paired(rs, a, 'F_cv')} | {paired(rs, a, 'cf')} |")
    return L


def medians(R, names, by, values) -> list[str]:
    L = ["| " + by + " | samples | " + " | ".join(names) + " |", "|---|---:|" + "---:|" * len(names)]
    for v in values:
        rs = [r for r in R if r[by] == v]
        if rs:
            L.append(f"| {v} | {len(rs)} | " + " | ".join(f"{med([val(r, a) for r in rs])} / {med([val(r, a, 'elast_rms') for r in rs])}" for a in names) + " |")
    return L


def tests_table(R) -> list[str]:
    L = ["| object | group | samples | lack of fit cv: df 0 | rejects | lack of fit u2: df 0 | rejects | J rejects | either (cv) | either (u2) |", "|---|---|---:|---:|---|---:|---|---|---|---|"]
    for what, get in (("true form", lambda r: r.get("true")), ("selected formula", lambda r: r["est"]["F_sel"]["t"]), ("pl", lambda r: r["est"]["pl"]["t"]),
                      ("fp", lambda r: r["est"]["fp"]["t"])):
        for g in "ABCN":
            ts = [get(r) for r in R if r["group"] == g and get(r) is not None]
            if not ts:
                continue
            rej = lambda k: pct(sum(t[k][2] < 0.05 for t in ts if t[k][1] > 0), sum(t[k][1] > 0 for t in ts))  # noqa: E731
            L.append(f"| {what} | {g} | {len(ts)} | {sum(t['cv'][1] == 0 for t in ts)} | {rej('cv')} | {sum(t['u2'][1] == 0 for t in ts)} | {rej('u2')} | {rej('J')} | "
                     f"{pct(sum(t['cv'][2] < 0.05 or t['J'][2] < 0.05 for t in ts), len(ts))} | {pct(sum(t['u2'][2] < 0.05 or t['J'][2] < 0.05 for t in ts), len(ts))} |")
    return L


def coverage(R, group: str) -> list[str]:
    L = ["| interval | samples | intervals | covers (median point) | median length | covers (interior average) | where reported: intervals | covers | median length |",
         "|---|---:|---:|---|---:|---|---:|---|---:|"]
    rs = [r for r in R if r["group"] in group and r.get("ci") and r["med_defined"]]
    for c in CIS:
        rows = {False: [[], [], []], True: [[], [], []]}
        n_s = 0
        for r in rs:
            q, d = r["ci"].get(c), r["d"]
            if q is None or any(x is None for x in q["lo"] + q["hi"]):
                continue
            n_s += 1
            rep = r["est"].get(GATE_OF.get(c, c), {}).get("rep")
            for cond in (False, True):
                if cond and not rep:
                    continue
                rows[cond][0] += [lo <= t <= hi for t, lo, hi in zip(r["truth"][:d], q["lo"][:d], q["hi"][:d])]
                rows[cond][1].append(float(np.mean(np.subtract(q["hi"][:d], q["lo"][:d]))))
                rows[cond][2] += [lo <= t <= hi for t, lo, hi in zip(r["truth"][d:], q["lo"][d:], q["hi"][d:])]
        a, b = rows[False], rows[True]
        L.append(f"| {c} | {n_s} | {len(a[0])} | {pct(sum(a[0]), len(a[0]))} | {med(a[1])} | {pct(sum(a[2]), len(a[2]))} | {len(b[0])} | {pct(sum(b[0]), len(b[0]))} | {med(b[1])} |")
    return L


def pooled() -> list[str]:
    R = [r for r in read(OUT / "pooled.jsonl") if "error" not in r]
    if not R:
        return []
    names = ["F_cv", "F_u2", "G5_cv", "G5_u2", "G10_cv", "G10_u2", "Gall_u2", "A5", "Aall"]
    L = ["## The searches pooled (54 samples of Phase 37: base1000, seed index 0; three runs of the three searches)", "",
         f"Samples: {len(R)}. Per estimator: the median function error with the fronts of run 0 (the run of Phase 37), the median over the three runs, and with the "
         "nine fronts pooled; `same verdict`: reported in all three runs or in none; `spread`: the sd over the three runs of the elasticity at the median "
         "point, divided by the half-length of the bootstrap interval of Phase 37 (record `B`), median over samples and regressors.", ""]
    for g in ("A", "B", "C", "ABC"):
        rs = [r for r in R if r["group"] in g]
        L += [f"### Group {g} ({len(rs)} samples)", "", "| estimator | run 0 | median of runs | pooled | closer / farther pooled than run 0 | same verdict | reported pooled | spread |", "|---|---:|---:|---:|---|---:|---:|---:|"]
        for a in names:
            e0 = [r["run0"][a]["E"].get("error") for r in rs]
            em = [float(np.median([r[f"run{k}"][a]["E"].get("error") for k in (0, 1, 2)])) for r in rs]
            ep = [r["runpool"][a]["E"].get("error") for r in rs]
            cl = f"{sum(p < q - TIE for p, q in zip(ep, e0))} / {sum(p > q + TIE for p, q in zip(ep, e0))}"
            gated = "rep" in rs[0]["run0"][a]
            same = sum(len({bool(r[f'run{k}'][a].get('rep')) for k in (0, 1, 2)}) == 1 for r in rs) if gated else ""
            repp = sum(bool(r["runpool"][a].get("rep")) for r in rs) if gated else ""
            ratio = []
            for r in rs:
                d = r["d"]
                if r["B"]["undefined"]:
                    continue
                for j in range(d):
                    f = [r[f"run{k}"][a]["f"][j] for k in (0, 1, 2)]
                    half = (r["B"]["hi"][j] - r["B"]["lo"][j]) / 2
                    if None not in f and half > 0:
                        ratio.append(float(np.std(f, ddof=1)) / half)
            L.append(f"| {a} | {med(e0)} | {med(em)} | {med(ep)} | {cl} | {same} | {repp} | {med(ratio)} |")
        L.append("")
    return L


def report() -> None:
    L = ["# Phase 40, development (post hoc): gated averages, a richer lack-of-fit test, rivals with the control function, pooled searches", "",
         "Written by `experiments/phase40_dev.py --part report`. Computed after the results of Phases 37 and 38 had been read, on their samples; it decides "
         "what a later evaluation tests and is not evidence. Names: the docstring of `phase40_dev.py`. `_cv`: gate with the lack of fit against the basis "
         "of cross-validation (the procedure's); `_u2`: against the basis two steps up the grid. Errors: function error; elasticity error (`elast_rms`). "
         f"Closer / farther: by more than {TIE:g}. Every variant that was run is in the tables.", ""]
    for design in ("37", "38"):
        R = load(design)
        if not R:
            continue
        nb = sum(bool(r.get("ci")) for r in R)
        secs = [r["secs"]["total"] for r in R]
        L += [f"# {NAME[design]}", "",
              f"Samples: {len(R)} ({nb} with bootstraps). The refit selects the formula of the record in {sum(r['same'] for r in R)}; the tests of `symiv.gated` equal those of "
              f"`symiv.lackfit` at the selected formula in {sum(r['tests_same'] for r in R)}. Compute: {sum(secs) / 3600:.1f} worker-hours; median {np.median(secs):.0f} s per sample, "
              f"{np.median([r['secs']['total'] for r in R if r.get('ci')] or [0]):.0f} s with bootstraps.", ""]
        groups = "ABCN" if design == "38" else "ABC"
        for block, cells in (("the condition holds", HOLDS[design]), ("the condition fails", FAILS[design])):
            RB = [r for r in R if r["cell"] in cells]
            for g in groups:
                rs = [r for r in RB if r["group"] == g]
                if rs:
                    L += [f"## Accuracy, {block} ({', '.join(cells)}), group {g}", ""] + accuracy(rs, MAIN) + [""]
            L += [f"## Median errors (function / elasticity) by cell, {block}", ""]
            for g in groups:
                rs = [r for r in RB if r["group"] == g]
                if rs:
                    L += [f"Group {g}", ""] + medians(rs, SHORT, "cell", cells) + [""]
            L += [f"## Median errors (function / elasticity) by number of regressors, {block}", ""]
            for g in groups:
                rs = [r for r in RB if r["group"] == g]
                if rs:
                    L += [f"Group {g}", ""] + medians(rs, SHORT, "d", (1, 2, 3)) + [""]
            L += [f"## The tests at 5%, {block}: rejections among the tests with degrees of freedom", ""] + tests_table(RB) + [""]
            for g in ("A", "B", "C", "N", "AB"):
                if any(r["group"] in g and r.get("ci") for r in RB):
                    L += [f"## Coverage of the 95% intervals, {block}, group {g} (samples with seed index 0)", ""] + coverage(RB, g) + [""]
        if design == "38":
            for cell in ("base", "noisy", "weak"):
                for g in ("AB",):
                    rs = [r for r in R if r["cell"] == cell]
                    if any(r.get("ci") for r in rs):
                        L += [f"## Coverage, cell {cell}, groups A and B", ""] + coverage(rs, g) + [""]
    L += pooled()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "report.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"written {OUT / 'report.md'} ({len(L)} lines)")


if __name__ == "__main__":
    report()
