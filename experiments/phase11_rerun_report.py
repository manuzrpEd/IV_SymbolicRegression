"""Tables for the rerun of Phases 2 and 3 (experiments/phase11_rerun.py) -> experiments/phase11/rerun.md.

Reads experiments/phase11/rerun-p2-*.jsonl and rerun-p3-*.jsonl, plus the original runs
(experiments/phase2/runs.jsonl, experiments/phase3/runs-*.jsonl) for the comparison of section 4.
Works on partial data: every table uses the units finished so far.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from phase2_report import SETTINGS, TRUE, med, med_iqr, wilson  # noqa: E402
from phase3_report import CELLS, LAWS, _true_elasticity  # noqa: E402
from phase3_report import load as load_original  # noqa: E402

HERE = Path(__file__).parent / "phase11"
OLD, FINAL = "old rule", "final rule"

# Candidate lists and the two selections from each: (label, front, method under the old rule, under the final rule).
SELECTIONS = [
    ("Symbolic IV: one-step front", "onestep", "symbolic_iv_bic", "symbolic_iv_final"),
    ("Plain PySR front, moment criterion", "plain", "plain_mmsc", "plain_mmsc_final"),
    ("Sieve 2SLS → PySR front", "distill_sieve_iv", "distill_sieve_iv_mmsc", "distill_sieve_iv_mmsc_final"),
    ("KIV → PySR front", "distill_kiv", "distill_kiv_mmsc", "distill_kiv_mmsc_final"),
    ("DeepIV → PySR front", "distill_deepiv", "distill_deepiv_mmsc", "distill_deepiv_mmsc_final"),
]
P2_METHODS = [  # (label, path into a part-p2 record)
    ("Plain PySR, PySR's pick", ("plain", "pysr_pick")),
    ("Plain PySR, BIC (least squares)", ("plain", "bic")),
    (f"Plain PySR front, moment criterion, {OLD}", ("plain", "mmsc_old")),
    (f"Plain PySR front, moment criterion, {FINAL}", ("plain", "mmsc_final")),
    (f"Symbolic IV, BIC, {OLD}", ("iv", "bic")),
    (f"**Symbolic IV, BIC, {FINAL}**", ("iv_final", "bic")),
    (f"Symbolic IV, HQIC, {OLD}", ("iv", "hqic")),
    (f"Symbolic IV, HQIC, {FINAL}", ("iv_final", "hqic")),
    (f"Symbolic IV, AIC, {OLD}", ("iv", "aic")),
    (f"Symbolic IV, AIC, {FINAL}", ("iv_final", "aic")),
    ("Oracle LS (true form)", ("oracle_ls",)),
    ("Oracle IV (true form)", ("oracle_iv",)),
]
P3_METHODS = [  # key, label
    ("symbolic_iv_bic", f"Symbolic IV (BIC), {OLD}"),
    ("symbolic_iv_final", f"**Symbolic IV, {FINAL}**"),
    ("plain_pick", "Plain PySR, PySR's pick"),
    ("plain_bic", "Plain PySR, BIC (least squares)"),
    ("plain_mmsc", f"Plain PySR front, moment criterion, {OLD}"),
    ("plain_mmsc_final", f"Plain PySR front, moment criterion, {FINAL}"),
    ("oracle_iv", "Oracle IV (true form)"),
    ("wrong_linear_iv", "IV, assumed linear form"),
    ("wrong_log_iv", "IV, assumed log form"),
    ("wrong_power_iv", "IV, assumed power form"),
    ("library_iv", "Library + sparse IV"),
    ("sieve_iv", "Sieve 2SLS (curve)"),
    ("kiv", "Kernel IV (curve)"),
    ("deepiv", "DeepIV (curve)"),
    ("distill_sieve_iv_pick", "Sieve 2SLS → PySR, PySR's pick"),
    ("distill_sieve_iv_mmsc", f"Sieve 2SLS → PySR, MMSC, {OLD}"),
    ("distill_sieve_iv_mmsc_final", f"Sieve 2SLS → PySR, {FINAL}"),
    ("distill_kiv_pick", "KIV → PySR, PySR's pick"),
    ("distill_kiv_mmsc", f"KIV → PySR, MMSC, {OLD}"),
    ("distill_kiv_mmsc_final", f"KIV → PySR, {FINAL}"),
    ("distill_deepiv_pick", "DeepIV → PySR, PySR's pick"),
    ("distill_deepiv_mmsc", f"DeepIV → PySR, MMSC, {OLD}"),
    ("distill_deepiv_mmsc_final", f"DeepIV → PySR, {FINAL}"),
    ("control_function_sr", "Control-function SR"),
    ("srit_style", "SRIT-style (reimplementation)"),
]
HEADLINE = ["symbolic_iv_bic", "symbolic_iv_final", "plain_pick", "library_iv", "sieve_iv", "distill_sieve_iv_pick",
            "distill_sieve_iv_mmsc", "distill_sieve_iv_mmsc_final", "control_function_sr", "srit_style"]
# Section 4: the methods whose result depends on a PySR search, under the rule of the original runs.
SEARCH_METHODS = ["symbolic_iv_bic", "plain_pick", "plain_bic", "distill_sieve_iv_pick", "distill_sieve_iv_mmsc",
                  "distill_kiv_pick", "distill_kiv_mmsc", "distill_deepiv_pick", "distill_deepiv_mmsc",
                  "control_function_sr", "srit_style"]
NO_SEARCH = ["oracle_iv", "wrong_linear_iv", "wrong_log_iv", "wrong_power_iv", "library_iv", "sieve_iv", "kiv", "deepiv"]
ORIGINAL_LABELS = {"symbolic_iv_bic": "Symbolic IV (BIC)", "distill_sieve_iv_mmsc": "Sieve 2SLS → PySR, MMSC",
                   "distill_kiv_mmsc": "KIV → PySR, MMSC", "distill_deepiv_mmsc": "DeepIV → PySR, MMSC",
                   "plain_bic": "Plain PySR, BIC"}


def get(run: dict, path: tuple) -> dict:
    for k in path:
        run = run[k]
    return run


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def load(src: Path) -> tuple[list[dict], list[dict], dict[tuple, dict]]:
    """Part-p2 records, their errors, and (design, setting, law, seed) -> {method: record, _fronts, _errors}, with
    symbolic IV and plain PySR on D1 taken from part p2 (as phase3_report.py takes them from Phase 2)."""
    p2_all = [r for f in sorted(src.glob("rerun-p2-*.jsonl")) for r in read(f)]
    ok = {(r["law"], r["setting"], r["seed"]) for r in p2_all if "error" not in r}
    p2_errors = [r for r in p2_all if "error" in r and (r["law"], r["setting"], r["seed"]) not in ok]
    p2 = [r for r in p2_all if "error" not in r]
    runs: dict[tuple, dict] = {}
    for f in sorted(src.glob("rerun-p3-*.jsonl")):
        for r in read(f):
            runs[(r["design"], r["setting"], r["law"], r["seed"])] = dict(r["methods"], _fronts=dict(r["fronts"]), _errors=r["errors"], _p3=True)
    for r in p2:
        m = runs.setdefault(("D1", r["setting"], r["law"], r["seed"]), dict(_fronts={}, _errors={}, _p3=False))
        m["_fronts"].update(r["fronts"])
        m.update(
            symbolic_iv_bic=dict(r["iv"]["bic"], kind="formula", time=r["time_iv"]),
            symbolic_iv_final=dict(r["iv_final"]["bic"], kind="formula", time=r["time_iv"]),
            plain_pick=dict(r["plain"]["pysr_pick"], kind="formula", time=r["time_plain"]),
            plain_bic=dict(r["plain"]["bic"], kind="formula", time=r["time_plain"]),
            plain_mmsc=dict(r["plain"]["mmsc_old"], kind="formula", time=r["time_plain"]),
            plain_mmsc_final=dict(r["plain"]["mmsc_final"], kind="formula", time=r["time_plain"]),
        )
    return p2, p2_errors, runs


def cell_rows(runs: dict, cell: tuple, law: str) -> list[tuple[int, dict]]:
    return [(seed, m) for (d, s, l, seed), m in sorted(runs.items()) if (d, s) == cell and l == law]


def rate(ds) -> str:
    return wilson(sum(bool(d["recovered"]) for d in ds), len(ds))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dir", type=Path, default=HERE, help="folder with the rerun-*.jsonl files")
    parser.add_argument("--out", type=Path, default=None, help="default: <dir>/rerun.md")
    args = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    p2, p2_errors, runs = load(args.dir)
    original = load_original()
    n_p3 = sum(m["_p3"] for m in runs.values())
    n_err = sum(len(m["_errors"]) for m in runs.values())
    L = []
    w = L.append

    w("# Phases 2 and 3 rerun with saved fronts: every selection under the old and the final rule\n")
    w(f"Generated by `experiments/phase11_rerun_report.py` from {len(p2)} of 200 units of part p2 (Phase 2, part "
      f"\"main\"; {len(p2_errors)} errored) and {n_p3} of 300 units of part p3 (Phase 3; {n_err} method errors), run by "
      "`experiments/phase11_rerun.py`.\n")
    w("Same seeds as the original runs, hence the same data; n = 2000; the same instruments (cubic splines, K = 13), "
      "constant bound C = 10 and search budget (`niterations=40`, `maxsize=15`). The searches are not seeded, so the "
      "Pareto fronts differ from those of the original runs (section 4). Every front is saved in the run records "
      "(`fronts`: expression strings, complexities, PySR's pick).\n")
    w("Each candidate list is given to both selection rules, constants refitted by GMM on the run's data:\n")
    w("- **old rule** (the rule of the original Phases 2 and 3): two-step J, each candidate with its own efficient "
      "weight, plus the BIC penalty; MMSC = J − (K − p) ln n. Call: `select_mmsc(exprs, X, y, crit, complexities=cx, "
      "weight=None, structure=0.0)`.")
    w("- **final rule** (the method as presented; Phases 4 to 10): Hansen's J with one heteroskedasticity-robust "
      "weight for all candidates, from the residuals of a sieve-2SLS pilot fit, plus the BIC penalty and the structure "
      "term 0.5 · nodes · ln(9 + d). Call: `select_mmsc(strings, X, y, crit, complexities=cx, seed=seed, "
      "weight=pilot_weight(X, y, crit, kind=\"robust\"), structure=0.5)`.\n")
    w("Errors are RMS(f̂ − f₀) in units of the in-sample sd of f₀; extrapolation is on [q₉₉, 3 q₉₉] of X. Rates show "
      "95% Wilson intervals. As in Phase 3, symbolic IV and plain PySR on D1 come from part p2 and DeepIV is run on the "
      "first 20 seeds.\n")

    # ------------------------------------------------------------------ 1. both rules side by side
    w("\n## 1. The two rules on the same candidates\n")
    w("| Cell | Law | Candidates | Seeds | Some candidate has the true form | Form recovered, old rule | "
      "Form recovered, final rule | Rules agree on recovery | In-sample error, median: old / final | "
      "Extrapolation error, median: old / final |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    pooled: dict[str, list] = {}
    for cell in CELLS:
        for law in LAWS:
            rows = cell_rows(runs, cell, law)
            for label, front, k_old, k_fin in SELECTIONS:
                trip = [(m[k_old], m[k_fin], m["_fronts"][front]) for _, m in rows if k_old in m and k_fin in m and front in m["_fronts"]]
                if not trip:
                    continue
                pooled.setdefault(label, []).extend(trip)
                olds, fins = [t[0] for t in trip], [t[1] for t in trip]
                cov = wilson(sum(any(t[2]["recovered"]) for t in trip), len(trip))
                agree = sum(bool(a["recovered"]) == bool(b["recovered"]) for a, b in zip(olds, fins))
                w(f"| {cell[0]} {cell[1]} | {LAWS[law]} | {label} | {len(trip)} | {cov} | {rate(olds)} | {rate(fins)} | "
                  f"{agree}/{len(trip)} | {med(d['rel_error'] for d in olds)} / {med(d['rel_error'] for d in fins)} | "
                  f"{med(d['extrap_error'] for d in olds)} / {med(d['extrap_error'] for d in fins)} |")
    for label, trip in pooled.items():
        olds, fins = [t[0] for t in trip], [t[1] for t in trip]
        cov = wilson(sum(any(t[2]["recovered"]) for t in trip), len(trip))
        agree = sum(bool(a["recovered"]) == bool(b["recovered"]) for a, b in zip(olds, fins))
        w(f"| all cells | both laws | {label} | {len(trip)} | {cov} | {rate(olds)} | {rate(fins)} | {agree}/{len(trip)} | "
          f"{med(d['rel_error'] for d in olds)} / {med(d['rel_error'] for d in fins)} | "
          f"{med(d['extrap_error'] for d in olds)} / {med(d['extrap_error'] for d in fins)} |")
    w("\n\"Plain PySR front, moment criterion\": the candidates of the plain (least-squares) search, selected by the "
      "moment criterion under each rule. The \"all cells\" rows pool the cells above (D2 enters when part p3 reaches it).\n")

    # ------------------------------------------------------------------ 2. Phase 2 tables
    w("\n## 2. Phase 2, part \"main\": plain PySR vs. symbolic IV on design D1\n")
    for law in LAWS:
        for setting in SETTINGS:
            rs = [r for r in p2 if r["law"] == law and r["setting"] == setting]
            if not rs:
                continue
            w(f"\n### {LAWS[law]}, {SETTINGS[setting]}: {len(rs)} seeds\n")
            names = list(TRUE[law])
            w("| Method | Form recovered | In-sample error, median | Extrapolation error, median | "
              f"Elasticity at median X (true {np.median([r['elasticity_true'] for r in rs]):.2f}) | "
              + " | ".join(f"{n} (true {TRUE[law][n]}), median [IQR]" for n in names) + " |")
            w("|---|---|---|---|---|" + "---|" * len(names))
            for label, path in P2_METHODS:
                ds = [get(r, path) for r in rs]
                consts = [med_iqr([d["implied"][j] for d in ds]) for j in range(len(names))]
                w(f"| {label} | {rate(ds)} | {med(d['rel_error'] for d in ds)} | "
                  f"{med(d['extrap_error'] for d in ds)} | {med(d['elasticity'] for d in ds)} | " + " | ".join(consts) + " |")
    if p2:
        w("\nConstants are those of the true form that best reproduce each selected formula (exact when the form is right).\n")
        w("\n### Symbolic IV outcomes\n")
        w("Success: the selected formula has the true form. Search failure: the true form, refitted on the same data and "
          "scored by the same rule, scores lower than the selected formula, so the search missed it. Statistical failure: "
          "the rule itself prefers the wrong formula. Under the final rule the true form is scored with the same pilot "
          "weight and its own structure term.\n")
        w("| Law | Setting | Penalty | Rule | Success | Search failure | Statistical failure | Score gap to runner-up, median | "
          "One-step front size, median | Front has the true form |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for law in LAWS:
            for setting in SETTINGS:
                rs = [r for r in p2 if r["law"] == law and r["setting"] == setting]
                if not rs:
                    continue
                cov = f"{sum(any(r['fronts']['onestep']['recovered']) for r in rs)}/{len(rs)}"
                for pen in ("bic", "hqic", "aic"):
                    for rule, field in ((OLD, "iv"), (FINAL, "iv_final")):
                        c = Counter(r[field][pen]["outcome"] for r in rs)
                        w(f"| {LAWS[law]} | {setting} | {pen.upper()} | {rule} | {c['success']} | {c['search_failure']} | "
                          f"{c['statistical_failure']} | {med(r[field][pen]['gap'] for r in rs)} | "
                          f"{med(r['front_size'] for r in rs)} | {cov} |")
        w(f"\nMedian seconds per search: plain PySR {med(r['time_plain'] for r in p2)}, symbolic IV "
          f"{med(r['time_iv'] for r in p2)} (two processes side by side, four Julia threads each).\n")

    # ------------------------------------------------------------------ 3. Phase 3 tables
    w("\n## 3. Phase 3: baselines\n")
    w("\"Beats symbolic IV\" is the share of seeds where the method's in-sample error is lower than symbolic IV's on the "
      "same data, against symbolic IV under the old rule and under the final rule. Curves (sieve, KIV, DeepIV) give no "
      "formula, so form recovery does not apply.\n")
    labels = dict(P3_METHODS)
    w("### Headline\n")
    w("| Cell | Law | Seeds | " + " | ".join(labels[k].strip("*") for k in HEADLINE) + " |")
    w("|---|---|---|" + "---|" * len(HEADLINE))
    for cell in CELLS:
        for law in LAWS:
            rows = [m for _, m in cell_rows(runs, cell, law) if m["_p3"]]
            if not rows:
                continue
            cells = []
            for k in HEADLINE:
                ds = [r[k] for r in rows if k in r]
                if not ds:
                    cells.append("–")
                    continue
                share = f"{100 * np.mean([d['recovered'] for d in ds]):.0f}%, " if ds[0]["kind"] == "formula" else ""
                cells.append(f"{share}{med(d['rel_error'] for d in ds)}")
            w(f"| {cell[0]} {cell[1]} | {LAWS[law]} | {len(rows)} | " + " | ".join(cells) + " |")
    w("\nEach entry: form recovered (formulas only), then median in-sample error; seeds with a finished part-p3 unit.\n")

    for cell, title in CELLS.items():
        for law in LAWS:
            seeded = [(seed, m) for seed, m in cell_rows(runs, cell, law) if m["_p3"]]
            if not seeded:
                continue
            rows = [m for _, m in seeded]
            true_el = np.median([_true_elasticity(cell, law, seed) for seed, _ in seeded])
            w(f"\n### {title}; f₀ = {LAWS[law]}: {len(rows)} seeds\n")
            w(f"True elasticity at the median X: {true_el:.3f} (median over seeds).\n")
            w("| Method | Seeds | Form recovered | In-sample error, median | Extrapolation error, median | "
              "Elasticity at median X, median | Beats symbolic IV: old rule / final rule | Seconds, median |")
            w("|---|---|---|---|---|---|---|---|")
            for k, label in P3_METHODS:
                ds = [r[k] for r in rows if k in r]
                if not ds:
                    continue
                rec = rate(ds) if ds[0]["kind"] == "formula" else "–"
                beat = []
                for ref in ("symbolic_iv_bic", "symbolic_iv_final"):
                    b = [r[k]["rel_error"] < r[ref]["rel_error"] for r in rows if k in r and ref in r]
                    beat.append("–" if k == ref or not b else f"{100 * np.mean(b):.0f}%")
                w(f"| {label} | {len(ds)} | {rec} | {med(d['rel_error'] for d in ds)} | {med(d['extrap_error'] for d in ds)} | "
                  f"{med(d['elasticity'] for d in ds)} | {' / '.join(beat)} | {med(d.get('time') for d in ds)} |")
            srit = Counter(",".join(r["srit_style"]["retained"]) for r in rows if "srit_style" in r)
            lib = Counter(" + ".join(r["library_iv"]["terms"]) or "(intercept only)" for r in rows if "library_iv" in r)
            w(f"\nSRIT-style kept inputs: {dict(srit)}. Library IV term sets (top 3): "
              + "; ".join(f"{t} ×{c}" for t, c in lib.most_common(3)) + ".\n")
    w("\nSeconds: for the selections, the time of the search is in the row of PySR's pick (distillations) or is the search "
      "time (symbolic IV, plain PySR); two processes side by side, four Julia threads each.\n")

    # ------------------------------------------------------------------ 4. rerun vs. original, old rule
    w("\n## 4. The rerun under the old rule against the original runs\n")
    w("Same data, same rule, a new stochastic search: the differences below are what the search alone moves. Seeds "
      "finished in both; \"differ\" counts the seeds where one run recovers the form and the other does not.\n")
    w("| Cell | Law | Method | Seeds | Form recovered, original | Form recovered, rerun | Differ | "
      "In-sample error, median: original / rerun |")
    w("|---|---|---|---|---|---|---|---|")
    pooled = {}
    for cell in CELLS:
        for law in LAWS:
            for k in SEARCH_METHODS:
                pairs = [(original[key][k], m[k]) for key, m in sorted(runs.items())
                         if key[:2] == cell and key[2] == law and k in m and key in original and k in original[key]]
                if not pairs:
                    continue
                pooled.setdefault(k, []).extend(pairs)
                a, b = [p[0] for p in pairs], [p[1] for p in pairs]
                differ = sum(bool(x["recovered"]) != bool(y["recovered"]) for x, y in pairs)
                w(f"| {cell[0]} {cell[1]} | {LAWS[law]} | {ORIGINAL_LABELS.get(k, labels[k])} | {len(pairs)} | {rate(a)} | {rate(b)} | "
                  f"{differ} | {med(d['rel_error'] for d in a)} / {med(d['rel_error'] for d in b)} |")
    for k, pairs in pooled.items():
        a, b = [p[0] for p in pairs], [p[1] for p in pairs]
        differ = sum(bool(x["recovered"]) != bool(y["recovered"]) for x, y in pairs)
        w(f"| all cells | both laws | {ORIGINAL_LABELS.get(k, labels[k])} | {len(pairs)} | {rate(a)} | {rate(b)} | {differ} | "
          f"{med(d['rel_error'] for d in a)} / {med(d['rel_error'] for d in b)} |")
    checks = []
    for k in NO_SEARCH:
        diffs = [abs(m[k]["rel_error"] - original[key][k]["rel_error"]) for key, m in runs.items()
                 if k in m and key in original and k in original[key]]
        if diffs:
            checks.append(f"{labels[k]} {np.nanmax(diffs):.2g} ({len(diffs)} units)")
    if checks:
        w("\nMethods without a PySR search, as a check that the data are the same: largest absolute difference in "
          "in-sample error between the original and the rerun, " + "; ".join(checks) + ".\n")

    w("\n## 5. Paired comparisons on the same data\n")
    w("Runs in which one of two selections recovers the form and the other does not; exact two-sided McNemar (binomial) "
      "p-value. All cells and both laws.\n")
    w("| A | B | Runs | Both | Only A | Only B | Neither | p |")
    w("|---|---|---|---|---|---|---|---|")
    from scipy.stats import binomtest
    pairs = [("distill_sieve_iv_mmsc", "symbolic_iv_bic"), ("distill_sieve_iv_mmsc_final", "symbolic_iv_final"),
             ("plain_mmsc", "symbolic_iv_bic"), ("plain_mmsc_final", "symbolic_iv_final"),
             ("plain_mmsc_final", "distill_sieve_iv_mmsc_final"),
             ("symbolic_iv_final", "symbolic_iv_bic"), ("distill_sieve_iv_mmsc_final", "distill_sieve_iv_mmsc"),
             ("plain_mmsc_final", "plain_mmsc")]
    names = dict(symbolic_iv_bic="One-step front, old rule", symbolic_iv_final="One-step front, final rule",
                 plain_mmsc="Plain front, old rule", plain_mmsc_final="Plain front, final rule",
                 distill_sieve_iv_mmsc="Sieve 2SLS → PySR front, old rule",
                 distill_sieve_iv_mmsc_final="Sieve 2SLS → PySR front, final rule")
    for a, b in pairs:
        both = only_a = only_b = neither = 0
        for m in runs.values():
            if a in m and b in m:
                ra, rb = bool(m[a]["recovered"]), bool(m[b]["recovered"])
                both += ra and rb
                only_a += ra and not rb
                only_b += rb and not ra
                neither += (not ra) and (not rb)
        d = only_a + only_b
        pv = binomtest(only_a, d, 0.5).pvalue if d else 1.0
        w(f"| {names[a]} | {names[b]} | {both + d + neither} | {both} | {only_a} | {only_b} | {neither} | {pv:.2g} |")
    times = {k: [m[k]["time"] for m in runs.values() if k in m] for k in ("distill_sieve_iv_pick", "distill_kiv_pick")}
    w("\nMedian seconds per distilled search (search only): sieve 2SLS → PySR "
      f"{np.median(times['distill_sieve_iv_pick']):.1f}, KIV → PySR {np.median(times['distill_kiv_pick']):.1f}.\n")

    if p2_errors or n_err:
        w("\n## Errors\n")
        for r in p2_errors:
            w(f"- p2 {r['law']} {r['setting']} seed {r['seed']}: `{r['error'].strip().splitlines()[-1]}`")
        for k, m in sorted(runs.items()):
            for name, tb in m["_errors"].items():
                w(f"- p3 {k}: {name}: `{tb.strip().splitlines()[-1]}`")

    out = args.out or args.dir / "rerun.md"
    out.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
