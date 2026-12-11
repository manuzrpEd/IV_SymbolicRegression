"""Phase 23: a diagnosis of the selection misses of Phase 18, from its saved records. EXPLORATORY, NOT PRE-SPECIFIED.

    python experiments/phase23_diagnosis.py --part errors --workers 2   # no search, no fit: -> phase23/cand_errors.jsonl
    python experiments/phase23_diagnosis.py --part report               # -> phase23/diagnosis.md

Nothing here was fixed before the data of Phase 18 were seen; every rule compared below was chosen after seeing them.
No search is run and no candidate is refitted. `phase18/arms.jsonl` keeps, for every candidate of every sample, its
J (pilot robust weight), its number of constants p, its number of nodes, its score and the formula with its fitted
constants, but not the error of each candidate. `--part errors` regenerates each sample from its seed and evaluates
the saved fitted formulas on it (the error as `phase18.analyse_task` defines it: RMS(f_hat - f0) / sd(f0) in the
sample; the error of the derivative with respect to log x on its grid); for the laws inside the class it also
evaluates J at the law's own constants (one evaluation of the criterion, no optimization) and the distance of each
candidate from the fitted true form. `--part report` reads those and the records and writes the tables.

The score of the records (`symiv.selection.score`, `phase12.compute`): J - (K - p) ln n + w * nodes * ln(10), w = 0.5,
lowest wins, ties by fewer constants, then fewer nodes.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import statistics  # noqa: E402
import warnings  # noqa: E402
from collections import Counter, defaultdict  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).parent
P18 = HERE / "phase18"
OUT = HERE / "phase23"
ERR = OUT / "cand_errors.jsonl"
MD = OUT / "diagnosis.md"
CELLS = ("strong", "D9", "het", "strong8")
LN10 = math.log(10.0)  # ln(n_operators + d) = ln(9 + 1)
BOUND = 10.0


def key(r):
    return (r["setting"], r["law"], r["n"], r["seed"])


def read(p):
    with open(p, encoding="utf-8") as fh:
        return [json.loads(l) for l in fh if l.strip()]


# ------------------------------------------------------------------ part errors


def err_task(r: dict) -> dict:
    warnings.filterwarnings("ignore")
    import sympy as sp

    import phase18  # noqa: F401  (registers the laws)
    from phase4 import default_criterion
    from symiv import selection
    from symiv.dgp import simulate
    from symiv.expressions import parametrize
    from symiv.gmm import hansen_j, pilot_weight

    s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
    X, y = s.X, s.y
    f0 = s.law(X)
    sd = f0.std()
    tg = np.linspace(*np.log(np.quantile(X[:, 0], (0.05, 0.95))), 200)
    G = np.exp(tg)[:, None]
    d0 = np.gradient(s.law(G), tg)

    def rms(v, ref, scale):
        return float(np.sqrt(np.mean((v - ref) ** 2)) / scale) if np.all(np.isfinite(v)) else float("inf")

    out = dict(key=list(key(r)), grid=r["grid"], sd=float(sd), cands=[])
    vals = []
    for c in r["cands"]:
        try:
            g = parametrize(c["fitted"], 1)
            v, vg = g(X), g(G)
            th = g.values
            vals.append(v)
            out["cands"].append(dict(err=rms(v, f0, sd),
                                     deriv=rms(np.gradient(vg, tg), d0, np.sqrt(np.mean(d0**2))) if np.all(np.isfinite(vg)) else float("inf"),
                                     bound=bool(len(th) and np.any(np.abs(th) >= BOUND - 1e-6)),
                                     maxabs=float(np.max(np.abs(th))) if len(th) else 0.0))
        except Exception as e:  # noqa: BLE001
            vals.append(None)
            out["cands"].append(dict(err=float("inf"), deriv=float("inf"), bound=False, maxabs=None, fail=repr(e)[:80]))
    if r["grid"] == "in":
        crit = default_criterion(s)
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        out["J_law"] = float(hansen_j(crit, y - f0, W))  # J at the law's own constants: no optimization
        canon = str(sp.sympify(str(s.law.expr)))
        idx = next((i for i, c in enumerate(r["cands"]) if c["expr"] == canon), None)
        out["true_idx"] = idx
        out["law_expr"] = str(s.law.expr)
        if idx is not None and vals[idx] is not None:
            vt = vals[idx]
            out["J_fit_recomputed"] = float(hansen_j(crit, y - vt, W)) if np.all(np.isfinite(vt)) else None
            for i, v in enumerate(vals):
                out["cands"][i]["dtrue"] = rms(v, vt, sd) if v is not None else float("inf")
    return out


def errors(workers: int) -> None:
    OUT.mkdir(exist_ok=True)
    done = {tuple(e["key"]) for e in read(ERR)} if ERR.exists() else set()
    todo = [r for r in read(P18 / "arms.jsonl") if key(r) not in done]
    todo = [{k: r[k] for k in ("grid", "design", "law", "n", "seed", "setting", "params", "cands")} for r in todo]
    print(f"{len(todo)} samples to evaluate", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool, open(ERR, "a", encoding="utf-8") as fh:
        for i, o in enumerate(pool.map(err_task, todo, chunksize=4)):
            fh.write(json.dumps(o) + "\n")
            fh.flush()
            if (i + 1) % 32 == 0:
                print(i + 1, flush=True)


# ------------------------------------------------------------------ part report


def med(v):
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else float("nan")


def f3(x):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    if math.isinf(x):
        return "inf"
    return f"{x:.3f}"


def f2(x):
    return "–" if x is None or (isinstance(x, float) and math.isnan(x)) else ("inf" if math.isinf(x) else f"{x:.2f}")


def frac(k, n):
    return f"{k}/{n}" + (f" ({100 * k / n:.0f}%)" if n else "")


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(out) + "\n"


def chi2_crit(df: int) -> float:
    from scipy.stats import chi2

    return float(chi2.ppf(0.95, df)) if df > 0 else 0.0


def comps(c, K, n, w=0.5, kappa=None):
    """J, the BIC term relative to K (p * kappa) and the structure term of a candidate."""
    kappa = math.log(n) if kappa is None else kappa
    return c["J"], c["p"] * kappa, w * c["nodes"] * LN10


def make_rules(K, n):
    ln_n, hq = math.log(n), 2.01 * math.log(math.log(n))

    def lin(w, kappa):
        # rounded, so that copies of one formula whose scores differ in the last digits tie as they do in the saved scores
        return lambda c: round(c["J"] + c["p"] * kappa + w * c["nodes"] * LN10, 8) if math.isfinite(c["J"]) else math.inf

    rules = {
        "base: J + BIC + 0.5 structure (the records)": dict(score=lin(0.5, ln_n)),
        "(a) J + BIC, no structure term": dict(score=lin(0.0, ln_n)),
        "(b) J + BIC + 0.25 structure (half weight)": dict(score=lin(0.25, ln_n)),
        "(d1) J + BIC + 0.75 structure": dict(score=lin(0.75, ln_n)),
        "(d2) J + BIC + 1.0 structure": dict(score=lin(1.0, ln_n)),
        "(d3) J + HQIC + 0.5 structure": dict(score=lin(0.5, hq)),
        "(d4) J + AIC + 0.5 structure": dict(score=lin(0.5, 2.0)),
        "(d5) J + 0.5 structure, no BIC term": dict(score=lin(0.5, 0.0)),
        "(d6) J alone": dict(score=lin(0.0, 0.0)),
        "(c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen]": dict(score=lin(0.0, ln_n), screen="hansen"),
        "(c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen]": dict(score=lin(0.0, ln_n), screen="K"),
        "(c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen]": dict(score=lin(0.5, ln_n), screen="hansen"),
        "(d7) J + BIC; among candidates within 2 of the best, the fewest nodes": dict(score=lin(0.0, ln_n), band=2.0),
        "(d8) base score; among candidates within 2 of the best, the lowest J": dict(score=lin(0.5, ln_n), band=2.0, band_key="J"),
    }
    return rules


def select(cands, members, rule, K):
    pool = list(members)
    if rule.get("screen"):
        if rule["screen"] == "hansen":
            scr = [i for i in pool if math.isfinite(cands[i]["J"]) and cands[i]["J"] <= chi2_crit(K - cands[i]["p"])]
        else:
            scr = [i for i in pool if math.isfinite(cands[i]["J"]) and cands[i]["J"] <= chi2_crit(K)]
        pool = scr or pool  # an empty screened set: the rule falls back on the whole set
    sc = {i: rule["score"](cands[i]) for i in pool}
    best = min(pool, key=lambda i: (sc[i], cands[i]["p"], cands[i]["nodes"]))
    if rule.get("band") is not None:
        near = [i for i in pool if sc[i] <= sc[best] + rule["band"]]
        if rule.get("band_key") == "J":
            best = min(near, key=lambda i: (cands[i]["J"], sc[i]))
        else:
            best = min(near, key=lambda i: (cands[i]["nodes"], cands[i]["p"], sc[i]))
    return best


def report() -> None:
    arms = {key(r): r for r in read(P18 / "arms.jsonl")}
    ana = {key(r): r for r in read(P18 / "analysis.jsonl")}
    errs = {tuple(e["key"]): e for e in read(ERR)}
    assert len(arms) == len(errs) == 512, (len(arms), len(errs))
    laws = {("p18_" + l["name"]): l for l in json.loads((P18 / "laws.json").read_text())["laws"]}
    fam = {k: ana[k]["family"] for k in ana}
    keys = sorted(arms, key=lambda k: (CELLS.index(k[0]), k[1], k[3]))
    K_in = [k for k in keys if arms[k]["grid"] == "in"]
    K_out = [k for k in keys if arms[k]["grid"] == "out"]
    K_rand = [k for k in K_in if fam[k] == "random"]
    K_text = [k for k in K_in if fam[k] == "textbook"]
    L = []
    w = L.append

    def cand(k, i):
        return arms[k]["cands"][i] | errs[k]["cands"][i]

    def cs(k):
        return [cand(k, i) for i in range(len(arms[k]["cands"]))]

    w("# Phase 23: diagnosis of the selection misses of Phase 18 — exploratory, not pre-specified\n")
    w("Written by `experiments/phase23_diagnosis.py --part report` from `experiments/phase18/arms.jsonl`, `analysis.jsonl`, `laws.json` and "
      "`experiments/phase23/cand_errors.jsonl`. **Everything in this file is exploratory and not pre-specified**: the questions, the "
      "classifications, the thresholds and every counterfactual rule were chosen after the data of Phase 18 had been seen. No search was run and "
      "no candidate was refitted; the per-candidate J, constants, nodes and fitted formulas are those of the records, and the error of each "
      "candidate was computed by regenerating the sample from its seed and evaluating the saved fitted formula.\n")
    w("Definitions. *Error*: RMS(f_hat − f0)/sd(f0) in the sample, as in the records. *True form*: the test of `symiv.recovery.form_recovered` "
      "without the bound on the number of constants (`exact` in the records), as in the summary of Phase 18; *with the bound* adds that the "
      "candidate has no more constants than the law (`recovered`). *Score*: J − (K − p) ln n + 0.5 · nodes · ln 10; below, the BIC term is "
      "written p ln n (the constant −K ln n is common to all candidates) and the structure term is 1.151 per node. ln n = 7.60 at n = 2,000 and "
      "8.99 at n = 8,000. K is 13 at n = 2,000 and 20 at n = 8,000.\n")

    # ---------------------------------------------------------------- 0. checks of the reconstruction
    w("## 0. Checks of the reconstruction (exploratory, not pre-specified)\n")
    n_sets = n_score = n_arg = n_err = 0
    max_err_diff = 0.0
    for k in keys:
        r = arms[k]
        C = cs(k)
        for name, st in r["sets"].items():
            n_sets += 1
            sel = min(st["members"], key=lambda i: (C[i]["score"], C[i]["p"], C[i]["nodes"]))
            n_arg += C[sel]["expr"] == st["found"]
            J, b, s_ = comps(C[sel], r["K"], r["n"])
            n_score += abs(J - r["K"] * math.log(r["n"]) + b + s_ - st["score"]) < 1e-6
            e_rec = ana[k]["est"].get(name, {}).get("error")
            if e_rec is not None and C[sel]["expr"] == st["found"]:
                d = abs(C[sel]["err"] - e_rec) if math.isfinite(e_rec) and math.isfinite(C[sel]["err"]) else (0.0 if e_rec == C[sel]["err"] else 1.0)
                max_err_diff = max(max_err_diff, d)
                n_err += d < 1e-6
    w(f"- Candidate sets in the records: {n_sets}. The minimum of the saved scores over the members reproduces the selected formula in {n_arg} of "
      f"{n_sets}; the score rebuilt from J, p and nodes equals the saved score in {n_score} of {n_sets}.")
    w(f"- The error of the selected candidate recomputed here equals the error of `analysis.jsonl` (to 1e-6) in {n_err} of {n_sets} sets; "
      f"largest difference {max_err_diff:.2e}.")
    jd = [abs(errs[k]["J_fit_recomputed"] - arms[k]["cands"][errs[k]["true_idx"]]["J"]) for k in K_in
          if errs[k].get("true_idx") is not None and errs[k].get("J_fit_recomputed") is not None]
    w(f"- J of the fitted inserted true form, recomputed here from the saved formula with the pilot weight, against the saved J: largest absolute "
      f"difference {max(jd):.2e} over {len(jd)} runs (so J at the law's own constants, computed with the same code, is comparable with the saved J).")
    n_nf = sum(1 for k in keys for c in arms[k]["cands"] if not math.isfinite(c["J"]))
    n_c = sum(len(arms[k]["cands"]) for k in keys)
    w(f"- Candidates with a non-finite J: {n_nf} of {n_c}. Candidates whose fitted formula could not be evaluated here: "
      f"{sum(1 for k in keys for c in errs[k]['cands'] if 'fail' in c)}.\n")

    # ---------------------------------------------------------------- 1. the misses of o
    def o_info(k):
        r = arms[k]
        C = cs(k)
        st = r["sets"]["o"]
        mem = st["members"]
        sel = next(i for i in mem if C[i]["expr"] == st["found"])
        ins = errs[k]["true_idx"]
        exact = [i for i in mem if C[i]["exact"]]
        tb = min(exact, key=lambda i: (C[i]["score"], C[i]["p"], C[i]["nodes"]))  # the best-scoring candidate with the true form
        return r, C, st, mem, sel, ins, exact, tb

    miss = [k for k in K_rand if not arms[k]["sets"]["o"]["exact"]]
    hit = [k for k in K_rand if arms[k]["sets"]["o"]["exact"]]
    miss_b = [k for k in K_rand if not arms[k]["sets"]["o"]["recovered"]]
    w("## 1. Set o on the eight random laws: what is selected when the true form is not (exploratory, not pre-specified)\n")
    w(f"Runs: {len(K_rand)}. Set o holds a candidate with the true form in {sum(arms[k]['sets']['o']['coverage_exact'] for k in K_rand)}. The selected "
      f"formula has the true form in {len(hit)} and not in {len(miss)} (with the bound on the constants: not in {len(miss_b)}). "
      f"The inserted true form is a candidate of its own (not merged with a formula of the fronts) in "
      f"{sum(errs[k]['true_idx'] is not None for k in K_rand)} runs.\n")

    rows_detail = []
    stats = []
    for k in miss:
        r, C, st, mem, sel, ins, exact, tb = o_info(k)
        e_sel, e_true = C[sel]["err"], C[tb]["err"]
        stats.append(dict(k=k, law=k[1], cell=k[0], seed=k[3], e_sel=e_sel, e_true=e_true, e_ins=C[ins]["err"] if ins is not None else None,
                          d=C[sel].get("dtrue"), origin="templates" if "templates" in st["origin"] else "search",
                          sel=C[sel], true=C[tb], ins=C[ins] if ins is not None else None, tb_is_ins=tb == ins, K=r["K"], n=r["n"],
                          J_law=errs[k]["J_law"]))
    n_m = len(stats)
    w("### 1.1 How far the selected function is from the law and from the fitted true form\n")
    w(f"Over the {n_m} runs of set o in which the selected formula does not have the true form. \"Fitted true form\" is the candidate with the true "
      f"form that has the lowest score in the run (the inserted formula in {sum(s['tb_is_ins'] for s in stats)} of {n_m}; otherwise an equivalent "
      "formula of a front). The distance of the selected function from the fitted true form is RMS(f_sel − f_true-fit)/sd(f0), computed against "
      "the fit of the inserted formula.\n")
    es, et, dd = [s["e_sel"] for s in stats], [s["e_true"] for s in stats], [s["d"] for s in stats]
    q = lambda v, p: float(np.quantile([min(x, 1e9) for x in v], p))  # noqa: E731
    w(table(["Quantity", "Min", "Q1", "Median", "Q3", "Max"],
            [["error of the selected formula"] + [f3(q(es, p)) for p in (0, .25, .5, .75, 1)],
             ["error of the fitted true form (not selected)"] + [f3(q(et, p)) for p in (0, .25, .5, .75, 1)],
             ["distance selected – fitted true form"] + [f3(q(dd, p)) for p in (0, .25, .5, .75, 1)],
             ["error selected − error fitted true form"] + [f3(q([a - b for a, b in zip(es, et)], p)) for p in (0, .25, .5, .75, 1)]]))
    closer = sum(a < b - 1e-9 for a, b in zip(es, et))
    cat = Counter()
    for s in stats:
        a, b = s["e_sel"], s["e_true"]
        if a < b - 1e-9:
            s["cat"] = "selected closer to the law than the fitted true form"
        elif a <= 0.1:
            s["cat"] = "selected farther than the true form, within 0.1"
        elif a <= 0.2:
            s["cat"] = "selected farther than the true form, within 0.2"
        elif b > 0.2:
            s["cat"] = "selected farther and above 0.2; the fitted true form also above 0.2"
        else:
            s["cat"] = "HARMFUL: selected above 0.2, the fitted true form within 0.2"
        cat[s["cat"]] += 1
    w(table(["Count over the misses", "Runs"],
            [["selected within 0.1 of the law", frac(sum(a <= 0.1 for a in es), n_m)],
             ["selected within 0.2 of the law", frac(sum(a <= 0.2 for a in es), n_m)],
             ["fitted true form within 0.1 of the law", frac(sum(a <= 0.1 for a in et), n_m)],
             ["fitted true form within 0.2 of the law", frac(sum(a <= 0.2 for a in et), n_m)],
             ["selected closer to the law than the fitted true form", frac(closer, n_m)],
             ["selected within 0.1 of the fitted true form (distance)", frac(sum(d is not None and d <= 0.1 for d in dd), n_m)],
             ["selected within 0.2 of the fitted true form (distance)", frac(sum(d is not None and d <= 0.2 for d in dd), n_m)],
             ["selected farther than the fitted true form by more than 0.05", frac(sum(a - b > 0.05 for a, b in zip(es, et)), n_m)],
             ["selected farther than the fitted true form by more than 0.1", frac(sum(a - b > 0.1 for a, b in zip(es, et)), n_m)]]))
    w("A partition of the misses (each run in one line):\n")
    order = ["selected closer to the law than the fitted true form", "selected farther than the true form, within 0.1",
             "selected farther than the true form, within 0.2", "selected farther and above 0.2; the fitted true form also above 0.2",
             "HARMFUL: selected above 0.2, the fitted true form within 0.2"]
    w(table(["Class", "Runs"], [[c, frac(cat[c], n_m)] for c in order]))
    # for reference: the hits
    eh = [cs(k)[o_info(k)[4]]["err"] for k in hit]
    w(f"For reference, the {len(hit)} runs in which the true form is selected: median error {f3(med(eh))}, within 0.1 {frac(sum(e <= 0.1 for e in eh), len(hit))}, "
      f"within 0.2 {frac(sum(e <= 0.2 for e in eh), len(hit))}. Over the {n_m} misses: median error of the selected {f3(med(es))}, of the fitted true "
      f"form {f3(med(et))}.\n")
    # what would the error of o be with the true form always selected
    e_o = [ana[k]["est"]["o"]["error"] for k in K_rand]
    e_always = [cs(k)[o_info(k)[7]]["err"] for k in K_rand]
    w(f"Set o over the 128 runs as selected: median error {f3(med(e_o))}, within 0.2 {frac(sum(e <= 0.2 for e in e_o), 128)}. If the best-scoring "
      f"candidate with the true form were selected in every run: median {f3(med(e_always))}, within 0.2 {frac(sum(e <= 0.2 for e in e_always), 128)}, "
      f"within 0.1 {frac(sum(e <= 0.1 for e in e_always), 128)} (against {frac(sum(e <= 0.1 for e in e_o), 128)} as selected).\n")

    w("### 1.2 What is selected instead\n")
    w(table(["Origin of the selected formula", "Runs", "Median error", "within 0.2", "closer than the fitted true form"],
            [[o, frac(len(g), n_m), f3(med([s["e_sel"] for s in g])), frac(sum(s["e_sel"] <= 0.2 for s in g), len(g)),
              frac(sum(s["e_sel"] < s["e_true"] - 1e-9 for s in g), len(g))]
             for o in ("templates", "search") for g in [[s for s in stats if s["origin"] == o]] if g]))
    dp, dn = Counter(), Counter()
    for s in stats:
        dp[s["sel"]["p"] - s["true"]["p"]] += 1
        dn[np.sign(s["sel"]["nodes"] - s["true"]["nodes"])] += 1
    w("Constants of the selected formula minus constants of the true form: " + ", ".join(f"{d:+d}: {c}" for d, c in sorted(dp.items())) + ". "
      f"Nodes: fewer in {dn[-1]}, equal in {dn[0]}, more in {dn[1]} of {n_m}.\n")

    def group(by, label, groups):
        rows = []
        for gk in groups:
            allk = [k for k in K_rand if by(k) == gk]
            g = [s for s in stats if by(s["k"]) == gk]
            ee = [ana[k]["est"]["o"]["error"] for k in allk]
            rows.append([gk, len(allk), frac(len(g), len(allk)), f3(med([s["e_sel"] for s in g])), f3(med([s["e_true"] for s in g])),
                         frac(sum(s["e_sel"] <= 0.2 for s in g), len(g)) if g else "–",
                         frac(sum(s["e_sel"] < s["e_true"] - 1e-9 for s in g), len(g)) if g else "–",
                         sum(s["cat"].startswith("HARMFUL") for s in g),
                         sum(s["cat"].startswith("selected farther and above") for s in g), f3(med(ee))])
        return table([label, "Runs", "Misses", "Median error selected (misses)", "Median error fitted true form (misses)", "Misses within 0.2",
                      "Misses closer than the true form", "Harmful", "Both above 0.2", "Median error of o (all runs)"], rows)

    w("### 1.3 By law, cell and seed\n")
    rl = sorted({k[1] for k in K_rand})
    w("The laws:\n")
    w(table(["Law", "Expression", "Constants", "Nodes of the inserted formula"],
            [[l, f"`{laws[l]['expr']}`", next(cs(k)[errs[k]['true_idx']]['p'] for k in K_rand if k[1] == l),
              next(cs(k)[errs[k]['true_idx']]['nodes'] for k in K_rand if k[1] == l)] for l in rl]))
    w(group(lambda k: k[1], "Law", rl))
    w(group(lambda k: k[0], "Cell", CELLS))
    w(group(lambda k: k[3], "Seed", sorted({k[3] for k in K_rand})))
    w("Misses by law and cell (of 4 seeds each):\n")
    w(table(["Law"] + list(CELLS), [[l] + [sum(1 for s in stats if s["law"] == l and s["cell"] == c) for c in CELLS] for l in rl]))

    # ---------------------------------------------------------------- 2. which term decides
    w("## 2. Which term of the score decides the miss (exploratory, not pre-specified)\n")
    w("For each of the misses: differences selected − true form (the best-scoring candidate with the true form) in J, in the BIC term p ln n and "
      "in the structure term. The sum is negative or zero by construction (the selected candidate has the lower score).\n")
    dec = Counter()
    for s in stats:
        Js, bs, ss = comps(s["sel"], s["K"], s["n"])
        Jt, bt, st_ = comps(s["true"], s["K"], s["n"])
        s["dJ"], s["dB"], s["dS"] = Js - Jt, bs - bt, ss - st_
        s["dT"] = s["dJ"] + s["dB"] + s["dS"]
        if s["dJ"] <= 0 and s["dB"] + s["dS"] >= 0:
            s["dec"] = "J alone: the selected candidate has the lower J and no smaller penalty"
        elif s["dJ"] <= 0:
            s["dec"] = "J and penalty both favour the selected candidate"
        elif s["dJ"] + s["dB"] <= 0:
            s["dec"] = "BIC term decides: the true form has the lower J, loses on J + BIC already (more constants)"
        else:
            s["dec"] = "structure term decides: the true form wins on J + BIC, loses with the structure term"
        dec[s["dec"]] += 1
    w(table(["Difference selected − true form", "Min", "Q1", "Median", "Q3", "Max", "Negative (favours the selected)"],
            [[lab] + [f2(q([s[f] for s in stats], p)) for p in (0, .25, .5, .75, 1)] + [frac(sum(s[f] < 0 for s in stats), n_m)]
             for lab, f in (("J", "dJ"), ("BIC term", "dB"), ("structure term", "dS"), ("score", "dT"))]))
    w(table(["What decides", "Runs", "of which harmful", "of which selected closer than the true form"],
            [[d, frac(c, n_m), sum(1 for s in stats if s["dec"] == d and s["cat"].startswith("HARMFUL")),
              sum(1 for s in stats if s["dec"] == d and s["e_sel"] < s["e_true"] - 1e-9)] for d, c in dec.most_common()]))
    w(f"Near-ties: the score difference is below 1 in absolute value in {frac(sum(abs(s['dT']) < 1 for s in stats), n_m)} of the misses, below 2 in "
      f"{frac(sum(abs(s['dT']) < 2 for s in stats), n_m)}, below 5 in {frac(sum(abs(s['dT']) < 5 for s in stats), n_m)}.\n")
    w("The same counts in other words: the true form would be selected over the selected candidate (pairwise; other candidates may still beat it)\n")
    w(table(["Pairwise comparison with the selected candidate", "True form wins"],
            [["on J alone", frac(sum(s["dJ"] > 0 for s in stats), n_m)],
             ["on J + BIC (no structure term)", frac(sum(s["dJ"] + s["dB"] > 0 for s in stats), n_m)],
             ["on J + structure term (no BIC)", frac(sum(s["dJ"] + s["dS"] > 0 for s in stats), n_m)],
             ["on J + BIC + half the structure term", frac(sum(s["dJ"] + s["dB"] + 0.5 * s["dS"] > 0 for s in stats), n_m)]]))

    w("### 2.1 The fit of the true form: is its J too high?\n")
    w("J of the fitted true form against J at the law's own constants (one evaluation, same pilot weight) and against the 95% critical value of "
      "chi2(K − p). A refit that ends above the J of the law's constants has not reached the global minimum. Over all 128 runs of the random laws "
      "(the inserted formula), and over the misses.\n")

    def fitrows(ks, label):
        rows = []
        ins = [(k, cs(k)[errs[k]["true_idx"]]) for k in ks if errs[k]["true_idx"] is not None]
        n_ = len(ins)
        worse = [(k, c) for k, c in ins if c["J"] > errs[k]["J_law"] + 1e-6]
        rows.append([label, n_, frac(sum(not math.isfinite(c["J"]) for _, c in ins), n_), frac(sum(c["bound"] for _, c in ins), n_),
                     frac(len(worse), n_), f2(med([c["J"] - errs[k]["J_law"] for k, c in worse])) if worse else "–",
                     frac(sum(c["J"] > chi2_crit(arms[k]["K"] - c["p"]) for k, c in ins), n_),
                     frac(sum(errs[k]["J_law"] > chi2_crit(arms[k]["K"]) for k, _ in ins), n_),
                     f2(med([c["J"] for _, c in ins])), f2(med([errs[k]["J_law"] for k, _ in ins])),
                     f3(med([c["err"] for _, c in ins])), frac(sum(c["err"] > 0.2 for _, c in ins), n_)])
        return rows

    w(table(["Runs", "N", "J not finite", "A constant at the bound (|c| = 10)", "J of the fit above J at the law's constants",
             "median excess where above", "J of the fit above chi2(K − p, 0.95)", "J at the law's constants above chi2(K, 0.95)",
             "Median J of the fit", "Median J at the law's constants", "Median error of the fit", "Error of the fit above 0.2"],
            fitrows(K_rand, "all runs, random laws") + fitrows(miss, "misses") + fitrows(hit, "true form selected")
            + [r_ for l in rl for r_ in fitrows([k for k in K_rand if k[1] == l], l)]))
    # the selected candidate's J in the misses relative to J at the law
    w(f"In the misses the selected candidate has a J below the J of the law's own constants in "
      f"{frac(sum(s['sel']['J'] < s['J_law'] for s in stats), n_m)}; a constant of the selected formula is at the bound in "
      f"{frac(sum(s['sel']['bound'] for s in stats), n_m)}; a constant of the fitted true form is at the bound in "
      f"{frac(sum(s['true']['bound'] for s in stats), n_m)}.\n")
    # duplicates of the true form with different J
    dup = []
    for k in K_rand:
        r, C, st, mem, sel, ins, exact, tb = o_info(k)
        same = [i for i in exact if C[i]["recovered"]]
        if len(same) > 1:
            Js = [C[i]["J"] for i in same]
            dup.append((k, len(same), max(Js) - min(Js), max(C[i]["err"] for i in same) - min(C[i]["err"] for i in same)))
    w(f"Copies of the true form. In {len(dup)} of 128 runs set o holds more than one candidate with the true form and no more constants than the law "
      f"(the inserted formula and equivalents of the fronts, each refitted from its own starting constants). The J of these copies differ by more "
      f"than 0.01 in {sum(d[2] > 0.01 for d in dup)} of those runs and by more than 1 in {sum(d[2] > 1 for d in dup)}; their errors differ by more "
      f"than 0.02 in {sum(d[3] > 0.02 for d in dup)}. A difference means that the refit of the same form from different starts ends at different "
      "local minima.\n")

    w("### 2.2 Every miss\n")
    w("One line per miss. dJ, dBIC, dStr: selected − true form. `Jlaw`: J at the law's constants.\n")
    for s in sorted(stats, key=lambda s: (s["law"], CELLS.index(s["cell"]), s["seed"])):
        rows_detail.append([s["law"].replace("p18_", ""), s["cell"], s["seed"], f"`{s['sel']['fitted']}`"[:110], s["origin"],
                            f"{s['sel']['p']}/{s['sel']['nodes']}", f"{s['true']['p']}/{s['true']['nodes']}", f2(s["sel"]["J"]), f2(s["true"]["J"]),
                            f2(s["J_law"]), f2(s["dJ"]), f2(s["dB"]), f2(s["dS"]), f3(s["e_sel"]), f3(s["e_true"]), f3(s["d"]),
                            "at bound" if s["true"]["bound"] else ""])
    w(table(["Law", "Cell", "Seed", "Selected (fitted)", "Origin", "p/nodes sel", "p/nodes true", "J sel", "J true", "Jlaw", "dJ", "dBIC", "dStr",
             "Error sel", "Error true fit", "Distance", "True fit"], rows_detail))

    # ---------------------------------------------------------------- 3. counterfactual rules
    w("## 3. Counterfactual selection rules from the saved scores (exploratory, not pre-specified)\n")
    w("Each rule re-ranks the saved candidates of a set from their saved J, p and nodes; no candidate is refitted, and the error of the candidate a "
      "rule selects is that of its saved fit. **The rules were chosen after seeing these data, and are compared on the data they were chosen on.** "
      "The records do not keep the S statistic of each candidate, so the screened set of the report (S ≤ chi2(K, 0.95)) cannot be rebuilt without "
      "new fits; rules (c1) to (c3) use a proxy computed from the saved J (pilot robust weight): J ≤ chi2(K − p, 0.95), or J ≤ chi2(K, 0.95). "
      "Where the screened set is empty the rule selects from the whole set. The verdict (report and check) of a counterfactual selection is not "
      "recomputed.\n")

    def run_rules(setname, ks):
        res = defaultdict(dict)
        for k in ks:
            r = arms[k]
            if setname not in r["sets"]:
                continue
            C = cs(k)
            rules = make_rules(r["K"], r["n"])
            for name, rule in rules.items():
                res[name][k] = C[select(C, r["sets"][setname]["members"], rule, r["K"])]
        return res

    def summarize(res, base, ks, with_form):
        rows = []
        b = res[base]
        for name, sel in res.items():
            e = [sel[k]["err"] for k in ks]
            d = [sel[k]["deriv"] for k in ks]
            n_ = len(ks)
            cl = sum(sel[k]["err"] < b[k]["err"] - 1e-9 for k in ks)
            fa = sum(sel[k]["err"] > b[k]["err"] + 1e-9 for k in ks)
            row = [name, n_]
            if with_form:
                row += [frac(sum(sel[k]["exact"] for k in ks), n_), frac(sum(sel[k]["recovered"] for k in ks), n_)]
            row += [f3(med(e)), f3(float(np.mean([min(x, 5.0) for x in e]))), frac(sum(x <= 0.1 for x in e), n_), frac(sum(x <= 0.2 for x in e), n_),
                    frac(sum(x > 0.5 for x in e), n_), f3(med(d)), f"{cl} / {fa}", f"{med([sel[k]['p'] for k in ks]):g} / {med([sel[k]['nodes'] for k in ks]):g}"]
            rows.append(row)
        head = ["Rule", "N"] + (["True form selected", "with the bound"] if with_form else []) + \
               ["Median error", "Mean error (capped at 5)", "within 0.1", "within 0.2", "above 0.5", "Median derivative error",
                "Closer / farther than base", "Median p / nodes"]
        return table(head, rows)

    base = "base: J + BIC + 0.5 structure (the records)"
    res_p3 = run_rules("p3", keys)
    res_o = run_rules("o", K_in)
    chk = sum(res_p3[base][k]["expr"] == arms[k]["sets"]["p3"]["found"] for k in keys)
    chk_e = sum(abs(min(res_p3[base][k]["err"], 1e9) - min(ana[k]["est"]["p3"]["error"], 1e9)) < 1e-6 for k in keys)
    w(f"Check: the base rule applied here selects the formula of the records for p3 in {chk} of 512 runs, and a formula with the error of the "
      f"records (to 1e-6) in {chk_e} of 512 (copies of one formula with constants that differ in the last digits are separate candidates).\n")
    w("### 3.1 Set p3 (the final procedure), all 512 runs\n")
    w(summarize(res_p3, base, keys, False))
    w("### 3.2 Set p3, the 320 runs outside the class\n")
    w(summarize(res_p3, base, K_out, False))
    w("### 3.3 Set p3, the 192 runs inside the class\n")
    w(summarize(res_p3, base, K_in, True))
    w("### 3.4 Set p3, the 128 runs of the random laws inside the class\n")
    w(f"The set holds a candidate with the true form in {sum(arms[k]['sets']['p3']['coverage_exact'] for k in K_rand)} of 128 runs "
      f"(with the bound: {sum(arms[k]['sets']['p3']['coverage'] for k in K_rand)}).\n")
    w(summarize(res_p3, base, K_rand, True))
    w("### 3.5 Set p3, the 64 runs of the textbook laws\n")
    w(summarize(res_p3, base, K_text, True))
    w("### 3.6 Set o (p3 and the true form), the 128 runs of the random laws\n")
    w(summarize(res_o, base, K_rand, True))
    w("### 3.7 Set p3 outside the class, by cell: median error (within 0.2 of 80)\n")
    w(table(["Rule"] + list(CELLS),
            [[name] + [f"{f3(med([sel[k]['err'] for k in K_out if k[0] == c]))} ({sum(sel[k]['err'] <= 0.2 for k in K_out if k[0] == c)})" for c in CELLS]
             for name, sel in res_p3.items()]))
    w("### 3.8 Set p3 outside the class, by family: median error (within 0.2 of 64)\n")
    fams = ("wave", "step", "level", "bump", "xwave")
    w(table(["Rule"] + list(fams),
            [[name] + [f"{f3(med([sel[k]['err'] for k in K_out if fam[k] == f]))} ({sum(sel[k]['err'] <= 0.2 for k in K_out if fam[k] == f)})" for f in fams]
             for name, sel in res_p3.items()]))
    w("### 3.9 Laws on which a rule has the lower median error than the base rule (set p3; 16 runs per law)\n")
    rows = []
    for name, sel in res_p3.items():
        if name == base:
            continue
        row = [name]
        for ks, lab in ((K_out, "out"), (K_rand, "rand"), (K_text, "text")):
            ls = sorted({k[1] for k in ks})
            lo = sum(med([sel[k]["err"] for k in ks if k[1] == l]) < med([res_p3[base][k]["err"] for k in ks if k[1] == l]) - 1e-9 for l in ls)
            hi = sum(med([sel[k]["err"] for k in ks if k[1] == l]) > med([res_p3[base][k]["err"] for k in ks if k[1] == l]) + 1e-9 for l in ls)
            row.append(f"{lo} lower, {hi} higher of {len(ls)}")
        rows.append(row)
    w(table(["Rule", "Outside (20 laws)", "Random laws (8)", "Textbook laws (4)"], rows))
    # oracle
    orc = lambda ks: [min(c["err"] for i, c in enumerate(cs(k)) if i in set(arms[k]["sets"]["p3"]["members"])) for k in ks]  # noqa: E731
    w("For scale, the candidate of p3 closest to the law in each run (an oracle no rule can reach): median error "
      f"{f3(med(orc(keys)))} over 512, {f3(med(orc(K_out)))} outside, {f3(med(orc(K_rand)))} on the random laws; within 0.2 "
      f"{frac(sum(e <= 0.2 for e in orc(keys)), 512)}, {frac(sum(e <= 0.2 for e in orc(K_out)), 320)} and {frac(sum(e <= 0.2 for e in orc(K_rand)), 128)}.\n")

    # ---------------------------------------------------------------- 4. derivative
    w("## 4. Derivative accuracy (exploratory tabulation, not pre-specified)\n")
    w("Median over runs of the error of the derivative with respect to log x (RMS over a grid between the 5th and 95th percentiles of x, divided by "
      "the RMS of the true derivative), from `analysis.jsonl`. In brackets: runs with a derivative error at most 0.2.\n")
    ests = (("p3", "p3 (final procedure)"), ("c1", "c1 (one search)"), ("b", "b (templates)"), ("pen", "penalized sieve"), ("sieve", "cross-validated sieve"),
            ("cf", "control-function spline"), ("kiv_tuned", "kernel IV, tuned"), ("rkhs", "RKHS minimax"))

    def drow(ks, label):
        row = [label, len(ks)]
        for e, _ in ests:
            v = [ana[k]["est"][e]["deriv"] for k in ks if e in ana[k]["est"]]
            row.append(f"{f3(med(v))} [{sum(x <= 0.2 for x in v)}]" if v else "–")
        for e in ("pen", "cf"):
            pr = [(ana[k]["est"]["p3"]["deriv"], ana[k]["est"][e]["deriv"]) for k in ks]
            row.append(f"{sum(a < b - 1e-9 for a, b in pr)}/{len(pr)}")
        return row

    groups = [(K_out, "outside, all cells")] + [([k for k in K_out if k[0] == c], f"outside, {c}") for c in CELLS] + \
             [(K_in, "inside, all cells")] + [([k for k in K_in if k[0] == c], f"inside, {c}") for c in CELLS] + \
             [(K_rand, "inside, random laws")] + [([k for k in K_rand if k[0] == c], f"inside, random laws, {c}") for c in CELLS] + \
             [(K_text, "inside, textbook laws")] + [([k for k in K_text if k[0] == c], f"inside, textbook laws, {c}") for c in CELLS]
    w(table(["Runs", "N"] + [lab for _, lab in ests] + ["p3 closer than pen", "p3 closer than cf"], [drow(ks, lab) for ks, lab in groups]))
    w("The same for the error of the level (error in the sample), for comparison:\n")

    def lrow(ks, label):
        row = [label, len(ks)]
        for e, _ in ests:
            v = [ana[k]["est"][e]["error"] for k in ks if e in ana[k]["est"]]
            row.append(f"{f3(med(v))} [{sum(x <= 0.2 for x in v)}]" if v else "–")
        return row

    w(table(["Runs", "N"] + [lab for _, lab in ests], [lrow(ks, lab) for ks, lab in groups]))
    w("Derivative of p3 inside the class by whether the selected formula has the true form:\n")
    rows = []
    for ks, lab in ((K_rand, "random laws"), (K_text, "textbook laws")):
        for flag in (True, False):
            g = [k for k in ks if arms[k]["sets"]["p3"]["exact"] == flag]
            if g:
                rows.append([lab, "true form selected" if flag else "not selected", len(g), f3(med([ana[k]["est"]["p3"]["deriv"] for k in g])),
                             f3(med([ana[k]["est"]["pen"]["deriv"] for k in g])), f3(med([ana[k]["est"]["cf"]["deriv"] for k in g])),
                             f3(med([ana[k]["est"]["p3"]["error"] for k in g]))])
    w(table(["Laws", "p3", "N", "Median derivative error p3", "pen", "cf", "Median level error p3"], rows))

    # ---------------------------------------------------------------- 5. where accuracy is lost inside the class
    w("## 5. Where accuracy is lost inside the class (exploratory, not pre-specified)\n")
    w("### 5.1 Set p3 on the random laws: generation, selection, estimation\n")
    rows = []
    stages = []
    for k in K_rand:
        st = arms[k]["sets"]["p3"]
        stages.append("true form selected" if st["exact"] else ("true form in the set, not selected" if st["coverage_exact"] else "true form not in the set"))
    for stg in ("true form not in the set", "true form in the set, not selected", "true form selected"):
        g = [k for k, s_ in zip(K_rand, stages) if s_ == stg]
        e = [ana[k]["est"]["p3"]["error"] for k in g]
        eo = [ana[k]["est"]["o"]["error"] for k in g]
        et_ = [cs(k)[o_info(k)[7]]["err"] for k in g]
        orc_ = [ana[k]["sets"]["p3"]["oracle"] for k in g]
        rows.append([stg, frac(len(g), 128), f3(med(e)), frac(sum(x <= 0.2 for x in e), len(g)), frac(sum(x <= 0.1 for x in e), len(g)),
                     f3(med(orc_)), f3(med(eo)), f3(med(et_)), frac(sum(x <= 0.2 for x in et_), len(g))])
    w(table(["Stage", "Runs", "Median error p3", "within 0.2", "within 0.1", "Median error of the closest candidate of p3", "Median error of o",
             "Median error of the fitted true form (from o)", "Fitted true form within 0.2"], rows))
    e_p3 = [ana[k]["est"]["p3"]["error"] for k in K_rand]
    w(f"Over the 128 runs: median error of p3 {f3(med(e_p3))} (within 0.2: {frac(sum(x <= 0.2 for x in e_p3), 128)}); of o {f3(med(e_o))} "
      f"({frac(sum(x <= 0.2 for x in e_o), 128)}); of the fitted true form in every run {f3(med(e_always))} "
      f"({frac(sum(x <= 0.2 for x in e_always), 128)}); of the penalized sieve {f3(med([ana[k]['est']['pen']['error'] for k in K_rand]))} "
      f"({frac(sum(ana[k]['est']['pen']['error'] <= 0.2 for k in K_rand), 128)}); of the control-function spline "
      f"{f3(med([ana[k]['est']['cf']['error'] for k in K_rand]))} ({frac(sum(ana[k]['est']['cf']['error'] <= 0.2 for k in K_rand), 128)}).\n")

    w("### 5.2 The fitted true form by law and cell: the estimation floor\n")
    w("Error of the inserted true form after its GMM refit (whether or not it is selected), 16 runs per law, 32 per cell and law group. "
      "\"Refit above the law\": J of the refit exceeds J at the law's own constants (a local minimum or a bound).\n")
    rows = []
    for l in rl:
        ks = [k for k in K_rand if k[1] == l]
        ins = [(k, cs(k)[errs[k]["true_idx"]]) for k in ks]
        rows.append([l.replace("p18_", ""), f"`{laws[l]['expr']}`", f3(med([c["err"] for _, c in ins])), f3(max(c["err"] for _, c in ins)),
                     frac(sum(c["err"] <= 0.2 for _, c in ins), 16), frac(sum(c["err"] <= 0.1 for _, c in ins), 16),
                     frac(sum(c["J"] > errs[k]["J_law"] + 1e-6 for k, c in ins), 16), frac(sum(c["bound"] for _, c in ins), 16),
                     frac(sum(arms[k]["sets"]["o"]["exact"] for k in ks), 16), frac(sum(arms[k]["sets"]["p3"]["coverage_exact"] for k in ks), 16),
                     frac(sum(arms[k]["sets"]["p3"]["exact"] for k in ks), 16), f3(med([ana[k]["est"]["p3"]["error"] for k in ks])),
                     f3(med([ana[k]["est"]["o"]["error"] for k in ks]))])
    w(table(["Law", "Expression", "Median error of the fitted true form", "Max", "within 0.2", "within 0.1", "Refit above the law", "At the bound",
             "o selects the true form", "p3 holds the true form", "p3 selects it", "Median error p3", "Median error o"], rows))
    rows = []
    for c in CELLS:
        ks = [k for k in K_rand if k[0] == c]
        ins = [(k, cs(k)[errs[k]["true_idx"]]) for k in ks]
        rows.append([c, f3(med([x["err"] for _, x in ins])), frac(sum(x["err"] <= 0.2 for _, x in ins), 32), frac(sum(x["err"] <= 0.1 for _, x in ins), 32),
                     frac(sum(x["J"] > errs[k]["J_law"] + 1e-6 for k, x in ins), 32), frac(sum(arms[k]["sets"]["o"]["exact"] for k in ks), 32),
                     frac(sum(arms[k]["sets"]["p3"]["coverage_exact"] for k in ks), 32), frac(sum(arms[k]["sets"]["p3"]["exact"] for k in ks), 32)])
    w(table(["Cell", "Median error of the fitted true form", "within 0.2", "within 0.1", "Refit above the law", "o selects the true form",
             "p3 holds the true form", "p3 selects it"], rows))

    w("### 5.3 Equivalent or nearly equivalent forms not counted as the true form\n")
    # p3 selected not exact, yet close
    notex = [k for k in K_rand if not arms[k]["sets"]["p3"]["exact"]]
    e_ne = [ana[k]["est"]["p3"]["error"] for k in notex]
    w(f"Set p3, random laws: the selected formula does not have the true form in {len(notex)} of 128 runs. Among those its error is at most 0.02 in "
      f"{sum(e <= 0.02 for e in e_ne)}, at most 0.05 in {sum(e <= 0.05 for e in e_ne)}, at most 0.1 in {sum(e <= 0.1 for e in e_ne)}, at most 0.2 in "
      f"{sum(e <= 0.2 for e in e_ne)}; above 0.2 in {sum(e > 0.2 for e in e_ne)}.")
    ex_not_rec = sum(1 for k in K_rand for i in arms[k]["sets"]["p3"]["members"] if arms[k]["cands"][i]["exact"] and not arms[k]["cands"][i]["recovered"])
    runs_enr = sum(1 for k in K_rand if any(arms[k]["cands"][i]["exact"] and not arms[k]["cands"][i]["recovered"] for i in arms[k]["sets"]["p3"]["members"]))
    sel_enr = sum(1 for k in K_rand if arms[k]["sets"]["p3"]["exact"] and not arms[k]["sets"]["p3"]["recovered"])
    w(f"Candidates of p3 that reproduce the law exactly with more constants than the law (true form without the bound, not with it): {ex_not_rec} "
      f"candidates in {runs_enr} runs; selected in {sel_enr} runs.")
    # how close can non-exact candidates' forms get: candidate fits within 0.02 of law that aren't exact
    near_runs = sum(1 for k in K_rand if any((not c["exact"]) and c["err"] <= 0.05 for i, c in enumerate(cs(k)) if i in set(arms[k]["sets"]["p3"]["members"])))
    w(f"Runs in which p3 holds a candidate without the true form whose fit is within 0.05 of the law: {near_runs} of 128. The test of form refits a "
      "candidate to the noise-free law and asks for a relative error below 1e-4, so a form that approximates the law closely over the sample "
      "without being algebraically equal to it is not the true form; the counts above say how often such a form is what the procedure returns.\n")
    # by law: selected not exact, median error
    rows = []
    for l in rl:
        ks = [k for k in K_rand if k[1] == l]
        ne = [k for k in ks if not arms[k]["sets"]["p3"]["exact"]]
        forms = Counter("templates" if "templates" in arms[k]["sets"]["p3"]["origin"] else "search" for k in ne)
        rows.append([l.replace("p18_", ""), frac(len(ne), 16), f3(med([ana[k]["est"]["p3"]["error"] for k in ne])),
                     frac(sum(ana[k]["est"]["p3"]["error"] <= 0.1 for k in ne), len(ne)) if ne else "–",
                     frac(sum(ana[k]["est"]["p3"]["error"] <= 0.2 for k in ne), len(ne)) if ne else "–", forms["templates"], forms["search"]])
    w(table(["Law", "p3 does not select the true form", "Median error of those", "within 0.1", "within 0.2", "selected from the templates", "from a search"], rows))

    w("### 5.4 Set o on the textbook laws\n")
    mt = [k for k in K_text if not arms[k]["sets"]["o"]["exact"]]
    w(f"The selected formula of o does not have the true form in {len(mt)} of 64 runs of the textbook laws "
      f"(by law: {dict(Counter(k[1] for k in mt))}; by cell: {dict(Counter(k[0] for k in mt))}). Median error of the selected formula in those runs "
      f"{f3(med([ana[k]['est']['o']['error'] for k in mt]))}; within 0.2 in {sum(ana[k]['est']['o']['error'] <= 0.2 for k in mt)}.\n")

    # ---------------------------------------------------------------- 6. reading
    def tot(res, name, ks, thr=0.2):
        e = [res[name][k]["err"] for k in ks]
        return f"{f3(med(e))}, {sum(x <= thr for x in e)}/{len(ks)}"

    ra, rj = "(a) J + BIC, no structure term", "(d6) J alone"
    harmful = [s for s in stats if s["cat"].startswith("HARMFUL")]
    w("## 6. Reading (exploratory, not pre-specified; written into the script after its tables had been seen)\n")
    w(f"- The misses of set o are not failures of the refit. The J of the fitted true form is never above the J at the law's own constants "
      f"(0 of 128), no J is non-finite, a constant of the fitted true form is at the bound in 3 of 128 runs (one law), and copies of the true "
      f"form refitted from different starts agree. The fitted true form is within 0.2 of the law in {sum(e <= 0.2 for e in e_always)} of 128 runs.")
    w(f"- In {sum(s['dJ'] > 0 for s in stats)} of the {n_m} misses the true form has the lower J and loses on the penalties: on J + BIC already in "
      f"{dec['BIC term decides: the true form has the lower J, loses on J + BIC already (more constants)']} (the selected formula has fewer constants and "
      f"a J higher by less than ln n per constant saved), and only with the structure term in "
      f"{dec['structure term decides: the true form wins on J + BIC, loses with the structure term']}. In the other "
      f"{sum(s['dJ'] <= 0 for s in stats)} another form has the lower J in the sample. Near-ties are rare.")
    w(f"- Harm: {len(harmful)} of the {n_m} misses return a function above 0.2 where the fitted true form is within 0.2 "
      f"(by law: {dict(Counter(s['law'].replace('p18_', '') for s in harmful))}); {sum(s['e_sel'] <= 0.2 for s in stats)} are within 0.2 and "
      f"{sum(s['e_sel'] <= 0.1 for s in stats)} within 0.1; the selected function is closer than the fitted true form in "
      f"{sum(s['e_sel'] < s['e_true'] - 1e-9 for s in stats)}. Two laws (g06, g07) account for {sum(s['law'] in ('p18_g06', 'p18_g07') for s in stats)} "
      f"misses, all within 0.2: in most of them a formula with one or two constants approximates a law with three.")
    w(f"- Counterfactual rules (median error, runs within 0.2). Set p3, all 512 runs: base {tot(res_p3, base, keys)}; without the structure term "
      f"{tot(res_p3, ra, keys)}; J alone {tot(res_p3, rj, keys)}. Outside the class (320): base {tot(res_p3, base, K_out)}; without the structure "
      f"term {tot(res_p3, ra, K_out)}; J alone {tot(res_p3, rj, K_out)}. Inside (192): base {tot(res_p3, base, K_in)}; without the structure term "
      f"{tot(res_p3, ra, K_in)}; J alone {tot(res_p3, rj, K_in)}. Set o, random laws (128), true form selected: base "
      f"{sum(res_o[base][k]['exact'] for k in K_rand)}, without the structure term {sum(res_o[ra][k]['exact'] for k in K_rand)}, J alone "
      f"{sum(res_o[rj][k]['exact'] for k in K_rand)}. Dropping the structure term lowers the median error and raises the count within 0.2 over all "
      f"runs, outside and inside, by a few runs (on the random laws alone the median does not fall: sections 3.4 and 3.5); dropping every penalty helps outside and hurts inside (the derivative most). No rule built from the saved scores "
      f"brings the selection of the true form in o near 80%: the limit is the BIC term at these sample sizes, not the structure term.")
    w(f"- For p3 on the random laws the larger loss is upstream of the selection: the true form is absent from the set in "
      f"{sum(not arms[k]['sets']['p3']['coverage_exact'] for k in K_rand)} of 128 runs, and where it is absent the closest candidate of the set "
      f"is itself farther from the law than the fitted true form would be (section 5.1).\n")

    OUT.mkdir(exist_ok=True)
    MD.write_text("\n".join(L), encoding="utf-8")
    print("wrote", MD)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("errors", "report"), required=True)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    if a.part == "errors":
        errors(min(a.workers, 2))
    else:
        report()
