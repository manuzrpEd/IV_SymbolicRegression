"""Phase 12: the selections of the applications made again with the candidate set that Phase 12 decided.

    python experiments/phase12_apps.py --part run [--only fes oj ak holdout enigh calibrated] [--workers 5]
    python experiments/phase12_apps.py --part report        # -> experiments/phase12/apps.md

`phase12/DECISION.md`, point 4: if the method's candidate set for one regressor becomes the plain front with the
templates (no distilled front, no library path), the selections of the applications are made again from the saved
searches with those candidates, and both selections are reported. This script does that. Nothing is searched: every
run reads the fronts its original script saved and scores them as that script does (same data, instruments, K,
clustering, weight, seeds and tests), with the candidates restricted to the sources "plain" and "templates".

Applications and what is saved of each:

- fes: `phase6_engel.py`, 21 runs; fronts in `phase6/engel.json`. `run_one(..., sources=("plain", "templates"))`.
- enigh: `phase10_enigh.py`, 24 runs; fronts in `phase10/enigh.json`. The same call with the clusters.
- holdout: `phase10_enigh.py --holdout`. The fronts of the first-half searches were not saved, so the selection is
  redone only as far as logic allows: a selection that came from the plain front or the templates is still the
  minimizer over the smaller set (the same scores, a subset that contains the minimizer); a verdict "identified"
  or "rejected" of such a selection is unchanged (fewer candidates cannot add a discordant one, and the S test of
  the selection does not depend on the candidates); a verdict "weakly identified" is confirmed if the report with
  the templates alone as alternatives is already "weakly identified", and is otherwise not determined. A selection
  that came only from the distilled front or the library path cannot be redone.
- oj: `phase11_oj.py`, 22 runs; `phase11/oj.jsonl` keeps every scored candidate with its sources, so the selection
  is the minimizer of the saved scores over the candidates proposed by "plain" or "templates", and the
  identification report is computed again with those candidates.
- ak: `phase6_ak.py`, two instrument sets. Only the selection and plain PySR's pick were saved, not the fronts, and
  the original candidate set had no templates. What can be computed without a search: the scores of the saved
  selection, of plain PySR's pick and of the eleven templates. Every member of the plain front scored at least the
  saved selection's score (it minimized over a superset), so the new selection is determined when the saved
  selection is on the plain front or when a template scores below it. The report is computed with the known
  candidates only, so "identified" is not a determined verdict there ("weakly identified" and "rejected" are).
- calibrated: `phase11_calibrated.py`, part B, 60 runs; fronts in `phase11/calibrated-B.jsonl` (`run.searched`).
  Each replication is drawn again from its seed and scored by `run_one` with the two sources.

Distance: RMS over the run's sample of the new selected function minus the old one, in standard deviations of the
old function over that sample (not defined when the old function is constant).
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
OUT = HERE / "phase12"
NEW = ("plain", "templates")
PARTS = ("fes", "oj", "ak", "holdout", "enigh", "calibrated")
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected", None: "not determined"}
SUBS = ("all", "nokids", "kids")
CACHE: dict = {}


def out_path(part: str) -> Path:
    return OUT / f"apps_{part}.jsonl"


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()] if path.exists() else []


# ------------------------------------------------------------------ comparisons

def same_formula(e1: str, e2: str) -> bool:
    from symiv.expressions import parametrize

    f1, f2 = parametrize(e1, 1), parametrize(e2, 1)
    return str(f1.form) == str(f2.form) and bool(np.allclose(f1.values, f2.values, rtol=1e-6, atol=1e-9))


def distance(new: str, old: str, X: np.ndarray) -> float | None:
    from symiv.expressions import parametrize

    fo, fn = parametrize(old, 1)(X), parametrize(new, 1)(X)
    sd = float(np.std(fo))
    if not np.isfinite(sd) or sd < 1e-12 * max(1.0, float(np.max(np.abs(fo)))):
        return None
    return float(np.sqrt(np.mean((fn - fo) ** 2)) / sd)


def slim(r: dict) -> dict:
    """What the report needs of a `run_one` result."""
    s = r["selected"]["s05"]
    return dict(expr=s["expr"], sources=s["sources"], p=s["p"], verdict=r["verdict"], S=r["S_selected"], critical=r["critical"],
                n_in_set=r["n_in_set"], n_candidates=r["n_candidates"], max_distance=r["max_distance"], n=r["n"], K=r["K"],
                first_stage_F=r["first_stage_F"], shape=r["shape"], ar_intervals=r["ar_intervals"], ar_bounded=r["ar_bounded"],
                wald_se=r["wald_se"], reasons=r["reasons"],
                tests={k: dict(S=t["S"], rejected=t["rejected"], expr=t["expr"]) for k, t in r["tests"].items()},
                in_set=(r["selected"].get("s05_in_set") or {}).get("expr"), seconds=r["seconds"])


def compare(saved: dict, new: dict, X: np.ndarray) -> dict:
    """Old (four sources, as saved) against new (plain + templates) for a `run_one` result."""
    o, n = slim(saved), slim(new)
    same = same_formula(o["expr"], n["expr"])
    return dict(old=o, new=n, same_selection=same, distance=distance(n["expr"], o["expr"], X),
                # A selection proposed by a kept source is still the minimizer: the two runs must agree on it.
                expected_same=bool(set(o["sources"]) & set(NEW)),
                tests_max_abs_diff={k: abs(o["tests"][k]["S"] - n["tests"][k]["S"]) for k in o["tests"]},
                tests_agree=all(o["tests"][k]["rejected"] == n["tests"][k]["rejected"] for k in o["tests"]),
                critical_agrees=bool(np.isclose(o["critical"], n["critical"])),
                first_stage_agrees=bool(np.isclose(o["first_stage_F"], n["first_stage_F"], rtol=1e-8)))


# ------------------------------------------------------------------ workers (one task each; data cached per process)

def _fes(key: str) -> dict:
    import phase6_engel as P6

    if "fes" not in CACHE:
        df, X, Z, kids = P6.load(HERE.parent / "data" / "engel95.csv", "logexp", "logwages", "nkids")
        CACHE["fes"] = (df, X, Z, {"all": np.ones(len(df), bool), "nokids": kids == 0, "kids": kids > 0},
                        json.loads((HERE / "phase6" / "engel.json").read_text()))
    df, X, Z, masks, saved = CACHE["fes"]
    share, sub = key.split("|")
    m = masks[sub]
    r = P6.run_one(df[share].to_numpy(float)[m], X[m], Z[m], searched=saved[key]["searched"], sources=NEW)
    return compare(saved[key], r, X[m])


def _enigh_data():
    import phase10_enigh as E

    if "enigh" not in CACHE:
        d = E.load()
        CACHE["enigh"] = (d, d[["logexp"]].to_numpy(float), d[["logwages"]].to_numpy(float), d["upm"].to_numpy())
    return CACHE["enigh"]


def _enigh(key: str) -> dict:
    import phase10_enigh as E
    from phase6_engel import run_one

    d, X, Z, psu = _enigh_data()
    if "enigh_saved" not in CACHE:
        CACHE["enigh_saved"] = json.loads((E.OUT_DIR / "enigh.json").read_text())
    saved = CACHE["enigh_saved"][key]
    share, sub = key.split("|")
    kids = d["menores"].to_numpy()
    m = {"all": np.ones(len(d), bool), "nokids": kids == 0, "kids": kids > 0}[sub]
    r = run_one(d[share].to_numpy(float)[m], X[m], Z[m], searched=saved["searched"], clusters=psu[m], sources=NEW)
    return compare(saved, r, X[m])


def _holdout(share: str) -> dict:
    import phase10_enigh as E
    from symiv.criteria import clustered, gmm_criterion
    from symiv.identification import identification_report
    from symiv.templates import template_candidates

    o = json.loads((E.OUT_DIR / "enigh_holdout.json").read_text())[share]
    checks = json.loads((HERE / "phase11" / "checks.json").read_text())["holdout"]
    second = {row["form"]: dict(uncorrected=row["uncorrected"], corrected=row["corrected"], rejected_corrected=row["rejected_corrected"])
              for row in checks["rows"] if row["share"] == share}
    out = dict(old=dict(expr=o["selected"], sources=o["sources"], verdict=o["verdict"], S=o["S_fit"], critical=o["critical_fit"],
                        n_in_set=o["n_in_set"], n_candidates=o["n_candidates"]),
               second_half_old=second, critical_second_half=checks["critical"], fronts_saved=False)
    kept = bool(set(o["sources"]) & set(NEW))
    out["selection_determined"] = kept
    if not kept:
        out.update(new=None, note="the selection came from a dropped source and the first-half fronts were not saved")
        return out
    new = dict(expr=o["selected"], sources=[s for s in o["sources"] if s in NEW], S=o["S_fit"], critical=o["critical_fit"])
    if o["verdict"] in ("identified", "rejected"):
        new.update(verdict=o["verdict"], verdict_basis="unchanged: the same selection, and a subset of the candidates")
    else:  # weakly identified: the report with the templates alone as the alternatives
        d, X, Z, psu = _enigh_data()
        psus = np.unique(psu)
        first = set(np.random.default_rng(0).permutation(psus)[: len(psus) // 2])
        a = d["upm"].isin(first).to_numpy()
        assert int(a.sum()) == o["n_fit"], "the split is not the saved one"
        y = d[share].to_numpy(float)
        rep = identification_report(o["selected"], template_candidates(), X[a], y[a], clustered(gmm_criterion(Z[a]), psu[a]), seed=0)
        new.update(S_recomputed=float(rep.S_selected))
        if rep.verdict == "weakly identified":
            new.update(verdict="weakly identified", verdict_basis="the report with the templates alone as alternatives is already weakly identified")
        else:
            new.update(verdict=None, verdict_basis="not determined: the plain front of the first half was not saved "
                                                   f"(with the templates alone the report says {rep.verdict})")
        new.update(templates_only=dict(verdict=rep.verdict, n_in_set=len(rep.formula_set) - 1, n_candidates=len(rep.candidates),
                                       max_distance=rep.max_distance, reasons=rep.reasons[:4]))
    out.update(new=new, second_half_new=second, distance=0.0)
    return out


def _oj(key: str) -> dict:
    import phase10_oj as OJ
    import phase11_oj as P11
    from symiv import selection
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm, pilot_weight
    from symiv.identification import s_statistic

    brand, spec = key.split("|")
    brand = int(brand)
    if "oj" not in CACHE:
        CACHE["oj"] = {(r["brand"], r["spec"]): r for r in P11.read()}
    saved = CACHE["oj"][(brand, spec)]
    t0 = time.time()
    s = OJ.load(brand, spec)
    X, y = s["X"], s["y"]
    crit = OJ.criterion(s["log_cost"], s["D"], s["week"])
    assert (len(y), crit.K) == (saved["n"], saved["K"])
    seed = 0
    cands = [c for c in saved["candidates"] if set(c["sets"]) & set(NEW)]
    best = min(cands, key=lambda c: (c["score_n"], c["p"], c["nodes"]))
    gaps = sorted(c["score_n"] for c in cands)
    o = saved["score_n"]
    new = dict(expr=best["expr"], fitted=best["fitted"], form=best["form"], sets=[x for x in best["sets"] if x in NEW], p=best["p"], J=best["J"],
               score=best["score_n"], gap=float(gaps[1] - gaps[0]) if len(gaps) > 1 else None, shape=OJ.shape(best["fitted"], X[:, 0]),
               n_candidates=len(cands), diagnostic=P11.diagnostic(best["fitted"], [c["expr"] for c in cands], X, y, crit, seed))
    old = dict(expr=o["expr"], fitted=o["fitted"], form=o["form"], sets=o["sets"], p=o["p"], J=o["J"], gap=o["gap"], shape=o["shape"],
               score=min(c["score_n"] for c in saved["candidates"]), n_candidates=len(saved["candidates"]), diagnostic=o["diagnostic"])
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
    bench = {}
    for name, expr in OJ.BENCHMARKS.items():
        form = parametrize(expr, 1)
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=seed, weight=W)
        S, _ = s_statistic(form, X, y, crit, fit.theta, seed=seed)
        bench[name] = dict(S=float(S), S_saved=saved["benchmarks"][name]["S"], rejected=bool(S > new["diagnostic"]["critical"]),
                           rejected_saved=bool(saved["benchmarks"][name]["S"] > o["diagnostic"]["critical"]))
    return dict(brand=brand, spec=spec, n=saved["n"], weeks=saved["weeks"], K=saved["K"], old=old, new=new,
                same_selection=best["form"] == o["form"] and same_formula(best["fitted"], o["fitted"]),
                expected_same=bool(set(o["sets"]) & set(NEW)), distance=distance(best["fitted"], o["fitted"], X), benchmarks=bench,
                seconds=time.time() - t0)


AK_SETS = {"30 within-cohort QOB contrasts (AK Table V)": True, "3 overall QOB contrasts": False}


def _ak(name: str) -> dict:
    import phase6_ak as AK
    from phase4_analysis import N_SYMBOLS, nodes
    from symiv import selection
    from symiv.criteria import MomentCriterion
    from symiv.criteria.instruments import orthonormalize
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm, pilot_weight
    from symiv.identification import identification_report
    from symiv.selection import mmsc
    from symiv.templates import TEMPLATES

    t0 = time.time()
    saved = json.loads((AK.OUT_DIR / "ak.json").read_text())["sets"][name]
    y, X, qob, yob = AK.load()
    n = len(y)
    B = AK.instrument_matrix(qob, yob, AK_SETS[name])
    crit = MomentCriterion(orthonormalize(B), "gmm")
    assert crit.K == saved["K"]
    kappa_s = np.log(N_SYMBOLS["default"] + 1)
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT) if selection.WEIGHT else None
    pool = [("old selection", saved["pick_structure"]), ("plain pick", saved["plain_pick"])] + [(f"template {k}", e) for k, e in TEMPLATES.items()]
    scored: dict[str, dict] = {}
    for label, e in pool:  # as phase6_ak.select
        form = parametrize(e, 1)
        k = str(form.form)
        if k in scored:
            scored[k]["labels"].append(label)
            continue
        fit = fit_gmm(form, X, y, crit, n_starts=2, weight=W)
        if not np.isfinite(fit.J):
            continue
        bic = mmsc(fit, n, "bic")
        scored[k] = dict(expr=str(form.expr(fit.theta)), form=k, p=form.n_constants, nodes=nodes(form.expr()), J=float(fit.J), bic=float(bic),
                         s05=float(bic + 0.5 * nodes(form.expr()) * kappa_s), labels=[label])
    cands = list(scored.values())
    key = lambda c: (c["s05"], c["p"], c["nodes"])  # noqa: E731
    of = lambda label: next(c for c in cands if label in c["labels"])  # noqa: E731
    old, plain_pick = of("old selection"), of("plain pick")
    templates = [c for c in cands if any(lb.startswith("template") for lb in c["labels"])]
    best_template = min(templates, key=key)
    old_on_plain = "plain pick" in old["labels"] or any(lb.startswith("template") for lb in old["labels"])  # known to be among the new candidates
    # Every plain-front member scored >= the old selection. The new selection is the minimizer over plain + templates.
    if old_on_plain:
        new, determined = min([old] + templates, key=key), True
    elif key(best_template) < key(old):
        new, determined = best_template, True
    else:
        new, determined = min([plain_pick] + templates, key=key), False
    rng = np.random.default_rng(1)
    idx = rng.choice(n, size=AK.DIAG_POINTS, replace=False)
    crit_sub = MomentCriterion(orthonormalize(B[idx]), "gmm")
    known = [c for c in cands if c is not old or old_on_plain]
    rep = identification_report(new["expr"], [c["expr"] for c in known], X[idx], y[idx], crit_sub)
    exact = determined and rep.verdict in ("weakly identified", "rejected")
    return dict(set=name, K=crit.K, n=n, first_stage_F=saved["first_stage_F"],
                old=dict(expr=saved["pick_structure"], verdict=saved["verdict"], n_in_set=saved["n_in_set"], n_candidates=saved["n_candidates"],
                         max_distance=saved["max_distance"], s05_rescored=old["s05"], refitted=old["expr"], returns=saved["returns_structure"]),
                new=dict(expr=new["expr"], labels=new["labels"], s05=new["s05"], p=new["p"], verdict=rep.verdict, verdict_determined=exact,
                         selection_determined=determined, S=rep.S_selected, critical=rep.critical, n_in_set=len(rep.formula_set) - 1,
                         n_candidates=len(rep.candidates), max_distance=rep.max_distance, reasons=rep.reasons[:5], ar_bounded=rep.ar_bounded,
                         returns=AK.returns(new["expr"])),
                old_selection_on_plain_front=old_on_plain, best_template=dict(expr=best_template["expr"], s05=best_template["s05"]),
                plain_pick=dict(expr=plain_pick["expr"], s05=plain_pick["s05"]),
                scored=[dict(labels=c["labels"], expr=c["expr"], p=c["p"], nodes=c["nodes"], J=c["J"], s05=c["s05"]) for c in sorted(cands, key=key)],
                same_selection=new is old, distance=distance(new["expr"], old["expr"], X), seconds=time.time() - t0)


def _calibrated(key: str) -> dict:
    import phase11_calibrated as C
    from phase6_engel import run_one
    from symiv.expressions import parametrize
    from symiv.recovery import form_recovered

    if "pop" not in CACHE:
        CACHE["pop"] = C.population()
        CACHE["B"] = {(b["law"], b["r"]): b for b in C.read(C.OUT_DIR / "calibrated-B.jsonl")}
    pop = CACHE["pop"]
    law_key, r = key.split("|")
    r = int(r)
    b = CACHE["B"][(law_key, r)]
    y, X, Z, labels = C.draw(pop, law_key, r)
    assert len(y) == b["run"]["n"]
    law = pop["laws"][law_key]
    res = run_one(y, X, Z, seed=r, searched=b["run"]["searched"], clusters=labels, sources=NEW)
    sel = res["selected"]["s05"]["expr"]
    rec = form_recovered(sel, law["law"], pop["X"])
    f_sel = parametrize(sel, 1)(pop["X"])
    out = compare(b["run"], res, X)
    out.update(law=law_key, r=r,
               old_rec=dict(form_recovered=b["form_recovered"], distance=b["distance"], p_selected=b["p_selected"]),
               new_rec=dict(form_recovered=bool(rec.recovered), rel_error=float(rec.rel_error), p_selected=int(rec.n_constants),
                            distance=float(np.sqrt(np.mean((f_sel - law["fP"]) ** 2)) / law["fP"].std())))
    return out


def work(part: str, key: str) -> tuple[str, str, dict]:
    warnings.filterwarnings("ignore")
    t = time.time()
    rec = dict(fes=_fes, enigh=_enigh, holdout=_holdout, oj=_oj, ak=_ak, calibrated=_calibrated)[part](key)
    rec["key"] = key
    rec["task_seconds"] = time.time() - t
    return part, key, rec


def tasks(part: str) -> list[str]:
    if part == "fes":
        from phase6_engel import SHARES
        return [f"{s}|{sub}" for sub in SUBS for s in SHARES]
    if part == "enigh":
        from phase10_enigh import SHARES
        return [f"{s}|{sub}" for sub in SUBS for s in SHARES]
    if part == "holdout":
        from phase10_enigh import SHARES
        return list(SHARES)
    if part == "oj":
        import phase11_oj as P11
        return [f"{r['brand']}|{r['spec']}" for r in sorted(P11.read(), key=lambda r: (P11.SPECS.index(r["spec"]), r["brand"]))]
    if part == "ak":
        return list(AK_SETS)
    import phase11_calibrated as C
    return [f"{b['law']}|{b['r']}" for b in sorted(C.read(C.OUT_DIR / "calibrated-B.jsonl"), key=lambda b: (b["r"], C.LAWS.index(b["law"])))]


def line(part: str, rec: dict) -> str:
    if part == "ak":
        return f"{VERDICT[rec['old']['verdict']]} -> {VERDICT[rec['new']['verdict']]}  {rec['new']['expr'][:70]}"
    if part == "oj":
        return f"{VERDICT[rec['old']['diagnostic']['verdict']]} -> {VERDICT[rec['new']['diagnostic']['verdict']]}  same={rec['same_selection']}  {rec['new']['fitted'][:70]}"
    if part == "holdout":
        return f"determined={rec['selection_determined']}  {VERDICT[rec['old']['verdict']]} -> {VERDICT[rec['new']['verdict']] if rec['new'] else 'not redone'}"
    return f"{VERDICT[rec['old']['verdict']]} -> {VERDICT[rec['new']['verdict']]}  same={rec['same_selection']}  {rec['new']['expr'][:70]}"


def run(only: list[str], workers: int) -> None:
    OUT.mkdir(exist_ok=True)
    todo = []
    for part in only:
        done = {r["key"] for r in read(out_path(part))}
        todo += [(part, k) for k in tasks(part) if k not in done]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} start: {len(todo)} tasks, {workers} workers", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(work, part, key): (part, key) for part, key in todo}
        for i, fut in enumerate(as_completed(futures), 1):
            part, key = futures[fut]
            try:
                _, _, rec = fut.result()
            except Exception as exc:  # keep going; the task stays undone and is tried again on the next call
                print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{i}/{len(todo)}] {part} {key} FAILED: {type(exc).__name__}: {exc}", flush=True)
                continue
            with out_path(part).open("ab", buffering=0) as fh:
                fh.write((json.dumps(rec, default=float) + "\n").encode("utf-8"))
            print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{i}/{len(todo)}] {part:10s} {key:28s} {rec['task_seconds']:5.0f}s  {line(part, rec)}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} done in {(time.time() - t0) / 60:.1f} minutes", flush=True)


# ------------------------------------------------------------------ report

def short(expr: str | None) -> str:
    import sympy as sp

    if expr is None:
        return "–"
    try:
        return f"`{sp.sympify(expr).evalf(4)}`"
    except Exception:
        return f"`{expr}`"


def src(names: list[str]) -> str:
    """Sources of a candidate, each once (run_one lists a source once per front member of the same form)."""
    return "+".join(dict.fromkeys(names))


def same_form(e1: str, e2: str) -> bool:
    from symiv.expressions import parametrize

    return str(parametrize(e1, 1).form) == str(parametrize(e2, 1).form)


def fmt_dist(v) -> str:
    return "not defined (old function constant)" if v is None else f"{v:.3f}"


def counts(verdicts: list) -> str:
    return " / ".join(str(sum(v == k for v in verdicts)) for k in ("identified", "weakly identified", "rejected"))


def yn(v: bool) -> str:
    return "rejected" if v else "not rejected"


def engel_section(w, title: str, rows: list[dict], order: list[str], sub_labels: dict) -> None:
    by = {r["key"]: r for r in rows}
    rows = [by[k] for k in order if k in by]
    w(f"## {title}\n")
    if not rows:
        w("No runs yet.\n")
        return
    old_v, new_v = [r["old"]["verdict"] for r in rows], [r["new"]["verdict"] for r in rows]
    w(f"- Runs: {len(rows)} of {len(order)}. Verdicts concordant / discordant / rejected: old {counts(old_v)}; new {counts(new_v)}. "
      f"Verdict changed in {sum(a != b for a, b in zip(old_v, new_v))} runs.")
    w(f"- Same selected formula in {sum(r['same_selection'] for r in rows)} runs (same form, whatever the constants, in "
      f"{sum(same_form(r['old']['expr'], r['new']['expr']) for r in rows)}). The old selection had been proposed by the plain front or "
      f"a template in {sum(r['expected_same'] for r in rows)} runs; of those, the new selection is the same in "
      f"{sum(r['same_selection'] for r in rows if r['expected_same'])}.")
    worst = max(max(r["tests_max_abs_diff"].values()) for r in rows)
    w(f"- Fixed forms recomputed against the saved ones: the rejection of the Working–Leser and quadratic forms agrees in "
      f"{sum(r['tests_agree'] for r in rows)} of {len(rows)} runs (largest |difference in S| {worst:.2g}); the critical value agrees in "
      f"{sum(r['critical_agrees'] for r in rows)}, the first-stage F in {sum(r['first_stage_agrees'] for r in rows)}.")
    w(f"- Working–Leser rejected in {sum(r['new']['tests']['wl']['rejected'] for r in rows)} runs, quadratic in "
      f"{sum(r['new']['tests']['quad']['rejected'] for r in rows)}.\n")
    w("| Share | Sample | Old selection (sources) | New selection (sources) | Verdict: old → new | S of the selection (critical): old → new | "
      "Not rejected / candidates: old → new | Working–Leser | Quadratic | Distance new − old |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        share, sub = r["key"].split("|")
        o, n = r["old"], r["new"]
        new_cell = "same" if r["same_selection"] else short(n["expr"])
        w(f"| {share} | {sub_labels[sub]} | {short(o['expr'])} ({src(o['sources'])}) | {new_cell} ({src(n['sources'])}) | "
          f"{VERDICT[o['verdict']]} → {VERDICT[n['verdict']]} | {o['S']:.1f} ({o['critical']:.1f}) → {n['S']:.1f} ({n['critical']:.1f}) | "
          f"{o['n_in_set']}/{o['n_candidates']} → {n['n_in_set']}/{n['n_candidates']} | {yn(n['tests']['wl']['rejected'])} | "
          f"{yn(n['tests']['quad']['rejected'])} | {fmt_dist(r['distance'])} |")
    w("")


def detail(w, r: dict) -> None:
    o, n = r["old"], r["new"]
    w("### Food at home, all households: the new selection in full\n")
    for label, s in (("Old", o), ("New", n)):
        ars = "; ".join(f"[{lo:.6g}, {hi:.6g}]" + ("" if b else " (unbounded)") for (lo, hi), b in zip(s["ar_intervals"], s["ar_bounded"]))
        q = ", ".join(f"{v:.4f} at {x:.3f}" for x, v in zip(s["shape"]["quantiles"], s["shape"]["values"]))
        w(f"- {label}: `{s['expr']}` ({src(s['sources'])}); {VERDICT[s['verdict']]}; S = {s['S']:.2f} against {s['critical']:.2f}; "
          f"{s['n_in_set']} of {s['n_candidates']} other candidates not rejected, the farthest {s['max_distance']:.3f} sd away; "
          f"Anderson–Rubin intervals of the constants: {ars or 'none (the selection is rejected)'}; value at the 10th, 50th and 90th percentiles "
          f"of log expenditure: {q}.")
    w(f"- Distance between the two functions: {fmt_dist(r['distance'])} sd of the old function.")
    for reason in n["reasons"][:4]:
        w(f"  - {reason[:200]}")
    w("")


def report() -> None:
    import phase6_engel as P6
    import phase10_enigh as E
    import phase10_oj as OJ
    import phase11_calibrated as C

    L: list[str] = []
    w = L.append
    w("# Phase 12: the applications selected again with the plain front and the templates\n")
    w("Generated by `experiments/phase12_apps.py`. `DECISION.md`, point 4: the selections of the applications are made again from the "
      "saved searches with the candidates of the method that Phase 12 decided (the Pareto front of the plain search and the eleven "
      "templates; no distilled front, no library path), and both selections are reported. Nothing is searched again. Data, "
      "instruments, K, clustering, weight, seeds and tests are those of each application's script. \"Old\" is the saved run with the "
      "four sources pooled; \"new\" is the same run with the two sources. Verdicts: concordant, discordant and rejected are the "
      "report's \"identified\", \"weakly identified\" and \"rejected\". Distance: RMS over the run's sample of the new selected "
      "function minus the old one, in standard deviations of the old function. Formulas are printed to four digits.\n")

    fes = read(out_path("fes"))
    engel_section(w, "1. FES 1995 Engel curves (`phase6_engel.py`)", fes, [f"{s}|{sub}" for sub in SUBS for s in P6.SHARES], P6.SUBSAMPLES)

    enigh = read(out_path("enigh"))
    engel_section(w, "2. ENIGH 2022 Engel curves (`phase10_enigh.py`)", enigh, [f"{s}|{sub}" for sub in SUBS for s in E.SHARES],
                  {"all": "all households", "nokids": "no members under 18", "kids": "with members under 18"})
    food = next((r for r in enigh if r["key"] == "food_home|all"), None)
    if food:
        detail(w, food)

    hold = {r["key"]: r for r in read(out_path("holdout"))}
    w("### Hold-out check (`phase10_enigh.py --holdout`)\n")
    if hold:
        w("The fronts of the searches on the first half of the sampling units were not saved, and nothing is searched again. A selection "
          "that the plain front or a template had proposed is still the minimizer over the smaller candidate set, so it is unchanged, and "
          "so is its test on the second half; its verdict is unchanged if it was concordant or rejected, and for a discordant one the "
          "report was computed again with the templates alone as alternatives. A selection that only the distilled front or the library "
          "path had proposed cannot be redone. Second half: the Anderson–Rubin statistic with the estimation error of the constants "
          "(`phase11_checks.py --part holdout`, \"corrected\"), critical value "
          f"{next(iter(hold.values()))['critical_second_half']:.1f}.\n")
        det = [r for r in hold.values() if r["selection_determined"]]
        w(f"- New selection determined in {len(det)} of {len(hold)} shares (in each, the same formula as the old one); not determined in "
          f"{len(hold) - len(det)}. Verdicts of the determined ones, concordant / discordant / rejected / not determined: old "
          f"{counts([r['old']['verdict'] for r in det])} / 0; new {counts([r['new']['verdict'] for r in det])} / "
          f"{sum(r['new']['verdict'] is None for r in det)}.\n")
        w("| Share | Old selection on the first half (sources) | New selection | Verdict: old → new | Second half, selection: corrected statistic | "
          "Working–Leser | Quadratic |")
        w("|---|---|---|---|---|---|---|")
        mark = lambda t: f"{t['corrected']:.1f}" + (" (rejected)" if t["rejected_corrected"] else "")  # noqa: E731
        for share in E.SHARES:
            if share not in hold:
                continue
            r = hold[share]
            o, s2 = r["old"], r["second_half_old"]
            if r["new"]:
                new_cell, v_new, sel_cell = "same", VERDICT[r["new"]["verdict"]], mark(s2["selected"])
            else:
                new_cell, v_new, sel_cell = "not redone (fronts not saved)", "not redone", f"old selection: {mark(s2['selected'])}"
            w(f"| {share} | {short(o['expr'])} ({src(o['sources'])}) | {new_cell} | {VERDICT[o['verdict']]} → {v_new} | {sel_cell} | "
              f"{mark(s2['wl'])} | {mark(s2['quad'])} |")
        w("")
        for share, r in hold.items():
            if r["new"] and "templates_only" in r["new"]:
                t = r["new"]["templates_only"]
                w(f"- {share}: with the templates alone as alternatives the report says {VERDICT[t['verdict']]} ({t['n_in_set']}/{t['n_candidates']} "
                  f"not rejected, farthest {t['max_distance']:.2f} sd); {r['new']['verdict_basis']}.")
        w("")
    else:
        w("No runs yet.\n")

    oj = sorted(read(out_path("oj")), key=lambda r: (("promo", "cross").index(r["spec"]), r["brand"]))
    w("## 3. Orange juice (`phase11_oj.py`)\n")
    if oj:
        ov, nv = [r["old"]["diagnostic"]["verdict"] for r in oj], [r["new"]["diagnostic"]["verdict"] for r in oj]
        w(f"- Runs: {len(oj)}. Verdicts concordant / discordant / rejected: old {counts(ov)}; new {counts(nv)}. Verdict changed in "
          f"{sum(a != b for a, b in zip(ov, nv))} runs.")
        w(f"- Same selected formula in {sum(r['same_selection'] for r in oj)} runs (same form, whatever the constants, in "
          f"{sum(same_form(r['old']['fitted'], r['new']['fitted']) for r in oj)}). The old selection had been proposed by the plain front or a "
          f"template in {sum(r['expected_same'] for r in oj)} runs; of those, the new selection is the same in "
          f"{sum(r['same_selection'] for r in oj if r['expected_same'])}.")
        worst = max(abs(b["S"] - b["S_saved"]) for r in oj for b in r["benchmarks"].values())
        agree = sum(all(b["rejected"] == b["rejected_saved"] for b in r["benchmarks"].values()) for r in oj)
        w(f"- Fixed forms recomputed against the saved ones: the rejections agree in {agree} of {len(oj)} runs (largest |difference in S| {worst:.2g}). "
          + "; ".join(f"{name} rejected in {sum(r['benchmarks'][name]['rejected'] for r in oj)}" for name in OJ.BENCHMARKS) + ".")
        up = lambda key: sum(abs(r[key]["shape"]["elasticity"][2]) > abs(r[key]["shape"]["elasticity"][0]) for r in oj)  # noqa: E731
        w(f"- Elasticity larger in absolute value at the 90th percentile of the price than at the 10th: old {up('old')}, new {up('new')} of {len(oj)} runs.\n")
        w("| Product | Controls | Old selection (sources) | New selection (sources) | Verdict: old → new | S of the selection (critical): old → new | "
          "Not rejected / checked: old → new | Constant elasticity | Semi-log | Elasticity at the 10th, 50th, 90th percentile of price: old → new | Distance new − old |")
        w("|---|---|---|---|---|---|---|---|---|---|---|")
        el = lambda s: ", ".join(f"{v:.2f}" for v in s["shape"]["elasticity"])  # noqa: E731
        for r in oj:
            o, n = r["old"], r["new"]
            do, dn = o["diagnostic"], n["diagnostic"]
            w(f"| {OJ.BRANDS[r['brand']]} | {r['spec']} | {short(o['fitted'])} ({src(o['sets'])}) | "
              f"{'same' if r['same_selection'] else short(n['fitted'])} ({src(n['sets'])}) | {VERDICT[do['verdict']]} → {VERDICT[dn['verdict']]} | "
              f"{do['S_selected']:.1f} ({do['critical']:.1f}) → {dn['S_selected']:.1f} ({dn['critical']:.1f}) | "
              f"{do['n_in_set']}/{do['n_checked']} → {dn['n_in_set']}/{dn['n_checked']} | {yn(r['benchmarks']['constant elasticity']['rejected'])} | "
              f"{yn(r['benchmarks']['semi-log']['rejected'])} | {el(o)} → {el(n)} | {fmt_dist(r['distance'])} |")
        w("")
    else:
        w("No runs yet.\n")

    ak = {r["key"]: r for r in read(out_path("ak"))}
    w("## 4. Angrist–Krueger (`phase6_ak.py`)\n")
    if ak:
        w("The run saved its selection and plain PySR's pick, not the fronts, and its candidate set had no templates (plain front, "
          "distilled front, library path). Computed here without a search: the scores of the saved selection, of plain PySR's pick "
          "and of the eleven templates, on all observations as `phase6_ak.select` does. Every member of the plain front scored at "
          "least the saved selection's score, so the new selection is determined when the saved selection is on the plain front "
          "(it has the form of plain PySR's pick) or a template scores below it. The identification report uses the known candidates "
          "only (plain PySR's pick and the templates) on the script's 50,000-observation subsample; the rest of the plain front could "
          "only add discordant candidates, so \"discordant\" and \"rejected\" are determined and \"concordant\" is not.\n")
        w("| Instruments | Old selection | Old selection known to be on the plain front | New selection (source) | Selection determined | Verdict: old → new | "
          "S of the new selection or best known candidate (critical) | Not rejected / known candidates | Score: old selection, best template | "
          "Return at 9, 13, 17 years: old → new or best known | Distance new − old |")
        w("|---|---|---|---|---|---|---|---|---|---|---|")
        for name in AK_SETS:
            if name not in ak:
                continue
            r = ak[name]
            o, n = r["old"], r["new"]
            ret = lambda d: ", ".join(f"{v:.3f}" for v in d.values())  # noqa: E731
            if n["selection_determined"]:
                v_new = VERDICT[n["verdict"]] + ("" if n["verdict_determined"] else " (not determined)")
                new_cell = f"{'same' if r['same_selection'] else short(n['expr'])} ({', '.join(n['labels'])})"
            else:  # the old selection scores below every known candidate: it is the new one if the plain front holds it
                v_new = (f"not determined: {VERDICT[o['verdict']]} as before if the old selection is on the plain front; "
                         f"{VERDICT[n['verdict']]} for the best known candidate")
                new_cell = ("not determined: the old selection if the plain front holds it (the front was not saved), otherwise a member of "
                            f"the plain front that scores between the two; best known candidate {short(n['expr'])} ({', '.join(n['labels'])})")
            w(f"| {name} (K = {r['K']}) | {short(o['expr'])} | {'yes' if r['old_selection_on_plain_front'] else 'not known'} | "
              f"{new_cell} | {'yes' if n['selection_determined'] else 'no'} | "
              f"{VERDICT[o['verdict']]} → {v_new} | {n['S']:.1f} ({n['critical']:.1f}) | {n['n_in_set']}/{n['n_candidates']} (old: {o['n_in_set']}/{o['n_candidates'] - 1}) | "
              f"{o['s05_rescored']:.2f}, {r['best_template']['s05']:.2f} | {ret(o['returns'])} → {ret(n['returns'])} | {fmt_dist(r['distance'])} |")
        w("")
        for name, r in ak.items():
            w(f"Scores, {name}:\n")
            for c in r["scored"]:
                w(f"- {c['s05']:.2f} (J {c['J']:.2f}, p {c['p']}, nodes {c['nodes']}): {short(c['expr'])} ({', '.join(c['labels'])})")
            for reason in r["new"]["reasons"][:3]:
                w(f"  - report: {reason[:200]}")
            w("")
    else:
        w("No runs yet.\n")

    cal = sorted(read(out_path("calibrated")), key=lambda r: (C.LAWS.index(r["law"]), r["r"]))
    w("## 5. The simulation calibrated to ENIGH, part B (`phase11_calibrated.py`)\n")
    if cal:
        w("Each replication is drawn again from its seed and `run_one` is called with the saved fronts of its two searches and the two "
          "sources. Columns as in `phase11/calibrated.md`, part B; \"has Max\" counts the selections whose formula contains a kink "
          "(`Max`).\n")
        worst = max(max(r["tests_max_abs_diff"].values()) for r in cal)
        w(f"- Runs: {len(cal)} of 60. Same selected formula in {sum(r['same_selection'] for r in cal)} (same form, whatever the constants, in "
          f"{sum(same_form(r['old']['expr'], r['new']['expr']) for r in cal)}); verdict changed in "
          f"{sum(r['old']['verdict'] != r['new']['verdict'] for r in cal)}. The old selection had been proposed by the plain front or a template in "
          f"{sum(r['expected_same'] for r in cal)} runs; of those, the new selection is the same in {sum(r['same_selection'] for r in cal if r['expected_same'])}.")
        w(f"- Fixed forms recomputed against the saved ones: rejections agree in {sum(r['tests_agree'] for r in cal)} of {len(cal)} runs "
          f"(largest |difference in S| {worst:.2g}).\n")
        w("| Planted law | Candidates | Runs | Concordant | Discordant | Rejected | Planted form selected | Selection has Max | Distance to the planted law: median | max | "
          "WL rejected | Q rejected | Among concordant: planted form | has Max | distance: median | max |")
        w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for law in C.LAWS:
            rows = [r for r in cal if r["law"] == law]
            if not rows:
                continue
            for label, side, rec in (("old (four sources)", "old", "old_rec"), ("new (plain + templates)", "new", "new_rec")):
                n = len(rows)
                ident = [r for r in rows if r[side]["verdict"] == "identified"]
                dist = np.array([r[rec]["distance"] for r in rows])
                di = np.array([r[rec]["distance"] for r in ident])
                w(f"| {C.LABEL[law]} | {label} | {n} | {len(ident)}/{n} | {sum(r[side]['verdict'] == 'weakly identified' for r in rows)}/{n} | "
                  f"{sum(r[side]['verdict'] == 'rejected' for r in rows)}/{n} | {sum(r[rec]['form_recovered'] for r in rows)}/{n} | "
                  f"{sum('Max' in r[side]['expr'] for r in rows)}/{n} | {np.median(dist):.3f} | {dist.max():.3f} | "
                  f"{sum(r[side]['tests']['wl']['rejected'] for r in rows)}/{n} | {sum(r[side]['tests']['quad']['rejected'] for r in rows)}/{n} | "
                  + (f"{sum(r[rec]['form_recovered'] for r in ident)}/{len(ident)} | {sum('Max' in r[side]['expr'] for r in ident)}/{len(ident)} | "
                     f"{np.median(di):.3f} | {di.max():.3f} |" if ident else "– | – | – | – |"))
        w("")
        w("Runs, one per line: planted law, replication; old → new verdict (not rejected / candidates); S of the selection against the critical "
          "value; planted form or not; distance to the planted law; the selections with their sources; distance between the two selections.\n")
        for r in cal:
            o, n = r["old"], r["new"]
            w(f"- {C.LABEL[r['law']]} r={r['r']}: {VERDICT[o['verdict']]} ({o['n_in_set']}/{o['n_candidates']}) → {VERDICT[n['verdict']]} "
              f"({n['n_in_set']}/{n['n_candidates']}); S {o['S']:.1f} → {n['S']:.1f} vs {n['critical']:.1f}; form "
              f"{'yes' if r['old_rec']['form_recovered'] else 'no'} → {'yes' if r['new_rec']['form_recovered'] else 'no'}; "
              f"{r['old_rec']['distance']:.3f} → {r['new_rec']['distance']:.3f}; {short(o['expr'])} ({src(o['sources'])}) → "
              f"{'same' if r['same_selection'] else short(n['expr'])} ({src(n['sources'])}); {fmt_dist(r['distance'])}")
        w("")
    else:
        w("No runs yet.\n")
    (OUT / "apps.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {OUT / 'apps.md'}: fes {len(fes)}, enigh {len(enigh)}, holdout {len(hold)}, oj {len(oj)}, ak {len(ak)}, calibrated {len(cal)}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "report"])
    parser.add_argument("--only", nargs="+", default=list(PARTS), choices=PARTS)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    if args.part == "run":
        run(args.only, min(args.workers, 5))
    report()


if __name__ == "__main__":
    main()
