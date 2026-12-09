"""Phase 22: the reduced-form check recomputed with a stable projection, on every saved run that reports it.
NOT PRE-SPECIFIED.

    python experiments/phase22_stable.py --part run [--limit N] [--budget 480] [--groups p15 p16 ...]   # resumable, one process
    python experiments/phase22_stable.py --part report                                                   # -> phase22_checks/stable.md

Status. Written after every result below had been read, in reply to a defect found in review
(experiments/phase22_checks/defect_a_*): `symiv.reduced_form.control_function_deviation` projects on a nuisance
matrix that holds rounding-error directions of the finite-difference gradient, and the deviation, which the amended
verdict compares with 0.10, moves with the rounding. `symiv.reduced_form_stable.control_function_deviation_stable`
computes the same quantity stably (its docstring says what differs). This script asks what the published counts
would have been with it. No search is run, no data are drawn, no existing file is modified; the records of the
evaluations are read only and the samples are regenerated from their seeds.

For every run of a group, with the selected formula and the sample of the run: the check as coded (compared with
the value in the saved record) and the stable check. Records: one JSON line per run in
experiments/phase22_checks/stable.jsonl, keyed by (group, key); a run already there without an exception is
skipped. The run stops after `--limit` new records or after `--budget` seconds and is launched again.

Groups (how the formula and the sample of a run are rebuilt is the code of the script named):
  p15       Phase 15 (third evaluation), 512 runs: `phase15.analyse_task`; formula from phase15/arms.jsonl, set (c).
  p16       Phase 16 (fourth), 384 runs: the same task on the cells of `phase16`.
  p17       Phase 17 (fifth), 1,260 runs of the design and 160 second searches: `phase17.analyse_task`; the formula
            is in phase17/analysis.jsonl.
  explore   The exploration on Phases 12 and 14 in which the check and its threshold were chosen
            (`phase15_exploration.py`, phase15/exploration.jsonl), 1,396 runs.
  sens      The sensitivity of Phase 17 to a tuning constant (`phase17_sensitivity.py`), 320 runs x 8 variants.
  p21b      The deviation of the selection of the templates alone in the re-analysis of the five evaluations
            (`phase21_reanalysis.py --part metrics`, field `check_b`); its verdicts are those of
            phase21/tplreport.jsonl where that record exists.
  app15     The Engel curves of ENIGH, 24 selections of the method and 24 of the larger set (`phase15_enigh.py`).
  app17     Food at home, ENIGH: all households and the composition strata, both weightings (`phase17_enigh.py`,
            the check is unweighted there).
  appw      The weighted application (`phase20_weighted.py`): for each of its four cells the unweighted check and
            the weighted one (`weighted_control_function_deviation` with clusters, against the stable function
            with `weights=` and `clusters=`); the cell's verdict uses the weighted one in the cells UW and WW.
  appx      The exclusion sensitivity (`phase20_exclusion.py`): the outcome shifted by gamma psi.
  apps      The repeated searches (`phase20_stability.py`).
No script of the repository computes the check for the Family Expenditure Survey, the Angrist-Krueger sample or the
orange juice panel, so there is nothing to recompute for them.

The report gives, by group: the runs compared; the largest difference between the check as coded now and the saved
value; the runs in which the amended verdict (report concordant and deviation at most 0.10) changes, each listed;
and the published headline counts with the saved deviation and with the stable one. For Phase 17 the stable values
are also compared with those of the reviewer's rows (defect_a_rows_v2.jsonl, variant fd_svd8, cut 1e-6).
"""
from __future__ import annotations

import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).parent
OUT_DIR = ROOT / "phase22_checks"
ROWS = OUT_DIR / "stable.jsonl"
MD = OUT_DIR / "stable.md"
REVIEW = OUT_DIR / "defect_a_rows_v2.jsonl"
T = 0.10
GROUPS = ("p15", "p16", "p17", "explore", "app15", "app17", "appw", "appx", "apps", "sens", "p21b")
TITLE = {"p15": "Phase 15 (third evaluation)", "p16": "Phase 16 (fourth evaluation)", "p17": "Phase 17 (fifth evaluation)",
         "explore": "The exploration on Phases 12 and 14 (where the check was chosen)", "sens": "Phase 17, sensitivity to a tuning constant",
         "p21b": "Phase 21, the templates alone in the five evaluations", "app15": "ENIGH, eight shares and three samples (phase15_enigh)",
         "app17": "ENIGH, food at home, strata and weightings (phase17_enigh)", "appw": "ENIGH, the weighted application (phase20_weighted)",
         "appx": "ENIGH, exclusion sensitivity (phase20_exclusion)", "apps": "ENIGH, repeated searches (phase20_stability)"}


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as fh:
        return [json.loads(line) for line in fh if line.strip()]


# ------------------------------------------------------------------ the runs of each group


def _sim(r: dict) -> dict:
    return dict(kind="sim", design=r["design"], law=r["law"], n=r["n"], seed=r["seed"], params=r["params"])


def tasks_eval(ph: int) -> list[dict]:
    mod = __import__(f"phase{ph}")
    _, ARMS, ANALYSIS = mod.files(False)
    rows = {mod.key(r): r for r in read(ANALYSIS) if "exception" not in r}
    expr = {} if ph == 17 else {mod.key(r): r["arms"]["c"]["expr"] for r in read(ARMS) if "error" not in r}
    out = []
    for k, r in rows.items():
        extra = dict(recovered=bool(r["recovered"]))
        if ph == 17:
            extra["fullset"] = r.get("fullset", {}).get("verdict")
        out.append(dict(group=f"p{ph}", key=list(k), grid=r["grid"], cell=r["setting"], law=r["law"], seed=r["seed"], n=r["n"], verdict=r["verdict"],
                        expr=r["expr"] if ph == 17 else expr[k], error=r["error"]["method"], saved=r["check"], sample=_sim(r), extra=extra))
    return out


def tasks_explore() -> list[dict]:
    import phase12  # noqa: F401  (registers the random laws of Phase 12)
    import phase14  # noqa: F401

    ident = lambda r, ph: (ph, r.get("grid", ""), r["design"], r["law"], r["n"], r["seed"], json.dumps(r["params"], sort_keys=True))  # noqa: E731
    expr = {}
    for ph in (12, 14):
        for r in read(ROOT / f"phase{ph}" / "arms.jsonl"):
            if isinstance(r.get("arms"), dict) and "c" in r["arms"] and r.get("d", 1) == 1:
                expr.setdefault(ident(r, ph), []).append(r["arms"]["c"]["expr"])
    out, seen = [], {}
    for e in read(ROOT / "phase15" / "exploration.jsonl"):
        k = ident(e, e["phase"])
        i = seen[k] = seen.get(k, -1) + 1  # the exploration kept every line of the records, in their order
        out.append(dict(group="explore", key=[str(x) for x in k] + [i], grid=e["grid"], cell=e["design"], law=e["law"], seed=e["seed"], n=e["n"],
                        verdict=e["verdict"], expr=expr[k][i], error=e["error"], saved=e["check"], sample=_sim(e), extra=dict(phase=e["phase"])))
    return out


def tasks_sens() -> list[dict]:
    import phase17

    rows = {(r["setting"], r["law"], r["seed"], r["variant"]): r for r in read(phase17.OUT_DIR / "sensitivity.jsonl") if "exception" not in r}
    out = []
    for k, r in sorted(rows.items(), key=lambda kv: kv[0][:3]):  # the variants of a run together: one sample
        design, params, n = phase17.CELLS[r["setting"]]
        out.append(dict(group="sens", key=list(k), grid="out", cell=r["setting"], law=r["law"], seed=r["seed"], n=n, verdict=r["verdict"], expr=r["expr"],
                        error=r["error"], saved=dict(dev=r["dev"]), sample=dict(kind="sim", design=design, law=r["law"], n=n, seed=r["seed"], params=params),
                        extra=dict(variant=r["variant"])))
    return out


def tasks_p21b() -> list[dict]:
    import phase21_reanalysis as P21

    M = {r["uid"]: r for r in read(P21.OUT_DIR / "metrics.jsonl") if "exception" not in r}
    TP = {r["uid"]: r for r in read(P21.OUT_DIR / "tplreport.jsonl") if "exception" not in r}
    out = []
    for ev in (1, 2, 3, 4, 5):
        for r in P21.load(ev):
            if r["uid"] not in M:
                continue
            out.append(dict(group="p21b", key=[r["uid"]], grid=r["grid"], cell=r["cell"], law=r["law"], seed=r["seed"], n=r["n"],
                            verdict=TP.get(r["uid"], {}).get("verdict"), expr=r["expr_b"], error=r["err_b"], saved=M[r["uid"]]["check_b"], sample=_sim(r),
                            extra=dict(ev=ev, cls=r["cls"])))
    return out


def tasks_apps(group: str) -> list[dict]:
    out = []

    def add(key, cell, verdict, expr, saved, sample, **extra):
        out.append(dict(group=group, key=key, grid="", cell=cell, law="", seed=None, n=None, verdict=verdict, expr=expr, error=None, saved=saved,
                        sample=sample, extra=extra))

    if group == "app15":
        res = json.loads((ROOT / "phase15" / "enigh_check.json").read_text(encoding="utf-8"))
        for k in sorted(res):
            share, sub = k.split("|")
            for tag in ("new", "old"):
                c = res[k][tag]
                add([k, tag], f"{k}, {'method' if tag == 'new' else 'larger set'}", c["verdict"], c["expr"], dict(dev=c["dev"]),
                    dict(kind="enigh10", share=share, sub=sub), tag=tag)
    elif group == "app17":
        an = json.loads((ROOT / "phase17" / "enigh_use.json").read_text(encoding="utf-8"))["analysis"]
        for cell, a in an.items():
            add([cell], cell, a["verdict"], a["selected"]["expr"], a["check"], dict(kind="enigh17", sample=cell.split("|")[0]), decides=True)
    elif group == "appw":
        for r in read(ROOT / "phase20" / "weighted.jsonl"):
            if "error" in r or not r["unit"].startswith("analyse:"):
                continue
            for kind in ("unweighted", "weighted"):
                add([r["unit"], kind], f"{r['cell']}, {kind} check", r["analysis"]["verdict"], r["analysis"]["selected"]["expr"], r["checks"][kind],
                    dict(kind="enigh17", sample="S0", weighted=kind == "weighted"), decides=(kind == "weighted") == (r["cell"][1] == "W"), amended_saved=r["amended"])
    elif group in ("appx", "apps"):
        name = "exclusion" if group == "appx" else "stability"
        for r in read(ROOT / "phase20" / f"{name}.jsonl"):
            if "error" in r or "analysis" not in r:
                continue
            a = r["analysis"]
            shift = dict(direction=r["direction"], gamma_pp=r["gamma_pp"]) if group == "appx" else None
            add([r["unit"]], r["unit"], a["verdict"], a["selected"]["expr"], a["check"], dict(kind="enigh17", sample="S0", shift=shift), decides=True,
                amended_saved=a["amended_verdict"])
        out = list({json.dumps(t["key"]): t for t in out}.values())  # the last record of a unit
    return out


def tasks(group: str) -> list[dict]:
    if group in ("p15", "p16", "p17"):
        return tasks_eval(int(group[1:]))
    return {"explore": tasks_explore, "sens": tasks_sens, "p21b": tasks_p21b}.get(group, lambda: tasks_apps(group))()


# ------------------------------------------------------------------ samples

_CACHE: dict = {}


def sample_of(spec: dict):
    """(X, y, Z, weights, clusters) of a run. The last simulated sample and the ENIGH tables are kept in memory."""
    if spec["kind"] == "sim":
        tag = json.dumps(spec, sort_keys=True)
        if _CACHE.get("sim_tag") != tag:
            from symiv.dgp import simulate

            s = simulate(spec["design"], spec["law"], n=spec["n"], seed=spec["seed"], **spec["params"])
            _CACHE["sim_tag"], _CACHE["sim"] = tag, (s.X, s.y, s.Z, None, None)
        return _CACHE["sim"]
    if spec["kind"] == "enigh10":  # as phase15_enigh.main
        if "d10" not in _CACHE:
            import phase10_enigh as E

            _CACHE["d10"] = E.load()
        d = _CACHE["d10"]
        kids = d["menores"].to_numpy()
        dd = d[{"all": kids >= 0, "nokids": kids == 0, "kids": kids > 0}[spec["sub"]]]
        return dd[[spec["share"]]].to_numpy(float)[:, 0], dd[["logexp"]].to_numpy(float), dd[["logwages"]].to_numpy(float), None, None
    if "s17" not in _CACHE:  # the samples of phase17_enigh.samples; S0 is the sample of phase20_common.enigh
        import phase17_enigh as P17E

        _CACHE["s17"] = P17E.samples()
    s = _CACHE["s17"][spec["sample"]]
    y = s["y"]
    if spec.get("shift"):  # as phase20_exclusion.task
        import phase20_exclusion as PX

        y = y - spec["shift"]["gamma_pp"] / 100.0 * PX.directions(s["Z"])[spec["shift"]["direction"]]
    if spec.get("weighted"):
        return y, s["X"], s["Z"], s["w"], s["psu"]
    return y, s["X"], s["Z"], None, None


def compute(t: dict) -> dict:
    from symiv.expressions import parametrize
    from symiv.reduced_form import control_function_deviation
    from symiv.reduced_form_stable import control_function_deviation_stable
    from symiv.reduced_form_weighted import weighted_control_function_deviation

    t0 = time.time()
    a = sample_of(t["sample"])
    if t["sample"]["kind"] == "sim":
        X, y, Z, w, cl = a
    else:
        y, X, Z, w, cl = a
    f = parametrize(t["expr"], 1)
    if w is None:
        coded, stable = control_function_deviation(f, X, y, Z), control_function_deviation_stable(f, X, y, Z)
    else:
        coded = weighted_control_function_deviation(f, X, y, Z, w, clusters=cl)
        stable = control_function_deviation_stable(f, X, y, Z, weights=w, clusters=cl)
    with np.errstate(all="ignore"):
        fx = np.asarray(f(np.asarray(X, float).reshape(len(y), -1)), float)
        fx_sd = float(fx.std()) if np.all(np.isfinite(fx)) else float("nan")
    return dict(coded=coded, stable=stable, n=int(len(y)), form=str(f.form), fx_sd=fx_sd, y_sd=float(np.std(y)), secs=time.time() - t0)


def run(groups: list[str], limit: int | None, budget: float) -> None:
    warnings.filterwarnings("ignore")
    OUT_DIR.mkdir(exist_ok=True)
    done = {(r["group"], json.dumps(r["key"])) for r in read(ROWS) if "exception" not in r}
    t0, k = time.time(), 0
    with ROWS.open("a", encoding="utf-8") as fo:
        for g in groups:
            ts = tasks(g)
            todo = [t for t in ts if (g, json.dumps(t["key"])) not in done]
            print(f"{time.strftime('%H:%M:%S')} {g}: {len(todo)} to do of {len(ts)}", flush=True)
            for t in todo:
                if (limit is not None and k >= limit) or time.time() - t0 > budget:
                    print(f"stopped: {k} records written in {time.time() - t0:.0f} s; launch again to continue", flush=True)
                    return
                rec = {x: t[x] for x in ("group", "key", "grid", "cell", "law", "seed", "n", "verdict", "expr", "error", "saved", "extra")}
                try:
                    out = compute(t)
                    rec.update(out)
                except Exception:
                    rec["exception"] = traceback.format_exc()
                    print(f"  ERROR {g} {t['key']}: {rec['exception'].strip().splitlines()[-1]}", flush=True)
                fo.write(json.dumps(rec, default=float) + "\n")
                fo.flush()
                k += 1
                if k % 200 == 0:
                    print(f"  {k} records, {time.time() - t0:.0f} s", flush=True)
    print(f"all done: {k} records written in {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ report

BIG = 1e6  # a deviation above this is that of a formula constant on the sample up to rounding


def fin(x) -> float:
    return x if x is not None and math.isfinite(x) and x < BIG else BIG


conc = lambda r: r["verdict"] == "identified"  # noqa: E731
dsaved = lambda r: fin(r["saved"]["dev"])  # noqa: E731
dstable = lambda r: fin(r["stable"]["dev"])  # noqa: E731
dcoded = lambda r: fin(r["coded"]["dev"])  # noqa: E731


def pct(k, n):
    return f"{k}/{n} ({100 * k / n:.0f}%)" if n else "–"


def within(rs, t):
    return sum(r["error"] <= t for r in rs)


def describe(r: dict) -> str:
    g = r["group"]
    if g.startswith("app"):
        return r["cell"]
    lead = {"explore": f"Phase {r['extra'].get('phase')}, ", "sens": f"{r['extra'].get('variant')}, ", "p21b": f"evaluation {r['extra'].get('ev')}, "}.get(g, "")
    return f"{lead}{'second search, ' if r['grid'] == 'rep' else ''}cell {r['cell']}, law {r['law']}, seed {r['seed']}, n {r['n']}"


def table(w, groups, label="Runs"):
    w(f"| {label} | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | "
      "Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |")
    w("|" + "---|" * 14)
    for name, rs in groups:
        if not rs:
            continue
        c = [r for r in rs if conc(r)]
        a, b = [r for r in c if dsaved(r) <= T], [r for r in c if dstable(r) <= T]
        w(f"| {name} | {len(rs)} | {len(c)} | {pct(within(c, .2), len(c))} | {len(a)} | {pct(within(a, .1), len(a))} | {pct(within(a, .2), len(a))} | "
          f"{len(b)} | {pct(within(b, .1), len(b))} | {pct(within(b, .2), len(b))} | {within(c, .2) - within(a, .2)} | {within(c, .2) - within(b, .2)} | "
          f"{sum(dstable(r) <= T < dsaved(r) for r in c)} | {sum(dsaved(r) <= T < dstable(r) for r in c)} |")
    w("")


def p2(rs, dev):
    per = {}
    for r in rs:
        if conc(r) and dev(r) <= T:
            per.setdefault(r["law"], []).append(r["error"] <= 0.2)
    if not per:
        return "no law with an amended positive verdict"
    return (f"laws with at least one amended positive verdict {len(per)} of {len({r['law'] for r in rs})}, mean over these laws of the share within 0.2 "
            f"{100 * statistics.mean(sum(v) / len(v) for v in per.values()):.1f}%, laws with at least one amended positive verdict farther than 0.2 "
            f"{sum(not all(v) for v in per.values())}")


def headline(w, g: str, R: list[dict]) -> None:
    o, i_ = [r for r in R if r["grid"] == "out"], [r for r in R if r["grid"] == "in"]
    cells = list(dict.fromkeys(r["cell"] for r in R))
    if g in ("p15", "p16", "p17"):  # the order of the specification
        mod = __import__(f"phase{g[1:]}")
        cells = [c for c in (mod.SETTINGS if g == "p15" else mod.CELLS) if c in cells]
    by_cell = lambda rs, tag: [(f"{tag}, cell {c}", [r for r in rs if r["cell"] == c]) for c in cells]  # noqa: E731
    if g in ("p15", "p16"):
        table(w, [("Laws outside the class, all (primary)", o)] + by_cell(o, "outside") + [("Textbook laws, all", i_)] + by_cell(i_, "textbook"))
        if g == "p15":
            for name, rs in (("laws outside the class", o), ("textbook laws", i_)):
                c = [r for r in rs if conc(r)]
                a, b = [r for r in c if r["saved"]["p"] >= 0.05], [r for r in c if r["stable"]["p"] >= 0.05]
                w(f"The amendment with the Wald test at 5% in place of the threshold (section 4 of the summary), {name}: saved {len(a)} positive, "
                  f"{within(a, .2)} within 0.2; stable {len(b)} positive, {within(b, .2)} within 0.2.")
            rec = [r for r in i_ if r["extra"]["recovered"] and conc(r)]
            w(f"\nTextbook laws, form recovered and report concordant: {len(rec)}; withheld by the amendment: saved {sum(dsaved(r) > T for r in rec)}, "
              f"stable {sum(dstable(r) > T for r in rec)}.\n")
    elif g == "p17":
        import phase17

        rep = [r for r in R if r["grid"] == "rep"]
        table(w, [("Laws outside the class, all (P1)", o)] + by_cell(o, "outside") + [("Textbook laws, all", i_)] + by_cell(i_, "textbook")
              + [("Second searches (grid rep)", rep)])
        w(f"P2, saved: {p2(o, dsaved)}.\n\nP2, stable: {p2(o, dstable)}.\n")
        for name, rs in (("the condition holds", [r for r in o if r["cell"] in phase17.HOLDS]), ("the condition fails", [r for r in o if r["cell"] not in phase17.HOLDS])):
            c = [r for r in rs if conc(r) and r["error"] <= 0.2]
            w(f"Where {name}, the check keeps of the report's positive verdicts that are within 0.2: saved {pct(sum(dsaved(r) <= T for r in c), len(c))}, "
              f"stable {pct(sum(dstable(r) <= T for r in c), len(c))}.")
        c = [r for r in i_ if r["cell"] in phase17.HOLDS and conc(r)]
        w(f"\nTextbook laws where the condition holds, the check keeps of the report's positive verdicts: saved {pct(sum(dsaved(r) <= T for r in c), len(c))}, "
          f"stable {pct(sum(dstable(r) <= T for r in c), len(c))}.")
        w(f"\nAn amended positive verdict is given, laws outside the class: saved {pct(sum(conc(r) and dsaved(r) <= T for r in o), len(o))}, "
          f"stable {pct(sum(conc(r) and dstable(r) <= T for r in o), len(o))}.")
        fs = [r for r in o if conc(r) and r["extra"].get("fullset") == "identified"]
        fa, fb = [r for r in fs if dsaved(r) <= T], [r for r in fs if dstable(r) <= T]
        w(f"\nPositive over the whole accepted set and passing the check: saved {len(fa)}, within 0.2 {pct(within(fa, .2), len(fa))}; stable {len(fb)}, "
          f"within 0.2 {pct(within(fb, .2), len(fb))}.")
        first = {(r["law"], r["seed"]): r for r in o if r["cell"] == phase17.REP_CELL}
        pairs = [(first[(r["law"], r["seed"])], r) for r in rep if (r["law"], r["seed"]) in first]
        for name, dev in (("saved", dsaved), ("stable", dstable)):
            am = lambda r: conc(r) and dev(r) <= T  # noqa: E731
            w(f"\nSecond search, {len(pairs)} pairs, {name}: same amended verdict {pct(sum(am(a) == am(b) for a, b in pairs), len(pairs))}; amended positive in both "
              f"{sum(am(a) and am(b) for a, b in pairs)}, in one {sum(am(a) != am(b) for a, b in pairs)}, in neither {sum(not am(a) and not am(b) for a, b in pairs)}.")
        w("")
        rv = {json.dumps(r["key"]): r for r in read(REVIEW)}
        both = [(r, rv[json.dumps(r["key"])]) for r in R if json.dumps(r["key"]) in rv]
        if both:
            d = [abs(dstable(r) - fin(q["fd_svd8"]["by_cut"]["1e-06"]["dev"])) for r, q in both]
            w(f"Against the reviewer's rows (variant fd_svd8, cut 1e-6), {len(both)} runs in common: largest difference of the stable deviation {max(d):.3g}; "
              f"deviation on the other side of 0.10 in {sum((dstable(r) <= T) != (fin(q['fd_svd8']['by_cut']['1e-06']['dev']) <= T) for r, q in both)}.\n")
    elif g == "explore":
        groups = (("Phase 12, one regressor", [r for r in R if r["extra"]["phase"] == 12]),
                  ("Phase 14, laws outside the class, n = 2,000", [r for r in R if r["extra"]["phase"] == 14 and r["grid"] == "out" and r["n"] == 2000]),
                  ("Phase 14, laws outside the class, n = 8,000", [r for r in R if r["extra"]["phase"] == 14 and r["grid"] == "out" and r["n"] == 8000]),
                  ("Phase 14, new laws inside the class", [r for r in R if r["extra"]["phase"] == 14 and r["grid"] == "new"]))
        table(w, groups)
        w("The other thresholds of the exploration (concordant runs kept, of which within 0.2), saved / stable:\n")
        w("| Runs | deviation <= 0.05 | <= 0.15 | <= 0.20 |")
        w("|---|---|---|---|")
        for name, rs in groups:
            c = [r for r in rs if conc(r)]
            cellsx = []
            for t in (0.05, 0.15, 0.20):
                a, b = [r for r in c if dsaved(r) <= t], [r for r in c if dstable(r) <= t]
                cellsx.append(f"{len(a)} ({within(a, .2)}) / {len(b)} ({within(b, .2)})")
            w(f"| {name} | " + " | ".join(cellsx) + " |")
        w("")
    elif g == "sens":
        table(w, [(v, [r for r in R if r["extra"]["variant"] == v]) for v in dict.fromkeys(r["extra"]["variant"] for r in R)], "Variant")
    elif g == "p21b":
        have = [r for r in R if r["verdict"] is not None]
        w(f"Runs with a report for the templates alone in phase21/tplreport.jsonl when this was written: {len(have)} of {len(R)}; the table counts those "
          "(the error is that of the selection of the templates alone).\n")
        table(w, [(f"Evaluation {ev}", [r for r in have if r["extra"]["ev"] == ev and r["grid"] != "rep"]) for ev in (1, 2, 3, 4, 5)], "Templates alone")
    else:  # the applications: every selection
        w("| Selection | n | Verdict of the report | Deviation: saved | coded now | stable | df: coded | stable | Decides the verdict | After the check: saved | stable |")
        w("|" + "---|" * 11)
        V = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected", "not testable": "not testable"}
        am = lambda r, d: "withheld" if conc(r) and d > T else V.get(r["verdict"], r["verdict"])  # noqa: E731
        for r in R:
            dec = r["extra"].get("decides", True)
            w(f"| {r['cell']} | {r['n']} | {V.get(r['verdict'], r['verdict'])} | {r['saved']['dev']:.4f} | {r['coded']['dev']:.4f} | {r['stable']['dev']:.4f} | "
              f"{r['coded']['df']} | {r['stable']['df']} | {'yes' if dec else 'no'} | {am(r, dsaved(r))} | {am(r, dstable(r))} |")
        w("")
        if g == "app15":
            for tag, name in (("new", "candidates of the method"), ("old", "larger candidate set")):
                c = [r for r in R if r["extra"]["tag"] == tag and conc(r)]
                w(f"Concordant with the {name}: {len(c)} of {sum(r['extra']['tag'] == tag for r in R)}; of these, deviation at most 0.10: saved "
                  f"{sum(dsaved(r) <= T for r in c)}, stable {sum(dstable(r) <= T for r in c)}.")
            w("")


def report() -> None:
    allr = read(ROWS)
    bad = [r for r in allr if "exception" in r]
    rows = list({(r["group"], json.dumps(r["key"])): r for r in allr if "exception" not in r}.values())
    tpl = {r["uid"]: r["verdict"] for r in read(ROOT / "phase21" / "tplreport.jsonl") if "exception" not in r}
    for r in rows:  # the verdicts of the templates alone as they are on disk now (that file may have grown since the run)
        if r["group"] == "p21b":
            r["verdict"] = tpl.get(r["key"][0], r["verdict"])
    out: list[str] = []
    w = out.append
    w("# The reduced-form check recomputed with a stable projection (NOT PRE-SPECIFIED)\n")
    w("Written by `experiments/phase22_stable.py --part report` from `experiments/phase22_checks/stable.jsonl`; the docstring of that script says what is "
      "computed. \"Saved\" is the deviation in the record of the evaluation (what was published); \"coded now\" is `control_function_deviation` run again "
      "on the regenerated sample; \"stable\" is `symiv.reduced_form_stable.control_function_deviation_stable`. The amended verdict is positive when the "
      f"report is concordant and the deviation is at most {T}. A deviation that is infinite or above 1e6 (a formula constant on the sample) is counted "
      "as above the threshold and left out of the differences.\n")
    w("## Summary\n")
    w("| Group | Runs compared | Exceptions | Largest abs(coded now - saved) | Coded now on the other side of 0.10 than saved | Degenerate | "
      "Largest abs(stable - saved) | above 1e-6 | above 0.001 | above 0.01 | df differs | Deviation crosses 0.10 (all runs) | "
      "Report concordant | Amended verdict changes | to positive | to withheld |")
    w("|" + "---|" * 16)
    flips_all = {}
    for g in GROUPS:
        R = [r for r in rows if r["group"] == g]
        if not R:
            continue
        ok = [r for r in R if dsaved(r) < BIG and dstable(r) < BIG and dcoded(r) < BIG]
        dd = np.array([abs(dstable(r) - dsaved(r)) for r in ok]) if ok else np.zeros(1)
        rep_d = max((abs(dcoded(r) - dsaved(r)) for r in ok), default=0.0)
        dec = [r for r in R if r["extra"].get("decides", True) and r["verdict"] is not None]
        c = [r for r in dec if conc(r)]
        fl = [r for r in c if (dstable(r) <= T) != (dsaved(r) <= T)]
        flips_all[g] = fl
        w(f"| {g}: {TITLE[g]} | {len(R)} | {sum(r['group'] == g for r in bad)} | {rep_d:.3g} | {sum((dcoded(r) <= T) != (dsaved(r) <= T) for r in R)} | "
          f"{len(R) - len(ok)} | {dd.max():.4f} | {int(np.sum(dd > 1e-6))} | {int(np.sum(dd > 1e-3))} | {int(np.sum(dd > 1e-2))} | "
          f"{sum(r['stable']['df'] != r['coded']['df'] for r in ok)} | {sum((dstable(r) <= T) != (dsaved(r) <= T) for r in R)} | {len(c)} | {len(fl)} | "
          f"{sum(dstable(r) <= T for r in fl)} | {sum(dstable(r) > T for r in fl)} |")
    w("")
    w("In `appw` each cell has two rows (the unweighted and the weighted check) and one of them decides the cell's verdict; in `p21b` the verdict is known "
      "only for the runs that have a record in phase21/tplreport.jsonl. The column \"Report concordant\" counts the rows that decide a verdict.\n")
    w("## Every amended verdict that changes\n")
    n_fl = sum(len(v) for v in flips_all.values())
    if not n_fl:
        w("None.\n")
    else:
        w("| Group | Run | Selected formula (form) | Deviation: saved | stable | df: coded | stable | Error of the formula | Change |")
        w("|" + "---|" * 9)
        for g, fl in flips_all.items():
            for r in fl:
                err = "–" if r["error"] is None else f"{r['error']:.3f}"
                w(f"| {g} | {describe(r)} | `{r['form']}` | {r['saved']['dev']:.4f} | {r['stable']['dev']:.4f} | {r['coded']['df']} | {r['stable']['df']} | {err} | "
                  f"{'to positive' if dstable(r) <= T else 'to withheld'} |")
        w("")
    for g in GROUPS:
        R = [r for r in rows if r["group"] == g]
        if not R:
            continue
        w(f"## {g}: {TITLE[g]}\n")
        secs = [r["secs"] for r in R]
        w(f"{len(R)} runs; {sum(secs):.0f} s of computation in all, {statistics.median(secs):.3f} s per run at the median.\n")
        headline(w, g, R)
    if bad:
        w("## Exceptions\n")
        for r in bad:
            w(f"- {r['group']} {r['key']}: `{r['exception'].strip().splitlines()[-1]}`")
        w("")
    MD.write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["run", "report", "count"], required=True)
    ap.add_argument("--limit", type=int, default=None, help="at most this many new records in this invocation")
    ap.add_argument("--budget", type=float, default=480.0, help="stop after this many seconds (launch again to continue)")
    ap.add_argument("--groups", nargs="*", default=list(GROUPS), choices=GROUPS)
    a = ap.parse_args()
    if a.part == "run":
        run(a.groups, a.limit, a.budget)
    elif a.part == "count":
        for g_ in a.groups:
            print(g_, len(tasks(g_)))
    else:
        report()
