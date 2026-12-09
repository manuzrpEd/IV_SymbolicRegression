"""Phase 19: an audit of the two minimizations of the method, on a subset of the saved runs of Phase 17.

    python experiments/phase19_audit.py --part count                # prints the subset; writes nothing
    python experiments/phase19_audit.py --part run --workers 3      # no search; resumable -> phase19/audit.jsonl
    python experiments/phase19_audit.py --part report               # -> phase19/audit.md
    (--trial: the trial runs of Phase 17, seeds 900 and above, written to phase19/trial/; --limit N)

NOT PRE-SPECIFIED AS AN EVALUATION. This is an audit of numerics on records that had already been seen: the runs
of Phase 17 were scored, analysed and reported before this script was written. What was fixed before anything
was computed for the audit is the subset, the audit procedure and the rule below. Nothing was tuned on the
subset: the script was tested on the trial runs of Phase 17 only.

Why. Two quantities of the method are minima over the constants of a formula, computed by local searches from
a few starts: the J statistic that the selection ranks candidates by (`fit_gmm`, four starts), and the S
statistic that decides whether a form is in the formula confidence set (`s_statistic`, two starts, three for the
selected form). The confidence set of the paper is defined with the infimum. A search that stops above it
leaves a form out of the set, which can make the set look more concordant than it is. A referee asked how often
that happens. The set that the report computes is called here the non-rejected set as computed; the audit
measures its distance from the set defined with the infimum, as far as a much larger search can tell.

What is fixed:

- The subset: the runs of Phase 17 in the cells `strong`, `het` and `D8`, seeds 500 and 501, all 36 laws, the
  first search (216 runs). Candidate set (c), the plain front and the eleven templates. The samples are drawn
  again from the seeds, the pilot weight and the instruments computed as in `phase12.compute`.
- Reproduction first. For every candidate the J and the score of the selection are computed again as the method
  computes them and compared with the saved values; the report is computed again step by step
  (`phase19_common.prepare`, `verdict_of`) and compared with the saved diagnostic (verdict, S of the selected
  formula, number of other forms in the set, largest distance). A run that does not reproduce is recorded as
  such and left out of the tables.
- The audited minimum of S, for every form of the report with at least one constant
  (`phase19_common.audit_S`): the guards and the cap are those the report computed; 40 starts spread over the
  cube [-10, 10]^p by a Latin hypercube, the report's minimizer and its GMM fit; from each, a least-squares fit
  of the moments and then L-BFGS-B on the statistic, and L-BFGS-B from the start itself where the statistic is
  finite; a Nelder-Mead polish of the three lowest; and scipy's differential evolution over the cube (15 p
  members, 100 generations), polished. The audited minimum is the lowest value found, the report's included,
  so it is never above the report's. It is a better upper bound on the infimum, not the infimum.
- The audited minimum of J, for every candidate with at least one constant (`audit_J`): bounded least squares on
  the pilot-weighted moments from 40 Latin-hypercube starts, the method's estimate and the candidate's own
  constants, and differential evolution with a least-squares polish.
- What is not audited: the two-step GMM fit of each form inside the report, from which its cap is computed and
  its S search starts (it defines the statistic; it is not an infimum in the paper), the pilot weight, and the
  bisection of the AR intervals of the constants.
- Three verdicts for each run. V0: as reported. V1: the selection and every two-step fit as reported, each S
  replaced by its audited minimum and each representative fit by the audited minimizer when the audited minimum
  is lower by more than 1e-6 (the AR intervals of the selected constants are computed again from its audited
  minimizer when that changed). V2: the selection made again with the audited J (same rule: score, then
  constants, then nodes); if the selected form changes, the report is computed for the new selection with
  audited S; otherwise V2 = V1.
- Membership of the non-rejected set: a form is in when its S is at most the 95% point of chi-square(K). With the
  selection unchanged the audit can move a form into the set and not out of it, because the audited minimum is
  never higher. Both directions are counted; a form can leave only when the selection changes (the selected form
  and the others are fitted from different starts).
- THE NUMERICAL-UNCERTAINTY RULE (part of the audit, fixed here).
    A minimum is "not reached" when the audited minimum is below the reported one by more than 0.1 (S and J are
    chi-square-scale statistics; 0.1 moves a p-value by less than half a percentage point at these K).
    A candidate is "numerically uncertain" when its S minimum is not reached AND it is, by either value, within
    the set or changes membership; or when its J minimum is not reached and it is the selected formula or
    becomes it.
    A run is "numerically unstable" when its verdict or its selected form changes (V0 against V2); "numerically
    uncertain" when it is not unstable and has at least one numerically uncertain candidate; "numerically
    stable" otherwise.
- The report gives the counts by cell and by class of law (wave, step, level, bump, textbook): candidates
  audited, minima not reached, membership changes in each direction, changes of verdict in each direction,
  changes of the selected form, the largest drops, the status of the runs, and the positive verdicts with their
  accuracy (selected function within 0.2 sd of the law) before and after.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import statistics  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402

import phase19_common as C  # noqa: E402
from phase12 import read  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.gmm import pilot_weight  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402

TOL = 0.1  # a minimum is "not reached" when the audit is lower by more than this
EPS = 1e-6  # below this difference the reported minimizer is kept
REPRO = 1e-6


def same(a: float, b: float) -> bool:
    return bool((np.isinf(a) and np.isinf(b)) or abs(a - b) <= REPRO * max(1.0, abs(b)))


def drop(a: float, b: float) -> float:
    """reported minus audited; 0 when both are infinite."""
    return 0.0 if np.isinf(a) and np.isinf(b) else float(a - b)


def audited_S(prep, known_audits: dict, seed: int):
    """Audit every item of a prepared report; returns the audits and the (S, minimizer) list for `verdict_of`."""
    audits, S = [], []
    for i, it in enumerate(prep.items):
        p = it.form.n_constants
        if p == 0:
            audits.append(None)
            S.append((it.S, it.theta_s))
            continue
        ck = (it.expr, it.role)
        a = known_audits.get(ck)
        if a is None or a["cap"] != it.guards.get("cap"):
            a = C.audit_S(it.form, prep.X, prep.y, prep.crit, it.guards, [it.theta_s, it.theta_gmm], seed * 1000 + i)
            a["cap"] = it.guards.get("cap")
            known_audits[ck] = a
        audits.append(a)
        S.append((a["value"], np.array(a["theta"])) if a["value"] < it.S - EPS else (it.S, it.theta_s))
    return audits, S


def work(rec: dict) -> dict:
    warnings.filterwarnings("ignore")
    ids = {k: rec[k] for k in C.IDS}
    try:
        t0 = time.time()
        s, crit = C.sample_of(rec)
        X, y, f0, seed = s.X, s.y, s.f0, rec["seed"]
        pool = C.pool_of(rec)
        exprs = [c["expr"] for c in pool]

        # ---- the selection: reproduced, then audited
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        sel_rows, cands = [], []
        for i, c in enumerate(pool):
            cand = score(c["expr"], X, y, crit, n_starts=4, seed=seed, weight=W, structure=selection.STRUCTURE)
            J, sc, p = float(cand.fit.J), float(cand.mmsc), cand.n_constants
            ok = bool(same(J, c["J"]) and same(sc, c["score"]))
            row = dict(expr=c["expr"], p=p, nodes=c["nodes"], J=J, score=sc, J_saved=c["J"], reproduced=ok, J_audit=J, J_secs=0.0)
            theta = cand.fit.theta
            if p > 0:  # a candidate that the method could not fit (J infinite) is audited too, from its own constants
                a = C.audit_J(cand.form, X, y, crit, W, [cand.fit.theta, cand.form.values] if np.isfinite(J) else [cand.form.values], seed * 1000 + i)
                row.update(J_audit=min(J, a["value"]), J_de=a["de"], J_secs=a["secs"])
                if a["value"] < J - EPS and a["theta"] is not None:
                    theta = np.array(a["theta"])
            # the score of the method, J - (K - p) ln n + the structure term, at the audited J
            row["score_audit"] = row["J_audit"] - cand.fit.df * float(np.log(len(y))) + cand.structure if np.isfinite(row["J_audit"]) else float("inf")
            sel_rows.append(row)
            cands.append((cand, theta))
        rank = lambda k: min(range(len(pool)), key=lambda i: (sel_rows[i][k], sel_rows[i]["p"], sel_rows[i]["nodes"]))  # noqa: E731
        i0, i2 = rank("score"), rank("score_audit")
        selection_reproduced = bool(pool[i0]["expr"] == rec["arms"]["c"]["found"])
        sel_changed = bool(str(cands[i2][0].form.form) != str(cands[i0][0].form.form))
        t_sel = time.time() - t0

        # ---- the report: reproduced, then with audited S
        t1 = time.time()
        prep = C.prepare(rec["arms"]["c"]["expr"], exprs, X, y, crit, seed)
        v0 = C.verdict_of(prep)
        repro = C.reproduces(v0, rec["diagnostic"])
        known: dict = {}
        audits, S1 = audited_S(prep, known, seed)
        v1 = C.verdict_of(prep, S1)
        items = []
        for it, a, (s1, th1), in0, in1, d0, d1 in zip(prep.items, audits, S1, v0["in_set"], v1["in_set"], v0["distance"], v1["distance"]):
            items.append(dict(expr=it.expr, role=it.role, p=it.form.n_constants, S=it.S, S_audit=float(s1), in_set=in0, in_set_audit=in1,
                              distance=d0, distance_audit=d1, cap=it.guards.get("cap"),
                              **({} if a is None else dict(S_de=a["de"], basins=a["basins_within_1"], starts_infinite=a["starts_infinite"],
                                                           evals=a["evals"], S_secs=a["secs"]))))
        err0 = C.error_to_law(prep.selected.form(X, prep.selected.form.values), f0)  # at the constants of the selection
        out = ids | dict(K=int(crit.K), critical=prep.c, n_candidates=len(pool), reproduction=repro | dict(selection=selection_reproduced,
                         J_all=bool(all(r["reproduced"] for r in sel_rows)), J_failed=sum(not r["reproduced"] for r in sel_rows)),
                         selection=sel_rows, items=items, v0=v0["verdict"], v1=v1["verdict"], n_in_set0=v0["n_in_set"], n_in_set1=v1["n_in_set"],
                         max_distance0=v0["max_distance"], max_distance1=v1["max_distance"], error0=err0, error_saved=rec["arms"]["c"]["rel_error"],
                         selection_changed=sel_changed, secs_selection=t_sel)

        # ---- V2: the selection made again with the audited J
        v2, err2, moved_out, moved_in = v1["verdict"], err0, 0, 0
        if sel_changed:
            cand2, theta2 = cands[i2]
            new_expr = str(cand2.form.expr(theta2))
            prep2 = C.prepare(new_expr, exprs, X, y, crit, seed)
            _, S2 = audited_S(prep2, known, seed + 7)
            w2 = C.verdict_of(prep2, S2)
            v2 = w2["verdict"]
            err2 = C.error_to_law(prep2.selected.form(X, prep2.selected.form.values), f0)
            in0 = {str(it.form.form) for it, m in zip(prep.items, v0["in_set"]) if m}
            in2 = {str(it.form.form) for it, m in zip(prep2.items, w2["in_set"]) if m}
            moved_out, moved_in = len(in0 - in2), len(in2 - in0)
            out.update(selected_audit=new_expr, selected_audit_found=pool[i2]["expr"], n_in_set2=w2["n_in_set"], max_distance2=w2["max_distance"])
        else:
            moved_in = sum(b and not a for a, b in zip(v0["in_set"], v1["in_set"]))
            moved_out = sum(a and not b for a, b in zip(v0["in_set"], v1["in_set"]))
        out.update(v2=v2, error2=err2, moved_in=moved_in, moved_out=moved_out, secs_report=time.time() - t1, secs=time.time() - t0)
        return out
    except Exception:
        return ids | dict(exception=traceback.format_exc())


# ------------------------------------------------------------------ status, from a record


def status(r: dict) -> tuple[str, int]:
    """The status of a run under the rule of the docstring, and its number of numerically uncertain candidates."""
    unc = 0
    for it in r["items"]:
        if drop(it["S"], it["S_audit"]) > TOL and (it["in_set"] or it["in_set_audit"]):
            unc += 1
    for i, c in enumerate(r["selection"]):
        first = c["score"] == min(x["score"] for x in r["selection"])
        first_a = c["score_audit"] == min(x["score_audit"] for x in r["selection"])
        if drop(c["J"], c["J_audit"]) > TOL and (first or first_a):
            unc += 1
    if r["v2"] != r["v0"] or r["selection_changed"]:
        return "unstable", unc
    return ("uncertain" if unc else "stable"), unc


def run(workers: int, limit: int | None, trial: bool) -> None:
    OUT = C.out_dir(trial) / "audit.jsonl"
    done = C.done_keys(OUT)
    todo = [r for r in C.subset(trial) if C.key(r) not in done][:limit]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} runs to audit ({len(done)} done)", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    t0 = time.time()
    with OUT.open("a") as fo:
        for i, fut in enumerate(as_completed([pool.submit(work, r) for r in todo]), 1):
            out = fut.result()
            C.write_jsonl(fo, out)
            el = time.time() - t0
            msg = "ERROR " + out["exception"].strip().splitlines()[-1] if "exception" in out else f"{out['v0']} -> {out['v1']} -> {out['v2']}  {out['secs']:.0f}s"
            print(f"[{i}/{len(todo)}] {out['setting']:7s} {out['law']:14s} seed={out['seed']} {msg}  about {el / i * (len(todo) - i) / 60:.0f} min left", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  audit done", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    os._exit(0)


def report(trial: bool) -> None:
    OUT = C.out_dir(trial) / "audit.jsonl"
    allrows = read(OUT)
    rows = list({C.key(r): r for r in allrows if "exception" not in r}.values())
    good = [r for r in rows if r["reproduction"]["ok"]]
    L: list[str] = []
    w = L.append
    w("# Phase 19: an audit of the minimizations behind the selection and the report\n")
    w(f"NOT PRE-SPECIFIED AS AN EVALUATION: an audit of numerics on runs of Phase 17 that had already been seen; the subset, the procedure and the "
      f"rule were fixed before the audit was computed (docstring of `experiments/phase19_audit.py`, which wrote this file). "
      f"{len(rows)} runs audited{' (TRIAL runs of Phase 17, not the subset)' if trial else ' of 216 in the subset'}; "
      f"{sum('exception' in r for r in allrows)} records with an error.\n")
    w("## 1. Reproduction of the saved values\n")
    nJ = sum(len(r["selection"]) for r in rows)
    w(f"The copy of the report returns the saved diagnostic (verdict, S of the selected formula, size of the set, largest distance) in "
      f"{C.pct(len(good), len(rows))} runs. The J and the score of the selection are reproduced for {C.pct(nJ - sum(r['reproduction']['J_failed'] for r in rows), nJ)} "
      f"candidates, and the selected candidate is the saved one in {C.pct(sum(r['reproduction']['selection'] for r in rows), len(rows))} runs. "
      f"The tables below use the {len(good)} runs whose report is reproduced.\n")

    def line(name, rs):
        if not rs:
            return None
        its = [it for r in rs for it in r["items"] if it["p"] > 0]
        cs = [c for r in rs for c in r["selection"] if c["p"] > 0]
        st = [status(r)[0] for r in rs]
        ch = lambda a, b, k: sum(r["v0"] == a and r[k] == b for r in rs)  # noqa: E731
        I, D, R = "identified", "weakly identified", "rejected"
        dS = [drop(it["S"], it["S_audit"]) for it in its]
        dJ = [drop(c["J"], c["J_audit"]) for c in cs]
        fin = lambda v: max((x for x in v if np.isfinite(x)), default=0.0)  # noqa: E731
        return (f"| {name} | {len(rs)} | {len(its)} | {sum(x > TOL for x in dS)} | {sum(np.isinf(x) for x in dS)} | {fin(dS):.2f} | {sum(status(r)[1] for r in rs)} | "
                f"{sum(r['moved_in'] for r in rs)} / {sum(r['moved_out'] for r in rs)} | {sum(r['moved_in'] + r['moved_out'] > 0 for r in rs)} | "
                f"{ch(I, D, 'v1')} / {ch(D, I, 'v1')} / {ch(R, I, 'v1')} / {ch(R, D, 'v1')} | "
                f"{len(cs)} | {sum(x > TOL for x in dJ)} | {sum(np.isinf(x) for x in dJ)} | {fin(dJ):.2f} | {sum(r['selection_changed'] for r in rs)} | "
                f"{ch(I, D, 'v2') + ch(I, R, 'v2')} / {ch(D, I, 'v2') + ch(R, I, 'v2')} | {sum(r['v0'] != r['v2'] for r in rs)} | "
                f"{st.count('stable')} / {st.count('uncertain')} / {st.count('unstable')} |")

    head = ("| Runs | N | Forms with an audited S | S minimum not reached (drop > 0.1) | of which reported infinite, audited finite | Largest finite drop of S | "
            "Numerically uncertain candidates (rule) | Forms entering / leaving the set | Runs with a change of the set | "
            "S audit alone: concordant to discordant / discordant to concordant / rejected to concordant / rejected to discordant | "
            "Candidates with an audited J | J minimum not reached | of which reported infinite, audited finite | Largest finite drop of J | Runs whose selected form changes | "
            "Both audits: positive verdict lost / gained | Runs whose verdict changes | Status: stable / uncertain / unstable |")
    cells = sorted({r["setting"] for r in good}, key=lambda c: (C.CELLS + (c,)).index(c))
    fams = ("wave", "step", "level", "bump", "textbook")
    w("## 2. Counts by cell and by class of law\n")
    w(head)
    w("|" + "---|" * 18)
    for name, rs in [("All", good)] + [(f"Cell {c}", [r for r in good if r["setting"] == c]) for c in cells] + \
                    [(f"Laws: {f}", [r for r in good if C.family(r["law"]) == f]) for f in fams]:
        ln = line(name, rs)
        if ln:
            w(ln)
    w("")
    w("\"Entering / leaving\": forms whose membership of the non-rejected set differs between the report and the audit (after both audits; with the "
      "selection unchanged a form can enter and cannot leave). The status is that of the rule in the docstring: unstable when the verdict or the "
      "selected form changes, uncertain when a minimum that matters is not reached and nothing changes, stable otherwise.\n")

    w("## 3. Positive verdicts before and after\n")
    w("| Verdict | Concordant runs | Selected function within 0.2 sd of the law | within 0.1 |")
    w("|---|---|---|---|")
    for name, k, e in (("As reported (V0)", "v0", "error0"), ("Audited S, selection as reported (V1)", "v1", "error0"), ("Audited J and S (V2)", "v2", "error2")):
        rs = [r for r in good if r[k] == "identified"]
        w(f"| {name} | {C.pct(len(rs), len(good))} | {C.pct(sum(r[e] <= 0.2 for r in rs), len(rs))} | {C.pct(sum(r[e] <= 0.1 for r in rs), len(rs))} |")
    w("")
    lost = [r for r in good if r["v0"] == "identified" and r["v2"] != "identified"]
    w(f"Positive verdicts that the audit withdraws: {len(lost)}, of which within 0.2 sd of the law: {sum(r['error0'] <= 0.2 for r in lost)}. "
      f"Runs whose selected form changes: {sum(r['selection_changed'] for r in good)}; in them the error of the selected function goes from a median of "
      + (f"{statistics.median(r['error0'] for r in good if r['selection_changed']):.3f} to {statistics.median(r['error2'] for r in good if r['selection_changed']):.3f}"
         if any(r["selection_changed"] for r in good) else "– to –") + ".\n")

    w("## 4. Where the forms that enter the set were\n")
    ent = [it for r in good for it in r["items"] if it["in_set_audit"] and not it["in_set"]]
    if ent:
        ratio = sorted(it["S"] / r_c for r in good for it in r["items"] if it["in_set_audit"] and not it["in_set"] for r_c in [r["critical"]])
        w(f"{len(ent)} forms are outside the set as reported and inside after the audit of S (selection as reported). Their reported S over the critical "
          f"value: median {statistics.median(ratio):.2f}, largest {ratio[-1]:.2f}. Their distance from the reference function at the audited minimizer is "
          f"above 0.2 for {sum(it['distance_audit'] > C.TAU for it in ent)} of them.\n")
    else:
        w("No form enters the set under the audit of S.\n")
    aud = [it for r in good for it in r["items"] if it["p"] > 0]
    drops = [drop(it["S"], it["S_audit"]) for it in aud]
    if drops:
        inside = [drop(it["S"], it["S_audit"]) for it in aud if it["in_set"] or it["in_set_audit"]]
        w(f"Drop of the S minimum over the {len(drops)} audited forms: above 0.1 in {sum(d > 0.1 for d in drops)}, above 1 in {sum(d > 1 for d in drops)}, "
          f"above 10 in {sum(d > 10 for d in drops)} (an infinite reported value counts in each). Over the {len(inside)} forms that are in the set by either "
          f"value: above 0.1 in {sum(d > 0.1 for d in inside)}, above 1 in {sum(d > 1 for d in inside)}. Differential evolution alone reaches the audited "
          f"minimum (within 0.1) for {C.pct(sum(drop(it.get('S_de', np.inf), it['S_audit']) <= 0.1 for it in aud), len(drops))} forms.\n")
    w("## 5. Time\n")
    if rows:
        w(f"Median seconds per run {statistics.median(r['secs'] for r in rows):.0f}, mean {statistics.mean(r['secs'] for r in rows):.0f}, "
          f"largest {max(r['secs'] for r in rows):.0f}; total {sum(r['secs'] for r in rows) / 3600:.2f} worker-hours.\n")
    (C.out_dir(trial) / "audit.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["count", "run", "report"], required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true", help="the trial runs of Phase 17, written to phase19/trial/")
    a = ap.parse_args()
    if a.part == "count":
        rs = C.subset(a.trial)
        print(len(rs), "runs;", {c: sum(r["setting"] == c for r in rs) for c in sorted({r["setting"] for r in rs})},
              {f: sum(C.family(r["law"]) == f for r in rs) for f in ("wave", "step", "level", "bump", "textbook")},
              "candidates of set (c):", sum(len(C.pool_of(r)) for r in rs))
    elif a.part == "run":
        run(a.workers, a.limit, a.trial)
    else:
        report(a.trial)
