"""Phase 20, part 5: the rank safeguard for discrete instruments applied to what had been run.

    python experiments/phase20_rank.py --part run --workers 2     # resumable -> phase20/rank.jsonl
    python experiments/phase20_rank.py --part report               # -> phase20/rank.md

NOT PRE-SPECIFIED: the runs it is applied to had been read. Fixed here: the rule and its tolerance, those of
`symiv.rank_guard` (numerical ranks at relative tolerance 1e-8; a candidate is "not testable" when the rank of its
moment Jacobian at its fit is at least the rank of the instruments; it then cannot be reported as non-rejected and
a selected formula that is not testable gets the verdict "not testable").

Units.
  ak:<set>   The schooling application as `phase12_ak.py` ran it (phase12/ak_method.json: plain front and
             templates), both instrument sets. The flag of each scored candidate at its saved GMM fit on all
             329,509 observations. The identification report is run again (on the 50,000-observation subsample of
             that script, flags at the S minimizers) only if some candidate is not testable; otherwise the guard
             changes nothing in the saved report and the unit says so.
  demo:<law> The demonstration of `phase5_discrete.py` (which saved no records; it is simulated again with its
             seed): the wrong four-constant formula under the four-point instrument of design D4 and under the
             continuous instrument of D1, fitted as there; its flag, and its criterion at the fit.
  d4:<...>   The 60 saved runs of design D4 (a four-point instrument, K = 4) of the first breadth grid, whose
             reports are in phase5/identification.jsonl: the data are simulated again from the seed, the
             identification report is computed again with the candidates of phase4/analysis.jsonl (pooled set,
             selection by BIC + structure, as `phase5_identification.work`), every candidate is flagged at its S
             minimizer, and the guard is applied. The recomputed verdict is compared with the saved one.

The report counts the candidates that are not testable, those among them that the unguarded report listed as
non-rejected, the verdicts that change, and, for the simulated runs, whether the changes are in runs whose
selected formula was the true form.
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from contextlib import contextmanager

import numpy as np

import phase20_common as C

PATH = C.OUT / "rank.jsonl"
MD = C.OUT / "rank.md"
AK_SETS = {"within": "30 within-cohort QOB contrasts (AK Table V)", "overall": "3 overall QOB contrasts"}
P4 = C.HERE / "phase4" / "analysis.jsonl"


@contextmanager
def minimizers(holder: list):
    """Record (form, S, theta) of every S statistic that `identification_report` computes (the wrapper returns what
    the original returns)."""
    import symiv.identification as I

    orig = I.s_statistic

    def rec(form, X, y, crit, theta0, *a, **k):
        out = orig(form, X, y, crit, theta0, *a, **k)
        holder.append((form, float(out[0]), np.array(out[1], float)))
        return out

    I.s_statistic = rec
    try:
        yield
    finally:
        I.s_statistic = orig


def guarded(selected: str, exprs: list[str], X, y, crit, seed: int = 0) -> dict:
    from dataclasses import asdict

    from symiv.identification import identification_report
    from symiv.rank_guard import flag, guard_report, instrument_rank

    calls: list = []
    with minimizers(calls):
        rep = identification_report(selected, exprs, X, y, crit, seed=seed)
    assert len(calls) == 1 + len(rep.candidates)
    rank = instrument_rank(crit.A)
    fsel = flag(calls[0][0], X, crit.A, calls[0][2], rank=rank)
    flags = {ch.expr: flag(form, X, crit.A, th, rank=rank) for (form, _, th), ch in zip(calls[1:], rep.candidates)}
    out = guard_report(rep, fsel, flags)
    out.update(rank=rank, K=crit.K, S_selected=rep.S_selected, critical=rep.critical, n_candidates=len(rep.candidates),
               n_in_set_before=sum(ch.in_set for ch in rep.candidates), selected=rep.selected, selected_flag=asdict(fsel),
               flags=[asdict(flags[ch.expr]) | dict(S=ch.S, in_set=ch.in_set, distance=ch.distance) for ch in rep.candidates])
    return out


def d4_records() -> list[dict]:
    out = []
    with P4.open(encoding="utf-8") as fh:
        for line in fh:
            if '"D4"' not in line:
                continue
            r = json.loads(line)
            if r.get("design") == "D4" and r.get("grid") == "breadth" and "error" not in r:
                out.append(r)
    return out


def d4_unit(r: dict) -> str:
    return f"d4:{r['law']}:{r['n']}:{r['seed']}:{json.dumps(r['params'], sort_keys=True)}"


def units() -> list[dict]:
    from phase5_discrete import LAWS

    return ([dict(unit=f"ak:{k}") for k in AK_SETS] + [dict(unit=f"demo:{law}") for law in LAWS] + [dict(unit=d4_unit(r)) for r in d4_records()])


def task(u: dict) -> dict:
    from dataclasses import asdict

    from symiv.rank_guard import flag, instrument_rank

    kind, _, rest = u["unit"].partition(":")
    if kind == "ak":
        import phase6_ak as AK
        from symiv.criteria import MomentCriterion
        from symiv.criteria.instruments import orthonormalize

        name = AK_SETS[rest]
        saved = json.loads((C.HERE / "phase12" / "ak_method.json").read_text())["sets"][name]
        y, X, qob, yob = AK.load()
        B = AK.instrument_matrix(qob, yob, rest == "within")
        crit = MomentCriterion(orthonormalize(B), "gmm")
        rank = instrument_rank(crit.A)
        flags = [asdict(flag(c["expr"], X, crit.A, rank=rank)) for c in saved["scored"]]
        out = dict(kind="ak", set=name, K=crit.K, rank=rank, raw_columns=int(B.shape[1]), raw_rank=instrument_rank(B), verdict_saved=saved["verdict"],
                   n_in_set_saved=saved["n_in_set"], n_candidates=len(flags), flags=flags, max_p=max(f["p"] for f in flags),
                   n_not_testable=sum(not f["testable"] for f in flags))
        if out["n_not_testable"]:
            idx = np.random.default_rng(1).choice(len(y), size=AK.DIAG_POINTS, replace=False)  # as phase12_ak
            crit_sub = MomentCriterion(orthonormalize(B[idx]), "gmm")
            cands = [c["expr"] for c in saved["scored"]]
            out["guarded"] = guarded(cands[0], cands, X[idx], y[idx], crit_sub)
        return out
    if kind == "demo":
        from phase5_discrete import BOUND, FORMULA, N
        from symiv.criteria import gmm_criterion
        from symiv.dgp import simulate
        from symiv.expressions import parametrize
        from symiv.gmm import fit_gmm

        out = dict(kind="demo", law=rest, formula=FORMULA, designs={})
        for design in ("D4", "D1"):
            s = simulate(design, rest, n=N, seed=0)
            crit = gmm_criterion(s.Z)
            form = parametrize(FORMULA, 1)
            fit = fit_gmm(form, s.X, s.f0, crit, bound=BOUND, n_starts=6, seed=0)
            r = s.f0 - form(s.X, fit.theta)
            out["designs"][design] = asdict(flag(form, s.X, crit.A, fit.theta)) | dict(
                K=crit.K, Q=crit.value(r), distance=float(np.sqrt(np.mean(r ** 2)) / s.f0.std()))
        return out
    from phase4 import default_criterion
    from symiv.dgp import simulate

    rec = next(r for r in d4_records() if d4_unit(r) == u["unit"])
    s = simulate(rec["design"], rec["law"], n=rec["n"], seed=rec["seed"], **rec["params"])
    crit = default_criterion(s)
    cands = [c for c in rec["candidates"] if "pooled" in c["sets"]]
    sel = rec["select"]["pooled"]["bic_s05"]
    out = guarded(sel["expr"], [c["expr"] for c in cands], s.X, s.y, crit, seed=rec["seed"])
    recovered = {c["expr"]: bool(c["recovered"]) for c in cands}
    out.update(kind="d4", law=rec["law"], n=rec["n"], seed=rec["seed"], params=rec["params"], selected_recovered=bool(sel["recovered"]),
               rel_error=sel.get("rel_error"), max_p=max(c["p"] for c in cands),
               removed_recovered=[bool(recovered.get(e, False)) for e in out["removed_from_set"]])
    return out


def report() -> None:
    rows = C.records(PATH)
    L: list[str] = []
    w = L.append
    w("# Phase 20: the rank safeguard for discrete instruments (not pre-specified)\n")
    w("Written by `experiments/phase20_rank.py` with `symiv.rank_guard`. A candidate is not testable when the rank of its moment Jacobian at its fit "
      "(\"effective parameters\") is at least the rank of the instruments; it is then not reported as non-rejected, and a selected formula that is not "
      "testable gets the verdict \"not testable\". Having fewer effective parameters than moments is necessary for the test to have power and does not "
      "show that the form is identified.\n")
    ak = [r for r in rows.values() if r.get("kind") == "ak"]
    w("## Schooling (Angrist–Krueger), candidates of the method\n")
    if ak:
        w("| Instrument set | Columns of the raw instrument matrix | Rank of the instruments | Candidates | Largest number of constants | Largest effective parameters | "
          "Not testable | Verdict saved | Verdict with the guard |")
        w("|---|---|---|---|---|---|---|---|---|")
        for r in ak:
            g = r.get("guarded")
            w(f"| {r['set']} | {r['raw_columns']} | {r['rank']} | {r['n_candidates']} | {r['max_p']} | {max(f['effective'] for f in r['flags'])} | "
              f"{r['n_not_testable']} | {C.VERDICT[r['verdict_saved']]} | "
              + (C.VERDICT[g["verdict"]] if g else f"{C.VERDICT[r['verdict_saved']]} (no candidate is removed, so the saved report is unchanged)") + " |")
        w("")
        for r in ak:
            least = min(f["rank"] - f["effective"] for f in r["flags"])
            w(f"- {r['set']}: the candidate with the fewest restrictions left has {least}; candidates by effective parameters: "
              + ", ".join(f"{k} with {sum(f['effective'] == k for f in r['flags'])}" for k in sorted({f['effective'] for f in r['flags']}))
              + f"; candidates whose effective parameters are fewer than their constants: {sum(f['effective'] < f['p'] for f in r['flags'])}.")
        w("")
    else:
        w("Not run.\n")
    demo = [r for r in rows.values() if r.get("kind") == "demo"]
    w("## The demonstration of `phase5_discrete.py`: a wrong four-constant formula\n")
    if demo:
        w(f"Formula `{demo[0]['formula']}`, fitted to the noise-free moments of each law (20,000 draws, as in that script).\n")
        w("| Law | D4: rank of the instruments | effective parameters | testable | criterion at the fit | distance from the law | D1: rank | effective parameters | testable | "
          "criterion at the fit | distance |")
        w("|---|---|---|---|---|---|---|---|---|---|---|")
        for r in demo:
            a, b = r["designs"]["D4"], r["designs"]["D1"]
            w(f"| {r['law']} | {a['rank']} | {a['effective']} | {'yes' if a['testable'] else 'no'} | {a['Q']:.1e} | {a['distance']:.2f} | "
              f"{b['rank']} | {b['effective']} | {'yes' if b['testable'] else 'no'} | {b['Q']:.1e} | {b['distance']:.2f} |")
        w("")
    else:
        w("Not run.\n")
    d4 = [r for r in rows.values() if r.get("kind") == "d4"]
    w("## The 60 saved runs of design D4 (four-point instrument, K = 4)\n")
    if d4:
        saved = {}
        for line in (C.HERE / "phase5" / "identification.jsonl").open(encoding="utf-8"):
            s = json.loads(line)
            if s.get("design") == "D4" and "error" not in s:
                saved[f"d4:{s['law']}:{s['n']}:{s['seed']}:{json.dumps(s['params'], sort_keys=True)}"] = s
        n = len(d4)
        same = sum(r["verdict_before"] == saved[r["unit"]]["verdict"] for r in d4 if r["unit"] in saved)
        n_flag = sum(len(r["not_testable"]) for r in d4)
        n_cand = sum(r["n_candidates"] for r in d4)
        n_rem = sum(len(r["removed_from_set"]) for r in d4)
        n_in = sum(r["n_in_set_before"] for r in d4)
        w(f"- Runs recomputed: {n} of 60. The recomputed unguarded verdict equals the saved one in {same} of {sum(r['unit'] in saved for r in d4)}.")
        w(f"- Candidates other than the selection: {n_cand}; not testable: {n_flag} ({sum(bool(r['not_testable']) for r in d4)} of {n} runs have at least one). "
          f"Of the {n_in} that the unguarded report lists as non-rejected, {n_rem} are not testable and are removed "
          f"({sum(bool(r['removed_from_set']) for r in d4)} runs); {sum(sum(r['removed_recovered']) for r in d4)} of the removed candidates have the true form.")
        w(f"- Selected formula not testable: {sum(not r['selected_testable'] for r in d4)} of {n} runs.")
        w("")
        w("| Verdict without the guard | Runs | With the guard: concordant | discordant | rejected | not testable | Selected formula is the true form (of the runs of the row) |")
        w("|---|---|---|---|---|---|---|")
        for v in ("identified", "weakly identified", "rejected"):
            rs = [r for r in d4 if r["verdict_before"] == v]
            w(f"| {C.VERDICT[v]} | {len(rs)} | " + " | ".join(str(sum(r["verdict"] == x for r in rs)) for x in ("identified", "weakly identified", "rejected", "not testable"))
              + f" | {sum(r['selected_recovered'] for r in rs)} |")
        w("")
        ch = [r for r in d4 if r["changed"]]
        w(f"Verdicts that change: {len(ch)} of {n}.")
        for r in ch:
            w(f"- {r['law']}, n = {r['n']}, seed {r['seed']}: {C.VERDICT[r['verdict_before']]} → {C.VERDICT[r['verdict']]}; selected {C.short(r['selected'])} "
              f"(true form: {'yes' if r['selected_recovered'] else 'no'}); removed from the non-rejected set: {len(r['removed_from_set'])}.")
        pos_b = [r for r in d4 if r["verdict_before"] == "identified"]
        pos_a = [r for r in d4 if r["verdict"] == "identified"]
        w(f"\nConcordant verdicts whose selected formula is the true form: {sum(r['selected_recovered'] for r in pos_b)} of {len(pos_b)} without the guard, "
          f"{sum(r['selected_recovered'] for r in pos_a)} of {len(pos_a)} with it.")
        hist = {}
        for r in d4:
            for f in r["flags"]:
                hist[(f["p"], f["effective"])] = hist.get((f["p"], f["effective"]), 0) + 1
        w("\nCandidates by constants and effective parameters (p, effective: count): " + ", ".join(f"({p}, {e}): {c}" for (p, e), c in sorted(hist.items())) + ".")
        secs = [r["seconds"] for r in d4]
        w(f"\nSeconds per run: median {np.median(secs):.0f}, total {sum(secs) / 60:.1f} minutes.")
    else:
        w("Not run.")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["run", "report"])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", nargs="+", default=None, help="prefixes of unit names, e.g. ak demo d4:log")
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    if args.part == "run":
        us = [u for u in units() if not args.only or any(u["unit"].startswith(p) for p in args.only)]
        C.run_units(us, task, PATH, args.workers, args.limit)
    else:
        report()


if __name__ == "__main__":
    main()
