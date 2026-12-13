"""Phase 27: the curve over instrument strength — the procedure P of Phase 26 at d = 2, n = 1,000, with weaker instruments.

    python experiments/phase27.py --part count                  # prints the design; writes nothing
    python experiments/phase27.py --part check                  # the draws: no two samples share an array -> phase27/draws_check.md
    python experiments/phase27.py --part run --workers 4        # searches, library, scoring, report; resumable -> phase27/runs.jsonl
    python experiments/phase27.py --part analyse --workers 4    # errors and baselines, no search; resumable -> phase27/analysis.jsonl
    python experiments/phase27.py --part report                 # -> phase27/summary.md
    python experiments/phase27.py --part figures                # -> phase27/figures/*.pdf
    python experiments/phase27.py --part expectations           # -> phase27/expectations.md
    add --trial to any part: the trial units on trial seed indices, written to phase27/trial/ (never read by the analysis)

Why. Phase 26 measures P against nonparametric IV as curves over the number of regressors d and the sample size n, with
instruments of one strength (first-stage R^2 of 0.5 for each regressor). Instrument strength is the first thing an IV
user asks about, and it is where a parametric GMM estimator and nonparametric IV should part ways most: the ill-posed
inverse problem of nonparametric IV worsens as the instruments weaken, while a correctly specified parametric form
needs only that its few parameters be identified. Weak instruments also take power from the J statistic and from the
screen that the report uses, so the selection and the verdict can fail where the estimator would not. This phase
measures all of this as a third curve, over the strength of the instruments, at d = 2 and n = 1,000.

EXPECTATIONS — written before this specification was committed and before any sample of the design was drawn
-------------------------------------------------------------------------------------------------------------
Notation as in Phase 26: "NP" are the nonparametric baselines sieve (the tensor sieve), pen, kiv, rkhs and cf; the "best
NP" in a set of samples is the one with the smallest median there; "P closer than b" is the paired count (ties within
1e-9 count against P); "positive" is P's verdict at d = 2, the report "identified". The four levels are
pi = 0.15, 0.25, 0.4, 0.6; group A has 3 laws x 12 seeds = 36 samples per level. The point pi = 1 (Phase 26) is not
used by any expectation.
  W1  Listed laws, function. In group A, pooled over the four levels (144 samples), P is closer than each of sieve, pen,
      kiv, rkhs, cf, loglin and translog in at least 70% of the samples; and at pi = 0.15 (36 samples) P is closer than
      each of sieve, pen, kiv, rkhs and cf in at least 60%.
  W2  Listed laws, derivatives. In group A, at each of the four levels, the median derivative error of P is below half
      the median of the best NP.
  W3  Listed laws, elasticities. In group A, at each of the four levels, the median elasticity error of P (RMS over the
      interior points) is below the median of each of sieve, pen, kiv, rkhs, cf and translog.
  W4  The shape of the curve, listed laws. In group A: (a) the median function error of P at pi = 0.6 is at most half
      its median at pi = 0.15; (b) the ratio (median of the best NP) / (median of P) is larger at pi = 0.6 than at
      pi = 0.15 — the relative advantage of P shrinks as the instruments weaken, because P's error is close to zero
      when the parameters are well identified and the error of a regularized nonparametric fit is bounded by that of a
      constant.
  W5  The report. (a) In group A, P is positive in fewer samples at pi = 0.15 than at pi = 0.6; (b) pooled over every
      group and level, at least 90% of the samples in which P is positive have function error at most 0.2.
  W6  Off the lists, with weak instruments. At pi = 0.15, in groups B and C pooled (72 samples), P is closer than cf in
      at least 50% — the opposite of what Phase 26 expects at pi = 1 (its E6), because the control-function first step
      degrades as the instruments weaken and a misspecified parametric form does not.
Each is a boolean function of the analysis records, coded in the functions `W1` ... `W6` below and evaluated by
`--part expectations`; no reading is left open. A part with no samples makes its expectation undecidable (met = None).
-------------------------------------------------------------------------------------------------------------

WHAT IS FIXED (this file is committed before any search or estimate on a sample of the design. The expectations above
were written first; then `--part count` and `--part check` were run, and the check's output, phase27/draws_check.md, is
committed with this file: the check draws every sample and compares seeds, arrays and first-stage R^2, with no search
and no estimate. The trial uses seed indices of 1,990,500 and above, is written to phase27/trial/ and is not read by the
analysis):

The procedure, the arms and the baselines: those of Phase 26, run by its own code. This script imports
`experiments/phase26.py` and calls its functions `run_task` and `analyse_task` unchanged; it replaces only the
functions that say which samples exist and how they are drawn (`units`, `key`, `draw`, `work_seed`, `search_seed`,
`cache_file`) and the output folder, and adds the level pi to every record. So P is: the control-function spline first
step; the compositional library (245 forms at d = 2, the 40 best kept); three squared-error PySR searches on the first
step's fitted values (40 iterations, maxsize 15); the templates; every candidate refitted by GMM and the formula
selected by J + BIC + 0.5 nodes ln(11); the report of `symiv.identification.identification_report`. The arms T, LT,
ST and the oracle are computed on the same samples; the arm O (the paper's original procedure) is not run. The
baselines are those of Phase 26 at d = 2: sieve_add, sieve_tensor, pen, kiv, rkhs, cf, loglin, translog.
The design: `symiv.dgp.multi` with d = 2, n = 1,000, the homoskedastic cell and pi in PIS = (0.15, 0.25, 0.4, 0.6),
  every other parameter at its default (rho = 0.8, sigma = 0.5, one instrument per regressor, corr_z = corr_v = 0.3).
  The first-stage R^2 of each regressor on its own instrument is pi^2 / (pi^2 + 1): 0.022, 0.059, 0.138, 0.265
  (0.5 at pi = 1); the concentration n pi^2 is 22.5, 62.5, 160, 360 (1,000 at pi = 1). The variance of log x_j is
  pi^2 + 1, so the regressors have a narrower range at weaker levels; the errors are relative to sd(f0) on each sample.
The laws: the nine laws of d = 2 in `phase26/laws.json` (A: Cobb-Douglas, CES, Leontief in logs; B: the log of a
  linear aggregate and two random laws; C: additive wave, additive step, xstep).
Samples: seed indices 0 .. SEEDS - 1 for every law and level: 4 x 9 x 12 = 432 samples, 1,296 searches. The generator
  of a sample is seeded by SHA-256 of "phase27-pi<pi>|law|hom|2|1000|index|sample" (the fresh sample: "...|fresh"), so
  every sample is an independent draw, also of the samples of Phase 26. Refits, folds and splits use
  `derived_seed("phase27/work", index, law, "hom", 2, 1000, pi)` and the searches
  `derived_seed("phase27/search", index, law, "hom", 2, 1000, pi, name)`, pi written as text ("0.15").
The point pi = 1: the Phase 26 cell d = 2, n = 1,000, homoskedastic (`phase26/analysis.jsonl`): the same procedure,
  baselines and laws on other draws. The report and the figures show it as the fifth point of the curve; the
  expectations do not use it.
Metrics: those of Phase 26 (`symiv.metrics_multi.multi_errors`): function error in the sample and on a fresh sample,
  derivative error in log x, elasticity error at the median point and RMS over the interior points, returns to scale at
  the median; whether the true form is among the candidates and selected; verdicts; worker-seconds. The report adds the
  first-stage F statistics that the report of P records for each regressor.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase26 as P26  # noqa: E402  (first: it imports phase25_common, which sets the thread variables)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.multi import hashed_seed, simulate_multi  # noqa: E402

OUT_DIR = Path(__file__).parent / "phase27"
PIS = (0.15, 0.25, 0.4, 0.6)
PI_REFERENCE = 1.0  # the Phase 26 cell, shown as the fifth point; not used by the expectations
D, N, CELL = 2, 1000, "hom"
SEEDS = 12
TRIAL_INDEX0 = P26.TRIAL_INDEX0
GROUPS, GROUP_LABEL = P26.GROUPS, P26.GROUP_LABEL
fmt, pct, median, val = P26.fmt, P26.pct, P26.median, P26.val


def pi_text(pi: float) -> str:
    return f"{pi:g}"


def tag(pi: float) -> str:
    return f"phase27-pi{pi_text(pi)}"


def r2(pi: float) -> float:
    return pi * pi / (pi * pi + 1.0)


# ------------------------------------------------------------------ the design (what replaces Phase 26's)


def unit(l: dict, pi: float, index: int) -> dict:
    return dict(d=D, law=l["name"], group=l["group"], n=N, cell=CELL, index=index, original=False, pi=pi)


def units(trial: bool = False) -> list[dict]:
    """Seed indices are the outer loop, then the levels, so an interrupted job leaves the levels and laws balanced. The
    trial: the first law of group A at the weakest level and the first law of group C at the strongest, on the trial
    seed index 1,990,500."""
    laws = P26.laws(D)
    if trial:
        first = {g: next(l for l in laws if l["group"] == g) for g in GROUPS}
        return [unit(first["A"], PIS[0], TRIAL_INDEX0), unit(first["C"], PIS[-1], TRIAL_INDEX0)]
    return [unit(l, pi, i) for i in range(SEEDS) for pi in PIS for l in laws]


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["n"], u["cell"], u["index"], u.get("pi"))


def draw(u: dict):
    law, _ = P26.get_law(u["d"], u["law"])
    t = tag(u["pi"])
    return (simulate_multi(law, u["n"], u["index"], u["cell"], tag=t, pi=u["pi"]),
            simulate_multi(law, u["n"], u["index"], u["cell"], purpose="fresh", tag=t, pi=u["pi"]))


def work_seed(u: dict) -> int:
    return derived_seed("phase27/work", u["index"], u["law"], u["cell"], u["d"], u["n"], pi_text(u["pi"]))


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase27/search", u["index"], u["law"], u["cell"], u["d"], u["n"], pi_text(u["pi"]), name)


def cache_file(u: dict, trial: bool) -> Path:
    p = P26.out_dir(trial) / "search_cache"
    p.mkdir(exist_ok=True)
    return p / f"d{u['d']}_{u['law']}_n{u['n']}_{u['cell']}_pi{pi_text(u['pi'])}_{u['index']}.jsonl"


_ANALYSE = P26.analyse_task  # Phase 26's own function, kept before `configure` replaces the module's name


def analyse_task(r: dict, trial: bool) -> dict:
    """Phase 26's analysis of one sample, with the level added to the record."""
    out = _ANALYSE(r, trial)
    out["pi"] = r["pi"]
    return out


def configure() -> None:
    """Points Phase 26's functions at this design. Called at import when this file is the main program, so that the
    worker processes (spawned: they import the main program before they receive a task) are configured too."""
    P26.OUT_DIR = OUT_DIR
    P26.TAG = None  # Phase 26's `draw` is replaced; any other use of its tag would be an error
    P26.units = units
    P26.key = key
    P26.draw = draw
    P26.work_seed = work_seed
    P26.search_seed = search_seed
    P26.cache_file = cache_file
    P26.analyse_task = analyse_task


if __name__ in ("__main__", "__mp_main__"):
    configure()


# ------------------------------------------------------------------ count and check


def count(trial: bool) -> None:
    us = units(trial)
    print(f"{len(us)} samples ({'trial' if trial else 'design'}); levels {PIS}; laws: {[l['name'] for l in P26.laws(D)]}")
    for pi in PIS:
        print(f"  pi = {pi:g} (first-stage R^2 {r2(pi):.3f}, n pi^2 = {N * pi * pi:.1f}):",
              {g: sum(u["pi"] == pi and u["group"] == g for u in us) for g in GROUPS})
    print("searches:", 3 * len(us))
    seeds = [s for u in us for s in (work_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    print(f"derived seeds: {len(seeds)}, distinct: {all_distinct(seeds)}")


def reference_units() -> list[dict]:
    """The Phase 26 samples of the point pi = 1 (d = 2, n = 1,000, homoskedastic), as Phase 26 defines them."""
    return [dict(d=D, law=l["name"], group=l["group"], n=N, cell=CELL, index=i) for i in range(P26.SEEDS) for l in P26.laws(D)]


def check_draws(trial: bool) -> None:
    """Draws every sample and its fresh sample, and the 108 samples of the Phase 26 point pi = 1; verifies that the seeds
    are distinct, that no two samples share an array, that instruments and errors of different samples are not
    correlated, and that the first-stage R^2 of each level is near pi^2 / (pi^2 + 1). Raises if a check fails."""
    us = units(trial)
    lines = [f"# Phase 27: the draws of the {'trial' if trial else 'design'}", "",
             "Written by `experiments/phase27.py --part check`. No search and no estimate: the samples are drawn and compared, "
             "together with the samples of the Phase 26 cell that is the point pi = 1 of the curve.", ""]
    hs = [hashed_seed(tag(u["pi"]), u["law"], u["cell"], u["d"], u["n"], u["index"], p)[0] for u in us for p in ("sample", "fresh")]
    ref = [] if trial else reference_units()
    hs_ref = [hashed_seed("phase26", u["law"], u["cell"], u["d"], u["n"], u["index"], p)[0] for u in ref for p in ("sample", "fresh")]
    ds = [s for u in us for s in (work_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    ok_seeds = all_distinct(hs + hs_ref) and all_distinct(ds)
    lines.append(f"- Hashed seeds: {len(hs)} of this phase and {len(hs_ref)} of the point pi = 1, distinct: {all_distinct(hs + hs_ref)}. "
                 f"Derived seeds (work and searches): {len(ds)}, distinct: {all_distinct(ds)}: **{ok_seeds}**.")
    h = lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    sig = {k: set() for k in ("X", "Z", "v", "u")}
    firsts: dict[str, list] = {"Z": [], "u": []}
    fs_r2: dict[float, list] = {}
    m = 0

    def add(s, pi):
        nonlocal m
        m += 1
        for k, a in (("X", s.X), ("Z", s.Z), ("v", s.hidden["v"]), ("u", s.hidden["u"])):
            sig[k].add(h(a))
        firsts["Z"].append(s.Z[:, 0])
        firsts["u"].append(s.hidden["u"])
        lx = np.log(s.X[:, 0])
        Zc = np.column_stack([np.ones(len(lx)), s.Z[:, 0]])
        res = lx - Zc @ np.linalg.lstsq(Zc, lx, rcond=None)[0]
        fs_r2.setdefault(pi, []).append(1.0 - res.var() / lx.var())

    for u in us:
        for s in draw(u):
            add(s, u["pi"])
    for u in ref:
        law, _ = P26.get_law(D, u["law"])
        for p in ("sample", "fresh"):
            add(simulate_multi(law, N, u["index"], CELL, purpose=p, tag="phase26"), PI_REFERENCE)
    ok_arrays = all(len(v) == m for v in sig.values())
    for k, lab in (("X", "regressors X"), ("Z", "instruments Z"), ("v", "first-stage shocks v"), ("u", "structural errors u")):
        lines.append(f"- {lab}: {len(sig[k])} distinct arrays among {m} samples (samples and fresh samples): **{len(sig[k]) == m}**.")
    k = len(firsts["Z"])
    ok_corr = True
    if k >= 2:
        off = ~np.eye(k, dtype=bool)
        mz, mu = (float(np.abs(np.corrcoef(np.array(firsts[a]))[off]).max()) for a in ("Z", "u"))
        bound = 6.0 / np.sqrt(N)
        ok_corr = mz < bound and mu < bound
        lines.append(f"- {k} samples of n = {N:,}: largest absolute correlation between the first instruments of two samples {mz:.3f}, between "
                     f"their errors {mu:.3f} (bound 6/sqrt(n) = {bound:.3f}): **{ok_corr}**.")
    ok_r2 = True
    for pi in sorted(fs_r2):
        v = fs_r2[pi]
        ok = abs(float(np.mean(v)) - r2(pi)) < 0.02
        ok_r2 &= ok
        lines.append(f"- pi = {pi:g}: first-stage R^2 of log x0 on its instrument, mean over {len(v)} draws {np.mean(v):.4f} "
                     f"(min {min(v):.4f}, max {max(v):.4f}); pi^2/(pi^2+1) = {r2(pi):.4f}: **{ok}**.")
    P26.out_dir(trial).joinpath("draws_check.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if not (ok_seeds and ok_arrays and ok_corr and ok_r2):
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")
    print("check passed")


# ------------------------------------------------------------------ the records


def load_rows(trial: bool) -> list[dict]:
    """This phase's analysed samples, and (not in the trial) the Phase 26 samples of the point pi = 1 with pi set to 1."""
    rows = P26.load(trial)
    if not trial:
        ref = P26.read(Path(__file__).parent / "phase26" / "analysis.jsonl")
        seen = {}
        for r in ref:
            if "exception" not in r and r["d"] == D and r["n"] == N and r["cell"] == CELL:
                seen[(r["law"], r["index"])] = dict(r, pi=PI_REFERENCE)
        rows += list(seen.values())
    return rows


def load_runs(trial: bool) -> list[dict]:
    runs = {key(r): r for r in P26.read(P26.out_dir(trial) / "runs.jsonl") if "error" not in r}
    out = list(runs.values())
    if not trial:
        ref = {}
        for r in P26.read(Path(__file__).parent / "phase26" / "runs.jsonl"):
            if "error" not in r and r["d"] == D and r["n"] == N and r["cell"] == CELL:
                ref[(r["law"], r["index"])] = dict(r, pi=PI_REFERENCE)
        out += list(ref.values())
    return out


def sel(rows, pi=None, group=None):
    return [r for r in rows if (pi is None or r["pi"] == pi) and (group is None or r["group"] == group)]


def levels(rows) -> list[float]:
    return sorted({r["pi"] for r in rows})


def level_label(pi: float) -> str:
    return f"{pi:g}" + (" (Phase 26)" if pi == PI_REFERENCE else "")


# ------------------------------------------------------------------ the report


def report(trial: bool) -> None:
    rows = load_rows(trial)
    runs = load_runs(trial)
    od = P26.out_dir(trial)
    runs_all = P26.read(od / "runs.jsonl")
    an_all = P26.read(od / "analysis.jsonl")
    pis = levels(rows)
    L = []
    w = L.append
    w(f"# Phase 27: accuracy against instrument strength (d = 2, n = 1,000){' — TRIAL seeds, not evidence' if trial else ''}\n")
    w(f"Written by `experiments/phase27.py --part report{' --trial' if trial else ''}` from {len(sel(rows)) - len(sel(rows, pi=PI_REFERENCE))} analysed "
      f"samples of this phase ({len(units(trial))} in the {'trial' if trial else 'design'})"
      + ("" if trial else f" and {len(sel(rows, pi=PI_REFERENCE))} of the Phase 26 cell that is the point pi = 1") + ". "
      "Errors: function RMS(f_hat - f0)/sd(f0); derivatives in log x, pooled, relative; elasticities in absolute units. \"P closer\": samples "
      "in which P's error is below the baseline's by more than 1e-9, out of the samples with both. The estimators are those of Phase 26.\n")
    w("## 0. The levels\n")
    w("| pi | first-stage R^2 (design) | n pi^2 | samples analysed | K | first-stage F, x0: median (min-max) | first-stage F, x1: median (min-max) |")
    w("|---|---|---|---|---|---|---|")
    for pi in pis:
        rr = sel(runs, pi=pi)
        Fs = [r["sets"]["P"].get("first_stage_F") for r in rr if r["sets"].get("P", {}).get("first_stage_F")]
        cell = []
        for j in range(D):
            v = [f[j] for f in Fs if len(f) > j]
            cell.append(f"{fmt(median(v))} ({fmt(min(v))}-{fmt(max(v))})" if v else "–")
        Ks = sorted({r.get("K") for r in rr})
        w(f"| {level_label(pi)} | {r2(pi):.3f} | {N * pi * pi:,.1f} | {len(sel(rows, pi=pi))} | {', '.join(str(k) for k in Ks) or '–'} | {cell[0]} | {cell[1]} |")
    w("")
    sec = 1
    for field, title in P26.METRICS:
        w(f"## {sec}. {title[0].upper() + title[1:]}\n")
        for group in GROUPS:
            w(f"### {GROUP_LABEL[group]}: curve over pi\n")
            L += P26.curve_table([(level_label(pi), sel(rows, pi, group)) for pi in pis], field, group)
            w("")
        sec += 1
    w(f"## {sec}. Share within 0.2 (function error in the sample)\n")
    names = ("P", "T", "LT", "ST", "oracle") + P26.CURVE_BASELINES
    w("| pi | group | samples | " + " | ".join(names) + " |")
    w("|" + "---|" * (3 + len(names)))
    for pi in pis:
        for group in GROUPS:
            rs = sel(rows, pi, group)
            if rs:
                w(f"| {level_label(pi)} | {group} | {len(rs)} | " + " | ".join(
                    (pct(sum(val(r, c) <= 0.2 for r in P26.having(rs, c)), len(P26.having(rs, c))) if P26.having(rs, c) else "–") for c in names) + " |")
    w("")
    sec += 1
    w(f"## {sec}. The arms: median function error and median derivative error\n")
    w("best: the smallest error in the sample among P's candidates (not an estimator: what P could select).\n")
    arms = ("P", "T", "LT", "ST", "oracle", "best")
    w("| pi | group | samples | " + " | ".join(arms) + " | derivative: " + " | ".join(arms[:-1]) + " |")
    w("|" + "---|" * (3 + 2 * len(arms) - 1))
    for pi in pis:
        for group in GROUPS:
            rs = sel(rows, pi, group)
            if rs:
                w(f"| {level_label(pi)} | {group} | {len(rs)} | " + " | ".join(fmt(median(val(r, a) for r in rs)) for a in arms) + " | " +
                  " | ".join(fmt(median(val(r, a, "deriv") for r in rs)) for a in arms[:-1]) + " |")
    w("")
    sec += 1
    w(f"## {sec}. The true form: among the candidates of an arm / selected by it (groups A and B)\n")
    w("| pi | group | samples | " + " | ".join(f"{a}: among / selected" for a in ("P", "T", "LT", "ST")) + " |")
    w("|" + "---|" * 7)
    for pi in pis:
        for group in ("A", "B"):
            rs = sel(rows, pi, group)
            if rs:
                cells = []
                for a in ("P", "T", "LT", "ST"):
                    g = [r for r in rs if a in r["sets"] and r["sets"][a].get("coverage") is not None]
                    cells.append(f"{sum(r['sets'][a]['coverage'] for r in g)} / {sum(bool(r['sets'][a]['exact']) for r in g)} of {len(g)}" if g else "–")
                w(f"| {level_label(pi)} | {group} | {len(rs)} | " + " | ".join(cells) + " |")
    w("")
    sec += 1
    w(f"## {sec}. Verdicts of P\n")
    w("positive: the report identified (d = 2). The control-function check is recorded (amended) but is not part of the verdict at d = 2.\n")
    w("| pi | group | samples | identified (report) | amended | positive | positive and within 0.2 | not positive and within 0.2 |")
    w("|" + "---|" * 8)
    for pi in pis:
        for group in GROUPS:
            rs = [r for r in sel(rows, pi, group) if "P" in r["sets"] and "P" in r["est"]]
            if rs:
                pos = [r for r in rs if r["sets"]["P"]["positive"]]
                neg = [r for r in rs if not r["sets"]["P"]["positive"]]
                w(f"| {level_label(pi)} | {group} | {len(rs)} | {sum(r['sets']['P']['verdict'] == 'identified' for r in rs)} | "
                  f"{sum(bool(r['sets']['P']['amended']) for r in rs)} | {len(pos)} | {pct(sum(val(r, 'P') <= 0.2 for r in pos), len(pos))} | "
                  f"{pct(sum(val(r, 'P') <= 0.2 for r in neg), len(neg))} |")
    w("")
    sec += 1
    w(f"## {sec}. Worker-seconds per sample (medians)\n")
    w("As in Phase 26: an arm is charged its first step, library, searches, the refits of its candidates and its report and check; the first "
      "search of each worker process includes Julia's compilation. Baselines: their fit in the analysis.\n")
    bnames = ("sieve_add", "sieve_tensor", "pen", "kiv", "rkhs", "cf", "loglin", "translog")
    w("| pi | samples | " + " | ".join(("P", "T", "LT", "ST")) + " | library | one search (not first) | " + " | ".join(bnames) + " | run | analysis |")
    w("|" + "---|" * (2 + 4 + 2 + len(bnames) + 2))
    for pi in pis:
        rs = sel(rows, pi)
        if not rs:
            continue
        arm = lambda a: fmt(median(r["sets"][a]["worker_secs"] for r in rs if a in r["sets"]))  # noqa: E731
        one = median(s_ for r in rs for g, s_ in r["search_secs"].items() if not r["first_search"][g])
        w(f"| {level_label(pi)} | {len(rs)} | " + " | ".join(arm(a) for a in ("P", "T", "LT", "ST")) + f" | {fmt(median(r['gen_secs']['library'] for r in rs))} | "
          f"{fmt(one)} | " + " | ".join(fmt(median(r["baseline_secs"].get(b) for r in rs)) for b in bnames) +
          f" | {fmt(median(r['run_secs'] for r in rs))} | {fmt(median(r['analysis_secs'] for r in rs))} |")
    w("")
    sec += 1
    w(f"## {sec}. Failures (this phase)\n")
    w(f"- run records with an error: {sum('error' in r for r in runs_all)} of {len(runs_all)} "
      f"(samples never run successfully: {len({key(u) for u in units(trial)} - {key(r) for r in runs_all if 'error' not in r})})")
    w(f"- analysis records with an exception: {sum('exception' in r for r in an_all)} of {len(an_all)}")
    fails: dict[str, int] = {}
    for r in sel(rows):
        if r["pi"] == PI_REFERENCE:
            continue
        for k in r["failures"]:
            fails[k] = fails.get(k, 0) + 1
    w(f"- estimators that raised: {fails or 'none'}")
    w("")
    path = od / "summary.md"
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(L)} lines -> {path}")


# ------------------------------------------------------------------ the figures


def figures(trial: bool) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, NullLocator

    rows = load_rows(trial)
    pis = levels(rows)
    fd = P26.out_dir(trial) / "figures"
    fd.mkdir(exist_ok=True)
    base = P26.FIG_BASELINES
    # the hues and markers of the Phase 26 figures (the palette passes the colour-vision checks; markers are the second encoding)
    colours = dict(zip(base, ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2")))
    markers = dict(zip(base, ("s", "^", "D", "v", "P", "X", "*")))
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5",
                         "grid.linewidth": 0.5, "legend.frameon": False, "pdf.fonttype": 42})

    def axis_pi(ax):
        ax.set_xscale("log")
        ax.set_xticks(pis)
        ax.set_xticklabels([f"{p:g}" for p in pis], fontsize=6.5)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("instrument strength $\\pi$")

    def legend(fig, axes, **kw):
        seen = {}
        for ax in np.ravel(axes):
            for hnd, lab in zip(*ax.get_legend_handles_labels()):
                seen.setdefault(lab, hnd)
        fig.legend(list(seen.values()), list(seen), loc="lower center", ncol=3, fontsize=6.5, **kw)

    for field, title in (("error", "function error"), ("deriv", "derivative error"), ("elast_rms", "elasticity error (RMS)")):
        fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.6), sharey=True)
        for ax, group in zip(axes, GROUPS):
            series = [("P", dict(color="black", lw=2.0, marker="o", ms=4, zorder=5))]
            if group != "C":
                series.append(("oracle", dict(color="#7a7a7a", lw=1.2, ls="--", marker="", zorder=4)))
            series += [(b, dict(color=colours[b], lw=1.2, marker=markers[b], ms=4)) for b in base]
            for name, style in series:
                ys = [median(val(r, name, field) for r in sel(rows, pi, group)) for pi in pis]
                ys = [y if (y == y and y < 1e6) else np.nan for y in ys]
                if not all(np.isnan(ys)):
                    ax.plot(pis, ys, label=P26.LABEL.get(name, name), **style)
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if f"{v:.1g}"[0] in "25" else ""))
            axis_pi(ax)
            ax.set_title(GROUP_LABEL[group], fontsize=8)
        axes[0].set_ylabel(f"median {title}")
        legend(fig, axes, bbox_to_anchor=(0.5, -0.12))
        fig.tight_layout()
        fig.savefig(fd / f"curve_pi_{field}.pdf", bbox_inches="tight")
        plt.close(fig)
    # the verdict: share positive, and share of the positive samples within 0.2, by group
    gcol = dict(zip(GROUPS, ("#257de0", "#f47230", "#00b894")))
    gmark = dict(zip(GROUPS, ("o", "^", "D")))
    fig, axes = plt.subplots(1, 2, figsize=(5.6, 2.4))
    for group in GROUPS:
        share, prec = [], []
        for pi in pis:
            rs = [r for r in sel(rows, pi, group) if "P" in r["sets"] and "P" in r["est"]]
            pos = [r for r in rs if r["sets"]["P"]["positive"]]
            share.append(len(pos) / len(rs) if rs else np.nan)
            prec.append(sum(val(r, "P") <= 0.2 for r in pos) / len(pos) if pos else np.nan)
        axes[0].plot(pis, share, color=gcol[group], marker=gmark[group], lw=1.4, ms=4, label=GROUP_LABEL[group])
        axes[1].plot(pis, prec, color=gcol[group], marker=gmark[group], lw=1.4, ms=4, label=GROUP_LABEL[group])
    axes[0].set_ylabel("share of samples positive")
    axes[1].set_ylabel("positive samples within 0.2")
    for ax in axes:
        axis_pi(ax)
        ax.set_ylim(-0.03, 1.03)
    legend(fig, axes, bbox_to_anchor=(0.5, -0.14))
    fig.tight_layout()
    fig.savefig(fd / "curve_pi_verdict.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"figures -> {fd}")


# ------------------------------------------------------------------ the expectations (written before the commit)


def _ratio(m, p):
    return m / p if (p == p and m == m and p > 0) else float("nan")


def W1(rows):
    rs = sel(rows, group="A")
    parts = []
    for b in ("sieve", "pen", "kiv", "rkhs", "cf", "loglin", "translog"):
        k, n = P26._share(rs, "P", b)
        parts.append((f"group A, pooled over the four levels: P closer than {b} in >= 70%: {pct(k, n)}", P26._atleast(k, n, 0.70)))
    weak = sel(rows, pi=PIS[0], group="A")
    for b in ("sieve", "pen", "kiv", "rkhs", "cf"):
        k, n = P26._share(weak, "P", b)
        parts.append((f"group A, pi = {PIS[0]:g}: P closer than {b} in >= 60%: {pct(k, n)}", P26._atleast(k, n, 0.60)))
    return P26._result(parts, [])


def W2(rows):
    parts = []
    for pi in PIS:
        rs = sel(rows, pi=pi, group="A")
        p = P26._med(rs, "P", "deriv")
        b, m = P26._best_np(rs, "deriv")
        parts.append((f"pi = {pi:g}: median derivative error of P {fmt(p)} below half the best NP ({b}, {fmt(m)})",
                      None if (p != p or m != m) else p < m / 2))
    return P26._result(parts, [])


def W3(rows):
    parts = []
    for pi in PIS:
        rs = sel(rows, pi=pi, group="A")
        p = P26._med(rs, "P", "elast_rms")
        meds = {b: P26._med(rs, b, "elast_rms") for b in ("sieve", "pen", "kiv", "rkhs", "cf", "translog")}
        ok = None if (p != p or any(m != m for m in meds.values())) else all(p < m for m in meds.values())
        parts.append((f"pi = {pi:g}: median elasticity error of P {fmt(p)} below " + ", ".join(f"{b} {fmt(m)}" for b, m in meds.items()), ok))
    return P26._result(parts, [])


def W4(rows):
    weak, strong = sel(rows, pi=PIS[0], group="A"), sel(rows, pi=PIS[-1], group="A")
    pw, ps = P26._med(weak, "P"), P26._med(strong, "P")
    bw, mw = P26._best_np(weak)
    bs, ms = P26._best_np(strong)
    rw, rs_ = _ratio(mw, pw), _ratio(ms, ps)
    return P26._result([
        (f"(a) median of P at pi = {PIS[-1]:g} ({fmt(ps)}) at most half that at pi = {PIS[0]:g} ({fmt(pw)})", None if (pw != pw or ps != ps) else ps <= pw / 2),
        (f"(b) ratio best NP / P larger at pi = {PIS[-1]:g} ({bs} {fmt(ms)} / {fmt(ps)} = {fmt(rs_)}) than at pi = {PIS[0]:g} ({bw} {fmt(mw)} / {fmt(pw)} = {fmt(rw)})",
         None if (rw != rw or rs_ != rs_) else rs_ > rw)], [])


def W5(rows):
    a = {pi: [r for r in sel(rows, pi=pi, group="A") if "P" in r["sets"]] for pi in (PIS[0], PIS[-1])}
    npos = {pi: sum(bool(r["sets"]["P"].get("positive")) for r in rs) for pi, rs in a.items()}
    pos = [r for r in sel(rows) if r["pi"] != PI_REFERENCE and r["sets"].get("P", {}).get("positive") and val(r, "P") is not None]
    good = sum(val(r, "P") <= 0.2 for r in pos)
    by = [f"pi = {pi:g}, group {g}: {sum(bool(r['sets'].get('P', {}).get('positive')) for r in sel(rows, pi, g))} positive of {len(sel(rows, pi, g))}"
          for pi in PIS for g in GROUPS]
    w_, s_ = PIS[0], PIS[-1]
    return P26._result([
        (f"(a) group A: P positive in fewer samples at pi = {w_:g} ({npos[w_]}/{len(a[w_])}) than at pi = {s_:g} ({npos[s_]}/{len(a[s_])})",
         None if not (a[w_] and a[s_]) else npos[w_] < npos[s_]),
        (f"(b) positive samples within 0.2 in >= 90%: {pct(good, len(pos))}", None if not pos else good >= 0.9 * len(pos))], by)


def W6(rows):
    rs = [r for r in sel(rows, pi=PIS[0]) if r["group"] in ("B", "C")]
    k, n = P26._share(rs, "P", "cf")
    return P26._result([(f"pi = {PIS[0]:g}, groups B and C: P closer than cf in >= 50%: {pct(k, n)}", P26._atleast(k, n, 0.50))], [])


EXPECTATIONS = (W1, W2, W3, W4, W5, W6)


def write_expectations(trial: bool) -> None:
    rows = [r for r in load_rows(trial) if r["pi"] != PI_REFERENCE]
    res = {f.__name__: f(rows) for f in EXPECTATIONS}
    L = [f"# Phase 27: the expectations{' — TRIAL, not evidence' if trial else ''}", "",
         f"Scored by `experiments/phase27.py --part expectations` on {len(rows)} samples of this phase (the point pi = 1 of Phase 26 is not used).", ""]
    for name, r in res.items():
        L.append(f"## {name}: {'MET' if r['met'] else ('NOT MET' if r['met'] is False else 'no verdict')}")
        L += [f"- {s}: {'yes' if ok else 'no'}" for s, ok in r["parts"]] + [f"- {x}" for x in r["lines"]] + [""]
    (P26.out_dir(trial) / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "check", "run", "analyse", "report", "figures", "expectations"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="the trial units on trial seed indices, written to phase27/trial/")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "count":
        count(a.trial)
    elif a.part == "check":
        check_draws(a.trial)
    elif a.part == "run":
        P26.run_all(a.workers, a.limit, a.trial)
    elif a.part == "analyse":
        P26.analyse_all(a.workers, a.limit, a.trial)
    elif a.part == "report":
        report(a.trial)
    elif a.part == "figures":
        figures(a.trial)
    else:
        write_expectations(a.trial)
