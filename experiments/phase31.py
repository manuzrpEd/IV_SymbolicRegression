"""Phase 31: the distance rule of Phase 30 (the selection S2, the verdict V2 and the reported estimate R2 of
`symiv.selection2`) on new samples of the heteroskedastic cell, where the control-function condition of P's first
step fails. Phase 30 tested the rule on new homoskedastic samples and with weaker instruments and had no
heteroskedastic cell. This phase draws samples that no earlier phase drew and scores expectations whose thresholds
are written here, before any of them is drawn.

    python experiments/phase31.py --part count                  # prints the design and compares its seeds with those of Phases 26, 27 and 30; draws nothing
    python experiments/phase31.py --part exploratory            # the tables of this phase on the USED heteroskedastic samples of Phase 26 -> phase31/exploratory.md
    python experiments/phase31.py --part check                  # the draws: no sample shares an array with another or with Phases 26, 27, 30 -> phase31/draws_check.md
    python experiments/phase31.py --part run --workers 3        # per sample: run, analysis, candidates; resumable -> phase31/{runs,analysis,candidates}.jsonl
    python experiments/phase31.py --part analysis               # -> phase31/summary.md and phase31/expectations.md
    add --trial to count, check, run, analysis: the trial units on a trial seed index, written to phase31/trial/ (never read by the analysis)

THE RULE (code: `symiv.selection2`, constants LAMBDA = 50, TAU = 0.1, LEVEL = 0.05; unchanged since Phase 30)
-------------------------------------------------------------------------------------------------------------
In a sample of n observations with d regressors and K moments, a candidate c of P has its GMM statistic J, p
constants, `nodes` nodes and dist_cf: the root mean square over the sample of (the fitted formula minus the fit of the
control-function spline that is P's first step), divided by the standard deviation of that fit.
  original rule   minimise J + p ln n + 0.5 nodes ln(9 + d)                       (Phases 26 and 27)
  S2              minimise J + p ln n + 0.5 nodes ln(9 + d) + 50 ln(n) dist_cf^2
  V2              the verdict on the S2 selection: positive iff J <= the 0.95 quantile of chi2(K - p) (passed when
                  K - p <= 0) and dist_cf <= 0.1
  R2              the reported estimate: the S2 formula if V2 is positive, otherwise the control-function spline
Ties as in the original rule: fewer constants, then fewer nodes.

WHY THIS CELL
-------------------------------------------------------------------------------------------------------------
In the heteroskedastic cell of Phase 26 (`symiv.dgp.multi`, het = 0.5) the error is u exp(0.5 zbar - 0.25), with zbar
the standardised sum of the instruments: E[u | Z] = 0 holds, so the moments of P are valid, but E[u | X, Z] is not a
function of the first-stage shocks alone, so the control-function spline is not consistent for the law. S2 pulls the
selection towards that spline and V2 requires the formula to be within 0.1 of it. In Phase 26 the formula P selects
was closer to the law than the spline in this cell on listed laws (its expectation E7: 90 of 108 samples). The
question of this phase is what the distance rule does there: whether its positive verdicts stay within 0.2 of the
law, how often it is positive, and how much its selection loses against the original one.

BACKGROUND (exploration on used samples; not evidence)
-------------------------------------------------------------------------------------------------------------
The 324 samples of the heteroskedastic cell of Phase 26 (n = 1,000, d = 1, 2, 3, 12 seed indices), through the
candidate records of Phase 29 (`phase29/candidates.jsonl`). The rule was not chosen on these samples (Phase 30 chose
it on the homoskedastic cells and on Phase 27), but they were read before this file was written, and the thresholds
below were set with them in view. They are reproduced by `--part exploratory` (phase31/exploratory.md), with the
code that scores this phase.
  V2 is positive in 22 of 108 samples on listed laws (group A) and in 0 of the 216 samples of groups B and C; all
  22 positives are within 0.2 of the law (function error at most 0.2). In groups A and B S2 is closer to the law
  than the original selection in 34 samples and farther in 63 (the same formula, or the same error, in the others).
  On listed laws the original selection is closer than the control-function spline in 90 of 108 samples.

EXPECTATIONS — written before this file was committed and before any sample of the design was drawn
-------------------------------------------------------------------------------------------------------------
The samples: the 216 of the design (below). "Within 0.2": function error in the sample, RMS(f_hat - f0)/sd(f0), at
most 0.2. "Closer" and "farther": by more than 1e-9. "The spline": the control-function spline. "The original
selection": the formula of the original rule, which is the formula P reports.
  H1  No false assurance. Of all samples in which V2 is positive, at least 90% are within 0.2. If V2 is positive in
      fewer than 5 samples, H1 is reported as not scored and has no verdict.
  H2  Outside the class. In group C (72 samples) V2 is positive in at most 5% of the samples.
  H3  An expected failure of the rule, stated as such. In groups A and B (144 samples) the S2 formula is farther from
      the law than the original selection in more samples than it is closer. "MET" for H3 means that the failure
      occurred as expected.
  H4  Power on listed laws. In group A (72 samples) V2 is positive in at least 10% of the samples.
  H5  The original selection against the spline. In group A the original selection is closer to the law than the
      spline in at least 70% of the samples (the result E7 of Phase 26, 90 of 108, repeated on new samples).
Each is a function of the candidate records, coded in `H1` ... `H5` below and written by `--part analysis`; no reading
is left open. They are scored on the samples of the design that have a record; the number without one is reported. A
part with no samples has no verdict, and so has its expectation.
-------------------------------------------------------------------------------------------------------------

WHAT IS FIXED (this file and the job files are committed before the first sample of the design is drawn;
`--part count` and `--part exploratory` draw no sample of the design; the trial uses the seed index 1,990,531, is
written to phase31/trial/ and is not read by the analysis):

The procedure, the arms and the baselines: those of Phase 26, run by its own code, as in Phase 30. This script
  imports `experiments/phase30.py`, and through it `phase26.py`, `phase27.py` and `phase29_candidates.py`; none of
  them, and not `src/symiv/selection2.py`, is edited. It replaces at run time the functions of the Phase 26 module
  that say which samples exist and how they are drawn (`units`, `key`, `draw`, `work_seed`, `search_seed`,
  `cache_file`) and its output folder, as Phase 30 does, and in the Phase 30 module the list of samples (`units`)
  and the label of the records (`sample_task`, which calls Phase 30's and writes phase = 31). The loop over the
  samples (`run_all`), the three stages of a sample (`run_task` and `analyse_task` of Phase 26, `records_task` of
  Phase 29), the function that turns a candidate record into S2, V2, R2 and their errors (`evaluate`) and the two
  tables of Phase 30 are those of `phase30.py`, called unchanged. So in every sample P is: the control-function
  spline first step; the compositional library (the 40 best forms); three squared-error PySR searches on the first
  step's fitted values (40 iterations, maxsize 15); the templates; every candidate refitted by GMM; the formula
  selected by the original rule; the identification report and, at d = 1, the check. The arms T, LT, ST and the
  oracle are computed on the same sample, and the baselines of Phase 26 in its analysis.
What differs from Phase 30:
  - the samples (below) and the cell: heteroskedastic only, n = 1,000 only, no weak-instrument cell;
  - the expectations.
  As in Phase 30 the arm O is not run and there are 8 seed indices per law.
The laws: the 27 laws of `phase26/laws.json`, nine for each d (group A: three listed laws; group B: three laws of
  the class on no list; group C: three laws outside the class).
The cell: `symiv.dgp.multi` with the cell "het" (het = 0.5, every other parameter at its default: pi = 1), n = 1,000,
  d in {1, 2, 3}: 3 x 9 laws x 8 indices = 216 samples and 648 searches.
Samples: seed indices 20 .. 27 (Phases 26 and 27 used 0 .. 11, Phase 30 used 12 .. 19) and a new tag. The generator
  of a sample is seeded by SHA-256 of "phase31|law|het|d|1000|index|sample" (the fresh sample: "...|fresh"). No
  earlier phase used this tag, so every sample is a draw that no earlier phase made. Refits, folds and splits use
  `derived_seed("phase31/work", index, law, "het", d, n)` and the searches
  `derived_seed("phase31/search", index, law, "het", d, n, name)`. `--part count` verifies, without drawing, that the
  hashed seeds and the derived seeds of the design and the trial are distinct from one another and from those of
  every design and trial unit of Phases 26, 27 and 30; `--part check` draws every sample and verifies in addition
  that no two samples share their regressors, instruments, first-stage shocks or errors, and none with a design
  sample of Phase 26, 27 or 30, and that the errors are heteroskedastic as the cell says (the slope of ln|u| on
  zbar is near 0.5).
Metrics: those of Phase 26 (`symiv.metrics_multi.multi_errors`), as in Phase 30.
Report (`--part analysis`, summary.md): besides the expectations, and not as expectations, by group and d: the count
  of V2 positives and of those within 0.2; the counts of samples in which the true form is selected under each rule;
  the median errors of S2, the original selection, the spline, the sieve, R2 and the oracle; S2 against the original
  selection and R2 against the spline, as paired counts; in the samples in which V2 is positive, the function,
  derivative and elasticity errors of the formula beside those of the spline; and the verdict of P on the same
  samples (positive, positive and within 0.2, together with V2), with the original selection and S2 against the
  spline as paired counts.

Not fixed in advance, and to be marked as such if added: anything else.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase30 as P30  # noqa: E402  (first: it imports phase26, which imports phase25_common, which sets the thread variables)

import argparse  # noqa: E402
import hashlib  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.multi import CELLS as DGP_CELLS, MULTI_DEFAULTS, hashed_seed, simulate_multi  # noqa: E402
from symiv.selection2 import LAMBDA, LEVEL, TAU  # noqa: E402

P26, P27, P29 = P30.P26, P30.P27, P30.P29

OUT_DIR = Path(__file__).parent / "phase31"
TAG = "phase31"
DS = (1, 2, 3)
N, CELL = 1000, "het"
INDICES = tuple(range(20, 28))  # Phases 26 and 27 used 0 .. 11, Phase 30 used 12 .. 19
TRIAL_INDEX = P26.TRIAL_INDEX0 + 31  # 1,990,531; the trials of Phases 26 and 27 used 1,990,500, that of Phase 30 1,990,530
WITHIN = P30.WITHIN
GROUPS = P26.GROUPS
MIN_POSITIVES = 5  # H1 is scored with at least this many positive verdicts

# Phase 30's own definitions, kept before `configure` replaces the names in the Phase 30 module.
_P30 = dict(units=P30.units, sample_task=P30.sample_task, tag=P30.tag, work_seed=P30.work_seed, search_seed=P30.search_seed)
key = P30.key  # (d, law, n, cell, index, pi), with pi = None here
evaluate30, sub, med, closer, fmt, pct = P30.evaluate, P30.sub, P30.med, P30.closer, P30.fmt, P30.pct


# ------------------------------------------------------------------ the design (what replaces Phase 26's and Phase 30's)


def unit(d: int, l: dict, index: int) -> dict:
    return dict(d=d, law=l["name"], group=l["group"], n=N, cell=CELL, index=index, original=False)


def units(trial: bool = False) -> list[dict]:
    """Seed indices are the outer loop, so an interrupted job leaves d and the laws balanced. The trial, on the trial
    seed index: at each d the first law of two groups (A and B at d = 1, B and C at d = 2, C and A at d = 3): 6 samples."""
    laws = {d: P26.laws(d) for d in DS}
    if trial:
        first = {d: {g: next(l for l in laws[d] if l["group"] == g) for g in GROUPS} for d in DS}
        return [unit(d, first[d][GROUPS[(i + j) % 3]], TRIAL_INDEX) for i, d in enumerate(DS) for j in (0, 1)]
    return [unit(d, l, i) for i in INDICES for d in DS for l in laws[d]]


def draw(u: dict):
    law, _ = P26.get_law(u["d"], u["law"])
    return (simulate_multi(law, u["n"], u["index"], u["cell"], tag=TAG),
            simulate_multi(law, u["n"], u["index"], u["cell"], purpose="fresh", tag=TAG))


def work_seed(u: dict) -> int:
    return derived_seed("phase31/work", u["index"], u["law"], u["cell"], u["d"], u["n"])


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase31/search", u["index"], u["law"], u["cell"], u["d"], u["n"], name)


def cache_file(u: dict, trial: bool) -> Path:
    p = P26.out_dir(trial) / "search_cache"
    p.mkdir(exist_ok=True)
    return p / f"d{u['d']}_{u['law']}_n{u['n']}_{u['cell']}_{u['index']}.jsonl"


def sample_task(u: dict, trial: bool, r: dict | None, a: dict | None) -> dict:
    """Phase 30's `sample_task` (Phase 26's run and analysis, Phase 29's candidate records), the record labelled 31."""
    out = _P30["sample_task"](u, trial, r, a)
    if "cands" in out:
        out["cands"]["phase"] = 31
    return out


def configure() -> None:
    """Points Phase 26's functions at this design, and Phase 30's loop at this design's samples. Called at import when
    this file is the main program, so that the worker processes (spawned: they import the main program before they
    receive a task) are configured too."""
    P26.OUT_DIR = OUT_DIR
    P26.TAG = None  # Phase 26's `draw` is replaced; any other use of its tag would be an error
    P26.units = units
    P26.key = key
    P26.draw = draw
    P26.work_seed = work_seed
    P26.search_seed = search_seed
    P26.cache_file = cache_file
    P30.OUT_DIR = OUT_DIR
    P30.units = units  # read by Phase 30's `run_all` and `load`
    P30.sample_task = sample_task  # submitted by Phase 30's `run_all`


if __name__ in ("__main__", "__mp_main__"):
    configure()


# ------------------------------------------------------------------ count and check


def earlier_units() -> list[tuple[str, dict, tuple, tuple]]:
    """(tag, unit, work seed, search seeds) of every design and trial unit of Phases 26, 27 and 30, by their own code."""
    out = list(P30.earlier_units())  # Phases 26 and 27
    for trial in (False, True):
        for u in _P30["units"](trial):
            out.append((_P30["tag"](u), u, _P30["work_seed"](u), tuple(_P30["search_seed"](u, g) for g in P26.SRC_C)))
    return out


def _hashed(t: str, u: dict, p: str) -> tuple[int, str]:
    return hashed_seed(t, u["law"], u["cell"], u["d"], u["n"], u["index"], p)


def compare_seeds(trial: bool) -> tuple[bool, list[str]]:
    """No drawing: the hashed seeds and the derived seeds of this phase's units (the design and the trial together when
    the design is checked) against one another and against every unit of Phases 26, 27 and 30."""
    us = units(trial) if trial else units(False) + units(True)
    old = earlier_units()
    hs = [_hashed(TAG, u, p)[0] for u in us for p in ("sample", "fresh")]
    ds = [s for u in us for s in (work_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    hs_old = [_hashed(t, u, p)[0] for t, u, _, _ in old for p in ("sample", "fresh")]
    ds_old = [s for _, _, w, ss in old for s in (w, *ss)]
    texts = {_hashed(TAG, u, p)[1] for u in us for p in ("sample", "fresh")}
    texts_old = {_hashed(t, u, p)[1] for t, u, _, _ in old for p in ("sample", "fresh")}
    ok_h, ok_d, ok_t = all_distinct(hs + hs_old), all_distinct(ds + ds_old), not (texts & texts_old)
    design_old = sorted({u["index"] for _, u, _, _ in old if u["index"] < P26.TRIAL_INDEX0})
    lines = [f"- Hashed seeds of the samples and fresh samples: {len(hs)} of this phase" + ("" if trial else " (design and trial)") +
             f" and {len(hs_old)} of the design and trial units of Phases 26, 27 and 30; all distinct: **{ok_h}**; seed texts in common: {len(texts & texts_old)}.",
             f"- Derived seeds (work and searches): {len(ds)} of this phase and {len(ds_old)} of Phases 26, 27 and 30; all distinct: **{ok_d}**.",
             f"- Seed indices of this phase's design: {sorted({u['index'] for u in units(False)})}; of the designs of Phases 26, 27 and 30: {design_old}; "
             f"of their trials: {sorted({u['index'] for _, u, _, _ in old if u['index'] >= P26.TRIAL_INDEX0})}; of this phase's trial: "
             f"{sorted({u['index'] for u in units(True)})}."]
    ok_i = not (set(design_old) & {u["index"] for u in units(False)})
    lines.append(f"- No seed index of this phase's design was used by the design of an earlier phase: **{ok_i}**.")
    return ok_h and ok_d and ok_t and ok_i, lines


def count(trial: bool) -> None:
    us = units(trial)
    print(f"{len(us)} samples ({'trial' if trial else 'design'}), cell {CELL} (het = {DGP_CELLS[CELL]['het']:g}), n = {N:,}; "
          f"laws per d: {[len(P26.laws(d)) for d in DS]}; seed indices: {sorted({u['index'] for u in us})}")
    for d in DS:
        print(f"  d = {d}:", {g: sum(u["d"] == d and u["group"] == g for u in us) for g in GROUPS})
    print("searches:", 3 * len(us))
    ok, lines = compare_seeds(trial)
    print("\n".join(lines))
    if not ok:
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")
    print("seeds distinct")


def check_draws(trial: bool) -> None:
    """Draws every sample and its fresh sample, and every design sample of Phases 26, 27 and 30; verifies that the seeds
    are distinct, that no two samples of this phase share an array and none with a sample of those phases, that
    instruments and errors of different samples of this phase are not correlated, that the first-stage R^2 is near
    1/2 and that the errors are heteroskedastic as the cell says. Raises if a check fails."""
    us = units(trial)
    lines = [f"# Phase 31: the draws of the {'trial' if trial else 'design'}", "",
             "Written by `experiments/phase31.py --part check`. No search and no estimate: the samples are drawn and compared, "
             "together with the design samples of Phases 26, 27 and 30.", ""]
    ok_seeds, sl = compare_seeds(trial)
    lines += sl
    h = lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    arrays = lambda s: (("X", s.X), ("Z", s.Z), ("v", s.hidden["v"]), ("u", s.hidden["u"]))  # noqa: E731
    sig = {k: set() for k in ("X", "Z", "v", "u")}
    first: dict[str, list] = {"Z": [], "u": []}
    fs_r2, slopes = [], []
    het = DGP_CELLS[CELL]["het"]
    m = 0
    ok_cell = True
    for u in us:
        for s in draw(u):
            m += 1
            ok_cell &= s.params["cell"] == CELL and s.params["het"] == het and len(s.y) == N
            for k, a in arrays(s):
                sig[k].add(h(a))
            first["Z"].append(s.Z[:, 0])
            first["u"].append(s.hidden["u"])
            lx = np.log(s.X[:, 0])
            Zc = np.column_stack([np.ones(len(lx)), s.Z[:, 0]])
            res = lx - Zc @ np.linalg.lstsq(Zc, lx, rcond=None)[0]
            fs_r2.append(1.0 - res.var() / lx.var())
            k_z = s.Z.shape[1]
            zbar = s.Z.sum(axis=1) / np.sqrt(k_z * (1.0 + (k_z - 1) * MULTI_DEFAULTS["corr_z"]))
            slopes.append(float(np.polyfit(zbar, np.log(np.abs(s.hidden["u"])), 1)[0]))
    ok_arrays = all(len(v) == m for v in sig.values())
    lines.append(f"- Every sample is of the cell `{CELL}` (het = {het:g}) with n = {N:,}: **{ok_cell}**.")
    for k, lab in (("X", "regressors X"), ("Z", "instruments Z"), ("v", "first-stage shocks v"), ("u", "structural errors u")):
        lines.append(f"- {lab}: {len(sig[k])} distinct arrays among {m} samples of this phase (samples and fresh samples): **{len(sig[k]) == m}**.")
    old_sig = {k: set() for k in sig}
    m_old: dict[str, int] = {}
    for t, u, _, _ in earlier_units():
        if u["index"] >= P26.TRIAL_INDEX0:
            continue
        law, _ = P26.get_law(u["d"], u["law"])
        par = {} if u.get("pi") is None else {"pi": u["pi"]}
        ph = t[:7]
        for p in ("sample", "fresh"):
            s = simulate_multi(law, u["n"], u["index"], u["cell"], purpose=p, tag=t, **par)
            m_old[ph] = m_old.get(ph, 0) + 1
            for k, a in arrays(s):
                old_sig[k].add(h(a))
    common = {k: len(sig[k] & old_sig[k]) for k in sig}
    ok_old = not any(common.values()) and set(m_old) == {"phase26", "phase27", "phase30"}
    lines.append(f"- Arrays in common with the {sum(m_old.values())} design samples and fresh samples of Phases 26, 27 and 30 (regenerated here: "
                 + ", ".join(f"{v} of {k[:5].capitalize()} {k[5:]}" for k, v in sorted(m_old.items())) +
                 f"): X {common['X']}, Z {common['Z']}, v {common['v']}, u {common['u']}: **{ok_old}**.")
    ok_corr = True
    k = len(first["Z"])
    if k >= 2:
        off = ~np.eye(k, dtype=bool)
        mz, mu = (float(np.abs(np.corrcoef(np.array(first[a]))[off]).max()) for a in ("Z", "u"))
        bound = 6.0 / np.sqrt(N)
        ok_corr = mz < bound and mu < bound
        lines.append(f"- n = {N:,}: {k} samples; largest absolute correlation between the first instruments of two samples {mz:.3f}, between their "
                     f"errors {mu:.3f} (bound 6/sqrt(n) = {bound:.3f}): **{ok_corr}**.")
    ok_r2 = abs(float(np.mean(fs_r2)) - P27.r2(1.0)) < (0.02 if len(fs_r2) >= 50 else 0.08)
    lines.append(f"- First-stage R^2 of log x0 on its instrument, mean over {len(fs_r2)} draws {np.mean(fs_r2):.4f} "
                 f"(min {min(fs_r2):.4f}, max {max(fs_r2):.4f}); pi^2/(pi^2+1) = {P27.r2(1.0):.4f}: **{ok_r2}**.")
    ok_het = abs(float(np.mean(slopes)) - het) < (0.03 if len(slopes) >= 50 else 0.15)
    lines.append(f"- Heteroskedasticity: slope of ln|u| on zbar (the standardised sum of the instruments), mean over {len(slopes)} draws "
                 f"{np.mean(slopes):.4f} (min {min(slopes):.4f}, max {max(slopes):.4f}); het = {het:g}: **{ok_het}**.")
    P26.out_dir(trial).joinpath("draws_check.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    if not (ok_seeds and ok_cell and ok_arrays and ok_old and ok_corr and ok_r2 and ok_het):
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")
    print("check passed")


# ------------------------------------------------------------------ S2, V2, R2 and the verdict of P on the candidate records


def evaluate(r: dict) -> dict:
    """Phase 30's `evaluate` of a candidate record, with the verdict of P on the same sample (recorded by the run)."""
    e = evaluate30(r)
    e["p_pos"] = bool((r.get("verdict") or {}).get("positive"))
    return e


def blocks_of(E: list[dict]) -> list[tuple[str, list[dict]]]:
    return ([(f"group {g}, d = {d}", sub(E, d=d, group=g)) for g in GROUPS for d in DS]
            + [(f"group {g}, all d", sub(E, group=g)) for g in GROUPS]
            + [("groups A and B", sub(E, group="AB")), ("all samples", sub(E))])


def p_table(blocks: list[tuple[str, list[dict]]]) -> list[str]:
    """The verdict of P beside V2 on the same samples, and the two selections against the spline."""
    L = ["| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive "
         "| original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |",
         "|" + "---|" * 12]
    for name, es in blocks:
        if not es:
            continue
        pos, ppos = [e for e in es if e["pos"]], [e for e in es if e["p_pos"]]
        L.append(f"| {name} | {len(es)} | {pct(len(pos), len(es))} | {pct(sum(e['s2'] <= WITHIN for e in pos), len(pos))} | {pct(len(ppos), len(es))} | "
                 f"{pct(sum(e['orig'] <= WITHIN for e in ppos), len(ppos))} | {sum(e['pos'] and e['p_pos'] for e in es)} | "
                 f"{sum(e['orig'] <= WITHIN for e in es)} | {sum(e['s2'] <= WITHIN for e in es)} | {sum(e['cf'] <= WITHIN for e in es)} | "
                 f"{sum(closer(e['orig'], e['cf']) for e in es)} / {sum(closer(e['cf'], e['orig']) for e in es)} | "
                 f"{sum(closer(e['s2'], e['cf']) for e in es)} / {sum(closer(e['cf'], e['s2']) for e in es)} |")
    return L if len(L) > 2 else ["(no samples)"]


def tables(E: list[dict]) -> list[str]:
    L: list[str] = []
    w = L.append
    blocks = blocks_of(E)
    w("### By group and d\n")
    L += P30.table(blocks)
    w("\n### Where V2 is positive: the formula beside the spline\n")
    L += P30.positive_table(blocks)
    w("\n### The verdict of P on the same samples, and the selections against the spline\n")
    w("Verdict of P: for d = 1 the amended verdict (report identified and check deviation <= 0.10), for d > 1 the report identified; it is a verdict "
      "on the original selection.\n")
    L += p_table(blocks)
    w("")
    return L


# ------------------------------------------------------------------ the expectations


_result, _atleast = P30._result, P30._atleast


def H1(E):
    pos = [e for e in E if e["pos"]]
    k = sum(e["s2"] <= WITHIN for e in pos)
    notes = [f"group {g}: {sum(e['s2'] <= WITHIN for e in pos if e['group'] == g)} of {sum(e['group'] == g for e in pos)} positive samples within 0.2" for g in GROUPS]
    few = len(pos) < MIN_POSITIVES
    return _result([(f"V2 positives within 0.2 in >= 90%: {pct(k, len(pos))}" + (f"; fewer than {MIN_POSITIVES} positive verdicts" if few else ""),
                     None if few else _atleast(k, len(pos), 0.90))], notes)


def H2(E):
    es = sub(E, group="C")
    k = sum(e["pos"] for e in es)
    return _result([(f"group C: V2 positive in <= 5%: {pct(k, len(es))}", None if not es else k <= 0.05 * len(es))])


def H3(E):
    es = sub(E, group="AB")
    a, b = sum(closer(e["s2"], e["orig"]) for e in es), sum(closer(e["orig"], e["s2"]) for e in es)
    notes = [f"group {g}: S2 closer in {sum(closer(e['s2'], e['orig']) for e in es if e['group'] == g)}, farther in "
             f"{sum(closer(e['orig'], e['s2']) for e in es if e['group'] == g)} of {sum(e['group'] == g for e in es)}" for g in "AB"]
    notes.append("an expected failure of the rule: MET means that S2 lost against the original selection, as expected")
    return _result([(f"groups A and B ({len(es)} samples): S2 closer than the original selection in {a}, farther in {b}; farther > closer",
                     None if not es else b > a)], notes)


def H4(E):
    es = sub(E, group="A")
    k = sum(e["pos"] for e in es)
    return _result([(f"group A: V2 positive in >= 10%: {pct(k, len(es))}", _atleast(k, len(es), 0.10))])


def H5(E):
    es = sub(E, group="A")
    k = sum(closer(e["orig"], e["cf"]) for e in es)
    notes = [f"d = {d}: {pct(sum(closer(e['orig'], e['cf']) for e in es if e['d'] == d), sum(e['d'] == d for e in es))}" for d in DS]
    return _result([(f"group A: the original selection closer than the spline in >= 70%: {pct(k, len(es))}", _atleast(k, len(es), 0.70))], notes)


EXPECTATIONS = (H1, H2, H3, H4, H5)


def expectation_lines(E: list[dict]) -> list[str]:
    L = []
    for f in EXPECTATIONS:
        r = f(E)
        L.append(f"## {f.__name__}: {'MET' if r['met'] else ('NOT MET' if r['met'] is False else 'no verdict')}")
        L += [f"- {s}: {'yes' if ok else ('no' if ok is False else 'not scored')}" for s, ok in r["parts"]] + [f"- {x}" for x in r["notes"]] + [""]
    return L


# ------------------------------------------------------------------ the reports

LEGEND = ("Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. "
          "S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27, which P reports; "
          "spline: the control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 "
          "is positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. "
          "True form selected: groups A and B only.")


def analysis(trial: bool) -> None:
    od = P26.out_dir(trial)
    rows = P30.load(trial)
    E = [evaluate(r) for r in rows]
    n_units = len(units(trial))
    mark = " — TRIAL seeds, not evidence" if trial else ""
    state = (f"{len(rows)} of the {n_units} samples of the {'trial' if trial else 'design'} have a candidate record"
             + ("." if len(rows) == n_units else f"; **{n_units - len(rows)} have none: the records are incomplete.**"))
    X = [f"# Phase 31: the expectations{mark}", "", f"Scored by `experiments/phase31.py --part analysis{' --trial' if trial else ''}`. {state}",
         f"The rule: `symiv.selection2` with LAMBDA = {LAMBDA:g}, TAU = {TAU:g}, LEVEL = {LEVEL:g}. The cell: heteroskedastic (het = "
         f"{DGP_CELLS[CELL]['het']:g}), n = {N:,}.", ""] + expectation_lines(E)
    (od / "expectations.md").write_text("\n".join(X) + "\n", encoding="utf-8")
    runs_all, ana_all, cands_all = (P29.read(od / f) for f in ("runs.jsonl", "analysis.jsonl", "candidates.jsonl"))
    S = [f"# Phase 31: S2, V2 and R2 on new samples of the heteroskedastic cell{mark}", "",
         f"Written by `experiments/phase31.py --part analysis{' --trial' if trial else ''}`. {state}",
         LEGEND + " The expectations are in expectations.md; the tables below are not expectations.", ""]
    S += tables(E)
    S += ["### Records", "",
          f"- run records with an error: {sum('error' in r for r in runs_all)} of {len(runs_all)}; analysis records with an exception: "
          f"{sum('exception' in r for r in ana_all)} of {len(ana_all)}; candidate records with an error: {sum('error' in r for r in cands_all)} of {len(cands_all)}",
          f"- samples of the {'trial' if trial else 'design'} without a candidate record: {n_units - len(rows)}",
          f"- candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula "
          f"and of the first step against the analysis record): {sum(bool(e['reproduced']) for e in E)} of {len(E)}",
          f"- samples without an S2 selection (no candidate with a finite score and a finite distance): {sum(not e['has_s2'] for e in E)}",
          f"- samples in which S2 and the original rule select the same candidate: {sum(e['same'] for e in E)} of {len(E)}", ""]
    if trial and runs_all:
        S += ["### Seconds per sample in the trial (run + analysis + candidate records, as recorded)", "", "| d | n | law | run | of which searches | analysis | candidates |",
              "|---|---|---|---|---|---|---|"]
        ana = {key(a): a for a in ana_all if "exception" not in a}
        cnd = {key(c): c for c in cands_all if "error" not in c}
        for r in runs_all:
            if "error" not in r:
                k = key(r)
                S.append(f"| {r['d']} | {r['n']:,} | {r['law']} | {r['run_secs']:.0f} | {sum(x['secs'] for x in r['searches'].values()):.0f} | "
                         f"{ana.get(k, {}).get('analysis_secs', float('nan')):.0f} | {cnd.get(k, {}).get('secs', float('nan')):.0f} |")
        S.append("")
    (od / "summary.md").write_text("\n".join(S) + "\n", encoding="utf-8")
    print("\n".join(X))
    print(f"{len(S)} lines -> {od / 'summary.md'}")


def exploratory() -> None:
    """The tables and the expectation functions of this phase on the USED samples: the candidate records of Phase 29
    for the heteroskedastic cell of Phase 26. It draws nothing and is not a test."""
    path = P29.OUT_DIR / "candidates.jsonl"
    rows = [r for r in P29.read(path) if "error" not in r and r["phase"] == 26 and r["cell"] == CELL and r["n"] == N]
    E = [evaluate(r) for r in rows]
    L = ["# Phase 31: the heteroskedastic samples of Phase 26 — USED samples, not evidence", "",
         f"Written by `experiments/phase31.py --part exploratory` from `{path.relative_to(Path(__file__).parent).as_posix()}`: the {len(E)} samples of the "
         f"heteroskedastic cell of Phase 26 (n = 1,000, 12 seed indices). These samples were read before the expectations of Phase 31 were written, so "
         f"nothing below tests the rule (LAMBDA = {LAMBDA:g}, TAU = {TAU:g}, LEVEL = {LEVEL:g}). The tables and the functions that score the expectations "
         "are those of `--part analysis`.", "", LEGEND, ""]
    L += tables(E)
    L += ["## The expectation functions on the used samples (the values that the thresholds were set against)", ""] + expectation_lines(E)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "exploratory", "check", "run", "analysis"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None, help="at most this many samples")
    ap.add_argument("--trial", action="store_true", help="the trial units on the trial seed index, written to phase31/trial/")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "count":
        count(a.trial)
    elif a.part == "exploratory":
        exploratory()
    elif a.part == "check":
        check_draws(a.trial)
    elif a.part == "analysis":
        analysis(a.trial)
    else:
        code = P30.run_all(a.workers, a.limit, a.trial)
        sys.stdout.flush()
        os._exit(code)
