"""Phase 38: the procedure with a check of its condition, on new laws and on designs in which the condition fails in new ways.

The levels of F3 and its fallback and the spline's interval scored by E12 (SPLINE_CI) were settled before this file was
committed as the specification, and nothing of the design had been drawn then. The levels were set from the development records of Phase 37 (experiments/phase37/cfdev/report.md, section 4, on its 971 samples): the
check rejects in 2-6% of the samples of each design where the condition holds and in 84% under the heteroskedastic first
stage, so ALPHA_S = 0.05; with P as the fallback, P's own J test as a gate at 0.05 left the median error outside the class
16% above the spline's there, at 0.25 7%, with most of the gain on listed laws and laws on no list kept (0.160 and 0.207
against 0.209 and 0.253 for F), so ALPHA_P = 0.25. The average over the candidates by BIC did better as a fallback on those
samples, but it averages formulas fitted under the condition that the check has just rejected; it is recorded as F3_bma, not
used by F3. SPLINE_CI: on the same samples (experiments/phase37/cfdev/splineci.jsonl, 971), where the condition holds and
the procedure reports no formula, the spline's bootstrap interval at the median point covered in 59% of the intervals with
the tuning of cross-validation, 80% one step up the grid of spline columns ("u1") and 88% two steps up ("u2": 100%, 94% and
85% for groups A, B and C); so SPLINE_CI = "u2".

    python experiments/phase38.py --part count      # the design and its seeds; draws nothing
    python experiments/phase38.py --part check      # draws the samples and checks them -> phase38/draws_check.md
    python experiments/phase38.py --part run --workers 3    # resumable -> phase38/{runs,analysis,candidates,formula,extras}.jsonl
    python experiments/phase38.py --part analysis   # -> phase38/expectations.md, phase38/summary.md
    --trial: 12 samples on another seed index, in phase38/trial/; a test of the code, never read by the analysis

Design. 72 laws (experiments/phase38_laws.py, committed before it ran; experiments/phase38/laws.json): for each d = 1, 2, 3,
six listed laws (A), six of the class on no list (B), six outside the class (C), drawn by the generator of Phase 37 with new
seeds and none of its laws; for d >= 2 the listed laws are drawn in six strata, sum, product, CES, maximum, minimum and a
template, a template being allowed to have the form of an earlier law (every template has been one); and six near the class
(N): each law of A plus a wave in the first regressor of 0.10 or 0.25 of its sd. Seven cells at n = 1,000 (`symiv.dgp.designs38`), two seed indices:

    base    the base design of Phase 37 (pi = 1, sigma = 0.5)                          condition holds   A B C N
    noisy   the same with sigma = 1.5 (error variance 2.89 against 0.89)                condition holds   A B C N
    weak    the same with pi = 0.2 (F of the excluded instruments about 40 / d)         condition holds   A B C
    hfs2    heteroskedastic first stage, a = 0.2 (Phase 37: a = 0.35)                   condition fails   A B C
    hfs5    heteroskedastic first stage, a = 0.5                                        condition fails   A B C
    zdep    a confounding whose strength varies with the instrument, 1 + 0.8 sin(2z)   condition fails   A B C
    inter   (d >= 2) the first two shocks interact in the confounder                   condition fails   A B C
In every cell the instruments are valid. 792 samples.

Per sample, everything of Phase 37 (`phase37.sample_task`, imported unchanged: P's run with its three searches and the
rivals, the candidate records, the procedure F with its bootstrap, the lists-only procedure L, the true form for A and B, the
adaptive sieve), and the computations of `phase37_cfdev.task` (imported unchanged): translog and Cobb-Douglas with the control
function, the procedure with the templates only, the average over the candidates by BIC, a formula that ignores endogeneity,
LM2 and the extended control function, a bootstrap of the spline's elasticities; the J test at the spline
(`symiv.cfcheck.spline_j`); and the bootstraps of the spline with less smoothing of `phase37_splineci.task` (imported
unchanged; "u1" and "u2", one and two steps more of the grid of spline columns).

In the cells base and noisy, also the procedure with the sample split in two at random ("H", `split_task`): on one half the
first step, the ranking of the library and the three searches; on the other the rest of the procedure unchanged (estimation,
selection, the two tests and the bootstrap), with the library forms and the fronts of the first half. Given the first half the
candidates are a fixed list, as the theory of the paper assumes.

Also recorded, and not part of any rule: the check with J two steps up the grid (`sj.u2`), and Hansen's J of the sieve on the
moments alone (`symiv.cfcheck.moments_j`) with the basis of the first step and with a fixed coarse basis (four columns per
regressor, no interaction), `sj.moments`; and "F_mdl" (`refit_task`), the procedure with a penalty on the structure of the
formula: among the candidates of F, the smallest BIC + 2 log(9 + d) x (nodes of the expression), the BIC plus the length of
the expression tree in a two-part code over an alphabet of 8 operators, the d regressors and a constant, then the two tests
of F; the formula if neither rejects, otherwise the spline. And "Q" (`refit_task`): the bootstrap of F (that of Phase 37, with
F's bootstrap seed, so the same resamples) for the elasticities at two more points, the coordinate-wise 25th and 75th
percentiles of the regressors, and the truth there: the coverage of the formula's intervals away from the median point.

The procedure under test, F3: the formula of F if F reports one; otherwise FALLBACK (P, the GMM selection, which uses the
moments of the instruments only; or "bma", the average over the candidates by BIC) if the J test at the spline rejects at
ALPHA_S and P's own J test (its statistic at its selected formula against chi-squared with K - p degrees of freedom) does not
reject at ALPHA_P; otherwise the spline. F_bma: the average by BIC where F reports a formula, the spline elsewhere. F3_bma: F3
with the average by BIC in place of P as its fallback (recorded, not part of an expectation).

Expectations (functions E1 to E14 below; "holds": base, noisy, weak pooled; "fails": hfs2, hfs5, zdep, inter pooled; errors are
function errors unless said; "closer" means by more than the tie of Phase 37):
  E1  A, holds: F3 closer than the spline in >= 60%; median F3 <= 0.75 x spline; elasticity <= 0.70 x; in each cell <= 0.90 x.
  E2  B, holds: closer in >= 45%; median <= 0.85 x; elasticity <= 0.70 x; in each cell <= 1.00 x.
  E3  C, holds: a formula reported in <= 15%; median F3 <= 1.05 x spline; the fallback in <= 10%.
  E4  reported formulas within 0.2 of the law: base >= 85%, noisy >= 70%, weak >= 50%.
  E5  the check rejects at ALPHA_S in <= 10% of the samples of each of base, noisy, weak.
  E6  the check rejects in >= 70% of the samples of hfs5.
  E7  A and B, fails: F3 closer than F in >= 2 x as many samples as farther; median F3 <= 0.85 x F; elasticity <= 0.85 x.
  E8  C, fails: median F3 <= 1.10 x spline.
  E9  in each of hfs2, hfs5, zdep, inter: a formula of F farther than 0.2 reported in <= 10% of the samples.
  E10 N in base and noisy, for delta = 0.10 and 0.25 apart: median F3 <= 1.05 x spline; a formula farther than 0.2 reported
      in <= 15%.
  E11 the bootstrap of the formula, reported, holds: covers in >= 88% (A) and >= 78% (B).
  E12 the spline's interval SPLINE_CI where no formula is reported, holds, all groups: covers in >= 85%.
  E13 the split, base and noisy, A: H's interval covers in >= 85% when H reports; H closer than the spline on the same half
      in >= 55%.
  E14 A and B, holds: F3 closer than the translog and than Cobb-Douglas with the control function in >= 2 x as many samples
      as farther; F_bma closer than F in more samples than farther.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables)
import phase37_cfdev as DEV  # noqa: E402  (calls phase37.configure(); configure() below replaces that)
import phase37_splineci as SCI  # noqa: E402

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.cfcheck import moments_j, spline_j  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402
from symiv.derived_seeds import all_distinct, derived_seed  # noqa: E402
from symiv.dgp.designs38 import simulate38  # noqa: E402
from symiv.dgp.multi import hashed_seed  # noqa: E402
from symiv.formula_boot import reselection_draws  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.formula_cf import BOUND, decide, fit_formula  # noqa: E402
from symiv.lackfit import formula_tests  # noqa: E402
from symiv.metrics_multi import multi_errors  # noqa: E402
from symiv.procedure import Formula, canon  # noqa: E402

P26, P29, I = P37.P26, P37.P29, P37.I
OUT_DIR = Path(__file__).parent / "phase38"
TAG = "phase38"
DS = (1, 2, 3)
GROUPS = ("A", "B", "C", "N")
# name -> (design of `symiv.dgp.designs38`, n, parameters, groups)
CELLS = {"base": ("base", 1000, {}, "ABCN"), "noisy": ("base", 1000, {"sigma": 1.5}, "ABCN"), "weak": ("base", 1000, {"pi": 0.2}, "ABC"),
         "hfs2": ("hfs", 1000, {"a": 0.2}, "ABC"), "hfs5": ("hfs", 1000, {"a": 0.5}, "ABC"), "zdep": ("zdep", 1000, {}, "ABC"), "inter": ("inter", 1000, {}, "ABC")}
HOLDS = ("base", "noisy", "weak")
SPLIT_CELLS = ("base", "noisy")  # the cells with the arm H
FAILS = ("hfs2", "hfs5", "zdep", "inter")
INDICES = (0, 1)
TRIAL_INDEX = P26.TRIAL_INDEX0 + 38
ALPHA_S = 0.05  # level of the J test at the spline in F3
ALPHA_P = 0.25  # level of P's own J test in F3: P only if its J test does not reject at 25%
FALLBACK = "P"  # what F3 reports when the check rejects and P's J test does not: P, the GMM selection on the moments alone
SPLINE_CI = "u2"  # the spline's interval scored by E12: two steps up the grid of spline columns (module docstring)
WITHIN, TIE, INF = P37.WITHIN, P37.TIE, P37.INF
METRICS = P37.METRICS
BOOT, BOOT_SEED = 2000, 20261231


# ------------------------------------------------------------------ the design


def unit(d: int, l: dict, cell: str, index: int) -> dict:
    return dict(d=d, law=l["name"], group=l["group"], n=CELLS[cell][1], cell=cell, index=index, original=False)


def units(trial: bool = False) -> list[dict]:
    """The seed index is the outer loop, then the cells, so an interrupted job leaves the laws and d balanced. The trial: twelve
    samples on a seed index that the design does not have, every cell and group at least once."""
    laws = {d: P26.laws(d) for d in DS}
    if trial:
        pick = lambda d, g: next(l for l in laws[d] if l["group"] == g)  # noqa: E731
        plan = [(1, "A", "base"), (2, "N", "base"), (3, "B", "noisy"), (1, "N", "noisy"), (2, "C", "weak"), (3, "A", "hfs2"),
                (1, "B", "hfs5"), (2, "A", "zdep"), (3, "C", "zdep"), (2, "B", "inter"), (3, "A", "inter"), (1, "C", "base")]
        return [unit(d, pick(d, g), c, TRIAL_INDEX) for d, g, c in plan]
    return [unit(d, l, c, i) for i in INDICES for c, (_, _, _, gs) in CELLS.items() for d in DS for l in laws[d]
            if l["group"] in gs and not (c == "inter" and d < 2)]


def key(u: dict) -> tuple:
    return (u["d"], u["law"], u["n"], u["cell"], u["index"])


def tag(u: dict) -> str:
    return f"{TAG}-{u['cell']}"


def draw(u: dict):
    law, _ = P26.get_law(u["d"], u["law"])
    design, n, par, _ = CELLS[u["cell"]]
    return tuple(simulate38(law, n, u["index"], design, purpose=p, tag=tag(u), **par) for p in ("sample", "fresh"))


def work_seed(u: dict) -> int:
    return derived_seed("phase38/work", u["index"], u["law"], u["cell"], u["d"], u["n"])


def boot_seed(u: dict) -> int:
    return derived_seed("phase38/boot", u["index"], u["law"], u["cell"], u["d"], u["n"])


def search_seed(u: dict, name: str) -> int:
    return derived_seed("phase38/search", u["index"], u["law"], u["cell"], u["d"], u["n"], name)


def split_seed(u: dict) -> int:
    return derived_seed("phase38/split", u["index"], u["law"], u["cell"], u["d"], u["n"])


def split_boot_seed(u: dict) -> int:
    return derived_seed("phase38/split-boot", u["index"], u["law"], u["cell"], u["d"], u["n"])


def is_trial(u: dict) -> bool:
    return u["index"] >= TRIAL_INDEX


def cache_file(u: dict, trial: bool = False) -> Path:
    """The saved fronts of the searches. `trial` is ignored: the seed index says whether the sample is of the trial
    (`phase37_cfdev.task` asks with trial=False)."""
    p = P26.out_dir(is_trial(u)) / "search_cache"
    p.mkdir(parents=True, exist_ok=True)
    return p / f"d{u['d']}_{u['law']}_{u['cell']}_{u['index']}.jsonl"


def split_cache(u: dict) -> Path:
    """The saved fronts of the searches of the arm H, on the first half."""
    c = cache_file(u)
    return c.with_name(c.stem + "_split.jsonl")


def configure() -> None:
    """Points the functions of Phases 26 and 37 at this design; called at import, so that the spawned workers are configured too."""
    P26.OUT_DIR, P26.LAWS_FILE, P26.TAG = OUT_DIR, OUT_DIR / "laws.json", None
    P26.units, P26.key, P26.draw, P26.work_seed, P26.search_seed, P26.cache_file = units, key, draw, work_seed, search_seed, cache_file
    P26.REPORT_SETS = ()
    P26.laws_spec.cache_clear()
    P26.get_law.cache_clear()
    P37.OUT_DIR, P37.TAG, P37.CELLS = OUT_DIR, TAG, {c: v[:3] for c, v in CELLS.items()}
    P37.units, P37.key, P37.tag, P37.draw = units, key, tag, draw
    P37.work_seed, P37.boot_seed, P37.search_seed, P37.cache_file = work_seed, boot_seed, search_seed, cache_file


configure()


# ------------------------------------------------------------------ count and check


def count(trial: bool) -> None:
    us = units(trial)
    print(f"{len(us)} samples ({'trial' if trial else 'design'}), {3 * len(us)} searches; laws per d: {[len(P26.laws(d)) for d in DS]}; seed indices {sorted({u['index'] for u in us})}")
    for c in CELLS:
        print(f"  {c:6s}", {f"d={d}": {g: sum(u["cell"] == c and u["d"] == d and u["group"] == g for u in us) for g in GROUPS} for d in DS})
    both = units(False) + units(True)
    hs = []
    for u in both:
        design = CELLS[u["cell"]][0]
        for p in ("sample", "fresh"):
            hs.append(hashed_seed(tag(u), u["law"], "hom" if design == "base" else design, u["d"], u["n"], u["index"], p)[0])
    ds = [s for u in both for s in (work_seed(u), boot_seed(u), *(search_seed(u, g) for g in P26.SRC_C))]
    ds += [s for u in both if u["cell"] in SPLIT_CELLS for s in (split_seed(u), split_boot_seed(u), *(search_seed(u, "split-" + g) for g in P26.SRC_C))]
    print(f"hashed seeds {len(hs)}, distinct {all_distinct(hs)}; derived seeds {len(ds)}, distinct {all_distinct(ds)}")
    if not (all_distinct(hs) and all_distinct(ds)):
        raise SystemExit("THE SEEDS ARE NOT DISTINCT")


def check_draws(trial: bool) -> None:
    """Draws every sample and its fresh sample: no two share an array; the instruments and errors of different samples are
    uncorrelated; the mean of u given the sign of each instrument is near zero (valid instruments) in every cell."""
    us, h = units(trial), lambda v: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()  # noqa: E731
    sig, m, moments, r2 = {k: set() for k in ("X", "Z", "v", "u")}, 0, defaultdict(list), defaultdict(list)
    first = {"Z": [], "u": []}
    for u in us:
        for s in draw(u):
            m += 1
            for k, a in (("X", s.X), ("Z", s.Z), ("v", s.hidden["v"]), ("u", s.hidden["u"])):
                sig[k].add(h(a))
            Z, e = B.as_2d(s.Z), s.hidden["u"]
            first["Z"].append(Z[:, 0])
            first["u"].append(e)
            moments[u["cell"]].append(np.sqrt(len(e)) * np.array([np.mean(e * np.sign(Z[:, 0])), np.mean(e * (Z[:, 0] ** 2 - 1))]) / e.std())
            t, D = np.log(B.as_2d(s.X)[:, 0]), np.vander(Z[:, 0], 4)
            r2[u["cell"]].append(1 - (t - D @ np.linalg.lstsq(D, t, rcond=None)[0]).var() / t.var())
    ok = all(len(v) == m for v in sig.values())
    L = [f"# Phase 38: the draws of the {'trial' if trial else 'design'}", "", "Written by `experiments/phase38.py --part check`; no search and no estimate.", "",
         f"- Distinct arrays among {m} samples and fresh samples: " + ", ".join(f"{k} {len(v)}" for k, v in sig.items()) + f": **{ok}**."]
    off = ~np.eye(len(first["Z"]), dtype=bool)
    mz, mu = (float(np.abs(np.corrcoef(np.array(first[a]))[off]).max()) for a in ("Z", "u"))
    fine = max(mz, mu) < 6.5 / np.sqrt(1000)
    ok &= fine
    L.append(f"- largest absolute correlation between two samples, first instrument {mz:.3f}, error {mu:.3f} (bound {6.5 / np.sqrt(1000):.3f}): **{fine}**.")
    for c, v in moments.items():
        z = np.abs(np.mean(v, axis=0)) * np.sqrt(len(v)) / np.std(v, axis=0)
        fine = bool(np.all(z < 4.0))
        ok &= fine
        L.append(f"- cell {c}: t ratios over {len(v)} draws of the mean of u sign(z) and u (z^2 - 1): {z[0]:.2f}, {z[1]:.2f}: **{fine}**; first-stage R^2 of log x0 on a cubic in its instrument, mean {np.mean(r2[c]):.3f}.")
    P26.out_dir(trial).mkdir(parents=True, exist_ok=True)
    (P26.out_dir(trial) / "draws_check.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    if not ok:
        raise SystemExit("THE CHECK OF THE DRAWS FAILED")


# ------------------------------------------------------------------ one sample


def extras_task(u: dict, run: dict, formula: dict) -> dict:
    """`phase37_cfdev.task` on the sample, the J test at the spline and the spline's intervals with less smoothing."""
    lib = [c["expr"] for c in run["cands"] if "lib" in c["src"]]
    out = DEV.task(u, lib, formula["F"]["found"])
    if "error" in out:
        return out
    try:
        warnings.filterwarnings("ignore")
        s, _ = draw(u)
        with np.errstate(all="ignore"):
            X, y = B.as_2d(s.X), np.asarray(s.y, dtype=float)
            crit = multi_criterion(s.Z)
            cf = B.fit_control_function(X, y, crit, seed=work_seed(u))
            ctrl = pcf.control(X, crit)
            r = spline_j(X, y, cf, ctrl, crit)
            J2 = SCI.raised(int(cf.info["J"]), 2)
            r2 = spline_j(X, y, DEV.cf_fixed(X, y, s.Z, J2, int(cf.info["q"])), ctrl, crit)
            T = np.log(X)
            mj = {"cv": moments_j(cf.basis(T), y, crit), "coarse": moments_j(B._Basis.fit(T, 4, 0)(T), y, crit)}
        out["sj"] = dict(J=r.J, df=r.df, p=r.p, naive=r.naive, naive_p=r.naive_p, u2=dict(J_basis=J2, J=r2.J, df=r2.df, p=r2.p),
                         moments={k: dict(J=v.J, df=v.df, p=v.p, columns=v.columns) for k, v in mj.items()})
        ci = SCI.task(u, *out["tuning"])
        if "error" in ci:
            out["error"] = ci["error"]
            return out
        out["ci"] = {k: ci[k] for k in SCI.VARIANTS}
        out["mdl"], out["quart"] = refit_task(u, lib)
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


def mdl_node(d: int) -> float:
    """The penalty per node of the expression, in the units of the BIC: twice the log of the size of the alphabet."""
    return 2.0 * float(np.log(9 + d))


QUARTILES = (0.25, 0.75)


def quartile_points(law, kind: str, X: np.ndarray) -> list[dict]:
    """The points of `phase36_inference.make_points` with the median point replaced by the coordinate-wise quantile q."""
    base = I.make_points(law, kind, X)
    out = []
    for q in QUARTILES:
        pt = np.quantile(X, q, axis=0)
        out.append(dict(base, med=pt, med_defined=bool(kind != "level" or float(np.asarray(law(pt[None, :]), dtype=float).reshape(-1)[0]) > base["floor"])))
    return out


def refit_task(u: dict, library: list[str]) -> tuple[dict, dict]:
    """The candidates of F fitted again (as `phase37_cfdev.task` does). F_mdl (module docstring): the selection by BIC plus
    `mdl_node(d)` per node and the two tests of F at the formula selected. Q: the bootstrap of F at the quartile points."""
    d = u["d"]
    law, meta = P26.get_law(d, u["law"])
    s, fresh = draw(u)
    X = B.as_2d(s.X)
    cache = {c["name"]: c for c in P26.read(cache_file(u)) if "error" not in c}
    with np.errstate(all="ignore"):
        fit = fit_formula(s.X, s.y, s.Z, seed=work_seed(u), fronts=[cache[g]["exprs"] for g in P26.SRC_C], library=library)
        ok = [c for c in fit.candidates if c.theta is not None and np.isfinite(c.bic)]
        c = min(ok, key=lambda c: (c.bic + mdl_node(d) * c.nodes, c.n_constants, c.nodes))
        crit = multi_criterion(s.Z)
        ctrl = pcf.control(s.X, crit)
        form = parametrize(c.expr, d)
        tt = formula_tests(form, c.theta, s.X, s.y, ctrl, crit, fit.first_step.basis(np.log(X)), BOUND)
        g = Formula(str(form.expr(c.theta)), d)
        errors = {k: v for k, v in P26.clean(multi_errors(g, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in METRICS}
    mdl = dict(expr=g.expr, same=c.expr == fit.candidate.expr, nodes=int(c.nodes), F_nodes=int(fit.candidate.nodes),
               p=[float(tt.lof_p), float(tt.J_p)], reported=bool(decide(tt.lof_p, tt.J_p)), errors=errors)
    Q = quartile_points(law, meta["kind"], X)

    def at_quartiles(gq) -> np.ndarray:
        return np.concatenate([np.full(d, np.nan) if I.nonpositive(gq, q) else I.functionals(gq, q)[0][:d] for q in Q])

    with np.errstate(all="ignore"):
        truth = at_quartiles(law)
        dr = reselection_draws(fit, s.X, s.y, s.Z, at_quartiles, seed=boot_seed(u))
        lo, hi = dr.interval()
        est = at_quartiles(fit.selected)
    num = lambda v: [float(x) if np.isfinite(x) else None for x in v]  # noqa: E731
    quart = dict(q=list(QUARTILES), defined=[bool(q["med_defined"]) for q in Q], truth=num(truth), est=num(est), lo=num(lo), hi=num(hi))
    return mdl, quart


def split_task(u: dict) -> dict:
    """The arm H (module docstring): the procedure with its candidates from one half of the sample and the rest on the other."""
    out = {k: u[k] for k in ("d", "law", "group", "n", "cell", "index")}
    warnings.filterwarnings("ignore")
    try:
        t0 = time.time()
        d = u["d"]
        law, meta = P26.get_law(d, u["law"])
        s, fresh = draw(u)
        n = len(s.y)
        perm = np.random.default_rng(split_seed(u)).permutation(n)
        one, two = np.sort(perm[: n // 2]), np.sort(perm[n // 2:])
        ws = work_seed(u)
        with np.errstate(all="ignore"):
            target = B.fit_control_function(s.X[one], s.y[one], multi_criterion(s.Z[one]), seed=ws)(s.X[one])
            library = list(dict.fromkeys(canon(r["expr"]) for r in P26.library(d, s.X[one], target, ws)))
        cfile = split_cache(u)
        done = {r["name"]: r for r in P26.read(cfile) if "error" not in r}
        for g in P26.SRC_C:
            if g not in done:
                t = time.time()
                rec = dict(name=g, random_state=search_seed(u, "split-" + g))
                rec.update(P26.C.search_front(s.X[one], target, P26.MAXSIZE, P26.NITERATIONS, random_state=rec["random_state"]))
                rec["secs"] = time.time() - t
                with cfile.open("a") as f:
                    f.write(json.dumps(rec) + "\n")
                done[g] = rec
        errs = lambda g: {k: v for k, v in P26.clean(multi_errors(g, law.parametric, s.X, fresh.X, meta["kind"])).items() if k in METRICS}  # noqa: E731
        with np.errstate(all="ignore"):
            fit = fit_formula(s.X[two], s.y[two], s.Z[two], seed=ws, fronts=[done[g]["exprs"] for g in P26.SRC_C], library=library)
            pts = I.make_points(law, meta["kind"], s.X)
            truth = I.functionals(law, pts)[0]
            out.update(truth=[float(x) for x in truth], med_defined=bool(pts["med_defined"]), H=P37.describe(fit, errs, pts, truth), cf_half=errs(fit.first_step),
                       n_candidates=len(fit.candidates), search_secs=[done[g].get("secs") for g in P26.SRC_C])
            dr = reselection_draws(fit, s.X[two], s.y[two], s.Z[two], lambda g: np.full(2 * d, np.nan) if I.nonpositive(g, pts) else I.functionals(g, pts)[0],
                                   seed=split_boot_seed(u))
            lo, hi = dr.interval()
        out["HB"] = dict(lo=[float(x) for x in lo], hi=[float(x) for x in hi], forms=len(dr.forms), other=float(np.mean(dr.picks > 0)),
                         undefined=bool(out["H"]["undefined"] or not np.all(np.isfinite(np.r_[lo, hi]))))
        out["secs"] = time.time() - t0
    except Exception:
        out["error"] = traceback.format_exc()[-3000:]
    return out


STAGES = {"runs": "error", "analysis": "exception", "candidates": "error", "formula": "error", "extras": "error", "split": "error"}


def needs(u: dict) -> tuple[str, ...]:
    """The stages a sample must have on disk to be complete."""
    return tuple(n for n in STAGES if n != "split" or u["cell"] in SPLIT_CELLS)


def sample_task(u: dict, trial: bool, have: dict) -> dict:
    """The stages of Phase 37 (`phase37.sample_task`) that are not on disk, then the extras. Returns the new records."""
    new = P37.sample_task(u, trial, have)
    have = dict(have) | new
    if "formula" in have and "error" not in have["formula"] and "extras" not in have:
        new["extras"] = extras_task(u, have["runs"], have["formula"])
    if "formula" in have and "error" not in have["formula"] and u["cell"] in SPLIT_CELLS and "split" not in have:
        new["split"] = split_task(u)
    if "candidates" in new:
        new["candidates"] = dict(new["candidates"], phase=38)
    return new


def read_stage(od: Path, name: str) -> dict:
    return {key(r): r for r in P29.read(od / f"{name}.jsonl") if STAGES[name] not in r}


def run_all(workers: int, limit: int | None, trial: bool) -> int:
    od = P26.out_dir(trial)
    od.mkdir(parents=True, exist_ok=True)
    disk = {name: read_stage(od, name) for name in STAGES}
    todo = [u for u in units(trial) if not all(key(u) in disk[n] for n in needs(u))][:limit]
    total, n_done, n_fail, crashed, retries, pending, t0 = len(todo), 0, 0, False, defaultdict(int), {}, time.time()
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {total} samples to do, {workers} workers", flush=True)
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        while todo or pending:
            while todo and len(pending) < workers:
                u = todo.pop(0)
                pending[pool.submit(sample_task, u, trial, {n: disk[n][key(u)] for n in STAGES if key(u) in disk[n]})] = u
            for fut in wait(pending, return_when=FIRST_COMPLETED)[0]:
                u = pending.pop(fut)
                out = fut.result()
                err = None
                for name, r in out.items():
                    P29.append(od / f"{name}.jsonl", r)
                    if STAGES[name] in r:
                        err = str(r[STAGES[name]]).strip().splitlines()[-1]
                    else:
                        disk[name][key(u)] = r
                label = f"d={u['d']} {u['law']} {u['cell']} index={u['index']}"
                if err or not all(key(u) in disk[n] for n in needs(u)):
                    retries[key(u)] += 1
                    if retries[key(u)] < 2:
                        todo.append(u)
                    else:
                        n_fail += 1
                    print(f"[{n_done}/{total}] {label} ERROR {(err or 'a stage is missing')[:200]}", flush=True)
                    continue
                n_done += 1
                f, x, el = disk["formula"][key(u)], disk["extras"][key(u)], time.time() - t0
                print(f"[{n_done}/{total}] {label} {'reported' if f['F']['reported'] else 'first step'} sj p={x['sj']['p']:.3g}  {f['F']['expr'][:50]}  "
                      f"{el:.0f}s elapsed, about {el / n_done * (total - n_done) / 3600:.1f} h left", flush=True)
    except Exception:
        crashed = True
        print(f"the pass stopped:\n{traceback.format_exc()}", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  pass done: {n_done} written, {n_fail} failed twice, crashed={crashed}", flush=True)
    for p in list((pool._processes or {}).values()):
        p.kill()
    return 1 if (crashed or n_fail) else 0


# ------------------------------------------------------------------ one row per sample

NEW = ("T", "T_sel", "tl", "cd", "bma", "naive", "x2")


def p_of_P(run: dict) -> float:
    """P's own J test: its J at the selected formula against chi-squared with K - p degrees of freedom (at least 1)."""
    s = run["sets"]["P"]
    return float(chi2.sf(s["J"], max(run["K"] - s["p"], 1)))


_META: dict = {}


def law_meta(d: int, name: str) -> dict:
    if (d, name) not in _META:
        _META[d, name] = next(l for l in P26.laws(d) if l["name"] == name)
    return _META[d, name]


def evaluate(f: dict, a: dict, c: dict, x: dict, run: dict, h: dict | None = None) -> dict:
    """The row of `phase37.evaluate`, with the estimators of the extras, the check and F3."""
    row = P37.evaluate(f, a, c)
    E = dict(row["E"])
    for w in NEW:
        E[w] = {m: (INF if m == "error" and x[w].get(m) is None else x[w].get(m)) for m in METRICS}
    p, pj = x["sj"]["p"], p_of_P(run)
    fallback = (not f["F"]["reported"]) and p < ALPHA_S and pj >= ALPHA_P
    E["F3"] = E["F"] if f["F"]["reported"] else (E[FALLBACK] if fallback else E["cf"])
    E["F_bma"] = E["bma"] if f["F"]["reported"] else E["cf"]
    E["F3_bma"] = E["F"] if f["F"]["reported"] else (E["bma"] if fallback else E["cf"])
    m = x["mdl"]
    E["F_mdl"] = {k: (INF if k == "error" and m["errors"].get(k) is None else m["errors"].get(k)) for k in METRICS} if m["reported"] else E["cf"]
    row["mdl_same"], row["mdl_reported"] = m["same"], m["reported"]
    q, d0 = x["quart"], f["d"]
    hits = {}
    for i, qq in enumerate(q["q"]):
        s0 = slice(i * d0, (i + 1) * d0)
        ends = q["lo"][s0] + q["hi"][s0] + q["truth"][s0]
        if f["F"]["reported"] and q["defined"][i] and all(v is not None for v in ends):
            hits[f"q{int(100 * qq)}"] = [bool(lo <= t <= hi) for lo, hi, t in zip(q["lo"][s0], q["hi"][s0], q["truth"][s0])]
    row["hit_Q"] = hits or None
    row.update(E=E, sj_p=p, sj_naive_p=x["sj"]["naive_p"], pj=pj, lm2_p=x["lm2"]["p"], fallback=fallback, T_reported=x["T_reported"], same=x["same"])
    d = f["d"]
    S = x["S"]
    hit = None if not f["med_defined"] or not np.all(np.isfinite(np.array(S["lo"][:d] + S["hi"][:d], dtype=float))) else [bool(lo <= t <= hi) for t, lo, hi in zip(f["truth"][:d], S["lo"][:d], S["hi"][:d])]
    row["hit_S"] = None if hit is None else dict(med=hit)
    for v in SCI.VARIANTS:  # the spline with less smoothing: its errors as an estimator, and its intervals
        q = x["ci"][v]
        E[f"cf_{v}"] = {m: (INF if m == "error" and q["errors"].get(m) is None else q["errors"].get(m)) for m in METRICS}
        ok = f["med_defined"] and np.all(np.isfinite(np.array(q["lo"][:d] + q["hi"][:d], dtype=float)))
        row[f"hit_{v}"] = dict(med=[bool(lo <= t <= hi) for t, lo, hi in zip(f["truth"][:d], q["lo"][:d], q["hi"][:d])]) if ok else None
    if row["group"] == "N":
        row["delta"] = law_meta(d, row["law"])["delta"]
    E["H"] = E["H_sel"] = E["cf_half"] = {}
    row["H_reported"], row["hit_H"] = None, None
    if h is not None:
        E["H"] = h["H"]["errors"] if h["H"]["reported"] else h["cf_half"]
        E["H_sel"], E["cf_half"] = h["H"]["errors"], h["cf_half"]
        for w in ("H", "H_sel", "cf_half"):
            E[w] = {m: (INF if m == "error" and E[w].get(m) is None else E[w].get(m)) for m in METRICS}
        q = h["HB"]
        row["H_reported"] = h["H"]["reported"]
        row["hit_H"] = None if q["undefined"] or not h["med_defined"] else dict(med=[bool(lo <= t <= hi) for t, lo, hi in zip(h["truth"][:d], q["lo"][:d], q["hi"][:d])])
    return row


def load(trial: bool) -> list[dict]:
    od = P26.out_dir(trial)
    disk = {n: read_stage(od, n) for n in STAGES}
    return [evaluate(disk["formula"][key(u)], disk["analysis"][key(u)], disk["candidates"][key(u)], disk["extras"][key(u)], disk["runs"][key(u)],
                     disk["split"].get(key(u))) for u in units(trial) if all(key(u) in disk[n] for n in needs(u))]


def sub(R, cells=HOLDS, group="ABC", d=DS) -> list[dict]:
    return [r for r in R if r["cell"] in cells and r["group"] in group and r["d"] in d]


med, closer, coverage = P37.med, P37.closer, P37.coverage


def law_interval(R, stat, reps: int = BOOT) -> tuple[float, float]:
    by = defaultdict(list)
    for r in R:
        by[r["d"], r["law"], r["group"]].append(r)
    groups, rng, v = list(by.values()), np.random.default_rng(BOOT_SEED), []
    for _ in range(reps):
        s = stat([r for i in rng.integers(0, len(groups), len(groups)) for r in groups[i]])
        if np.isfinite(s):
            v.append(s)
    return (float(np.quantile(v, 0.025)), float(np.quantile(v, 0.975))) if v else (float("nan"), float("nan"))


# ------------------------------------------------------------------ the expectations


def _share(k: int, n: int, frac: float, at_least: bool = True):
    return None if not n else (k >= frac * n if at_least else k <= frac * n)


def _ratio(v, a: str, b: str, most: float, metric: str = "error", what: str = "") -> tuple[str, bool | None]:
    x, y = med(v, a, metric), med(v, b, metric)
    n = dict(NAMES)
    return (f"{what}median {'elasticity ' if metric == 'elast_rms' else ''}error of the {n[a]} {fmt(x)} at most {most:g} x that of the {n[b]} {fmt(y)}",
            None if not (np.isfinite(x) and np.isfinite(y)) else x <= most * y)


def _closer(v, a: str, b: str, frac: float, what: str = "") -> tuple[str, bool | None]:
    k, _, n = closer(v, a, b)
    return f"{what}{dict(NAMES)[a]} closer than the {dict(NAMES)[b]} in >= {100 * frac:g}%: {pct(k, n)}", _share(k, n, frac)


def _twice(v, a: str, b: str, what: str = "") -> tuple[str, bool | None]:
    k, m, n = closer(v, a, b)
    return f"{what}{dict(NAMES)[a]} closer than the {dict(NAMES)[b]} in {k}, farther in {m}: closer >= 2 x farther", (None if not n else k >= 2 * m)


def E1(R):
    """Group A where the condition holds: the procedure with the check against the spline."""
    v = sub(R, HOLDS, "A")
    return [_closer(v, "F3", "cf", 0.60), _ratio(v, "F3", "cf", 0.75), _ratio(v, "F3", "cf", 0.70, "elast_rms")] + \
        [_ratio(sub(R, (c,), "A"), "F3", "cf", 0.90, what=f"{c}: ") for c in HOLDS]


def E2(R):
    """Group B where the condition holds."""
    v = sub(R, HOLDS, "B")
    return [_closer(v, "F3", "cf", 0.45), _ratio(v, "F3", "cf", 0.85), _ratio(v, "F3", "cf", 0.70, "elast_rms")] + \
        [_ratio(sub(R, (c,), "B"), "F3", "cf", 1.00, what=f"{c}: ") for c in HOLDS]


def E3(R):
    """Group C where the condition holds: few formulas, no loss."""
    v = sub(R, HOLDS, "C")
    k = sum(r["reported"] for r in v)
    f = sum(r["fallback"] for r in v)
    return [(f"formula reported in <= 15%: {pct(k, len(v))}", _share(k, len(v), 0.15, False)), _ratio(v, "F3", "cf", 1.05),
            (f"fallback in <= 10%: {pct(f, len(v))}", _share(f, len(v), 0.10, False))]


WITHIN_SHARE = {"base": 0.85, "noisy": 0.70, "weak": 0.50}


def E4(R):
    """Reported formulas within 0.2 of the law, by cell where the condition holds (groups A, B, C)."""
    out = []
    for c, least in WITHIN_SHARE.items():
        v = [r for r in sub(R, (c,)) if r["reported"]]
        k = sum(r["E"]["sel"]["error"] <= WITHIN for r in v)
        out.append((f"{c}: reported formulas within 0.2 in >= {100 * least:g}%: {pct(k, len(v))}", _share(k, len(v), least)))
    return out


def E5(R):
    """The check where the condition holds: its rejections at ALPHA_S, by cell (all groups)."""
    out = []
    for c in HOLDS:
        v = sub(R, (c,))
        k = sum(r["sj_p"] < ALPHA_S for r in v)
        out.append((f"{c}: the check rejects in <= 10%: {pct(k, len(v))}", _share(k, len(v), 0.10, False)))
    return out


def E6(R):
    """The check where the condition fails strongly (hfs5)."""
    v = sub(R, ("hfs5",))
    k = sum(r["sj_p"] < ALPHA_S for r in v)
    return [(f"hfs5: the check rejects in >= 70%: {pct(k, len(v))}", _share(k, len(v), 0.70))]


def E7(R):
    """Groups A and B where the condition fails: the procedure with the check against the procedure."""
    v = sub(R, FAILS, "AB")
    return [_twice(v, "F3", "F"), _ratio(v, "F3", "F", 0.85), _ratio(v, "F3", "F", 0.85, "elast_rms")]


def E8(R):
    """Group C where the condition fails: the cost of the fallback."""
    return [_ratio(sub(R, FAILS, "C"), "F3", "cf", 1.10)]


def E9(R):
    """Where the condition fails, a formula of the procedure farther than 0.2 is rarely reported, in each cell."""
    out = []
    for c in FAILS:
        v = sub(R, (c,))
        k = sum(r["reported"] and r["E"]["sel"]["error"] > WITHIN for r in v)
        out.append((f"{c}: a formula farther than 0.2 reported in <= 10%: {pct(k, len(v))}", _share(k, len(v), 0.10, False)))
    return out


def E10(R):
    """Laws near the class (base and noisy): no loss against the spline, and few formulas farther than 0.2."""
    out = []
    for delta in (0.10, 0.25):
        v = [r for r in sub(R, ("base", "noisy"), "N") if abs(r.get("delta", -1) - delta) < 1e-9]
        k = sum(r["reported"] and r["E"]["sel"]["error"] > WITHIN for r in v)
        out += [_ratio(v, "F3", "cf", 1.05, what=f"delta {delta:g}: "),
                (f"delta {delta:g}: a formula farther than 0.2 reported in <= 15%: {pct(k, len(v))}", _share(k, len(v), 0.15, False))]
    return out


def E11(R):
    """Coverage of the bootstrap of the formula where it is reported and the condition holds."""
    out = []
    for g, least in (("A", 0.88), ("B", 0.78)):
        k, n = coverage([r for r in sub(R, HOLDS, g) if r["reported"]], "B")
        out.append((f"group {g}, reported: intervals that cover in >= {100 * least:g}%: {pct(k, n)}", _share(k, n, least)))
    return out


def E12(R):
    """Coverage of the spline's interval with less smoothing (SPLINE_CI) where no formula is reported and the condition holds."""
    k, n = coverage([r for r in sub(R, HOLDS) if not r["reported"]], SPLINE_CI)
    return [(f"no formula, all groups: the spline's intervals ({SPLINE_CI}) cover in >= 85%: {pct(k, n)}", _share(k, n, 0.85))]


def E13(R):
    """The sample split (base and noisy, group A): coverage when a formula is reported, and the formula against the spline on
    the same half."""
    v = sub(R, SPLIT_CELLS, "A")
    k, n = coverage([r for r in v if r["H_reported"]], "H")
    return [(f"reported: intervals that cover in >= 85%: {pct(k, n)}", _share(k, n, 0.85)), _closer(v, "H", "cf_half", 0.55)]


def E14(R):
    """Groups A and B where the condition holds: against textbook forms with the control function, and the average by BIC."""
    v = sub(R, HOLDS, "AB")
    k, m, n = closer(v, "F_bma", "F")
    return [_twice(v, "F3", "tl"), _twice(v, "F3", "cd"),
            (f"{dict(NAMES)['F_bma']} closer than the {dict(NAMES)['F']} in {k}, farther in {m}: closer > farther", None if not n else k > m)]


EXPECTATIONS = (E1, E2, E3, E4, E5, E6, E7, E8, E9, E10, E11, E12, E13, E14)


# ------------------------------------------------------------------ the report

NAMES = (("F3", "procedure with the check"), ("F", "procedure"), ("sel", "its formula, verdict ignored"), ("L", "procedure, lists only"), ("cf", "control-function spline"),
         ("P", "GMM selection"), ("sieve", "sieve"), ("pen", "penalized sieve"), ("kiv", "kernel IV"), ("rkhs", "RKHS minimax"), ("adaptive", "adaptive sieve"),
         ("translog", "translog 2SLS"), ("loglin", "Cobb-Douglas 2SLS"), ("tl", "translog, control function"), ("cd", "Cobb-Douglas, control function"),
         ("T", "procedure, templates only"), ("bma", "average by BIC"), ("naive", "formula ignoring endogeneity"), ("x2", "extended control function"),
         ("R2", "distance rule"), ("oracle", "true form, control function"),
         ("H", "procedure, sample split"), ("cf_half", "spline on half the sample"), ("F_bma", "procedure, average by BIC where reported"), ("cf_u1", "spline, J one step up"), ("cf_u2", "spline, J two steps up"),
         ("F_mdl", "procedure, penalty on the structure"), ("F3_bma", "procedure with the check, average by BIC as fallback"))
fmt, pct = P37.fmt, P37.pct


def blocks(R) -> list[tuple[str, list[dict]]]:
    out = [(f"group {g}, condition holds", sub(R, HOLDS, g)) for g in GROUPS]
    out += [(f"group {g}, condition fails", sub(R, FAILS, g)) for g in GROUPS]
    out += [(f"group {g}, {c}", sub(R, (c,), g)) for c in CELLS for g in GROUPS]
    out += [(f"group {g}, d = {d}, condition holds", sub(R, HOLDS, g, (d,))) for g in GROUPS for d in DS]
    return [(n, v) for n, v in out if v]


def tables(R) -> list[str]:
    Bk = blocks(R)
    L = ["## The verdicts", "", "| samples of | samples | formula reported | within 0.2 | check rejects (5%) | fallback to P |", "|" + "---|" * 6]
    for n, v in Bk:
        rep = [r for r in v if r["reported"]]
        L.append(f"| {n} | {len(v)} | {pct(len(rep), len(v))} | {pct(sum(r['E']['sel']['error'] <= WITHIN for r in rep), len(rep))} | "
                 f"{pct(sum(r['sj_p'] < 0.05 for r in v), len(v))} | {pct(sum(r['fallback'] for r in v), len(v))} |")
    for metric, label in (("error", "function error"), ("elast_rms", "elasticity error, RMS over the interior points")):
        L += ["", f"## Median {label}", "", "| samples of | " + " | ".join(x for _, x in NAMES) + " |", "|" + "---|" * (len(NAMES) + 1)]
        L += [f"| {n} | " + " | ".join(fmt(med(v, e, metric)) for e, _ in NAMES) + " |" for n, v in Bk]
    L += ["", "## F3 closer / farther than F and than P (function error)", "", "| samples of | than F | than P | than the spline |", "|---|---|---|---|"]
    L += [f"| {n} | " + " | ".join("{} / {}".format(*closer(v, "F3", e)[:2]) for e in ("F", "P", "cf")) + " |" for n, v in Bk]
    L += ["", "## The sample split (cells base and noisy): H's verdicts, and H closer / farther than the spline on the same half and than F",
          "", "| samples of | samples | H reports a formula | within 0.2 | than the spline on the half | than F (whole sample) |", "|---|---|---|---|---|---|"]
    for n, v in Bk:
        v = [r for r in v if r["cell"] in SPLIT_CELLS and r.get("H_reported") is not None]
        if v:
            rep = [r for r in v if r["H_reported"]]
            L.append(f"| {n} | {len(v)} | {pct(len(rep), len(v))} | {pct(sum((r['E']['H'].get('error') or INF) <= WITHIN for r in rep), len(rep))} | "
                     + " | ".join("{} / {}".format(*closer(v, "H", e)[:2]) for e in ("cf_half", "F")) + " |")
    L += ["", "## Coverage of nominal 95% intervals for the elasticity at the median point", "",
          "| samples of | bootstrap of the formula, reported | spline's bootstrap, where no formula | either, as reported | sample split, reported |", "|---|---|---|---|---|"]
    for n, v in Bk:
        rep, no = [r for r in v if r["reported"]], [r for r in v if not r["reported"]]
        both = [x for r in rep if r.get("hit_B") for x in r["hit_B"]["med"]] + [x for r in no if r.get("hit_S") for x in r["hit_S"]["med"]]
        L.append(f"| {n} | {pct(*coverage(rep, 'B'))} | {pct(*coverage(no, 'S'))} | {pct(sum(both), len(both))} | {pct(*coverage([r for r in v if r['H_reported']], 'H'))} |")
    L += ["", "## Coverage of the bootstrap of the reported formula: the median point, the average over the interior, the quartile points", "",
          "| samples of | median point | interior average | 25th percentiles | 75th percentiles |", "|---|---|---|---|---|"]
    for n, v in Bk:
        rep = [r for r in v if r["reported"]]
        qs = [[x for r in rep if r.get("hit_Q") and k in r["hit_Q"] for x in r["hit_Q"][k]] for k in ("q25", "q75")]
        L.append(f"| {n} | {pct(*coverage(rep, 'B'))} | {pct(*coverage(rep, 'B', 'avg'))} | " + " | ".join(pct(sum(h), len(h)) for h in qs) + " |")
    return L


def analysis(trial: bool) -> None:
    od, R, n = P26.out_dir(trial), load(trial), len(units(trial))
    mark = " — TRIAL seeds, not evidence" if trial else ""
    state = f"{len(R)} of the {n} samples of the {'trial' if trial else 'design'} have all their records" + ("." if len(R) == n else "; **the records are incomplete**.")
    X = [f"# Phase 38: the expectations{mark}", "", f"Scored by `experiments/phase38.py --part analysis{' --trial' if trial else ''}`. {state}", ""]
    for f in EXPECTATIONS:
        parts = f(R)
        met = None if any(ok is None for _, ok in parts) else all(ok for _, ok in parts)
        X += [f"## {f.__name__}: {'no verdict' if met is None else 'MET' if met else 'NOT MET'}"] + [f"- {t}: {'not scored' if ok is None else 'yes' if ok else 'no'}" for t, ok in parts] + [""]
    (od / "expectations.md").write_text("\n".join(X) + "\n", encoding="utf-8")
    S = [f"# Phase 38: the procedure with a check of its condition{mark}", "", f"Written by `experiments/phase38.py --part analysis`. {state} The expectations are in expectations.md; the tables below are not expectations.", ""] + tables(R)
    raw = {name: P29.read(od / f"{name}.jsonl") for name in STAGES}
    S += ["", "## Records", ""] + [f"- {name}: {len(v)} lines, {sum(STAGES[name] in r for r in v)} with an error" for name, v in raw.items()]
    S += [f"- samples in which the refit of the extras selected the formula of the record: {sum(r['same'] for r in R)} of {len(R)}", ""]
    (od / "summary.md").write_text("\n".join(S) + "\n", encoding="utf-8")
    print("\n".join(X))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", required=True, choices=["count", "check", "run", "analysis"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--trial", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "run":
        code = run_all(a.workers, a.limit, a.trial)
        sys.stdout.flush()
        os._exit(code)
    {"count": count, "check": check_draws, "analysis": analysis}[a.part](a.trial)
