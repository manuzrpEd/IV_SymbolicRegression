"""The use of the output on the Engel curve of food at home, ENIGH 2022: functionals across the accepted forms.

    python experiments/phase17_enigh.py --part search     # one plain search per composition stratum (PySR)
    python experiments/phase17_enigh.py --part analyse    # selection, report, functionals, bootstrap; no search
    python experiments/phase17_enigh.py --part report     # -> experiments/phase17/enigh_use.md
    (--only S0 c2k0 ... restricts the samples; --boot N sets the bootstrap replications; --redo recomputes)

Output: experiments/phase17/enigh_use.json (fronts, selections, sets, functionals, bootstrap, timings) and
enigh_use.md. Resumable: a finished search, analysis or bootstrap is kept; given the saved fronts everything after
the search is deterministic (fixed seeds).

SPECIFICATION. It was written after the earlier results of this application had been seen (the selections on all
households, the analysis by household size, the opposite curvature of the two selected formulas), so this is not a
pre-specified analysis. The question: the form of the Engel curve is not pinned down by the data; are the
economically relevant functionals pinned down across the forms that the data do not reject?

Share: food at home (`food_home`). Model as in phase10_enigh.py: share = f0(t) + u with t the log of quarterly
monetary expenditure in hundreds of pesos (the regressor x0 of every formula is t itself), instrument the log of the
household's wages and salaries, K about n^(1/3) spline instruments, everything clustered by primary sampling unit.

Samples. S0: the application's sample (nuclear households, head aged 25-55, positive wages and expenditure; 32,007).
Composition strata within it, by number of members (`tot_integ`) and of members under 18 (`menores`): couple without
children (2, 0), with one child (3, 1), with two (4, 2), with three (5, 3). A stratum with fewer than 1,500
households is dropped and the report says so.

Candidates: those of the method, the plain front and the eleven templates. For S0 the saved plain front of the
application (phase10/enigh.json, "food_home|all", as phase12_apps._enigh uses it); for each stratum one new plain
search with the settings of phase6_engel.searches (phase4.SEARCH, random_state 0; the distilled search of that
function is not run, its front is not a candidate of the method). The fronts are saved in the json.

Weightings. U: unweighted, as in the paper. W: with the survey's expansion factor (`factor`), normalized to mean
one in the sample, w_i. The weighted moments are g = B' diag(w) r / n for the same spline basis B of the
instrument. They are implemented without a change to src/ by a MomentCriterion whose matrix is
A_w = diag(sqrt(w)) U, with U an orthonormal basis of the columns of diag(sqrt(w)) B. Then A_w = diag(w) C with
C = diag(1/sqrt(w)) U, a basis of the column space of B with C' diag(w) C = I: A_w' r = C' diag(w) r are the
weighted moments in a basis that spans the same instrument space (an invertible linear map of B' diag(w) r, so
the moment conditions and every statistic that is invariant to such a map, J with a variance-based weight, AR and
S, are those of the weighted moments), and ||A_w' r||^2 = r' W B (B' W B)^{-1} B' W r is the weighted 2SLS
criterion, which is what the first step of fit_gmm and the sieve 2SLS of fit_sieve_iv minimize. The clustered
variance sums A_w,i r_i within sampling units, i.e. the weighted moment contributions. What assumes A'A = I in
src/: only `identification.first_stage` (its projection A A'), which feeds the reported first-stage F and nothing
else; under W the F returned by run_one is discarded and the weighted R-squared of the first stage is computed
here in the metric of w (with the same degrees-of-freedom formula, as a description). `pilot_weight` with
kind "robust" (the one used) does not use A'A. With w = 1 the construction is the unweighted criterion.
The search is unweighted (it does not use the instrument). The spline knots of B are unweighted quantiles.

For each sample and weighting:
 (1) phase6_engel.run_one itself, with sources ("plain", "templates"), clusters = sampling unit, seed 0. Under W
     the function `gmm_criterion` that run_one calls is replaced, for the duration of the call, by one that returns
     the weighted criterion; nothing else differs. The identification report that run_one computes is captured
     (and the S minimizer of every candidate, which the report does not keep) by wrapping the two functions for the
     duration of the call; the wrappers return what the originals return. The unweighted S0 run is compared with
     the saved one of phase12/apps_enigh.jsonl (same selected formula, same verdict).
 (2) the reduced-form check of the selected formula, symiv.reduced_form.control_function_deviation with defaults:
     an UNWEIGHTED computation under both weightings (under W it is applied to the formula selected with weights).
     The amended verdict withholds "concordant" when the deviation exceeds 0.10.
 (3) the formula confidence set: the selected formula if its S test does not reject it, and every other candidate
     whose S test does not reject; each at the constants that minimize its S statistic (the fit the report uses).
 (4) the functionals below for: the selected formula (constants of the selection step: pilot-weight GMM); every
     form of the set at its S minimizer (minimum and maximum over the set = range over the accepted forms; the
     selected form enters there at its own S minimizer); the Working-Leser form a + b t and the quadratic
     a + b t + c t^2 by two-step GMM with the same criterion (the fits of run_one's tests); the cross-validated
     sieve 2SLS curve (symiv.baselines.fit_sieve_iv, same criterion, seed 0); for S0 the formula that the pooled
     candidate set selected in the paper (phase12/apps_enigh.jsonl, field "old"; fitted unweighted, and under W
     only evaluated at the weighted quantiles).

Functionals. q25, q50, q75: quantiles of t in the sample (numpy's default under U; under W the weighted inverse
distribution function, the smallest t whose cumulative weight reaches the level).
 F1: f(q25), f(q50), f(q75).
 F2: f(q75) - f(q25).
 F3: the expenditure elasticity of food at home, 1 + f'(t)/f(t), at q50, q25 and q75; f' by a central difference
     with step 1e-4.
 F4: the sign of f''(q50) by a central second difference with step 0.05; "0" when |f''| < 1e-6.

Sampling uncertainty of the selected formula's functionals, CONDITIONAL ON ITS FORM: a cluster bootstrap over
sampling units (200 replications unless --boot says otherwise, generator seed 20261208 + a sample/weighting
offset). Each replication draws the sample's units with replacement, rebuilds the criterion (same K argument, the
weights renormalized, clusters = drawn units), computes the pilot weight on the replication, refits the constants
of the selected form (fit_gmm, n_starts = 2, start at the estimate) and recomputes the quantiles and F1-F3. The
2.5th and 97.5th percentiles are reported. They are not confidence intervals for the structural function: the
form was selected on the same data and may be wrong.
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
from contextlib import contextmanager  # noqa: E402
from dataclasses import replace  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
OUT = HERE / "phase17"
JSON = OUT / "enigh_use.json"
MD = OUT / "enigh_use.md"
SHARE = "food_home"
STRATA = {"c2k0": ("couple without children", 2, 0), "c3k1": ("couple with one child", 3, 1),
          "c4k2": ("couple with two children", 4, 2), "c5k3": ("couple with three children", 5, 3)}
LABEL = {"S0": "all households of the application's sample", **{k: v[0] for k, v in STRATA.items()}}
MIN_N = 1500
NEW = ("plain", "templates")
LEVELS = (0.25, 0.5, 0.75)
H1, H2, FLAT = 1e-4, 0.05, 1e-6
BOOT_SEED = 20261208
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}
FNAMES = ("share_q25", "share_q50", "share_q75", "diff_75_25", "elast_q25", "elast_q50", "elast_q75")


# ------------------------------------------------------------------ data and criteria

def samples() -> dict:
    import phase10_enigh as E

    d = E.load()
    out = {"S0": np.ones(len(d), bool)}
    for key, (_, members, minors) in STRATA.items():
        out[key] = ((d["tot_integ"] == members) & (d["menores"] == minors)).to_numpy()
    cols = dict(y=d[SHARE].to_numpy(float), X=d[["logexp"]].to_numpy(float), Z=d[["logwages"]].to_numpy(float),
                psu=d["upm"].to_numpy(), w=d["factor"].to_numpy(float))
    return {k: {c: v[m] for c, v in cols.items()} for k, m in out.items()}


def k_argument(n: int) -> int:
    from symiv.criteria.instruments import default_n_instruments

    return default_n_instruments(n)


def weighted_criterion(Z: np.ndarray, w: np.ndarray, K: int | None = None):
    """The unclustered criterion of the weighted moments (module docstring). w is normalized to mean one here."""
    from symiv.criteria import gmm_criterion
    from symiv.criteria.instruments import as_2d, orthonormalize, spline_basis

    base = gmm_criterion(Z, K)
    B = spline_basis(as_2d(Z), K or k_argument(len(Z)))
    sw = np.sqrt(w / w.mean())[:, None]
    A = sw * orthonormalize(sw * B)
    if A.shape[1] != base.K:
        raise RuntimeError(f"the weighted basis has {A.shape[1]} columns, the unweighted one {base.K}")
    return replace(base, A=A)


def criterion(s: dict, weighting: str, K: int | None = None):
    from symiv.criteria import clustered, gmm_criterion

    crit = gmm_criterion(s["Z"], K) if weighting == "U" else weighted_criterion(s["Z"], s["w"], K)
    return clustered(crit, s["psu"])


def quantiles(t: np.ndarray, w: np.ndarray | None) -> np.ndarray:
    if w is None:
        return np.quantile(t, LEVELS)
    order = np.argsort(t, kind="stable")
    cum = np.cumsum(w[order])
    return t[order][np.searchsorted(cum, np.array(LEVELS) * cum[-1], side="left")]


def weighted_first_stage(s: dict, crit) -> dict:
    """R-squared of log x0 on the instrument space in the metric of w; F by the formula of identification.first_stage."""
    w = s["w"] / s["w"].mean()
    x = np.log(s["X"][:, 0])
    xc = x - np.average(x, weights=w)
    C = crit.A / w[:, None]  # C' diag(w) C = I
    fitted = C @ (crit.A.T @ xc)
    r2 = float((w * fitted) @ fitted / ((w * xc) @ xc))
    n, K = crit.A.shape
    return dict(r2=r2, F=float((r2 / max(K - 1, 1)) / max((1 - r2) / max(n - K, 1), 1e-300)))


# ------------------------------------------------------------------ functionals

def functionals(f, q: np.ndarray) -> dict:
    """f: values at an array of t. Returns F1-F4 at the quantiles q = (q25, q50, q75)."""
    q = np.asarray(q, float)
    with np.errstate(all="ignore"):
        lev = np.asarray(f(q), float)
        d1 = (np.asarray(f(q + H1), float) - np.asarray(f(q - H1), float)) / (2 * H1)
        el = 1 + d1 / lev
        m = q[1:2]
        d2 = float((f(m + H2)[0] - 2 * f(m)[0] + f(m - H2)[0]) / H2 ** 2)
    sign = "0" if abs(d2) < FLAT else ("+" if d2 > 0 else "-")
    if not np.isfinite(d2):
        sign = "nan"
    return dict(share_q25=float(lev[0]), share_q50=float(lev[1]), share_q75=float(lev[2]), diff_75_25=float(lev[2] - lev[0]),
                elast_q25=float(el[0]), elast_q50=float(el[1]), elast_q75=float(el[2]), curvature_q50=d2, curvature_sign=sign)


def of_expr(expr: str):
    from symiv.expressions import parametrize

    form = parametrize(expr, 1)
    return lambda t: form(np.asarray(t, float)[:, None])


def of_form(form, theta):
    return lambda t: form(np.asarray(t, float)[:, None], theta)


def of_curve(curve):
    return lambda t: curve(np.asarray(t, float)[:, None])


# ------------------------------------------------------------------ storage

def load_json() -> dict:
    return json.loads(JSON.read_text(encoding="utf-8")) if JSON.exists() else {}


def save_json(res: dict) -> None:
    tmp = JSON.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    tmp.replace(JSON)


def stamp() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def sizes(data: dict) -> dict:
    return {k: dict(n=int(len(s["y"])), psus=int(len(np.unique(s["psu"]))), kept=bool(k == "S0" or len(s["y"]) >= MIN_N),
                    weight_min=float(s["w"].min()), weight_max_over_mean=float(s["w"].max() / s["w"].mean()))
            for k, s in data.items()}


# ------------------------------------------------------------------ part: search

def part_search(only: list[str] | None, redo: bool) -> None:
    from phase4 import SEARCH
    from symiv.search import pareto_front, plain_regressor

    data = samples()
    res = load_json()
    res["sizes"] = sizes(data)
    fronts = res.setdefault("fronts", {})
    if "S0" not in fronts:
        import phase10_enigh as E

        saved = json.loads((E.OUT_DIR / "enigh.json").read_text())[f"{SHARE}|all"]["searched"]
        fronts["S0"] = dict(plain=saved["plain"], plain_pick=saved["plain_pick"], origin="phase10/enigh.json, food_home|all (saved search)")
    save_json(res)
    for key in STRATA:
        if (only and key not in only) or not res["sizes"][key]["kept"] or (key in fronts and not redo):
            continue
        s = data[key]
        print(f"{stamp()} search {key}: n = {len(s['y'])}", flush=True)
        t0 = time.time()
        plain = plain_regressor(**SEARCH, random_state=0)
        plain.fit(s["X"], s["y"])
        exprs, _ = pareto_front(plain)
        fronts[key] = dict(plain=[str(e) for e in exprs], plain_pick=str(plain.sympy()), seconds=time.time() - t0,
                           origin="phase17_enigh.py --part search (phase4.SEARCH, random_state 0)")
        save_json(res)
        print(f"{stamp()} search {key}: {len(exprs)} formulas on the front, {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part: analyse

@contextmanager
def capture(holder: dict, crit_factory=None):
    """For the duration of a run_one call: keep its identification report and the S minimizers; under W, give it the
    weighted criterion. Everything is restored on exit."""
    import phase6_engel as P6
    import symiv.identification as I

    orig_report, orig_s, orig_crit = P6.identification_report, I.s_statistic, P6.gmm_criterion
    active = {"on": False}

    def s_recording(form, X, y, crit, theta0, *a, **k):
        out = orig_s(form, X, y, crit, theta0, *a, **k)
        if active["on"]:
            holder["s_calls"].append((form, float(out[0]), np.array(out[1], float)))
        return out

    def report_recording(*a, **k):
        holder["s_calls"] = []
        active["on"] = True
        try:
            holder["rep"] = orig_report(*a, **k)
        finally:
            active["on"] = False
        return holder["rep"]

    P6.identification_report, I.s_statistic = report_recording, s_recording
    if crit_factory is not None:
        P6.gmm_criterion = crit_factory
    try:
        yield
    finally:
        P6.identification_report, I.s_statistic, P6.gmm_criterion = orig_report, orig_s, orig_crit


def analyse_one(key: str, weighting: str, s: dict, front: dict) -> dict:
    from phase6_engel import run_one
    from symiv.baselines import fit_sieve_iv
    from symiv.expressions import parametrize
    from symiv.reduced_form import control_function_deviation

    t0 = time.time()
    y, X, Z, psu = s["y"], s["X"], s["Z"], s["psu"]
    w = None if weighting == "U" else s["w"] / s["w"].mean()
    searched = dict(plain=front["plain"], distill=[], plain_pick=front["plain_pick"], sieve_J=None)
    holder: dict = {}
    factory = None if weighting == "U" else (lambda Z_, K_=None: weighted_criterion(Z_, s["w"], K_))
    with capture(holder, factory):
        r = run_one(y, X, Z, seed=0, searched=searched, clusters=psu, sources=NEW)
    rep, calls = holder["rep"], holder["s_calls"]
    assert len(calls) == 1 + len(rep.candidates), "S calls and report candidates do not match"
    assert abs(calls[0][1] - rep.S_selected) < 1e-9
    crit = criterion(s, weighting)
    assert crit.K == r["K"]
    q = quantiles(X[:, 0], w)

    sel = r["selected"]["s05"]
    sel_form = parametrize(sel["expr"], 1)
    out = dict(sample=key, weighting=weighting, n=r["n"], K=r["K"], quantiles=q.tolist(),
               selected=dict(expr=sel["expr"], form=str(sel_form.form), sources=list(dict.fromkeys(sel["sources"])), p=sel["p"],
                             functionals=functionals(of_expr(sel["expr"]), q)),
               verdict=r["verdict"], S_selected=r["S_selected"], critical=r["critical"], n_in_set_others=r["n_in_set"],
               n_candidates=r["n_candidates"], max_distance=r["max_distance"], reasons=r["reasons"],
               ar_intervals=r["ar_intervals"], ar_bounded=r["ar_bounded"],
               first_stage_F=r["first_stage_F"] if weighting == "U" else None,
               first_stage_weighted=None if weighting == "U" else weighted_first_stage(s, crit))

    # (2) the reduced-form check: unweighted under both weightings
    c = control_function_deviation(sel_form, X, y, Z)
    out["check"] = dict(dev=c["dev"], stat=c["stat"], df=c["df"], computation="unweighted")
    out["amended_verdict"] = ("withheld (deviation above 0.10)" if r["verdict"] == "identified" and c["dev"] > 0.10
                              else VERDICT[r["verdict"]])

    # (3) the formula confidence set, each member at its S minimizer
    members = []
    form0, S0, th0 = calls[0]
    if S0 <= rep.critical:
        members.append(dict(role="selected", candidate=sel["expr"], S=S0, fitted=str(form0.expr(th0)), form=str(form0.form), distance=0.0,
                            functionals=functionals(of_form(form0, th0), q)))
    for (form, S, th), ch in zip(calls[1:], rep.candidates):
        assert S == ch.S or abs(S - ch.S) < 1e-9
        if ch.in_set:
            members.append(dict(role="candidate", candidate=ch.expr, S=S, fitted=str(form.expr(th)), form=str(form.form),
                                distance=ch.distance, functionals=functionals(of_form(form, th), q)))
    out["set"] = members
    out["set_range"] = ({name: [min(m["functionals"][name] for m in members), max(m["functionals"][name] for m in members)] for name in FNAMES}
                        | {"curvature_signs": sorted({m["functionals"]["curvature_sign"] for m in members})}) if members else None
    out["candidates"] = [dict(expr=ch.expr, S=ch.S, in_set=ch.in_set, distance=ch.distance) for ch in rep.candidates]

    # (4) the comparison estimators
    est = {}
    for name in ("wl", "quad"):
        t = r["tests"][name]
        est[name] = dict(expr=t["expr"], S=t["S"], rejected=t["rejected"], functionals=functionals(of_expr(t["expr"]), q))
    curve = fit_sieve_iv(X, y, crit)
    est["sieve"] = dict(J=int(curve.J), functionals=functionals(of_curve(curve), q))
    out["estimators"] = est
    out["seconds"] = time.time() - t0
    return out


def bootstrap_one(key: str, weighting: str, s: dict, a: dict, B: int, offset: int) -> dict:
    from symiv import selection
    from symiv.criteria import clustered, gmm_criterion
    from symiv.expressions import parametrize
    from symiv.gmm import fit_gmm, pilot_weight

    t0 = time.time()
    y, X, Z, psu, wt = s["y"], s["X"], s["Z"], s["psu"], s["w"]
    form = parametrize(a["selected"]["expr"], 1)
    theta0 = np.asarray(form.values, float)
    _, codes = np.unique(psu, return_inverse=True)
    order = np.argsort(codes, kind="stable")
    bounds = np.searchsorted(codes[order], np.arange(codes.max() + 2))
    groups = [order[bounds[g]:bounds[g + 1]] for g in range(codes.max() + 1)]
    G, K_arg = len(groups), k_argument(len(y))
    rng = np.random.default_rng(BOOT_SEED + offset)
    draws, failed = [], 0
    for b in range(B):
        pick = rng.integers(0, G, G)
        idx = np.concatenate([groups[g] for g in pick])
        labels = np.repeat(np.arange(G), [len(groups[g]) for g in pick])
        yb, Xb, Zb = y[idx], X[idx], Z[idx]
        try:
            if weighting == "U":
                crit, wb = clustered(gmm_criterion(Zb, K_arg), labels), None
            else:
                wb = wt[idx] / wt[idx].mean()
                crit = clustered(weighted_criterion(Zb, wt[idx], K_arg), labels)
            W = pilot_weight(Xb, yb, crit, kind=selection.WEIGHT)
            fit = fit_gmm(form, Xb, yb, crit, n_starts=2, weight=W, theta0=theta0)
            if not np.isfinite(fit.J):
                raise FloatingPointError("J not finite")
            f = functionals(of_form(form, fit.theta), quantiles(Xb[:, 0], wb))
            draws.append([f[name] for name in FNAMES] + fit.theta.tolist())
        except Exception as exc:  # a replication that cannot be fitted is counted, not replaced
            failed += 1
            print(f"{stamp()}   bootstrap {key} {weighting} replication {b} failed: {type(exc).__name__}: {exc}", flush=True)
        if b + 1 == 5:
            print(f"{stamp()}   bootstrap {key} {weighting}: 5 replications in {time.time() - t0:.0f} s, "
                  f"{B} would take about {(time.time() - t0) / 5 * B / 60:.1f} min", flush=True)
    D = np.array(draws, float)
    F = D[:, :len(FNAMES)]
    ok = np.all(np.isfinite(F), axis=1)
    return dict(B=B, failed=failed, nonfinite=int((~ok).sum()), seed=BOOT_SEED + offset, form=str(form.form),
                interval={name: [float(np.quantile(F[ok, j], 0.025)), float(np.quantile(F[ok, j], 0.975))] for j, name in enumerate(FNAMES)},
                sd={name: float(F[ok, j].std(ddof=1)) for j, name in enumerate(FNAMES)},
                mean={name: float(F[ok, j].mean()) for j, name in enumerate(FNAMES)},
                draws=D.tolist(), columns=list(FNAMES) + [f"theta{j}" for j in range(len(theta0))], seconds=time.time() - t0)


def verify_s0(a: dict) -> dict:
    """The unweighted S0 run against the saved selection of the method (phase12/apps_enigh.jsonl, food_home|all, "new")."""
    from phase12_apps import same_formula

    row = next(r for r in (json.loads(l) for l in (HERE / "phase12" / "apps_enigh.jsonl").open(encoding="utf-8")) if r["key"] == f"{SHARE}|all")
    new, old = row["new"], row["old"]
    return dict(saved_expr=new["expr"], saved_verdict=new["verdict"], expr=a["selected"]["expr"], verdict=a["verdict"],
                same_formula=bool(same_formula(new["expr"], a["selected"]["expr"])), same_verdict=bool(new["verdict"] == a["verdict"]),
                S_abs_diff=abs(new["S"] - a["S_selected"]), same_n_in_set=bool(new["n_in_set"] == a["n_in_set_others"]),
                same_n_candidates=bool(new["n_candidates"] == a["n_candidates"]),
                wl_S_abs_diff=abs(new["tests"]["wl"]["S"] - a["estimators"]["wl"]["S"]),
                quad_S_abs_diff=abs(new["tests"]["quad"]["S"] - a["estimators"]["quad"]["S"]),
                pooled_expr=old["expr"], pooled_verdict=old["verdict"])


def part_analyse(only: list[str] | None, redo: bool, B: int, skip_boot: bool) -> None:
    data = samples()
    res = load_json()
    res["sizes"] = sizes(data)
    fronts = res.get("fronts", {})
    analysis, boots = res.setdefault("analysis", {}), res.setdefault("bootstrap", {})
    keys = [k for k in data if res["sizes"][k]["kept"] and (not only or k in only)]
    for i, key in enumerate(k for k in data):
        if key not in keys:
            continue
        if key not in fronts:
            print(f"{stamp()} {key}: no front saved; run --part search first", flush=True)
            continue
        for j, weighting in enumerate(("U", "W")):
            cell = f"{key}|{weighting}"
            if cell not in analysis or redo:
                print(f"{stamp()} analyse {cell}", flush=True)
                a = analyse_one(key, weighting, data[key], fronts[key])
                if key == "S0":
                    pooled = verify_s0(a) if weighting == "U" else res["verification"]
                    if weighting == "U":
                        res["verification"] = pooled
                    a["estimators"]["pooled"] = dict(expr=pooled["pooled_expr"], fit="unweighted (the paper's)",
                                                     functionals=functionals(of_expr(pooled["pooled_expr"]), np.array(a["quantiles"])))
                analysis[cell] = a
                save_json(res)
                print(f"{stamp()} analyse {cell}: {VERDICT[a['verdict']]}, {len(a['set'])} in the set, dev {a['check']['dev']:.3f}, "
                      f"{a['seconds']:.0f} s  {a['selected']['expr'][:80]}", flush=True)
            if skip_boot:
                continue
            if cell not in boots or redo or boots[cell]["form"] != analysis[cell]["selected"]["form"]:
                boots[cell] = bootstrap_one(key, weighting, data[key], analysis[cell], B, 10 * i + j)
                save_json(res)
                print(f"{stamp()} bootstrap {cell}: {boots[cell]['B'] - boots[cell]['failed']} of {B} replications, {boots[cell]['seconds']:.0f} s", flush=True)


# ------------------------------------------------------------------ part: report

def part_report() -> None:
    res = load_json()
    analysis, boots, sz = res.get("analysis", {}), res.get("bootstrap", {}), res["sizes"]
    L: list[str] = []
    w = L.append
    f3 = lambda v: "nan" if v is None or not np.isfinite(v) else f"{v:.3f}"  # noqa: E731
    w("# Food at home on ENIGH 2022: functionals of the Engel curve across the accepted forms\n")
    w("Written by `experiments/phase17_enigh.py`, whose docstring is the specification. The analysis was specified after the earlier "
      "results of the application had been seen; it is not pre-specified. t is log quarterly monetary expenditure (hundreds of pesos); "
      "the instrument is log household wages; tests and weights are clustered by primary sampling unit. U: unweighted. W: the survey's "
      "expansion factor in the moments, the quantiles and the bootstrap (the search and the reduced-form check are unweighted).\n")
    w("## Samples\n")
    w("| Sample | Households | Sampling units | Used | Largest weight / mean weight |")
    w("|---|---|---|---|---|")
    for k, v in sz.items():
        w(f"| {k}: {LABEL[k]} | {v['n']} | {v['psus']} | {'yes' if v['kept'] else f'no (fewer than {MIN_N})'} | {v['weight_max_over_mean']:.1f} |")
    w("")
    ver = res.get("verification")
    if ver:
        w(f"Reproduction of the saved selection (S0, unweighted, against `phase12/apps_enigh.jsonl`): same formula {ver['same_formula']}, "
          f"same verdict {ver['same_verdict']}, |difference in S of the selection| {ver['S_abs_diff']:.2g}, same number of candidates "
          f"{ver['same_n_candidates']} and of other candidates in the set {ver['same_n_in_set']}; |difference in S| of the Working–Leser form "
          f"{ver['wl_S_abs_diff']:.2g}, of the quadratic {ver['quad_S_abs_diff']:.2g}.\n")

    w("## Selection, verdict and set\n")
    w("| Sample | Weighting | n | K | Selected formula (source) | S (critical) | Verdict | Forms in the set | Check deviation (unweighted) | Verdict after the check | "
      "Working–Leser S | Quadratic S | Sieve J |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    cells = [c for k in sz for c in (f"{k}|U", f"{k}|W") if c in analysis]
    import sympy as sp

    short = lambda e: f"`{sp.sympify(e).evalf(4)}`"  # noqa: E731
    for c in cells:
        a = analysis[c]
        e = a["estimators"]
        rej = lambda t: f"{t['S']:.1f}" + (" (rejected)" if t["rejected"] else "")  # noqa: E731
        w(f"| {a['sample']} | {a['weighting']} | {a['n']} | {a['K']} | {short(a['selected']['expr'])} ({'+'.join(a['selected']['sources'])}) | "
          f"{a['S_selected']:.1f} ({a['critical']:.1f}) | {VERDICT[a['verdict']]} | {len(a['set'])} of {a['n_candidates'] + 1} | {a['check']['dev']:.3f} | "
          f"{a['amended_verdict']} | {rej(e['wl'])} | {rej(e['quad'])} | {e['sieve']['J']} |")
    w("")
    w("\"Forms in the set\" counts the selected formula when its S test does not reject it. The forms of each set, at the constants that "
      "minimize their S statistics:\n")
    for c in cells:
        a = analysis[c]
        w(f"- {c}: " + ("; ".join(f"{short(m['fitted'])} (S {m['S']:.1f}" + (", selected form" if m['role'] == 'selected' else f", {m['distance']:.2f} sd away") + ")"
                                   for m in a["set"]) or "empty"))
    w("")

    w("## Functionals\n")
    w("Share at the 25th, 50th and 75th percentiles of expenditure (F1); the share at the 75th minus the share at the 25th (F2); the "
      "expenditure elasticity of food at home, 1 + f'/f, at the same percentiles (F3); the sign of f'' at the median (F4). Brackets: 2.5th and "
      "97.5th percentiles of a cluster bootstrap that refits the constants of the selected form. They are conditional on that form and are "
      "not confidence intervals for the structural function. \"Accepted forms\": minimum to maximum over the forms of the set, each at its "
      "S minimizer. Working–Leser and quadratic: two-step GMM; \"(rejected)\" when the S test rejects the form.\n")
    for k in sz:
        if f"{k}|U" not in analysis and f"{k}|W" not in analysis:
            continue
        w(f"### {k}: {LABEL[k]} (n = {sz[k]['n']})\n")
        w("| Weighting | Estimator | Share p25 | Share p50 | Share p75 | p75 − p25 | Elasticity p25 | Elasticity p50 | Elasticity p75 | Sign of f'' at p50 |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for wt in ("U", "W"):
            c = f"{k}|{wt}"
            if c not in analysis:
                continue
            a = analysis[c]
            b = boots.get(c)
            fs = a["selected"]["functionals"]
            cell = lambda name: f3(fs[name]) + (f" [{f3(b['interval'][name][0])}, {f3(b['interval'][name][1])}]" if b else "")  # noqa: E731
            w(f"| {wt} | Selected formula" + (" (rejected by its S test)" if a["verdict"] == "rejected" else "") + " | "
              + " | ".join(cell(n) for n in FNAMES) + f" | {fs['curvature_sign']} |")
            if a["set_range"]:
                rg = a["set_range"]
                w(f"| {wt} | Accepted forms ({len(a['set'])}): range | " + " | ".join(f"{f3(rg[n][0])} to {f3(rg[n][1])}" for n in FNAMES)
                  + f" | {', '.join(rg['curvature_signs'])} |")
            else:
                w(f"| {wt} | Accepted forms (0) | – | – | – | – | – | – | – | – |")
            rows = [("pooled", "Pooled set's formula (unweighted fit)"), ("wl", "Working–Leser"), ("quad", "Quadratic"), ("sieve", "Sieve 2SLS")]
            for name, label in rows:
                if name not in a["estimators"]:
                    continue
                e = a["estimators"][name]
                tag = " (rejected)" if e.get("rejected") else ""
                w(f"| {wt} | {label}{tag} | " + " | ".join(f3(e["functionals"][n]) for n in FNAMES) + f" | {e['functionals']['curvature_sign']} |")
        qs = "; ".join(f"{wt}: " + ", ".join(f"{v:.3f}" for v in analysis[f'{k}|{wt}']['quantiles']) for wt in ("U", "W") if f"{k}|{wt}" in analysis)
        nb = "; ".join(f"{wt}: {boots[f'{k}|{wt}']['B'] - boots[f'{k}|{wt}']['failed']} of {boots[f'{k}|{wt}']['B']}" for wt in ("U", "W") if f"{k}|{wt}" in boots)
        w(f"\nQuantiles of t (25th, 50th, 75th): {qs}. Bootstrap replications used: {nb or 'none'}.\n")

    # ---- summary: counts and extremes computed from the tables above
    w("## Summary\n")
    point = lambda a: {"selected": a["selected"]["functionals"]} | {n: e["functionals"] for n, e in a["estimators"].items()}  # noqa: E731
    spread = {c: {n: max(p[n] for p in point(analysis[c]).values()) - min(p[n] for p in point(analysis[c]).values()) for n in FNAMES} for c in cells}
    w("Spread (maximum minus minimum) across the point estimators of a cell (selected formula, Working–Leser, quadratic, sieve, and for S0 the "
      "pooled set's formula), the width of the range over the accepted forms, and the width of the selected formula's conditional interval:\n")
    w("| Sample | Weighting | Share p50: spread | accepted forms | interval | p75 − p25: spread | accepted forms | interval | Elasticity p50: spread | accepted forms | interval | "
      "Signs of f'' at p50: selected / accepted forms / Working–Leser / quadratic / sieve" + " / pooled" * 0 + " |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in cells:
        a = analysis[c]
        b = boots.get(c)
        parts = []
        for n in ("share_q50", "diff_75_25", "elast_q50"):
            rg = a["set_range"]
            parts += [f3(spread[c][n]), f3(rg[n][1] - rg[n][0]) if rg else "–", f3(b["interval"][n][1] - b["interval"][n][0]) if b else "–"]
        signs = [a["selected"]["functionals"]["curvature_sign"], ", ".join(a["set_range"]["curvature_signs"]) if a["set_range"] else "–"] + \
                [a["estimators"][n]["functionals"]["curvature_sign"] for n in ("wl", "quad", "sieve")]
        if "pooled" in a["estimators"]:
            signs.append("pooled " + a["estimators"]["pooled"]["functionals"]["curvature_sign"])
        w(f"| {a['sample']} | {a['weighting']} | " + " | ".join(parts) + " | " + " / ".join(signs) + " |")
    w("")
    if cells:
        top = lambda n: max(cells, key=lambda c: spread[c][n])  # noqa: E731
        w(f"- Across point estimators, the largest spread of the share at the median is {f3(spread[top('share_q50')]['share_q50'])} ({top('share_q50')}), of the "
          f"difference p75 − p25 {f3(spread[top('diff_75_25')]['diff_75_25'])} ({top('diff_75_25')}), of the elasticity at the median "
          f"{f3(spread[top('elast_q50')]['elast_q50'])} ({top('elast_q50')}), at the 25th percentile {f3(spread[top('elast_q25')]['elast_q25'])} ({top('elast_q25')}) "
          f"and at the 75th {f3(spread[top('elast_q75')]['elast_q75'])} ({top('elast_q75')}).")
        differ = [c for c in cells if len({p["curvature_sign"] for p in point(analysis[c]).values() if p["curvature_sign"] != "0"}) > 1]
        w(f"- The sign of f'' at the median differs among the point estimators whose f'' is not zero in {len(differ)} of {len(cells)} cells"
          + (f" ({', '.join(differ)})" if differ else "") + "; the Working–Leser form has f'' = 0 by construction.")
        multi = [c for c in cells if len(analysis[c]["set"]) > 1]
        w(f"- The set has more than one form in {len(multi)} of {len(cells)} cells" + (f" ({', '.join(multi)})" if multi else "")
          + "; where it has one form or none, the range over the accepted forms carries no information about agreement across forms.")
        if multi:
            widest = max(multi, key=lambda c: analysis[c]["set_range"]["elast_q50"][1] - analysis[c]["set_range"]["elast_q50"][0])
            rg = analysis[widest]["set_range"]
            mixed = [c for c in multi if len([s for s in analysis[c]["set_range"]["curvature_signs"] if s != "0"]) > 1]
            w(f"- Among those, the widest range of the elasticity at the median over the accepted forms is {f3(rg['elast_q50'][0])} to {f3(rg['elast_q50'][1])} "
              f"({widest}); accepted forms with both signs of f'' at the median occur in {len(mixed)} cells" + (f" ({', '.join(mixed)})" if mixed else "") + ".")
        inside = {n: [0, 0] for n in ("share_q50", "diff_75_25", "elast_q50")}
        for c in cells:
            if c not in boots:
                continue
            for n in inside:
                lo, hi = boots[c]["interval"][n]
                for name, e in analysis[c]["estimators"].items():
                    inside[n][1] += 1
                    inside[n][0] += lo <= e["functionals"][n] <= hi
        if any(v[1] for v in inside.values()):
            w("- Comparison estimates (Working–Leser, quadratic, sieve, pooled) that fall inside the selected formula's conditional interval: "
              + "; ".join(f"{lab} {inside[n][0]} of {inside[n][1]}" for n, lab in (("share_q50", "share at the median"), ("diff_75_25", "p75 − p25"), ("elast_q50", "elasticity at the median"))) + ".")
        pairs = [k for k in sz if f"{k}|U" in analysis and f"{k}|W" in analysis]
        if pairs:
            same = [k for k in pairs if analysis[f"{k}|U"]["selected"]["form"] == analysis[f"{k}|W"]["selected"]["form"]]
            dv = {n: max(pairs, key=lambda k: abs(analysis[f"{k}|W"]["selected"]["functionals"][n] - analysis[f"{k}|U"]["selected"]["functionals"][n])) for n in ("share_q50", "elast_q50")}
            dif = lambda n: analysis[f"{dv[n]}|W"]["selected"]["functionals"][n] - analysis[f"{dv[n]}|U"]["selected"]["functionals"][n]  # noqa: E731
            vsame = [k for k in pairs if analysis[f"{k}|U"]["verdict"] == analysis[f"{k}|W"]["verdict"]]
            w(f"- Weighting: the selected form is the same under U and W in {len(same)} of {len(pairs)} samples and the verdict in {len(vsame)}; the largest "
              f"weighted-minus-unweighted difference of the selected formula's share at the median is {dif('share_q50'):+.3f} ({dv['share_q50']}) and of its "
              f"elasticity at the median {dif('elast_q50'):+.3f} ({dv['elast_q50']}); each is evaluated at the quantiles of its own weighting.")
        for wt in ("U", "W"):
            st = [k for k in STRATA if f"{k}|{wt}" in analysis]
            if st:
                el = {k: analysis[f"{k}|{wt}"]["selected"]["functionals"]["elast_q50"] for k in st}
                sh = {k: analysis[f"{k}|{wt}"]["selected"]["functionals"]["share_q50"] for k in st}
                sv = {k: analysis[f"{k}|{wt}"]["estimators"]["sieve"]["functionals"]["elast_q50"] for k in st}
                s0 = analysis.get(f"S0|{wt}")
                w(f"- Strata ({wt}): the selected formula's elasticity at the stratum's median is " + ", ".join(f"{f3(el[k])} ({k})" for k in st)
                  + "; its share there " + ", ".join(f"{f3(sh[k])} ({k})" for k in st) + "; the sieve's elasticity " + ", ".join(f"{f3(sv[k])} ({k})" for k in st)
                  + (f"; on S0 the selected formula gives {f3(s0['selected']['functionals']['elast_q50'])} and {f3(s0['selected']['functionals']['share_q50'])}" if s0 else "") + ".")
        v = [f"{c}: {VERDICT[analysis[c]['verdict']]}, deviation {analysis[c]['check']['dev']:.3f}" for c in cells]
        w("- Verdicts and check deviations: " + "; ".join(v) + ".")
        rejs = {n: [c for c in cells if analysis[c]["estimators"][n]["rejected"]] for n in ("wl", "quad")}
        w(f"- The S test rejects the Working–Leser form in {len(rejs['wl'])} of {len(cells)} cells" + (f" ({', '.join(rejs['wl'])})" if rejs['wl'] else "")
          + f" and the quadratic in {len(rejs['quad'])}" + (f" ({', '.join(rejs['quad'])})" if rejs['quad'] else "") + ".")
    w("")
    w("## Timings\n")
    for k, fr in res.get("fronts", {}).items():
        if "seconds" in fr:
            w(f"- search {k}: {fr['seconds']:.0f} s ({len(fr['plain'])} formulas on the front)")
    for c in cells:
        w(f"- {c}: analysis {analysis[c]['seconds']:.0f} s" + (f", bootstrap {boots[c]['seconds']:.0f} s ({boots[c]['B']} replications)" if c in boots else ""))
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["search", "analyse", "report"])
    parser.add_argument("--only", nargs="+", default=None, choices=["S0", *STRATA])
    parser.add_argument("--boot", type=int, default=200)
    parser.add_argument("--no-boot", action="store_true")
    parser.add_argument("--redo", action="store_true")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(exist_ok=True)
    if args.part == "search":
        part_search(args.only, args.redo)
    elif args.part == "analyse":
        part_analyse(args.only, args.redo, args.boot, args.no_boot)
    else:
        part_report()


if __name__ == "__main__":
    main()
