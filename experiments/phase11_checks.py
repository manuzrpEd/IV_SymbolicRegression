"""Phase 11: checks of the two applications of Phase 10 asked for by a referee. Re-analysis and plots only: no PySR search.

    python experiments/phase11_checks.py --part figure      # paper/figures/enigh_food.pdf (+ PNG copies in experiments/phase11/)
    python experiments/phase11_checks.py --part critical    # chi-squared K against chi-squared K - p critical values
    python experiments/phase11_checks.py --part holdout     # the hold-out test with the estimation error of the constants
    python experiments/phase11_checks.py --part bic         # the selection with ln(number of clusters) in the BIC term
    python experiments/phase11_checks.py --part optimizer   # the S statistic against the number of starts (food at home, all)
    python experiments/phase11_checks.py --part report      # -> experiments/phase11/checks.md, checks.json

Each part writes experiments/phase11/parts/<part>.json; `report` merges them. `bic` writes bic_enigh and bic_oj; `bic_verdicts` adds the whole identification report
for the ENIGH runs whose selection changes and `bic_ar` the Anderson-Rubin intervals of the new selection's constants;
`optimizer_set` recomputes the formula confidence set of part 5. Inputs: data/enigh2022.csv,
data/orangejuice_yx.csv, and the saved results experiments/phase10/enigh.json, enigh_holdout.json, runs.jsonl.

1. figure. The share of food at home against log expenditure on the full ENIGH sample: binned means of the data (the
   conditional mean, which is not the structural curve when expenditure is endogenous), the sieve-2SLS curve the method
   distils from (`symiv.baselines.fit_sieve_iv` with the application's instruments), the Working-Leser and quadratic
   forms as fitted by the application's GMM, the formula selected on the full sample and the formula selected on the
   first half of the sampling units. Lower panel: each curve minus the Working-Leser line. A second figure does the
   same for the two subsamples.

2. critical. Every S test of Phase 10 compares the infimum of the Anderson-Rubin statistic over the p constants of a
   form with the chi-squared K critical value. Under strong identification the infimum is chi-squared K - p. The part
   lists both critical values and the decisions for the selected formula, the Working-Leser form and the quadratic in
   the 24 ENIGH runs, for the S test of the selection on the first half of the hold-out exercise, and for the selected
   formula and the two benchmark forms of the 22 orange-juice runs.

3. holdout. The hold-out check evaluates the moments of half B at constants estimated on half A and compares
   g_B' Omega_B^{-1} g_B with chi-squared K, ignoring the estimation error. With independent halves the variance of
   g_B(theta_A) is Omega_B + G_B V_A G_B', with G_B the Jacobian of the moments of half B in the constants and V_A the
   cluster-robust sandwich variance of theta_A on half A (the weight is the one each estimate was computed with: the
   pilot weight for the selected formula, the efficient weight for the two textbook forms). In the units of the code,
   g = A'r with A an orthonormal basis, so the factors of n are inside g, G and V. The Jacobian of f in the constants is
   taken by central differences observation by observation (the derivative of a max in its arguments exists except at
   the kink, a set of households of measure zero), with a step proportional to each constant; a second Jacobian, from
   SymPy's derivative of the formula (an indicator for a max), is reported as a check.

4. bic. The scoring loop of `phase6_engel.run_one` is repeated on the saved searches (it is not changed: the loop is
   copied here because `run_one` does not return the candidates), and the selection is redone with ln(number of
   clusters) in place of ln(n) in J - (K - p) ln(n) + 0.5 nodes ln(10). Where the selection changes, the S test of the
   new selection is computed (`bic`), and the whole identification report with `bic_verdicts`. For orange juice the search fronts were not saved (runs.jsonl keeps the
   selection and three runners-up), so the selection is redone on a restricted pool: the saved selection, the three
   runners-up, plain PySR's pick, the library path and the templates.

5. optimizer. The S statistic of the selected formula, the Working-Leser form and the quadratic on the full sample, food
   at home, with 1, 3 (the default), 16 and 64 starts of `symiv.identification.s_statistic`, and with 16 starts drawn
   five times wider and twice the Nelder-Mead budget. `optimizer_set` recomputes the formula confidence set with the
   default (2 starts per candidate); `optimizer_set --runs 64` and `--runs 16` redo with 64 starts the candidates the
   default rejects with S up to 1.05 times the critical value, and with 16 starts those between 1.05 and 1.25 times; the
   candidates rejected by more are not redone, to bound the cost.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import minimize
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).parent))
import phase10_enigh as E  # noqa: E402
import phase10_oj as OJ  # noqa: E402
from phase4_analysis import N_SYMBOLS, nodes  # noqa: E402
from phase6_engel import FORMS  # noqa: E402

from symiv import selection  # noqa: E402
from symiv.baselines import fit_sieve_iv  # noqa: E402
from symiv.baselines.library_iv import library_path_candidates  # noqa: E402
from symiv.criteria import clustered, gmm_criterion  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.gmm import fit_gmm, pilot_weight  # noqa: E402
from symiv.identification import ar_statistic, identification_report, s_statistic  # noqa: E402
from symiv.selection import n_nodes, score  # noqa: E402
from symiv.templates import TEMPLATES, template_candidates  # noqa: E402

HERE = Path(__file__).parent
OUT_DIR = HERE / "phase11"
PARTS_DIR = OUT_DIR / "parts"
FIG_DIR = HERE.parent / "paper" / "figures"
P10 = HERE / "phase10"
LEVEL = 0.95
RUNS: list[str] | None = None  # --runs
SHARE_LABEL = {"food_home": "food at home", "food_away": "food away", "clothing": "clothing", "energy": "energy",
               "public_transport": "public transport", "vehicle_fuel": "vehicle fuel", "communications": "communications",
               "leisure": "leisure"}
SUB_LABEL = {"all": "all", "nokids": "no members under 18", "kids": "with members under 18"}
FORM_LABEL = {"selected": "selected", "wl": "Working–Leser", "quad": "quadratic"}


def save(part: str, obj) -> None:
    PARTS_DIR.mkdir(parents=True, exist_ok=True)
    (PARTS_DIR / f"{part}.json").write_text(json.dumps(obj, indent=1, default=float), encoding="utf-8")


def enigh():
    d = E.load()
    return d, d[["logexp"]].to_numpy(float), d[["logwages"]].to_numpy(float), d["upm"].to_numpy()


def enigh_masks(d) -> dict:
    kids = d["menores"].to_numpy()
    return {"all": np.ones(len(d), bool), "nokids": kids == 0, "kids": kids > 0}


def enigh_saved() -> dict:
    return json.loads((P10 / "enigh.json").read_text())


def holdout_saved() -> dict:
    return json.loads((P10 / "enigh_holdout.json").read_text())


def holdout_split(d, seed: int = 0) -> np.ndarray:
    """The split of `phase10_enigh.holdout`: True for the households of the first half of the sampling units."""
    psus = np.unique(d["upm"].to_numpy())
    first = set(np.random.default_rng(seed).permutation(psus)[: len(psus) // 2])
    return d["upm"].isin(first).to_numpy()


# ------------------------------------------------------------------ 1. figure

THEME = dict(surface="#fcfcfb", ink="#0b0b0b", ink2="#52514e", muted="#898781", grid="#e1e0d9",
             series=["#2a78d6", "#eb6834", "#1baf7a", "#eda100"])  # the light theme of phase4_report.py


def _axes_style(ax, t=THEME):
    ax.set_facecolor(t["surface"])
    ax.grid(True, color=t["grid"], linewidth=1, linestyle="-")
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(t["grid"])
    ax.tick_params(colors=t["muted"], labelcolor=t["ink2"], labelsize=9)


def binned(x: np.ndarray, y: np.ndarray, bins: int = 40):
    """Means of x and y within quantile bins of x."""
    order = np.argsort(x, kind="stable")
    groups = np.array_split(order, bins)
    return np.array([x[g].mean() for g in groups]), np.array([y[g].mean() for g in groups])


def _curve(expr: str):
    f = parametrize(expr, 1)
    return lambda x: f(np.asarray(x, dtype=float)[:, None])


PURPLE = "#8a5cd6"


def method_selection(key: str) -> str | None:
    """The formula selected for an ENIGH run with the candidates of the method (plain front and templates), if
    `phase12_apps.py` has been run."""
    path = HERE / "phase12" / "apps_enigh.jsonl"
    if not path.exists():
        return None
    for line in path.read_text(encoding="utf-8").splitlines():
        rec = json.loads(line)
        if rec.get("key") == key:
            return rec["new"]["expr"]
    return None


def part_figure() -> None:
    import matplotlib

    matplotlib.use("Agg")
    matplotlib.rcParams["pdf.fonttype"] = 42
    import matplotlib.pyplot as plt

    t = THEME
    blue, orange, green, yellow = t["series"]
    d, X, Z, psu = enigh()
    masks = enigh_masks(d)
    saved, hold = enigh_saved(), holdout_saved()
    y = d["food_home"].to_numpy(float)
    x = X[:, 0]
    info: dict = {}

    def pesos_axis(ax):
        sec = ax.secondary_xaxis("top")
        ticks = [10_000, 20_000, 50_000, 100_000, 200_000]
        sec.set_xticks([np.log(v / 100.0) for v in ticks])
        sec.set_xticklabels([f"{v // 1000}k" for v in ticks])
        sec.tick_params(colors=t["muted"], labelcolor=t["ink2"], labelsize=9)
        sec.spines["top"].set_visible(False)
        sec.set_xlabel("Quarterly monetary expenditure (pesos)", color=t["ink2"], fontsize=9.5)

    def legend(ax, **kw):
        leg = ax.legend(frameon=True, facecolor=t["surface"], edgecolor=t["grid"], framealpha=1.0, fancybox=False, fontsize=8.5, handlelength=2.6, **kw)
        for txt in leg.get_texts():
            txt.set_color(t["ink2"])

    # ---- main figure: full sample
    r = saved["food_home|all"]
    crit = clustered(gmm_criterion(Z), psu)
    sieve = fit_sieve_iv(X, y, crit)
    lo, hi = np.quantile(x, [0.01, 0.99])
    grid = np.linspace(lo, hi, 400)
    wl = _curve(r["tests"]["wl"]["expr"])
    curves = [
        ("sieve", f"Sieve 2SLS ({sieve.J} splines), the distillation target", lambda g: sieve(g[:, None]), dict(color=t["ink"], linewidth=1.3, linestyle=(0, (4, 2)))),
        ("wl", "Working–Leser, GMM", wl, dict(color=orange, linewidth=1.8)),
        ("quad", "Quadratic in log expenditure, GMM", _curve(r["tests"]["quad"]["expr"]), dict(color=yellow, linewidth=1.8)),
        ("selected", "Selected from the four-source pool, full sample", _curve(r["selected"]["s05"]["expr"]), dict(color=blue, linewidth=2.4)),
        ("first_half", "Selected on the first half of the sampling units", _curve(hold["food_home"]["selected"]), dict(color=green, linewidth=1.8, linestyle=(0, (6, 1.5, 1.5, 1.5)))),
    ]
    method = method_selection("food_home|all")  # the selection with the plain front and the templates (phase12_apps.py)
    if method:
        curves.append(("method", "Selected by the method (plain front and templates), full sample", _curve(method), dict(color=PURPLE, linewidth=2.0, linestyle=(0, (1, 1.2)))))
    bx, by = binned(x, y, 40)
    fig, (ax, ax2, ax3) = plt.subplots(3, 1, figsize=(7.5, 7.4), sharex=True, facecolor=t["surface"],
                                       gridspec_kw=dict(height_ratios=[3.2, 2.2, 0.9], hspace=0.09))
    for a in (ax, ax2, ax3):
        _axes_style(a)
    scatter_kw = dict(s=26, facecolors="none", edgecolors=t["muted"], linewidths=1.2, zorder=2)
    ax.scatter(bx, by, label="Data: means in 40 quantile bins\n(conditional mean, not the structural curve)", **scatter_kw)
    ax2.scatter(bx, by - wl(bx), **scatter_kw)
    for z, (key, label, f, style) in enumerate(curves):
        ax.plot(grid, f(grid), label=label, zorder=3 + z, solid_capstyle="round", **style)
        if key != "wl":
            ax2.plot(grid, f(grid) - wl(grid), zorder=3 + z, solid_capstyle="round", **style)
        info[key] = dict(label=label, at_p01_p10_p50_p90_p99=[float(v) for v in f(np.quantile(x, [0.01, 0.1, 0.5, 0.9, 0.99]))])
    ax2.axhline(0, color=orange, linewidth=1.8, zorder=2)
    ax.set_ylabel("Share of food at home", color=t["ink2"], fontsize=9.5)
    ax2.set_ylabel("Minus the Working–Leser line", color=t["ink2"], fontsize=9.5)
    xlim = (min(lo, bx.min()) - 0.02 * (hi - lo), max(hi, bx.max()) + 0.02 * (hi - lo))  # the end bins lie outside p1-p99
    ax.set_xlim(*xlim)
    ax.set_ylim(0.0, 0.68)
    legend(ax, loc="lower left", borderaxespad=0.3)
    pesos_axis(ax)
    ax3.hist(x[(x >= lo) & (x <= hi)], bins=70, color=t["muted"], alpha=0.55, edgecolor=t["surface"], linewidth=0.4)
    ax3.set_yticks([])
    ax3.grid(False)
    ax3.set_ylabel("Households", color=t["ink2"], fontsize=9.5)
    ax3.set_xlabel("Log of quarterly monetary expenditure (hundreds of pesos), 1st to 99th percentile", color=t["ink2"], fontsize=9.5)
    fig.align_ylabels([ax, ax2, ax3])
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(exist_ok=True)
    fig.savefig(FIG_DIR / "enigh_food.pdf", bbox_inches="tight", facecolor=t["surface"])
    fig.savefig(OUT_DIR / "enigh_food.png", dpi=150, bbox_inches="tight", facecolor=t["surface"])
    plt.close(fig)
    sd = float(np.std(_curve(r["selected"]["s05"]["expr"])(x)))
    info["max_abs_difference_from_selected_p01_p99"] = {
        key: float(np.max(np.abs(f(grid) - curves[3][2](grid)))) for key, _, f, _ in curves if key != "selected"}
    info["binned_minus_selected_range"] = [float(np.min(by - curves[3][2](bx))), float(np.max(by - curves[3][2](bx)))]
    info["sd_selected_over_sample"] = sd
    info["range"] = [float(lo), float(hi)]
    info["sieve_J"] = int(sieve.J)

    # ---- second figure: the two subsamples
    fig, axes = plt.subplots(2, 2, figsize=(7.5, 5.6), sharex=True, sharey="row", facecolor=t["surface"],
                             gridspec_kw=dict(height_ratios=[3, 2], hspace=0.1, wspace=0.06))
    full = _curve(r["selected"]["s05"]["expr"])
    for j, sub in enumerate(("nokids", "kids")):
        m = masks[sub]
        rs = saved[f"food_home|{sub}"]
        xs, ys = x[m], y[m]
        crit_s = clustered(gmm_criterion(Z[m]), psu[m])
        sieve_s = fit_sieve_iv(X[m], ys, crit_s)
        wl_s = _curve(rs["tests"]["wl"]["expr"])
        sub_curves = [
            (f"Sieve 2SLS ({sieve_s.J} splines)", lambda g, s=sieve_s: s(g[:, None]), dict(color=t["ink"], linewidth=1.3, linestyle=(0, (4, 2)))),
            ("Working–Leser, GMM", wl_s, dict(color=orange, linewidth=1.8)),
            ("Selected on this subsample", _curve(rs["selected"]["s05"]["expr"]), dict(color=blue, linewidth=2.4)),
            ("Selected on the full sample", full, dict(color=green, linewidth=1.5, linestyle=(0, (6, 1.5, 1.5, 1.5)))),
        ]
        bxs, bys = binned(xs, ys, 40)
        top, bottom = axes[0, j], axes[1, j]
        _axes_style(top)
        _axes_style(bottom)
        top.scatter(bxs, bys, label="Data: means in 40 quantile bins", **scatter_kw)
        bottom.scatter(bxs, bys - wl_s(bxs), **scatter_kw)
        for z, (label, f, style) in enumerate(sub_curves):
            top.plot(grid, f(grid), label=label, zorder=3 + z, **style)
            if z != 1:
                bottom.plot(grid, f(grid) - wl_s(grid), zorder=3 + z, **style)
        bottom.axhline(0, color=orange, linewidth=1.8, zorder=2)
        top.set_title(f"{SUB_LABEL[sub].capitalize()} (n = {int(m.sum()):,})", color=t["ink"], fontsize=10.5, loc="left")
        bottom.set_xlabel("Log of quarterly monetary expenditure", color=t["ink2"], fontsize=9.5)
        top.set_xlim(*xlim)
        info[f"subsample_{sub}"] = dict(selected=rs["selected"]["s05"]["expr"], wl=rs["tests"]["wl"]["expr"], sieve_J=int(sieve_s.J))
    axes[0, 0].set_ylabel("Share of food at home", color=t["ink2"], fontsize=9.5)
    axes[1, 0].set_ylabel("Minus Working–Leser", color=t["ink2"], fontsize=9.5)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    labels = [lab.split(" (")[0] if lab.startswith("Sieve") else lab for lab in labels]
    leg = fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=8.5, handlelength=2.6, bbox_to_anchor=(0.5, 1.03))
    for txt in leg.get_texts():
        txt.set_color(t["ink2"])
    fig.align_ylabels(axes[:, 0])
    fig.savefig(FIG_DIR / "enigh_food_subsamples.pdf", bbox_inches="tight", facecolor=t["surface"])
    fig.savefig(OUT_DIR / "enigh_food_subsamples.png", dpi=150, bbox_inches="tight", facecolor=t["surface"])
    plt.close(fig)
    save("figure", info)
    print(json.dumps(info, indent=1))


# ------------------------------------------------------------------ 2. critical values

def _row(where: str, form: str, K: int, p: int, S: float) -> dict:
    cK, cKp = float(chi2.ppf(LEVEL, K)), float(chi2.ppf(LEVEL, K - p)) if K > p else float("nan")
    rej_K, rej_Kp = bool(S > cK), bool(S > cKp)
    return dict(where=where, form=form, K=K, p=p, S=float(S), critical_K=cK, critical_K_minus_p=cKp, rejected_K=rej_K,
                rejected_K_minus_p=rej_Kp, differs=rej_K != rej_Kp, p_value_K=float(chi2.sf(S, K)),
                p_value_K_minus_p=float(chi2.sf(S, K - p)) if K > p else float("nan"))


def part_critical() -> None:
    out = dict(enigh=[], holdout_first_half=[], holdout_second_half=[], oj=[], oj_independence=[])
    saved = enigh_saved()
    for sub in E.SUBSAMPLES:
        for share in E.SHARES:
            r = saved[f"{share}|{sub}"]
            where = f"{share}|{sub}"
            p_sel = parametrize(r["selected"]["s05"]["expr"], 1).n_constants
            assert p_sel == r["selected"]["s05"]["p"]
            out["enigh"].append(_row(where, "selected", r["K"], p_sel, r["S_selected"]) | dict(verdict=r["verdict"]))
            for key, (_, e) in FORMS.items():
                out["enigh"].append(_row(where, key, r["K"], parametrize(e, 1).n_constants, r["tests"][key]["S"]))
    for share, o in holdout_saved().items():
        p_sel = parametrize(o["selected"], 1).n_constants
        out["holdout_first_half"].append(_row(share, "selected", o["K"], p_sel, o["S_fit"]) | dict(verdict=o["verdict"]))
        # The tests on the second half take no infimum: the constants are fixed at the first-half estimates, so K is the
        # number of degrees of freedom of the statistic as computed (its estimation error is the subject of part 3).
        for key in ("selected", "wl", "quad"):
            S = o["AR_test"] if key == "selected" else o[key]["AR_test"]
            out["holdout_second_half"].append(dict(where=share, form=key, K=o["K"], S=float(S), critical_K=float(o["critical"]),
                                                   rejected_K=bool(S > o["critical"])))
    for r in OJ.read():
        where = f"{OJ.BRANDS[r['brand']]}|{r['spec']}"
        dg = r["diagnostic"]
        out["oj"].append(_row(where, "selected", r["K"], r["selected_p"], dg["S_selected"]) | dict(verdict=dg["verdict"]))
        for name, e in OJ.BENCHMARKS.items():
            out["oj"].append(_row(where, name, r["K"], parametrize(e, 1).n_constants, r["benchmarks"][name]["S"]))
    if OJ.INDEPENDENCE.exists():
        saved_oj = {(r["brand"], r["spec"]): r for r in OJ.read()}
        for line in OJ.INDEPENDENCE.read_text().splitlines():
            q = json.loads(line)
            for name, S in q["S"].items():
                p = saved_oj[(q["brand"], q["spec"])]["selected_p"] if name == "selected" else 2
                out["oj_independence"].append(_row(f"{OJ.BRANDS[q['brand']]}|{q['spec']}", name, q["K"], p, S))
    save("critical", out)
    for k, rows in out.items():
        diff = [r for r in rows if r.get("differs")]
        print(f"{k}: {len(rows)} tests, {len(diff)} decisions differ")
        for r in diff:
            print(f"   {r['where']:40s} {r['form']:20s} K={r['K']} p={r['p']} S={r['S']:.1f}  c_K={r['critical_K']:.1f}  c_K-p={r['critical_K_minus_p']:.1f}")


# ------------------------------------------------------------------ 3. hold-out with the estimation error

def _max_constants(form) -> list[int]:
    """Indices of the constants that appear inside a max or a min."""
    inside = set()
    for m in form.form.atoms(sp.Max, sp.Min):
        inside |= m.free_symbols
    return [j for j, c in enumerate(form.params) if c in inside]


def _fd_jacobian(form, X, theta, rel: float = 1e-6) -> np.ndarray:
    """df/d theta at every observation by central differences, with a step proportional to each constant (the step of
    `symiv.identification._jacobian` is 1e-6 in absolute terms, too coarse for a constant of the order of 1e-3)."""
    D = np.empty((len(X), len(theta)))
    for j in range(len(theta)):
        h = rel * abs(theta[j]) if theta[j] != 0 else rel
        e = np.zeros(len(theta))
        e[j] = h
        D[:, j] = (form(X, theta + e) - form(X, theta - e)) / (2 * h)
    return D


def _analytic_jacobian(form, X, theta) -> np.ndarray | None:
    """df/d theta from SymPy's derivative (the derivative of a max is an indicator), as a check of the differences."""
    try:
        cols = []
        for c in form.params:
            fn = sp.lambdify(form.variables + form.params, sp.diff(form.form, c), modules="numpy")
            with np.errstate(all="ignore"):
                cols.append(np.broadcast_to(np.asarray(fn(*X.T, *theta), dtype=float), (len(X),)))
        D = np.column_stack(cols)
        return D if np.all(np.isfinite(D)) else None
    except Exception:
        return None


def _sandwich(G: np.ndarray, Pi: np.ndarray, Omega: np.ndarray):
    """Variance of the minimizer of g' Pi g: (G'Pi G)^{-1} G'Pi Omega Pi G (G'Pi G)^{-1}, on the constants the moments
    depend on (a constant with a zero column of G is left out: it has no effect on the moments of either half)."""
    p = G.shape[1]
    B = G.T @ Pi @ G
    dB = np.diag(B).copy()
    active = dB > 1e-12 * dB.max()
    s = np.zeros(p)
    s[active] = 1.0 / np.sqrt(dB[active])
    Bs = (B * s[:, None]) * s[None, :]
    idx = np.flatnonzero(active)
    w = np.linalg.eigvalsh(Bs[np.ix_(idx, idx)])
    Binv_s = np.zeros((p, p))
    Binv_s[np.ix_(idx, idx)] = np.linalg.pinv(Bs[np.ix_(idx, idx)], rcond=1e-10, hermitian=True)
    Binv = (Binv_s * s[:, None]) * s[None, :]
    V = Binv @ (G.T @ Pi @ Omega @ Pi @ G) @ Binv
    return V, dict(active=[bool(v) for v in active], condition_scaled=float(w.max() / max(w.min(), 1e-300)),
                   rank=int((w > 1e-10 * w.max()).sum()))


def part_holdout() -> None:
    d, X, Z, psu = enigh()
    a = holdout_split(d)
    b = ~a
    crit_a, crit_b = clustered(gmm_criterion(Z[a]), psu[a]), clustered(gmm_criterion(Z[b]), psu[b])
    saved = holdout_saved()
    K = crit_b.K
    critical = float(chi2.ppf(LEVEL, K))
    out = dict(n_fit=int(a.sum()), n_test=int(b.sum()), clusters_fit=int(len(np.unique(psu[a]))), clusters_test=int(len(np.unique(psu[b]))),
               K=K, critical=critical, rows=[])
    for share in E.SHARES:
        o = saved[share]
        assert (o["n_fit"], o["n_test"], o["K"]) == (out["n_fit"], out["n_test"], K), "the split is not the saved one"
        y = d[share].to_numpy(float)
        W = pilot_weight(X[a], y[a], crit_a, kind=selection.WEIGHT)
        Pi_pilot = W.T @ W
        for key in ("selected", "wl", "quad"):
            expr = o["selected"] if key == "selected" else o[key]["expr"]
            saved_stat = o["AR_test"] if key == "selected" else o[key]["AR_test"]
            form = parametrize(expr, 1)
            th = form.values
            rA, rB = y[a] - form(X[a], th), y[b] - form(X[b], th)
            gA, gB = crit_a.moments(rA), crit_b.moments(rB)
            OmA, OmB = crit_a.variance(rA), crit_b.variance(rB)
            GA, GB = crit_a.A.T @ _fd_jacobian(form, X[a], th), crit_b.A.T @ _fd_jacobian(form, X[b], th)
            DA2, DB2 = _analytic_jacobian(form, X[a], th), _analytic_jacobian(form, X[b], th)
            analytic = DA2 is not None and DB2 is not None
            GA2, GB2 = (crit_a.A.T @ DA2, crit_b.A.T @ DB2) if analytic else (GA, GB)
            fA, fB = form(X[a], th), form(X[b], th)
            # The weight each estimate was computed with: the pilot weight for the selection (run_one), the efficient
            # weight for the textbook forms (two-step GMM; the weight is evaluated here at the final estimate).
            Pi = Pi_pilot if key == "selected" else np.linalg.pinv(OmA, hermitian=True)
            V, diag = _sandwich(GA, Pi, OmA)
            V2, _ = _sandwich(GA2, Pi, OmA)
            unc = float(gB @ np.linalg.solve(OmB, gB))
            extra = GB @ V @ GB.T
            cor = float(gB @ np.linalg.solve(OmB + extra, gB))
            cor2 = float(gB @ np.linalg.solve(OmB + GB2 @ V2 @ GB2.T, gB))
            foc = GA.T @ Pi @ gA / np.sqrt(np.clip(np.diag(GA.T @ Pi @ GA), 1e-300, None))
            scale = lambda G: np.sqrt(np.clip((G**2).sum(0), 1e-300, None))  # noqa: E731
            row = dict(share=share, form=key, expr=expr, p=form.n_constants, theta=th.tolist(), se_A=np.sqrt(np.clip(np.diag(V), 0, None)).tolist(),
                       constants_in_max=[str(form.params[j]) + f" = {th[j]:.4g}" for j in _max_constants(form)],
                       at_bound=[bool(abs(v) > 10 - 1e-6) for v in th],
                       uncorrected=unc, saved=float(saved_stat), corrected=cor, corrected_analytic_jacobian=cor2 if analytic else None,
                       fitted_range_first_half=[float(fA.min()), float(fA.max())], fitted_range_second_half=[float(fB.min()), float(fB.max())],
                       share_range=[float(y.min()), float(y.max())],
                       rejected_uncorrected=bool(unc > critical), rejected_corrected=bool(cor > critical),
                       p_uncorrected=float(chi2.sf(unc, K)), p_corrected=float(chi2.sf(cor, K)),
                       trace_ratio=float(np.trace(np.linalg.solve(OmB, extra)) / K),
                       jacobian_check=float(np.max(np.abs(GA - GA2) / scale(GA)[None, :])), first_order_condition=[float(v) for v in foc],
                       sandwich=diag)
            out["rows"].append(row)
            print(f"{share:18s} {key:9s} p={row['p']} uncorrected {unc:6.1f} (saved {saved_stat:6.1f})  corrected {cor:6.1f} "
                  f"(analytic Jacobian {cor2:6.1f})  critical {critical:.1f}  max|foc| {np.max(np.abs(foc)):.2g}  "
                  f"Jacobian check {row['jacobian_check']:.2g}  fitted on B in [{fB.min():.2f}, {fB.max():.2f}]  max: {row['constants_in_max']}", flush=True)
            save("holdout", out)


# ------------------------------------------------------------------ 4. BIC with the number of clusters

def score_candidates(y, X, Z, clusters, searched: dict):
    """The scoring loop of `phase6_engel.run_one` (unchanged), returning every candidate with its J, p and nodes."""
    crit = clustered(gmm_criterion(Z), clusters)
    sources = {"plain": searched["plain"], "distill": searched["distill"],
               "library": library_path_candidates(X, y, crit), "templates": template_candidates()}
    W = pilot_weight(X, y, crit, kind=selection.WEIGHT) if selection.WEIGHT else None
    scored: dict[str, dict] = {}
    for src, exprs in sources.items():
        for e in exprs:
            form = parametrize(e, 1)
            k = str(form.form)
            if k in scored:
                scored[k]["sources"].append(src)
                continue
            fit = fit_gmm(form, X, y, crit, n_starts=2, weight=W)
            if not np.isfinite(fit.J):
                continue
            scored[k] = dict(expr=str(form.expr(fit.theta)), form=k, p=form.n_constants, nodes=nodes(form.expr()), J=float(fit.J),
                             df=int(fit.df), sources=[src])
    return list(scored.values()), crit


def rescore(cands: list[dict], n: int, n_clusters: int) -> None:
    kappa_s = np.log(N_SYMBOLS["default"] + 1)
    for c in cands:
        c["s05_n"] = c["J"] - c["df"] * np.log(n) + 0.5 * c["nodes"] * kappa_s
        c["s05_clusters"] = c["J"] - c["df"] * np.log(n_clusters) + 0.5 * c["nodes"] * kappa_s


def pick(cands: list[dict], rule: str) -> dict:
    return min(cands, key=lambda c: (c[rule], c["p"], c["nodes"]))


def _same_formula(e1: str, e2: str) -> bool:
    f1, f2 = parametrize(e1, 1), parametrize(e2, 1)
    return str(f1.form) == str(f2.form) and bool(np.allclose(f1.values, f2.values, rtol=1e-6, atol=1e-9))


def selection_s_test(expr: str, X, y, crit) -> tuple[float, float]:
    """The S test of a selected formula as `identification_report` computes it (two-step fit, envelope, capped weight,
    3 starts), without the rest of the report."""
    form = parametrize(expr, 1)
    fit = fit_gmm(form, X, y, crit, seed=0)
    f_hat = form(X, fit.theta)
    floor = 1e-8 * float(np.std(y))
    r = np.abs(y - f_hat if np.all(np.isfinite(f_hat)) else y - y.mean())
    cap = max(max(5.0, float(np.sqrt(2 * np.log(len(y))))) * max(1.4826 * float(np.median(r)), floor), float(np.quantile(r, 0.995)))
    S, _ = s_statistic(form, X, y, crit, fit.theta, seed=0, envelope=3.0 * float(np.max(np.abs(y))), cap=cap)
    return float(S), float(chi2.ppf(LEVEL, crit.K))


def bic_enigh(only: set | None = None, full_verdicts: bool = False, prior: list | None = None, name: str = "bic_enigh") -> list[dict]:
    """`only`: the runs to do (default all). `full_verdicts`: also the whole identification report of a new selection
    (the S tests of every candidate: several minutes a run); otherwise only the S test of the new selection."""
    d, X, Z, psu = enigh()
    masks = enigh_masks(d)
    saved = enigh_saved()
    rows = []
    for sub in E.SUBSAMPLES:
        for share in E.SHARES:
            if only is not None and f"{share}|{sub}" not in only:
                continue
            t0 = time.time()
            m = masks[sub]
            r = saved[f"{share}|{sub}"]
            y = d[share].to_numpy(float)[m]
            cands, crit = score_candidates(y, X[m], Z[m], psu[m], r["searched"])
            n, G = int(m.sum()), int(len(np.unique(psu[m])))
            rescore(cands, n, G)
            by_n, by_g = pick(cands, "s05_n"), pick(cands, "s05_clusters")
            ranked = sorted(cands, key=lambda c: c["s05_n"])
            row = dict(share=share, sub=sub, n=n, clusters=G, K=crit.K, ln_n=float(np.log(n)), ln_clusters=float(np.log(G)), n_candidates=len(cands),
                       saved_selected=r["selected"]["s05"]["expr"], pick_n=by_n["expr"], pick_clusters=by_g["expr"],
                       reproduces_saved=_same_formula(by_n["expr"], r["selected"]["s05"]["expr"]), changed=by_g["form"] != by_n["form"],
                       p_n=by_n["p"], p_clusters=by_g["p"], J_n=by_n["J"], J_clusters=by_g["J"],
                       margin_n=float(ranked[1]["s05_n"] - ranked[0]["s05_n"]), verdict_saved=r["verdict"], S_saved=r["S_selected"],
                       candidates=[{k: c[k] for k in ("expr", "p", "nodes", "J", "s05_n", "s05_clusters", "sources")} for c in ranked])
            if row["changed"]:
                S, critical = selection_s_test(by_g["expr"], X[m], y, crit)
                row.update(S_clusters=S, critical=critical, rejected_clusters=bool(S > critical), sources_clusters=by_g["sources"],
                           score_gain=float(by_n["s05_clusters"] - by_g["s05_clusters"]))
                if full_verdicts:
                    rep = identification_report(by_g["expr"], [c["expr"] for c in cands], X[m], y, crit, seed=0)
                    row.update(verdict_clusters=rep.verdict, n_in_set_clusters=len(rep.formula_set) - 1, n_candidates_clusters=len(rep.candidates),
                               max_distance_clusters=float(rep.max_distance), S_report=float(rep.S_selected))
            rows.append(row)
            save("bic_verdicts" if full_verdicts else name, (prior or []) + rows)
            print(f"enigh {share:18s} {sub:7s} n={n} G={G} reproduces={row['reproduces_saved']} changed={row['changed']} "
                  f"{row['verdict_saved']}" + (f" -> S = {row['S_clusters']:.1f} vs {row['critical']:.1f} {row.get('verdict_clusters', '')}: {by_g['expr'][:70]}" if row["changed"] else "")
                  + f"  {time.time() - t0:.0f}s", flush=True)
    return rows


def bic_oj() -> list[dict]:
    rows = []
    kappa = float(np.log(selection.N_OPERATORS + 1))
    for r in OJ.read():
        t0 = time.time()
        s = OJ.load(r["brand"], r["spec"])
        X, y, n = s["X"], s["y"], len(s["y"])
        G = int(len(np.unique(s["week"])))
        crit = OJ.criterion(s["log_cost"], s["D"], s["week"])
        W = pilot_weight(X, y, crit, kind=selection.WEIGHT)
        # The restricted pool: what the saved run kept of the search (its selection, its three runners-up, plain PySR's
        # pick) and the two generators that need no search. The saved selection goes first, with its constants as found.
        pool = [("selected", r["selected_form"])] + [("library", e) for e in library_path_candidates(X, y, crit)] \
            + [("templates", e) for e in TEMPLATES.values()] + [("plain_pick", r["plain_pick"])] + [("runner_up", c["expr"]) for c in r["runner_up"]]
        canon: dict[str, dict] = {}
        for src, e in pool:
            try:
                k = str(parametrize(e, 1).form)
            except Exception:
                continue
            if k in canon:
                canon[k]["sets"].append(src)
                continue
            cand = score(e, X, y, crit, n_starts=4, seed=0, weight=W, structure=selection.STRUCTURE)
            if not np.isfinite(cand.mmsc):
                continue
            canon[k] = dict(expr=str(e), fitted=str(cand.fitted_expr), form=k, p=cand.n_constants, nodes=n_nodes(e), J=float(cand.fit.J),
                            s05_n=float(cand.mmsc), s05_clusters=float(cand.fit.J - cand.fit.df * np.log(G) + cand.structure), sets=[src])
        cands = list(canon.values())
        by_n, by_g = pick(cands, "s05_n"), pick(cands, "s05_clusters")
        delta = float(np.log(n) - np.log(G))
        gap3 = float(r["runner_up"][-1]["score"]) if r["runner_up"] else float("nan")
        row = dict(brand=r["brand"], product=OJ.BRANDS[r["brand"]], spec=r["spec"], n=n, clusters=G, K=crit.K, n_candidates_saved=r["n_candidates"],
                   n_pool=len(cands), saved_selected=r["selected"], pick_n=by_n["fitted"], pick_clusters=by_g["fitted"],
                   reproduces_saved="selected" in by_n["sets"], changed=by_g["form"] != by_n["form"], p_n=by_n["p"], p_clusters=by_g["p"],
                   J_n=by_n["J"], J_clusters=by_g["J"], verdict_saved=r["diagnostic"]["verdict"], penalty_difference=delta,
                   third_runner_up_gap=gap3, extra_constants_needed=int(np.floor(gap3 / delta)) + 1 if np.isfinite(gap3) else None,
                   structure_per_node=0.5 * kappa)
        if row["changed"]:
            rep = identification_report(by_g["fitted"], [c["expr"] for c in cands], X, y, crit, seed=0)
            # With part of the candidates only: "rejected" does not depend on the candidates; "weakly identified" holds
            # for the full set as soon as it holds for a subset; "identified" on a subset is not a verdict.
            verdict = rep.verdict if rep.verdict != "identified" else "not determined (identified against the restricted pool)"
            row.update(verdict_clusters=verdict, S_clusters=float(rep.S_selected), critical=float(rep.critical), sets_clusters=by_g["sets"],
                       score_gain=float(by_n["s05_clusters"] - by_g["s05_clusters"]))
        rows.append(row)
        print(f"oj brand {r['brand']:2d} {r['spec']:5s} n={n} G={G} pool={len(cands)} reproduces={row['reproduces_saved']} changed={row['changed']}"
              + (f" -> {row['verdict_clusters']}: {by_g['fitted'][:70]}" if row["changed"] else "") + f"  {time.time() - t0:.0f}s", flush=True)
    return rows


def part_bic() -> None:
    """With --runs: only those ENIGH runs, written to bic_enigh_extra.json (to share the 24 runs between two processes;
    `report` merges the two files); `--runs oj`: only the orange-juice runs."""
    if RUNS == ["oj"]:
        save("bic_oj", bic_oj())
    elif RUNS:
        bic_enigh(only=set(RUNS), name="bic_enigh_extra")
    else:
        bic_enigh()
        save("bic_oj", bic_oj())


def part_bic_ar() -> None:
    """The Anderson-Rubin intervals of the constants of each new ENIGH selection, as `identification_report` computes them
    (they are what makes a selection with no distant alternative 'weakly identified'; `bic_verdicts` keeps the verdict only)."""
    from symiv.identification import ar_interval, wald_se

    done = {name: json.loads((PARTS_DIR / f"{name}.json").read_text(encoding="utf-8")) for name in ("bic_enigh", "bic_enigh_extra") if (PARTS_DIR / f"{name}.json").exists()}
    d, X_all, Z_all, psu_all = enigh()
    masks = enigh_masks(d)
    out = []
    for r in _bic_enigh_rows(done):
        if not r["changed"]:
            continue
        m = masks[r["sub"]]
        X, y = X_all[m], d[r["share"]].to_numpy(float)[m]
        crit = clustered(gmm_criterion(Z_all[m]), psu_all[m])
        form = parametrize(r["pick_clusters"], 1)
        fit = fit_gmm(form, X, y, crit, seed=0)
        f_hat = form(X, fit.theta)
        res = np.abs(y - f_hat)
        cap = max(max(5.0, float(np.sqrt(2 * np.log(len(y))))) * max(1.4826 * float(np.median(res)), 1e-8 * float(np.std(y))), float(np.quantile(res, 0.995)))
        restrict = dict(envelope=3.0 * float(np.max(np.abs(y))), cap=cap)
        se = wald_se(form, X, y, crit, fit.theta)
        S, theta_s = s_statistic(form, X, y, crit, fit.theta, seed=0, **restrict)
        row = dict(share=r["share"], sub=r["sub"], expr=r["pick_clusters"], S=float(S), theta=[float(v) for v in theta_s], se=[float(v) for v in se], intervals=[], bounded=[])
        for j in range(form.n_constants):
            step = float(se[j]) if np.isfinite(se[j]) and se[j] > 0 else 0.05 * max(1.0, abs(theta_s[j]))
            lo, hi, lb, hb = ar_interval(form, X, y, crit, theta_s, j, step, **restrict)
            row["intervals"].append([float(lo), float(hi)])
            row["bounded"].append([bool(lb), bool(hb)])
            print(f"{r['share']}|{r['sub']} constant {form.params[j]} = {theta_s[j]:.4g}: AR interval [{lo:.4g}, {hi:.4g}], bounded below {lb}, above {hb}", flush=True)
        out.append(row)
        save("bic_ar", out)


def _bic_enigh_rows(parts: dict) -> list[dict]:
    rows = {(r["share"], r["sub"]): r for name in ("bic_enigh", "bic_enigh_extra") for r in parts.get(name, [])}
    return [rows[(s, sub)] for sub in E.SUBSAMPLES for s in E.SHARES if (s, sub) in rows]


def part_bic_verdicts() -> None:
    """The whole identification report for the ENIGH runs whose selection changes (after `--part bic`)."""
    done = {name: json.loads((PARTS_DIR / f"{name}.json").read_text(encoding="utf-8")) for name in ("bic_enigh", "bic_enigh_extra") if (PARTS_DIR / f"{name}.json").exists()}
    changed = {f"{r['share']}|{r['sub']}" for r in _bic_enigh_rows(done) if r["changed"]}
    path = PARTS_DIR / "bic_verdicts.json"
    prior = json.loads(path.read_text(encoding="utf-8")) if path.exists() else []
    todo = (changed if RUNS is None else changed & set(RUNS)) - {f"{r['share']}|{r['sub']}" for r in prior}
    print(f"{len(changed)} runs with a new selection; doing {sorted(todo)}", flush=True)
    if todo:
        bic_enigh(only=todo, full_verdicts=True, prior=prior)


# ------------------------------------------------------------------ 5. optimizer sensitivity of the S statistic

def s_by_start(form, X, y, crit, theta0, n_starts: int, bound: float = 10.0, seed: int = 0, spread: float = 1.0, budget: int = 300, **restrict):
    """The loop of `symiv.identification.s_statistic`, returning the minimum reached from each start. The starts are
    nested (the first k of n starts are the starts of a run with k), so the statistic with k starts is the minimum of
    the first k values. `spread` multiplies the perturbations (10% of each constant plus 0.05) and `budget` is the
    number of evaluations per constant; 1 and 300 are `s_statistic`'s."""
    theta0 = np.asarray(theta0, dtype=float)
    p = len(theta0)
    rng = np.random.default_rng(seed)

    def obj(th):
        return ar_statistic(form, X, y, crit, np.clip(th, -bound, bound), **restrict)

    starts = [theta0] + [theta0 * (1 + 0.1 * spread * rng.standard_normal(p)) + 0.05 * spread * rng.standard_normal(p) for _ in range(n_starts - 1)]
    vals, thetas = [], []
    for s in starts:
        res = minimize(obj, np.clip(s, -bound, bound), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-6, maxfev=budget * p))
        vals.append(float(res.fun))
        thetas.append([float(v) for v in np.clip(res.x, -bound, bound)])
    return vals, thetas


def _optimizer_setup():
    d, X, Z, psu = enigh()
    saved = enigh_saved()["food_home|all"]
    y = d["food_home"].to_numpy(float)
    cands, crit = score_candidates(y, X, Z, psu, saved["searched"])
    envelope = 3 * float(np.max(np.abs(y)))
    floor = 1e-8 * float(np.std(y))
    cap_n = max(5.0, float(np.sqrt(2 * np.log(len(y)))))

    def cap_for(resid):  # as in symiv.identification.identification_report
        r = np.abs(resid)
        return max(cap_n * max(1.4826 * float(np.median(r)), floor), float(np.quantile(r, 0.995)))

    return X, y, crit, saved, cands, envelope, cap_for


def part_optimizer(starts=(1, 3, 16, 64), wide_starts: int = 16) -> None:
    X, y, crit, saved, _, envelope, cap_for = _optimizer_setup()
    K = crit.K
    out = dict(K=K, critical=float(chi2.ppf(LEVEL, K)), starts=list(starts), wide_starts=wide_starts, forms={})
    todo = {"selected": saved["selected"]["s05"]["expr"], **{k: e for k, (_, e) in FORMS.items()}}
    for key, e in todo.items():
        form = parametrize(e, 1)
        # As in the application: the selected formula as in identification_report (two-step fit with 4 starts, envelope and
        # cap); the textbook forms as in run_one (two-step fit with 4 starts, envelope only).
        fit = fit_gmm(form, X, y, crit, n_starts=4, seed=0)
        restrict = dict(envelope=envelope)
        if key == "selected":
            restrict["cap"] = cap_for(y - form(X, fit.theta))
        t0 = time.time()
        S_lib, _ = s_statistic(form, X, y, crit, fit.theta, seed=0, **restrict)  # the library's function with its default (3 starts)
        vals, thetas = s_by_start(form, X, y, crit, fit.theta, max(starts), **restrict)
        row = dict(p=form.n_constants, saved=float(saved["S_selected"] if key == "selected" else saved["tests"][key]["S"]), s_statistic_default=float(S_lib),
                   S={str(ns): float(np.min(vals[:ns])) for ns in starts}, theta={str(ns): thetas[int(np.argmin(vals[:ns]))] for ns in starts},
                   per_start=vals, critical_K_minus_p=float(chi2.ppf(LEVEL, K - form.n_constants)))
        print(f"{key:9s} saved {row['saved']:.4f}  s_statistic {S_lib:.4f}  " + "  ".join(f"{ns} starts: {row['S'][str(ns)]:.4f}" for ns in starts)
              + f"  per-start values from {np.min(vals):.3f} to {np.max(np.array(vals)[np.isfinite(vals)]):.3f} ({int(np.sum(~np.isfinite(vals)))} infinite)  {time.time() - t0:.0f}s", flush=True)
        t0 = time.time()
        wide, _ = s_by_start(form, X, y, crit, fit.theta, wide_starts, seed=1, spread=5.0, budget=600, **restrict)
        row["S_wide"], row["wide_per_start"] = float(np.min(wide)), wide
        print(f"{key:9s} wide starts: S = {np.min(wide):.4f}; values {np.round(sorted(wide), 3)}  {time.time() - t0:.0f}s", flush=True)
        out["forms"][key] = row
        save("optimizer", out)


SET_LIMITS = {"64": (1.0, 1.05), "16": (1.05, 1.25)}  # starts: S with 2 starts, as a multiple of the critical value (above, up to)


def part_optimizer_set() -> None:
    """The formula confidence set: the candidate loop of identification_report with its 2 starts per candidate
    (-> optimizer_set.json; kept if already there). With `--runs 64` or `--runs 16`, more starts for the candidates the
    default rejects: 64 starts for those with S up to 1.05 times the critical value, 16 for those between 1.05 and 1.25
    times (-> optimizer_set_64.json, optimizer_set_16.json; the two can run side by side). A candidate in the set
    stays in it, since the starts are nested and the statistic can only fall; the candidates rejected by more than a
    quarter of the critical value are not redone, to bound the cost."""
    X, y, crit, saved, cands, envelope, cap_for = _optimizer_setup()
    K = crit.K
    critical = float(chi2.ppf(LEVEL, K))
    path = PARTS_DIR / "optimizer_set.json"
    old = {r["expr"]: r for r in json.loads(path.read_text(encoding="utf-8"))["candidates"]} if path.exists() else {}
    out = dict(K=K, critical=critical, limits=SET_LIMITS, n_in_set_saved=saved["n_in_set"], n_candidates_saved=saved["n_candidates"], candidates=[])
    sel_form = str(parametrize(saved["selected"]["s05"]["expr"], 1).form)
    ns = RUNS[0] if RUNS else None
    # `--runs 16 near`: 16 starts for the candidates of the 64-start range that the 64-start pass did not reach.
    lo, hi = SET_LIMITS["64" if RUNS and RUNS[1:] == ["near"] else ns] if ns else (None, None)
    read = lambda name: json.loads((PARTS_DIR / f"{name}.json").read_text(encoding="utf-8")) if (PARTS_DIR / f"{name}.json").exists() else {}  # noqa: E731
    more: dict[str, dict] = read(f"optimizer_set_{ns}") if ns else {}
    done = set(more) | set(read("optimizer_set_64"))
    for c in cands:
        cf = parametrize(c["expr"], 1)
        if str(cf.form) == sel_form:
            continue
        row = old.get(c["expr"])
        if ns and (row is None or c["expr"] in done or not cf.n_constants or not lo * critical < row["S"]["2"] <= hi * critical):
            continue
        cfit = fit_gmm(cf, X, y, crit, n_starts=2, seed=0)
        r_c = y - cf(X, cfit.theta)
        if not np.all(np.isfinite(r_c)):
            continue
        restrict = dict(envelope=envelope, cap=cap_for(r_c))
        if ns:
            t0 = time.time()
            vals, _ = s_by_start(cf, X, y, crit, cfit.theta, int(ns), **restrict)
            more[c["expr"]] = {str(k): float(np.min(vals[:k])) for k in (2, 16, 64) if k <= int(ns)}
            save(f"optimizer_set_{ns}", more)
            print(f"candidate p={cf.n_constants} S(2 starts, saved) = {row['S']['2']:.2f}; now {more[c['expr']]}  {time.time() - t0:.0f}s  {c['expr'][:60]}", flush=True)
            continue
        if row is None:
            S2, _ = s_statistic(cf, X, y, crit, cfit.theta, n_starts=2, seed=0, **restrict)
            row = dict(expr=c["expr"], p=cf.n_constants, sources=c["sources"], S={"2": float(S2)},
                       critical_K_minus_p=float(chi2.ppf(LEVEL, K - cf.n_constants)) if K > cf.n_constants else None)
        row["at_bound"] = bool(np.any(np.abs(cfit.theta) > 10 - 1e-6))
        out["candidates"].append(row)
        print(f"candidate p={row['p']} S(2 starts) = {row['S']['2']:8.2f}  {'in the set' if row['S']['2'] <= critical else 'rejected  '}  {c['expr'][:70]}", flush=True)
        save("optimizer_set", out)


# ------------------------------------------------------------------ report

def _yn(v: bool) -> str:
    return "**rejected**" if v else "not rejected"


def part_report() -> None:
    parts = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted(PARTS_DIR.glob("*.json"))}
    if "bic_enigh" in parts or "bic_enigh_extra" in parts:  # the 24 runs, whichever process did them
        parts["bic_enigh"] = _bic_enigh_rows(parts)
        parts.pop("bic_enigh_extra", None)
    (OUT_DIR / "checks.json").write_text(json.dumps(parts, indent=1), encoding="utf-8")
    L: list[str] = []
    w = L.append
    w("# Phase 11: checks of the ENIGH and orange-juice applications\n")
    w("Generated by `experiments/phase11_checks.py` from the saved results of Phase 10 (`experiments/phase10/enigh.json`, "
      "`enigh_holdout.json`, `runs.jsonl`) and the two data files. No new search. All tests at the 5% level.\n")

    if "figure" in parts:
        f = parts["figure"]
        w("## 1. Figure: the share of food at home on the full ENIGH sample\n")
        w("`paper/figures/enigh_food.pdf` (copy: `experiments/phase11/enigh_food.png`); the two subsamples in "
          "`paper/figures/enigh_food_subsamples.pdf`. Values of each curve at the 1st, 10th, 50th, 90th and 99th percentiles of log expenditure:\n")
        w("| Curve | p1 | p10 | p50 | p90 | p99 | Largest absolute difference from the full-sample selection, p1–p99 |")
        w("|---|---|---|---|---|---|---|")
        for key in ("sieve", "wl", "quad", "selected", "first_half"):
            v = f[key]["at_p01_p10_p50_p90_p99"]
            dmax = f["max_abs_difference_from_selected_p01_p99"].get(key)
            w(f"| {f[key]['label']} | " + " | ".join(f"{x:.3f}" for x in v) + f" | {'–' if dmax is None else f'{dmax:.4f}'} |")
        w(f"\nThe standard deviation of the selected curve over the sample is {f['sd_selected_over_sample']:.3f}. The binned means of the data "
          f"minus the selected curve range from {f['binned_minus_selected_range'][0]:+.3f} to {f['binned_minus_selected_range'][1]:+.3f}.\n")

    if "critical" in parts:
        c = parts["critical"]
        w("## 2. Critical values: chi-squared K against chi-squared K − p\n")
        w("S is the infimum of the Anderson–Rubin statistic over the p constants of the form. Phase 10 compares it with the chi-squared K "
          "critical value, which is valid without a rank condition; if the p constants are strongly identified and interior, S is "
          "chi-squared K − p.\n")
        for name, title, split in (("enigh", "ENIGH, 24 runs", True), ("holdout_first_half", "ENIGH hold-out: the S test of the selection on the first half", False),
                                   ("oj", "Orange juice, 22 runs (clustered by week)", True)):
            rows = c[name]
            diff = [r for r in rows if r["differs"]]
            w(f"### {title}\n")
            w(f"{len(rows)} tests; the decision differs in {len(diff)}"
              + (": " + "; ".join(f"{r['where'].replace('|', ', ')}, {FORM_LABEL.get(r['form'], r['form'])} (S = {r['S']:.1f}, {r['critical_K_minus_p']:.1f} < S ≤ {r['critical_K']:.1f})" for r in diff) + "." if diff else ".") + "\n")
            w("| Run | Form | K | p | S | Critical, χ²(K) | Critical, χ²(K − p) | Decision, K | Decision, K − p | Differs |")
            w("|---|---|---|---|---|---|---|---|---|---|")
            for r in rows:
                w(f"| {r['where'].replace('|', ', ')} | {FORM_LABEL.get(r['form'], r['form'])} | {r['K']} | {r['p']} | {r['S']:.1f} | {r['critical_K']:.1f} | "
                  f"{r['critical_K_minus_p']:.1f} | {_yn(r['rejected_K'])} | {_yn(r['rejected_K_minus_p'])} | {'**yes**' if r['differs'] else ''} |")
            w("")
            for form in dict.fromkeys(r["form"] for r in rows):
                fr = [r for r in rows if r["form"] == form]
                w(f"- {FORM_LABEL.get(form, form)}: rejected in {sum(r['rejected_K'] for r in fr)} of {len(fr)} with χ²(K), in {sum(r['rejected_K_minus_p'] for r in fr)} with χ²(K − p).")
            w("")
        ind = c.get("oj_independence", [])
        if ind:
            w(f"Orange juice with the store-weeks treated as independent (`independence.jsonl`): {len(ind)} tests, the decision differs in {sum(r['differs'] for r in ind)}.\n")
        w("The tests on the second half of the hold-out exercise take no infimum (the constants are fixed at the first-half estimates), so K is "
          "the degrees of freedom of that statistic; its defect is the estimation error, section 3.\n")

    if "holdout" in parts:
        h = parts["holdout"]
        w("## 3. Hold-out test with the estimation error of the constants\n")
        w(f"Halves of {h['n_fit']} and {h['n_test']} households ({h['clusters_fit']} and {h['clusters_test']} sampling units), K = {h['K']}, critical value "
          f"{h['critical']:.1f}. Uncorrected: g_B' Ω_B⁻¹ g_B at the first-half constants (Phase 10). Corrected: g_B' [Ω_B + G_B V_A G_B']⁻¹ g_B, with V_A the "
          "cluster-robust sandwich variance of the first-half estimate. The Jacobian is taken by central differences; 'Check' is the corrected statistic "
          "with the Jacobian from SymPy's derivative of the formula.\n")
        w("| Share | Form | p | Uncorrected | Corrected | Check | Decision, uncorrected | Decision, corrected | p-value, corrected | Constants inside a max or min |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for r in h["rows"]:
            w(f"| {SHARE_LABEL[r['share']]} | {FORM_LABEL[r['form']]} | {r['p']} | {r['uncorrected']:.1f} | {r['corrected']:.1f} | {'–' if r['corrected_analytic_jacobian'] is None else format(r['corrected_analytic_jacobian'], '.1f')} | "
              f"{_yn(r['rejected_uncorrected'])} | {_yn(r['rejected_corrected'])} | {r['p_corrected']:.3f} | {'; '.join(r['constants_in_max']) or '–'} |")
        ch = [r for r in h["rows"] if r["rejected_uncorrected"] != r["rejected_corrected"]]
        w(f"\nDecisions that change: {len(ch)} of {len(h['rows'])}"
          + (": " + "; ".join(f"{SHARE_LABEL[r['share']]}, {FORM_LABEL[r['form']]} ({r['uncorrected']:.1f} → {r['corrected']:.1f})" for r in ch) if ch else "") + ".\n")
        w("Selected formulas and diagnostics of the correction (the first-order condition is G_A' Π g_A scaled by the square root of the diagonal of "
          "G_A' Π G_A, zero at an interior minimizer of the criterion the constants were estimated with; 'Jacobian check' is the largest difference between "
          "the two Jacobians relative to the column norm):\n")
        for r in h["rows"]:
            w(f"- **{SHARE_LABEL[r['share']]}, {FORM_LABEL[r['form']]}**: `{r['expr']}`; s.e. of the constants on the first half "
              f"{', '.join(f'{v:.3g}' for v in r['se_A'])}; first-order condition {', '.join(f'{v:.2g}' for v in r['first_order_condition'])}; "
              f"Jacobian check {r['jacobian_check']:.2g}; rank {r['sandwich']['rank']} of {r['p']}; "
              f"trace(Ω_B⁻¹ G V G') / K = {r['trace_ratio']:.3f}; fitted values on the second half from {r['fitted_range_second_half'][0]:.3f} to "
              f"{r['fitted_range_second_half'][1]:.3f} (the share ranges from {r['share_range'][0]:.2f} to {r['share_range'][1]:.2f}).")
        w("")

    if "bic_enigh" in parts or "bic_enigh_extra" in parts:
        w("## 4. BIC penalty with the number of clusters")
        w("")
        rows = _bic_enigh_rows(parts)
        full = {(r["share"], r["sub"]): r for r in parts.get("bic_verdicts", []) if "verdict_clusters" in r}
        ch = [r for r in rows if r["changed"]]
        w("### ENIGH")
        w("")
        w(f"Score: J − (K − p) ln(·) + 0.5 · nodes · ln 10, with ln n (Phase 10) or ln(number of sampling units). The scoring loop of `run_one` is repeated "
          f"on the saved searches; the selection with ln n reproduces the saved selection in {sum(r['reproduces_saved'] for r in rows)} of {len(rows)} runs. "
          f"The selection changes in {len(ch)} of {len(rows)} runs. For a new selection the S test is the one of the identification report; the whole report "
          f"(the verdict) was computed for {len(full)} of them.")
        w("")
        w("| Share | Sample | n | Clusters | ln n | ln clusters | Candidates | Margin of the selection over the runner-up (ln n) | Changes | Selected with ln clusters | Verdict: saved → new |")
        w("|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rows:
            new, verdict = "same", r["verdict_saved"]
            if r["changed"]:
                new = (f"`{r['pick_clusters']}` ({'+'.join(r['sources_clusters'])}; p = {r['p_clusters']}, J = {r['J_clusters']:.1f}; before p = {r['p_n']}, "
                       f"J = {r['J_n']:.1f}; gain in the score {r['score_gain']:.2f})")
                test = f"S = {r['S_clusters']:.1f} vs {r['critical']:.1f}"
                f_ = full.get((r["share"], r["sub"]))
                if f_:
                    verdict = (f"{r['verdict_saved']} → {f_['verdict_clusters']} ({test}; {f_['n_in_set_clusters']}/{f_['n_candidates_clusters']} not rejected, "
                               f"farthest {f_['max_distance_clusters']:.2f} sd)")
                else:
                    verdict = f"{r['verdict_saved']} → " + (f"rejected ({test})" if r["rejected_clusters"] else f"not rejected ({test}); identified or weakly identified, report not computed")
            w(f"| {SHARE_LABEL[r['share']]} | {SUB_LABEL[r['sub']]} | {r['n']} | {r['clusters']} | {r['ln_n']:.2f} | {r['ln_clusters']:.2f} | {r['n_candidates']} | "
              f"{r['margin_n']:.2f} | {'**yes**' if r['changed'] else 'no'} | {new} | {verdict} |")
        w("")
        for r in parts.get("bic_ar", []):
            form = parametrize(r["expr"], 1)
            w(f"Anderson–Rubin intervals of the constants of the new selection, {SHARE_LABEL[r['share']]}, {SUB_LABEL[r['sub']]} (`{r['expr']}`; S = {r['S']:.1f}): "
              + "; ".join(f"{c} = {th:.4g}: [{lo:.4g}, {hi:.4g}]" + ("" if lb and hb else " (reaches the bound " + ("below" if not lb else "") + (" and " if not lb and not hb else "") + ("above" if not hb else "") + ")")
                          for c, th, (lo, hi), (lb, hb) in zip(form.params, r["theta"], r["intervals"], r["bounded"])) + ".")
            w("")
    if "bic_oj" in parts:
        rows = parts["bic_oj"]
        ch = [r for r in rows if r["changed"]]
        saved_oj = {(r["brand"], r["spec"]): r for r in OJ.read()}
        # The same function written another way (log(a / x) for b - log x) has the same J and number of constants.
        same_fn = [r for r in rows if not r["reproduces_saved"] and r["p_n"] == saved_oj[(r["brand"], r["spec"])]["selected_p"]
                   and abs(r["J_n"] - saved_oj[(r["brand"], r["spec"])]["selected_J"]) < 1e-6]
        w("### Orange juice")
        w("")
        w("The search fronts of the orange-juice runs were not saved (`runs.jsonl` keeps the selection, three runners-up and plain PySR's pick), so the "
          "selection is redone on a restricted pool: those five, the library path and the templates, refitted with the settings of `phase10_oj.py`. "
          f"With ln n the pool returns the saved selection in {sum(r['reproduces_saved'] for r in rows)} of {len(rows)} runs"
          + (f" and the same function in another parametrization, with the same J, in {len(same_fn)} ({', '.join(r['product'] + ', ' + r['spec'] for r in same_fn)}: "
             f"`{same_fn[0]['pick_n']}` for `{same_fn[0]['saved_selected']}`)" if same_fn else "") + ". With ln(weeks) the selection "
          f"changes in {len(ch)} of {len(rows)} runs. 'Constants needed' is the number of constants beyond the selection's that a candidate outside the pool "
          "would need to overtake the saved selection (its score gap under ln n is at least the third runner-up's gap; each constant gains ln n − ln weeks). "
          "A verdict from the restricted pool is 'rejected' or 'weakly identified' when the pool suffices to establish it, and not determined otherwise.")
        w("")
        w("| Product | Controls | n | Weeks | Pool (candidates of the saved run) | Changes | Selected with ln weeks | Verdict: saved → new | Third runner-up's gap | Constants needed |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for r in rows:
            new = (f"`{sp.sympify(r['pick_clusters']).evalf(3)}` ({'+'.join(r['sets_clusters'])}; p = {r['p_clusters']}, J = {r['J_clusters']:.1f}; before "
                   f"`{sp.sympify(r['pick_n']).evalf(3)}`, p = {r['p_n']}, J = {r['J_n']:.1f})") if r["changed"] else "same"
            verdict = f"{r['verdict_saved']} → {r['verdict_clusters']} (S = {r['S_clusters']:.1f} vs {r['critical']:.1f})" if r["changed"] else r["verdict_saved"]
            w(f"| {r['product']} | {r['spec']} | {r['n']} | {r['clusters']} | {r['n_pool']} ({r['n_candidates_saved']}) | {'**yes**' if r['changed'] else 'no'} | {new} | {verdict} | "
              f"{r['third_runner_up_gap']:.1f} | {r['extra_constants_needed']} |")
        w("")

    if "optimizer" in parts:
        o = parts["optimizer"]
        w("## 5. The S statistic against the number of starts (food at home, all households)")
        w("")
        w(f"K = {o['K']}, critical value {o['critical']:.1f}. `s_statistic` starts Nelder–Mead at the two-step estimate and at perturbed copies of it "
          "(10% of each constant plus 0.05; 300 evaluations per constant; the default is 3 starts, and the starts are nested, so the statistic with k starts "
          f"is the minimum over the first k). 'Wide' is {o['wide_starts']} starts with perturbations five times larger (50% plus 0.25) and twice the evaluation "
          "budget. 'Range over the starts' is the lowest and highest value reached from the 64 starts taken one at a time.")
        w("")
        w("| Form | p | Saved (Phase 10) | " + " | ".join(f"{s} start{'s' if s > 1 else ''}" for s in o["starts"]) + f" | Range over the 64 starts | Wide, {o['wide_starts']} starts | Range over the wide starts | Critical χ²(K − p) |")
        w("|---|---|---|" + "---|" * (len(o["starts"]) + 4))
        for key, r in o["forms"].items():
            fin = [v for v in r["per_start"] if v < 1e300]
            wide = [v for v in r["wide_per_start"] if v < 1e300]
            w(f"| {FORM_LABEL[key]} | {r['p']} | {r['saved']:.3f} | " + " | ".join(f"{r['S'][str(s)]:.3f}" for s in o["starts"])
              + f" | {min(fin):.3f} to {max(fin):.3f} | {r['S_wide']:.3f} | {min(wide):.3f} to {max(wide):.3f}"
              + (f" ({len(r['wide_per_start']) - len(wide)} starts outside the envelope)" if len(wide) < len(r["wide_per_start"]) else "") + f" | {r['critical_K_minus_p']:.1f} |")
        w("")
    if "optimizer_set" in parts:
        o = parts["optimizer_set"]
        cands = o["candidates"]
        crit_v = o["critical"]
        for c in cands:  # the runs with more starts, where they were made
            for ns in ("16", "64"):
                for k, v in parts.get(f"optimizer_set_{ns}", {}).get(c["expr"], {}).items():
                    if k != "2":
                        c["S"][k] = v
            c["S_min"] = min(c["S"].values())
            c["in_set_default"], c["in_set_more_starts"] = c["S"]["2"] <= crit_v, c["S_min"] <= crit_v
        moved = [c for c in cands if c["in_set_default"] != c["in_set_more_starts"]]
        lower = [c for c in cands if c["S_min"] < c["S"]["2"] - 0.05]
        finite = [c for c in cands if c["S"]["2"] < 1e300]
        w(f"Formula confidence set: {sum(c['in_set_default'] for c in cands)} of {len(cands)} other candidates are not rejected with the default 2 starts "
          f"(saved: {o['n_in_set_saved']} of {o['n_candidates_saved']}). Of the {sum(not c['in_set_default'] for c in cands)} the default rejects, "
          f"{sum('64' in c['S'] for c in cands)} were redone with 64 starts and {sum('16' in c['S'] and '64' not in c['S'] for c in cands)} with 16: the "
          f"{sum(crit_v < c['S']['2'] <= 1.25 * crit_v for c in cands)} with S up to 1.25 times the critical value (64 starts were meant for the "
          f"{sum(crit_v < c['S']['2'] <= 1.05 * crit_v for c in cands)} within 1.05 times; where that run was not completed the candidate has 16). "
          f"The rest (S above {1.25 * crit_v:.1f} with 2 starts) were not redone. "
          f"The statistic falls by more than 0.05 for {len(lower)} of the candidates redone"
          + (" (" + "; ".join(f"{c['S']['2']:.2f} to {c['S_min']:.2f}" for c in lower) + ")" if lower else "")
          + f". Membership changes for {len(moved)} candidate{'s' if len(moved) != 1 else ''}. "
          f"With the χ²(K − p) critical value of each candidate, {sum(c['critical_K_minus_p'] is not None and c['S_min'] <= c['critical_K_minus_p'] for c in cands)} "
          f"of the {len(cands)} are not rejected. {len(cands) - len(finite)} candidates have an infinite statistic (their values leave the envelope of three times the largest share).")
        w("")
        w("| Candidate | p | Sources | S, 2 starts | S, 16 starts | S, 64 starts | In the set (default → more starts) | In the set with χ²(K − p) |")
        w("|---|---|---|---|---|---|---|---|")
        for c in sorted(cands, key=lambda c: c["S_min"]):
            g = lambda k: (f"{c['S'][k]:.2f}" if c["S"][k] < 1e300 else "∞") if k in c["S"] else "–"  # noqa: E731
            kp = "–" if c["critical_K_minus_p"] is None else ("yes" if c["S_min"] <= c["critical_K_minus_p"] else "no")
            w(f"| `{c['expr']}` | {c['p']} | {'+'.join(c['sources'])} | {g('2')} | {g('16')} | {g('64')} | "
              f"{'yes' if c['in_set_default'] else 'no'} → {'yes' if c['in_set_more_starts'] else 'no'} | {kp} |")
        w("")
    (OUT_DIR / "checks.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {OUT_DIR / 'checks.md'} and checks.json ({', '.join(parts)})")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, nargs="+", choices=["figure", "critical", "holdout", "bic", "bic_verdicts", "bic_ar", "optimizer", "optimizer_set", "report"])
    parser.add_argument("--runs", nargs="+", default=None,
                        help="bic, bic_verdicts: the ENIGH runs to do, as share|subsample ('oj' for the orange-juice runs of bic); "
                             "optimizer_set: 64 or 16, the pass with more starts ('16 near': 16 starts where the 64-start pass was not completed)")
    args = parser.parse_args()
    global RUNS
    RUNS = args.runs
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    OUT_DIR.mkdir(exist_ok=True)
    for part in args.part:
        t0 = time.time()
        globals()[f"part_{part}"]()
        print(f"{part} done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
