"""Phase 28: a figure of the two quantities of the food-at-home Engel curve with two regressors over the range of
per-capita expenditure, for three household sizes, drawn for every form not rejected.

    python experiments/phase28_figure.py     # -> paper/figures/enigh2_food.pdf, phase28/enigh2_food.png, phase28/figure.json

NOT FIXED IN ADVANCE: written after the run, a display of records already seen. It reads only the records of
experiments/phase28 (runs.jsonl and analysis.jsonl) and computes nothing that needs the data: each curve is a
formula of those records, evaluated on a grid.

Curves: the expenditure elasticity 1 + (dw/dlog x0)/w and dw/dlog x1 in percentage points of the share, by central
differences in log x with step 1e-3 (the step of symiv.metrics_multi.log_gradient), against per-capita expenditure
x0 (tens of thousands of pesos; logarithmic axis) between its 5th and 95th sample percentiles (the interior box of
the analysis record), at household sizes 2, 4 and 6. Drawn: every distinct function among the forms not rejected
(each at the constants that minimize its S statistic: the "screened" entries of the analysis record that are not
merged into another), thin grey; the selected formula with the constants of the selection step, thick black; and the
selection of the arm T, the Working-Leser form with a shift in log household size, which its S test rejects, dashed
black. A line is broken where the derivative jumps between adjacent grid points (an active max or min). The median
household (x0 at its median, four members) is marked. No uncertainty band is drawn.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
DIR = ROOT / "experiments" / "phase28"
FIG = ROOT / "paper" / "figures" / "enigh2_food.pdf"
PNG = DIR / "enigh2_food.png"
NOTE = DIR / "figure.json"
STEP = 1e-3
SIZES = (2, 4, 6)
JUMP = {"elasticity": 0.05, "size": 0.5}
X0, X1 = sp.symbols("x0 x1", positive=True)


def read(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return [json.loads(line) for line in fh if line.strip()]


def as_function(expr: str):
    e = sp.sympify(expr, locals={"x0": X0, "x1": X1})
    return sp.lambdify((X0, X1), e, modules=[{"Max": np.maximum, "Min": np.minimum}, "numpy"])


def quantities(f, x0: np.ndarray, x1: float) -> tuple[np.ndarray, np.ndarray]:
    """The elasticity and dw/dlog x1 (percentage points) at the points (x0, x1)."""
    def w(a, b):
        with np.errstate(all="ignore"):
            return np.asarray(f(a, b), float) * np.ones_like(a)
    t0, t1 = np.log(x0), np.log(x1)
    lev = w(x0, x1)
    d0 = (w(np.exp(t0 + STEP), x1) - w(np.exp(t0 - STEP), x1)) / (2 * STEP)
    d1 = (w(x0, np.exp(t1 + STEP)) - w(x0, np.exp(t1 - STEP))) / (2 * STEP)
    return 1 + d0 / lev, 100 * d1


def broken(y: np.ndarray, jump: float) -> np.ndarray:
    y = y.copy()
    bad = np.where(np.abs(np.diff(y)) > jump)[0]
    y[bad] = np.nan
    y[bad + 1] = np.nan
    return y


def main() -> None:
    warnings.filterwarnings("ignore")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    run = {r["sample"]: r for r in read(DIR / "runs.jsonl") if r["share"] == "food_home"}["full"]
    ana = {r["part"]: r for r in read(DIR / "analysis.jsonl") if r["share"] == "food_home"}["full"]
    lower, upper = ana["interior_box"]  # the 5th and the 95th percentiles of (x0, x1)
    (lo, h_lo), (hi, h_hi) = lower, upper
    sizes = [h for h in SIZES if h_lo <= h <= h_hi]
    x0m = ana["median_point"][0]
    grid = np.exp(np.linspace(np.log(lo), np.log(hi), 600))
    forms = [f for f in ana["screened"] if f.get("same_as") is None]
    sel = run["sets"]["P"]["expr"]
    wl = run["sets"]["T"]["expr"]
    curves = [("form", f["fitted"]) for f in forms] + [("selected", sel), ("working_leser", wl)]
    note = dict(interval=[lo, hi], sizes=sizes, median_x0=x0m, n_forms=len(forms), selected=sel, working_leser=wl,
                ranges={}, at_median={})
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, len(sizes), figsize=(6.3, 4.4), sharex=True, sharey="row",
                             gridspec_kw=dict(hspace=0.12, wspace=0.08))
    style = {"form": dict(color="0.62", lw=0.7, zorder=2), "selected": dict(color="k", lw=1.8, zorder=4),
             "working_leser": dict(color="k", lw=1.1, ls=(0, (5, 2)), zorder=3)}
    label = {"form": "forms not rejected (one line per distinct function)", "selected": "selected formula",
             "working_leser": "Working–Leser with a size shift (rejected)"}
    handles = {}
    for j, h in enumerate(sizes):
        rng = {"elasticity": {}, "size": {}}
        for kind, expr in curves:
            el, sz = quantities(as_function(expr), grid, float(h))
            for k, y, ax in (("elasticity", el, axes[0, j]), ("size", sz, axes[1, j])):
                line, = ax.plot(grid, broken(y, JUMP[k]), **style[kind])
                handles.setdefault(kind, line)
                lst = rng[k].setdefault(kind, [])
                lst.append([float(np.nanmin(y)), float(np.nanmax(y))])
        note["ranges"][str(h)] = {k: {kind: [min(r[0] for r in v), max(r[1] for r in v)] for kind, v in d.items()}
                                 for k, d in rng.items()}
        axes[0, j].set_title(f"household of {h}", fontsize=8)
        for ax in axes[:, j]:
            ax.axvline(x0m, color="0.85", lw=0.6, zorder=1)
            ax.grid(axis="y", color="0.92", lw=0.5)
            ax.set_axisbelow(True)
            ax.set_xscale("log")
    # the spread over the forms not rejected at the 5th percentile, the median and the 95th percentile of x0, for each
    # size, with the selected formula's and the Working-Leser form's values there
    pts = {"p5": lo, "median": x0m, "p95": hi}
    note["at_points"] = {}
    for h in sizes:
        for pname, x in pts.items():
            els, szs = [], []
            for f in forms:
                el, sz = quantities(as_function(f["fitted"]), np.array([x]), float(h))
                els.append(float(el[0]))
                szs.append(float(sz[0]))
            row = dict(forms_elasticity=[min(els), max(els)], forms_size=[min(szs), max(szs)])
            for kind, expr in (("selected", sel), ("working_leser", wl)):
                el, sz = quantities(as_function(expr), np.array([x]), float(h))
                row[kind] = [float(el[0]), float(sz[0])]
            note["at_points"][f"h={h}, x0={pname}"] = row
        note["at_median"][str(h)] = dict(elasticity=note["at_points"][f"h={h}, x0=median"]["forms_elasticity"],
                                         size=note["at_points"][f"h={h}, x0=median"]["forms_size"])
    axes[0, 0].set_ylabel("expenditure elasticity")
    axes[1, 0].set_ylabel("∂w/∂log h (points of the share)")
    for ax in axes[1, :]:
        ax.set_xticks([0.5, 1, 2, 3])
        ax.set_xticklabels(["0.5", "1", "2", "3"])
        ax.minorticks_off()
    fig.supxlabel("per-capita expenditure, 10,000 pesos a quarter (5th to 95th percentile; vertical line: the median)",
                  fontsize=8, y=0.0)
    order = ("selected", "form", "working_leser")
    fig.legend([handles[k] for k in order], [label[k] for k in order], loc="lower center", ncol=3, frameon=False,
               handlelength=3.0, fontsize=7, bbox_to_anchor=(0.5, -0.07))
    fig.align_ylabels(axes[:, 0])
    FIG.parent.mkdir(exist_ok=True)
    fig.savefig(FIG, bbox_inches="tight")
    fig.savefig(PNG, dpi=160, bbox_inches="tight")
    NOTE.write_text(json.dumps(note, indent=1), encoding="utf-8")
    print(json.dumps(note, indent=1))


if __name__ == "__main__":
    main()
