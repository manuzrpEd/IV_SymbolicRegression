"""Phase 20, part 7: a figure of the food-at-home Engel curve on ENIGH 2022 with its alternatives on a common scale.

    python experiments/phase20_figure.py --part figure    # -> paper/figures/enigh_food_forms.pdf, phase20/enigh_food_forms.png, phase20/figure.json
    python experiments/phase20_figure.py --part report    # -> phase20/figure.md (what is drawn, from figure.json)

NOT PRE-SPECIFIED: a display of results already seen. No existing figure is overwritten.

All 32,007 households, unweighted. Horizontal axis: log expenditure between its 1st and 99th percentiles (the
central 98% of the sample). Three panels on that axis:
  upper:  the budget share. Highlighted: the output of the application, the formula selected from the five
          fronts of phase20_stability.py pooled with the templates (unit analyse:pooled; if that record does not
          exist, the selection of the saved single search, phase17 S0|U, is highlighted instead). Reference lines:
          the selection of the saved single search (phase17, S0|U), with a line style of its own; every other form
          that is not rejected in an analysis of this sample whose records exist, each at the constants that
          minimize its S statistic: the unweighted and weighted analyses of phase17, the analyses of
          phase20_stability.py (five searches and their pool) and of phase20_weighted.py (weighted front), with
          the selection of the pool of four sources of the paper; the cross-validated sieve 2SLS curve; the
          control-function spline (`phase17.fit_cf_spline`), which is consistent only under the control-function
          condition. A form that several analyses do not reject, with constants equal to four significant digits,
          is drawn once and figure.json lists every analysis it comes from.
  middle: the expenditure elasticity 1 + f'(t)/f(t) of the same curves. For a formula with a max or min term the
          elasticity is not defined at an active kink (`symiv.domain`); the line is broken there.
  lower:  the distribution of log expenditure (a histogram scaled to a density).
Line styles are distinguishable without colour: pooled selection, thick solid black; selection of the saved single
search, dotted black; other non-rejected forms, thin solid grey; sieve, dashed black; control-function spline,
dash-dotted black. No uncertainty band is drawn.
(The first version of this figure highlighted the selection of the saved single search and drew the pooled
selection among the grey lines; it was changed when the pooled analysis became the output of the application.)
The elasticity axis is limited to the range of the formulas plus a margin; a nonparametric curve that leaves it is
clipped and figure.json records its range.
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings

import numpy as np

import phase20_common as C

FIG = C.HERE.parent / "paper" / "figures" / "enigh_food_forms.pdf"
PNG = C.OUT / "enigh_food_forms.png"
NOTE = C.OUT / "figure.json"
MD = C.OUT / "figure.md"
H = 1e-4


def collect() -> tuple[dict, dict | None, list[dict]]:
    """The highlighted formula (the pooled selection), the selection of the saved single search (None when it is the
    highlighted one) and the other non-rejected forms, one per formula (constants to four significant digits)."""
    p17 = C.phase17()
    saved = dict(expr=p17["analysis"]["S0|U"]["selected"]["expr"], source="saved single search (phase17, unweighted): selected")
    pooled = C.records(C.OUT / "stability.jsonl").get("analyse:pooled")
    if pooled:
        main = dict(expr=pooled["analysis"]["selected"]["expr"], source="five searches pooled (phase20 stability): selected")
    else:
        main, saved = saved, None
    others: list[dict] = []

    def rounded(expr) -> str:
        import sympy as sp

        e = sp.sympify(expr)
        return str(e.xreplace({f: sp.Float(f, 4) for f in e.atoms(sp.Float)}))

    def add(expr, source):
        key = rounded(expr)
        for o in others:
            if o["key"] == key:
                if source not in o["sources"]:
                    o["sources"].append(source)
                return
        others.append(dict(expr=expr, key=key, sources=[source]))

    for cell, name in (("S0|U", "saved search, unweighted"), ("S0|W", "saved search, weighted moments")):
        for m in p17["analysis"][cell]["set"]:
            add(m["fitted"], name)
    add(p17["analysis"]["S0|U"]["estimators"]["pooled"]["expr"], "selection of the pool of four sources")
    for fname, label in (("stability.jsonl", "search"), ("weighted.jsonl", "weighted search")):
        for unit, r in C.records(C.OUT / fname).items():
            if unit.startswith("analyse:") and not (fname.startswith("weighted") and unit.split(":")[1][0] == "U"):
                tag = unit.split(":")[1]
                for m in r["analysis"]["set"]:
                    add(m["fitted"], "five searches pooled" if tag == "pooled" else f"{label} {tag}")
    for o in others:
        o["source"] = "; ".join(o.pop("sources"))
        del o["key"]
    return main, saved, others


def figure() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    import phase17 as P17b
    import phase17_enigh as P17
    from symiv.baselines import fit_sieve_iv
    from symiv.domain import check_domain

    s = C.enigh()["S0"]
    y, X = s["y"], s["X"]
    x = X[:, 0]
    lo, hi = (float(v) for v in np.quantile(x, [0.01, 0.99]))
    grid = np.linspace(lo, hi, 800)
    crit = P17.criterion(s, "U")
    sel, saved, others = collect()
    curves = {"sieve": P17.of_curve(fit_sieve_iv(X, y, crit)), "cf": P17.of_curve(P17b.fit_cf_spline(X, y, crit))}

    def level_elasticity(f, kinks=()):
        with np.errstate(all="ignore"):
            lev = np.asarray(f(grid), float)
            el = 1 + (np.asarray(f(grid + H), float) - np.asarray(f(grid - H), float)) / (2 * H) / lev
        for k in kinks:  # break the line at an active kink: the elasticity is not defined there
            el[np.abs(grid - k) <= (grid[1] - grid[0])] = np.nan
        return lev, el

    def kinks_of(expr):
        return check_domain(expr, lo, hi).active_kinks

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(6.3, 6.6), sharex=True, gridspec_kw=dict(height_ratios=[3, 3, 1], hspace=0.08))
    note = dict(interval=[lo, hi], selected=sel, saved=saved, others=[], curves={})
    for i, o in enumerate(others):
        ks = kinks_of(o["expr"])
        lev, el = level_elasticity(P17.of_expr(o["expr"]), ks)
        a1.plot(grid, lev, color="0.6", lw=0.8, label="other forms not rejected" if i == 0 else None, zorder=2)
        a2.plot(grid, el, color="0.6", lw=0.8, zorder=2)
        note["others"].append(dict(o, kinks=ks, share_range=[float(np.nanmin(lev)), float(np.nanmax(lev))], elasticity_range=[float(np.nanmin(el)), float(np.nanmax(el))]))
    form_el = []
    for name, style, label in (("sieve", (0, (5, 2)), "sieve 2SLS (cross-validated)"), ("cf", (0, (5, 1.5, 1, 1.5)), "control-function spline")):
        lev, el = level_elasticity(curves[name])
        a1.plot(grid, lev, color="k", lw=1.1, ls=style, label=label, zorder=3)
        a2.plot(grid, el, color="k", lw=1.1, ls=style, zorder=3)
        note["curves"][name] = dict(share_range=[float(np.nanmin(lev)), float(np.nanmax(lev))], elasticity_range=[float(np.nanmin(el)), float(np.nanmax(el))])
    main_label = "selected from five pooled searches" if saved else "selected formula"
    saved_label = "selected by the saved single search"
    if saved:
        ks = kinks_of(saved["expr"])
        lev, el = level_elasticity(P17.of_expr(saved["expr"]), ks)
        dotted = (0, (1, 1.3))
        a1.plot(grid, lev, color="k", lw=1.5, ls=dotted, label=saved_label, zorder=4)
        a2.plot(grid, el, color="k", lw=1.5, ls=dotted, zorder=4)
        note["saved"].update(kinks=ks, share_range=[float(np.nanmin(lev)), float(np.nanmax(lev))], elasticity_range=[float(np.nanmin(el)), float(np.nanmax(el))])
    ks = kinks_of(sel["expr"])
    lev, el = level_elasticity(P17.of_expr(sel["expr"]), ks)
    a1.plot(grid, lev, color="k", lw=1.9, label=main_label, zorder=5)
    a2.plot(grid, el, color="k", lw=1.9, zorder=5)
    note["selected"].update(kinks=ks, share_range=[float(np.nanmin(lev)), float(np.nanmax(lev))], elasticity_range=[float(np.nanmin(el)), float(np.nanmax(el))])
    form_el = [note["selected"]["elasticity_range"]] + ([note["saved"]["elasticity_range"]] if saved else []) + [o["elasticity_range"] for o in note["others"]]
    e_lo, e_hi = min(r[0] for r in form_el), max(r[1] for r in form_el)
    pad = 0.15 * (e_hi - e_lo)
    ylim = [e_lo - pad, e_hi + pad]
    a2.set_ylim(*ylim)
    note["elasticity_axis"] = ylim
    note["clipped"] = [n for n, c in note["curves"].items() if c["elasticity_range"][0] < ylim[0] or c["elasticity_range"][1] > ylim[1]]
    a1.set_ylabel("budget share of food at home")
    a2.set_ylabel("expenditure elasticity, 1 + f′/f")
    handles, labels = a1.get_legend_handles_labels()
    order = [labels.index(l) for l in (main_label, saved_label, "other forms not rejected", "sieve 2SLS (cross-validated)", "control-function spline") if l in labels]
    a1.legend([handles[i] for i in order], [labels[i] for i in order], frameon=False, loc="upper right", handlelength=3.2)
    a3.hist(x[(x >= lo) & (x <= hi)], bins=60, density=True, color="0.75", edgecolor="white", linewidth=0.3)
    a3.set_ylabel("density")
    a3.set_xlabel("log expenditure (1st to 99th percentile of the sample)")
    for q in np.quantile(x, [0.25, 0.5, 0.75]):
        for ax in (a1, a2, a3):
            ax.axvline(q, color="0.85", lw=0.6, zorder=1)
    a3.set_yticks([])
    for ax in (a1, a2):
        ax.grid(axis="y", color="0.92", lw=0.5)
        ax.set_axisbelow(True)
    a1.set_xlim(lo, hi)
    fig.align_ylabels([a1, a2, a3])
    FIG.parent.mkdir(exist_ok=True)
    if FIG.name in ("enigh_food.pdf", "enigh_food_subsamples.pdf"):
        raise RuntimeError("refusing to overwrite a figure of the paper")
    fig.savefig(FIG, bbox_inches="tight")
    fig.savefig(PNG, dpi=160, bbox_inches="tight")
    note["quartiles"] = [float(v) for v in np.quantile(x, [0.25, 0.5, 0.75])]
    NOTE.write_text(json.dumps(note, indent=1, default=float), encoding="utf-8")
    print(f"written {FIG} and {PNG}; {len(others)} other forms drawn; clipped in the elasticity panel: {note['clipped'] or 'none'}")


def report() -> None:
    n = json.loads(NOTE.read_text(encoding="utf-8"))
    L = ["# Phase 20: the figure of the food-at-home Engel curve and its alternatives (not pre-specified)\n",
         f"Written by `experiments/phase20_figure.py`. File: `paper/figures/{FIG.name}` (copy `experiments/phase20/{PNG.name}`). All households, unweighted; "
         f"log expenditure from {n['interval'][0]:.3f} to {n['interval'][1]:.3f} (1st to 99th percentile); vertical lines at the quartiles "
         + ", ".join(f"{v:.3f}" for v in n["quartiles"]) + ". No uncertainty band is drawn.\n",
         "| Curve | Source | Line | Share: minimum to maximum on the interval | Elasticity: minimum to maximum | Active kinks |", "|---|---|---|---|---|---|"]
    row = lambda label, src, line, c: (f"| {label} | {src} | {line} | {c['share_range'][0]:.3f} to {c['share_range'][1]:.3f} | "  # noqa: E731
                                       f"{c['elasticity_range'][0]:.3f} to {c['elasticity_range'][1]:.3f} | {', '.join(f'{k:.3f}' for k in c.get('kinks', [])) or '–'} |")
    L.append(row(C.short(n["selected"]["expr"]), n["selected"]["source"], "thick solid black (highlighted)", n["selected"]))
    if n.get("saved"):
        L.append(row(C.short(n["saved"]["expr"]), n["saved"]["source"], "dotted black", n["saved"]))
    for o in n["others"]:
        L.append(row(C.short(o["expr"]), o["source"], "thin grey", o))
    L.append(row("sieve 2SLS", "fit_sieve_iv, cross-validated", "dashed", n["curves"]["sieve"]))
    L.append(row("control-function spline", "phase17.fit_cf_spline", "dash-dotted", n["curves"]["cf"]))
    L.append(f"\n{len(n['others'])} other forms are drawn in grey; a form that several analyses do not reject, with constants equal to four significant digits, is drawn once "
             "and its row lists the analyses. The grey lines include the form of the pooled selection and the form of the saved search at the constants that minimize "
             "their S statistics, which differ from the constants of the selection step in the third digit and lie under the highlighted and the dotted line.")
    L.append(f"\nElasticity axis: {n['elasticity_axis'][0]:.2f} to {n['elasticity_axis'][1]:.2f}; curves that leave it and are clipped: {', '.join(n['clipped']) or 'none'}.")
    MD.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--part", required=True, choices=["figure", "report"])
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    sys.stdout.reconfigure(encoding="utf-8")
    C.OUT.mkdir(exist_ok=True)
    figure() if args.part == "figure" else report()


if __name__ == "__main__":
    main()
