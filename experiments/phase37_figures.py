"""Phase 37, figures written after the run: median errors as curves over the sample size and over the number of regressors.

    python experiments/phase37_figures.py     # -> paper/figures/new_curve_n.pdf, new_curve_d.pdf

Descriptive: the medians are those of `phase37.med` on the records loaded by `phase37.load`, as in summary.md; nothing is
estimated here. Over n: the three base designs (pi = 1), all d pooled. Over d: the five designs in which the control-function
condition holds. Columns: the three groups of laws; rows: the function error and the elasticity error. The hues and markers
are those of the figures of Phases 26 and 27.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase37 as P  # noqa: E402  (first: it sets the thread variables)

import numpy as np  # noqa: E402

GROUPS = (("A", "Listed laws"), ("B", "In the class, on no list"), ("C", "Outside the class"))
METRICS = (("error", "median function error"), ("elast_rms", "median elasticity error"))
RIVALS = (("cf", "control-function spline"), ("sieve", "sieve"), ("adaptive", "adaptive sieve"), ("kiv", "kernel IV"),
          ("rkhs", "RKHS minimax"), ("translog", "translog 2SLS"), ("P", "GMM selection"))
COLOURS = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2")
MARKERS = ("s", "^", "D", "v", "P", "X", "*")
OUT = Path(__file__).parents[1] / "paper" / "figures"


def main() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, NullLocator

    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e5e5e5",
                         "grid.linewidth": 0.5, "legend.frameon": False, "pdf.fonttype": 42})
    P.configure()
    R = P.load(False)
    print(f"{len(R)} samples")
    series = [("F", "procedure", dict(color="black", lw=2.0, marker="o", ms=4, zorder=5)),
              ("oracle", "true form", dict(color="#7a7a7a", lw=1.2, ls="--", marker="", zorder=4))]
    series += [(k, lab, dict(color=c, lw=1.1, marker=m, ms=3.5)) for (k, lab), c, m in zip(RIVALS, COLOURS, MARKERS)]
    axes_def = {
        "n": ([500, 1000, 2000], lambda x, g: P.sub(R, cells=(f"base{x}",), group=g), "sample size $n$", True),
        "d": ([1, 2, 3], lambda x, g: P.sub(R, group=g, d=(x,)), "number of regressors $d$", False),
    }
    OUT.mkdir(exist_ok=True)
    for name, (xs, pick, xlabel, logx) in axes_def.items():
        fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.6), sharey="row")
        for j, (g, title) in enumerate(GROUPS):
            for i, (metric, ylabel) in enumerate(METRICS):
                ax = axes[i, j]
                for est, lab, style in series:
                    ys = np.array([P.med(pick(x, g), est, metric) for x in xs])
                    ys[~np.isfinite(ys)] = np.nan
                    if not np.all(np.isnan(ys)):
                        ax.plot(xs, ys, label=lab, **style)
                ax.set_yscale("log")
                ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
                ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if f"{v:.0e}"[0] in "25" else ""))
                if logx:
                    ax.set_xscale("log")
                ax.set_xticks(xs)
                ax.set_xticklabels([f"{x:,}" for x in xs], fontsize=6.5)
                ax.xaxis.set_minor_locator(NullLocator())
                if i == 0:
                    ax.set_title(title, fontsize=8)
                if i == 1:
                    ax.set_xlabel(xlabel)
                if j == 0:
                    ax.set_ylabel(ylabel)
        seen = {}
        for ax in axes.ravel():
            for h, lab in zip(*ax.get_legend_handles_labels()):
                seen.setdefault(lab, h)
        fig.legend(list(seen.values()), list(seen), loc="lower center", ncol=5, fontsize=6.5, bbox_to_anchor=(0.5, -0.08))
        fig.tight_layout()
        fig.savefig(OUT / f"new_curve_{name}.pdf", bbox_inches="tight")
        fig.savefig(Path(__file__).parent / "phase37" / f"new_curve_{name}.png", bbox_inches="tight", dpi=110)
        plt.close(fig)
        print(OUT / f"new_curve_{name}.pdf")


if __name__ == "__main__":
    main()
