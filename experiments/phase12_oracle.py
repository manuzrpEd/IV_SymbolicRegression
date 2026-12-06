"""Phase 12: coverage of the intervals of `phase12_inference.py` when the form is the law's own.

    python experiments/phase12_oracle.py        # -> experiments/phase12/oracle.md  (about two minutes)

Written after the results of `phase12_inference.py` were read, to tell whether its coverage for recovered forms
(81-92% under strong instruments) is that of the estimator or of the selection. The law's own tree is estimated by
the same function (`phase12_inference.infer`: two-step GMM, delta-method intervals at the quartiles of X and for the
elasticity at the median) on 150 fresh samples per cell (seeds 5000-5149, n = 2,000), for the log and power laws in
D1, D2 and D3.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import phase12_inference as I  # noqa: E402
from phase2_report import wilson  # noqa: E402

from symiv.dgp import simulate  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402

N = 150
NAMES = ("f_q25", "f_q50", "f_q75", "elasticity")


def main() -> None:
    warnings.filterwarnings("ignore")
    out = ["# Phase 12: coverage of nominal 95% intervals when the form is the law's own\n",
           f"{N} fresh samples per cell, n = 2,000; the function `infer` of `phase12_inference.py`.\n",
           "| Law | Design | " + " | ".join(NAMES) + " | z of f_q25: mean, sd |", "|---|---|" + "---|" * (len(NAMES) + 1)]
    for law, expr in (("log", "1.0 + 2.0*log(x0)"), ("power", "2.0*x0**0.7")):
        for design in ("D1", "D2", "D3"):
            cov = {k: 0 for k in NAMES}
            z = []
            for seed in range(5000, 5000 + N):
                s = simulate(design, law, n=2000, seed=seed)
                form = parametrize(expr, 1)
                xq = {q: float(np.quantile(s.X[:, 0], q)) for q in I.QUANTILES}
                r = I.infer(form, s, form.values, xq)
                for k in cov:
                    cov[k] += r[k]["cover"]
                z.append((r["f_q25"]["est"] - r["f_q25"]["truth"]) / r["f_q25"]["se"])
            out.append(f"| {law} | {design} | " + " | ".join(wilson(cov[k], N) for k in NAMES) + f" | {np.mean(z):.2f}, {np.std(z):.2f} |")
            print(out[-1], flush=True)
    (I.OUT_DIR / "oracle.md").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
