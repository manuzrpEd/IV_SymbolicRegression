"""Phase 8, part 3: how far is the pilot weight from its limit? The sandwich event of the reading of Theorem 2.

    python experiments/phase8_sandwich.py            # -> phase8/sandwich.jsonl, phase8/sandwich.md (about 1 minute)

The remarks after Corollary 2.5 give the finite-sample bound for the pilot-weight statistic on the event

    lambda_minus Omega_*^{-1}  <=  Omega_hat^{-1}  <=  lambda_plus Omega_*^{-1}       (positive semidefinite order)

for constants fixed in advance, and do not bound its probability. This script measures the event on the runs of the
heteroskedastic design (phase8_hetero.py: D1, strong-endogeneity setting, errors scaled by exp(h Z - h^2), power and
log laws, n = 1000 and 2000, seeds 0-29; 360 runs). For each run it computes the extreme eigenvalues of
Omega_*^{1/2} Omega_hat^{-1} Omega_*^{1/2}: the smallest is the largest admissible lambda_minus, the largest the
smallest admissible lambda_plus.

What is measured, and what is idealized:
- Omega_hat = n^{-1} sum b(Z_i) b(Z_i)' r_i^2 with r the residuals of the run's own pilot, the sieve-2SLS curve
  the code fits (cross-validated number of terms, sample-quantile knots, the run's own instruments).
- b is a fixed, bounded instrument basis: the code's cubic B-splines with the same number of columns, but with
  the standardization and the knots taken from a population sample of 10^6 draws instead of from the run's sample,
  and orthonormalized in the population. The code puts its knots at the sample quantiles 0, 1/(k-1), ..., 1, so its
  boundary knots are the sample extremes; here the knots are the population quantiles at levels spaced evenly from
  1/(n+1) to n/(n+1), the expected position of the extremes of a sample of size n, and Z is clipped to that range.
  The statistic is invariant to linear maps of the instruments, not to the position of the knots, so this is the
  fixed-basis idealization of the theory (F1), not exactly the code's matrix.
- Omega_* = E[b b' (y - f_J(X))^2] on the population sample, with f_J the sieve-2SLS curve with the run's number of
  terms J fitted on that sample: the limit of Remark 5 to Theorem 1 for that J. It is not the efficient weight
  E[b b' u^2] unless the law lies in the sieve span; the second set of columns measures the distance to that one.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import json  # noqa: E402
import sys  # noqa: E402
import warnings  # noqa: E402
from collections import defaultdict  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from sklearn.preprocessing import SplineTransformer  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from phase4 import default_criterion  # noqa: E402
from phase8_hetero import HETS, LAWS, NS, SEEDS, units  # noqa: E402

from symiv.baselines.npiv import _basis, _sieve_2sls, fit_sieve_iv  # noqa: E402
from symiv.criteria.instruments import default_n_instruments  # noqa: E402
from symiv.dgp.designs import simulate  # noqa: E402

OUT = Path(__file__).parent / "phase8"
ROWS = OUT / "sandwich.jsonl"
REPORT = OUT / "sandwich.md"
N_POP = 1_000_000
POP_SEED = 10_000_019  # far from the run seeds
BANDS = ((0.5, 2.0), (2 / 3, 1.5), (0.8, 1.25))


class Population:
    """A large sample of one design cell, the fixed instrument basis for each K, and Omega_* for each (K, J)."""

    def __init__(self, law: str, params: dict):
        self.s = simulate("D1", law, n=N_POP, seed=POP_SEED, **params)
        self.z_mean, self.z_sd = self.s.Z.mean(), self.s.Z.std()
        self.t = np.log(self.s.X)
        self._basis: dict[int, tuple] = {}
        self._omega: dict[tuple, np.ndarray] = {}

    def instruments(self, K: int, n: int):
        """(transform, B_pop): b(z) with E[b b'] = I on the population sample, K columns, for runs of size n."""
        if (K, n) not in self._basis:
            zs = (self.s.Z - self.z_mean) / self.z_sd
            knots = np.quantile(zs, np.linspace(1 / (n + 1), n / (n + 1), K - 2), axis=0)
            lo, hi = knots[0], knots[-1]
            spline = SplineTransformer(n_knots=K - 2, degree=3, knots=knots, include_bias=True)
            raw = spline.fit_transform(np.clip(zs, lo, hi))  # K columns that sum to one: the intercept is in the span
            evals, evecs = np.linalg.eigh(raw.T @ raw / N_POP)
            R = evecs / np.sqrt(evals)

            def transform(Z, spline=spline, R=R, lo=lo, hi=hi):
                return spline.transform(np.clip((Z - self.z_mean) / self.z_sd, lo, hi)) @ R

            self._basis[(K, n)] = (transform, raw @ R)
        return self._basis[(K, n)]

    def omega(self, K: int, n: int, J: int | None) -> np.ndarray:
        """E[b b' e^2]: e the population pilot residual with J sieve terms, or the structural error if J is None."""
        if (K, n, J) not in self._omega:
            _, B = self.instruments(K, n)
            if J is None:
                e = self.s.hidden["u"]
            else:
                Psi = _basis(J, 1).fit(self.t).transform(self.t)
                e = self.s.y - Psi @ _sieve_2sls(Psi, self.s.y, B)
            self._omega[(K, n, J)] = (B * (e ** 2)[:, None]).T @ B / N_POP
        return self._omega[(K, n, J)]


def relative_eigenvalues(omega_hat: np.ndarray, omega_star: np.ndarray) -> tuple[float, float]:
    """Extreme eigenvalues of Omega_*^{1/2} Omega_hat^{-1} Omega_*^{1/2}."""
    L = np.linalg.cholesky(omega_star)
    M = np.linalg.solve(L, np.linalg.solve(L, omega_hat).T)  # L^{-1} Omega_hat L^{-T}
    e = np.linalg.eigvalsh((M + M.T) / 2)
    return float(1 / e[-1]), float(1 / e[0])


def compute() -> list[dict]:
    pops: dict[tuple, Population] = {}
    rows = []
    for u in units():
        cell = (u["law"], u["params"]["het"])
        if cell not in pops:
            pops[cell] = Population(u["law"], u["params"])
            print(f"population {cell}", flush=True)
        pop = pops[cell]
        s = simulate(u["design"], u["law"], n=u["n"], seed=u["seed"], **u["params"])
        crit = default_criterion(s)
        pilot = fit_sieve_iv(s.X, s.y, crit)  # the code's pilot
        r = s.y - pilot(s.X)
        K = default_n_instruments(s.n)
        transform, _ = pop.instruments(K, s.n)
        b = transform(s.Z)
        omega_hat = (b * (r ** 2)[:, None]).T @ b / s.n
        lo, hi = relative_eigenvalues(omega_hat, pop.omega(K, s.n, pilot.J))
        lo_eff, hi_eff = relative_eigenvalues(omega_hat, pop.omega(K, s.n, None))
        lo_lim, hi_lim = relative_eigenvalues(pop.omega(K, s.n, pilot.J), pop.omega(K, s.n, None))  # limit against efficient
        lo_sig, hi_sig = relative_eigenvalues(b.T @ b / s.n, np.eye(K))  # the sandwich of Corollary 2.5: no residuals
        lo_u, hi_u = relative_eigenvalues((b * (s.hidden["u"] ** 2)[:, None]).T @ b / s.n, pop.omega(K, s.n, None))  # no pilot
        rows.append(dict(law=u["law"], n=u["n"], seed=u["seed"], het=u["params"]["het"], K=K, K_code=crit.K, J=pilot.J,
                         lam_minus=lo, lam_plus=hi, lam_minus_eff=lo_eff, lam_plus_eff=hi_eff,
                         lim_minus=lo_lim, lim_plus=hi_lim,
                         sig_minus=lo_sig, sig_plus=hi_sig, u_minus=lo_u, u_plus=hi_u))
    ROWS.write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
    return rows


def report(rows: list[dict]) -> None:
    def line(label: str, rs: list[dict], a: str, b: str) -> str:
        lo, hi = np.array([r[a] for r in rs]), np.array([r[b] for r in rs])
        ratio = hi / lo
        inside = " | ".join(f"{100 * np.mean((lo >= x) & (hi <= y)):.0f}%" for x, y in BANDS)
        return (f"| {label} | {len(rs)} | {np.median(lo):.2f} | {np.median(hi):.2f} | {np.median(ratio):.1f} | "
                f"{np.quantile(ratio, 0.9):.1f} | {inside} |")

    head = ["| h | Law | n | Runs | λ₋, median | λ₊, median | λ₊/λ₋, median | λ₊/λ₋, 90th percentile | "
            + " | ".join(f"Runs inside [{x:.2f}, {y:.2f}]" for x, y in BANDS) + " |", "|---|---|---|---|---|---|---|---|" + "---|" * len(BANDS)]
    cells = defaultdict(list)
    for r in rows:
        cells[(r["het"], r["law"], r["n"])].append(r)

    def table(a: str, b: str) -> list[str]:
        L = list(head)
        for h in HETS:
            L.append(line(f"{h:g} | all | all", [r for r in rows if r["het"] == h], a, b))
        for h in HETS:
            for law in LAWS:
                for n in NS:
                    L.append(line(f"{h:g} | {law} | {n}", cells[(h, law, n)], a, b))
        return L

    Js = defaultdict(int)
    for r in rows:
        Js[r["J"]] += 1
    L = ["# Phase 8, part 3: the pilot weight against its limit", "",
         f"The {len(rows)} runs of the heteroskedastic design ({SEEDS} seeds per cell). λ₋ and λ₊ are the extreme eigenvalues of",
         "Ω\\*^{1/2} Ω̂^{-1} Ω\\*^{1/2}: the tightest constants for which the sandwich λ₋Ω\\*^{-1} ⪯ Ω̂^{-1} ⪯ λ₊Ω\\*^{-1} of the reading",
         "of Theorem 2 holds in that run. Ω̂ uses the run's own pilot residuals and a fixed, bounded instrument basis (population",
         "knots); see the docstring of `experiments/phase8_sandwich.py` for what is idealized.", "",
         "## Against the limit of the pilot weight (Remark 5 to Theorem 1)", "",
         "Ω\\* = E[bb'(y − f_J(X))²], with f_J the population sieve-2SLS curve with the run's number of terms.", ""]
    L += table("lam_minus", "lam_plus")
    L += ["", "## Against the efficient weight", "", "Ω\\* = E[bb'u²], which the pilot weight estimates only if the pilot is consistent.", ""]
    L += table("lam_minus_eff", "lam_plus_eff")
    L += ["", "## With the true errors in place of the pilot residuals", "",
          "Ω̂ computed with u, against E[bb'u²]: the sampling error of a robust weight matrix with no pilot in it.", ""]
    L += table("u_minus", "u_plus")
    L += ["", "## The second moment of the instruments (the sandwich of Corollary 2.5)", "",
          "Σ̂ = n⁻¹Σ b bᵀ against the identity: no residuals at all.", ""]
    L += table("sig_minus", "sig_plus")
    L += ["", "## The limit itself against the efficient weight", "",
          "Extreme eigenvalues of Ω^{1/2} Ω\\*_J^{-1} Ω^{1/2}, population quantities (no sampling error of the run): how far the",
          "pseudo-true pilot is from the truth, by cell (range over the J chosen in that cell).", "",
          "| h | Law | n | λ₋, range | λ₊, range |", "|---|---|---|---|---|"]
    for h in HETS:
        for law in LAWS:
            for n in NS:
                rs = cells[(h, law, n)]
                lo, hi = [r["lim_minus"] for r in rs], [r["lim_plus"] for r in rs]
                L.append(f"| {h:g} | {law} | {n} | {min(lo):.2f}–{max(lo):.2f} | {min(hi):.2f}–{max(hi):.2f} |")
    L += ["", "Number of sieve terms chosen by cross-validation: " + ", ".join(f"J = {j} in {c} runs" for j, c in sorted(Js.items())) + "."]
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {REPORT}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    report(compute())
