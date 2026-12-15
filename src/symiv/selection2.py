"""The selection rule S2, the verdict V2 and the reported estimate R2 of the procedure P.

The candidates of P in a sample of n observations, d regressors and K moments are refitted by GMM; a candidate c has
its J statistic, p constants, `nodes` nodes, the score of `symiv.selection.score`

    score(c) = J + p ln n + 0.5 nodes ln(9 + d)

and `dist_cf`, the root mean square over the sample of (fitted formula - control-function first-step fit), divided by
the standard deviation of the first-step fit over the sample.

    original rule   minimise score(c)
    S2              minimise score(c) + LAMBDA ln(n) dist_cf(c)^2
    V2              for the formula S2 selects: positive iff J <= the (1 - LEVEL) quantile of chi2(K - p)
                    (taken as passed when K - p <= 0) and dist_cf <= TAU
    R2              the S2 formula if V2 is positive, otherwise the control-function spline

Ties in both rules: fewer constants, then fewer nodes, then the order of the candidates. A candidate without a finite
score, without a fitted formula or without a finite dist_cf cannot be selected by S2.

The constants were chosen by exploration on the samples of two finished evaluations (see `experiments/phase30.py`,
which tests the rule on new samples); they are fixed here.

A candidate is a mapping with the keys `score`, `J`, `p`, `nodes`, `fitted`, `dist_cf` (the records of
`experiments/phase29_candidates.py`).
"""

from __future__ import annotations

import math
from typing import Mapping, Sequence

from scipy.stats import chi2

LAMBDA = 50.0  # weight of ln(n) dist_cf^2 in S2
TAU = 0.1  # V2: the largest distance from the first step, in sd of the first-step fit
LEVEL = 0.05  # V2: level of the J test


def _finite(x) -> bool:
    return x is not None and math.isfinite(float(x))


def score2(score: float, n: int, dist_cf: float) -> float:
    """The criterion of S2: the original score plus LAMBDA ln(n) dist_cf^2."""
    return float(score) + LAMBDA * math.log(n) * float(dist_cf) ** 2


def select_original(cands: Sequence[Mapping]) -> Mapping | None:
    """The original rule: the smallest (score, p, nodes) among the candidates with a finite score and a fitted formula."""
    fin = [c for c in cands if _finite(c.get("score")) and c.get("fitted") is not None]
    return min(fin, key=lambda c: (c["score"], c["p"], c["nodes"])) if fin else None


def select2(cands: Sequence[Mapping], n: int) -> Mapping | None:
    """S2: the smallest (score2, p, nodes) among the candidates with a finite score, a fitted formula and a finite dist_cf."""
    fin = [c for c in cands if _finite(c.get("score")) and c.get("fitted") is not None and _finite(c.get("dist_cf"))]
    return min(fin, key=lambda c: (score2(c["score"], n, c["dist_cf"]), c["p"], c["nodes"])) if fin else None


def j_critical(K: int, p: int) -> float:
    """The (1 - LEVEL) quantile of chi2(K - p); infinite when K - p <= 0 (the J test cannot reject)."""
    return float(chi2.ppf(1.0 - LEVEL, K - p)) if K - p > 0 else math.inf


def verdict2(c: Mapping | None, K: int) -> bool:
    """V2 for the candidate S2 selected (False when there is none)."""
    if c is None or not _finite(c.get("J")) or not _finite(c.get("dist_cf")):
        return False
    return bool(float(c["J"]) <= j_critical(K, int(c["p"])) and float(c["dist_cf"]) <= TAU)
