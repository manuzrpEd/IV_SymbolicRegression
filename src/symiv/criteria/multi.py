"""Instrument functions b(z) for several regressors, with a number of moments that stays small at small n.

One instrument column (one regressor with one instrument): `gmm_criterion(Z)`, the criterion of the evaluations
with one regressor, unchanged (additive cubic B-splines, K = max(8, round(n^(1/3))) columns).

q > 1 instrument columns. `symiv.criteria.gmm_criterion(Z, basis="poly", degree=4)`, which the earlier runs with two
regressors used (`phase4.default_criterion`), has 15 moments for q = 2 and 35 for q = 3 at every n: too many at
n = 250, and no more at n = 4,000. Here:

  additive part   cubic B-splines with quantile knots in each column of z, m = max(4, round(K1 / sqrt(q))) columns
                  each, K1 = max(8, round(n^(1/3))) the number of the one-regressor criterion;
  interactions    the products z_i z_j, i < j, of the standardized columns at every n; and, from n = 1,000, every
                  monomial of total degree 3 in at least two columns (z_i^2 z_j, z_i z_j z_l).

The interactions are what identifies an interaction of the regressors (the cross term of a translog, the curvature
of a CES): an additive basis in z has no moment for it. The columns are orthonormalized, as in `gmm_criterion`.
Number of moments K (`n_moments`):

      n        250   500   1,000   2,000   4,000
      q = 1      8     8      10      13      16
      q = 2     12    12      16      20      24
      q = 3     16    16      26      32      35
"""

from __future__ import annotations

from itertools import combinations, combinations_with_replacement

import numpy as np

from symiv.criteria.criterion import MomentCriterion, gmm_criterion
from symiv.criteria.instruments import as_2d, default_n_instruments, orthonormalize, spline_basis, standardize

CUBIC_FROM = 1000  # the sample size from which the monomials of degree 3 enter


def columns_per_instrument(n: int, q: int) -> int:
    return max(4, int(round(default_n_instruments(n) / np.sqrt(q))))


def interaction_columns(Z: np.ndarray, cubic: bool) -> np.ndarray:
    """Products of the standardized columns of Z: z_i z_j (i < j); with `cubic`, also the monomials of total
    degree 3 that involve at least two columns."""
    Zs = standardize(Z)
    q = Zs.shape[1]
    cols = [Zs[:, i] * Zs[:, j] for i, j in combinations(range(q), 2)]
    if cubic:
        cols += [Zs[:, i] * Zs[:, j] * Zs[:, l] for i, j, l in combinations_with_replacement(range(q), 3) if len({i, j, l}) > 1]
    return np.column_stack(cols) if cols else np.empty((len(Zs), 0))


def multi_criterion(Z: np.ndarray, cubic_from: int = CUBIC_FROM) -> MomentCriterion:
    """The GMM criterion with the instrument functions of the module docstring."""
    Z = as_2d(Z)
    n, q = Z.shape
    if q == 1:
        return gmm_criterion(Z)
    B = np.hstack([spline_basis(Z, q * columns_per_instrument(n, q)), interaction_columns(Z, n >= cubic_from)])
    return MomentCriterion(orthonormalize(B), "gmm")


def n_moments(n: int, q: int, cubic_from: int = CUBIC_FROM) -> int:
    """K of `multi_criterion` for continuous instruments (no collinear column other than the intercepts)."""
    if q == 1:
        return default_n_instruments(n)
    pairs = q * (q - 1) // 2
    cubic = (q * (q + 1) * (q + 2) // 6 - q) if n >= cubic_from else 0
    return 1 + q * (columns_per_instrument(n, q) - 1) + pairs + cubic
