"""The procedure with one endogenous and one exogenous regressor, on a simulated sample (no search: no Julia needed).

    python examples/tested_average_exogenous.py

A budget share y as a function of expenditure x0 (endogenous; instrument z) and household size x1 (exogenous, 1 to 6):
y = 0.4 - 0.10 log x0 + 0.05 log x1 + error, the error correlated with the first-stage residual of log x0. The call
reports the average of the closed forms that pass the two tests among the five best by BIC, or the control-function spline
if none passes, with the interval that repeats the tests in every resample (about half a minute with 99 resamples).
"""

import numpy as np

from symiv.metrics_multi import log_gradient
from symiv.tested_average_x import fit_tested_average_x

rng = np.random.default_rng(0)
n = 1000
z = rng.standard_normal(n)  # the instrument of expenditure
size = rng.integers(1, 7, n).astype(float)  # exogenous: its own instrument
v, e = rng.standard_normal(n), rng.standard_normal(n)
x0 = np.exp(0.5 * z + 0.2 * np.log(size) - 0.25 + 0.4 * v)  # median of order one
y = 0.4 - 0.10 * np.log(x0) + 0.05 * np.log(size) + 0.05 * v + 0.05 * e  # v in the error: x0 is endogenous

X = np.column_stack([x0, size])
Z = np.column_stack([z, size])  # the instruments AND the exogenous regressor

point = np.array([[np.median(x0), 3.0]])  # the median household, three members


def elasticity(g):
    """Expenditure elasticity of the good, 1 + (dy / dlog x0) / y, and the effect of log size on the share, at `point`."""
    D = log_gradient(g, point, 1e-3)
    return np.array([1 + D[0, 0] / g(point)[0], D[0, 1]])


r = fit_tested_average_x(X, y, Z, elasticity, exogenous=[1], n_boot=99, seed=1)
print(r.summary())
print("tested forms (BIC order):")
for f in r.forms:
    print(f"  {'pass' if f.passed else 'fail'}  lack of fit p = {f.lack_of_fit[2]:.3f}  J p = {f.J[2]:.3f}  {f.expr}")
truth = np.array([1 - 0.10 / (0.4 - 0.10 * np.log(point[0, 0]) + 0.05 * np.log(3.0)), 0.05])
for name, t, est, lo, hi in zip(("elasticity", "size effect"), truth, r.estimate, r.lower, r.upper):
    print(f"{name}: {est:.3f} [{lo:.3f}, {hi:.3f}]   truth {t:.3f}")
print(f"richer spline: {np.round(r.richer_estimate, 3)}, lower {np.round(r.richer_lower, 3)}, upper {np.round(r.richer_upper, 3)}")
print(f"share of resamples in which no form passed: {r.fell:.2f}")
