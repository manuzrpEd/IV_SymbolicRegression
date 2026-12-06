"""Structural laws f0 for the Monte Carlo (README §8.1)."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
import sympy as sp

from symiv.expressions import ParametricForm, variables


@dataclass(frozen=True)
class Law:
    """A structural law f0(x; theta0) with known parametric form."""

    name: str
    dim: int
    form: sp.Expr
    params: tuple[sp.Symbol, ...]
    values: tuple[float, ...]
    # The fewest free constants of an expression tree that equals the law, when that is more than len(params). A
    # search writes every constant as a free one, so a law written with a structural 1, as a*log(1 + b*x) is, needs
    # a tree with three constants (a*log(c + b*x)); the recovery criterion counts against this number.
    tree_constants: int | None = None

    @property
    def n_constants(self) -> int:
        return len(self.params)

    @property
    def recovery_constants(self) -> int:
        return self.n_constants if self.tree_constants is None else self.tree_constants

    @property
    def parametric(self) -> ParametricForm:
        return ParametricForm(self.form, self.params, np.array(self.values, dtype=float), variables(self.dim))

    @property
    def expr(self) -> sp.Expr:
        """f0 with the true constants substituted."""
        return self.form.xreplace({p: sp.Float(v) for p, v in zip(self.params, self.values)})

    def __call__(self, X: np.ndarray) -> np.ndarray:
        return self.parametric(X)


_x0, _x1 = variables(2)
_a, _b, _c, _theta, _A, _alpha, _beta = sp.symbols("a b c theta A alpha beta")

LAWS: dict[str, Law] = {
    # In any finite library: library-based sparse IV should also succeed.
    "log": Law("log", 1, _a + _b * sp.log(_x0), (_a, _b), (1.0, 2.0)),
    # Outside any finite library (nonlinear in a parameter). Constants avoid coincidences (e.g. beta = 2 alpha, A = 1)
    # that would let a simpler formula reproduce the law exactly.
    "power": Law("power", 1, _a * _x0**_theta, (_a, _theta), (2.0, 0.7)),
    "kink": Law("kink", 1, _a * _x0 + _b * sp.Max(_x0 - _c, 0), (_a, _b, _c), (1.0, -0.8, 1.5)),
    "saturation": Law("saturation", 1, _a * _x0 / (_b + _x0), (_a, _b), (3.0, 1.0)),
    "cobb_douglas": Law(
        "cobb_douglas", 2, _A * _x0**_alpha * _x1**_beta, (_A, _alpha, _beta), (1.5, 0.3, 0.5)
    ),
    # Phase 6 environments (README §8.2). Demand curves, decreasing in the price (design D6):
    "demand_iso": Law("demand_iso", 1, _a * _x0**_theta, (_a, _theta), (3.0, -0.5)),  # constant elasticity
    "demand_log": Law("demand_log", 1, _a + _b * sp.log(_x0), (_a, _b), (6.0, -1.5)),  # in the library
    "demand_hyper": Law("demand_hyper", 1, _a / (_b + _x0), (_a, _b), (6.0, 1.0)),
    # Labour supply, backward-bending in the wage (design D1 with a weaker shifter):
    "hump": Law("hump", 1, _A * _x0 * sp.exp(-_b * _x0), (_A, _b), (8.0, 0.5)),
    "quadlog": Law("quadlog", 1, _a + _b * sp.log(_x0) + _c * sp.log(_x0) ** 2, (_a, _b, _c), (5.0, 2.0, -0.6)),  # in the library
    # The same quadratic with its peak at the median wage, so that the backward bend is inside the data.
    "quadlog_mid": Law("quadlog_mid", 1, _a + _b * sp.log(_x0) + _c * sp.log(_x0) ** 2, (_a, _b, _c), (5.0, 0.5, -0.6)),
    # Held-out laws (experiments/phase9.py): fixed before any run and used in no earlier experiment, so that no
    # choice of the method (penalty, structure weight, weight matrix, templates) was made with them in view. None is
    # in the template library; `inverse` is in the term library of the library baseline, the other three are not.
    "log1p": Law("log1p", 1, _a * sp.log(1 + _b * _x0), (_a, _b), (2.0, 1.5), tree_constants=3),
    "inverse": Law("inverse", 1, _a + _b / _x0, (_a, _b), (3.0, -1.2)),
    "expsat": Law("expsat", 1, _a * (1 - sp.exp(-_b * _x0)), (_a, _b), (3.0, 0.8), tree_constants=3),
    "shiftpower": Law("shiftpower", 1, _a + _b * _x0**_theta, (_a, _b, _theta), (1.0, 2.0, 0.4)),
}


def get_law(name: str, **values: float) -> Law:
    """A law from LAWS, optionally with different true constants (by parameter name)."""
    law = LAWS[name]
    names = [p.name for p in law.params]
    unknown = set(values) - set(names)
    if unknown:
        raise ValueError(f"law {name!r} has parameters {names}, not {sorted(unknown)}")
    return replace(law, values=tuple(float(values.get(n, v)) for n, v in zip(names, law.values)))
