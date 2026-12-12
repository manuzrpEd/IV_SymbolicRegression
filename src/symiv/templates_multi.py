"""A template list for d >= 2 positive regressors: the textbook forms of production and demand analysis.

As in `symiv.templates` (one regressor), each template is a formula whose constants are free, scored like any other
candidate. Every placeholder constant is a float that SymPy keeps, and `symiv.expressions.parametrize` makes each
occurrence its own free constant. So a form with a constant that appears twice in the textbook (the common exponent
of a CES) is here the form with one constant per occurrence, which is also what the search can write: the CES of the
list is (a_1 x_1^r_1 + ... + a_d x_d^r_d)^s with 2 d + 1 constants, and it nests the CES proper (r_j = r).

    linear          a + sum_j b_j x_j                                      1 + d constants
    addlog          a + sum_j b_j log x_j        (Cobb-Douglas in logs)    1 + d
    cobb_douglas    A prod_j x_j^b_j             (Cobb-Douglas in levels)  1 + d
    addpower        a + sum_j b_j x_j^c_j                                  1 + 2 d
    ces             (sum_j a_j x_j^r_j)^s                                  1 + 2 d
    quadlog         a + sum_j (b_j log x_j + c_j log^2 x_j)                1 + 2 d
    translog_cross  addlog + sum_{i<j} c_ij log x_i log x_j                1 + d + d (d - 1) / 2
    translog        quadlog + sum_{i<j} c_ij log x_i log x_j               1 + 2 d + d (d - 1) / 2

For d = 1 use `symiv.templates.TEMPLATES`; `templates_for(1)` returns it.
"""

from __future__ import annotations

from itertools import combinations

from symiv.templates import TEMPLATES


def templates_for(d: int) -> dict[str, str]:
    """Name -> formula in x0..x{d-1}."""
    if d == 1:
        return dict(TEMPLATES)
    x = [f"x{j}" for j in range(d)]
    lg = [f"log({v})" for v in x]
    addlog = "0.5 + " + " + ".join(f"0.5*{t}" for t in lg)
    quadlog = addlog + " - " + " - ".join(f"0.2*{t}**2" for t in lg)
    cross = " + ".join(f"0.2*{lg[i]}*{lg[j]}" for i, j in combinations(range(d), 2))
    return {
        "linear": "0.5 + " + " + ".join(f"0.5*{v}" for v in x),
        "addlog": addlog,
        "cobb_douglas": "1.5*" + "*".join(f"{v}**0.5" for v in x),
        "addpower": "0.5 + " + " + ".join(f"0.5*{v}**0.5" for v in x),
        "ces": "(" + " + ".join(f"0.5*{v}**0.5" for v in x) + ")**1.5",
        "quadlog": quadlog,
        "translog_cross": addlog + " + " + cross,
        "translog": quadlog + " + " + cross,
    }


def template_candidates(d: int) -> list[str]:
    return list(templates_for(d).values())
