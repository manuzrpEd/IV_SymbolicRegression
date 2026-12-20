"""The designs of `symiv.dgp.multi_designs`: moments, valid instruments, and where the control-function condition holds."""

import numpy as np
import pytest

from symiv.dgp.laws import Law
from symiv.dgp.multi import simulate_multi
from symiv.dgp.multi_designs import DESIGNS, HFS_A, simulate_design
from symiv.expressions import parametrize

N = 200_000


def make(d):
    f = parametrize(" + ".join(f"1.5*log(x{j})" for j in range(d)), d)
    return Law("lin", d, f.form, f.params, tuple(float(v) for v in f.values), None)


def r2(y, D):
    D = np.column_stack([np.ones(len(y)), D])
    r = y - D @ np.linalg.lstsq(D, y, rcond=None)[0]
    return 1.0 - r.var() / y.var()


@pytest.mark.parametrize("design", DESIGNS)
@pytest.mark.parametrize("d", (1, 3))
def test_moments_and_valid_instruments(design, d):
    s = simulate_design(make(d), N, 0, design)
    u, t = s.hidden["u"], np.log(s.X)
    assert np.allclose(t.var(axis=0), 2.0, atol=0.05)
    assert abs(u.var() - (0.8**2 + 0.5**2)) < 0.03
    Zs = (s.Z - s.Z.mean(0)) / s.Z.std(0)
    funcs = np.column_stack([Zs, Zs**2, np.sin(2 * Zs)])
    assert r2(u, funcs) < 5e-4  # E[u | Z] = 0: no function of z predicts u
    assert np.allclose(s.hidden["v"].var(axis=0), 1.0, atol=0.04)


def test_base_is_the_earlier_design():
    a, b = simulate_design(make(2), 300, 5, "base", tag="t"), simulate_multi(make(2), 300, 5, "hom", tag="t")
    assert np.array_equal(a.X, b.X) and np.array_equal(a.y, b.y) and np.array_equal(a.Z, b.Z)


def test_the_control_function_condition():
    """Given an additive function of v, products of v and z predict u only where the condition fails."""
    gain = {}
    for design in DESIGNS:
        s = simulate_design(make(2), N, 1, design)
        v, z, u = s.hidden["v"], s.Z, s.hidden["u"]
        add = np.column_stack([v, v**2, v**3, np.abs(v)])
        prod = np.column_stack([v[:, j] * g for j in range(2) for g in (z[:, j], z[:, j] ** 2)])
        gain[design] = r2(u, np.column_stack([add, prod])) - r2(u, add)
    assert gain["base"] < 5e-4 and gain["skew"] < 5e-4
    assert gain["hfs"] > 0.02
    s = simulate_design(make(2), N, 1, "hfs")
    nu = s.hidden["v"] * np.exp(-HFS_A * s.Z + HFS_A**2)
    assert r2(s.hidden["u"], nu) > 0.7


def test_distinct_and_reproducible():
    a, b = simulate_design(make(1), 200, 0, "skew"), simulate_design(make(1), 200, 0, "skew")
    c, f = simulate_design(make(1), 200, 1, "skew"), simulate_design(make(1), 200, 0, "skew", purpose="fresh")
    assert np.array_equal(a.y, b.y)
    assert not np.array_equal(a.X, c.X) and not np.array_equal(a.X, f.X)
    with pytest.raises(ValueError):
        simulate_design(make(1), 200, 0, "other")
