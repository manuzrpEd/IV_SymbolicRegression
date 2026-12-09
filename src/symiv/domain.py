"""Domain checks for a fitted formula in one regressor, and derivatives at the kinks of max/min terms.

The selection discards a candidate whose residuals are not finite at the sample points. That says nothing about a
pole between two sample points, a logarithm that stops being defined just outside the sample, or a budget share
that leaves [0, 1]. `check_domain` examines a fitted formula (every constant a number) on a stated interval
[lo, hi] of its regressor x0:

- non-finite values on a dense grid of the interval;
- denominators: every base of a power with a negative exponent, as SymPy writes a division. A sign change or a
  zero of the base in the interval is a pole (or a removable singularity; the check does not tell them apart);
- arguments of a logarithm, and bases of a power whose exponent is not an integer (a non-integer number or an
  expression in x0): they must be positive, and a point of the interval where one is zero or negative is reported;
- kinks: the points where two arguments of a Max or Min are equal (and the zeros of the argument of an Abs). A
  kink is "active" when the one-sided derivatives of the whole formula differ there; an inactive one belongs to a
  branch that another Max or Min hides;
- for a budget share (`share=True`): the minimum and maximum of the formula on the interval and the sub-intervals
  where it is below 0 or above 1.

Sign changes are located on the grid and refined by bisection, so a subexpression that touches zero between two
grid points without changing sign (a double root) is found only if a grid point is within `zero_tol` of it. The
check is numerical and is not a proof that the formula is regular on the interval.

Derivatives at kinks (the convention of `derivative`). A formula with a Max or Min has a left and a right
derivative at an active kink and no derivative there. At a point t farther than `tol` from every active kink the
derivative is the ordinary one, computed by a central difference with step h < tol (the stencil does not cross a
kink). At a point within `tol` of an active kink k the derivative is reported as undefined (`value` is None) and
both one-sided derivatives at the kink are returned, `left` = lim f'(s) as s increases to k and `right` = lim
f'(s) as s decreases to k, each computed by a one-sided difference that stays on its side of k. A quantity built
from the derivative (an elasticity) is then reported as the pair. The default tol is 0.01 in the units of x0.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np
import sympy as sp

X0 = sp.Symbol("x0")


def _canon(expr) -> sp.Expr:
    e = sp.sympify(expr)
    return e.xreplace({s: X0 for s in e.free_symbols if s.name == "x0"})


def _fn(expr: sp.Expr):
    f = sp.lambdify(X0, expr, modules="numpy")

    def g(t):
        t = np.asarray(t, dtype=float)
        with np.errstate(all="ignore"):
            out = f(t)
        try:
            return np.broadcast_to(np.asarray(out, dtype=float), t.shape).copy()
        except (TypeError, ValueError):  # a complex value: not a real number
            out = np.broadcast_to(np.asarray(out, dtype=complex), t.shape)
            return np.where(np.abs(out.imag) < 1e-12, out.real, np.nan)
    return g


def _is_integer_exponent(e: sp.Expr) -> bool:
    return bool(e.is_Integer)  # a Float exponent, even 2.0, is a free constant of the formula and not structural


def subexpressions(expr) -> dict[str, list[sp.Expr]]:
    """The parts of a formula on which its domain depends: `denominators`, `log_arguments`, `power_bases` (bases of
    powers with a non-integer or variable exponent), `kink_differences` (a - b for two arguments of a Max or Min, and
    the argument of an Abs)."""
    expr = _canon(expr)
    out = dict(denominators=[], log_arguments=[], power_bases=[], kink_differences=[])

    def add(key, e):
        if e.free_symbols and all(e != o for o in out[key]):
            out[key].append(e)

    for node in sp.preorder_traversal(expr):
        if isinstance(node, sp.Pow):
            base, ex = node.args
            if ex.is_number and ex.is_negative:
                add("denominators", base)
            elif not ex.is_number and ex.could_extract_minus_sign():
                add("denominators", base)
            if not _is_integer_exponent(ex):
                add("power_bases", base)
        elif isinstance(node, sp.log):
            add("log_arguments", node.args[0])
        elif isinstance(node, (sp.Max, sp.Min)):
            a = list(node.args)
            for i in range(len(a)):
                for j in range(i + 1, len(a)):
                    add("kink_differences", a[i] - a[j])
        elif isinstance(node, sp.Abs):
            add("kink_differences", node.args[0])
    return out


def _roots(g, grid: np.ndarray, zero_tol: float = 1e-12) -> list[float]:
    """Points of the grid interval where g changes sign or is zero, refined by bisection."""
    v = g(grid)
    roots: list[float] = []
    for i in range(len(grid)):
        if np.isfinite(v[i]) and abs(v[i]) <= zero_tol:
            roots.append(float(grid[i]))
    for i in range(len(grid) - 1):
        a, b = v[i], v[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a * b < 0:
            lo, hi, flo = grid[i], grid[i + 1], a
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                fm = float(g(np.array([mid]))[0])
                if not np.isfinite(fm):
                    break
                if flo * fm <= 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            roots.append(float(0.5 * (lo + hi)))
    roots.sort()
    merged: list[float] = []
    for r in roots:
        if not merged or r - merged[-1] > 1e-9 * max(1.0, abs(r)):
            merged.append(r)
    return merged


def _segments(mask: np.ndarray, grid: np.ndarray) -> list[tuple[float, float]]:
    out, start = [], None
    for i, m in enumerate(mask):
        if m and start is None:
            start = grid[i]
        if not m and start is not None:
            out.append((float(start), float(grid[i - 1])))
            start = None
    if start is not None:
        out.append((float(start), float(grid[-1])))
    return out


def one_sided(f, t: float, h: float = 1e-4) -> tuple[float, float]:
    """Left and right derivatives of f at t by second-order one-sided differences with step h."""
    v = f(np.array([t - 2 * h, t - h, t, t + h, t + 2 * h]))
    return float((3 * v[2] - 4 * v[1] + v[0]) / (2 * h)), float((-3 * v[2] + 4 * v[3] - v[4]) / (2 * h))


@dataclass
class DomainReport:
    expr: str
    lo: float
    hi: float
    n_grid: int
    nonfinite: list[tuple[float, float]] = field(default_factory=list)  # sub-intervals of the grid with non-finite values
    poles: list[dict] = field(default_factory=list)  # dict(denominator, at): zeros of a denominator
    invalid_log: list[dict] = field(default_factory=list)  # dict(argument, where): argument <= 0
    invalid_power: list[dict] = field(default_factory=list)  # dict(base, where): base <= 0 under a non-integer power
    kinks: list[dict] = field(default_factory=list)  # dict(at, active, left, right)
    minimum: float = float("nan")
    maximum: float = float("nan")
    share_below_0: list[tuple[float, float]] = field(default_factory=list)
    share_above_1: list[tuple[float, float]] = field(default_factory=list)
    share_checked: bool = False

    @property
    def violations(self) -> list[str]:
        v = []
        if self.nonfinite:
            v.append("non-finite on " + ", ".join(f"[{a:.4g}, {b:.4g}]" for a, b in self.nonfinite))
        v += [f"denominator {p['denominator']} is zero at {p['at']:.5g}" for p in self.poles]
        v += [f"log argument {p['argument']} is not positive on " + ", ".join(f"[{a:.4g}, {b:.4g}]" for a, b in p["where"]) for p in self.invalid_log]
        v += [f"base {p['base']} of a non-integer power is not positive on " + ", ".join(f"[{a:.4g}, {b:.4g}]" for a, b in p["where"])
              for p in self.invalid_power]
        if self.share_checked:
            if self.share_below_0:
                v.append("share below 0 on " + ", ".join(f"[{a:.4g}, {b:.4g}]" for a, b in self.share_below_0))
            if self.share_above_1:
                v.append("share above 1 on " + ", ".join(f"[{a:.4g}, {b:.4g}]" for a, b in self.share_above_1))
        return v

    @property
    def ok(self) -> bool:
        return not self.violations

    @property
    def active_kinks(self) -> list[float]:
        return [k["at"] for k in self.kinks if k["active"]]

    def to_dict(self) -> dict:
        return asdict(self) | dict(violations=self.violations, ok=self.ok)


def check_domain(expr, lo: float, hi: float, share: bool = False, n_grid: int = 4001, kink_tol: float = 1e-6) -> DomainReport:
    """Examine a fitted formula in x0 on [lo, hi] (module docstring). `share`: also require values in [0, 1]."""
    e = _canon(expr)
    if not lo < hi:
        raise ValueError("the interval needs lo < hi")
    grid = np.linspace(lo, hi, n_grid)
    f = _fn(e)
    vals = f(grid)
    rep = DomainReport(str(e), float(lo), float(hi), n_grid)
    rep.nonfinite = _segments(~np.isfinite(vals), grid)
    parts = subexpressions(e)
    for d in parts["denominators"]:
        for r in _roots(_fn(d), grid):
            rep.poles.append(dict(denominator=str(d), at=r))
    for key, name, store in (("log_arguments", "argument", rep.invalid_log), ("power_bases", "base", rep.invalid_power)):
        for a in parts[key]:
            g = _fn(a)
            v = g(grid)
            bad = ~(v > 0)
            if bad.any():
                store.append({name: str(a), "where": _segments(bad, grid)})
            else:  # a zero between grid points
                for r in _roots(g, grid):
                    store.append({name: str(a), "where": [(r, r)]})
    seen: list[float] = []
    for d in parts["kink_differences"]:
        for r in _roots(_fn(d), grid):
            if any(abs(r - s) < 1e-9 for s in seen):
                continue
            seen.append(r)
            left, right = one_sided(f, r, h=min(1e-4, (hi - lo) / n_grid))
            active = bool(np.isfinite(left) and np.isfinite(right) and abs(left - right) > kink_tol * max(1.0, abs(left), abs(right)))
            rep.kinks.append(dict(at=r, active=active, left=left, right=right))
    rep.kinks.sort(key=lambda k: k["at"])
    finite = vals[np.isfinite(vals)]
    if finite.size:
        rep.minimum, rep.maximum = float(finite.min()), float(finite.max())
    if share:
        rep.share_checked = True
        rep.share_below_0 = _segments(vals < 0, grid)
        rep.share_above_1 = _segments(vals > 1, grid)
    return rep


def derivative(expr, t: float, kinks: list[float] | None = None, tol: float = 0.01, h: float = 1e-4, lo: float | None = None,
               hi: float | None = None) -> dict:
    """The derivative of a fitted formula at t under the convention of the module docstring.

    `kinks`: the active kinks (default: those found by `check_domain` on [lo, hi], or on [t - 1, t + 1]).
    Returns dict(value, left, right, near_kink, kink): `value` is None when t is within `tol` of an active kink, and
    `left`, `right` are then the one-sided derivatives at that kink; otherwise the three coincide."""
    if h >= tol:
        raise ValueError("the step h must be smaller than tol")
    e = _canon(expr)
    f = _fn(e)
    if kinks is None:
        kinks = check_domain(e, t - 1.0 if lo is None else lo, t + 1.0 if hi is None else hi).active_kinks
    near = [k for k in kinks if abs(t - k) <= tol]
    if near:
        k = min(near, key=lambda k: abs(t - k))
        left, right = one_sided(f, k, h)
        return dict(value=None, left=left, right=right, near_kink=True, kink=float(k))
    v = f(np.array([t - h, t + h]))
    d = float((v[1] - v[0]) / (2 * h))
    return dict(value=d, left=d, right=d, near_kink=False, kink=None)
