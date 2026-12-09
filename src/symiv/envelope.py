"""The range of a functional over the constants of one form that a test does not reject.

The report of `symiv.identification` compares one fit per accepted form, the constants that minimize its S
statistic. A form can hold other constants that the same test accepts and whose functions differ. For one form s,
a statistic T(theta) (by default the Anderson-Rubin statistic of the report, with its two guards) and a critical
value c, the accepted constants are

    A_s = {theta in [-C, C]^p : T(theta) <= c},

and for a scalar functional g this module computes approximate extrema

    lo = min {g(theta) : theta in A_s},        hi = max {g(theta) : theta in A_s}.

How. Three sources of points of A_s, then a local constrained search from each:

1. the minimizer of T (given by the caller, improved by a local search here);
2. random starts: points drawn uniformly in the cube, each moved by a local minimization of T and kept if it
   ends in A_s (this is what can find a part of A_s that is not connected to the minimizer), and points on rays
   from the minimizer in random directions, at nine tenths of the way to where the ray leaves A_s;
3. from every such point, SLSQP maximizes and minimizes g subject to T(theta) <= c and the cube; a result that
   is not accepted is pulled back along the segment to its start until it is;
4. a continuation from the minimizer in both directions: the value v of g is stepped away from g at the
   minimizer, at each step T is minimized subject to g(theta) = v from the previous solution, and the last v
   whose profile is accepted is refined by bisection (the construction of `identification.ar_interval`, for a
   functional instead of a coordinate).

Every point that enters lo or hi has been checked to satisfy T(theta) <= c inside the cube. The computed range
is therefore an INNER approximation: the true range contains it and can be wider. Nothing here proves that it
is not.

What is reported besides the two ends:

- `empty`: no accepted point was found (the form is rejected at the minimum that the searches reach);
- `lo_at_bound`, `hi_at_bound`: the constants that attain the end have a coordinate at the bound C of the cube,
  so the end is set by the cube and not by the data;
- `lo_uncertain`, `hi_uncertain`: the numerical-uncertainty flag. The multistart search (3) and the continuation
  (4) are two different computations of the same end. The flag is raised when they differ by more than `rtol`
  times the width of the range, or when fewer than two starts of (3) come within that tolerance of the end.
  A flagged end is still a valid inner value; it is the claim "this is the extremum" that is in doubt.

Functionals (`value_at`, `derivative_at`, `elasticity_at`, `distance_to`) are built for a `ParametricForm`. The
elasticity of a share equation is the F3 of `experiments/phase17_enigh.py`: 1 + f'(t)/f(t) with t the log of
expenditure and f' a central difference with step 1e-4.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize

from symiv.criteria import MomentCriterion
from symiv.expressions import ParametricForm
from symiv.identification import ar_statistic

H_DERIVATIVE = 1e-4  # the step of phase17_enigh.H1
_BIG = 1e7


# ------------------------------------------------------------------ the statistic of the report


def report_guards(y: np.ndarray, residuals: np.ndarray, envelope_factor: float = 3.0, cap_factor: float = 5.0) -> dict:
    """The two guards of `identification_report` as keyword arguments of `ar_statistic`.

    envelope = envelope_factor * max|y|. cap = max(c_n * max(1.4826 * median|r|, 1e-8 sd(y)), 99.5% quantile of |r|)
    with c_n = max(cap_factor, sqrt(2 ln n)) and r the residuals of the form at its two-step GMM fit.
    """
    n = len(y)
    a = np.abs(residuals)
    cap_n = max(cap_factor, float(np.sqrt(2 * np.log(n))))
    cap = max(cap_n * max(1.4826 * float(np.median(a)), 1e-8 * float(np.std(y))), float(np.quantile(a, 0.995)))
    return dict(envelope=envelope_factor * float(np.max(np.abs(y))), cap=cap)


def ar_objective(form: ParametricForm, X: np.ndarray, y: np.ndarray, crit: MomentCriterion, envelope: float | None = None,
                 cap: float | None = None) -> Callable[[np.ndarray], float]:
    """theta -> the Anderson-Rubin statistic of `form` at theta, with the guards given (none: the conventional one)."""
    def stat(theta):
        try:
            return ar_statistic(form, X, y, crit, np.asarray(theta, dtype=float), envelope, None, cap)
        except (np.linalg.LinAlgError, ValueError):  # a weight matrix with non-finite entries: not accepted
            return np.inf

    return stat


# ------------------------------------------------------------------ functionals


def _point(x) -> np.ndarray:
    return np.atleast_2d(np.asarray(x, dtype=float))


def value_at(form: ParametricForm, x) -> Callable[[np.ndarray], float]:
    """theta -> f(x; theta) at one point x (a number for one regressor, a vector for several)."""
    P = _point(x)
    return lambda theta: float(form(P, np.asarray(theta, dtype=float))[0])


def derivative_at(form: ParametricForm, x, j: int = 0, h: float = H_DERIVATIVE) -> Callable[[np.ndarray], float]:
    """theta -> the derivative of f in regressor j at x, by a central difference with step h."""
    P = _point(x)
    up, down = P.copy(), P.copy()
    up[0, j] += h
    down[0, j] -= h

    def g(theta):
        theta = np.asarray(theta, dtype=float)
        return float((form(up, theta)[0] - form(down, theta)[0]) / (2 * h))

    return g


def elasticity_at(form: ParametricForm, x, kind: str = "share", j: int = 0, h: float = H_DERIVATIVE) -> Callable[[np.ndarray], float]:
    """theta -> an elasticity at x. With f' the central difference in regressor j:

    kind = "share":    1 + f'(t)/f(t)   the outcome is a budget share and the regressor t is log expenditure
                                        (the expenditure elasticity F3 of experiments/phase17_enigh.py)
    kind = "loglog":   f'(t)            outcome and regressor both in logs
    kind = "loglevel": x f'(x)          outcome in logs, regressor in levels
    kind = "level":    x f'(x)/f(x)     outcome and regressor both in levels
    """
    if kind not in ("share", "loglog", "loglevel", "level"):
        raise ValueError(f"kind must be 'share', 'loglog', 'loglevel' or 'level', not {kind!r}")
    P = _point(x)
    d, lev, xj = derivative_at(form, x, j, h), value_at(form, x), float(P[0, j])

    def g(theta):
        with np.errstate(all="ignore"):
            if kind == "share":
                return float(1 + d(theta) / lev(theta))
            if kind == "loglog":
                return d(theta)
            if kind == "loglevel":
                return float(xj * d(theta))
            return float(xj * d(theta) / lev(theta))

    return g


def trimmed_rms(a: np.ndarray, b: np.ndarray, keep: int | None = None) -> float:
    """The root mean square of the `keep` smallest differences |a_i - b_i| (all of them when keep is None)."""
    diff = (np.asarray(a) - np.asarray(b)) ** 2
    if keep is not None and keep < len(diff):
        diff = np.sort(diff)[:keep]
    return float(np.sqrt(diff.mean()))


def distance_to(form: ParametricForm, X: np.ndarray, reference: np.ndarray, scale: float, trim: float = 0.05) -> Callable[[np.ndarray], float]:
    """theta -> the report's distance from f(.; theta) to a reference function given by its values on the sample:
    the root mean square of the differences with the share `trim` of largest ones left out, over `scale`.
    The report uses trim = 0.05 and scale = max(sd of the reference, 0.1 sd(y)); trim = 0 is the untrimmed distance."""
    keep = int(np.ceil((1 - trim) * len(reference)))

    def g(theta):
        v = form(X, np.asarray(theta, dtype=float))
        return trimmed_rms(v, reference, keep) / scale if np.all(np.isfinite(v)) else np.nan

    return g


# ------------------------------------------------------------------ accepted starting points


@dataclass
class Starts:
    """Accepted constants of one form from which the ranges are searched (`accepted_starts`)."""

    p: int
    critical: float
    bound: float
    theta_min: np.ndarray  # the lowest point found
    stat_min: float
    points: list[np.ndarray] = field(default_factory=list)  # accepted points; the first is theta_min when accepted
    kinds: list[str] = field(default_factory=list)  # "min", "random" or "ray" for each
    n_random: int = 0  # uniform starts drawn
    n_random_finite: int = 0  # of which the statistic is finite at the start
    n_random_accepted: int = 0  # of which the local minimization ends in the accepted set
    lower_min_found: bool = False  # a random start reached a minimum below that from theta0 by more than 1e-6
    evals: int = 0

    @property
    def empty(self) -> bool:
        return not self.points


def _clip(t, bound):
    return np.clip(np.asarray(t, dtype=float), -bound, bound)


def accepted_starts(stat: Callable[[np.ndarray], float], theta0: Sequence[float], critical: float, bound: float = 10.0,
                    n_random: int = 16, n_rays: int = 8, seed: int = 0, polish: bool = True) -> Starts:
    """Points of {theta in the cube : stat(theta) <= critical}: the minimizer, random starts and ray points (module docstring)."""
    theta0 = _clip(theta0, bound)
    p = len(theta0)
    count = [0]

    def T(t):
        count[0] += 1
        v = stat(_clip(t, bound))
        return float(v) if np.isfinite(v) else np.inf

    if p == 0:
        v = T(theta0)
        out = Starts(0, critical, bound, theta0, v, evals=count[0])
        if v <= critical:
            out.points, out.kinds = [theta0], ["min"]
        return out

    rng = np.random.default_rng(seed)
    nm = dict(xatol=1e-6, fatol=1e-7, maxfev=300 * p)
    best_x, best_v = theta0, T(theta0)
    if polish:
        res = minimize(T, theta0, method="Nelder-Mead", options=nm)
        if res.fun < best_v:
            best_x, best_v = _clip(res.x, bound), float(res.fun)
    from_theta0 = best_v
    others: list[tuple[np.ndarray, float]] = []
    n_finite = n_acc = 0
    for _ in range(n_random):
        s = rng.uniform(-bound, bound, p)
        v = T(s)
        if not np.isfinite(v):
            continue
        n_finite += 1
        res = minimize(T, s, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-5, maxfev=100 * p))
        x, v = _clip(res.x, bound), float(res.fun)
        if v <= critical:
            n_acc += 1
            others.append((x, v))
        if v < best_v:
            others.append((best_x, best_v))
            best_x, best_v = x, v
    out = Starts(p, critical, bound, best_x, best_v, n_random=n_random, n_random_finite=n_finite, n_random_accepted=n_acc,
                 lower_min_found=bool(best_v < from_theta0 - 1e-6))
    if best_v > critical:
        out.evals = count[0]
        return out
    out.points, out.kinds = [best_x], ["min"]
    for x, v in others:
        if v <= critical and all(np.max(np.abs(x - q)) > 1e-4 * bound for q in out.points):
            out.points.append(x)
            out.kinds.append("random")
    # Ray points: from the minimizer in a random direction, the last accepted point on the way to the cube's face.
    for _ in range(n_rays):
        u = rng.standard_normal(p)
        u /= np.linalg.norm(u)
        with np.errstate(divide="ignore", invalid="ignore"):
            t_face = float(np.min(np.where(u > 0, (bound - best_x) / u, np.where(u < 0, (-bound - best_x) / u, np.inf))))
        if not np.isfinite(t_face) or t_face <= 0:
            continue
        if T(best_x + t_face * u) <= critical:
            t_in = t_face
        else:
            lo, hi = 0.0, t_face
            # first shrink geometrically (the accepted set is usually a small part of the cube), then bisect
            t = t_face
            while t > 1e-12 * bound and T(best_x + t * u) > critical:
                hi, t = t, t / 4
            lo = t if t > 1e-12 * bound else 0.0
            for _ in range(12):
                mid = 0.5 * (lo + hi)
                if T(best_x + mid * u) <= critical:
                    lo = mid
                else:
                    hi = mid
            t_in = lo
        if t_in > 0:
            out.points.append(_clip(best_x + 0.9 * t_in * u, bound))
            out.kinds.append("ray")
    out.evals = count[0]
    return out


# ------------------------------------------------------------------ the range of a functional


@dataclass
class FunctionalRange:
    empty: bool  # no accepted constants were found
    lo: float
    hi: float
    value_at_min: float  # the functional at the minimizer of the statistic (the representative fit of the report)
    theta_lo: list[float]
    theta_hi: list[float]
    lo_at_bound: bool
    hi_at_bound: bool
    lo_uncertain: bool
    hi_uncertain: bool
    lo_by: dict  # the end found by each computation: {"multistart": ..., "continuation": ...}
    hi_by: dict
    lo_agree: int  # number of starts of the multistart search within the tolerance of the end
    hi_agree: int
    n_starts: int
    stat_min: float
    lower_min_found: bool
    evals: int

    @property
    def at_bound(self) -> bool:
        return self.lo_at_bound or self.hi_at_bound

    @property
    def uncertain(self) -> bool:
        return self.lo_uncertain or self.hi_uncertain

    def as_dict(self) -> dict:
        return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in self.__dict__.items()}


def _empty_range(starts: Starts, evals: int) -> FunctionalRange:
    nan = float("nan")
    return FunctionalRange(True, nan, nan, nan, [], [], False, False, False, False, {}, {}, 0, 0, 0, float(starts.stat_min),
                           starts.lower_min_found, evals)


def functional_range(stat: Callable[[np.ndarray], float], g: Callable[[np.ndarray], float], starts: Starts,
                     sides: Sequence[str] = ("lo", "hi"), rtol: float = 0.05, max_steps: int = 25, n_bisect: int = 8,
                     continuation: bool = True, max_seeds: int | None = None) -> FunctionalRange:
    """Approximate extrema of g over {theta in the cube : stat(theta) <= critical} from the points of `starts`.

    sides: which ends to search ("lo", "hi"); the other end is then the smallest (largest) value among the starts.
    rtol: the tolerance of the numerical-uncertainty flag, as a share of the width of the range.
    max_seeds: None, the multistart search of an end starts from every point of `starts`; an integer m, from the
    minimizer and the m - 1 other points at which g is most extreme on that side (cheaper; for secondary functionals).
    """
    critical, bound, p = starts.critical, starts.bound, starts.p
    count = [0]

    def T(t):
        count[0] += 1
        v = stat(_clip(t, bound))
        return float(v) if np.isfinite(v) else _BIG

    def G(t):
        with np.errstate(all="ignore"):
            v = g(_clip(t, bound))
        return float(v) if np.isfinite(v) else np.nan

    if starts.empty:
        return _empty_range(starts, count[0])
    g_min = G(starts.theta_min)
    if p == 0:
        if not np.isfinite(g_min):
            return _empty_range(starts, count[0])
        return FunctionalRange(False, g_min, g_min, g_min, [], [], False, False, False, False, {"multistart": g_min}, {"multistart": g_min},
                               1, 1, 1, float(starts.stat_min), False, count[0])

    seeds = [(x, G(x)) for x in starts.points]
    seeds = [(x, v) for x, v in seeds if np.isfinite(v)]
    if not seeds:
        return _empty_range(starts, count[0])
    box = [(-bound, bound)] * p
    spread = max(v for _, v in seeds) - min(v for _, v in seeds)

    def accepted(x) -> bool:
        return T(x) <= critical

    def pull_back(x0, x1):
        """The last accepted point on the segment from x0 (accepted) to x1."""
        lo, hi = 0.0, 1.0
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            if accepted(x0 + mid * (x1 - x0)):
                lo = mid
            else:
                hi = mid
        return x0 + lo * (x1 - x0)

    def multistart(sign: float):
        """sign = +1: maximize g; -1: minimize. Returns the end, its constants, and the value reached from each start."""
        reached, best = [], None

        def obj(t):
            v = G(t)
            return -sign * v if np.isfinite(v) else _BIG

        cons = [dict(type="ineq", fun=lambda t: critical - T(t))]
        use = seeds
        if max_seeds is not None and len(seeds) > max_seeds:
            use = seeds[:1] + sorted(seeds[1:], key=lambda s: -sign * s[1])[:max_seeds - 1]
        for x0, v0 in use:
            x, v = x0, v0
            try:
                res = minimize(obj, x0, method="SLSQP", bounds=box, constraints=cons, options=dict(maxiter=100, ftol=1e-10))
                x1 = _clip(res.x, bound)
                if np.all(np.isfinite(x1)):
                    if not accepted(x1):
                        x1 = pull_back(x0, x1)
                    v1 = G(x1)
                    if np.isfinite(v1) and sign * v1 > sign * v:
                        x, v = x1, v1
            except (ValueError, FloatingPointError, np.linalg.LinAlgError):
                pass
            reached.append(v)
            if best is None or sign * v > sign * best[1]:
                best = (x, v)
        return best[1], best[0], reached

    def continue_from(sign: float, h0: float):
        """Step the value of g away from the minimizer while the profile of the statistic is accepted."""
        inside, warm, h = g_min, starts.theta_min, h0
        best = (starts.theta_min, g_min)

        def profile(v, start):
            try:
                res = minimize(T, start, method="SLSQP", bounds=box, constraints=[dict(type="eq", fun=lambda t: (G(t) if np.isfinite(G(t)) else _BIG) - v)],
                               options=dict(maxiter=60, ftol=1e-9))
            except (ValueError, FloatingPointError, np.linalg.LinAlgError):
                return False, start
            x = _clip(res.x, bound)
            if not np.all(np.isfinite(x)):
                return False, start
            gv = G(x)
            ok = bool(np.isfinite(gv) and accepted(x))
            return ok and abs(gv - v) <= 0.05 * abs(v - inside) + 1e-12, x

        for _ in range(max_steps):
            v = inside + sign * h
            ok, x = profile(v, warm)
            if ok:
                inside, warm, h = G(x), x, h * 1.6
                best = (x, inside)
                continue
            lo, hi = inside, v
            for _ in range(n_bisect):
                mid = 0.5 * (lo + hi)
                ok, x = profile(mid, warm)
                if ok:
                    lo, warm = G(x), x
                    best = (x, lo)
                    inside = lo
                else:
                    hi = mid
            break
        return best[1], best[0]

    scale0 = max(abs(g_min), 1e-8)
    h0 = spread / 8 if spread > 1e-10 * scale0 else 1e-3 * max(1.0, abs(g_min))
    ends = {}
    for side, sign in (("lo", -1.0), ("hi", 1.0)):
        if side in sides:
            v_ms, x_ms, reached = multistart(sign)
            by = {"multistart": v_ms}
            v, x = v_ms, x_ms
            if continuation:
                v_c, x_c = continue_from(sign, h0)
                by["continuation"] = v_c
                if sign * v_c > sign * v:
                    v, x = v_c, x_c
        else:
            x, v = max(seeds, key=lambda s: sign * s[1])
            by, reached = {"starts": v}, []
        ends[side] = (v, x, by, reached)
    lo, hi = ends["lo"][0], ends["hi"][0]
    tol = rtol * max(hi - lo, 1e-8 * max(1.0, abs(g_min)))

    def flags(side):
        v, x, by, reached = ends[side]
        agree = sum(abs(r - v) <= tol for r in reached)
        uncertain = False
        if side in sides:
            uncertain = (len(reached) >= 2 and agree < 2) or ("continuation" in by and abs(by["continuation"] - by["multistart"]) > tol)
        return bool(np.any(np.abs(x) >= bound * (1 - 1e-6))), bool(uncertain), agree

    lo_b, lo_u, lo_a = flags("lo")
    hi_b, hi_u, hi_a = flags("hi")
    return FunctionalRange(False, float(lo), float(hi), float(g_min), [float(t) for t in ends["lo"][1]], [float(t) for t in ends["hi"][1]],
                           lo_b, hi_b, lo_u, hi_u, ends["lo"][2], ends["hi"][2], lo_a, hi_a, len(seeds), float(starts.stat_min),
                           starts.lower_min_found, count[0] + starts.evals)


def form_range(form: ParametricForm, X: np.ndarray, y: np.ndarray, crit: MomentCriterion, g: Callable[[np.ndarray], float],
               theta0: Sequence[float], critical: float, bound: float = 10.0, envelope: float | None = None, cap: float | None = None,
               seed: int = 0, **kwargs) -> FunctionalRange:
    """The range of g over the constants of `form` whose Anderson-Rubin statistic (with the guards given) is at most
    `critical`. One call per functional; for several functionals of one form call `accepted_starts` once and
    `functional_range` for each."""
    stat = ar_objective(form, X, y, crit, envelope, cap)
    starts = accepted_starts(stat, theta0, critical, bound, seed=seed)
    return functional_range(stat, g, starts, **kwargs)
