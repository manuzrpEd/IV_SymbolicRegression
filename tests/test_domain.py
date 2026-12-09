import numpy as np
import pytest

from symiv.domain import check_domain, derivative, subexpressions


def test_pole_between_sample_points_is_found():
    rep = check_domain("0.35/(x0 - 8.089)", 5.0, 9.0)
    assert len(rep.poles) == 1 and abs(rep.poles[0]["at"] - 8.089) < 1e-6
    assert not rep.ok
    assert check_domain("0.35/(x0 - 8.089)", 5.0, 8.0).ok


def test_log_and_noninteger_power_arguments():
    rep = check_domain("1.0 + log(x0 - 2.5)", 2.0, 4.0)
    assert rep.invalid_log and rep.invalid_log[0]["where"][0][0] == 2.0
    assert abs(rep.invalid_log[0]["where"][0][1] - 2.5) < 1e-3
    assert rep.nonfinite
    rep = check_domain("(x0 - 3.0)**0.5", 2.0, 4.0)
    assert rep.invalid_power and not rep.ok
    assert check_domain("(x0 - 3.0)**2", 2.0, 4.0).ok  # an integer power needs no positive base
    assert check_domain("(0.6*0.78**x0*x0)**x0", 4.0, 8.0).ok


def test_subexpressions():
    parts = subexpressions("2.0/(1.5 + exp(-0.5*x0)) + Max(0.1, log(x0) - 0.3*x0)")
    assert len(parts["denominators"]) == 1 and len(parts["log_arguments"]) == 1 and len(parts["kink_differences"]) == 1


def test_kinks_located_and_active():
    rep = check_domain("Max(0.1147, 0.6631 + log(x0) - 0.3549*x0)", 3.0, 9.0, share=True)
    assert len(rep.kinks) == 1 and rep.kinks[0]["active"]
    k = rep.kinks[0]["at"]
    assert abs(0.6631 + np.log(k) - 0.3549 * k - 0.1147) < 1e-9
    assert abs(rep.kinks[0]["right"]) < 1e-6 and rep.kinks[0]["left"] < -0.1
    assert rep.ok and rep.minimum >= 0.1147 - 1e-12
    # a kink hidden by an outer Max is found but not active
    hidden = check_domain("Max(5.0, 0.5*Max(x0, 2.0))", 1.0, 3.0)
    assert len(hidden.kinks) == 1 and not hidden.kinks[0]["active"]


def test_share_bounds():
    rep = check_domain("-0.765 + 6.49/Max(4.95, x0)", 3.0, 10.0, share=True)
    assert rep.share_below_0 and abs(rep.share_below_0[0][0] - 6.49 / 0.765) < 0.01
    assert not rep.share_above_1
    assert check_domain("1.5 - 0.1*x0", 3.0, 10.0, share=True).share_above_1


def test_derivative_convention_at_a_kink():
    e = "0.5*x0 - 0.7*Max(0, x0 - 2.0)"
    away = derivative(e, 1.5, lo=1.0, hi=3.0)
    assert not away["near_kink"] and abs(away["value"] - 0.5) < 1e-8
    at = derivative(e, 2.004, lo=1.0, hi=3.0)
    assert at["near_kink"] and at["value"] is None and abs(at["kink"] - 2.0) < 1e-9
    assert abs(at["left"] - 0.5) < 1e-8 and abs(at["right"] + 0.2) < 1e-8
    with pytest.raises(ValueError):
        derivative(e, 1.5, tol=1e-5, h=1e-4)
