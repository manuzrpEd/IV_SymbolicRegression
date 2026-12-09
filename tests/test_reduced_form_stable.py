import numpy as np

from symiv.dgp import simulate
from symiv.expressions import parametrize
from symiv.reduced_form import control_function_deviation
from symiv.reduced_form_stable import control_function_deviation_stable
from symiv.reduced_form_weighted import weighted_control_function_deviation

# formulas whose finite-difference gradient repeats a direction of the other nuisance terms (the gradient in an
# additive constant is the vector of ones), on samples where the deviation is not zero
FRAGILE = [(5, "1.0 + 2.0*log(x0)"), (5, "0.5 + 1.2*x0"), (5, "0.3 + 2.0*log(x0 + 0.5)"), (8, "0.3 + 2.0*log(x0 + 0.5)"),
           (8, "0.2 + 0.9*log(x0) + 0.1*log(x0)**2")]


def test_agrees_with_the_original_where_the_nuisance_matrix_is_well_conditioned():
    for seed in (4, 5, 6, 8):
        s = simulate("D1", "log", n=2000, seed=seed)
        f = parametrize("1.3*x0**0.4", 1)  # no gradient column repeats a nuisance direction
        a, b = control_function_deviation(f, s.X, s.y, s.Z), control_function_deviation_stable(f, s.X, s.y, s.Z)
        assert a["dev"] > 0 and abs(a["dev"] - b["dev"]) < 1e-6
        assert a["df"] == b["df"] and abs(a["stat"] - b["stat"]) < 1e-6 * a["stat"] and abs(a["p"] - b["p"]) < 1e-6


def test_same_keys_and_same_behaviour_as_the_original_on_its_own_tests():
    s = simulate("D1", "log", n=4000, seed=3)
    truth = parametrize("1.0 + 2.0*log(x0)", 1)
    ok = control_function_deviation_stable(truth, s.X, s.y, s.Z)
    assert set(ok) == {"dev", "stat", "df", "p"} and ok["dev"] < 0.05
    bad = control_function_deviation_stable(truth, s.X, s.y + 0.8 * np.sin(2 * np.log(s.X[:, 0])), s.Z)
    assert bad["dev"] > 0.15 and bad["p"] < 1e-6
    theta = np.array(truth.values, dtype=float)
    assert control_function_deviation_stable(truth, s.X, s.y, s.Z, theta)["dev"] == ok["dev"]


def test_invariant_to_the_order_of_the_rows_and_to_the_scale_of_the_columns_where_the_original_is_not():
    k, moved = 1000.0, []
    for seed, e in FRAGILE:
        s = simulate("D1", "log", n=2000, seed=seed)
        perm = np.random.default_rng(0).permutation(len(s.y))
        f, fk = parametrize(e, 1), parametrize(f"{k}*({e})", 1)  # fk, k*y: the same problem in other units of y;
        b = control_function_deviation_stable(f, s.X, s.y, s.Z)  # only the scale of the gradient columns changes
        assert b["dev"] > 0
        bp = control_function_deviation_stable(f, s.X[perm], s.y[perm], s.Z[perm])
        bk = control_function_deviation_stable(fk, s.X, k * s.y, s.Z)
        assert abs(bp["dev"] - b["dev"]) < 1e-9 and bp["df"] == b["df"]
        assert abs(bk["dev"] - b["dev"]) < 1e-8 and bk["df"] == b["df"]
        a = control_function_deviation(f, s.X, s.y, s.Z)
        moved.append(max(abs(control_function_deviation(f, s.X[perm], s.y[perm], s.Z[perm])["dev"] - a["dev"]),
                         abs(control_function_deviation(fk, s.X, k * s.y, s.Z)["dev"] - a["dev"])))
    assert max(moved) > 1e-5  # the original moves by about 1e-3 on these cases


def test_a_formula_that_is_constant_on_the_sample_returns_infinity():
    s = simulate("D1", "log", n=2000, seed=3)
    for e in ("2.0 + 0*x0", "2.0 + 1e-17*x0"):  # exactly constant, and constant up to rounding
        out = control_function_deviation_stable(parametrize(e, 1), s.X, s.y, s.Z)
        assert out == dict(dev=float("inf"), stat=float("inf"), df=0, p=0.0)


def test_weights_follow_the_weighted_module():
    s = simulate("D1", "log", n=2000, seed=5)
    f = parametrize("1.3*x0**0.4", 1)
    plain = control_function_deviation_stable(f, s.X, s.y, s.Z)
    const = control_function_deviation_stable(f, s.X, s.y, s.Z, weights=np.full(len(s.y), 2.0))
    assert abs(const["dev"] - plain["dev"]) < 1e-10 and abs(const["stat"] - plain["stat"]) < 1e-8
    w, cl = np.random.default_rng(1).uniform(0.5, 3.0, len(s.y)), np.arange(len(s.y)) // 5
    a = weighted_control_function_deviation(f, s.X, s.y, s.Z, w, clusters=cl)
    b = control_function_deviation_stable(f, s.X, s.y, s.Z, weights=w, clusters=cl)
    assert a["dev"] > 0 and abs(a["dev"] - b["dev"]) < 1e-6 and abs(a["stat"] - b["stat"]) < 1e-6 * a["stat"] and a["df"] == b["df"]
