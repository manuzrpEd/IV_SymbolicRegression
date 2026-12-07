import numpy as np

from symiv.dgp import simulate
from symiv.expressions import parametrize
from symiv.reduced_form import control_function_deviation


def test_small_for_the_law_and_large_for_a_formula_that_misses_a_wave():
    s = simulate("D1", "log", n=4000, seed=3)
    truth = parametrize("1.0 + 2.0*log(x0)", 1)
    ok = control_function_deviation(truth, s.X, s.y, s.Z)
    assert ok["dev"] < 0.05
    wave = 0.8 * np.sin(2 * np.log(s.X[:, 0]))
    bad = control_function_deviation(truth, s.X, s.y + wave, s.Z)
    assert bad["dev"] > 0.15 and bad["p"] < 1e-6


def test_estimation_error_of_the_constants_is_absorbed():
    s = simulate("D1", "log", n=4000, seed=4)
    f = parametrize("1.3 + 1.8*log(x0)", 1)  # the right form with constants that are off
    assert control_function_deviation(f, s.X, s.y, s.Z)["dev"] < 0.05
