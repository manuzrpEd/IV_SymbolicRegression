import subprocess
import sys

import numpy as np
import pytest

from symiv.derived_seeds import HI, LO, all_distinct, derived_seed, seed_sequence
from symiv.dgp import simulate


def test_deterministic_and_in_range():
    a = derived_seed("ns", 700, "log", "strong")
    assert a == derived_seed("ns", 700, "log", "strong")
    assert LO <= a < HI
    assert 5 <= derived_seed("ns", 1, lo=5, hi=7) < 7


def test_fixed_value_across_processes():
    """Not Python's hash: another interpreter, with another hash seed, gives the same number."""
    code = "from symiv.derived_seeds import derived_seed; print(derived_seed('ns', 700, 'log', 'strong'))"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env={**__import__("os").environ, "PYTHONHASHSEED": "12345"})
    assert int(out.stdout.strip()) == derived_seed("ns", 700, "log", "strong")


def test_every_label_matters():
    base = derived_seed("ns", 700, "log", "strong")
    others = [derived_seed("ns2", 700, "log", "strong"), derived_seed("ns", 701, "log", "strong"), derived_seed("ns", 700, "power", "strong"),
              derived_seed("ns", 700, "log", "het"), derived_seed("ns", "700", "log", "strong"), derived_seed("ns", 700, "logstrong"),
              derived_seed("ns", 700, "log", "strong", "fresh")]
    assert all_distinct([base] + others)
    assert not all_distinct([1, 2, 1])


def test_labels_are_strings_or_integers():
    with pytest.raises(TypeError):
        derived_seed("ns", 1.5)
    with pytest.raises(TypeError):
        derived_seed("ns", True)
    with pytest.raises(ValueError):
        derived_seed("ns", 1, lo=3, hi=3)


def test_grid_of_seeds_distinct_and_spread():
    seeds = [derived_seed("grid", i, law, cell) for i in range(50) for law in ("a", "b", "c", "d") for cell in ("x", "y", "z")]
    assert all_distinct(seeds)
    u = (np.array(seeds) - LO) / (HI - LO)
    assert 0.4 < u.mean() < 0.6 and u.min() < 0.05 and u.max() > 0.95


def test_seed_sequence_is_the_source():
    ss = seed_sequence("ns", 700, "log")
    assert derived_seed("ns", 700, "log") == LO + int(ss.generate_state(1, np.uint64)[0]) % (HI - LO)


def test_samples_with_derived_seeds_do_not_share_draws():
    """With the seed alone two laws share the instrument; with derived seeds they do not."""
    s1, s2 = simulate("D1", "log", n=500, seed=7), simulate("D1", "power", n=500, seed=7)
    assert np.array_equal(s1.Z, s2.Z)
    d1 = simulate("D1", "log", n=500, seed=derived_seed("t", 7, "log", "strong"))
    d2 = simulate("D1", "power", n=500, seed=derived_seed("t", 7, "power", "strong"))
    assert not np.array_equal(d1.Z, d2.Z)
    assert abs(np.corrcoef(d1.Z[:, 0], d2.Z[:, 0])[0, 1]) < 0.2
    assert abs(np.corrcoef(d1.hidden["u"], d2.hidden["u"])[0, 1]) < 0.2
