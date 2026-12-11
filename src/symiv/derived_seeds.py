"""Seeds derived from labels, so that every sample of an experiment has its own stream of random numbers.

`symiv.dgp.simulate` seeds its generator with the seed alone: two samples with the same seed and different laws or
designs share their draws of the instrument and of the shocks. An experiment that wants independent draws calls
`simulate` with `derived_seed(namespace, seed index, law, cell)` in place of the seed index.

The derivation does not use Python's `hash` (which changes between processes). The labels are written as JSON, the
SHA-256 digest of that text is cut into eight 32-bit words, and the words are the entropy of a
`numpy.random.SeedSequence`, whose output is specified by NumPy to be stable across versions and platforms. The first
64-bit word of its state is reduced to an integer in [lo, hi). The default range starts above every seed that the
earlier experiments used (all below 2,000,000) and ends below 2**31, so that the result is accepted wherever a seed is
(NumPy generators, scikit-learn's `random_state`, PySR's `random_state`). The reduction to 31 bits makes collisions
possible: an experiment has to check that its derived seeds are distinct (`all_distinct`).
"""
from __future__ import annotations

import hashlib
import json

import numpy as np

LO, HI = 10_000_000, 2**31 - 1


def _words(namespace: str, parts: tuple) -> list[int]:
    for p in parts:
        if not isinstance(p, (str, int)) or isinstance(p, bool):
            raise TypeError(f"labels are strings or integers, not {type(p).__name__}")
    digest = hashlib.sha256(json.dumps([str(namespace), *parts], ensure_ascii=True, separators=(",", ":")).encode("ascii")).digest()
    return [int.from_bytes(digest[i:i + 4], "little") for i in range(0, 32, 4)]


def seed_sequence(namespace: str, *parts: str | int) -> np.random.SeedSequence:
    """The seed sequence of the labels: for a caller that builds its generator itself."""
    return np.random.SeedSequence(_words(namespace, parts))


def derived_seed(namespace: str, *parts: str | int, lo: int = LO, hi: int = HI) -> int:
    """An integer seed in [lo, hi), a deterministic function of the labels. An integer and the string of its digits
    are different labels."""
    if not 0 <= lo < hi:
        raise ValueError("need 0 <= lo < hi")
    state = int(seed_sequence(namespace, *parts).generate_state(1, np.uint64)[0])
    return lo + state % (hi - lo)


def all_distinct(seeds) -> bool:
    seeds = list(seeds)
    return len(set(seeds)) == len(seeds)
