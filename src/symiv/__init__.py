"""Symbolic IV: formula search scored by instrumental-variable moment conditions.

The PySR search itself lives in `symiv.search` (needs the `search` extra and Julia);
everything else is pure Python. The procedure P of the paper in one call: `symiv.fit_p`
(`symiv.procedure`, imported on first use).
"""

from symiv.criteria import MomentCriterion, gmm_criterion, mmr_criterion
from symiv.dgp import conditional_mean, get_law, simulate
from symiv.diagnostics import diagnose
from symiv.expressions import parametrize
from symiv.gmm import fit_gmm
from symiv.recovery import form_recovered, srbench_solution
from symiv.selection import select_mmsc

__all__ = [
    "MomentCriterion",
    "PResult",
    "conditional_mean",
    "diagnose",
    "fit_gmm",
    "fit_p",
    "form_recovered",
    "get_law",
    "gmm_criterion",
    "mmr_criterion",
    "parametrize",
    "select_mmsc",
    "simulate",
    "srbench_solution",
]

_LAZY = {"fit_p": "symiv.procedure", "PResult": "symiv.procedure"}


def __getattr__(name):
    if name in _LAZY:
        from importlib import import_module

        return getattr(import_module(_LAZY[name]), name)
    raise AttributeError(f"module 'symiv' has no attribute {name!r}")
