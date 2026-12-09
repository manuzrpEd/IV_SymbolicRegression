"""Shared helpers of the Phase 20 scripts (the applications made robust). Not pre-specified: everything in Phase 20
is computed on data that had already been analysed.

Data of the ENIGH application (as `phase10_enigh.load`, the sample of the paper), with the design variables of the
survey: the primary sampling unit `upm`, the design stratum `est_dis` and the expansion factor `factor`.
Records: one JSON line per unit, keyed by "unit"; a unit already present without an error is skipped; an error is
recorded on the unit's line and the run continues; wall time is recorded per unit.
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
OUT = HERE / "phase20"
SHARE = "food_home"
STRATA = {"c2k0": (2, 0), "c3k1": (3, 1), "c4k2": (4, 2)}  # members, minors: the compositions of phase17_enigh that were used
LABEL = {"S0": "all households", "c2k0": "two members, no minor", "c3k1": "three members, one minor", "c4k2": "four members, two minors"}
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected", "not testable": "not testable"}
H2, FLAT = 0.05, 1e-6  # the second difference of phase17_enigh.functionals


def stamp() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def enigh(keys=("S0",)) -> dict:
    """The samples of phase17_enigh.samples (same rows, same order) with the design stratum added."""
    import phase10_enigh as E

    d = E.load()
    masks = {"S0": np.ones(len(d), bool)}
    for k, (members, minors) in STRATA.items():
        masks[k] = ((d["tot_integ"] == members) & (d["menores"] == minors)).to_numpy()
    cols = dict(y=d[SHARE].to_numpy(float), X=d[["logexp"]].to_numpy(float), Z=d[["logwages"]].to_numpy(float),
                psu=d["upm"].to_numpy(), w=d["factor"].to_numpy(float), stratum=d["est_dis"].to_numpy())
    return {k: {c: v[masks[k]] for c, v in cols.items()} for k in keys}


def phase17() -> dict:
    return json.loads((HERE / "phase17" / "enigh_use.json").read_text(encoding="utf-8"))


def curvature(f, q) -> dict:
    """Second derivative of the share in log expenditure at the points q by the central second difference of
    phase17_enigh (step 0.05), with its sign ("0" when the absolute value is below 1e-6)."""
    q = np.asarray(q, float)
    with np.errstate(all="ignore"):
        d2 = (np.asarray(f(q + H2), float) - 2 * np.asarray(f(q), float) + np.asarray(f(q - H2), float)) / H2 ** 2
    sign = ["nan" if not np.isfinite(v) else "0" if abs(v) < FLAT else "+" if v > 0 else "-" for v in d2]
    return dict(values=[float(v) for v in d2], signs=sign)


def read(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def records(path: Path) -> dict:
    """The last record without an error of every unit."""
    return {r["unit"]: r for r in read(path) if "error" not in r}


def _guarded(task, unit):
    warnings.filterwarnings("ignore")
    t0 = time.time()
    try:
        out = task(unit)
    except Exception:
        out = dict(error=traceback.format_exc())
    return dict(unit=unit["unit"]) | {k: v for k, v in unit.items() if k != "unit"} | out | dict(seconds=time.time() - t0, finished=stamp())


def run_units(units: list[dict], task, path: Path, workers: int = 1, limit: int | None = None) -> None:
    """Run `task(unit)` for every unit not yet in `path` and append one line per unit. `task` is a module-level function."""
    path.parent.mkdir(parents=True, exist_ok=True)
    done = records(path)
    todo = [u for u in units if u["unit"] not in done][:limit]
    print(f"{stamp()} {len(todo)} units to do, {len(done)} done, {workers} worker(s) -> {path}", flush=True)

    def keep(rec):
        with path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, default=float) + "\n")
        print(f"{stamp()} {rec['unit']}: {'ERROR' if 'error' in rec else 'done'} in {rec['seconds']:.0f} s", flush=True)

    if workers <= 1:
        for u in todo:
            keep(_guarded(task, u))
        return
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for fut in as_completed([pool.submit(_guarded, task, u) for u in todo]):
            keep(fut.result())


def f3(v) -> str:
    return "nan" if v is None or not np.isfinite(v) else f"{v:.3f}"


def short(expr: str, digits: int = 4) -> str:
    import sympy as sp

    try:
        return f"`{sp.sympify(expr).evalf(digits)}`"
    except Exception:
        return f"`{expr}`"
