"""Phase 36 (pcf), EXPLORATORY: the lack-of-fit test of `phase36_pcf_lf.py` and the J test, with the estimation of the first
stage and of the constants in their variances (`symiv.lackfit.formula_tests`, whose docstring has the derivation). On USED
samples; nothing here is evidence.

    python experiments/phase36_pcf_lfg.py --part run --workers 2    # -> phase36/pcf/lfg.jsonl (resumable, one line per sample)
    python experiments/phase36_pcf_lfg.py --part size               # rejection rates at the true form and at the selected one
    --limit N [--out trial.jsonl]: N samples spread evenly over the samples still to do

LF, LFr and F of the earlier file (which treat the control columns as data) are recomputed beside the two tests, recorded as
LFg and Jg.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf_lf as L  # noqa: E402  (imports phase26 first: thread variables before NumPy)

import argparse  # noqa: E402
from collections import defaultdict  # noqa: E402

import numpy as np  # noqa: E402

from symiv.lackfit import formula_tests  # noqa: E402

M = L.M
LFG_FILE = M.OUT / "lfg.jsonl"
_lf_stats = L.lf_stats
_control = L.pcf.control
_lf_task = L.lf_task
_crit: dict = {}


def control(X, crit, *a, **k):
    """`pcf.control`, remembering the moment criterion of the sample for `lfg_stats`."""
    c = _control(X, crit, *a, **k)
    _crit["crit"] = crit
    return c


def lfg_stats(form, th, X, y, ctrl, Bt, sv_B, rss_s) -> dict:
    out = _lf_stats(form, th, X, y, ctrl, Bt, sv_B, rss_s)
    t = formula_tests(form, th, X, y, ctrl, _crit["crit"], Bt)
    out.update(LFg=t.lof, LFg_p=t.lof_p, LFg_df=t.lof_df, Jg=t.J, Jg_p=t.J_p, Jg_df=t.J_df)
    return out


def task(u: dict) -> dict:
    L.lf_stats, L.pcf.control = lfg_stats, control
    return _lf_task(u)


def size(path) -> None:
    recs = [r for r in M.read_done(path).values() if "error" not in r]
    print(f"{len(recs)} samples")
    cells = defaultdict(list)
    for r in recs:
        pi = r.get("pi")
        c = r["cell"] + ("" if r["phase"] == 26 or pi is None else f" pi={pi}")
        for k in (f"{c}", f"{c} d={r['d']}", f"{c} n={r['n']}"):
            cells[(k, r["group"])].append(r)
    for (c, g), v in sorted(cells.items()):
        for form in ("oracle", "pcf"):
            w = [r["forms"][form] for r in v if "Jg_p" in r["forms"].get(form, {})]
            if w:
                print(f"{c:22s} {g} {form:6s} N={len(w):4d}  " + "  ".join(
                    f"{s}: " + "/".join(f"{100 * np.mean([x.get(s + '_p', 1.0) < a for x in w]):5.1f}" for a in (0.05, 0.01, 0.001)) for s in ("LFr", "LFg", "F", "Jg")))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["run", "size"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.part == "size":
        size(M.OUT / a.out if a.out else LFG_FILE)
    else:
        L.LF_FILE, L.lf_task = LFG_FILE, task
        sys.exit(L.part_run(min(a.workers, 2), a.limit, a.out))
