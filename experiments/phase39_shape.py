r"""Shape of the formulas reported in the Engel application (post hoc; a diagnostic, not part of the specification).

    python experiments/phase39_shape.py            # prints the table and writes experiments/phase39/shape.md

Reads the committed records of the application (experiments/phase39/runs.jsonl and splits.jsonl) and nothing else: no
data, no fit. For each formula that the single-formula version selected it evaluates the written formula, with the
constants of the record, on a grid of 400 points equally spaced in log x between the 1st and the 99th percentile of x
in the whole sample (the field `x_range` of the record of the whole sample; for a half sample the range of its whole
sample is used), and reports

  in [0, 1]    whether the share stays between zero and one on the grid, with its smallest and largest value;
  monotone     whether it decreases (or increases) everywhere on the grid;
  elasticity   the smallest and largest expenditure elasticity of the good on the grid, 1 + (dw / dlog x) / w, by a
               central difference in log x of step 1e-4, and whether it stays in (0, 1), the range of a necessity that
               is not inferior.

Units: the food share on all households of the three samples (primary), the food share by children, the other shares,
and the two halves of the five splits of each sample. A formula is listed whether or not the rule reported it; the
column `reported` says which.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).parent
OUT = HERE / "phase39"
GRID = 400
STEP = 1e-4
FOOD = {"E95": "food", "BDP": "wfood", "SHIW": "w"}
NAMES = {"E95": "British, 1995", "BDP": "British, 1980-82", "SHIW": "Italian, 2010"}


def function(expr: str):
    x0 = sp.Symbol("x0", positive=True)
    f = sp.lambdify(x0, sp.sympify(expr, locals={"x0": x0}), modules=["numpy"])
    return lambda x: np.broadcast_to(np.asarray(f(x), dtype=float), np.shape(x)).astype(float)


def shape(expr: str, x_range: list) -> dict:
    f = function(expr)
    lx = np.linspace(np.log(x_range[0]), np.log(x_range[1]), GRID)
    with np.errstate(all="ignore"):
        w = f(np.exp(lx))
        d = (f(np.exp(lx + STEP)) - f(np.exp(lx - STEP))) / (2 * STEP)
        e = 1 + d / w
    finite = bool(np.all(np.isfinite(w)) and np.all(np.isfinite(e)))
    dw = np.diff(w)
    return {"finite": finite, "min": float(np.min(w)), "max": float(np.max(w)), "in01": bool(finite and np.min(w) >= 0 and np.max(w) <= 1),
            "decreasing": bool(np.all(dw < 0)), "increasing": bool(np.all(dw > 0)),
            "e_min": float(np.min(e)), "e_max": float(np.max(e)), "e_in01": bool(finite and np.min(e) > 0 and np.max(e) < 1)}


def units() -> list[dict]:
    runs = [json.loads(line) for line in open(OUT / "runs.jsonl", encoding="utf-8")]
    ranges = {r["sample"]: r["x_range"] for r in runs}
    out = []
    for r in runs:
        if r.get("selected"):
            out.append({"sample": r["sample"], "share": r["share"], "unit": r["unit"], "role": r["role"], "expr": r["selected"]["expr"],
                        "reported": r["verdict"] == "formula", "x_range": r["x_range"]})
    for s in (json.loads(line) for line in open(OUT / "splits.jsonl", encoding="utf-8")):
        for h in ("a", "b"):
            rec = s["halves"][h]
            if rec.get("selected"):
                out.append({"sample": s["sample"], "share": s["share"], "unit": f"{s['unit']}{h}", "role": "half", "expr": rec["selected"]["expr"],
                            "reported": rec.get("verdict") == "formula", "x_range": ranges[s["sample"]]})
    for u in out:
        u.update(shape(u["expr"], u["x_range"]))
    return out


def report(U: list[dict]) -> str:
    L = ["# Shape of the selected formulas in the Engel application (post hoc)", "",
         f"Written by `experiments/phase39_shape.py` from the records. Grid: {GRID} points equally spaced in log x between the 1st and the 99th "
         "percentile of x in the whole sample. Share: smallest and largest value on the grid. Elasticity: of the good with respect to expenditure.", "",
         "| sample | share | unit | reported | formula | share min | share max | in [0, 1] | monotone | elasticity min | elasticity max | elasticity in (0, 1) |",
         "|---|---|---|---|---|---:|---:|---|---|---:|---:|---|"]
    for u in U:
        mono = "decreasing" if u["decreasing"] else "increasing" if u["increasing"] else "no"
        L.append(f"| {NAMES[u['sample']]} | {u['share']} | {u['unit']} | {'yes' if u['reported'] else 'no'} | `{u['expr']}` | {u['min']:.3f} | {u['max']:.3f} | "
                 f"{'yes' if u['in01'] else 'no'} | {mono} | {u['e_min']:.2f} | {u['e_max']:.2f} | {'yes' if u['e_in01'] else 'no'} |")
    L += ["", "## Counts", ""]
    food = [u for u in U if u["share"] == FOOD[u["sample"]]]
    for role, name in (("primary", "food, all households"), ("children", "food, by children"), ("half", "food, half samples")):
        for s in FOOD:
            V = [u for u in food if u["role"] == role and u["sample"] == s]
            if V:
                L.append(f"- {name}, {NAMES[s]}: {len(V)} formulas; share in [0, 1] in {sum(u['in01'] for u in V)}; decreasing in {sum(u['decreasing'] for u in V)}; "
                         f"elasticity in (0, 1) on the whole grid in {sum(u['e_in01'] for u in V)}; negative somewhere in {sum(u['e_min'] < 0 for u in V)}; "
                         f"above one somewhere in {sum(u['e_max'] > 1 for u in V)}")
    V = [u for u in U if u["role"] == "other"]
    L.append(f"- other shares: {len(V)} formulas; share in [0, 1] in {sum(u['in01'] for u in V)}; monotone in {sum(u['decreasing'] or u['increasing'] for u in V)}")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    text = report(units())
    (OUT / "shape.md").write_text(text, encoding="utf-8")
    print(text)
