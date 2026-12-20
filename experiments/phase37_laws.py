"""Phase 37: the laws, drawn once by a generator before the specification of the phase is written. No sample of the
design is drawn and no estimate of a law is computed here.

    python experiments/phase37_laws.py --part dry            # the candidates of groups A and C and their screens, d = 1, 2, 3; writes nothing
    python experiments/phase37_laws.py --part draw --d 1     # -> phase37/laws_d1.json (refuses to overwrite); likewise d = 2, 3
    python experiments/phase37_laws.py --part merge          # -> phase37/laws.json, the file the phase reads

Eighteen laws for each d = 1, 2, 3 regressors, six in each group:

  A  listed: the form is drawn uniformly within strata from the library (`symiv.library_compose.forms(d)`) or from the
     templates, and every constant is the form's placeholder value times a uniform draw on [0.4, 1.8], rounded to two
     decimals (redrawn if it rounds to 1).
       d = 1   one block; sum of two blocks; product of two blocks; composition; template; any of these
       d >= 2  sum; product; CES; max or min; template; any of these
  B  in the formula class, on no list: random formulas of the grammar of `phase25_common.draw_random_laws`, kept in the
     order drawn if no library form and no template reproduces them (`phase26.containment`).
  C  outside the class: `phase25_common.out_laws` with a new seed.
       d = 1   wave, step and bump, two each;  d >= 2  wave, step, bump, xstep, iwave and a second xstep

Screens for A and B, on a fixed reference sample of 1,000 points (the first failing draw is replaced by the next draw of its
stratum): finite; sd between 0.3 and 6; no point farther than 25 sd from the mean; the constants locally identified
(singular values of the scaled Jacobian, ratio above 1e-3); not affine in x (R^2 below 0.999); every regressor matters
(with it held at its median the function moves by at least 10% of its sd, in root mean square); and not the form of a
law that an earlier phase used for this d. After MAX_TRIES = 40 failing draws a stratum is opened to every listed form. The count of draws and the reasons for rejection are recorded.

`kind` (how elasticities are defined, `symiv.metrics_multi`): "level" if the law is positive with room to spare on the
reference sample (its minimum above 5% of its sd), "log" otherwise. Laws of group C are "log", as before.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase26 as P26  # noqa: E402  (first: it sets the thread variables)

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

import phase25_common as C  # noqa: E402
from symiv import library_compose as LIB  # noqa: E402
from symiv.expressions import parametrize  # noqa: E402
from symiv.selection import n_nodes  # noqa: E402
from symiv.templates_multi import templates_for  # noqa: E402

OUT = Path(__file__).parent / "phase37"
SEED_A, SEED_B, SEED_C = 20261220, 20261221, 20261222
PER_GROUP = 6
LOW, HIGH = 0.4, 1.8
MAX_TRIES = 40  # draws in a stratum before it is opened to every listed form
STRATA = {1: (("one", "one0"), ("sum",), ("prod",), ("comp",), ("template",), None),
          2: (("sum",), ("prod",), ("ces",), ("max", "min"), ("template",), None)}
OUT_PICKS = {1: ("wave_1", "step_1", "bump_1", "wave_2", "step_2", "bump_2"), 2: ("wave_1", "step_1", "bump_1", "xstep_1", "iwave_1", "xstep_2")}


def reference(d: int) -> np.ndarray:
    return P26.reference_X(d)[:1000]


def earlier_laws(d: int) -> list[str]:
    """Every law of this d in the files of earlier phases that use the designs of d regressors, and those of one-regressor phases."""
    out = [l["expr"] for l in P26.laws(d)] + [l["expr"] for l in C.in_laws(d)] + P26.earlier_random_laws(d)
    return list(dict.fromkeys(out))


def screen(expr: str, d: int, X: np.ndarray) -> str:
    """"kept", or the reason why the law is not."""
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        if {s.name for s in sp.sympify(expr).free_symbols} != {f"x{j}" for j in range(d)}:
            return "regressors"
        f = parametrize(expr, d)
        v = np.asarray(f(X), float)
        if not np.all(np.isfinite(v)):
            return "not finite"
        sd = v.std()
        if not 0.3 <= sd <= 6.0:
            return "scale"
        if np.max(np.abs(v - v.mean())) > 25 * sd:
            return "tail"
        if not LIB.identified(expr, d, X, tol=1e-3):
            return "constants not identified"
        D = np.column_stack([np.ones(len(X)), X])
        if 1 - (v - D @ np.linalg.lstsq(D, v, rcond=None)[0]).var() / v.var() >= 0.999:
            return "affine"
        for j in range(d):
            Xj = X.copy()
            Xj[:, j] = np.median(X[:, j])
            g = np.asarray(f(Xj), float)
            if not np.all(np.isfinite(g)) or np.sqrt(np.mean((v - g) ** 2)) < 0.1 * sd:
                return "a regressor does not matter"
    return "kept"


def pools(d: int) -> dict[str, dict[str, str]]:
    """Stratum name -> {form name: expression with placeholder constants}."""
    out: dict[str, dict[str, str]] = {"template": {f"template:{k}": e for k, e in templates_for(d).items() if k != "linear"}}
    for name, e in LIB.forms(d).items():
        out.setdefault(name.split("(")[0], {})[name] = e
    return out


def draw_constants(expr: str, d: int, rng: np.random.Generator) -> str:
    f = parametrize(expr, d)
    theta = []
    for v in f.values:
        while True:
            c = round(float(v) * float(rng.uniform(LOW, HIGH)), 2)
            if c not in (0.0, 1.0, -1.0):
                break
        theta.append(c)
    return str(f.expr(np.array(theta)))


def describe(l: dict, d: int) -> dict:
    law = C.make_law(l["name"], d, l["expr"])
    v = law(P26.reference_X(d))
    sd, lo = float(v.std()), float(v.min())
    kind = l.get("kind") or ("level" if lo > 0.05 * sd else "log")
    return dict(l, kind=kind, nodes=n_nodes(l["expr"]), constants=law.n_constants, sd_ref=sd, min_ref=lo)


def group_a(d: int, X: np.ndarray, old: list[str]) -> tuple[list[dict], dict]:
    t0 = time.time()
    rng = np.random.default_rng([SEED_A, d])
    P = pools(d)
    laws, reasons = [], {}
    for i, names in enumerate(STRATA[min(d, 2)]):
        pool = {k: e for s in (names or P) for k, e in P[s].items()}
        keys, tries = sorted(pool), 0
        while True:
            tries += 1
            if tries > MAX_TRIES:  # an exhausted stratum: any listed form from here on
                names, pool = None, {k: e for q in P.values() for k, e in q.items()}
                keys = sorted(pool)
            form = keys[int(rng.integers(len(keys)))]
            expr = draw_constants(pool[form], d, rng)
            why = screen(expr, d, X)
            if why == "kept" and any(P26.same_form(expr, o, d, X) for o in old + [l["expr"] for l in laws]):
                why = "form of an earlier law"
            reasons[why] = reasons.get(why, 0) + 1
            print(f"d={d} A stratum {i + 1} draw {tries}: {form}: {expr[:110]} -> {why}  {time.time() - t0:.0f}s", flush=True)
            if why == "kept":
                break
        laws.append(dict(name=f"a{i + 1}", group="A", family=form.split("(")[0].split(":")[0], form=form, stratum="/".join(names) if names else "any", expr=expr, origin="drawn"))
    return laws, reasons


def group_b(d: int, X: np.ndarray, old: list[str], t0: float) -> tuple[list[dict], dict]:
    kept, tested, count, reasons = [], 0, 12, {}
    while len(kept) < PER_GROUP:
        cands, stats = C.draw_random_laws(d, count, seed=SEED_B)  # a longer call repeats the shorter one and goes on
        for r in cands[tested:]:
            tested += 1
            why, c = screen(r["expr"], d, X), None
            if why == "kept" and any(P26.same_form(r["expr"], o, d, X) for o in old + [l["expr"] for l in kept]):
                why = "form of an earlier law"
            if why == "kept":
                c = P26.containment(d, r["expr"], X)
                if c["library"] or c["templates"]:
                    why = "on a list"
            reasons[why] = reasons.get(why, 0) + 1
            print(f"d={d} B draw {r['draw']}: {r['expr']} -> {why}  {time.time() - t0:.0f}s", flush=True)
            if why == "kept":
                kept.append(dict(name=f"b{len(kept) + 1}", group="B", family="random", form=None, expr=r["expr"], drawn=r["drawn"], draw=r["draw"], contained=c, origin="drawn"))
                if len(kept) == PER_GROUP:
                    break
        if len(cands) < count:
            raise SystemExit(f"d={d}: the generator gave {len(cands)} laws")
        count *= 2
    return kept, dict(reasons, generator=stats)


def group_c(d: int) -> list[dict]:
    outs = {l["name"]: l for l in C.out_laws(d, seed=SEED_C, per_family=2)}
    return [dict(name=f"c{i + 1}", group="C", family=outs[k]["family"], form=None, expr=outs[k]["expr"], kind="log", raw_sd=outs[k]["raw_sd"], origin="outside")
            for i, k in enumerate(OUT_PICKS[min(d, 2)])]


def dry() -> None:
    for d in (1, 2, 3):
        t = time.time()
        laws, reasons = group_a(d, reference(d), earlier_laws(d))
        for l in [describe(l, d) for l in laws + group_c(d)]:
            print(d, l["name"], l["family"], l.get("form"), l["expr"][:150], f"kind={l['kind']} sd={l['sd_ref']:.2f} nodes={l['nodes']} p={l['constants']}")
        print(d, reasons, f"{time.time() - t:.0f}s", flush=True)


def draw(d: int) -> None:
    path = OUT / f"laws_d{d}.json"
    if path.exists():
        raise SystemExit(f"{path} exists; the laws are drawn once")
    OUT.mkdir(exist_ok=True)
    t0 = time.time()
    X, old = reference(d), earlier_laws(d)
    A, ra = group_a(d, X, old)
    for l in A:  # the form must reproduce its own law: the check that group A is what it says
        pool = LIB.forms(d) | {f"template:{k}": e for k, e in templates_for(d).items()}
        law = C.make_law(l["name"], d, l["expr"])
        l["form_error"] = float(P26.exact_form(pool[l["form"]], law, X, n_starts=12)[1])
        print(f"d={d} {l['name']} {l['form']}: {l['expr']}  refit of the form {l['form_error']:.1e}  {time.time() - t0:.0f}s", flush=True)
    B, rb = group_b(d, X, old + [l["expr"] for l in A], t0)
    laws = [describe(l, d) for l in A + B + group_c(d)]
    path.write_text(json.dumps(dict(d=d, seeds=dict(A=SEED_A, B=SEED_B, C=SEED_C), reasons=dict(A=ra, B=rb), secs=time.time() - t0, laws=laws), indent=1), encoding="utf-8")
    print(f"-> {path}  {time.time() - t0:.0f}s", flush=True)


def merge() -> None:
    path = OUT / "laws.json"
    if path.exists():
        raise SystemExit(f"{path} exists")
    parts = {d: json.loads((OUT / f"laws_d{d}.json").read_text(encoding="utf-8")) for d in (1, 2, 3)}
    for d, p in parts.items():
        assert [l["group"] for l in p["laws"]] == ["A"] * 6 + ["B"] * 6 + ["C"] * 6, d
    path.write_text(json.dumps(dict(laws={str(d): p["laws"] for d, p in parts.items()}), indent=1), encoding="utf-8")
    print(f"-> {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["dry", "draw", "merge"])
    ap.add_argument("--d", type=int, choices=[1, 2, 3])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    if a.part == "draw":
        draw(a.d)
    else:
        {"dry": dry, "merge": merge}[a.part]()
