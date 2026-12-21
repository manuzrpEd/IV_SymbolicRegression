"""Phase 38: the laws, drawn once by a generator before the specification of the phase is written. No sample of the design
is drawn and no estimate of a law is computed here.

    python experiments/phase38_laws.py --part draw --d 1     # -> phase38/laws_d1.json (refuses to overwrite); likewise d = 2, 3
    python experiments/phase38_laws.py --part merge          # -> phase38/laws.json, the file the phase reads

Groups A, B and C are drawn by the generator of Phase 37 (`phase37_laws`, imported and not changed) with new seeds, and every
law of Phase 37 is added to the laws whose forms may not be drawn again: six laws per group and d, as there.

Two changes to group A for d >= 2, both set here through the generator's module variables. In Phase 37 the stratum "max or
min" drew the minimum each time, and the stratum of the templates was opened to every listed form after 40 draws because
every template had the form of a law of an earlier phase, so that no Cobb-Douglas, translog or other template law, and no
maximum, was among its laws. Here the six strata for d >= 2 are: sum; product; CES; maximum; minimum; template (STRATA_D2,
in place of "max or min" and "any of these"); and, for d >= 2, every earlier law that has the form of a template
(`symiv.templates_multi`, all but the linear) in the sense of the generator's comparison, `phase26.same_form`, which also
counts a form that contains the other (a wave in log x with its amplitude at zero is the additive template in logs), is
taken out of the earlier laws, so that a template may be drawn again, with new constants. For d = 2 this takes 14 of the 36
earlier laws out: the Cobb-Douglas, CES, additive-log, additive-power, translog and kink laws of earlier phases and eight
laws of waves and steps in log x.
For d = 1 the generator was first run as in Phase 37 (the log of that run is phase38/logs/laws_d1_first.log). After 919
draws it had kept three listed laws, and in the fourth stratum, opened to every listed form after 40 draws, it had kept
none in 697: every draw that passed the screens had the form of an earlier law (274 draws), and the forms of the
one-regressor library that no earlier law has (33 were drawn) failed the screens in every draw, nearly all by a standard
deviation outside 0.3 to 6 (forms with an exponential or a linear term in x, which the screen is there to keep out). The
run was stopped and d = 1 drawn again from the start with one change, to group A only: its draws are not compared with the
earlier laws (`group_a` is given no earlier laws), so that a listed law for one regressor may have the form of a law of an
earlier phase, with new constants, as a template may for d >= 2. No two laws of this phase have the same form; groups B
and C are drawn as in Phase 37.

Group N, near the class: for each law a_i of group A, the law
    n_i = a_i + c_i sin(1.5 log x0),
a wave in the first regressor, which no formula of the class or of the lists has (the searches have no trigonometric
operator). c_i is set so that the root mean square of the wave over the reference sample of Phase 37's generator is
DELTA_i times the sd of a_i there: DELTA = 0.10 for a1, a3, a5 and 0.25 for a2, a4, a6. The form of a_i is then within
DELTA_i of n_i (in the scale of the function errors, about), so a formula close to the law exists for the first three and
not for the other three.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase37_laws as L  # noqa: E402  (first: through phase26 it sets the thread variables)

import argparse  # noqa: E402
import json  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from symiv.templates_multi import templates_for  # noqa: E402

OUT = Path(__file__).parent / "phase38"
SEEDS = dict(A=20261231, B=20261232, C=20261233)
DELTA = (0.10, 0.25, 0.10, 0.25, 0.10, 0.25)
WAVE = "sin(1.5*log(x0))"
P37_LAWS = Path(__file__).parent / "phase37" / "laws.json"
STRATA_D2 = (("sum",), ("prod",), ("ces",), ("max",), ("min",), ("template",))


def template_forms(d: int) -> list[str]:
    return [e for k, e in templates_for(d).items() if k != "linear"]


def configure() -> None:
    L.OUT = OUT
    L.SEED_A, L.SEED_B, L.SEED_C = SEEDS["A"], SEEDS["B"], SEEDS["C"]
    L.STRATA = {1: L.STRATA[1], 2: STRATA_D2}
    earlier = L.earlier_laws

    def earlier_laws(d: int) -> list[str]:
        p37 = [l["expr"] for l in json.loads(P37_LAWS.read_text(encoding="utf-8"))["laws"][str(d)]]
        out = list(dict.fromkeys(earlier(d) + p37))
        if d >= 2:
            X, T = L.reference(d), template_forms(d)
            out = [e for e in out if not any(L.P26.same_form(e, t, d, X) for t in T)]
        return out

    L.earlier_laws = earlier_laws
    group_a = L.group_a

    def group_a_new(d: int, X, old: list[str]):
        """d = 1: no earlier laws for group A (module docstring); the laws of this phase stay distinct in form."""
        return group_a(d, X, [] if d == 1 else old)
    L.group_a = group_a_new


def near(a: dict, d: int, delta: float, i: int) -> dict:
    X = L.reference(d)
    law = L.C.make_law(a["name"], d, a["expr"])
    sd = float(np.asarray(law(X), float).std())
    w = np.sin(1.5 * np.log(X[:, 0]))
    c = round(delta * sd / float(np.sqrt(np.mean(w**2))), 4)
    expr = f"{a['expr']} + {c}*{WAVE}"
    return dict(name=f"n{i}", group="N", family="near", form=a.get("form"), base=a["name"], delta=delta, amplitude=c, expr=expr, origin="near")


def merge() -> None:
    path = OUT / "laws.json"
    if path.exists():
        raise SystemExit(f"{path} exists")
    out = {}
    for d in (1, 2, 3):
        p = json.loads((OUT / f"laws_d{d}.json").read_text(encoding="utf-8"))
        laws = p["laws"]
        assert [l["group"] for l in laws] == ["A"] * 6 + ["B"] * 6 + ["C"] * 6, d
        N = [L.describe(near(a, d, DELTA[i], i + 1), d) for i, a in enumerate(laws[:6])]
        for l in N:
            print(d, l["name"], l["delta"], l["expr"][:140], f"kind={l['kind']} sd={l['sd_ref']:.2f}")
        out[str(d)] = laws + N
    path.write_text(json.dumps(dict(laws=out, seeds=SEEDS, delta=DELTA, wave=WAVE), indent=1), encoding="utf-8")
    print(f"-> {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["draw", "merge"])
    ap.add_argument("--d", type=int, choices=[1, 2, 3])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    configure()
    if a.part == "draw":
        L.draw(a.d)
    else:
        merge()
