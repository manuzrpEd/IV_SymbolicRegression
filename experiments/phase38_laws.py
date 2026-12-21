"""Phase 38: the laws, drawn once by a generator before the specification of the phase is written. No sample of the design
is drawn and no estimate of a law is computed here.

    python experiments/phase38_laws.py --part draw --d 1     # -> phase38/laws_d1.json (refuses to overwrite); likewise d = 2, 3
    python experiments/phase38_laws.py --part merge          # -> phase38/laws.json, the file the phase reads

Groups A, B and C are drawn by the generator of Phase 37 (`phase37_laws`, imported and not changed) with new seeds, and every
law of Phase 37 is added to the laws whose forms may not be drawn again: six laws per group and d, as there.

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

OUT = Path(__file__).parent / "phase38"
SEEDS = dict(A=20261231, B=20261232, C=20261233)
DELTA = (0.10, 0.25, 0.10, 0.25, 0.10, 0.25)
WAVE = "sin(1.5*log(x0))"
P37_LAWS = Path(__file__).parent / "phase37" / "laws.json"


def configure() -> None:
    L.OUT = OUT
    L.SEED_A, L.SEED_B, L.SEED_C = SEEDS["A"], SEEDS["B"], SEEDS["C"]
    earlier = L.earlier_laws

    def earlier_laws(d: int) -> list[str]:
        p37 = [l["expr"] for l in json.loads(P37_LAWS.read_text(encoding="utf-8"))["laws"][str(d)]]
        return list(dict.fromkeys(earlier(d) + p37))

    L.earlier_laws = earlier_laws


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
