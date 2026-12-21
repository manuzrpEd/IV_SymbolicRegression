"""Phase 37, DEVELOPMENT (post hoc): the J test of the instruments' moments at the control-function spline
(`symiv.cfcheck.spline_j`), a check of the control-function condition, on the 971 samples of Phase 37.

    python experiments/phase37_splinej.py      # resumable -> phase37/cfdev/splinej.jsonl (one process, about 10 minutes)

Per sample: the first step exactly as `fit_formula` computes it (`fit_control_function` with the seed of Phase 37), the control
columns and the moment criterion of the sample; the corrected statistic, its rank and p-value, and the naive one (the
first stage taken as known). The report of `phase37_cfdev.py` joins these records. Computed after the results of Phase 37
were known: a description that decides what a later evaluation tests, not evidence.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase37 as P37  # noqa: E402  (first: through phase26 it sets the thread variables)

P37.configure()
P26 = P37.P26

import json  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

from symiv import pcf  # noqa: E402
from symiv.baselines import multi as B  # noqa: E402
from symiv.cfcheck import spline_j  # noqa: E402
from symiv.criteria.multi import multi_criterion  # noqa: E402

OUT = P37.OUT_DIR / "cfdev" / "splinej.jsonl"
KEYS = ("d", "law", "group", "n", "cell", "index")


def main() -> int:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore")
    formula = {P37.key(r) for r in P26.read(P37.OUT_DIR / "formula.jsonl") if "error" not in r}
    done = set()
    if OUT.exists():
        for line in OUT.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if "error" not in r:
                done.add(P37.key(r))
    todo = [u for u in P37.units(False) if P37.key(u) in formula and P37.key(u) not in done]
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {len(todo)} samples to do ({len(done)} done)", flush=True)
    fails = 0
    with open(OUT, "a", encoding="utf-8") as f:
        for i, u in enumerate(todo, 1):
            out = {k: u[k] for k in KEYS}
            t0 = time.time()
            try:
                s, _ = P37.draw(u)
                with np.errstate(all="ignore"):
                    crit = multi_criterion(s.Z)
                    cf = B.fit_control_function(s.X, s.y, crit, seed=P37.work_seed(u))
                    r = spline_j(s.X, s.y, cf, pcf.control(s.X, crit), crit)
                out.update(J=r.J, df=r.df, p=r.p, naive=r.naive, naive_p=r.naive_p, columns=int(cf.info["columns"]), secs=time.time() - t0)
            except Exception:
                out["error"] = traceback.format_exc()[-2000:]
                fails += 1
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 50 == 0:
                print(f"[{i}/{len(todo)}]", flush=True)
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  done, {fails} failed", flush=True)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
