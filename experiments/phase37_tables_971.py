"""The tables of Phase 37 from the 971 samples that have their records, written after the run.

    python experiments/phase37_tables_971.py     # -> paper/tables/new_main, new_rivals, new_coverage, new_expectations, supp_new_bylaw (.tex)

`experiments/phase37_tables.py`, fixed with the specification, refuses to write a table from an incomplete run. One sample of
the design has no records: d = 1, law a4, design hfs, seed index 2. One of its 1,000 observations has x = 49,065, from the heavy
tail of that design, where exp(0.14 x) in the law overflows in double precision, so its outcome is infinite and the first
step of the run (the pilot weight of the GMM selection) fails before any estimator is computed. This program calls the
functions of `phase37_tables.py` unchanged on the 971 others, and adds one sentence on the missing sample to each caption.
It refuses if any other sample is missing.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase37_tables as T  # noqa: E402  (first: it imports phase37, which sets the thread variables)

P = T.P
MISSING = {(1, "a4", 1000, "hfs", 2)}
NOTE = (r" One sample of the 972 has no estimates (the design in which the condition fails, $d = 1$, a listed law): at one of its"
        r" 1{,}000 observations the law overflows in double precision, so that its outcome is infinite.")

if __name__ == "__main__":
    P.configure()
    R = P.load(False)
    have = {(r["d"], r["law"], r["n"], r["cell"], r["index"]) for r in R}
    missing = {P.key(u) for u in P.units()} - have
    if missing != MISSING:
        raise SystemExit(f"the samples without records are {sorted(missing)}, not {sorted(MISSING)}: no table is written")
    out = Path(__file__).parents[1] / "paper" / "tables"
    for name, make in (("new_main", T.main_table), ("new_rivals", T.rivals_table), ("new_coverage", T.coverage_table),
                       ("new_expectations", T.expectations_table), ("supp_new_bylaw", T.bylaw_table)):
        tex, n = re.subn(r"\}\n\\label\{", lambda m: NOTE + m.group(0), make(R), count=1)
        assert n == 1, name
        (out / f"{name}.tex").write_text("% Written by experiments/phase37_tables_971.py (the functions of phase37_tables.py on 971 samples)\n" + tex, encoding="utf-8")
        print(out / f"{name}.tex")
