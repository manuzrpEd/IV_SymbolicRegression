"""The reduced-form check of Phase 15 on the Engel curves of the Mexican survey (ENIGH 2022). Not pre-specified.

    python experiments/phase15_enigh.py     # no search -> phase15/enigh_check.md, enigh_check.json

For each of the 24 selections of the method (eight shares, three samples; `phase12/apps_enigh.jsonl`, field `new`)
and for the selection of the larger candidate set on the same sample (field `old`), the control-function deviation
of the selected formula (`symiv.reduced_form.control_function_deviation`, defaults), with log expenditure as the
regressor and log household wages as the instrument. The deviation is not clustered by sampling unit; its point
value does not depend on that, the Wald statistic would. This was computed after Phase 15 had been read.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import phase10_enigh as E  # noqa: E402

from symiv.expressions import parametrize  # noqa: E402
from symiv.reduced_form import control_function_deviation  # noqa: E402

HERE = Path(__file__).parent
VERDICT = {"identified": "concordant", "weakly identified": "discordant", "rejected": "rejected"}


def main() -> None:
    warnings.filterwarnings("ignore")
    d = E.load()
    kids = d["menores"].to_numpy()
    masks = {"all": kids >= 0, "nokids": kids == 0, "kids": kids > 0}
    rows = [json.loads(l) for l in (HERE / "phase12" / "apps_enigh.jsonl").open(encoding="utf-8")]
    out, res = ["# The reduced-form check on the Engel curves of ENIGH 2022 (not pre-specified)\n",
                "Written by `experiments/phase15_enigh.py`. The amended verdict keeps a concordant verdict when the deviation is at most 0.10.\n",
                "| Share | Sample | n | Candidates of the method: verdict | deviation | Larger candidate set: verdict | deviation |",
                "|---|---|---|---|---|---|---|"], {}
    for r in sorted(rows, key=lambda r: r["key"]):
        share, sub = r["key"].split("|")
        dd = d[masks[sub]]
        y, X, Z = dd[share].to_numpy(float), dd[["logexp"]].to_numpy(float), dd[["logwages"]].to_numpy(float)
        cell = {}
        for tag in ("new", "old"):
            f = parametrize(r[tag]["expr"], 1)
            c = control_function_deviation(f, X, y, Z)
            cell[tag] = dict(expr=r[tag]["expr"], verdict=r[tag]["verdict"], dev=c["dev"], n=len(y))
        res[r["key"]] = cell
        out.append(f"| {share} | {sub} | {len(y)} | {VERDICT[cell['new']['verdict']]} | {cell['new']['dev']:.3f} | "
                   f"{VERDICT[cell['old']['verdict']]} | {cell['old']['dev']:.3f} |")
    for tag, name in (("new", "candidates of the method"), ("old", "larger candidate set")):
        c = [v[tag] for v in res.values() if v[tag]["verdict"] == "identified"]
        out.append(f"\nConcordant with the {name}: {len(c)} of {len(res)}; of these, deviation at most 0.10: {sum(x['dev'] <= 0.10 for x in c)}.")
    (HERE / "phase15" / "enigh_check.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    (HERE / "phase15" / "enigh_check.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    main()
