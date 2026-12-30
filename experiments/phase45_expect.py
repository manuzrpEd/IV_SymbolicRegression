"""Phase 45: the decision rule and the expectations of `phase45.py`, scored from its records (DRAFT, as that file).

    python experiments/phase45_expect.py [--trial]      # -> phase45/expectations.md

The rule and the expectations are those of the docstring of `phase45.py`; this file only reads `app.jsonl`.
  RULE  on pooled:ns, annual bias at the median point: the conclusion CHANGES iff the 95% interval of the paired
        difference H_iv - D excludes zero and |H_iv - D| > THRESHOLD (0.25 percentage points a year).
  X1    the linear form with the control columns is rejected (lack of fit against u2 or J, at 5%) in every wave.
  X2    the conclusion does not change by the rule.
  X3    the placebo's I of D for the annual bias at the median contains zero (a check of the method).
With --trial the same lines are applied to the records of the trials (the 2022 wave only): a test of this file.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

ALPHA = 0.05
MEDIAN = 1  # the median point among the three


def rejected(t: dict) -> bool:
    return bool(t["u2"][2] < ALPHA or t["J"][2] < ALPHA)


def rule(r: dict, threshold: float) -> dict:
    i = r["layout"]["annual"][0] + MEDIAN
    h, d = r["est"]["H_iv"]["f"][i], r["est"]["G5_u2"]["f"][i]
    lo, hi = r["ci"]["B5_u2"]["lo"][i], r["ci"]["B5_u2"]["hi"][i]
    outside = not (lo <= h <= hi)
    far = abs(h - d) > threshold
    pair = r["ci"].get("H_iv-B5_u2")
    plo, phi = (pair["lo"][i], pair["hi"][i]) if pair else (None, None)
    excl = None if plo is None else bool(not (plo <= 0 <= phi))
    return dict(H=h, D=d, lo=lo, hi=hi, outside=outside, far=far, plo=plo, phi=phi, excl=excl,
                changes=None if excl is None else bool(excl and far), other=bool(outside and far))


def main() -> None:
    import phase45 as P

    parser = argparse.ArgumentParser()
    parser.add_argument("--trial", action="store_true")
    args = parser.parse_args()
    od = P.out_dir(args.trial)
    rs = {(r["unit"], r["arm"]): r for r in P.P26.read(od / P.FILE) if "error" not in r}
    pc = lambda v: f"{100 * v:.2f}"  # noqa: E731
    L = [f"# Phase 45: the decision rule and the expectations{' (TRIAL records: a test of the code)' if args.trial else ''}", ""]
    waves = {u: r for (u, a), r in rs.items() if u.startswith("wave:")}
    if waves:
        rej = {u: rejected(r["est"]["H_cf"]["t"]) for u, r in sorted(waves.items())}
        full = len(waves) == len(P.WAVES)
        L += [f"X1 (the linear form is rejected in every wave): {'MET' if all(rej.values()) and full else 'NOT MET' if full else 'not scored: ' + str(len(waves)) + ' of ' + str(len(P.WAVES)) + ' waves on record'}. "
              + "; ".join(f"{u}: u2 p = {r['est']['H_cf']['t']['u2'][2]:.4f}, J p = {r['est']['H_cf']['t']['J'][2]:.4f}" for u, r in sorted(waves.items())), ""]
    else:
        L += ["X1: no record of a wave.", ""]
    main_unit = ("placebo", "ns") if args.trial else ("pooled", "ns")
    if main_unit in rs and "ci" in rs[main_unit]:
        v = rule(rs[main_unit], P.THRESHOLD)
        if v["changes"] is None:
            L += [f"RULE, X2: the record of {main_unit[0]}:{main_unit[1]} has no interval of the paired difference; not scored.", ""]
        else:
            L += [f"RULE on {main_unit[0]}:{main_unit[1]} (annual bias at the median point, percent a year): H_iv = {pc(v['H'])}, D = {pc(v['D'])}, H_iv - D = {pc(v['H'] - v['D'])}, "
                  f"interval of the paired difference [{pc(v['plo'])}, {pc(v['phi'])}]; excludes zero: {v['excl']}; |H_iv - D| > {pc(P.THRESHOLD)}: {v['far']}. "
                  f"The conclusion {'CHANGES' if v['changes'] else 'does not change'}.",
                  f"X2 (the conclusion does not change): {'MET' if not v['changes'] else 'NOT MET'}.", ""]
        L += [f"Beside the rule (not the rule): I of D = [{pc(v['lo'])}, {pc(v['hi'])}]; H_iv outside it: {v['outside']}; a rule on it would say: {'changes' if v['other'] else 'does not change'}.", ""]
        for other in (("pooled", "s"), ("no2020", "ns")):
            if other in rs and "ci" in rs[other]:
                w = rule(rs[other], P.THRESHOLD)
                L += [f"Beside it, {other[0]}:{other[1]}: H_iv = {pc(w['H'])}, D = {pc(w['D'])}, paired difference [{'' if w['plo'] is None else pc(w['plo'])}, {'' if w['phi'] is None else pc(w['phi'])}]; the rule would say: {'not scored' if w['changes'] is None else 'changes' if w['changes'] else 'does not change'}.", ""]
    else:
        L += [f"RULE, X2: no record of {main_unit[0]}:{main_unit[1]} with intervals.", ""]
    if ("placebo", "ns") in rs and "ci" in rs[("placebo", "ns")]:
        v = rule(rs[("placebo", "ns")], P.THRESHOLD)
        L += [f"X3 (the placebo's I contains zero): {'MET' if v['lo'] <= 0 <= v['hi'] else 'NOT MET'}. D = {pc(v['D'])}, I = [{pc(v['lo'])}, {pc(v['hi'])}]; H_iv = {pc(v['H'])}.", ""]
    else:
        L += ["X3: no record of the placebo with intervals.", ""]
    (od / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {od / 'expectations.md'}")


if __name__ == "__main__":
    main()
