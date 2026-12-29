"""Phase 44 (DRAFT): the expectations H1-H13 of `phase44.EXPECTATIONS`, scored from the records. Written with the
specification, before any replication of the design.

    python experiments/phase44_expect.py [--trial]      # -> phase44/expectations.md
"""
from __future__ import annotations

import argparse

import numpy as np

import phase44 as P

J = P.J_EL
LISTED = ("addlog", "translog", "quaids", "lib")


def cell(R, kind, truths, n, variant):
    truths = (truths,) if isinstance(truths, str) else truths
    return [r for r in R if r["kind"] == kind and r["truth"] in truths and r["n"] == n and r["variant"] == variant]


def errs(rs, a, e, bench=None):
    return [P.err_of(r, a, e, bench) for r in rs]


def pairs(rs, a1, e1, a2, e2):
    out = [(P.err_of(r, a1, e1), P.err_of(r, a2, e2)) for r in rs]
    return [(x, y) for x, y in out if x is not None and y is not None]


def share(v) -> str:
    return "no records" if not len(v) else f"{sum(v)} of {len(v)} ({100 * np.mean(v):.1f}%)"


def main(trial: bool) -> None:
    od = P.out_dir(trial)
    mc, sv, b3, ct, sz = (P.records(od, k) for k in ("mc", "survey", "b399", "ctrl", "size"))
    new = P.new_truths()
    srx = tuple(t for t in new if t.startswith("srx_"))
    L = ["# Phase 44: the expectations", "", f"Written by `experiments/phase44_expect.py` from {len(mc)} replications of MC, {len(sv)} of SURVEY, {len(b3)} of B399, {len(ct)} of CTRL, {len(sz)} of SIZE.", ""]

    def line(name: str, ok, text: str) -> None:
        L.append(f"- **{name}**: {'no records' if ok is None else ('met' if ok else 'NOT met')}. {text}")

    p = pairs(cell(mc, "mc", LISTED, 2000, "base"), "s", "G5_u2", "ns", "G5_u2")
    ratio = [x / y for x, y in p if y > 0]
    line("H1", None if not ratio else bool(np.median(ratio) > 1), f"median ratio with/without {np.median(ratio) if ratio else float('nan'):.3f} over {len(ratio)} replications")

    p = [(x, y) for x, y in pairs(cell(mc, "mc", (*srx, "logis35", "sizex35", "kink35"), 2000, "base"), "s", "G5_u2", "ns", "G5_u2") if abs(x - y) > 1e-9]
    line("H2", None if not p else bool(np.mean([x < y for x, y in p]) > 0.5), f"closer with the searches in {share([x < y for x, y in p])} of the replications in which they differ")

    h, _ = P.cover(cell(mc, "mc", LISTED, 2000, "base"), "s", "B5_u2", J)
    line("H3", None if not h else bool(np.mean(h) >= 0.90), f"I with the searches covers in {share(h)}")

    h, _ = P.cover(cell(mc, "mc", P.OLD, 2000, "base"), "ns", "pli_aic", J)
    hb, _ = P.cover(cell(mc, "mc", P.OLD, 2000, "base"), "ns", "pli", J)
    line("H4", None if not h else bool(np.mean(h) >= 0.90), f"the polynomial by AIC covers in {share(h)}; by BIC {share(hb)}")

    p = pairs(cell(mc, "mc", (*P.OLD, *new), 2000, "base"), "s", "G5_u2", "ns", "T")
    line("H5", None if not p else bool(np.mean([x < y for x, y in p]) > 0.5), f"D with searches closer than the templates by BIC in {share([x < y for x, y in p])}")

    p = [(x, y) for x, y in pairs(cell(mc, "mc", ("bump50", "inter35", "kink35", "logis35", "sizex35"), 2000, "base"), "ns", "G5_u2", "ns", "A5") if abs(x - y) > 1e-9]
    line("H6", None if not p else bool(np.mean([x < y for x, y in p]) > 0.5), f"D closer than the average without tests in {share([x < y for x, y in p])} of the replications in which they differ")

    res, txt = [], []
    for n in (2000, 8000):
        rs = cell(mc, "mc", "bump50", n, "base")
        d, q = [x for x in errs(rs, "s", "G5_u2") if x is not None], [x for x in errs(rs, "ns", "pli") if x is not None]
        if d and q:
            res.append(np.median(d) < np.median(q))
            txt.append(f"n = {n}: D {np.median(d):.3f}, pli {np.median(q):.3f}")
    line("H7", None if len(res) < 2 else bool(all(res)), "; ".join(txt))

    rs = cell(sv, "survey", "survey", 2000, "hh")
    d, q = [x for x in errs(rs, "ns", "G5_u2") if x is not None], [x for x in errs(rs, "ns", "pli") if x is not None]
    h, _ = P.cover(rs, "ns", "B5_u2", J, bench=P.BENCH[0])
    line("H8", None if not (d and q and h) else bool(np.median(d) <= 1.10 * np.median(q) and np.mean(h) >= 0.85),
         f"error of D over that of pli {np.median(d) / np.median(q) if d and q else float('nan'):.3f}; I covers the benchmark in {share(h)}; against the other benchmarks: "
         + "; ".join(f"{b_}: {P.ratio_ci([P.err_of(r, 'ns', 'G5_u2', b_) for r in rs], [P.err_of(r, 'ns', 'pli', b_) for r in rs])}, {share(P.cover(rs, 'ns', 'B5_u2', J, bench=b_)[0])}" for b_ in P.BENCH[1:]))

    res, txt = [], []
    for t in P.CTRL_TRUTHS:
        rs = [r for r in ct if r["truth"] == t]
        e9 = [r["arms"]["jv9"]["est"]["G5_u2"]["E"]["error"] for r in rs]
        e5 = [r["arms"]["jv5"]["est"]["G5_u2"]["E"]["error"] for r in rs]
        if rs:
            res.append(np.median(e9) < 0.7 * np.median(e5))
            txt.append(f"{t}: {np.median(e9) / np.median(e5):.3f}")
    line("H9", None if not res else bool(all(res)), "error with 8 control columns over that with 4: " + "; ".join(txt))

    out_ = [r["arms"]["jv5"]["x"]["lfv"]["cf"][2] < 0.05 for r in ct if "cf" in r["arms"]["jv5"]["x"].get("lfv", {})]
    in_ = [r["arms"]["ns"]["x"]["lfv"]["cf"][2] < 0.05 for r in cell(mc, "mc", ("translog", "rbf"), 2000, "base") if "cf" in r["arms"]["ns"]["x"].get("lfv", {})]
    line("H10", None if not (out_ and in_) else bool(np.mean(out_) >= 0.5 and np.mean(in_) <= 0.10), f"LFv rejects in {share(out_)} of the samples with the sine and in {share(in_)} of the base samples")

    h399, l399 = P.cover(b3, "ns", "B5_u2", J)
    h99, l99 = P.cover(b3, "ns", "B5_u2", J, nest="99")
    ok = None if not (h399 and h99) else bool(abs(np.mean(h399) - np.mean(h99)) <= 0.03 and np.median(l399) >= 0.95 * np.median(l99))
    line("H11", ok, f"399 resamples: {share(h399)}; 99: {share(h99)}; median length 399 over 99: {np.median(l399) / np.median(l99) if l399 and l99 else float('nan'):.3f}")

    worst, txt = [], []
    for t in P.SIZE_TRUTHS:
        for n in P.SIZE_N:
            for v in P.SIZE_DESIGNS:
                f = [r["forms"][t] for r in cell(sz, "size", t, n, v)]
                if f:
                    a, b = np.mean([x["u2"][2] < 0.05 for x in f]), np.mean([x["J"][2] < 0.05 for x in f])
                    worst += [a, b]
                    txt.append(f"{t} {n} {v}: {a:.3f} / {b:.3f}")
    line("H12", None if not worst else bool(max(worst) <= 0.08), "lack of fit u2 / J: " + "; ".join(txt))

    res, txt = [], []
    for t in P.SIZE_TRUTHS:
        f = [r["forms"][t] for r in cell(sz, "size", t, 2000, "iid")]
        if f:
            a = np.mean([x["naive_u2"][2] < 0.05 for x in f])
            res.append(a > 0.08)
            txt.append(f"{t}: {a:.3f}")
    line("H13", None if not res else bool(all(res)), "lack of fit u2 with the first stage ignored rejects the true form in " + "; ".join(txt))

    (od / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--trial", action="store_true")
    main(ap.parse_args().trial)
