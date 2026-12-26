"""Phase 42: the expectations of `experiments/phase42.py` (its constant EXPECTATIONS) scored from the records.

    python experiments/phase42_expect.py [--trial]     # -> phase42/expectations.md (or phase42/trial/expectations.md)

Reads the records only. An expectation whose cells are not all on disk is reported as "not yet". With --trial the numbers
come from the trial records (replication numbers outside the design): a test of this script, not a result.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import phase42 as P  # noqa: E402

import numpy as np  # noqa: E402

ARGS = sys.argv[1:]
TRIAL = "--trial" in ARGS
OD = P.out_dir(TRIAL)
R = P.records(OD, "mc")
LISTED = ("addlog", "translog", "quaids", "lib")
NEAR = ("sr", "pli3", "rbf")
TIE = ("translog", "pli3", "rbf")
N8 = ("translog", "pli3", "rbf", "sr")
N32 = ("translog", "rbf", "sr")
J_EL, J_SZ = P.J_EL, P.J_SZ
L: list[str] = []


def cell(t, n=2000, v="base", arm="ns", boot=False, need=None):
    rs = [r for r in R if (r["truth"], r["n"], r["variant"]) == (t, n, v) and arm in r["arms"] and (not boot or "ci" in r["arms"][arm])]
    return rs


def complete(t, n=2000, v="base") -> bool:
    return TRIAL or len(cell(t, n, v)) >= P.R_NS[n]


def err(r, name, k="error", arm="ns"):
    e = r["arms"][arm]["est"].get(name, {})
    return e["E"][k] if "E" in e and e["E"][k] is not None else np.nan


def med(rs, name, k="error", arm="ns") -> float:
    v = np.array([err(r, name, k, arm) for r in rs], float)
    return float(np.nanmedian(v)) if np.isfinite(v).any() else float("nan")


def closer(rs, a, b, k="error") -> tuple[int, int]:
    d = [(err(r, a, k), err(r, b, k)) for r in rs]
    d = [(x, y) for x, y in d if np.isfinite(x) and np.isfinite(y) and x != y]
    return sum(x < y for x, y in d), len(d)


def cov(rs, ci, j, arm="ns") -> tuple[int, int, float]:
    h, ln = P.cover(rs, arm, ci, j)
    return int(sum(h)), len(h), float(np.median(ln)) if ln else float("nan")


def rate(a, b) -> str:
    return "-" if not b else f"{a} of {b} ({100 * a / b:.1f}%)"


def say(tag: str, met, text: str) -> None:
    L.append(f"- **{tag}**: {'not yet' if met is None else ('met' if met else 'NOT met')}. {text}")


def rej(rs, name, g) -> float:
    v = [r["arms"]["ns"]["est"][name]["t"][g][2] < 0.05 for r in rs if "t" in r["arms"]["ns"]["est"].get(name, {})]
    return float(np.mean(v)) if v else float("nan")


def main() -> None:
    L.extend([f"# Phase 42: the expectations{' (TRIAL records: a test of the script)' if TRIAL else ''}", "", f"Written by `experiments/phase42_expect.py` from {len(R)} replications.", ""])
    ok_all = lambda cells: all(complete(*c) for c in cells)  # noqa: E731

    # E1 the size of the tests
    cs = [("addlog", 2000, "addlog"), ("translog", 2000, "translog"), ("translog", 8000, "translog")]
    v = [(rej(cell(t, n), f, "u2"), rej(cell(t, n), f, "J")) for t, n, f in cs]
    met = None if not ok_all([(t, n) for t, n, _ in cs]) else all(0.02 <= a <= 0.08 and 0.02 <= b <= 0.08 for a, b in v)
    say("E1", met, "the true textbook form rejected (lack of fit u2 / J): " + "; ".join(f"{t} n={n}: {a:.3f} / {b:.3f}" for (t, n, _), (a, b) in zip(cs, v)))

    # E2-E4 against the polynomial in the logs with products (pli), n = 2,000
    w = {t: closer(cell(t), "G5_u2", "pli") for t in P.TRUTHS}
    ratio = {t: med(cell(t), "G5_u2") / med(cell(t), "pli") for t in P.TRUTHS}
    sh = lambda t: w[t][0] / w[t][1] if w[t][1] else float("nan")  # noqa: E731
    show = lambda ts: "D closer than pli, ratio of the medians: " + "; ".join(f"{t} {rate(*w[t])}, {ratio[t]:.3f}" for t in ts)  # noqa: E731
    say("E2 (a predicted loss)", None if not ok_all([("addlog",), ("quaids",)]) else (sh("addlog") <= 0.40 and 1.05 <= ratio["addlog"] <= 1.35 and sh("quaids") <= 0.45 and 1.00 <= ratio["quaids"] <= 1.15),
        show(("addlog", "quaids")))
    say("E3", None if not ok_all([(t,) for t in TIE]) else (all(0.40 <= sh(t) <= 0.62 and 0.94 <= ratio[t] <= 1.06 for t in ("translog", "rbf")) and sh("pli3") >= 0.50 and 0.92 <= ratio["pli3"] <= 1.04), show(TIE))
    say("E4", None if not ok_all([("lib",), ("sr",)]) else all(sh(t) >= 0.58 and ratio[t] <= 0.97 for t in ("lib", "sr")), show(("lib", "sr")))

    # E5 against the splines
    a = b = 0
    rr, rb = {}, {}
    for t in P.TRUTHS:
        x, y = closer(cell(t), "G5_u2", "cf")
        a, b = a + x, b + y
        rr[t] = med(cell(t), "G5_u2") / med(cell(t), "cf")
        rb[t] = med(cell(t), "G5_u2") / med(cell(t), "cf_big")
    say("E5", None if not ok_all([(t,) for t in P.TRUTHS]) else (b > 0 and a / b >= 0.55 and sum(r <= 1.0 for r in rr.values()) >= 5 and sum(r <= 1.0 for r in rb.values()) >= 6),
        f"D closer than the spline of cross-validation, pooled: {rate(a, b)}; ratio of the medians: " + ", ".join(f"{t} {r:.3f}" for t, r in rr.items())
        + "; over the spline of the larger grid: " + ", ".join(f"{t} {r:.3f}" for t, r in rb.items()))

    # E6 a predicted loss against the true form fitted directly
    w = {n: closer(cell("translog", n), "G5_u2", "translog") for n in (2000, 8000)}
    say("E6 (a predicted loss)", None if not ok_all([("translog", 2000), ("translog", 8000)]) else all(w[n][1] > 0 and w[n][0] / w[n][1] < 0.45 for n in w),
        "D closer than the fixed translog where it is true: " + "; ".join(f"n={n} {rate(*w[n])}" for n in w))

    # E7 least squares and 2SLS
    r_ols = {t: med(cell(t), "ols_translog") / med(cell(t), "G5_u2") for t in P.TRUTHS}
    r_iv = {t: med(cell(t), "iv_translog") / med(cell(t), "G5_u2") for t in P.TRUTHS}
    say("E7", None if not ok_all([(t,) for t in P.TRUTHS]) else (all(r >= 2.5 for r in r_ols.values()) and sum(r >= 1.1 for r in r_iv.values()) >= 5),
        "median function error over that of D: OLS translog " + ", ".join(f"{t} {r:.2f}" for t, r in r_ols.items()) + "; 2SLS translog " + ", ".join(f"{t} {r:.2f}" for t, r in r_iv.items()))

    # E8 coverage of I, listed truths
    c = {(t, j): cov(cell(t, boot=True), "B5_u2", j) for t in LISTED for j in (J_EL, J_SZ)}
    good = [n > 0 and 0.91 <= h / n <= 0.98 for h, n, _ in c.values()]
    say("E8", None if not ok_all([(t,) for t in LISTED]) else all(good), "coverage of I (elasticity; size effect): " + "; ".join(f"{t} {rate(*c[(t, J_EL)][:2])}; {rate(*c[(t, J_SZ)][:2])}" for t in LISTED))

    # E9 coverage of I, truths on no list, n = 2,000
    c = {t: cov(cell(t, boot=True), "B5_u2", J_EL) for t in NEAR}
    say("E9 (a predicted shortfall)", None if not ok_all([(t,) for t in NEAR]) else all(n > 0 and 0.84 <= h / n <= 0.94 for h, n, _ in c.values()),
        "coverage of I, elasticity: " + "; ".join(f"{t} {rate(*c[t][:2])}" for t in NEAR) + "; size effect (no expectation): " + "; ".join(f"{t} {rate(*cov(cell(t, boot=True), 'B5_u2', J_SZ)[:2])}" for t in NEAR))

    # E10 lengths
    def lens(t, ci, n=2000, tuned=False):
        rs = [r for r in cell(t, n, boot=True) if not tuned or "cf_rep" in r["arms"]["ns"]["ci"]]
        return cov(rs, ci, J_EL)[2]

    a = {t: lens(t, "B5_u2") / lens(t, "pli") for t in LISTED}
    b = {t: lens(t, "B5_u2") / lens(t, "cf_held") for t in LISTED}
    d = {t: lens(t, "B5_u2", tuned=True) / lens(t, "cf_rep", tuned=True) for t in LISTED}
    say("E10", None if not ok_all([(t,) for t in LISTED]) else (all(0.90 <= x <= 1.15 for x in a.values()) and all(0.95 <= x <= 1.10 for x in b.values()) and sum(x <= 0.6 for x in d.values()) >= 3),
        "median length of I over that of pli: " + ", ".join(f"{t} {x:.2f}" for t, x in a.items()) + "; over the spline, tuning held: " + ", ".join(f"{t} {x:.2f}" for t, x in b.items())
        + "; over the spline, tuning chosen again: " + ", ".join(f"{t} {x:.2f}" for t, x in d.items()))

    # E11 what I is: the resamples without a passing form; the tests held
    fell = {t: float(np.median([r["arms"]["ns"]["ci"]["B5_u2"]["fell"] for r in cell(t, boot=True)])) if cell(t, boot=True) else float("nan") for t in LISTED}
    hb = [cov(cell(t, boot=True), "B5_u2", J_EL)[:2] for t in LISTED]
    hw = [cov(cell(t, boot=True), "W5_u2", J_EL)[:2] for t in LISTED]
    pb, pw = sum(h for h, _ in hb) / max(1, sum(n for _, n in hb)), sum(h for h, _ in hw) / max(1, sum(n for _, n in hw))
    say("E11", None if not ok_all([(t,) for t in LISTED]) else (all(x >= 0.6 for x in fell.values()) and abs(pb - pw) <= 0.03),
        "median share of the resamples in which no form passes: " + ", ".join(f"{t} {x:.2f}" for t, x in fell.items()) + f"; coverage pooled over the listed truths: I {100 * pb:.1f}%, tests held {100 * pw:.1f}%")

    # E12 n = 8,000
    rep = lambda t, n: float(np.mean([bool(r["arms"]["ns"]["est"]["G5_u2"].get("rep")) for r in cell(t, n)])) if cell(t, n) else float("nan")  # noqa: E731
    r8 = {t: (med(cell(t, 8000), "G5_u2") / med(cell(t, 8000), "pli") if cell(t, 8000) else float("nan")) for t in N8}
    w8 = {t: closer(cell(t, 8000), "G5_u2", "pli") for t in N8}
    c8 = {t: med(cell(t, 8000), "G5_u2") / med(cell(t, 8000), "cf") if cell(t, 8000) else float("nan") for t in N8}
    cv = {t: cov(cell(t, 8000, boot=True), "B5_u2", J_EL) for t in N8}
    lp = {t: cov(cell(t, 8000, boot=True), "B5_u2", J_EL)[2] / cov(cell(t, 8000, boot=True), "pli", J_EL)[2] if cell(t, 8000, boot=True) else float("nan") for t in N8}
    csz = cov(cell("rbf", 8000, boot=True), "B5_u2", J_SZ)
    frac = lambda c: c[0] / c[1] if c[1] else float("nan")  # noqa: E731
    ok8 = (frac(w8["sr"]) >= 0.70 and r8["sr"] <= 0.75 and all(0.85 <= r8[t] <= 1.02 for t in TIE) and c8["translog"] >= 1.10 and c8["pli3"] >= 1.10
           and frac(cv["translog"]) >= 0.90 and frac(cv["sr"]) >= 0.90 and frac(csz) < 0.90)
    say("E12", None if not ok_all([(t, 8000) for t in N8]) else ok8,
        "n = 8,000: " + "; ".join(f"{t}: an average reported in {100 * rep(t, 8000):.0f}%, D closer than pli {rate(*w8[t])}, error over pli's {r8[t]:.3f}, over the spline's {c8[t]:.3f}, I covers {rate(*cv[t][:2])}, length over pli's {lp[t]:.2f}" for t in N8) + f"; rbf, the size effect: I covers {rate(*csz[:2])}")

    # E13 more endogeneity; a control function that the control spline cannot represent
    en = cell("translog", 2000, "endo", boot=True) + cell("rbf", 2000, "endo", boot=True)
    ce, co = cov(en, "B5_u2", J_EL), cov(en, "ols_translog", J_EL)
    re = {t: med(cell(t, 2000, "endo"), "G5_u2") / med(cell(t, 2000, "endo"), "pli") for t in ("translog", "rbf")}
    ro = {t: med(cell(t, 2000, "cfout"), "G5_u2") / med(cell(t, 2000, "cfout"), "pli") for t in ("translog", "rbf")}
    out = [r for t in ("translog", "rbf") for r in cell(t, 2000, "cfout")]
    chk = [r["arms"]["ns"]["check"].get("p", 1.0) < 0.05 for r in out]
    ready = ok_all([(t, 2000, v) for t in ("translog", "rbf") for v in ("endo", "cfout")])
    say("E13", None if not ready else (ce[1] > 0 and ce[0] / ce[1] >= 0.90 and co[1] > 0 and co[0] / co[1] <= 0.10 and all(0.95 <= x <= 1.12 for x in re.values())
                                       and all(x >= 1.5 for x in ro.values()) and np.mean(chk) <= 0.25),
        f"endo: I covers {rate(*ce[:2])}, the OLS interval {rate(*co[:2])}, error of D over that of pli " + ", ".join(f"{t} {x:.2f}" for t, x in re.items())
        + "; cfout (a predicted loss): error of D over that of pli " + ", ".join(f"{t} {x:.2f}" for t, x in ro.items()) + f"; the check rejects in {100 * np.mean(chk) if chk else float('nan'):.1f}%")

    # E14 the searches
    def arm_ratio(ts):
        v = [err(r, "G5_u2", arm="s") / err(r, "G5_u2") for t in ts for r in cell(t, arm="s")]
        return float(np.median(v)) if v else float("nan"), len(v)

    m, k = arm_ratio(LISTED)
    d = [(err(r, "G5_u2", arm="s"), err(r, "G5_u2")) for r in cell("sr", arm="s")]
    d = [(x, y) for x, y in d if x != y]
    ws = sum(x < y for x, y in d)
    d8 = [(err(r, "G5_u2", arm="s"), err(r, "G5_u2")) for r in cell("sr", 8000, arm="s")]
    d8 = [(x, y) for x, y in d8 if x != y]
    ws8 = sum(x < y for x, y in d8)
    say("E14", None if not ok_all([(t,) for t in (*LISTED, "sr")] + [("sr", 8000)]) else (0.97 <= m <= 1.03 and len(d) > 0 and ws / len(d) >= 0.55 and len(d8) > 0 and ws8 / len(d8) >= 0.55),
        f"with the searches over without: listed truths, median ratio {m:.3f} ({k} replications); sr: closer with the searches in {rate(ws, len(d))} at n = 2,000 and {rate(ws8, len(d8))} at n = 8,000")

    # E15 the constants
    S = P.records(OD, "sens")
    base = [r for r in cell(*P.SENS_CELL) if TRIAL or r["r"] < P.R_SENS]
    ref = med(base, "G5_u2")
    vs = {"3 forms": med(base, "G3_u2"), "10 forms": med(base, "G10_u2"), "level 1%": med(base, "G5_u2@0.01"), "level 10%": med(base, "G5_u2@0.1"), "offset 1": med(base, "G5_u1"), "offset 3": med(base, "G5_u3")}
    for s in P.SENS:
        vs[s] = med([r for r in S if r["sens"] == s], "G5_u2")
    ready = TRIAL or (len(base) >= P.R_SENS and all(sum(r["sens"] == s for r in S) >= P.R_SENS for s in P.SENS))
    say("E15", None if not ready else all(abs(x / ref - 1) <= 0.08 for x in vs.values()), f"median function error, the procedure {ref:.3f}; " + ", ".join(f"{k} {x:.3f}" for k, x in vs.items()))

    # E16 the number of resamples
    Bq = P.records(OD, "b399")
    keys = {P.key(r) for r in Bq}
    same = [r for r in R if P.key(r) in keys and "ci" in r["arms"]["ns"]]
    c99, c399 = cov(same, "B5_u2", J_EL), cov(Bq, "B5_u2", J_EL)
    ready = TRIAL or len(Bq) >= P.R_399
    say("E16", None if not ready or not c99[1] or not c399[1] else (abs(c99[0] / c99[1] - c399[0] / c399[1]) <= 0.05 and 0.95 <= c399[2] / c99[2] <= 1.10),
        f"I with 99 resamples covers {rate(*c99[:2])}, median length {c99[2]:.3f}; with 399 {rate(*c399[:2])}, {c399[2]:.3f}")

    # E17 n = 32,000 (estimates only)
    q = {t: {e: med(cell(t, 32000), e) for e in ("G5_u2", "pli", "translog", "cf")} for t in N32}
    ok32 = (q["translog"]["G5_u2"] <= 1.15 * q["translog"]["translog"] and q["rbf"]["G5_u2"] <= 0.90 * q["rbf"]["pli"] and q["sr"]["G5_u2"] >= 1.05 * q["sr"]["pli"]
            and all(q[t]["G5_u2"] <= 1.05 * q[t]["cf"] for t in N32))
    say("E17", None if not ok_all([(t, 32000) for t in N32]) else ok32,
        "n = 32,000, median function error: " + "; ".join(f"{t}: D {q[t]['G5_u2']:.3f}, pli {q[t]['pli']:.3f}, fixed translog {q[t]['translog']:.3f}, spline {q[t]['cf']:.3f}" for t in N32))

    # E18 the control function outside the control spline, at the sd of the survey
    o1, b0 = cell("translog", 2000, "cfout1"), cell("translog")
    r1 = med(o1, "G5_u2") / med(o1, "pli") if o1 else float("nan")
    rb = med(o1, "G5_u2") / med(b0, "G5_u2") if o1 and b0 else float("nan")
    c1 = cov(cell("translog", 2000, "cfout1", boot=True), "B5_u2", J_EL)
    k1 = [r["arms"]["ns"]["check"].get("p", 1.0) < 0.05 for r in o1]
    say("E18", None if not o1 or not ok_all([("translog", 2000, "cfout1"), ("translog",)]) else (0.92 <= r1 <= 1.20 and rb <= 1.3 and c1[1] > 0 and c1[0] / c1[1] >= 0.88 and np.mean(k1) <= 0.15),
        f"cfout1: error of D over that of pli {r1:.3f}, over that of D in the base cell {rb:.3f}; I covers {rate(*c1[:2])}; the check rejects in {100 * np.mean(k1) if k1 else float('nan'):.1f}%")

    # the applications
    A = P.records(OD, "app")
    L.extend(["", "## The applications", ""])
    E2 = [r for r in A if r["data"] == "enigh" and (TRIAL or not r.get("rows"))]
    if E2:
        rep_n = sum(bool(r["arms"]["s"]["est"]["G5_u2"].get("rep")) for r in E2)
        chk = sum(r["arms"]["s"]["check"].get("p", 1.0) < 0.05 for r in E2)
        say("A1", None if len(E2) < 8 and not TRIAL else (rep_n <= 3 and chk >= 5), f"D reports an average for {rep_n} of {len(E2)} shares; the check rejects for {chk}")
        f = next((r for r in E2 if r["unit"] == "food_home"), None)
        if f is not None:
            e = f["arms"]["s"]["est"]
            d, s = e["G5_u2"]["f"][J_EL], e["cf"]["f"][J_EL]
            sh = f["arms"]["s"]["shape"]
            say("A2", 0.41 <= d <= 0.47 and abs(d - s) <= 0.03, f"food at home: elasticity of D {d:.3f}, of the spline {s:.3f}")
            ci = f["arms"]["s"]["ci"]
            ln = {k: ci[k]["hi"][J_EL] - ci[k]["lo"][J_EL] for k in ("B5_u2", "pli", "cf_rep")}
            say("A5", 0.8 <= ln["B5_u2"] / ln["pli"] <= 1.3 and ln["cf_rep"] / ln["B5_u2"] >= 2.0,
                f"food at home, length of the interval for the elasticity: I {ln['B5_u2']:.3f}, pli {ln['pli']:.3f}, the spline with its tuning chosen again {ln['cf_rep']:.3f}")
            say("A4", sh["outside"] <= 0.005 and sh["elast_negative"] <= 0.01, f"food at home: share of D outside [0, 1] at {sh['outside']:.4f} of the households; elasticity negative at {sh['elast_negative']:.4f} of the interior households")
    else:
        say("A1", None, "no record of the survey")
    E1 = [r for r in A if r["data"] == "engel"]
    if E1 and not TRIAL:
        A41 = {r["sample"]: r for r in P.P26.read(P.P41.OUT / "app.jsonl") if "error" not in r and r["units"] == "median" and not r["cov"]}
        out, good = [], []
        for r in E1:
            ci, c41 = r["arms"]["s"]["ci"]["B5_u2"], A41[r["unit"]]["arms"]["s"]["ci"]["B5_u2"]
            ratio = (ci["hi"][4] - ci["lo"][4]) / (c41["hi"][4] - c41["lo"][4])
            good.append(bool(r.get("same_D")) and abs(ratio - 1) <= (0.20 if r["unit"] == "SHIW" else 0.15))
            out.append(f"{r['unit']}: D the same {r.get('same_D')}, length with 999 resamples over that with 99: {ratio:.2f}")
        say("A3", None if len(E1) < 3 else all(good), "; ".join(out))
    else:
        say("A3", None, "the Engel samples: no record (the trial runs on the development sample)")
    (OD / "expectations.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
