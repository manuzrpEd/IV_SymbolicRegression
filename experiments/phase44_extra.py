"""Phase 44: what the main text states beside the tables of `phase44_tables.py`, from the same records.

    python experiments/phase44_extra.py     # paper/tables/p44_formulas.tex, p44_decomp.tex, p44_extra_facts.md

Nothing is run again and no record is changed. Read: `phase44/calibration.json` and the calibration of `phase42` (the
constants of the fifteen truths and the points at which the functionals are evaluated) and `phase44/mc.jsonl` (the
replications). Written:

  p44_formulas.tex     the formula of every truth with its constants, its group, and where its local feature lies
                       relative to the median household, the point of the headline functional;
  p44_decomp.tex       under the truths that are themselves candidates (additive form, translog): how often the spline is
                       reported, how often the true form is in the reported average, how often it passes its own two tests,
                       and the median error of the procedure, of the variants that test three and ten forms, of the true
                       form fitted directly, of its pretest and of two polynomial rivals;
  p44_extra_facts.md   the same numbers in words, and: the share of the resamples of the interval in which no form passes;
                       the first-ranked form under the formula searched on public transport, whose elasticity at the median
                       household does not depend on its constants (an interval of length zero); the median absolute error of
                       the elasticity at the median household by estimator; the share of simulated budget shares outside
                       [0, 1] (20,000 draws a truth from the generator of the study with a seed of this script).

The procedure of the paper is the arm `ns` of the records (no searches); the arm `s` adds the three searches.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import phase44_tables as T  # noqa: E402  (imports phase44, which imports phase42 first)

import numpy as np  # noqa: E402

P, P42 = T.P, T.P42
TAB = T.ROOT / "paper" / "tables"
SRC = "% Written by experiments/phase44_extra.py from experiments/phase44/"
J_EL = T.J_EL


def c3(x: float, lead: bool = False) -> str:
    """A constant with three decimals and its sign (no sign for a leading positive constant)."""
    s = f"{abs(x):.3f}"
    return ("-" if x < 0 else "") + s if lead else (" - " if x < 0 else " + ") + s


def lin(beta, terms) -> str:
    out = c3(beta[0], True)
    for b, t in zip(beta[1:], terms):
        out += c3(b) + ("\\," + t if t else "")
    return out


def formulas() -> tuple[str, list[str]]:
    c = P42.cal(P.SHARE)
    sp, new = c.specs, P.new_specs()
    med = np.asarray(c.pts["med"], float)
    q0 = np.asarray(c.pts["q0"], float)
    Tl = np.log(c.X)
    mu = float(np.median(Tl[:, 0]))
    l1, l2 = "\\ell_1", "\\ell_2"
    rb = sp["rbf"]
    centre, scale, knots, gam = (np.asarray(rb[k], float) for k in ("centre", "scale", "knots", "beta"))
    kx = np.exp(centre[0] + scale[0] * np.unique(knots[:, 0]))
    ks = np.exp(centre[1] + scale[1] * np.unique(knots[:, 1]))
    cub = dict(zip(P42.monomials(3), sp["pli3"]["beta"][1:]))

    def mono(a) -> str:
        return "".join(f"{v}^{{{p}}}" if p > 1 else v for v, p in zip((l1, l2), a) if p)

    cubic = c3(sp["pli3"]["beta"][0], True) + "".join(c3(cub[a]) + "\\," + mono(a) for a in sorted(cub, key=lambda a: (sum(a), -a[0])))
    bumps = "\\textstyle\\sum_{k=1}^{9} \\gamma_k \\exp(-\\tfrac12 \\lVert u - c_k \\rVert^2)"
    dep = {k: np.asarray(new[k]["beta"], float) for k in ("bump25", "bump50", "inter35", "kink35", "logis35", "sizex35")}
    for k in ("kink35", "logis35"):
        assert abs(new[k]["par"]["mu"] - mu) < 1e-9
    none = "none"
    at_med = f"at the median household: $\\log x_1 = {mu:.3f}$, the median"
    rows = [
        ("Listed", "Additive in logs", lin(sp["addlog"]["beta"], (l1, l2)), none),
        ("", "Translog", lin(sp["translog"]["beta"], (l1, l2, l1 + "^2", l1 + l2, l2 + "^2")), none),
        ("", "Quadratic in log expenditure", lin(sp["quaids"]["beta"], (l1, l1 + "^2", l2)), none),
        ("", "Library form", "0.659\\,(x_1 + 0.335)^{-0.436} - 0.102\\,\\ell_2 - 0.109", none),
        ("Earlier, on no list", "Cubic in logs with products", cubic, none),
        ("", "Gaussian bumps", f"{c3(gam[0], True)}{c3(gam[1])}\\,u_1{c3(gam[2])}\\,u_2 + {bumps}",
         f"one of the nine bumps is centred at the median household; $\\gamma_k$ from ${gam[3:].min():.3f}$ to ${gam[3:].max():.3f}$"),
        ("", "Searched formula", "x_2^{-0.455}\\,\\bigl(x_1 + (x_1 + x_2 - 0.875)^{-0.337}\\bigr)^{-1}", none),
        ("Further", "Searched on public transport", "0.697\\,\\exp\\bigl(x_1/x_2 - \\max(0.083, x_1)\\bigr)",
         "none (the maximum binds below the first percentile of $x_1$); the elasticity, $1 + x_1(1/x_2 - 1)$ where $x_1 > 0.083$, is free of the constants"),
        ("", "Searched on clothing", "0.279 + 1.016\\,(0.519/x_2)^{x_1^2}/x_2", none),
        ("", "Additive plus bumps, 0.25", lin(dep["bump25"][:3], (l1, l2)) + c3(dep["bump25"][3]) + "\\," + bumps, "the nine bumps above; one is centred at the median household"),
        ("", "Additive plus bumps, 0.50", lin(dep["bump50"][:3], (l1, l2)) + c3(dep["bump50"][3]) + "\\," + bumps, "the same"),
        ("", "Additive plus $\\log x_1 \\log x_2$", lin(dep["inter35"], (l1, l2, l1 + l2)), none),
        ("", "Additive plus a kink", lin(dep["kink35"][:3], (l1, l2)) + c3(dep["kink35"][3]) + f"\\,\\max({l1} {c3(-mu)}, 0)", "the kink is " + at_med),
        ("", "Additive plus a logistic term", lin(dep["logis35"][:3], (l1, l2)) + c3(dep["logis35"][3]) + f"\\,\\bigl(1 + e^{{-3({l1} {c3(-mu)})}}\\bigr)^{{-1}}",
         "the steepest point of the step is " + at_med),
        ("", "Additive plus $\\log x_1 / x_2$", lin(dep["sizex35"][:3], (l1, l2)) + c3(dep["sizex35"][3]) + f"\\,{l1}/x_2", none),
    ]
    # the printed constants of the three formulas written by hand above are those of the records
    assert "0.659418" in sp["lib"]["expr"] and "0.335027" in sp["lib"]["expr"] and "0.436319" in sp["lib"]["expr"] and "0.101912" in sp["lib"]["expr"] and "0.109121" in sp["lib"]["expr"]
    assert "0.4551" in sp["sr"]["expr"] and "0.87528" in sp["sr"]["expr"] and "0.33748" in sp["sr"]["expr"]
    pt, cl = new["srx_public_transport"]["expr"], new["srx_clothing"]["expr"]
    assert "0.6965" in pt and "0.0831" in pt and "0.2786" in cl and "1.01568" in cl and "0.5189" in cl, (pt, cl)
    body = []
    for g, name, f, where in rows:
        if g and body:
            body.append("\\addlinespace")
        body.append(f"{g} & {name} & ${f}$ & {where} \\\\")
    cap = ("The fifteen truths of the benchmark study: budget share as a function of total expenditure $x_1$ (the median household has $x_1 = "
           f"{med[0]:.3f}$; quartiles {q0[0]:.3f} and {q0[2]:.3f}) and household size $x_2$ (median {med[1]:.0f}); $\\ell_j = \\log x_j$. Constants rounded to three "
           "decimals; the replication files hold them in full. Listed: the form is a template or a library form of the procedure. Earlier, on no "
           "list: three truths of the earlier study of Section~\\ref{sec:multi}. Further: the eight truths added for this study; the last six are the "
           "additive form refitted with one added term whose share of the variance is fixed in advance. Gaussian bumps: $u_j = (\\ell_j - m_j)/s_j$ "
           f"with $m = ({centre[0]:.3f}, {centre[1]:.3f})$, $s = ({scale[0]:.3f}, {scale[1]:.3f})$, and centres $c_k$ at the nine pairs of $x_1 \\in \\{{"
           + ", ".join(f"{v:.2f}" for v in kx) + "\\}$ and $x_2 \\in \\{" + ", ".join(f"{v:.0f}" for v in ks) + "\\}$. Last column: where a local feature of the "
           "truth lies relative to the median household, the point of the elasticity for which coverage is reported first. The distances of the "
           "truths to the additive form, to the cubic and to the lists are in Table~\\ref{tab:p44-truths} of the supplement.")
    text = (SRC + "calibration.json and the calibration of phase42\n\\begin{table}[tbp]\n\\centering\\scriptsize\n\\caption{" + cap + "}\n\\label{tab:p44-formulas}\n"
            "\\begin{tabular}{@{}llp{0.47\\textwidth}p{0.21\\textwidth}@{}}\n\\toprule\nGroup & Truth & Formula & Local feature \\\\\n\\midrule\n" + "\n".join(body) +
            "\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    share_low = float((c.X[:, 0] <= 0.0831).mean())
    facts = [f"- median household: x1 = {med[0]:.4f}, x2 = {med[1]:.0f}; quartiles of x1 {q0[0]:.4f}, {q0[2]:.4f}; median of log x1 = {mu:.4f} (the kink and the inflection of the logistic term are there).",
             f"- households of the survey with x1 <= 0.0831 (where the maximum of the public-transport formula binds): {100 * share_low:.2f}%.",
             f"- centres of the nine bumps: x1 in {[round(float(v), 3) for v in kx]}, x2 in {[round(float(v), 2) for v in ks]}; scales of the standardised logs {scale.round(3).tolist()}."]
    return text, facts


def is_translog(e: str) -> bool:
    return "log(x0)**2" in e and "log(x0)*log(x1)" in e and "log(x1)**2" in e


def is_additive(e: str) -> bool:
    return e.count("log(x0)") == 1 and e.count("log(x1)") == 1 and "**" not in e and "/" not in e and "exp" not in e and "log(x0)*log(x1)" not in e


def decomp() -> tuple[str, list[str]]:
    cells = (("addlog", 2000, "addlog", "PT_add", is_additive), ("translog", 2000, "translog", "PT_tl", is_translog), ("translog", 8000, "translog", "PT_tl", is_translog))
    body, facts = [], []
    for t, n, direct, pre, same in cells:
        rs = T.cell(t, n)
        for arm, label in (("ns", "procedure"), ("s", "with searches")):
            A = [T.arm_of(r, arm) for r in rs if T.D in T.arm_of(r, arm).get("est", {})]
            N = len(A)
            k0 = sum(a["est"][T.D]["k"] == 0 for a in A)
            inav = sum(any(same(f) for f in a["est"][T.D].get("forms", [])) for a in A)
            first = sum(0 in a["x"]["passed"] for a in A)
            own = sum(bool(T.arm_of(r, "ns")["x"]["pretest"][direct]) for r in rs)  # the pretest is of the arm without the searches
            m = lambda e, a_=arm: T.med(rs, a_ if e in ("G5_u2", "G10_u2", "G3_u2") else "ns", e)
            pc = lambda k: f"{100 * k / N:.1f}"
            body.append(" & ".join([T.TNAME[t] if arm == "ns" else "", T.nfmt(n) if arm == "ns" else "", label, pc(k0), pc(first), pc(inav), f"{100 * own / len(rs):.1f}" if arm == "ns" else "",
                                    T.f3(m("G5_u2")), T.f3(m("G3_u2")), T.f3(m("G10_u2")), *( [T.f3(m(direct)), T.f3(m(pre)), T.f3(m("pli_aic")), T.f3(m("pli_mma")), T.f3(m("cf"))] if arm == "ns" else [""] * 5)]) + " \\\\")
            facts.append(f"- {t}, n = {n}, {label} ({N} replications): spline reported {k0}; first-ranked form passes {first}; true form in the reported average {inav}; "
                         f"true form passes its own two tests {own} of {len(rs)}; median errors: procedure {m('G5_u2'):.4f}, three forms tested {m('G3_u2'):.4f}, ten {m('G10_u2'):.4f}, "
                         f"true form fitted directly {m(direct):.4f}, its pretest {m(pre):.4f}, AIC polynomial {m('pli_aic'):.4f}, Mallows average {m('pli_mma'):.4f}, first-step spline {m('cf'):.4f}, "
                         f"first-ranked no tests {T.med(rs, arm, 'F1'):.4f}, average no tests {T.med(rs, arm, 'A5'):.4f}, templates by BIC {m('T'):.4f}.")
        body.append("\\addlinespace")
    body.pop()
    cap = ("The benchmark study under the two truths that are themselves candidates of the procedure: what is reported. Percent of the replications in "
           "which the spline is reported (no form passes), in which the form ranked first by BIC passes the two tests, in which the true form is among "
           "the forms averaged, and in which the true form fitted by itself passes its own two tests; and median function errors of the procedure, of "
           "the variants that test the three and the ten first forms, of the true form fitted directly, of its pretest (the true form if it passes, the "
           "spline otherwise), of the polynomial by AIC, of the Mallows average and of the first-step spline. 200 replications at $n = 2{,}000$, 120 at "
           "$8{,}000$. The records hold the outcomes of the tests for the five (or ten) first forms and for the additive form and the translog fitted "
           "by themselves, and for no other form.")
    text = (SRC + "mc.jsonl\n\\begin{table}[tbp]\n\\centering\\footnotesize\n\\caption{" + cap + "}\n\\label{tab:p44-decomp}\n"
            "\\setlength{\\tabcolsep}{3pt}\\resizebox{\\textwidth}{!}{\\begin{tabular}{@{}lrlrrrrrrrrrrrr@{}}\n\\toprule\n"
            "& & & \\multicolumn{4}{c}{Percent of replications} & \\multicolumn{8}{c}{Median function error} \\\\\n\\cmidrule(lr){4-7}\\cmidrule(lr){8-15}\n"
            "Truth & $n$ & & \\shortstack{Spline\\\\reported} & \\shortstack{First-ranked\\\\passes} & \\shortstack{True form\\\\averaged} & \\shortstack{True form\\\\passes} & "
            "\\shortstack{Five\\\\tested} & \\shortstack{Three\\\\tested} & \\shortstack{Ten\\\\tested} & \\shortstack{True form,\\\\direct} & \\shortstack{Its\\\\pretest} & "
            "\\shortstack{Polyn.,\\\\AIC} & \\shortstack{Mallows\\\\average} & \\shortstack{Spline,\\\\first step} \\\\\n\\midrule\n" + "\n".join(body) +
            "\n\\bottomrule\n\\end{tabular}}\n\\end{table}\n")
    return text, facts


def more_facts() -> list[str]:
    new, out = P.new_truths(), []
    groups = (("listed truths", T.LISTED, 2000), ("earlier truths on no list", T.OFF, 2000), ("further truths", new, 2000), ("all truths", (*P.OLD, *new), 2000), ("the truths at 8,000", P.MC_CELLS[8000], 8000))
    out.append("## Share of the 99 resamples of the interval in which no form passes (the draw is the first-step spline): median over the replications, and mean")
    for label, ts, n in groups:
        rs = T.pool(ts, n)
        for arm in ("ns", "s"):
            v = np.array([T.arm_of(r, arm)["ci"][T.I]["fell"] for r in rs if T.I in T.arm_of(r, arm).get("ci", {})], float)
            rep = T.reported(rs, arm)
            out.append(f"- {label}, n = {n}, arm {arm}: median {np.median(v):.2f}, mean {v.mean():.2f} ({len(v)} replications); an average is reported in the sample in {100 * rep:.1f}%.")
    out += ["", "## The first-ranked form under the formula searched on public transport (n = 2,000, with the searches)"]
    rs = T.cell("srx_public_transport", 2000)
    ln, hit, fixed = [], [], []
    for r in rs:
        a = T.arm_of(r, "s")
        ci = a.get("ci", {}).get("F1")
        if ci and ci["lo"][J_EL] is not None:
            ln.append(ci["hi"][J_EL] - ci["lo"][J_EL])
            hit.append(ci["lo"][J_EL] <= r["truth_f"][J_EL] <= ci["hi"][J_EL])
            e = a["est"]["F_sel"]["expr"].replace(" ", "")
            fixed.append("exp(-x0+x0/x1)" in e or "exp(-x0)*exp(x0/x1)" in e or "exp(x0/x1-x0)" in e or "exp(x0/x1)*exp(-x0)" in e)
    ln, hit, fixed = np.array(ln), np.array(hit), np.array(fixed)
    z = ln < 1e-6
    out.append(f"- {len(ln)} replications; interval of length zero in {z.sum()} ({100 * z.mean():.1f}%), which cover in {100 * hit[z].mean():.1f}%; the other {(~z).sum()} cover in {100 * hit[~z].mean():.1f}%; all {100 * hit.mean():.1f}%; "
               f"median length {np.median(ln):.3f}. First-ranked form c*exp(x0/x1 - x0) (recognised by its text) in {fixed.sum()} replications, {(fixed & z).sum()} of them among the zero lengths. "
               f"Truth at the median household: elasticity {rs[0]['truth_f'][J_EL]:.4f} = 1 + x1 (1/x2 - 1).")
    for arm in ("ns", "s"):
        h, k, L = T.cov(rs, T.I, J_EL, arm)
        out.append(f"- the interval of the procedure there, arm {arm}: covers {h} of {k}, median length {L:.3f}.")
    out += ["", "## Median absolute error of the elasticity at the median household, n = 2,000 (the procedure over a rival; truths where the procedure's is smaller)"]
    for rival, name in (("pli_aic", "polynomial by AIC"), ("pli_mma", "Mallows average"), ("lasso", "post-lasso"), ("cf", "first-step spline")):
        rat = {}
        for t in (*P.OLD, *new):
            rs = T.cell(t, 2000)
            tf = np.array([r["truth_f"][J_EL] for r in rs], float)
            d = np.abs(np.array([T.arm_of(r, "ns")["est"][T.D]["f"][J_EL] for r in rs], float) - tf)
            q = np.abs(np.array([T.arm_of(r, "ns")["est"][rival]["f"][J_EL] for r in rs], float) - tf)
            rat[t] = float(np.nanmedian(d) / np.nanmedian(q))
        out.append(f"- over the {name}: smaller under {sum(v < 1 for v in rat.values())} of {len(rat)} truths; ratios " + ", ".join(f"{T.plain(t)} {v:.2f}" for t, v in rat.items()) + ".")
    out += ["", "## Simulated budget shares outside [0, 1] (20,000 draws a truth from the generator of the study, seed of this script)"]
    c = P42.cal(P.SHARE)
    for t in (*P.OLD, *new):
        f0, ref = P.truth(t)
        _, y, _, _ = P.draw(c, np.random.default_rng(P.seed("extra", "range", t)), 20000, f0, ref, "base")
        out.append(f"- {t}: below zero {100 * float((y < 0).mean()):.2f}%, above one {100 * float((y > 1).mean()):.2f}%.")
    y = c.y
    out.append(f"- the survey itself (food at home): share equal to zero {100 * float((y <= 0).mean()):.2f}%, above one {100 * float((y > 1).mean()):.2f}%; {len(y)} households.")
    return out


def main() -> None:
    T.load(P.OUT)
    f_text, f_facts = formulas()
    d_text, d_facts = decomp()
    (TAB / "p44_formulas.tex").write_text(f_text, encoding="utf-8", newline="\n")
    (TAB / "p44_decomp.tex").write_text(d_text, encoding="utf-8", newline="\n")
    facts = ["# Facts beside the tables of the benchmark study (written by experiments/phase44_extra.py)", "", "## The truths", *f_facts, "",
             "## Under the truths that are candidates", *d_facts, "", *more_facts()]
    (TAB / "p44_extra_facts.md").write_text("\n".join(facts) + "\n", encoding="utf-8", newline="\n")
    print("wrote", TAB / "p44_formulas.tex", TAB / "p44_decomp.tex", TAB / "p44_extra_facts.md")


if __name__ == "__main__":
    main()
