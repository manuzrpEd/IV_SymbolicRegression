"""Phase 13: the three outcomes of the confirmatory evaluation kept apart.

Reads experiments/phase12/arms.jsonl (no new computation) and, for the method (candidate set c: squared-error
front plus templates) on the runs with one regressor, counts by group of runs:

  - runs in which a candidate has the true form, and runs in which that form is selected;
  - runs in which the selected function is within 0.2 standard deviations of the truth;
  - runs reported as concordant, and how many of those are within 0.2;
  - concordant runs with and without the true form among the candidates.

Writes experiments/phase13/decomp.md. The table of the paper that keeps the three outcomes apart is this file.

    python experiments/phase13_decomp.py
"""
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent
SRC = ROOT / "phase12" / "arms.jsonl"
OUT = ROOT / "phase13" / "decomp.md"
ARM = "c"
NEAR = 0.2
TEXTBOOK = {"log", "power", "kink", "saturation"}


def load():
    rows = [json.loads(line) for line in SRC.open(encoding="utf-8")]
    return [r for r in rows if r["d"] == 1]


def group(r):
    if r["law"] in TEXTBOOK:
        return "Textbook laws, weak instrument" if r["design"] == WEAK_DESIGN else "Textbook laws, strong instruments"
    return "Held-out laws" if r["grid"] == "held" else "Random laws"


def pct(a, b):
    return f"{a} ({100 * a / b:.0f}%)" if b else "--"


rows = load()
# The weak-instrument design is the one in which no run with a textbook law is reported as concordant and the
# median first-stage F is smallest; identify it from the data rather than by name.
by_design = {}
for r in rows:
    by_design.setdefault(r["design"], []).append(r["diagnostic"]["first_stage_F"][0])
WEAK_DESIGN = min(by_design, key=lambda d: sorted(by_design[d])[len(by_design[d]) // 2])
names = ["Textbook laws, strong instruments", "Textbook laws, weak instrument", "Held-out laws", "Random laws", "All"]
tab = {k: dict(n=0, cov=0, rec=0, near=0, conc=0, conc_near=0, conc_cov=0, conc_cov_far=0, conc_nocov=0,
               conc_nocov_far=0, nonconc=0, nonconc_near=0) for k in names}
for r in rows:
    a = r["arms"][ARM]
    assert r["diagnostic"]["arm"] == ARM
    conc = r["diagnostic"]["verdict"] == "identified"
    near = a["rel_error"] <= NEAR
    for k in (group(r), "All"):
        t = tab[k]
        t["n"] += 1
        t["cov"] += a["coverage"]
        t["rec"] += a["recovered"]
        t["near"] += near
        if conc:
            t["conc"] += 1
            t["conc_near"] += near
            if a["coverage"]:
                t["conc_cov"] += 1
                t["conc_cov_far"] += not near
            else:
                t["conc_nocov"] += 1
                t["conc_nocov_far"] += not near
        else:
            t["nonconc"] += 1
            t["nonconc_near"] += near

lines = ["# Phase 13: the three outcomes kept apart (method: squared-error front plus templates; one regressor)", "",
         f"Weak-instrument design: {WEAK_DESIGN}. Near means a relative error of the function of at most {NEAR}.", "",
         "| Runs | N | A candidate has the true form | and it is selected | Function within 0.2 sd | Reported concordant | of which within 0.2 sd |",
         "|---|---|---|---|---|---|---|"]
for k in names:
    t = tab[k]
    lines.append(f"| {k} | {t['n']} | {pct(t['cov'], t['n'])} | {pct(t['rec'], t['cov'])} | {pct(t['near'], t['n'])} | "
                 f"{t['conc']} | {pct(t['conc_near'], t['conc'])} |")
t = tab["All"]
lines += ["",
          f"Form recovered: {pct(t['rec'], t['n'])} of the runs.",
          f"Concordant runs with the true form among the candidates: {t['conc_cov']}, of which {t['conc_cov_far']} farther than 0.2.",
          f"Concordant runs without it: {t['conc_nocov']}, of which {t['conc_nocov_far']} farther than 0.2.",
          f"Runs not reported as concordant: {t['nonconc']}, of which {pct(t['nonconc_near'], t['nonconc'])} within 0.2.", ""]
# Other counts that the paper quotes from the same records.
import statistics  # noqa: E402

conc = [r for r in rows if r["diagnostic"]["verdict"] == "identified"]
strong = [r for r in rows if r["design"] != WEAK_DESIGN]
weak_rows = [r for r in rows if r["design"] == WEAK_DESIGN]
err = lambda r: r["arms"][ARM]["rel_error"]  # noqa: E731
far_joint = sum(1 for r in conc if r["arms"][ARM]["coverage"] and err(r) > NEAR)
alone = [r for r in conc if r["diagnostic"]["n_in_set"] == 0]
closer = sum(1 for r in rows if err(r) < r["sieve"]["rel_error"])
closer_weak = sum(1 for r in weak_rows if err(r) < r["sieve"]["rel_error"])
strong_other = [r for r in strong if r["diagnostic"]["verdict"] != "identified"]
lines += ["## Other counts", "",
          f"- Joint event of the guarantee (true form among the candidates, concordant, farther than 0.2): {far_joint} of {len(rows)} runs.",
          f"- Concordant runs in which no other candidate is in the confidence set: {len(alone)}, of which {sum(err(r) <= NEAR for r in alone)} within 0.2 "
          f"and {sum(r['arms'][ARM]['recovered'] for r in alone)} with the form recovered.",
          f"- Concordant runs within 0.1: {pct(sum(err(r) <= 0.1 for r in conc), len(conc))}.",
          f"- Selected formula closer to the law than the sieve curve: {pct(closer, len(rows))}; under the weak instrument {pct(closer_weak, len(weak_rows))}, "
          f"median errors {statistics.median(map(err, weak_rows)):.2f} (formula) and {statistics.median(r['sieve']['rel_error'] for r in weak_rows):.2f} (sieve).",
          f"- Strong-instrument runs within 0.2: {pct(sum(err(r) <= NEAR for r in strong), len(strong))}; of those not concordant, "
          f"{pct(sum(err(r) <= NEAR for r in strong_other), len(strong_other))}.",
          f"- Strong-instrument runs by verdict: discordant {sum(r['diagnostic']['verdict'] == 'weakly identified' for r in strong)}, "
          f"rejected {sum(r['diagnostic']['verdict'] == 'rejected' for r in strong)}.", ""]
OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
