"""Phase 18, by seed: the three primary outcomes computed for each of the four seeds separately.

    python experiments/phase18_byseed.py        # reads phase18/analysis.jsonl -> phase18/byseed.md

NOT PRE-SPECIFIED. `symiv.dgp.simulate` seeds its generator with the seed alone, so for a seed the draws of the
instrument, of the first-stage shock and of the structural shock are the same for every law and for every cell of
the same sample size and distribution (see `phase18/expectations.md`, "The samples share their draws"). The counts
over the 512 runs therefore rest on four seeds per cell. This script repeats P1, P2 and P3 on the runs of one seed
at a time, with the definitions of `phase18_expectations.py` (error in the sample; "closer" by more than 1e-9;
within 0.2 is error <= 0.2; the amended verdict is positive when the report is concordant and the deviation of the
reduced-form check is at most 0.10; h_pen is the formula of p3 where the amended verdict is positive and the
penalized sieve elsewhere). It also counts, from the records of each evaluation, how many distinct draws of the
underlying shocks its samples contain. It runs no search and draws no sample.
"""
from __future__ import annotations

import json
import statistics
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "phase18"
T, TOL = 0.10, 1e-9


def read(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def positive(r: dict) -> bool:
    st = r["sets"]["p3"]
    return bool(st["verdict"] == "identified" and st["dev"] <= T)


def err(r: dict, name: str) -> float:
    if name == "h_pen":
        name = "p3" if positive(r) else "pen"
    return r["est"][name]["error"]


def med(xs) -> float:
    return statistics.median(list(xs))


def pc(k: int, n: int) -> str:
    return f"{k}/{n} ({100 * k / n:.1f}%)" if n else "0/0"


def primary(rows: list[dict]) -> dict:
    o = [r for r in rows if r["grid"] == "out"]
    bylaw = defaultdict(list)
    for r in o:
        bylaw[r["law"]].append(r)
    wording = majority = 0
    for rs in bylaw.values():
        a = sum(err(r, "p3") < err(r, "b") - TOL for r in rs)
        b = sum(err(r, "b") < err(r, "p3") - TOL for r in rs)
        wording += a > b
        majority += 2 * a > len(rs)
    pos = [r for r in o if positive(r)]
    shares = []
    for rs in bylaw.values():
        p = [r for r in rs if positive(r)]
        if p:
            shares.append(sum(err(r, "p3") <= 0.2 for r in p) / len(p))
    return dict(
        runs=len(o), laws=len(bylaw), p1_wording=wording, p1_majority=majority,
        p1_closer=sum(err(r, "p3") < err(r, "b") - TOL for r in o), p1_farther=sum(err(r, "b") < err(r, "p3") - TOL for r in o),
        med_p3=med(err(r, "p3") for r in o), med_b=med(err(r, "b") for r in o),
        pos=len(pos), pos_within=sum(err(r, "p3") <= 0.2 for r in pos), pos_laws=len(shares),
        pos_mean=(100 * sum(shares) / len(shares)) if shares else None,
        med_h=med(err(r, "h_pen") for r in o), med_pen=med(err(r, "pen") for r in o),
        w_h=sum(err(r, "h_pen") <= 0.2 for r in o), w_p3=sum(err(r, "p3") <= 0.2 for r in o), w_pen=sum(err(r, "pen") <= 0.2 for r in o),
        in_pos=sum(positive(r) for r in rows if r["grid"] == "in"),
        in_pos_within=sum(positive(r) and err(r, "p3") <= 0.2 for r in rows if r["grid"] == "in"),
        in_runs=sum(r["grid"] == "in" for r in rows),
    )


def draw_key(r: dict) -> tuple:
    """The draws of (Z, v, eps) of `simulate` depend on the seed, on n and on the distributions only: D7 has its
    own, D3, D4 and D6 theirs, and every other design draws three standard normal arrays in the same order."""
    d = r["design"]
    return (d if d in ("D3", "D4", "D6", "D7") else "normal", r["n"], r["seed"])


def xz_key(r: dict) -> tuple:
    """(x, z) is the same array where the draws are the same and the first stage is the same function of them:
    D1 (with or without het, which changes the error only) and D9 share it; other designs or other values of the
    first-stage parameters do not."""
    d = "D1" if r["design"] in ("D1", "D9") else r["design"]
    fs = tuple(sorted((k, v) for k, v in (r.get("params") or {}).items() if k not in ("het", "rho", "sigma")))
    return (d, fs, r["n"], r["seed"])


def main() -> None:
    rows = read(OUT / "analysis.jsonl")
    seeds = sorted({r["seed"] for r in rows})
    L = ["# Phase 18: the three primary outcomes by seed", "",
         "Written by `experiments/phase18_byseed.py` from `experiments/phase18/analysis.jsonl`. NOT PRE-SPECIFIED. "
         "Definitions as in `phase18_expectations.py`. Each seed has 128 runs: 80 on the 20 laws outside the class "
         "(one run per law and cell) and 48 on the 12 laws inside it. Within a seed the samples of a cell share "
         "their draws of the instrument and of the shocks, so the four columns are the four independent replications "
         "of the design that the evaluation contains.", "",
         "| | " + " | ".join(f"Seed {s}" for s in seeds) + " | All |", "|---|" + "---|" * (len(seeds) + 1)]
    res = [primary([r for r in rows if r["seed"] == s]) for s in seeds] + [primary(rows)]

    def line(label, f):
        L.append(f"| {label} | " + " | ".join(f(x) for x in res) + " |")

    line("Runs outside the class", lambda x: str(x["runs"]))
    line("P1: laws (of 20) with p3 closer than b in more runs than farther (the wording)", lambda x: str(x["p1_wording"]))
    line("P1: laws (of 20) with p3 closer in more than half of the runs", lambda x: str(x["p1_majority"]))
    line("P1: runs with p3 closer", lambda x: pc(x["p1_closer"], x["runs"]))
    line("P1: runs with b closer", lambda x: pc(x["p1_farther"], x["runs"]))
    line("P1: median error of p3", lambda x: f"{x['med_p3']:.3f}")
    line("P1: median error of b", lambda x: f"{x['med_b']:.3f}")
    line("P2: amended verdict of p3 positive", lambda x: pc(x["pos"], x["runs"]))
    line("P2: of which within 0.2", lambda x: pc(x["pos_within"], x["pos"]))
    line("P2: laws with a positive verdict", lambda x: str(x["pos_laws"]))
    line("P2: mean over those laws of the share within 0.2", lambda x: "–" if x["pos_mean"] is None else f"{x['pos_mean']:.1f}%")
    line("P3: median error of h_pen", lambda x: f"{x['med_h']:.3f}")
    line("P3: median error of p3", lambda x: f"{x['med_p3']:.3f}")
    line("P3: median error of the penalized sieve", lambda x: f"{x['med_pen']:.3f}")
    line("P3: within 0.2, h_pen", lambda x: pc(x["w_h"], x["runs"]))
    line("P3: within 0.2, p3", lambda x: pc(x["w_p3"], x["runs"]))
    line("P3: within 0.2, penalized sieve", lambda x: pc(x["w_pen"], x["runs"]))
    line("Inside the class: amended verdict of p3 positive", lambda x: pc(x["in_pos"], x["in_runs"]))
    line("Inside the class: of which within 0.2", lambda x: pc(x["in_pos_within"], x["in_pos"]))
    L += ["", "With one seed a law has four runs (one per cell), so the count of laws of P1 is over four runs per law "
          "and a tie of two against two counts against p3 in both readings.", "",
          "The thresholds of the specification, applied to one seed at a time (they were written for the four seeds together):", "",
          "| | " + " | ".join(f"Seed {s}" for s in seeds) + " | All |", "|---|" + "---|" * (len(seeds) + 1)]
    line("P1 (at least 12 laws by the wording, and median of p3 below that of b)", lambda x: "holds" if x["p1_wording"] >= 12 and x["med_p3"] < x["med_b"] else "fails")
    line("P2, first part (at least 80% of the positive verdicts within 0.2)", lambda x: "holds" if 5 * x["pos_within"] >= 4 * x["pos"] and x["pos"] else "fails")
    line("P2, second part (mean over laws at least 65%)", lambda x: "holds" if x["pos_mean"] is not None and x["pos_mean"] >= 65 else "fails")
    line("P3, median of h_pen below that of p3", lambda x: "holds" if x["med_h"] < x["med_p3"] else "fails")
    line("P3, median of h_pen below that of the penalized sieve", lambda x: "holds" if x["med_h"] < x["med_pen"] else "fails")
    line("P3, more runs within 0.2 than the penalized sieve", lambda x: "holds" if x["w_h"] > x["w_pen"] else "fails")

    L += ["", "## Distinct draws in the records of each evaluation", "",
          "`simulate` (src/symiv/dgp/designs.py) calls `np.random.default_rng(seed)` and then draws the instrument, the "
          "first-stage shock and the structural shock in that order, whatever the law. The count below is made from "
          "the keys of the records (design, parameters, n, seed), not by drawing the samples again: 'draws' counts the "
          "distinct triples of shocks, '(x, z)' the distinct arrays of regressor and instrument.", "",
          "| Records | Samples | Laws | Seeds | Distinct draws of the shocks | Distinct (x, z) |", "|---|---|---|---|---|---|"]
    for name in ("phase12", "phase14", "phase15", "phase16", "phase17", "phase18"):
        p = HERE / name / "arms.jsonl"
        if not p.exists():
            continue
        seen, rs = set(), []
        for r in read(p):
            k = (r.get("grid"), r["design"], r["law"], r["n"], r["seed"], r.get("setting"))
            if k not in seen:
                seen.add(k)
                rs.append(r)
        L.append(f"| {name}/arms.jsonl | {len(rs)} | {len({r['law'] for r in rs})} | {len({r['seed'] for r in rs})} | "
                 f"{len({draw_key(r) for r in rs})} | {len({xz_key(r) for r in rs})} |")
    (OUT / "byseed.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
