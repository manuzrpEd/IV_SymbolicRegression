import json, statistics as st, sys, os, collections
from scipy.stats import chi2
base = sys.argv[1]
def load(f):
    return [json.loads(l) for l in open(os.path.join(base, f), encoding="utf-8") if l.strip()]

print("=== check.jsonl")
ck = load("check.jsonl")
print("records", len(ck))
print("frozen first_step_reproduced True:", sum(r["frozen"]["first_step_reproduced"] for r in ck))
print("frozen df:", collections.Counter(r["frozen"]["df"] for r in ck))
print("noise cols:", collections.Counter(r["frozen"]["product_columns_on_rounding_noise"] for r in ck))
print("adapted reproduced:", sum(r["adapted"]["first_step_reproduced"] for r in ck), "df", collections.Counter(r["adapted"]["df"] for r in ck))
print("residual sd x1 range:", min(r["residual_sd"][1] for r in ck), max(r["residual_sd"][1] for r in ck))
print("residual sd x0 range:", min(r["residual_sd"][0] for r in ck), max(r["residual_sd"][0] for r in ck))
print("keys:", set().union(*[set(r.keys()) for r in ck]))
print("samples:", collections.Counter(r["sample"] for r in ck))

print("=== null.jsonl")
nl = load("null.jsonl")
print("records", len(nl), "errors", sum(1 for r in nl if r.get("error")))
print("secs sum", sum(r["secs"] for r in nl), "-> min with 2 workers", sum(r["secs"] for r in nl) / 2 / 60)
print("draw counts:", collections.Counter((r["scheme"], r["sample"]) for r in nl))
print("shares:", len(set(r["share"] for r in nl)))
print("n, clusters:", set((r["sample"], r["n"], r["clusters"]) for r in nl))
for var in ["main", "fixed"]:
    for smp in ["full", "half1"]:
        for sch in "ABC":
            rs = [r for r in nl if r["scheme"] == sch and r["sample"] == smp]
            m = [r[var] for r in rs]
            n = len(m)
            rej = sum(x["rejects"] for x in m)
            r5 = sum(x["pvalue"] < 0.05 for x in m)
            r1 = sum(x["pvalue"] < 0.01 for x in m)
            wc5 = sum(x["wald_cluster_p"] < 0.05 for x in m)
            hc5 = sum(x["wald_hc0_p"] < 0.05 for x in m)
            far = sum(x["d_x2_truth"] > x["d_cf_truth"] for x in m)
            far5 = sum(x["d_x2_truth"] > x["d_cf_truth"] for x in m if x["pvalue"] < 0.05)
            diffJq = sum((x["J"], x["q"]) != (r["J_run"], r["q_run"]) for x, r in zip(m, rs))
            print(var, smp, sch, "n", n, "rej1e-4", rej, "at1%", r1, "at5%", r5, f"({100*r5/n:.1f}% se {100*(r5/n*(1-r5/n)/n)**.5:.1f})",
                  "waldcl<5%", wc5, f"({100*wc5/n:.1f}%)", "hc<5%", hc5, "x2 farther", far, "of", n, "| among 5% rej", far5, "of", r5,
                  "med cf-truth %.4f med x2-truth %.4f med x2-cf %.4f max %.4f" % (st.median(x["d_cf_truth"] for x in m), st.median(x["d_x2_truth"] for x in m), st.median(x["d_x2_cf"] for x in m), max(x["d_x2_cf"] for x in m)),
                  "med lm2 %.2f" % st.median(x["lm2"] for x in m), "other Jq", diffJq, "reproduced", sum(x["first_step_reproduced"] for x in m))
thr = chi2.isf(1e-4, 4)
print("threshold", thr)
for smp in ["full", "half1"]:
    rs = [r for r in nl if r["scheme"] == "C" and r["sample"] == smp]
    o = [r["oracle_lm2"] for r in rs]
    print("C", smp, "oracle type", type(o[0]), str(o[0])[:200])

print("=== toy.jsonl")
ty = load("toy.jsonl")
print("records", len(ty), "seeds", sorted(set(r["seed"] for r in ty))[:3], "...", max(r["seed"] for r in ty))
for n in [1000, 3000]:
    for noise in sorted(set(r["noise"] for r in ty)):
        rs = [r for r in ty if r["n"] == n and r["noise"] == noise]
        print(n, noise, "N", len(rs), "adapted rej", sum(r["rejects"] for r in rs), "frozen rej", sum(r["frozen"]["rejects"] for r in rs),
              "med lm2 %.1f" % st.median(r["lm2"] for r in rs),
              "true_v rej", sum(r["diag"]["true_v"] > thr for r in rs), "ols rej", sum(r["diag"]["ols_first_stage"] > thr for r in rs),
              "J+4", sum(r["diag"]["J_plus_4"] > thr for r in rs), "q2", sum(r["diag"]["q_2"] > thr for r in rs), "Jv10", sum(r["diag"]["Jv_10"] > thr for r in rs),
              "sd resid %.4f sd absorbed %.4f" % (st.mean(r["sd_residual"] for r in rs), st.mean(r["sd_shock_absorbed"] for r in rs)),
              "med absorbed %.4f" % st.median(r["sd_shock_absorbed"] for r in rs), "K", set(r["K"] for r in rs))

print("=== records.jsonl")
rc = load("records.jsonl")
print("records", len(rc), "errors", sum(1 for r in rc if r.get("error")), "secs sum %.1f" % sum(r["secs"] for r in rc),
      "post_hoc", sum(r["post_hoc"] for r in rc), "adapted", sum(r["adapted"] for r in rc), "reproduced", sum(r["reproduced"] for r in rc))
chk = collections.Counter()
for r in rc:
    for k, v in r["checks"].items():
        chk[k, bool(v)] += 1
print("checks", dict(chk))
print("n by sample", set((r["sample"], r["n"], r["psus"], r["K"]) for r in rc))
full = [r for r in rc if r["sample"] == "full"]
half = [r for r in rc if r["sample"] != "full"]
print("full rejects:", [(r["share"], round(r["lm2"], 1), "%.2g" % r["pvalue"]) for r in full if r["rejects"]])
print("full all:", [(r["share"], round(r["lm2"], 1), "%.2g" % r["pvalue"], r["rejects"], r["V2"], r["R3"]) for r in full])
print("half rejects:", [(r["share"], r["sample"], round(r["lm2"], 1), "%.2g" % r["pvalue"]) for r in half if r["rejects"]])
print("R3 full", collections.Counter(r["R3"] for r in full), "R3 half", collections.Counter(r["R3"] for r in half))
print("V2 full", sum(r["V2"] for r in full), "V2 half", sum(r["V2"] for r in half))
by = collections.defaultdict(dict)
for r in rc:
    by[r["share"]][r["sample"]] = r
print("same answer on three samples:", {s: [by[s][k]["rejects"] for k in ("full", "half1", "half2")] for s in by})
print("x2_cf where R3 == x2:", [(r["share"], r["sample"], round(r["dist"]["x2_cf"], 3)) for r in rc if r["R3"] == "xcf"])
print("max r2 rise all: %.5f" % max(r["r2_x2"] - r["r2_cf"] for r in rc), "max where x2 reported: %.5f" % max(r["r2_x2"] - r["r2_cf"] for r in rc if r["R3"] == "xcf"),
      "max among full where reported: %.5f" % max(r["r2_x2"] - r["r2_cf"] for r in full if r["R3"] == "xcf"))
print("max lm2/n %.5f" % max(r["lm2_over_n"] for r in rc))
print("x2_cf range all runs: %.3f to %.3f" % (min(r["dist"]["x2_cf"] for r in rc), max(r["dist"]["x2_cf"] for r in rc)))
print("elasticity full: ", [(r["share"], "cf %.3f x2 %.3f" % (r["functionals"]["cf"]["median"]["elasticity"], r["functionals"]["x2"]["median"]["elasticity"])) for r in full if r["R3"] == "xcf"])
fh = by["food_home"]["full"]
print("food_home full dlogsize: P %.4f cf %.4f x2 %.4f" % tuple(fh["functionals"][k]["median"]["d_logsize"] for k in ("P", "cf", "x2")))
print("food_home full interior dlogsize: P %.4f cf %.4f x2 %.4f" % tuple(fh["functionals"][k]["interior"]["d_logsize"] for k in ("P", "cf", "x2")))
for q in ["elasticity", "d_logsize"]:
    gaps = {k: [] for k in ("P", "S2", "cf", "x2")}
    for s in by:
        for k in gaps:
            gaps[k].append(abs(by[s]["half1"]["functionals"][k]["median"][q] - by[s]["half2"]["functionals"][k]["median"][q]))
    smaller = sum(a < b for a, b in zip(gaps["x2"], gaps["cf"]))
    print(q, "x2 gap smaller than cf in", smaller, "of 8; median gap x2 %.4f cf %.4f P %.4f" % (st.median(gaps["x2"]), st.median(gaps["cf"]), st.median(gaps["P"])))
    sign = {k: sum(by[s]["half1"]["functionals"][k]["median"][q] * by[s]["half2"]["functionals"][k]["median"][q] < 0 for s in by) for k in gaps}
    print(q, "sign changes between halves:", sign)
print("holdout keys:", half[0]["holdout"] if half else None)
print(json.dumps(half[0]["holdout"], indent=1)[:1500])
