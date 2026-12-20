"""Phase 36 (pcf), EXPLORATORY: does the parametric control-function arm need the GMM-refitted constants as starting values?
Reads the recorded RSS of each start in phase36/pcf/pcf.jsonl; fits nothing. Prints, over the samples, how often the
selection by BIC changes when only the start at the proposed constants (the library's, the search's, the template's) is used.

    python experiments/phase36_pcf_starts.py
"""
import math
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase36_pcf as M  # noqa: E402


def main() -> None:
    recs = M.read_done(M.RECORDS)
    T = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    for u in M.light_units():
        r = recs.get(M.key(u))
        if r is None or "bic" not in r["sel"]:
            continue
        c, n = r["cands"], u["n"]
        full, alone = [], []
        for j, cand in enumerate(u["cands"]):
            s = c["rss_starts"][j]
            if not c["ok"][j] or not s:
                continue
            two = len(s) > 1
            p = cand["p"]
            full.append((n * math.log(c["rss"][j] / n) + p * math.log(n), p, cand["nodes"], j))
            v = s[1] if two else s[0]  # the last start is the proposed one; with one start it is the only one on record
            if v is not None and math.isfinite(v) and v > 0:
                alone.append((n * math.log(v / n) + p * math.log(n), p, cand["nodes"], j))
        a, b = min(full), min(alone)
        ea, eb = c["error"][a[3]], c["error"][b[3]]
        g = T[u["group"]]
        g[0] += 1
        g[1] += a[3] != b[3]
        g[2] += b[0] > a[0] + 0.01
        g[3] += b[0] > a[0] + 2
        g[4] += eb > ea + 0.01
        g[5] += eb < ea - 0.01
    print("group | samples | another candidate selected | BIC higher by > 0.01 | by > 2 | error higher by > 0.01 | lower by > 0.01 (the error is that of the two-start fit)")
    for k in sorted(T):
        print(k, *T[k], sep=" | ")


if __name__ == "__main__":
    main()
