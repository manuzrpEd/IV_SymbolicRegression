"""Phase 36, EXPLORATORY: list-first selection. Do the searches of P have to be pooled with the listed forms?

Everything here is computed on USED samples: the candidate records of Phases 26 and 27 (phase29/candidates.jsonl),
of Phase 30, of Phase 31 and of Phase 34 (Part F), 4,032 samples, every one of which has been read. Nothing it finds
is evidence; a rule found here needs a new pre-registered test on new samples. No search is run, no candidate is
refitted, no existing file is edited and no record of an earlier phase is changed.

    python experiments/phase36_listfirst.py --part load     # reads the candidate records once -> phase36/listfirst/cache.pkl
                                                            # (a derived cache; delete it to rebuild)
    python experiments/phase36_listfirst.py --part pairs    # regenerates each in-class sample from its seed and evaluates
                                                            # three of its formulas -> phase36/listfirst/pairs.jsonl (resumable)
    python experiments/phase36_listfirst.py --part onereg   # the distance rule on the saved one-regressor evaluations of Phases
                                                            # 17, 18 and 24 -> phase36/listfirst/onereg.jsonl (resumable)
    python experiments/phase36_listfirst.py --part tables   # every table -> phase36/listfirst/exploratory.md, rules.jsonl

Sources of a candidate (`src` of the records): `lib` (the compositional library), `T` (the templates), `c1`, `c2`, `c3`
(the three searches on the first-step fit). The arms of Phase 26 were not run separately: `phase26.run_task` refits
every candidate once and each arm selects among the candidates of its sources by the criterion of P
(score = J + p ln n + 0.5 nodes ln(9 + d); ties: fewer constants, fewer nodes, order). They are reproduced here in
the same way: P all sources, LT {lib, T}, T {T}, ST {c1, c2, c3, T}.

Rules. A rule is a list of stages and a fallback. A stage is (pool, criterion, alpha, tau, mode):
    pool       L = lib or T; T; Lib = lib; S = a search; all
    criterion  P: the score; S2: the score + 50 ln(n) dist_cf^2 (`symiv.selection2`)
    gate       alpha: the J test of the formula does not reject at level alpha (p-value of J against chi2(K - p) at
               least alpha; passed when K - p <= 0); tau: dist_cf <= tau; None: that part of the gate is absent
    mode       sel: the stage selects by its criterion in its pool and the selection is accepted if it passes the gate;
               any: the stage selects by its criterion among the candidates of its pool that pass the gate
The first stage that accepts gives the reported formula; if none accepts, the fallback is reported: `cf` the
control-function spline, or `r3` the extended first step x2 where LM2 rejects at 1e-4 and the spline elsewhere
(`symiv.extcf`). In this notation P = [(all, P, -, -)], LT = [(L, P, -, -)], R2 = [(all, S2, 0.05, 0.1)] -> cf and
R3 = the same -> r3. A gate with reference `x` measures the distance from x2 where LM2 rejects (as Q4 of Phase 34).

Split: by the parity of the seed index. The constants of every family of rules are chosen on the even half and the
tables of the rules are on the odd half. The objective was written before any table of a rule was seen:
    regimes of the objective (those of Phase 33): hom (homoskedastic, n = 500, 1,000, 2,000), weak (pi = 0.4, 0.6),
    het (heteroskedastic, het = 0.5)
    objective    the mean over the 9 cells regime x group of median(error of the report) / median(error of the spline)
    constraints  (far) in group C, in each of the three regimes, a formula farther than 0.2 from the law is reported in
                 at most 5% of the samples; (prec) of the formulas reported in the three regimes, all groups, at least
                 90% are within 0.2
    choice       the setting with the smallest violation max(0, far - 0.05) + max(0, 0.90 - prec), then the smallest
                 objective, then the order of the grid
The split guards the constants of a rule, not the choice of which families to try; every family tried is in the output.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import pickle  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.stats import chi2  # noqa: E402

HERE = Path(__file__).parent
OUT = HERE / "phase36" / "listfirst"
CACHE = OUT / "cache.pkl"
PAIRS = OUT / "pairs.jsonl"
SOURCES = {29: HERE / "phase29" / "candidates.jsonl", 30: HERE / "phase30" / "candidates.jsonl", 31: HERE / "phase31" / "candidates.jsonl",
           34: HERE / "phase34" / "candidates.jsonl"}
ANALYSIS = {26: HERE / "phase26" / "analysis.jsonl", 27: HERE / "phase27" / "analysis.jsonl", 30: HERE / "phase30" / "analysis.jsonl",
            31: HERE / "phase31" / "analysis.jsonl", 34: HERE / "phase34" / "analysis.jsonl"}
LAMBDA, TAU, LEVEL, LEVEL_LM = 50.0, 0.1, 0.05, 1e-4  # the constants of symiv.selection2 and symiv.extcf
TIE = 1e-6
WITHIN = 0.2
ARMS = {"P": {"lib", "T", "c1", "c2", "c3"}, "LT": {"lib", "T"}, "T": {"T"}, "ST": {"T", "c1", "c2", "c3"}}
SEARCH = {"c1", "c2", "c3"}


def key(r: dict) -> tuple:
    return (r["phase"], r["d"], r["law"], r["n"], r["cell"], r["index"], r.get("pi"))


def open_records(path: Path):
    return open(path, encoding="utf-8") if path.exists() else gzip.open(str(path) + ".gz", "rt", encoding="utf-8")


def _f(x) -> float:
    try:
        return float(x) if x is not None and math.isfinite(float(x)) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def regime_of(r: dict) -> tuple[str, str]:
    """(coarse regime as in Phase 33, fine level)."""
    if r["cell"] in ("het", "het50"):
        return "het", "het50"
    if r["cell"] == "het25":
        return "het25", "het25"
    if r.get("pi") is not None:
        return ("weak" if r["pi"] >= 0.4 else "vweak"), f"pi={r['pi']:g}"
    return ("hom" if r["n"] in (500, 1000, 2000) else "homx"), f"n={r['n']}"


# ------------------------------------------------------------------ part load


def read_jsonl(path: Path) -> list[dict]:
    out = []
    if path.exists():
        for line in open(path, encoding="utf-8"):
            line = line.strip()
            if line:
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    continue
    return out


def build_cache() -> list[dict]:
    t0 = time.time()
    diag = {key(r): r for r in read_jsonl(HERE / "phase33" / "diag.jsonl") if "error" not in r}
    lm2 = {key(r): r for r in read_jsonl(HERE / "phase33" / "lm2.jsonl") if "error" not in r}
    ana = {}
    for ph, path in ANALYSIS.items():
        for r in read_jsonl(path):
            if "exception" in r:
                continue
            ana[(ph, r["d"], r["law"], r["n"], r["cell"], r["index"], r.get("pi"))] = dict(
                est={a: {m: _f((r["est"].get(a) or {}).get(m)) for m in ("error", "deriv", "elast_rms")} for a in ("P", "T", "LT", "ST")},
                exact={a: (r["sets"].get(a) or {}).get("exact") for a in ("P", "T", "LT", "ST")},
                found={a: (r["sets"].get(a) or {}).get("found") for a in ("P", "T", "LT", "ST")})
    out = {}
    skipped = 0
    for ph, path in SOURCES.items():
        with open_records(path) as f:
            for line in f:
                r = json.loads(line)
                if "error" in r or "cands" not in r:
                    skipped += 1
                    continue
                k = key(r)
                cs = r["cands"]
                ok = [j for j, c in enumerate(cs) if c.get("score") is not None and math.isfinite(c["score"]) and c.get("fitted") is not None]
                n, K, d = r["n"], r["K"], r["d"]
                J = np.array([cs[j]["J"] for j in ok], float)
                p = np.array([cs[j]["p"] for j in ok], int)
                df = K - p
                pv = np.where(df > 0, chi2.sf(J, np.maximum(df, 1)), 1.0)
                src = [set(cs[j]["src"]) for j in ok]
                reg, lev = regime_of(r)
                g = diag.get(k)
                if ph == 34:
                    ext = r["ext"]
                    x2 = {m: _f(ext["x2"].get(m)) for m in ("error", "deriv", "elast_rms")}
                    rej = bool(ext["rejects"])
                    dx2 = np.array([_f(cs[j].get("dist_x2")) for j in ok], float)
                elif g is not None and k in lm2:
                    x2 = {"error": _f(g["err_x2"]), "deriv": float("nan"), "elast_rms": float("nan")}
                    rej = bool(chi2.sf(lm2[k]["LM2"], lm2[k]["df2"]) < LEVEL_LM)
                    dx2 = np.array([_f(g["dist"]["x2"][j]) for j in ok], float)
                else:
                    x2, rej, dx2 = None, None, None
                orc = r.get("oracle") or {}
                oe = orc.get("errors") or {}
                S = dict(phase=r["phase"], d=d, law=r["law"], group=r["group"], n=n, cell=r["cell"], index=r["index"], pi=r.get("pi"), K=K,
                         regime=reg, level=lev, half=r["index"] % 2, work_seed=r.get("work_seed"), sd_f0=r.get("sd_f0"), sd_y=r.get("sd_y"), sd_cf=r.get("sd_cf"),
                         J=J, p=p, nodes=np.array([cs[j]["nodes"] for j in ok], int), score=np.array([cs[j]["score"] for j in ok], float), pv=pv,
                         dcf=np.array([_f(cs[j].get("dist_cf")) for j in ok], float), dsv=np.array([_f(cs[j].get("dist_sieve")) for j in ok], float), dx2=dx2,
                         err=np.array([_f(cs[j].get("error")) for j in ok], float), deriv=np.array([_f(cs[j].get("deriv")) for j in ok], float),
                         elast=np.array([_f(cs[j].get("elast_rms")) for j in ok], float),
                         exact=np.array([bool(cs[j].get("exact")) for j in ok], bool),
                         isL=np.array([bool(s & {"lib", "T"}) for s in src], bool), isT=np.array(["T" in s for s in src], bool),
                         isLib=np.array(["lib" in s for s in src], bool), isS=np.array([bool(s & SEARCH) for s in src], bool),
                         fitted=[cs[j]["fitted"] for j in ok], expr=[cs[j]["expr"] for j in ok],
                         cf={m: _f(r["cf"].get(m)) for m in ("error", "deriv", "elast_rms")},
                         sieve={m: _f(r["sieve"].get(m)) for m in ("error", "deriv", "elast_rms")},
                         oracle={m: _f(oe.get(m)) for m in ("error", "deriv", "elast_rms")}, oracle_J=_f(orc.get("J")), oracle_p=orc.get("p"),
                         x2=x2, lm2_rej=rej, Ppos=bool((r.get("verdict") or {}).get("positive")),
                         ana=ana.get((r["phase"],) + k[1:]), checks=bool(all((r.get("checks") or {}).values())))
                out[k] = S
    S = list(out.values())
    OUT.mkdir(parents=True, exist_ok=True)
    with open(CACHE, "wb") as f:
        pickle.dump(S, f, protocol=4)
    print(f"load: {len(S)} samples ({skipped} lines skipped), {time.time() - t0:.0f} s -> {CACHE}", flush=True)
    return S


def load() -> list[dict]:
    if CACHE.exists():
        with open(CACHE, "rb") as f:
            return pickle.load(f)
    return build_cache()


# ------------------------------------------------------------------ selections and rules


def pick(v: np.ndarray, s: dict, mask: np.ndarray):
    """The index of the smallest v over `mask` (ties: fewer constants, fewer nodes, order); None if there is none."""
    idx = np.flatnonzero(mask & np.isfinite(v))
    if not len(idx):
        return None
    return int(idx[np.lexsort((idx, s["nodes"][idx], s["p"][idx], v[idx]))[0]])


def prepare(s: dict) -> None:
    ln = math.log(s["n"])
    s["v"] = {"P": s["score"], "S2": np.where(np.isfinite(s["dcf"]), s["score"] + LAMBDA * ln * s["dcf"] ** 2, np.inf)}
    s["pool"] = {"all": np.ones(len(s["score"]), bool), "L": s["isL"], "T": s["isT"], "Lib": s["isLib"], "S": s["isS"], "ST": s["isS"] | s["isT"]}
    if s["dx2"] is not None and s["lm2_rej"]:
        s["dref"] = s["dx2"]
        s["v"]["S2x"] = np.where(np.isfinite(s["dx2"]), s["score"] + LAMBDA * ln * s["dx2"] ** 2, np.inf)
    else:
        s["dref"] = s["dcf"]
        s["v"]["S2x"] = s["v"]["S2"]
    s["dist"] = {"cf": np.where(np.isfinite(s["dcf"]), s["dcf"], np.inf), "x": np.where(np.isfinite(s["dref"]), s["dref"], np.inf)}
    s["selc"] = {}


def sel(s: dict, pool: str, crit: str):
    k = (pool, crit)
    if k not in s["selc"]:
        s["selc"][k] = pick(s["v"][crit], s, s["pool"][pool])
    return s["selc"][k]


def run_rule(s: dict, stages, fallback: str):
    """A candidate index (the formula is reported) or the name of the nonparametric estimate reported."""
    for st in stages:
        pool, crit, alpha, tau, mode = st[:5]
        ref = st[5] if len(st) > 5 else "cf"
        if mode == "sel":
            i = sel(s, pool, crit)
            if i is not None and (alpha is None or s["pv"][i] >= alpha) and (tau is None or s["dist"][ref][i] <= tau):
                return i
        else:
            m = s["pool"][pool]
            if alpha is not None:
                m = m & (s["pv"] >= alpha)
            if tau is not None:
                m = m & (s["dist"][ref] <= tau)
            i = pick(s["v"][crit], s, m)
            if i is not None:
                return i
    if fallback == "r3" and s["lm2_rej"]:
        return "x2"
    return "cf"


class Data:
    """The samples as arrays, and the result of a rule as arrays over the samples."""

    def __init__(self, S: list[dict]):
        self.S = S
        for s in S:
            prepare(s)
        a = lambda k: np.array([s[k] for s in S])  # noqa: E731
        self.group, self.d, self.n, self.regime, self.level, self.half, self.law, self.phase = (a(k) for k in ("group", "d", "n", "regime", "level", "half", "law", "phase"))
        self.e_cf = np.array([s["cf"]["error"] for s in S])
        self.e_x2 = np.array([s["x2"]["error"] if s["x2"] else np.nan for s in S])
        self.rej = np.array([bool(s["lm2_rej"]) for s in S])
        self.N = len(S)

    def result(self, stages, fallback: str = "cf") -> dict:
        ch = [run_rule(s, stages, fallback) for s in self.S]
        form = np.array([not isinstance(c, str) for c in ch])
        err = np.array([(s["x2"]["error"] if c == "x2" else s["cf"]["error"]) if isinstance(c, str) else s["err"][c] for s, c in zip(self.S, ch)])
        exact = np.array([False if isinstance(c, str) else bool(s["exact"][c]) for s, c in zip(self.S, ch)])
        return dict(ch=ch, form=form, err=err, exact=exact)

    def metric(self, res: dict, m: str) -> np.ndarray:
        """The derivative (`deriv`) or elasticity (`elast`) error of the reported estimate (NaN where the record has none)."""
        mm = "elast_rms" if m == "elast" else m
        return np.array([((s["x2"] or {}).get(mm, np.nan) if c == "x2" else s["cf"][mm]) if isinstance(c, str) else s[m][c] for s, c in zip(self.S, res["ch"])])

    def mask(self, regime=None, group=None, d=None, half=None, level=None, n=None, phase=None, law=None) -> np.ndarray:
        m = np.ones(self.N, bool)
        for arr, v in ((self.regime, regime), (self.group, group), (self.d, d), (self.half, half), (self.level, level), (self.n, n), (self.phase, phase), (self.law, law)):
            if v is not None:
                m &= np.isin(arr, v if isinstance(v, (tuple, list)) else [v])
        return m


P_STAGES = [("all", "P", None, None, "sel")]
R2_STAGES = [("all", "S2", LEVEL, TAU, "sel")]
Q4_STAGES = [("all", "S2x", LEVEL, TAU, "sel", "x")]
A_GRID = (0.01, 0.05, 0.10, 0.20, 0.50, 0.70, 0.90)
T_GRID = (0.05, 0.075, 0.10, 0.15, 0.20, 0.30)


def families() -> list[tuple]:
    """(name, description, [(label of the setting, stages)], fallbacks). A family is scored with each of its fallbacks."""
    F = []

    def add(name, desc, settings, fallbacks=("cf", "r3")):
        F.append((name, desc, settings, fallbacks))

    at = [(a, t) for a in A_GRID for t in T_GRID]
    add("P", "the formula of P in every sample (no gate, no fallback)", [("-", P_STAGES)])
    add("LT", "the formula of the arm LT (library + templates) in every sample", [("-", [("L", "P", None, None, "sel")])])
    add("T", "the formula of the arm T (templates) in every sample", [("-", [("T", "P", None, None, "sel")])])
    add("ST", "the formula of the arm ST (searches + templates) in every sample", [("-", [("ST", "P", None, None, "sel")])])
    add("S2", "the formula of the distance selection S2 in every sample", [("-", [("all", "S2", None, None, "sel")])])
    add("LT-then-P", "the listed formula never rejected: LT in every sample (= LT); listed here as the rule 'neither gate'", [("-", [("L", "P", None, None, "sel")])])
    add("R2", "the distance rule: the S2 formula if J passes at 5% and it is within 0.1 of the spline", [("-", R2_STAGES)])
    add("R2(a,t)", "the distance rule with other constants, pooled: the S2 formula if J passes at a and it is within t of the spline",
        [(f"a={a:g}, t={t:g}", [("all", "S2", a, t, "sel")]) for a, t in at])
    add("P-J(a)", "the formula of P if its J test passes at a (pooled, as P; the J gate of Phase 33)", [(f"a={a:g}", [("all", "P", a, None, "sel")]) for a in A_GRID])
    add("P-JD(a,t)", "the formula of P if J passes at a and it is within t of the spline", [(f"a={a:g}, t={t:g}", [("all", "P", a, t, "sel")]) for a, t in at])
    add("L-J(a)", "list only: the LT formula if J passes at a; no search", [(f"a={a:g}", [("L", "P", a, None, "sel")]) for a in A_GRID])
    add("L-D(t)", "list only: the LT formula if within t of the spline; no search", [(f"t={t:g}", [("L", "P", None, t, "sel")]) for t in T_GRID])
    add("L-JD(a,t)", "list only: the LT formula if J passes at a and within t; no search", [(f"a={a:g}, t={t:g}", [("L", "P", a, t, "sel")]) for a, t in at])
    add("L2-JD(a,t)", "list only, S2 criterion among the listed forms: its formula if J passes at a and within t; no search",
        [(f"a={a:g}, t={t:g}", [("L", "S2", a, t, "sel")]) for a, t in at])
    add("LF-J(a)", "list first: the LT formula if J passes at a; else the best search formula (criterion of P) if J passes at a",
        [(f"a={a:g}", [("L", "P", a, None, "sel"), ("S", "P", a, None, "sel")]) for a in A_GRID])
    add("LF-D(t)", "list first: the LT formula if within t; else the best search formula if within t",
        [(f"t={t:g}", [("L", "P", None, t, "sel"), ("S", "P", None, t, "sel")]) for t in T_GRID])
    add("LF-JD(a,t)", "list first: the LT formula if J passes at a and within t; else the best search formula under the same gate",
        [(f"a={a:g}, t={t:g}", [("L", "P", a, t, "sel"), ("S", "P", a, t, "sel")]) for a, t in at])
    add("LF-J|JD(a,t)", "list first: the LT formula if J passes at a (no distance); else the best search formula if J passes at 5% and within t",
        [(f"a={a:g}, t={t:g}", [("L", "P", a, None, "sel"), ("S", "P", LEVEL, t, "sel")]) for a, t in at])
    add("LF-J>R2(a)", "list first: the LT formula if J passes at a; else the distance rule R2 on all candidates",
        [(f"a={a:g}", [("L", "P", a, None, "sel")] + R2_STAGES) for a in A_GRID])
    add("LF-JD>R2(a,t)", "list first: the LT formula if J passes at a and within t; else the distance rule R2 on all candidates",
        [(f"a={a:g}, t={t:g}", [("L", "P", a, t, "sel")] + R2_STAGES) for a, t in at])
    add("LF2-J(a)", "as LF-J with the S2 criterion in both stages", [(f"a={a:g}", [("L", "S2", a, None, "sel"), ("S", "S2", a, None, "sel")]) for a in A_GRID])
    add("LF2-JD(a,t)", "as LF-JD with the S2 criterion in both stages",
        [(f"a={a:g}, t={t:g}", [("L", "S2", a, t, "sel"), ("S", "S2", a, t, "sel")]) for a, t in at])
    add("LF2-JD>R2(a,t)", "the S2 selection among the listed forms if J passes at a and within t; else R2 on all candidates",
        [(f"a={a:g}, t={t:g}", [("L", "S2", a, t, "sel")] + R2_STAGES) for a, t in at])
    add("TL-J(a)", "templates, then library, then searches, each by the criterion of P and accepted if J passes at a",
        [(f"a={a:g}", [("T", "P", a, None, "sel"), ("Lib", "P", a, None, "sel"), ("S", "P", a, None, "sel")]) for a in A_GRID])
    add("TL-JD(a,t)", "templates, then library, then searches, each accepted if J passes at a and within t",
        [(f"a={a:g}, t={t:g}", [("T", "P", a, t, "sel"), ("Lib", "P", a, t, "sel"), ("S", "P", a, t, "sel")]) for a, t in at])
    add("TL-J>R2(a)", "templates, then library, each accepted if J passes at a; else R2 on all candidates",
        [(f"a={a:g}", [("T", "P", a, None, "sel"), ("Lib", "P", a, None, "sel")] + R2_STAGES) for a in A_GRID])
    add("TL-JD>R2(a,t)", "templates, then library, each accepted if J passes at a and within t; else R2 on all candidates",
        [(f"a={a:g}, t={t:g}", [("T", "P", a, t, "sel"), ("Lib", "P", a, t, "sel")] + R2_STAGES) for a, t in at])
    add("LFany-J(a)", "list first, mode any: the best listed form among those whose J passes at a; else the best search formula among those that pass",
        [(f"a={a:g}", [("L", "P", a, None, "any"), ("S", "P", a, None, "any")]) for a in A_GRID])
    add("LFany-JD(a,t)", "list first, mode any: the best listed form among those that pass J at a and are within t; else the best search formula among those that pass both",
        [(f"a={a:g}, t={t:g}", [("L", "P", a, t, "any"), ("S", "P", a, t, "any")]) for a, t in at])
    add("LFany-J>R2(a)", "mode any: the best listed form among those whose J passes at a; else R2 on all candidates",
        [(f"a={a:g}", [("L", "P", a, None, "any")] + R2_STAGES) for a in A_GRID])
    add("LFany-JD>R2(a,t)", "mode any: the best listed form among those that pass J at a and are within t; else R2 on all candidates",
        [(f"a={a:g}, t={t:g}", [("L", "P", a, t, "any")] + R2_STAGES) for a, t in at])
    add("LF-JDx>Q4(a,t)", "list first with the distance from x2 where LM2 rejects: the LT formula if J passes at a and it is within t of that reference; "
        "else the rule Q4 of Phase 34 on all candidates (fallback r3 only)", [(f"a={a:g}, t={t:g}", [("L", "P", a, t, "sel", "x")] + Q4_STAGES) for a, t in at], ("r3",))
    add("Q4", "the rule Q4 of Phase 34 (recorded there, not the rule under test): the distance rule with x2 as reference where LM2 rejects (fallback r3 only)", [("-", Q4_STAGES)], ("r3",))
    add("LF-J>Q4(a)", "list first: the LT formula if J passes at a; else the rule Q4 of Phase 34 on all candidates",
        [(f"a={a:g}", [("L", "P", a, None, "sel")] + Q4_STAGES) for a in A_GRID], ("r3",))
    return F


OBJ_REG = ("hom", "weak", "het")
FAR_MAX, PREC_MIN = 0.05, 0.90


def criteria(D: Data, res: dict, half) -> dict:
    ratios = []
    for reg in OBJ_REG:
        for g in "ABC":
            m = D.mask(reg, g, half=half)
            ratios.append(float(np.median(res["err"][m]) / np.median(D.e_cf[m])))
    far = max(float(np.mean((res["form"] & (res["err"] > WITHIN))[D.mask(reg, "C", half=half)])) for reg in OBJ_REG)
    m = D.mask(OBJ_REG, half=half)
    nf = int(res["form"][m].sum())
    prec = float((res["form"] & (res["err"] <= WITHIN))[m].sum() / nf) if nf else 1.0
    viol = max(0.0, far - FAR_MAX) + max(0.0, PREC_MIN - prec)
    return dict(obj=float(np.mean(ratios)), far=far, prec=prec, n_form=nf, viol=viol, ratios=ratios)


def stats(D: Data, res: dict, m: np.ndarray, comps: dict) -> dict:
    e, form = res["err"][m], res["form"][m]
    out = dict(n=int(m.sum()), form=int(form.sum()), within=int((form & (e <= WITHIN)).sum()), far=int((form & (e > WITHIN)).sum()),
               exact=int((form & res["exact"][m]).sum()), med=float(np.median(e)) if len(e) else float("nan"))
    for name, c in comps.items():
        ce = c[m]
        out["med_" + name] = float(np.median(ce)) if len(ce) else float("nan")
        out["c_" + name], out["f_" + name] = int((e < ce - TIE).sum()), int((e > ce + TIE).sum())
    return out


def f3(x) -> str:
    return "–" if x is None or x != x else f"{x:.3f}"


ROWS_COARSE = [("hom", "hom (n = 500, 1,000, 2,000)"), ("weak", "weak (pi = 0.4, 0.6)"), ("het", "het50"), ("homx", "hom, n = 250 and 4,000"),
               ("vweak", "weak (pi = 0.15, 0.25)"), ("het25", "het25")]
LEVELS = ["n=250", "n=500", "n=1000", "n=2000", "n=4000", "pi=0.15", "pi=0.25", "pi=0.4", "pi=0.6", "het50", "het25"]
RHEAD = ["| samples | n | formula reported | within 0.2 | true form | beyond 0.2 | median error: report | P | spline | R2 | R3 | closer / farther than P | than spline | than R2 | than R3 |",
         "|" + "---|" * 15]


def rrow(name: str, st: dict) -> str:
    if not st or not st["n"]:
        return ""
    w = f"{st['within']}/{st['form']}" if st["form"] else "–"
    return (f"| {name} | {st['n']} | {st['form']} ({100 * st['form'] / st['n']:.0f}%) | {w} | {st['exact']} | {st['far']} | {f3(st['med'])} | {f3(st['med_P'])} | {f3(st['med_cf'])} | "
            f"{f3(st['med_R2'])} | {f3(st['med_R3'])} | {st['c_P']} / {st['f_P']} | {st['c_cf']} / {st['f_cf']} | {st['c_R2']} / {st['f_R2']} | {st['c_R3']} / {st['f_R3']} |")


def rule_table(D: Data, res: dict, comps: dict, half, fine: bool, by_d: bool = False) -> list[str]:
    L = list(RHEAD)
    if fine:
        for lev in LEVELS:
            for g in "ABC":
                L.append(rrow(f"{lev} {g}", stats(D, res, D.mask(level=lev, group=g, half=half), comps)))
                if by_d and not lev.startswith("pi"):
                    for d in (1, 2, 3):
                        L.append(rrow(f"{lev} {g}, d = {d}", stats(D, res, D.mask(level=lev, group=g, d=d, half=half), comps)))
            L.append(rrow(f"**{lev}, all groups**", stats(D, res, D.mask(level=lev, half=half), comps)))
    else:
        for reg, lab in ROWS_COARSE:
            for g in "ABC":
                L.append(rrow(f"{lab} {g}", stats(D, res, D.mask(reg, g, half=half), comps)))
            L.append(rrow(f"**{lab}, all groups**", stats(D, res, D.mask(reg, half=half), comps)))
    return [l for l in L if l]


# ------------------------------------------------------------------ bootstrap that respects the laws


def boot(D: Data, m: np.ndarray, stat, B: int = 2000, seed: int = 36) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Two-stage bootstrap. Strata: (group, d). In each stratum the laws are drawn with replacement (as many as it has);
    within a drawn law, its samples are drawn with replacement inside each fine level (cell), so that every replicate has
    the cell composition of the data. `stat(rows)` returns a vector. Returns (the statistic, the 2.5% and 97.5% points)."""
    rows = np.flatnonzero(m)
    tree: dict = {}
    for i in rows:
        tree.setdefault((D.group[i], int(D.d[i])), {}).setdefault(D.law[i], {}).setdefault(D.level[i], []).append(i)
    tree = {k: {law: [np.array(v) for v in cells.values()] for law, cells in laws.items()} for k, laws in tree.items()}
    rng = np.random.default_rng(seed)
    point = np.atleast_1d(np.asarray(stat(rows), float))
    reps = np.empty((B, len(point)))
    for b in range(B):
        parts = []
        for laws in tree.values():
            names = list(laws)
            for j in rng.integers(0, len(names), len(names)):
                for cell in laws[names[j]]:
                    parts.append(cell[rng.integers(0, len(cell), len(cell))])
        reps[b] = stat(np.concatenate(parts))
    return point, np.nanpercentile(reps, 2.5, axis=0), np.nanpercentile(reps, 97.5, axis=0)


# ------------------------------------------------------------------ part pairs: distances between three formulas of a sample


def tag_of(s: dict) -> tuple[str, str, dict]:
    ph, pi, cell = s["phase"], s["pi"], s["cell"]
    if ph == 26:
        return "phase26", cell, {}
    if ph == 27:
        return f"phase27-pi{pi:g}", cell, {"pi": pi}
    if ph == 30:
        return ("phase30", cell, {}) if pi is None else (f"phase30-pi{pi:g}", cell, {"pi": pi})
    if ph == 31:
        return "phase31", cell, {}
    if ph == 34:
        return f"phase34-F-{cell}", ("hom" if cell == "hom" else "het"), ({} if cell == "hom" else {"het": {"het25": 0.25, "het50": 0.5}[cell]})
    raise ValueError(ph)


def skey(s: dict) -> list:
    return [int(s["phase"]), int(s["d"]), s["law"], int(s["n"]), s["cell"], int(s["index"]), s["pi"]]


def part_pairs() -> None:
    """For every sample of groups A and B: the sample drawn again from its seed (checked against the recorded sd of y), and
    the RMS distances, in sd of the law, between the formula of P (o), the best-scored candidate with the true form (e)
    and the formula of LT (l)."""
    import warnings

    import phase26 as P26
    import phase25_common as C
    from symiv.dgp.multi import simulate_multi

    warnings.filterwarnings("ignore")
    S = load()
    done = {tuple(r["key"]) for r in read_jsonl(PAIRS) if "error" not in r}
    todo = [s for s in S if s["group"] in ("A", "B") and tuple(skey(s)) not in done]
    print(f"pairs: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with open(PAIRS, "a", encoding="utf-8") as f:
        for i, s in enumerate(todo, 1):
            prepare(s)
            out = dict(key=skey(s))
            try:
                d = s["d"]
                law, _ = P26.get_law(d, s["law"])
                tag, cell, par = tag_of(s)
                smp = simulate_multi(law, s["n"], s["index"], cell, tag=tag, **par)
                X = smp.X
                out["sd_y_ok"] = bool(abs(float(smp.y.std()) - s["sd_y"]) <= 1e-9 * abs(s["sd_y"]))
                f0 = np.asarray(law(X), float)
                sd0 = float(f0.std())
                o, l = sel(s, "all", "P"), sel(s, "L", "P")
                e = pick(s["score"], s, s["exact"])
                vals = {}
                for nm, j in (("o", o), ("e", e), ("l", l)):
                    if j is None:
                        continue
                    with np.errstate(all="ignore"):
                        v = np.broadcast_to(np.asarray(C.formula_function(s["fitted"][j], d)(X), dtype=float).reshape(-1), (len(f0),))
                    vals[nm] = v
                    out["err_" + nm] = float(np.sqrt(np.mean((v - f0) ** 2)) / sd0)
                    out["err_ok_" + nm] = bool(abs(out["err_" + nm] - s["err"][j]) <= 1e-6 * max(1e-9, abs(s["err"][j])))
                for a, b in (("o", "e"), ("o", "l"), ("l", "e")):
                    if a in vals and b in vals:
                        out[f"d_{a}{b}"] = float(np.sqrt(np.mean((vals[a] - vals[b]) ** 2)) / sd0)
            except Exception as ex:  # noqa: BLE001
                out["error"] = repr(ex)[:300]
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 200 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ part onereg: the distance rule on the saved one-regressor evaluations

ONEREG = OUT / "onereg.jsonl"
ONEREG_PH = {17: "c", 18: "p3", 24: "p3"}  # the evaluation and the candidate set that its procedure selects from


def part_onereg(limit: int | None = None) -> None:
    """Phases 17, 18 and 24 keep, for every refitted candidate, J, p, nodes, the criterion value and the formula at its
    refitted constants. For each sample: the sample drawn again from its seed (`symiv.dgp.simulate`), the control-function
    spline that is P's first step (`symiv.baselines.multi.fit_control_function`, criterion `phase4.default_criterion`, seed
    = the seed of the sample modulo 2^31) and the control-function baseline of those evaluations
    (`phase17.fit_cf_spline`), every candidate of the procedure's set evaluated on the sample, and one line with the
    arrays the rules need. No candidate is refitted and no search is run. Resumable."""
    import warnings

    import phase17
    import phase18  # noqa: F401  (registers its laws)
    import phase24  # noqa: F401
    from phase4 import default_criterion
    from phase12 import ARM_SETS
    from symiv.baselines import multi as B
    from symiv.dgp import simulate
    from symiv.expressions import parametrize

    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    done = {tuple(r["key"]) for r in read_jsonl(ONEREG) if "error" not in r}
    todo = []
    for ph, arm in ONEREG_PH.items():
        ana = {}
        for a in read_jsonl(HERE / f"phase{ph}" / "analysis.jsonl"):
            ana[(a["grid"], a["setting"], a["law"], a["n"], a["seed"])] = a
        for r in read_jsonl(HERE / f"phase{ph}" / "arms.jsonl"):
            k = (ph, r["grid"], r["setting"], r["law"], r["n"], r["seed"])
            if k not in done:
                todo.append((ph, arm, r, ana.get(k[1:])))
    if limit:
        todo = todo[:: max(1, len(todo) // limit)][:limit]
    print(f"onereg: {len(done)} done, {len(todo)} to do", flush=True)
    t0 = time.time()
    with open(ONEREG, "a", encoding="utf-8") as f:
        for i, (ph, arm, r, a) in enumerate(todo, 1):
            out = dict(key=[ph, r["grid"], r["setting"], r["law"], r["n"], r["seed"]], phase=ph, grid=r["grid"], setting=r["setting"], design=r["design"], law=r["law"], n=r["n"],
                       seed=r["seed"])
            try:
                t1 = time.time()
                s = simulate(r["design"], r["law"], n=r["n"], seed=r["seed"], **r["params"])
                X, y = s.X, s.y
                crit = default_criterion(s)
                f0 = np.asarray(s.law(X), float).reshape(-1)
                sd0 = float(f0.std())
                vm = np.asarray(B.fit_control_function(X, y, crit, seed=int(r["seed"]) % (2 ** 31))(X), float).reshape(-1)
                v1 = np.asarray(phase17.fit_cf_spline(X, y, crit)(X), float).reshape(-1)
                rms = lambda u, ref, sc: float(np.sqrt(np.mean((u - ref) ** 2)) / sc)  # noqa: E731
                if ph == 17:
                    st = r["arms"][arm]
                    cs = [dict(c, fitted=r["fitted"].get(c["expr"]), tmpl="templates" in c["sets"]) for c in r["candidates"] if set(c["sets"]) & ARM_SETS[arm]]
                    b = r["arms"]["b"]
                    rec_err = (a or {}).get("error", {}).get("method")
                    rec_cf = (a or {}).get("error", {}).get("cf")
                    dev = ((a or {}).get("check") or {}).get("dev")
                    verdict = (a or {}).get("verdict")
                else:
                    st = r["sets"][arm]
                    tm = set(r["sets"]["b"].get("members") or [])
                    cs = [dict(r["cands"][j], tmpl=j in tm) for j in st["members"]]
                    b = r["sets"]["b"]
                    rec_err = ((a or {}).get("est") or {}).get(arm, {}).get("error")
                    rec_cf = ((a or {}).get("est") or {}).get("cf", {}).get("error")
                    dev = (st.get("check") or {}).get("dev")
                    verdict = st.get("verdict")
                C = dict(J=[], p=[], nodes=[], score=[], err=[], dm=[], d1=[], exact=[], tmpl=[])
                n_bad = 0
                for c in cs:
                    if c.get("fitted") is None or c.get("score") is None or not math.isfinite(c["score"]):
                        n_bad += 1
                        continue
                    try:
                        with np.errstate(all="ignore"):
                            v = np.broadcast_to(np.asarray(parametrize(c["fitted"], 1)(X), dtype=float).reshape(-1), (len(f0),))
                        if not np.all(np.isfinite(v)):
                            raise ValueError
                    except Exception:  # noqa: BLE001
                        n_bad += 1
                        continue
                    for k_, val in (("J", c["J"]), ("p", c["p"]), ("nodes", c["nodes"]), ("score", c["score"]), ("err", rms(v, f0, sd0)), ("dm", rms(v, vm, float(vm.std()))),
                                    ("d1", rms(v, v1, float(v1.std()))), ("exact", bool(c.get("exact"))), ("tmpl", bool(c["tmpl"]))):
                        C[k_].append(val)
                o = min(range(len(C["J"])), key=lambda j: (C["score"][j], C["p"][j], C["nodes"][j]))
                out.update(K=int(crit.K), K_ok=bool(crit.K == r["K"]), e_cfm=rms(vm, f0, sd0), e_cf1=rms(v1, f0, sd0), rec_cf=rec_cf, rec_err=rec_err,
                           cf_ok=None if rec_cf is None else bool(abs(rms(v1, f0, sd0) - rec_cf) <= 1e-6 * max(1e-12, abs(rec_cf))),
                           sel_ok=None if rec_err is None else bool(abs(C["err"][o] - rec_err) <= 1e-6 * max(1e-12, abs(rec_err))),
                           d_m1=rms(vm, v1, float(v1.std())), verdict=verdict, dev=dev, tmpl_has_form=bool(b.get("coverage_exact")), n_bad=n_bad, cands=C, secs=time.time() - t1)
            except Exception as ex:  # noqa: BLE001
                out["error"] = repr(ex)[:300]
            f.write(json.dumps(out) + "\n")
            f.flush()
            if i % 200 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)


def onereg_section() -> list[str]:
    R = [r for r in read_jsonl(ONEREG) if "error" not in r]
    # grid "rep" of Phase 17 holds second searches on samples that are in the other grids already
    R = [r for r in R if r.get("grid") != "rep"]
    L = ["## Q7. The distance rule on the saved one-regressor evaluations", ""]
    miss = []
    for ph in (12, 14, 15, 16):
        rs = read_jsonl(HERE / f"phase{ph}" / "arms.jsonl")
        sc = [r["secs"]["score"] for r in rs if isinstance(r.get("secs"), dict) and "score" in r["secs"]]
        keys = sorted({k for r in rs[:50] for c in r.get("candidates", []) for k in c})
        miss.append(f"Phase {ph}: {len(rs)} samples, {sum(len(r.get('candidates', [])) for r in rs)} candidates with the keys {keys}; recorded time of the refits {sum(sc) / 3600:.1f} h")
    L += ["**What is saved.** The evaluations with one regressor are those of Phases 12, 14, 15, 16, 17 and 18, and the replication of the last in Phase 24. Every sample of all "
          "seven can be drawn again from its record (`symiv.dgp.simulate(design, law, n, seed, **params)`), so the control-function spline can be refitted. `arms.jsonl` of every "
          "phase has each refitted candidate with `J`, `p`, `nodes` and `score` (the criterion of P: J - (K - p) ln n + 0.5 nodes ln 10, which differs from J + p ln n + "
          "0.5 nodes ln 10 by a constant of the sample; pilot robust weight, as in the later phases). The distance needs the candidate at its REFITTED constants, and that is saved "
          "only from Phase 17 on (`fitted` of `phase17/arms.jsonl`, `cands[].fitted` of Phases 18 and 24). For Phases 12, 14, 15 and 16 the records keep the refitted formula of each "
          "arm's selection only; the distance rule needs a GMM refit of every candidate there (`symiv.selection.score`, 4 starts), with no new search: "
          + "; ".join(miss) + ". That is far beyond an hour and was not run.", ""]
    if not R:
        return L + ["`--part onereg` has not been run.", ""]
    grp = {}
    for r in R:
        grp.setdefault((r["phase"], r["law"]), []).append(r["tmpl_has_form"])
    for r in R:
        r["group"] = "C" if r["grid"] == "out" else ("A" if all(grp[(r["phase"], r["law"])]) else "B")
        c = {k: np.array(v) for k, v in r["cands"].items()}
        n, K = r["n"], r["K"]
        idx = np.arange(len(c["J"]))
        o = int(idx[np.lexsort((idx, c["nodes"], c["p"], c["score"]))[0]])
        r["o"] = dict(err=float(c["err"][o]), exact=bool(c["exact"][o]))
        pv = np.where(K - c["p"] > 0, chi2.sf(c["J"], np.maximum(K - c["p"], 1)), 1.0)
        for ref in ("dm", "d1"):
            v2 = c["score"] + LAMBDA * math.log(n) * c[ref] ** 2
            j = int(idx[np.lexsort((idx, c["nodes"], c["p"], v2))[0]])
            pos = bool(pv[j] >= LEVEL and c[ref][j] <= TAU)
            r["s_" + ref] = dict(err=float(c["err"][j]), exact=bool(c["exact"][j]), pos=pos)
            # list first, as LF-JD>R2 with the templates as the list: the best template if J passes at 1% and it is within 0.15; else R2
            t = idx[c["tmpl"]]
            lf = None
            if len(t):
                jt = int(t[np.lexsort((t, c["nodes"][t], c["p"][t], c["score"][t]))[0]])
                if pv[jt] >= 0.01 and c[ref][jt] <= 0.15:
                    lf = jt
            if lf is None and pos:
                lf = j
            r["lf_" + ref] = None if lf is None else dict(err=float(c["err"][lf]), exact=bool(c["exact"][lf]))
        r["amended"] = bool(r["verdict"] == "identified" and r["dev"] is not None and r["dev"] <= 0.10)
    nb = sum(r["n_bad"] for r in R)
    L += [f"**What was computed** (`--part onereg`, {len(R)} samples: " + ", ".join(f"Phase {ph}: {sum(r['phase'] == ph for r in R)}" for ph in ONEREG_PH) + "). "
          "For each sample of Phases 17, 18 and 24: the sample drawn again; the first step of P (`symiv.baselines.multi.fit_control_function` with the criterion of those "
          "evaluations) and, as a second reference, the control-function baseline of those evaluations (`phase17.fit_cf_spline`: fixed bases, no tuning); every candidate of the "
          "set the procedure selects from (Phase 17: one search on y and the templates, arm `c`; Phases 18 and 24: three searches on y and the templates, `p3`) evaluated at its saved "
          "refitted constants; then S2, V2 and R2 with the constants of `symiv.selection2`. These candidates come from searches on y, not on the first-step fit as in P, and there is "
          "no library: the rule is applied to another procedure's candidates. Groups: C the laws of the grid `out`; A the laws of the grid `in` whose form is on the template "
          "list in every sample (log, power, kink, saturation); B the other laws of the grid `in` (the random laws of Phase 18). "
          f"Checks: the number of moments equals the record in {sum(r['K_ok'] for r in R)} of {len(R)}; the error of the control-function baseline equals `analysis.jsonl` in "
          f"{sum(bool(r['cf_ok']) for r in R)} of {sum(r['cf_ok'] is not None for r in R)}; the error of the original selection recomputed from the candidates equals the record in "
          f"{sum(bool(r['sel_ok']) for r in R)} of {sum(r['sel_ok'] is not None for r in R)}; candidates not evaluated (no saved formula or a non-finite value): {nb}. "
          f"Run time: {sum(r['secs'] for r in R):.0f} s (sum of the per-sample times). 'Amended verdict': the verdict of those evaluations (report `identified` and the "
          "control-function deviation at most 0.10, as recorded).", ""]
    for ref, lab in (("dm", "first step of P (`fit_control_function`)"), ("d1", "control-function baseline of the evaluations (`fit_cf_spline`)")):
        ecf = "e_cfm" if ref == "dm" else "e_cf1"
        L += [f"### Reference: the {lab}", "",
              "| evaluation | group | cell | n | V2 positive | within 0.2 | true form among them | amended verdict positive | within 0.2 | both positive | median error: original selection | "
              "S2 | spline | R2 | S2 closer / farther than original | R2 closer / farther than spline | list-first (templates, J at 1%, 0.15; then R2): formulas | within 0.2 | "
              "closer / farther than R2 |", "|" + "---|" * 19]

        def row(lab1, lab2, lab3, X):
            if not X:
                return ""
            pos = np.array([r["s_" + ref]["pos"] for r in X])
            es = np.array([r["s_" + ref]["err"] for r in X])
            eo = np.array([r["o"]["err"] for r in X])
            ec = np.array([r[ecf] for r in X])
            am = np.array([r["amended"] for r in X])
            r2 = np.where(pos, es, ec)
            lf = np.array([r["lf_" + ref] is not None for r in X])
            el = np.array([r["lf_" + ref]["err"] if r["lf_" + ref] is not None else r[ecf] for r in X])
            return (f"| {lab1} | {lab2} | {lab3} | {len(X)} | {int(pos.sum())} | {int((pos & (es <= WITHIN)).sum())} | {sum(r['s_' + ref]['exact'] and r['s_' + ref]['pos'] for r in X)} | "
                    f"{int(am.sum())} | {int((am & (eo <= WITHIN)).sum())} | {int((am & pos).sum())} | {f3(med(eo))} | {f3(med(es))} | {f3(med(ec))} | {f3(med(r2))} | "
                    f"{cl(es, eo)} / {cl(eo, es)} | {cl(r2, ec)} / {cl(ec, r2)} | {int(lf.sum())} | {int((lf & (el <= WITHIN)).sum())} | {cl(el, r2)} / {cl(r2, el)} |")

        for ph in ONEREG_PH:
            for g in "ABC":
                X = [r for r in R if r["phase"] == ph and r["group"] == g]
                for cell in sorted({r["setting"] for r in X}):
                    L.extend(x for x in [row(f"Phase {ph}", g, cell, [r for r in X if r["setting"] == cell])] if x)
                L.extend(x for x in [row(f"**Phase {ph}**", f"**{g}**", "all cells", X)] if x)
        for g in "ABC":
            L.extend(x for x in [row("**all three**", f"**{g}**", "all cells", [r for r in R if r["group"] == g])] if x)
            L.extend(x for x in [row("**all three**", f"**{g}**", "cells without het and D9", [r for r in R if r["group"] == g and not r["setting"].startswith("het") and r["setting"] != "D9"])] if x)
        L.extend(x for x in [row("**all three**", "**all**", "all cells", R)] if x)
        L += ["", "By law, group C (all cells of the three evaluations):", "", "| evaluation | law | n | V2 positive | within 0.2 | amended verdict positive | within 0.2 | "
              "median error: S2 formula where positive | spline there |", "|" + "---|" * 9]
        for ph in ONEREG_PH:
            for law in sorted({r["law"] for r in R if r["phase"] == ph and r["group"] == "C"}):
                X = [r for r in R if r["phase"] == ph and r["law"] == law and r["group"] == "C"]
                pos = np.array([r["s_" + ref]["pos"] for r in X])
                es = np.array([r["s_" + ref]["err"] for r in X])
                am = np.array([r["amended"] for r in X])
                eo = np.array([r["o"]["err"] for r in X])
                ec = np.array([r[ecf] for r in X])
                L.append(f"| Phase {ph} | {law} | {len(X)} | {int(pos.sum())} | {int((pos & (es <= WITHIN)).sum())} | {int(am.sum())} | {int((am & (eo <= WITHIN)).sum())} | "
                         f"{f3(med(es[pos]))} | {f3(med(ec[pos]))} |")
        L.append("")
    return L


# ------------------------------------------------------------------ part tables


def med(v) -> float:
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if len(v) else float("nan")


def cl(a, b, tie=TIE) -> int:
    with np.errstate(invalid="ignore"):
        return int((a < b - tie).sum())


def q1_section(D: Data, arms: dict) -> list[str]:
    S = D.S
    L = ["## Q1. The arms, from the candidate records", ""]
    # (a) against the analysis records
    L += ["### The arms reproduced against the analysis records", "",
          "The arms were not run separately: `phase26.run_task` refits every candidate once (`cands` of the run record) and each arm selects among the candidates "
          "of its sources (`SETS`), so restricting the criterion of P to those sources is the computation of the run itself. Below, per phase, the number of samples in "
          "which the function, derivative and elasticity errors of the arm selected here equal those of `analysis.jsonl` (relative difference at most 1e-6; a missing "
          "value on both sides counts as equal), and in which the flag 'true form selected' agrees.", "",
          "| phase | samples | arm | function error equal | derivative | elasticity | true-form flag equal (groups A, B) | arm without a candidate |", "|" + "---|" * 8]
    for ph in (26, 27, 30, 31, 34):
        idx = [i for i, s in enumerate(S) if s["phase"] == ph and s["ana"] is not None]
        for a in ("P", "LT", "T", "ST"):
            res = arms[a]
            eq = {"error": 0, "deriv": 0, "elast_rms": 0}
            ex = exn = 0
            for i in idx:
                s = S[i]
                c = res["ch"][i]
                if isinstance(c, str):
                    continue
                for m, arr in (("error", s["err"]), ("deriv", s["deriv"]), ("elast_rms", s["elast"])):
                    x, y = float(arr[c]), s["ana"]["est"][a][m]
                    eq[m] += int((x != x and y != y) or abs(x - y) <= 1e-6 * max(1e-12, abs(y)))
                if s["group"] in "AB":
                    exn += 1
                    ex += int(bool(s["exact"][c]) == bool(s["ana"]["exact"][a]))
            none = sum(isinstance(res["ch"][i], str) for i in idx)
            L.append(f"| {ph} | {len(idx)} | {a} | {eq['error']} | {eq['deriv']} | {eq['elast_rms']} | {ex} of {exn} | {none} |")
    m = D.mask(group="A", phase=26, d=(2, 3), level=["n=250", "n=500", "n=1000", "n=2000", "n=4000"])
    mb = D.mask(group="B", phase=26, level=["n=250", "n=500", "n=1000", "n=2000", "n=4000"])
    P, LT = arms["P"], arms["LT"]
    L += ["", f"Check against counts made from `phase26/analysis.jsonl` by another script (ties within 1e-9). Group A, homoskedastic, d >= 2, Phase 26 ({int(m.sum())} samples): "
          f"LT closer to the law than P in {cl(LT['err'][m], P['err'][m], 1e-9)} and farther in {cl(P['err'][m], LT['err'][m], 1e-9)}; closer than the spline in "
          f"{cl(LT['err'][m], D.e_cf[m], 1e-9)} (P: {cl(P['err'][m], D.e_cf[m], 1e-9)}); true form selected in {int(LT['exact'][m].sum())} (P: {int(P['exact'][m].sum())}). "
          f"Group B, homoskedastic, Phase 26 ({int(mb.sum())} samples): LT farther than P in {cl(P['err'][mb], LT['err'][mb], 1e-9)} and farther than the spline in "
          f"{cl(D.e_cf[mb], LT['err'][mb], 1e-9)}. (Expected: 162 and 71; 241 and 171; 266 and 138; 454 and 483.)", ""]
    # (b) the tables
    names = ("P", "LT", "T", "ST", "S2")
    val = {"err": {a: arms[a]["err"] for a in names}, "deriv": {a: D.metric(arms[a], "deriv") for a in names}, "elast": {a: D.metric(arms[a], "elast") for a in names}}
    base = {"err": (D.e_cf, np.array([s["oracle"]["error"] for s in S])), "deriv": (np.array([s["cf"]["deriv"] for s in S]), np.array([s["oracle"]["deriv"] for s in S])),
            "elast": (np.array([s["cf"]["elast_rms"] for s in S]), np.array([s["oracle"]["elast_rms"] for s in S]))}
    title = {"err": "function error", "deriv": "derivative error (in log x, pooled)", "elast": "elasticity error (RMS over the interior points)"}
    L += ["### Medians and counts by group, level, d (all phases pooled, both halves)", "",
          "Samples: Phase 26 (12 seed indices; five n homoskedastic and het50 at n = 1,000), Phase 27 (pi = 0.15 to 0.6, d = 2, n = 1,000), Phase 30 (8 indices; n = 500, 1,000, "
          "2,000 and pi = 0.4, 0.6), Phase 31 (8; het50), Phase 34 (8; het50, het25 and homoskedastic at n = 1,000). S2 is the selection of the distance rule in every sample "
          "(no verdict). 'Closer' and 'farther': by more than 1e-6; a sample in which either error is missing is not counted.", ""]
    for metric in ("err", "deriv", "elast"):
        cfv, orv = base[metric]
        for g in "ABC":
            L += [f"**Group {g}: {title[metric]}**", "",
                  "| level | d | n | median: P | LT | T | ST | S2 | spline | oracle | closer than spline: P | LT | T | ST | S2 | LT closer / farther than P | T | ST | S2 |", "|" + "---|" * 19]
            for lev in LEVELS:
                for d in (1, 2, 3):
                    m = D.mask(level=lev, group=g, d=d)
                    if not m.any():
                        continue
                    v = {a: val[metric][a][m] for a in names}
                    L.append(f"| {lev} | {d} | {int(m.sum())} | " + " | ".join(f3(med(v[a])) for a in names) + f" | {f3(med(cfv[m]))} | {f3(med(orv[m]))} | "
                             + " | ".join(str(cl(v[a], cfv[m])) for a in names) + " | " + " | ".join(f"{cl(v[a], v['P'])} / {cl(v['P'], v[a])}" for a in names[1:]) + " |")
            L.append("")
    # Phase 26 alone, group A, function error, as the supplement has it
    L += ["**Phase 26 alone, group A, function error (the cells of the supplement; 36 samples per row)**", "",
          "| level | d | median: P | LT | T | ST | spline | LT closer / farther than P | LT closer than spline | P closer than spline |", "|" + "---|" * 10]
    lower = 0
    for d in (1, 2, 3):
        for lev in LEVELS[:5] + ["het50"]:
            m = D.mask(level=lev, group="A", d=d, phase=26)
            v = {a: val["err"][a][m] for a in names}
            if d > 1 and lev != "het50":
                lower += int(med(v["LT"]) < med(v["P"]))
            L.append(f"| {lev} | {d} | " + " | ".join(f3(med(v[a])) for a in ("P", "LT", "T", "ST")) + f" | {f3(med(D.e_cf[m]))} | {cl(v['LT'], v['P'])} / {cl(v['P'], v['LT'])} | "
                     f"{cl(v['LT'], D.e_cf[m])} | {cl(v['P'], D.e_cf[m])} |")
    L += ["", f"LT has the lower median function error than P in {lower} of the 10 homoskedastic cells with d >= 2.", ""]
    return L


def q2_section(D: Data) -> list[str]:
    S = D.S
    pairs = {tuple(r["key"]): r for r in read_jsonl(PAIRS) if "error" not in r}
    L = ["## Q2. Why pooling hurts on listed laws", "",
         "Per sample of group A: o is the formula that P selects, e the best-scored candidate that has the true form (`exact`), l the selection of LT. "
         "'Search formula': o has no source `lib` or `T`. Differences are o minus e; the criterion is J + p ln n + 0.5 nodes ln(9 + d), so the difference of the "
         "criterion is dJ + dpen with dpen = dp ln n + 0.5 dnodes ln(9 + d) and is negative whenever o is not e. "
         + (f"Distances between formulas (`--part pairs`, {len(pairs)} samples drawn again from their seeds): RMS over the sample of the difference of two fitted formulas, in sd of the law."
            if pairs else "The pairwise distances of `--part pairs` are not available; none is shown."), ""]
    if pairs:
        bad_draw = sum(not r.get("sd_y_ok", False) for r in pairs.values())
        bad_err = sum(not r.get(k, True) for r in pairs.values() for k in ("err_ok_o", "err_ok_e", "err_ok_l"))
        L += [f"Checks of `--part pairs`: the sd of y of the regenerated sample differs from the record in {bad_draw} of {len(pairs)} samples; the function error of a formula "
              f"evaluated there differs from the candidate record in {bad_err} cases.", ""]
    regs = [("hom, all n", ("hom", "homx")), ("weak, all pi", ("weak", "vweak")), ("het50", ("het",)), ("het25", ("het25",))]
    L += ["### What P selects on listed laws", "",
          "| regime | d | n | o is a listed formula | of which true form | o is a search formula with the true form | o is a search formula of another form | true form among the candidates | "
          "LT selects the true form | LT closer / farther than P |", "|" + "---|" * 10]
    rows = []
    for lab, regs_ in regs:
        for d in (1, 2, 3):
            idx = [i for i, s in enumerate(S) if s["group"] == "A" and s["regime"] in regs_ and s["d"] == d]
            if not idx:
                continue
            c = dict(listed=0, listed_exact=0, s_exact=0, s_other=0, has=0, lt_exact=0, ltc=0, ltf=0)
            other = []
            for i in idx:
                s = S[i]
                o, l, e = sel(s, "all", "P"), sel(s, "L", "P"), pick(s["score"], s, s["exact"])
                c["has"] += e is not None
                c["lt_exact"] += bool(s["exact"][l])
                c["ltc"] += s["err"][l] < s["err"][o] - TIE
                c["ltf"] += s["err"][l] > s["err"][o] + TIE
                if s["isL"][o]:
                    c["listed"] += 1
                    c["listed_exact"] += bool(s["exact"][o])
                elif s["exact"][o]:
                    c["s_exact"] += 1
                else:
                    c["s_other"] += 1
                    if e is not None:
                        other.append((i, o, e, l))
            L.append(f"| {lab} | {d} | {len(idx)} | {c['listed']} | {c['listed_exact']} | {c['s_exact']} | {c['s_other']} | {c['has']} | {c['lt_exact']} | {c['ltc']} / {c['ltf']} |")
            rows.append((lab, d, other))
    L += ["", "### The samples in which P selects a search formula of another form although the true form is among the candidates", "",
          "dJ < 0: the search formula has the smaller J. dpen > 0: it pays the larger penalty, so it wins on J alone; dpen < 0 and dJ > 0: it has the larger J and wins on the "
          "penalty alone. 'e passes J': the J test of the true-form candidate does not reject at 5%. 'ahead of e': the number of candidates with a smaller criterion than e.", "",
          "| regime | d | samples | median dJ | dJ < 0 | median dp | dp < 0 / = 0 / > 0 | median dnodes | dnodes < 0 / = 0 / > 0 | median dpen | wins on J alone (dpen >= 0) | "
          "wins on penalty alone (dJ >= 0) | both smaller | o passes J at 5% | e passes J | median error: o | e | o farther / closer than e | median dist_cf: o | e | "
          "median candidates ahead of e | of which search-only | median distance o to e | within 0.05 | within 0.1 | within 0.05 and (fewer constants or more nodes) |", "|" + "---|" * 26]
    for lab, d, other in rows:
        if not other:
            continue
        g = lambda f: np.array([f(S[i], o, e) for i, o, e, _ in other], float)  # noqa: E731
        dJ = g(lambda s, o, e: s["J"][o] - s["J"][e])
        dp = g(lambda s, o, e: s["p"][o] - s["p"][e])
        dn = g(lambda s, o, e: s["nodes"][o] - s["nodes"][e])
        dpen = g(lambda s, o, e: (s["p"][o] - s["p"][e]) * math.log(s["n"]) + 0.5 * (s["nodes"][o] - s["nodes"][e]) * math.log(9 + s["d"]))
        eo, ee = g(lambda s, o, e: s["err"][o]), g(lambda s, o, e: s["err"][e])
        ahead = g(lambda s, o, e: (s["score"] < s["score"][e]).sum())
        ahead_s = g(lambda s, o, e: ((s["score"] < s["score"][e]) & ~s["isL"]).sum())
        doe = np.array([(pairs.get(tuple(skey(S[i]))) or {}).get("d_oe", np.nan) for i, _, _, _ in other], float)
        near = np.isfinite(doe) & (doe <= 0.05)
        tr = lambda x: f"{int((x < 0).sum())} / {int((x == 0).sum())} / {int((x > 0).sum())}"  # noqa: E731
        L.append(f"| {lab} | {d} | {len(other)} | {med(dJ):.2f} | {int((dJ < 0).sum())} | {med(dp):.0f} | {tr(dp)} | {med(dn):.0f} | {tr(dn)} | {med(dpen):.2f} | {int((dpen >= 0).sum())} | "
                 f"{int((dJ >= 0).sum())} | {int(((dJ < 0) & (dpen < 0)).sum())} | {int(g(lambda s, o, e: s['pv'][o] >= 0.05).sum())} | {int(g(lambda s, o, e: s['pv'][e] >= 0.05).sum())} | "
                 f"{f3(med(eo))} | {f3(med(ee))} | {cl(ee, eo)} / {cl(eo, ee)} | {f3(med(g(lambda s, o, e: s['dcf'][o])))} | {f3(med(g(lambda s, o, e: s['dcf'][e])))} | "
                 f"{med(ahead):.0f} | {med(ahead_s):.0f} | {f3(med(doe))} | {int(near.sum())} | {int((np.isfinite(doe) & (doe <= 0.1)).sum())} | {int((near & ((dp < 0) | (dn > 0))).sum())} |")
    # pooled over d >= 2, the three statements in numbers
    L += [""]
    for lab, regs_ in regs:
        other = [x for lab_, d, o_ in rows if lab_ == lab and d >= 2 for x in o_]
        if not other:
            continue
        dJ = np.array([S[i]["J"][o] - S[i]["J"][e] for i, o, e, _ in other])
        dpen = np.array([(S[i]["p"][o] - S[i]["p"][e]) * math.log(S[i]["n"]) + 0.5 * (S[i]["nodes"][o] - S[i]["nodes"][e]) * math.log(9 + S[i]["d"]) for i, o, e, _ in other])
        dp = np.array([S[i]["p"][o] - S[i]["p"][e] for i, o, e, _ in other])
        dn = np.array([S[i]["nodes"][o] - S[i]["nodes"][e] for i, o, e, _ in other])
        doe = np.array([(pairs.get(tuple(skey(S[i]))) or {}).get("d_oe", np.nan) for i, _, _, _ in other], float)
        L.append(f"- *{lab}, d >= 2, {len(other)} samples.* The search formula has the smaller J in {int((dJ < 0).sum())} (median dJ {med(dJ):.2f}), fewer constants in {int((dp < 0).sum())}, "
                 f"more nodes in {int((dn > 0).sum())}, a smaller penalty in {int((dpen < 0).sum())} (median dpen {med(dpen):.2f}); it wins on J although its penalty is at least as large in "
                 f"{int((dpen >= 0).sum())} and on the penalty although its J is at least as large in {int((dJ >= 0).sum())}. "
                 + (f"Its distance from the true-form candidate has a median of {f3(med(doe))} sd of the law; it is within 0.05 in {int((doe <= 0.05).sum())} and within 0.1 in {int((doe <= 0.1).sum())}."
                    if np.isfinite(doe).any() else ""))
    L.append("")
    return L


def jsize_section(D: Data) -> list[str]:
    S = D.S
    L = ["## The J test of the records and its rejection rate at the true form", "",
         "`J` of a candidate record is the value copied from the run record, `float(sc.fit.J)` of `symiv.selection.score(expr, X, y, crit, n_starts=4, seed, weight=W, "
         "structure=0.5)`: the minimum over the constants of the formula (bounded by 10 in absolute value, 4 starts) of ||W A'r||^2, with r = y - f(X; theta), A the n x K matrix "
         "of orthonormalised instrument functions of `symiv.criteria.multi.multi_criterion` and W = (A' diag(r0^2) A)^(-1/2) the heteroskedasticity-robust weight of a pilot fit "
         "(`symiv.gmm.pilot_weight`, kind `robust`: r0 are the residuals of a sieve-2SLS fit of y on X with the same instruments). The weight is the same for every candidate of a "
         "sample and is not re-estimated at the candidate. The J test of V2 refers J to chi2(K - p), p the number of constants of the formula (`symiv.selection2.j_critical`). "
         "K by n: 8, 8, 10, 13, 16 at d = 1; 12, 12, 16, 20, 24 at d = 2; 16, 16, 26, 32, 35 at d = 3.", "",
         "Rejection rates at the oracle (the true form refitted by the same function, groups A and B; `oracle.J`, `oracle.p` of the records) and at the best-scored candidate "
         "with the true form (where there is one). Both halves, all phases. An oracle fit that ends at a local minimum or at the bound counts as a rejection.", "",
         "| regime | level | d | n | oracle: rejects at 10% | at 5% | at 1% | median J / (K - p) | K | best true-form candidate: samples | rejects at 5% |", "|" + "---|" * 11]
    tot, byd, bylaw = {}, {}, {}
    for g in ("A", "B"):
        for lev in LEVELS:
            for d in (1, 2, 3):
                idx = [i for i, s in enumerate(S) if s["group"] == g and s["level"] == lev and s["d"] == d and math.isfinite(s["oracle_J"]) and s["oracle_p"] is not None]
                if not idx:
                    continue
                pv = np.array([chi2.sf(S[i]["oracle_J"], max(1, S[i]["K"] - S[i]["oracle_p"])) for i in idx])
                ratio = np.array([S[i]["oracle_J"] / max(1, S[i]["K"] - S[i]["oracle_p"]) for i in idx])
                ex = [(S[i], pick(S[i]["score"], S[i], S[i]["exact"])) for i in idx]
                ex = [s["pv"][e] for s, e in ex if e is not None]
                L.append(f"| group {g} | {lev} | {d} | {len(idx)} | {int((pv < 0.10).sum())} ({100 * np.mean(pv < 0.10):.0f}%) | {int((pv < 0.05).sum())} ({100 * np.mean(pv < 0.05):.0f}%) | "
                         f"{int((pv < 0.01).sum())} ({100 * np.mean(pv < 0.01):.0f}%) | {med(ratio):.2f} | {S[idx[0]]['K']} | {len(ex)} | {int((np.array(ex) < 0.05).sum())} |")
                reg = "hom" if lev.startswith("n=") else "weak" if lev.startswith("pi") else lev
                for t in (tot.setdefault((g, reg), [0, 0, 0, 0]), byd.setdefault((g, reg, d), [0, 0, 0, 0])):
                    t[0] += len(idx)
                    t[1] += int((pv < 0.10).sum())
                    t[2] += int((pv < 0.05).sum())
                    t[3] += int((pv < 0.01).sum())
                for i, q in zip(idx, pv):
                    t = bylaw.setdefault((g, reg, d, S[i]["law"]), [0, 0])
                    t[0] += 1
                    t[1] += int(q < 0.05)
    L += ["", "Pooled: " + "; ".join(f"group {g}, {reg}: {t[2]} of {t[0]} at 5% ({100 * t[2] / t[0]:.1f}%), {t[1]} at 10% ({100 * t[1] / t[0]:.1f}%), {t[3]} at 1% ({100 * t[3] / t[0]:.1f}%)"
                                    for (g, reg), t in tot.items()) + ".", "",
          "Pooled by d, at 5%: " + "; ".join(f"group {g}, {reg}, d = {d}: {t[2]} of {t[0]} ({100 * t[2] / t[0]:.1f}%)" for (g, reg, d), t in byd.items()) + ".", "",
          "By law, at 5%: " + "; ".join(f"{g}, {reg}, d = {d}, {law}: {t[1]} of {t[0]}" for (g, reg, d, law), t in bylaw.items() if reg in ("hom", "het50")) + ".", ""]
    return L


def q4_section(D: Data, S2: dict, R2: dict, P: dict) -> list[str]:
    L = ["## Q4. Base rates for the distance verdict (the records of Phases 30, 31 and 34)", "",
         "Per cell: the samples with a positive verdict V2 and those of them whose formula is within 0.2 of the law; the share of ALL S2 selections within 0.2 (whatever the "
         "verdict), of all formulas of P and of all splines; and among the samples WITHOUT a positive verdict, how many S2 formulas, formulas of P and splines are within 0.2. "
         "These phases were tests of the rule; the counts here are descriptive and both halves are used.", "",
         "| samples | group | n | V2 positive | of which within 0.2 | all S2 formulas within 0.2 | all formulas of P within 0.2 | all splines within 0.2 | spline within 0.2 where V2 positive | "
         "no positive verdict | S2 formula within 0.2 there | formula of P within 0.2 there | spline within 0.2 there |", "|" + "---|" * 13]
    pos = R2["form"]
    w2, wp, wc = S2["err"] <= WITHIN, P["err"] <= WITHIN, D.e_cf <= WITHIN

    def row(lab, g, m):
        if not m.any():
            return ""
        n, neg = int(m.sum()), m & ~pos
        pc = lambda k, t: f"{k} of {t} ({100 * k / t:.0f}%)" if t else "–"  # noqa: E731
        return (f"| {lab} | {g} | {n} | {int((m & pos).sum())} | {pc(int((m & pos & w2).sum()), int((m & pos).sum()))} | {pc(int((m & w2).sum()), n)} | {pc(int((m & wp).sum()), n)} | "
                f"{pc(int((m & wc).sum()), n)} | {pc(int((m & pos & wc).sum()), int((m & pos).sum()))} | {int(neg.sum())} | {pc(int((neg & w2).sum()), int(neg.sum()))} | "
                f"{pc(int((neg & wp).sum()), int(neg.sum()))} | {pc(int((neg & wc).sum()), int(neg.sum()))} |")

    cells = [("Phase 30, main cells", D.mask(phase=30, regime="hom")), ("Phase 30, weak cells", D.mask(phase=30, regime="weak")), ("Phase 31, het50", D.mask(phase=31)),
             ("Phase 34, het50", D.mask(phase=34, regime="het")), ("Phase 34, het25", D.mask(phase=34, regime="het25")), ("Phase 34, hom", D.mask(phase=34, regime="hom")),
             ("Phases 30 and 34, homoskedastic, pi = 1", D.mask(phase=(30, 34), regime="hom")), ("Phases 31 and 34, het50", D.mask(phase=(31, 34), regime="het")),
             ("Phases 30, 31 and 34, all", D.mask(phase=(30, 31, 34)))]
    for lab, m in cells:
        for g in "ABC":
            L.append(row(lab, g, m & D.mask(group=g)))
        L.append(row(f"**{lab}**", "all", m))
    L += ["", "### By law", "", "| samples | group | d | law | n | V2 positive | of which within 0.2 | all S2 formulas within 0.2 | all formulas of P within 0.2 | all splines within 0.2 | "
          "spline within 0.2 where V2 positive | no positive verdict | S2 formula within 0.2 there | formula of P within 0.2 there | spline within 0.2 there |", "|" + "---|" * 15]
    for lab, m in cells[6:8]:
        for g in "ABC":
            for d in (1, 2, 3):
                for law in sorted(set(D.law[m & D.mask(group=g, d=d)])):
                    r = row(lab, g, m & D.mask(group=g, d=d, law=law))
                    if r:
                        parts = r.split(" | ")
                        L.append(" | ".join(parts[:2] + [str(d), law] + parts[2:]))
    L.append("")
    return [l for l in L if l is not None]


def part_tables() -> None:
    t0 = time.time()
    S = load()
    D = Data(S)
    ev, od = 0, 1
    L = ["# Phase 36 (EXPLORATORY): list-first selection", "",
         "**EXPLORATORY. Everything below is computed on USED samples** (the candidate records of Phases 26 and 27 in phase29/, of Phase 30, of Phase 31 and of Phase 34, "
         "all of which were read when earlier rules were chosen or tested). Nothing here is evidence for any rule. A rule that looks good here needs a new pre-registered test "
         "on samples that no phase has drawn. Written by `experiments/phase36_listfirst.py --part tables`; no search was run, no candidate refitted and no earlier record changed.", "",
         f"Samples: {D.N} with a candidate record ({', '.join(f'Phase {ph}: {int((D.phase == ph).sum())}' for ph in (26, 27, 30, 31, 34))}); the checks of the candidate records hold in "
         f"{sum(s['checks'] for s in S)}; LM2 and the extended first step x2 are available for {sum(s['x2'] is not None for s in S)} (Phases 26 to 31: `phase33/diag.jsonl`, `lm2.jsonl`; "
         f"Phase 34: its records). Split by the parity of the seed index: even half {int((D.half == 0).sum())} samples, odd half {int((D.half == 1).sum())}. "
         "Groups: A listed laws, B laws of the class on no list, C laws outside the class. Errors: function error RMS(f_hat - f0)/sd(f0) in the sample unless a table says otherwise. "
         "Closer / farther: by more than 1e-6. Regimes: `hom` homoskedastic with n = 500, 1,000, 2,000 (pi = 1); `homx` n = 250 and 4,000; `weak` pi = 0.4, 0.6 and `vweak` "
         "pi = 0.15, 0.25 (d = 2, n = 1,000); `het` heteroskedastic with het = 0.5 (n = 1,000); `het25` het = 0.25 (Phase 34 only). Levels: the single n, pi or het cell.", ""]
    arms = {"P": D.result(P_STAGES), "LT": D.result([("L", "P", None, None, "sel")]), "T": D.result([("T", "P", None, None, "sel")]),
            "ST": D.result([("ST", "P", None, None, "sel")]), "S2": D.result([("all", "S2", None, None, "sel")])}
    R2, R3 = D.result(R2_STAGES, "cf"), D.result(R2_STAGES, "r3")
    comps = {"P": arms["P"]["err"], "cf": D.e_cf, "R2": R2["err"], "R3": R3["err"]}
    L += q1_section(D, arms)
    L += q2_section(D)
    L += jsize_section(D)

    # ---------------- Q3: the rules
    fams = families()
    recs, chosen = [], {}
    for name, desc, settings, fbs in fams:
        for fb in fbs:
            best = None
            for j, (lab, stages) in enumerate(settings):
                res = D.result(stages, fb)
                ce, co = criteria(D, res, ev), criteria(D, res, od)
                k = (round(ce["viol"], 9), round(ce["obj"], 9), j)
                recs.append(dict(family=name, fallback=fb, setting=lab, even=ce, odd=co))
                if best is None or k < best[0]:
                    best = (k, lab, stages, res, ce, co)
            chosen[(name, fb)] = best
    for r in recs:
        r["chosen"] = chosen[(r["family"], r["fallback"])][1] == r["setting"]
    with open(OUT / "rules.jsonl", "w", encoding="utf-8") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")
    BASE = ("P", "LT", "T", "ST", "S2", "LT-then-P", "R2", "R2(a,t)", "Q4", "P-J(a)", "P-JD(a,t)")
    cf_el = np.array([s["cf"]["elast_rms"] for s in S])
    cf_de = np.array([s["cf"]["deriv"] for s in S])
    L += ["## Q3. List-first rules", "",
          "The notation, the families and the objective are in the docstring of the script. Stage 1 selects among the listed candidates (sources `lib` or `T`), stage 2 among "
          "the search candidates (a source `c1`, `c2`, `c3`), each by a criterion and behind a gate; if no stage accepts, the fallback is reported: the spline (`cf`), or x2 "
          "where LM2 rejects and the spline elsewhere (`r3`, the fallback of R3). R2 and R3 are the distance rule with the two fallbacks. "
          f"Constants are chosen on the even half by the objective: the mean over hom, weak, het x A, B, C of median(report) / median(spline), subject to (far) a formula beyond "
          f"0.2 reported in at most {100 * FAR_MAX:.0f}% of the samples of group C in each regime and (prec) at least {100 * PREC_MIN:.0f}% of the reported formulas within 0.2. "
          "The objective and the constraints were written before any table of a rule was produced; they are ours. After the first tables were read, three things were added and "
          "nothing was removed: the levels 0.7 and 0.9 of the J gate (the first grid ended at 0.5 and every J-only family chose 0.5); the columns of derivative and elasticity "
          "error and the table of what changes against R2 (the objective is on the function error, where a formula within the distance gate cannot be far from the spline); and the "
          "restriction of the two families that use x2 as reference to the fallback `r3`.", "",
          f"Families tried: {len(fams)}; settings scored: {len(recs)} (`rules.jsonl` has every one, on both halves).", ""]
    for fb in ("cf", "r3"):
        ref = R2 if fb == "cf" else R3
        refn = "R2" if fb == "cf" else "R3"
        L += [f"### Summary, fallback `{fb}`: every family at the constants chosen on the even half, scored on the odd half", "",
              "A d>=2: group A, hom, d = 2 and 3. 'Formula A / B / C': the share of samples of hom, weak and het in which a formula is reported, by group. "
              f"'vs {refn}' and 'vs P': samples of hom, weak and het (odd half) in which the report is closer / farther than the report of {refn} and than the formula of P. "
              "Elasticity and derivative: medians over the samples of the cell whose record has the error (x2 has none before Phase 34).", "",
              f"| family | constants (even half) | objective, even | objective, odd | far C (odd) | precision (odd) | constraints met on the odd half | hom A d>=2, function: median report | {refn} | P | LT | spline | "
              f"hom A d>=2, elasticity: report | {refn} | P | LT | spline | hom A d>=2, derivative: report | {refn} | P | spline | formula A / B / C | true form reported A / B | "
              f"vs {refn}: closer / farther | vs P: closer / farther | het A: median report | weak A | hom B | hom C |", "|" + "---|" * 30]
        m3 = D.mask(OBJ_REG, half=od)
        mA = D.mask("hom", "A", d=(2, 3), half=od)
        for name, desc, settings, fbs in fams:
            if fb not in fbs:
                continue
            _, lab, stages, res, ce, co = chosen[(name, fb)]
            share = " / ".join(f"{100 * res['form'][D.mask(OBJ_REG, g, half=od)].mean():.0f}%" for g in "ABC")
            tf = " / ".join(f"{int((res['form'] & res['exact'])[D.mask(OBJ_REG, g, half=od)].sum())} of {int(D.mask(OBJ_REG, g, half=od).sum())}" for g in "AB")
            el = " | ".join(f3(med(D.metric(x, "elast")[mA])) for x in (res, ref, arms["P"], arms["LT"])) + f" | {f3(med(cf_el[mA]))}"
            de = " | ".join(f3(med(D.metric(x, "deriv")[mA])) for x in (res, ref, arms["P"])) + f" | {f3(med(cf_de[mA]))}"
            L.append(f"| {name} | {lab} | {ce['obj']:.3f} | {co['obj']:.3f} | {100 * co['far']:.1f}% | {100 * co['prec']:.1f}% ({co['n_form']}) | {'yes' if co['viol'] == 0 else 'NO'} | "
                     f"{f3(med(res['err'][mA]))} | {f3(med(ref['err'][mA]))} | {f3(med(arms['P']['err'][mA]))} | {f3(med(arms['LT']['err'][mA]))} | {f3(med(D.e_cf[mA]))} | {el} | {de} | {share} | {tf} | "
                     f"{cl(res['err'][m3], ref['err'][m3])} / {cl(ref['err'][m3], res['err'][m3])} | {cl(res['err'][m3], arms['P']['err'][m3])} / {cl(arms['P']['err'][m3], res['err'][m3])} | "
                     f"{f3(med(res['err'][D.mask('het', 'A', half=od)]))} | {f3(med(res['err'][D.mask('weak', 'A', half=od)]))} | {f3(med(res['err'][D.mask('hom', 'B', half=od)]))} | "
                     f"{f3(med(res['err'][D.mask('hom', 'C', half=od)]))} |")
        L.append("")
    # the best list-first family per fallback, chosen on the even half
    best = {}
    for fb in ("cf", "r3"):
        cands = [(chosen[(name, fb)][0][:2], i, name) for i, (name, _, _, fbs) in enumerate(fams) if name not in BASE and fb in fbs]
        best[fb] = min(cands)[2]
        order = sorted(cands)[:6]
        L += [f"Fallback `{fb}`: the six list-first families with the smallest (violation, objective) on the even half: "
              + "; ".join(f"{nm} at {chosen[(nm, fb)][1]} (even {k[1]:.3f}, odd {chosen[(nm, fb)][5]['obj']:.3f})" for k, _, nm in order) + ".", ""]

    def changes(res, ref, refn, half):
        T = [f"| samples | n | same formula as {refn} | another formula than {refn}: n | closer / farther | formula where {refn} has none: n | within 0.2 | true form | closer / farther than the report of {refn} | "
             f"median function error there: formula | report of {refn} | median elasticity error there: formula | spline | closer / farther in elasticity than the spline | "
             f"{refn} has a formula and the rule none |", "|" + "---|" * 15]
        elr = D.metric(res, "elast")
        for reg, labr in ROWS_COARSE:
            for g in "ABC":
                m = D.mask(reg, g, half=half)
                if not m.any():
                    continue
                idx = np.flatnonzero(m)
                same = np.array([res["ch"][i] == ref["ch"][i] for i in idx]) & res["form"][idx] & ref["form"][idx]
                other = res["form"][idx] & ref["form"][idx] & ~same
                new = res["form"][idx] & ~ref["form"][idx]
                lost = ~res["form"][idx] & ref["form"][idx]
                e, r = res["err"][idx], ref["err"][idx]
                T.append(f"| {labr} {g} | {len(idx)} | {int(same.sum())} | {int(other.sum())} | {cl(e[other], r[other])} / {cl(r[other], e[other])} | {int(new.sum())} | "
                         f"{int((new & (e <= WITHIN)).sum())} | {int((new & res['exact'][idx]).sum())} | {cl(e[new], r[new])} / {cl(r[new], e[new])} | {f3(med(e[new]))} | {f3(med(r[new]))} | "
                         f"{f3(med(elr[idx][new]))} | {f3(med(cf_el[idx][new]))} | {cl(elr[idx][new], cf_el[idx][new])} / {cl(cf_el[idx][new], elr[idx][new])} | {int(lost.sum())} |")
        return T

    L += ["### At fixed constants: listed first against pooled, at the same gate", "",
          "No constant is chosen here, so both halves are given. Pooled: the S2 formula of all candidates behind the gate (alpha, tau) (R2 is alpha = 0.05, tau = 0.1). "
          "List first: the LT formula behind the same gate, then R2 as it is (LF-JD>R2). List only: the LT formula behind the gate, no search (L-JD). Fallback: the spline. "
          "'C: formulas / farther than spline': samples of group C in hom, weak and het with a formula reported, and those of them in which it is farther from the law than the spline.", "",
          "| half | rule | alpha, tau | objective | far C | precision | formula A / B / C | true form reported A / B | hom A d>=2, function: median | elasticity | hom C: median | "
          "C: formulas / farther than spline | A: formulas / farther than spline | closer / farther than R2 |", "|" + "---|" * 14]
    for hf, hl in ((od, "odd"), (ev, "even")):
        m3 = D.mask(OBJ_REG, half=hf)
        mA = D.mask("hom", "A", d=(2, 3), half=hf)
        for a_, t_ in ((0.05, 0.1), (0.01, 0.1), (0.05, 0.15), (0.01, 0.15), (0.05, 0.2), (0.01, 0.2)):
            for rl, stages in (("pooled", [("all", "S2", a_, t_, "sel")]), ("list first", [("L", "P", a_, t_, "sel")] + R2_STAGES), ("list only", [("L", "P", a_, t_, "sel")])):
                res = D.result(stages, "cf")
                c = criteria(D, res, hf)
                share = " / ".join(f"{100 * res['form'][D.mask(OBJ_REG, g, half=hf)].mean():.0f}%" for g in "ABC")
                tf = " / ".join(f"{int((res['form'] & res['exact'])[D.mask(OBJ_REG, g, half=hf)].sum())} of {int(D.mask(OBJ_REG, g, half=hf).sum())}" for g in "AB")
                fw = lambda g: f"{int(res['form'][D.mask(OBJ_REG, g, half=hf)].sum())} / {int((res['form'] & (res['err'] > D.e_cf + TIE))[D.mask(OBJ_REG, g, half=hf)].sum())}"  # noqa: E731
                L.append(f"| {hl} | {rl} | {a_:g}, {t_:g} | {c['obj']:.3f} | {100 * c['far']:.1f}% | {100 * c['prec']:.1f}% ({c['n_form']}) | {share} | {tf} | {f3(med(res['err'][mA]))} | "
                         f"{f3(med(D.metric(res, 'elast')[mA]))} | {f3(med(res['err'][D.mask('hom', 'C', half=hf)]))} | {fw('C')} | {fw('A')} | "
                         f"{cl(res['err'][m3], R2['err'][m3])} / {cl(R2['err'][m3], res['err'][m3])} |")
    L += ["", "### The rules shown in detail", "",
          "For each fallback: the family that the even half chose among the list-first families (all but P, LT, T, ST, S2, R2, R2(a,t), Q4 and the pooled gates P-J, P-JD) by the order "
          "smallest violation, then smallest objective; and the plainest amendment of the paper's rule, LF-JD>R2 (the listed formula of LT if its J test passes and it is within "
          "a distance of the spline; otherwise the distance rule as it is), at the constants the even half chose for it.", ""]
    shown = {}
    for fb in ("cf", "r3"):
        for name in dict.fromkeys((best[fb], "LF-JD>R2(a,t)")):
            _, lab, stages, res, ce, co = chosen[(name, fb)]
            shown[(name, fb)] = res
            desc = next(x[1] for x in fams if x[0] == name)
            refn = "R2" if fb == "cf" else "R3"
            ref = R2 if fb == "cf" else R3
            refc = criteria(D, ref, od)
            L += [f"#### Fallback `{fb}`: {name} at {lab}" + (" (chosen on the even half)" if name == best[fb] else ""), "",
                  f"{desc}. Even half: objective {ce['obj']:.3f}, far C {100 * ce['far']:.1f}%, precision {100 * ce['prec']:.1f}%. "
                  f"Odd half: objective {co['obj']:.3f}, far C {100 * co['far']:.1f}%, precision {100 * co['prec']:.1f}% of {co['n_form']} formulas; {refn} on the odd half: objective "
                  f"{refc['obj']:.3f}, far C {100 * refc['far']:.1f}%, precision {100 * refc['prec']:.1f}% of {refc['n_form']}. The nine ratios median(report)/median(spline) on the odd half "
                  f"(hom A, B, C; weak A, B, C; het A, B, C): " + ", ".join(f"{x:.2f}" for x in co["ratios"]) + f"; {refn}: " + ", ".join(f"{x:.2f}" for x in refc["ratios"]) + ".", "",
                  "Odd half, by level and group (and by d):", ""] + rule_table(D, res, comps, od, fine=True, by_d=True) \
                + ["", f"What changes against {refn}, odd half:", ""] + changes(res, ref, refn, od) + ["", f"What changes against {refn}, even half:", ""] + changes(res, ref, refn, ev) \
                + ["", "Even half (where the constants were chosen), by regime:", ""] + rule_table(D, res, comps, ev, fine=False) \
                + ["", "Both halves, by level and group:", ""] + rule_table(D, res, comps, None, fine=True) + [""]
            L += ["Derivative and elasticity error of the report (odd half; medians over the samples in which the record has the error; x2 has them in Phase 34 only):", "",
                  f"| samples | n | derivative: report | {refn} | P | LT | spline | elasticity: report | {refn} | P | LT | spline | elasticity: report closer / farther than {refn} | than P | than spline |",
                  "|" + "---|" * 15]
            for reg, labr in ROWS_COARSE:
                for g in "ABC":
                    for dd in ((1,), (2, 3)):
                        m = D.mask(reg, g, d=dd, half=od)
                        if not m.any():
                            continue
                        cells = []
                        for metric, cfm in (("deriv", cf_de), ("elast", cf_el)):
                            cells += [f3(med(D.metric(x, metric)[m])) for x in (res, ref, arms["P"], arms["LT"])] + [f3(med(cfm[m]))]
                        er, rr, pp = D.metric(res, "elast")[m], D.metric(ref, "elast")[m], D.metric(arms["P"], "elast")[m]
                        L.append(f"| {labr} {g}, d {'= 1' if dd == (1,) else '>= 2'} | {int(m.sum())} | " + " | ".join(cells)
                                 + f" | {cl(er, rr)} / {cl(rr, er)} | {cl(er, pp)} / {cl(pp, er)} | {cl(er, cf_el[m])} / {cl(cf_el[m], er)} |")
            L.append("")
    bres = {fb: chosen[(best[fb], fb)][3] for fb in ("cf", "r3")}

    # ---------------- Q4
    L += q4_section(D, arms["S2"], R2, arms["P"])

    # ---------------- Q5
    SH = list(shown)  # (family, fallback) of the rules shown in detail
    sh_lab = {k: f"{k[0]} at {chosen[k][1]}, fallback {k[1]}" for k in SH}
    ex = lambda r, mm: int((r["form"] & r["exact"])[mm].sum())  # noqa: E731
    L += ["## Q5. How often the true form is selected (groups A and B)", "",
          "P, LT and S2 select a formula in every sample. R2 and the list-first rules report a formula in some samples only: for them the count is of samples in which a formula "
          "with the true form is reported. The list-first rules: " + "; ".join(f"({j + 1}) {sh_lab[k]}" for j, k in enumerate(SH)) + ". Both halves; the last columns repeat "
          "P, LT, R2 and the list-first rules on the odd half, the half that did not choose their constants.", "",
          "| group | level | d | n | P | LT | S2 | R2 reports it | " + " | ".join(f"rule ({j + 1})" for j in range(len(SH))) + " | odd half: n | P | LT | R2 | "
          + " | ".join(f"rule ({j + 1})" for j in range(len(SH))) + " |", "|" + "---|" * (12 + 2 * len(SH))]

    def q5row(lab3, m):
        mo = m & (D.half == 1)
        return (f"| {lab3} | {int(m.sum())} | {ex(arms['P'], m)} | {ex(arms['LT'], m)} | {ex(arms['S2'], m)} | {ex(R2, m)} | " + " | ".join(str(ex(shown[k], m)) for k in SH)
                + f" | {int(mo.sum())} | {ex(arms['P'], mo)} | {ex(arms['LT'], mo)} | {ex(R2, mo)} | " + " | ".join(str(ex(shown[k], mo)) for k in SH) + " |")

    for g in "AB":
        for lev in LEVELS:
            for d in (1, 2, 3):
                m = D.mask(level=lev, group=g, d=d)
                if m.any():
                    L.append(q5row(f"{g} | {lev} | {d}", m))
        for lab, regs_ in (("hom, all n", ("hom", "homx")), ("weak, all pi", ("weak", "vweak")), ("het50", ("het",))):
            for dd, dl in (((1,), "1"), ((2, 3), ">= 2")):
                m = D.mask(regs_, g, d=dd)
                if m.any():
                    L.append(q5row(f"**{g}** | **{lab}** | {dl}", m))
    L.append("")

    # ---------------- Q6
    L += ["## Q6. By law, and intervals that respect the laws", "",
          "Each cell of the design has three laws per group and d, so a count over a cell is a count over three laws. The tables below give the headline quantities by law. "
          "The intervals are from a two-stage bootstrap (`boot`): within each stratum (group, d) the laws are drawn with replacement, as many as the stratum has, and within a drawn "
          "law its samples are drawn with replacement inside each level (n, pi or het cell), 2,000 replicates, percentile 2.5% and 97.5%. With three laws per stratum a replicate "
          "has only ten possible sets of laws per stratum, so the intervals are coarse; they show how much of a pooled number rests on one law, and are not confidence intervals with a "
          "stated coverage.", "",
          "### By law: the arms (both halves)", "",
          "| regime | group | d | law | n | median: P | LT | T | spline | R2 | oracle | LT closer / farther than P | LT closer / farther than spline | P closer / farther than spline | "
          "true form: P | LT | elasticity, median: P | LT | T | spline |", "|" + "---|" * 20]
    orc = np.array([s["oracle"]["error"] for s in S])
    elP, elT, elLT = D.metric(arms["P"], "elast"), D.metric(arms["T"], "elast"), D.metric(arms["LT"], "elast")
    for lab, regs_ in (("hom, all n", ("hom", "homx")), ("het50", ("het",)), ("weak, all pi", ("weak", "vweak"))):
        for g in "ABC":
            for d in (1, 2, 3):
                for law in sorted(set(D.law[D.mask(regs_, g, d=d)])):
                    m = D.mask(regs_, g, d=d, law=law)
                    e = {a: arms[a]["err"][m] for a in ("P", "LT", "T")}
                    c = D.e_cf[m]
                    L.append(f"| {lab} | {g} | {d} | {law} | {int(m.sum())} | {f3(med(e['P']))} | {f3(med(e['LT']))} | {f3(med(e['T']))} | {f3(med(c))} | {f3(med(R2['err'][m]))} | {f3(med(orc[m]))} | "
                             f"{cl(e['LT'], e['P'])} / {cl(e['P'], e['LT'])} | {cl(e['LT'], c)} / {cl(c, e['LT'])} | {cl(e['P'], c)} / {cl(c, e['P'])} | "
                             f"{int(arms['P']['exact'][m].sum())} | {int(arms['LT']['exact'][m].sum())} | {f3(med(elP[m]))} | {f3(med(elLT[m]))} | {f3(med(elT[m]))} | {f3(med(cf_el[m]))} |")
    for k in SH:
        fb = k[1]
        res = shown[k]
        ref = R2 if fb == "cf" else R3
        refn = "R2" if fb == "cf" else "R3"
        L += ["", f"### By law: {sh_lab[k]}, odd half", "",
              f"| regime | group | d | law | n | formula reported | within 0.2 | true form | farther than the spline | median: report | {refn} | P | spline | closer / farther than {refn} | than P | than spline | "
              f"{refn}: formula reported | within 0.2 |", "|" + "---|" * 18]
        for lab, regs_ in (("hom, all n", ("hom", "homx")), ("het50", ("het",)), ("weak, all pi", ("weak", "vweak")), ("het25", ("het25",))):
            for g in "ABC":
                for d in (1, 2, 3):
                    for law in sorted(set(D.law[D.mask(regs_, g, d=d, half=od)])):
                        m = D.mask(regs_, g, d=d, law=law, half=od)
                        e, r, p, c = res["err"][m], ref["err"][m], arms["P"]["err"][m], D.e_cf[m]
                        L.append(f"| {lab} | {g} | {d} | {law} | {int(m.sum())} | {int(res['form'][m].sum())} | {int((res['form'][m] & (e <= WITHIN)).sum())} | {int((res['form'] & res['exact'])[m].sum())} | "
                                 f"{int((res['form'][m] & (e > c + TIE)).sum())} | {f3(med(e))} | {f3(med(r))} | {f3(med(p))} | {f3(med(c))} | {cl(e, r)} / {cl(r, e)} | {cl(e, p)} / {cl(p, e)} | "
                                 f"{cl(e, c)} / {cl(c, e)} | {int(ref['form'][m].sum())} | {int((ref['form'][m] & (r <= WITHIN)).sum())} |")
    # bootstrap intervals
    L += ["", "### Intervals", "", "| quantity | samples | value | 2.5% | 97.5% |", "|---|---|---|---|---|"]
    eP, eLT, eT = arms["P"]["err"], arms["LT"]["err"], arms["T"]["err"]
    elcf = cf_el

    def brow(lab, m, stat, names, fmt="{:+.3f}"):
        pt, lo, hi = boot(D, m, stat)
        return [f"| {lab}: {nm} | {int(m.sum())} | {fmt.format(pt[j])} | {fmt.format(lo[j])} | {fmt.format(hi[j])} |" for j, nm in enumerate(names)]

    def arm_stat(r):
        return [med(eLT[r]) - med(eP[r]), ((eLT[r] < eP[r] - TIE).sum() - (eLT[r] > eP[r] + TIE).sum()) / len(r), np.mean(eLT[r] < D.e_cf[r] - TIE), np.mean(eP[r] < D.e_cf[r] - TIE),
                med(eLT[r]) - med(D.e_cf[r]), med(eP[r]) - med(D.e_cf[r]), med(elT[r]) / med(elP[r]), med(elLT[r]) / med(elP[r]), med(elP[r]) / med(elcf[r]),
                np.mean(arms["LT"]["exact"][r]) - np.mean(arms["P"]["exact"][r])]

    anames = ["median LT - median P", "share LT closer than P - share farther", "share LT closer than spline", "share P closer than spline", "median LT - median spline",
              "median P - median spline", "elasticity: median T / median P", "elasticity: median LT / median P", "elasticity: median P / median spline",
              "share true form selected, LT - P"]
    for lab, m in (("A, hom all n, d >= 2 (all phases)", D.mask(("hom", "homx"), "A", d=(2, 3))), ("A, hom all n, d >= 2, Phase 26", D.mask(("hom", "homx"), "A", d=(2, 3), phase=26)),
                   ("A, hom n >= 1,000, d >= 2 (all phases)", D.mask(level=["n=1000", "n=2000", "n=4000"], group="A", d=(2, 3))),
                   ("A, hom all n, d = 1", D.mask(("hom", "homx"), "A", d=1)), ("A, het50", D.mask("het", "A")), ("A, weak all pi", D.mask(("weak", "vweak"), "A")),
                   ("B, hom all n", D.mask(("hom", "homx"), "B")), ("C, hom all n", D.mask(("hom", "homx"), "C"))):
        L += brow(lab, m, arm_stat, anames)
    for k in SH:
        fb = k[1]
        res = shown[k]
        ref = R2 if fb == "cf" else R3
        refn = "R2" if fb == "cf" else "R3"
        e, r = res["err"], ref["err"]
        elr, elref = D.metric(res, "elast"), D.metric(ref, "elast")

        def rule_stat(rows, e=e, r=r, res=res, ref=ref, elr=elr, elref=elref):
            nf = res["form"][rows].sum()
            nr = ref["form"][rows].sum()
            return [med(e[rows]) - med(r[rows]), med(e[rows]) - med(eP[rows]), med(e[rows]) - med(D.e_cf[rows]),
                    ((e[rows] < r[rows] - TIE).sum() - (e[rows] > r[rows] + TIE).sum()) / len(rows), ((e[rows] < eP[rows] - TIE).sum() - (e[rows] > eP[rows] + TIE).sum()) / len(rows),
                    ((e[rows] < D.e_cf[rows] - TIE).sum() - (e[rows] > D.e_cf[rows] + TIE).sum()) / len(rows), nf / len(rows), nr / len(rows),
                    (res["form"][rows] & (e[rows] <= WITHIN)).sum() / nf if nf else np.nan, (ref["form"][rows] & (r[rows] <= WITHIN)).sum() / nr if nr else np.nan,
                    (res["form"] & res["exact"])[rows].sum() / len(rows), (res["form"][rows] & (e[rows] > D.e_cf[rows] + TIE)).sum() / len(rows),
                    med(elr[rows]) - med(elref[rows])]

        rnames = [f"median report - median {refn}", "median report - median P", "median report - median spline", f"share closer than {refn} - share farther", "share closer than P - share farther",
                  "share closer than spline - share farther", "share with a formula reported", f"share with a formula reported by {refn}", "share of reported formulas within 0.2",
                  f"share of the formulas of {refn} within 0.2", "share with the true form reported", "share with a formula farther than the spline", f"elasticity: median report - median {refn}"]
        pre = f"{k[0]} at {chosen[k][1]} ({fb}), odd half"
        for lab, m in ((f"{pre}, A, hom all n, d >= 2", D.mask(("hom", "homx"), "A", d=(2, 3), half=od)), (f"{pre}, A, hom all n, d = 1", D.mask(("hom", "homx"), "A", d=1, half=od)),
                       (f"{pre}, B, hom all n", D.mask(("hom", "homx"), "B", half=od)), (f"{pre}, C, hom all n", D.mask(("hom", "homx"), "C", half=od)),
                       (f"{pre}, A, het50", D.mask("het", "A", half=od)), (f"{pre}, C, het50", D.mask("het", "C", half=od)),
                       (f"{pre}, A, weak (pi = 0.4, 0.6)", D.mask("weak", "A", half=od)),
                       (f"{pre}, all groups, hom + weak + het", D.mask(OBJ_REG, half=od))):
            L += brow(lab, m, rule_stat, rnames)
    L.append("")

    L += onereg_section()

    # ---------------- every family: compact tables and grids
    L += ["## Every family, one by one (odd half)", ""]
    for name, desc, settings, fbs in fams:
        for fb in fbs:
            _, lab, stages, res, ce, co = chosen[(name, fb)]
            if fb == "r3" and len(fbs) > 1 and not any(isinstance(c, str) and c == "x2" for c in res["ch"]):
                continue  # the fallback is never used: the same as with `cf`
            L += [f"### {name}, fallback `{fb}`", "", f"{desc}. Constants chosen on the even half: {lab}. Even half: objective {ce['obj']:.3f}, far C {100 * ce['far']:.1f}%, "
                  f"precision {100 * ce['prec']:.1f}%. Odd half: objective {co['obj']:.3f}, far C {100 * co['far']:.1f}%, precision {100 * co['prec']:.1f}% of {co['n_form']}.", ""]
            L += rule_table(D, res, comps, od, fine=False) + [""]
            if len(settings) > 1:
                L += ["Every setting of the grid (fragility):", "", "| constants | objective, even | far C, even | precision, even | objective, odd | far C, odd | precision, odd | "
                      "constraints met on the odd half |", "|" + "---|" * 8]
                for r in recs:
                    if r["family"] == name and r["fallback"] == fb:
                        L.append(f"| {r['setting']}{' (chosen)' if r['chosen'] else ''} | {r['even']['obj']:.3f} | {100 * r['even']['far']:.1f}% | {100 * r['even']['prec']:.1f}% | "
                                 f"{r['odd']['obj']:.3f} | {100 * r['odd']['far']:.1f}% | {100 * r['odd']['prec']:.1f}% | {'yes' if r['odd']['viol'] == 0 else 'NO'} |")
                L.append("")
    (OUT / "exploratory.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"tables: {len(L)} lines -> {OUT / 'exploratory.md'}; {time.time() - t0:.0f} s", flush=True)
    for fb in ("cf", "r3"):
        print(f"best list-first ({fb}): {best[fb]} at {chosen[(best[fb], fb)][1]}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", required=True, choices=["load", "pairs", "onereg", "tables"])
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    if a.part == "load":
        build_cache()
    elif a.part == "pairs":
        part_pairs()
    elif a.part == "onereg":
        part_onereg(a.limit)
    else:
        part_tables()
