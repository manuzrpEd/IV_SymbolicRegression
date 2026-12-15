"""Exploration of selection rules and verdicts on the candidate records of Phase 29 (experiments/phase29/candidates.jsonl,
or its gzip copy candidates.jsonl.gz, written by phase29_candidates.py).

This is exploratory and uses the samples of the two finished evaluations (Phases 26 and 27): nothing here is a
pre-registered result. For each sample it applies, to the recorded candidates of P,

  selection  minimise J + p ln n + 0.5 nodes ln(9 + d) + lam ln(n) dist_cf^2   (lam = 0 is the original rule),
  verdict    positive iff J <= chi2(0.95, K - p) and dist_cf <= tau,
  estimate   the selected formula if the verdict is positive, otherwise the control-function spline,

where dist_cf is the RMS distance of the fitted formula from the control-function first step in sd of that fit, and
prints, by group, d, n and instrument strength: the positives and how many are within 0.2 of the law, the errors of the
formula and of the spline in the positive samples, the error of the estimate, and the new selection against the
original one (a difference in error below 1e-6 is a tie: the same formula often enters as two candidates, from a list
and from a search). Run: python experiments/phase29_rules.py   (lam in {25, 50}, tau = 0.1; homoskedastic cells of Phase 26
with n in {500, 1000, 2000}, and all of Phase 27).
"""
import gzip, os
import json, math, collections
import numpy as np
from scipy.stats import chi2
recs = {}
_p = 'experiments/phase29/candidates.jsonl'
_f = open(_p, encoding='utf-8') if os.path.exists(_p) else gzip.open(_p + '.gz', 'rt', encoding='utf-8')
for l in _f:
    r = json.loads(l)
    recs[(r['phase'], r['d'], r['law'], r['n'], r['cell'], r['index'], r.get('pi'))] = r
recs = list(recs.values())
def base(c, r): return c['J'] + c['p'] * math.log(r['n']) + 0.5 * c['nodes'] * math.log(9 + r['d'])
def cands(r): return [c for c in r['cands'] if c.get('error') is not None and np.isfinite(c['error']) and c.get('dist_cf') is not None]
def jok(r, c):
    df = r['K'] - c['p']; return df <= 0 or c['J'] <= chi2.ppf(0.95, df)
for lam in (25, 50):
  for tau in (0.1,):
    print(f'\n=== lam={lam} tau={tau}')
    for r in recs:
        c = min(cands(r), key=lambda c: base(c, r) + lam * math.log(r['n']) * c['dist_cf'] ** 2)
        o = next(c for c in r['cands'] if c.get('selected'))
        r['_c'] = c; r['_o'] = o; r['_pos'] = jok(r, c) and c['dist_cf'] <= tau
    D = [r for r in recs if r['phase'] == 26 and r['cell'] == 'hom' and r['n'] in (500, 1000, 2000)]
    W = [r for r in recs if r['phase'] == 27]
    print('pi values', sorted({r.get('pi') for r in W}))
    def rep(rs, name):
        pos = [r for r in rs if r['_pos']]
        w = sum(r['_c']['error'] <= 0.2 for r in pos)
        hy = [r['_c']['error'] if r['_pos'] else r['cf']['error'] for r in rs]
        notworse = sum(h <= r['cf']['error'] for h, r in zip(hy, rs))
        mp = np.median([r['_c']['error'] for r in pos]) if pos else float('nan')
        mc = np.median([r['cf']['error'] for r in pos]) if pos else float('nan')
        cl = sum(r['_c']['error'] < r['cf']['error'] for r in pos)
        de = np.median([r['_c'].get('elast_rms') or np.nan for r in pos]) if pos else float('nan')
        print(f"{name:28s} n={len(rs):4d} pos={len(pos):4d} ({len(pos)/len(rs):.2f}) within={w:4d} | formula med {mp:.3f} vs cf same samples {mc:.3f}, closer {cl} | hybrid med {np.median(hy):.3f} cf {np.median([r['cf']['error'] for r in rs]):.3f} notworse {notworse/len(rs):.2f} | sel new med {np.median([r['_c']['error'] for r in rs]):.3f} old {np.median([r['_o']['error'] for r in rs]):.3f} newcloser {sum(r['_c']['error']<r['_o']['error']-1e-6 for r in rs)} oldcloser {sum(r['_c']['error']>r['_o']['error']+1e-6 for r in rs)} exact new {sum(bool(r['_c'].get('exact')) for r in rs)} old {sum(bool(r['_o'].get('exact')) for r in rs)}")
    for g in 'ABC':
        for dd in (1, 2, 3):
            rep([r for r in D if r['group'] == g and r['d'] == dd], f'P26 {g} d={dd} n500-2000')
    for g in 'ABC':
        rep([r for r in D if r['group'] == g], f'P26 {g} all d')
    for g in ('A', 'B', 'C'):
        for n in (500, 1000, 2000):
            rep([r for r in D if r['group'] == g and r['n'] == n and r['d'] >= 2], f'P26 {g} d>=2 n={n}')
    for pi in sorted({r.get('pi') for r in W}):
        for g in 'ABC':
            rep([r for r in W if r['pi'] == pi and r['group'] == g], f'P27 pi={pi} {g}')
    rep(D, 'P26 design all'); rep([r for r in D if r['group'] in 'AB'], 'P26 in class'); rep(W, 'P27 all')
