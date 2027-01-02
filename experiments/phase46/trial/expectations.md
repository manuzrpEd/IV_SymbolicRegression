# Phase 46: the expectations, scored

From the records in `trial` by `experiments/phase46_expect.py --trial`.

**S1**: not scored (no record). Exact errors, n = 32,000, lack of fit of the three true forms: -, -, -%.

**S2**: not scored (no record). Pair errors: 0.0, 0.0, -%.

**S3**: not scored (no record). Indep errors, additive truth: -, -%; lin errors: 0.0, 0.0%.

**S4**: not scored (no record). LFv at the additive form under exact, indep, pair errors: -, -, 100.0%.

**S5**: not scored (no record). Pair errors, rule hh: 0.0, 0.0, -%; rule gh: 0.0, 0.0, -%; rule hc: 0.0, 0.0, -%.

**S6**: MET. Largest move of the rejection rate by a variant: 0.0 points (translog|16000|exact translog lf_t6).

**S7**: MET. Largest gap: 0.0 points (translog|16000|exact translog: multiplier 0.0, chi-squared 0.0).

**P1**: NOT MET. Of 1 truths at n = 2,000 the procedure with the searches is below the AIC polynomial with cap five in 0 and above it in 0 (cap three on the same records: 0 and 0).

**P2**: not scored (no record). Coverage over the new truths: cap five -, cap three -, I with the searches -.

**P3**: NOT MET. Below the Mallows average with cap five in 0 of 1 truths; above it in 0.

**P4**: not scored (no record). Translog, n = 8,000: - (cap three: -).

**B1**: MET. Fall of coverage from 99 to 399 resamples: I 0.0 points, post-lasso 0.0, AIC polynomial cap three 0.0, cap five 0.0.

**B2**: MET. Coverage of I with 399 resamples: 100.0 [20.7, 100.0]; with 99: 100.0 [20.7, 100.0].

**N1**: NOT MET. n = 4,000: at most the AIC polynomial with cap five in 0 of 1 truths.

**N2**: NOT MET. n = 8,000: in 0 of 1 truths.

**N3**: MET. n = 4,000: above the post-lasso in 0 truths.

**N4**: NOT MET. Coverage of I: 0.0 [0.0, 79.3]; 100.0 [20.7, 100.0].

**R1**: not scored (no record). Translog, n = 8,000: until5 / AIC polynomial -; D / AIC polynomial -.

**R2**: not scored (no record). Translog, n = 8,000: templ / AIC polynomial -; D / AIC polynomial -.

**R3**: not scored (no record). 

**V1**: NOT MET. With the searches / AIC polynomial by benchmark: rbf - (no search -); translog - (no search -); pli3 - (no search -); sr - (no search -).

**T1**: not scored (no record). 

**T2**: not scored (no record). 

## Checks

- size_same: 100.0 [93.6, 100.0] of 56
- poly_same_as_phase44: - of 0
- b399_first99_same_as_phase44: - of 0
