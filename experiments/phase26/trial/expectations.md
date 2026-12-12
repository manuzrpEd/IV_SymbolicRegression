# Phase 26: the expectations — TRIAL, not evidence

Scored by `experiments/phase26.py --part expectations` on 21 samples.

## E1: MET
- P closer than sieve in >= 70%: 4/4 (100%): yes
- P closer than pen in >= 70%: 4/4 (100%): yes
- P closer than kiv in >= 70%: 4/4 (100%): yes
- P closer than rkhs in >= 70%: 3/4 (75%): yes
- P closer than cf in >= 70%: 3/4 (75%): yes
- P closer than loglin in >= 70%: 4/4 (100%): yes
- P closer than translog in >= 70%: 4/4 (100%): yes

## E2: NOT MET
- d = 1: median derivative error of P 0.008 below the best NP (pen, 0.011): yes
- d = 2: median derivative error of P 0.027 below half the best NP (cf, 0.192): yes
- d = 3: median derivative error of P 0.113 below half the best NP (rkhs, 0.212): no

## E3: no verdict
- P's median below every listed baseline in >= 9 of 10 cells: 4 of 4 (no samples): no
- d = 2, n = 250: P 0.009; sieve 0.556, pen 0.598, kiv 0.529, rkhs 0.281, cf 0.301, translog 0.893: yes
- d = 2, n = 500: no samples
- d = 2, n = 1,000: no samples
- d = 2, n = 2,000: no samples
- d = 2, n = 4,000: P 0.006; sieve 0.258, pen 0.275, kiv 0.385, rkhs 0.173, cf 0.080, translog 0.486: yes
- d = 3, n = 250: P 0.106; sieve 0.653, pen 0.413, kiv 0.467, rkhs 0.260, cf 0.378, translog 0.861: yes
- d = 3, n = 500: no samples
- d = 3, n = 1,000: no samples
- d = 3, n = 2,000: no samples
- d = 3, n = 4,000: P 0.004; sieve 0.520, pen 0.546, kiv 0.344, rkhs 0.183, cf 0.207, translog 0.940: yes

## E4: NOT MET
- d = 1: median of P at n = 4,000 (0.009) at most half that at n = 250 (0.018): yes
- d = 2: median of P at n = 4,000 (0.018) at most half that at n = 250 (0.054): yes
- d = 3: median of P at n = 4,000 (0.011) at most half that at n = 250 (0.125): yes
- d = 3: median of P at n = 250 (0.125) below the best NP at n = 4,000 (rkhs, 0.086): no

## E5: no verdict
- group B, n = 1,000, pooled over d: median of P (0.140) at most that of O (0.156), 3 samples: yes
- ratio larger at d = 2 than at d = 1 (no samples): no
- ratio larger at d = 3 than at d = 1 (no samples): no
- group A, n = 1,000, pooled over d: median of P (–) at most that of O (–), 0 samples (no samples): no
- d = 1: best NP None –, P –, ratio –
- d = 2: best NP None –, P –, ratio –
- d = 3: best NP None –, P –, ratio –

## E6: MET
- (a) group B: cf closer than P in >= 60%: 9/9 (100%): yes
- (b) group B: P selects the true form in < 25%: 0/9 (0%): yes
- (c) group C, n = 4,000: cf closer than P in >= 75%: 3/3 (100%): yes

## E7: no verdict
- het, group A: P closer than cf in >= 60%: – (no samples): no
- het, group A, d >= 2: P closer than sieve in >= 70%: – (no samples): no
- het, group A, d >= 2: P closer than pen in >= 70%: – (no samples): no
- het, group A, d >= 2: P closer than kiv in >= 70%: – (no samples): no
- het, group A, d >= 2: P closer than rkhs in >= 70%: – (no samples): no

## E8: MET
- (a) positive samples within 0.2 in >= 90%: 5/5 (100%): yes
- (b) group A, n = 2,000 and 4,000: P positive in >= 50%: 3/3 (100%): yes
- group A: 4 of 4 positive samples within 0.2
- group B: 1 of 1 positive samples within 0.2
- group C: 0 of 0 positive samples within 0.2

