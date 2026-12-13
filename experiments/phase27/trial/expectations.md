# Phase 27: the expectations — TRIAL, not evidence

Scored by `experiments/phase27.py --part expectations` on 2 samples of this phase (the point pi = 1 of Phase 26 is not used).

## W1: NOT MET
- group A, pooled over the four levels: P closer than sieve in >= 70%: 1/1 (100%): yes
- group A, pooled over the four levels: P closer than pen in >= 70%: 1/1 (100%): yes
- group A, pooled over the four levels: P closer than kiv in >= 70%: 1/1 (100%): yes
- group A, pooled over the four levels: P closer than rkhs in >= 70%: 1/1 (100%): yes
- group A, pooled over the four levels: P closer than cf in >= 70%: 0/1 (0%): no
- group A, pooled over the four levels: P closer than loglin in >= 70%: 1/1 (100%): yes
- group A, pooled over the four levels: P closer than translog in >= 70%: 1/1 (100%): yes
- group A, pi = 0.15: P closer than sieve in >= 60%: 1/1 (100%): yes
- group A, pi = 0.15: P closer than pen in >= 60%: 1/1 (100%): yes
- group A, pi = 0.15: P closer than kiv in >= 60%: 1/1 (100%): yes
- group A, pi = 0.15: P closer than rkhs in >= 60%: 1/1 (100%): yes
- group A, pi = 0.15: P closer than cf in >= 60%: 0/1 (0%): no

## W2: no verdict
- pi = 0.15: median derivative error of P 0.276 below half the best NP (cf, 0.227): no
- pi = 0.25: median derivative error of P – below half the best NP (None, –) (no samples): no
- pi = 0.4: median derivative error of P – below half the best NP (None, –) (no samples): no
- pi = 0.6: median derivative error of P – below half the best NP (None, –) (no samples): no

## W3: no verdict
- pi = 0.15: median elasticity error of P 0.104 below sieve 0.724, pen 0.696, kiv 0.297, rkhs 0.495, cf 0.347, translog 0.764: yes
- pi = 0.25: median elasticity error of P – below sieve –, pen –, kiv –, rkhs –, cf –, translog – (no samples): no
- pi = 0.4: median elasticity error of P – below sieve –, pen –, kiv –, rkhs –, cf –, translog – (no samples): no
- pi = 0.6: median elasticity error of P – below sieve –, pen –, kiv –, rkhs –, cf –, translog – (no samples): no

## W4: no verdict
- (a) median of P at pi = 0.6 (–) at most half that at pi = 0.15 (0.214) (no samples): no
- (b) ratio best NP / P larger at pi = 0.6 (None – / – = –) than at pi = 0.15 (cf 0.150 / 0.214 = 0.700) (no samples): no

## W5: no verdict
- (a) group A: P positive in fewer samples at pi = 0.15 (0/1) than at pi = 0.6 (0/0) (no samples): no
- (b) positive samples within 0.2 in >= 90%: – (no samples): no
- pi = 0.15, group A: 0 positive of 1
- pi = 0.15, group B: 0 positive of 0
- pi = 0.15, group C: 0 positive of 0
- pi = 0.25, group A: 0 positive of 0
- pi = 0.25, group B: 0 positive of 0
- pi = 0.25, group C: 0 positive of 0
- pi = 0.4, group A: 0 positive of 0
- pi = 0.4, group B: 0 positive of 0
- pi = 0.4, group C: 0 positive of 0
- pi = 0.6, group A: 0 positive of 0
- pi = 0.6, group B: 0 positive of 0
- pi = 0.6, group C: 0 positive of 1

## W6: no verdict
- pi = 0.15, groups B and C: P closer than cf in >= 50%: – (no samples): no

