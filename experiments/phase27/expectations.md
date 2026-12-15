# Phase 27: the expectations

Scored by `experiments/phase27.py --part expectations` on 432 samples of this phase (the point pi = 1 of Phase 26 is not used).

## W1: NOT MET
- group A, pooled over the four levels: P closer than sieve in >= 70%: 103/144 (72%): yes
- group A, pooled over the four levels: P closer than pen in >= 70%: 99/144 (69%): no
- group A, pooled over the four levels: P closer than kiv in >= 70%: 109/144 (76%): yes
- group A, pooled over the four levels: P closer than rkhs in >= 70%: 98/144 (68%): no
- group A, pooled over the four levels: P closer than cf in >= 70%: 14/144 (10%): no
- group A, pooled over the four levels: P closer than loglin in >= 70%: 113/144 (78%): yes
- group A, pooled over the four levels: P closer than translog in >= 70%: 105/144 (73%): yes
- group A, pi = 0.15: P closer than sieve in >= 60%: 20/36 (56%): no
- group A, pi = 0.15: P closer than pen in >= 60%: 19/36 (53%): no
- group A, pi = 0.15: P closer than kiv in >= 60%: 25/36 (69%): yes
- group A, pi = 0.15: P closer than rkhs in >= 60%: 24/36 (67%): yes
- group A, pi = 0.15: P closer than cf in >= 60%: 5/36 (14%): no

## W2: NOT MET
- pi = 0.15: median derivative error of P 0.608 below half the best NP (cf, 0.457): no
- pi = 0.25: median derivative error of P 0.401 below half the best NP (cf, 0.299): no
- pi = 0.4: median derivative error of P 0.364 below half the best NP (cf, 0.180): no
- pi = 0.6: median derivative error of P 0.305 below half the best NP (cf, 0.158): no

## W3: NOT MET
- pi = 0.15: median elasticity error of P 0.653 below sieve 0.963, pen 1.078, kiv 0.658, rkhs 1.087, cf 0.460, translog 0.893: no
- pi = 0.25: median elasticity error of P 0.149 below sieve 0.911, pen 0.803, kiv 0.591, rkhs 0.873, cf 0.363, translog 0.888: yes
- pi = 0.4: median elasticity error of P 0.150 below sieve 0.536, pen 0.601, kiv 0.545, rkhs 0.657, cf 0.163, translog 0.422: yes
- pi = 0.6: median elasticity error of P 0.146 below sieve 0.415, pen 0.496, kiv 0.501, rkhs 0.403, cf 0.158, translog 0.405: yes

## W4: NOT MET
- (a) median of P at pi = 0.6 (0.174) at most half that at pi = 0.15 (0.505): yes
- (b) ratio best NP / P larger at pi = 0.6 (cf 0.098 / 0.174 = 0.562) than at pi = 0.15 (cf 0.314 / 0.505 = 0.621): no

## W5: MET
- (a) group A: P positive in fewer samples at pi = 0.15 (0/36) than at pi = 0.6 (3/36): yes
- (b) positive samples within 0.2 in >= 90%: 3/3 (100%): yes
- pi = 0.15, group A: 0 positive of 36
- pi = 0.15, group B: 0 positive of 36
- pi = 0.15, group C: 0 positive of 36
- pi = 0.25, group A: 0 positive of 36
- pi = 0.25, group B: 0 positive of 36
- pi = 0.25, group C: 0 positive of 36
- pi = 0.4, group A: 0 positive of 36
- pi = 0.4, group B: 0 positive of 36
- pi = 0.4, group C: 0 positive of 36
- pi = 0.6, group A: 3 positive of 36
- pi = 0.6, group B: 0 positive of 36
- pi = 0.6, group C: 0 positive of 36

## W6: NOT MET
- pi = 0.15, groups B and C: P closer than cf in >= 50%: 14/72 (19%): no

