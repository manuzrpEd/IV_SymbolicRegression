# Phase 26: the expectations

Scored by `experiments/phase26.py --part expectations` on 1944 samples.

## E1: NOT MET
- P closer than sieve in >= 70%: 322/360 (89%): yes
- P closer than pen in >= 70%: 339/360 (94%): yes
- P closer than kiv in >= 70%: 343/360 (95%): yes
- P closer than rkhs in >= 70%: 277/360 (77%): yes
- P closer than cf in >= 70%: 171/360 (48%): no
- P closer than loglin in >= 70%: 352/360 (98%): yes
- P closer than translog in >= 70%: 335/360 (93%): yes

## E2: NOT MET
- d = 1: median derivative error of P 0.020 below the best NP (cf, 0.050): yes
- d = 2: median derivative error of P 0.182 below half the best NP (cf, 0.157): no
- d = 3: median derivative error of P 0.247 below half the best NP (cf, 0.229): no

## E3: MET
- P's median below every listed baseline in >= 9 of 10 cells: 10 of 10: yes
- d = 2, n = 250: P 0.138; sieve 0.517, pen 0.566, kiv 0.538, rkhs 0.405, cf 0.311, translog 0.486: yes
- d = 2, n = 500: P 0.099; sieve 0.365, pen 0.490, kiv 0.408, rkhs 0.361, cf 0.223, translog 0.564: yes
- d = 2, n = 1,000: P 0.085; sieve 0.364, pen 0.398, kiv 0.352, rkhs 0.342, cf 0.173, translog 0.558: yes
- d = 2, n = 2,000: P 0.084; sieve 0.324, pen 0.378, kiv 0.310, rkhs 0.331, cf 0.118, translog 0.495: yes
- d = 2, n = 4,000: P 0.062; sieve 0.350, pen 0.364, kiv 0.271, rkhs 0.311, cf 0.087, translog 0.556: yes
- d = 3, n = 250: P 0.135; sieve 0.560, pen 0.508, kiv 0.525, rkhs 0.368, cf 0.290, translog 0.523: yes
- d = 3, n = 500: P 0.106; sieve 0.550, pen 0.504, kiv 0.420, rkhs 0.337, cf 0.206, translog 0.542: yes
- d = 3, n = 1,000: P 0.115; sieve 0.393, pen 0.448, kiv 0.385, rkhs 0.316, cf 0.192, translog 0.567: yes
- d = 3, n = 2,000: P 0.074; sieve 0.369, pen 0.390, kiv 0.355, rkhs 0.292, cf 0.149, translog 0.516: yes
- d = 3, n = 4,000: P 0.022; sieve 0.373, pen 0.376, kiv 0.326, rkhs 0.264, cf 0.162, translog 0.529: yes

## E4: NOT MET
- d = 1: median of P at n = 4,000 (0.013) at most half that at n = 250 (0.065): yes
- d = 2: median of P at n = 4,000 (0.037) at most half that at n = 250 (0.190): yes
- d = 3: median of P at n = 4,000 (0.036) at most half that at n = 250 (0.226): yes
- d = 3: median of P at n = 250 (0.226) below the best NP at n = 4,000 (cf, 0.081): no

## E5: NOT MET
- ratio larger at d = 2 than at d = 1: no
- ratio larger at d = 3 than at d = 1: no
- group A, n = 1,000, pooled over d: median of P (0.091) at most that of O (0.067), 108 samples: no
- group B, n = 1,000, pooled over d: median of P (0.117) at most that of O (0.200), 108 samples: yes
- d = 1: best NP cf 0.028, P 0.023, ratio 1.221
- d = 2: best NP cf 0.064, P 0.102, ratio 0.626
- d = 3: best NP cf 0.084, P 0.124, ratio 0.680

## E6: NOT MET
- (a) group B: cf closer than P in >= 60%: 311/540 (58%): no
- (b) group B: P selects the true form in < 25%: 138/648 (21%): yes
- (c) group C, n = 4,000: cf closer than P in >= 75%: 108/108 (100%): yes

## E7: MET
- het, group A: P closer than cf in >= 60%: 90/108 (83%): yes
- het, group A, d >= 2: P closer than sieve in >= 70%: 65/72 (90%): yes
- het, group A, d >= 2: P closer than pen in >= 70%: 71/72 (99%): yes
- het, group A, d >= 2: P closer than kiv in >= 70%: 71/72 (99%): yes
- het, group A, d >= 2: P closer than rkhs in >= 70%: 55/72 (76%): yes

## E8: NOT MET
- (a) positive samples within 0.2 in >= 90%: 469/609 (77%): no
- (b) group A, n = 2,000 and 4,000: P positive in >= 50%: 160/216 (74%): yes
- group A: 305 of 316 positive samples within 0.2
- group B: 119 of 136 positive samples within 0.2
- group C: 45 of 157 positive samples within 0.2

