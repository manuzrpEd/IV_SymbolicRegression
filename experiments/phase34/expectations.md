# Phase 34: the expectations

Scored by `experiments/phase34.py --part analysis`. Part N: 3240 of the 3240 samples of the design have a record. Part F: 648 of the 648 samples of the design have a candidate record.
The rule under test: R3 of `symiv.extcf` (LEVEL_LM = 0.0001) on the distance rule of `symiv.selection2` (LAMBDA = 50, TAU = 0.1, LEVEL = 0.05). F5 is secondary and about Q4. F6 is a stated shortfall: MET means that the shortfall occurred.

## N1: MET
- Part N, hom: LM2 rejects in <= 6%: 21/648 (3%): yes
- n = 500: 6/216 (3%)
- n = 1,000: 6/216 (3%)
- n = 2,000: 9/216 (4%)

## N2: MET
- Part N, het50, n in (1000, 2000): LM2 rejects in >= 95%: 432/432 (100%): yes
- Part N, het50, n in (1000, 2000): gated closer than the spline in >= 90%: 430/432 (100%): yes
- Part N, het50, n = 500: LM2 rejects in >= 75%: 210/216 (97%): yes
- Part N, het50, all n: median gated 0.143 <= 0.8 x median spline 0.219: yes
- n = 500: LM2 rejects in 210/216 (97%); gated closer than the spline in 194/216 (90%); medians 0.175 against 0.237
- n = 1,000: LM2 rejects in 216/216 (100%); gated closer than the spline in 215/216 (100%); medians 0.134 against 0.215
- n = 2,000: LM2 rejects in 216/216 (100%); gated closer than the spline in 215/216 (100%); medians 0.107 against 0.209

## N3: MET
- Part N, het25, n in (1000, 2000): LM2 rejects in >= 75%: 400/432 (93%): yes
- Part N, het25, n in (1000, 2000): gated closer than the spline in >= 70%: 375/432 (87%): yes
- n = 500: LM2 rejects in 103/216 (48%); gated closer than the spline in 71/216 (33%); medians 0.155 against 0.163
- n = 1,000: LM2 rejects in 186/216 (86%); gated closer than the spline in 163/216 (75%); medians 0.123 against 0.141
- n = 2,000: LM2 rejects in 214/216 (99%); gated closer than the spline in 212/216 (98%); medians 0.098 against 0.133

## N4: MET
- Part N, hom: gated no farther than the spline in >= 94%: 628/648 (97%): yes
- medians: gated 0.103, spline 0.102, x2 in every sample 0.121

## N5: MET
- Part N, even: median gated 0.153 <= 1 x median spline 0.173: yes
- LM2 rejects in 629/648 (97%); gated closer than the spline in 496, farther in 133
- a weak expectation: the margin in the exploration was thin

## N6: MET
- Part N, sign: gated closer than the spline in >= 90%: 648/648 (100%): yes
- LM2 rejects in 648/648 (100%); medians: gated 0.157, spline 0.381

## F1: MET
- Part F, het50: R3 closer than the spline in >= 90%: 211/216 (98%): yes
- group A: 71/72 (99%)
- group B: 69/72 (96%)
- group C: 71/72 (99%)
- LM2 rejects in 214/216 (99%)

## F2: MET
- Part F, het50, group A: median R3 0.090 <= 0.75 x median spline 0.178: yes
- Part F, het50, group A: median spline - median R3 >= 0.5 x (median spline - median original selection 0.090): yes

## F3: MET
- Part F, het50, group C: R3 a formula farther than 0.2 in <= 5%: 0/72 (0%): yes
- Part F, het50, group C: median R3 0.139 <= 1 x median spline 0.200: yes

## F4: MET
- Part F, hom: LM2 rejects in <= 8%: 4/216 (2%): yes
- Part F, hom: median R3 0.102 <= median R2 0.102 + 0.005: yes
- Part F, hom: median R3 0.102 <= median spline 0.098 + 0.02: yes
- R3 closer than the spline in 31, farther in 36; R2 (the rule without the gate): median 0.102, closer in 31, farther in 32

## F5: MET
- Part F, het50, LM2 rejects: formulas reported by Q4 within 0.2 in >= 90%: 35/36 (97%): yes
- SECONDARY: about Q4 (the distance rule on x2 where LM2 rejects), which is recorded and is not the rule under test
- group A: 31 of 31 within 0.2
- group B: 2 of 2 within 0.2
- group C: 2 of 3 within 0.2

## F6: MET
- Part F, het50, group A (72 samples): R3 closer than the original selection in 23, farther in 42; farther >= closer: yes
- A STATED SHORTFALL of the rule: MET means that the shortfall occurred (R3 was farther from the law than the formula P selects at least as often as it was closer); NOT MET means that R3 did better than expected
- medians: R3 0.090, original selection 0.090, spline 0.178

## F7: MET
- Part F, het25, group A: median R3 0.086 <= 1 x median spline 0.106: yes
- LM2 rejects in 66/72 (92%); R3 closer than the spline in 63, farther in 5; median original selection 0.089
- a weak expectation: no sample with formulas at het = 0.25 had been seen when it was written

