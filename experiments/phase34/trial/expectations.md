# Phase 34: the expectations — TRIAL seeds, not evidence

Scored by `experiments/phase34.py --part analysis --trial`. Part N: 15 of the 15 samples of the trial have a record. Part F: 6 of the 6 samples of the trial have a candidate record.
The rule under test: R3 of `symiv.extcf` (LEVEL_LM = 0.0001) on the distance rule of `symiv.selection2` (LAMBDA = 50, TAU = 0.1, LEVEL = 0.05). F5 is secondary and about Q4. F6 is a stated shortfall: MET means that the shortfall occurred.

## N1: MET
- Part N, hom: LM2 rejects in <= 6%: 0/3 (0%): yes
- n = 500: 0/1 (0%)
- n = 1,000: 0/1 (0%)
- n = 2,000: 0/1 (0%)

## N2: MET
- Part N, het50, n in (1000, 2000): LM2 rejects in >= 95%: 2/2 (100%): yes
- Part N, het50, n in (1000, 2000): gated closer than the spline in >= 90%: 2/2 (100%): yes
- Part N, het50, n = 500: LM2 rejects in >= 75%: 1/1 (100%): yes
- Part N, het50, all n: median gated 0.123 <= 0.8 x median spline 0.180: yes
- n = 500: LM2 rejects in 1/1 (100%); gated closer than the spline in 1/1 (100%); medians 0.126 against 0.180
- n = 1,000: LM2 rejects in 1/1 (100%); gated closer than the spline in 1/1 (100%); medians 0.058 against 0.142
- n = 2,000: LM2 rejects in 1/1 (100%); gated closer than the spline in 1/1 (100%); medians 0.123 against 0.210

## N3: MET
- Part N, het25, n in (1000, 2000): LM2 rejects in >= 75%: 2/2 (100%): yes
- Part N, het25, n in (1000, 2000): gated closer than the spline in >= 70%: 2/2 (100%): yes
- n = 500: LM2 rejects in 1/1 (100%); gated closer than the spline in 1/1 (100%); medians 0.094 against 0.133
- n = 1,000: LM2 rejects in 1/1 (100%); gated closer than the spline in 1/1 (100%); medians 0.151 against 0.382
- n = 2,000: LM2 rejects in 1/1 (100%); gated closer than the spline in 1/1 (100%); medians 0.070 against 0.077

## N4: MET
- Part N, hom: gated no farther than the spline in >= 94%: 3/3 (100%): yes
- medians: gated 0.045, spline 0.045, x2 in every sample 0.056

## N5: MET
- Part N, even: median gated 0.101 <= 1 x median spline 0.133: yes
- LM2 rejects in 3/3 (100%); gated closer than the spline in 3, farther in 0
- a weak expectation: the margin in the exploration was thin

## N6: MET
- Part N, sign: gated closer than the spline in >= 90%: 3/3 (100%): yes
- LM2 rejects in 3/3 (100%); medians: gated 0.152, spline 0.375

## F1: MET
- Part F, het50: R3 closer than the spline in >= 90%: 2/2 (100%): yes
- group A: 1/1 (100%)
- group B: –
- group C: 1/1 (100%)
- LM2 rejects in 2/2 (100%)

## F2: MET
- Part F, het50, group A: median R3 0.086 <= 0.75 x median spline 0.129: yes
- Part F, het50, group A: median spline - median R3 >= 0.5 x (median spline - median original selection 0.086): yes

## F3: MET
- Part F, het50, group C: R3 a formula farther than 0.2 in <= 5%: 0/1 (0%): yes
- Part F, het50, group C: median R3 0.098 <= 1 x median spline 0.164: yes

## F4: MET
- Part F, hom: LM2 rejects in <= 8%: 0/2 (0%): yes
- Part F, hom: median R3 0.109 <= median R2 0.109 + 0.005: yes
- Part F, hom: median R3 0.109 <= median spline 0.105 + 0.02: yes
- R3 closer than the spline in 0, farther in 1; R2 (the rule without the gate): median 0.109, closer in 0, farther in 1

## F5: no verdict
- Part F, het50, LM2 rejects: formulas reported by Q4 within 0.2 in >= 90%: 1/1 (100%); fewer than 5 such formulas: not scored
- SECONDARY: about Q4 (the distance rule on x2 where LM2 rejects), which is recorded and is not the rule under test
- group A: 1 of 1 within 0.2
- group B: 0 of 0 within 0.2
- group C: 0 of 0 within 0.2

## F6: MET
- Part F, het50, group A (1 samples): R3 closer than the original selection in 0, farther in 0; farther >= closer: yes
- A STATED SHORTFALL of the rule: MET means that the shortfall occurred (R3 was farther from the law than the formula P selects at least as often as it was closer); NOT MET means that R3 did better than expected
- medians: R3 0.086, original selection 0.086, spline 0.129

## F7: NOT MET
- Part F, het25, group A: median R3 0.119 <= 1 x median spline 0.118: no
- LM2 rejects in 1/1 (100%); R3 closer than the spline in 0, farther in 1; median original selection 0.076
- a weak expectation: no sample with formulas at het = 0.25 had been seen when it was written

