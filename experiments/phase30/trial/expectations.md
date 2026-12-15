# Phase 30: the expectations — TRIAL seeds, not evidence

Scored by `experiments/phase30.py --part analysis --trial`. 11 of the 11 samples of the trial have a candidate record.
The rule: `symiv.selection2` with LAMBDA = 50, TAU = 0.1, LEVEL = 0.05.

## C1: MET
- main cells: V2 positives within 0.2 in >= 90%: 4/4 (100%): yes
- groups A and B: V2 positives within 0.2 in >= 95%: 4/4 (100%): yes
- group A: 3 of 3 positive samples within 0.2
- group B: 1 of 1 positive samples within 0.2
- group C: 0 of 0 positive samples within 0.2

## C2: MET
- group C, d >= 2: V2 positive in <= 5%: 0/2 (0%): yes

## C3: MET
- group A, d >= 2, V2 positive: formula closer than the spline in >= 70%: 2/2 (100%): yes
- same samples: median error of the formula 0.025 at most 0.6 x that of the spline 0.055 (= 0.033): yes

## C4: MET
- group A, d >= 2: V2 positive in >= 25%: 2/2 (100%): yes
- group A, d = 1: V2 positive in >= 75%: 1/1 (100%): yes

## C5: MET
- main cells (9 samples): S2 closer than the original selection in 2, farther in 0; closer >= 2 x farther: yes
- group A, d >= 2 (2 samples): median error of S2 0.025 lower than that of the original selection 0.025: yes

## C6: no verdict
- pi = 0.4, group A (1 samples): median error of S2 0.115 lower than that of the original selection 0.202: yes
- pi = 0.4, group B (0 samples): median error of S2 – lower than that of the original selection –: not scored
- pi = 0.6, group A (0 samples): median error of S2 – lower than that of the original selection –: not scored
- pi = 0.6, group B (0 samples): median error of S2 – lower than that of the original selection –: not scored
- weak cells: V2 positives within 0.2 in >= 90%: – no positive verdict: not scored: not scored

## C7: MET
- main cells: R2 no farther than the spline in >= 85%: 8/9 (89%): yes

