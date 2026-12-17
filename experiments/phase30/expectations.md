# Phase 30: the expectations

Scored by `experiments/phase30.py --part analysis`. 792 of the 792 samples of the design have a candidate record.
The rule: `symiv.selection2` with LAMBDA = 50, TAU = 0.1, LEVEL = 0.05.

## C1: MET
- main cells: V2 positives within 0.2 in >= 90%: 168/171 (98%): yes
- groups A and B: V2 positives within 0.2 in >= 95%: 157/158 (99%): yes
- group A: 114 of 114 positive samples within 0.2
- group B: 43 of 44 positive samples within 0.2
- group C: 11 of 13 positive samples within 0.2

## C2: MET
- group C, d >= 2: V2 positive in <= 5%: 0/144 (0%): yes

## C3: MET
- group A, d >= 2, V2 positive: formula closer than the spline in >= 70%: 39/54 (72%): yes
- same samples: median error of the formula 0.037 at most 0.6 x that of the spline 0.064 (= 0.038): yes

## C4: MET
- group A, d >= 2: V2 positive in >= 25%: 54/144 (38%): yes
- group A, d = 1: V2 positive in >= 75%: 60/72 (83%): yes

## C5: MET
- main cells (648 samples): S2 closer than the original selection in 191, farther in 34; closer >= 2 x farther: yes
- group A, d >= 2 (144 samples): median error of S2 0.090 lower than that of the original selection 0.101: yes

## C6: MET
- pi = 0.4, group A (24 samples): median error of S2 0.141 lower than that of the original selection 0.195: yes
- pi = 0.4, group B (24 samples): median error of S2 0.231 lower than that of the original selection 0.386: yes
- pi = 0.6, group A (24 samples): median error of S2 0.130 lower than that of the original selection 0.150: yes
- pi = 0.6, group B (24 samples): median error of S2 0.178 lower than that of the original selection 0.263: yes
- weak cells: V2 positives within 0.2 in >= 90%: 23/23 (100%): yes

## C7: MET
- main cells: R2 no farther than the spline in >= 85%: 578/648 (89%): yes

