# Phase 31: the expectations

Scored by `experiments/phase31.py --part analysis`. 216 of the 216 samples of the design have a candidate record.
The rule: `symiv.selection2` with LAMBDA = 50, TAU = 0.1, LEVEL = 0.05. The cell: heteroskedastic (het = 0.5), n = 1,000.

## H1: MET
- V2 positives within 0.2 in >= 90%: 11/11 (100%): yes
- group A: 11 of 11 positive samples within 0.2
- group B: 0 of 0 positive samples within 0.2
- group C: 0 of 0 positive samples within 0.2

## H2: MET
- group C: V2 positive in <= 5%: 0/72 (0%): yes

## H3: NOT MET
- groups A and B (144 samples): S2 closer than the original selection in 33, farther in 32; farther > closer: no
- group A: S2 closer in 11, farther in 14 of 72
- group B: S2 closer in 22, farther in 18 of 72
- an expected failure of the rule: MET means that S2 lost against the original selection, as expected

## H4: MET
- group A: V2 positive in >= 10%: 11/72 (15%): yes

## H5: MET
- group A: the original selection closer than the spline in >= 70%: 62/72 (86%): yes
- d = 1: 23/24 (96%)
- d = 2: 18/24 (75%)
- d = 3: 21/24 (88%)

