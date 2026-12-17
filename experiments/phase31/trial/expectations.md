# Phase 31: the expectations — TRIAL seeds, not evidence

Scored by `experiments/phase31.py --part analysis --trial`. 6 of the 6 samples of the trial have a candidate record.
The rule: `symiv.selection2` with LAMBDA = 50, TAU = 0.1, LEVEL = 0.05. The cell: heteroskedastic (het = 0.5), n = 1,000.

## H1: no verdict
- V2 positives within 0.2 in >= 90%: 1/1 (100%); fewer than 5 positive verdicts: not scored
- group A: 1 of 1 positive samples within 0.2
- group B: 0 of 0 positive samples within 0.2
- group C: 0 of 0 positive samples within 0.2

## H2: MET
- group C: V2 positive in <= 5%: 0/2 (0%): yes

## H3: NOT MET
- groups A and B (4 samples): S2 closer than the original selection in 1, farther in 0; farther > closer: no
- group A: S2 closer in 0, farther in 0 of 2
- group B: S2 closer in 1, farther in 0 of 2
- an expected failure of the rule: MET means that S2 lost against the original selection, as expected

## H4: MET
- group A: V2 positive in >= 10%: 1/2 (50%): yes

## H5: NOT MET
- group A: the original selection closer than the spline in >= 70%: 1/2 (50%): no
- d = 1: 1/1 (100%)
- d = 2: –
- d = 3: 0/1 (0%)

