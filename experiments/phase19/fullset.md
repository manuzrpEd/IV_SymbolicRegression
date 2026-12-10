# Phase 19: the positive verdict at three levels

NOT PRE-SPECIFIED: records already seen; subset and definitions fixed beforehand (docstring of `experiments/phase19_fullset.py`, which wrote this file). 216 runs of 216 in the audit subset, 0 records with an error; the report as coded reproduces the saved diagnostic in 215/216 (100%), and the tables use those. Accuracy: the selected function within 0.2 sd of the law. The diameters are inner values (the true ones are at least as large).

## 1. Positive verdicts that survive each level

| Runs | N | Level 1, representative fits: positive | within 0.2 | of which singleton (selected form alone) | within 0.2 | of which with another form in the set | within 0.2 | Level 2, functions: positive | within 0.2 | of which singleton | within 0.2 | of which with another form | within 0.2 | Level 2, functions and constants: positive | within 0.2 | Sampled whole-set verdict of Phase 13 (saved): positive | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 215 | 125 | 87/125 (70%) | 4 | 0/4 (0%) | 121 | 87/121 (72%) | 73 | 52/73 (71%) | 2 | 0/2 (0%) | 71 | 52/71 (73%) | 39 | 27/39 (69%) | 56 | 39/56 (70%) |
| Cell D8 | 72 | 38 | 29/38 (76%) | 2 | 0/2 (0%) | 36 | 29/36 (81%) | 22 | 16/22 (73%) | 1 | 0/1 (0%) | 21 | 16/21 (76%) | 13 | 9/13 (69%) | 17 | 13/17 (76%) |
| Cell het | 72 | 41 | 24/41 (59%) | 2 | 0/2 (0%) | 39 | 24/39 (62%) | 26 | 18/26 (69%) | 1 | 0/1 (0%) | 25 | 18/25 (72%) | 12 | 8/12 (67%) | 19 | 13/19 (68%) |
| Cell strong | 71 | 46 | 34/46 (74%) | 0 | – | 46 | 34/46 (74%) | 25 | 18/25 (72%) | 0 | – | 25 | 18/25 (72%) | 14 | 10/14 (71%) | 20 | 13/20 (65%) |
| Laws: wave | 48 | 31 | 26/31 (84%) | 1 | 0/1 (0%) | 30 | 26/30 (87%) | 18 | 15/18 (83%) | 1 | 0/1 (0%) | 17 | 15/17 (88%) | 10 | 7/10 (70%) | 13 | 10/13 (77%) |
| Laws: step | 48 | 17 | 10/17 (59%) | 1 | 0/1 (0%) | 16 | 10/16 (62%) | 8 | 5/8 (62%) | 1 | 0/1 (0%) | 7 | 5/7 (71%) | 7 | 4/7 (57%) | 7 | 4/7 (57%) |
| Laws: level | 47 | 26 | 18/26 (69%) | 2 | 0/2 (0%) | 24 | 18/24 (75%) | 7 | 4/7 (57%) | 0 | – | 7 | 4/7 (57%) | 5 | 4/5 (80%) | 7 | 6/7 (86%) |
| Laws: bump | 48 | 36 | 19/36 (53%) | 0 | – | 36 | 19/36 (53%) | 25 | 14/25 (56%) | 0 | – | 25 | 14/25 (56%) | 7 | 3/7 (43%) | 16 | 7/16 (44%) |
| Laws: textbook | 24 | 15 | 14/15 (93%) | 0 | – | 15 | 14/15 (93%) | 15 | 14/15 (93%) | 0 | – | 15 | 14/15 (93%) | 10 | 9/10 (90%) | 13 | 12/13 (92%) |

Of the 125 positive verdicts, level 2 (functions and constants) withdraws 86: the reference constants are not accepted in 3, a constant is at the bound of the cube in 67, the diameter exceeds 0.2 in 51 (a run can have several). The withdrawn verdicts are within 0.2 sd of the law in 60/86 (70%). Diameter over the positive verdicts: median 0.183, 90th percentile 0.328; singletons: median 0.297.

## 2. The optimized diameter against the sampled one of `phase13_fullset.work`

125 positive verdicts have a saved sampled diameter. Optimized over sampled: median 1.06; the optimized one is larger by more than 10% in 53 and smaller by more than 10% in 3 (where it is smaller the optimization missed accepted constants that the sampling found). Verdicts: both positive 38, optimized positive only 1, sampled positive only 18, neither 68. At the bound: optimized 67, sampled 47.

## 3. Flags of the envelope

690 accepted forms in 125 runs. No accepted constants found (the envelope's own minimum is above the critical value): 0. A random start reached an S below the report's minimum: 22 forms in 19 runs. The diameter is flagged numerically uncertain (multistart and continuation disagree, or one start alone reaches it): 122 forms in 73 runs. At the bound of the cube: 139 forms in 67 runs. A random start ended in the accepted set for 434 forms.

Median seconds per run with a positive verdict 83, largest 210; total 3.56 worker-hours.

