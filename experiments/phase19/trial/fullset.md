# Phase 19: the positive verdict at three levels

NOT PRE-SPECIFIED: records already seen; subset and definitions fixed beforehand (docstring of `experiments/phase19_fullset.py`, which wrote this file). 4 runs (TRIAL runs of Phase 17), 0 records with an error; the report as coded reproduces the saved diagnostic in 4/4 (100%), and the tables use those. Accuracy: the selected function within 0.2 sd of the law. The diameters are inner values (the true ones are at least as large).

## 1. Positive verdicts that survive each level

| Runs | N | Level 1, representative fits: positive | within 0.2 | of which singleton (selected form alone) | within 0.2 | of which with another form in the set | within 0.2 | Level 2, functions: positive | within 0.2 | of which singleton | within 0.2 | of which with another form | within 0.2 | Level 2, functions and constants: positive | within 0.2 | Sampled whole-set verdict of Phase 13 (saved): positive | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 4 | 4 | 3/4 (75%) | 0 | – | 4 | 3/4 (75%) | 3 | 2/3 (67%) | 0 | – | 3 | 2/3 (67%) | 2 | 1/2 (50%) | 4 | 3/4 (75%) |
| Cell D2 | 4 | 4 | 3/4 (75%) | 0 | – | 4 | 3/4 (75%) | 3 | 2/3 (67%) | 0 | – | 3 | 2/3 (67%) | 2 | 1/2 (50%) | 4 | 3/4 (75%) |
| Laws: bump | 4 | 4 | 3/4 (75%) | 0 | – | 4 | 3/4 (75%) | 3 | 2/3 (67%) | 0 | – | 3 | 2/3 (67%) | 2 | 1/2 (50%) | 4 | 3/4 (75%) |

Of the 4 positive verdicts, level 2 (functions and constants) withdraws 2: the reference constants are not accepted in 0, a constant is at the bound of the cube in 2, the diameter exceeds 0.2 in 1 (a run can have several). The withdrawn verdicts are within 0.2 sd of the law in 2/2 (100%). Diameter over the positive verdicts: median 0.122, 90th percentile 0.184; singletons: median nan.

## 2. The optimized diameter against the sampled one of `phase13_fullset.work`

4 positive verdicts have a saved sampled diameter. Optimized over sampled: median 1.06; the optimized one is larger by more than 10% in 1 and smaller by more than 10% in 0 (where it is smaller the optimization missed accepted constants that the sampling found). Verdicts: both positive 2, optimized positive only 0, sampled positive only 2, neither 0. At the bound: optimized 2, sampled 0.

## 3. Flags of the envelope

28 accepted forms in 4 runs. No accepted constants found (the envelope's own minimum is above the critical value): 0. A random start reached an S below the report's minimum: 2 forms in 1 runs. The diameter is flagged numerically uncertain (multistart and continuation disagree, or one start alone reaches it): 3 forms in 2 runs. At the bound of the cube: 4 forms in 2 runs. A random start ended in the accepted set for 24 forms.

## 4. Functionals over the accepted constants

Among the positive verdicts. Representative: the range over the S-minimizing fits, one per accepted form. All accepted constants: the union over the accepted forms of the envelope's ranges. Width in units of the absolute value of the law's functional.

| Functional | Runs | Law's value inside the representative range | inside the range over all accepted constants | Median width: representative | all accepted constants | Runs with an end at the bound | with an end flagged uncertain |
|---|---|---|---|---|---|---|---|
| f_q25 | 4 | 0/4 (0%) | 1/4 (25%) | 0.048 | 0.216 | 0 | 2 |
| f_q50 | 4 | 2/4 (50%) | 2/4 (50%) | 0.307 | 0.945 | 0 | 3 |
| f_q75 | 4 | 1/4 (25%) | 2/4 (50%) | 0.183 | 0.706 | 0 | 4 |
| slope_q50 | 4 | 0/4 (0%) | 1/4 (25%) | 0.271 | 0.898 | 0 | 3 |
| elasticity_q50 | 4 | 0/4 (0%) | 3/4 (75%) | 1.560 | 3.435 | 0 | 4 |

Median seconds per run with a positive verdict 453, largest 866; total 0.55 worker-hours.

