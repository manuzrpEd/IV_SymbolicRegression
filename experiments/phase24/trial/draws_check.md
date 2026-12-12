# Phase 24: the draws of the trial

Written by `experiments/phase24.py --part check`. No search and no estimate: the samples are drawn and compared.

- Derived seeds: 3 of samples, 3 of fresh samples, 9 of searches; all 15 distinct: **True**. Smallest 27429859 (every seed of an earlier experiment is below 2,000,000).
- (x, z) pair: 6 distinct arrays among 6 samples (3 samples and their fresh samples): **True**.
- regressor x: 6 distinct arrays among 6 samples (3 samples and their fresh samples): **True**.
- instrument z: 6 distinct arrays among 6 samples (3 samples and their fresh samples): **True**.
- first-stage shock v: 6 distinct arrays among 6 samples (3 samples and their fresh samples): **True**.
- structural error u: 6 distinct arrays among 6 samples (3 samples and their fresh samples): **True**.
- Largest absolute correlation between the instruments of two samples: 0.060; between their structural errors: 0.028 (3 pairs; samples that shared their draws would give 1; the bound of the check is 6/sqrt(n) = 0.134): **True**.
- Samples per seed index: [1]; seed indices 1990000 to 1990002 (3).
- For comparison, `simulate` with the seed index itself gives the same instrument for two laws: True (the defect that this design removes).
