# Phase 24: the draws of the design

Written by `experiments/phase24.py --part check`. No search and no estimate: the samples are drawn and compared.

- Derived seeds: 1152 of samples, 1152 of fresh samples, 3456 of searches; all 5760 distinct: **True**. Smallest 10593658 (every seed of an earlier experiment is below 2,000,000).
- (x, z) pair: 2304 distinct arrays among 2304 samples (1152 samples and their fresh samples): **True**.
- regressor x: 2304 distinct arrays among 2304 samples (1152 samples and their fresh samples): **True**.
- instrument z: 2304 distinct arrays among 2304 samples (1152 samples and their fresh samples): **True**.
- first-stage shock v: 2304 distinct arrays among 2304 samples (1152 samples and their fresh samples): **True**.
- structural error u: 2304 distinct arrays among 2304 samples (1152 samples and their fresh samples): **True**.
- Largest absolute correlation between the instruments of two samples: 0.113; between their structural errors: 0.113 (662976 pairs; samples that shared their draws would give 1; the bound of the check is 6/sqrt(n) = 0.134): **True**.
- Samples per seed index: [96]; seed indices 700 to 711 (12).
- For comparison, `simulate` with the seed index itself gives the same instrument for two laws: True (the defect that this design removes).
