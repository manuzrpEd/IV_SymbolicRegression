# The check and the test of the moments at n = 32,000 (DEVELOPMENT, post hoc)

Written by `experiments/phase37_checkn.py`. One sample of n = 32,000 per law of Phase 37 (d = 1, 2) and design. Share of samples rejecting at 5%: the check at the cross-validated spline ("check"), the same with the first stage taken as known ("naive"), Hansen's J of the sieve with the same basis ("moments"), and both at J raised two steps ("u2"). Last column: the check rejects and the moments do not (the pattern of the application).

Samples: 70 of 72; left out, because the outcome overflows: a4 (d = 1, hfs, the outcome is not finite in 3 rows), b5 (d = 2, hfs, the outcome is not finite in 3 rows).

| design | group | d | samples | check | naive | moments | check u2 | moments u2 | check, not moments |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| base | A | 1 | 6 | 0% | 0% | 17% | 0% | 0% | 0% |
| base | A | 2 | 6 | 17% | 0% | 33% | 17% | 0% | 0% |
| base | A | all | 12 | 8% | 0% | 25% | 8% | 0% | 0% |
| base | B | 1 | 6 | 0% | 17% | 0% | 0% | 0% | 0% |
| base | B | 2 | 6 | 0% | 0% | 0% | 0% | 0% | 0% |
| base | B | all | 12 | 0% | 8% | 0% | 0% | 0% | 0% |
| base | C | 1 | 6 | 33% | 33% | 0% | 17% | 0% | 33% |
| base | C | 2 | 6 | 17% | 17% | 17% | 0% | 0% | 0% |
| base | C | all | 12 | 25% | 25% | 8% | 8% | 0% | 17% |
| base | ABC | 1 | 18 | 11% | 17% | 6% | 6% | 0% | 11% |
| base | ABC | 2 | 18 | 11% | 6% | 17% | 6% | 0% | 0% |
| base | ABC | all | 36 | 11% | 11% | 11% | 6% | 0% | 6% |
| hfs | A | 1 | 5 | 100% | 100% | 20% | 100% | 0% | 80% |
| hfs | A | 2 | 6 | 83% | 100% | 0% | 83% | 0% | 83% |
| hfs | A | all | 11 | 91% | 100% | 9% | 91% | 0% | 82% |
| hfs | B | 1 | 6 | 100% | 100% | 17% | 100% | 0% | 83% |
| hfs | B | 2 | 5 | 60% | 100% | 40% | 40% | 20% | 40% |
| hfs | B | all | 11 | 82% | 100% | 27% | 73% | 9% | 64% |
| hfs | C | 1 | 6 | 100% | 100% | 17% | 100% | 17% | 83% |
| hfs | C | 2 | 6 | 100% | 100% | 17% | 100% | 0% | 83% |
| hfs | C | all | 12 | 100% | 100% | 17% | 100% | 8% | 83% |
| hfs | ABC | 1 | 17 | 100% | 100% | 18% | 100% | 6% | 82% |
| hfs | ABC | 2 | 17 | 82% | 100% | 18% | 76% | 6% | 71% |
| hfs | ABC | all | 34 | 91% | 100% | 18% | 88% | 6% | 76% |

K: [32, 48]; tuning (J, q): (1, 2): 1, (4, 2): 2, (6, 0): 4, (6, 1): 1, (6, 2): 5, (8, 0): 38, (8, 1): 2, (8, 2): 17

Compute: 4 minutes, median 3.2 s per sample.

