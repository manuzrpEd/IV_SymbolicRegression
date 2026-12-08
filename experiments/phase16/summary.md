# Phase 16: the amended verdict at a second sample size and with an intermediate instrument

384 runs analysed of 384 in the design (0 records with an error). Written by `experiments/phase16.py --part report`; the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample. The amended verdict is concordant when the report is concordant and the control-function deviation of the selected formula is at most 0.1.

## 1. Laws outside the class

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 288 | 96 | 22/96 (23%) | 70/96 (73%) | 53 | 20/53 (38%) | 50/53 (94%) | 20 | 23 |
| Cell strong8 | 72 | 46 | 13/46 (28%) | 32/46 (70%) | 33 | 13/33 (39%) | 31/33 (94%) | 1 | 12 |
| Cell het8 | 72 | 36 | 9/36 (25%) | 26/36 (72%) | 7 | 7/7 (100%) | 7/7 (100%) | 19 | 10 |
| Cell medium2 | 72 | 2 | 0/2 (0%) | 2/2 (100%) | 2 | 0/2 (0%) | 2/2 (100%) | 0 | 0 |
| Cell medium8 | 72 | 12 | 0/12 (0%) | 10/12 (83%) | 11 | 0/11 (0%) | 10/11 (91%) | 0 | 1 |

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| atanlog | 24 | 9 | 1/9 (11%) | 7/9 (78%) | 4 | 1/4 (25%) | 4/4 (100%) | 3 | 2 |
| fastwave | 24 | 14 | 0/14 (0%) | 13/14 (93%) | 8 | 0/8 (0%) | 7/8 (88%) | 6 | 0 |
| ratiowave | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 0 | – | – | 0 | 2 |
| twokinks | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 1 |
| wave_025a | 24 | 12 | 11/12 (92%) | 12/12 (100%) | 12 | 11/12 (92%) | 12/12 (100%) | 0 | 0 |
| wave_025b | 24 | 13 | 7/13 (54%) | 13/13 (100%) | 11 | 5/11 (45%) | 11/11 (100%) | 2 | 0 |
| wave_050a | 24 | 11 | 3/11 (27%) | 11/11 (100%) | 10 | 3/10 (30%) | 10/10 (100%) | 1 | 0 |
| wave_050b | 24 | 11 | 0/11 (0%) | 11/11 (100%) | 5 | 0/5 (0%) | 5/5 (100%) | 6 | 0 |
| wave_100a | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 0 | – | – | 0 | 2 |
| wave_100b | 24 | 9 | 0/9 (0%) | 1/9 (11%) | 0 | – | – | 1 | 8 |
| wave_150a | 24 | 5 | 0/5 (0%) | 2/5 (40%) | 2 | 0/2 (0%) | 1/2 (50%) | 1 | 2 |
| wave_150b | 24 | 6 | 0/6 (0%) | 0/6 (0%) | 0 | – | – | 0 | 6 |

## 2. The textbook laws

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 96 | 50 | 50/50 (100%) | 50/50 (100%) | 36 | 36/36 (100%) | 36/36 (100%) | 14 | 0 |
| Cell strong8 | 24 | 20 | 20/20 (100%) | 20/20 (100%) | 20 | 20/20 (100%) | 20/20 (100%) | 0 | 0 |
| Cell het8 | 24 | 21 | 21/21 (100%) | 21/21 (100%) | 7 | 7/7 (100%) | 7/7 (100%) | 14 | 0 |
| Cell medium2 | 24 | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 1/1 (100%) | 1/1 (100%) | 0 | 0 |
| Cell medium8 | 24 | 8 | 8/8 (100%) | 8/8 (100%) | 8 | 8/8 (100%) | 8/8 (100%) | 0 | 0 |

## 3. First-stage F and the method against the sieve, laws outside the class

| Cell | N | Median first-stage F | Method closer than sieve | Sign test over runs, p | Median error: method | sieve |
|---|---|---|---|---|---|---|
| All | 288 | 222 | 137/288 (48%) | 0.444 | 0.265 | 0.270 |
| Cell strong8 | 72 | 413 | 23/72 (32%) | 0.00294 | 0.157 | 0.152 |
| Cell het8 | 72 | 413 | 35/72 (49%) | 0.906 | 0.193 | 0.238 |
| Cell medium2 | 72 | 16 | 45/72 (62%) | 0.0444 | 0.338 | 0.461 |
| Cell medium8 | 72 | 36 | 34/72 (47%) | 0.724 | 0.316 | 0.320 |
