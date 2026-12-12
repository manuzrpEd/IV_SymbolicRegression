# Phase 25: the selection step on the pooled candidates — development on trial seeds, not evidence

Written by `experiments/phase25_selection.py --part report` from `phase25/trial/selection.jsonl` (34 trial samples). The rules are defined in the docstring of the script; each is applied to the 30 best candidates of the pool G5b by the paper's score and the candidates with the true form. **Nothing here is a result.**

## 1. The J statistic of the true form with estimated constants

Pilot robust weight, the instruments of `symiv.criteria.multi`. Under the conditions of the theory J is approximately chi-square with K - p degrees of freedom.

| d | n | samples | J above the 95% critical value | median J / (K - p) |
|---|---|---|---|---|
| 1 | 1,000 | 20 | 2 | 1.05 |
| 2 | 1,000 | 14 | 1 | 0.91 |

## 2. What each rule selects: samples in which the pool has the true form

| d | samples | rule | true form selected | median error of the selected | within 0.1 | median error of the best of the compared candidates |
|---|---|---|---|---|---|---|
| 1 | 12 | paper | 4 | 0.099 | 6 | 0.052 |
| 1 | 12 | nostruct | 3 | 0.116 | 5 | 0.052 |
| 1 | 12 | cvJ | 1 | 0.109 | 5 | 0.052 |
| 1 | 12 | cvJ+s | 0 | 0.109 | 5 | 0.052 |
| 2 | 11 | paper | 3 | 0.065 | 8 | 0.038 |
| 2 | 11 | nostruct | 3 | 0.065 | 8 | 0.038 |
| 2 | 11 | cvJ | 1 | 0.124 | 4 | 0.038 |
| 2 | 11 | cvJ+s | 2 | 0.073 | 6 | 0.038 |

## 2. What each rule selects: samples in which it does not

| d | samples | rule | true form selected | median error of the selected | within 0.1 | median error of the best of the compared candidates |
|---|---|---|---|---|---|---|
| 1 | 8 | paper | 0 | 0.171 | 1 | 0.116 |
| 1 | 8 | nostruct | 0 | 0.160 | 2 | 0.116 |
| 1 | 8 | cvJ | 0 | 0.308 | 3 | 0.116 |
| 1 | 8 | cvJ+s | 0 | 0.310 | 2 | 0.116 |
| 2 | 3 | paper | 0 | 0.234 | 0 | 0.133 |
| 2 | 3 | nostruct | 0 | 0.234 | 0 | 0.133 |
| 2 | 3 | cvJ | 0 | 0.133 | 0 | 0.133 |
| 2 | 3 | cvJ+s | 0 | 0.133 | 0 | 0.133 |

## 3. By sample (pool with the true form): J and held-out J of the selected formula and of the best true form

| d | n | cell | law | selected by the paper's rule: J, cvJ, error | best true form: J, cvJ, error | rank of the true form: paper, cvJ |
|---|---|---|---|---|---|---|
| 1 | 1,000 | hom | g01 | 11.1, 69.2, 0.009 | 11.1, 69.2, 0.009 | 1, 6 |
| 1 | 1,000 | hom | g01 | 3.6, 27.5, 0.014 | 3.6, 27.5, 0.014 | 1, 3 |
| 1 | 1,000 | hom | g02 | 17.2, 82.1, 0.447 | 8.3, 107.2, 0.320 | 31, 18 |
| 1 | 1,000 | hom | g03 | 8.9, 285.3, 0.369 | 9.6, 209.9, 0.154 | 31, 14 |
| 1 | 1,000 | hom | g03 | 7.3, 32.7, 0.363 | 6.3, 36.7, 0.035 | 4, 13 |
| 1 | 1,000 | hom | g04 | 9.3, 268.8, 0.034 | 9.3, 268.8, 0.034 | 1, 7 |
| 1 | 1,000 | hom | g04 | 5.7, 44.2, 0.053 | 5.7, 44.2, 0.053 | 1, 4 |
| 1 | 1,000 | hom | g08 | 2.9, 64.9, 0.226 | 2.8, 71.8, 0.258 | 5, 5 |
| 1 | 1,000 | hom | log1p | 7.0, 114.2, 0.065 | 6.9, 221.0, 0.054 | 6, 14 |
| 1 | 1,000 | hom | log1p | 6.6, 41.7, 0.079 | 6.1, 51.6, 0.091 | 19, 1 |
| 1 | 1,000 | hom | shiftpower | 10.4, 134.2, 0.120 | 9.8, 141.8, 0.082 | 13, 2 |
| 1 | 1,000 | hom | shiftpower | 4.3, 200.5, 0.128 | 10.6, 235.3, 0.184 | 26, 16 |
| 2 | 1,000 | hom | h201 | 13.9, 79.4, 0.039 | 13.9, 79.4, 0.039 | 1, 8 |
| 2 | 1,000 | hom | h201 | 12.5, 126.5, 0.037 | 12.5, 126.5, 0.037 | 1, 7 |
| 2 | 1,000 | hom | h203 | 9.6, 65.7, 0.065 | 9.0, 75.9, 0.039 | 22, 19 |
| 2 | 1,000 | hom | h203 | 7.2, 90.8, 0.198 | 6.5, 85.3, 0.106 | 25, 16 |
| 2 | 1,000 | hom | h204 | 19.8, 106.9, 0.019 | 19.8, 111.4, 0.021 | 11, 4 |
| 2 | 1,000 | hom | h204 | 13.2, 55.0, 0.023 | 13.0, 55.9, 0.021 | 7, 8 |
| 2 | 1,000 | hom | leontief | 18.5, 75.7, 0.099 | 8.7, 73.7, 0.122 | 3, 1 |
| 2 | 1,000 | hom | leontief | 7.0, 104.8, 0.110 | 2.9, 106.6, 0.044 | 6, 7 |
| 2 | 1,000 | hom | loglin | 17.8, 71.8, 0.065 | 17.6, 71.7, 0.075 | 18, 4 |
| 2 | 1,000 | hom | satpower | 11.9, 73.3, 0.127 | 31.3, 78.9, 0.021 | 12, 10 |
| 2 | 1,000 | hom | satpower | 11.5, 69.1, 0.055 | 11.5, 69.1, 0.055 | 1, 8 |
