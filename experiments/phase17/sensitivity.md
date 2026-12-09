# Phase 17: sensitivity of the output to K, w and C

The saved plain fronts of the cells strong and D9 (laws outside the class) scored again with one constant changed at a time. Written by `experiments/phase17_sensitivity.py --part report`; the design is in the docstring of that file.

| Variant | Runs | K | Median error | Within 0.2 | Within 0.1 | Report positive | of which within 0.2 | Amended positive | of which within 0.2 | Selected function within 0.1 of the default's |
|---|---|---|---|---|---|---|---|---|---|---|
| default | 320 | 13 | 0.191 | 171 | 58 | 182 | 121 | 112 | 100 | 320 |
| K = 7 | 320 | 7 | 0.198 | 163 | 60 | 186 | 125 | 112 | 100 | 282 |
| K = 26 | 320 | 26 | 0.186 | 172 | 62 | 163 | 108 | 102 | 90 | 268 |
| w = 0 | 320 | 13 | 0.188 | 176 | 65 | 181 | 121 | 112 | 99 | 280 |
| w = 0.25 | 320 | 13 | 0.188 | 174 | 61 | 182 | 122 | 111 | 99 | 300 |
| w = 1 | 320 | 13 | 0.195 | 167 | 55 | 174 | 113 | 103 | 91 | 300 |
| C = 5 | 320 | 13 | 0.203 | 159 | 60 | 180 | 116 | 108 | 96 | 285 |
| C = 20 | 320 | 13 | 0.188 | 170 | 58 | 190 | 128 | 114 | 101 | 312 |
