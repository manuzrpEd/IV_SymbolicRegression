# Phase 13: form recovery under other weights of the structure term

688 one-regressor runs of Phase 12. Selection made again from the stored candidates at each weight w of the structure term (0.5 is the weight of the method); no refit. Percent of runs in which the selected formula has the form of the law. Written by `experiments/phase13_weight.py`.

**Method (squared-error front and templates).** At w = 0.5 the recount agrees with the stored selection in 688 of 688 runs.

| Runs | N | w = 0 | w = 0.25 | w = 0.5 | w = 1 | w = 2 |
|---|---|---|---|---|---|---|
| Textbook laws, strong instruments | 240 | 189 (79%) | 176 (73%) | 171 (71%) | 157 (65%) | 139 (58%) |
| Textbook laws, weak instrument | 80 | 26 (32%) | 26 (32%) | 27 (34%) | 32 (40%) | 31 (39%) |
| Held-out laws | 80 | 37 (46%) | 40 (50%) | 39 (49%) | 37 (46%) | 36 (45%) |
| Random laws | 288 | 15 (5%) | 15 (5%) | 16 (6%) | 15 (5%) | 11 (4%) |
| All runs with one regressor | 688 | 267 (39%) | 257 (37%) | 253 (37%) | 241 (35%) | 217 (32%) |

**Pool (four sources).** At w = 0.5 the recount agrees with the stored selection in 688 of 688 runs.

| Runs | N | w = 0 | w = 0.25 | w = 0.5 | w = 1 | w = 2 |
|---|---|---|---|---|---|---|
| Textbook laws, strong instruments | 240 | 133 (55%) | 135 (56%) | 133 (55%) | 131 (55%) | 121 (50%) |
| Textbook laws, weak instrument | 80 | 11 (14%) | 19 (24%) | 19 (24%) | 24 (30%) | 22 (28%) |
| Held-out laws | 80 | 22 (28%) | 30 (38%) | 30 (38%) | 30 (38%) | 31 (39%) |
| Random laws | 288 | 50 (17%) | 57 (20%) | 60 (21%) | 62 (22%) | 57 (20%) |
| All runs with one regressor | 688 | 216 (31%) | 241 (35%) | 242 (35%) | 247 (36%) | 231 (34%) |
