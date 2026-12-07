# Phase 13: the candidates of four searches pooled

152 one-regressor runs of Phase 12 (the subset of `phase13_reruns.py`). "One search" is the search of Phase 12; "pooled" selects from the fronts of the four executions together, plus the templates, with the refit, the criterion and the report of the method. Written by `experiments/phase13_union.py --report`. Not in the specification of the evaluation.

| Runs | Candidates | N | True form among candidates | Form recovered | Median error | Closer than the sieve | Concordant | within 0.1 | within 0.2 | Rejected |
|---|---|---|---|---|---|---|---|---|---|---|
| All | one search | 152 | 81/152 (53%) | 51/152 (34%) | 0.098 | 107/152 (70%) | 82 | 61/82 (74%) | 79/82 (96%) | 13 |
| All | pooled | 152 | 84/152 (55%) | 49/152 (32%) | 0.105 | 111/152 (73%) | 81 | 60/81 (74%) | 79/81 (98%) | 7 |
| Textbook laws | one search | 64 | 64/64 (100%) | 38/64 (59%) | 0.047 | 48/64 (75%) | 36 | 29/36 (81%) | 35/36 (97%) | 3 |
| Textbook laws | pooled | 64 | 64/64 (100%) | 37/64 (58%) | 0.054 | 49/64 (77%) | 36 | 28/36 (78%) | 35/36 (97%) | 3 |
| Held-out laws | one search | 16 | 12/16 (75%) | 8/16 (50%) | 0.060 | 14/16 (88%) | 11 | 11/11 (100%) | 11/11 (100%) | 0 |
| Held-out laws | pooled | 16 | 15/16 (94%) | 7/16 (44%) | 0.060 | 14/16 (88%) | 11 | 10/11 (91%) | 11/11 (100%) | 0 |
| Random laws | one search | 72 | 5/72 (7%) | 5/72 (7%) | 0.122 | 45/72 (62%) | 35 | 21/35 (60%) | 33/35 (94%) | 10 |
| Random laws | pooled | 72 | 5/72 (7%) | 5/72 (7%) | 0.119 | 48/72 (67%) | 34 | 22/34 (65%) | 33/34 (97%) | 4 |

Median number of candidates: 19 with one search, 42 pooled.

The pooled selection is the selection of one of the four executions in 152/152 (100%) of runs (it is always a candidate of one of them or a template).

Verdict with one search (rows) against the pooled verdict (columns):

| | concordant | discordant | rejected |
|---|---|---|---|
| concordant | 78 | 3 | 1 |
| discordant | 1 | 56 | 0 |
| rejected | 2 | 5 | 6 |

Error of the pooled selection against that of the one search: lower by more than 0.02 in 15 runs, higher by more than 0.02 in 8.

Scoring time of the pooled set: median 55 s per run.

