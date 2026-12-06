# Phase 13: the squared-error search with its own pick (PySR's default rule), on the runs of Phase 12

748 runs. The pick is `fronts.plain.pick` of `phase12/runs.jsonl`, with the constants PySR fitted by least squares. Errors are RMS(f_hat - f0)/sd(f0) over the sample. "Method" is the squared-error front plus templates, selected by the moment criterion (for two regressors, the front alone).

| Runs | N | Form recovered, own pick | Form recovered, method | Median error, own pick | Median error, method | Median error, sieve | Method closer than own pick | Own pick within 0.2 | Method within 0.2 |
|---|---|---|---|---|---|---|---|---|---|
| All runs with one regressor | 688 | 122 (18%) | 253 (37%) | 0.432 | 0.085 | 0.147 | 667 (97%) | 179 (26%) | 523 (76%) |
| Textbook laws, D1 | 80 | 40 (50%) | 62 (78%) | 0.211 | 0.021 | 0.099 | 79 (99%) | 32 (40%) | 77 (96%) |
| Textbook laws, D2 | 80 | 40 (50%) | 62 (78%) | 0.182 | 0.017 | 0.137 | 70 (88%) | 60 (75%) | 74 (92%) |
| Textbook laws, D3 | 80 | 0 (0%) | 47 (59%) | 0.462 | 0.040 | 0.086 | 80 (100%) | 0 (0%) | 79 (99%) |
| Textbook laws, D5 (weak instrument) | 80 | 20 (25%) | 27 (34%) | 0.734 | 0.502 | 0.429 | 76 (95%) | 0 (0%) | 19 (24%) |
| Held-out laws, D1 | 80 | 20 (25%) | 39 (49%) | 0.327 | 0.067 | 0.106 | 80 (100%) | 20 (25%) | 78 (98%) |
| Random laws, D1 | 144 | 2 (1%) | 14 (10%) | 0.651 | 0.116 | 0.183 | 141 (98%) | 31 (22%) | 100 (69%) |
| Random laws, D9 | 144 | 0 (0%) | 2 (1%) | 0.660 | 0.136 | 0.155 | 141 (98%) | 36 (25%) | 96 (67%) |
| Two regressors | 60 | 32 (53%) | 39 (65%) | 0.203 | 0.040 | 0.159 | 58 (97%) | 28 (47%) | 40 (67%) |
