# Phase 13: a band for the function from the formula confidence set

688 one-regressor runs of Phase 12 (0 errors), method's candidates. Written by `experiments/phase13_formulaband.py --report`.

Band: pointwise envelope over the candidates and the constants that the guarded AR test does not reject at 0.95, on 100 points between the 5th and 95th percentiles of x. The constants are explored by sampling (1200 proposals around the S-minimizer and 2 rounds around the extreme accepted points), so the band is an inner approximation: coverage and width are lower bounds for those of the exact envelope. Half-widths are in standard deviations of the law over the sample.

| Runs | N | Set empty | Band contains the law on the whole grid (of all runs) | of runs with a non-empty set | Mean share of grid points covered | Median mean half-width | Median largest half-width | Median number of forms in the set |
|---|---|---|---|---|---|---|---|---|
| All runs | 688 | 17 | 502/688 (73%) | 502/671 (75%) | 0.92 | 0.214 | 0.351 | 6 |
| A candidate has the true form | 391 | 0 | 364/391 (93%) | 364/391 (93%) | 0.98 | 0.176 | 0.279 | 7 |
| No candidate has the true form | 297 | 17 | 138/297 (46%) | 138/280 (49%) | 0.84 | 0.229 | 0.401 | 4 |
| Textbook laws, strong instruments | 240 | 0 | 221/240 (92%) | 221/240 (92%) | 0.98 | 0.120 | 0.193 | 6 |
| Textbook laws, weak instrument | 80 | 0 | 76/80 (95%) | 76/80 (95%) | 0.99 | 1.671 | 3.388 | 15 |
| Held-out laws | 80 | 0 | 72/80 (90%) | 72/80 (90%) | 0.98 | 0.135 | 0.213 | 6 |
| Random laws | 288 | 17 | 133/288 (46%) | 133/271 (49%) | 0.84 | 0.221 | 0.372 | 4 |
| Reported concordant | 371 | 0 | 302/371 (81%) | 302/371 (81%) | 0.95 | 0.112 | 0.176 | 5 |
| Reported discordant | 248 | 0 | 184/248 (74%) | 184/248 (74%) | 0.93 | 0.438 | 0.631 | 7 |
| Reported rejected | 69 | 17 | 16/69 (23%) | 16/52 (31%) | 0.70 | 0.196 | 0.349 | 3 |

The sieve bands of `phase13_band.py` on the same groups of runs (coverage of the law on the whole grid; median mean half-width), and the joint event that a candidate has the true form and the formula band misses the law:

| Runs | N | Formula band | Sieve band, cross-validated J | Sieve band, J + 2 |
|---|---|---|---|---|
| All runs | 688 | 502/688 (73%); 0.214 | 413/688 (60%); 0.224 | 613/688 (89%); 0.561 |
| A candidate has the true form | 391 | 364/391 (93%); 0.176 | 270/391 (69%); 0.217 | 350/391 (90%); 0.503 |
| No candidate has the true form | 297 | 138/297 (46%); 0.229 | 143/297 (48%); 0.228 | 263/297 (89%); 0.677 |
| Textbook laws, strong instruments | 240 | 221/240 (92%); 0.120 | 170/240 (71%); 0.165 | 210/240 (88%); 0.350 |
| Textbook laws, weak instrument | 80 | 76/80 (95%); 1.671 | 48/80 (60%); 0.660 | 72/80 (90%); 1.515 |
| Held-out laws | 80 | 72/80 (90%); 0.135 | 51/80 (64%); 0.166 | 75/80 (94%); 0.426 |
| Random laws | 288 | 133/288 (46%); 0.221 | 144/288 (50%); 0.247 | 256/288 (89%); 0.683 |
| Reported concordant | 371 | 302/371 (81%); 0.112 | 263/371 (71%); 0.164 | 337/371 (91%); 0.399 |
| Reported discordant | 248 | 184/248 (74%); 0.438 | 124/248 (50%); 0.310 | 222/248 (90%); 0.785 |
| Reported rejected | 69 | 16/69 (23%); 0.196 | 26/69 (38%); 0.377 | 54/69 (78%); 1.036 |

A candidate has the true form and the formula band does not contain the law on the whole grid: 27 of 688 runs (3.9%).

Where the band misses the law, the largest miss on the grid has a median of 0.064 standard deviations. Median seconds per run 10.013.
