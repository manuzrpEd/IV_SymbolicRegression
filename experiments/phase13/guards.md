# Phase 13: the two guards of the S statistic, one at a time

178 runs are concordant with the guards and discordant without them (`phase13/unguarded.jsonl`); 12 of them, every 14th in the order (grid, design, law, seed), are computed here with each guard removed alone. Distance: the largest between the selected function and a fit in the confidence set, in the report's units. Written by `experiments/phase13_guards.py`.

| Run | both removed: verdict | distance | forms in the set | envelope removed: verdict | distance | forms in the set | cap removed: verdict | distance | forms in the set |
|---|---|---|---|---|---|---|---|---|---|
| kink, D1, seed 100 | discordant | 0.23 | 13 | concordant | 0.10 | 7 | discordant | 0.23 | 12 |
| kink, D1, seed 115 | discordant | 0.72 | 13 | concordant | 0.07 | 4 | discordant | 0.22 | 11 |
| power, D1, seed 100 | discordant | 0.42 | 8 | concordant | 0.00 | 4 | concordant | 0.08 | 6 |
| kink, D2, seed 105 | discordant | 0.82 | 8 | concordant | 0.01 | 2 | discordant | 0.02 | 6 |
| kink, D3, seed 104 | discordant | 0.17 | 5 | concordant | 0.17 | 5 | concordant | 0.17 | 5 |
| expsat, D1, seed 110 | discordant | 10.31 | 10 | concordant | 0.18 | 8 | concordant | 0.18 | 8 |
| log1p, D1, seed 105 | discordant | 1286.51 | 13 | concordant | 0.09 | 9 | concordant | 0.20 | 10 |
| shiftpower, D1, seed 108 | discordant | 0.33 | 5 | concordant | 0.06 | 3 | concordant | 0.06 | 3 |
| r02, D1, seed 105 | discordant | 0.33 | 12 | concordant | 0.09 | 7 | discordant | 0.30 | 10 |
| r05, D1, seed 110 | discordant | 3.44 | 8 | concordant | 0.20 | 5 | concordant | 0.20 | 5 |
| r02, D9, seed 100 | discordant | 0.40 | 9 | concordant | 0.00 | 6 | concordant | 0.10 | 8 |
| r04, D9, seed 108 | discordant | 0.34 | 3 | concordant | 0.02 | 2 | concordant | 0.03 | 2 |

With both guards removed the largest distance ranges from 0.17 to 1287. Concordant with the envelope removed alone: 12 of 12; with the cap removed alone: 8 of 12.

