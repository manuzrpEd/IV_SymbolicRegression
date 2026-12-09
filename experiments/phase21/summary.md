# Phase 21: a re-analysis of the records of the five evaluations

NOT PRE-SPECIFIED. Computed after the results of the five evaluations had been read, from their records (`experiments/phase21_reanalysis.py`; the conventions are in the docstring of that file).

Evaluation 1 is Phase 12 (the runs with one regressor), 2 is Phase 14, 3 is Phase 15, 4 is Phase 16, 5 is Phase 17 (without its second searches). Errors are RMS(f_hat - f0)/sd(f0) over the sample; "within t" is an error of at most t. Runs read: evaluation 1: 688, evaluation 2: 708, evaluation 3: 512, evaluation 4: 384, evaluation 5: 1260. Records of part `metrics`: 3552; of part `tplreport`: 3552.

## 1. The positive verdict as a selective procedure: coverage and risk

For each group of runs: how often a positive verdict is given (coverage); among the positive verdicts, the share within 0.2 and within 0.1, pooled over runs; the mean over laws of each law's share within 0.2, over the laws with at least one positive verdict (the number of such laws and of laws with none is given; laws with none do not enter the mean); among the runs within 0.2, the share with no positive verdict (accurate, verdict withheld); and the share of all runs with a positive verdict that is within 0.2. "Report" is the report alone, "amended" the report with the control-function check at 0.10. The amended rows of Evaluations 1 and 2 are marked *development*: the check and its threshold were chosen on those runs (`phase15/exploration.jsonl`), so they are not a test.

### 1.1 By class of law

| Evaluation | Runs | Verdict | N | Laws | Positive (coverage) | Positive within 0.2 (pooled) | Wilson 95%, runs independent | within 0.1 | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with every positive verdict within 0.2 | with none within 0.2 | Runs within 0.2 | of which no positive verdict | All runs: positive and within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | report | 320 | 4 | 184/320 (58%) | 179/184 (97%) | 94% to 99% | 157/184 (85%) | 4 of 4 | 96.6% | 2 | 0 | 249/320 (78%) | 70/249 (28%) | 179/320 (56%) |
| 1 | textbook laws | amended (development) | 320 | 4 | 179/320 (56%) | 177/179 (99%) | 96% to 100% | 157/179 (88%) | 4 of 4 | 98.8% | 3 | 0 | 249/320 (78%) | 72/249 (29%) | 177/320 (55%) |
| 1 | held-out laws | report | 80 | 4 | 50/80 (62%) | 50/50 (100%) | 93% to 100% | 50/50 (100%) | 4 of 4 | 100.0% | 4 | 0 | 78/80 (98%) | 28/78 (36%) | 50/80 (62%) |
| 1 | held-out laws | amended (development) | 80 | 4 | 50/80 (62%) | 50/50 (100%) | 93% to 100% | 50/50 (100%) | 4 of 4 | 100.0% | 4 | 0 | 78/80 (98%) | 28/78 (36%) | 50/80 (62%) |
| 1 | random laws of the grammar (12) | report | 288 | 12 | 137/288 (48%) | 123/137 (90%) | 84% to 94% | 85/137 (62%) | 11 of 12 | 74.0% | 5 | 2 | 196/288 (68%) | 73/196 (37%) | 123/288 (43%) |
| 1 | random laws of the grammar (12) | amended (development) | 288 | 12 | 119/288 (41%) | 116/119 (97%) | 93% to 99% | 85/119 (71%) | 9 of 12 | 97.8% | 7 | 0 | 196/288 (68%) | 80/196 (41%) | 116/288 (40%) |
| 2 | laws outside the class, n = 2,000 | report | 440 | 11 | 200/440 (45%) | 161/200 (80%) | 74% to 85% | 82/200 (41%) | 11 of 11 | 72.0% | 6 | 0 | 258/440 (59%) | 97/258 (38%) | 161/440 (37%) |
| 2 | laws outside the class, n = 2,000 | amended (development) | 440 | 11 | 113/440 (26%) | 111/113 (98%) | 94% to 100% | 65/113 (58%) | 9 of 11 | 95.6% | 8 | 0 | 258/440 (59%) | 147/258 (57%) | 111/440 (25%) |
| 2 | laws outside the class, n = 8,000 | report | 88 | 11 | 48/88 (55%) | 46/48 (96%) | 86% to 99% | 29/48 (60%) | 11 of 11 | 90.9% | 10 | 1 | 70/88 (80%) | 24/70 (34%) | 46/88 (52%) |
| 2 | laws outside the class, n = 8,000 | amended (development) | 88 | 11 | 42/88 (48%) | 42/42 (100%) | 92% to 100% | 29/42 (69%) | 9 of 11 | 100.0% | 9 | 0 | 70/88 (80%) | 28/70 (40%) | 42/88 (48%) |
| 2 | new random laws of the grammar (30) | report | 180 | 30 | 57/180 (32%) | 51/57 (89%) | 79% to 95% | 33/57 (58%) | 18 of 30 | 80.8% | 12 | 2 | 100/180 (56%) | 49/100 (49%) | 51/180 (28%) |
| 2 | new random laws of the grammar (30) | amended (development) | 180 | 30 | 51/180 (28%) | 48/51 (94%) | 84% to 98% | 33/51 (65%) | 15 of 30 | 88.3% | 12 | 1 | 100/180 (56%) | 52/100 (52%) | 48/180 (27%) |
| 3 | textbook laws | report | 128 | 4 | 78/128 (61%) | 77/78 (99%) | 93% to 100% | 73/78 (94%) | 3 of 4 | 98.1% | 2 | 0 | 118/128 (92%) | 41/118 (35%) | 77/128 (60%) |
| 3 | textbook laws | amended | 128 | 4 | 67/128 (52%) | 67/67 (100%) | 95% to 100% | 65/67 (97%) | 3 of 4 | 100.0% | 3 | 0 | 118/128 (92%) | 51/118 (43%) | 67/128 (52%) |
| 3 | laws outside the class | report | 384 | 12 | 201/384 (52%) | 155/201 (77%) | 71% to 82% | 47/201 (23%) | 10 of 12 | 60.8% | 5 | 3 | 189/384 (49%) | 34/189 (18%) | 155/384 (40%) |
| 3 | laws outside the class | amended | 384 | 12 | 101/384 (26%) | 98/101 (97%) | 92% to 99% | 35/101 (35%) | 8 of 12 | 75.0% | 6 | 2 | 189/384 (49%) | 91/189 (48%) | 98/384 (26%) |
| 4 | textbook laws | report | 96 | 4 | 50/96 (52%) | 50/50 (100%) | 93% to 100% | 50/50 (100%) | 4 of 4 | 100.0% | 4 | 0 | 76/96 (79%) | 26/76 (34%) | 50/96 (52%) |
| 4 | textbook laws | amended | 96 | 4 | 36/96 (38%) | 36/36 (100%) | 90% to 100% | 36/36 (100%) | 4 of 4 | 100.0% | 4 | 0 | 76/96 (79%) | 40/76 (53%) | 36/96 (38%) |
| 4 | laws outside the class | report | 288 | 12 | 96/288 (33%) | 70/96 (73%) | 63% to 81% | 22/96 (23%) | 12 of 12 | 51.8% | 4 | 4 | 119/288 (41%) | 49/119 (41%) | 70/288 (24%) |
| 4 | laws outside the class | amended | 288 | 12 | 53/288 (18%) | 50/53 (94%) | 85% to 98% | 20/53 (38%) | 8 of 12 | 79.7% | 5 | 1 | 119/288 (41%) | 69/119 (58%) | 50/288 (17%) |
| 5 | textbook laws | report | 140 | 4 | 88/140 (63%) | 83/88 (94%) | 87% to 98% | 82/88 (93%) | 4 of 4 | 93.1% | 3 | 0 | 128/140 (91%) | 45/128 (35%) | 83/140 (59%) |
| 5 | textbook laws | amended | 140 | 4 | 81/140 (58%) | 78/81 (96%) | 90% to 99% | 78/81 (96%) | 4 of 4 | 95.0% | 3 | 0 | 128/140 (91%) | 50/128 (39%) | 78/140 (56%) |
| 5 | laws outside the class | report | 1120 | 32 | 637/1120 (57%) | 420/637 (66%) | 62% to 70% | 178/637 (28%) | 32 of 32 | 55.5% | 9 | 4 | 566/1120 (51%) | 146/566 (26%) | 420/1120 (38%) |
| 5 | laws outside the class | amended | 1120 | 32 | 347/1120 (31%) | 301/347 (87%) | 83% to 90% | 147/347 (42%) | 29 of 32 | 71.7% | 15 | 5 | 566/1120 (51%) | 265/566 (47%) | 301/1120 (27%) |

- Evaluation 1, random laws of the grammar (12), report: laws with no positive verdict (1): r03.
- Evaluation 1, random laws of the grammar (12), amended (development): laws with no positive verdict (3): r03, r08, r10.
- Evaluation 2, laws outside the class, n = 2,000, amended (development): laws with no positive verdict (2): smooth_100a, wave.
- Evaluation 2, laws outside the class, n = 8,000, amended (development): laws with no positive verdict (2): smooth_100a, wave.
- Evaluation 2, new random laws of the grammar (30), report: laws with no positive verdict (12): q02, q07, q12, q14, q16, q19, q20, q21, q26, q27, q29, q30.
- Evaluation 2, new random laws of the grammar (30), amended (development): laws with no positive verdict (15): q02, q03, q07, q08, q12, q14, q16, q18, q19, q20, q21, q26, q27, q29, q30.
- Evaluation 3, textbook laws, report: laws with no positive verdict (1): saturation.
- Evaluation 3, textbook laws, amended: laws with no positive verdict (1): saturation.
- Evaluation 3, laws outside the class, report: laws with no positive verdict (2): ratiowave, twokinks.
- Evaluation 3, laws outside the class, amended: laws with no positive verdict (4): ratiowave, twokinks, wave_100b, wave_150b.
- Evaluation 4, laws outside the class, amended: laws with no positive verdict (4): ratiowave, wave_100a, wave_100b, wave_150b.
- Evaluation 5, laws outside the class, amended: laws with no positive verdict (3): p17_step_5, p17_step_6, p17_wave_150a.

### 1.2 By cell

| Evaluation | Runs, cell | Verdict | N | Laws | Positive (coverage) | Positive within 0.2 (pooled) | Wilson 95%, runs independent | within 0.1 | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with every positive verdict within 0.2 | with none within 0.2 | Runs within 0.2 | of which no positive verdict | All runs: positive and within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws; D1 | report | 80 | 4 | 57/80 (71%) | 55/57 (96%) | 88% to 99% | 52/57 (91%) | 3 of 4 | 96.3% | 2 | 0 | 77/80 (96%) | 22/77 (29%) | 55/80 (69%) |
| 1 | textbook laws; D1 | amended (development) | 80 | 4 | 53/80 (66%) | 53/53 (100%) | 93% to 100% | 52/53 (98%) | 3 of 4 | 100.0% | 3 | 0 | 77/80 (96%) | 24/77 (31%) | 53/80 (66%) |
| 1 | textbook laws; D2 | report | 80 | 4 | 50/80 (62%) | 48/50 (96%) | 87% to 99% | 48/50 (96%) | 4 of 4 | 72.5% | 2 | 1 | 74/80 (92%) | 26/74 (35%) | 48/80 (60%) |
| 1 | textbook laws; D2 | amended (development) | 80 | 4 | 49/80 (61%) | 48/49 (98%) | 89% to 100% | 48/49 (98%) | 3 of 4 | 96.7% | 2 | 0 | 74/80 (92%) | 26/74 (35%) | 48/80 (60%) |
| 1 | textbook laws; D3 | report | 80 | 4 | 77/80 (96%) | 76/77 (99%) | 93% to 100% | 57/77 (74%) | 4 of 4 | 98.6% | 3 | 0 | 79/80 (99%) | 3/79 (4%) | 76/80 (95%) |
| 1 | textbook laws; D3 | amended (development) | 80 | 4 | 77/80 (96%) | 76/77 (99%) | 93% to 100% | 57/77 (74%) | 4 of 4 | 98.6% | 3 | 0 | 79/80 (99%) | 3/79 (4%) | 76/80 (95%) |
| 1 | textbook laws; D5 | report | 80 | 4 | 0/80 (0%) | – | – | – | 0 of 4 | – | 0 | 0 | 19/80 (24%) | 19/19 (100%) | 0/80 (0%) |
| 1 | textbook laws; D5 | amended (development) | 80 | 4 | 0/80 (0%) | – | – | – | 0 of 4 | – | 0 | 0 | 19/80 (24%) | 19/19 (100%) | 0/80 (0%) |
| 1 | held-out laws; D1 | report | 80 | 4 | 50/80 (62%) | 50/50 (100%) | 93% to 100% | 50/50 (100%) | 4 of 4 | 100.0% | 4 | 0 | 78/80 (98%) | 28/78 (36%) | 50/80 (62%) |
| 1 | held-out laws; D1 | amended (development) | 80 | 4 | 50/80 (62%) | 50/50 (100%) | 93% to 100% | 50/50 (100%) | 4 of 4 | 100.0% | 4 | 0 | 78/80 (98%) | 28/78 (36%) | 50/80 (62%) |
| 1 | random laws of the grammar (12); D1 | report | 144 | 12 | 68/144 (47%) | 63/68 (93%) | 84% to 97% | 50/68 (74%) | 9 of 12 | 84.2% | 6 | 1 | 100/144 (69%) | 37/100 (37%) | 63/144 (44%) |
| 1 | random laws of the grammar (12); D1 | amended (development) | 144 | 12 | 62/144 (43%) | 61/62 (98%) | 91% to 100% | 50/62 (81%) | 8 of 12 | 97.5% | 7 | 0 | 100/144 (69%) | 39/100 (39%) | 61/144 (42%) |
| 1 | random laws of the grammar (12); D9 | report | 144 | 12 | 69/144 (48%) | 60/69 (87%) | 77% to 93% | 35/69 (51%) | 11 of 12 | 74.3% | 6 | 2 | 96/144 (67%) | 36/96 (38%) | 60/144 (42%) |
| 1 | random laws of the grammar (12); D9 | amended (development) | 144 | 12 | 57/144 (40%) | 55/57 (96%) | 88% to 99% | 35/57 (61%) | 9 of 12 | 96.8% | 8 | 0 | 96/144 (67%) | 41/96 (43%) | 55/144 (38%) |
| 2 | laws outside the class, n = 2,000; medium | report | 110 | 11 | 4/110 (4%) | 3/4 (75%) | 30% to 95% | 1/4 (25%) | 3 of 11 | 66.7% | 2 | 1 | 39/110 (35%) | 36/39 (92%) | 3/110 (3%) |
| 2 | laws outside the class, n = 2,000; medium | amended (development) | 110 | 11 | 3/110 (3%) | 3/3 (100%) | 44% to 100% | 1/3 (33%) | 2 of 11 | 100.0% | 2 | 0 | 39/110 (35%) | 36/39 (92%) | 3/110 (3%) |
| 2 | laws outside the class, n = 2,000; het | report | 110 | 11 | 61/110 (55%) | 44/61 (72%) | 60% to 82% | 21/61 (34%) | 11 of 11 | 69.2% | 7 | 2 | 71/110 (65%) | 27/71 (38%) | 44/110 (40%) |
| 2 | laws outside the class, n = 2,000; het | amended (development) | 110 | 11 | 11/110 (10%) | 9/11 (82%) | 52% to 95% | 4/11 (36%) | 5 of 11 | 90.0% | 4 | 0 | 71/110 (65%) | 62/71 (87%) | 9/110 (8%) |
| 2 | laws outside the class, n = 2,000; strong | report | 110 | 11 | 62/110 (56%) | 53/62 (85%) | 75% to 92% | 28/62 (45%) | 10 of 11 | 76.7% | 7 | 2 | 74/110 (67%) | 21/74 (28%) | 53/110 (48%) |
| 2 | laws outside the class, n = 2,000; strong | amended (development) | 110 | 11 | 47/110 (43%) | 47/47 (100%) | 92% to 100% | 28/47 (60%) | 7 of 11 | 100.0% | 7 | 0 | 74/110 (67%) | 27/74 (36%) | 47/110 (43%) |
| 2 | laws outside the class, n = 2,000; D9 | report | 110 | 11 | 73/110 (66%) | 61/73 (84%) | 73% to 90% | 32/73 (44%) | 11 of 11 | 75.8% | 6 | 1 | 74/110 (67%) | 13/74 (18%) | 61/110 (55%) |
| 2 | laws outside the class, n = 2,000; D9 | amended (development) | 110 | 11 | 52/110 (47%) | 52/52 (100%) | 93% to 100% | 32/52 (62%) | 9 of 11 | 100.0% | 9 | 0 | 74/110 (67%) | 22/74 (30%) | 52/110 (47%) |
| 2 | laws outside the class, n = 8,000; strong, n = 8,000 | report | 88 | 11 | 48/88 (55%) | 46/48 (96%) | 86% to 99% | 29/48 (60%) | 11 of 11 | 90.9% | 10 | 1 | 70/88 (80%) | 24/70 (34%) | 46/88 (52%) |
| 2 | laws outside the class, n = 8,000; strong, n = 8,000 | amended (development) | 88 | 11 | 42/88 (48%) | 42/42 (100%) | 92% to 100% | 29/42 (69%) | 9 of 11 | 100.0% | 9 | 0 | 70/88 (80%) | 28/70 (40%) | 42/88 (48%) |
| 2 | new random laws of the grammar (30); strong | report | 180 | 30 | 57/180 (32%) | 51/57 (89%) | 79% to 95% | 33/57 (58%) | 18 of 30 | 80.8% | 12 | 2 | 100/180 (56%) | 49/100 (49%) | 51/180 (28%) |
| 2 | new random laws of the grammar (30); strong | amended (development) | 180 | 30 | 51/180 (28%) | 48/51 (94%) | 84% to 98% | 33/51 (65%) | 15 of 30 | 88.3% | 12 | 1 | 100/180 (56%) | 52/100 (52%) | 48/180 (27%) |
| 3 | textbook laws; strong | report | 32 | 4 | 20/32 (62%) | 20/20 (100%) | 84% to 100% | 18/20 (90%) | 3 of 4 | 100.0% | 3 | 0 | 29/32 (91%) | 9/29 (31%) | 20/32 (62%) |
| 3 | textbook laws; strong | amended | 32 | 4 | 19/32 (59%) | 19/19 (100%) | 83% to 100% | 18/19 (95%) | 3 of 4 | 100.0% | 3 | 0 | 29/32 (91%) | 10/29 (34%) | 19/32 (59%) |
| 3 | textbook laws; D2 | report | 32 | 4 | 21/32 (66%) | 21/21 (100%) | 85% to 100% | 21/21 (100%) | 3 of 4 | 100.0% | 3 | 0 | 32/32 (100%) | 11/32 (34%) | 21/32 (66%) |
| 3 | textbook laws; D2 | amended | 32 | 4 | 21/32 (66%) | 21/21 (100%) | 85% to 100% | 21/21 (100%) | 3 of 4 | 100.0% | 3 | 0 | 32/32 (100%) | 11/32 (34%) | 21/32 (66%) |
| 3 | textbook laws; D9 | report | 32 | 4 | 17/32 (53%) | 17/17 (100%) | 82% to 100% | 17/17 (100%) | 3 of 4 | 100.0% | 3 | 0 | 29/32 (91%) | 12/29 (41%) | 17/32 (53%) |
| 3 | textbook laws; D9 | amended | 32 | 4 | 17/32 (53%) | 17/17 (100%) | 82% to 100% | 17/17 (100%) | 3 of 4 | 100.0% | 3 | 0 | 29/32 (91%) | 12/29 (41%) | 17/32 (53%) |
| 3 | textbook laws; het | report | 32 | 4 | 20/32 (62%) | 19/20 (95%) | 76% to 99% | 17/20 (85%) | 3 of 4 | 91.7% | 2 | 0 | 28/32 (88%) | 9/28 (32%) | 19/32 (59%) |
| 3 | textbook laws; het | amended | 32 | 4 | 10/32 (31%) | 10/10 (100%) | 72% to 100% | 9/10 (90%) | 3 of 4 | 100.0% | 3 | 0 | 28/32 (88%) | 18/28 (64%) | 10/32 (31%) |
| 3 | laws outside the class; strong | report | 96 | 12 | 51/96 (53%) | 41/51 (80%) | 68% to 89% | 15/51 (29%) | 10 of 12 | 60.0% | 6 | 4 | 48/96 (50%) | 7/48 (15%) | 41/96 (43%) |
| 3 | laws outside the class; strong | amended | 96 | 12 | 38/96 (40%) | 38/38 (100%) | 91% to 100% | 15/38 (39%) | 6 of 12 | 100.0% | 6 | 0 | 48/96 (50%) | 10/48 (21%) | 38/96 (40%) |
| 3 | laws outside the class; D9 | report | 96 | 12 | 51/96 (53%) | 41/51 (80%) | 68% to 89% | 13/51 (25%) | 9 of 12 | 66.7% | 6 | 3 | 49/96 (51%) | 8/49 (16%) | 41/96 (43%) |
| 3 | laws outside the class; D9 | amended | 96 | 12 | 38/96 (40%) | 37/38 (97%) | 87% to 100% | 13/38 (34%) | 7 of 12 | 85.7% | 6 | 1 | 49/96 (51%) | 12/49 (24%) | 37/96 (39%) |
| 3 | laws outside the class; het | report | 96 | 12 | 41/96 (43%) | 33/41 (80%) | 66% to 90% | 12/41 (29%) | 8 of 12 | 62.5% | 5 | 3 | 42/96 (44%) | 9/42 (21%) | 33/96 (34%) |
| 3 | laws outside the class; het | amended | 96 | 12 | 7/96 (7%) | 7/7 (100%) | 65% to 100% | 6/7 (86%) | 2 of 12 | 100.0% | 2 | 0 | 42/96 (44%) | 35/42 (83%) | 7/96 (7%) |
| 3 | laws outside the class; D2 | report | 96 | 12 | 58/96 (60%) | 40/58 (69%) | 56% to 79% | 7/58 (12%) | 10 of 12 | 62.0% | 6 | 3 | 50/96 (52%) | 10/50 (20%) | 40/96 (42%) |
| 3 | laws outside the class; D2 | amended | 96 | 12 | 18/96 (19%) | 16/18 (89%) | 67% to 97% | 1/18 (6%) | 5 of 12 | 80.0% | 4 | 1 | 50/96 (52%) | 34/50 (68%) | 16/96 (17%) |
| 4 | textbook laws; strong8 | report | 24 | 4 | 20/24 (83%) | 20/20 (100%) | 84% to 100% | 20/20 (100%) | 4 of 4 | 100.0% | 4 | 0 | 24/24 (100%) | 4/24 (17%) | 20/24 (83%) |
| 4 | textbook laws; strong8 | amended | 24 | 4 | 20/24 (83%) | 20/20 (100%) | 84% to 100% | 20/20 (100%) | 4 of 4 | 100.0% | 4 | 0 | 24/24 (100%) | 4/24 (17%) | 20/24 (83%) |
| 4 | textbook laws; medium2 | report | 24 | 4 | 1/24 (4%) | 1/1 (100%) | 21% to 100% | 1/1 (100%) | 1 of 4 | 100.0% | 1 | 0 | 12/24 (50%) | 11/12 (92%) | 1/24 (4%) |
| 4 | textbook laws; medium2 | amended | 24 | 4 | 1/24 (4%) | 1/1 (100%) | 21% to 100% | 1/1 (100%) | 1 of 4 | 100.0% | 1 | 0 | 12/24 (50%) | 11/12 (92%) | 1/24 (4%) |
| 4 | textbook laws; het8 | report | 24 | 4 | 21/24 (88%) | 21/21 (100%) | 85% to 100% | 21/21 (100%) | 4 of 4 | 100.0% | 4 | 0 | 23/24 (96%) | 2/23 (9%) | 21/24 (88%) |
| 4 | textbook laws; het8 | amended | 24 | 4 | 7/24 (29%) | 7/7 (100%) | 65% to 100% | 7/7 (100%) | 2 of 4 | 100.0% | 2 | 0 | 23/24 (96%) | 16/23 (70%) | 7/24 (29%) |
| 4 | textbook laws; medium8 | report | 24 | 4 | 8/24 (33%) | 8/8 (100%) | 68% to 100% | 8/8 (100%) | 2 of 4 | 100.0% | 2 | 0 | 17/24 (71%) | 9/17 (53%) | 8/24 (33%) |
| 4 | textbook laws; medium8 | amended | 24 | 4 | 8/24 (33%) | 8/8 (100%) | 68% to 100% | 8/8 (100%) | 2 of 4 | 100.0% | 2 | 0 | 17/24 (71%) | 9/17 (53%) | 8/24 (33%) |
| 4 | laws outside the class; medium2 | report | 72 | 12 | 2/72 (3%) | 2/2 (100%) | 34% to 100% | 0/2 (0%) | 2 of 12 | 100.0% | 2 | 0 | 20/72 (28%) | 18/20 (90%) | 2/72 (3%) |
| 4 | laws outside the class; medium2 | amended | 72 | 12 | 2/72 (3%) | 2/2 (100%) | 34% to 100% | 0/2 (0%) | 2 of 12 | 100.0% | 2 | 0 | 20/72 (28%) | 18/20 (90%) | 2/72 (3%) |
| 4 | laws outside the class; strong8 | report | 72 | 12 | 46/72 (64%) | 32/46 (70%) | 55% to 81% | 13/46 (28%) | 11 of 12 | 57.6% | 6 | 4 | 38/72 (53%) | 6/38 (16%) | 32/72 (44%) |
| 4 | laws outside the class; strong8 | amended | 72 | 12 | 33/72 (46%) | 31/33 (94%) | 80% to 98% | 13/33 (39%) | 8 of 12 | 81.2% | 6 | 1 | 38/72 (53%) | 7/38 (18%) | 31/72 (43%) |
| 4 | laws outside the class; het8 | report | 72 | 12 | 36/72 (50%) | 26/36 (72%) | 56% to 84% | 9/36 (25%) | 12 of 12 | 54.2% | 5 | 4 | 36/72 (50%) | 10/36 (28%) | 26/72 (36%) |
| 4 | laws outside the class; het8 | amended | 72 | 12 | 7/72 (10%) | 7/7 (100%) | 65% to 100% | 7/7 (100%) | 2 of 12 | 100.0% | 2 | 0 | 36/72 (50%) | 29/36 (81%) | 7/72 (10%) |
| 4 | laws outside the class; medium8 | report | 72 | 12 | 12/72 (17%) | 10/12 (83%) | 55% to 95% | 0/12 (0%) | 5 of 12 | 70.0% | 3 | 1 | 25/72 (35%) | 15/25 (60%) | 10/72 (14%) |
| 4 | laws outside the class; medium8 | amended | 72 | 12 | 11/72 (15%) | 10/11 (91%) | 62% to 98% | 0/11 (0%) | 4 of 12 | 87.5% | 3 | 0 | 25/72 (35%) | 15/25 (60%) | 10/72 (14%) |
| 5 | textbook laws; strong | report | 20 | 4 | 14/20 (70%) | 12/14 (86%) | 60% to 96% | 12/14 (86%) | 3 of 4 | 83.3% | 2 | 0 | 18/20 (90%) | 6/18 (33%) | 12/20 (60%) |
| 5 | textbook laws; strong | amended | 20 | 4 | 14/20 (70%) | 12/14 (86%) | 60% to 96% | 12/14 (86%) | 3 of 4 | 83.3% | 2 | 0 | 18/20 (90%) | 6/18 (33%) | 12/20 (60%) |
| 5 | textbook laws; D9 | report | 20 | 4 | 14/20 (70%) | 13/14 (93%) | 69% to 99% | 13/14 (93%) | 3 of 4 | 91.7% | 2 | 0 | 19/20 (95%) | 6/19 (32%) | 13/20 (65%) |
| 5 | textbook laws; D9 | amended | 20 | 4 | 14/20 (70%) | 13/14 (93%) | 69% to 99% | 13/14 (93%) | 3 of 4 | 91.7% | 2 | 0 | 19/20 (95%) | 6/19 (32%) | 13/20 (65%) |
| 5 | textbook laws; D7 | report | 20 | 4 | 10/20 (50%) | 10/10 (100%) | 72% to 100% | 10/10 (100%) | 2 of 4 | 100.0% | 2 | 0 | 14/20 (70%) | 4/14 (29%) | 10/20 (50%) |
| 5 | textbook laws; D7 | amended | 20 | 4 | 10/20 (50%) | 10/10 (100%) | 72% to 100% | 10/10 (100%) | 2 of 4 | 100.0% | 2 | 0 | 14/20 (70%) | 4/14 (29%) | 10/20 (50%) |
| 5 | textbook laws; D8 | report | 20 | 4 | 9/20 (45%) | 9/9 (100%) | 70% to 100% | 9/9 (100%) | 2 of 4 | 100.0% | 2 | 0 | 20/20 (100%) | 11/20 (55%) | 9/20 (45%) |
| 5 | textbook laws; D8 | amended | 20 | 4 | 9/20 (45%) | 9/9 (100%) | 70% to 100% | 9/9 (100%) | 2 of 4 | 100.0% | 2 | 0 | 20/20 (100%) | 11/20 (55%) | 9/20 (45%) |
| 5 | textbook laws; het | report | 20 | 4 | 13/20 (65%) | 11/13 (85%) | 58% to 96% | 10/13 (77%) | 3 of 4 | 77.8% | 2 | 0 | 17/20 (85%) | 6/17 (35%) | 11/20 (55%) |
| 5 | textbook laws; het | amended | 20 | 4 | 6/20 (30%) | 6/6 (100%) | 61% to 100% | 6/6 (100%) | 2 of 4 | 100.0% | 2 | 0 | 17/20 (85%) | 11/17 (65%) | 6/20 (30%) |
| 5 | textbook laws; D2 | report | 20 | 4 | 12/20 (60%) | 12/12 (100%) | 76% to 100% | 12/12 (100%) | 3 of 4 | 100.0% | 3 | 0 | 20/20 (100%) | 8/20 (40%) | 12/20 (60%) |
| 5 | textbook laws; D2 | amended | 20 | 4 | 12/20 (60%) | 12/12 (100%) | 76% to 100% | 12/12 (100%) | 3 of 4 | 100.0% | 3 | 0 | 20/20 (100%) | 8/20 (40%) | 12/20 (60%) |
| 5 | textbook laws; strong8 | report | 20 | 4 | 16/20 (80%) | 16/16 (100%) | 81% to 100% | 16/16 (100%) | 4 of 4 | 100.0% | 4 | 0 | 20/20 (100%) | 4/20 (20%) | 16/20 (80%) |
| 5 | textbook laws; strong8 | amended | 20 | 4 | 16/20 (80%) | 16/16 (100%) | 81% to 100% | 16/16 (100%) | 4 of 4 | 100.0% | 4 | 0 | 20/20 (100%) | 4/20 (20%) | 16/20 (80%) |
| 5 | laws outside the class; D7 | report | 160 | 32 | 57/160 (36%) | 34/57 (60%) | 47% to 71% | 13/57 (23%) | 22 of 32 | 43.9% | 9 | 12 | 57/160 (36%) | 23/57 (40%) | 34/160 (21%) |
| 5 | laws outside the class; D7 | amended | 160 | 32 | 39/160 (24%) | 30/39 (77%) | 62% to 87% | 13/39 (33%) | 15 of 32 | 60.0% | 9 | 6 | 57/160 (36%) | 27/57 (47%) | 30/160 (19%) |
| 5 | laws outside the class; D8 | report | 160 | 32 | 96/160 (60%) | 64/96 (67%) | 57% to 75% | 26/96 (27%) | 28 of 32 | 54.3% | 13 | 10 | 75/160 (47%) | 11/75 (15%) | 64/160 (40%) |
| 5 | laws outside the class; D8 | amended | 160 | 32 | 74/160 (46%) | 60/74 (81%) | 71% to 88% | 26/74 (35%) | 22 of 32 | 72.3% | 14 | 4 | 75/160 (47%) | 15/75 (20%) | 60/160 (38%) |
| 5 | laws outside the class; strong | report | 160 | 32 | 95/160 (59%) | 68/95 (72%) | 62% to 80% | 27/95 (28%) | 26 of 32 | 62.9% | 14 | 8 | 88/160 (55%) | 20/88 (23%) | 68/160 (42%) |
| 5 | laws outside the class; strong | amended | 160 | 32 | 64/160 (40%) | 58/64 (91%) | 81% to 96% | 27/64 (42%) | 18 of 32 | 88.9% | 16 | 2 | 88/160 (55%) | 30/88 (34%) | 58/160 (36%) |
| 5 | laws outside the class; het | report | 160 | 32 | 94/160 (59%) | 57/94 (61%) | 51% to 70% | 20/94 (21%) | 29 of 32 | 52.6% | 13 | 11 | 79/160 (49%) | 22/79 (28%) | 57/160 (36%) |
| 5 | laws outside the class; het | amended | 160 | 32 | 13/160 (8%) | 12/13 (92%) | 67% to 99% | 6/13 (46%) | 4 of 32 | 75.0% | 3 | 1 | 79/160 (49%) | 67/79 (85%) | 12/160 (8%) |
| 5 | laws outside the class; D9 | report | 160 | 32 | 87/160 (54%) | 53/87 (61%) | 50% to 71% | 24/87 (28%) | 29 of 32 | 54.6% | 14 | 12 | 83/160 (52%) | 30/83 (36%) | 53/160 (33%) |
| 5 | laws outside the class; D9 | amended | 160 | 32 | 48/160 (30%) | 42/48 (88%) | 75% to 94% | 23/48 (48%) | 16 of 32 | 87.5% | 14 | 2 | 83/160 (52%) | 41/83 (49%) | 42/160 (26%) |
| 5 | laws outside the class; D2 | report | 160 | 32 | 107/160 (67%) | 69/107 (64%) | 55% to 73% | 31/107 (29%) | 32 of 32 | 57.2% | 15 | 11 | 92/160 (58%) | 23/92 (25%) | 69/160 (43%) |
| 5 | laws outside the class; D2 | amended | 160 | 32 | 34/160 (21%) | 33/34 (97%) | 85% to 99% | 15/34 (44%) | 13 of 32 | 92.3% | 12 | 1 | 92/160 (58%) | 59/92 (64%) | 33/160 (21%) |
| 5 | laws outside the class; strong8 | report | 160 | 32 | 101/160 (63%) | 75/101 (74%) | 65% to 82% | 37/101 (37%) | 28 of 32 | 65.8% | 16 | 8 | 92/160 (58%) | 17/92 (18%) | 75/160 (47%) |
| 5 | laws outside the class; strong8 | amended | 160 | 32 | 75/160 (47%) | 66/75 (88%) | 79% to 94% | 37/75 (49%) | 23 of 32 | 82.6% | 19 | 4 | 92/160 (58%) | 26/92 (28%) | 66/160 (41%) |

### 1.3 By law

In `phase21/bylaw.md`, section 1: for every law of every evaluation, the runs, the positive verdicts of the report and of the amended verdict with those within 0.1 and 0.2, and the runs within 0.2 whatever the verdict.

## 2. Intervals that resample laws

For each headline comparison: the count, the Wilson 95% interval that treats runs as independent, and the 2.5th to 97.5th percentiles over 2,000 resamples of the laws with replacement (seed 20261221; all runs of a drawn law are taken together). With fewer than 15 laws the interval by law rests on too few units to be informative; it is printed and marked, and the values by law are in `phase21/bylaw.md`, section 2. The laws of an evaluation were not drawn from one population (the textbook laws and the laws fixed by hand were chosen, the others drawn from families), so the interval by law describes the spread across the laws used, not a population of laws.

| Evaluation | Comparison | Count | Runs independent | Laws | Laws resampled | Note |
|---|---|---|---|---|---|---|
| 1 | formula closer than the sieve, all one-regressor runs | 505/688 (73.4%) | 70% to 77% | 20 | 64% to 81% |  |
| 1 | formula closer than the sieve, textbook laws | 263/320 (82.2%) | 78% to 86% | 4 | 74% to 91% | 4 laws: not informative |
| 1 | formula closer than the sieve, held-out laws | 63/80 (78.8%) | 69% to 86% | 4 | 55% to 96% | 4 laws: not informative |
| 1 | formula closer than the sieve, random laws of the grammar (12) | 179/288 (62.2%) | 56% to 68% | 12 | 48% to 75% | 12 laws: not informative |
| 1 | form recovered | 253/688 (36.8%) | 33% to 40% | 20 | 15% to 55% |  |
| 1 | report positive: within 0.1 | 292/371 (78.7%) | 74% to 83% | 20 | 63% to 91% |  |
| 1 | report positive: within 0.2 | 352/371 (94.9%) | 92% to 97% | 20 | 90% to 98% |  |
| 2 | formula closer than the sieve, laws outside the class, n = 2,000 | 254/440 (57.7%) | 53% to 62% | 11 | 46% to 70% | 11 laws: not informative |
| 2 | formula closer than the penalized sieve, same runs | 264/440 (60.0%) | 55% to 64% | 11 | 44% to 74% | 11 laws: not informative |
| 2 | report positive: within 0.1 | 82/200 (41.0%) | 34% to 48% | 11 | 13% to 68% | 11 laws: not informative |
| 2 | report positive: within 0.2 | 161/200 (80.5%) | 74% to 85% | 11 | 58% to 96% | 11 laws: not informative |
| 3 | report positive: within 0.2, laws outside the class | 155/201 (77.1%) | 71% to 82% | 12 | 44% to 96% | 12 laws: not informative |
| 3 | amended positive: within 0.2 | 98/101 (97.0%) | 92% to 99% | 12 | 87% to 100% | 12 laws: not informative |
| 3 | amended positive: within 0.2, mean over laws (P2 of Phase 17) | mean over 8 laws: 75.0% | – | 12 | 38% to 100% | 12 laws: not informative |
| 3 | amended positive verdict given | 101/384 (26.3%) | 22% to 31% | 12 | 11% to 42% | 12 laws: not informative |
| 3 | right positive verdicts of the report that the check keeps | 98/155 (63.2%) | 55% to 70% | 12 | 49% to 80% | 12 laws: not informative |
| 3 | formula closer than the sieve | 181/384 (47.1%) | 42% to 52% | 12 | 34% to 63% | 12 laws: not informative |
| 4 | report positive: within 0.2, laws outside the class | 70/96 (72.9%) | 63% to 81% | 12 | 46% to 90% | 12 laws: not informative |
| 4 | amended positive: within 0.2 | 50/53 (94.3%) | 85% to 98% | 12 | 83% to 100% | 12 laws: not informative |
| 4 | amended positive: within 0.2, mean over laws (P2 of Phase 17) | mean over 8 laws: 79.7% | – | 12 | 55% to 100% | 12 laws: not informative |
| 4 | amended positive verdict given | 53/288 (18.4%) | 14% to 23% | 12 | 8% to 30% | 12 laws: not informative |
| 4 | right positive verdicts of the report that the check keeps | 50/70 (71.4%) | 60% to 81% | 12 | 51% to 87% | 12 laws: not informative |
| 4 | formula closer than the sieve | 137/288 (47.6%) | 42% to 53% | 12 | 35% to 64% | 12 laws: not informative |
| 5 | report positive: within 0.2, laws outside the class | 420/637 (65.9%) | 62% to 70% | 32 | 49% to 80% |  |
| 5 | amended positive: within 0.2 | 301/347 (86.7%) | 83% to 90% | 32 | 72% to 96% |  |
| 5 | amended positive: within 0.2, mean over laws (P2 of Phase 17) | mean over 29 laws: 71.7% | – | 32 | 57% to 86% |  |
| 5 | amended positive verdict given | 347/1120 (31.0%) | 28% to 34% | 32 | 22% to 41% |  |
| 5 | right positive verdicts of the report that the check keeps | 301/420 (71.7%) | 67% to 76% | 32 | 63% to 79% |  |
| 5 | formula closer than the penalized sieve, n = 2,000 | 442/960 (46.0%) | 43% to 49% | 32 | 38% to 54% |  |
| 5 | formula closer than the control-function spline, n = 2,000 | 185/960 (19.3%) | 17% to 22% | 32 | 15% to 23% |  |
| 5 | formula closer than the cross-validated sieve, n = 2,000 | 463/960 (48.2%) | 45% to 51% | 32 | 42% to 54% |  |
| 5 | formula closer than the kernel IV, n = 2,000 | 797/960 (83.0%) | 81% to 85% | 32 | 76% to 90% |  |
| 5 | formula closer than the penalized sieve, n = 8,000 | 53/160 (33.1%) | 26% to 41% | 32 | 24% to 42% |  |
| 5 | formula closer than the control-function spline, n = 8,000 | 2/160 (1.2%) | 0% to 4% | 32 | 0% to 3% |  |
| 5 | formula closer than the cross-validated sieve, n = 8,000 | 46/160 (28.8%) | 22% to 36% | 32 | 19% to 38% |  |
| 5 | formula closer than the kernel IV, n = 8,000 | 122/160 (76.2%) | 69% to 82% | 32 | 65% to 87% |  |
| 5 | formula closer than the penalized sieve, n = 2,000, the condition holds | 291/640 (45.5%) | 42% to 49% | 32 | 37% to 54% |  |
| 5 | formula closer than the control-function spline, n = 2,000, the condition holds | 5/640 (0.8%) | 0% to 2% | 32 | 0% to 2% |  |
| 5 | formula closer than the cross-validated sieve, n = 2,000, the condition holds | 331/640 (51.7%) | 48% to 56% | 32 | 45% to 58% |  |
| 5 | formula closer than the kernel IV, n = 2,000, the condition holds | 542/640 (84.7%) | 82% to 87% | 32 | 77% to 92% |  |
| 5 | formula closer than the penalized sieve, n = 2,000, the condition fails | 151/320 (47.2%) | 42% to 53% | 32 | 38% to 56% |  |
| 5 | formula closer than the control-function spline, n = 2,000, the condition fails | 180/320 (56.2%) | 51% to 62% | 32 | 45% to 67% |  |
| 5 | formula closer than the cross-validated sieve, n = 2,000, the condition fails | 132/320 (41.2%) | 36% to 47% | 32 | 34% to 48% |  |
| 5 | formula closer than the kernel IV, n = 2,000, the condition fails | 255/320 (79.7%) | 75% to 84% | 32 | 72% to 87% |  |
| 1 | method closer than templates alone (by more than 1e-9), textbook laws | 47/320 (14.7%) | 11% to 19% | 4 | 11% to 21% | 4 laws: not informative |
| 1 | templates alone closer than the method, textbook laws | 45/320 (14.1%) | 11% to 18% | 4 | 7% to 22% | 4 laws: not informative |
| 1 | method closer than templates alone (by more than 1e-9), held-out laws | 49/80 (61.2%) | 50% to 71% | 4 | 27% to 95% | 4 laws: not informative |
| 1 | templates alone closer than the method, held-out laws | 18/80 (22.5%) | 15% to 33% | 4 | 1% to 61% | 4 laws: not informative |
| 1 | method closer than templates alone (by more than 1e-9), random laws of the grammar (12) | 178/288 (61.8%) | 56% to 67% | 12 | 42% to 80% | 12 laws: not informative |
| 1 | templates alone closer than the method, random laws of the grammar (12) | 35/288 (12.2%) | 9% to 16% | 12 | 5% to 21% | 12 laws: not informative |
| 2 | method closer than templates alone (by more than 1e-9), laws outside the class, n = 2,000 | 247/440 (56.1%) | 51% to 61% | 11 | 40% to 70% | 11 laws: not informative |
| 2 | templates alone closer than the method, laws outside the class, n = 2,000 | 92/440 (20.9%) | 17% to 25% | 11 | 12% to 29% | 11 laws: not informative |
| 2 | method closer than templates alone (by more than 1e-9), laws outside the class, n = 8,000 | 59/88 (67.0%) | 57% to 76% | 11 | 51% to 83% | 11 laws: not informative |
| 2 | templates alone closer than the method, laws outside the class, n = 8,000 | 17/88 (19.3%) | 12% to 29% | 11 | 6% to 36% | 11 laws: not informative |
| 2 | method closer than templates alone (by more than 1e-9), new random laws of the grammar (30) | 63/180 (35.0%) | 28% to 42% | 30 | 22% to 49% |  |
| 2 | templates alone closer than the method, new random laws of the grammar (30) | 24/180 (13.3%) | 9% to 19% | 30 | 8% to 19% |  |
| 3 | method closer than templates alone (by more than 1e-9), textbook laws | 5/128 (3.9%) | 2% to 9% | 4 | 2% to 6% | 4 laws: not informative |
| 3 | templates alone closer than the method, textbook laws | 17/128 (13.3%) | 8% to 20% | 4 | 0% to 30% | 4 laws: not informative |
| 3 | method closer than templates alone (by more than 1e-9), laws outside the class | 210/384 (54.7%) | 50% to 60% | 12 | 34% to 74% | 12 laws: not informative |
| 3 | templates alone closer than the method, laws outside the class | 50/384 (13.0%) | 10% to 17% | 12 | 4% to 24% | 12 laws: not informative |
| 4 | method closer than templates alone (by more than 1e-9), textbook laws | 8/96 (8.3%) | 4% to 16% | 4 | 2% to 17% | 4 laws: not informative |
| 4 | templates alone closer than the method, textbook laws | 7/96 (7.3%) | 4% to 14% | 4 | 2% to 14% | 4 laws: not informative |
| 4 | method closer than templates alone (by more than 1e-9), laws outside the class | 139/288 (48.3%) | 43% to 54% | 12 | 31% to 66% | 12 laws: not informative |
| 4 | templates alone closer than the method, laws outside the class | 62/288 (21.5%) | 17% to 27% | 12 | 10% to 35% | 12 laws: not informative |
| 5 | method closer than templates alone (by more than 1e-9), textbook laws | 9/140 (6.4%) | 3% to 12% | 4 | 1% to 11% | 4 laws: not informative |
| 5 | templates alone closer than the method, textbook laws | 10/140 (7.1%) | 4% to 13% | 4 | 1% to 18% | 4 laws: not informative |
| 5 | method closer than templates alone (by more than 1e-9), laws outside the class | 598/1120 (53.4%) | 50% to 56% | 32 | 42% to 64% |  |
| 5 | templates alone closer than the method, laws outside the class | 231/1120 (20.6%) | 18% to 23% | 32 | 13% to 30% |  |

## 3. The eleven templates alone as an estimator

Templates alone is candidate set (b) of the records: the eleven templates refitted by GMM with the pilot weight and one selected by the same criterion, in the same call that scored the method's candidates, so the two selections share the sample, the weight and the starting values. "Method closer" and "templates closer" need a difference of more than 1e-9 in the error; otherwise the two selections are the same function ("same"). "Selected from the search" counts the runs in which the method's selected candidate was proposed by the search and not by the template list (the record's `sets`); a formula of the search can still have the form of a template, which the next column counts where part `metrics` has been run (the canonical form of the selected formula is one of the eleven template forms).

### 3.1 Error over the sample (from the records of the evaluations)

| Evaluation | Runs | N | Selected from the search | Method closer | Templates closer | Same | Laws: method closer in a majority of runs | templates closer in a majority | Median error: method | templates | 90th percentile: method | templates | Within 0.2: method | templates | Within 0.1: method | templates | Closer than the sieve: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | 320 | 178/320 (56%) | 47/320 (15%) | 45/320 (14%) | 228 | 0 of 4 | 0 of 4 | 0.052 | 0.041 | 0.521 | 0.546 | 249/320 (78%) | 246/320 (77%) | 190/320 (59%) | 190/320 (59%) | 263/320 (82%) | 265/320 (83%) |
| 1 | held-out laws | 80 | 67/80 (84%) | 49/80 (61%) | 18/80 (22%) | 13 | 2 of 4 | 1 of 4 | 0.067 | 0.128 | 0.133 | 0.546 | 78/80 (98%) | 56/80 (70%) | 61/80 (76%) | 18/80 (22%) | 63/80 (79%) | 31/80 (39%) |
| 1 | random laws of the grammar (12) | 288 | 213/288 (74%) | 178/288 (62%) | 35/288 (12%) | 75 | 7 of 12 | 0 of 12 | 0.124 | 0.325 | 0.477 | 0.589 | 196/288 (68%) | 119/288 (41%) | 119/288 (41%) | 36/288 (12%) | 179/288 (62%) | 89/288 (31%) |
| 2 | laws outside the class, n = 2,000 | 440 | 364/440 (83%) | 247/440 (56%) | 92/440 (21%) | 101 | 7 of 11 | 0 of 11 | 0.174 | 0.240 | 0.339 | 0.590 | 258/440 (59%) | 189/440 (43%) | 122/440 (28%) | 112/440 (25%) | 254/440 (58%) | 197/440 (45%) |
| 2 | laws outside the class, n = 8,000 | 88 | 79/88 (90%) | 59/88 (67%) | 17/88 (19%) | 12 | 7 of 11 | 3 of 11 | 0.121 | 0.234 | 0.239 | 0.549 | 70/88 (80%) | 40/88 (45%) | 37/88 (42%) | 25/88 (28%) | 41/88 (47%) | 17/88 (19%) |
| 2 | new random laws of the grammar (30) | 180 | 92/180 (51%) | 63/180 (35%) | 24/180 (13%) | 93 | 9 of 30 | 0 of 30 | 0.176 | 0.244 | 0.531 | 0.739 | 100/180 (56%) | 74/180 (41%) | 48/180 (27%) | 27/180 (15%) | 119/180 (66%) | 86/180 (48%) |
| 3 | textbook laws | 128 | 65/128 (51%) | 5/128 (4%) | 17/128 (13%) | 106 | 0 of 4 | 0 of 4 | 0.021 | 0.020 | 0.190 | 0.185 | 118/128 (92%) | 122/128 (95%) | 107/128 (84%) | 111/128 (87%) | 120/128 (94%) | 120/128 (94%) |
| 3 | laws outside the class | 384 | 274/384 (71%) | 210/384 (55%) | 50/384 (13%) | 124 | 7 of 12 | 1 of 12 | 0.242 | 0.313 | 0.454 | 0.526 | 189/384 (49%) | 160/384 (42%) | 55/384 (14%) | 39/384 (10%) | 181/384 (47%) | 134/384 (35%) |
| 4 | textbook laws | 96 | 54/96 (56%) | 8/96 (8%) | 7/96 (7%) | 81 | 0 of 4 | 0 of 4 | 0.028 | 0.026 | 0.282 | 0.311 | 76/96 (79%) | 79/96 (82%) | 68/96 (71%) | 71/96 (74%) | 85/96 (89%) | 84/96 (88%) |
| 4 | laws outside the class | 288 | 225/288 (78%) | 139/288 (48%) | 62/288 (22%) | 87 | 6 of 12 | 2 of 12 | 0.265 | 0.327 | 0.607 | 0.621 | 119/288 (41%) | 99/288 (34%) | 28/288 (10%) | 17/288 (6%) | 137/288 (48%) | 115/288 (40%) |
| 5 | textbook laws | 140 | 73/140 (52%) | 9/140 (6%) | 10/140 (7%) | 121 | 0 of 4 | 0 of 4 | 0.016 | 0.016 | 0.192 | 0.192 | 128/140 (91%) | 128/140 (91%) | 124/140 (89%) | 124/140 (89%) | 130/140 (93%) | 131/140 (94%) |
| 5 | laws outside the class | 1120 | 906/1120 (81%) | 598/1120 (53%) | 231/1120 (21%) | 291 | 18 of 32 | 5 of 32 | 0.197 | 0.264 | 0.623 | 0.907 | 566/1120 (51%) | 420/1120 (38%) | 209/1120 (19%) | 145/1120 (13%) | 509/1120 (45%) | 295/1120 (26%) |

By cell:

| Evaluation | Runs, cell | N | Selected from the search | Method closer | Templates closer | Same | Median error: method | templates | Within 0.2: method | templates | Closer than the sieve: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws; D1 | 80 | 39/80 (49%) | 6/80 (8%) | 2/80 (2%) | 72 | 0.021 | 0.021 | 77/80 (96%) | 76/80 (95%) | 68/80 (85%) | 68/80 (85%) |
| 1 | textbook laws; D2 | 80 | 49/80 (61%) | 7/80 (9%) | 10/80 (12%) | 63 | 0.017 | 0.015 | 74/80 (92%) | 71/80 (89%) | 72/80 (90%) | 72/80 (90%) |
| 1 | textbook laws; D3 | 80 | 24/80 (30%) | 1/80 (1%) | 11/80 (14%) | 68 | 0.040 | 0.032 | 79/80 (99%) | 79/80 (99%) | 65/80 (81%) | 67/80 (84%) |
| 1 | textbook laws; D5 | 80 | 66/80 (82%) | 33/80 (41%) | 22/80 (28%) | 25 | 0.502 | 0.472 | 19/80 (24%) | 20/80 (25%) | 58/80 (72%) | 58/80 (72%) |
| 1 | held-out laws; D1 | 80 | 67/80 (84%) | 49/80 (61%) | 18/80 (22%) | 13 | 0.067 | 0.128 | 78/80 (98%) | 56/80 (70%) | 63/80 (79%) | 31/80 (39%) |
| 1 | random laws of the grammar (12); D1 | 144 | 115/144 (80%) | 93/144 (65%) | 22/144 (15%) | 29 | 0.116 | 0.323 | 100/144 (69%) | 61/144 (42%) | 97/144 (67%) | 50/144 (35%) |
| 1 | random laws of the grammar (12); D9 | 144 | 98/144 (68%) | 85/144 (59%) | 13/144 (9%) | 46 | 0.136 | 0.325 | 96/144 (67%) | 58/144 (40%) | 82/144 (57%) | 39/144 (27%) |
| 2 | laws outside the class, n = 2,000; medium | 110 | 86/110 (78%) | 32/110 (29%) | 38/110 (35%) | 40 | 0.284 | 0.287 | 39/110 (35%) | 39/110 (35%) | 78/110 (71%) | 76/110 (69%) |
| 2 | laws outside the class, n = 2,000; het | 110 | 94/110 (85%) | 71/110 (65%) | 23/110 (21%) | 16 | 0.169 | 0.240 | 71/110 (65%) | 50/110 (45%) | 72/110 (65%) | 50/110 (45%) |
| 2 | laws outside the class, n = 2,000; strong | 110 | 98/110 (89%) | 73/110 (66%) | 16/110 (15%) | 21 | 0.155 | 0.235 | 74/110 (67%) | 50/110 (45%) | 53/110 (48%) | 36/110 (33%) |
| 2 | laws outside the class, n = 2,000; D9 | 110 | 86/110 (78%) | 71/110 (65%) | 15/110 (14%) | 24 | 0.165 | 0.233 | 74/110 (67%) | 50/110 (45%) | 51/110 (46%) | 35/110 (32%) |
| 2 | laws outside the class, n = 8,000; strong, n = 8,000 | 88 | 79/88 (90%) | 59/88 (67%) | 17/88 (19%) | 12 | 0.121 | 0.234 | 70/88 (80%) | 40/88 (45%) | 41/88 (47%) | 17/88 (19%) |
| 2 | new random laws of the grammar (30); strong | 180 | 92/180 (51%) | 63/180 (35%) | 24/180 (13%) | 93 | 0.176 | 0.244 | 100/180 (56%) | 74/180 (41%) | 119/180 (66%) | 86/180 (48%) |
| 3 | textbook laws; strong | 32 | 17/32 (53%) | 1/32 (3%) | 5/32 (16%) | 26 | 0.019 | 0.019 | 29/32 (91%) | 32/32 (100%) | 29/32 (91%) | 29/32 (91%) |
| 3 | textbook laws; D2 | 32 | 17/32 (53%) | 0/32 (0%) | 5/32 (16%) | 27 | 0.016 | 0.015 | 32/32 (100%) | 32/32 (100%) | 32/32 (100%) | 32/32 (100%) |
| 3 | textbook laws; D9 | 32 | 14/32 (44%) | 0/32 (0%) | 4/32 (12%) | 28 | 0.023 | 0.023 | 29/32 (91%) | 31/32 (97%) | 30/32 (94%) | 31/32 (97%) |
| 3 | textbook laws; het | 32 | 17/32 (53%) | 4/32 (12%) | 3/32 (9%) | 25 | 0.028 | 0.028 | 28/32 (88%) | 27/32 (84%) | 29/32 (91%) | 28/32 (88%) |
| 3 | laws outside the class; strong | 96 | 85/96 (89%) | 64/96 (67%) | 13/96 (14%) | 19 | 0.198 | 0.316 | 48/96 (50%) | 40/96 (42%) | 47/96 (49%) | 34/96 (35%) |
| 3 | laws outside the class; D9 | 96 | 57/96 (59%) | 45/96 (47%) | 12/96 (12%) | 39 | 0.166 | 0.313 | 49/96 (51%) | 40/96 (42%) | 45/96 (47%) | 33/96 (34%) |
| 3 | laws outside the class; het | 96 | 55/96 (57%) | 47/96 (49%) | 6/96 (6%) | 43 | 0.269 | 0.320 | 42/96 (44%) | 40/96 (42%) | 53/96 (55%) | 43/96 (45%) |
| 3 | laws outside the class; D2 | 96 | 77/96 (80%) | 54/96 (56%) | 19/96 (20%) | 23 | 0.169 | 0.309 | 50/96 (52%) | 40/96 (42%) | 36/96 (38%) | 24/96 (25%) |
| 4 | textbook laws; strong8 | 24 | 11/24 (46%) | 1/24 (4%) | 1/24 (4%) | 22 | 0.009 | 0.008 | 24/24 (100%) | 24/24 (100%) | 24/24 (100%) | 24/24 (100%) |
| 4 | textbook laws; medium2 | 24 | 19/24 (79%) | 6/24 (25%) | 4/24 (17%) | 14 | 0.203 | 0.174 | 12/24 (50%) | 14/24 (58%) | 19/24 (79%) | 17/24 (71%) |
| 4 | textbook laws; het8 | 24 | 12/24 (50%) | 1/24 (4%) | 2/24 (8%) | 21 | 0.012 | 0.012 | 23/24 (96%) | 24/24 (100%) | 23/24 (96%) | 24/24 (100%) |
| 4 | textbook laws; medium8 | 24 | 12/24 (50%) | 0/24 (0%) | 0/24 (0%) | 24 | 0.086 | 0.086 | 17/24 (71%) | 17/24 (71%) | 19/24 (79%) | 19/24 (79%) |
| 4 | laws outside the class; medium2 | 72 | 55/72 (76%) | 26/72 (36%) | 22/72 (31%) | 24 | 0.338 | 0.410 | 20/72 (28%) | 16/72 (22%) | 45/72 (62%) | 42/72 (58%) |
| 4 | laws outside the class; strong8 | 72 | 64/72 (89%) | 45/72 (62%) | 14/72 (19%) | 13 | 0.157 | 0.296 | 38/72 (53%) | 30/72 (42%) | 23/72 (32%) | 14/72 (19%) |
| 4 | laws outside the class; het8 | 72 | 47/72 (65%) | 42/72 (58%) | 5/72 (7%) | 25 | 0.193 | 0.281 | 36/72 (50%) | 30/72 (42%) | 35/72 (49%) | 25/72 (35%) |
| 4 | laws outside the class; medium8 | 72 | 59/72 (82%) | 26/72 (36%) | 21/72 (29%) | 25 | 0.316 | 0.321 | 25/72 (35%) | 23/72 (32%) | 34/72 (47%) | 34/72 (47%) |
| 5 | textbook laws; strong | 20 | 8/20 (40%) | 0/20 (0%) | 0/20 (0%) | 20 | 0.020 | 0.020 | 18/20 (90%) | 18/20 (90%) | 19/20 (95%) | 19/20 (95%) |
| 5 | textbook laws; D9 | 20 | 11/20 (55%) | 0/20 (0%) | 1/20 (5%) | 19 | 0.021 | 0.021 | 19/20 (95%) | 19/20 (95%) | 18/20 (90%) | 18/20 (90%) |
| 5 | textbook laws; D7 | 20 | 11/20 (55%) | 1/20 (5%) | 2/20 (10%) | 17 | 0.046 | 0.046 | 14/20 (70%) | 14/20 (70%) | 18/20 (90%) | 18/20 (90%) |
| 5 | textbook laws; D8 | 20 | 13/20 (65%) | 2/20 (10%) | 3/20 (15%) | 15 | 0.016 | 0.014 | 20/20 (100%) | 20/20 (100%) | 19/20 (95%) | 19/20 (95%) |
| 5 | textbook laws; het | 20 | 10/20 (50%) | 4/20 (20%) | 2/20 (10%) | 14 | 0.032 | 0.032 | 17/20 (85%) | 18/20 (90%) | 17/20 (85%) | 18/20 (90%) |
| 5 | textbook laws; D2 | 20 | 11/20 (55%) | 2/20 (10%) | 2/20 (10%) | 16 | 0.016 | 0.014 | 20/20 (100%) | 19/20 (95%) | 19/20 (95%) | 19/20 (95%) |
| 5 | textbook laws; strong8 | 20 | 9/20 (45%) | 0/20 (0%) | 0/20 (0%) | 20 | 0.004 | 0.004 | 20/20 (100%) | 20/20 (100%) | 20/20 (100%) | 20/20 (100%) |
| 5 | laws outside the class; D7 | 160 | 135/160 (84%) | 71/160 (44%) | 41/160 (26%) | 48 | 0.261 | 0.357 | 57/160 (36%) | 44/160 (28%) | 121/160 (76%) | 88/160 (55%) |
| 5 | laws outside the class; D8 | 160 | 124/160 (78%) | 81/160 (51%) | 34/160 (21%) | 45 | 0.212 | 0.272 | 75/160 (47%) | 59/160 (37%) | 98/160 (61%) | 77/160 (48%) |
| 5 | laws outside the class; strong | 160 | 135/160 (84%) | 90/160 (56%) | 28/160 (18%) | 42 | 0.180 | 0.242 | 88/160 (55%) | 66/160 (41%) | 68/160 (42%) | 27/160 (17%) |
| 5 | laws outside the class; het | 160 | 121/160 (76%) | 84/160 (52%) | 33/160 (21%) | 43 | 0.206 | 0.257 | 79/160 (49%) | 63/160 (39%) | 76/160 (48%) | 46/160 (29%) |
| 5 | laws outside the class; D9 | 160 | 115/160 (72%) | 72/160 (45%) | 39/160 (24%) | 49 | 0.198 | 0.242 | 83/160 (52%) | 65/160 (41%) | 44/160 (28%) | 28/160 (18%) |
| 5 | laws outside the class; D2 | 160 | 141/160 (88%) | 103/160 (64%) | 24/160 (15%) | 33 | 0.179 | 0.269 | 92/160 (58%) | 56/160 (35%) | 56/160 (35%) | 20/160 (12%) |
| 5 | laws outside the class; strong8 | 160 | 135/160 (84%) | 97/160 (61%) | 32/160 (20%) | 31 | 0.164 | 0.238 | 92/160 (58%) | 67/160 (42%) | 46/160 (29%) | 9/160 (6%) |

The size of the difference, error of templates alone minus error of the method, over the runs in which the two selections differ:

| Evaluation | Runs | Selections differ | Median difference | 10th percentile | 90th percentile | Method better by more than 0.05 | Templates better by more than 0.05 | Method within 0.2 and templates not | Templates within 0.2 and method not |
|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | 92/320 (29%) | 0.000 | -0.073 | 0.168 | 22 | 16 | 5 | 2 |
| 1 | held-out laws | 67/80 (84%) | 0.072 | -0.020 | 0.545 | 40 | 1 | 22 | 0 |
| 1 | random laws of the grammar (12) | 213/288 (74%) | 0.121 | -0.034 | 0.446 | 143 | 17 | 82 | 5 |
| 2 | laws outside the class, n = 2,000 | 339/440 (77%) | 0.004 | -0.009 | 0.388 | 129 | 7 | 69 | 0 |
| 2 | laws outside the class, n = 8,000 | 76/88 (86%) | 0.027 | -0.000 | 0.514 | 33 | 0 | 30 | 0 |
| 2 | new random laws of the grammar (30) | 87/180 (48%) | 0.126 | -0.098 | 0.659 | 57 | 11 | 31 | 5 |
| 3 | textbook laws | 22/128 (17%) | -0.014 | -0.117 | 0.011 | 2 | 5 | 1 | 5 |
| 3 | laws outside the class | 260/384 (68%) | 0.008 | -0.002 | 0.225 | 107 | 3 | 29 | 0 |
| 4 | textbook laws | 15/96 (16%) | 0.000 | -0.215 | 0.108 | 5 | 4 | 0 | 3 |
| 4 | laws outside the class | 201/288 (70%) | 0.009 | -0.004 | 0.246 | 71 | 12 | 20 | 0 |
| 5 | textbook laws | 19/140 (14%) | -0.000 | -0.060 | 0.075 | 2 | 2 | 1 | 1 |
| 5 | laws outside the class | 829/1120 (74%) | 0.072 | -0.006 | 0.414 | 455 | 29 | 152 | 6 |

Cost, from the records (seconds per run on the machine of the evaluations, which ran several jobs at once): the search that templates alone do not need, and the refit and scoring of all candidates of the run (the six candidate sets of Evaluation 1, the front and the templates elsewhere), of which the eleven templates are a part that the records do not time separately.

| Evaluation | n | Runs | Search, median | 90th percentile | Refit and scoring of all candidates, median | Report of the method, median |
|---|---|---|---|---|---|---|
| 1 | 2,000 | 688 | 10 | 14 | 42 | 9 |
| 2 | 2,000 | 620 | 31 | 42 | 17 | 5 |
| 2 | 8,000 | 88 | 64 | 94 | 46 | 22 |
| 3 | 2,000 | 512 | 33 | 44 | 32 | 5 |
| 4 | 2,000 | 96 | 33 | 48 | 36 | 6 |
| 4 | 8,000 | 288 | 67 | 95 | 37 | 22 |
| 5 | 2,000 | 1240 | 38 | 53 | 38 | 6 |
| 5 | 8,000 | 180 | 73 | 108 | 26 | 24 |

### 3.2 Fresh sample, derivative and form (part `metrics`)

The error on a fresh sample of the design (seed + 100000) and of the derivative with respect to log x on 200 points between the 5th and 95th percentiles, RMS(f_hat' - f0')/RMS(f0'), recomputed here for both selections with one code path for all five evaluations. "Functions within 0.05" counts the runs in which the two selected functions are within 0.05 sd of the law of each other.

| Evaluation | Runs | N with a record | Method's form is a template form | Functions within 0.01 | within 0.05 | Fresh sample, median: method | templates | method closer | templates closer | Derivative, median: method | templates | method closer | templates closer |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | 320 of 320 | 226/320 (71%) | 248/320 (78%) | 268/320 (84%) | 0.051 | 0.041 | 47/320 (15%) | 44/320 (14%) | 0.067 | 0.062 | 50/320 (16%) | 37/320 (12%) |
| 1 | held-out laws | 80 of 80 | 14/80 (18%) | 14/80 (18%) | 16/80 (20%) | 0.065 | 0.129 | 50/80 (62%) | 17/80 (21%) | 0.085 | 0.257 | 48/80 (60%) | 19/80 (24%) |
| 1 | random laws of the grammar (12) | 288 of 288 | 71/288 (25%) | 79/288 (27%) | 84/288 (29%) | 0.132 | 0.329 | 176/288 (61%) | 37/288 (13%) | 0.230 | 0.461 | 156/288 (54%) | 57/288 (20%) |
| 2 | laws outside the class, n = 2,000 | 440 of 440 | 91/440 (21%) | 138/440 (31%) | 248/440 (56%) | 0.177 | 0.242 | 250/440 (57%) | 89/440 (20%) | 0.431 | 0.579 | 248/440 (56%) | 90/440 (20%) |
| 2 | laws outside the class, n = 8,000 | 88 of 88 | 10/88 (11%) | 25/88 (28%) | 48/88 (55%) | 0.120 | 0.236 | 57/88 (65%) | 19/88 (22%) | 0.334 | 0.587 | 53/88 (60%) | 23/88 (26%) |
| 2 | new random laws of the grammar (30) | 180 of 180 | 89/180 (49%) | 97/180 (54%) | 100/180 (56%) | 0.177 | 0.246 | 64/180 (36%) | 23/180 (13%) | 0.316 | 0.400 | 61/180 (34%) | 28/180 (16%) |
| 3 | textbook laws | 128 of 128 | 105/128 (82%) | 112/128 (88%) | 114/128 (89%) | 0.022 | 0.021 | 5/128 (4%) | 17/128 (13%) | 0.022 | 0.022 | 14/128 (11%) | 8/128 (6%) |
| 3 | laws outside the class | 384 of 384 | 121/384 (32%) | 157/384 (41%) | 244/384 (64%) | 0.241 | 0.300 | 207/384 (54%) | 53/384 (14%) | 0.647 | 0.689 | 167/384 (43%) | 93/384 (24%) |
| 4 | textbook laws | 96 of 96 | 77/96 (80%) | 86/96 (90%) | 86/96 (90%) | 0.027 | 0.026 | 7/96 (7%) | 9/96 (9%) | 0.034 | 0.033 | 8/96 (8%) | 6/96 (6%) |
| 4 | laws outside the class | 288 of 288 | 76/288 (26%) | 117/288 (41%) | 175/288 (61%) | 0.265 | 0.328 | 138/288 (48%) | 63/288 (22%) | 0.629 | 0.688 | 121/288 (42%) | 80/288 (28%) |
| 5 | textbook laws | 140 of 140 | 114/140 (81%) | 125/140 (89%) | 134/140 (96%) | 0.017 | 0.015 | 8/140 (6%) | 11/140 (8%) | 0.014 | 0.014 | 14/140 (10%) | 4/140 (3%) |
| 5 | laws outside the class | 1120 of 1120 | 223/1120 (20%) | 348/1120 (31%) | 512/1120 (46%) | 0.203 | 0.265 | 604/1120 (54%) | 225/1120 (20%) | 0.511 | 0.553 | 542/1120 (48%) | 287/1120 (26%) |

### 3.3 The verdicts of templates alone (parts `tplreport` and `metrics`)

The report computed for templates alone (the selection of (b), the eleven templates as candidates, the code and defaults of the method) and the control-function deviation of that selection. A row is printed for the runs that have both records; where that is not every run of the group, the method's columns are restricted to the same runs.

| Evaluation | Runs | N with records | Report positive: method | within 0.2 | templates | within 0.2 | Amended positive: method | within 0.2 | templates | within 0.2 | Mean over laws, amended within 0.2: method | templates | All runs, amended positive and within 0.2: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | 320 of 320 | 184 | 179/184 (97%) | 191 | 185/191 (97%) | 179 (development) | 177/179 (99%) | 185 | 183/185 (99%) | 98.8% (4 laws) | 98.9% (4 laws) | 177/320 (55%) | 183/320 (57%) |
| 1 | held-out laws | 80 of 80 | 50 | 50/50 (100%) | 24 | 23/24 (96%) | 50 (development) | 50/50 (100%) | 22 | 22/22 (100%) | 100.0% (4 laws) | 100.0% (2 laws) | 50/80 (62%) | 22/80 (28%) |
| 1 | random laws of the grammar (12) | 288 of 288 | 137 | 123/137 (90%) | 93 | 62/93 (67%) | 119 (development) | 116/119 (97%) | 60 | 55/60 (92%) | 97.8% (9 laws) | 86.8% (5 laws) | 116/288 (40%) | 55/288 (19%) |
| 2 | laws outside the class, n = 2,000 | 440 of 440 | 200 | 161/200 (80%) | 196 | 141/196 (72%) | 113 (development) | 111/113 (98%) | 114 | 114/114 (100%) | 95.6% (9 laws) | 100.0% (5 laws) | 111/440 (25%) | 114/440 (26%) |
| 2 | laws outside the class, n = 8,000 | 88 of 88 | 48 | 46/48 (96%) | 29 | 27/29 (93%) | 42 (development) | 42/42 (100%) | 27 | 27/27 (100%) | 100.0% (9 laws) | 100.0% (5 laws) | 42/88 (48%) | 27/88 (31%) |
| 2 | new random laws of the grammar (30) | 180 of 180 | 57 | 51/57 (89%) | 54 | 39/54 (72%) | 51 (development) | 48/51 (94%) | 40 | 33/40 (82%) | 88.3% (15 laws) | 77.3% (10 laws) | 48/180 (27%) | 33/180 (18%) |
| 3 | textbook laws | 128 of 128 | 78 | 77/78 (99%) | 78 | 77/78 (99%) | 67 | 67/67 (100%) | 67 | 67/67 (100%) | 100.0% (3 laws) | 100.0% (3 laws) | 67/128 (52%) | 67/128 (52%) |
| 3 | laws outside the class | 384 of 384 | 201 | 155/201 (77%) | 212 | 145/212 (68%) | 101 | 98/101 (97%) | 87 | 87/87 (100%) | 75.0% (8 laws) | 100.0% (5 laws) | 98/384 (26%) | 87/384 (23%) |
| 4 | textbook laws | 96 of 96 | 50 | 50/50 (100%) | 52 | 51/52 (98%) | 36 | 36/36 (100%) | 36 | 35/36 (97%) | 100.0% (4 laws) | 98.6% (4 laws) | 36/96 (38%) | 35/96 (36%) |
| 4 | laws outside the class | 288 of 288 | 96 | 70/96 (73%) | 94 | 62/94 (66%) | 53 | 50/53 (94%) | 51 | 49/51 (96%) | 79.7% (8 laws) | 95.6% (5 laws) | 50/288 (17%) | 49/288 (17%) |
| 5 | textbook laws | 140 of 140 | 88 | 83/88 (94%) | 89 | 85/89 (96%) | 81 | 78/81 (96%) | 81 | 78/81 (96%) | 95.0% (4 laws) | 95.3% (4 laws) | 78/140 (56%) | 78/140 (56%) |
| 5 | laws outside the class | 1120 of 1120 | 637 | 420/637 (66%) | 649 | 350/649 (54%) | 347 | 301/347 (87%) | 280 | 236/280 (84%) | 71.7% (29 laws) | 74.1% (17 laws) | 301/1120 (27%) | 236/1120 (21%) |

Time of the report for templates alone, seconds per run: n = 2,000: median 7.2, 90th percentile 12.0 (2996 runs); n = 8,000: median 28.9, 90th percentile 47.6 (556 runs).

## 4. Hybrid rules on the records of Evaluation 5 (laws outside the class)

A hybrid returns the selected formula when the amended verdict is positive and a fallback estimate otherwise. The table gives the error of each rule over the sample. "Formula always" is the method; "X always" is the fallback used in every run. The second block uses the deviation alone (the formula when the deviation is at most 0.10, whatever the report says). These rules were written after the results of Evaluation 5 were known and are evaluated on the runs that suggested them.

Switch: the amended verdict is positive (report concordant and deviation at most 0.10).

| Runs | N | Formula used | Estimate | Median error | Mean | 90th percentile | Within 0.2 | Within 0.1 | Closer than the formula always | Farther | Same | Closer than its fallback always | Farther | Same |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All cells | 1120 | 347/1120 (31%) | formula always | 0.197 | 0.279 | 0.623 | 566/1120 (51%) | 209/1120 (19%) | 0 | 0 | 1120 | – | – | – |
| All cells | 1120 | 347/1120 (31%) | penalized sieve always | 0.197 | 0.270 | 0.523 | 570/1120 (51%) | 182/1120 (16%) | 625 | 495 | 0 | – | – | – |
| All cells | 1120 | 347/1120 (31%) | hybrid: formula, else penalized sieve | 0.176 | 0.240 | 0.490 | 638/1120 (57%) | 224/1120 (20%) | 493 | 280 | 347 | 215 | 132 | 773 |
| All cells | 1120 | 347/1120 (31%) | control-function spline always | 0.113 | 0.144 | 0.269 | 836/1120 (75%) | 514/1120 (46%) | 933 | 187 | 0 | – | – | – |
| All cells | 1120 | 347/1120 (31%) | hybrid: formula, else control-function spline | 0.130 | 0.159 | 0.286 | 821/1120 (73%) | 397/1120 (35%) | 624 | 149 | 347 | 38 | 309 | 773 |
| All cells | 1120 | 347/1120 (31%) | cross-validated sieve always | 0.200 | 0.257 | 0.523 | 561/1120 (50%) | 235/1120 (21%) | 611 | 509 | 0 | – | – | – |
| All cells | 1120 | 347/1120 (31%) | hybrid: formula, else cross-validated sieve | 0.186 | 0.246 | 0.517 | 603/1120 (54%) | 246/1120 (22%) | 462 | 311 | 347 | 198 | 149 | 773 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | formula always | 0.212 | 0.298 | 0.709 | 303/640 (47%) | 102/640 (16%) | 0 | 0 | 640 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | penalized sieve always | 0.212 | 0.311 | 0.630 | 286/640 (45%) | 86/640 (13%) | 349 | 291 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | hybrid: formula, else penalized sieve | 0.186 | 0.264 | 0.549 | 337/640 (53%) | 119/640 (19%) | 272 | 143 | 225 | 148 | 77 | 415 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | control-function spline always | 0.080 | 0.105 | 0.230 | 549/640 (86%) | 383/640 (60%) | 635 | 5 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | hybrid: formula, else control-function spline | 0.111 | 0.128 | 0.246 | 531/640 (83%) | 286/640 (45%) | 413 | 2 | 225 | 3 | 222 | 415 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | cross-validated sieve always | 0.239 | 0.298 | 0.574 | 265/640 (41%) | 106/640 (17%) | 309 | 331 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 225/640 (35%) | hybrid: formula, else cross-validated sieve | 0.214 | 0.280 | 0.559 | 304/640 (48%) | 122/640 (19%) | 225 | 190 | 225 | 141 | 84 | 415 |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | formula always | 0.190 | 0.251 | 0.498 | 171/320 (53%) | 63/320 (20%) | 0 | 0 | 320 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | penalized sieve always | 0.199 | 0.243 | 0.464 | 161/320 (50%) | 52/320 (16%) | 169 | 151 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | hybrid: formula, else penalized sieve | 0.186 | 0.231 | 0.440 | 178/320 (56%) | 57/320 (18%) | 154 | 119 | 47 | 32 | 15 | 273 |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | control-function spline always | 0.208 | 0.249 | 0.419 | 147/320 (46%) | 25/320 (8%) | 140 | 180 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | hybrid: formula, else control-function spline | 0.204 | 0.245 | 0.419 | 152/320 (48%) | 31/320 (10%) | 126 | 147 | 47 | 33 | 14 | 273 |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | cross-validated sieve always | 0.173 | 0.214 | 0.412 | 187/320 (58%) | 74/320 (23%) | 188 | 132 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 47/320 (15%) | hybrid: formula, else cross-validated sieve | 0.176 | 0.214 | 0.412 | 187/320 (58%) | 72/320 (22%) | 168 | 105 | 47 | 27 | 20 | 273 |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | formula always | 0.164 | 0.258 | 0.615 | 92/160 (58%) | 44/160 (28%) | 0 | 0 | 160 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | penalized sieve always | 0.131 | 0.159 | 0.287 | 123/160 (77%) | 44/160 (28%) | 107 | 53 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | hybrid: formula, else penalized sieve | 0.132 | 0.159 | 0.286 | 123/160 (77%) | 48/160 (30%) | 67 | 18 | 75 | 35 | 40 | 85 |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | control-function spline always | 0.053 | 0.089 | 0.240 | 140/160 (88%) | 106/160 (66%) | 158 | 2 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | hybrid: formula, else control-function spline | 0.100 | 0.115 | 0.247 | 138/160 (86%) | 80/160 (50%) | 85 | 0 | 75 | 2 | 73 | 85 |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | cross-validated sieve always | 0.141 | 0.178 | 0.380 | 109/160 (68%) | 55/160 (34%) | 114 | 46 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 75/160 (47%) | hybrid: formula, else cross-validated sieve | 0.139 | 0.177 | 0.348 | 112/160 (70%) | 52/160 (32%) | 69 | 16 | 75 | 30 | 45 | 85 |
| n = 2,000, six cells | 960 | 272/960 (28%) | formula always | 0.204 | 0.282 | 0.629 | 474/960 (49%) | 165/960 (17%) | 0 | 0 | 960 | – | – | – |
| n = 2,000, six cells | 960 | 272/960 (28%) | penalized sieve always | 0.210 | 0.289 | 0.557 | 447/960 (47%) | 138/960 (14%) | 518 | 442 | 0 | – | – | – |
| n = 2,000, six cells | 960 | 272/960 (28%) | hybrid: formula, else penalized sieve | 0.186 | 0.253 | 0.517 | 515/960 (54%) | 176/960 (18%) | 426 | 262 | 272 | 180 | 92 | 688 |
| n = 2,000, six cells | 960 | 272/960 (28%) | control-function spline always | 0.122 | 0.153 | 0.285 | 696/960 (72%) | 408/960 (42%) | 775 | 185 | 0 | – | – | – |
| n = 2,000, six cells | 960 | 272/960 (28%) | hybrid: formula, else control-function spline | 0.139 | 0.167 | 0.294 | 683/960 (71%) | 317/960 (33%) | 539 | 149 | 272 | 36 | 236 | 688 |
| n = 2,000, six cells | 960 | 272/960 (28%) | cross-validated sieve always | 0.212 | 0.270 | 0.541 | 452/960 (47%) | 180/960 (19%) | 497 | 463 | 0 | – | – | – |
| n = 2,000, six cells | 960 | 272/960 (28%) | hybrid: formula, else cross-validated sieve | 0.196 | 0.258 | 0.533 | 491/960 (51%) | 194/960 (20%) | 393 | 295 | 272 | 168 | 104 | 688 |
| Cell strong | 160 | 64/160 (40%) | formula always | 0.180 | 0.280 | 0.794 | 88/160 (55%) | 31/160 (19%) | 0 | 0 | 160 | – | – | – |
| Cell strong | 160 | 64/160 (40%) | penalized sieve always | 0.153 | 0.199 | 0.344 | 104/160 (65%) | 42/160 (26%) | 110 | 50 | 0 | – | – | – |
| Cell strong | 160 | 64/160 (40%) | hybrid: formula, else penalized sieve | 0.145 | 0.200 | 0.344 | 106/160 (66%) | 37/160 (23%) | 75 | 21 | 64 | 29 | 35 | 96 |
| Cell strong | 160 | 64/160 (40%) | control-function spline always | 0.057 | 0.094 | 0.232 | 139/160 (87%) | 107/160 (67%) | 160 | 0 | 0 | – | – | – |
| Cell strong | 160 | 64/160 (40%) | hybrid: formula, else control-function spline | 0.104 | 0.118 | 0.244 | 138/160 (86%) | 77/160 (48%) | 96 | 0 | 64 | 0 | 64 | 96 |
| Cell strong | 160 | 64/160 (40%) | cross-validated sieve always | 0.179 | 0.219 | 0.468 | 95/160 (59%) | 40/160 (25%) | 92 | 68 | 0 | – | – | – |
| Cell strong | 160 | 64/160 (40%) | hybrid: formula, else cross-validated sieve | 0.169 | 0.217 | 0.468 | 95/160 (59%) | 37/160 (23%) | 61 | 35 | 64 | 33 | 31 | 96 |
| Cell D9 | 160 | 48/160 (30%) | formula always | 0.198 | 0.290 | 0.728 | 83/160 (52%) | 27/160 (17%) | 0 | 0 | 160 | – | – | – |
| Cell D9 | 160 | 48/160 (30%) | penalized sieve always | 0.174 | 0.204 | 0.374 | 104/160 (65%) | 37/160 (23%) | 114 | 46 | 0 | – | – | – |
| Cell D9 | 160 | 48/160 (30%) | hybrid: formula, else penalized sieve | 0.164 | 0.204 | 0.374 | 103/160 (64%) | 37/160 (23%) | 89 | 23 | 48 | 23 | 25 | 112 |
| Cell D9 | 160 | 48/160 (30%) | control-function spline always | 0.061 | 0.095 | 0.231 | 139/160 (87%) | 107/160 (67%) | 159 | 1 | 0 | – | – | – |
| Cell D9 | 160 | 48/160 (30%) | hybrid: formula, else control-function spline | 0.091 | 0.112 | 0.246 | 138/160 (86%) | 88/160 (55%) | 111 | 1 | 48 | 0 | 48 | 112 |
| Cell D9 | 160 | 48/160 (30%) | cross-validated sieve always | 0.169 | 0.209 | 0.448 | 96/160 (60%) | 48/160 (30%) | 116 | 44 | 0 | – | – | – |
| Cell D9 | 160 | 48/160 (30%) | hybrid: formula, else cross-validated sieve | 0.166 | 0.211 | 0.448 | 97/160 (61%) | 44/160 (28%) | 87 | 25 | 48 | 19 | 29 | 112 |
| Cell D7 | 160 | 39/160 (24%) | formula always | 0.261 | 0.336 | 0.731 | 57/160 (36%) | 15/160 (9%) | 0 | 0 | 160 | – | – | – |
| Cell D7 | 160 | 39/160 (24%) | penalized sieve always | 0.269 | 0.346 | 0.710 | 43/160 (27%) | 7/160 (4%) | 77 | 83 | 0 | – | – | – |
| Cell D7 | 160 | 39/160 (24%) | hybrid: formula, else penalized sieve | 0.253 | 0.324 | 0.710 | 57/160 (36%) | 19/160 (12%) | 68 | 53 | 39 | 30 | 9 | 121 |
| Cell D7 | 160 | 39/160 (24%) | control-function spline always | 0.107 | 0.126 | 0.246 | 127/160 (79%) | 76/160 (48%) | 158 | 2 | 0 | – | – | – |
| Cell D7 | 160 | 39/160 (24%) | hybrid: formula, else control-function spline | 0.122 | 0.144 | 0.264 | 122/160 (76%) | 58/160 (36%) | 120 | 1 | 39 | 1 | 38 | 121 |
| Cell D7 | 160 | 39/160 (24%) | cross-validated sieve always | 0.428 | 0.464 | 0.788 | 18/160 (11%) | 4/160 (2%) | 39 | 121 | 0 | – | – | – |
| Cell D7 | 160 | 39/160 (24%) | hybrid: formula, else cross-validated sieve | 0.389 | 0.416 | 0.782 | 39/160 (24%) | 15/160 (9%) | 35 | 86 | 39 | 35 | 4 | 121 |
| Cell D8 | 160 | 74/160 (46%) | formula always | 0.212 | 0.284 | 0.647 | 75/160 (47%) | 29/160 (18%) | 0 | 0 | 160 | – | – | – |
| Cell D8 | 160 | 74/160 (46%) | penalized sieve always | 0.305 | 0.496 | 0.934 | 35/160 (22%) | 0/160 (0%) | 48 | 112 | 0 | – | – | – |
| Cell D8 | 160 | 74/160 (46%) | hybrid: formula, else penalized sieve | 0.218 | 0.327 | 0.603 | 71/160 (44%) | 26/160 (16%) | 40 | 46 | 74 | 66 | 8 | 86 |
| Cell D8 | 160 | 74/160 (46%) | control-function spline always | 0.086 | 0.106 | 0.205 | 144/160 (90%) | 93/160 (58%) | 158 | 2 | 0 | – | – | – |
| Cell D8 | 160 | 74/160 (46%) | hybrid: formula, else control-function spline | 0.122 | 0.136 | 0.239 | 133/160 (83%) | 63/160 (39%) | 86 | 0 | 74 | 2 | 72 | 86 |
| Cell D8 | 160 | 74/160 (46%) | cross-validated sieve always | 0.243 | 0.300 | 0.605 | 56/160 (35%) | 14/160 (9%) | 62 | 98 | 0 | – | – | – |
| Cell D8 | 160 | 74/160 (46%) | hybrid: formula, else cross-validated sieve | 0.220 | 0.274 | 0.605 | 73/160 (46%) | 26/160 (16%) | 42 | 44 | 74 | 54 | 20 | 86 |
| Cell het | 160 | 13/160 (8%) | formula always | 0.206 | 0.299 | 0.604 | 79/160 (49%) | 23/160 (14%) | 0 | 0 | 160 | – | – | – |
| Cell het | 160 | 13/160 (8%) | penalized sieve always | 0.218 | 0.268 | 0.504 | 70/160 (44%) | 19/160 (12%) | 84 | 76 | 0 | – | – | – |
| Cell het | 160 | 13/160 (8%) | hybrid: formula, else penalized sieve | 0.212 | 0.264 | 0.504 | 74/160 (46%) | 20/160 (12%) | 79 | 68 | 13 | 8 | 5 | 147 |
| Cell het | 160 | 13/160 (8%) | control-function spline always | 0.262 | 0.322 | 0.615 | 38/160 (24%) | 1/160 (1%) | 53 | 107 | 0 | – | – | – |
| Cell het | 160 | 13/160 (8%) | hybrid: formula, else control-function spline | 0.254 | 0.315 | 0.615 | 44/160 (28%) | 7/160 (4%) | 52 | 95 | 13 | 12 | 1 | 147 |
| Cell het | 160 | 13/160 (8%) | cross-validated sieve always | 0.219 | 0.266 | 0.550 | 73/160 (46%) | 18/160 (11%) | 84 | 76 | 0 | – | – | – |
| Cell het | 160 | 13/160 (8%) | hybrid: formula, else cross-validated sieve | 0.217 | 0.264 | 0.550 | 74/160 (46%) | 20/160 (12%) | 78 | 69 | 13 | 7 | 6 | 147 |
| Cell D2 | 160 | 34/160 (21%) | formula always | 0.179 | 0.204 | 0.384 | 92/160 (58%) | 40/160 (25%) | 0 | 0 | 160 | – | – | – |
| Cell D2 | 160 | 34/160 (21%) | penalized sieve always | 0.176 | 0.218 | 0.423 | 91/160 (57%) | 33/160 (21%) | 85 | 75 | 0 | – | – | – |
| Cell D2 | 160 | 34/160 (21%) | hybrid: formula, else penalized sieve | 0.157 | 0.198 | 0.417 | 104/160 (65%) | 37/160 (23%) | 75 | 51 | 34 | 24 | 10 | 126 |
| Cell D2 | 160 | 34/160 (21%) | control-function spline always | 0.162 | 0.176 | 0.276 | 109/160 (68%) | 24/160 (15%) | 87 | 73 | 0 | – | – | – |
| Cell D2 | 160 | 34/160 (21%) | hybrid: formula, else control-function spline | 0.162 | 0.174 | 0.276 | 108/160 (68%) | 24/160 (15%) | 74 | 52 | 34 | 21 | 13 | 126 |
| Cell D2 | 160 | 34/160 (21%) | cross-validated sieve always | 0.144 | 0.163 | 0.273 | 114/160 (71%) | 56/160 (35%) | 104 | 56 | 0 | – | – | – |
| Cell D2 | 160 | 34/160 (21%) | hybrid: formula, else cross-validated sieve | 0.144 | 0.164 | 0.273 | 113/160 (71%) | 52/160 (32%) | 90 | 36 | 34 | 20 | 14 | 126 |
| Cell strong8 | 160 | 75/160 (47%) | formula always | 0.164 | 0.258 | 0.615 | 92/160 (58%) | 44/160 (28%) | 0 | 0 | 160 | – | – | – |
| Cell strong8 | 160 | 75/160 (47%) | penalized sieve always | 0.131 | 0.159 | 0.287 | 123/160 (77%) | 44/160 (28%) | 107 | 53 | 0 | – | – | – |
| Cell strong8 | 160 | 75/160 (47%) | hybrid: formula, else penalized sieve | 0.132 | 0.159 | 0.286 | 123/160 (77%) | 48/160 (30%) | 67 | 18 | 75 | 35 | 40 | 85 |
| Cell strong8 | 160 | 75/160 (47%) | control-function spline always | 0.053 | 0.089 | 0.240 | 140/160 (88%) | 106/160 (66%) | 158 | 2 | 0 | – | – | – |
| Cell strong8 | 160 | 75/160 (47%) | hybrid: formula, else control-function spline | 0.100 | 0.115 | 0.247 | 138/160 (86%) | 80/160 (50%) | 85 | 0 | 75 | 2 | 73 | 85 |
| Cell strong8 | 160 | 75/160 (47%) | cross-validated sieve always | 0.141 | 0.178 | 0.380 | 109/160 (68%) | 55/160 (34%) | 114 | 46 | 0 | – | – | – |
| Cell strong8 | 160 | 75/160 (47%) | hybrid: formula, else cross-validated sieve | 0.139 | 0.177 | 0.348 | 112/160 (70%) | 52/160 (32%) | 69 | 16 | 75 | 30 | 45 | 85 |

Switch: the deviation is at most 0.10, whatever the report says.

| Runs | N | Formula used | Estimate | Median error | Mean | 90th percentile | Within 0.2 | Within 0.1 | Closer than the formula always | Farther | Same | Closer than its fallback always | Farther | Same |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All cells | 1120 | 471/1120 (42%) | formula always | 0.197 | 0.279 | 0.623 | 566/1120 (51%) | 209/1120 (19%) | 0 | 0 | 1120 | – | – | – |
| All cells | 1120 | 471/1120 (42%) | penalized sieve always | 0.197 | 0.270 | 0.523 | 570/1120 (51%) | 182/1120 (16%) | 625 | 495 | 0 | – | – | – |
| All cells | 1120 | 471/1120 (42%) | hybrid: formula, else penalized sieve | 0.171 | 0.230 | 0.464 | 663/1120 (59%) | 236/1120 (21%) | 453 | 196 | 471 | 299 | 172 | 649 |
| All cells | 1120 | 471/1120 (42%) | control-function spline always | 0.113 | 0.144 | 0.269 | 836/1120 (75%) | 514/1120 (46%) | 933 | 187 | 0 | – | – | – |
| All cells | 1120 | 471/1120 (42%) | hybrid: formula, else control-function spline | 0.141 | 0.167 | 0.292 | 800/1120 (71%) | 352/1120 (31%) | 519 | 130 | 471 | 57 | 414 | 649 |
| All cells | 1120 | 471/1120 (42%) | cross-validated sieve always | 0.200 | 0.257 | 0.523 | 561/1120 (50%) | 235/1120 (21%) | 611 | 509 | 0 | – | – | – |
| All cells | 1120 | 471/1120 (42%) | hybrid: formula, else cross-validated sieve | 0.179 | 0.236 | 0.498 | 632/1120 (56%) | 246/1120 (22%) | 428 | 221 | 471 | 288 | 183 | 649 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | formula always | 0.212 | 0.298 | 0.709 | 303/640 (47%) | 102/640 (16%) | 0 | 0 | 640 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | penalized sieve always | 0.212 | 0.311 | 0.630 | 286/640 (45%) | 86/640 (13%) | 349 | 291 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | hybrid: formula, else penalized sieve | 0.179 | 0.249 | 0.516 | 356/640 (56%) | 123/640 (19%) | 247 | 86 | 307 | 205 | 102 | 333 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | control-function spline always | 0.080 | 0.105 | 0.230 | 549/640 (86%) | 383/640 (60%) | 635 | 5 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | hybrid: formula, else control-function spline | 0.121 | 0.139 | 0.262 | 512/640 (80%) | 246/640 (38%) | 333 | 0 | 307 | 5 | 302 | 333 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | cross-validated sieve always | 0.239 | 0.298 | 0.574 | 265/640 (41%) | 106/640 (17%) | 309 | 331 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 640 | 307/640 (48%) | hybrid: formula, else cross-validated sieve | 0.194 | 0.261 | 0.535 | 332/640 (52%) | 124/640 (19%) | 211 | 122 | 307 | 209 | 98 | 333 |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | formula always | 0.190 | 0.251 | 0.498 | 171/320 (53%) | 63/320 (20%) | 0 | 0 | 320 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | penalized sieve always | 0.199 | 0.243 | 0.464 | 161/320 (50%) | 52/320 (16%) | 169 | 151 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | hybrid: formula, else penalized sieve | 0.180 | 0.227 | 0.432 | 183/320 (57%) | 63/320 (20%) | 145 | 103 | 72 | 48 | 24 | 248 |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | control-function spline always | 0.208 | 0.249 | 0.419 | 147/320 (46%) | 25/320 (8%) | 140 | 180 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | hybrid: formula, else control-function spline | 0.204 | 0.244 | 0.419 | 152/320 (48%) | 34/320 (11%) | 118 | 130 | 72 | 50 | 22 | 248 |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | cross-validated sieve always | 0.173 | 0.214 | 0.412 | 187/320 (58%) | 74/320 (23%) | 188 | 132 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 320 | 72/320 (22%) | hybrid: formula, else cross-validated sieve | 0.176 | 0.215 | 0.412 | 186/320 (58%) | 71/320 (22%) | 157 | 91 | 72 | 41 | 31 | 248 |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | formula always | 0.164 | 0.258 | 0.615 | 92/160 (58%) | 44/160 (28%) | 0 | 0 | 160 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | penalized sieve always | 0.131 | 0.159 | 0.287 | 123/160 (77%) | 44/160 (28%) | 107 | 53 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | hybrid: formula, else penalized sieve | 0.133 | 0.160 | 0.287 | 124/160 (78%) | 50/160 (31%) | 61 | 7 | 92 | 46 | 46 | 68 |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | control-function spline always | 0.053 | 0.089 | 0.240 | 140/160 (88%) | 106/160 (66%) | 158 | 2 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | hybrid: formula, else control-function spline | 0.112 | 0.124 | 0.251 | 136/160 (85%) | 72/160 (45%) | 68 | 0 | 92 | 2 | 90 | 68 |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | cross-validated sieve always | 0.141 | 0.178 | 0.380 | 109/160 (68%) | 55/160 (34%) | 114 | 46 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 160 | 92/160 (58%) | hybrid: formula, else cross-validated sieve | 0.141 | 0.178 | 0.380 | 114/160 (71%) | 51/160 (32%) | 60 | 8 | 92 | 38 | 54 | 68 |
| n = 2,000, six cells | 960 | 379/960 (39%) | formula always | 0.204 | 0.282 | 0.629 | 474/960 (49%) | 165/960 (17%) | 0 | 0 | 960 | – | – | – |
| n = 2,000, six cells | 960 | 379/960 (39%) | penalized sieve always | 0.210 | 0.289 | 0.557 | 447/960 (47%) | 138/960 (14%) | 518 | 442 | 0 | – | – | – |
| n = 2,000, six cells | 960 | 379/960 (39%) | hybrid: formula, else penalized sieve | 0.179 | 0.242 | 0.496 | 539/960 (56%) | 186/960 (19%) | 392 | 189 | 379 | 253 | 126 | 581 |
| n = 2,000, six cells | 960 | 379/960 (39%) | control-function spline always | 0.122 | 0.153 | 0.285 | 696/960 (72%) | 408/960 (42%) | 775 | 185 | 0 | – | – | – |
| n = 2,000, six cells | 960 | 379/960 (39%) | hybrid: formula, else control-function spline | 0.147 | 0.174 | 0.304 | 664/960 (69%) | 280/960 (29%) | 451 | 130 | 379 | 55 | 324 | 581 |
| n = 2,000, six cells | 960 | 379/960 (39%) | cross-validated sieve always | 0.212 | 0.270 | 0.541 | 452/960 (47%) | 180/960 (19%) | 497 | 463 | 0 | – | – | – |
| n = 2,000, six cells | 960 | 379/960 (39%) | hybrid: formula, else cross-validated sieve | 0.186 | 0.246 | 0.517 | 518/960 (54%) | 195/960 (20%) | 368 | 213 | 379 | 250 | 129 | 581 |
| Cell strong | 160 | 78/160 (49%) | formula always | 0.180 | 0.280 | 0.794 | 88/160 (55%) | 31/160 (19%) | 0 | 0 | 160 | – | – | – |
| Cell strong | 160 | 78/160 (49%) | penalized sieve always | 0.153 | 0.199 | 0.344 | 104/160 (65%) | 42/160 (26%) | 110 | 50 | 0 | – | – | – |
| Cell strong | 160 | 78/160 (49%) | hybrid: formula, else penalized sieve | 0.143 | 0.197 | 0.344 | 110/160 (69%) | 39/160 (24%) | 71 | 11 | 78 | 39 | 39 | 82 |
| Cell strong | 160 | 78/160 (49%) | control-function spline always | 0.057 | 0.094 | 0.232 | 139/160 (87%) | 107/160 (67%) | 160 | 0 | 0 | – | – | – |
| Cell strong | 160 | 78/160 (49%) | hybrid: formula, else control-function spline | 0.109 | 0.123 | 0.244 | 137/160 (86%) | 71/160 (44%) | 82 | 0 | 78 | 0 | 78 | 82 |
| Cell strong | 160 | 78/160 (49%) | cross-validated sieve always | 0.179 | 0.219 | 0.468 | 95/160 (59%) | 40/160 (25%) | 92 | 68 | 0 | – | – | – |
| Cell strong | 160 | 78/160 (49%) | hybrid: formula, else cross-validated sieve | 0.159 | 0.212 | 0.466 | 100/160 (62%) | 37/160 (23%) | 59 | 23 | 78 | 45 | 33 | 82 |
| Cell D9 | 160 | 60/160 (38%) | formula always | 0.198 | 0.290 | 0.728 | 83/160 (52%) | 27/160 (17%) | 0 | 0 | 160 | – | – | – |
| Cell D9 | 160 | 60/160 (38%) | penalized sieve always | 0.174 | 0.204 | 0.374 | 104/160 (65%) | 37/160 (23%) | 114 | 46 | 0 | – | – | – |
| Cell D9 | 160 | 60/160 (38%) | hybrid: formula, else penalized sieve | 0.154 | 0.203 | 0.409 | 106/160 (66%) | 37/160 (23%) | 85 | 15 | 60 | 31 | 29 | 100 |
| Cell D9 | 160 | 60/160 (38%) | control-function spline always | 0.061 | 0.095 | 0.231 | 139/160 (87%) | 107/160 (67%) | 159 | 1 | 0 | – | – | – |
| Cell D9 | 160 | 60/160 (38%) | hybrid: formula, else control-function spline | 0.100 | 0.118 | 0.250 | 138/160 (86%) | 80/160 (50%) | 100 | 0 | 60 | 1 | 59 | 100 |
| Cell D9 | 160 | 60/160 (38%) | cross-validated sieve always | 0.169 | 0.209 | 0.448 | 96/160 (60%) | 48/160 (30%) | 116 | 44 | 0 | – | – | – |
| Cell D9 | 160 | 60/160 (38%) | hybrid: formula, else cross-validated sieve | 0.154 | 0.207 | 0.437 | 100/160 (62%) | 42/160 (26%) | 80 | 20 | 60 | 24 | 36 | 100 |
| Cell D7 | 160 | 77/160 (48%) | formula always | 0.261 | 0.336 | 0.731 | 57/160 (36%) | 15/160 (9%) | 0 | 0 | 160 | – | – | – |
| Cell D7 | 160 | 77/160 (48%) | penalized sieve always | 0.269 | 0.346 | 0.710 | 43/160 (27%) | 7/160 (4%) | 77 | 83 | 0 | – | – | – |
| Cell D7 | 160 | 77/160 (48%) | hybrid: formula, else penalized sieve | 0.237 | 0.297 | 0.630 | 66/160 (41%) | 18/160 (11%) | 56 | 27 | 77 | 56 | 21 | 83 |
| Cell D7 | 160 | 77/160 (48%) | control-function spline always | 0.107 | 0.126 | 0.246 | 127/160 (79%) | 76/160 (48%) | 158 | 2 | 0 | – | – | – |
| Cell D7 | 160 | 77/160 (48%) | hybrid: formula, else control-function spline | 0.145 | 0.168 | 0.308 | 110/160 (69%) | 41/160 (26%) | 83 | 0 | 77 | 2 | 75 | 83 |
| Cell D7 | 160 | 77/160 (48%) | cross-validated sieve always | 0.428 | 0.464 | 0.788 | 18/160 (11%) | 4/160 (2%) | 39 | 121 | 0 | – | – | – |
| Cell D7 | 160 | 77/160 (48%) | hybrid: formula, else cross-validated sieve | 0.309 | 0.356 | 0.677 | 56/160 (35%) | 16/160 (10%) | 33 | 50 | 77 | 71 | 6 | 83 |
| Cell D8 | 160 | 92/160 (58%) | formula always | 0.212 | 0.284 | 0.647 | 75/160 (47%) | 29/160 (18%) | 0 | 0 | 160 | – | – | – |
| Cell D8 | 160 | 92/160 (58%) | penalized sieve always | 0.305 | 0.496 | 0.934 | 35/160 (22%) | 0/160 (0%) | 48 | 112 | 0 | – | – | – |
| Cell D8 | 160 | 92/160 (58%) | hybrid: formula, else penalized sieve | 0.210 | 0.298 | 0.516 | 74/160 (46%) | 29/160 (18%) | 35 | 33 | 92 | 79 | 13 | 68 |
| Cell D8 | 160 | 92/160 (58%) | control-function spline always | 0.086 | 0.106 | 0.205 | 144/160 (90%) | 93/160 (58%) | 158 | 2 | 0 | – | – | – |
| Cell D8 | 160 | 92/160 (58%) | hybrid: formula, else control-function spline | 0.130 | 0.147 | 0.265 | 127/160 (79%) | 54/160 (34%) | 68 | 0 | 92 | 2 | 90 | 68 |
| Cell D8 | 160 | 92/160 (58%) | cross-validated sieve always | 0.243 | 0.300 | 0.605 | 56/160 (35%) | 14/160 (9%) | 62 | 98 | 0 | – | – | – |
| Cell D8 | 160 | 92/160 (58%) | hybrid: formula, else cross-validated sieve | 0.212 | 0.269 | 0.603 | 76/160 (48%) | 29/160 (18%) | 39 | 29 | 92 | 69 | 23 | 68 |
| Cell het | 160 | 20/160 (12%) | formula always | 0.206 | 0.299 | 0.604 | 79/160 (49%) | 23/160 (14%) | 0 | 0 | 160 | – | – | – |
| Cell het | 160 | 20/160 (12%) | penalized sieve always | 0.218 | 0.268 | 0.504 | 70/160 (44%) | 19/160 (12%) | 84 | 76 | 0 | – | – | – |
| Cell het | 160 | 20/160 (12%) | hybrid: formula, else penalized sieve | 0.212 | 0.264 | 0.509 | 75/160 (47%) | 21/160 (13%) | 77 | 63 | 20 | 13 | 7 | 140 |
| Cell het | 160 | 20/160 (12%) | control-function spline always | 0.262 | 0.322 | 0.615 | 38/160 (24%) | 1/160 (1%) | 53 | 107 | 0 | – | – | – |
| Cell het | 160 | 20/160 (12%) | hybrid: formula, else control-function spline | 0.254 | 0.314 | 0.615 | 45/160 (28%) | 8/160 (5%) | 51 | 89 | 20 | 18 | 2 | 140 |
| Cell het | 160 | 20/160 (12%) | cross-validated sieve always | 0.219 | 0.266 | 0.550 | 73/160 (46%) | 18/160 (11%) | 84 | 76 | 0 | – | – | – |
| Cell het | 160 | 20/160 (12%) | hybrid: formula, else cross-validated sieve | 0.216 | 0.264 | 0.565 | 75/160 (47%) | 21/160 (13%) | 76 | 64 | 20 | 12 | 8 | 140 |
| Cell D2 | 160 | 52/160 (32%) | formula always | 0.179 | 0.204 | 0.384 | 92/160 (58%) | 40/160 (25%) | 0 | 0 | 160 | – | – | – |
| Cell D2 | 160 | 52/160 (32%) | penalized sieve always | 0.176 | 0.218 | 0.423 | 91/160 (57%) | 33/160 (21%) | 85 | 75 | 0 | – | – | – |
| Cell D2 | 160 | 52/160 (32%) | hybrid: formula, else penalized sieve | 0.150 | 0.190 | 0.408 | 108/160 (68%) | 42/160 (26%) | 68 | 40 | 52 | 35 | 17 | 108 |
| Cell D2 | 160 | 52/160 (32%) | control-function spline always | 0.162 | 0.176 | 0.276 | 109/160 (68%) | 24/160 (15%) | 87 | 73 | 0 | – | – | – |
| Cell D2 | 160 | 52/160 (32%) | hybrid: formula, else control-function spline | 0.164 | 0.173 | 0.276 | 107/160 (67%) | 26/160 (16%) | 67 | 41 | 52 | 32 | 20 | 108 |
| Cell D2 | 160 | 52/160 (32%) | cross-validated sieve always | 0.144 | 0.163 | 0.273 | 114/160 (71%) | 56/160 (35%) | 104 | 56 | 0 | – | – | – |
| Cell D2 | 160 | 52/160 (32%) | hybrid: formula, else cross-validated sieve | 0.148 | 0.166 | 0.273 | 111/160 (69%) | 50/160 (31%) | 81 | 27 | 52 | 29 | 23 | 108 |
| Cell strong8 | 160 | 92/160 (58%) | formula always | 0.164 | 0.258 | 0.615 | 92/160 (58%) | 44/160 (28%) | 0 | 0 | 160 | – | – | – |
| Cell strong8 | 160 | 92/160 (58%) | penalized sieve always | 0.131 | 0.159 | 0.287 | 123/160 (77%) | 44/160 (28%) | 107 | 53 | 0 | – | – | – |
| Cell strong8 | 160 | 92/160 (58%) | hybrid: formula, else penalized sieve | 0.133 | 0.160 | 0.287 | 124/160 (78%) | 50/160 (31%) | 61 | 7 | 92 | 46 | 46 | 68 |
| Cell strong8 | 160 | 92/160 (58%) | control-function spline always | 0.053 | 0.089 | 0.240 | 140/160 (88%) | 106/160 (66%) | 158 | 2 | 0 | – | – | – |
| Cell strong8 | 160 | 92/160 (58%) | hybrid: formula, else control-function spline | 0.112 | 0.124 | 0.251 | 136/160 (85%) | 72/160 (45%) | 68 | 0 | 92 | 2 | 90 | 68 |
| Cell strong8 | 160 | 92/160 (58%) | cross-validated sieve always | 0.141 | 0.178 | 0.380 | 109/160 (68%) | 55/160 (34%) | 114 | 46 | 0 | – | – | – |
| Cell strong8 | 160 | 92/160 (58%) | hybrid: formula, else cross-validated sieve | 0.141 | 0.178 | 0.380 | 114/160 (71%) | 51/160 (32%) | 60 | 8 | 92 | 38 | 54 | 68 |

The same on a fresh sample and for the derivative, switch on the amended verdict, all cells and by condition:

| Runs | N | Estimate | Fresh sample: median | 90th percentile | within 0.2 | Derivative: median | 90th percentile |
|---|---|---|---|---|---|---|---|
| All cells | 1120 | formula always | 0.203 | 0.655 | 550/1120 (49%) | 0.511 | 1.000 |
| All cells | 1120 | penalized sieve always | 0.197 | 0.533 | 566/1120 (51%) | 0.562 | 1.453 |
| All cells | 1120 | hybrid: formula, else penalized sieve | 0.176 | 0.486 | 636/1120 (57%) | 0.511 | 1.168 |
| All cells | 1120 | control-function spline always | 0.120 | 0.286 | 813/1120 (73%) | 0.266 | 0.629 |
| All cells | 1120 | hybrid: formula, else control-function spline | 0.135 | 0.291 | 803/1120 (72%) | 0.314 | 0.637 |
| All cells | 1120 | cross-validated sieve always | 0.200 | 0.519 | 558/1120 (50%) | 0.453 | 0.842 |
| All cells | 1120 | hybrid: formula, else cross-validated sieve | 0.189 | 0.510 | 596/1120 (53%) | 0.435 | 0.840 |
| The condition holds | 800 | formula always | 0.205 | 0.700 | 386/800 (48%) | 0.511 | 1.000 |
| The condition holds | 800 | penalized sieve always | 0.195 | 0.571 | 407/800 (51%) | 0.559 | 1.362 |
| The condition holds | 800 | hybrid: formula, else penalized sieve | 0.172 | 0.508 | 460/800 (58%) | 0.507 | 1.168 |
| The condition holds | 800 | control-function spline always | 0.082 | 0.243 | 676/800 (84%) | 0.225 | 0.618 |
| The condition holds | 800 | hybrid: formula, else control-function spline | 0.113 | 0.260 | 660/800 (82%) | 0.304 | 0.629 |
| The condition holds | 800 | cross-validated sieve always | 0.211 | 0.541 | 373/800 (47%) | 0.477 | 0.854 |
| The condition holds | 800 | hybrid: formula, else cross-validated sieve | 0.194 | 0.519 | 410/800 (51%) | 0.437 | 0.845 |
| The condition fails | 320 | formula always | 0.196 | 0.536 | 164/320 (51%) | 0.510 | 0.990 |
| The condition fails | 320 | penalized sieve always | 0.201 | 0.470 | 159/320 (50%) | 0.575 | 1.759 |
| The condition fails | 320 | hybrid: formula, else penalized sieve | 0.186 | 0.466 | 176/320 (55%) | 0.530 | 1.221 |
| The condition fails | 320 | control-function spline always | 0.215 | 0.447 | 137/320 (43%) | 0.354 | 0.663 |
| The condition fails | 320 | hybrid: formula, else control-function spline | 0.212 | 0.447 | 143/320 (45%) | 0.362 | 0.666 |
| The condition fails | 320 | cross-validated sieve always | 0.179 | 0.425 | 185/320 (58%) | 0.422 | 0.787 |
| The condition fails | 320 | hybrid: formula, else cross-validated sieve | 0.179 | 0.425 | 186/320 (58%) | 0.422 | 0.787 |

Where the formula is used and where it is not (switch on the amended verdict), error over the sample:

| Runs | Amended verdict | N | Formula within 0.2 | Median error: formula | penalized sieve | control-function spline | cross-validated sieve | Formula closer than: penalized sieve | control-function spline | cross-validated sieve |
|---|---|---|---|---|---|---|---|---|---|---|
| All cells | positive | 347 | 301/347 (87%) | 0.108 | 0.142 | 0.051 | 0.125 | 215/347 (62%) | 38/347 (11%) | 198/347 (57%) |
| All cells | not positive | 773 | 265/773 (34%) | 0.243 | 0.216 | 0.154 | 0.239 | 280/773 (36%) | 149/773 (19%) | 311/773 (40%) |
| All cells | not positive: report positive, withheld by the check | 290 | 119/290 (41%) | 0.220 | 0.194 | 0.166 | 0.197 | 101/290 (35%) | 90/290 (31%) | 95/290 (33%) |
| All cells | not positive: report discordant | 334 | 106/334 (32%) | 0.276 | 0.257 | 0.152 | 0.302 | 136/334 (41%) | 41/334 (12%) | 168/334 (50%) |
| All cells | not positive: selected formula rejected | 149 | 40/149 (27%) | 0.263 | 0.202 | 0.126 | 0.267 | 43/149 (29%) | 18/149 (12%) | 48/149 (32%) |
| The condition holds | positive | 300 | 256/300 (85%) | 0.111 | 0.142 | 0.046 | 0.129 | 183/300 (61%) | 5/300 (2%) | 171/300 (57%) |
| The condition holds | not positive | 500 | 139/500 (28%) | 0.260 | 0.224 | 0.106 | 0.275 | 161/500 (32%) | 2/500 (0%) | 206/500 (41%) |
| The condition holds | not positive: report positive, withheld by the check | 136 | 38/136 (28%) | 0.238 | 0.197 | 0.081 | 0.219 | 33/136 (24%) | 0/136 (0%) | 38/136 (28%) |
| The condition holds | not positive: report discordant | 256 | 76/256 (30%) | 0.276 | 0.258 | 0.127 | 0.329 | 104/256 (41%) | 1/256 (0%) | 133/256 (52%) |
| The condition holds | not positive: selected formula rejected | 108 | 25/108 (23%) | 0.327 | 0.199 | 0.114 | 0.292 | 24/108 (22%) | 1/108 (1%) | 35/108 (32%) |
| The condition fails | positive | 47 | 45/47 (96%) | 0.103 | 0.151 | 0.121 | 0.103 | 32/47 (68%) | 33/47 (70%) | 27/47 (57%) |
| The condition fails | not positive | 273 | 126/273 (46%) | 0.215 | 0.203 | 0.221 | 0.193 | 119/273 (44%) | 147/273 (54%) | 105/273 (38%) |
| The condition fails | not positive: report positive, withheld by the check | 154 | 81/154 (53%) | 0.192 | 0.183 | 0.214 | 0.171 | 68/154 (44%) | 90/154 (58%) | 57/154 (37%) |
| The condition fails | not positive: report discordant | 78 | 30/78 (38%) | 0.278 | 0.252 | 0.268 | 0.258 | 32/78 (41%) | 40/78 (51%) | 35/78 (45%) |
| The condition fails | not positive: selected formula rejected | 41 | 15/41 (37%) | 0.221 | 0.223 | 0.211 | 0.199 | 19/41 (46%) | 17/41 (41%) | 13/41 (32%) |

## 5. The distance of the report and the accuracy measure of the evaluations

For the selected function f_hat of the method against the law f0, on the sample of the run. A: the accuracy measure of the evaluations, RMS(f_hat - f0)/sd(f0), no trimming. B: the report's distance applied to the pair (f_hat, f0): the 5% largest squared differences dropped, divided by the sd of f_hat over the sample floored at 0.1 sd(y). C: as B with 10% dropped, the distance in the statement that the verdict carries in the theory (its factor 1.03 on the threshold is not applied). B' and C' use the sd of the law in place of that of f_hat, to separate the trimming from the normalization. The function is the selected formula at the constants of the record; the report's reference is a two-step refit of the same form, which can differ slightly. "Disagree at 0.2" counts the runs in which one measure is at most 0.2 and the other is not; since trimming can only lower a distance, nearly all disagreements are runs that the trimmed measure calls within 0.2 and the untrimmed does not.

| Evaluation | Runs | N | A within 0.2 | B within 0.2 | A and B disagree | B within, A not | A within, B not | C within 0.2 | A and C disagree | C within, A not | A within, C not | B' within 0.2 (5%, sd of the law) | C' within 0.2 (10%, sd of the law) | Median A | B | C | Median sd(f_hat)/sd(f0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | 320 | 249/320 (78%) | 276/320 (86%) | 27/320 (8%) | 27 | 0 | 276/320 (86%) | 27/320 (8%) | 27 | 0 | 274/320 (86%) | 276/320 (86%) | 0.052 | 0.032 | 0.030 | 1.013 |
| 1 | held-out laws | 80 | 78/80 (98%) | 78/80 (98%) | 0/80 (0%) | 0 | 0 | 78/80 (98%) | 0/80 (0%) | 0 | 0 | 78/80 (98%) | 78/80 (98%) | 0.067 | 0.043 | 0.040 | 1.008 |
| 1 | random laws of the grammar (12) | 288 | 196/288 (68%) | 211/288 (73%) | 17/288 (6%) | 16 | 1 | 221/288 (77%) | 25/288 (9%) | 25 | 0 | 215/288 (75%) | 219/288 (76%) | 0.124 | 0.095 | 0.086 | 1.004 |
| 2 | laws outside the class, n = 2,000 | 440 | 258/440 (59%) | 296/440 (67%) | 38/440 (9%) | 38 | 0 | 323/440 (73%) | 65/440 (15%) | 65 | 0 | 297/440 (68%) | 322/440 (73%) | 0.174 | 0.142 | 0.124 | 0.992 |
| 2 | laws outside the class, n = 8,000 | 88 | 70/88 (80%) | 72/88 (82%) | 2/88 (2%) | 2 | 0 | 75/88 (85%) | 5/88 (6%) | 5 | 0 | 72/88 (82%) | 75/88 (85%) | 0.121 | 0.107 | 0.098 | 0.996 |
| 2 | new random laws of the grammar (30) | 180 | 100/180 (56%) | 125/180 (69%) | 25/180 (14%) | 25 | 0 | 127/180 (71%) | 27/180 (15%) | 27 | 0 | 123/180 (68%) | 128/180 (71%) | 0.176 | 0.146 | 0.132 | 0.987 |
| 3 | textbook laws | 128 | 118/128 (92%) | 128/128 (100%) | 10/128 (8%) | 10 | 0 | 128/128 (100%) | 10/128 (8%) | 10 | 0 | 128/128 (100%) | 128/128 (100%) | 0.021 | 0.014 | 0.012 | 0.999 |
| 3 | laws outside the class | 384 | 189/384 (49%) | 193/384 (50%) | 4/384 (1%) | 4 | 0 | 201/384 (52%) | 12/384 (3%) | 12 | 0 | 195/384 (51%) | 202/384 (53%) | 0.242 | 0.199 | 0.171 | 0.974 |
| 4 | textbook laws | 96 | 76/96 (79%) | 89/96 (93%) | 13/96 (14%) | 13 | 0 | 92/96 (96%) | 16/96 (17%) | 16 | 0 | 86/96 (90%) | 94/96 (98%) | 0.028 | 0.021 | 0.019 | 1.007 |
| 4 | laws outside the class | 288 | 119/288 (41%) | 138/288 (48%) | 19/288 (7%) | 19 | 0 | 144/288 (50%) | 25/288 (9%) | 25 | 0 | 137/288 (48%) | 145/288 (50%) | 0.265 | 0.224 | 0.204 | 0.984 |
| 5 | textbook laws | 140 | 128/140 (91%) | 140/140 (100%) | 12/140 (9%) | 12 | 0 | 140/140 (100%) | 12/140 (9%) | 12 | 0 | 140/140 (100%) | 140/140 (100%) | 0.016 | 0.012 | 0.010 | 1.006 |
| 5 | laws outside the class | 1120 | 566/1120 (51%) | 672/1120 (60%) | 110/1120 (10%) | 108 | 2 | 758/1120 (68%) | 192/1120 (17%) | 192 | 0 | 684/1120 (61%) | 761/1120 (68%) | 0.197 | 0.158 | 0.145 | 0.998 |
| 5 | laws outside the class; cell strong | 160 | 88/160 (55%) | 95/160 (59%) | 11/160 (7%) | 9 | 2 | 107/160 (67%) | 19/160 (12%) | 19 | 0 | 99/160 (62%) | 110/160 (69%) | 0.180 | 0.157 | 0.150 | 1.000 |
| 5 | laws outside the class; cell D9 | 160 | 83/160 (52%) | 92/160 (58%) | 9/160 (6%) | 9 | 0 | 105/160 (66%) | 22/160 (14%) | 22 | 0 | 94/160 (59%) | 106/160 (66%) | 0.198 | 0.164 | 0.153 | 0.992 |
| 5 | laws outside the class; cell D7 | 160 | 57/160 (36%) | 90/160 (56%) | 33/160 (21%) | 33 | 0 | 99/160 (62%) | 42/160 (26%) | 42 | 0 | 90/160 (56%) | 100/160 (62%) | 0.261 | 0.169 | 0.152 | 0.987 |
| 5 | laws outside the class; cell D8 | 160 | 75/160 (47%) | 90/160 (56%) | 15/160 (9%) | 15 | 0 | 100/160 (62%) | 25/160 (16%) | 25 | 0 | 92/160 (58%) | 98/160 (61%) | 0.212 | 0.170 | 0.153 | 0.998 |
| 5 | laws outside the class; cell het | 160 | 79/160 (49%) | 95/160 (59%) | 16/160 (10%) | 16 | 0 | 109/160 (68%) | 30/160 (19%) | 30 | 0 | 96/160 (60%) | 105/160 (66%) | 0.206 | 0.154 | 0.141 | 1.016 |
| 5 | laws outside the class; cell D2 | 160 | 92/160 (58%) | 110/160 (69%) | 18/160 (11%) | 18 | 0 | 125/160 (78%) | 33/160 (21%) | 33 | 0 | 110/160 (69%) | 126/160 (79%) | 0.179 | 0.143 | 0.132 | 1.003 |
| 5 | laws outside the class; cell strong8 | 160 | 92/160 (58%) | 100/160 (62%) | 8/160 (5%) | 8 | 0 | 113/160 (71%) | 21/160 (13%) | 21 | 0 | 103/160 (64%) | 116/160 (72%) | 0.164 | 0.150 | 0.137 | 0.993 |
| 5 | laws outside the class; report positive | 637 | 420/637 (66%) | 473/637 (74%) | 53/637 (8%) | 53 | 0 | 521/637 (82%) | 101/637 (16%) | 101 | 0 | 479/637 (75%) | 517/637 (81%) | 0.142 | 0.117 | 0.107 | 0.999 |
| 5 | laws outside the class; amended positive | 347 | 301/347 (87%) | 312/347 (90%) | 11/347 (3%) | 11 | 0 | 318/347 (92%) | 17/347 (5%) | 17 | 0 | 314/347 (90%) | 317/347 (91%) | 0.108 | 0.090 | 0.084 | 1.002 |

The positive verdicts recounted with each measure of "right" (the verdict is unchanged; only the yardstick for the selected function changes):

| Evaluation | Runs | Verdict | Positive | Right by A (untrimmed, sd of the law) | by B (5%, sd of f_hat) | by C (10%, sd of f_hat) |
|---|---|---|---|---|---|---|
| 1 | textbook laws | report | 184 | 179/184 (97%) | 184/184 (100%) | 184/184 (100%) |
| 1 | textbook laws | amended (development) | 179 | 177/179 (99%) | 179/179 (100%) | 179/179 (100%) |
| 1 | held-out laws | report | 50 | 50/50 (100%) | 50/50 (100%) | 50/50 (100%) |
| 1 | held-out laws | amended (development) | 50 | 50/50 (100%) | 50/50 (100%) | 50/50 (100%) |
| 1 | random laws of the grammar (12) | report | 137 | 123/137 (90%) | 132/137 (96%) | 134/137 (98%) |
| 1 | random laws of the grammar (12) | amended (development) | 119 | 116/119 (97%) | 119/119 (100%) | 119/119 (100%) |
| 2 | laws outside the class, n = 2,000 | report | 200 | 161/200 (80%) | 171/200 (86%) | 177/200 (88%) |
| 2 | laws outside the class, n = 2,000 | amended (development) | 113 | 111/113 (98%) | 113/113 (100%) | 113/113 (100%) |
| 2 | laws outside the class, n = 8,000 | report | 48 | 46/48 (96%) | 46/48 (96%) | 46/48 (96%) |
| 2 | laws outside the class, n = 8,000 | amended (development) | 42 | 42/42 (100%) | 42/42 (100%) | 42/42 (100%) |
| 2 | new random laws of the grammar (30) | report | 57 | 51/57 (89%) | 53/57 (93%) | 53/57 (93%) |
| 2 | new random laws of the grammar (30) | amended (development) | 51 | 48/51 (94%) | 50/51 (98%) | 50/51 (98%) |
| 3 | textbook laws | report | 78 | 77/78 (99%) | 78/78 (100%) | 78/78 (100%) |
| 3 | textbook laws | amended | 67 | 67/67 (100%) | 67/67 (100%) | 67/67 (100%) |
| 3 | laws outside the class | report | 201 | 155/201 (77%) | 157/201 (78%) | 159/201 (79%) |
| 3 | laws outside the class | amended | 101 | 98/101 (97%) | 99/101 (98%) | 100/101 (99%) |
| 4 | textbook laws | report | 50 | 50/50 (100%) | 50/50 (100%) | 50/50 (100%) |
| 4 | textbook laws | amended | 36 | 36/36 (100%) | 36/36 (100%) | 36/36 (100%) |
| 4 | laws outside the class | report | 96 | 70/96 (73%) | 75/96 (78%) | 77/96 (80%) |
| 4 | laws outside the class | amended | 53 | 50/53 (94%) | 52/53 (98%) | 52/53 (98%) |
| 5 | textbook laws | report | 88 | 83/88 (94%) | 88/88 (100%) | 88/88 (100%) |
| 5 | textbook laws | amended | 81 | 78/81 (96%) | 81/81 (100%) | 81/81 (100%) |
| 5 | laws outside the class | report | 637 | 420/637 (66%) | 473/637 (74%) | 521/637 (82%) |
| 5 | laws outside the class | amended | 347 | 301/347 (87%) | 312/347 (90%) | 318/347 (92%) |

### 5.1 The error by region of the regressor

RMS(f_hat - f0) over the observations with x below the 10th percentile of the sample, between the 10th and the 90th, and above the 90th, each divided by the sd of the law over the whole sample (so the three are on the scale of A, and A squared is 0.1, 0.8 and 0.1 times their squares, summed).

| Evaluation | Runs | N | Median error: whole sample | below the 10th percentile | 10th to 90th | above the 90th | Within 0.2: whole sample | below the 10th | 10th to 90th | above the 90th | Within 0.2 between the 10th and 90th but not on the whole sample | Largest of the three regions: below | middle | above |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | 320 | 0.052 | 0.024 | 0.032 | 0.100 | 249/320 (78%) | 239/320 (75%) | 276/320 (86%) | 186/320 (58%) | 27 | 94 | 11 | 215 |
| 1 | held-out laws | 80 | 0.067 | 0.044 | 0.039 | 0.111 | 78/80 (98%) | 74/80 (92%) | 78/80 (98%) | 63/80 (79%) | 0 | 31 | 1 | 48 |
| 1 | random laws of the grammar (12) | 288 | 0.124 | 0.160 | 0.095 | 0.091 | 196/288 (68%) | 174/288 (60%) | 208/288 (72%) | 200/288 (69%) | 14 | 137 | 36 | 115 |
| 2 | laws outside the class, n = 2,000 | 440 | 0.174 | 0.186 | 0.136 | 0.161 | 258/440 (59%) | 235/440 (53%) | 295/440 (67%) | 247/440 (56%) | 48 | 198 | 65 | 177 |
| 2 | laws outside the class, n = 8,000 | 88 | 0.121 | 0.113 | 0.121 | 0.132 | 70/88 (80%) | 62/88 (70%) | 72/88 (82%) | 59/88 (67%) | 2 | 35 | 11 | 42 |
| 2 | new random laws of the grammar (30) | 180 | 0.176 | 0.180 | 0.139 | 0.127 | 100/180 (56%) | 91/180 (51%) | 119/180 (66%) | 106/180 (59%) | 21 | 76 | 30 | 74 |
| 3 | textbook laws | 128 | 0.021 | 0.008 | 0.013 | 0.047 | 118/128 (92%) | 125/128 (98%) | 128/128 (100%) | 105/128 (82%) | 10 | 15 | 7 | 106 |
| 3 | laws outside the class | 384 | 0.242 | 0.177 | 0.185 | 0.193 | 189/384 (49%) | 204/384 (53%) | 194/384 (51%) | 197/384 (51%) | 5 | 149 | 90 | 145 |
| 4 | textbook laws | 96 | 0.028 | 0.010 | 0.019 | 0.061 | 76/96 (79%) | 77/96 (80%) | 92/96 (96%) | 68/96 (71%) | 16 | 10 | 3 | 83 |
| 4 | laws outside the class | 288 | 0.265 | 0.323 | 0.206 | 0.288 | 119/288 (41%) | 105/288 (36%) | 133/288 (46%) | 109/288 (38%) | 20 | 109 | 41 | 138 |
| 5 | textbook laws | 140 | 0.016 | 0.003 | 0.010 | 0.034 | 128/140 (91%) | 134/140 (96%) | 140/140 (100%) | 120/140 (86%) | 12 | 17 | 4 | 119 |
| 5 | laws outside the class | 1120 | 0.197 | 0.151 | 0.171 | 0.213 | 566/1120 (51%) | 683/1120 (61%) | 649/1120 (58%) | 532/1120 (48%) | 87 | 332 | 251 | 537 |
| 5 | laws outside the class; family wave | 280 | 0.165 | 0.163 | 0.124 | 0.152 | 186/280 (66%) | 170/280 (61%) | 217/280 (78%) | 166/280 (59%) | 31 | 135 | 37 | 108 |
| 5 | laws outside the class; family step | 280 | 0.254 | 0.248 | 0.225 | 0.275 | 112/280 (40%) | 109/280 (39%) | 116/280 (41%) | 95/280 (34%) | 5 | 103 | 48 | 129 |
| 5 | laws outside the class; family level | 280 | 0.246 | 0.152 | 0.160 | 0.413 | 122/280 (44%) | 163/280 (58%) | 164/280 (59%) | 55/280 (20%) | 42 | 41 | 18 | 221 |
| 5 | laws outside the class; family bump | 280 | 0.188 | 0.082 | 0.167 | 0.093 | 146/280 (52%) | 241/280 (86%) | 152/280 (54%) | 216/280 (77%) | 9 | 53 | 148 | 79 |
| 5 | laws outside the class; report positive | 637 | 0.142 | 0.106 | 0.131 | 0.134 | 420/637 (66%) | 486/637 (76%) | 450/637 (71%) | 415/637 (65%) | 34 | 184 | 188 | 265 |
| 5 | laws outside the class; amended positive | 347 | 0.108 | 0.091 | 0.093 | 0.099 | 301/347 (87%) | 299/347 (86%) | 307/347 (88%) | 290/347 (84%) | 7 | 119 | 110 | 118 |
| 5 | laws outside the class; amended positive and farther than 0.2 | 46 | 0.284 | 0.089 | 0.284 | 0.090 | 0/46 (0%) | 34/46 (74%) | 7/46 (15%) | 31/46 (67%) | 7 | 6 | 30 | 10 |

## 7. Failures that the records show

Counted from the records of each evaluation, all runs included (for Evaluation 1 the 60 runs with two regressors, for Evaluation 5 the 160 second searches). A search or a scoring that fails is written to the record with its error and is tried again when the job is resumed, so a failure that was later repaired still shows as a record with an error.

| Evaluation (phase) | Search records | with an error | Scoring records | with an error | Analysis records | with an exception | Candidates scored | with a J that is not finite (refit failed or formula undefined) | Runs with at least one such candidate | Selected formula not finite on the sample | on the extrapolation grid | on the fresh sample | Errors of the other estimates not finite (baselines and other candidate sets; sample, fresh sample, derivative) | Check not computable (deviation not finite) | Whole-set verdict failed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 (12) | 748 | 0 | 748 | 0 | none kept | – | 25650 | 70 | 70 | 0 | 0 | not computed | – | – | – |
| 2 (14) | 708 | 0 | 708 | 0 | 708 | 0 | 13975 | 0 | 0 | 0 | 0 | 4 | 0 | – | – |
| 3 (15) | 512 | 0 | 512 | 0 | 512 | 0 | 10096 | 64 | 64 | 0 | 0 | not computed | 0 | 0 | – |
| 4 (16) | 384 | 0 | 384 | 0 | 384 | 0 | 7607 | 0 | 0 | 0 | 0 | not computed | 0 | 0 | – |
| 5 (17) | 1420 | 0 | 1420 | 0 | 1420 | 0 | 33992 | 253 | 253 | 0 | 0 | 4 | a: 8, e: 6 | 1 | 0 |

The candidates with a J that is not finite, by evaluation, candidate and design: evaluation 1, template 0.5*exp(0.5*x0), D2: 64; evaluation 1, a formula of a search, D5: 4; evaluation 1, a formula of a search, D1: 2; evaluation 3, template 0.5*exp(0.5*x0), D2: 64; evaluation 5, template 0.5*exp(0.5*x0), D8: 108; evaluation 5, template 0.5*exp(0.5*x0), D2: 108; evaluation 5, template 0.5*exp(0.5*x0), D7: 36; evaluation 5, a formula of a search, D1: 1. In the designs listed for the exponential template, templates alone therefore select among ten forms, and so does the template part of the method.

This phase: part `metrics`, 3552 records and 0 exceptions; the selection of templates alone is not finite on the sample in 0 runs and its deviation is not finite in 0. Part `tplreport`, 3552 records and 0 exceptions; templates left out of the report because their refit is not finite on the sample (10 expected per run, fewer checked): 392 runs.

What the records do not show. (i) A candidate whose refit fails in every start is scored with J = infinity and counted above, but a start that fails while another succeeds leaves no trace (`fit_gmm` keeps the best of the starts that return). (ii) A weight matrix that is singular or nearly so raises nothing: `inverse_sqrt` drops the directions with eigenvalues below 1e-10 of the largest, and the S statistic falls back to a pseudo-inverse when the solve fails; neither event is counted or logged. (iii) In the report, a candidate that cannot be parsed or whose refit is not finite on the sample is skipped without a record; the records of the evaluations keep the number of candidates in the confidence set (`n_in_set`), not the number tested. (iv) A formula that is finite on the sample but not at the trial constants of the S minimisation is given S = infinity at those constants; how often is not recorded. (v) Phase 12 kept no analysis file, so its exceptions, if any, would show only as scoring errors. (vi) The run logs (`logs/phase14_run.log` to `logs/phase17_run.log`, `logs/phase12-search.log`, `logs/phase12-compute.log`) contain no line marked ERROR.

