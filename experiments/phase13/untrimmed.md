# Phase 13: the verdict of the identification report with the distance not trimmed

688 of the 688 one-regressor runs of Phase 12 (0 errors). Written by `experiments/phase13_untrimmed.py --report` from `phase13/untrimmed.jsonl`.

## What was computed

- For each run the data were drawn again from the run's seed and `identification_report` was called as in `phase12.compute` for arm c: the selected formula with its fitted constants, the candidates of the plain front and the templates (read from `phase12/arms.jsonl` in the stored order and spelling), the run's criterion, seed = the run's seed, defaults otherwise (level 0.95, tau = 0.2, bound 10).
- Reproduction of Phase 12: verdict, n_in_set, S_selected and max_distance (the last two to a relative 1e-9) equal those stored in `diagnostic` in 688/688 runs; the verdict alone in 688/688.
- Trimmed distance: RMS over the sample of (candidate − selected formula), the 5% largest squared differences dropped, divided by the sd of the selected formula (floored at 0.1 sd(y)). Untrimmed: the same over the whole sample. Each is taken at the candidate's S minimiser; the maximum is over the candidates the S test does not reject.
- Verdict (both definitions): rejected if S of the selected formula exceeds the critical value; otherwise discordant if the AR interval of a constant reaches the bound or a formula of the confidence set is more than tau = 0.2 away; otherwise concordant. Only the distance differs between the two definitions, so the rejected runs are the same and a run can only move from concordant to discordant.
- Form recovered, the error (`rel_error`: RMS(f_hat − f0)/sd(f0) on the sample) and "true form among the candidates" (`coverage`) are those of arm c in `phase12/arms.jsonl`.

## 1. The two verdicts

| Trimmed (Phase 12) \ Untrimmed | concordant | discordant | rejected | Total |
|---|---|---|---|---|
| concordant | 282 | 89 | 0 | 371 |
| discordant | 0 | 248 | 0 | 248 |
| rejected | 0 | 0 | 69 | 69 |
| Total | 282 | 337 | 69 | 688 |

## 2. Verdict with the trimmed distance (the definition of Phase 12)

| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |
|---|---|---|---|---|---|---|
| All one-regressor runs | concordant | 371 | 197/371 (53.1%) | 292/371 (78.7%) | 352/371 (94.9%) | 240/371 (64.7%) |
| All one-regressor runs | discordant | 248 | 54/248 (21.8%) | 59/248 (23.8%) | 142/248 (57.3%) | 130/248 (52.4%) |
| All one-regressor runs | rejected | 69 | 2/69 (2.9%) | 19/69 (27.5%) | 29/69 (42.0%) | 21/69 (30.4%) |

## 3. Verdict with the untrimmed distance

| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |
|---|---|---|---|---|---|---|
| All one-regressor runs | concordant | 282 | 173/282 (61.3%) | 250/282 (88.7%) | 277/282 (98.2%) | 181/282 (64.2%) |
| All one-regressor runs | discordant | 337 | 78/337 (23.1%) | 101/337 (30.0%) | 217/337 (64.4%) | 189/337 (56.1%) |
| All one-regressor runs | rejected | 69 | 2/69 (2.9%) | 19/69 (27.5%) | 29/69 (42.0%) | 21/69 (30.4%) |

## 4. The runs whose verdict changes

89 runs. Form recovered 24/89 (27.0%); within 0.1 sd 42/89 (47.2%); within 0.2 sd 75/89 (84.3%); true form among the candidates 59/89 (66.3%).

| Grid | Design | n | Form recovered | Within 0.2 sd of f0 |
|---|---|---|---|---|
| fresh | D1 | 12 | 7/12 (58.3%) | 10/12 (83.3%) |
| fresh | D2 | 2 | 0/2 (0.0%) | 0/2 (0.0%) |
| fresh | D3 | 34 | 8/34 (23.5%) | 33/34 (97.1%) |
| held | D1 | 7 | 3/7 (42.9%) | 7/7 (100.0%) |
| random | D1 | 18 | 6/18 (33.3%) | 14/18 (77.8%) |
| random | D9 | 16 | 0/16 (0.0%) | 11/16 (68.8%) |

## 5. Both definitions by group

### Trimmed

| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |
|---|---|---|---|---|---|---|
| Laws of the menu (fresh) | concordant | 184 | 146/184 (79.3%) | 157/184 (85.3%) | 179/184 (97.3%) | 184/184 (100.0%) |
| Laws of the menu (fresh) | discordant | 115 | 50/115 (43.5%) | 26/115 (22.6%) | 59/115 (51.3%) | 115/115 (100.0%) |
| Laws of the menu (fresh) | rejected | 21 | 2/21 (9.5%) | 7/21 (33.3%) | 11/21 (52.4%) | 21/21 (100.0%) |
| Laws off the menu (held + random) | concordant | 187 | 51/187 (27.3%) | 135/187 (72.2%) | 173/187 (92.5%) | 56/187 (29.9%) |
| Laws off the menu (held + random) | discordant | 133 | 4/133 (3.0%) | 33/133 (24.8%) | 83/133 (62.4%) | 15/133 (11.3%) |
| Laws off the menu (held + random) | rejected | 48 | 0/48 (0.0%) | 12/48 (25.0%) | 18/48 (37.5%) | 0/48 (0.0%) |
| Strong instruments (all but D5) | concordant | 371 | 197/371 (53.1%) | 292/371 (78.7%) | 352/371 (94.9%) | 240/371 (64.7%) |
| Strong instruments (all but D5) | discordant | 176 | 28/176 (15.9%) | 58/176 (33.0%) | 123/176 (69.9%) | 58/176 (33.0%) |
| Strong instruments (all but D5) | rejected | 61 | 1/61 (1.6%) | 19/61 (31.1%) | 29/61 (47.5%) | 13/61 (21.3%) |

### Untrimmed

| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |
|---|---|---|---|---|---|---|
| Laws of the menu (fresh) | concordant | 136 | 131/136 (96.3%) | 134/136 (98.5%) | 136/136 (100.0%) | 136/136 (100.0%) |
| Laws of the menu (fresh) | discordant | 163 | 65/163 (39.9%) | 49/163 (30.1%) | 102/163 (62.6%) | 163/163 (100.0%) |
| Laws of the menu (fresh) | rejected | 21 | 2/21 (9.5%) | 7/21 (33.3%) | 11/21 (52.4%) | 21/21 (100.0%) |
| Laws off the menu (held + random) | concordant | 146 | 42/146 (28.8%) | 116/146 (79.5%) | 141/146 (96.6%) | 45/146 (30.8%) |
| Laws off the menu (held + random) | discordant | 174 | 13/174 (7.5%) | 52/174 (29.9%) | 115/174 (66.1%) | 26/174 (14.9%) |
| Laws off the menu (held + random) | rejected | 48 | 0/48 (0.0%) | 12/48 (25.0%) | 18/48 (37.5%) | 0/48 (0.0%) |
| Strong instruments (all but D5) | concordant | 282 | 173/282 (61.3%) | 250/282 (88.7%) | 277/282 (98.2%) | 181/282 (64.2%) |
| Strong instruments (all but D5) | discordant | 265 | 52/265 (19.6%) | 100/265 (37.7%) | 198/265 (74.7%) | 117/265 (44.2%) |
| Strong instruments (all but D5) | rejected | 61 | 1/61 (1.6%) | 19/61 (31.1%) | 29/61 (47.5%) | 13/61 (21.3%) |

## 6. The parts of the verdict

Runs not rejected: 619. An AR interval reaches the bound in 35/619 (5.7%); a formula of the confidence set is more than 0.2 away by the trimmed distance in 227/619 (36.7%) and by the untrimmed distance in 323/619 (52.2%). Median of the maximum distance over the confidence set: trimmed 0.129, untrimmed 0.216.
