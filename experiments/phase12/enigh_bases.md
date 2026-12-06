# Phase 12: the food-at-home Engel curve of ENIGH 2022 across instrument sets and household sizes

The candidates are those of the full-sample run of Phase 10; nothing is searched again. Distances are RMS over the households of the row, in standard deviations of the baseline function.

| Variant | Households | K | First-stage F | Selected formula | Verdict | S of the selection (critical) | Distance from the baseline function | Baseline form refitted: S | Working–Leser: S | Quadratic: S |
|---|---|---|---|---|---|---|---|---|---|---|
| K = 32 (the application) | 32007 | 32 | 579 | `-0.765479059248961 + 6.48644916128505/Max(4.95354572985356, x0)` | concordant | 30.1 (46.2) | 0.000 | 30.1 | 70.5 (rejected) | 54.2 (rejected) |
| K = 8 | 32007 | 8 | 2542 | `Max(0.123422838925488, -0.356718889666614*x0 + log(x0) + 0.673399039712836)` | concordant | 13.5 (15.5) | 0.158 | 11.1 | 50.5 (rejected) | 36.0 (rejected) |
| K = 16 | 32007 | 16 | 1193 | `Max(0.0830219354978074, -0.804571054897625 + 6.72007569455201/Max(5.02025648896682, x0))` | discordant | 7.3 (26.3) | 0.053 | 13.8 | 55.0 (rejected) | 38.4 (rejected) |
| K = 24 | 32007 | 24 | 780 | `-0.768724277166772 + 6.50658786590679/Max(4.96225870031179, x0)` | concordant | 19.5 (36.4) | 0.005 | 19.5 | 59.7 (rejected) | 43.9 (rejected) |
| K = 48 | 32007 | 48 | 382 | `Max(0.0820323758904249, -0.804261834199886 + 6.7172541427517/Max(5.02213732197023, x0))` | discordant | 34.9 (65.2) | 0.053 | 42.2 | 83.5 (rejected) | 66.9 (rejected) |
| three members or fewer | 13462 | 24 | 370 | `-0.757916869006394 + 6.27039613290473/Max(4.67322826887554, x0)` | concordant | 21.3 (36.4) | 0.270 | 21.3 | 52.8 (rejected) | 32.4 |
| four members | 10708 | 22 | 282 | `Max(0.105464113431609, -0.356549796962044*x0 + log(x0) + 0.684123752892223)` | concordant | 26.1 (33.9) | 0.186 | 19.2 | 42.3 (rejected) | 31.4 |
| five members or more | 7837 | 20 | 195 | `Max(0.133106208081709, -0.340426263148304*x0 + log(x0) + 0.607831713058996)` | discordant | 13.8 (31.4) | 0.325 | 10.2 | 16.7 | 16.4 |
