# Phase 20: the figure of the food-at-home Engel curve and its alternatives (not pre-specified)

Written by `experiments/phase20_figure.py`. File: `paper/figures/enigh_food_forms.pdf` (copy `experiments/phase20/enigh_food_forms.png`). All households, unweighted; log expenditure from 4.336 to 7.442 (1st to 99th percentile); vertical lines at the quartiles 5.428, 5.806, 6.207. No uncertainty band is drawn.

| Curve | Source | Line | Share: minimum to maximum on the interval | Elasticity: minimum to maximum | Active kinks |
|---|---|---|---|---|---|
| `x0/(0.03593*exp(x0) + 4.464)` | five searches pooled (phase20 stability): selected | thick solid black (highlighted) | 0.113 to 0.601 | 0.202 to 0.850 | – |
| `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | saved single search (phase17, unweighted): selected | dotted black | 0.115 to 0.591 | -0.838 to 1.000 | 7.047 |
| `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | saved search, unweighted; search 5; five searches pooled | thin grey | 0.114 to 0.591 | -0.843 to 1.000 | 7.049 |
| `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` | saved search, weighted moments | thin grey | 0.110 to 0.601 | -0.934 to 1.000 | 7.094 |
| `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | saved search, weighted moments | thin grey | 0.135 to 0.579 | -0.798 to 1.000 | 6.884 |
| `-0.7655 + 6.486/Max(4.954, x0)` | selection of the pool of four sources | thin grey | 0.106 to 0.544 | -0.104 to 1.000 | 4.954 |
| `x0/(0.03598*exp(x0) + 4.452)` | search 1; five searches pooled | thin grey | 0.113 to 0.602 | 0.202 to 0.849 | – |
| `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` | search 1; five searches pooled | thin grey | 0.111 to 0.583 | 0.197 to 1.231 | 4.628 |
| `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` | search 1; five searches pooled | thin grey | 0.113 to 0.592 | 0.216 to 0.868 | 5.709 |
| `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` | search 1; five searches pooled | thin grey | 0.114 to 0.576 | 0.244 to 0.901 | 5.627 |
| `Max(0.1068, log(0.739551591588788**x0*(x0 + 2.44851547331046)))` | search 2; five searches pooled | thin grey | 0.107 to 0.606 | -0.826 to 1.000 | 7.138 |
| `2.212 - 1.056*log(Max(4.73272019918672, x0))` | search 4; five searches pooled | thin grey | 0.092 to 0.570 | -0.540 to 1.000 | 4.733 |
| `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | search 5; five searches pooled | thin grey | 0.104 to 0.614 | -0.852 to 1.000 | 7.172 |
| sieve 2SLS | fit_sieve_iv, cross-validated | dashed | 0.106 to 0.542 | 0.088 to 1.061 | – |
| control-function spline | phase17.fit_cf_spline | dash-dotted | 0.095 to 0.663 | -0.166 to 0.656 | – |

11 other forms are drawn in grey; a form that several analyses do not reject, with constants equal to four significant digits, is drawn once and its row lists the analyses. The grey lines include the form of the pooled selection and the form of the saved search at the constants that minimize their S statistics, which differ from the constants of the selection step in the third digit and lie under the highlighted and the dotted line.

Elasticity axis: -1.26 to 1.56; curves that leave it and are clipped: none.
