# Phase 20: the figure of the food-at-home Engel curve and its alternatives (not pre-specified)

Written by `experiments/phase20_figure.py`. File: `paper/figures/enigh_food_forms.pdf` (copy `experiments/phase20/enigh_food_forms.png`). All households, unweighted; log expenditure from 4.336 to 7.442 (1st to 99th percentile); vertical lines at the quartiles 5.428, 5.806, 6.207. No uncertainty band is drawn.

| Curve | Source | Line | Share: minimum to maximum on the interval | Elasticity: minimum to maximum | Active kinks |
|---|---|---|---|---|---|
| `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | phase17, unweighted: selected | solid black | 0.115 to 0.591 | -0.838 to 1.000 | 7.047 |
| `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` | phase17, weighted moments | thin grey | 0.110 to 0.601 | -0.934 to 1.000 | 7.094 |
| `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | phase17, weighted moments | thin grey | 0.135 to 0.579 | -0.798 to 1.000 | 6.884 |
| `-0.7655 + 6.486/Max(4.954, x0)` | the pool's selection of the paper | thin grey | 0.106 to 0.544 | -0.104 to 1.000 | 4.954 |
| `x0/(0.03598*exp(x0) + 4.452)` | phase20 stability, 1 | thin grey | 0.113 to 0.602 | 0.202 to 0.849 | – |
| `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` | phase20 stability, 1 | thin grey | 0.111 to 0.583 | 0.197 to 1.231 | 4.628 |
| `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` | phase20 stability, 1 | thin grey | 0.113 to 0.592 | 0.216 to 0.868 | 5.709 |
| `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` | phase20 stability, 1 | thin grey | 0.114 to 0.576 | 0.244 to 0.901 | 5.627 |
| `Max(0.1068, log(0.739551591588788**x0*(x0 + 2.44851547331046)))` | phase20 stability, 2 | thin grey | 0.107 to 0.606 | -0.826 to 1.000 | 7.138 |
| `2.212 - 1.056*log(Max(4.73272019918672, x0))` | phase20 stability, 4 | thin grey | 0.092 to 0.570 | -0.540 to 1.000 | 4.733 |
| `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | phase20 stability, 5 | thin grey | 0.114 to 0.591 | -0.843 to 1.000 | 7.049 |
| `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | phase20 stability, 5 | thin grey | 0.104 to 0.614 | -0.852 to 1.000 | 7.172 |
| `x0/(0.03598*exp(x0) + 4.452)` | phase20 stability, pooled | thin grey | 0.113 to 0.602 | 0.202 to 0.849 | – |
| `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` | phase20 stability, pooled | thin grey | 0.111 to 0.583 | 0.197 to 1.231 | 4.628 |
| `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` | phase20 stability, pooled | thin grey | 0.113 to 0.592 | 0.216 to 0.868 | 5.709 |
| `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` | phase20 stability, pooled | thin grey | 0.114 to 0.576 | 0.244 to 0.901 | 5.627 |
| `Max(0.1068, log(0.739551591586512**x0*(x0 + 2.44851547345486)))` | phase20 stability, pooled | thin grey | 0.107 to 0.606 | -0.826 to 1.000 | 7.138 |
| `2.212 - 1.056*log(Max(4.73272019842707, x0))` | phase20 stability, pooled | thin grey | 0.092 to 0.570 | -0.540 to 1.000 | 4.733 |
| `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | phase20 stability, pooled | thin grey | 0.114 to 0.591 | -0.843 to 1.000 | 7.049 |
| `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | phase20 stability, pooled | thin grey | 0.104 to 0.614 | -0.852 to 1.000 | 7.172 |
| sieve 2SLS | fit_sieve_iv, cross-validated | dashed | 0.106 to 0.542 | 0.088 to 1.061 | – |
| control-function spline | phase17.fit_cf_spline | dash-dotted | 0.095 to 0.663 | -0.166 to 0.656 | – |

Elasticity axis: -1.26 to 1.56; curves that leave it and are clipped: none.
