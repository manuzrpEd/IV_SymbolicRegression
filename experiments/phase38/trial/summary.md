# Phase 38: the procedure with a check of its condition — TRIAL seeds, not evidence

Written by `experiments/phase38.py --part analysis`. 12 of the 12 samples of the trial have all their records. The expectations are in expectations.md; the tables below are not expectations.

## The verdicts

| samples of | samples | formula reported | within 0.2 | check rejects (5%) | fallback to P |
|---|---|---|---|---|---|
| group A, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group B, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group C, condition holds | 2 | 0 of 2 (0%) | – | 1 of 2 (50%) | 0 of 2 (0%) |
| group N, condition holds | 2 | 2 of 2 (100%) | 1 of 2 (50%) | 0 of 2 (0%) | 0 of 2 (0%) |
| group A, condition fails | 3 | 2 of 3 (67%) | 1 of 2 (50%) | 1 of 3 (33%) | 1 of 3 (33%) |
| group B, condition fails | 2 | 0 of 2 (0%) | – | 2 of 2 (100%) | 1 of 2 (50%) |
| group C, condition fails | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group A, base | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group C, base | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 0 of 1 (0%) |
| group N, base | 1 | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group B, noisy | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group N, noisy | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group C, weak | 1 | 0 of 1 (0%) | – | 0 of 1 (0%) | 0 of 1 (0%) |
| group A, hfs2 | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group B, hfs5 | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 0 of 1 (0%) |
| group A, zdep | 1 | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group C, zdep | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group A, inter | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group B, inter | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group A, d = 1, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group B, d = 3, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group C, d = 1, condition holds | 1 | 0 of 1 (0%) | – | 1 of 1 (100%) | 0 of 1 (0%) |
| group C, d = 2, condition holds | 1 | 0 of 1 (0%) | – | 0 of 1 (0%) | 0 of 1 (0%) |
| group N, d = 1, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) |
| group N, d = 2, condition holds | 1 | 1 of 1 (100%) | 0 of 1 (0%) | 0 of 1 (0%) | 0 of 1 (0%) |

## Median function error

| samples of | procedure with the check | procedure | its formula, verdict ignored | procedure, lists only | control-function spline | GMM selection | sieve | penalized sieve | kernel IV | RKHS minimax | adaptive sieve | translog 2SLS | Cobb-Douglas 2SLS | translog, control function | Cobb-Douglas, control function | procedure, templates only | average by BIC | formula ignoring endogeneity | extended control function | distance rule | true form, control function | procedure, sample split | spline on half the sample | procedure, average by BIC where reported | spline, J one step up | spline, J two steps up | procedure, penalty on the structure | procedure with the check, average by BIC as fallback |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, condition holds | 0.037 | 0.037 | 0.037 | 0.037 | 0.037 | 0.051 | 0.068 | 0.046 | 0.062 | 0.068 | 0.073 | 0.068 | 0.037 | 0.041 | 0.037 | 0.037 | 0.037 | 0.354 | 0.037 | 0.051 | 0.037 | 0.046 | 0.046 | 0.037 | 0.041 | 0.042 | 0.037 | 0.037 |
| group B, condition holds | 0.061 | 0.061 | 0.061 | 0.254 | 0.254 | 0.095 | 0.414 | 0.410 | 0.535 | 0.407 | 0.392 | 0.480 | 0.721 | 0.468 | 0.720 | 0.254 | 0.063 | 0.315 | 0.288 | 0.254 | 0.061 | 0.182 | 0.315 | 0.063 | 0.258 | 0.263 | 0.061 | 0.061 |
| group C, condition holds | 0.177 | 0.177 | 0.376 | 0.177 | 0.177 | 0.613 | 0.755 | 0.461 | 0.550 | 0.344 | 0.378 | 0.865 | 0.726 | 0.704 | 0.717 | 0.177 | 0.376 | 0.704 | 0.262 | 0.177 | – | 0.178 | 0.178 | 0.177 | 0.143 | 0.123 | 0.177 | 0.177 |
| group N, condition holds | 0.182 | 0.182 | 0.182 | 0.146 | 0.164 | 0.257 | 0.287 | 0.243 | 0.182 | 0.372 | 0.388 | 0.219 | 0.206 | 0.214 | 0.213 | 0.171 | 0.162 | 0.869 | 0.206 | 0.171 | – | 0.243 | 0.193 | 0.162 | 0.135 | 0.179 | 0.164 | 0.182 |
| group A, condition fails | 0.153 | 0.100 | 0.069 | 0.100 | 0.100 | 0.153 | 0.159 | 0.287 | 0.296 | 0.203 | 0.196 | 0.284 | 0.527 | 0.271 | 0.527 | 0.100 | 0.068 | 0.224 | 0.161 | 0.100 | 0.039 | – | – | 0.100 | 0.101 | 0.102 | 0.100 | 0.068 |
| group B, condition fails | 0.163 | 0.268 | 0.145 | 0.268 | 0.268 | 0.197 | 0.195 | 0.212 | 0.222 | 0.192 | 0.231 | 0.399 | 0.663 | 0.436 | 0.723 | 0.268 | 0.145 | 0.492 | 0.335 | 0.268 | 0.086 | – | – | 0.268 | 0.220 | 0.218 | 0.268 | 0.194 |
| group C, condition fails | 0.281 | 0.128 | 0.258 | 0.128 | 0.128 | 0.281 | 0.298 | 0.267 | 0.311 | 0.288 | 0.281 | 0.292 | 0.387 | 0.286 | 0.386 | 0.128 | 0.258 | 0.360 | 0.132 | 0.128 | – | – | – | 0.128 | 0.103 | 0.098 | 0.128 | 0.258 |
| group A, base | 0.037 | 0.037 | 0.037 | 0.037 | 0.037 | 0.051 | 0.068 | 0.046 | 0.062 | 0.068 | 0.073 | 0.068 | 0.037 | 0.041 | 0.037 | 0.037 | 0.037 | 0.354 | 0.037 | 0.051 | 0.037 | 0.046 | 0.046 | 0.037 | 0.041 | 0.042 | 0.037 | 0.037 |
| group C, base | 0.155 | 0.155 | 0.224 | 0.155 | 0.155 | 0.483 | 0.869 | 0.278 | 0.336 | 0.199 | 0.181 | 0.793 | 0.808 | 0.792 | 0.808 | 0.155 | 0.224 | 0.635 | 0.158 | 0.155 | – | 0.178 | 0.178 | 0.155 | 0.102 | 0.077 | 0.155 | 0.155 |
| group N, base | 0.272 | 0.272 | 0.272 | 0.218 | 0.245 | 0.321 | 0.478 | 0.389 | 0.286 | 0.668 | 0.638 | 0.329 | 0.315 | 0.325 | 0.328 | 0.245 | 0.241 | 1.396 | 0.323 | 0.245 | – | 0.290 | 0.256 | 0.241 | 0.221 | 0.253 | 0.245 | 0.272 |
| group B, noisy | 0.061 | 0.061 | 0.061 | 0.254 | 0.254 | 0.095 | 0.414 | 0.410 | 0.535 | 0.407 | 0.392 | 0.480 | 0.721 | 0.468 | 0.720 | 0.254 | 0.063 | 0.315 | 0.288 | 0.254 | 0.061 | 0.182 | 0.315 | 0.063 | 0.258 | 0.263 | 0.061 | 0.061 |
| group N, noisy | 0.092 | 0.092 | 0.092 | 0.074 | 0.083 | 0.193 | 0.097 | 0.096 | 0.078 | 0.077 | 0.137 | 0.110 | 0.097 | 0.104 | 0.098 | 0.098 | 0.082 | 0.342 | 0.089 | 0.098 | – | 0.195 | 0.130 | 0.082 | 0.049 | 0.104 | 0.083 | 0.092 |
| group C, weak | 0.200 | 0.200 | 0.527 | 0.200 | 0.200 | 0.744 | 0.642 | 0.643 | 0.764 | 0.490 | 0.575 | 0.937 | 0.643 | 0.616 | 0.625 | 0.200 | 0.527 | 0.773 | 0.366 | 0.200 | – | – | – | 0.200 | 0.184 | 0.169 | 0.200 | 0.200 |
| group A, hfs2 | 0.026 | 0.026 | 0.026 | 0.026 | 0.057 | 0.101 | 0.156 | 0.287 | 0.359 | 0.203 | 0.122 | 0.277 | 0.564 | 0.271 | 0.568 | 0.026 | 0.026 | 0.210 | 0.057 | 0.057 | 0.026 | – | – | 0.026 | 0.057 | 0.057 | 0.026 | 0.026 |
| group B, hfs5 | 0.239 | 0.239 | 0.142 | 0.239 | 0.239 | 0.308 | 0.140 | 0.179 | 0.158 | 0.137 | 0.171 | 0.451 | 0.755 | 0.473 | 0.871 | 0.239 | 0.142 | 0.234 | 0.202 | 0.239 | 0.048 | – | – | 0.239 | 0.135 | 0.133 | 0.239 | 0.239 |
| group A, zdep | 0.494 | 0.494 | 0.494 | 0.605 | 0.605 | 0.277 | 0.274 | 0.259 | 0.245 | 1.021 | 0.403 | 0.336 | 0.270 | 0.454 | 0.277 | 0.605 | 0.494 | 1.305 | 0.509 | 0.605 | 0.395 | – | – | 0.494 | 0.612 | 0.621 | 0.494 | 0.494 |
| group C, zdep | 0.281 | 0.128 | 0.258 | 0.128 | 0.128 | 0.281 | 0.298 | 0.267 | 0.311 | 0.288 | 0.281 | 0.292 | 0.387 | 0.286 | 0.386 | 0.128 | 0.258 | 0.360 | 0.132 | 0.128 | – | – | – | 0.128 | 0.103 | 0.098 | 0.128 | 0.258 |
| group A, inter | 0.153 | 0.100 | 0.069 | 0.100 | 0.100 | 0.153 | 0.159 | 0.397 | 0.296 | 0.170 | 0.196 | 0.284 | 0.527 | 0.270 | 0.527 | 0.100 | 0.068 | 0.224 | 0.161 | 0.100 | 0.039 | – | – | 0.100 | 0.101 | 0.102 | 0.100 | 0.068 |
| group B, inter | 0.087 | 0.297 | 0.148 | 0.297 | 0.297 | 0.087 | 0.250 | 0.246 | 0.287 | 0.248 | 0.292 | 0.347 | 0.571 | 0.400 | 0.575 | 0.297 | 0.149 | 0.750 | 0.469 | 0.297 | 0.124 | – | – | 0.297 | 0.304 | 0.304 | 0.297 | 0.149 |
| group A, d = 1, condition holds | 0.037 | 0.037 | 0.037 | 0.037 | 0.037 | 0.051 | 0.068 | 0.046 | 0.062 | 0.068 | 0.073 | 0.068 | 0.037 | 0.041 | 0.037 | 0.037 | 0.037 | 0.354 | 0.037 | 0.051 | 0.037 | 0.046 | 0.046 | 0.037 | 0.041 | 0.042 | 0.037 | 0.037 |
| group B, d = 3, condition holds | 0.061 | 0.061 | 0.061 | 0.254 | 0.254 | 0.095 | 0.414 | 0.410 | 0.535 | 0.407 | 0.392 | 0.480 | 0.721 | 0.468 | 0.720 | 0.254 | 0.063 | 0.315 | 0.288 | 0.254 | 0.061 | 0.182 | 0.315 | 0.063 | 0.258 | 0.263 | 0.061 | 0.061 |
| group C, d = 1, condition holds | 0.155 | 0.155 | 0.224 | 0.155 | 0.155 | 0.483 | 0.869 | 0.278 | 0.336 | 0.199 | 0.181 | 0.793 | 0.808 | 0.792 | 0.808 | 0.155 | 0.224 | 0.635 | 0.158 | 0.155 | – | 0.178 | 0.178 | 0.155 | 0.102 | 0.077 | 0.155 | 0.155 |
| group C, d = 2, condition holds | 0.200 | 0.200 | 0.527 | 0.200 | 0.200 | 0.744 | 0.642 | 0.643 | 0.764 | 0.490 | 0.575 | 0.937 | 0.643 | 0.616 | 0.625 | 0.200 | 0.527 | 0.773 | 0.366 | 0.200 | – | – | – | 0.200 | 0.184 | 0.169 | 0.200 | 0.200 |
| group N, d = 1, condition holds | 0.092 | 0.092 | 0.092 | 0.074 | 0.083 | 0.193 | 0.097 | 0.096 | 0.078 | 0.077 | 0.137 | 0.110 | 0.097 | 0.104 | 0.098 | 0.098 | 0.082 | 0.342 | 0.089 | 0.098 | – | 0.195 | 0.130 | 0.082 | 0.049 | 0.104 | 0.083 | 0.092 |
| group N, d = 2, condition holds | 0.272 | 0.272 | 0.272 | 0.218 | 0.245 | 0.321 | 0.478 | 0.389 | 0.286 | 0.668 | 0.638 | 0.329 | 0.315 | 0.325 | 0.328 | 0.245 | 0.241 | 1.396 | 0.323 | 0.245 | – | 0.290 | 0.256 | 0.241 | 0.221 | 0.253 | 0.245 | 0.272 |

## Median elasticity error, RMS over the interior points

| samples of | procedure with the check | procedure | its formula, verdict ignored | procedure, lists only | control-function spline | GMM selection | sieve | penalized sieve | kernel IV | RKHS minimax | adaptive sieve | translog 2SLS | Cobb-Douglas 2SLS | translog, control function | Cobb-Douglas, control function | procedure, templates only | average by BIC | formula ignoring endogeneity | extended control function | distance rule | true form, control function | procedure, sample split | spline on half the sample | procedure, average by BIC where reported | spline, J one step up | spline, J two steps up | procedure, penalty on the structure | procedure with the check, average by BIC as fallback |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, condition holds | 0.043 | 0.043 | 0.043 | 0.043 | 0.043 | 0.058 | 0.079 | 0.057 | 0.079 | 0.092 | 0.075 | 0.084 | 0.042 | 0.046 | 0.043 | 0.043 | 0.043 | 0.414 | 0.043 | 0.058 | 0.043 | 0.052 | 0.052 | 0.043 | 0.051 | 0.048 | 0.043 | 0.043 |
| group B, condition holds | 0.060 | 0.060 | 0.060 | 0.293 | 0.293 | 0.094 | 0.417 | 0.417 | 0.507 | 0.599 | 0.339 | 0.491 | 0.648 | 0.481 | 0.648 | 0.293 | 0.062 | 0.285 | 0.307 | 0.293 | 0.060 | 0.143 | 0.332 | 0.062 | 0.296 | 0.354 | 0.060 | 0.060 |
| group C, condition holds | 0.383 | 0.383 | 0.816 | 0.383 | 0.383 | 1.398 | 2.300 | 0.853 | 1.043 | 0.918 | 0.594 | 1.888 | 1.781 | 1.718 | 1.781 | 0.383 | 0.816 | 1.386 | 0.472 | 0.383 | – | 0.521 | 0.521 | 0.383 | 0.388 | 0.358 | 0.383 | 0.383 |
| group N, condition holds | 0.143 | 0.143 | 0.143 | 0.098 | 0.121 | 0.197 | 0.161 | 0.154 | 0.130 | 0.172 | 0.105 | 0.161 | 0.154 | 0.158 | 0.155 | 0.151 | 0.123 | 0.700 | 0.129 | 0.151 | – | 0.194 | 0.162 | 0.123 | 0.058 | 0.209 | 0.121 | 0.143 |
| group A, condition fails | 0.059 | 0.035 | 0.017 | 0.035 | 0.036 | 0.044 | 0.050 | 0.115 | 0.057 | 0.121 | 0.063 | 0.099 | 0.162 | 0.068 | 0.164 | 0.035 | 0.017 | 0.085 | 0.059 | 0.036 | 0.010 | – | – | 0.035 | 0.050 | 0.058 | 0.035 | 0.017 |
| group B, condition fails | 0.611 | 0.664 | 0.970 | 0.664 | 0.664 | 1.244 | 0.752 | 0.716 | 0.643 | 0.497 | 0.559 | 1.315 | 1.841 | 1.265 | 1.817 | 0.664 | 0.965 | 0.808 | 0.638 | 0.664 | 0.146 | – | – | 0.664 | 0.300 | 0.275 | 0.664 | 0.650 |
| group C, condition fails | 0.686 | 0.333 | 0.621 | 0.333 | 0.333 | 0.686 | 0.618 | 0.588 | 0.646 | 0.568 | 0.610 | 0.632 | 0.721 | 0.643 | 0.721 | 0.333 | 0.621 | 0.640 | 0.315 | 0.333 | – | – | – | 0.333 | 0.223 | 0.190 | 0.333 | 0.621 |
| group A, base | 0.043 | 0.043 | 0.043 | 0.043 | 0.043 | 0.058 | 0.079 | 0.057 | 0.079 | 0.092 | 0.075 | 0.084 | 0.042 | 0.046 | 0.043 | 0.043 | 0.043 | 0.414 | 0.043 | 0.058 | 0.043 | 0.052 | 0.052 | 0.043 | 0.051 | 0.048 | 0.043 | 0.043 |
| group C, base | 0.489 | 0.489 | 0.869 | 0.489 | 0.489 | 1.607 | 3.517 | 0.622 | 0.910 | 0.745 | 0.501 | 2.388 | 2.479 | 2.410 | 2.478 | 0.489 | 0.869 | 1.656 | 0.485 | 0.489 | – | 0.521 | 0.521 | 0.489 | 0.542 | 0.432 | 0.489 | 0.489 |
| group N, base | 0.052 | 0.052 | 0.052 | 0.044 | 0.056 | 0.065 | 0.076 | 0.064 | 0.057 | 0.141 | 0.106 | 0.063 | 0.062 | 0.062 | 0.064 | 0.056 | 0.047 | 0.950 | 0.062 | 0.056 | – | 0.058 | 0.054 | 0.047 | 0.041 | 0.061 | 0.056 | 0.052 |
| group B, noisy | 0.060 | 0.060 | 0.060 | 0.293 | 0.293 | 0.094 | 0.417 | 0.417 | 0.507 | 0.599 | 0.339 | 0.491 | 0.648 | 0.481 | 0.648 | 0.293 | 0.062 | 0.285 | 0.307 | 0.293 | 0.060 | 0.143 | 0.332 | 0.062 | 0.296 | 0.354 | 0.060 | 0.060 |
| group N, noisy | 0.234 | 0.234 | 0.234 | 0.152 | 0.186 | 0.330 | 0.246 | 0.245 | 0.202 | 0.203 | 0.105 | 0.259 | 0.246 | 0.254 | 0.246 | 0.246 | 0.198 | 0.450 | 0.197 | 0.246 | – | 0.330 | 0.271 | 0.198 | 0.075 | 0.357 | 0.186 | 0.234 |
| group C, weak | 0.277 | 0.277 | 0.764 | 0.277 | 0.277 | 1.189 | 1.083 | 1.084 | 1.175 | 1.092 | 0.687 | 1.388 | 1.084 | 1.026 | 1.083 | 0.277 | 0.764 | 1.116 | 0.458 | 0.277 | – | – | – | 0.277 | 0.235 | 0.284 | 0.277 | 0.277 |
| group A, hfs2 | 0.007 | 0.007 | 0.007 | 0.007 | 0.036 | 0.020 | 0.073 | 0.130 | 0.057 | 0.121 | 0.044 | 0.102 | 0.301 | 0.092 | 0.175 | 0.007 | 0.007 | 0.085 | 0.033 | 0.036 | 0.007 | – | – | 0.007 | 0.048 | 0.058 | 0.007 | 0.007 |
| group B, hfs5 | 1.210 | 1.210 | 1.840 | 1.210 | 1.210 | 2.475 | 1.413 | 1.337 | 1.161 | 0.867 | 1.000 | 2.498 | 3.484 | 2.383 | 3.434 | 1.210 | 1.840 | 1.394 | 1.090 | 1.210 | 0.265 | – | – | 1.210 | 0.478 | 0.425 | 1.210 | 1.210 |
| group A, zdep | 0.118 | 0.118 | 0.118 | 0.134 | 0.134 | 0.044 | 0.049 | 0.047 | 0.042 | 0.417 | 0.063 | 0.059 | 0.048 | 0.063 | 0.049 | 0.134 | 0.118 | 0.201 | 0.111 | 0.134 | 0.061 | – | – | 0.118 | 0.149 | 0.209 | 0.118 | 0.118 |
| group C, zdep | 0.686 | 0.333 | 0.621 | 0.333 | 0.333 | 0.686 | 0.618 | 0.588 | 0.646 | 0.568 | 0.610 | 0.632 | 0.721 | 0.643 | 0.721 | 0.333 | 0.621 | 0.640 | 0.315 | 0.333 | – | – | – | 0.333 | 0.223 | 0.190 | 0.333 | 0.621 |
| group A, inter | 0.059 | 0.035 | 0.017 | 0.035 | 0.035 | 0.059 | 0.050 | 0.115 | 0.057 | 0.062 | 0.063 | 0.099 | 0.162 | 0.068 | 0.164 | 0.035 | 0.017 | 0.052 | 0.059 | 0.035 | 0.010 | – | – | 0.035 | 0.050 | 0.052 | 0.035 | 0.017 |
| group B, inter | 0.012 | 0.118 | 0.100 | 0.118 | 0.118 | 0.012 | 0.090 | 0.094 | 0.125 | 0.126 | 0.118 | 0.132 | 0.197 | 0.147 | 0.200 | 0.118 | 0.090 | 0.223 | 0.186 | 0.118 | 0.027 | – | – | 0.118 | 0.122 | 0.126 | 0.118 | 0.090 |
| group A, d = 1, condition holds | 0.043 | 0.043 | 0.043 | 0.043 | 0.043 | 0.058 | 0.079 | 0.057 | 0.079 | 0.092 | 0.075 | 0.084 | 0.042 | 0.046 | 0.043 | 0.043 | 0.043 | 0.414 | 0.043 | 0.058 | 0.043 | 0.052 | 0.052 | 0.043 | 0.051 | 0.048 | 0.043 | 0.043 |
| group B, d = 3, condition holds | 0.060 | 0.060 | 0.060 | 0.293 | 0.293 | 0.094 | 0.417 | 0.417 | 0.507 | 0.599 | 0.339 | 0.491 | 0.648 | 0.481 | 0.648 | 0.293 | 0.062 | 0.285 | 0.307 | 0.293 | 0.060 | 0.143 | 0.332 | 0.062 | 0.296 | 0.354 | 0.060 | 0.060 |
| group C, d = 1, condition holds | 0.489 | 0.489 | 0.869 | 0.489 | 0.489 | 1.607 | 3.517 | 0.622 | 0.910 | 0.745 | 0.501 | 2.388 | 2.479 | 2.410 | 2.478 | 0.489 | 0.869 | 1.656 | 0.485 | 0.489 | – | 0.521 | 0.521 | 0.489 | 0.542 | 0.432 | 0.489 | 0.489 |
| group C, d = 2, condition holds | 0.277 | 0.277 | 0.764 | 0.277 | 0.277 | 1.189 | 1.083 | 1.084 | 1.175 | 1.092 | 0.687 | 1.388 | 1.084 | 1.026 | 1.083 | 0.277 | 0.764 | 1.116 | 0.458 | 0.277 | – | – | – | 0.277 | 0.235 | 0.284 | 0.277 | 0.277 |
| group N, d = 1, condition holds | 0.234 | 0.234 | 0.234 | 0.152 | 0.186 | 0.330 | 0.246 | 0.245 | 0.202 | 0.203 | 0.105 | 0.259 | 0.246 | 0.254 | 0.246 | 0.246 | 0.198 | 0.450 | 0.197 | 0.246 | – | 0.330 | 0.271 | 0.198 | 0.075 | 0.357 | 0.186 | 0.234 |
| group N, d = 2, condition holds | 0.052 | 0.052 | 0.052 | 0.044 | 0.056 | 0.065 | 0.076 | 0.064 | 0.057 | 0.141 | 0.106 | 0.063 | 0.062 | 0.062 | 0.064 | 0.056 | 0.047 | 0.950 | 0.062 | 0.056 | – | 0.058 | 0.054 | 0.047 | 0.041 | 0.061 | 0.056 | 0.052 |

## F3 closer / farther than F and than P (function error)

| samples of | than F | than P | than the spline |
|---|---|---|---|
| group A, condition holds | 0 / 0 | 1 / 0 | 0 / 0 |
| group B, condition holds | 0 / 0 | 1 / 0 | 1 / 0 |
| group C, condition holds | 0 / 0 | 2 / 0 | 0 / 0 |
| group N, condition holds | 0 / 0 | 2 / 0 | 0 / 2 |
| group A, condition fails | 0 / 1 | 1 / 1 | 2 / 1 |
| group B, condition fails | 1 / 0 | 1 / 0 | 1 / 0 |
| group C, condition fails | 0 / 1 | 0 / 0 | 0 / 1 |
| group A, base | 0 / 0 | 1 / 0 | 0 / 0 |
| group C, base | 0 / 0 | 1 / 0 | 0 / 0 |
| group N, base | 0 / 0 | 1 / 0 | 0 / 1 |
| group B, noisy | 0 / 0 | 1 / 0 | 1 / 0 |
| group N, noisy | 0 / 0 | 1 / 0 | 0 / 1 |
| group C, weak | 0 / 0 | 1 / 0 | 0 / 0 |
| group A, hfs2 | 0 / 0 | 1 / 0 | 1 / 0 |
| group B, hfs5 | 0 / 0 | 1 / 0 | 0 / 0 |
| group A, zdep | 0 / 0 | 0 / 1 | 1 / 0 |
| group C, zdep | 0 / 1 | 0 / 0 | 0 / 1 |
| group A, inter | 0 / 1 | 0 / 0 | 0 / 1 |
| group B, inter | 1 / 0 | 0 / 0 | 1 / 0 |
| group A, d = 1, condition holds | 0 / 0 | 1 / 0 | 0 / 0 |
| group B, d = 3, condition holds | 0 / 0 | 1 / 0 | 1 / 0 |
| group C, d = 1, condition holds | 0 / 0 | 1 / 0 | 0 / 0 |
| group C, d = 2, condition holds | 0 / 0 | 1 / 0 | 0 / 0 |
| group N, d = 1, condition holds | 0 / 0 | 1 / 0 | 0 / 1 |
| group N, d = 2, condition holds | 0 / 0 | 1 / 0 | 0 / 1 |

## The sample split (cells base and noisy): H's verdicts, and H closer / farther than the spline on the same half and than F

| samples of | samples | H reports a formula | within 0.2 | than the spline on the half | than F (whole sample) |
|---|---|---|---|---|---|
| group A, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 / 0 | 0 / 1 |
| group B, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 1 / 0 | 0 / 1 |
| group C, condition holds | 1 | 0 of 1 (0%) | – | 0 / 0 | 0 / 1 |
| group N, condition holds | 2 | 2 of 2 (100%) | 1 of 2 (50%) | 0 / 2 | 0 / 2 |
| group A, base | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 / 0 | 0 / 1 |
| group C, base | 1 | 0 of 1 (0%) | – | 0 / 0 | 0 / 1 |
| group N, base | 1 | 1 of 1 (100%) | 0 of 1 (0%) | 0 / 1 | 0 / 1 |
| group B, noisy | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 1 / 0 | 0 / 1 |
| group N, noisy | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 / 1 | 0 / 1 |
| group A, d = 1, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 / 0 | 0 / 1 |
| group B, d = 3, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 1 / 0 | 0 / 1 |
| group C, d = 1, condition holds | 1 | 0 of 1 (0%) | – | 0 / 0 | 0 / 1 |
| group N, d = 1, condition holds | 1 | 1 of 1 (100%) | 1 of 1 (100%) | 0 / 1 | 0 / 1 |
| group N, d = 2, condition holds | 1 | 1 of 1 (100%) | 0 of 1 (0%) | 0 / 1 | 0 / 1 |

## Coverage of nominal 95% intervals for the elasticity at the median point

| samples of | bootstrap of the formula, reported | spline's bootstrap, where no formula | either, as reported | sample split, reported |
|---|---|---|---|---|
| group A, condition holds | 1 of 1 (100%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group B, condition holds | 3 of 3 (100%) | – | 3 of 3 (100%) | 2 of 3 (67%) |
| group C, condition holds | – | 2 of 3 (67%) | 2 of 3 (67%) | – |
| group N, condition holds | 2 of 3 (67%) | – | 2 of 3 (67%) | 2 of 3 (67%) |
| group A, condition fails | 5 of 5 (100%) | 3 of 3 (100%) | 8 of 8 (100%) | – |
| group B, condition fails | – | 2 of 3 (67%) | 2 of 3 (67%) | – |
| group C, condition fails | – | 2 of 3 (67%) | 2 of 3 (67%) | – |
| group A, base | 1 of 1 (100%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group C, base | – | 0 of 1 (0%) | 0 of 1 (0%) | – |
| group N, base | 2 of 2 (100%) | – | 2 of 2 (100%) | 2 of 2 (100%) |
| group B, noisy | 3 of 3 (100%) | – | 3 of 3 (100%) | 2 of 3 (67%) |
| group N, noisy | 0 of 1 (0%) | – | 0 of 1 (0%) | 0 of 1 (0%) |
| group C, weak | – | 2 of 2 (100%) | 2 of 2 (100%) | – |
| group A, hfs2 | 3 of 3 (100%) | – | 3 of 3 (100%) | – |
| group B, hfs5 | – | 0 of 1 (0%) | 0 of 1 (0%) | – |
| group A, zdep | 2 of 2 (100%) | – | 2 of 2 (100%) | – |
| group C, zdep | – | 2 of 3 (67%) | 2 of 3 (67%) | – |
| group A, inter | – | 3 of 3 (100%) | 3 of 3 (100%) | – |
| group B, inter | – | 2 of 2 (100%) | 2 of 2 (100%) | – |
| group A, d = 1, condition holds | 1 of 1 (100%) | – | 1 of 1 (100%) | 1 of 1 (100%) |
| group B, d = 3, condition holds | 3 of 3 (100%) | – | 3 of 3 (100%) | 2 of 3 (67%) |
| group C, d = 1, condition holds | – | 0 of 1 (0%) | 0 of 1 (0%) | – |
| group C, d = 2, condition holds | – | 2 of 2 (100%) | 2 of 2 (100%) | – |
| group N, d = 1, condition holds | 0 of 1 (0%) | – | 0 of 1 (0%) | 0 of 1 (0%) |
| group N, d = 2, condition holds | 2 of 2 (100%) | – | 2 of 2 (100%) | 2 of 2 (100%) |

## Coverage of the bootstrap of the reported formula: the median point, the average over the interior, the quartile points

| samples of | median point | interior average | 25th percentiles | 75th percentiles |
|---|---|---|---|---|
| group A, condition holds | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) |
| group B, condition holds | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) |
| group C, condition holds | – | – | – | – |
| group N, condition holds | 2 of 3 (67%) | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) |
| group A, condition fails | 5 of 5 (100%) | 3 of 5 (60%) | 3 of 5 (60%) | 3 of 5 (60%) |
| group B, condition fails | – | – | – | – |
| group C, condition fails | – | – | – | – |
| group A, base | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) |
| group C, base | – | – | – | – |
| group N, base | 2 of 2 (100%) | 2 of 2 (100%) | 2 of 2 (100%) | 2 of 2 (100%) |
| group B, noisy | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) |
| group N, noisy | 0 of 1 (0%) | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) |
| group C, weak | – | – | – | – |
| group A, hfs2 | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) |
| group B, hfs5 | – | – | – | – |
| group A, zdep | 2 of 2 (100%) | 0 of 2 (0%) | 0 of 2 (0%) | 0 of 2 (0%) |
| group C, zdep | – | – | – | – |
| group A, inter | – | – | – | – |
| group B, inter | – | – | – | – |
| group A, d = 1, condition holds | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) |
| group B, d = 3, condition holds | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) | 3 of 3 (100%) |
| group C, d = 1, condition holds | – | – | – | – |
| group C, d = 2, condition holds | – | – | – | – |
| group N, d = 1, condition holds | 0 of 1 (0%) | 1 of 1 (100%) | 1 of 1 (100%) | 1 of 1 (100%) |
| group N, d = 2, condition holds | 2 of 2 (100%) | 2 of 2 (100%) | 2 of 2 (100%) | 2 of 2 (100%) |

## Records

- runs: 12 lines, 0 with an error
- analysis: 12 lines, 0 with an error
- candidates: 12 lines, 0 with an error
- formula: 12 lines, 0 with an error
- extras: 12 lines, 0 with an error
- split: 5 lines, 0 with an error
- samples in which the refit of the extras selected the formula of the record: 12 of 12

