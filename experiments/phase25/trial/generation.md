# Phase 25: which generator of candidates has the true form — development on trial seeds, not evidence

Written by `experiments/phase25_generation.py --part report` from `phase25/trial/generation.jsonl`: 63 trial samples (seed indices 1990200+), 0 failed units. **Nothing here is a result**: two or three samples per law, laws and generators chosen during development. Worker-seconds were measured with 2 worker processes of 2 Julia threads on a laptop on which another job used 2 workers; they are relative.

Generators are defined in the docstring of the script. Every set includes the templates. "True form": a candidate reproduces the law to 1e-4 of its sd when its constants are refitted to the law. "Library-contained": a form of the compositional library reproduces the law (`contain.json`); for those laws the library generators say nothing about generalisation. Generation seconds: searches, first step and library fit of that generator; the refits of its candidates are in the next column.

## 0. The test laws

| d | law | formula | in the library | on the template list |
|---|---|---|---|---|
| 1 | g01 | `x0**0.4 - x0 + 2.2` | sum(lin,pow), sum(lin,spow), sum(pow,spow) | no |
| 1 | g02 | `exp((x0 - 2.6)/(x0 + 1.7))` | comp(exp,spow) | no |
| 1 | g03 | `2.5 + 1.06471073699243/x0**x0` | no | no |
| 1 | g04 | `log((x0 + 1.7)**(-2.9))` | one(slog), one0(slog), prod(pow,slog) | no |
| 1 | g05 | `(x0 + 0.693147180559945)**(0.434782608695652/x0**1.2)` | no | no |
| 1 | g06 | `1.49182469764127/(x0*(2.6**x0 + 2.22554092849247))` | no | no |
| 1 | g07 | `-1.4*(x0 + 2.2)**(1.1 - x0)` | no | no |
| 1 | g08 | `0.8**x0*(1.9 - x0) - 1.4` | no | no |
| 1 | log1p | `2.0*log(1 + 1.5*x0)` | one0(slog), sum(lin,slog), sum(log,slog) | no |
| 1 | shiftpower | `1.0 + 2.0*x0**0.4` | one0(pow), comp(pow,pow), comp(exp,log) | no |
| 2 | satpower | `3.0*x0/(1.2 + x0)*x1**0.4` | prod(sat,pow), prod(sat,spow) | no |
| 2 | loglin | `2.0*log(1 + 1.5*x0 + 0.8*x1)` | no | no |
| 2 | leontief | `1.0 + 1.2*log(x0) - 1.2*Max(log(x0/x1) - 0.4, 0)` | min(log,log), min(log,slog), min(slog,log) | no |
| 2 | h201 | `-0.916290731874155*log(x1)*log(x0 + 2.6)` | prod(slog,log), prod(slog,slog) | no |
| 2 | h202 | `0.344827586206897*x1/(4.95303242439511 - log(x0))` | no | no |
| 2 | h203 | `0.0661323275822*(x0 - x1 + 1.1)/x1` | no | no |
| 2 | h204 | `log(x0) + 2.1/2.9**x1` | sum(log,exp), sum(slog,exp) | no |
| 3 | satpower | `3.0*x0/(1.2 + x0)*x1**0.4*x2**0.3` | prod(sat,pow,pow), prod(sat,pow,spow), prod(sat,spow,pow) | no |
| 3 | loglin | `2.0*log(1 + 1.5*x0 + 0.8*x1 + 0.5*x2)` | no | no |
| 3 | leontief | `1.0 + 1.2*log(x0) - 1.2*Max(log(x0/x1) - 0.4, 0) + 0.5*log(x2)` | no | no |
| 3 | ces | `(0.5*x0**0.5 + 0.3*x1**0.5 + 0.2*x2**0.5)**1.6` | ces(pow,pow,pow), ces(pow,pow,spow), ces(pow,spow,pow) | ces |
| 3 | h301 | `-x0*x2/(x0 + 1.2) + 0.403793035989311*x1` | no | no |
| 3 | h302 | `x0/(x1*(x2 + 2.5)) - 1.20397280432594` | no | no |
| 3 | h303 | `5.4739473917272/(0.476190476190476*x0 + x1 + x2)` | ces(lin,lin,lin), ces(lin,sat,lin), ces(sat,lin,lin) | no |

## d = 1, n = 1,000, homoskedastic: laws NOT in the library (10 samples, 5 laws)

Median error of the true form with estimated constants: 0.098. Median error of the first steps: RKHS 0.278, control function 0.089, tensor sieve 0.267.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 10 | 0 | 0 | 0.272 | 0 | 0 | 0.342 | 0.481 | 1 | 0 | 0.342 | 0 | 0 | 11 |
| G0 | 10 | 0 | 0 | 0.113 | 0 | 0 | 0.246 | 0.296 | 1 | 0 | 0.234 | 240 | 5 | 38 |
| G1r | 10 | 0 | 0 | 0.095 | 0 | 0 | 0.209 | 0.425 | 1 | 0 | 0.202 | 234 | 7 | 38 |
| G1c | 10 | 3 | 3 | 0.085 | 0 | 3 | 0.202 | 0.296 | 1 | 1 | 0.151 | 207 | 6 | 39 |
| G1 | 10 | 3 | 3 | 0.083 | 0 | 3 | 0.202 | 0.313 | 1 | 0 | 0.202 | 419 | 12 | 64 |
| G3 | 10 | 0 | 0 | 0.126 | 0 | 0 | 0.302 | 0.371 | 1 | 0 | 0.241 | 9 | 27 | 51 |
| G3y | 10 | 0 | 0 | 0.126 | 0 | 0 | 0.276 | 0.418 | 1 | 0 | 0.201 | 8 | 24 | 51 |
| G3c | 10 | 0 | 0 | 0.126 | 0 | 0 | 0.171 | 0.295 | 1 | 0 | 0.171 | 9 | 24 | 51 |
| G5c | 10 | 0 | 0 | 0.104 | 0 | 0 | 0.202 | 0.290 | 1 | 0 | 0.195 | 248 | 32 | 78 |
| G5d | 10 | 0 | 0 | 0.083 | 0 | 0 | 0.248 | 0.313 | 1 | 0 | 0.202 | 242 | 35 | 78 |
| G5a | 10 | 3 | 3 | 0.083 | 0 | 3 | 0.202 | 0.296 | 1 | 0 | 0.202 | 427 | 43 | 104 |
| G5b | 10 | 3 | 3 | 0.083 | 0 | 3 | 0.202 | 0.296 | 1 | 0 | 0.202 | 682 | 50 | 134 |

## d = 1, n = 1,000, homoskedastic: laws in the library by construction (10 samples, 5 laws)

Median error of the true form with estimated constants: 0.067. Median error of the first steps: RKHS 0.116, control function 0.053, tensor sieve 0.074.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 10 | 0 | 0 | 0.086 | 0 | 0 | 0.107 | 0.114 | 4 | 0 | 0.086 | 0 | 0 | 11 |
| G0 | 10 | 7 | 7 | 0.059 | 2 | 5 | 0.069 | 0.077 | 6 | 2 | 0.069 | 457 | 6 | 40 |
| G1r | 10 | 6 | 6 | 0.055 | 2 | 4 | 0.072 | 0.113 | 6 | 1 | 0.095 | 350 | 5 | 38 |
| G1c | 10 | 8 | 8 | 0.047 | 5 | 3 | 0.066 | 0.071 | 6 | 5 | 0.066 | 372 | 5 | 38 |
| G1 | 10 | 8 | 8 | 0.047 | 4 | 4 | 0.072 | 0.078 | 6 | 3 | 0.095 | 708 | 11 | 66 |
| G3 | 10 | 9 | 9 | 0.051 | 3 | 6 | 0.066 | 0.078 | 6 | 3 | 0.066 | 8 | 25 | 51 |
| G3y | 10 | 9 | 9 | 0.051 | 3 | 6 | 0.066 | 0.078 | 6 | 3 | 0.066 | 7 | 26 | 51 |
| G3c | 10 | 10 | 10 | 0.046 | 3 | 7 | 0.066 | 0.078 | 6 | 3 | 0.066 | 8 | 29 | 51 |
| G5c | 10 | 9 | 9 | 0.050 | 2 | 7 | 0.069 | 0.077 | 6 | 2 | 0.069 | 466 | 34 | 80 |
| G5d | 10 | 9 | 9 | 0.051 | 2 | 7 | 0.072 | 0.078 | 6 | 1 | 0.095 | 359 | 33 | 78 |
| G5a | 10 | 9 | 9 | 0.047 | 4 | 5 | 0.072 | 0.078 | 6 | 3 | 0.095 | 717 | 42 | 106 |
| G5b | 10 | 9 | 9 | 0.046 | 4 | 5 | 0.072 | 0.078 | 6 | 3 | 0.095 | 1218 | 48 | 135 |

## d = 2, n = 1,000, homoskedastic: laws NOT in the library (6 samples, 3 laws)

Median error of the true form with estimated constants: 0.082. Median error of the first steps: RKHS 0.309, control function 0.219, tensor sieve 0.436.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 6 | 0 | 0 | 0.221 | 0 | 0 | 0.232 | 0.187 | 0 | 0 | 0.221 | 0 | 0 | 8 |
| G0 | 6 | 1 | 1 | 0.095 | 0 | 1 | 0.128 | 0.133 | 2 | 0 | 0.206 | 370 | 4 | 37 |
| G1r | 6 | 1 | 1 | 0.127 | 0 | 1 | 0.182 | 0.201 | 1 | 0 | 0.172 | 299 | 5 | 36 |
| G1c | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.136 | 0.115 | 2 | 0 | 0.136 | 275 | 5 | 36 |
| G1 | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.173 | 0.179 | 2 | 0 | 0.163 | 709 | 13 | 64 |
| G3 | 6 | 0 | 0 | 0.119 | 0 | 0 | 0.220 | 0.231 | 1 | 0 | 0.213 | 42 | 22 | 48 |
| G3y | 6 | 0 | 0 | 0.167 | 0 | 0 | 0.228 | 0.238 | 1 | 0 | 0.171 | 35 | 20 | 48 |
| G3c | 6 | 0 | 0 | 0.119 | 0 | 0 | 0.220 | 0.198 | 1 | 0 | 0.214 | 43 | 26 | 48 |
| G5c | 6 | 1 | 1 | 0.095 | 0 | 1 | 0.174 | 0.166 | 2 | 0 | 0.155 | 410 | 26 | 77 |
| G5d | 6 | 1 | 1 | 0.119 | 0 | 1 | 0.182 | 0.201 | 1 | 0 | 0.172 | 350 | 28 | 76 |
| G5a | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.173 | 0.179 | 2 | 0 | 0.163 | 613 | 34 | 104 |
| G5b | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.173 | 0.179 | 2 | 0 | 0.163 | 983 | 38 | 133 |
| G1t | 1 | 0 | 0 | 0.102 | 0 | 0 | 0.147 | 0.177 | 0 | 0 | 0.147 | 370 | 7 | 37 |
| G2six | 1 | 1 | 1 | 0.071 | 0 | 1 | 0.071 | 0.090 | 1 | 0 | 0.071 | 776 | 9 | 65 |
| G2i80 | 1 | 0 | 0 | 0.063 | 0 | 0 | 0.085 | 0.098 | 1 | 0 | 0.085 | 954 | 4 | 35 |
| G2i160 | 1 | 0 | 0 | 0.075 | 0 | 0 | 0.076 | 0.088 | 1 | 0 | 0.076 | 1658 | 5 | 38 |
| G2z | 1 | 1 | 1 | 0.064 | 0 | 1 | 0.071 | 0.090 | 1 | 0 | 0.071 | 495 | 10 | 44 |
| G4 | 1 | 0 | 0 | 0.108 | 0 | 0 | 0.147 | 0.177 | 0 | 0 | 0.147 | 205 | 2 | 17 |

## d = 2, n = 1,000, homoskedastic: laws in the library by construction (8 samples, 4 laws)

Median error of the true form with estimated constants: 0.038. Median error of the first steps: RKHS 0.141, control function 0.077, tensor sieve 0.161.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 8 | 0 | 0 | 0.160 | 0 | 0 | 0.160 | 0.255 | 0 | 0 | 0.160 | 0 | 0 | 8 |
| G0 | 8 | 3 | 3 | 0.087 | 2 | 1 | 0.128 | 0.227 | 2 | 1 | 0.118 | 373 | 3 | 35 |
| G1r | 8 | 4 | 4 | 0.050 | 1 | 3 | 0.078 | 0.125 | 5 | 1 | 0.090 | 400 | 4 | 35 |
| G1c | 8 | 5 | 5 | 0.041 | 2 | 3 | 0.074 | 0.105 | 4 | 2 | 0.074 | 415 | 4 | 35 |
| G1 | 8 | 6 | 6 | 0.041 | 2 | 4 | 0.069 | 0.105 | 5 | 2 | 0.093 | 924 | 7 | 63 |
| G3 | 8 | 8 | 8 | 0.051 | 6 | 2 | 0.052 | 0.114 | 5 | 6 | 0.052 | 42 | 20 | 48 |
| G3y | 8 | 8 | 8 | 0.052 | 6 | 2 | 0.052 | 0.114 | 5 | 6 | 0.052 | 38 | 17 | 48 |
| G3c | 8 | 8 | 8 | 0.051 | 6 | 2 | 0.052 | 0.114 | 5 | 6 | 0.052 | 37 | 18 | 48 |
| G5c | 8 | 8 | 8 | 0.051 | 5 | 3 | 0.083 | 0.141 | 4 | 4 | 0.106 | 416 | 24 | 75 |
| G5d | 8 | 8 | 8 | 0.038 | 3 | 5 | 0.047 | 0.049 | 6 | 3 | 0.071 | 439 | 23 | 75 |
| G5a | 8 | 8 | 8 | 0.038 | 3 | 5 | 0.047 | 0.049 | 6 | 3 | 0.071 | 819 | 26 | 102 |
| G5b | 8 | 8 | 8 | 0.037 | 3 | 5 | 0.047 | 0.049 | 6 | 3 | 0.071 | 1254 | 28 | 130 |
| G1t | 2 | 0 | 0 | 0.085 | 0 | 0 | 0.129 | 0.302 | 0 | 0 | 0.129 | 617 | 10 | 35 |
| G2six | 2 | 0 | 0 | 0.114 | 0 | 0 | 0.128 | 0.303 | 0 | 0 | 0.128 | 995 | 8 | 56 |
| G2i80 | 2 | 1 | 1 | 0.104 | 0 | 1 | 0.154 | 0.312 | 0 | 0 | 0.154 | 1132 | 4 | 34 |
| G2i160 | 2 | 0 | 0 | 0.162 | 0 | 0 | 0.167 | 0.313 | 0 | 0 | 0.167 | 2653 | 5 | 35 |
| G2z | 2 | 1 | 1 | 0.111 | 0 | 1 | 0.140 | 0.288 | 0 | 0 | 0.140 | 856 | 10 | 41 |
| G4 | 2 | 1 | 1 | 0.155 | 1 | 0 | 0.165 | 0.308 | 1 | 1 | 0.183 | 257 | 2 | 17 |

## d = 3, n = 1,000, homoskedastic: laws NOT in the library (8 samples, 4 laws)

Median error of the true form with estimated constants: 0.031. Median error of the first steps: RKHS 0.148, control function 0.118, tensor sieve 0.282.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 8 | 0 | 0 | 0.196 | 0 | 0 | 0.309 | 0.533 | 0 | 0 | 0.243 | 0 | 0 | 8 |
| G0 | 8 | 2 | 2 | 0.123 | 1 | 1 | 0.146 | 0.220 | 3 | 1 | 0.130 | 336 | 2 | 36 |
| G1r | 8 | 2 | 2 | 0.062 | 2 | 0 | 0.084 | 0.180 | 5 | 2 | 0.092 | 360 | 3 | 35 |
| G1c | 8 | 3 | 3 | 0.043 | 2 | 1 | 0.114 | 0.211 | 4 | 2 | 0.114 | 344 | 2 | 36 |
| G1 | 8 | 3 | 3 | 0.043 | 2 | 1 | 0.114 | 0.215 | 4 | 2 | 0.141 | 690 | 5 | 62 |
| G3 | 8 | 0 | 0 | 0.196 | 0 | 0 | 0.312 | 0.518 | 0 | 0 | 0.254 | 137 | 35 | 48 |
| G3y | 8 | 0 | 0 | 0.196 | 0 | 0 | 0.319 | 0.510 | 0 | 0 | 0.268 | 110 | 26 | 48 |
| G5c | 8 | 2 | 2 | 0.123 | 1 | 1 | 0.146 | 0.220 | 3 | 1 | 0.130 | 523 | 38 | 76 |
| G5d | 8 | 2 | 2 | 0.062 | 2 | 0 | 0.084 | 0.180 | 5 | 2 | 0.092 | 511 | 38 | 75 |
| G5a | 8 | 3 | 3 | 0.043 | 2 | 1 | 0.114 | 0.215 | 4 | 2 | 0.141 | 822 | 41 | 102 |
| G5b | 8 | 4 | 4 | 0.040 | 2 | 2 | 0.114 | 0.215 | 4 | 2 | 0.141 | 1180 | 44 | 131 |

## d = 3, n = 1,000, homoskedastic: laws in the library by construction (6 samples, 3 laws)

Median error of the true form with estimated constants: 0.042. Median error of the first steps: RKHS 0.129, control function 0.099, tensor sieve 0.213.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 6 | 2 | 0 | 0.199 | 1 | 1 | 0.199 | 0.287 | 0 | 1 | 0.199 | 0 | 0 | 8 |
| G0 | 6 | 4 | 2 | 0.112 | 2 | 2 | 0.176 | 0.266 | 2 | 2 | 0.176 | 498 | 2 | 36 |
| G1r | 6 | 4 | 2 | 0.107 | 2 | 2 | 0.154 | 0.299 | 2 | 2 | 0.154 | 492 | 3 | 34 |
| G1c | 6 | 4 | 2 | 0.112 | 2 | 2 | 0.159 | 0.260 | 2 | 0 | 0.140 | 495 | 2 | 34 |
| G1 | 6 | 4 | 2 | 0.107 | 2 | 2 | 0.146 | 0.374 | 2 | 0 | 0.140 | 1028 | 5 | 60 |
| G3 | 6 | 6 | 6 | 0.041 | 4 | 2 | 0.053 | 0.077 | 4 | 3 | 0.053 | 148 | 48 | 48 |
| G3y | 6 | 6 | 4 | 0.065 | 3 | 3 | 0.102 | 0.134 | 3 | 3 | 0.092 | 105 | 53 | 48 |
| G5c | 6 | 6 | 6 | 0.041 | 3 | 3 | 0.053 | 0.077 | 4 | 3 | 0.053 | 637 | 50 | 76 |
| G5d | 6 | 6 | 6 | 0.041 | 3 | 3 | 0.053 | 0.077 | 4 | 3 | 0.053 | 629 | 51 | 74 |
| G5a | 6 | 6 | 6 | 0.041 | 3 | 3 | 0.053 | 0.077 | 4 | 1 | 0.087 | 1166 | 52 | 100 |
| G5b | 6 | 6 | 6 | 0.041 | 3 | 3 | 0.053 | 0.077 | 4 | 1 | 0.087 | 1663 | 54 | 129 |

## Tier B (more budget, tensor-sieve distillation, moment loss): the samples on which those searches were run (3 samples: d2 leontief, d2 loglin, d2 satpower)

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| G0 | 3 | 0 | 0 | 0.124 | 0 | 0 | 0.131 | 0.228 | 0 | 0 | 0.131 | 379 | 4 | 35 |
| G2six | 3 | 1 | 1 | 0.102 | 0 | 1 | 0.125 | 0.168 | 1 | 0 | 0.125 | 776 | 9 | 62 |
| G2i80 | 3 | 1 | 1 | 0.063 | 0 | 1 | 0.149 | 0.190 | 1 | 0 | 0.149 | 1094 | 4 | 35 |
| G2i160 | 3 | 0 | 0 | 0.143 | 0 | 0 | 0.143 | 0.182 | 1 | 0 | 0.143 | 2322 | 5 | 37 |
| G2z | 3 | 2 | 2 | 0.100 | 0 | 2 | 0.125 | 0.168 | 1 | 0 | 0.125 | 850 | 10 | 44 |
| G1r | 3 | 1 | 1 | 0.099 | 0 | 1 | 0.127 | 0.177 | 1 | 0 | 0.127 | 241 | 5 | 37 |
| G1c | 3 | 0 | 0 | 0.095 | 0 | 0 | 0.131 | 0.177 | 0 | 0 | 0.131 | 256 | 5 | 36 |
| G1t | 3 | 0 | 0 | 0.102 | 0 | 0 | 0.131 | 0.177 | 0 | 0 | 0.131 | 575 | 7 | 35 |
| G4 | 3 | 1 | 1 | 0.108 | 1 | 0 | 0.147 | 0.242 | 1 | 1 | 0.147 | 231 | 2 | 17 |
| G3 | 3 | 2 | 2 | 0.108 | 2 | 0 | 0.122 | 0.336 | 1 | 2 | 0.108 | 59 | 33 | 48 |
| G5b | 3 | 2 | 2 | 0.076 | 0 | 2 | 0.127 | 0.177 | 1 | 0 | 0.124 | 894 | 44 | 130 |

## n = 250 (with the distillation on 1,000 jittered points) (5 samples: d2 leontief, d2 loglin, d2 satpower, d3 loglin, d3 satpower)

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 5 | 0 | 0 | 0.216 | 0 | 0 | 0.338 | 0.436 | 0 | 0 | 0.331 | 0 | 0 | 8 |
| G0 | 5 | 0 | 0 | 0.130 | 0 | 0 | 0.195 | 0.288 | 1 | 0 | 0.214 | 142 | 2 | 37 |
| G1r | 5 | 1 | 1 | 0.156 | 0 | 1 | 0.245 | 0.403 | 0 | 0 | 0.245 | 156 | 2 | 35 |
| G1rd | 5 | 1 | 1 | 0.199 | 0 | 1 | 0.245 | 0.365 | 0 | 0 | 0.245 | 415 | 3 | 35 |
| G1c | 5 | 0 | 0 | 0.144 | 0 | 0 | 0.245 | 0.354 | 0 | 0 | 0.245 | 171 | 4 | 37 |
| G3 | 5 | 3 | 3 | 0.134 | 2 | 1 | 0.134 | 0.316 | 0 | 1 | 0.156 | 22 | 19 | 48 |
| G3y | 5 | 3 | 3 | 0.134 | 2 | 1 | 0.134 | 0.316 | 0 | 1 | 0.156 | 16 | 20 | 48 |
| G5c | 5 | 3 | 3 | 0.094 | 0 | 3 | 0.195 | 0.288 | 1 | 0 | 0.180 | 160 | 25 | 77 |
| G5b | 5 | 3 | 3 | 0.090 | 0 | 3 | 0.245 | 0.403 | 0 | 0 | 0.156 | 473 | 31 | 133 |

## n = 4,000 (the default search batches; G0nb does not) (5 samples: d2 leontief, d2 loglin, d2 satpower, d3 loglin, d3 satpower)

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 5 | 0 | 0 | 0.147 | 0 | 0 | 0.203 | 0.255 | 1 | 0 | 0.147 | 0 | 0 | 8 |
| G0 | 5 | 2 | 2 | 0.069 | 0 | 2 | 0.069 | 0.172 | 4 | 0 | 0.069 | 286 | 5 | 36 |
| G0nb | 5 | 2 | 2 | 0.065 | 1 | 1 | 0.065 | 0.074 | 3 | 1 | 0.065 | 1685 | 5 | 36 |
| G1r | 5 | 1 | 1 | 0.096 | 1 | 0 | 0.096 | 0.174 | 3 | 1 | 0.096 | 216 | 7 | 36 |
| G1c | 5 | 2 | 2 | 0.082 | 1 | 1 | 0.083 | 0.174 | 4 | 1 | 0.083 | 219 | 4 | 34 |
| G3 | 5 | 3 | 3 | 0.033 | 3 | 0 | 0.033 | 0.164 | 3 | 3 | 0.033 | 62 | 72 | 48 |
| G3y | 5 | 3 | 3 | 0.032 | 3 | 0 | 0.033 | 0.164 | 3 | 3 | 0.033 | 59 | 39 | 48 |
| G5c | 5 | 5 | 5 | 0.023 | 3 | 2 | 0.033 | 0.040 | 5 | 3 | 0.033 | 320 | 74 | 76 |
| G5b | 5 | 5 | 5 | 0.017 | 3 | 2 | 0.033 | 0.086 | 5 | 3 | 0.033 | 817 | 78 | 128 |

## The heteroskedastic cell, n = 1,000 (5 samples: d1 g01, d1 log1p, d2 leontief, d2 loglin, d2 satpower)

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 5 | 0 | 0 | 0.113 | 0 | 0 | 0.160 | 0.166 | 1 | 0 | 0.160 | 0 | 0 | 8 |
| G0 | 5 | 4 | 4 | 0.041 | 0 | 4 | 0.085 | 0.096 | 3 | 0 | 0.085 | 552 | 6 | 40 |
| G1r | 5 | 2 | 2 | 0.062 | 1 | 1 | 0.085 | 0.135 | 3 | 0 | 0.085 | 630 | 5 | 37 |
| G1c | 5 | 4 | 4 | 0.046 | 1 | 3 | 0.085 | 0.096 | 3 | 0 | 0.085 | 672 | 9 | 36 |
| G1 | 5 | 5 | 5 | 0.046 | 1 | 4 | 0.085 | 0.135 | 3 | 0 | 0.085 | 1329 | 14 | 65 |
| G3 | 5 | 4 | 4 | 0.052 | 2 | 2 | 0.091 | 0.166 | 3 | 2 | 0.091 | 20 | 35 | 48 |
| G3y | 5 | 4 | 4 | 0.052 | 2 | 2 | 0.091 | 0.166 | 3 | 2 | 0.091 | 18 | 40 | 48 |
| G3c | 5 | 4 | 4 | 0.052 | 2 | 2 | 0.091 | 0.166 | 3 | 2 | 0.091 | 29 | 50 | 48 |
| G5c | 5 | 5 | 5 | 0.041 | 1 | 4 | 0.075 | 0.093 | 4 | 1 | 0.075 | 610 | 37 | 80 |
| G5d | 5 | 4 | 4 | 0.052 | 2 | 2 | 0.072 | 0.096 | 4 | 1 | 0.072 | 689 | 40 | 77 |
| G5a | 5 | 5 | 5 | 0.046 | 2 | 3 | 0.072 | 0.096 | 4 | 1 | 0.072 | 1384 | 48 | 105 |
| G5b | 5 | 5 | 5 | 0.041 | 1 | 4 | 0.072 | 0.096 | 4 | 1 | 0.072 | 1937 | 51 | 136 |

## By sample: coverage (Y/n) and the error of the selected formula

| d | n | cell | law | seed | in library | oracle | RKHS | CF | T | G0 | G1r | G1c | G1 | G3 | G3y | G3c | G5c | G5d | G5a | G5b |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | het | g01 | 0 | yes | 0.04 | 0.07 | 0.09 | n 0.09 | Y 0.05 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.05 | Y* 0.04 | Y* 0.04 | Y 0.05 |
| 1 | 1,000 | het | log1p | 0 | yes | 0.02 | 0.14 | 0.19 | n 0.16 | Y 0.09 | n 0.09 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.09 | Y 0.09 |
| 1 | 1,000 | hom | g01 | 0 | yes | 0.01 | 0.08 | 0.03 | n 0.09 | Y 0.04 | n 0.05 | Y* 0.01 | Y* 0.01 | Y 0.02 | Y 0.02 | Y 0.02 | Y 0.04 | Y 0.02 | Y* 0.01 | Y* 0.01 |
| 1 | 1,000 | hom | g01 | 1 | yes | 0.01 | 0.11 | 0.05 | n 0.10 | n 0.02 | Y 0.05 | Y* 0.01 | Y* 0.01 | Y 0.04 | Y 0.04 | Y 0.04 | Y 0.02 | Y 0.04 | Y* 0.01 | Y* 0.01 |
| 1 | 1,000 | hom | g02 | 0 | yes | 0.14 | 0.44 | 0.17 | n 0.26 | n 0.26 | n 0.26 | n 0.26 | n 0.26 | n 0.26 | Y 0.26 | Y 0.26 | n 0.26 | n 0.26 | n 0.26 | n 0.26 |
| 1 | 1,000 | hom | g02 | 1 | yes | 0.16 | 0.64 | 0.17 | n 0.45 | n 0.45 | n 0.45 | n 0.45 | n 0.45 | Y 0.45 | n 0.45 | Y 0.45 | Y 0.45 | Y 0.45 | Y 0.45 | Y 0.45 |
| 1 | 1,000 | hom | g03 | 0 | no | 0.07 | 0.42 | 0.13 | n 0.53 | n 0.37 | n 0.37 | Y 0.37 | Y 0.37 | n 0.45 | n 0.45 | n 0.45 | n 0.45 | n 0.37 | Y 0.37 | Y 0.37 |
| 1 | 1,000 | hom | g03 | 1 | no | 0.03 | 0.99 | 0.10 | n 0.53 | n 0.53 | n 0.59 | Y 0.36 | Y 0.36 | n 0.44 | n 0.39 | n 0.44 | n 0.44 | n 0.59 | Y 0.36 | Y 0.36 |
| 1 | 1,000 | hom | g04 | 0 | yes | 0.03 | 0.12 | 0.06 | n 0.08 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 |
| 1 | 1,000 | hom | g04 | 1 | yes | 0.05 | 0.08 | 0.05 | n 0.08 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 |
| 1 | 1,000 | hom | g05 | 0 | no | 0.18 | 0.38 | 0.17 | n 0.50 | n 0.50 | n 0.42 | n 0.42 | n 0.42 | n 0.50 | n 0.50 | n 0.50 | n 0.50 | n 0.42 | n 0.42 | n 0.42 |
| 1 | 1,000 | hom | g05 | 1 | no | 0.34 | 0.30 | 0.24 | n 0.42 | n 0.29 | n 0.32 | n 0.29 | n 0.32 | n 0.43 | n 0.43 | n 0.43 | n 0.29 | n 0.32 | n 0.32 | n 0.32 |
| 1 | 1,000 | hom | g06 | 0 | no | 0.09 | 0.16 | 0.05 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 | n 0.18 |
| 1 | 1,000 | hom | g06 | 1 | no | 0.03 | 0.09 | 0.06 | n 0.03 | n 0.06 | n 0.06 | n 0.06 | n 0.06 | n 0.03 | n 0.03 | n 0.03 | n 0.06 | n 0.06 | n 0.06 | n 0.06 |
| 1 | 1,000 | hom | g07 | 0 | no | 0.09 | 0.23 | 0.05 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 | n 0.13 |
| 1 | 1,000 | hom | g07 | 1 | no | 0.11 | 0.25 | 0.07 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 |
| 1 | 1,000 | hom | g08 | 0 | no | 0.20 | 0.24 | 0.08 | n 0.37 | n 0.27 | n 0.20 | n 0.18 | n 0.18 | n 0.16 | n 0.37 | n 0.16 | n 0.16 | n 0.16 | n 0.16 | n 0.16 |
| 1 | 1,000 | hom | g08 | 1 | no | 0.26 | 0.33 | 0.11 | n 0.32 | n 0.23 | n 0.22 | Y 0.23 | Y 0.23 | n 0.43 | n 0.16 | n 0.16 | n 0.23 | n 0.43 | Y 0.23 | Y 0.23 |
| 1 | 1,000 | hom | log1p | 0 | yes | 0.04 | 0.08 | 0.05 | n 0.14 | Y 0.06 | Y 0.06 | Y* 0.05 | Y 0.06 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y 0.06 | Y 0.06 | Y 0.06 | Y 0.06 |
| 1 | 1,000 | hom | log1p | 1 | yes | 0.08 | 0.05 | 0.05 | n 0.06 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 | Y 0.08 |
| 1 | 1,000 | hom | shiftpower | 0 | yes | 0.08 | 0.16 | 0.06 | n 0.12 | Y 0.12 | n 0.12 | Y 0.12 | Y 0.12 | Y 0.12 | Y 0.12 | Y 0.12 | Y 0.12 | Y 0.12 | Y 0.12 | Y 0.12 |
| 1 | 1,000 | hom | shiftpower | 1 | yes | 0.18 | 0.21 | 0.05 | n 0.11 | Y 0.11 | Y 0.11 | Y 0.11 | Y 0.11 | Y 0.13 | Y 0.13 | Y 0.11 | Y 0.13 | Y 0.13 | Y 0.13 | Y 0.13 |
| 2 | 250 | hom | leontief | 0 | yes | 0.09 | 0.29 | 0.16 | n 0.19 | n 0.18 | Y 0.11 | n 0.11 | Y 0.11 | Y* 0.12 | Y* 0.12 | Y* 0.12 | Y 0.18 | Y 0.11 | Y 0.11 | Y 0.11 |
| 2 | 250 | hom | loglin | 0 | no | 0.05 | 0.31 | 0.11 | n 0.36 | n 0.07 | n 0.30 | n 0.36 | n 0.30 | n 0.36 | n 0.36 | n 0.36 | n 0.07 | n 0.30 | n 0.30 | n 0.30 |
| 2 | 250 | hom | satpower | 0 | yes | 0.13 | 0.24 | 0.15 | n 0.34 | n 0.28 | n 0.28 | n 0.28 | n 0.28 | Y* 0.13 | Y* 0.13 | Y* 0.13 | Y 0.28 | Y* 0.13 | Y 0.28 | Y 0.28 |
| 2 | 1,000 | het | leontief | 0 | yes | 0.10 | 0.16 | 0.27 | n 0.19 | n 0.15 | Y 0.10 | n 0.12 | Y 0.10 | Y* 0.11 | Y* 0.11 | Y* 0.11 | Y 0.15 | Y 0.10 | Y 0.10 | Y 0.10 |
| 2 | 1,000 | het | loglin | 0 | no | 0.05 | 0.24 | 0.20 | n 0.11 | Y 0.07 | n 0.07 | Y 0.07 | Y 0.07 | n 0.19 | n 0.24 | n 0.24 | Y 0.07 | n 0.07 | Y 0.07 | Y 0.07 |
| 2 | 1,000 | het | satpower | 0 | yes | 0.05 | 0.17 | 0.25 | n 0.25 | Y 0.24 | n 0.13 | Y 0.28 | Y 0.13 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 |
| 2 | 1,000 | hom | h201 | 0 | yes | 0.04 | 0.13 | 0.04 | n 0.16 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 |
| 2 | 1,000 | hom | h201 | 1 | yes | 0.04 | 0.25 | 0.06 | n 0.16 | n 0.13 | n 0.17 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 |
| 2 | 1,000 | hom | h202 | 0 | no | 0.31 | 0.28 | 0.23 | n 0.29 | n 0.14 | n 0.23 | n 0.14 | n 0.23 | n 0.23 | n 0.23 | n 0.23 | n 0.23 | n 0.23 | n 0.23 | n 0.23 |
| 2 | 1,000 | hom | h202 | 1 | no | 0.27 | 0.48 | 0.21 | n 0.35 | n 0.39 | n 0.39 | n 0.39 | n 0.39 | n 0.31 | n 0.35 | n 0.28 | n 0.39 | n 0.39 | n 0.39 | n 0.39 |
| 2 | 1,000 | hom | h203 | 0 | no | 0.03 | 0.32 | 0.25 | n 0.24 | n 0.05 | Y 0.17 | Y 0.06 | Y 0.06 | n 0.05 | n 0.05 | n 0.05 | n 0.05 | Y 0.17 | Y 0.06 | Y 0.06 |
| 2 | 1,000 | hom | h203 | 1 | no | 0.11 | 0.34 | 0.31 | n 0.23 | n 0.35 | n 0.20 | Y 0.13 | Y 0.20 | n 0.36 | n 0.36 | n 0.36 | n 0.35 | n 0.20 | Y 0.20 | Y 0.20 |
| 2 | 1,000 | hom | h204 | 0 | yes | 0.02 | 0.38 | 0.09 | n 0.16 | Y 0.16 | n 0.02 | Y 0.02 | Y 0.02 | Y 0.16 | Y 0.16 | Y 0.16 | Y 0.16 | Y 0.02 | Y 0.02 | Y 0.02 |
| 2 | 1,000 | hom | h204 | 1 | yes | 0.02 | 0.09 | 0.05 | n 0.15 | Y* 0.06 | Y 0.02 | Y 0.02 | Y 0.02 | Y 0.15 | Y 0.15 | Y 0.15 | Y* 0.06 | Y 0.02 | Y 0.02 | Y 0.02 |
| 2 | 1,000 | hom | leontief | 0 | yes | 0.11 | 0.15 | 0.16 | n 0.18 | n 0.13 | Y 0.10 | n 0.13 | Y 0.10 | Y* 0.12 | Y* 0.12 | Y* 0.12 | Y* 0.12 | Y 0.10 | Y 0.10 | Y 0.10 |
| 2 | 1,000 | hom | leontief | 1 | yes | 0.04 | 0.13 | 0.15 | n 0.15 | n 0.11 | Y 0.11 | Y 0.11 | Y 0.11 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y 0.11 | Y 0.11 | Y 0.11 | Y 0.11 |
| 2 | 1,000 | hom | loglin | 0 | no | 0.05 | 0.13 | 0.10 | n 0.20 | n 0.11 | n 0.15 | n 0.15 | n 0.15 | n 0.21 | n 0.21 | n 0.21 | n 0.11 | n 0.15 | n 0.15 | n 0.15 |
| 2 | 1,000 | hom | loglin | 1 | no | 0.06 | 0.30 | 0.06 | n 0.19 | Y 0.06 | n 0.06 | Y 0.06 | Y 0.06 | n 0.19 | n 0.22 | n 0.19 | Y 0.06 | n 0.06 | Y 0.06 | Y 0.06 |
| 2 | 1,000 | hom | satpower | 0 | yes | 0.02 | 0.18 | 0.07 | n 0.28 | n 0.16 | n 0.13 | n 0.13 | n 0.13 | Y* 0.02 | Y* 0.02 | Y* 0.02 | Y 0.16 | Y 0.13 | Y 0.13 | Y 0.13 |
| 2 | 1,000 | hom | satpower | 1 | yes | 0.05 | 0.12 | 0.08 | n 0.22 | n 0.17 | n 0.06 | n 0.15 | n 0.15 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 | Y* 0.05 |
| 2 | 4,000 | hom | leontief | 0 | yes | 0.01 | 0.12 | 0.14 | n 0.15 | n 0.07 | Y* 0.01 | n 0.08 | Y* 0.01 | Y* 0.02 | Y* 0.02 | Y* 0.02 | Y* 0.02 | Y* 0.01 | Y* 0.01 | Y* 0.01 |
| 2 | 4,000 | hom | loglin | 0 | no | 0.02 | 0.11 | 0.04 | n 0.09 | Y 0.04 | n 0.08 | Y 0.04 | Y 0.08 | n 0.17 | n 0.18 | n 0.18 | Y 0.04 | n 0.08 | Y 0.08 | Y 0.08 |
| 2 | 4,000 | hom | satpower | 0 | yes | 0.03 | 0.14 | 0.07 | n 0.21 | n 0.15 | n 0.11 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 | Y* 0.03 |
| 3 | 250 | hom | loglin | 0 | no | 0.09 | 0.23 | 0.15 | n 0.34 | n 0.21 | n 0.20 | n 0.20 | n 0.20 | n 0.34 | n 0.34 | – | n 0.21 | n 0.20 | n 0.20 | n 0.20 |
| 3 | 250 | hom | satpower | 0 | yes | 0.15 | 0.14 | 0.11 | n 0.21 | n 0.19 | n 0.25 | n 0.25 | n 0.25 | Y 0.13 | Y 0.13 | – | Y 0.19 | Y 0.25 | Y 0.25 | Y 0.25 |
| 3 | 1,000 | hom | ces | 0 | yes | 0.09 | 0.21 | 0.07 | Y 0.15 | Y 0.19 | Y 0.24 | Y 0.24 | Y 0.24 | Y 0.15 | Y 0.16 | – | Y 0.19 | Y 0.24 | Y 0.24 | Y 0.24 |
| 3 | 1,000 | hom | ces | 1 | yes | 0.14 | 0.31 | 0.10 | Y* 0.14 | Y 0.20 | Y 0.25 | Y 0.16 | Y 0.25 | Y* 0.14 | Y* 0.14 | – | Y 0.20 | Y 0.25 | Y 0.25 | Y 0.25 |
| 3 | 1,000 | hom | h301 | 0 | no | 0.01 | 0.16 | 0.12 | n 0.27 | n 0.07 | n 0.06 | Y 0.16 | Y 0.06 | n 0.27 | n 0.27 | – | n 0.07 | n 0.06 | Y 0.06 | Y 0.06 |
| 3 | 1,000 | hom | h301 | 1 | no | 0.00 | 0.14 | 0.14 | n 0.32 | Y 0.04 | n 0.08 | n 0.14 | n 0.14 | n 0.31 | n 0.49 | – | Y 0.04 | n 0.08 | n 0.14 | Y 0.14 |
| 3 | 1,000 | hom | h302 | 0 | no | 0.03 | 0.35 | 0.30 | n 0.56 | n 0.16 | Y* 0.03 | Y* 0.03 | Y* 0.03 | n 0.70 | n 0.86 | – | n 0.16 | Y* 0.03 | Y* 0.03 | Y* 0.03 |
| 3 | 1,000 | hom | h302 | 1 | no | 0.01 | 0.22 | 0.31 | n 0.57 | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y* 0.01 | n 0.57 | n 0.57 | – | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y* 0.01 |
| 3 | 1,000 | hom | h303 | 0 | yes | 0.02 | 0.13 | 0.17 | n 0.29 | Y* 0.02 | Y* 0.02 | Y* 0.02 | Y* 0.02 | Y* 0.03 | Y* 0.03 | – | Y* 0.02 | Y* 0.02 | Y* 0.02 | Y* 0.02 |
| 3 | 1,000 | hom | h303 | 1 | yes | 0.01 | 0.13 | 0.18 | n 0.30 | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y 0.38 | – | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y* 0.01 |
| 3 | 1,000 | hom | leontief | 0 | no | 0.10 | 0.15 | 0.12 | n 0.32 | n 0.32 | n 0.33 | n 0.33 | n 0.33 | n 0.33 | n 0.33 | – | n 0.32 | n 0.33 | n 0.33 | n 0.33 |
| 3 | 1,000 | hom | leontief | 1 | no | 0.03 | 0.13 | 0.10 | n 0.30 | n 0.26 | n 0.22 | n 0.16 | n 0.16 | n 0.31 | n 0.31 | – | n 0.26 | n 0.22 | n 0.16 | n 0.16 |
| 3 | 1,000 | hom | loglin | 0 | no | 0.04 | 0.09 | 0.05 | n 0.21 | n 0.13 | n 0.09 | n 0.09 | n 0.09 | n 0.17 | n 0.18 | – | n 0.13 | n 0.09 | n 0.09 | n 0.09 |
| 3 | 1,000 | hom | loglin | 1 | no | 0.05 | 0.15 | 0.08 | n 0.21 | n 0.16 | n 0.16 | n 0.09 | n 0.16 | n 0.21 | n 0.24 | – | n 0.16 | n 0.16 | n 0.16 | n 0.16 |
| 3 | 1,000 | hom | satpower | 0 | yes | 0.04 | 0.12 | 0.10 | n 0.20 | n 0.19 | n 0.18 | n 0.17 | n 0.17 | Y* 0.04 | Y* 0.04 | – | Y* 0.04 | Y* 0.04 | Y* 0.04 | Y* 0.04 |
| 3 | 1,000 | hom | satpower | 1 | yes | 0.04 | 0.12 | 0.08 | n 0.20 | n 0.17 | n 0.13 | n 0.16 | n 0.13 | Y 0.07 | Y 0.07 | – | Y 0.07 | Y 0.07 | Y 0.07 | Y 0.07 |
| 3 | 4,000 | hom | loglin | 0 | no | 0.02 | 0.09 | 0.05 | n 0.20 | Y 0.07 | n 0.10 | n 0.10 | n 0.10 | n 0.21 | n 0.20 | – | Y 0.07 | n 0.10 | n 0.10 | Y 0.10 |
| 3 | 4,000 | hom | satpower | 0 | yes | 0.01 | 0.10 | 0.08 | n 0.22 | n 0.10 | n 0.19 | n 0.19 | n 0.19 | Y* 0.01 | Y* 0.01 | – | Y* 0.01 | Y* 0.01 | Y* 0.01 | Y* 0.01 |

Y: a candidate of the set has the true form; *: the selected formula has it.

## Seconds

| d | n | samples | one search on y | one search on a distilled target | library fit to one target | forms in the library | GMM refit per candidate | true-form test per candidate | whole unit |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 22 | 97 | 102 | 8 | 73 | 0.18 | 0.19 | 1274 |
| 2 | 250 | 3 | 41 | 46 | 18 | 245 | 0.09 | 0.07 | 969 |
| 2 | 1,000 | 17 | 131 | 130 | 43 | 245 | 0.20 | 0.21 | 1685 |
| 2 | 4,000 | 3 | 79 | 67 | 24 | 245 | 0.18 | 0.18 | 2754 |
| 3 | 250 | 2 | 85 | 79 | 178 | 1715 | 0.17 | 0.14 | 2033 |
| 3 | 1,000 | 14 | 118 | 120 | 142 | 1715 | 0.16 | 0.17 | 1911 |
| 3 | 4,000 | 2 | 87 | 79 | 226 | 1715 | 0.23 | 0.26 | 5012 |

Median seconds of one search by kind (d, n, kind: seconds, searches): d1 n1000 c: 104 (66); d1 n1000 r: 102 (66); d1 n1000 y: 97 (66); d2 n250 c: 52 (9); d2 n250 r: 42 (9); d2 n250 rd: 109 (9); d2 n250 y: 41 (9); d2 n1000 c: 127 (51); d2 n1000 m: 231 (3); d2 n1000 r: 127 (51); d2 n1000 t: 189 (9); d2 n1000 y: 131 (60); d2 n1000 y160: 796 (9); d2 n1000 y20: 244 (9); d2 n1000 y80: 358 (9); d2 n4000 c: 64 (9); d2 n4000 r: 69 (9); d2 n4000 y: 79 (9); d2 n4000 ynb: 593 (9); d3 n250 c: 83 (6); d3 n250 r: 71 (6); d3 n250 rd: 196 (6); d3 n250 y: 85 (6); d3 n1000 c: 118 (42); d3 n1000 r: 120 (42); d3 n1000 y: 118 (42); d3 n4000 c: 84 (6); d3 n4000 r: 76 (6); d3 n4000 y: 87 (6); d3 n4000 ynb: 781 (6).


## Reading of the tables (interim: d = 1 and d = 2, n = 1,000, homoskedastic, two trial seeds per law)

Written by hand after 34 units; appended by the report as it stands. Two samples per law, laws and generators chosen during development: impressions, not evidence. Not yet run when this was written: d = 3, n = 250 and 4,000, the heteroskedastic cell, the bigger budgets (G2), the tensor-sieve target (G1t), the moment-loss search (G4), the search without batching.

**Laws the library does not hold (16 samples).** Nothing helps. The paper's three searches (G0) have the true form in 1 of 16 samples, the search on the RKHS fit in 1, the library in 0 by construction; the search on the control-function fit (G1c) has it in 6 of 16 (3 of 10 at d = 1, 3 of 6 at d = 2). The criterion selects it in none of the 6. The median error of the selected formula is 0.17-0.30 at d = 1 and 0.13-0.22 at d = 2 across the generators, against 0.10 and 0.08 for the true form with estimated constants. At d = 1 the control-function spline itself (0.089) is better than every selected formula.

**Laws the library holds by construction (18 samples).** The library has the true form in 17 or 18 of 18 at 8-35 seconds of generation, against 10 of 18 for the paper's searches at 370-460 seconds and 13 of 18 for the search on the control-function fit. At d = 2 the library alone selects the true form in 6 of 8 (median error 0.052, against 0.128 for the paper's searches and 0.038 for the true form). At d = 1 it selects it in 3 of 10 and its error (0.066) equals that of the searches (0.069, 0.066). This says what a list of forms does for laws on the list; it says nothing about laws off it.

**Pooling costs selections.** At d = 2 the library with search fronts added selects the true form in 3-5 of 8 samples instead of 6: the fronts bring shorter formulas with a lower J. The median error of the pooled sets is still as low (0.047 for G5d, G5a, G5b), because what is selected instead is close.

**The selection step** (`selection.md`). In the 23 samples whose pooled candidates have the true form, the paper's rule selects it in 7; without the structure term 6; by five-fold held-out J 2; held-out J with the structure term 2. Neither alternative rule is better than the paper's. The J of the true form is above the 95% critical value in 3 of 34 samples, so the loss is seldom a rejection of the true form; it is other formulas with fewer constants and a similar J.

**Seconds per sample at n = 1,000** (2 workers on a machine with four other busy processes; relative). One search 90-120; three searches on y 240-460; three on a distilled target 210-415; library fit to one target 8 (d = 1, 73 forms) and 35 (d = 2, 245 forms) plus 15-30 of refits; everything pooled (G5b) 700-1,250. The units of this study took 1,270-1,500 seconds because they run nine searches and test every candidate for the true form.

**Recommendation (provisional).** If one generator is to define the procedure: the library fitted to the control-function fit, with the three searches on the control-function fit added (about 250-450 seconds per sample at n = 1,000, a little less than the paper's three searches plus about 40 seconds). That exact pair was not scored as a set here; its parts have the best coverage in both groups. It does not make the procedure accurate on laws outside the library, and the claim that can be supported is the narrower one: accuracy on forms that are listed, by template or by library. Remaining failures: every off-library law at d = 1 except g03 (both seeds) and g08 (one seed), i.e. g05, g06, g07 (never generated); h202 (never generated; its true form fits badly too, error 0.27-0.31); and the selection of a shorter approximant when the true form is present (16 of 23).
