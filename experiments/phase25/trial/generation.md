# Phase 25: which generator of candidates has the true form — development on trial seeds, not evidence

Written by `experiments/phase25_generation.py --part report` from `phase25/trial/generation.jsonl`: 34 trial samples (seed indices 1990200+), 0 failed units. **Nothing here is a result**: two or three samples per law, laws and generators chosen during development. Worker-seconds were measured with 2 worker processes of 2 Julia threads on a laptop on which another job used 2 workers; they are relative.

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
| G0 | 6 | 1 | 1 | 0.095 | 0 | 1 | 0.128 | 0.133 | 2 | 0 | 0.206 | 370 | 3 | 37 |
| G1r | 6 | 1 | 1 | 0.127 | 0 | 1 | 0.182 | 0.201 | 1 | 0 | 0.172 | 299 | 3 | 36 |
| G1c | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.136 | 0.115 | 2 | 0 | 0.136 | 275 | 4 | 36 |
| G1 | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.173 | 0.179 | 2 | 0 | 0.163 | 562 | 10 | 64 |
| G3 | 6 | 0 | 0 | 0.119 | 0 | 0 | 0.220 | 0.231 | 1 | 0 | 0.213 | 37 | 22 | 48 |
| G3y | 6 | 0 | 0 | 0.167 | 0 | 0 | 0.228 | 0.238 | 1 | 0 | 0.171 | 32 | 17 | 48 |
| G3c | 6 | 0 | 0 | 0.119 | 0 | 0 | 0.220 | 0.198 | 1 | 0 | 0.214 | 39 | 21 | 48 |
| G5c | 6 | 1 | 1 | 0.095 | 0 | 1 | 0.174 | 0.166 | 2 | 0 | 0.155 | 403 | 24 | 77 |
| G5d | 6 | 1 | 1 | 0.119 | 0 | 1 | 0.182 | 0.201 | 1 | 0 | 0.172 | 331 | 27 | 76 |
| G5a | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.173 | 0.179 | 2 | 0 | 0.163 | 594 | 31 | 104 |
| G5b | 6 | 3 | 3 | 0.079 | 0 | 3 | 0.173 | 0.179 | 2 | 0 | 0.163 | 964 | 33 | 133 |

## d = 2, n = 1,000, homoskedastic: laws in the library by construction (8 samples, 4 laws)

Median error of the true form with estimated constants: 0.038. Median error of the first steps: RKHS 0.141, control function 0.077, tensor sieve 0.161.

| generator | samples | true form among the candidates | by its own candidates | median smallest error among candidates | true form selected | present, not selected | median error of the selected | median derivative error | within 0.1 | no structure term: true form selected | no structure term: median error | median worker-seconds (generation) | (GMM refits) | median candidates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T | 8 | 0 | 0 | 0.160 | 0 | 0 | 0.160 | 0.255 | 0 | 0 | 0.160 | 0 | 0 | 8 |
| G0 | 8 | 3 | 3 | 0.087 | 2 | 1 | 0.128 | 0.227 | 2 | 1 | 0.118 | 373 | 3 | 35 |
| G1r | 8 | 4 | 4 | 0.050 | 1 | 3 | 0.078 | 0.125 | 5 | 1 | 0.090 | 400 | 3 | 35 |
| G1c | 8 | 5 | 5 | 0.041 | 2 | 3 | 0.074 | 0.105 | 4 | 2 | 0.074 | 415 | 2 | 35 |
| G1 | 8 | 6 | 6 | 0.041 | 2 | 4 | 0.069 | 0.105 | 5 | 2 | 0.093 | 774 | 5 | 62 |
| G3 | 8 | 8 | 8 | 0.051 | 6 | 2 | 0.052 | 0.114 | 5 | 6 | 0.052 | 35 | 16 | 48 |
| G3y | 8 | 8 | 8 | 0.052 | 6 | 2 | 0.052 | 0.114 | 5 | 6 | 0.052 | 35 | 15 | 48 |
| G3c | 8 | 8 | 8 | 0.051 | 6 | 2 | 0.052 | 0.114 | 5 | 6 | 0.052 | 34 | 17 | 48 |
| G5c | 8 | 8 | 8 | 0.051 | 5 | 3 | 0.083 | 0.141 | 4 | 4 | 0.106 | 416 | 21 | 75 |
| G5d | 8 | 8 | 8 | 0.038 | 3 | 5 | 0.047 | 0.049 | 6 | 3 | 0.071 | 428 | 20 | 75 |
| G5a | 8 | 8 | 8 | 0.038 | 3 | 5 | 0.047 | 0.049 | 6 | 3 | 0.071 | 819 | 22 | 102 |
| G5b | 8 | 8 | 8 | 0.037 | 3 | 5 | 0.047 | 0.049 | 6 | 3 | 0.071 | 1243 | 28 | 130 |

## By sample: coverage (Y/n) and the error of the selected formula

| d | n | cell | law | seed | in library | oracle | RKHS | CF | T | G0 | G1r | G1c | G1 | G3 | G3y | G3c | G5c | G5d | G5a | G5b |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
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

Y: a candidate of the set has the true form; *: the selected formula has it.

## Seconds

| d | n | samples | one search on y | one search on a distilled target | library fit to one target | forms in the library | GMM refit per candidate | true-form test per candidate | whole unit |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 20 | 91 | 95 | 8 | 73 | 0.17 | 0.19 | 1260 |
| 2 | 1,000 | 14 | 121 | 111 | 34 | 245 | 0.16 | 0.19 | 1500 |

Median seconds of one search by kind (d, n, kind: seconds, searches): d1 n1000 c: 93 (60); d1 n1000 r: 101 (60); d1 n1000 y: 91 (60); d2 n1000 c: 110 (42); d2 n1000 r: 115 (42); d2 n1000 y: 121 (42).


## Reading of the tables (interim: d = 1 and d = 2, n = 1,000, homoskedastic, two trial seeds per law)

Written by hand after 34 units; appended by the report as it stands. Two samples per law, laws and generators chosen during development: impressions, not evidence. Not yet run when this was written: d = 3, n = 250 and 4,000, the heteroskedastic cell, the bigger budgets (G2), the tensor-sieve target (G1t), the moment-loss search (G4), the search without batching.

**Laws the library does not hold (16 samples).** Nothing helps. The paper's three searches (G0) have the true form in 1 of 16 samples, the search on the RKHS fit in 1, the library in 0 by construction; the search on the control-function fit (G1c) has it in 6 of 16 (3 of 10 at d = 1, 3 of 6 at d = 2). The criterion selects it in none of the 6. The median error of the selected formula is 0.17-0.30 at d = 1 and 0.13-0.22 at d = 2 across the generators, against 0.10 and 0.08 for the true form with estimated constants. At d = 1 the control-function spline itself (0.089) is better than every selected formula.

**Laws the library holds by construction (18 samples).** The library has the true form in 17 or 18 of 18 at 8-35 seconds of generation, against 10 of 18 for the paper's searches at 370-460 seconds and 13 of 18 for the search on the control-function fit. At d = 2 the library alone selects the true form in 6 of 8 (median error 0.052, against 0.128 for the paper's searches and 0.038 for the true form). At d = 1 it selects it in 3 of 10 and its error (0.066) equals that of the searches (0.069, 0.066). This says what a list of forms does for laws on the list; it says nothing about laws off it.

**Pooling costs selections.** At d = 2 the library with search fronts added selects the true form in 3-5 of 8 samples instead of 6: the fronts bring shorter formulas with a lower J. The median error of the pooled sets is still as low (0.047 for G5d, G5a, G5b), because what is selected instead is close.

**The selection step** (`selection.md`). In the 23 samples whose pooled candidates have the true form, the paper's rule selects it in 7; without the structure term 6; by five-fold held-out J 2; held-out J with the structure term 2. Neither alternative rule is better than the paper's. The J of the true form is above the 95% critical value in 3 of 34 samples, so the loss is seldom a rejection of the true form; it is other formulas with fewer constants and a similar J.

**Seconds per sample at n = 1,000** (2 workers on a machine with four other busy processes; relative). One search 90-120; three searches on y 240-460; three on a distilled target 210-415; library fit to one target 8 (d = 1, 73 forms) and 35 (d = 2, 245 forms) plus 15-30 of refits; everything pooled (G5b) 700-1,250. The units of this study took 1,270-1,500 seconds because they run nine searches and test every candidate for the true form.

**Recommendation (provisional).** If one generator is to define the procedure: the library fitted to the control-function fit, with the three searches on the control-function fit added (about 250-450 seconds per sample at n = 1,000, a little less than the paper's three searches plus about 40 seconds). That exact pair was not scored as a set here; its parts have the best coverage in both groups. It does not make the procedure accurate on laws outside the library, and the claim that can be supported is the narrower one: accuracy on forms that are listed, by template or by library. Remaining failures: every off-library law at d = 1 except g03 (both seeds) and g08 (one seed), i.e. g05, g06, g07 (never generated); h202 (never generated; its true form fits badly too, error 0.27-0.31); and the selection of a shorter approximant when the true form is present (16 of 23).
