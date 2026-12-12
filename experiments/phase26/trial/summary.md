# Phase 26: accuracy against d and n — TRIAL seeds, not evidence

Written by `experiments/phase26.py --part report --trial` from 21 analysed samples (21 in the trial). Errors: function RMS(f_hat - f0)/sd(f0); derivatives in log x, pooled, relative; elasticities in absolute units. "P closer": samples in which P's error is below the baseline's by more than 1e-9, out of the samples with both. The estimators are defined in the docstring of the script.

## 0. The laws

| d | law | group | family | formula | kind | library forms that reproduce it | templates |
|---|---|---|---|---|---|---|---|
| 1 | log | A | semilog | `1.0 + 2.0*log(x0)` | log | one0(log), one0(slog), sum(lin,log), sum(lin,slog), sum(pow,log) | semilog, quadlog |
| 1 | power | A | power | `2.0*x0**0.7` | level | one(pow), prod(lin,pow), one0(pow), one(spow), prod(lin,spow) | power |
| 1 | saturation | A | saturation | `3.0*x0/(1.0 + x0)` | level | one(sat), one0(sat), prod(lin,spow), prod(pow,sat), prod(sat,exp) | saturation |
| 1 | ghump | B | generalised hump | `2.0*x0**0.6*exp(-0.3*x0**0.8)` | level | none | none |
| 1 | rand1 | B | random | `exp(0.344827586206897*x0*(2.8 - x0))` | log | none | none |
| 1 | rand2 | B | random | `1.0465599393959*(x0 - 2.3)*(x0 + 1.6)/x0**x0` | log | none | none |
| 1 | wave | C | wave | `0.9226*(1.434*log(x0) + 1.117*sin(2.275*log(x0) + 2.108))` | log | – | – |
| 1 | step | C | step | `0.8289*(0.849*log(x0) + 1.149*atan(3.168*(log(x0) - -0.560)))` | log | – | – |
| 1 | bump | C | bump | `1.2820*(1.042*log(x0) + -1.123*cos(3.450*log(x0) + 3.641)/(1 + (log(x0) - -0.426)**2))` | log | – | – |
| 2 | cobb_douglas | A | Cobb-Douglas | `1.5*x0**0.3*x1**0.5` | level | prod(pow,pow), prod(pow,spow), prod(spow,pow), prod(spow,spow) | cobb_douglas |
| 2 | ces | A | CES | `(0.6*x0**0.5 + 0.4*x1**0.5)**1.6` | level | ces(pow,pow), ces(pow,spow), ces(spow,pow), ces(spow,spow) | ces |
| 2 | leontief | A | Leontief in logs | `1.0 - 1.2*Max(-log(x0), -log(x1) - 0.4)` | log | min(log,log), min(log,slog), min(slog,log), min(slog,slog) | none |
| 2 | loglin | B | log of a linear aggregate | `2.0*log(1 + 1.5*x0 + 0.8*x1)` | level | none | none |
| 2 | rand1 | B | random | `(5.52 - 2.3*x1)/(x0**2 + 3.45)` | log | none | none |
| 2 | rand2 | B | random | `(-x1 + log(x1) + 2.1)/(x0 + 4.86)` | log | none | none |
| 2 | wave | C | wave | `0.6472*(1.310*log(x0) + -0.575*sin(1.212*log(x0) + 3.464) + 1.097*log(x1) + 0.762*sin(1.676*log(x1) + 5.950))` | log | – | – |
| 2 | step | C | step | `0.7679*(0.554*log(x0) + 0.658*atan(4.560*(log(x0) - 1.279)) + 0.879*log(x1) + 0.764*atan(3.697*(log(x1) - -1.259)))` | log | – | – |
| 2 | xstep | C | xstep | `0.6809*(0.993*log(x0) + 0.650*log(x1) + -1.239*atan(3.414*(log(x0) - 0.985))*atan(2.991*(log(x1) - 0.027)))` | log | – | – |
| 3 | cobb_douglas | A | Cobb-Douglas | `1.5*x0**0.3*x1**0.5*x2**0.2` | level | prod(pow,pow,pow), prod(pow,pow,spow), prod(pow,spow,pow), prod(spow,pow,pow), prod(pow,spow,spow) | cobb_douglas |
| 3 | ces | A | CES | `(0.5*x0**0.5 + 0.3*x1**0.5 + 0.2*x2**0.5)**1.6` | level | ces(pow,pow,pow), ces(pow,pow,spow), ces(pow,spow,pow), ces(spow,pow,pow), ces(pow,spow,spow) | ces |
| 3 | leontief | A | Leontief in logs | `1.0 - 1.2*Max(-log(x0), -log(x1) - 0.4, -log(x2) - 0.2)` | log | min(log,log,log), min(log,log,slog), min(log,slog,log), min(slog,log,log), min(log,slog,slog) | none |
| 3 | loglin | B | log of a linear aggregate | `2.0*log(1 + 1.5*x0 + 0.8*x1 + 0.5*x2)` | level | none | none |
| 3 | rand1 | B | random | `x2/(3.66929666761924*x0 + 3.66929666761924*x1)` | log | none | none |
| 3 | rand2 | B | random | `(x0 + 2.2)/(3.6*x1 + x2)` | log | none | none |
| 3 | wave | C | wave | `0.5591*(0.717*log(x0) + 0.705*sin(1.516*log(x0) + 2.313) + 1.207*log(x1) + 0.796*sin(2.092*log(x1) + 3.615) + 1.462*log(x2) + 1.025*sin(2.021*log(x2) + 2.538))` | log | – | – |
| 3 | step | C | step | `1.1964*(0.301*log(x0) + -1.087*atan(3.389*(log(x0) - -0.739)) + 0.520*log(x1) + 0.842*atan(2.608*(log(x1) - -0.663)) + 0.384*log(x2) + -0.463*atan(3.082*(log(x2) - 1.122)))` | log | – | – |
| 3 | xstep | C | xstep | `0.7304*(0.911*log(x0) + 0.391*log(x1) + 0.902*log(x2) + 1.137*atan(1.561*(log(x0) - 0.940))*atan(3.171*(log(x1) - -0.736)))` | log | – | – |

## 1. Function error in the sample

### A: listed: curve over d (n = 1,000, homoskedastic)

(no samples)

### A: listed: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.018 | 0.018 | 0.061 (1/1) | 0.061 (1/1) | 0.023 (1/1) | 0.036 (1/1) | 0.063 (1/1) | 0.046 (1/1) | 0.023 (1/1) | 0.023 (1/1) | 0.023 (1/1) |
| 4,000 | 1 | 0.009 | 0.009 | 0.009 (0/1) | 0.009 (0/1) | 0.009 (0/1) | 0.095 (1/1) | 0.018 (1/1) | 0.015 (1/1) | 0.014 (1/1) | 0.009 (0/1) | 0.010 (1/1) |

### A: listed: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.054 | 0.054 | 0.300 (1/1) | 0.251 (1/1) | 0.232 (1/1) | – | 0.397 (1/1) | 0.184 (1/1) | 0.076 (1/1) | 0.610 (1/1) | 0.330 (1/1) |
| 4,000 | 1 | 0.018 | 0.018 | 0.312 (1/1) | 0.097 (1/1) | 0.104 (1/1) | – | 0.262 (1/1) | 0.091 (1/1) | 0.052 (1/1) | 0.603 (1/1) | 0.295 (1/1) |

### A: listed: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.125 | 0.017 | 0.476 (1/1) | 0.286 (1/1) | 0.240 (1/1) | – | 0.564 (1/1) | 0.105 (0/1) | 0.093 (0/1) | 0.666 (1/1) | 0.366 (1/1) |
| 4,000 | 1 | 0.011 | 0.011 | 0.460 (1/1) | 0.266 (1/1) | 0.322 (1/1) | – | 0.345 (1/1) | 0.086 (1/1) | 0.102 (1/1) | 0.718 (1/1) | 0.464 (1/1) |

### A: listed: the heteroskedastic cell (n = 1,000)

(no samples)

### B: in the class, on no list: curve over d (n = 1,000, homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1 | 1 | 0.282 | 0.343 | 0.487 (1/1) | 0.487 (1/1) | 0.449 (1/1) | 0.387 (1/1) | 0.358 (1/1) | 0.426 (1/1) | 0.205 (0/1) | 0.867 (1/1) | 0.505 (1/1) |
| d = 2 | 1 | 0.140 | 0.033 | 0.191 (1/1) | 0.095 (0/1) | 0.153 (1/1) | – | 0.135 (0/1) | 0.170 (1/1) | 0.062 (0/1) | 0.350 (1/1) | 0.093 (0/1) |
| d = 3 | 1 | 0.111 | 0.029 | 0.239 (1/1) | 0.187 (1/1) | 0.271 (1/1) | – | 0.222 (1/1) | 0.183 (1/1) | 0.060 (0/1) | 0.352 (1/1) | 0.162 (1/1) |

### B: in the class, on no list: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.788 | 0.336 | 0.405 (0/1) | 0.405 (0/1) | 0.495 (0/1) | 0.432 (0/1) | 0.404 (0/1) | 0.431 (0/1) | 0.296 (0/1) | 0.850 (1/1) | 0.632 (0/1) |
| 1,000 | 1 | 0.282 | 0.343 | 0.487 (1/1) | 0.487 (1/1) | 0.449 (1/1) | 0.387 (1/1) | 0.358 (1/1) | 0.426 (1/1) | 0.205 (0/1) | 0.867 (1/1) | 0.505 (1/1) |
| 4,000 | 1 | 0.269 | 0.160 | 0.316 (1/1) | 0.316 (1/1) | 0.204 (0/1) | 0.174 (0/1) | 0.137 (0/1) | 0.262 (0/1) | 0.080 (0/1) | 0.797 (1/1) | 0.509 (1/1) |

### B: in the class, on no list: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.173 | 0.075 | 0.348 (1/1) | 0.347 (1/1) | 0.348 (1/1) | – | 0.302 (1/1) | 0.170 (0/1) | 0.126 (0/1) | 0.348 (1/1) | 0.133 (0/1) |
| 1,000 | 1 | 0.140 | 0.033 | 0.191 (1/1) | 0.095 (0/1) | 0.153 (1/1) | – | 0.135 (0/1) | 0.170 (1/1) | 0.062 (0/1) | 0.350 (1/1) | 0.093 (0/1) |
| 4,000 | 1 | 0.062 | 0.024 | 0.183 (1/1) | 0.088 (1/1) | 0.053 (0/1) | – | 0.091 (1/1) | 0.135 (1/1) | 0.041 (0/1) | 0.339 (1/1) | 0.091 (1/1) |

### B: in the class, on no list: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.292 | 0.116 | 0.375 (1/1) | 0.193 (0/1) | 0.349 (1/1) | – | 0.256 (0/1) | 0.228 (0/1) | 0.144 (0/1) | 0.375 (1/1) | 0.170 (0/1) |
| 1,000 | 1 | 0.111 | 0.029 | 0.239 (1/1) | 0.187 (1/1) | 0.271 (1/1) | – | 0.222 (1/1) | 0.183 (1/1) | 0.060 (0/1) | 0.352 (1/1) | 0.162 (1/1) |
| 4,000 | 1 | 0.046 | 0.016 | 0.225 (1/1) | 0.106 (1/1) | 0.163 (1/1) | – | 0.166 (1/1) | 0.130 (1/1) | 0.045 (0/1) | 0.348 (1/1) | 0.119 (1/1) |

### B: in the class, on no list: the heteroskedastic cell (n = 1,000)

(no samples)

### C: outside the class: curve over d (n = 1,000, homoskedastic)

(no samples)

### C: outside the class: curve over n, d = 1 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.372 | 0.373 (1/1) | 0.373 (1/1) | 0.373 (1/1) | 0.410 (1/1) | 0.317 (0/1) | 0.321 (0/1) | 0.079 (0/1) | 0.373 (1/1) | 0.375 (1/1) |
| 4,000 | 1 | 0.370 | 0.249 (0/1) | 0.249 (0/1) | 0.302 (0/1) | 0.200 (0/1) | 0.342 (0/1) | 0.126 (0/1) | 0.128 (0/1) | 0.370 (1/1) | 0.370 (1/1) |

### C: outside the class: curve over n, d = 2 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.261 | 0.216 (0/1) | 0.240 (0/1) | 0.214 (0/1) | – | 0.215 (0/1) | 0.193 (0/1) | 0.095 (0/1) | 0.216 (0/1) | 0.242 (0/1) |
| 4,000 | 1 | 0.207 | 0.205 (0/1) | 0.163 (0/1) | 0.205 (0/1) | – | 0.184 (0/1) | 0.142 (0/1) | 0.057 (0/1) | 0.205 (0/1) | 0.206 (0/1) |

### C: outside the class: curve over n, d = 3 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.327 | 0.322 (0/1) | 0.323 (0/1) | 0.314 (0/1) | – | 0.329 (1/1) | 0.265 (0/1) | 0.145 (0/1) | 0.322 (0/1) | 0.314 (0/1) |
| 4,000 | 1 | 0.294 | 0.250 (0/1) | 0.287 (0/1) | 0.290 (0/1) | – | 0.270 (0/1) | 0.194 (0/1) | 0.083 (0/1) | 0.293 (0/1) | 0.291 (0/1) |

### C: outside the class: the heteroskedastic cell (n = 1,000)

(no samples)

## 2. Function error on a fresh sample

### A: listed: curve over d (n = 1,000, homoskedastic)

(no samples)

### A: listed: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.017 | 0.017 | 0.072 (1/1) | 0.072 (1/1) | 0.022 (1/1) | 0.034 (1/1) | 0.068 (1/1) | 0.084 (1/1) | 0.022 (1/1) | 0.022 (1/1) | 0.022 (1/1) |
| 4,000 | 1 | 0.009 | 0.009 | 0.009 (0/1) | 0.009 (0/1) | 0.009 (0/1) | 0.093 (1/1) | 0.017 (1/1) | 0.014 (1/1) | 0.013 (1/1) | 0.009 (0/1) | 0.010 (1/1) |

### A: listed: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.051 | 0.051 | 0.539 (1/1) | 0.438 (1/1) | 0.353 (1/1) | – | 0.360 (1/1) | 0.214 (1/1) | 0.158 (1/1) | 0.589 (1/1) | 0.383 (1/1) |
| 4,000 | 1 | 0.018 | 0.018 | 0.320 (1/1) | 0.108 (1/1) | 0.112 (1/1) | – | 0.253 (1/1) | 0.091 (1/1) | 0.060 (1/1) | 0.600 (1/1) | 0.285 (1/1) |

### A: listed: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.131 | 0.011 | 0.680 (1/1) | 0.615 (1/1) | 0.243 (1/1) | – | 0.462 (1/1) | 0.170 (1/1) | 0.164 (1/1) | 0.709 (1/1) | 0.461 (1/1) |
| 4,000 | 1 | 0.013 | 0.013 | 0.576 (1/1) | 0.353 (1/1) | 0.410 (1/1) | – | 0.242 (1/1) | 0.080 (1/1) | 0.120 (1/1) | 0.666 (1/1) | 0.426 (1/1) |

### A: listed: the heteroskedastic cell (n = 1,000)

(no samples)

### B: in the class, on no list: curve over d (n = 1,000, homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1 | 1 | 0.282 | 0.349 | 0.512 (1/1) | 0.512 (1/1) | 0.462 (1/1) | 0.387 (1/1) | 0.373 (1/1) | 0.365 (1/1) | 0.224 (0/1) | 0.835 (1/1) | 0.538 (1/1) |
| d = 2 | 1 | 0.146 | 0.033 | 0.191 (1/1) | 0.098 (0/1) | 0.150 (1/1) | – | 0.124 (0/1) | 0.162 (1/1) | 0.059 (0/1) | 0.342 (1/1) | 0.101 (0/1) |
| d = 3 | 1 | 0.118 | 0.029 | 0.248 (1/1) | 0.202 (1/1) | 0.293 (1/1) | – | 0.240 (1/1) | 0.228 (1/1) | 0.072 (0/1) | 0.375 (1/1) | 0.170 (1/1) |

### B: in the class, on no list: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.787 | 0.365 | 0.365 (0/1) | 0.365 (0/1) | 0.427 (0/1) | 0.411 (0/1) | 0.360 (0/1) | 0.316 (0/1) | 0.282 (0/1) | 0.720 (0/1) | 0.521 (0/1) |
| 1,000 | 1 | 0.282 | 0.349 | 0.512 (1/1) | 0.512 (1/1) | 0.462 (1/1) | 0.387 (1/1) | 0.373 (1/1) | 0.365 (1/1) | 0.224 (0/1) | 0.835 (1/1) | 0.538 (1/1) |
| 4,000 | 1 | 0.272 | 0.159 | 0.285 (1/1) | 0.285 (1/1) | 0.186 (0/1) | 0.166 (0/1) | 0.139 (0/1) | 0.262 (0/1) | 0.083 (0/1) | 0.823 (1/1) | 0.516 (1/1) |

### B: in the class, on no list: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.237 | 0.078 | 0.405 (1/1) | 0.403 (1/1) | 0.405 (1/1) | – | 0.336 (1/1) | 0.222 (0/1) | 0.146 (0/1) | 0.405 (1/1) | 0.160 (0/1) |
| 1,000 | 1 | 0.146 | 0.033 | 0.191 (1/1) | 0.098 (0/1) | 0.150 (1/1) | – | 0.124 (0/1) | 0.162 (1/1) | 0.059 (0/1) | 0.342 (1/1) | 0.101 (0/1) |
| 4,000 | 1 | 0.063 | 0.023 | 0.182 (1/1) | 0.081 (1/1) | 0.051 (0/1) | – | 0.095 (1/1) | 0.140 (1/1) | 0.039 (0/1) | 0.344 (1/1) | 0.085 (1/1) |

### B: in the class, on no list: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.304 | 0.116 | 0.368 (1/1) | 0.188 (0/1) | 0.330 (1/1) | – | 0.251 (0/1) | 0.222 (0/1) | 0.156 (0/1) | 0.368 (1/1) | 0.155 (0/1) |
| 1,000 | 1 | 0.118 | 0.029 | 0.248 (1/1) | 0.202 (1/1) | 0.293 (1/1) | – | 0.240 (1/1) | 0.228 (1/1) | 0.072 (0/1) | 0.375 (1/1) | 0.170 (1/1) |
| 4,000 | 1 | 0.045 | 0.016 | 0.224 (1/1) | 0.103 (1/1) | 0.153 (1/1) | – | 0.166 (1/1) | 0.134 (1/1) | 0.049 (1/1) | 0.346 (1/1) | 0.115 (1/1) |

### B: in the class, on no list: the heteroskedastic cell (n = 1,000)

(no samples)

### C: outside the class: curve over d (n = 1,000, homoskedastic)

(no samples)

### C: outside the class: curve over n, d = 1 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.373 | 0.376 (1/1) | 0.376 (1/1) | 0.376 (1/1) | 0.415 (1/1) | 0.330 (0/1) | 0.355 (0/1) | 0.085 (0/1) | 0.376 (1/1) | 0.377 (1/1) |
| 4,000 | 1 | 0.364 | 0.265 (0/1) | 0.265 (0/1) | 0.313 (0/1) | 0.204 (0/1) | 0.339 (0/1) | 0.502 (1/1) | 0.216 (0/1) | 0.364 (1/1) | 0.365 (1/1) |

### C: outside the class: curve over n, d = 2 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.310 | 0.250 (0/1) | 0.342 (1/1) | 0.260 (0/1) | – | 0.260 (0/1) | 0.225 (0/1) | 0.074 (0/1) | 0.250 (0/1) | 0.327 (1/1) |
| 4,000 | 1 | 0.206 | 0.205 (0/1) | 0.159 (0/1) | 0.205 (0/1) | – | 0.186 (0/1) | 0.149 (0/1) | 0.055 (0/1) | 0.205 (0/1) | 0.206 (0/1) |

### C: outside the class: curve over n, d = 3 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.291 | 0.289 (0/1) | 0.301 (1/1) | 0.287 (0/1) | – | 0.286 (0/1) | 0.317 (1/1) | 0.270 (0/1) | 0.289 (0/1) | 0.324 (1/1) |
| 4,000 | 1 | 0.290 | 0.289 (0/1) | 0.300 (1/1) | 0.287 (0/1) | – | 0.266 (0/1) | 0.191 (0/1) | 0.112 (0/1) | 0.291 (1/1) | 0.289 (0/1) |

### C: outside the class: the heteroskedastic cell (n = 1,000)

(no samples)

## 3. Derivative error in log x, pooled

### A: listed: curve over d (n = 1,000, homoskedastic)

(no samples)

### A: listed: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.011 | 0.011 | 0.063 (1/1) | 0.063 (1/1) | 0.016 (1/1) | 0.050 (1/1) | 0.043 (1/1) | 0.043 (1/1) | 0.016 (1/1) | 0.016 (1/1) | 0.016 (1/1) |
| 4,000 | 1 | 0.005 | 0.005 | 0.005 (1/1) | 0.005 (1/1) | 0.005 (1/1) | 0.429 (1/1) | 0.020 (1/1) | 0.015 (1/1) | 0.015 (1/1) | 0.005 (1/1) | 0.007 (1/1) |

### A: listed: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.037 | 0.037 | 0.651 (1/1) | 0.464 (1/1) | 0.368 (1/1) | – | 0.326 (1/1) | 0.350 (1/1) | 0.282 (1/1) | 0.659 (1/1) | 0.605 (1/1) |
| 4,000 | 1 | 0.017 | 0.017 | 0.438 (1/1) | 0.183 (1/1) | 0.231 (1/1) | – | 0.237 (1/1) | 0.173 (1/1) | 0.103 (1/1) | 0.608 (1/1) | 0.314 (1/1) |

### A: listed: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.214 | 0.012 | 0.789 (1/1) | 0.631 (1/1) | 0.426 (1/1) | – | 0.609 (1/1) | 0.259 (1/1) | 0.252 (1/1) | 0.782 (1/1) | 0.548 (1/1) |
| 4,000 | 1 | 0.012 | 0.012 | 1.003 (1/1) | 0.499 (1/1) | 0.709 (1/1) | – | 0.429 (1/1) | 0.165 (1/1) | 0.284 (1/1) | 0.744 (1/1) | 0.677 (1/1) |

### A: listed: the heteroskedastic cell (n = 1,000)

(no samples)

### B: in the class, on no list: curve over d (n = 1,000, homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1 | 1 | 0.271 | 0.419 | 0.600 (1/1) | 0.600 (1/1) | 0.550 (1/1) | 0.558 (1/1) | 0.438 (1/1) | 0.539 (1/1) | 0.269 (0/1) | 0.863 (1/1) | 0.617 (1/1) |
| d = 2 | 1 | 0.174 | 0.028 | 0.287 (1/1) | 0.135 (0/1) | 0.273 (1/1) | – | 0.194 (1/1) | 0.263 (1/1) | 0.082 (0/1) | 0.506 (1/1) | 0.137 (0/1) |
| d = 3 | 1 | 0.154 | 0.030 | 0.385 (1/1) | 0.284 (1/1) | 0.434 (1/1) | – | 0.375 (1/1) | 0.292 (1/1) | 0.094 (0/1) | 0.565 (1/1) | 0.272 (1/1) |

### B: in the class, on no list: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 1.195 | 0.400 | 0.391 (0/1) | 0.391 (0/1) | 0.525 (0/1) | 0.597 (0/1) | 0.277 (0/1) | 0.187 (0/1) | 0.476 (0/1) | 0.813 (0/1) | 0.602 (0/1) |
| 1,000 | 1 | 0.271 | 0.419 | 0.600 (1/1) | 0.600 (1/1) | 0.550 (1/1) | 0.558 (1/1) | 0.438 (1/1) | 0.539 (1/1) | 0.269 (0/1) | 0.863 (1/1) | 0.617 (1/1) |
| 4,000 | 1 | 0.325 | 0.238 | 0.329 (1/1) | 0.329 (1/1) | 0.263 (0/1) | 0.342 (1/1) | 0.190 (0/1) | 0.365 (1/1) | 0.114 (0/1) | 0.852 (1/1) | 0.626 (1/1) |

### B: in the class, on no list: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.264 | 0.092 | 0.528 (1/1) | 0.535 (1/1) | 0.528 (1/1) | – | 0.444 (1/1) | 0.385 (1/1) | 0.165 (0/1) | 0.528 (1/1) | 0.208 (0/1) |
| 1,000 | 1 | 0.174 | 0.028 | 0.287 (1/1) | 0.135 (0/1) | 0.273 (1/1) | – | 0.194 (1/1) | 0.263 (1/1) | 0.082 (0/1) | 0.506 (1/1) | 0.137 (0/1) |
| 4,000 | 1 | 0.168 | 0.025 | 0.285 (1/1) | 0.115 (0/1) | 0.074 (0/1) | – | 0.145 (0/1) | 0.295 (1/1) | 0.059 (0/1) | 0.506 (1/1) | 0.123 (0/1) |

### B: in the class, on no list: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.464 | 0.160 | 0.595 (1/1) | 0.300 (0/1) | 0.578 (1/1) | – | 0.397 (0/1) | 0.342 (0/1) | 0.203 (0/1) | 0.595 (1/1) | 0.237 (0/1) |
| 1,000 | 1 | 0.154 | 0.030 | 0.385 (1/1) | 0.284 (1/1) | 0.434 (1/1) | – | 0.375 (1/1) | 0.292 (1/1) | 0.094 (0/1) | 0.565 (1/1) | 0.272 (1/1) |
| 4,000 | 1 | 0.056 | 0.019 | 0.353 (1/1) | 0.175 (1/1) | 0.217 (1/1) | – | 0.279 (1/1) | 0.252 (1/1) | 0.076 (1/1) | 0.555 (1/1) | 0.181 (1/1) |

### B: in the class, on no list: the heteroskedastic cell (n = 1,000)

(no samples)

### C: outside the class: curve over d (n = 1,000, homoskedastic)

(no samples)

### C: outside the class: curve over n, d = 1 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.778 | 0.778 (0/1) | 0.778 (0/1) | 0.778 (0/1) | 0.846 (1/1) | 0.649 (0/1) | 0.500 (0/1) | 0.174 (0/1) | 0.778 (0/1) | 0.780 (1/1) |
| 4,000 | 1 | 0.771 | 0.463 (0/1) | 0.463 (0/1) | 0.605 (0/1) | 0.401 (0/1) | 0.720 (0/1) | 0.202 (0/1) | 0.224 (0/1) | 0.771 (1/1) | 0.771 (1/1) |

### C: outside the class: curve over n, d = 2 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.498 | 0.473 (0/1) | 0.528 (1/1) | 0.471 (0/1) | – | 0.469 (0/1) | 0.379 (0/1) | 0.111 (0/1) | 0.473 (0/1) | 0.530 (1/1) |
| 4,000 | 1 | 0.459 | 0.460 (1/1) | 0.299 (0/1) | 0.460 (1/1) | – | 0.434 (0/1) | 0.250 (0/1) | 0.125 (0/1) | 0.460 (1/1) | 0.462 (1/1) |

### C: outside the class: curve over n, d = 3 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.733 | 0.729 (0/1) | 0.741 (1/1) | 0.729 (0/1) | – | 0.729 (0/1) | 0.534 (0/1) | 0.293 (0/1) | 0.729 (0/1) | 0.731 (0/1) |
| 4,000 | 1 | 0.704 | 0.537 (0/1) | 0.637 (0/1) | 0.702 (0/1) | – | 0.650 (0/1) | 0.412 (0/1) | 0.261 (0/1) | 0.704 (1/1) | 0.699 (0/1) |

### C: outside the class: the heteroskedastic cell (n = 1,000)

(no samples)

## 4. Elasticity error at the median point

### A: listed: curve over d (n = 1,000, homoskedastic)

(no samples)

### A: listed: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.022 | 0.022 | 0.172 (1/1) | 0.172 (1/1) | 0.032 (1/1) | 0.026 (1/1) | 0.068 (1/1) | 0.024 (1/1) | 0.031 (1/1) | 0.032 (1/1) | 0.032 (1/1) |
| 4,000 | 1 | 0.010 | 0.010 | 0.010 (1/1) | 0.010 (1/1) | 0.010 (1/1) | 1.387 (1/1) | 0.051 (1/1) | 0.035 (1/1) | 0.036 (1/1) | 0.010 (1/1) | 0.010 (1/1) |

### A: listed: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.009 | 0.009 | 0.117 (1/1) | 0.039 (1/1) | 0.053 (1/1) | – | 0.119 (1/1) | 0.076 (1/1) | 0.243 (1/1) | 0.012 (1/1) | 0.380 (1/1) |
| 4,000 | 1 | 0.005 | 0.005 | 0.126 (1/1) | 0.094 (1/1) | 0.115 (1/1) | – | 0.104 (1/1) | 0.091 (1/1) | 0.029 (1/1) | 0.013 (1/1) | 0.278 (1/1) |

### A: listed: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.047 | 0.003 | 0.472 (1/1) | 0.436 (1/1) | 0.059 (1/1) | – | 0.173 (1/1) | 0.103 (1/1) | 0.056 (1/1) | 0.077 (1/1) | 0.733 (1/1) |
| 4,000 | 1 | 0.004 | 0.004 | 0.204 (1/1) | 0.100 (1/1) | 0.118 (1/1) | – | 0.215 (1/1) | 0.041 (1/1) | 0.117 (1/1) | 0.028 (1/1) | 0.928 (1/1) |

### A: listed: the heteroskedastic cell (n = 1,000)

(no samples)

### B: in the class, on no list: curve over d (n = 1,000, homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1 | 1 | 0.027 | 0.125 | 0.202 (1/1) | 0.202 (1/1) | 0.188 (1/1) | 0.011 (0/1) | 0.139 (1/1) | 0.178 (1/1) | 0.042 (1/1) | 0.236 (1/1) | 0.215 (1/1) |
| d = 2 | 1 | 0.042 | 0.005 | 0.034 (0/1) | 0.026 (0/1) | 0.034 (0/1) | – | 0.032 (0/1) | 0.027 (0/1) | 0.017 (0/1) | 0.058 (1/1) | 0.024 (0/1) |
| d = 3 | 1 | 0.032 | 0.005 | 0.044 (1/1) | 0.053 (1/1) | 0.031 (0/1) | – | 0.027 (0/1) | 0.034 (1/1) | 0.007 (0/1) | 0.042 (1/1) | 0.019 (0/1) |

### B: in the class, on no list: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.206 | 0.031 | 0.112 (0/1) | 0.112 (0/1) | 0.182 (0/1) | 0.001 (0/1) | 0.051 (0/1) | 0.060 (0/1) | 0.060 (0/1) | 0.192 (0/1) | 0.232 (1/1) |
| 1,000 | 1 | 0.027 | 0.125 | 0.202 (1/1) | 0.202 (1/1) | 0.188 (1/1) | 0.011 (0/1) | 0.139 (1/1) | 0.178 (1/1) | 0.042 (1/1) | 0.236 (1/1) | 0.215 (1/1) |
| 4,000 | 1 | 0.055 | 0.020 | 0.074 (1/1) | 0.074 (1/1) | 0.048 (0/1) | 0.192 (1/1) | 0.031 (0/1) | 0.095 (1/1) | 0.052 (0/1) | 0.207 (1/1) | 0.226 (1/1) |

### B: in the class, on no list: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.006 | 0.034 | 0.071 (1/1) | 0.068 (1/1) | 0.071 (1/1) | – | 0.054 (1/1) | 0.070 (1/1) | 0.017 (1/1) | 0.071 (1/1) | 0.018 (1/1) |
| 1,000 | 1 | 0.042 | 0.005 | 0.034 (0/1) | 0.026 (0/1) | 0.034 (0/1) | – | 0.032 (0/1) | 0.027 (0/1) | 0.017 (0/1) | 0.058 (1/1) | 0.024 (0/1) |
| 4,000 | 1 | 0.034 | 0.006 | 0.024 (0/1) | 0.012 (0/1) | 0.003 (0/1) | – | 0.026 (0/1) | 0.083 (1/1) | 0.006 (0/1) | 0.055 (1/1) | 0.022 (0/1) |

### B: in the class, on no list: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.026 | 0.034 | 0.027 (1/1) | 0.037 (1/1) | 0.041 (1/1) | – | 0.012 (0/1) | 0.019 (0/1) | 0.034 (1/1) | 0.027 (1/1) | 0.021 (0/1) |
| 1,000 | 1 | 0.032 | 0.005 | 0.044 (1/1) | 0.053 (1/1) | 0.031 (0/1) | – | 0.027 (0/1) | 0.034 (1/1) | 0.007 (0/1) | 0.042 (1/1) | 0.019 (0/1) |
| 4,000 | 1 | 0.008 | 0.004 | 0.018 (1/1) | 0.017 (1/1) | 0.023 (1/1) | – | 0.020 (1/1) | 0.031 (1/1) | 0.002 (0/1) | 0.036 (1/1) | 0.020 (1/1) |

### B: in the class, on no list: the heteroskedastic cell (n = 1,000)

(no samples)

### C: outside the class: curve over d (n = 1,000, homoskedastic)

(no samples)

### C: outside the class: curve over n, d = 1 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.955 | 0.958 (1/1) | 0.958 (1/1) | 0.958 (1/1) | 1.674 (1/1) | 0.342 (0/1) | 1.458 (1/1) | 0.671 (0/1) | 0.958 (1/1) | 0.968 (1/1) |
| 4,000 | 1 | 1.188 | 0.086 (0/1) | 0.086 (0/1) | 1.063 (0/1) | 0.383 (0/1) | 1.023 (0/1) | 0.522 (0/1) | 0.549 (0/1) | 1.185 (0/1) | 1.184 (0/1) |

### C: outside the class: curve over n, d = 2 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.394 | 0.454 (1/1) | 0.438 (1/1) | 0.451 (1/1) | – | 0.372 (0/1) | 0.194 (0/1) | 0.186 (0/1) | 0.454 (1/1) | 0.462 (1/1) |
| 4,000 | 1 | 0.505 | 0.510 (1/1) | 0.267 (0/1) | 0.510 (1/1) | – | 0.437 (0/1) | 0.156 (0/1) | 0.119 (0/1) | 0.510 (1/1) | 0.510 (1/1) |

### C: outside the class: curve over n, d = 3 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.688 | 0.692 (1/1) | 0.676 (0/1) | 0.678 (0/1) | – | 0.727 (1/1) | 0.240 (0/1) | 0.321 (0/1) | 0.692 (1/1) | 0.689 (1/1) |
| 4,000 | 1 | 0.717 | 0.406 (0/1) | 0.554 (0/1) | 0.706 (0/1) | – | 0.604 (0/1) | 0.366 (0/1) | 0.268 (0/1) | 0.718 (1/1) | 0.719 (1/1) |

### C: outside the class: the heteroskedastic cell (n = 1,000)

(no samples)

## 5. Elasticity error, RMS over the interior points

### A: listed: curve over d (n = 1,000, homoskedastic)

(no samples)

### A: listed: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.022 | 0.022 | 0.126 (1/1) | 0.126 (1/1) | 0.032 (1/1) | 0.101 (1/1) | 0.086 (1/1) | 0.086 (1/1) | 0.031 (1/1) | 0.032 (1/1) | 0.032 (1/1) |
| 4,000 | 1 | 0.010 | 0.010 | 0.010 (1/1) | 0.010 (1/1) | 0.010 (1/1) | 0.857 (1/1) | 0.039 (1/1) | 0.029 (1/1) | 0.030 (1/1) | 0.010 (1/1) | 0.015 (1/1) |

### A: listed: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.009 | 0.009 | 0.538 (1/1) | 0.556 (1/1) | 0.598 (1/1) | – | 0.529 (1/1) | 0.281 (1/1) | 0.301 (1/1) | 0.884 (1/1) | 0.893 (1/1) |
| 4,000 | 1 | 0.006 | 0.006 | 0.249 (1/1) | 0.258 (1/1) | 0.275 (1/1) | – | 0.385 (1/1) | 0.173 (1/1) | 0.080 (1/1) | 0.833 (1/1) | 0.486 (1/1) |

### A: listed: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.106 | 0.004 | 0.559 (1/1) | 0.653 (1/1) | 0.413 (1/1) | – | 0.467 (1/1) | 0.260 (1/1) | 0.378 (1/1) | 0.645 (1/1) | 0.861 (1/1) |
| 4,000 | 1 | 0.004 | 0.004 | 0.776 (1/1) | 0.520 (1/1) | 0.546 (1/1) | – | 0.344 (1/1) | 0.183 (1/1) | 0.207 (1/1) | 0.681 (1/1) | 0.940 (1/1) |

### A: listed: the heteroskedastic cell (n = 1,000)

(no samples)

### B: in the class, on no list: curve over d (n = 1,000, homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1 | 1 | 0.155 | 0.155 | 0.214 (1/1) | 0.214 (1/1) | 0.193 (1/1) | 0.187 (1/1) | 0.169 (1/1) | 0.244 (1/1) | 0.116 (0/1) | 0.332 (1/1) | 0.222 (1/1) |
| d = 2 | 1 | 0.308 | 0.005 | 0.091 (0/1) | 0.100 (0/1) | 0.157 (0/1) | – | 0.073 (0/1) | 0.081 (0/1) | 0.045 (0/1) | 0.363 (1/1) | 0.103 (0/1) |
| d = 3 | 1 | 0.035 | 0.006 | 0.088 (1/1) | 0.071 (1/1) | 0.103 (1/1) | – | 0.086 (1/1) | 0.064 (1/1) | 0.021 (0/1) | 0.139 (1/1) | 0.067 (1/1) |

### B: in the class, on no list: curve over n, d = 1 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.587 | 0.155 | 0.323 (0/1) | 0.323 (0/1) | 0.207 (0/1) | 0.214 (0/1) | 0.309 (0/1) | 0.098 (0/1) | 0.123 (0/1) | 0.284 (0/1) | 0.233 (0/1) |
| 1,000 | 1 | 0.155 | 0.155 | 0.214 (1/1) | 0.214 (1/1) | 0.193 (1/1) | 0.187 (1/1) | 0.169 (1/1) | 0.244 (1/1) | 0.116 (0/1) | 0.332 (1/1) | 0.222 (1/1) |
| 4,000 | 1 | 0.159 | 0.091 | 0.114 (0/1) | 0.114 (0/1) | 0.091 (0/1) | 0.141 (0/1) | 0.091 (0/1) | 0.131 (0/1) | 0.049 (0/1) | 0.309 (1/1) | 0.235 (1/1) |

### B: in the class, on no list: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.251 | 0.031 | 0.286 (1/1) | 0.909 (1/1) | 0.286 (1/1) | – | 0.261 (1/1) | 0.351 (1/1) | 0.312 (1/1) | 0.286 (1/1) | 0.292 (1/1) |
| 1,000 | 1 | 0.308 | 0.005 | 0.091 (0/1) | 0.100 (0/1) | 0.157 (0/1) | – | 0.073 (0/1) | 0.081 (0/1) | 0.045 (0/1) | 0.363 (1/1) | 0.103 (0/1) |
| 4,000 | 1 | 0.070 | 0.007 | 0.085 (1/1) | 0.141 (1/1) | 0.022 (0/1) | – | 0.071 (1/1) | 0.133 (1/1) | 0.022 (0/1) | 0.339 (1/1) | 0.150 (1/1) |

### B: in the class, on no list: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.250 | 0.035 | 0.269 (1/1) | 0.123 (0/1) | 0.174 (0/1) | – | 0.111 (0/1) | 0.089 (0/1) | 0.111 (0/1) | 0.269 (1/1) | 0.140 (0/1) |
| 1,000 | 1 | 0.035 | 0.006 | 0.088 (1/1) | 0.071 (1/1) | 0.103 (1/1) | – | 0.086 (1/1) | 0.064 (1/1) | 0.021 (0/1) | 0.139 (1/1) | 0.067 (1/1) |
| 4,000 | 1 | 0.026 | 0.005 | 0.076 (1/1) | 0.040 (1/1) | 0.052 (1/1) | – | 0.058 (1/1) | 0.081 (1/1) | 0.016 (0/1) | 0.139 (1/1) | 0.060 (1/1) |

### B: in the class, on no list: the heteroskedastic cell (n = 1,000)

(no samples)

### C: outside the class: curve over d (n = 1,000, homoskedastic)

(no samples)

### C: outside the class: curve over n, d = 1 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 1.691 | 1.691 (0/1) | 1.691 (0/1) | 1.691 (0/1) | 1.837 (1/1) | 1.409 (0/1) | 1.087 (0/1) | 0.378 (0/1) | 1.691 (0/1) | 1.695 (1/1) |
| 4,000 | 1 | 1.661 | 0.998 (0/1) | 0.998 (0/1) | 1.304 (0/1) | 0.863 (0/1) | 1.551 (0/1) | 0.435 (0/1) | 0.482 (0/1) | 1.661 (1/1) | 1.661 (1/1) |

### C: outside the class: curve over n, d = 2 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.489 | 0.464 (0/1) | 0.519 (1/1) | 0.463 (0/1) | – | 0.460 (0/1) | 0.372 (0/1) | 0.109 (0/1) | 0.464 (0/1) | 0.521 (1/1) |
| 4,000 | 1 | 0.460 | 0.461 (1/1) | 0.300 (0/1) | 0.461 (1/1) | – | 0.436 (0/1) | 0.251 (0/1) | 0.126 (0/1) | 0.461 (1/1) | 0.463 (1/1) |

### C: outside the class: curve over n, d = 3 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.688 | 0.685 (0/1) | 0.695 (1/1) | 0.685 (0/1) | – | 0.685 (0/1) | 0.501 (0/1) | 0.275 (0/1) | 0.685 (0/1) | 0.686 (0/1) |
| 4,000 | 1 | 0.649 | 0.495 (0/1) | 0.588 (0/1) | 0.648 (0/1) | – | 0.599 (0/1) | 0.381 (0/1) | 0.241 (0/1) | 0.650 (1/1) | 0.645 (0/1) |

### C: outside the class: the heteroskedastic cell (n = 1,000)

(no samples)

## 6. Returns-to-scale error at the median point (d >= 2)

### A: listed: curve over d (n = 1,000, homoskedastic)

(no samples)

### A: listed: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.018 | 0.018 | 0.113 (1/1) | 0.078 (1/1) | 0.106 (1/1) | – | 0.238 (1/1) | 0.074 (1/1) | 0.176 (1/1) | 0.025 (1/1) | 0.760 (1/1) |
| 4,000 | 1 | 0.007 | 0.007 | 0.252 (1/1) | 0.189 (1/1) | 0.231 (1/1) | – | 0.078 (1/1) | 0.183 (1/1) | 0.047 (1/1) | 0.025 (1/1) | 0.556 (1/1) |

### A: listed: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.006 | 0.010 | 0.407 (1/1) | 0.144 (1/1) | 0.160 (1/1) | – | 0.518 (1/1) | 0.308 (1/1) | 0.086 (1/1) | 0.213 (1/1) | 2.198 (1/1) |
| 4,000 | 1 | 0.006 | 0.006 | 0.341 (1/1) | 0.301 (1/1) | 0.250 (1/1) | – | 0.644 (1/1) | 0.115 (1/1) | 0.350 (1/1) | 0.082 (1/1) | 2.785 (1/1) |

### A: listed: the heteroskedastic cell (n = 1,000)

(no samples)

### B: in the class, on no list: curve over d (n = 1,000, homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1 | 1 | 0.027 | 0.125 | 0.202 (1/1) | 0.202 (1/1) | 0.188 (1/1) | 0.011 (0/1) | 0.139 (1/1) | 0.178 (1/1) | 0.042 (1/1) | 0.236 (1/1) | 0.215 (1/1) |
| d = 2 | 1 | 0.064 | 0.010 | 0.069 (1/1) | 0.053 (0/1) | 0.029 (0/1) | – | 0.056 (0/1) | 0.050 (0/1) | 0.034 (0/1) | 0.116 (1/1) | 0.022 (0/1) |
| d = 3 | 1 | 0.010 | 0.012 | 0.080 (1/1) | 0.076 (1/1) | 0.073 (1/1) | – | 0.080 (1/1) | 0.032 (1/1) | 0.001 (0/1) | 0.126 (1/1) | 0.035 (1/1) |

### B: in the class, on no list: curve over n, d = 2 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.011 | 0.021 | 0.142 (1/1) | 0.136 (1/1) | 0.142 (1/1) | – | 0.108 (1/1) | 0.141 (1/1) | 0.004 (0/1) | 0.142 (1/1) | 0.036 (1/1) |
| 1,000 | 1 | 0.064 | 0.010 | 0.069 (1/1) | 0.053 (0/1) | 0.029 (0/1) | – | 0.056 (0/1) | 0.050 (0/1) | 0.034 (0/1) | 0.116 (1/1) | 0.022 (0/1) |
| 4,000 | 1 | 0.056 | 0.013 | 0.049 (0/1) | 0.015 (0/1) | 0.005 (0/1) | – | 0.008 (0/1) | 0.167 (1/1) | 0.011 (0/1) | 0.109 (1/1) | 0.001 (0/1) |

### B: in the class, on no list: curve over n, d = 3 (homoskedastic)

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.036 | 0.042 | 0.037 (1/1) | 0.111 (1/1) | 0.046 (1/1) | – | 0.010 (0/1) | 0.056 (1/1) | 0.102 (1/1) | 0.037 (1/1) | 0.064 (1/1) |
| 1,000 | 1 | 0.010 | 0.012 | 0.080 (1/1) | 0.076 (1/1) | 0.073 (1/1) | – | 0.080 (1/1) | 0.032 (1/1) | 0.001 (0/1) | 0.126 (1/1) | 0.035 (1/1) |
| 4,000 | 1 | 0.001 | 0.003 | 0.054 (1/1) | 0.050 (1/1) | 0.010 (1/1) | – | 0.020 (1/1) | 0.032 (1/1) | 0.006 (1/1) | 0.107 (1/1) | 0.002 (1/1) |

### B: in the class, on no list: the heteroskedastic cell (n = 1,000)

(no samples)

### C: outside the class: curve over d (n = 1,000, homoskedastic)

(no samples)

### C: outside the class: curve over n, d = 2 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 0.788 | 0.908 (1/1) | 0.877 (1/1) | 0.902 (1/1) | – | 0.745 (0/1) | 0.388 (0/1) | 0.372 (0/1) | 0.908 (1/1) | 0.924 (1/1) |
| 4,000 | 1 | 1.009 | 1.020 (1/1) | 0.333 (0/1) | 1.020 (1/1) | – | 0.874 (0/1) | 0.219 (0/1) | 0.237 (0/1) | 1.020 (1/1) | 1.020 (1/1) |

### C: outside the class: curve over n, d = 3 (homoskedastic)

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 250 | 1 | 2.063 | 2.075 (1/1) | 2.029 (0/1) | 2.033 (0/1) | – | 2.180 (1/1) | 0.468 (0/1) | 0.630 (0/1) | 2.075 (1/1) | 2.067 (1/1) |
| 4,000 | 1 | 2.151 | 0.168 (0/1) | 1.662 (0/1) | 2.119 (0/1) | – | 1.812 (0/1) | 1.097 (0/1) | 0.805 (0/1) | 2.155 (1/1) | 2.156 (1/1) |

### C: outside the class: the heteroskedastic cell (n = 1,000)

(no samples)

## 7. Share within 0.2 (function error in the sample)

| d | n | cell | group | samples | P | T | LT | ST | O | oracle | sieve_add | sieve | pen | pen_paper | kiv | rkhs | cf | loglin | translog |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 250 | hom | A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) |
| 1 | 250 | hom | B | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) |
| 1 | 250 | hom | C | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 1 | 1,000 | hom | B | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) |
| 1 | 4,000 | hom | A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) |
| 1 | 4,000 | hom | B | 1 | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | – | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 1 | 4,000 | hom | C | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | 250 | hom | A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | 250 | hom | B | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | – | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 2 | 250 | hom | C | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | 1,000 | hom | B | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 2 | 4,000 | hom | A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | 4,000 | hom | B | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 2 | 4,000 | hom | C | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | – | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 3 | 250 | hom | A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 3 | 250 | hom | B | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | – | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 3 | 250 | hom | C | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 3 | 1,000 | hom | B | 1 | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 3 | 4,000 | hom | A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 3 | 4,000 | hom | B | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | – | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 3 | 4,000 | hom | C | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |

## 8. The arms: median function error and median derivative error

best: the smallest error in the sample among P's candidates (not an estimator: what P could select).

| d | n | cell | group | samples | P | T | LT | ST | O | oracle | best | derivative: P | T | LT | ST | O | oracle |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 250 | hom | A | 1 | 0.018 | 0.018 | 0.018 | 0.018 | – | 0.018 | 0.018 | 0.011 | 0.011 | 0.011 | 0.011 | – | 0.011 |
| 1 | 250 | hom | B | 1 | 0.788 | 0.788 | 0.788 | 0.788 | – | 0.336 | 0.320 | 1.195 | 1.195 | 1.195 | 1.195 | – | 0.400 |
| 1 | 250 | hom | C | 1 | 0.372 | 0.373 | 0.372 | 0.372 | – | – | 0.260 | 0.778 | 0.778 | 0.778 | 0.778 | – | – |
| 1 | 1,000 | hom | B | 1 | 0.282 | 0.681 | 0.410 | 0.282 | 0.681 | 0.343 | 0.256 | 0.271 | 0.737 | 0.533 | 0.271 | 0.737 | 0.419 |
| 1 | 4,000 | hom | A | 1 | 0.009 | 0.009 | 0.009 | 0.009 | – | 0.009 | 0.009 | 0.005 | 0.005 | 0.005 | 0.005 | – | 0.005 |
| 1 | 4,000 | hom | B | 1 | 0.269 | 0.515 | 0.173 | 0.269 | – | 0.160 | 0.135 | 0.325 | 1.059 | 0.216 | 0.325 | – | 0.238 |
| 1 | 4,000 | hom | C | 1 | 0.370 | 0.370 | 0.370 | 0.370 | – | – | 0.186 | 0.771 | 0.771 | 0.771 | 0.771 | – | – |
| 2 | 250 | hom | A | 1 | 0.054 | 0.054 | 0.054 | 0.054 | – | 0.054 | 0.040 | 0.037 | 0.037 | 0.037 | 0.037 | – | 0.037 |
| 2 | 250 | hom | B | 1 | 0.173 | 0.348 | 0.348 | 0.173 | – | 0.075 | 0.122 | 0.264 | 0.529 | 0.529 | 0.264 | – | 0.092 |
| 2 | 250 | hom | C | 1 | 0.261 | 0.218 | 0.218 | 0.261 | – | – | 0.172 | 0.498 | 0.477 | 0.477 | 0.498 | – | – |
| 2 | 1,000 | hom | B | 1 | 0.140 | 0.094 | 0.094 | 0.140 | 0.080 | 0.033 | 0.034 | 0.174 | 0.136 | 0.136 | 0.174 | 0.114 | 0.028 |
| 2 | 4,000 | hom | A | 1 | 0.018 | 0.018 | 0.018 | 0.018 | – | 0.018 | 0.016 | 0.017 | 0.017 | 0.017 | 0.017 | – | 0.017 |
| 2 | 4,000 | hom | B | 1 | 0.062 | 0.091 | 0.091 | 0.062 | – | 0.024 | 0.023 | 0.168 | 0.125 | 0.125 | 0.168 | – | 0.025 |
| 2 | 4,000 | hom | C | 1 | 0.207 | 0.204 | 0.204 | 0.207 | – | – | 0.143 | 0.459 | 0.460 | 0.460 | 0.459 | – | – |
| 3 | 250 | hom | A | 1 | 0.125 | 0.017 | 0.017 | 0.125 | – | 0.017 | 0.010 | 0.214 | 0.012 | 0.012 | 0.214 | – | 0.012 |
| 3 | 250 | hom | B | 1 | 0.292 | 0.242 | 0.256 | 0.292 | – | 0.116 | 0.130 | 0.464 | 0.399 | 0.731 | 0.464 | – | 0.160 |
| 3 | 250 | hom | C | 1 | 0.327 | 0.320 | 0.320 | 0.327 | – | – | 0.290 | 0.733 | 0.729 | 0.729 | 0.733 | – | – |
| 3 | 1,000 | hom | B | 1 | 0.111 | 0.239 | 0.169 | 0.111 | 0.156 | 0.029 | 0.045 | 0.154 | 0.400 | 0.184 | 0.154 | 0.297 | 0.030 |
| 3 | 4,000 | hom | A | 1 | 0.011 | 0.011 | 0.011 | 0.011 | – | 0.011 | 0.011 | 0.012 | 0.012 | 0.012 | 0.012 | – | 0.012 |
| 3 | 4,000 | hom | B | 1 | 0.046 | 0.123 | 0.123 | 0.046 | – | 0.016 | 0.046 | 0.056 | 0.184 | 0.184 | 0.056 | – | 0.019 |
| 3 | 4,000 | hom | C | 1 | 0.294 | 0.294 | 0.294 | 0.294 | – | – | 0.288 | 0.704 | 0.704 | 0.704 | 0.704 | – | – |

## 9. The true form: among the candidates of an arm / selected by it (groups A and B)

| d | n | cell | group | samples | P: among / selected | T: among / selected | LT: among / selected | ST: among / selected | O: among / selected |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 250 | hom | A | 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | – |
| 1 | 250 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | – |
| 1 | 1,000 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 |
| 1 | 4,000 | hom | A | 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | – |
| 1 | 4,000 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | – |
| 2 | 250 | hom | A | 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | – |
| 2 | 250 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | – |
| 2 | 1,000 | hom | B | 1 | 1 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 1 / 0 of 1 | 1 / 0 of 1 |
| 2 | 4,000 | hom | A | 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | – |
| 2 | 4,000 | hom | B | 1 | 1 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 1 / 0 of 1 | – |
| 3 | 250 | hom | A | 1 | 1 / 0 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 0 of 1 | – |
| 3 | 250 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | – |
| 3 | 1,000 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 |
| 3 | 4,000 | hom | A | 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | – |
| 3 | 4,000 | hom | B | 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | 0 / 0 of 1 | – |

## 10. Verdicts of P (and of O at n = 1,000)

positive: for d = 1 the amended verdict (report identified and check deviation <= 0.10); for d > 1 the report identified. The check of d > 1 is recorded (amended) but is not part of the verdict.

| d | n | cell | group | arm | samples | identified (report) | amended | positive | positive and within 0.2 | not positive and within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 250 | hom | A | P | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 1 | 250 | hom | B | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 1 | 250 | hom | C | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 1 | 1,000 | hom | B | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 1 | 1,000 | hom | B | O | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 1 | 4,000 | hom | A | P | 1 | 1 | 1 | 1 | 1/1 (100%) | – |
| 1 | 4,000 | hom | B | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 1 | 4,000 | hom | C | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 2 | 250 | hom | A | P | 1 | 1 | 1 | 1 | 1/1 (100%) | – |
| 2 | 250 | hom | B | P | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 2 | 250 | hom | C | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 2 | 1,000 | hom | B | P | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 2 | 1,000 | hom | B | O | 1 | 1 | 1 | 1 | 1/1 (100%) | – |
| 2 | 4,000 | hom | A | P | 1 | 1 | 1 | 1 | 1/1 (100%) | – |
| 2 | 4,000 | hom | B | P | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 2 | 4,000 | hom | C | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 3 | 250 | hom | A | P | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 3 | 250 | hom | B | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 3 | 250 | hom | C | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 3 | 1,000 | hom | B | P | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 3 | 1,000 | hom | B | O | 1 | 0 | 0 | 0 | – | 1/1 (100%) |
| 3 | 4,000 | hom | A | P | 1 | 1 | 1 | 1 | 1/1 (100%) | – |
| 3 | 4,000 | hom | B | P | 1 | 1 | 1 | 1 | 1/1 (100%) | – |
| 3 | 4,000 | hom | C | P | 1 | 0 | 0 | 0 | – | 0/1 (0%) |

## 11. Derivative error per regressor (median), n = 1,000, homoskedastic

| d | group | regressor | samples | P | sieve | pen | kiv | rkhs | cf | loglin | translog |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | B | x0 | 1 | 0.097 | 0.126 | 0.245 | 0.134 | 0.239 | 0.074 | 0.466 | 0.119 |
| 2 | B | x1 | 1 | 0.272 | 0.153 | 0.324 | 0.281 | 0.307 | 0.097 | 0.583 | 0.169 |
| 3 | B | x0 | 1 | 0.133 | 0.175 | 0.345 | 0.283 | 0.240 | 0.072 | 0.507 | 0.163 |
| 3 | B | x1 | 1 | 0.156 | 0.207 | 0.484 | 0.379 | 0.286 | 0.096 | 0.621 | 0.263 |
| 3 | B | x2 | 1 | 0.217 | 0.605 | 0.624 | 0.626 | 0.458 | 0.151 | 0.673 | 0.532 |

## 12. Worker-seconds per sample (medians)

Generation and scoring per arm, as recorded by the run (an arm is charged its first step, library, searches, the refits of its candidates and its report and check); the first search of each worker process includes Julia's compilation. Baselines: their fit in the analysis. all: run + analysis of a sample.

| d | n | cell | samples | P | T | LT | ST | O | library | one search (not first) | sieve_add | sieve_tensor | pen | pen_paper | kiv | rkhs | cf | loglin | translog | run | analysis | all |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 250 | hom | 3 | 520.953 | 2.855 | 52.367 | 429.284 | – | 11.588 | 66.720 | 0.058 | – | 0.248 | 0.335 | 0.043 | 0.065 | 0.078 | 0.000 | 0.000 | 568.326 | 1.452 | 570.672 |
| 1 | 1,000 | hom | 1 | 462.307 | 1.307 | 30.636 | 400.850 | 380.568 | 14.880 | 122.710 | 0.068 | – | 0.325 | 0.091 | 0.365 | 0.260 | 0.086 | 0.000 | 0.000 | 872.755 | 2.210 | 874.965 |
| 1 | 4,000 | hom | 3 | 497.428 | 4.450 | 77.282 | 280.342 | – | 15.176 | 74.515 | 0.107 | – | 0.489 | 0.171 | 0.640 | 0.679 | 0.133 | 0.000 | 0.000 | 556.165 | 3.776 | 559.942 |
| 2 | 250 | hom | 3 | 241.519 | 1.307 | 42.388 | 160.764 | – | 19.543 | 51.056 | 0.064 | 0.087 | 0.619 | – | 0.068 | 0.132 | 0.408 | 0.000 | 0.000 | 261.694 | 3.138 | 264.832 |
| 2 | 1,000 | hom | 1 | 538.294 | 1.120 | 38.086 | 445.793 | 453.073 | 22.025 | 141.891 | 0.128 | 0.245 | 0.810 | – | 1.008 | 1.119 | 0.604 | 0.000 | 0.000 | 1012.321 | 6.585 | 1018.906 |
| 2 | 4,000 | hom | 3 | 388.416 | 2.268 | 66.094 | 213.526 | – | 30.978 | 68.573 | 0.187 | 0.474 | 1.378 | – | 1.802 | 1.704 | 0.764 | 0.001 | 0.000 | 389.914 | 10.196 | 400.300 |
| 3 | 250 | hom | 3 | 297.658 | 1.189 | 98.835 | 136.257 | – | 76.728 | 43.578 | 0.102 | 0.043 | 1.038 | – | 0.145 | 0.324 | 0.668 | 0.000 | 0.000 | 338.640 | 6.119 | 344.759 |
| 3 | 1,000 | hom | 1 | 359.398 | 1.751 | 60.054 | 225.919 | 275.810 | 47.580 | 81.989 | 0.180 | 0.309 | 1.198 | – | 1.448 | 1.654 | 1.124 | 0.001 | 0.000 | 716.474 | 9.171 | 725.644 |
| 3 | 4,000 | hom | 3 | 611.667 | 4.103 | 76.556 | 174.360 | – | 48.476 | 56.975 | 0.274 | 0.608 | 2.385 | – | 3.709 | 3.080 | 1.296 | 0.002 | 0.001 | 668.792 | 16.943 | 684.579 |

## 13. Failures

- run records with an error: 0 of 21 (samples never run successfully: 0)
- analysis records with an exception: 0 of 21
- estimators that raised: none
- estimates not finite on the sample: none

## Full-run estimate from the trial (worker-seconds)

Per sample: median of run + analysis over the trial samples of (d, n), first searches replaced by the median later search; missing n interpolated linearly on log n. The heteroskedastic cell is charged as the homoskedastic cell at n = 1,000.

| d | n | worker-seconds per sample | source |
|---|---|---|---|
| 1 | 250 | 359 | measured |
| 1 | 500 | 427 | interpolated between 250 and 1000 |
| 1 | 1,000 | 496 | measured |
| 1 | 2,000 | 528 | interpolated between 1000 and 4000 |
| 1 | 4,000 | 560 | measured |
| 2 | 250 | 265 | measured |
| 2 | 500 | 416 | interpolated between 250 and 1000 |
| 2 | 1,000 | 567 | measured |
| 2 | 2,000 | 484 | interpolated between 1000 and 4000 |
| 2 | 4,000 | 400 | measured |
| 3 | 250 | 345 | measured |
| 3 | 500 | 398 | interpolated between 250 and 1000 |
| 3 | 1,000 | 452 | measured |
| 3 | 2,000 | 568 | interpolated between 1000 and 4000 |
| 3 | 4,000 | 685 | measured |

| d | arm O, extra worker-seconds per sample at n = 1,000 |
|---|---|
| 1 | 379.260 |
| 2 | 451.952 |
| 3 | 274.059 |

- 20 seeds per law and cell: 3,240 samples, 534 worker-hours; wall time 267 h with 2 workers, 178 h with 3 (if 3 workers ran as fast as 2, which they do not on this machine).
- 16 seeds per law and cell: 2,592 samples, 427 worker-hours; wall time 213 h with 2 workers, 142 h with 3 (if 3 workers ran as fast as 2, which they do not on this machine).
- 12 seeds per law and cell: 1,944 samples, 320 worker-hours; wall time 160 h with 2 workers, 107 h with 3 (if 3 workers ran as fast as 2, which they do not on this machine).

