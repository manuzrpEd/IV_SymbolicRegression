# Phase 36, part A: the strength of the instruments of the simulations in conventional units

Descriptive. Every sample of the candidate records of Phases 26, 27, 30, 31 and 34 is regenerated from its seed and the first-stage statistics are computed from its regressors and instruments alone (`experiments/phase36_strength.py`; definitions in its docstring).

Samples: 4032 (0 with an error). The F on P's basis recomputed here equals `first_stage_F` of the records in 4032 of 4032 samples that record it (largest absolute difference 1.12e-11): the samples are the samples of the records.

Each cell is the median over the samples of the row and over the regressors. t = log X, a constant partialled out. "own": the one linear instrument of the regressor; "d linear": the d linear instruments; "basis": P's instrument basis (K columns with the intercept), the set of the F that the paper reports. CD: Cragg–Donald minimum-eigenvalue statistic; SW: Sanderson–Windmeijer conditional F; MOP: Montiel Olea–Pflueger effective F (heteroskedasticity-robust). For d = 1, CD and SW are the F of the same column set. Population values: R² = π²/(π² + 1); the concentration parameter per regressor, the smallest eigenvalue of the concentration matrix and the conditional concentration are all nπ² (the first-stage shocks have unit variance and the correlation of the instruments, 0.3); an F-type statistic is about 1 + nπ²/(numerator degrees of freedom).

## 1. By strength, number of regressors and sample size (all phases and error forms pooled: the first stage is the same)

| π | d | n | samples | K | R², pop. | R², own | conc. nπ², pop. | F own (= conc., est.) | F, d linear | F, basis (paper) | records | CD, linear | CD, basis | SW, linear | SW, basis | MOP own | MOP, d linear | MOP, basis |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | 250 | 108 | 8 | 0.500 | 0.506 | 250.0 | 254.4 | 254.4 | 36.4 | 36.4 | 254.4 | 36.4 | 254.4 | 36.4 | 254.3 | 254.3 | 43.1 |
| 1 | 1 | 500 | 180 | 8 | 0.500 | 0.501 | 500.0 | 500.2 | 500.2 | 72.1 | 72.1 | 500.2 | 72.1 | 500.2 | 72.1 | 502.6 | 502.6 | 83.8 |
| 1 | 1 | 1,000 | 576 | 10 | 0.500 | 0.500 | 1,000.0 | 999.3 | 999.3 | 112.1 | 112.1 | 999.3 | 112.1 | 999.3 | 112.1 | 1,000.4 | 1,000.4 | 125.0 |
| 1 | 1 | 2,000 | 180 | 13 | 0.500 | 0.502 | 2,000.0 | 2,015.3 | 2,015.3 | 168.9 | 168.9 | 2,015.3 | 168.9 | 2,015.3 | 168.9 | 2,022.9 | 2,022.9 | 182.2 |
| 1 | 1 | 4,000 | 108 | 16 | 0.500 | 0.502 | 4,000.0 | 4,031.2 | 4,031.2 | 270.0 | 270.0 | 4,031.2 | 270.0 | 4,031.2 | 270.0 | 4,009.5 | 4,009.5 | 283.4 |
| 1 | 2 | 250 | 108 | 12 | 0.500 | 0.497 | 250.0 | 245.5 | 123.1 | 22.9 | 22.9 | 106.2 | 19.9 | 241.4 | 25.0 | 247.5 | 124.7 | 27.6 |
| 1 | 2 | 500 | 180 | 12 | 0.500 | 0.502 | 500.0 | 501.6 | 251.7 | 46.7 | 46.7 | 221.3 | 40.7 | 495.4 | 50.5 | 505.5 | 252.2 | 53.6 |
| 1 | 2 | 1,000 | 576 | 16 | 0.500 | 0.502 | 1,000.0 | 1,004.1 | 502.6 | 67.9 | 67.9 | 461.3 | 62.5 | 995.8 | 72.0 | 1,006.4 | 502.7 | 76.2 |
| 1 | 2 | 2,000 | 180 | 20 | 0.500 | 0.499 | 2,000.0 | 1,990.5 | 995.2 | 105.6 | 105.6 | 946.2 | 100.5 | 1,990.1 | 111.5 | 1,990.2 | 1,000.0 | 115.0 |
| 1 | 2 | 4,000 | 108 | 24 | 0.500 | 0.499 | 4,000.0 | 3,985.3 | 1,992.8 | 174.2 | 174.2 | 1,917.6 | 167.8 | 3,979.1 | 181.9 | 3,997.6 | 1,996.4 | 185.2 |
| 1 | 3 | 250 | 108 | 16 | 0.500 | 0.502 | 250.0 | 249.6 | 84.0 | 17.4 | 17.4 | 64.7 | 13.5 | 239.6 | 19.5 | 253.1 | 83.3 | 20.5 |
| 1 | 3 | 500 | 180 | 16 | 0.500 | 0.499 | 500.0 | 495.5 | 166.1 | 34.0 | 34.0 | 137.7 | 28.4 | 486.4 | 38.2 | 503.2 | 167.2 | 38.5 |
| 1 | 3 | 1,000 | 576 | 26 | 0.500 | 0.500 | 1,000.0 | 998.3 | 333.3 | 40.9 | 40.9 | 291.2 | 35.8 | 986.6 | 43.8 | 1,005.1 | 334.9 | 46.2 |
| 1 | 3 | 2,000 | 180 | 32 | 0.500 | 0.500 | 2,000.0 | 2,000.6 | 667.7 | 65.5 | 65.5 | 606.9 | 59.7 | 1,981.3 | 69.2 | 1,995.3 | 665.0 | 71.6 |
| 1 | 3 | 4,000 | 108 | 35 | 0.500 | 0.501 | 4,000.0 | 4,006.5 | 1,335.9 | 118.9 | 118.9 | 1,252.1 | 111.4 | 4,006.4 | 126.1 | 4,013.8 | 1,337.9 | 126.6 |
| 0.6 | 2 | 1,000 | 180 | 16 | 0.265 | 0.264 | 360.0 | 357.9 | 179.6 | 24.9 | 24.9 | 160.6 | 22.4 | 357.2 | 26.6 | 360.0 | 180.0 | 28.0 |
| 0.4 | 2 | 1,000 | 180 | 16 | 0.138 | 0.140 | 160.0 | 162.3 | 81.8 | 11.8 | 11.8 | 69.5 | 10.1 | 158.9 | 12.3 | 161.1 | 81.6 | 13.1 |
| 0.25 | 2 | 1,000 | 108 | 16 | 0.059 | 0.058 | 62.5 | 61.3 | 31.1 | 5.0 | 5.0 | 24.7 | 4.1 | 56.9 | 5.1 | 61.7 | 31.1 | 5.5 |
| 0.15 | 2 | 1,000 | 108 | 16 | 0.022 | 0.022 | 22.5 | 22.6 | 11.7 | 2.4 | 2.4 | 7.8 | 1.8 | 20.8 | 2.4 | 23.3 | 11.9 | 2.7 |

## 2. By phase and cell (the check against the records)

| phase | cell | π | d | n | samples | K | R², pop. | R², own | conc. nπ², pop. | F own (= conc., est.) | F, d linear | F, basis (paper) | records | CD, linear | CD, basis | SW, linear | SW, basis | MOP own | MOP, d linear | MOP, basis |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 26 | het | 1 | 1 | 1,000 | 108 | 10 | 0.500 | 0.502 | 1,000.0 | 1,004.4 | 1,004.4 | 112.4 | 112.4 | 1,004.4 | 112.4 | 1,004.4 | 112.4 | 995.4 | 995.4 | 124.9 |
| 26 | het | 1 | 2 | 1,000 | 108 | 16 | 0.500 | 0.500 | 1,000.0 | 998.0 | 499.9 | 67.5 | 67.5 | 460.5 | 62.1 | 994.3 | 72.0 | 1,010.8 | 501.1 | 76.3 |
| 26 | het | 1 | 3 | 1,000 | 108 | 26 | 0.500 | 0.500 | 1,000.0 | 998.0 | 333.4 | 41.0 | 41.0 | 291.6 | 35.7 | 981.0 | 43.5 | 1,006.0 | 335.7 | 45.8 |
| 26 | hom | 1 | 1 | 250 | 108 | 8 | 0.500 | 0.506 | 250.0 | 254.4 | 254.4 | 36.4 | 36.4 | 254.4 | 36.4 | 254.4 | 36.4 | 254.3 | 254.3 | 43.1 |
| 26 | hom | 1 | 1 | 500 | 108 | 8 | 0.500 | 0.501 | 500.0 | 499.1 | 499.1 | 72.1 | 72.1 | 499.1 | 72.1 | 499.1 | 72.1 | 496.2 | 496.2 | 83.8 |
| 26 | hom | 1 | 1 | 1,000 | 108 | 10 | 0.500 | 0.501 | 1,000.0 | 1,001.1 | 1,001.1 | 112.5 | 112.5 | 1,001.1 | 112.5 | 1,001.1 | 112.5 | 1,004.0 | 1,004.0 | 128.5 |
| 26 | hom | 1 | 1 | 2,000 | 108 | 13 | 0.500 | 0.503 | 2,000.0 | 2,021.8 | 2,021.8 | 168.9 | 168.9 | 2,021.8 | 168.9 | 2,021.8 | 168.9 | 2,011.7 | 2,011.7 | 183.4 |
| 26 | hom | 1 | 1 | 4,000 | 108 | 16 | 0.500 | 0.502 | 4,000.0 | 4,031.2 | 4,031.2 | 270.0 | 270.0 | 4,031.2 | 270.0 | 4,031.2 | 270.0 | 4,009.5 | 4,009.5 | 283.4 |
| 26 | hom | 1 | 2 | 250 | 108 | 12 | 0.500 | 0.497 | 250.0 | 245.5 | 123.1 | 22.9 | 22.9 | 106.2 | 19.9 | 241.4 | 25.0 | 247.5 | 124.7 | 27.6 |
| 26 | hom | 1 | 2 | 500 | 108 | 12 | 0.500 | 0.499 | 500.0 | 496.8 | 248.5 | 45.8 | 45.8 | 218.3 | 40.6 | 490.3 | 49.9 | 497.1 | 248.3 | 52.7 |
| 26 | hom | 1 | 2 | 1,000 | 108 | 16 | 0.500 | 0.502 | 1,000.0 | 1,005.8 | 503.1 | 67.9 | 67.9 | 460.3 | 62.3 | 998.3 | 72.0 | 1,014.4 | 503.3 | 75.9 |
| 26 | hom | 1 | 2 | 2,000 | 108 | 20 | 0.500 | 0.499 | 2,000.0 | 1,989.9 | 995.4 | 105.4 | 105.4 | 949.8 | 100.8 | 1,990.2 | 111.4 | 1,987.2 | 1,001.4 | 114.9 |
| 26 | hom | 1 | 2 | 4,000 | 108 | 24 | 0.500 | 0.499 | 4,000.0 | 3,985.3 | 1,992.8 | 174.2 | 174.2 | 1,917.6 | 167.8 | 3,979.1 | 181.9 | 3,997.6 | 1,996.4 | 185.2 |
| 26 | hom | 1 | 3 | 250 | 108 | 16 | 0.500 | 0.502 | 250.0 | 249.6 | 84.0 | 17.4 | 17.4 | 64.7 | 13.5 | 239.6 | 19.5 | 253.1 | 83.3 | 20.5 |
| 26 | hom | 1 | 3 | 500 | 108 | 16 | 0.500 | 0.499 | 500.0 | 495.4 | 165.9 | 33.9 | 33.9 | 138.0 | 28.4 | 487.4 | 38.2 | 504.7 | 167.0 | 38.4 |
| 26 | hom | 1 | 3 | 1,000 | 108 | 26 | 0.500 | 0.499 | 1,000.0 | 993.0 | 332.0 | 40.8 | 40.8 | 290.3 | 35.7 | 988.1 | 43.8 | 1,000.6 | 334.2 | 46.0 |
| 26 | hom | 1 | 3 | 2,000 | 108 | 32 | 0.500 | 0.500 | 2,000.0 | 1,996.9 | 666.4 | 65.4 | 65.4 | 606.7 | 59.6 | 1,981.8 | 69.4 | 1,987.4 | 664.6 | 71.6 |
| 26 | hom | 1 | 3 | 4,000 | 108 | 35 | 0.500 | 0.501 | 4,000.0 | 4,006.5 | 1,335.9 | 118.9 | 118.9 | 1,252.1 | 111.4 | 4,006.4 | 126.1 | 4,013.8 | 1,337.9 | 126.6 |
| 27 | hom | 0.6 | 2 | 1,000 | 108 | 16 | 0.265 | 0.266 | 360.0 | 361.2 | 181.5 | 25.1 | 25.1 | 161.0 | 22.6 | 359.4 | 26.7 | 362.3 | 181.2 | 28.4 |
| 27 | hom | 0.4 | 2 | 1,000 | 108 | 16 | 0.138 | 0.140 | 160.0 | 162.6 | 81.9 | 11.8 | 11.8 | 69.7 | 10.2 | 159.8 | 12.3 | 161.8 | 81.9 | 13.1 |
| 27 | hom | 0.25 | 2 | 1,000 | 108 | 16 | 0.059 | 0.058 | 62.5 | 61.3 | 31.1 | 5.0 | 5.0 | 24.7 | 4.1 | 56.9 | 5.1 | 61.7 | 31.1 | 5.5 |
| 27 | hom | 0.15 | 2 | 1,000 | 108 | 16 | 0.022 | 0.022 | 22.5 | 22.6 | 11.7 | 2.4 | 2.4 | 7.8 | 1.8 | 20.8 | 2.4 | 23.3 | 11.9 | 2.7 |
| 30 | hom | 1 | 1 | 500 | 72 | 8 | 0.500 | 0.501 | 500.0 | 500.8 | 500.8 | 73.0 | 73.0 | 500.8 | 73.0 | 500.8 | 73.0 | 515.0 | 515.0 | 84.5 |
| 30 | hom | 1 | 1 | 1,000 | 72 | 10 | 0.500 | 0.497 | 1,000.0 | 986.0 | 986.0 | 110.2 | 110.2 | 986.0 | 110.2 | 986.0 | 110.2 | 970.6 | 970.6 | 123.3 |
| 30 | hom | 1 | 1 | 2,000 | 72 | 13 | 0.500 | 0.502 | 2,000.0 | 2,011.3 | 2,011.3 | 168.8 | 168.8 | 2,011.3 | 168.8 | 2,011.3 | 168.8 | 2,026.6 | 2,026.6 | 180.0 |
| 30 | hom | 1 | 2 | 500 | 72 | 12 | 0.500 | 0.504 | 500.0 | 506.7 | 253.7 | 47.3 | 47.3 | 223.9 | 41.5 | 499.6 | 50.9 | 509.7 | 253.7 | 54.9 |
| 30 | hom | 1 | 2 | 1,000 | 72 | 16 | 0.500 | 0.502 | 1,000.0 | 1,007.5 | 504.0 | 68.5 | 68.5 | 459.3 | 62.5 | 984.6 | 71.5 | 998.4 | 502.0 | 75.9 |
| 30 | hom | 1 | 2 | 2,000 | 72 | 20 | 0.500 | 0.499 | 2,000.0 | 1,990.5 | 995.2 | 105.8 | 105.8 | 940.1 | 100.1 | 1,989.8 | 111.7 | 1,995.8 | 995.5 | 115.1 |
| 30 | hom | 1 | 3 | 500 | 72 | 16 | 0.500 | 0.499 | 500.0 | 495.5 | 166.1 | 34.0 | 34.0 | 137.7 | 28.4 | 483.7 | 38.2 | 502.0 | 167.7 | 38.6 |
| 30 | hom | 1 | 3 | 1,000 | 72 | 26 | 0.500 | 0.500 | 1,000.0 | 999.0 | 333.9 | 40.9 | 40.9 | 288.4 | 35.3 | 983.3 | 43.7 | 999.3 | 334.1 | 46.0 |
| 30 | hom | 1 | 3 | 2,000 | 72 | 32 | 0.500 | 0.501 | 2,000.0 | 2,005.5 | 669.1 | 65.7 | 65.7 | 606.9 | 60.0 | 1,975.7 | 69.2 | 2,013.1 | 666.7 | 71.7 |
| 30 | hom | 0.6 | 2 | 1,000 | 72 | 16 | 0.265 | 0.262 | 360.0 | 353.8 | 177.6 | 24.6 | 24.6 | 160.0 | 22.2 | 353.6 | 26.4 | 355.7 | 177.8 | 27.6 |
| 30 | hom | 0.4 | 2 | 1,000 | 72 | 16 | 0.138 | 0.138 | 160.0 | 160.3 | 81.0 | 11.7 | 11.7 | 69.0 | 10.0 | 156.8 | 12.3 | 158.0 | 80.2 | 13.3 |
| 31 | het | 1 | 1 | 1,000 | 72 | 10 | 0.500 | 0.501 | 1,000.0 | 1,003.1 | 1,003.1 | 112.3 | 112.3 | 1,003.1 | 112.3 | 1,003.1 | 112.3 | 992.9 | 992.9 | 123.8 |
| 31 | het | 1 | 2 | 1,000 | 72 | 16 | 0.500 | 0.499 | 1,000.0 | 994.8 | 497.5 | 67.3 | 67.3 | 466.6 | 63.2 | 977.9 | 70.9 | 1,006.6 | 498.1 | 76.0 |
| 31 | het | 1 | 3 | 1,000 | 72 | 26 | 0.500 | 0.503 | 1,000.0 | 1,011.6 | 337.5 | 41.4 | 41.4 | 294.9 | 36.4 | 992.2 | 44.0 | 1,014.9 | 340.1 | 46.9 |
| 34 | het25 | 1 | 1 | 1,000 | 72 | 10 | 0.500 | 0.499 | 1,000.0 | 994.8 | 994.8 | 111.9 | 111.9 | 994.8 | 111.9 | 994.8 | 111.9 | 999.7 | 999.7 | 122.8 |
| 34 | het25 | 1 | 2 | 1,000 | 72 | 16 | 0.500 | 0.500 | 1,000.0 | 999.3 | 500.8 | 68.0 | 68.0 | 456.1 | 61.8 | 985.3 | 71.6 | 1,001.8 | 501.8 | 75.8 |
| 34 | het25 | 1 | 3 | 1,000 | 72 | 26 | 0.500 | 0.501 | 1,000.0 | 1,002.3 | 334.1 | 41.1 | 41.1 | 293.8 | 36.0 | 992.8 | 44.2 | 1,018.0 | 337.3 | 46.4 |
| 34 | het50 | 1 | 1 | 1,000 | 72 | 10 | 0.500 | 0.501 | 1,000.0 | 1,003.9 | 1,003.9 | 112.2 | 112.2 | 1,003.9 | 112.2 | 1,003.9 | 112.2 | 1,007.9 | 1,007.9 | 126.2 |
| 34 | het50 | 1 | 2 | 1,000 | 72 | 16 | 0.500 | 0.503 | 1,000.0 | 1,009.8 | 504.5 | 68.0 | 68.0 | 460.2 | 62.0 | 1,008.8 | 73.0 | 997.0 | 498.8 | 76.9 |
| 34 | het50 | 1 | 3 | 1,000 | 72 | 26 | 0.500 | 0.498 | 1,000.0 | 990.2 | 330.5 | 40.5 | 40.5 | 290.2 | 35.8 | 979.1 | 43.4 | 972.9 | 329.1 | 45.7 |
| 34 | hom | 1 | 1 | 1,000 | 72 | 10 | 0.500 | 0.503 | 1,000.0 | 1,008.2 | 1,008.2 | 113.5 | 113.5 | 1,008.2 | 113.5 | 1,008.2 | 113.5 | 1,015.2 | 1,015.2 | 127.2 |
| 34 | hom | 1 | 2 | 1,000 | 72 | 16 | 0.500 | 0.507 | 1,000.0 | 1,025.4 | 512.3 | 69.3 | 69.3 | 465.4 | 63.4 | 1,004.9 | 72.8 | 1,011.0 | 510.0 | 77.6 |
| 34 | hom | 1 | 3 | 1,000 | 72 | 26 | 0.500 | 0.500 | 1,000.0 | 999.0 | 333.0 | 40.8 | 40.8 | 291.6 | 35.8 | 990.2 | 44.0 | 1,008.2 | 333.3 | 46.4 |

Largest absolute difference between the F on the basis and the record, by phase: Phase 26: 1.12e-11; Phase 27: 2.17e-13; Phase 30: 3.01e-12; Phase 31: 1.36e-12; Phase 34: 1.88e-12.

## 3. The application: Engel curves with two regressors (Phase 28)

One endogenous regressor (log per-capita expenditure, instrumented by log per-capita wages and salaries); household size is exogenous and is partialled out. "Linear": controls 1 and log household size, one excluded instrument; with one excluded instrument the robust F is the effective F of Montiel Olea and Pflueger. "Basis": controls the dummies of household size, excluded the rest of P's basis. "As the paper": the F of log expenditure on the whole basis, K − 1 degrees of freedom, size not partialled out.

| sample | n | sampling units | linear: partial R² | F | robust F (= MOP) | cluster-robust F | basis: excluded columns | partial R² | F | MOP | MOP, clustered | as the paper: K | R² | F |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full | 32,007 | 9,003 | 0.253 | 10,860.3 | 3,016.1 | 2,502.5 | 25 | 0.381 | 787.2 | 573.3 | 515.8 | 36 | 0.482 | 849.6 |
| half1 | 16,087 | 4,501 | 0.246 | 5,244.0 | 1,450.2 | 1,222.8 | 20 | 0.376 | 484.5 | 324.6 | 292.5 | 31 | 0.482 | 497.1 |
| half2 | 15,920 | 4,502 | 0.261 | 5,617.2 | 1,566.9 | 1,280.7 | 20 | 0.386 | 499.5 | 421.1 | 377.0 | 31 | 0.483 | 495.0 |

## 4. The strength at which the procedure worked and at which it failed, in conventional units

The outcomes are those of README §12.23 (Phase 26) and §12.24 (Phase 27); the units are those of table 1.

**In one sentence.** With 1,000 observations the procedure was shown to work on listed laws (the lowest elasticity error of all estimates, a function closer than its own first step in 41 of 72 samples with two and three regressors) at a first-stage R² of 0.50, a concentration parameter of 1,000 per regressor, an F of 1,004 on the regressor's own instrument and a Cragg–Donald statistic of 461 on the two linear instruments (291 with three regressors), which the paper reports as an F of 68 on its 15-column basis; and with two regressors and 1,000 observations it failed (the true form among the candidates and selected in 5 of 36 samples at that strength and in none below it, the control-function spline closer in 130 of 144 over the four levels, a positive verdict in 3 of 432) at an R² of 0.265 or less, a concentration parameter of 360 or less per regressor, an own-instrument F of 358, a Sanderson–Windmeijer conditional F of 357, a Cragg–Donald statistic of 161 and an effective F of 360, which the paper reports as "a first-stage F of about 25" (24.9 on the basis): a strength at which a linear IV regression would pass every conventional weak-instrument threshold by a factor of ten or more.

Two qualifications. (1) The concentration parameter and not the R² alone orders the results: at R² = 0.5 with 250 and 500 observations (concentration 250 and 500; Cragg–Donald 106 and 221 at d = 2) the function of P was also behind its first step (closer in 12 and 19 of 72 samples at d = 2 and 3), as it was at R² = 0.265 with 1,000 observations (concentration 360); no design lies between a concentration of 500 and 1,000 at d = 2, so the boundary for the function is somewhere in that range. (2) The elasticity error of P was the lowest of all estimates at every sample size of Phase 26 (concentration 250 and more) and at π = 0.25, 0.4 and 0.6 in Phase 27 (concentration 62.5 and more, by small margins at the last two), and not at π = 0.15 (concentration 22.5, Cragg–Donald 7.8).

The same F on the basis means different conventional strengths at different K: the paper's F divides the concentration parameter by K − 1 (7 to 34 here), so it should be reported with the R², the concentration parameter or the F on the linear instruments beside it.
