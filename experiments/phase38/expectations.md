# Phase 38: the expectations

Scored by `experiments/phase38.py --part analysis`. 791 of the 792 samples of the design have all their records; **the records are incomplete**.

## E1: NOT MET
- procedure with the check closer than the control-function spline in >= 60%: 77 of 108 (71%): yes
- median error of the procedure with the check 0.148 at most 0.75 x that of the control-function spline 0.171: no
- median elasticity error of the procedure with the check 0.081 at most 0.7 x that of the control-function spline 0.120: yes
- base: median error of the procedure with the check 0.043 at most 0.9 x that of the control-function spline 0.093: yes
- noisy: median error of the procedure with the check 0.140 at most 0.9 x that of the control-function spline 0.159: yes
- weak: median error of the procedure with the check 0.260 at most 0.9 x that of the control-function spline 0.259: no

## E2: MET
- procedure with the check closer than the control-function spline in >= 45%: 73 of 108 (68%): yes
- median error of the procedure with the check 0.141 at most 0.85 x that of the control-function spline 0.286: yes
- median elasticity error of the procedure with the check 0.117 at most 0.7 x that of the control-function spline 0.208: yes
- base: median error of the procedure with the check 0.076 at most 1 x that of the control-function spline 0.210: yes
- noisy: median error of the procedure with the check 0.133 at most 1 x that of the control-function spline 0.300: yes
- weak: median error of the procedure with the check 0.238 at most 1 x that of the control-function spline 0.393: yes

## E3: NOT MET
- formula reported in <= 15%: 20 of 108 (19%): no
- median error of the procedure with the check 0.162 at most 1.05 x that of the control-function spline 0.167: yes
- fallback in <= 10%: 1 of 108 (1%): yes

## E4: NOT MET
- base: reported formulas within 0.2 in >= 85%: 52 of 64 (81%): no
- noisy: reported formulas within 0.2 in >= 70%: 52 of 76 (68%): no
- weak: reported formulas within 0.2 in >= 50%: 29 of 69 (42%): no

## E5: NOT MET
- base: the check rejects in <= 10%: 5 of 108 (5%): yes
- noisy: the check rejects in <= 10%: 4 of 108 (4%): yes
- weak: the check rejects in <= 10%: 12 of 108 (11%): no

## E6: MET
- hfs5: the check rejects in >= 70%: 99 of 107 (93%): yes

## E7: MET
- procedure with the check closer than the procedure in 70, farther in 13: closer >= 2 x farther: yes
- median error of the procedure with the check 0.225 at most 0.85 x that of the procedure 0.272: yes
- median elasticity error of the procedure with the check 0.142 at most 0.85 x that of the procedure 0.178: yes

## E8: MET
- median error of the procedure with the check 0.199 at most 1.1 x that of the control-function spline 0.188: yes

## E9: NOT MET
- hfs2: a formula farther than 0.2 reported in <= 10%: 14 of 108 (13%): no
- hfs5: a formula farther than 0.2 reported in <= 10%: 1 of 107 (1%): yes
- zdep: a formula farther than 0.2 reported in <= 10%: 6 of 108 (6%): yes
- inter: a formula farther than 0.2 reported in <= 10%: 7 of 72 (10%): yes

## E10: NOT MET
- delta 0.1: median error of the procedure with the check 0.112 at most 1.05 x that of the control-function spline 0.118: yes
- delta 0.1: a formula farther than 0.2 reported in <= 15%: 13 of 36 (36%): no
- delta 0.25: median error of the procedure with the check 0.120 at most 1.05 x that of the control-function spline 0.120: yes
- delta 0.25: a formula farther than 0.2 reported in <= 15%: 7 of 36 (19%): no

## E11: NOT MET
- group A, reported: intervals that cover in >= 88%: 156 of 190 (82%): no
- group B, reported: intervals that cover in >= 78%: 132 of 173 (76%): no

## E12: MET
- no formula, all groups: the spline's intervals (u2) cover in >= 85%: 200 of 235 (85%): yes

## E13: MET
- reported: intervals that cover in >= 85%: 120 of 133 (90%): yes
- procedure, sample split closer than the spline on half the sample in >= 55%: 51 of 72 (71%): yes

## E14: MET
- procedure with the check closer than the translog, control function in 185, farther in 31: closer >= 2 x farther: yes
- procedure with the check closer than the Cobb-Douglas, control function in 196, farther in 18: closer >= 2 x farther: yes
- procedure, average by BIC where reported closer than the procedure in 124, farther in 60: closer > farther: yes

