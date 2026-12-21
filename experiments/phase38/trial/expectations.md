# Phase 38: the expectations — TRIAL seeds, not evidence

Scored by `experiments/phase38.py --part analysis --trial`. 12 of the 12 samples of the trial have all their records.

## E1: no verdict
- procedure with the check closer than the control-function spline in >= 60%: 0 of 1 (0%): no
- median error of the procedure with the check 0.037 at most 0.75 x that of the control-function spline 0.037: no
- median elasticity error of the procedure with the check 0.043 at most 0.7 x that of the control-function spline 0.043: no
- base: median error of the procedure with the check 0.037 at most 0.9 x that of the control-function spline 0.037: no
- noisy: median error of the procedure with the check – at most 0.9 x that of the control-function spline –: not scored
- weak: median error of the procedure with the check – at most 0.9 x that of the control-function spline –: not scored

## E2: no verdict
- procedure with the check closer than the control-function spline in >= 45%: 1 of 1 (100%): yes
- median error of the procedure with the check 0.061 at most 0.85 x that of the control-function spline 0.254: yes
- median elasticity error of the procedure with the check 0.060 at most 0.7 x that of the control-function spline 0.293: yes
- base: median error of the procedure with the check – at most 1 x that of the control-function spline –: not scored
- noisy: median error of the procedure with the check 0.061 at most 1 x that of the control-function spline 0.254: yes
- weak: median error of the procedure with the check – at most 1 x that of the control-function spline –: not scored

## E3: MET
- formula reported in <= 15%: 0 of 2 (0%): yes
- median error of the procedure with the check 0.177 at most 1.05 x that of the control-function spline 0.177: yes
- fallback in <= 10%: 0 of 2 (0%): yes

## E4: no verdict
- base: reported formulas within 0.2 in >= 85%: 1 of 1 (100%): yes
- noisy: reported formulas within 0.2 in >= 70%: 1 of 1 (100%): yes
- weak: reported formulas within 0.2 in >= 50%: –: not scored

## E5: NOT MET
- base: the check rejects in <= 10%: 1 of 2 (50%): no
- noisy: the check rejects in <= 10%: 0 of 1 (0%): yes
- weak: the check rejects in <= 10%: 0 of 1 (0%): yes

## E6: MET
- hfs5: the check rejects in >= 70%: 1 of 1 (100%): yes

## E7: NOT MET
- procedure with the check closer than the procedure in 1, farther in 1: closer >= 2 x farther: no
- median error of the procedure with the check 0.153 at most 0.85 x that of the procedure 0.239: yes
- median elasticity error of the procedure with the check 0.059 at most 0.85 x that of the procedure 0.118: yes

## E8: NOT MET
- median error of the procedure with the check 0.281 at most 1.1 x that of the control-function spline 0.128: no

## E9: NOT MET
- hfs2: a formula farther than 0.2 reported in <= 10%: 0 of 1 (0%): yes
- hfs5: a formula farther than 0.2 reported in <= 10%: 0 of 1 (0%): yes
- zdep: a formula farther than 0.2 reported in <= 10%: 1 of 2 (50%): no
- inter: a formula farther than 0.2 reported in <= 10%: 0 of 2 (0%): yes

## E10: no verdict
- delta 0.1: median error of the procedure with the check 0.182 at most 1.05 x that of the control-function spline 0.164: no
- delta 0.1: a formula farther than 0.2 reported in <= 15%: 1 of 2 (50%): no
- delta 0.25: median error of the procedure with the check – at most 1.05 x that of the control-function spline –: not scored
- delta 0.25: a formula farther than 0.2 reported in <= 15%: –: not scored

## E11: MET
- group A, reported: intervals that cover in >= 88%: 1 of 1 (100%): yes
- group B, reported: intervals that cover in >= 78%: 3 of 3 (100%): yes

## E12: MET
- no formula, all groups: the spline's intervals (u2) cover in >= 85%: 3 of 3 (100%): yes

## E13: NOT MET
- reported: intervals that cover in >= 85%: 1 of 1 (100%): yes
- procedure, sample split closer than the spline on half the sample in >= 55%: 0 of 1 (0%): no

## E14: NOT MET
- procedure with the check closer than the translog, control function in 2, farther in 0: closer >= 2 x farther: yes
- procedure with the check closer than the Cobb-Douglas, control function in 1, farther in 0: closer >= 2 x farther: yes
- procedure, average by BIC where reported closer than the procedure in 1, farther in 1: closer > farther: no

