# Phase 37: the expectations — TRIAL seeds, not evidence

Scored by `experiments/phase37.py --part analysis --trial`. 12 of the 12 samples of the trial have all their records. Levels of the two tests: 0.05 and 0.05.

## E1: NOT MET
- closer than the control-function spline in >= 65%: 3 of 4 (75%): yes
- median of the procedure 0.110 at most 0.7 x that of the control-function spline 0.124: no

## E2: MET
- closer than the control-function spline in >= 50%: 3 of 4 (75%): yes
- median of the procedure 0.010 at most 0.8 x that of the control-function spline 0.119: yes

## E3: NOT MET
- formula reported in <= 15%: 1 of 2 (50%): no
- median of the procedure 0.093 at most 1.05 x that of the control-function spline 0.094: yes

## E4: MET
- reported formulas within 0.2 in >= 85%: 7 of 8 (88%): yes

## E5: MET
- group A: median of the procedure 0.022 at most 0.7 x that of the control-function spline 0.037: yes
- group A: median of the procedure 0.022 at most 0.7 x that of the sieve 0.078: yes
- group B: median of the procedure 0.027 at most 0.7 x that of the control-function spline 0.423: yes
- group B: median of the procedure 0.027 at most 0.7 x that of the sieve 0.480: yes

## E6: NOT MET
- group A, d = 1: median of the procedure 0.154 below the smallest of the eight rivals, control-function spline 0.162: yes
- group A, d = 2: median of the procedure 0.146 below the smallest of the eight rivals, control-function spline 0.135: no
- group A, d = 3: median of the procedure 0.014 below the smallest of the eight rivals, control-function spline 0.030: yes
- group B, d = 1: median of the procedure 0.008 below the smallest of the eight rivals, adaptive sieve 0.037: yes
- group B, d = 2: median of the procedure 0.010 below the smallest of the eight rivals, RKHS minimax 0.051: yes
- group B, d = 3: median of the procedure 0.111 below the smallest of the eight rivals, control-function spline 0.170: yes

## E7: NOT MET
- all groups: closer than the GMM selection in 8, farther in 2; closer >= 2 x farther: yes
- all groups: closer than the distance rule in 5, farther in 3; closer >= 2 x farther: no

## E8: MET
- true form rejected by the lack-of-fit test at 5% in <= 8%: 0 of 8 (0%): yes
- true form rejected by the J test at 5% in <= 8%: 0 of 8 (0%): yes

## E9: NOT MET
- group A, reported: bootstrap intervals that cover in >= 90%: 7 of 8 (88%): no
- group B, reported: bootstrap intervals that cover in >= 80%: 5 of 6 (83%): yes

## E10: MET
- condition fails: a formula farther than 0.2 reported in <= 10% of the samples: 0 of 2 (0%): yes

