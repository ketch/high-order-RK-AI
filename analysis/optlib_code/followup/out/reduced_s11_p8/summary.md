reduced parametrization, (s,p) = (11,8), first 150 starts
| arm | starts | successes | rate [95% CI] | wall s (sum) | wall s / success | process CPU s / success |
|---|---|---|---|---|---|---|
| rgeo | 150 | 29 | 19.3% [13.8, 26.4] | 297 | 10.2 | 7.4 |
| rminpack | 150 | 21 | 14.0% [9.3, 20.5] | 552 | 26.3 | 22.4 |
| rnogeo | 150 | 0 | 0.0% [0.0, 2.5] | 216 | nan | - |
Fisher rgeo 29/150 vs rminpack 21/150: p = 0.28
Fisher rgeo 29/150 vs rnogeo 0/150: p = 8.3e-10
Fisher rminpack 21/150 vs rnogeo 0/150: p = 4.5e-07
starts solved by both rgeo and rminpack: 13; rgeo only 16; rminpack only 8
recheck of 29 saved Julia solutions with rkjit: worst max(order res, D(1)) = 4.8e-11; max|coef| range 1.4-50.0
