(s,p) = (11,8)
| arm | starts | successes | rate [95% CI] | wall s (sum) | wall s / success | process CPU s / success |
|---|---|---|---|---|---|---|
| geo | 300 | 7 | 2.3% [1.1, 4.7] | 656 | 93.8 | 64.1 |
| lmpy | 300 | 0 | 0.0% [0.0, 1.3] | 202 | - | - |
| nogeo | 300 | 0 | 0.0% [0.0, 1.3] | 324 | - | - |
Fisher geo 7/300 vs lmpy 0/300: p = 0.015
Fisher geo 7/300 vs nogeo 0/300: p = 0.015
Fisher lmpy 0/300 vs nogeo 0/300: p = 1
geo stop reasons: {'MaxIters': 284, 'StalledSuccess': 16}
lmpy stop reasons: {'ok': 295, 'LinAlgError': 5}
nogeo stop reasons: {'MaxIters': 87, 'StalledSuccess': 213}

| solution | max res (rkjit) | max coef | c_2 | after <=300 MINPACK evals | polishes < 1e-14 |
|---|---|---|---|---|---|
| geo_s11_p8_k37 | 2.5e-12 | 4.3 | 3.2e-03 | 2.4e-14 | no |
| geo_s11_p8_k87 | 2.1e-13 | 12.9 | 3.0e-03 | 2.7e-15 | yes |
| geo_s11_p8_k127 | 6.3e-13 | 7.8 | 3.0e-04 | 4.6e-15 | yes |
| geo_s11_p8_k132 | 1.7e-12 | 3.9 | 2.5e-03 | 4.4e-15 | yes |
| geo_s11_p8_k183 | 5.2e-13 | 6.9 | 1.8e-03 | 2.4e-15 | yes |
| geo_s11_p8_k237 | 1.4e-12 | 12.5 | 1.2e-03 | 1.1e-14 | no |
| geo_s11_p8_k287 | 2.1e-12 | 7.5 | 3.0e-02 | 1.4e-14 | no |
