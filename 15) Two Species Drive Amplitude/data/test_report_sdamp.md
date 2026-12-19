# Stage 15 part 1 test report (test_sdamp.py): 10 passed, 2 failed, 10 report

| id | test | expected | measured | verdict |
|---|---|---|---|---|
| A1 | window-fit speed, dbeta=0.1 | 0.298 +- 0.001 (stage 13) | 0.2893 +- 0.0062 (1.4 sigma) | passed |
| A1 | window-fit speed, dbeta=0.05 | 0.143 +- 0.001 (stage 13) | 0.1403 +- 0.0024 (1.0 sigma) | passed |
| A2 | even vs odd half-period speed, all 14 points | agree within 3 sigma | 13 of 14 agree: fail at db=0.15 tau=2700 (3.2 sigma) | failed |
| A3 | tau independence (win fit), dbeta=0.02, tau 20000 vs 30000 | within 3 sigma | 0.0475 vs 0.0482 (0.4 sigma) | passed |
| A3 | tau independence (win fit), dbeta=0.15, tau 2700 vs 5400 | within 3 sigma | 0.4603 vs 0.4742 (1.2 sigma) | passed |
| A3 | tau independence (win fit), dbeta=0.15, tau 5400 vs 10800 | within 3 sigma | 0.4742 vs 0.4669 (0.7 sigma) | passed |
| A3 | tau independence (win fit), dbeta=0.25, tau 1600 vs 3200 | within 3 sigma | 0.7449 vs 1.1797 (11.4 sigma) | failed |
| A3 | tau independence (win fit), dbeta=0.25, tau 3200 vs 6400 | within 3 sigma | 1.1797 vs 1.1744 (0.1 sigma) | passed |
| A3 | tau independence (win fit), dbeta=0.25, tau 6400 vs 12800 | within 3 sigma | 1.1744 vs 1.0993 (2.1 sigma) | passed |
| A3 | tau independence (robust fit), dbeta=0.15, tau 5400 vs 10800 | within 3 sigma | 0.2547 vs 0.2540 (0.3 sigma) | passed |
| A3 | tau independence (robust fit), dbeta=0.25, tau 3200 vs 6400 | within 3 sigma | 0.2588 vs 0.2589 (0.1 sigma) | passed |
| A3 | tau independence (robust fit), dbeta=0.25, tau 6400 vs 12800 | within 3 sigma | 0.2589 vs 0.2592 (0.1 sigma) | passed |
| A4 | window fit vs mean-field front, dbeta=0.1 | MF 0.2833 | 0.2893 +- 0.0062 (ratio 1.021) | report |
| A4 | window fit vs mean-field front, dbeta=0.05 | MF 0.1321 | 0.1403 +- 0.0024 (ratio 1.062) | report |
| A5 | v = c dbeta^p, dbeta <= 0.1 (window fit) | p = 1 would be linear | c = 3.91 +- 0.23, p = 1.127 +- 0.020, chi2/dof 4.7 | report |
| A6 | V_dwt / v (window), dbeta=0.02, tau=20000 | report | 1.046 | report |
| A6 | V_dwt / v (window), dbeta=0.05, tau=8000 | report | 0.943 | report |
| A6 | V_dwt / v (window), dbeta=0.1, tau=4000 | report | 0.704 | report |
| A6 | V_dwt / v (window), dbeta=0.25, tau=6400 | report | 0.206 | report |
| A6 | V_dwt / v (window), dbeta=0.15, tau=5400 | report | 0.523 | report |
| A7 | robust rising-branch speed vs beta0 = 0.275, dbeta=0.15 | report (hypothesis v -> beta0) | 0.2547 +- 0.0017 | report |
| A7 | robust rising-branch speed vs beta0 = 0.275, dbeta=0.25 | report (hypothesis v -> beta0) | 0.2589 +- 0.0015 | report |
