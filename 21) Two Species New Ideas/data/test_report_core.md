# Stage 21 test report (test_newideas.py)

| ID | test | expected | measured | verdict |
|---|---|---|---|---|
| Z1 | v1.3 vs v1.2 (plain code, B18-identical) on 9 command lines | bit-identical | 9/9 identical | passed |
| Z2 | exact21 vs stage-5 solver, N = 6 static (delta 1, 0.25) and Floquet | < 1e-10 | max dev 9.3e-15 | passed |
| Z3 | telegraph N = 6 (tau 30, 60): <n1> per drive state vs exact stationary | within 3 sigma | max |z| = 1.57 | passed |
| Z4 | slow bond N = 6, r = 0.4: static profile (beta 0.2/0.35) chi2/dof; driven tau 30 <n1> | chi2/dof < 2; 3 sigma | chi2/dof = 0.69 (12 sites); z = 0.01 | passed |
| Z5 | second class N = 6: <x1(t)> transient (9 times, 400 runs); N = 5 one X static profiles (beta 0.2/0.35, 20 seeds) | within 3 sigma (max of 9 < 3.5); chi2/dof < 2 | max |z| = 2.27; chi2/dof = 1.17 | passed |
| Z6 | delta 0.25, 2 at N = 6, tau 30: <n1>, J1 vs exact Floquet | within 3 sigma | max |z| = 2.25 | passed |
| Z7 | one species alpha = beta = 0.2, N = 600, windows >= 150 sites from the ends: drift V, slope of Var x vs lag | V = 0; slope 0.533 within 10 % | V = 0.0001 +- 0.0003; slope = 0.536 +- 0.004 | passed |
| Z8 | one species alpha 0.3, beta 0.2 (mirror of spec values): wall drift | V = beta - alpha = -0.1 within 3 sigma | V = -0.0938 +- 0.0031 | passed |
| Z9 | --slow-bond b 1 vs no option; telegraph tau = 1e9 vs static (N 20) | bit-identical; 3 sigma | identical = True; z = 0.38 | passed |
| Z12 | telegraph dwell lengths (N 20, tau 200, ~2e4 dwells) | mean tau/2 within 3 sigma; KS p > 0.01 | mean = 101.50 +- 0.72; KS p = 0.20 | passed |
