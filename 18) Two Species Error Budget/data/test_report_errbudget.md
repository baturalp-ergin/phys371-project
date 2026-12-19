# Stage 18 test report (test_errbudget.py)

16 pass / 8 FAIL / 6 report

| id | test | expected | measured | verdict |
|---|---|---|---|---|
| V1 | BEGIN/END COPY blocks identical to sources | exact | 0 copy blocks (all reuse by import) | pass |
| V2 | MT19937 reference output | exact | exit code 0 | pass |
| V3 | stage-9 DR1 run reproduced by v1.2 (first data rows) | bit-identical | identical | pass |
| V4 | warm 0 + cut 20 vs --warm-periods 20 (n1, n2, J1, J2, spread, A) | within 3 sigma (report) | pulls 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 | pass |
| V5 | tau_int (Sokal) on AR(1), 50 replicas | mean within 5 % | tau 1: 1+-0.0016, chi2/n 0.99; tau 10: 9.93+-0.016, chi2/n 0.90; tau 100: 99.2+-0.48, chi2/n 0.60 | pass |
| V6 | blocking plateau on AR(1) | within 10 % of exact | tau 1: plateau/exact 1.064; tau 10: plateau/exact 1.037; tau 100: plateau/exact 1.042 | pass |
| V7 | MSER-5 cut on a known transient (Tr = 200) | cut in [1, 3] Tr in >= 90 % | 26 % (median cut 122) | FAIL |
| V8 | jackknife bias of sqrt(mean x^2), n = 20 | within 10 % of exact | -0.01212 vs exact -0.01242 | pass |
| V9 | synthetic wall (v_inf 0.29, ell 30): estimator bias vs N | report; estimators with /bias/ < 2 % at N = 200 | N 200: window -28.1 %, robust -22.9 %; N 400: window -14.5 %, robust -17.0 %; N 800: window -4.8 %, robust -15.4 %; N 1600: window -1.4 %, robust -13.9 %; < 2 % at N = 200: none | report |
| V10 | synthetic sigmoid onset (x0 = 7): bias of D29 and inflection; window spread S2 | inflection bias < 2 %; rest report | w 0.3: d29-x0 +nan, infl-x0 -0.001, S2 0.35; w 0.6: d29-x0 +nan, infl-x0 -0.001, S2 0.00; w 1.0: d29-x0 +nan, infl-x0 +0.004, S2 0.00; w 1.5: d29-x0 +nan, infl-x0 -0.001, S2 0.00 | pass |
| V11 | D29 one-lobe onset re-derived from DR1 | 6.641883048 (1e-6) | 6.641883048 | pass |
| V12 | stage-9 area errors: sigma_seed / sigma_block (2-6 seeds, 20 blocks) | report; flag R > 1.5 | DR1: area R median 0.27, R > 1.5 at 1/99; DR2: area R median 0.32, R > 1.5 at 1/154; DR3: area R median 0.32, R > 1.5 at 3/284 | report |
| V13 | EB1 chi2_seed (20 seeds) in 99.73 % interval, 6 obs x 7 points | >= 40 of 42 | 42 of 42 | pass |
| V14 | EB1 R = sigma_seed / sigma_block (L = 5 tau_int) | 0.7 <= R <= 1.4 everywhere | median 0.97, range 0.44-1.33; outside: [((0.1, 140), 'A', 0.47), ((0.1, 300), 'A', 0.59), ((0.1, 610), 'spread', 0.68), ((0.1, 610), 'A', 0.45), ((0.1, 1330), 'A', 0.6), ((0.05, 300), 'A', 0.44)] | FAIL |
| V15 | tau_int of sign(m) (driven) vs static ACF time, N = 200 | within 30 % | tau 140: tau_int(sign) tau = 7.83e+03 vs static t_ACF 2.15e+04 (ratio 0.36); tau 300: tau_int(sign) tau = 2.76e+03 vs static t_ACF 2.15e+04 (ratio 0.13) | FAIL |
| V16 | sigma_seed against run length (mean slope over 7 points) | -0.5 +- 0.1 | n1 -0.52; n2 -0.49; J1 -0.49; J2 -0.50; spread -0.50; A -0.36 | FAIL |
| V17 | shift between MSER cut and 100-period cut | < 1 sigma_stat | max 2.26 sigma ((0.1, 300), spread); MSER cut / rule cut (periods): 140: 1050/358, 300: 2905/167, 610: 240/82, 1330: 810/38, 2000: 150/25, 300: 245/167, 1500: 300/34 | FAIL |
| V18 | CP symmetry <n1> = <n2> (pooled inits) | within 3 sigma | max /z/ 2.09 | pass |
| V19 | EB2 static N = 200: ACF time of d vs [FP] 2.1e4 | within 20 % | 2.154e+04 +- 6.2e+02 (N = 100: 5614); J part not tested | pass |
| V20 | N = 6 driven: p(n1, n2) naive vs BKL (two-sample chi2, 20 seeds each) | inside 99.73 % | chi2 27.8 / 27, p = 0.421 | pass |
| V21 | naive - BKL pulls (n1, n2, J1, J2, spread, A) | each < 3, chi2/dof <= 2 | max /pull/ 3.16, chi2/dof 1.96; CPU ratio naive/BKL {'N100_static': 4.99, 'N100_tau700': 4.36, 'N6_tau30': 5.99} | FAIL |
| V22 | far-offset seeds (2 800 000 + k) vs EB1 seeds, tau = 610 | within 3 sigma | pulls 0.3, 0.4, 0.4, 0.3, 0.2, 1.2 | pass |
| V23 | cross-correlation of per-period m, seeds k and k+1 | /rho/ < 3/sqrt(n) in >= 95 % | 84 % of 70 pairs | FAIL |
| V24 | EB3 N = 200, dbeta 0.1 D29 onset vs stage 9 (6.64 +- 0.02) | within 3 sigma | 6.630 +- 0.012 | pass |
| V25 | onset x_inf by 1/N, 1/sqrt(N), N^-w fits (dbeta 0.1, N 50-800) | report; A.4 (i): 1/N physical | d29: 1/N 6.04+-0.12 (chi2/dof 0.42), 1/sqrtN 5.26+-0.26 (chi2/dof 0.029), N^-w 5.50+-0.74 (chi2/dof 0.00058); inflection: 1/N 7.66+-0.01 (chi2/dof 1.9e+03), 1/sqrtN 6.55+-0.01 (chi2/dof 6.8e+02), N^-w -4406.07+-328675.45 (chi2/dof 3.1e+02); thr25: 1/N 6.68+-0.00 (chi2/dof 7.6e+02), 1/sqrtN 5.84+-0.01 (chi2/dof 1.2e+02), N^-w 4.58+-0.18 (chi2/dof 89) | report |
| V26 | onset window spread S2, N = 100 vs 200 (dbeta 0.1) | report; predicted +-0.5 / +-0.1 | N 50: 0.41, N 100: 0.28, N 200: 0.05, N 400: 0.15, N 800: 0.27 | report |
| V27 | shock estimator differences extrapolated to N -> inf | report: converge (intercept 0) or not | db 0.1 robust-window: intercept -0.068+-0.004 (2 sigma: not 0); db 0.1 front-window: intercept -0.048+-0.003 (2 sigma: not 0); db 0.05 robust-window: intercept +0.003+-0.005 (2 sigma: 0) | report |
| V28 | v_inf (window) vs V_RH from measured plateaus at N = 1600 | within 3 % | db 0.1: v_inf 0.2914+-0.0024, V_dwt(N 1600) 0.2425, MF 0.2833 (ratio 1.029); db 0.05: v_inf 0.1265+-0.0035, V_dwt(N 1600) 0.1238, MF 0.1321 (ratio 0.958) | FAIL |
| V29 | v_inf vs MF front speed | report ratio | db 0.1: v_inf 0.2914+-0.0024, V_dwt(N 1600) 0.2425, MF 0.2833 (ratio 1.029); db 0.05: v_inf 0.1265+-0.0035, V_dwt(N 1600) 0.1238, MF 0.1321 (ratio 0.958) | report |
| V30 | every table row has an existing source with the value in it | 100 % | 34 of 34 verified; not verified: none | pass |
