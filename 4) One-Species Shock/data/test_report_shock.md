| test | expected | measured +/- error | pass/fail |
|---|---|---|---|
| S1 --steady vs tasep1, LD_cond (100 0.2 0.6 1e4 1e5 9001) | identical output (J, rho_i, P(n), all sections) except command/CPU lines | 3462 lines compared: identical | pass |
| S1 --steady vs tasep1, coex_wall (50 0.1 0.1 1e3 1e5 9002) | identical output (J, rho_i, P(n), all sections) except command/CPU lines | 224 lines compared: identical | pass |
| S1 ensemble runs vs tasep1 (t_warm = 0, --series), init wall, N = 200 | n(t_k) identical, k = 0..39, 5 runs (seed0 + r) | differing runs: 0 | pass |
| S1 ensemble runs vs tasep1 (t_warm = 0, --series), init empty, N = 200 | n(t_k) identical, k = 0..39, 5 runs (seed0 + r) | differing runs: 0 | pass |
| S1 pass 2 (--cond-window) vs pass 1, all 13 ensembles with a pass 2 | n(t_k) of all runs identical (measurement does not touch the trajectory) | differing ensembles: none | pass |
| U1 E3 sharp wall (sites 1..x empty, x+1..N full), N = 50, x = 0, 1, 17, 37, 49, 50, points S-a..S-d | E3 = x exactly | wrong: none (24 cases) | pass |
| U2 E3 ties (two argmax): mean of the first and last argmax | 001011: 3 (c = 0.5 (exact in binary)); 11000: 2.5 (c = 0.4: s(0) = s(5) = 0; version 1.1 gave 5.0); 11010: 2.5 (c = 0.6: s(0) = s(5) = 0; version 1.1 gave 0.0) | 001011: 3; 11000: 2.5; 11010: 2.5 | pass |
| U3 E3 noisy wall: Bernoulli plateaus alpha, 1 - beta split at x0 = 80, N = 200, 100 configurations per point S-a..S-d | E3 = exact rational-arithmetic reference (argmax of m(x) - c(N - x), ties: mean of first and last) | differing: 0 of 400; E3 - x0: mean -0.11, rms 1.96 | pass |
| U4 init_bernoulli: n(0), N = 200, alpha = 0.1, beta = 0.3, x0 = 60, 20000 runs (seeds 9030 + r) | mean n(0) = alpha x0 + (1-beta)(N-x0) = 104 within 3 sigma | 104.021 +/- 0.041 (z = +0.51); also var n(0) = 34.25 vs 34.80 (z = -1.58), mean density sites 1..x0 = 0.0999 (z = -0.50), x0+1..N = 0.7002 (z = +0.76) | pass |
| S2 P(n) N=10 alpha=beta=0.2 vs master equation (n = 0..9; n = 10 dropped) | T^2: F(10,1355) two-sided 99.73 %; none > t(1364) limit 4.01 | F = 0.711 in [0.158, 2.901]? p = 0.715; max abs(z) = 1.70; rule v2 AUTO: tau_int = 53.6 +/- 7%, B = 1365 | pass |
| S3 P(n) plateau N=50 alpha=beta=0.1, mean over n = 20..30 (15..35 shrunk: 2 sqrt(N) = 14.1 inside [5, 45]) | within 10 % of 1/[N(1-2a)] = 0.0250 (thesis Fig. 4.5: ~0.024) | 0.02468 +/- 0.00036 (-1.3 %); B = 409 (rule v2 AUTO) | pass |
| S4 rho_i N=100 alpha=beta=0.1 vs exact finite-N profile, T = 5e+07 | T^2: F(100,412) two-sided 99.73 %; none > 5.1 sigma | F = 1.109 in [0.604, 1.566]? p = 0.243; abs(z)>5.1: 0; diag chi2/dof = 0.20 (diagnostic, not a criterion) | pass |
| S5 v S-b N=200 E1, in-ensemble calibration (sharp start; negative result, kept) | beta - alpha = +0.1, within 10 % (theory, not tuned) | +0.06796 +/- 0.00151 (boot; naive 0.00082; calib 0.00387); -32.0 %; outside 10 %: regression dilution, plateau number noise flattens x_s(n) | reported (negative result) |
| S5 v S-c N=200 E1, in-ensemble calibration (sharp start; negative result, kept) | beta - alpha = +0.2, within 10 % (theory, not tuned) | +0.05420 +/- 0.00219 (boot; naive 0.00402; calib 0.02076); -72.9 %; outside 10 %: regression dilution, plateau number noise flattens x_s(n) | reported (negative result) |
| S5 v S-d N=200 E1, in-ensemble calibration (sharp start; negative result, kept) | beta - alpha = -0.2, within 10 % (theory, not tuned) | -0.05210 +/- 0.00262 (boot; naive 0.00749; calib 0.02745); +73.9 %; outside 10 %: regression dilution, plateau number noise flattens x_s(n) | reported (negative result) |
| S5 v S-b N=400 E2 (identity: current conservation), Bernoulli start x0 = 114 | beta - alpha = +0.1, within 3 sigma | +0.10025 +/- 0.00080 (boot; naive 0.00030); z = +0.31; +0.3 % | pass |
| S5 v S-b N=400 E3 (least-squares step: the real test of v = beta - alpha), Bernoulli start x0 = 114 | beta - alpha = +0.1, within 3 sigma | +0.09886 +/- 0.00089 (boot; naive 0.00019); z = -1.27; -1.1 % | pass |
| S5 v S-b N=400 E1, in-ensemble calibration (reported) | beta - alpha = +0.1, within 10 % (theory, not tuned) | +0.09360 +/- 0.00081 (boot; naive 0.00026; calib 0.00132); -6.4 % | reported |
| S5 v S-c N=400 E2 (identity: current conservation), Bernoulli start x0 = 106 | beta - alpha = +0.2, within 3 sigma | +0.20003 +/- 0.00112 (boot; naive 0.00053); z = +0.03; +0.0 % | pass |
| S5 v S-c N=400 E3 (least-squares step: the real test of v = beta - alpha), Bernoulli start x0 = 106 | beta - alpha = +0.2, within 3 sigma | +0.20139 +/- 0.00125 (boot; naive 0.00031); z = +1.12; +0.7 % | pass |
| S5 v S-c N=400 E1, in-ensemble calibration (reported) | beta - alpha = +0.2, within 10 % (theory, not tuned) | +0.18949 +/- 0.00107 (boot; naive 0.00041; calib 0.00371); -5.3 % | reported |
| S5 v S-d N=400 E2 (identity: current conservation), Bernoulli start x0 = 294 | beta - alpha = -0.2, within 3 sigma | -0.19956 +/- 0.00128 (boot; naive 0.00054); z = +0.34; -0.2 % | pass |
| S5 v S-d N=400 E3 (least-squares step: the real test of v = beta - alpha), Bernoulli start x0 = 294 | beta - alpha = -0.2, within 3 sigma | -0.19988 +/- 0.00124 (boot; naive 0.00031); z = +0.10; -0.1 % | pass |
| S5 v S-d N=400 E1, in-ensemble calibration (reported) | beta - alpha = -0.2, within 10 % (theory, not tuned) | -0.18752 +/- 0.00122 (boot; naive 0.00043; calib 0.00400); +6.2 % | reported |
| S5 v S-b N=800 E2 (identity: current conservation), Bernoulli start x0 = 195 | beta - alpha = +0.1, within 3 sigma | +0.10028 +/- 0.00054 (boot; naive 0.00019); z = +0.51; +0.3 % | pass |
| S5 v S-b N=800 E3 (least-squares step: the real test of v = beta - alpha), Bernoulli start x0 = 195 | beta - alpha = +0.1, within 3 sigma | +0.09997 +/- 0.00058 (boot; naive 0.00011); z = -0.05; -0.0 % | pass |
| S5 v S-b N=800 E1, in-ensemble calibration (reported) | beta - alpha = +0.1, within 10 % (theory, not tuned) | +0.09667 +/- 0.00056 (boot; naive 0.00015; calib 0.00051); -3.3 % | reported |
| S5 v S-b N=400 E1, in-ensemble calibration (reported) | beta - alpha = +0.1, within 10 % (theory, not tuned) | +0.09434 +/- 0.00071 (boot; naive 0.00023; calib 0.00143); -5.7 % | reported |
| S5 v S-b N=800 E1, in-ensemble calibration (reported) | beta - alpha = +0.1, within 10 % (theory, not tuned) | +0.09696 +/- 0.00043 (boot; naive 0.00014; calib 0.00078); -3.0 % | reported |
| S6 calibration slope dn/dx_s, steady state N=50 alpha=beta=0.1 | assumed -drho = -0.8; thesis N=50: ~ -1.1 | -0.8070 +/- 0.0001 (fit over 0.2N..0.8N; error from 8 seeds) | reported |
| S6 calibration slope dn/dx_s, steady state N=100 alpha=beta=0.1 | assumed -drho = -0.8; thesis N=50: ~ -1.1 | -0.8029 +/- 0.0003 (fit over 0.2N..0.8N; error from 8 seeds) | reported |
| S6 calibration slope dn/dx_s, steady state N=200 alpha=beta=0.1 | assumed -drho = -0.8; thesis N=50: ~ -1.1 | -0.8013 +/- 0.0001 (fit over 0.2N..0.8N; error from 8 seeds) | reported |
| S6 calibration slope dn/dx_s, steady state N=400 alpha=beta=0.1 | assumed -drho = -0.8; thesis N=50: ~ -1.1 | -0.8008 +/- 0.0001 (fit over 0.2N..0.8N; error from 8 seeds) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-a N=100 | assumed -drho = -0.8 | -0.9585 +/- 0.0151 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-a N=200 | assumed -drho = -0.8 | -0.8752 +/- 0.0068 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-a N=400 | assumed -drho = -0.8 | -0.8368 +/- 0.0021 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-b N=200 | assumed -drho = -0.7 | -1.0092 +/- 0.0269 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-c N=200 | assumed -drho = -0.6 | -2.2351 +/- 0.0758 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-d N=200 | assumed -drho = -0.6 | -2.1229 +/- 0.1374 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-a N=50 | assumed -drho = -0.8 | -1.1089 +/- 0.0244 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-b N=400 | assumed -drho = -0.7 | -0.7385 +/- 0.0031 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-c N=400 | assumed -drho = -0.6 | -0.6410 +/- 0.0033 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-d N=400 | assumed -drho = -0.6 | -0.6432 +/- 0.0034 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-b N=800 | assumed -drho = -0.7 | -0.7169 +/- 0.0015 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-b N=400 | assumed -drho = -0.7 | -0.7430 +/- 0.0037 (8 groups of runs) | reported |
| S6 calibration slope dn/dx_s, in-ensemble S-b N=800 | assumed -drho = -0.7 | -0.7179 +/- 0.0020 (8 groups of runs) | reported |
| S6 Q5: in-ensemble calibration slope dn/dx_s, S-a N=50 (sharp wall, T = 150, seeds 50000 + r) | thesis N=50: ~ -1.1 (read off Fig. 4.4, no error); 1/N extrapolation of the in-ensemble S-a slopes N = 100, 200, 400: -1.1157 +/- 0.0289 (s_inf = -0.7969, chi2 = 0.06 for 1 dof) | -1.1089 +/- 0.0244 (8 groups of runs); vs -1.1: -0.0089 (+0.8 %); vs extrapolation: z = +0.18; steady state N=50: -0.8070 +/- 0.0001 | reported |
| S7 E_Sa_N200 E2: window start 1.5 t_min | baseline E2: v = -0.0007, D = 0.1001; \|z\| < 3 (paired bootstrap) | v = -0.0006 (z = +0.81), D = 0.1005 (z = +0.50) | pass |
| S7 E_Sa_N200 E2: window end halved (t <= 1200) | baseline E2: v = -0.0007, D = 0.1001; \|z\| < 3 (paired bootstrap) | v = -0.0011 (z = -0.79), D = 0.1026 (z = +0.54) | pass |
| S7 E_Sa_N200 E2: n_obs = 20 (every 2nd grid point) | baseline E2: v = -0.0007, D = 0.1001; \|z\| < 3 (paired bootstrap) | v = -0.0007 (z = -1.20), D = 0.0994 (z = -1.64) | pass |
| S7 E_Sa_N200 E2: M = 200 (first half of the runs) | baseline E2: v = -0.0007, D = 0.1001; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = -0.0011 (z = -1.02), D = 0.0941 (z = -1.33) | pass |
| S7 E_Sa_N200 E3: window start 1.5 t_min | baseline E3: v = -0.0009, D = 0.1021; \|z\| < 3 (paired bootstrap) | v = -0.0008 (z = +0.50), D = 0.1019 (z = -0.10) | pass |
| S7 E_Sa_N200 E3: window end halved (t <= 1200) | baseline E3: v = -0.0009, D = 0.1021; \|z\| < 3 (paired bootstrap) | v = -0.0013 (z = -1.02), D = 0.1042 (z = +0.67) | pass |
| S7 E_Sa_N200 E3: n_obs = 20 (every 2nd grid point) | baseline E3: v = -0.0009, D = 0.1021; \|z\| < 3 (paired bootstrap) | v = -0.0009 (z = -0.06), D = 0.1019 (z = -0.61) | pass |
| S7 E_Sa_N200 E3: M = 200 (first half of the runs) | baseline E3: v = -0.0009, D = 0.1021; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = -0.0014 (z = -1.05), D = 0.0984 (z = -0.94) | pass |
| S7 E_Sa_N200 E1: window start 1.5 t_min | baseline E1: v = -0.0007, D = 0.0997; \|z\| < 3 (paired bootstrap) | v = -0.0006 (z = +0.81), D = 0.1002 (z = +0.50) | pass |
| S7 E_Sa_N200 E1: window end halved (t <= 1200) | baseline E1: v = -0.0007, D = 0.0997; \|z\| < 3 (paired bootstrap) | v = -0.0011 (z = -0.80), D = 0.1022 (z = +0.54) | pass |
| S7 E_Sa_N200 E1: n_obs = 20 (every 2nd grid point) | baseline E1: v = -0.0007, D = 0.0997; \|z\| < 3 (paired bootstrap) | v = -0.0007 (z = -1.20), D = 0.0991 (z = -1.64) | pass |
| S7 E_Sa_N200 E1: M = 200 (first half of the runs) | baseline E1: v = -0.0007, D = 0.0997; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = -0.0011 (z = -1.02), D = 0.0938 (z = -1.33) | pass |
| S7 E_Sb_N400 E3: window start t_end/4 = 427.5 (t_min = 0) | baseline E3: v = +0.0989, D = 0.2051; \|z\| < 3 (paired bootstrap) | v = +0.1006 (z = +2.33), D = 0.2432 (z = +2.79) | pass |
| S7 E_Sb_N400 E3: window end halved (t <= 855) | baseline E3: v = +0.0989, D = 0.2051; \|z\| < 3 (paired bootstrap) | v = +0.0975 (z = -2.43), D = 0.1888 (z = -3.13); all seeds pooled at N=400: D/D_DWT = 1.053 +/- 0.039, S-b excess not reproduced; consistent with a fluctuation; error validated over 14 seed sets; isolated 3-sigma values; heavier-tailed c than Gaussian: hypothesis, not supported by the test (Gaussian synthetic ensembles: abs(z) > 3 in 0.60 +/- 0.17 % of 2000, normal 0.27 %; measured excess kurtosis of the displacement -0.011 +/- 0.065; the 12 validation sets, run after this FAIL, have abs(z) > 3 in 0); pooled c: 1.59e-06 +/- 6.51e-06 (z = +0.24) | FAIL |
| S7 E_Sb_N400 E3: n_obs = 20 (every 2nd grid point) | baseline E3: v = +0.0989, D = 0.2051; \|z\| < 3 (paired bootstrap) | v = +0.0988 (z = -1.17), D = 0.2053 (z = +0.41) | pass |
| S7 E_Sb_N400 E3: M = 200 (first half of the runs) | baseline E3: v = +0.0989, D = 0.2051; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = +0.0990 (z = +0.16), D = 0.2069 (z = +0.16) | pass |
| S7 E_Sb_N400 E2: window start t_end/4 = 427.5 (t_min = 0) | baseline E2: v = +0.1003, D = 0.2219; \|z\| < 3 (paired bootstrap) | v = +0.1005 (z = +0.52), D = 0.2215 (z = -0.04) | pass |
| S7 E_Sb_N400 E2: window end halved (t <= 855) | baseline E2: v = +0.1003, D = 0.2219; \|z\| < 3 (paired bootstrap) | v = +0.0997 (z = -0.72), D = 0.2224 (z = +0.04) | pass |
| S7 E_Sb_N400 E2: n_obs = 20 (every 2nd grid point) | baseline E2: v = +0.1003, D = 0.2219; \|z\| < 3 (paired bootstrap) | v = +0.1003 (z = +0.81), D = 0.2199 (z = -2.62) | pass |
| S7 E_Sb_N400 E2: M = 200 (first half of the runs) | baseline E2: v = +0.1003, D = 0.2219; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = +0.1000 (z = -0.32), D = 0.2473 (z = +1.69) | pass |
| S7 E_Sc_N400 E3: window start t_end/4 = 235 (t_min = 0) | baseline E3: v = +0.2014, D = 0.2403; \|z\| < 3 (paired bootstrap) | v = +0.2024 (z = +0.89), D = 0.2214 (z = -1.31) | pass |
| S7 E_Sc_N400 E3: window end halved (t <= 470) | baseline E3: v = +0.2014, D = 0.2403; \|z\| < 3 (paired bootstrap) | v = +0.2003 (z = -1.05), D = 0.2516 (z = +1.31) | pass |
| S7 E_Sc_N400 E3: n_obs = 20 (every 2nd grid point) | baseline E3: v = +0.2014, D = 0.2403; \|z\| < 3 (paired bootstrap) | v = +0.2014 (z = +0.56), D = 0.2413 (z = +1.15) | pass |
| S7 E_Sc_N400 E3: M = 200 (first half of the runs) | baseline E3: v = +0.2014, D = 0.2403; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = +0.2003 (z = -0.94), D = 0.2414 (z = +0.07) | pass |
| S7 E_Sc_N400 E2: window start t_end/4 = 235 (t_min = 0) | baseline E2: v = +0.2000, D = 0.1863; \|z\| < 3 (paired bootstrap) | v = +0.1993 (z = -1.13), D = 0.1863 (z = +0.00) | pass |
| S7 E_Sc_N400 E2: window end halved (t <= 470) | baseline E2: v = +0.2000, D = 0.1863; \|z\| < 3 (paired bootstrap) | v = +0.2013 (z = +1.26), D = 0.1839 (z = -0.13) | pass |
| S7 E_Sc_N400 E2: n_obs = 20 (every 2nd grid point) | baseline E2: v = +0.2000, D = 0.1863; \|z\| < 3 (paired bootstrap) | v = +0.2000 (z = -0.02), D = 0.1865 (z = +0.23) | pass |
| S7 E_Sc_N400 E2: M = 200 (first half of the runs) | baseline E2: v = +0.2000, D = 0.1863; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = +0.2001 (z = +0.02), D = 0.2187 (z = +1.48) | pass |
| S7 E_Sd_N400 E3: window start t_end/4 = 235 (t_min = 0) | baseline E3: v = -0.1999, D = 0.2400; \|z\| < 3 (paired bootstrap) | v = -0.2011 (z = -1.26), D = 0.2560 (z = +1.05) | pass |
| S7 E_Sd_N400 E3: window end halved (t <= 470) | baseline E3: v = -0.1999, D = 0.2400; \|z\| < 3 (paired bootstrap) | v = -0.1987 (z = +1.28), D = 0.2309 (z = -1.17) | pass |
| S7 E_Sd_N400 E3: n_obs = 20 (every 2nd grid point) | baseline E3: v = -0.1999, D = 0.2400; \|z\| < 3 (paired bootstrap) | v = -0.1998 (z = +1.33), D = 0.2403 (z = +0.40) | pass |
| S7 E_Sd_N400 E3: M = 200 (first half of the runs) | baseline E3: v = -0.1999, D = 0.2400; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = -0.2022 (z = -1.66), D = 0.2480 (z = +0.50) | pass |
| S7 E_Sd_N400 E2: window start t_end/4 = 235 (t_min = 0) | baseline E2: v = -0.1996, D = 0.2397; \|z\| < 3 (paired bootstrap) | v = -0.1982 (z = +1.90), D = 0.2474 (z = +0.48) | pass |
| S7 E_Sd_N400 E2: window end halved (t <= 470) | baseline E2: v = -0.1996, D = 0.2397; \|z\| < 3 (paired bootstrap) | v = -0.2014 (z = -1.71), D = 0.2358 (z = -0.21) | pass |
| S7 E_Sd_N400 E2: n_obs = 20 (every 2nd grid point) | baseline E2: v = -0.1996, D = 0.2397; \|z\| < 3 (paired bootstrap) | v = -0.1994 (z = +2.17), D = 0.2401 (z = +0.43) | pass |
| S7 E_Sd_N400 E2: M = 200 (first half of the runs) | baseline E2: v = -0.1996, D = 0.2397; \|z\| < 3 (nested: var(diff) = var(M/2) - var(M)) | v = -0.1997 (z = -0.08), D = 0.2258 (z = -0.53) | pass |
| S7 S-a E2: N = 100 vs N = 200 (independent ensembles) | D equal within 3 sigma; v = 0 within 3 sigma | D = 0.1192 +/- 0.0085 vs 0.1001 +/- 0.0062 (z = +1.82); v = -0.00154 (z = -1.60) | pass |
| S7 S-a E2: N = 400 vs N = 200 (independent ensembles) | D equal within 3 sigma; v = 0 within 3 sigma | D = 0.1171 +/- 0.0064 vs 0.1001 +/- 0.0062 (z = +1.91); v = -0.00024 (z = -0.88) | pass |
| S7 S-a E2: N = 200, v = 0 on the coexistence line | v = 0 within 3 sigma | -0.00066 +/- 0.00051 (boot; naive 0.00016); z = -1.29 | pass |
| S7 S-a E3: N = 100 vs N = 200 (independent ensembles) | D equal within 3 sigma; v = 0 within 3 sigma | D = 0.1182 +/- 0.0067 vs 0.1021 +/- 0.0047 (z = +1.98); v = -0.00137 (z = -1.31) | pass |
| S7 S-a E3: N = 400 vs N = 200 (independent ensembles) | D equal within 3 sigma; v = 0 within 3 sigma | D = 0.1147 +/- 0.0056 vs 0.1021 +/- 0.0047 (z = +1.72); v = -0.00033 (z = -1.12) | pass |
| S7 S-a E3: N = 200, v = 0 on the coexistence line | v = 0 within 3 sigma | -0.00086 +/- 0.00051 (boot; naive 0.00012); z = -1.70 | pass |
| S7 S-a E1: N = 100 vs N = 200 (independent ensembles) | D equal within 3 sigma; v = 0 within 3 sigma | D = 0.1183 +/- 0.0085 vs 0.0997 +/- 0.0062 (z = +1.78); v = -0.00154 (z = -1.61) | pass |
| S7 S-a E1: N = 400 vs N = 200 (independent ensembles) | D equal within 3 sigma; v = 0 within 3 sigma | D = 0.1169 +/- 0.0064 vs 0.0997 +/- 0.0062 (z = +1.93); v = -0.00024 (z = -0.88) | pass |
| S7 S-a E1: N = 200, v = 0 on the coexistence line | v = 0 within 3 sigma | -0.00066 +/- 0.00051 (boot; naive 0.00016); z = -1.30 | pass |
| S7 E_Sa_N200 E1: in-ensemble vs steady-state calibration (Part L weak point) | D consistent (reported; same runs, so the z is conservative) | D = 0.0827 vs 0.0997 (z = -2.11); v = -0.00063 vs -0.00066 | reported |
| S8 particle-hole symmetry S-c vs S-d, N=400 (mirrored Bernoulli starts), E2 | v(a,b) = -v(b,a), D(a,b) = D(b,a), within 3 sigma | v: +0.20003 / -0.19956 (z = +0.28); D: 0.1863 / 0.2397 (z = -1.88) | pass |
| S8 particle-hole symmetry S-c vs S-d, N=400 (mirrored Bernoulli starts), E3 | v(a,b) = -v(b,a), D(a,b) = D(b,a), within 3 sigma | v: +0.20139 / -0.19988 (z = +0.86); D: 0.2403 / 0.2400 (z = +0.02) | pass |
| S9 D S-a N=100 E2 | D_DWT = 0.1125 (approximate theory) | D = 0.1192 +/- 0.0085 (naive 0.0022); D/D_DWT = 1.059 +/- 0.076 | reported |
| S9 D S-a N=100 E3 | D_DWT = 0.1125 (approximate theory) | D = 0.1182 +/- 0.0067 (naive 0.0015); D/D_DWT = 1.051 +/- 0.059 | reported |
| S9 D S-a N=100 E1 | D_DWT = 0.1125 (approximate theory) | D = 0.1183 +/- 0.0085 (naive 0.0022); D/D_DWT = 1.052 +/- 0.075, calib 0.003 | reported |
| S9 D S-a N=200 E2 | D_DWT = 0.1125 (approximate theory) | D = 0.1001 +/- 0.0062 (naive 0.0015); D/D_DWT = 0.890 +/- 0.055 | reported |
| S9 D S-a N=200 E3 | D_DWT = 0.1125 (approximate theory) | D = 0.1021 +/- 0.0047 (naive 0.0012); D/D_DWT = 0.907 +/- 0.042 | reported |
| S9 D S-a N=200 E1 | D_DWT = 0.1125 (approximate theory) | D = 0.0997 +/- 0.0062 (naive 0.0015); D/D_DWT = 0.886 +/- 0.055, calib 0.002 | reported |
| S9 D S-a N=400 E2 | D_DWT = 0.1125 (approximate theory) | D = 0.1171 +/- 0.0064 (naive 0.0014); D/D_DWT = 1.041 +/- 0.057 | reported |
| S9 D S-a N=400 E3 | D_DWT = 0.1125 (approximate theory) | D = 0.1147 +/- 0.0056 (naive 0.0013); D/D_DWT = 1.020 +/- 0.050 | reported |
| S9 D S-a N=400 E1 | D_DWT = 0.1125 (approximate theory) | D = 0.1169 +/- 0.0064 (naive 0.0014); D/D_DWT = 1.039 +/- 0.057, calib 0.001 | reported |
| S9 D S-b N=400 E2 | D_DWT = 0.1786 (approximate theory) | D = 0.2219 +/- 0.0171 (naive 0.0043); D/D_DWT = 1.243 +/- 0.096 | reported |
| S9 D S-b N=400 E3 | D_DWT = 0.1786 (approximate theory) | D = 0.2051 +/- 0.0104 (naive 0.0023); D/D_DWT = 1.148 +/- 0.058 | reported |
| S9 D S-c N=400 E2 | D_DWT = 0.2500 (approximate theory) | D = 0.1863 +/- 0.0197 (naive 0.0067); D/D_DWT = 0.745 +/- 0.079 | reported |
| S9 D S-c N=400 E3 | D_DWT = 0.2500 (approximate theory) | D = 0.2403 +/- 0.0138 (naive 0.0031); D/D_DWT = 0.961 +/- 0.055 | reported |
| S9 D S-d N=400 E2 | D_DWT = 0.2500 (approximate theory) | D = 0.2397 +/- 0.0205 (naive 0.0075); D/D_DWT = 0.959 +/- 0.082 | reported |
| S9 D S-d N=400 E3 | D_DWT = 0.2500 (approximate theory) | D = 0.2400 +/- 0.0140 (naive 0.0033); D/D_DWT = 0.960 +/- 0.056 | reported |
| S9 D S-b N=800 E2 | D_DWT = 0.1786 (approximate theory) | D = 0.1787 +/- 0.0130 (naive 0.0037); D/D_DWT = 1.001 +/- 0.073 | reported |
| S9 D S-b N=800 E3 | D_DWT = 0.1786 (approximate theory) | D = 0.1960 +/- 0.0094 (naive 0.0022); D/D_DWT = 1.098 +/- 0.053 | reported |
| S9 S-a E3: weighted mean of D/D_DWT over N = 100, 200, 400 | 1 (approximate theory); chi2 for 2 dof | 0.976 +/- 0.028; chi2 = 5.04 for 2 dof (p = 0.080) | reported |
| S9 S-b N=400 E3: D, first vs second half of the window | equal within 3 sigma (paired bootstrap) | t = 0..855: D/D_DWT = 1.057 +/- 0.053; t = 897.75..1710: 1.228 +/- 0.145; z = +1.15 | pass |
| S9 S-b N=400 E3: Var[x_s] = a + 2Dt + ct^2 | c = 0 within 3 sigma (bootstrap) | c = 7.206e-05 +/- 2.383e-05 (z = +3.02); D/D_DWT = 0.975 +/- 0.060 (linear fit: 1.148 +/- 0.058); all seeds pooled at N=400: D/D_DWT = 1.053 +/- 0.039, S-b excess not reproduced; consistent with a fluctuation; error validated over 14 seed sets; isolated 3-sigma values; heavier-tailed c than Gaussian: hypothesis, not supported by the test (Gaussian synthetic ensembles: abs(z) > 3 in 0.60 +/- 0.17 % of 2000, normal 0.27 %; measured excess kurtosis of the displacement -0.011 +/- 0.065; the 12 validation sets, run after this FAIL, have abs(z) > 3 in 0); pooled c: 1.59e-06 +/- 6.51e-06 (z = +0.24) | FAIL (c test) |
| S9 S-b N=400 E2: D, first vs second half of the window | equal within 3 sigma (paired bootstrap) | t = 0..855: D/D_DWT = 1.245 +/- 0.108; t = 897.75..1710: 1.008 +/- 0.161; z = -1.28 | pass |
| S9 S-b N=400 E2: Var[x_s] = a + 2Dt + ct^2 | c = 0 within 3 sigma (bootstrap) | c = -7.475e-06 +/- 3.198e-05 (z = -0.23); D/D_DWT = 1.270 +/- 0.141 (linear fit: 1.243 +/- 0.096) | pass (c test) |
| S9 S-b N=800 E3: D, first vs second half of the window | equal within 3 sigma (paired bootstrap) | t = 0..2050: D/D_DWT = 1.126 +/- 0.055; t = 2152.5..4100: 1.195 +/- 0.139; z = +0.44 | pass |
| S9 S-b N=800 E3: Var[x_s] = a + 2Dt + ct^2 | c = 0 within 3 sigma (bootstrap) | c = -5.842e-06 +/- 8.986e-06 (z = -0.65); D/D_DWT = 1.134 +/- 0.067 (linear fit: 1.098 +/- 0.053) | pass (c test) |
| S9 S-b N=800 E2: D, first vs second half of the window | equal within 3 sigma (paired bootstrap) | t = 0..2050: D/D_DWT = 0.954 +/- 0.093; t = 2152.5..4100: 1.028 +/- 0.129; z = +0.48 | pass |
| S9 S-b N=800 E2: Var[x_s] = a + 2Dt + ct^2 | c = 0 within 3 sigma (bootstrap) | c = 4.991e-06 +/- 1.243e-05 (z = +0.40); D/D_DWT = 0.957 +/- 0.127 (linear fit: 1.001 +/- 0.073) | pass (c test) |
| S9 S-b E3: D/D_DWT vs N (first seeds) | approximate theory: 1; no N trend expected | N=200 (sharp wall N/2, T = 400): 0.985 +/- 0.060; N=400 (Bernoulli x0 = 114, T = 1710): 1.148 +/- 0.058; N=800 (Bernoulli x0 = 195, T = 4100): 1.098 +/- 0.053; N=800 vs N=400: z = -0.65 | reported |
| S9 S-b N=400 E3: new seeds (seed0 = 1100000) | D/D_DWT = 1 (approximate theory); c = 0 within 3 sigma | D/D_DWT = 0.950 +/- 0.042 (z = -1.20); c = -4.795e-06 +/- 2.142e-05 (z = -0.22) | pass (c test) |
| S9 S-b N=400 E3: all seeds pooled (M = 800) | decision rule: \|D/D_DWT - 1\| < 2 sigma and \|z_c\| < 3 -> fluctuation; >= 3 sigma -> open result | D/D_DWT = 1.053 +/- 0.039 (z = +1.35); c = 3.249e-05 +/- 1.623e-05 (z = +2.00); verdict: S-b excess not reproduced; consistent with a fluctuation | reported |
| S9 S-b N=400 E2: new seeds (seed0 = 1100000) | D/D_DWT = 1 (approximate theory); c = 0 within 3 sigma | D/D_DWT = 0.900 +/- 0.069 (z = -1.45); c = -2.906e-05 +/- 2.812e-05 (z = -1.03) | pass (c test) |
| S9 S-b N=400 E2: all seeds pooled (M = 800) | decision rule: \|D/D_DWT - 1\| < 2 sigma and \|z_c\| < 3 -> fluctuation; >= 3 sigma -> open result | D/D_DWT = 1.072 +/- 0.060 (z = +1.20); c = -1.868e-05 +/- 2.343e-05 (z = -0.80) | reported |
| S9 S-b N=800 E3: new seeds (seed0 = 1200000) | D/D_DWT = 1 (approximate theory); c = 0 within 3 sigma | D/D_DWT = 0.955 +/- 0.047 (z = -0.96); c = -2.689e-05 +/- 7.717e-06 (z = -3.48); all seeds pooled at N=800: D/D_DWT = 1.028 +/- 0.036, S-b excess not reproduced; consistent with a fluctuation; error validated over 14 seed sets; isolated 3-sigma values; heavier-tailed c than Gaussian: hypothesis, not supported by the test (Gaussian synthetic ensembles: abs(z) > 3 in 0.30 +/- 0.12 % of 2000, normal 0.27 %; measured excess kurtosis of the displacement +0.067 +/- 0.065; the 12 validation sets, run after this FAIL, have abs(z) > 3 in 0); pooled c: -5.09e-06 +/- 2.46e-06 (z = -2.07) | FAIL (c test) |
| S9 S-b N=800 E3: all seeds pooled (M = 800) | decision rule: \|D/D_DWT - 1\| < 2 sigma and \|z_c\| < 3 -> fluctuation; >= 3 sigma -> open result | D/D_DWT = 1.028 +/- 0.036 (z = +0.79); c = -1.633e-05 +/- 5.977e-06 (z = -2.73); verdict: S-b excess not reproduced; consistent with a fluctuation | reported |
| S9 S-b N=800 E2: new seeds (seed0 = 1200000) | D/D_DWT = 1 (approximate theory); c = 0 within 3 sigma | D/D_DWT = 0.806 +/- 0.058 (z = -3.38); c = -1.915e-06 +/- 1.211e-05 (z = -0.16) | pass (c test) |
| S9 S-b N=800 E2: all seeds pooled (M = 800) | decision rule: \|D/D_DWT - 1\| < 2 sigma and \|z_c\| < 3 -> fluctuation; >= 3 sigma -> open result | D/D_DWT = 0.905 +/- 0.046 (z = -2.04); c = 1.810e-06 +/- 8.484e-06 (z = +0.21) | reported |
| S9 S-b N=400 E3: error of c validated over 14 independent seed sets | sd of c over the sets / mean bootstrap error = 1 within the sd's own uncertainty (+/- 20 %); RMS z ~ 1 | sd(c) = 2.52e-05, mean error 2.20e-05: ratio = 1.15; RMS z = 1.09; max \|z\| = 3.02; z: +3.0 -0.2 +0.1 -0.3 -1.0 +0.8 -0.9 +0.1 -0.9 -0.8 -0.7 +0.1 +1.8 +0.0 | reported |
| S9 S-b N=400 E3: all 14 seed sets pooled (M = 5600), final curvature test | c = 0 within 3 sigma (reported); D/D_DWT = 1 (approximate theory) | c = 1.59e-06 +/- 6.51e-06 (z = +0.24); D/D_DWT = 1.021 +/- 0.015 (linear), 1.017 +/- 0.019 (with c t^2) | reported |
| S9 S-b N=400 E2: error of c validated over 14 independent seed sets | sd of c over the sets / mean bootstrap error = 1 within the sd's own uncertainty (+/- 20 %); RMS z ~ 1 | sd(c) = 2.81e-05, mean error 3.10e-05: ratio = 0.91; RMS z = 0.98; max \|z\| = 2.03; z: -0.2 -1.0 -2.0 -0.0 -0.4 +0.6 -0.3 -1.0 +0.0 -1.5 -1.1 +0.7 +0.2 +1.5 | reported |
| S9 S-b N=400 E2: all 14 seed sets pooled (M = 5600), final curvature test | c = 0 within 3 sigma (reported); D/D_DWT = 1 (approximate theory) | c = -9.83e-06 +/- 7.90e-06 (z = -1.24); D/D_DWT = 0.980 +/- 0.023 (linear), 1.016 +/- 0.034 (with c t^2) | reported |
| S9 S-b N=400: measured t_min (Bernoulli rule, unchanged) over the 14 seed sets | spread reported; rule kept as measured (no change after the fact) | mean 51.9, sd 194.2, min 0, max 726.75 (T = 1710); t_min = 0 in 13 of 14; values: 0 0 0 0 0 0 0 726.75 0 0 0 0 0 0 | reported |
| S9 S-b N=800 E3: error of c validated over 14 independent seed sets | sd of c over the sets / mean bootstrap error = 1 within the sd's own uncertainty (+/- 20 %); RMS z ~ 1 | sd(c) = 8.49e-06, mean error 8.69e-06: ratio = 0.98; RMS z = 1.19; max \|z\| = 3.48; z: -0.7 -3.5 -0.4 -0.3 +0.3 +0.6 -1.5 -1.2 +0.3 -1.2 +0.2 -0.3 -1.0 +0.5 | reported |
| S9 S-b N=800 E3: all 14 seed sets pooled (M = 5600), final curvature test | c = 0 within 3 sigma (reported); D/D_DWT = 1 (approximate theory) | c = -5.09e-06 +/- 2.46e-06 (z = -2.07); D/D_DWT = 0.998 +/- 0.014 (linear), 1.030 +/- 0.017 (with c t^2) | reported |
| S9 S-b N=800 E2: error of c validated over 14 independent seed sets | sd of c over the sets / mean bootstrap error = 1 within the sd's own uncertainty (+/- 20 %); RMS z ~ 1 | sd(c) = 7.27e-06, mean error 1.24e-05: ratio = 0.59; RMS z = 0.56; max \|z\| = 1.06; z: +0.4 -0.2 +0.8 -0.6 +0.7 +0.3 -0.3 -0.5 +0.2 -0.9 +0.0 -0.0 +1.1 -0.7 | reported |
| S9 S-b N=800 E2: all 14 seed sets pooled (M = 5600), final curvature test | c = 0 within 3 sigma (reported); D/D_DWT = 1 (approximate theory) | c = 2.31e-07 +/- 3.28e-06 (z = +0.07); D/D_DWT = 0.933 +/- 0.021 (linear), 0.931 +/- 0.033 (with c t^2) | reported |
| S9 S-b N=800: measured t_min (Bernoulli rule, unchanged) over the 14 seed sets | spread reported; rule kept as measured (no change after the fact) | mean 109.8, sd 356.1, min 0, max 1332.5 (T = 4100); t_min = 0 in 12 of 14; values: 0 0 0 0 0 0 0 1332.5 0 0 205 0 0 0 | reported |
| S9 S-b N=400 E3: c test on 2000 synthetic Gaussian ensembles (M = 400, same grid, fit and bootstrap) | heavy-tail check (reported): a normal z_c gives abs(z) > 3 in 0.27 %, sd(z) = 1 | abs(z) > 3: 0.60 +/- 0.17 %; sd(z) = 1.028; max abs(z) = 3.89; input v = 0.1001, D = 0.1824, s_eta = 0.88, start sd 1.52; measured sets: abs(z) > 3 in 1 of 14 (P(>= 1) = 0.081 at the synthetic rate), in 0 of the 12 validation sets; excess kurtosis of x_E3(T) - x_E3(0), pooled M = 5600: -0.011 +/- 0.065 | reported |
| S9 S-b N=800 E3: c test on 2000 synthetic Gaussian ensembles (M = 400, same grid, fit and bootstrap) | heavy-tail check (reported): a normal z_c gives abs(z) > 3 in 0.27 %, sd(z) = 1 | abs(z) > 3: 0.30 +/- 0.12 %; sd(z) = 1.037; max abs(z) = 3.39; input v = 0.1000, D = 0.1783, s_eta = 0.95, start sd 1.39; measured sets: abs(z) > 3 in 1 of 14 (P(>= 1) = 0.041 at the synthetic rate), in 0 of the 12 validation sets; excess kurtosis of x_E3(T) - x_E3(0), pooled M = 5600: +0.067 +/- 0.065 | reported |
| S9 E2 bias S-b N=400: (D_E2 - D_E3)/D_DWT | predicted v[a(1-a)-b(1-b)]/(2 drho^2 D_DWT) = -0.040 | +0.094 +/- 0.061 (paired bootstrap); z = +2.20 | reported |
| S9 E2 bias S-b N=800: (D_E2 - D_E3)/D_DWT | predicted v[a(1-a)-b(1-b)]/(2 drho^2 D_DWT) = -0.040 | -0.097 +/- 0.046 (paired bootstrap); z = -1.24 | reported |
| S9 E2 bias S-c N=400: (D_E2 - D_E3)/D_DWT | predicted v[a(1-a)-b(1-b)]/(2 drho^2 D_DWT) = -0.133 | -0.216 +/- 0.078 (paired bootstrap); z = -1.06 | reported |
| S9 E2 bias S-d N=400: (D_E2 - D_E3)/D_DWT | predicted v[a(1-a)-b(1-b)]/(2 drho^2 D_DWT) = -0.133 | -0.001 +/- 0.074 (paired bootstrap); z = +1.79 | reported |

S4: block-length rule

| test | mode | tau_int +/- rel. err. | W | L | L/tau_int | B | r1 | notes |
|---|---|---|---|---|---|---|---|---|
| S4 rho_i N=100 alpha=beta=0.1 vs exact finite-N profile, T = 5e+07 | AUTO | 8644 +/- 9% | 8.545e+04 | 9.766e+04 | 11.3 | 512 | +0.065 (exp. +0.049) |  |

Ensembles: start, boundary pre-check (sharp start: |v| T + 3 sqrt(2 D T) < 0.4 N; Bernoulli start at x0 = N/2 - vT/2: |v| T/2 + 3 sqrt(2 D T) < 0.4 N), measured t_min (sharp start: plateau fronts gone, N/(2(1-max(alpha,beta))) in brackets; Bernoulli start: E3 fits from t_min on agree with the second half within 2 sigma), fit window, E1 points outside the calibration table

| ensemble | role | start | T | pre-check | t_min measured (estimate) | window | E1 untabulated points | CPU s |
|---|---|---|---|---|---|---|---|---|
| E_Sa_N100 | main | wall N/2 | 600 | 34.9 < 40 | 60 (55.56) | 60..600 (37 points) | 0 of 14800 | 0.174375 |
| E_Sa_N200 | main | wall N/2 | 2400 | 69.7 < 80 | 120 (111.1) | 120..2400 (39 points) | 0 of 15600 | 1.40295 |
| E_Sa_N400 | main | wall N/2 | 9600 | 139.4 < 160 | 240 (222.2) | 240..9600 (40 points) | 0 of 16000 | 11.8024 |
| E_Sb_N200 | e1neg | wall N/2 | 400 | 75.9 < 80 | 150 (125) | 150..400 (26 points) | 117 of 10400 | 0.345667 |
| E_Sc_N200 | e1neg | wall N/2 | 230 | 78.2 < 80 | 195.5 (142.9) | 195.5..230 (7 points) | 71 of 2800 | 0.259485 |
| E_Sd_N200 | e1neg | wall N/2 | 230 | 78.2 < 80 | 207 (142.9) | 207..230 (5 points) | 156 of 2000 | 0.237372 |
| E_Sa_N50 | q5 | wall N/2 | 150 | 17.4 < 20 | 26.25 (27.78) | 26.25..150 (34 points) | 0 of 13600 | 0.027291 |
| E_Sb_N400 | main | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | 90 of 16400 | 3.49576 |
| E_Sc_N400 | main | Bernoulli x0 = 106 | 940 | 159.0 < 160 | 0 (285.7, n/a) | 0..940 (41 points) | 99 of 16400 | 2.46898 |
| E_Sd_N400 | main | Bernoulli x0 = 294 | 940 | 159.0 < 160 | 0 (285.7, n/a) | 0..940 (41 points) | 81 of 16400 | 2.3475 |
| E_Sb_N800 | main | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | 49 of 16400 | 15.4986 |
| E_Sb_N400_s1100000 | rep | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | 37 of 16400 | 3.19041 |
| E_Sb_N800_s1200000 | rep | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | 51 of 16400 | 15.9456 |
| E_Sb_N400_s2001000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.31751 |
| E_Sb_N400_s2002000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.37718 |
| E_Sb_N400_s2003000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.40843 |
| E_Sb_N400_s2004000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.30194 |
| E_Sb_N400_s2005000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.55672 |
| E_Sb_N400_s2006000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 726.75 (250, n/a) | 726.75..1710 (24 points) | n/a (pass 1 only) | 2.42529 |
| E_Sb_N400_s2007000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.29065 |
| E_Sb_N400_s2008000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.42928 |
| E_Sb_N400_s2009000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.3204 |
| E_Sb_N400_s2010000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.07564 |
| E_Sb_N400_s2011000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.37605 |
| E_Sb_N400_s2012000 | val | Bernoulli x0 = 114 | 1710 | 159.6 < 160 | 0 (250, n/a) | 0..1710 (41 points) | n/a (pass 1 only) | 2.30974 |
| E_Sb_N800_s3001000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.581 |
| E_Sb_N800_s3002000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.7805 |
| E_Sb_N800_s3003000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..3997.5 (40 points) | n/a (pass 1 only) | 10.7892 |
| E_Sb_N800_s3004000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.9551 |
| E_Sb_N800_s3005000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.4437 |
| E_Sb_N800_s3006000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 1332.5 (500, n/a) | 1332.5..4100 (28 points) | n/a (pass 1 only) | 10.5379 |
| E_Sb_N800_s3007000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.4694 |
| E_Sb_N800_s3008000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 9.7923 |
| E_Sb_N800_s3009000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 205 (500, n/a) | 205..4100 (39 points) | n/a (pass 1 only) | 10.9775 |
| E_Sb_N800_s3010000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.2093 |
| E_Sb_N800_s3011000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.2769 |
| E_Sb_N800_s3012000 | val | Bernoulli x0 = 195 | 4100 | 319.8 < 320 | 0 (500, n/a) | 0..4100 (41 points) | n/a (pass 1 only) | 10.6378 |

76 pass, 67 reported, 3 FAIL
