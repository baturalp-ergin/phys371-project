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
| Z10 | SC perturbation: spread, J1, n1 with vs without X1 (N 100, 200; db 0.1, 0.05); n2 shift reported | within 2 sigma | max |z| = 3.55. db 0.1 N 100: z(spread, J1, n1) = 3.5, 2.1, 0.6; n2 shift -0.34 +- 0.17 | db 0.1 N 200: z(spread, J1, n1) = 1.8, 0.4, 1.6; n2 shift -0.87 +- 0.21 | db 0.15 N 100: z(spread, J1, n1) = 0.4, 0.5, 1.7; n2 shift -0.28 +- 0.07 | db 0.15 N 200: z(spread, J1, n1) = 0.5, 2.2, 2.9; n2 shift -0.23 +- 0.08 | FAILED |
| Z11 | MF telegraph PDMP fast-switching limit (tau = 5): P_f = 1/2 (state locked to one sign) | within 3 sigma | P_f = 0.500 (z = 0.00) | passed |
| Z13 | OS tau/N = 50: n1 - n2 at the end of each half-period vs static run of that leg (both db) | within 3 sigma | max |z| = 34.72 | FAILED |
| Z14 | delta = 1, tau = 970, db 0.1 (3 new seeds) vs SP1 spread | within 3 sigma | 17.52 +- 0.05 vs 17.15 +- 0.24 (z = 1.51) | passed |
| Z15 | H1a renewal prediction vs telegraph P_f | report | chi2/dof = 151.0 over 30 points | report |
| Z16 | H1b letters under the telegraph drive (dwell-mean |m| range) | report | db 0.1: Qd 0.316-0.448; db 0.05: Qd 0.308-0.362 | report |
| Z17 | H3a/H3b second-class speed and diffusion vs DW theory | report | db 0.1 N 100: v2c 0.193 +- 0.003, v_dw 0.220, D 2.522 +- 0.121, D_dw 0.946; db 0.1 N 200: v2c 0.233 +- 0.004, v_dw 0.238, D 1.362 +- 0.547, D_dw 0.728; db 0.1 N 400: v2c 0.243 +- 0.001, v_dw 0.249, D 0.447 +- 0.017, D_dw 0.624; db 0.15 N 100: v2c 0.183 +- 0.004, v_dw 0.264, D 1.716 +- 0.061, D_dw 0.525; db 0.15 N 200: v2c 0.218 +- 0.002, v_dw 0.287, D 1.032 +- 0.150, D_dw 0.450; db 0.15 N 400: v2c 0.219 +- 0.001, v_dw 0.282, D 0.531 +- 0.081, D_dw 0.407 | report |
| Z18 | H4 onset vs r; H7 one-species drive onset | report | SB 0.4: onset x0 = None +- None (n_fit 0); SB 0.6: onset x0 = None +- None (n_fit 0); SB 0.8: onset x0 = None +- None (n_fit 0) | OS 0.1: onset x0 = None +- None (n_fit 0); OS 0.2: onset x0 = None +- None (n_fit 0) | report |
| Z19 | H10 onset vs delta; tau_K(delta) | report | DL 0.25: onset x0 = None +- None (n_fit 0); DL 0.5: onset x0 = None +- None (n_fit 0); DL 2: onset x0 = None +- None (n_fit 0) | tau_K: d 1: 1.13e+04+-3.4e+02, d 0.25: 1.92e+03+-33, d 0.5: 2.15e+03+-36, d 2: 1.97e+04+-1.9e+03 | report |
| Z20 | N5 collapse of the spread vs tau v/N (SP1) | report | collapse measure tau/N 0.001313, tau v/N 0.0003838 | report |
