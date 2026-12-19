# Stage 21 test report (test_newideas.py)

| ID | test | expected | measured | verdict |
|---|---|---|---|---|
| Z10 | SC perturbation: spread, J1, n1 with vs without X1 (N 100, 200; db 0.1, 0.05); n2 shift reported | within 2 sigma | max |z| = 3.55. db 0.1 N 100: z(spread, J1, n1) = 3.5, 2.1, 0.6; n2 shift -0.34 +- 0.17 | db 0.1 N 200: z(spread, J1, n1) = 1.8, 0.4, 1.6; n2 shift -0.87 +- 0.21 | db 0.15 N 100: z(spread, J1, n1) = 0.4, 0.5, 1.7; n2 shift -0.28 +- 0.07 | db 0.15 N 200: z(spread, J1, n1) = 0.5, 2.2, 2.9; n2 shift -0.23 +- 0.08 | FAILED |
| Z11 | MF telegraph PDMP fast-switching limit (tau = 5): P_f = 1/2 (state locked to one sign) | within 3 sigma | P_f = 0.500 (z = 0.00) | passed |
| Z13 | OS tau/N = 50: n1 - n2 at the end of each half-period vs static run of that leg (both db) | within 3 sigma | max |z| = 34.72 | FAILED |
| Z14 | delta = 1, tau = 970, db 0.1 (3 new seeds) vs SP1 spread | within 3 sigma | 17.52 +- 0.05 vs 17.15 +- 0.24 (z = 1.51) | passed |
| Z15 | H1a renewal prediction vs telegraph P_f | report | chi2/dof = 151.0 over 30 points | report |
| Z16 | H1b letters under the telegraph drive (dwell-mean |m| range) | report | db 0.1: Qd 0.316-0.448; db 0.05: Qd 0.308-0.362 | report |
| Z17 | H3a/H3b second-class speed and diffusion vs DW theory | report | db 0.1 N 100: v2c 0.193 +- 0.003, v_dw 0.220, D 2.522 +- 0.121, D_dw 0.946; db 0.1 N 200: v2c 0.233 +- 0.004, v_dw 0.238, D 1.362 +- 0.547, D_dw 0.728; db 0.1 N 400: v2c 0.243 +- 0.001, v_dw 0.249, D 0.447 +- 0.017, D_dw 0.624; db 0.15 N 100: v2c 0.183 +- 0.004, v_dw 0.264, D 1.716 +- 0.061, D_dw 0.525; db 0.15 N 200: v2c 0.218 +- 0.002, v_dw 0.287, D 1.032 +- 0.150, D_dw 0.450; db 0.15 N 400: v2c 0.219 +- 0.001, v_dw 0.282, D 0.531 +- 0.081, D_dw 0.407 | report |
| Z18 | H4 onset vs r; H7 one-species drive onset | report | SB 0.4: x_half = 14.54130400108836 +- 0.07143022369081244; SB 0.6: x_half = 14.62643930618535 +- 0.07226106699605093; SB 0.8: x_half = 14.660292718980246 +- 0.06305801076158901 | OS 0.1: x_half = 8.140538960470316 +- 0.12249157279477338; OS 0.2: x_half = 6.297189038040761 +- 0.026132948494057673 | report |
| Z19 | H10 onset vs delta; tau_K(delta) | report | DL 0.25: x_half = None +- None; DL 0.5: x_half = 27.29945118181265 +- 0.26750944045136626; DL 2: x_half = 13.741012573122685 +- 0.0976585433214855 | tau_K: d 1: 1.13e+04+-3.4e+02, d 0.25: 1.92e+03+-33, d 0.5: 2.15e+03+-36, d 2: 1.97e+04+-1.9e+03 | report |
| Z20 | N5 collapse of the spread vs tau v/N (SP1) | report | collapse measure tau/N 0.001313, tau v/N 0.0003838 | report |
