# Stage 22 test report (test_appendix.py 1.0)

14 pass / 0 FAIL / 6 report / 0 not tested

| ID | test | expected | measured ± error | verdict | type |
|---|---|---|---|---|---|
| Z1 | rng_alt first 1e4 outputs vs Python xoshiro256** (seeds 1, 2) | bit-identical | identical | pass | exact |
| Z2 | alt RNG 1e6 u: mean, variance, lag-1 corr (z), 100-bin chi2 | |z| < 4; p > 1e-3 | z = -1.91, 0.47, 1.70; p = 0.197 | pass | conv |
| Z3 | exact_lk (omega = 0) vs tasep2_exact, N = 4, static + Floquet tau = 30 | 1e-10 | max diff 2.4e-15 | pass | exact |
| Z4 | hops off: Langmuir isotherm rho1 = rho2 = 1/4 | 1e-12 | max diff 5.0e-16 | pass | exact |
| Z5 | tasep2_lk vs exact_lk N = 4, omegaD = 0.25: static J1, n1 (z); driven tau = 30 n1(t_i) chi2/dof | |z| < 3; chi2/dof < 2 | z = 0.01, -0.23; chi2/dof = 1.53 | pass | xcheck |
| Z6 | tasep2_lk (Omega = 0) vs tasep2 (B0), N = 50, 8 tau/N: spread, A, J1 | all |z| < 3 | max |z| = 1.74 (24 values) | pass | xcheck |
| Z7 | naive driven N = 6, tau = 30: n1(t_i) vs exact Floquet | chi2/dof < 2 (each seed) | 0.46, 0.55 | pass | exact |
| Z8 | alt RNG static N = 6 J1 vs exact | |z| < 3 | 0.14811 ± 0.00013 vs 0.14816 (z = -0.31) | pass | exact |
| Z9 | H24 xoshiro vs MT, N = 50, 8 tau/N, (J1, n1, spread, A) | |mean z| < 0.35; chi2/dof < 1.6 | mean z = 0.21; chi2/dof = 0.82 (32 dof) | pass | xcheck |
| Z10 | H25a naive vs BKL, N = 50, 8 tau/N, (J1, n1, spread, A) | |mean z| < 0.35; chi2/dof < 1.6 | mean z = 0.10; chi2/dof = 0.97 (32 dof) | pass | xcheck |
| Z11 | H25b CPU ratio naive/BKL and rejection fraction | report (3-8; ≈ 0.8) | ratio 4.9 (range 4.7-5.5); rejected 0.79 | report | report |
| Z12 | B0 abs0.005 onset (N = 50, 8-point grid) vs stage 18 abs0.005 | 9.95 ± 1.0 (coarse grid) | 9.92 ± 0.07 | pass | xcheck |
| Z13 | LK: <n1 - n2> = 0 (CP symmetry), all Omega/delta and tau | all |z| < 3 | max |z| = 2.38; 0/32 beyond 3 | pass | symmetry |
| Z20 | delta < 1: <n1 - n2> = 0 (CP symmetry), all Omega/delta and tau | all |z| < 3 | max |z| = 2.12; 0/16 beyond 3 | pass | symmetry |
| Z14 | H27a one-lobe area A/N^2 vs Omega = 0/0.1/0.3/1 | report (decreasing) | tau/N 10: 0.0052/0.0063/0.0031/0.0001 NOT mono; tau/N 15: 0.0233/0.0179/0.0060/0.0001 mono; tau/N 30: 0.0475/0.0330/0.0089/0.0001 mono | report | report |
| Z15 | H27b onset tau_c(Omega)/tau_c(0) vs v/(v + Omega); nan = A/N^2 never reaches 0.005 | report | Omega 0.0: 9.90 ± 0.06 (ratio 1.00, pred 1.00); Omega 0.1: 9.29 ± 0.03 (ratio 0.94, pred 0.74); Omega 0.3: 13.27 ± 0.12 (ratio 1.34, pred 0.49); Omega 1.0: nan ± nan (ratio nan, pred 0.22) | report | report |
| Z16 | H27c static total profile: bulk density and wall position | report | Omega 0.0: rho_tot(mid) 0.623, max gradient 0.075 at i = 1; Omega 0.1: rho_tot(mid) 0.472, max gradient 0.086 at i = 1; Omega 0.3: rho_tot(mid) 0.445, max gradient 0.092 at i = 1; Omega 1.0: rho_tot(mid) 0.475, max gradient 0.107 at i = 49 | report | report |
| Z17 | static J1 KMC N = 6 vs exact at delta = 0.1, 0.5 | |z| < 3 | delta 0.1: 0.03370 ± 0.00003 vs 0.03369 (z = 0.16); delta 0.5: 0.12315 ± 0.00020 vs 0.12302 (z = 0.68) | pass | exact |
| Z18 | H30a J1(delta) increasing (exact N = 4, 6; KMC N = 50) and jam check J1 = delta/4 | report | monotonic: True; d 0.05: J1/(d/4) = 1.031; d 0.1: J1/(d/4) = 1.030; d 0.2: J1/(d/4) = 1.031; d 0.3: J1/(d/4) = 1.031; d 0.5: J1/(d/4) = 0.988; d 0.7: J1/(d/4) = 0.837; d 1.0: J1/(d/4) = 0.642 | report | report |
| Z19 | H30b onset vs delta (nan = A/N^2 never reaches 0.005, e.g. jammed) | report | delta 0.3: nan ± nan; delta 0.7: 12.31 ± 0.05; delta 1.0: 9.92 ± 0.07 | report | report |
