# Stage 15 part 2 step 1 (test_protA.py): 6 passed, 2 failed, 3 report, 1 not tested

| id | test | expected | measured | verdict |
|---|---|---|---|---|
| P1 | BEGIN/END COPY byte identity | exact | no copy blocks are used in protA.py: stage 8/9/13 code is imported read-only by path | not tested |
| P2 | spread, N=200 dbeta=0.1 tau=2000 (new 4 seeds vs stage-9 DR1 2 seeds) | agree within 3 sigma | 23.7210 +- 0.2455 vs 24.2074 +- 0.3292 (1.2 sigma) | passed |
| P2 | one-lobe area |A|, N=200 dbeta=0.1 tau=2000 (new 4 seeds vs stage-9 DR1 2 seeds) | agree within 3 sigma | 525.5271 +- 10.0729 vs 518.6796 +- 16.0969 (0.4 sigma) | passed |
| P3 | square wave: --drive vs --schedule (2 pieces), same seed, N = 20 | bit-identical sections phase, phase_summary, blocks | identical | passed |
| P4 | N = 6 sine drive, tau = 60, amp 0.1, M = 20: stroboscopic <n1>,<n2> vs exact Floquet | chi2/dof <= 2 | chi2/dof 0.64 over 200 values, max |z| 1.5 | passed |
| P5 | A1(M=40) vs A1(M=80), same seeds, N=100 tau=1000 amp 0.1 | change < 2 % | 22.409 vs 22.386 (change 0.1 %; seed errors 0.057, 0.017); M=10: 21.639, M=20: 22.240 | passed |
| P5 | A3(M=40) vs A3(M=80), same seeds, N=100 tau=1000 amp 0.1 | change < 2 % | 0.293 vs 0.270 (change 8.3 %; seed errors 0.011, 0.034); M=10: 0.280, M=20: 0.268 | failed |
| P5b | even harmonics A2, A4 at M = 80 (half-wave symmetry; spec P7 preview) | ~ 0 within 3 sigma | A2 0.082 +- 0.027, A4 0.042 +- 0.013 (A1 = 22.39) | report |
| P6 | half-wave symmetry d(t) + d(t+tau/2) = 2 mean(d), all SP3 points (sine and square) | chi2/dof ~ 1 (pooled <= 2) | pooled mean chi2/dof 0.07; 88 of 88 points <= 2; max 1.6 | passed |
| P7 | even harmonics A2, A4 (noise-corrected) against seed errors, points with A1 > 5 | A2, A4 ~ 0 within errors | median A2/A1 0.000, max A2/A1 0.004; 5 of 8 points within 3 sigma | report |
| P11 | chi(omega) at h0 = 0.01 vs 0.02 (Re and Im, 10 frequencies) | agree within 3 sigma | 19 of 20 agree; max 3.6 sigma | failed |
| P13 | high-frequency plateau of T_eff (top three omega, h0 = 0.01) | report | T_eff(omega = 0.021, 0.031, 0.063) = 0.195, 0.224, 0.24; constant-fit chi2/dof 2.85 -> plateau no | report |
