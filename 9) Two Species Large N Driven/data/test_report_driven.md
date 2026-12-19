# Test report, stage 9 (two species, large N, periodic drive)

Written by test_driven.py (driven.py 1.0); last update 2026-12-01 21:30 UTC; tasep2.c SHA-256 209792e8a6f74c5e8e22c076426ac695d325180f9e6604e41bfbb869e143bcdb.

Python: <python 3.12 install> 3.12.10; NumPy 2.5.5, SciPy 1.18.1, matplotlib 3.11.2, PyMuPDF 2.2 (user decision 2026-11-29: python.org install on the PC).

## Readings of the published figures

Written at step 3 (DRIVEN_2SPECIES.md Part D.2), before any comparison with [YY].

## Results

| test | what | expected | measured | verdict |
|---|---|---|---|---|
| DB | batch DR1+DR2+DR3+D14A: every planned run has a current output file and exit code 0 | all | 1490 planned, 368 logged, missing none, non-zero none; run wall 142-5544 s; runs 368, non-zero exit codes 0, total wall 12586 s; start 2026-11-30 17:36:03 (PC local time); 368 runs to make, 1122 current (reused); 18 workers; estimated wall 119 min, finish about 19:34 | pass |
| DB | batch DR1+DR2+DR3+DR4+DR8: every planned run has a current output file and exit code 0 | all | 1272 planned, 1272 logged, missing none, non-zero none; run wall 1-544 s; runs 1272, non-zero exit codes 0, total wall 2969 s; start 2026-11-30 12:51:13 (PC local time); 1272 runs to make, 0 current (reused); 18 workers; estimated wall 49 min, finish about 13:40 | pass |
| DB | batch DR5+DR7: every planned run has a current output file and exit code 0 | all | 20 planned, 20 logged, missing none, non-zero none; run wall 31-163 s; runs 20, non-zero exit codes 0, total wall 177 s; start 2026-11-30 01:55:55 (PC local time); 20 runs to make, 0 current (reused); 18 workers; estimated wall 2 min, finish about 01:57 | pass |
| D1 | B1-B18 of KMC_2SPECIES (test_kmc_2species.py, fresh, teaching and compact) | all pass / reported as before | exit code 0; 157 pass, 18 reported; wall time 279 s for 307 fresh runs (0 outputs reused with --reuse); 280 s | pass |
| D2 | square_N200 (compact): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 71212 lines; first difference: none | pass |
| D2 | square_N200 (teaching): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 71212 lines; first difference: none | pass |
| D2 | square_N200: --drive vs the equivalent --schedule (same RNG stream) | bit-identical outside the header | 71179 lines; first difference: none | pass |
| D2 | square_N6 (compact): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 10342 lines; first difference: none | pass |
| D2 | square_N6 (teaching): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 10342 lines; first difference: none | pass |
| D2 | square_N6: --drive vs the equivalent --schedule (same RNG stream) | bit-identical outside the header | 10309 lines; first difference: none | pass |
| D2 | square_N6_naive_K50 (compact): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 10242 lines; first difference: none | pass |
| D2 | square_N6_naive_K50 (teaching): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 10242 lines; first difference: none | pass |
| D2 | square_N6_naive_K50: --drive vs the equivalent --schedule (same RNG stream) | bit-identical outside the header | 10209 lines; first difference: none | pass |
| D2 | static_N200_R1 (compact): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 60894 lines; first difference: none | pass |
| D2 | static_N200_R1 (teaching): new binary vs stage-8 binary, same arguments and seed | bit-identical (program/command lines and CPU time excepted) | 60894 lines; first difference: none | pass |
| D3 | SHA-256 of the current tasep2.c in every run-file header (data/DR*.csv) | present | 1475 of 1475 | pass |
| D3 | stage-8 binaries kept only in the system temp folder (D2) | present in <system temp>/tasep2_stage8, no copy in the repository | temp copies: 2; copies found in the repository: none | pass |
| D4 | driven.py: every BEGIN COPY ... END COPY block = its function in folder 8 | byte-identical | 28 of 28 identical | pass |
| D4 | fig_driven.py: every BEGIN COPY ... END COPY block = its function in folder 8 | byte-identical | 8 of 8 identical | pass |
| D4 | sensitivity: one character changed in a copied block is detected | detected | detected | pass |
| D4 | test_driven.py: every BEGIN COPY ... END COPY block = its function in folder 8 | byte-identical | 11 of 11 identical | pass |
| D5 | N=100 tau=500: with/without --strobe-times and --cond, pre-existing sections | all bit-identical | 10 of 10 sections identical (current, profile, p_joint, p_folded, blocks, series, phase, phase_summary, phase_blocks, stats); new sections: cond, strobe_p, strobe_cond | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 120, t = 0 | chi^2 in 99.73 % | chi2 = 26.1, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 120, t = 30 | chi^2 in 99.73 % | chi2 = 43.6, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 120, t = 60 | chi^2 in 99.73 % | chi2 = 42.8, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 120, t = 90 | chi^2 in 99.73 % | chi2 = 22.1, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 30, t = 0 | chi^2 in 99.73 % | chi2 = 32.5, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 30, t = 15 | chi^2 in 99.73 % | chi2 = 22.7, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 30, t = 22.5 | chi^2 in 99.73 % | chi2 = 24.1, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | [strobe_p] vs exact Floquet p(n1,n2,t), tau = 30, t = 7.5 | chi^2 in 99.73 % | chi2 = 25.9, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D6 | sensitivity: strobe at t compared with exact at t + tau/2, tau = 120 | every t FAILS | 4 of 4 fail | pass |
| D6 | sensitivity: strobe at t compared with exact at t + tau/2, tau = 30 | every t FAILS | 4 of 4 fail | pass |
| D7 | strobe means at t_j = 0, tau/4, tau/2, 3tau/4 vs [phase] <n1>, <n2> (tau = 10..120) | round-off (<= 1e-12) | max abs difference 4.4e-16 | pass |
| D8 | B10 rerun: <n1>(t_0), tau = 10 | 2.234736 within 3 sigma | 2.2364175 +- 0.0063 (z = +0.27) | pass |
| D8 | B10 rerun: <n1>(t_0), tau = 120 | 1.010925 within 3 sigma | 1.0089 +- 0.0038 (z = -0.53) | pass |
| D8 | B10 rerun: <n1>(t_0), tau = 30 | 1.877466 within 3 sigma | 1.879565 +- 0.0052 (z = +0.40) | pass |
| D8 | B10 rerun: <n1>(t_0), tau = 60 | 1.448975 within 3 sigma | 1.45115 +- 0.0033 (z = +0.65) | pass |
| D8 | B10 rerun: <n1>(t_25), tau = 10 | 2.400486 within 3 sigma | 2.40143 +- 0.0064 (z = +0.15) | pass |
| D8 | B10 rerun: <n1>(t_25), tau = 120 | 3.257247 within 3 sigma | 3.2729 +- 0.0054 (z = +2.89) | pass |
| D8 | B10 rerun: <n1>(t_25), tau = 30 | 2.471777 within 3 sigma | 2.472915 +- 0.0054 (z = +0.21) | pass |
| D8 | B10 rerun: <n1>(t_25), tau = 60 | 2.658182 within 3 sigma | 2.66323 +- 0.0044 (z = +1.15) | pass |
| D8 | B10 rerun: <n1>(t_50), tau = 10 | 2.580506 within 3 sigma | 2.5803475 +- 0.0065 (z = -0.02) | pass |
| D8 | B10 rerun: <n1>(t_50), tau = 120 | 4.113532 within 3 sigma | 4.12671 +- 0.0049 (z = +2.69) | pass |
| D8 | B10 rerun: <n1>(t_50), tau = 30 | 2.965601 within 3 sigma | 2.966755 +- 0.0055 (z = +0.21) | pass |
| D8 | B10 rerun: <n1>(t_50), tau = 60 | 3.464604 within 3 sigma | 3.46927 +- 0.0044 (z = +1.05) | pass |
| D8 | B10 rerun: <n1>(t_75), tau = 10 | 2.408647 within 3 sigma | 2.408665 +- 0.0063 (z = +0.00) | pass |
| D8 | B10 rerun: <n1>(t_75), tau = 120 | 1.591606 within 3 sigma | 1.59317 +- 0.0046 (z = +0.34) | pass |
| D8 | B10 rerun: <n1>(t_75), tau = 30 | 2.342728 within 3 sigma | 2.34101 +- 0.0055 (z = -0.31) | pass |
| D8 | B10 rerun: <n1>(t_75), tau = 60 | 2.14857 within 3 sigma | 2.148635 +- 0.0037 (z = +0.02) | pass |
| D8 | B10 rerun: spread Delta-bar, tau = 10 | 2.441993 within 3 sigma | 2.443140772 +- 0.0022 (z = +0.52) | pass |
| D8 | B10 rerun: spread Delta-bar, tau = 120 | 2.191168 within 3 sigma | 2.189346867 +- 0.0016 (z = -1.13) | pass |
| D8 | B10 rerun: spread Delta-bar, tau = 30 | 2.422821 within 3 sigma | 2.422477099 +- 0.0017 (z = -0.20) | pass |
| D8 | B10 rerun: spread Delta-bar, tau = 60 | 2.351577 within 3 sigma | 2.352222477 +- 0.0012 (z = +0.52) | pass |
| D9 | DR1: CP identity <n1>(t + tau/2) = <n2>(t), T^2 on 10 phase groups, the 20 blocks of every seed (2 seeds; 4 at the long-correlation points) per tau | F in two-sided 99.73 % per tau; failures = non-ergodic, reported | 118 of 119 tau inside; outside: 200 (F = 4.3; 10000 periods, 2e+06 time units) | report |
| D9 | DR2: CP identity <n1>(t + tau/2) = <n2>(t), T^2 on 10 phase groups, the 20 blocks of every seed (2 seeds; 4 at the long-correlation points) per tau | F in two-sided 99.73 % per tau; failures = non-ergodic, reported | 190 of 190 tau inside; outside: none | pass |
| D10 | pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule, t = 0 | chi^2 in 99.73 % | chi2 = 12.2, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D10 | pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule, t = 10 | chi^2 in 99.73 % | chi2 = 39.3, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D10 | pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule, t = 15 | chi^2 in 99.73 % | chi2 = 37.3, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D10 | pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule, t = 40 | chi^2 in 99.73 % | chi2 = 25.9, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D10 | pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule, t = 5 | chi^2 in 99.73 % | chi2 = 30.8, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D10 | pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule, t = 90 | chi^2 in 99.73 % | chi2 = 39.7, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D10 | sensitivity: same data against the exact solution with beta1, beta2 swapped in the pulse piece | FAILS (at least the times in and right after the pulse) | 6 of 6 times fail | pass |
| D11 | pulse with beta1 = beta0 (schedule 10:0.275:0.275,110:0.275:0.275) vs static run, time-weighted p(n1,n2), two-sample T^2 (27 cells, 200 + 200 blocks) | F in two-sided 99.73 %; no abs(z) > 4.04 | F = 0.926 in [0.368, 2.096]? p = 0.575; max abs(z) = 2.41 | pass |
| D11 | same run, [strobe_p] at t = 0 and 60 vs exact static p(n1,n2), t = 0 | chi^2 in 99.73 % | chi2 = 23.5, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D11 | same run, [strobe_p] at t = 0 and 60 vs exact static p(n1,n2), t = 60 | chi^2 in 99.73 % | chi2 = 22.1, dof = 27, interval [10.1, 54.4], abs(z) > 4.17845: 0; 28 cells, 0 never visited | pass |
| D12 | [strobe_cond] sum rule sum_i rho_{n1}(i, t_j) = n1 (all DR6 drive runs) | relative <= 1e-12 | max 1.5e-16 | pass |
| D13 | all E-tests of stage 5 still pass (tasep2_exact.py --test, incl. E14) | all pass | exit code 0; 38/38 passed, runtime 81.4 s | pass |
| D13 | floquet_schedule = floquet for the square wave (E14), N=6, tau=10..120, 100 phases | <= 1e-12 | max abs P difference 4.8e-15 | pass |
| D14 | DR1: signed area of the whole loop = 0 (lobes split at all diagonal crossings; one half-period = minus the other); per seed, jackknife over blocks >= 10 tau_int (own tau_int for the many-block reruns); corrections 2026-12-01 | chi^2 of the per-seed z in 99.73 %; max abs(z) <= z* (Sidak, 1 % family-wise) | chi2 = 354.3, dof = 300, interval [231.8, 378.8]; max abs(z) = 3.72, z* = 4.15 for 300 seed loops; beyond 3 sigma (chance 0.8): 340 seed 900034 (z = -3.3, 59 blocks); 680 seed 900071 (z = -3.7, 6 blocks, 20-block file); 1120 seed 900614 (z = -3.3, 20 blocks, 20-block file); 1360 seed 900139 (z = +3.0, 20 blocks, 20-block file); 1440 seed 900646 (z = -3.0, 20 blocks, 20-block file); fewer than 5 blocks of 10 tau_int: none | pass |
| D14 | DR2: signed area of the whole loop = 0 (lobes split at all diagonal crossings; one half-period = minus the other); per seed, jackknife over blocks >= 10 tau_int (own tau_int for the many-block reruns); corrections 2026-12-01 | chi^2 of the per-seed z in 99.73 %; max abs(z) <= z* (Sidak, 1 % family-wise) | chi2 = 491.1, dof = 442, interval [358.1, 536.5]; max abs(z) = 4.01, z* = 4.24 for 442 seed loops; beyond 3 sigma (chance 1.2): 20 seed 901000 (z = +4.0, 20 blocks, 20-block file); fewer than 5 blocks of 10 tau_int: none | pass |
| D14 | tau_int of A1 + A2 in periods (max of 2 seeds; resolution one block) | report | dbeta 0.05 tau 140: 32.5; dbeta 0.05 tau 300: 10.0; dbeta 0.05 tau 610: 7.8; dbeta 0.05 tau 1000: 40.4; dbeta 0.05 tau 1120: 46.4; dbeta 0.05 tau 1780: 8.3; dbeta 0.05 tau 2000: 5.9; dbeta 0.05 tau 2340: 4.8; dbeta 0.05 tau 2380: 4.8; dbeta 0.05 tau 2580: 4.7; dbeta 0.05 tau 2880: 5.4; dbeta 0.05 tau 3060: 4.6; dbeta 0.05 tau 3080: 4.8; dbeta 0.05 tau 5000: 2.5; dbeta 0.1 tau 120: 323.3; dbeta 0.1 tau 140: 62.1; dbeta 0.1 tau 300: 10.6; dbeta 0.1 tau 340: 10.0; dbeta 0.1 tau 610: 39.6; dbeta 0.1 tau 1000: 27.3; dbeta 0.1 tau 1300: 35.4; dbeta 0.1 tau 1820: 3.4; dbeta 0.1 tau 2000: 3.3; dbeta 0.1 tau 2900: 3.3; dbeta 0.1 tau 5000: 2.5 | report |
| D15 | DR1: D15a crossings of d(t) - eps_s half a period apart (all crossings, greedy pairing, tolerance max(2 phase bins, 3 sigma of the crossing time); even number; loops with amplitude > 5 sigma; correction 2026-12-01) | every loop | 228 of 228 seed loops; crossings per loop 2: 228; failing: none; excluded (amplitude <= 5 sigma, 76 seed loops) at tau 20, 40, 60, 80, 100, 120, 140, 160, 180, 190, 200, 220, 240, 400, 420, 440, 460, 480, 500, 520, 540, 560, 580, 600, 610, 620, 640, 660, 680, 700, 720, 740, 760, 780, 800, 820, 840, 860 | pass |
| D15 | DR1: D15b per-seed offsets eps_s = period mean of <n1> - <n2> consistent with zero across the seeds of each tau (chi^2 against block errors; correction 2026-12-01) | chi^2 in 99.73 % per tau | 119 of 119 tau inside; outside: none | pass |
| D15 | DR2: D15a crossings of d(t) - eps_s half a period apart (all crossings, greedy pairing, tolerance max(2 phase bins, 3 sigma of the crossing time); even number; loops with amplitude > 5 sigma; correction 2026-12-01) | every loop | 344 of 344 seed loops; crossings per loop 2: 344; failing: none; excluded (amplitude <= 5 sigma, 102 seed loops) at tau 20, 40, 60, 80, 100, 120, 140, 160, 180, 190, 200, 220, 240, 260, 280, 300, 320, 340, 360, 380, 400, 420, 440, 460, 480, 500, 520, 540, 560, 580, 600, 610, 620, 640, 660, 680, 700, 720, 740, 760, 780, 800, 820, 840, 860, 880, 900, 920, 940, 960, 980 | pass |
| D15 | DR2: D15b per-seed offsets eps_s = period mean of <n1> - <n2> consistent with zero across the seeds of each tau (chi^2 against block errors; correction 2026-12-01) | chi^2 in 99.73 % per tau | 190 of 190 tau inside; outside: none | pass |
| D16 | DR1: Delta-bar recomputed from [phase] var1 + var2 = [phase_summary] | round-off | max relative difference 6.0e-16 | pass |
| D16 | DR2: Delta-bar recomputed from [phase] var1 + var2 = [phase_summary] | round-off | max relative difference 5.1e-16 | pass |
| D17 | Delta-bar(0.5) against the static spread (combined errors: larger of block / seed error, and the static seed error) | within 3 sigma | 53.125 vs 51.911: z = +1.00 | pass |
| D17 | Delta-bar(tau = 0.5), N = 200, dbeta = 0.1 (2 seeds, empty + all1) | approach to the static value | 53.125 +- 1.104 (blocks) +- 0.788 (seeds); minus static +1.214 | report |
| D17 | Delta-bar(tau = 1), N = 200, dbeta = 0.1 (2 seeds, empty + all1) | approach to the static value | 50.181 +- 1.206 (blocks) +- 1.192 (seeds); minus static -1.729 | report |
| D17 | Delta-bar(tau = 10), N = 200, dbeta = 0.1 (2 seeds, empty + all1) | approach to the static value | 56.953 +- 1.344 (blocks) +- 0.507 (seeds); minus static +5.043 | report |
| D17 | Delta-bar(tau = 2), N = 200, dbeta = 0.1 (2 seeds, empty + all1) | approach to the static value | 52.841 +- 1.391 (blocks) +- 0.041 (seeds); minus static +0.930 | report |
| D17 | Delta-bar(tau = 5), N = 200, dbeta = 0.1 (2 seeds, empty + all1) | approach to the static value | 54.825 +- 1.457 (blocks) +- 2.395 (seeds); minus static +2.914 | report |
| D17 | static spread sqrt(Var n1 + Var n2) at beta = 0.275, N = 200, stage-8 R1 (5 seeds, read in place) | 52.03 (TL1 panel b) | 51.911 +- 0.213 (seed scatter; seeds 52.30, 52.21, 51.11, 51.88, 52.06) | report |
| D18 | dbeta = 0.05: Delta-bar(tau = 1e4) - static spread (0.225, 0.325); trend 5000 -> 1e4 | report the remaining difference and whether it shrinks | Delta-bar(1e4) = 22.20 +- 0.12 vs static 8.306; difference 13.89 (tau = 5000: 23.75 +- 0.24); shrinks | report |
| D18 | dbeta = 0.1: Delta-bar(tau = 1e4) - static spread (0.175, 0.375); trend 5000 -> 1e4 | report the remaining difference and whether it shrinks | Delta-bar(1e4) = 12.49 +- 0.06 vs static 6.990; difference 5.50 (tau = 5000: 9.22 +- 0.09); shrinks | report |
| D18 | static spread at (beta1, beta2) = (0.175, 0.375), N = 200, DR7 (5 seeds, T = 2e7) | tau -> infinity limit of Delta-bar (dbeta = 0.1) | 6.990 +- 0.006 (seeds 6.97, 7.00, 6.99, 6.98, 7.01) | report |
| D18 | static spread at (beta1, beta2) = (0.225, 0.325), N = 200, DR7 (5 seeds, T = 2e7) | tau -> infinity limit of Delta-bar (dbeta = 0.05) | 8.306 +- 0.012 (seeds 8.28, 8.30, 8.31, 8.30, 8.35) | report |
| D19 | tau = 2900: warm-up doubled vs DR1: Delta-bar | change < 2 sigma | 24.068 vs 23.912 (z = +0.33) | pass |
| D19 | tau = 2900: warm-up doubled vs DR1: abs(A) | change < 2 sigma | 1238.343 vs 1241.229 (z = -0.19) | pass |
| D19 | tau = 610: warm-up doubled vs DR1: Delta-bar | change < 2 sigma | 64.069 vs 63.721 (z = +0.21) | pass |
| D19 | tau = 610: warm-up doubled vs DR1: abs(A) | change < 2 sigma | 4.475 vs 2.920 (z = +0.21) | pass |
| D20 | tau = 300: run length doubled vs DR1: Delta-bar | change < 2 sigma | 22.866 vs 21.745 (z = +1.46) | pass |
| D20 | tau = 300: run length doubled vs DR1: abs(A) | change < 2 sigma | 0.588 vs 0.765 (z = -1.10) | pass |
| D20 | tau = 610: run length doubled vs DR1: Delta-bar | change < 2 sigma | 62.548 vs 63.721 (z = -0.60) | pass |
| D20 | tau = 610: run length doubled vs DR1: abs(A) | change < 2 sigma | 4.937 vs 2.920 (z = +0.24) | pass |
| D21 | error honesty: seed 1 - seed 2 against the block errors, Delta-bar and abs(A) at tau = 140, 300, 610, 2900 | chi^2 in 99.73 % | chi2 = 2.3, dof = 6, interval [0.4, 21.7], abs(z) > 5.10196: 0; z = +0.09, -0.75, +0.53, +0.38, -0.93, +0.67 | pass |
| D22 | tau = 2900: init all1 vs all2, <n1>(t_i) in 10 phase groups, two-sample T^2 (20 + 20 blocks) | F in two-sided 99.73 % | F = 0.507 in [0.143, 4.115]? p = 0.871; max abs(z) = 1.06 | pass |
| D22 | tau = 2900: init all1 vs empty, <n1>(t_i) in 10 phase groups, two-sample T^2 (20 + 20 blocks) | F in two-sided 99.73 % | F = 0.414 in [0.143, 4.115]? p = 0.928; max abs(z) = 0.63 | pass |
| D22 | tau = 2900: init all2 vs empty, <n1>(t_i) in 10 phase groups, two-sample T^2 (20 + 20 blocks) | F in two-sided 99.73 % | F = 0.733 in [0.143, 4.115]? p = 0.688; max abs(z) = 1.69 | pass |
| D23 | Fig. 4 letter A: extremum position and value (parabola through 5 points, bootstrap) | [YY] tau = 140, Delta-bar = 41.6; within +-20 and 5 % | tau = 140.7 +- 1.9 (grid point 140), Delta-bar = 45.12 +- 0.95 (+8.5%); raw value at tau = 140: 43.05 +- 1.27 (+3.5%) | report |
| D23 | Fig. 4 letter B: extremum position and value (parabola through 5 points, bootstrap) | [YY] tau = 190, Delta-bar = 55.1; within +-20 and 5 % | tau = 181.5 +- 7.0 (grid point 200), Delta-bar = 54.79 +- 1.01 (-0.6%); raw value at tau = 190: 54.76 +- 1.27 (-0.6%) | pass |
| D23 | Fig. 4 letter C: extremum position and value (parabola through 5 points, bootstrap) | [YY] tau = 300, Delta-bar = 23.2; within +-20 and 5 % | tau = 310.0 +- 5.1 (grid point 300), Delta-bar = 22.15 +- 0.70 (-4.5%); raw value at tau = 300: 21.75 +- 0.56 (-6.3%) | pass |
| D23 | Fig. 4 letter D: extremum position and value (parabola through 5 points, bootstrap) | [YY] tau = 610, Delta-bar = 65.0; within +-20 and 5 % | tau = 625.0 +- 52.0 (grid point 660), Delta-bar = 64.48 +- 2.07 (-0.8%); raw value at tau = 610: 63.72 +- 1.29 (-2.0%) | pass |
| D24 | Fig. 8, dbeta = 0.05: our A/N^2 vs [YY] read as one lobe / as both lobes (118 digitised points) | report both rms; state which matches | rms one lobe 0.0043, both lobes 0.0002; [YY] / ours (one lobe) on the saturated part = 2.003; BOTH lobes matches | report |
| D24 | Fig. 8, dbeta = 0.1: our A/N^2 vs [YY] read as one lobe / as both lobes (115 digitised points) | report both rms; state which matches | rms one lobe 0.0190, both lobes 0.0008; [YY] / ours (one lobe) on the saturated part = 1.998; BOTH lobes matches | report |
| D25 | Fig. 5: position of extremum A for dbeta = 0.05 vs 0.1 | report shift | 144.3 +- 8.8 vs 140.7 +- 1.9: shift +3.6 +- 9.1; values 50.26 vs 45.12 | report |
| D25 | Fig. 5: position of extremum B for dbeta = 0.05 vs 0.1 | report shift | 187.1 +- 20.1 vs 181.5 +- 7.0: shift +5.6 +- 21.3; values 52.40 vs 54.79 | report |
| D25 | Fig. 5: position of extremum C for dbeta = 0.05 vs 0.1 | report shift | 310.2 +- 11.5 vs 310.0 +- 5.1: shift +0.3 +- 12.6; values 41.61 vs 22.15 | report |
| D25 | Fig. 5: position of extremum D for dbeta = 0.05 vs 0.1 | report shift | 570.4 +- 16.1 vs 625.0 +- 52.0: shift -54.5 +- 54.4; values 56.59 vs 64.48 | report |
| D26 | Fig. 6, N = 100: minimum and maximum of Delta-bar/N against tau/N (parabola through 5 points, bootstrap) | [YY]: minimum at tau/N = 1.50 (N = 200-400), maximum ~ 3.0 (report) | minimum tau/N = 1.61 +- 0.05, Delta-bar/N = 0.219 +- 0.003; maximum tau/N = 3.40 +- 0.10, Delta-bar/N = 0.303 +- 0.005 | report |
| D26 | Fig. 6, N = 200: minimum and maximum of Delta-bar/N against tau/N (parabola through 5 points, bootstrap) | [YY]: minimum at tau/N = 1.50 (N = 200-400), maximum ~ 3.0 (report) | minimum tau/N = 1.55 +- 0.03, Delta-bar/N = 0.111 +- 0.003; maximum tau/N = 3.12 +- 0.26, Delta-bar/N = 0.322 +- 0.010 | report |
| D26 | Fig. 6, N = 300: minimum and maximum of Delta-bar/N against tau/N (parabola through 5 points, bootstrap) | [YY]: minimum at tau/N = 1.50 (N = 200-400), maximum ~ 3.0 (report) | minimum tau/N = 1.55 +- 0.02, Delta-bar/N = 0.074 +- 0.001; maximum tau/N = 3.08 +- 0.03, Delta-bar/N = 0.338 +- 0.001 | report |
| D26 | Fig. 6, N = 400: minimum and maximum of Delta-bar/N against tau/N (parabola through 5 points, bootstrap) | [YY]: minimum at tau/N = 1.50 (N = 200-400), maximum ~ 3.0 (report) | minimum tau/N = 1.55 +- 0.02, Delta-bar/N = 0.058 +- 0.001; maximum tau/N = 3.03 +- 0.08, Delta-bar/N = 0.342 +- 0.005 | report |
| D26 | Fig. 6, N = 50: minimum and maximum of Delta-bar/N against tau/N (parabola through 5 points, bootstrap) | [YY]: minimum at tau/N = 1.50 (N = 200-400), maximum ~ 3.0 (report) | minimum tau/N = 1.57 +- 0.06, Delta-bar/N = 0.275 +- 0.002; maximum tau/N = 3.15 +- 0.03, Delta-bar/N = 0.307 +- 0.002 | report |
| D26 | collapse: standard deviation of Delta-bar/N over the five N at common tau/N | report | median 0.057, max 0.086 over 20 points | report |
| D27 | Fig. 7 loop tau = 1000: distance of our 100 phase points to the digitised curve (100 points) | rms <= 3 particles, else report | rms 0.24, max 0.77 | pass |
| D27 | Fig. 7 loop tau = 2000: distance of our 100 phase points to the digitised curve (100 points) | rms <= 3 particles, else report | rms 0.19, max 0.37 | pass |
| D27 | Fig. 7 loop tau = 3000: distance of our 100 phase points to the digitised curve (100 points) | rms <= 3 particles, else report | rms 0.09, max 0.22 | pass |
| D27 | Fig. 7 loop tau = 4000: distance of our 100 phase points to the digitised curve (100 points) | rms <= 3 particles, else report | rms 0.10, max 0.32 | pass |
| D27 | Fig. 7 loop tau = 5000: distance of our 100 phase points to the digitised curve (77 points) | rms <= 3 particles, else report | rms 0.12, max 0.31 | pass |
| D27 | Fig. 7 loop tau = 500: distance of our 100 phase points to the digitised curve (85 points) | rms <= 3 particles, else report | rms 0.39, max 1.63 | pass |
| D28 | Fig. 3 tau = 140, t = 0: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 3/2, [YY] 1/1; max extent difference outer 10, inner 9 | report |
| D28 | Fig. 3 tau = 140, t = 3tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 4/1, [YY] 1/1; max extent difference outer 6, inner 8 | report |
| D28 | Fig. 3 tau = 140, t = tau/2: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 3/1, [YY] 1/1; max extent difference outer 11, inner 6 | report |
| D28 | Fig. 3 tau = 140, t = tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 4/1, [YY] 1/1; max extent difference outer 7, inner 14 | report |
| D28 | Fig. 3 tau = 190, t = 0: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/8, [YY] 1/3; max extent difference outer 4, inner 13 | report |
| D28 | Fig. 3 tau = 190, t = 3tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/6, [YY] 1/3; max extent difference outer 5, inner 36 | report |
| D28 | Fig. 3 tau = 190, t = tau/2: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/4, [YY] 1/3; max extent difference outer 6, inner 33 | report |
| D28 | Fig. 3 tau = 190, t = tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/7, [YY] 1/3; max extent difference outer 2, inner 11 | report |
| D28 | Fig. 3 tau = 2900, t = 0: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 11, inner 9 | pass |
| D28 | Fig. 3 tau = 2900, t = 3tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 14, inner 6 | pass |
| D28 | Fig. 3 tau = 2900, t = tau/2: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 6, inner 5 | pass |
| D28 | Fig. 3 tau = 2900, t = tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 10, inner 11 | pass |
| D28 | Fig. 3 tau = 300, t = 0: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 6, inner 4 | pass |
| D28 | Fig. 3 tau = 300, t = 3tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 7, inner 3 | pass |
| D28 | Fig. 3 tau = 300, t = tau/2: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 7, inner 4 | pass |
| D28 | Fig. 3 tau = 300, t = tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 1/1, [YY] 1/1; max extent difference outer 7, inner 4 | pass |
| D28 | Fig. 3 tau = 610, t = 0: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 2/3, [YY] 4/2; max extent difference outer 3, inner 3 | report |
| D28 | Fig. 3 tau = 610, t = 3tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 3/2, [YY] 4/2; max extent difference outer 2, inner 3 | report |
| D28 | Fig. 3 tau = 610, t = tau/2: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 3/3, [YY] 4/2; max extent difference outer 3, inner 3 | report |
| D28 | Fig. 3 tau = 610, t = tau/4: components and extents, 75 % (outer) and 25 % (inner) regions (levels of [YY] not stated) | topology equal; extents within +-15 particles, else report | components ours 2/2, [YY] 4/2; max extent difference outer 2, inner 3 | report |
| D29 | hysteresis onset, dbeta = 0.05: (i) first tau/N with A/N^2 > 0.01; (ii) zero of a straight line through the initial rise, points with 0.002 <= A/N^2 <= 0.01 (window fixed in advance), same rule for ours and [YY] | [YY] text: tau/N ~ 5 | (i) one lobe 25, both lobes 17.2; (ii) ours one lobe 7.41 +- 0.12 (70 points), ours both lobes 6.64 +- 0.06 (83 points), [YY] digitised 6.49 +- 0.09 (6 points) | report |
| D29 | hysteresis onset, dbeta = 0.1: (i) first tau/N with A/N^2 > 0.01; (ii) zero of a straight line through the initial rise, points with 0.002 <= A/N^2 <= 0.01 (window fixed in advance), same rule for ours and [YY] | [YY] text: tau/N ~ 5 | (i) one lobe 9.2, both lobes 8; (ii) ours one lobe 6.64 +- 0.02 (20 points), ours both lobes 6.58 +- 0.01 (11 points), [YY] digitised 6.58 +- 0.01 (6 points) | report |
| D30 | shock speed during the switch, tau = 2000 (DR8, n1(t) every 2 time units; x_s = (rho_+ N - n1)/(rho_+ - rho_-), N = 200, rho_-/+ = 0.3006/0.7241 from stage-8 TL2; fit only where 0 < x_s < N; review 2026-11-30) | [YY] ~ 0.2 (report) | 0.206 +- 0.010 sites per unit time (157 crossings) | report |
| D30 | shock speed during the switch, tau = 5000 (DR8, n1(t) every 2 time units; x_s = (rho_+ N - n1)/(rho_+ - rho_-), N = 200, rho_-/+ = 0.3006/0.7241 from stage-8 TL2; fit only where 0 < x_s < N; review 2026-11-30) | [YY] ~ 0.2 (report) | 0.278 +- 0.006 sites per unit time (221 crossings) | report |
| D30 | shock speed tau = 5000 against tau = 2000 | report | difference +0.072 +- 0.012 (5.9 sigma): the speed depends on tau | report |
| D31 | run-file headers: N, rates, seed, init, version, flags, driver, build, source hash; drive (beta0, dbeta, tau or schedule, periods, warm-up, phase points); strobe times where used | present | 1540 of 1540 complete | pass |
| D32 | captions regenerated by fig_driven.py | identical | identical | pass |
| D33 | no duplicates: no C source, binary, .o or .tmp in folder 9; no _v2/_new/(1)/copy/final names; one PNG per figure name; duplicated code only in the marked COPY blocks (D4) | none | bad names none; figure names with several PNGs none; 47 COPY blocks (D4) | pass |

108 pass, 0 FAIL, 42 reported / not tested.
