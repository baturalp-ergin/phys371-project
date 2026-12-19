# Test report, stage 10 (two species, pulse response)

Written by test_pulse.py (pulse.py 1.0); last update 2026-11-30 14:37 UTC; tasep2.c SHA-256 209792e8a6f74c5e8e22c076426ac695d325180f9e6604e41bfbb869e143bcdb.

Python: <python 3.12 install> 3.12.10; NumPy 2.5.5, SciPy 1.18.1 (python.org install on the PC, user decision 2026-11-29).

## Readings of the published figures (PULSE_2SPECIES.md Part A; recorded before any comparison)

- Figs. 10-11: every published curve sums to n1 - 1 (rho30 curves to 29.00, rho65 to 64.00), as
  [YY] Fig. 2 in stage 8; the published site axis is zero-based (published i + 1 = our i).
- Fig. 9: P(n1, t) is normalised to 1 on the leg n2 < n1; its n1 axis is not offset.
- Fig. 12: the first x tick label reads "100" but its tick is at t = 200 (ticks every 200 from 200
  to 1400). Peak times: n1 > 50 at t ~ 260 (0.00251), n1 < 50 at t ~ 360 (0.00154), all n1 at
  t ~ 300 (0.00388).
- Pulse length: [YY] state 100 of tau = 10 000 (= 0.01 tau); the thesis ([YT] Sec. 4.2.3) says
  both "one tenth of a period" and "t = 0.01 tau". [YY]'s value is used (test P17).

## Results

| test | what | expected | measured | verdict |
|---|---|---|---|---|
| PB | batch P8: every planned run has a current output file and exit code 0 | all | 2 planned, 2 logged, missing none, non-zero none; run wall 4106-4132 s; runs 2, non-zero exit codes 0, total wall 4132 s; start 2026-11-30 12:51:13 (PC local time); 2 runs to make, 0 current (reused); 18 workers; estimated wall 80 min, finish about 14:11 | pass |
| PB | batch PR1+PR2+PR3: every planned run has a current output file and exit code 0 | all | 9 planned, 9 logged, missing none, non-zero none; run wall 208-2433 s; runs 9, non-zero exit codes 0, total wall 2433 s; start 2026-11-30 01:59:31 (PC local time); 9 runs to make, 0 current (reused); 18 workers; estimated wall 20 min, finish about 02:19 | pass |
| P1 | fig_pulse.py: every BEGIN COPY ... END COPY block = its source in folder 8 or 9 | byte-identical | 4 of 4 identical | pass |
| P1 | pulse.py: every BEGIN COPY ... END COPY block = its source in folder 8 or 9 | byte-identical | 35 of 35 identical | pass |
| P1 | test_pulse.py: every BEGIN COPY ... END COPY block = its source in folder 8 or 9 | byte-identical | 8 of 8 identical | pass |
| P2 | B = 0.2675: Fig. 10 rho_30 at t = 10 000, label read as n1 (our rho_30) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0201; our sigma rms 0.0144, theirs 0.0062; chi2 = 168.0, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0 | report |
| P2 | B = 0.2675: Fig. 10 rho_30 at t = 10 000, label read as n1 - 1 (our rho_29) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0165; our sigma rms 0.0150, theirs 0.0062; chi2 = 108.7, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0 | pass |
| P2 | B = 0.2675: Fig. 11 rho_65 at t = 10 000, label read as n1 (our rho_65) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0221; our sigma rms 0.0155, theirs 0.0087; chi2 = 162.0, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0 | report |
| P2 | B = 0.2675: Fig. 11 rho_65 at t = 10 000, label read as n1 - 1 (our rho_64) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0160; our sigma rms 0.0156, theirs 0.0087; chi2 = 82.4, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0 | pass |
| P2 | B = 0.2675: Fig. 9 P(n1, t = 10 000) (our strobe t = 0) vs [YY] | rms (report) | rms 0.00053 | report |
| P2 | B = 0.275: Fig. 10 rho_30 at t = 10 000, label read as n1 (our rho_30) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0170; our sigma rms 0.0134, theirs 0.0062; chi2 = 136.4, dof = 100, interval [62.8, 147.8], abs(z) > 4: 1 | report |
| P2 | B = 0.275: Fig. 10 rho_30 at t = 10 000, label read as n1 - 1 (our rho_29) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0156; our sigma rms 0.0134, theirs 0.0062; chi2 = 112.4, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0 | report |
| P2 | B = 0.275: Fig. 11 rho_65 at t = 10 000, label read as n1 (our rho_65) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0296; our sigma rms 0.0164, theirs 0.0087; chi2 = 253.5, dof = 100, interval [62.8, 147.8], abs(z) > 4: 2 | report |
| P2 | B = 0.275: Fig. 11 rho_65 at t = 10 000, label read as n1 - 1 (our rho_64) | chi^2 vs combined noise in 99.73 % (chosen base, better pairing) | rms 0.0179; our sigma rms 0.0163, theirs 0.0087; chi2 = 92.0, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0 | report |
| P2 | B = 0.275: Fig. 9 P(n1, t = 10 000) (our strobe t = 0) vs [YY] | rms (report) | rms 0.00205 | report |
| P2 | base rate: smaller Fig. 9 rms (user decision 2026-11-30) | rms <= 0.001 | chosen B = 0.2675 (rms 0.00053 vs 0.00205) | pass |
| P3 | sum rule sum_i rho_{n1}(i, t) = n1, all PR1/PR2 strobe times | relative <= 1e-12 | max 4.2e-16 | pass |
| P4 | leg normalisation sum_{n1} P(n1, t) = 1, all strobe times | round-off | max abs deviation 2.2e-16 | pass |
| P5 | fraction of the period with beta1 = 0.535 (run headers) | 100 / 10 000 to 1e-9 | 0.01 .. 0.01 | pass |
| P6 | B = 0.2675: P(n1, inf) from the strobe at t = 0 vs the static run (stage-8 R2), chi^2 over n1, static errors = seed scatter | chi^2 in 99.73 %; else report: not relaxed within tau = 1e4 | chi2 = 163.5, dof = 73, interval [42.0, 114.6], abs(z) > 17.4482: 0; leg weight end of period 0.461, static 0.500 +- 0.003 | report |
| P6 | B = 0.275: P(n1, inf) from the strobe at t = 0 vs the static run (PR3), chi^2 over n1, static errors = seed scatter | chi^2 in 99.73 %; else report: not relaxed within tau = 1e4 | chi2 = 97.2, dof = 72, interval [41.3, 113.4], abs(z) > 17.4482: 0; leg weight end of period 0.473, static 0.500 +- 0.005 | pass |
| P7 | B = 0.2675: delta1 noise floor at t = 1500 (all n1) | floor <= 10 % of delta1 | delta1 raw 6.575e-04, floor 4.74e-05 (7.2%), floor-subtracted 6.101e-04 +- 4.8e-05 | pass |
| P7 | B = 0.275: delta1 noise floor at t = 1500 (all n1) | floor <= 10 % of delta1 | delta1 raw 6.500e-04, floor 4.67e-05 (7.2%), floor-subtracted 6.033e-04 +- 4.8e-05 | pass |
| P8 | period doubling: P(n1, 300) | chi^2 in 99.73 % (no change) | chi2 = 66.0, dof = 69, interval [39.0, 109.6], abs(z) > 5.10196: 0 | pass |
| P8 | period doubling: floor-subtracted delta1(t = 1000), all n1, 100000 vs 50000 periods per seed | change < 2 sigma | 1.286e-03 vs 1.231e-03 (z = +0.68) | pass |
| P8 | period doubling: floor-subtracted delta1(t = 120), all n1, 100000 vs 50000 periods per seed | change < 2 sigma | 2.513e-03 vs 2.661e-03 (z = -1.45) | pass |
| P8 | period doubling: floor-subtracted delta1(t = 1500), all n1, 100000 vs 50000 periods per seed | change < 2 sigma | 6.560e-04 vs 6.101e-04 (z = +0.78) | pass |
| P8 | period doubling: floor-subtracted delta1(t = 300), all n1, 100000 vs 50000 periods per seed | change < 2 sigma | 3.380e-03 vs 3.282e-03 (z = +0.85) | pass |
| P8 | period doubling: floor-subtracted delta1(t = 600), all n1, 100000 vs 50000 periods per seed | change < 2 sigma | 2.467e-03 vs 2.341e-03 (z = +1.12) | pass |
| P9 | B = 0.2675: seed scatter of P(n1, 300) against block errors (seed 1 vs seed 2) | chi^2 in 99.73 % | chi2 = 52.1, dof = 68, interval [38.3, 108.4], abs(z) > 5.10196: 0 | pass |
| P9 | B = 0.2675: seed scatter of floor-subtracted delta1 at t = 120, 300, 600, 1000, 1500 (delta-method errors) | chi^2 in 99.73 % | chi2 = 2.7, dof = 5, interval [0.2, 19.8], abs(z) > 5.10196: 0; z = -0.31, -0.92, -1.03, -0.75, -0.33 | pass |
| P9 | B = 0.275: seed scatter of P(n1, 300) against block errors (seed 1 vs seed 2) | chi^2 in 99.73 % | chi2 = 71.3, dof = 68, interval [38.3, 108.4], abs(z) > 5.10196: 0 | pass |
| P9 | B = 0.275: seed scatter of floor-subtracted delta1 at t = 120, 300, 600, 1000, 1500 (delta-method errors) | chi^2 in 99.73 % | chi2 = 1.9, dof = 5, interval [0.2, 19.8], abs(z) > 5.10196: 0; z = -0.83, -0.20, -1.03, -0.30, -0.17 | pass |
| P10 | B = 0.2675: init independence, empty vs all1, P(n1, 300) (the same two runs as P9; chi^2 instead of T^2, see the docstring) | chi^2 in 99.73 % | chi2 = 52.1, dof = 68, interval [38.3, 108.4], abs(z) > 5.10196: 0 | pass |
| P10 | B = 0.275: init independence, empty vs all1, P(n1, 300) (the same two runs as P9; chi^2 instead of T^2, see the docstring) | chi^2 in 99.73 % | chi2 = 71.3, dof = 68, interval [38.3, 108.4], abs(z) > 5.10196: 0 | pass |
| P11 | Fig. 9 P(n1, t = 10000) vs [YY] (B = 0.2675) | rms <= 0.001, else report | rms 0.00053 | pass |
| P11 | Fig. 9 P(n1, t = 120) vs [YY] (B = 0.2675) | rms <= 0.001, else report | rms 0.00075 | pass |
| P11 | Fig. 9 P(n1, t = 1500) vs [YY] (B = 0.2675) | rms <= 0.001, else report | rms 0.00049 | pass |
| P11 | Fig. 9 P(n1, t = 300) vs [YY] (B = 0.2675) | rms <= 0.001, else report | rms 0.00057 | pass |
| P12 | Fig. 10 rho_30(i, t = 10000), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0165, chi2 = 108.7, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0201, chi2 = 168.0, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | report |
| P12 | Fig. 10 rho_30(i, t = 120), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0183, chi2 = 111.7, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0204, chi2 = 136.8, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | report |
| P12 | Fig. 10 rho_30(i, t = 1500), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0144, chi2 = 94.5, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0192, chi2 = 139.2, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | pass |
| P12 | Fig. 10 rho_30(i, t = 300), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0132, chi2 = 86.1, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0187, chi2 = 154.2, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | pass |
| P12 | Fig. 11 rho_65(i, t = 10000), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0160, chi2 = 82.4, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0221, chi2 = 162.0, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | report |
| P12 | Fig. 11 rho_65(i, t = 120), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0197, chi2 = 120.2, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0258, chi2 = 175.7, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | report |
| P12 | Fig. 11 rho_65(i, t = 1500), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0210, chi2 = 106.5, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0292, chi2 = 187.5, dof = 100, interval [62.8, 147.8], abs(z) > 4: 1; better: n1 - 1 | report |
| P12 | Fig. 11 rho_65(i, t = 300), label read as n1 - 1 / as n1 | report both rms; <= 0.015 for the better pairing (expected n1 - 1) | n1 - 1: rms 0.0255, chi2 = 118.5, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; n1: rms 0.0281, chi2 = 118.0, dof = 100, interval [62.8, 147.8], abs(z) > 4: 0; better: n1 - 1 | report |
| P13 | Fig. 12 peak of delta1 (all), P(n1, inf) from the end of period | time +-40, height +-20 % of [YY], else report | t = 300, height 3.28e-03 +- 9.4e-05 ([YY] 300, 0.00388); rms against the digitised curve 4.44e-04 | pass |
| P13 | Fig. 12 peak of delta1 (all), P(n1, inf) from the static run | time +-40, height +-20 % of [YY], else report | t = 320, height 3.91e-03 +- 7.4e-05 ([YY] 300, 0.00388); rms against the digitised curve 1.68e-04 | pass |
| P13 | Fig. 12 peak of delta1 (n1<50), P(n1, inf) from the end of period | time +-40, height +-20 % of [YY], else report | t = 380, height 1.21e-03 +- 6.8e-05 ([YY] 360, 0.00154); rms against the digitised curve 2.31e-04 | report |
| P13 | Fig. 12 peak of delta1 (n1<50), P(n1, inf) from the static run | time +-40, height +-20 % of [YY], else report | t = 360, height 1.52e-03 +- 6.2e-05 ([YY] 360, 0.00154); rms against the digitised curve 6.14e-05 | pass |
| P13 | Fig. 12 peak of delta1 (n1>50), P(n1, inf) from the end of period | time +-40, height +-20 % of [YY], else report | t = 280, height 2.21e-03 +- 6.7e-05 ([YY] 260, 0.00251); rms against the digitised curve 2.27e-04 | pass |
| P13 | Fig. 12 peak of delta1 (n1>50), P(n1, inf) from the static run | time +-40, height +-20 % of [YY], else report | t = 280, height 2.54e-03 +- 4.0e-05 ([YY] 260, 0.00251); rms against the digitised curve 1.12e-04 | pass |
| P13 | which P(n1, inf) reproduces [YY] Fig. 12 (correction 2026-11-30) | report | end of period: rms 2.3e-04, 2.3e-04, 4.4e-04 (n1<50, n1>50, all); static run: rms 6.1e-05, 1.1e-04, 1.7e-04 (n1<50, n1>50, all); better: static run | report |
| P14 | oscillation of delta1 (n1 < 50), P(n1, inf) from the static run: first maximum (t = 80-200), dip (160-300), main peak (280-460); dip depth by bootstrap | >= 2 significant maxima reproduces [YY]'s oscillatory damping (report) | first maximum 1.15e-03 at t = 140, dip 1.04e-03 at t = 220, main peak 1.52e-03 at t = 360; depth below the first maximum 1.11e-04 +- 5.4e-05 (2.0 sigma; positive in 100.0% of 4000 samples); below the main peak 4.81e-04 +- 5.6e-05; two-maximum structure not significant at 3 sigma | report |
| P15 | time scale of the oscillation against N/0.2 = 500 | report | spacing of the two maxima 220 | report |
| P16 | recovery of delta1 (n1 > 50) for t >= 400: exponential fit (weighted, log), P(n1, inf) from the static run | report rate and fit quality | rate 1.43e-03 +- 1.6e-05 per time unit (1/rate = 701); chi^2 = 59.6 for 54 dof | report |
| P17 | thesis pulse length: [YT] Sec. 4.2.3 says one tenth of a period and t = 0.01 tau; [YY] Sec. IV says 100 of tau = 10 000 | recorded | used [YY]: 100 = 0.01 tau (Part A, open point 2) | report |
| P18 | captions regenerated by fig_pulse.py | identical | identical | pass |
| P18 | no duplicates: no C source, binary or .o, no _v2/_new/(1)/copy/final names | none | none | pass |
| P18 | run-file headers (drive schedule, strobe times, driver, source hash, build) | present | 12 of 12 complete | pass |

40 pass, 0 FAIL, 21 reported / not tested.
