## Notes and design choices (stage 6, 2026-11-28; all approved by the user on 2026-11-28)

- Independent corroboration of B4: a separate reference BKL code, written independently by
  the user during stage 5, gives an rms relative error of 0.0158 on the 729 probabilities at
  N = 6 with 1e7 events; tasep2.c gives 0.0160 at 9.98e6 events (spec Part E: 0.016). Two
  independent implementations agree on the full distribution.
- B4: primary gate = Hotelling T^2 on p(n1,n2) over the 28 reachable cells, one cell dropped
  (sum = 1), p = 27, block vectors from 4096 profile blocks merged by rule v2. The 729-state
  chi^2 uses sigma from 200 equal blocks (t(199), close to Gaussian) and is a diagnostic: the
  configuration probabilities of one run are correlated (a lobe-occupation fluctuation moves
  all high-P states together), so chi^2(728) is not their exact distribution.
- **N = 8 run lengthened after a diagnostic failed: the evidence.** The first N = 8 run
  (1e7 events) gave a 6561-state chi^2/dof = 1.142, outside its diagnostic interval
  [0.948, 1.053] (a diagnostic, not a gate; the gate, T^2 on the 45 p(n1,n2) cells, passed),
  and CP <n1> - <n2> at z = -2.76. Rechecks before changing anything: (i) two independent
  1e8-event seeds gave chi^2/dof = 1.006 and 1.007; (ii) 40 independent seeds of the 1e7-event
  run gave z(<n1> - <n2>) with mean +0.32 and rms 1.05 (unbiased, honest errors). So the
  excess was the correlation of the high-probability states in a short run, not a bias; the
  N = 8 run was then lengthened to 1e8 events (this report: chi^2/dof = 0.994).
- B8: beyond the listed gamma1 = gamma2 = 1 values, the case gamma1 = 1.2, gamma2 = 0.8 (exact
  solver reference) is tested, so that the two hop classes have different rates too. The
  corrected spec (KMC_2SPECIES.md, B8 row) now asks for exactly this: "Run the listed point,
  and a second with gamma1 != gamma2 (e.g. 1.2 and 0.8) so the two hop classes differ too".
- B10: stroboscopic estimator (instantaneous configuration at t_i = i tau/100) against the
  Floquet values of E4; the binned estimator is reported alongside. It agrees with the exact
  curve averaged over each bin, and differs from the point values by up to 0.08 (tau = 120).
- B11 tests the CP STRUCTURE of the drive, not its phase. Exchanging the half-periods
  (s = -1 first) shifts the periodic state by tau/2, P'(t) = P(t + tau/2), and the CP identity
  <n1>(t + tau/2) = <n2>(t) is invariant under that shift, so B11 cannot fail for that fault;
  only B10 sees it (max |z| = 574). A second scratch fault that breaks the CP structure
  (beta2 left at beta0) fails B10 and all four B11 checks. B3 passes in both scratch builds.
  The user's corrected spec states the same (KMC_2SPECIES.md, "Correction (2026-11-29): B10
  and B11 do not have the same reach"): "B11 therefore cannot detect a phase or sign error in
  the drive; it tests the drive's CP structure, not its phase", with the two scratch builds
  "1. half-periods exchanged -> must fail B10, pass B11, pass B3; 2. a fault that breaks the
  CP structure (e.g. beta2 left at beta0, undriven) -> must fail both B10 and B11, and still
  pass B3". The S rows of this report are those two builds.
- B11 at N = 200: tau = 1000 (tau/N = 5, where [YY] find large-scale hysteresis), dbeta = 0.1,
  20000 periods in 100 blocks of 200 periods. A first try with blocks of 20 periods had a lag-1
  correlation of 0.27 between block means, so the blocks were made longer (lag-1 now 0.03).
- B13: two independent sets of 20 seeds; with sigma from 20 blocks the expected chi^2/19 is
  about 19/17 = 1.12, not 1. Set 1 is high but inside the interval, set 2 is close to it.
- B14: the folded p(n1,n2) at N = 100 has ~2500 cells; it is coarse-grained to 10 x 10 cells of
  (max(n1,n2), min(n1,n2)) built from the instantaneous series (200000 points), cells with
  > 0.5 % kept, the rest pooled, one dropped; two-sample Hotelling T^2 with blocks of 10 tau_int.
- Folded histogram: [p(n1,n2) + p(n2,n1)]/2, normalised; the corrected spec (KMC_2SPECIES.md
  Part C) reads "Folded histogram [p(n1,n2) + p(n2,n1)] / 2 -- the average, so it stays
  normalised".
- B18: the compact version '-- Plain Codes/tasep2.c' must reproduce every output section of
  the teaching version exactly (header lines naming the program and the CPU time excepted).

| test | expected | measured +/- error | pass/fail |
|---|---|---|---|
| B1 RNG: mt_test against mt19937ar.out | identical output | K1: 2008 tokens compared, 0 differences -> PASS | pass |
| B2 N=1 article (a1,a2,b1,b2)=(1.0,1.0,0.275,0.275) P0 | P0 = 0.120879 | 0.121021 +/- 0.00032 (z = +0.44) | pass |
| B2 N=1 article (a1,a2,b1,b2)=(1.0,1.0,0.275,0.275) P1 | P1 = 0.43956 | 0.438217 +/- 0.0013 (z = -1.06) | pass |
| B2 N=1 article (a1,a2,b1,b2)=(1.0,1.0,0.275,0.275) P2 | P2 = 0.43956 | 0.440762 +/- 0.0014 (z = +0.89) | pass |
| B2 N=1 article (a1,a2,b1,b2)=(1.0,1.0,0.275,0.275) J1 | J1 = 0.120879 | 0.120787 +/- 0.0004 (z = -0.23) | pass |
| B2 N=1 article (a1,a2,b1,b2)=(1.0,1.0,0.275,0.275) J2 | J2 = 0.120879 | 0.120802 +/- 0.00031 (z = -0.25) | pass |
| B2 N=1 distinct (a1,a2,b1,b2)=(0.7,1.3,0.4,0.9) P0 | P0 = 0.238411 | 0.238321 +/- 0.00028 (z = -0.32) | pass |
| B2 N=1 distinct (a1,a2,b1,b2)=(0.7,1.3,0.4,0.9) P1 | P1 = 0.417219 | 0.419178 +/- 0.00073 (z = +2.67) | pass |
| B2 N=1 distinct (a1,a2,b1,b2)=(0.7,1.3,0.4,0.9) P2 | P2 = 0.344371 | 0.342501 +/- 0.00066 (z = -2.83) | pass |
| B2 N=1 distinct (a1,a2,b1,b2)=(0.7,1.3,0.4,0.9) J1 | J1 = 0.166887 | 0.167402 +/- 0.00039 (z = +1.33) | pass |
| B2 N=1 distinct (a1,a2,b1,b2)=(0.7,1.3,0.4,0.9) J2 | J2 = 0.309934 | 0.309051 +/- 0.00046 (z = -1.93) | pass |
| B3 reference check: TE3 file vs EXACT_2SPECIES D.1 | J, <n1>, rho1 agree to 1e-9 | max dev = 4.7e-10 | pass |
| B3 N=6 T=6.25e+06 (9.98e+06 events) J1_exit | J = 0.148156 | 0.148323 +/- 0.00016 (z = +1.03) | pass |
| B3 N=6 T=6.25e+06 (9.98e+06 events) J2_exit | J = 0.148156 | 0.148164 +/- 0.00016 (z = +0.05) | pass |
| B3 N=6 T=6.25e+06 (9.98e+06 events) <n1> | <n1> = 2.40143 | 2.40263 +/- 0.0056 (z = +0.21) | pass |
| B3 N=6 T=6.25e+06 (9.98e+06 events) rho1(i), rho2(i) (p = 12) | T^2: F(12,4084) in two-sided 99.73 %; none > 5.1 sigma | F = 0.374 in [0.196, 2.680]? p = 0.973; abs(z)>5.1: 0; diag chi2/dof = 0.05 (diagnostic) | pass |
| B3 N=6 T=6.25e+07 (9.98e+07 events) J1_exit | J = 0.148156 | 0.148104 +/- 5e-05 (z = -1.06) | pass |
| B3 N=6 T=6.25e+07 (9.98e+07 events) J2_exit | J = 0.148156 | 0.148174 +/- 4.9e-05 (z = +0.36) | pass |
| B3 N=6 T=6.25e+07 (9.98e+07 events) <n1> | <n1> = 2.40143 | 2.40005 +/- 0.0015 (z = -0.91) | pass |
| B3 N=6 T=6.25e+07 (9.98e+07 events) rho1(i), rho2(i) (p = 12) | T^2: F(12,4084) in two-sided 99.73 %; none > 5.1 sigma | F = 1.823 in [0.196, 2.680]? p = 0.039; abs(z)>5.1: 0; diag chi2/dof = 1.14 (diagnostic) | pass |
| B3 N=8 T=5e+07 (1.02e+08 events) J1_exit | J = 0.151081 | 0.151091 +/- 6.7e-05 (z = +0.15) | pass |
| B3 N=8 T=5e+07 (1.02e+08 events) J2_exit | J = 0.151081 | 0.15108 +/- 6e-05 (z = -0.01) | pass |
| B3 N=8 T=5e+07 (1.02e+08 events) <n1> | <n1> = 3.1145 | 3.11661 +/- 0.0028 (z = +0.74) | pass |
| B3 N=8 T=5e+07 (1.02e+08 events) rho1(i), rho2(i) (p = 16) | T^2: F(16,4080) in two-sided 99.73 %; none > 5.1 sigma | F = 1.451 in [0.258, 2.404]? p = 0.109; abs(z)>5.1: 0; diag chi2/dof = 0.39 (diagnostic) | pass |
| B4 N=6 9.98e+06 events: p(n1,n2), 28 reachable cells, T^2 with p = 27 (sum = 1) | T^2: F(27,4069) in two-sided 99.73 %; none > 4 sigma | F = 0.946 in [0.375, 2.023]? p = 0.544; abs(z)>4: 0; diag chi2/dof = 0.60 (diagnostic) | pass |
| B4 N=6 9.98e+06 events: all 729 P(c), chi2 dof = 728 (diagnostic; also 4 sigma count vs exp. 0.046) | chi2/dof in [0.850, 1.165], none > 4 sigma | chi2/dof = 629.0/728 = 0.864; abs(z)>3: 0 (exp. 1.97); abs(z)>4: 0; max abs(z) = 2.94; abs(z)>4 expected 0.046; rms rel. err = 0.0160, max = 0.0618 | reported (diagnostic, inside interval) |
| B4 N=6 9.98e+07 events: p(n1,n2), 28 reachable cells, T^2 with p = 27 (sum = 1) | T^2: F(27,4069) in two-sided 99.73 %; none > 4 sigma | F = 0.677 in [0.375, 2.023]? p = 0.894; abs(z)>4: 0; diag chi2/dof = 0.95 (diagnostic) | pass |
| B4 N=6 9.98e+07 events: all 729 P(c), chi2 dof = 728 (diagnostic; also 4 sigma count vs exp. 0.046) | chi2/dof in [0.850, 1.165], none > 4 sigma | chi2/dof = 795.2/728 = 1.092; abs(z)>3: 3 (exp. 1.97); abs(z)>4: 0; max abs(z) = 3.20; abs(z)>4 expected 0.046; rms rel. err = 0.0054, max = 0.0226 | reported (diagnostic, inside interval) |
| B4 N=8: p(n1,n2), 45 reachable cells, T^2 with p = 44 | T^2: F(44,4052) in two-sided 99.73 %; none > 4 sigma | F = 1.041 in [0.478, 1.769]? p = 0.398; abs(z)>4: 0; diag chi2/dof = 1.33 (diagnostic) | pass |
| B4 N=8: all 6561 P(c), chi2 dof = 6560 (diagnostic) | chi2/dof in [0.948, 1.053], none > 4 sigma | chi2/dof = 6520.4/6560 = 0.994; abs(z)>3: 14 (exp. 17.71); abs(z)>4: 0; max abs(z) = 3.84 | reported (diagnostic, inside interval) |
| B5 asymmetric N=4 J1_exit | 0.136228 | 0.136512 +/- 0.00013 (z = +2.26) | pass |
| B5 asymmetric N=4 J2_exit | 0.0920676 | 0.0921656 +/- 0.00013 (z = +0.73) | pass |
| B5 asymmetric N=4 n1_mean | 2.81436 | 2.81493 +/- 0.0023 (z = +0.25) | pass |
| B5 asymmetric N=4 n2_mean | 0.676526 | 0.676266 +/- 0.002 (z = -0.13) | pass |
| B5 asymmetric N=6 J1_exit | 0.140748 | 0.1407 +/- 0.00011 (z = -0.43) | pass |
| B5 asymmetric N=6 J2_exit | 0.0876618 | 0.0873116 +/- 0.00015 (z = -2.29) | pass |
| B5 asymmetric N=6 n1_mean | 4.3858 | 4.39185 +/- 0.0041 (z = +1.46) | pass |
| B5 asymmetric N=6 n2_mean | 0.834395 | 0.829713 +/- 0.0027 (z = -1.75) | pass |
| B5 asymmetric N=8 J1_exit | 0.142701 | 0.142712 +/- 0.0001 (z = +0.11) | pass |
| B5 asymmetric N=8 J2_exit | 0.0851231 | 0.0852086 +/- 0.0001 (z = +0.83) | pass |
| B5 asymmetric N=8 n1_mean | 5.99918 | 5.99791 +/- 0.0027 (z = -0.46) | pass |
| B5 asymmetric N=8 n2_mean | 0.984626 | 0.985952 +/- 0.0021 (z = +0.63) | pass |
| B6 beta=1 N=2 J1_exit | (N+1)/(2(2N+1)) = 0.3 | 0.300095 +/- 0.00032 (z = +0.30) | pass |
| B6 beta=1 N=2 J2_exit | (N+1)/(2(2N+1)) = 0.3 | 0.300119 +/- 0.00026 (z = +0.46) | pass |
| B6 beta=1 N=4 J1_exit | (N+1)/(2(2N+1)) = 0.277778 | 0.277793 +/- 0.00018 (z = +0.08) | pass |
| B6 beta=1 N=4 J2_exit | (N+1)/(2(2N+1)) = 0.277778 | 0.277616 +/- 0.00017 (z = -0.94) | pass |
| B6 beta=1 N=6 J1_exit | (N+1)/(2(2N+1)) = 0.269231 | 0.269145 +/- 0.00015 (z = -0.56) | pass |
| B6 beta=1 N=6 J2_exit | (N+1)/(2(2N+1)) = 0.269231 | 0.26906 +/- 0.00015 (z = -1.15) | pass |
| B6 beta=1 N=8 J1_exit | (N+1)/(2(2N+1)) = 0.264706 | 0.26483 +/- 0.00016 (z = +0.80) | pass |
| B6 beta=1 N=8 J2_exit | (N+1)/(2(2N+1)) = 0.264706 | 0.26424 +/- 0.00019 (z = -2.44) | pass |
| B7 alpha2=0 N=4 J1 vs D.3 | J = 0.201296 | 0.201457 +/- 0.00014 (z = +1.12) | pass |
| B7 alpha2=0 N=4: species 2 never appears | <n2> = 0, J2 = 0 exactly | <n2> = 0.0, J2_entry = 0.0, J2_exit = 0.0 | pass |
| B7 alpha2=0 N=6 J1 vs D.3 | J = 0.200102 | 0.199922 +/- 0.00013 (z = -1.36) | pass |
| B7 alpha2=0 N=6: species 2 never appears | <n2> = 0, J2 = 0 exactly | <n2> = 0.0, J2_entry = 0.0, J2_exit = 0.0 | pass |
| B7 alpha2=0 N=8 J1 vs D.3 | J = 0.199689 | 0.199839 +/- 0.00014 (z = +1.10) | pass |
| B7 alpha2=0 N=8: species 2 never appears | <n2> = 0, J2 = 0 exactly | <n2> = 0.0, J2_entry = 0.0, J2_exit = 0.0 | pass |
| B7 alpha2=0 N=100 J1 vs Derrida (tasep1_exact) | J = 0.199375 | 0.200069 +/- 0.00025 (z = +2.83) | pass |
| B7 alpha2=0 N=100: species 2 never appears | <n2> = 0, J2 = 0 exactly | <n2> = 0.0, J2_entry = 0.0, J2_exit = 0.0 | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) J1_exit | 0.177684 | 0.177649 +/- 7.9e-05 (z = -0.43) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) J2_exit | 0.161695 | 0.161611 +/- 0.00013 (z = -0.66) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) n1_mean | 3.04097 | 3.04264 +/- 0.0025 (z = +0.66) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) n2_mean | 1.98696 | 1.98711 +/- 0.0019 (z = +0.08) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) rho1, rho2 (p = 12) | T^2: F(12,4084) in two-sided 99.73 %; none > 5.1 sigma | F = 0.427 in [0.196, 2.680]? p = 0.954; abs(z)>5.1: 0; diag chi2/dof = 0.31 (diagnostic) | pass |
| B8 N=4 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) J1_exit | 0.182824 | 0.18284 +/- 9e-05 (z = +0.18) | pass |
| B8 N=4 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) J2_exit | 0.171248 | 0.171241 +/- 0.0001 (z = -0.07) | pass |
| B8 N=4 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) rho1, rho2 (p = 8) | T^2: F(8,4088) in two-sided 99.73 %; none > 5.1 sigma | F = 2.473 in [0.116, 3.178]? p = 0.011; abs(z)>5.1: 0; diag chi2/dof = 2.08 (diagnostic) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.2,0.8) J1_exit | 0.183213 | 0.183083 +/- 9e-05 (z = -1.44) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.2,0.8) J2_exit | 0.15503 | 0.155022 +/- 0.00011 (z = -0.07) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.2,0.8) n1_mean | 3.08117 | 3.08216 +/- 0.0031 (z = +0.32) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.2,0.8) n2_mean | 1.94939 | 1.94674 +/- 0.0025 (z = -1.08) | pass |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.2,0.8) rho1, rho2 (p = 12) | T^2: F(12,4084) in two-sided 99.73 %; none > 5.1 sigma | F = 1.223 in [0.196, 2.680]? p = 0.260; abs(z)>5.1: 0; diag chi2/dof = 0.87 (diagnostic) | pass |
| B9 B3_N6: J1_entry - J1_exit | 0 = 0 | 3.2e-07 +/- 5.3e-06 (z = +0.06) | pass |
| B9 B3_N6: J2_entry - J2_exit | 0 = 0 | -3.2e-07 +/- 5.2e-06 (z = -0.06) | pass |
| B9 B3_N6: CP J1 - J2 | 0 = 0 | 0.00015936 +/- 0.00028 (z = +0.57) | pass |
| B9 B3_N6: CP <n1> - <n2> | 0 = 0 | 0.00206377 +/- 0.011 (z = +0.18) | pass |
| B9 B3_N6: CP rho2(i) - rho1(N+1-i) (p = 6) | T^2: F(6,4090) in two-sided 99.73 %; none > 5.1 sigma | F = 0.252 in [0.071, 3.631]? p = 0.959; abs(z)>5.1: 0; diag chi2/dof = 0.08 (diagnostic) | pass |
| B9 B4_N6_long: J1_entry - J1_exit | 0 = 0 | -3.2e-08 +/- 5.9e-07 (z = -0.05) | pass |
| B9 B4_N6_long: J2_entry - J2_exit | 0 = 0 | 1.6e-08 +/- 5.3e-07 (z = +0.03) | pass |
| B9 B4_N6_long: CP J1 - J2 | 0 = 0 | -7.0016e-05 +/- 8.1e-05 (z = -0.87) | pass |
| B9 B4_N6_long: CP <n1> - <n2> | 0 = 0 | -0.00318098 +/- 0.003 (z = -1.05) | pass |
| B9 B4_N6_long: CP rho2(i) - rho1(N+1-i) (p = 6) | T^2: F(6,4090) in two-sided 99.73 %; none > 5.1 sigma | F = 2.512 in [0.071, 3.631]? p = 0.020; abs(z)>5.1: 0; diag chi2/dof = 2.04 (diagnostic) | pass |
| B9 B3_N8: J1_entry - J1_exit | 0 = 0 | -1e-07 +/- 9.1e-07 (z = -0.11) | pass |
| B9 B3_N8: J2_entry - J2_exit | 0 = 0 | 6e-08 +/- 8.4e-07 (z = +0.07) | pass |
| B9 B3_N8: CP J1 - J2 | 0 = 0 | 1.078e-05 +/- 0.00011 (z = +0.10) | pass |
| B9 B3_N8: CP <n1> - <n2> | 0 = 0 | 0.00186659 +/- 0.0057 (z = +0.33) | pass |
| B9 B3_N8: CP rho2(i) - rho1(N+1-i) (p = 8) | T^2: F(8,4088) in two-sided 99.73 %; none > 5.1 sigma | F = 1.216 in [0.116, 3.178]? p = 0.285; abs(z)>5.1: 0; diag chi2/dof = 0.30 (diagnostic) | pass |
| B9 B8_N6: J1_entry - J1_exit | 0 = 0 | -1.38778e-18 +/- 1.2e-06 (z = -0.00) | pass |
| B9 B8_N6: J2_entry - J2_exit | 0 = 0 | -4e-07 +/- 1.2e-06 (z = -0.33) | pass |
| B9 B8_N6_gamma: J1_entry - J1_exit | 0 = 0 | -6e-07 +/- 1.5e-06 (z = -0.40) | pass |
| B9 B8_N6_gamma: J2_entry - J2_exit | 0 = 0 | 6e-07 +/- 1.6e-06 (z = +0.38) | pass |
| B10 N=6 tau=10 (200000 periods): <n1>(t_0) stroboscopic | <n1> = 2.23474 | 2.23466 +/- 0.0094 (z = -0.01) | pass |
| B10 N=6 tau=10 (200000 periods): <n1>(t_25) stroboscopic | <n1> = 2.40049 | 2.40027 +/- 0.0094 (z = -0.02) | pass |
| B10 N=6 tau=10 (200000 periods): <n1>(t_50) stroboscopic | <n1> = 2.58051 | 2.58001 +/- 0.0096 (z = -0.05) | pass |
| B10 N=6 tau=10 (200000 periods): <n1>(t_75) stroboscopic | <n1> = 2.40865 | 2.40892 +/- 0.0095 (z = +0.03) | pass |
| B10 N=6 tau=10 (200000 periods): spread Delta-bar stroboscopic | Delta-bar = 2.44199 | 2.44369 +/- 0.0027 (z = +0.64) | pass |
| B10 N=6 tau=10 (200000 periods): whole <n1>(t_i) curve, 100 points, T^2 (diagnostic) | F(100, B-100) in two-sided 99.73 % | F = 1.300 in [0.596, 1.598]? p = 0.048; max abs(z) = 0.20 | reported (diagnostic, inside interval) |
| B10 N=6 tau=10 (200000 periods): binned vs stroboscopic estimator (size of the smoothing) | reported; binned should match the bin-averaged exact curve | max_i abs(bin - strobe) = 0.0041 (exact: 0.0037); binned vs bin-averaged exact: diag chi2/100 = 0.01, vs point exact: 0.13; spread binned - strobe = -8.64e-06 | reported |
| B10 N=6 tau=30 (200000 periods): <n1>(t_0) stroboscopic | <n1> = 1.87747 | 1.88169 +/- 0.0052 (z = +0.82) | pass |
| B10 N=6 tau=30 (200000 periods): <n1>(t_25) stroboscopic | <n1> = 2.47178 | 2.47618 +/- 0.0055 (z = +0.80) | pass |
| B10 N=6 tau=30 (200000 periods): <n1>(t_50) stroboscopic | <n1> = 2.9656 | 2.96692 +/- 0.0059 (z = +0.22) | pass |
| B10 N=6 tau=30 (200000 periods): <n1>(t_75) stroboscopic | <n1> = 2.34273 | 2.34515 +/- 0.0057 (z = +0.42) | pass |
| B10 N=6 tau=30 (200000 periods): spread Delta-bar stroboscopic | Delta-bar = 2.42282 | 2.42511 +/- 0.0017 (z = +1.38) | pass |
| B10 N=6 tau=30 (200000 periods): whole <n1>(t_i) curve, 100 points, T^2 (diagnostic) | F(100, B-100) in two-sided 99.73 % | F = 0.921 in [0.596, 1.598]? p = 0.681; max abs(z) = 1.34 | reported (diagnostic, inside interval) |
| B10 N=6 tau=30 (200000 periods): binned vs stroboscopic estimator (size of the smoothing) | reported; binned should match the bin-averaged exact curve | max_i abs(bin - strobe) = 0.0137 (exact: 0.0135); binned vs bin-averaged exact: diag chi2/100 = 0.51, vs point exact: 4.78; spread binned - strobe = -1.57e-06 | reported |
| B10 N=6 tau=60 (100000 periods): <n1>(t_0) stroboscopic | <n1> = 1.44898 | 1.44691 +/- 0.0047 (z = -0.44) | pass |
| B10 N=6 tau=60 (100000 periods): <n1>(t_25) stroboscopic | <n1> = 2.65818 | 2.66045 +/- 0.0056 (z = +0.40) | pass |
| B10 N=6 tau=60 (100000 periods): <n1>(t_50) stroboscopic | <n1> = 3.4646 | 3.46471 +/- 0.006 (z = +0.02) | pass |
| B10 N=6 tau=60 (100000 periods): <n1>(t_75) stroboscopic | <n1> = 2.14857 | 2.14615 +/- 0.0055 (z = -0.44) | pass |
| B10 N=6 tau=60 (100000 periods): spread Delta-bar stroboscopic | Delta-bar = 2.35158 | 2.35138 +/- 0.0018 (z = -0.11) | pass |
| B10 N=6 tau=60 (100000 periods): whole <n1>(t_i) curve, 100 points, T^2 (diagnostic) | F(100, B-100) in two-sided 99.73 % | F = 1.194 in [0.596, 1.598]? p = 0.130; max abs(z) = 1.84 | reported (diagnostic, inside interval) |
| B10 N=6 tau=60 (100000 periods): binned vs stroboscopic estimator (size of the smoothing) | reported; binned should match the bin-averaged exact curve | max_i abs(bin - strobe) = 0.0322 (exact: 0.0321); binned vs bin-averaged exact: diag chi2/100 = 0.40, vs point exact: 17.60; spread binned - strobe = +1.35e-04 | reported |
| B10 N=6 tau=120 (50000 periods): <n1>(t_0) stroboscopic | <n1> = 1.01093 | 1.01086 +/- 0.0052 (z = -0.01) | pass |
| B10 N=6 tau=120 (50000 periods): <n1>(t_25) stroboscopic | <n1> = 3.25725 | 3.25114 +/- 0.0081 (z = -0.75) | pass |
| B10 N=6 tau=120 (50000 periods): <n1>(t_50) stroboscopic | <n1> = 4.11353 | 4.11556 +/- 0.007 (z = +0.29) | pass |
| B10 N=6 tau=120 (50000 periods): <n1>(t_75) stroboscopic | <n1> = 1.59161 | 1.58666 +/- 0.0066 (z = -0.75) | pass |
| B10 N=6 tau=120 (50000 periods): spread Delta-bar stroboscopic | Delta-bar = 2.19117 | 2.19011 +/- 0.0023 (z = -0.45) | pass |
| B10 N=6 tau=120 (50000 periods): whole <n1>(t_i) curve, 100 points, T^2 (diagnostic) | F(100, B-100) in two-sided 99.73 % | F = 1.031 in [0.596, 1.598]? p = 0.415; max abs(z) = 2.01 | reported (diagnostic, inside interval) |
| B10 N=6 tau=120 (50000 periods): binned vs stroboscopic estimator (size of the smoothing) | reported; binned should match the bin-averaged exact curve | max_i abs(bin - strobe) = 0.0828 (exact: 0.0837); binned vs bin-averaged exact: diag chi2/100 = 0.45, vs point exact: 27.72; spread binned - strobe = +2.34e-04 | reported |
| B11 CP identity N=6 tau=10: n1(t+tau/2) - n2(t), 50 points | T^2: F(50,350) in two-sided 99.73 %; none > 4 sigma | F = 1.091 in [0.489, 1.799]? p = 0.321; abs(z)>4: 0; diag chi2/dof = 0.02 (diagnostic); max lag-1 of block means = 0.041 (3/sqrt(B) = 0.150) | pass |
| B11 CP identity N=6 tau=30: n1(t+tau/2) - n2(t), 50 points | T^2: F(50,350) in two-sided 99.73 %; none > 4 sigma | F = 1.061 in [0.489, 1.799]? p = 0.371; abs(z)>4: 0; diag chi2/dof = 0.50 (diagnostic); max lag-1 of block means = 0.079 (3/sqrt(B) = 0.150) | pass |
| B11 CP identity N=6 tau=60: n1(t+tau/2) - n2(t), 50 points | T^2: F(50,350) in two-sided 99.73 %; none > 4 sigma | F = 0.950 in [0.489, 1.799]? p = 0.573; abs(z)>4: 0; diag chi2/dof = 0.10 (diagnostic); max lag-1 of block means = 0.048 (3/sqrt(B) = 0.150) | pass |
| B11 CP identity N=6 tau=120: n1(t+tau/2) - n2(t), 50 points | T^2: F(50,350) in two-sided 99.73 %; none > 4 sigma | F = 1.063 in [0.489, 1.799]? p = 0.367; abs(z)>4: 0; diag chi2/dof = 0.68 (diagnostic); max lag-1 of block means = 0.067 (3/sqrt(B) = 0.150) | pass |
| B11 CP identity N=200 tau=1000 dbeta=0.1 (20000 periods, 100 blocks of 200) | T^2: F(50,50) in two-sided 99.73 %; none > 4 sigma | F = 0.784 in [0.421, 2.377]? p = 0.804; abs(z)>4: 0; diag chi2/dof = 1.03 (diagnostic); max lag-1 of block means = 0.028 (3/sqrt(B) = 0.300) | pass |
| B11 N=200 ergodicity: time-averaged <n1> - <n2> | 0 = 0 | -1.24449 +/- 1.3 (z = -0.94) | pass |
| B11 N=200 ergodicity: sum abs(p - p_folded) (unfolded vs folded histogram) | small (both lobes visited) | 0.038 (0 = symmetric, 1 = one lobe only) | reported |
| B12 slope of rms error vs run length: J1 (constant rates, N=6) | -0.5 | -0.532 +/- 0.043 (z = -0.73); rms = 0.0037, 0.0025, 0.0016, 0.00072, 0.00032 | pass |
| B12 slope of rms error vs run length: <n1>(t_i) (drive tau=30, rms over 100 phases) | -0.5 | -0.443 +/- 0.043 (z = +1.32); rms = 0.062, 0.039, 0.019, 0.017, 0.0073 | pass |
| B13 N=100 beta=0.275 J1_exit: scatter of 20 seeds (set 1) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 37.0/19 = 1.95; mean = 0.1605 +/- 0.00023; std/mean quoted = 1.30 | pass |
| B13 N=100 beta=0.275 J2_exit: scatter of 20 seeds (set 1) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 34.9/19 = 1.84; mean = 0.16163 +/- 0.00023; std/mean quoted = 1.27 | pass |
| B13 N=100 beta=0.275 n1_mean: scatter of 20 seeds (set 1) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 31.2/19 = 1.64; mean = 31.024 +/- 0.13; std/mean quoted = 1.22 | pass |
| B13 N=100 beta=0.275 n2_mean: scatter of 20 seeds (set 1) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 40.8/19 = 2.15; mean = 31.61 +/- 0.13; std/mean quoted = 1.36 | pass |
| B13 N=100 beta=0.275 n1_minus_n2: scatter of 20 seeds (set 1) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 36.7/19 = 1.93; mean = -0.58602 +/- 0.25; std/mean quoted = 1.30 | pass |
| B13 N=100 CP: <n1> - <n2>, mean of 20 seeds (set 1) | 0 = 0 | -0.586018 +/- 0.25 (z = -2.36) | pass |
| B13 N=100 beta=0.275 J1_exit: scatter of 20 seeds (set 2) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 25.3/19 = 1.33; mean = 0.16111 +/- 0.00022; std/mean quoted = 1.05 | pass |
| B13 N=100 beta=0.275 J2_exit: scatter of 20 seeds (set 2) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 25.6/19 = 1.34; mean = 0.16096 +/- 0.00021; std/mean quoted = 1.09 | pass |
| B13 N=100 beta=0.275 n1_mean: scatter of 20 seeds (set 2) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 25.8/19 = 1.36; mean = 31.342 +/- 0.12; std/mean quoted = 1.12 | pass |
| B13 N=100 beta=0.275 n2_mean: scatter of 20 seeds (set 2) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 27.7/19 = 1.46; mean = 31.269 +/- 0.12; std/mean quoted = 1.09 | pass |
| B13 N=100 beta=0.275 n1_minus_n2: scatter of 20 seeds (set 2) vs quoted errors (T = 1e7) | chi2/19 in [0.30, 2.26] | chi2/dof = 27.6/19 = 1.45; mean = 0.083206 +/- 0.23; std/mean quoted = 1.11 | pass |
| B13 N=100 CP: <n1> - <n2>, mean of 20 seeds (set 2) | 0 = 0 | 0.0832062 +/- 0.23 (z = +0.37) | pass |
| B13 plateau J1_exit: block error vs number of blocks (2560 re-binned) | plateau (no criterion) | B10:0.00094 B20:0.0012 B40:0.001 B80:0.0011 B160:0.0011 B320:0.0011 B640:0.00096 B1280:0.00077 | reported |
| B13 plateau n1_mean: block error vs number of blocks (2560 re-binned) | plateau (no criterion) | B10:0.49 B20:0.6 B40:0.54 B80:0.59 B160:0.62 B320:0.59 B640:0.52 B1280:0.42 | reported |
| B13 n1_mean: block error (B=20) vs sqrt(2 tau_int Var/T) | ratio 1 within 3 x 0.16 | tau_int = 5842, ratio = 0.91 | pass |
| B13 n1+n2: block error (B=20) vs sqrt(2 tau_int Var/T) | ratio 1 within 3 x 0.16 | tau_int = 1324, ratio = 0.92 | pass |
| B13 warm-up: J1_exit with t_warm = 2e5 minus t_warm = 1e5 | 0 = 0 | -0.0013938 +/- 0.0016 (z = -0.87) | pass |
| B13 warm-up: n1_mean with t_warm = 2e5 minus t_warm = 1e5 | 0 = 0 | -0.261784 +/- 0.9 (z = -0.29) | pass |
| B14 N=100 folded p(n1,n2) (10x10 cells, 17 kept + rest): empty vs all1 | two-sample T^2: F(17,299) in two-sided 99.73 % | F = 0.453 in [0.267, 2.444]? p = 0.971; B = 155 / 162, tau_int(n1-n2) = 6419 / 6139 | pass |
| B14 N=100 folded p(n1,n2) (10x10 cells, 17 kept + rest): empty vs all2 | two-sample T^2: F(17,317) in two-sided 99.73 % | F = 0.422 in [0.268, 2.439]? p = 0.980; B = 155 / 180, tau_int(n1-n2) = 6419 / 5542 | pass |
| B14 N=100 init empty: <n1> - <n2> (unfolded, T = 1e7) | 0 = 0 | -1.01027 +/- 1.4 (z = -0.71) | pass |
| B14 N=100 init all1: <n1> - <n2> (unfolded, T = 1e7) | 0 = 0 | 1.21996 +/- 1 (z = +1.18) | pass |
| B14 N=100 init all2: <n1> - <n2> (unfolded, T = 1e7) | 0 = 0 | -0.827703 +/- 1 (z = -0.80) | pass |
| B15_naive_N6 naive J1_exit vs exact | 0.148156 | 0.148334 +/- 0.00015 (z = +1.15) | pass |
| B15_naive_N6 J1_exit: naive - bkl | 0 = 0 | 1.088e-05 +/- 0.00022 (z = +0.05) | pass |
| B15_naive_N6 naive J2_exit vs exact | 0.148156 | 0.148056 +/- 0.00013 (z = -0.79) | pass |
| B15_naive_N6 J2_exit: naive - bkl | 0 = 0 | -0.00010768 +/- 0.00021 (z = -0.52) | pass |
| B15_naive_N6 naive rho1, rho2 vs exact (p = 12) | T^2: F(12,4084) in two-sided 99.73 %; none > 5.1 sigma | F = 0.690 in [0.196, 2.680]? p = 0.763; abs(z)>5.1: 0; diag chi2/dof = 1.05 (diagnostic) | pass |
| B15_naive_N6 cost (recorded, no criterion) | - | naive: 5.63e+07 attempts, 4.63e+07 rejected (82.3%), 6.04 s; bkl: 9.98e+06 events, 1.06 s (same T) | reported |
| B15_naive_B8 naive J1_exit vs exact | 0.177684 | 0.177566 +/- 8.6e-05 (z = -1.36) | pass |
| B15_naive_B8 J1_exit: naive - bkl | 0 = 0 | -8.34e-05 +/- 0.00012 (z = -0.71) | pass |
| B15_naive_B8 naive J2_exit vs exact | 0.161695 | 0.161531 +/- 0.00014 (z = -1.20) | pass |
| B15_naive_B8 J2_exit: naive - bkl | 0 = 0 | -8.02e-05 +/- 0.00019 (z = -0.43) | pass |
| B15_naive_B8 naive rho1, rho2 vs exact (p = 12) | T^2: F(12,4084) in two-sided 99.73 %; none > 5.1 sigma | F = 1.773 in [0.196, 2.680]? p = 0.047; abs(z)>5.1: 0; diag chi2/dof = 1.02 (diagnostic) | pass |
| B15_naive_B8 cost (recorded, no criterion) | - | naive: 5.85e+07 attempts, 4.99e+07 rejected (85.4%), 6.04 s; bkl: 8.57e+06 events, 0.869 s (same T) | reported |
| B16 steady N=8: --cond vs plain, same seed (J, rho, p, folded, blocks) | bit-identical text | identical = True | pass |
| B16 steady N=8: --pblocks vs plain, same seed (J, rho, p, folded, blocks) | bit-identical text | identical = True | pass |
| B16 steady N=8: --config vs plain, same seed (J, rho, p, folded, blocks) | bit-identical text | identical = True | pass |
| B16 steady N=8: --series vs plain, same seed (J, rho, p, folded, blocks) | bit-identical text | identical = True | pass |
| B16 steady N=8: --all vs plain, same seed (J, rho, p, folded, blocks) | bit-identical text | identical = True | pass |
| B16 driven N=6 tau=30: cond vs plain, same seed (+ phase sections) | bit-identical text | identical = True | pass |
| B16 driven N=6 tau=30: pblocks vs plain, same seed (+ phase sections) | bit-identical text | identical = True | pass |
| B16 driven N=6 tau=30: all vs plain, same seed (+ phase sections) | bit-identical text | identical = True | pass |
| B17 reproducibility rep: same seed twice, all sections but CPU time | bit-identical text | identical = True | pass |
| B17 reproducibility drep: same seed twice, all sections but CPU time | bit-identical text | identical = True | pass |
| S[swap] scratch build, half-periods exchanged (s = -1 first): B3 / B10 / B11 | B3 pass; B10 FAIL; B11 pass (time shift keeps CP) | B3: 2/2 pass; B10: 15/20 FAIL (max abs(z) = 573.5); B11: 0/4 FAIL | reported (sensitivity demonstrated) |
| S[b2fixed] scratch build, beta2 not driven (beta2 = beta0 always): B3 / B10 / B11 | B3 pass; B10 FAIL; B11 FAIL | B3: 2/2 pass; B10: 16/20 FAIL (max abs(z) = 111.9); B11: 4/4 FAIL | reported (sensitivity demonstrated) |
| B18 compact vs teaching version, 6 cases (all options, drive, naive, N = 1, alpha2 = 0) | identical output except CPU time | differing cases: none | pass |

T^2 tests: block-length rule v2 (slow observables n1 - n2 and n1 + n2)

| test | mode | tau_int +/- rel. err. | L | L/tau_int | B | r1 | notes |
|---|---|---|---|---|---|---|---|
| B3 N=6 T=6.25e+06 (9.98e+06 events) rho1(i), rho2(i) (p = 12) | AUTO | 32.81 +/- 7% | 1526 | 46.5 | 4096 | +0.018 (exp. +0.012) |  |
| B3 N=6 T=6.25e+07 (9.98e+07 events) rho1(i), rho2(i) (p = 12) | AUTO | 29.99 +/- 6% | 1.526e+04 | 509 | 4096 | -0.017 (exp. +0.001) |  |
| B3 N=8 T=5e+07 (1.02e+08 events) rho1(i), rho2(i) (p = 16) | AUTO | 49.21 +/- 6% | 1.221e+04 | 248 | 4096 | +0.017 (exp. +0.002) |  |
| B4 N=6 9.98e+06 events: p(n1,n2), 28 reachable cells, T^2 with p = 27 (sum = 1) | AUTO | 32.81 +/- 7% | 1526 | 46.5 | 4096 | +0.018 (exp. +0.012) |  |
| B4 N=6 9.98e+07 events: p(n1,n2), 28 reachable cells, T^2 with p = 27 (sum = 1) | AUTO | 29.99 +/- 6% | 1.526e+04 | 509 | 4096 | -0.017 (exp. +0.001) |  |
| B4 N=8: p(n1,n2), 45 reachable cells, T^2 with p = 44 | AUTO | 49.21 +/- 6% | 1.221e+04 | 248 | 4096 | +0.017 (exp. +0.002) |  |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) rho1, rho2 (p = 12) | AUTO | 10.41 +/- 7% | 1221 | 117 | 4096 | -0.010 (exp. +0.005) |  |
| B8 N=4 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.0,1.0) rho1, rho2 (p = 8) | AUTO | 6.197 +/- 6% | 1221 | 197 | 4096 | -0.015 (exp. +0.003) |  |
| B8 N=6 (a1,a2,b1,b2,d,g1,g2)=(0.7,1.3,0.4,0.9,0.6,1.2,0.8) rho1, rho2 (p = 12) | AUTO | 11.67 +/- 7% | 1221 | 105 | 4096 | +0.020 (exp. +0.005) |  |
| B9 B3_N6: CP rho2(i) - rho1(N+1-i) (p = 6) | AUTO | 32.81 +/- 7% | 1526 | 46.5 | 4096 | +0.018 (exp. +0.012) |  |
| B9 B4_N6_long: CP rho2(i) - rho1(N+1-i) (p = 6) | AUTO | 29.99 +/- 6% | 1.526e+04 | 509 | 4096 | -0.017 (exp. +0.001) |  |
| B9 B3_N8: CP rho2(i) - rho1(N+1-i) (p = 8) | AUTO | 49.21 +/- 6% | 1.221e+04 | 248 | 4096 | +0.017 (exp. +0.002) |  |
| B15_naive_N6 naive rho1, rho2 vs exact (p = 12) | AUTO | 31.58 +/- 7% | 1526 | 48.3 | 4096 | +0.001 (exp. +0.011) |  |
| B15_naive_B8 naive rho1, rho2 vs exact (p = 12) | AUTO | 10.77 +/- 7% | 1221 | 113 | 4096 | +0.008 (exp. +0.005) |  |

157 pass, 18 reported; wall time 279 s for 307 fresh runs (0 outputs reused with --reuse)
Runtime reference: a fresh full run (no --reuse) does 295 runs in 550 s wall (B18 adds 12 runs of < 1 s), 991 s CPU, on 2 workers of a 4-core cloud container (2026-11-28); about 1.2-1.5e7 BKL events per CPU second.
