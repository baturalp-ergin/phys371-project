# Test report, stage 8 (two species, large N)

Written by test_largeN.py (largeN.py 1.3); last update 2026-11-29 22:54 UTC; tasep2.c SHA-256 209792e8a6f74c5e8e22c076426ac695d325180f9e6604e41bfbb869e143bcdb.

## Readings of the published figures (written before any comparison; never adjusted)

Source of each number: the crop in `Ref Figures/` (rendered with PyMuPDF at 3x from the PDF in
`Phys 371 Proje/`), or the vector read-out of `digitize_ref_figs.py`. Uncertainty = half the
drawn line or marker band plus the spread between curves that cannot be told apart.

**[YY] Figs. 1-2 (`digitize_ref_figs.py`, vector paths).** Printed output equals Part E.1
exactly: Fig. 2 sums 28.75 (99 points), 39.00, 44.00, 49.00, 54.00, 59.00, 64.00, 69.00, 79.00;
Fig. 1 extents (a) 75 %: n1 22..143, n2 24..142; 25 %: n1 28..92, n2 27..91; (b) 75 %: n1 23..150
(two pieces, n2 23..150); 25 %: three pieces, n1 27..146, n2 26..144; (c) 75 %: n1 20..158,
n2 20..156; 25 %: tip n1 88..151 / n2 24..36 and mirror pieces n1 24..35 / n2 95..152;
(d) 75 %: n1 108..158, n2 20..40; 25 %: n1 134..152, n2 25..34. x_s, rho(10), rho(90) recomputed
from YY_fig2_digitized.csv equal the Part E.1 table (rho(90) of n1 = 30 and 50: 0.433 and 0.730
by linear interpolation vs 0.434 and 0.729 in the table, i.e. +-0.001 rounding).

**[AHR] Fig. 3** (beta = 0.3, f_L(d) - f_L(0), envelope of the L = 200, 400, 600, 1000 curves,
which overlap at this resolution; pixel read-out, both sides averaged):
|d| = 0.15: 0.0024 +- 0.0005; 0.25: 0.0058 +- 0.0006; 0.35: 0.0100 +- 0.0008;
0.45: 0.0136 +- 0.0014; 0.55: 0.0196 +- 0.0015. Single minimum at d = 0.

**[AHR] Fig. 4** (minima |d| of f_L): for beta >= 0.28 all sizes sit at |d| = 0.00 +- 0.02;
no point is plotted at beta = 0.30 itself, so the reading at 0.30 is |d|_min = 0.00 +- 0.02
(consistent with the single well of Fig. 3). At beta = 0.15: |d| = 0.76 +- 0.01.

**[AHR] Eq. (3.4)** (text, p. 795): m(z) = 0.387 - 0.175 z at beta_crit (no free parameter).
**[AHR] Fig. 10 / text p. 797**: mean-field m = 0.44 at beta = 0.26.
**[AHR] Fig. 14**: transition line beta_c(alpha = 1) = 0.27 +- 0.01 (caption context only).

**[EFGM] Figs. 2b-5b** (N = 256, Monte Carlo, bulk i ~ 64..192, band centre +- half band):
- Fig. 2b, beta = 2: rho1 and rho2 drawn on top of each other, band 0.453..0.502, so
  rho1 = rho2 = 0.48 +- 0.025; holes 0.032 +- 0.012.
- Fig. 3b, beta = 0.4: rho1 and rho2 in one band 0.254..0.293, rho1 = rho2 = 0.273 +- 0.020;
  holes 0.456 +- 0.015.
- Fig. 4b, beta = 0.3: rho_maj = 0.251 +- 0.017, rho_min = 0.196 +- 0.017, holes 0.546 +- 0.015.
- Fig. 5b, beta = 0.1: rho_maj = 0.881 +- 0.018; minority and holes in one band 0.020..0.054
  (0.037 +- 0.02 each; they cannot be separated, and 0.881 + 2 x 0.037 = 0.955 shows the band
  reading is uncertain at the +-0.03 level).

**[EFGM-L] Fig. 4**: log10 tau readings of Part E.3 (+-0.05), taken over unchanged.

## Results

| test | what | expected | measured | verdict |
|---|---|---|---|---|
| L1 | B18: compact = teaching, 3 cases (cond+series+pblocks N=6; all1 asym N=40; alpha2=0 N=200) | identical except CPU time | differing: none | pass |
| L1 | B1: MT19937 vs mt19937ar.out (data/L1_B1_mt_test.txt) | PASS, 0 differences | exit code 0 / K1: 2008 tokens compared, 0 differences -> PASS | pass |
| L2 | SHA-256 of tasep2.c at d9a4dfe written into every stage-8 run file | 756a6f1d7095f5be... | 317 of 317 run files carry it | pass |
| L2 | tasep2.c of the stage-8 data = git d9a4dfe:6)/tasep2.c (correction 2026-11-30) | SHA-256 recorded in the stage-8 run files | 756a6f1d7095f5be... (52911 bytes) | pass |
| L3 | flags change nothing (N = 100; --cond, --series, --profile-blocks, all) | [p_joint], [current], [profile] bit-identical | identical: 5 of 5 | pass |
| L4 | same seed twice, N = 200 | bit-identical apart from CPU time | identical | pass |
| L5 | beta = 1, N = 100, J1 (5 seeds; seed-scatter error 2.2e-05) | 0.251243781095 within 3 sigma | 0.25124092 +- 1.6e-05 (z = -0.18) | pass |
| L5 | beta = 1, N = 100, J2 (5 seeds; seed-scatter error 2e-05) | 0.251243781095 within 3 sigma | 0.25124152 +- 2.1e-05 (z = -0.11) | pass |
| L5 | beta = 1, N = 200, J1 (5 seeds; seed-scatter error 1.3e-05) | 0.250623441397 within 3 sigma | 0.25061398 +- 1.4e-05 (z = -0.67) | pass |
| L5 | beta = 1, N = 200, J2 (5 seeds; seed-scatter error 1.2e-05) | 0.250623441397 within 3 sigma | 0.25062226 +- 1.5e-05 (z = -0.08) | pass |
| L5 | beta = 1, N = 400, J1 (5 seeds; seed-scatter error 1.2e-05) | 0.250312109863 within 3 sigma | 0.2502976 +- 1.1e-05 (z = -1.28) | pass |
| L5 | beta = 1, N = 400, J2 (5 seeds; seed-scatter error 5.7e-06) | 0.250312109863 within 3 sigma | 0.25030266 +- 1.1e-05 (z = -0.84) | pass |
| L5 | beta = 1, N = 50, J1 (5 seeds; seed-scatter error 1.2e-05) | 0.252475247525 within 3 sigma | 0.25248512 +- 1.9e-05 (z = +0.51) | pass |
| L5 | beta = 1, N = 50, J2 (5 seeds; seed-scatter error 1.6e-05) | 0.252475247525 within 3 sigma | 0.25246752 +- 2.1e-05 (z = -0.36) | pass |
| L5 | beta = 1: chi2 over the 8 currents | 99.73 % interval | chi2 = 3.3, dof = 8, interval [0.9, 25.4], abs(z) > 5.1: 0 | pass |
| L5 | warm-up doubling, beta = 1, N = 400, t_warm = 10000: (J1 + J2)/2 vs exact (5 seeds) | 0.250312109863 within 3 sigma | 0.25030013 +- 8e-06 (z = -1.51) | pass |
| L5 | warm-up doubling, beta = 1, N = 400, t_warm = 20000: (J1 + J2)/2 vs exact (5 seeds) | 0.250312109863 within 3 sigma | 0.25031892 +- 9e-06 (z = +0.76) | pass |
| L5 | warm-up doubling, beta = 1, N = 400, t_warm = 40000: (J1 + J2)/2 vs exact (5 seeds) | 0.250312109863 within 3 sigma | 0.25030462 +- 9.1e-06 (z = -0.83) | pass |
| L5 | warm-up doubling, beta = 1, N = 400: t_warm 10000 minus 20000 | 3 sigma each (independent seeds) | current z = -1.56; bulk density (rho1 + rho2) diff = +8.62e-04, z = +2.05 | pass |
| L5 | warm-up doubling, beta = 1, N = 400: t_warm 10000 minus 40000 | 3 sigma each (independent seeds) | current z = -0.37; bulk density (rho1 + rho2) diff = +3.04e-04, z = +0.70 | pass |
| L5 | warm-up doubling, beta = 1, N = 400: t_warm 20000 minus 40000 | 3 sigma each (independent seeds) | current z = +1.12; bulk density (rho1 + rho2) diff = -5.58e-04, z = -1.33 | pass |
| L6 | alpha2 = 0, N = 100: J1 vs Derrida (seed-scatter error 6.2e-05) | 0.199375 within 3 sigma | 0.1993852 +- 4.1e-05 (z = +0.25) | pass |
| L6 | alpha2 = 0, N = 100: no species-2 event, n2 = 0 | exact zero | max n2 = 0.0, max J2 counts = 0.0 | pass |
| L6 | alpha2 = 0, N = 200: J1 vs Derrida (seed-scatter error 4.3e-05) | 0.199375 within 3 sigma | 0.1993522 +- 4.5e-05 (z = -0.51) | pass |
| L6 | alpha2 = 0, N = 200: global mode, mean rho1 over i = 50..150 vs exact 0.725000001 (block error, 100 blocks; seed-scatter error 9.8e-05, z = +0.62) | 0.725000000752 within 3 sigma | 0.725060861 +- 0.0001 (z = +0.58) | pass |
| L6 | alpha2 = 0, N = 200: no species-2 event, n2 = 0 | exact zero | max n2 = 0.0, max J2 counts = 0.0 | pass |
| L6 | alpha2 = 0, N = 200: rho1(i) vs exact, T^2 on 30 site groups (sites 1-5, 20 groups of the interior, sites N-4..N) | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 0.793 in [0.360, 2.406]? p = 0.756; abs(z) > 4.18: 0; max abs(z) = 1.65 | pass |
| L6 | alpha2 = 0, N = 400: J1 vs Derrida (seed-scatter error 2.5e-05) | 0.199375 within 3 sigma | 0.1994138267 +- 2.5e-05 (z = +1.58) | pass |
| L6 | alpha2 = 0, N = 400: J1 vs Derrida [all 15 seeds pooled] (seed-scatter error 2.5e-05) | 0.199375 within 3 sigma | 0.1994138267 +- 2.5e-05 (z = +1.58) | pass |
| L6 | alpha2 = 0, N = 400: J1 vs Derrida [seeds 805130-805134, first set] (seed-scatter error 2.9e-05) | 0.199375 within 3 sigma | 0.19946742 +- 4.3e-05 (z = +2.14) | pass |
| L6 | alpha2 = 0, N = 400: J1 vs Derrida [seeds 805140-805149, new set] (seed-scatter error 3.1e-05) | 0.199375 within 3 sigma | 0.19938703 +- 3e-05 (z = +0.40) | pass |
| L6 | alpha2 = 0, N = 400: global mode, mean rho1 over i = 100..300 vs exact 0.725000000 [all 15 seeds pooled] (block error, 300 blocks; seed-scatter error 5.3e-05, z = -2.02) | 0.725 within 3 sigma | 0.7248929542 +- 5.6e-05 (z = -1.91) | pass |
| L6 | alpha2 = 0, N = 400: global mode, mean rho1 over i = 100..300 vs exact 0.725000000 [seeds 805130-805134, first set] (block error, 100 blocks; seed-scatter error 5.5e-05, z = -3.76) | 0.725 within 3 sigma | 0.7247918008 +- 9.4e-05 (z = -2.21) | pass |
| L6 | alpha2 = 0, N = 400: global mode, mean rho1 over i = 100..300 vs exact 0.725000000 [seeds 805140-805149, new set] (block error, 200 blocks; seed-scatter error 7.1e-05, z = -0.80) | 0.725 within 3 sigma | 0.7249435309 +- 7e-05 (z = -0.81) | pass |
| L6 | alpha2 = 0, N = 400: no species-2 event, n2 = 0 | exact zero | max n2 = 0.0, max J2 counts = 0.0 | pass |
| L6 | alpha2 = 0, N = 400: rho1(i) vs exact, T^2 on 30 site groups (sites 1-5, 20 groups of the interior, sites N-4..N) [all 15 seeds pooled] | T^2: F(30,270) in two-sided 99.73 %; no abs(z) > 4.06 | F = 1.446 in [0.387, 2.066]? p = 0.068; abs(z) > 4.06: 0; max abs(z) = 2.93 | pass |
| L6 | alpha2 = 0, N = 400: rho1(i) vs exact, T^2 on 30 site groups (sites 1-5, 20 groups of the interior, sites N-4..N) [seeds 805130-805134, first set] | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 1.450 in [0.360, 2.406]? p = 0.103; abs(z) > 4.18: 1; max abs(z) = 4.72; kept as measured; by the user's rule (2026-11-29) a fluctuation: the 10 new seeds 805140-805149 agree with exact and the pooled 15 seeds pass | FAIL |
| L6 | alpha2 = 0, N = 400: rho1(i) vs exact, T^2 on 30 site groups (sites 1-5, 20 groups of the interior, sites N-4..N) [seeds 805140-805149, new set] | T^2: F(30,170) in two-sided 99.73 %; no abs(z) > 4.09 | F = 1.368 in [0.381, 2.134]? p = 0.111; abs(z) > 4.09: 0; max abs(z) = 1.79 | pass |
| L6 | alpha2 = 0, N = 400: site 397 alone [seeds 805130-805134, first set] | report (kept as is) | rho1 - exact = -5.91e-04, z = -4.72 (block error) | report |
| L6 | alpha2 = 0, N = 50: J1 vs Derrida (seed-scatter error 6.1e-05) | 0.199375001682 within 3 sigma | 0.19939766 +- 4.1e-05 (z = +0.56) | pass |
| L6 | alpha2 = 0, N = 50: global mode, mean rho1 over i = 12..37 vs exact 0.725085529 (block error, 100 blocks; seed-scatter error 0.00015, z = -0.56) | 0.725085528587 within 3 sigma | 0.7250031071 +- 0.0001 (z = -0.79) | pass |
| L6 | alpha2 = 0, N = 50: no species-2 event, n2 = 0 | exact zero | max n2 = 0.0, max J2 counts = 0.0 | pass |
| L6 | alpha2 = 0, N = 50: rho1(i) vs exact, T^2 on 30 site groups (sites 1-5, 20 groups of the interior, sites N-4..N) | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 0.354 in [0.360, 2.406]? p = 0.999; abs(z) > 4.18: 0; max abs(z) = 1.16; accepted by the user (2026-11-29) as a lower-tail chance result | FAIL |
| L6 | warm-up doubling, alpha2 = 0, N = 400, t_warm = 10000: J1 vs exact (5 seeds) | 0.199375 within 3 sigma | 0.19946742 +- 4.3e-05 (z = +2.14) | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400, t_warm = 10000: mean rho1 over i = 100..300 vs exact | 0.725 within 3 sigma | 0.7247918008 +- 9.4e-05 (z = -2.21) | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400, t_warm = 20000: J1 vs exact (5 seeds) | 0.199375 within 3 sigma | 0.1993533 +- 3.9e-05 (z = -0.56) | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400, t_warm = 20000: mean rho1 over i = 100..300 vs exact | 0.725 within 3 sigma | 0.7250582529 +- 8.9e-05 (z = +0.65) | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400, t_warm = 40000: J1 vs exact (5 seeds) | 0.199375 within 3 sigma | 0.1993523 +- 3.6e-05 (z = -0.63) | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400, t_warm = 40000: mean rho1 over i = 100..300 vs exact | 0.725 within 3 sigma | 0.7250486946 +- 8.9e-05 (z = +0.55) | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400: t_warm 10000 minus 20000 | 3 sigma each (independent seeds) | current z = +1.97; bulk density (rho1) diff = -2.66e-04, z = -2.05 | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400: t_warm 10000 minus 40000 | 3 sigma each (independent seeds) | current z = +2.05; bulk density (rho1) diff = -2.57e-04, z = -1.98 | pass |
| L6 | warm-up doubling, alpha2 = 0, N = 400: t_warm 20000 minus 40000 | 3 sigma each (independent seeds) | current z = +0.02; bulk density (rho1) diff = +9.56e-06, z = +0.08 | pass |
| L7 | all R1 and R2 runs together (50 z values; per-run rows above) | report (chi^2 in 99.73 % interval expected) | chi2 = 60.1, dof = 50, interval [25.2, 85.4], abs(z) > 4: 0 | report |
| L7 | all R6 runs together (70 z values; per-run 3 sigma rows above) | report: chi2 and number beyond 3 sigma (expected 0.27 %) | chi2 = 69.3, dof = 70, interval [39.8, 110.9], abs(z) > 4: 0; beyond 3: 0 (expected 0.19) | report |
| L7 | exit J = beta rho(boundary), R1 (a) seed 800000 | 3 sigma each (martingale sigma) | z = -0.02, +0.58 | pass |
| L7 | exit J = beta rho(boundary), R1 (a) seed 800001 | 3 sigma each (martingale sigma) | z = -0.78, +1.41 | pass |
| L7 | exit J = beta rho(boundary), R1 (a) seed 800002 | 3 sigma each (martingale sigma) | z = +0.07, +0.81 | pass |
| L7 | exit J = beta rho(boundary), R1 (a) seed 800003 | 3 sigma each (martingale sigma) | z = -0.21, -0.42 | pass |
| L7 | exit J = beta rho(boundary), R1 (a) seed 800004 | 3 sigma each (martingale sigma) | z = +0.77, -0.34 | pass |
| L7 | exit J = beta rho(boundary), R1 (b) seed 800010 | 3 sigma each (martingale sigma) | z = -0.61, -0.65 | pass |
| L7 | exit J = beta rho(boundary), R1 (b) seed 800011 | 3 sigma each (martingale sigma) | z = +0.86, -1.47 | pass |
| L7 | exit J = beta rho(boundary), R1 (b) seed 800012 | 3 sigma each (martingale sigma) | z = -1.82, +1.95 | pass |
| L7 | exit J = beta rho(boundary), R1 (b) seed 800013 | 3 sigma each (martingale sigma) | z = +2.41, -0.75 | pass |
| L7 | exit J = beta rho(boundary), R1 (b) seed 800014 | 3 sigma each (martingale sigma) | z = +0.26, -1.32 | pass |
| L7 | exit J = beta rho(boundary), R1 (c) seed 800020 | 3 sigma each (martingale sigma) | z = -0.71, +1.49 | pass |
| L7 | exit J = beta rho(boundary), R1 (c) seed 800021 | 3 sigma each (martingale sigma) | z = -0.04, +0.39 | pass |
| L7 | exit J = beta rho(boundary), R1 (c) seed 800022 | 3 sigma each (martingale sigma) | z = -2.16, -0.02 | pass |
| L7 | exit J = beta rho(boundary), R1 (c) seed 800023 | 3 sigma each (martingale sigma) | z = -0.02, +0.08 | pass |
| L7 | exit J = beta rho(boundary), R1 (c) seed 800024 | 3 sigma each (martingale sigma) | z = +0.94, -0.58 | pass |
| L7 | exit J = beta rho(boundary), R1 (d) seed 800030 | 3 sigma each (martingale sigma) | z = -1.20, +2.23 | pass |
| L7 | exit J = beta rho(boundary), R1 (d) seed 800031 | 3 sigma each (martingale sigma) | z = +1.96, +0.41 | pass |
| L7 | exit J = beta rho(boundary), R1 (d) seed 800032 | 3 sigma each (martingale sigma) | z = +0.53, -0.28 | pass |
| L7 | exit J = beta rho(boundary), R1 (d) seed 800033 | 3 sigma each (martingale sigma) | z = -0.73, +0.91 | pass |
| L7 | exit J = beta rho(boundary), R1 (d) seed 800034 | 3 sigma each (martingale sigma) | z = -0.81, +0.24 | pass |
| L7 | exit J = beta rho(boundary), R2 seed 801000 | 3 sigma each (martingale sigma) | z = -1.09, -1.81 | pass |
| L7 | exit J = beta rho(boundary), R2 seed 801001 | 3 sigma each (martingale sigma) | z = -0.90, +0.16 | pass |
| L7 | exit J = beta rho(boundary), R2 seed 801002 | 3 sigma each (martingale sigma) | z = -0.20, -1.38 | pass |
| L7 | exit J = beta rho(boundary), R2 seed 801003 | 3 sigma each (martingale sigma) | z = -2.63, -0.20 | pass |
| L7 | exit J = beta rho(boundary), R2 seed 801004 | 3 sigma each (martingale sigma) | z = -0.04, -0.89 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 100 seed 805110 | 3 sigma each (martingale sigma) | z = +1.47 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 100 seed 805111 | 3 sigma each (martingale sigma) | z = -1.37 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 100 seed 805112 | 3 sigma each (martingale sigma) | z = -0.80 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 100 seed 805113 | 3 sigma each (martingale sigma) | z = -0.32 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 100 seed 805114 | 3 sigma each (martingale sigma) | z = +0.12 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 200 seed 805120 | 3 sigma each (martingale sigma) | z = -0.49 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 200 seed 805121 | 3 sigma each (martingale sigma) | z = -1.02 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 200 seed 805122 | 3 sigma each (martingale sigma) | z = +0.26 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 200 seed 805123 | 3 sigma each (martingale sigma) | z = +0.97 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 200 seed 805124 | 3 sigma each (martingale sigma) | z = -0.59 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805130 | 3 sigma each (martingale sigma) | z = +1.50 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805131 | 3 sigma each (martingale sigma) | z = +0.73 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805132 | 3 sigma each (martingale sigma) | z = +0.70 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805133 | 3 sigma each (martingale sigma) | z = +0.47 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805134 | 3 sigma each (martingale sigma) | z = +1.01 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805140 | 3 sigma each (martingale sigma) | z = -1.93 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805141 | 3 sigma each (martingale sigma) | z = +1.08 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805142 | 3 sigma each (martingale sigma) | z = +0.18 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805143 | 3 sigma each (martingale sigma) | z = -1.34 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805144 | 3 sigma each (martingale sigma) | z = -1.27 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805145 | 3 sigma each (martingale sigma) | z = +1.02 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805146 | 3 sigma each (martingale sigma) | z = -0.39 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805147 | 3 sigma each (martingale sigma) | z = +0.94 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805148 | 3 sigma each (martingale sigma) | z = -0.96 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 400 seed 805149 | 3 sigma each (martingale sigma) | z = +1.17 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 50 seed 805100 | 3 sigma each (martingale sigma) | z = -1.09 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 50 seed 805101 | 3 sigma each (martingale sigma) | z = +0.28 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 50 seed 805102 | 3 sigma each (martingale sigma) | z = +0.37 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 50 seed 805103 | 3 sigma each (martingale sigma) | z = -0.87 | pass |
| L7 | exit J = beta rho(boundary), R6 alpha2_0 N = 50 seed 805104 | 3 sigma each (martingale sigma) | z = +2.25 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 100 seed 805010 | 3 sigma each (martingale sigma) | z = -0.13, +1.20 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 100 seed 805011 | 3 sigma each (martingale sigma) | z = +0.35, +1.59 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 100 seed 805012 | 3 sigma each (martingale sigma) | z = +0.03, +0.48 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 100 seed 805013 | 3 sigma each (martingale sigma) | z = +1.60, +0.05 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 100 seed 805014 | 3 sigma each (martingale sigma) | z = -0.39, +2.58 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 200 seed 805020 | 3 sigma each (martingale sigma) | z = +1.08, +0.46 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 200 seed 805021 | 3 sigma each (martingale sigma) | z = -0.83, +1.54 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 200 seed 805022 | 3 sigma each (martingale sigma) | z = -0.25, -0.58 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 200 seed 805023 | 3 sigma each (martingale sigma) | z = -0.69, +1.64 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 200 seed 805024 | 3 sigma each (martingale sigma) | z = -0.66, +0.91 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 400 seed 805030 | 3 sigma each (martingale sigma) | z = -1.22, -0.69 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 400 seed 805031 | 3 sigma each (martingale sigma) | z = -0.97, -0.88 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 400 seed 805032 | 3 sigma each (martingale sigma) | z = -0.01, +1.51 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 400 seed 805033 | 3 sigma each (martingale sigma) | z = -0.23, -0.42 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 400 seed 805034 | 3 sigma each (martingale sigma) | z = +0.44, +0.09 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 50 seed 805000 | 3 sigma each (martingale sigma) | z = +0.24, -1.46 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 50 seed 805001 | 3 sigma each (martingale sigma) | z = -0.67, +1.46 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 50 seed 805002 | 3 sigma each (martingale sigma) | z = -0.37, +0.65 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 50 seed 805003 | 3 sigma each (martingale sigma) | z = -0.39, -0.34 | pass |
| L7 | exit J = beta rho(boundary), R6 beta1 N = 50 seed 805004 | 3 sigma each (martingale sigma) | z = -1.31, +0.85 | pass |
| L8 | all R1 and R2 runs together (50 z values; per-run rows above) | report (chi^2 in 99.73 % interval expected) | chi2 = 40.0, dof = 50, interval [25.2, 85.4], abs(z) > 4: 0 | report |
| L8 | all R6 runs together (70 z values; per-run 3 sigma rows above) | report: chi2 and number beyond 3 sigma (expected 0.27 %) | chi2 = 61.7, dof = 70, interval [39.8, 110.9], abs(z) > 4: 0; beyond 3: 1 (expected 0.19) | report |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (a) seed 800000 | 3 sigma each | z = +0.16, +0.23 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (a) seed 800001 | 3 sigma each | z = +0.04, -0.09 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (a) seed 800002 | 3 sigma each | z = +0.35, -1.01 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (a) seed 800003 | 3 sigma each | z = +0.98, +0.17 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (a) seed 800004 | 3 sigma each | z = +0.32, +0.72 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (b) seed 800010 | 3 sigma each | z = -0.83, +0.51 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (b) seed 800011 | 3 sigma each | z = +0.13, +2.05 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (b) seed 800012 | 3 sigma each | z = -0.22, +0.65 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (b) seed 800013 | 3 sigma each | z = -1.62, +0.04 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (b) seed 800014 | 3 sigma each | z = +0.20, +1.43 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (c) seed 800020 | 3 sigma each | z = -0.27, +0.14 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (c) seed 800021 | 3 sigma each | z = -0.54, +0.27 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (c) seed 800022 | 3 sigma each | z = +1.78, +0.63 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (c) seed 800023 | 3 sigma each | z = -2.24, -0.48 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (c) seed 800024 | 3 sigma each | z = +0.57, -1.14 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (d) seed 800030 | 3 sigma each | z = -1.15, +0.31 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (d) seed 800031 | 3 sigma each | z = -1.59, -0.62 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (d) seed 800032 | 3 sigma each | z = +0.09, +1.35 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (d) seed 800033 | 3 sigma each | z = +0.55, -1.67 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R1 (d) seed 800034 | 3 sigma each | z = +0.62, +0.51 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R2 seed 801000 | 3 sigma each | z = +0.35, +1.08 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R2 seed 801001 | 3 sigma each | z = +0.61, -0.23 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R2 seed 801002 | 3 sigma each | z = +0.24, -0.96 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R2 seed 801003 | 3 sigma each | z = +0.41, -0.54 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R2 seed 801004 | 3 sigma each | z = +1.23, -1.16 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 100 seed 805110 | 3 sigma each | z = +0.24 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 100 seed 805111 | 3 sigma each | z = -0.70 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 100 seed 805112 | 3 sigma each | z = -2.57 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 100 seed 805113 | 3 sigma each | z = -0.91 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 100 seed 805114 | 3 sigma each | z = -0.27 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 200 seed 805120 | 3 sigma each | z = +1.30 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 200 seed 805121 | 3 sigma each | z = +1.18 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 200 seed 805122 | 3 sigma each | z = -0.69 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 200 seed 805123 | 3 sigma each | z = -0.46 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 200 seed 805124 | 3 sigma each | z = +0.65 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805130 | 3 sigma each | z = -0.48 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805131 | 3 sigma each | z = -1.23 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805132 | 3 sigma each | z = +1.11 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805133 | 3 sigma each | z = -0.05 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805134 | 3 sigma each | z = -0.65 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805140 | 3 sigma each | z = +1.17 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805141 | 3 sigma each | z = +0.53 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805142 | 3 sigma each | z = +0.84 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805143 | 3 sigma each | z = +1.35 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805144 | 3 sigma each | z = -0.60 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805145 | 3 sigma each | z = -0.30 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805146 | 3 sigma each | z = -0.08 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805147 | 3 sigma each | z = +0.22 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805148 | 3 sigma each | z = -0.19 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 400 seed 805149 | 3 sigma each | z = -0.86 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 50 seed 805100 | 3 sigma each | z = -1.41 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 50 seed 805101 | 3 sigma each | z = +1.05 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 50 seed 805102 | 3 sigma each | z = +1.35 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 50 seed 805103 | 3 sigma each | z = -0.14 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 alpha2_0 N = 50 seed 805104 | 3 sigma each | z = +0.54 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 100 seed 805010 | 3 sigma each | z = +0.98, +1.15 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 100 seed 805011 | 3 sigma each | z = +0.33, -0.94 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 100 seed 805012 | 3 sigma each | z = +0.65, -0.36 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 100 seed 805013 | 3 sigma each | z = +1.59, +0.74 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 100 seed 805014 | 3 sigma each | z = +0.06, +0.61 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 200 seed 805020 | 3 sigma each | z = +0.59, -0.37 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 200 seed 805021 | 3 sigma each | z = -0.51, +0.95 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 200 seed 805022 | 3 sigma each | z = +0.92, -0.06 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 200 seed 805023 | 3 sigma each | z = -0.41, +0.92 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 200 seed 805024 | 3 sigma each | z = -0.49, +1.33 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 400 seed 805030 | 3 sigma each | z = -0.14, -3.21; accepted by the user (2026-11-29) as chance (chi^2 56.3/60 over all R6 runs) | FAIL |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 400 seed 805031 | 3 sigma each | z = +0.08, +1.29 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 400 seed 805032 | 3 sigma each | z = +0.76, -0.61 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 400 seed 805033 | 3 sigma each | z = +0.33, +0.25 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 400 seed 805034 | 3 sigma each | z = -0.42, -0.21 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 50 seed 805000 | 3 sigma each | z = +1.58, -0.10 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 50 seed 805001 | 3 sigma each | z = +1.76, -0.82 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 50 seed 805002 | 3 sigma each | z = -0.53, +1.05 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 50 seed 805003 | 3 sigma each | z = +0.40, -0.89 | pass |
| L8 | entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 50 seed 805004 | 3 sigma each | z = -0.60, -0.54 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), L4 run N = 200 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (a) seed 800000 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (a) seed 800001 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (a) seed 800002 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (a) seed 800003 | relative 1e-12 | 1.3e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (a) seed 800004 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (b) seed 800010 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (b) seed 800011 | relative 1e-12 | 1.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (b) seed 800012 | relative 1e-12 | 2.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (b) seed 800013 | relative 1e-12 | 1.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (b) seed 800014 | relative 1e-12 | 1.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (c) seed 800020 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (c) seed 800021 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (c) seed 800022 | relative 1e-12 | 1.9e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (c) seed 800023 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (c) seed 800024 | relative 1e-12 | 2.1e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (d) seed 800030 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (d) seed 800031 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (d) seed 800032 | relative 1e-12 | 2.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (d) seed 800033 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R1 (d) seed 800034 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R2 seed 801000 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R2 seed 801001 | relative 1e-12 | 2.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R2 seed 801002 | relative 1e-12 | 2.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R2 seed 801003 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R2 seed 801004 | relative 1e-12 | 2.2e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 100 seed 805110 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 100 seed 805111 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 100 seed 805112 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 100 seed 805113 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 100 seed 805114 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 200 seed 805120 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 200 seed 805121 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 200 seed 805122 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 200 seed 805123 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 200 seed 805124 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805130 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805131 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805132 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805133 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805134 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805140 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805141 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805142 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805143 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805144 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805145 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805146 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805147 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805148 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 400 seed 805149 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 50 seed 805100 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 50 seed 805101 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 50 seed 805102 | relative 1e-12 | 2.0e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 50 seed 805103 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 alpha2_0 N = 50 seed 805104 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 100 seed 805010 | relative 1e-12 | 1.5e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 100 seed 805011 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 100 seed 805012 | relative 1e-12 | 1.5e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 100 seed 805013 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 100 seed 805014 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 200 seed 805020 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 200 seed 805021 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 200 seed 805022 | relative 1e-12 | 1.5e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 200 seed 805023 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 200 seed 805024 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 400 seed 805030 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 400 seed 805031 | relative 1e-12 | 1.5e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 400 seed 805032 | relative 1e-12 | 1.5e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 400 seed 805033 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 400 seed 805034 | relative 1e-12 | 1.5e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 50 seed 805000 | relative 1e-12 | 1.6e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 50 seed 805001 | relative 1e-12 | 1.6e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 50 seed 805002 | relative 1e-12 | 0.0e+00 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 50 seed 805003 | relative 1e-12 | 1.6e-16 | pass |
| L9 | sum n1 p(n1,n2) = sum_i rho1(i), R6 beta1 N = 50 seed 805004 | relative 1e-12 | 1.6e-16 | pass |
| L10 | beta = 1, N = 100: J1 = J2 per seed | chi2 over 5 seeds | chi2 = 3.1, dof = 5, interval [0.2, 19.8], abs(z) > 5.1: 0 | pass |
| L10 | beta = 1, N = 100: global mode of rho2(i) - rho1(N+1-i), mean over i = 25..75, vs 0 (block error, 100 blocks; seed-scatter error 0.00025, z = +0.10) | 0 within 3 sigma | 2.535199616e-05 +- 0.00036 (z = +0.07) | pass |
| L10 | beta = 1, N = 100: p(n1,n2) = p(n2,n1), rms z over 585 pairs vs 1 +- 3 sigma_boot (bootstrap over the 5 seeds, 2000 resamples) | abs(rms - 1) <= 3 sigma_boot | 1.092, sigma_boot = 0.171 (z = +0.53); per-seed rms 0.953, 1.031, 0.995, 1.018, 1.139 | pass |
| L10 | beta = 1, N = 100: p(n1,n2) = p(n2,n1), rms z vs the former fixed tolerance 1 +- 3/sqrt(2 pairs) (independent cells) | report (replaced 2026-11-29) | 1.092 vs 1 +- 0.088: outside | report |
| L10 | beta = 1, N = 100: rho2(i) - rho1(N+1-i) = 0, T^2 on 30 site groups | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 1.272 in [0.360, 2.406]? p = 0.204; abs(z) > 4.18: 0; max abs(z) = 1.98 | pass |
| L10 | beta = 1, N = 200: J1 = J2 per seed | chi2 over 5 seeds | chi2 = 4.3, dof = 5, interval [0.2, 19.8], abs(z) > 5.1: 0 | pass |
| L10 | beta = 1, N = 200: global mode of rho2(i) - rho1(N+1-i), mean over i = 50..150, vs 0 (block error, 100 blocks; seed-scatter error 0.00054, z = -0.31) | 0 within 3 sigma | -0.0001651548869 +- 0.00042 (z = -0.40) | pass |
| L10 | beta = 1, N = 200: p(n1,n2) = p(n2,n1), rms z over 1038 pairs vs 1 +- 3 sigma_boot (bootstrap over the 5 seeds, 2000 resamples) | abs(rms - 1) <= 3 sigma_boot | 0.957, sigma_boot = 0.218 (z = -0.19); per-seed rms 1.038, 1.018, 0.926, 1.052, 1.103 | pass |
| L10 | beta = 1, N = 200: p(n1,n2) = p(n2,n1), rms z vs the former fixed tolerance 1 +- 3/sqrt(2 pairs) (independent cells) | report (replaced 2026-11-29) | 0.957 vs 1 +- 0.066: inside | report |
| L10 | beta = 1, N = 200: rho2(i) - rho1(N+1-i) = 0, T^2 on 30 site groups | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 0.723 in [0.360, 2.406]? p = 0.837; abs(z) > 4.18: 0; max abs(z) = 1.54 | pass |
| L10 | beta = 1, N = 400: J1 = J2 per seed | chi2 over 5 seeds | chi2 = 1.3, dof = 5, interval [0.2, 19.8], abs(z) > 5.1: 0 | pass |
| L10 | beta = 1, N = 400: global mode of rho2(i) - rho1(N+1-i), mean over i = 100..300, vs 0 (block error, 100 blocks; seed-scatter error 0.0002, z = +1.36) | 0 within 3 sigma | 0.0002658956008 +- 0.00041 (z = +0.65) | pass |
| L10 | beta = 1, N = 400: p(n1,n2) = p(n2,n1), rms z over 2023 pairs vs 1 +- 3 sigma_boot (bootstrap over the 5 seeds, 2000 resamples) | abs(rms - 1) <= 3 sigma_boot | 0.997, sigma_boot = 0.181 (z = -0.02); per-seed rms 0.935, 0.965, 0.859, 1.186, 0.982 | pass |
| L10 | beta = 1, N = 400: p(n1,n2) = p(n2,n1), rms z vs the former fixed tolerance 1 +- 3/sqrt(2 pairs) (independent cells) | report (replaced 2026-11-29) | 0.997 vs 1 +- 0.047: inside | report |
| L10 | beta = 1, N = 400: rho2(i) - rho1(N+1-i) = 0, T^2 on 30 site groups | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 1.032 in [0.360, 2.406]? p = 0.443; abs(z) > 4.18: 0; max abs(z) = 1.62 | pass |
| L10 | beta = 1, N = 50: J1 = J2 per seed | chi2 over 5 seeds | chi2 = 2.5, dof = 5, interval [0.2, 19.8], abs(z) > 5.1: 0 | pass |
| L10 | beta = 1, N = 50: global mode of rho2(i) - rho1(N+1-i), mean over i = 12..37, vs 0 (block error, 100 blocks; seed-scatter error 0.00023, z = -1.33) | 0 within 3 sigma | -0.0003023440796 +- 0.00032 (z = -0.96) | pass |
| L10 | beta = 1, N = 50: p(n1,n2) = p(n2,n1), rms z over 297 pairs vs 1 +- 3 sigma_boot (bootstrap over the 5 seeds, 2000 resamples) | abs(rms - 1) <= 3 sigma_boot | 0.956, sigma_boot = 0.189 (z = -0.23); per-seed rms 1.008, 1.146, 0.925, 0.990, 0.958 | pass |
| L10 | beta = 1, N = 50: p(n1,n2) = p(n2,n1), rms z vs the former fixed tolerance 1 +- 3/sqrt(2 pairs) (independent cells) | report (replaced 2026-11-29) | 0.956 vs 1 +- 0.123: inside | report |
| L10 | beta = 1, N = 50: rho2(i) - rho1(N+1-i) = 0, T^2 on 30 site groups | T^2: F(30,70) in two-sided 99.73 %; no abs(z) > 4.18 | F = 0.728 in [0.360, 2.406]? p = 0.831; abs(z) > 4.18: 0; max abs(z) = 2.42 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1 (137 curves), L4 run N = 200 | relative 1e-12 | max 2.3e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1 (85 curves), R2 seed 801000 | relative 1e-12 | max 2.5e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1 (85 curves), R2 seed 801001 | relative 1e-12 | max 4.1e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1 (85 curves), R2 seed 801003 | relative 1e-12 | max 3.0e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1 (86 curves), R2 seed 801002 | relative 1e-12 | max 3.8e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1 (86 curves), R2 seed 801004 | relative 1e-12 | max 3.5e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1, R9 N = 10 beta = 0.2675, all 40 runs | relative 1e-12 | max 2.2e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1, R9 N = 10 beta = 0.275, all 40 runs | relative 1e-12 | max 3.6e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1, R9 N = 8 beta = 0.2675, all 40 runs | relative 1e-12 | max 3.0e-16 | pass |
| L11 | sum_i rho_n1(i) = n1, every n1, R9 N = 8 beta = 0.275, all 40 runs | relative 1e-12 | max 3.0e-16 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 2 (P+ = 0.00496): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.088 in [0.127, 4.166]? p = 0.399; abs(z) > 4.48: 0; max abs(z) = 1.60 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 3 (P+ = 0.0274): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.066 in [0.127, 4.166]? p = 0.414; abs(z) > 4.48: 0; max abs(z) = 1.71 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 4 (P+ = 0.0645): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.125 in [0.127, 4.166]? p = 0.376; abs(z) > 4.48: 0; max abs(z) = 1.42 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 5 (P+ = 0.0894): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 2.627 in [0.127, 4.166]? p = 0.022; abs(z) > 4.48: 0; max abs(z) = 2.70 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 6 (P+ = 0.0907): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.896 in [0.127, 4.166]? p = 0.540; abs(z) > 4.48: 0; max abs(z) = 1.50 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 7 (P+ = 0.0841): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.254 in [0.127, 4.166]? p = 0.300; abs(z) > 4.48: 0; max abs(z) = 1.17 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 8 (P+ = 0.0649): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.301 in [0.127, 4.166]? p = 0.276; abs(z) > 4.48: 0; max abs(z) = 2.81 | pass |
| L12 | N = 10, beta = 0.2675, n1 = 9 (P+ = 0.0341): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.197 in [0.127, 4.166]? p = 0.332; abs(z) > 4.48: 0; max abs(z) = 1.76 | pass |
| L12 | N = 10, beta = 0.2675, n1 = N: rho = 1 at every site, every seed | exact | max /rho - 1/ = 0.0e+00 | pass |
| L12 | N = 10, beta = 0.2675: T^2 tests | report: failures expected 0.27 % each | 0 of 8 outside (expected 0.02) | report |
| L12 | N = 10, beta = 0.275, n1 = 2 (P+ = 0.00498): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.305 in [0.127, 4.166]? p = 0.274; abs(z) > 4.48: 0; max abs(z) = 2.51 | pass |
| L12 | N = 10, beta = 0.275, n1 = 3 (P+ = 0.0278): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.343 in [0.127, 4.166]? p = 0.256; abs(z) > 4.48: 0; max abs(z) = 2.17 | pass |
| L12 | N = 10, beta = 0.275, n1 = 4 (P+ = 0.0662): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.874 in [0.127, 4.166]? p = 0.558; abs(z) > 4.48: 0; max abs(z) = 2.00 | pass |
| L12 | N = 10, beta = 0.275, n1 = 5 (P+ = 0.0916): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.450 in [0.127, 4.166]? p = 0.896; abs(z) > 4.48: 0; max abs(z) = 1.70 | pass |
| L12 | N = 10, beta = 0.275, n1 = 6 (P+ = 0.0918): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.970 in [0.127, 4.166]? p = 0.078; abs(z) > 4.48: 0; max abs(z) = 2.76 | pass |
| L12 | N = 10, beta = 0.275, n1 = 7 (P+ = 0.0833): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.237 in [0.127, 4.166]? p = 0.309; abs(z) > 4.48: 0; max abs(z) = 1.93 | pass |
| L12 | N = 10, beta = 0.275, n1 = 8 (P+ = 0.0625): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.938 in [0.127, 4.166]? p = 0.508; abs(z) > 4.48: 0; max abs(z) = 1.44 | pass |
| L12 | N = 10, beta = 0.275, n1 = 9 (P+ = 0.0318): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..9 | T^2: F(9,31) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.134 in [0.127, 4.166]? p = 0.370; abs(z) > 4.48: 0; max abs(z) = 2.64 | pass |
| L12 | N = 10, beta = 0.275, n1 = N: rho = 1 at every site, every seed | exact | max /rho - 1/ = 0.0e+00 | pass |
| L12 | N = 10, beta = 0.275: T^2 tests | report: failures expected 0.27 % each | 0 of 8 outside (expected 0.02) | report |
| L12 | N = 8, beta = 0.2675, n1 = 2 (P+ = 0.0127): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.597 in [0.088, 4.479]? p = 0.753; abs(z) > 4.48: 0; max abs(z) = 1.80 | pass |
| L12 | N = 8, beta = 0.2675, n1 = 3 (P+ = 0.0566): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.115 in [0.088, 4.479]? p = 0.377; abs(z) > 4.48: 0; max abs(z) = 1.31 | pass |
| L12 | N = 8, beta = 0.2675, n1 = 4 (P+ = 0.105): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 2.791 in [0.088, 4.479]? p = 0.021; abs(z) > 4.48: 0; max abs(z) = 2.71 | pass |
| L12 | N = 8, beta = 0.2675, n1 = 5 (P+ = 0.111): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.646 in [0.088, 4.479]? p = 0.715; abs(z) > 4.48: 0; max abs(z) = 1.69 | pass |
| L12 | N = 8, beta = 0.2675, n1 = 6 (P+ = 0.0965): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.488 in [0.088, 4.479]? p = 0.206; abs(z) > 4.48: 0; max abs(z) = 1.86 | pass |
| L12 | N = 8, beta = 0.2675, n1 = 7 (P+ = 0.0607): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.216 in [0.088, 4.479]? p = 0.322; abs(z) > 4.48: 0; max abs(z) = 1.89 | pass |
| L12 | N = 8, beta = 0.2675, n1 = N: rho = 1 at every site, every seed | exact | max /rho - 1/ = 0.0e+00 | pass |
| L12 | N = 8, beta = 0.2675: T^2 tests | report: failures expected 0.27 % each | 0 of 6 outside (expected 0.02) | report |
| L12 | N = 8, beta = 0.275, n1 = 2 (P+ = 0.0129): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.940 in [0.088, 4.479]? p = 0.489; abs(z) > 4.48: 0; max abs(z) = 1.18 | pass |
| L12 | N = 8, beta = 0.275, n1 = 3 (P+ = 0.0577): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.809 in [0.088, 4.479]? p = 0.119; abs(z) > 4.48: 0; max abs(z) = 2.16 | pass |
| L12 | N = 8, beta = 0.275, n1 = 4 (P+ = 0.107): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.871 in [0.088, 4.479]? p = 0.539; abs(z) > 4.48: 0; max abs(z) = 1.02 | pass |
| L12 | N = 8, beta = 0.275, n1 = 5 (P+ = 0.112): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.255 in [0.088, 4.479]? p = 0.967; abs(z) > 4.48: 0; max abs(z) = 0.79 | pass |
| L12 | N = 8, beta = 0.275, n1 = 6 (P+ = 0.095): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.510 in [0.088, 4.479]? p = 0.821; abs(z) > 4.48: 0; max abs(z) = 1.45 | pass |
| L12 | N = 8, beta = 0.275, n1 = 7 (P+ = 0.058): rho_n1(i) vs exact, T^2 over 40 seeds, sites 1..7 | T^2: F(7,33) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.045 in [0.088, 4.479]? p = 0.419; abs(z) > 4.48: 0; max abs(z) = 1.51 | pass |
| L12 | N = 8, beta = 0.275, n1 = N: rho = 1 at every site, every seed | exact | max /rho - 1/ = 0.0e+00 | pass |
| L12 | N = 8, beta = 0.275: T^2 tests | report: failures expected 0.27 % each | 0 of 6 outside (expected 0.02) | report |
| L13 | plateau rho_+ (sites 76-90, n1 = 45-60) vs 1 - beta = 0.7325 | report the difference with sigma (seed scatter, 5 runs) | rho_+ = 0.72407 +- 0.00008; difference -0.00843 (z = -100.96) | report |
| L13 | plateau rho_- (sites 11-25, n1 = 45-60) vs beta = 0.2675 (one-species picture) | report the difference with sigma (seed scatter) | rho_- = 0.30062 +- 0.00029; difference +0.03312 (z = +112.39) | report |
| L14 | diagnostic: plateaus from curves whose shock is >= 35 sites from the window (rho_- sites 11-25 over n1 = 40-46, rho_+ sites 76-90 over n1 = 56-70) | report (the Part B windows contain the shock tail for part of n1 = 45-60; a changed definition needs approval) | rho_- = 0.28534 +- 0.00033, rho_+ = 0.73255 +- 0.00010; -1/(rho_+ - rho_-) = -2.2361 +- 0.0019 vs slope -2.2554: z = -4.22; rho_+ - (1 - beta) = +0.00005, rho_- - beta = +0.01784 | report |
| L14 | shock slope dx_s/dn1 (weighted fit n1 = 45-60) vs -1/(rho_+ - rho_-) | report (user, 2026-11-29: the prediction assumes plateaus independent of the shock position; the entry-side plateau drifts with n1) | slope -2.2554 +- 0.0058 (fit error 0.0027) vs -2.3615 +- 0.0014; z = +23.81; entry plateau (sites 11-25) 0.285-0.298 over n1 = 40-55, 0.285-0.359 over n1 = 45-60 | report |
| L15 | [YY] Fig. 2 curve labelled 30 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0114 / 0.0011 | report |
| L15 | [YY] Fig. 2 curve labelled 40 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0154 / 0.0014 | report |
| L15 | [YY] Fig. 2 curve labelled 45 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0151 / 0.0012 | report |
| L15 | [YY] Fig. 2 curve labelled 50 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0149 / 0.0013 | report |
| L15 | [YY] Fig. 2 curve labelled 55 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0156 / 0.0012 | report |
| L15 | [YY] Fig. 2 curve labelled 60 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0157 / 0.0011 | report |
| L15 | [YY] Fig. 2 curve labelled 65 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0159 / 0.0011 | report |
| L15 | [YY] Fig. 2 curve labelled 70 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0147 / 0.0011 | report |
| L15 | [YY] Fig. 2 curve labelled 80 (100 points): rms(ours - published), label read as n1 / as n1 - 1 | report both | 0.0109 / 0.0022 | report |
| L15 | better pairing of the published labels; every curve rms <= 0.01 for it | rms <= 0.01 per curve (else stop and report) | label = n1 - 1 (mean rms 0.0144 as n1, 0.0013 as n1 - 1); largest rms 0.0022 | pass |
| L16 | n1 = 30: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.21%, seed scatter 0.31%; P_+ = 0.00954 | pass |
| L16 | n1 = 40: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.24%, seed scatter 0.37%; P_+ = 0.00851 | pass |
| L16 | n1 = 45: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.23%, seed scatter 0.36%; P_+ = 0.00839 | pass |
| L16 | n1 = 50: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.21%, seed scatter 0.27%; P_+ = 0.00862 | pass |
| L16 | n1 = 55: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.20%, seed scatter 0.28%; P_+ = 0.00903 | pass |
| L16 | n1 = 60: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.18%, seed scatter 0.17%; P_+ = 0.00956 | pass |
| L16 | n1 = 65: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.12%, seed scatter 0.15%; P_+ = 0.01 | pass |
| L16 | n1 = 70: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 100/100 blocks; block 0.07%, seed scatter 0.11%; P_+ = 0.00949 | pass |
| L16 | n1 = 80: blocks with time at n1 (n1 > n2; series samples, 20 blocks x 5 runs); max relative error of rho in the bulk i = 25..75 | >= 90 % of blocks; <= 2 % (block error) | 78/100 blocks; block 0.14%, seed scatter 0.23%; P_+ = 0.00148 | FAIL |
| L17 | n1 = 30: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 4.7 (correlated) / 46.1 (independent); max group z 1.09 / 3.43 | pass |
| L17 | n1 = 40: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 3.4 (correlated) / 33.6 (independent); max group z 1.02 / 3.23 | pass |
| L17 | n1 = 45: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 12.1 (correlated) / 119.7 (independent); max group z 2.20 / 6.92 | pass |
| L17 | n1 = 50: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 4.3 (correlated) / 42.3 (independent); max group z 1.70 / 5.35 | pass |
| L17 | n1 = 55: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 5.2 (correlated) / 51.9 (independent); max group z 1.42 / 4.48 | pass |
| L17 | n1 = 60: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 5.3 (correlated) / 52.1 (independent); max group z 1.26 / 3.98 | pass |
| L17 | n1 = 65: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 8.7 (correlated) / 86.0 (independent); max group z 1.45 / 4.58 | pass |
| L17 | n1 = 70: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 3.1 (correlated) / 31.0 (independent); max group z 1.27 / 3.98 | pass |
| L17 | n1 = 80: rho_n1(i) from the all1 run vs the all2 run, 10 site groups | chi^2(10) <= 28.8 with sites fully correlated in a group (conservative); independent-site chi^2 reported | chi^2 3.0 (correlated) / 29.2 (independent); max group z 0.96 / 3.01 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, L4 run N = 200 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (a) seed 800000 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (a) seed 800001 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (a) seed 800002 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (a) seed 800003 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (a) seed 800004 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (b) seed 800010 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (b) seed 800011 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (b) seed 800012 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (b) seed 800013 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (b) seed 800014 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (c) seed 800020 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (c) seed 800021 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (c) seed 800022 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (c) seed 800023 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (c) seed 800024 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (d) seed 800030 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (d) seed 800031 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (d) seed 800032 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (d) seed 800033 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R1 (d) seed 800034 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R2 seed 801000 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R2 seed 801001 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R2 seed 801002 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R2 seed 801003 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R2 seed 801004 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 100 seed 805110 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 100 seed 805111 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 100 seed 805112 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 100 seed 805113 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 100 seed 805114 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 200 seed 805120 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 200 seed 805121 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 200 seed 805122 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 200 seed 805123 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 200 seed 805124 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805130 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805131 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805132 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805133 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805134 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805140 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805141 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805142 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805143 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805144 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805145 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805146 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805147 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805148 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 400 seed 805149 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 50 seed 805100 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 50 seed 805101 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 50 seed 805102 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 50 seed 805103 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 alpha2_0 N = 50 seed 805104 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 100 seed 805010 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 100 seed 805011 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 100 seed 805012 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 100 seed 805013 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 100 seed 805014 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 200 seed 805020 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 200 seed 805021 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 200 seed 805022 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 200 seed 805023 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 200 seed 805024 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 400 seed 805030 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 400 seed 805031 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 400 seed 805032 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 400 seed 805033 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 400 seed 805034 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 50 seed 805000 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 50 seed 805001 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 50 seed 805002 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 50 seed 805003 | round-off | /sum - 1/ = 0.0e+00, mass outside = 0.0e+00 | pass |
| L18 | sum p = 1, p = 0 beyond n1+n2 = N, R6 beta1 N = 50 seed 805004 | round-off | /sum - 1/ = 1.1e-16, mass outside = 0.0e+00 | pass |
| L19 | (a) HPD 25%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.2503 | pass |
| L19 | (a) HPD 75%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.7501 | pass |
| L19 | (b) HPD 25%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.2502 | pass |
| L19 | (b) HPD 75%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.7500 | pass |
| L19 | (c) HPD 25%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.2501 | pass |
| L19 | (c) HPD 75%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.7501 | pass |
| L19 | (d) HPD 25%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.2505 | pass |
| L19 | (d) HPD 75%: enclosed (unsmoothed) mass, selection on p smoothed 1.5 cells | within 1 % of target | 0.7504 | pass |
| L19 | HPD mass 25%, selection on p smoothed 1.5, L4 run N = 200 | within 1 % of target | 0.2503 | pass |
| L19 | HPD mass 25%, selection on p, L4 run N = 200 | within 1 % of target | 0.2503 | pass |
| L19 | HPD mass 75%, selection on p smoothed 1.5, L4 run N = 200 | within 1 % of target | 0.7501 | pass |
| L19 | HPD mass 75%, selection on p, L4 run N = 200 | within 1 % of target | 0.7500 | pass |
| L20 | (a) beta = (0.285, 0.285): components (75 %, 25 %) vs [YY] Fig. 1 (Part E.1; (c) tips on opposite sides, (d) at n1 > n2) | (1, 1) | (1, 1); 75 %: [n1 24..133, n2 24..131, 2801 cells]; 25 %: [n1 29..79, n2 28..77, 637 cells] | pass |
| L20 | (b) beta = (0.275, 0.275): components (75 %, 25 %) vs [YY] Fig. 1 (Part E.1; (c) tips on opposite sides, (d) at n1 > n2) | (1, 1) | (1, 2); 75 %: [n1 23..148, n2 23..148, 3139 cells]; 25 %: [n1 27..36, n2 53..138, 450 cells], [n1 54..134, n2 27..35, 377 cells] | FAIL |
| L20 | (c) beta = (0.265, 0.265): components (75 %, 25 %) vs [YY] Fig. 1 (Part E.1; (c) tips on opposite sides, (d) at n1 > n2) | (1, 2) | (2, 2); 75 %: [n1 50..155, n2 20..38, 1523 cells], [n1 20..37, n2 50..154, 1439 cells]; 25 %: [n1 103..149, n2 24..33, 340 cells], [n1 24..33, n2 110..148, 271 cells] | FAIL |
| L20 | (d) beta = (0.265, 0.285): components (75 %, 25 %) vs [YY] Fig. 1 (Part E.1; (c) tips on opposite sides, (d) at n1 > n2) | (1, 1) | (1, 1); 75 %: [n1 110..157, n2 19..39, 673 cells]; 25 %: [n1 134..150, n2 24..33, 119 cells] | pass |
| L21 | (a) 25 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 29..79, n2 28..77 vs [YY] n1 28..92, n2 27..91; max diff 14 | FAIL |
| L21 | (a) 75 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 24..133, n2 24..131 vs [YY] n1 22..143, n2 24..142; max diff 11 | FAIL |
| L21 | (b) 25 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 27..134, n2 27..138 vs [YY] n1 27..146, n2 26..144; max diff 12 | FAIL |
| L21 | (b) 75 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 23..148, n2 23..148 vs [YY] n1 23..150, n2 23..150; max diff 2 | pass |
| L21 | (c) 25 % n1 > n2 tip: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 103..149, n2 24..33 vs [YY] n1 88..151, n2 24..36; max diff 15 | FAIL |
| L21 | (c) 25 % n2 > n1 tip: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 24..33, n2 110..148 vs [YY] n1 24..35, n2 95..152; max diff 15 | FAIL |
| L21 | (c) 75 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 20..155, n2 20..154 vs [YY] n1 20..158, n2 20..156; max diff 3 | pass |
| L21 | (d) 25 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 134..150, n2 24..33 vs [YY] n1 134..152, n2 25..34; max diff 2 | pass |
| L21 | (d) 75 %: extents vs [YY] digitised contours | each within +- 10 particles | ours n1 110..157, n2 19..39 vs [YY] n1 108..158, n2 20..40; max diff 2 | pass |
| L22 | L23 beta = 0.265: all1 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 1.642 in [0.069, 4.095]? p = 0.148; 20 vs 60 blocks; max abs(z) = 2.10 | pass |
| L22 | L23 beta = 0.265: all2 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 0.841 in [0.069, 4.095]? p = 0.543; 20 vs 60 blocks; max abs(z) = 1.73 | pass |
| L22 | L23 beta = 0.275: all1 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 0.959 in [0.069, 4.095]? p = 0.459; 20 vs 60 blocks; max abs(z) = 1.52 | pass |
| L22 | L23 beta = 0.275: all2 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 1.489 in [0.069, 4.095]? p = 0.194; 20 vs 60 blocks; max abs(z) = 2.10 | pass |
| L22 | R1 beta = 0.265: all1 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 0.627 in [0.069, 4.095]? p = 0.708; 20 vs 60 blocks; max abs(z) = 1.32 | pass |
| L22 | R1 beta = 0.265: all2 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 0.355 in [0.069, 4.095]? p = 0.905; 20 vs 60 blocks; max abs(z) = 0.86 | pass |
| L22 | R1 beta = 0.275: all1 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 0.890 in [0.069, 4.095]? p = 0.507; 20 vs 60 blocks; max abs(z) = 1.39 | pass |
| L22 | R1 beta = 0.275: all2 vs empty runs, folded occupation of the 75 % region in 6 /m/ bins, two-sample T^2 over 20-block fractions | F(6,73) in two-sided 99.73 %; no abs(z) > 4.23 | F = 0.686 in [0.069, 4.095]? p = 0.662; 20 vs 60 blocks; max abs(z) = 1.66 | pass |
| L23 | (a) 25 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 29..79, n2 28..77 -> L23 n1 29..78, n2 28..76, change (0, -1, 0, -1) vs 2 sigma (0.4, 2.8, 0.6, 1.8); mass of the R1 region 0.2503 -> 0.2520 (change +0.0017, 2 sigma 0.0045); components 1 -> 1 | pass |
| L23 | (a) 75 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 24..133, n2 24..131 -> L23 n1 24..129, n2 23..131, change (0, -4, -1, 0) vs 2 sigma (0.6, 4.4, 0.7, 5.2); mass of the R1 region 0.7501 -> 0.7523 (change +0.0022, 2 sigma 0.0046); components 1 -> 1 | pass |
| L23 | (b) 25 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 27..134, n2 27..138 -> L23 n1 27..137, n2 27..134, change (0, 3, 0, -4) vs 2 sigma (0.9, 26.8, 0.6, 21.9); mass of the R1 region 0.2502 -> 0.2507 (change +0.0005, 2 sigma 0.0019); components 2 -> 2 | pass |
| L23 | (b) 75 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 23..148, n2 23..148 -> L23 n1 23..148, n2 23..148, change (0, 0, 0, 0) vs 2 sigma (0.6, 1.1, 0.6, 1.7); mass of the R1 region 0.7500 -> 0.7495 (change -0.0005, 2 sigma 0.0012); components 1 -> 1 | pass |
| L23 | (c) 25 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 24..149, n2 24..148 -> L23 n1 24..149, n2 24..149, change (0, 0, 0, 1) vs 2 sigma (0.6, 0.8, 0.8, 1.4); mass of the R1 region 0.2501 -> 0.2459 (change -0.0042, 2 sigma 0.0060); components 2 -> 2 | pass |
| L23 | (c) 75 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 20..155, n2 20..154 -> L23 n1 20..155, n2 20..155, change (0, 0, 0, 1) vs 2 sigma (0.5, 0.6, 0.4, 0.6); mass of the R1 region 0.7501 -> 0.7471 (change -0.0030, 2 sigma 0.0040); components 2 -> 2 | pass |
| L23 | (d) 25 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 134..150, n2 24..33 -> L23 n1 134..150, n2 24..33, change (0, 0, 0, 0) vs 2 sigma (0.0, 0.0, 0.0, 0.0); mass of the R1 region 0.2505 -> 0.2511 (change +0.0006, 2 sigma 0.0020); components 1 -> 1 | pass |
| L23 | (d) 75 %: T = 4e7 (L23) vs 2e7 (R1) per seed, 5 seeds each: extents of the union and mass of the R1 region | changes < 2 sigma (seed scatter; extents: or <= 1 particle) | extents R1 n1 110..157, n2 19..39 -> L23 n1 110..157, n2 19..39, change (0, 0, 0, 0) vs 2 sigma (0.7, 0.0, 0.0, 0.4); mass of the R1 region 0.7504 -> 0.7486 (change -0.0018, 2 sigma 0.0042); components 1 -> 1 | pass |
| L23 | rows outside 2 sigma | report (about 5 % of rows by chance at 2 sigma) | 0 of 8 | report |
| L24 | N = 200, beta = 0.275, 20 seeds: </n1 - n2/> per seed (from p) vs its block error (20 blocks of the [series]) | chi^2 over 19 dof in [5.6, 42.9] | chi^2 = 7.1; mean 57.755, seed scatter 0.516 vs rms block error 0.788; max abs(z) = 1.53 | pass |
| L25 | (d) beta1 = 0.265 < beta2 = 0.285: <n1> - <n2> > 0, not folded | sign (> 0 in every seed) | 102.26 +- 0.15 (z = +700.3); per seed 102.8, 102.2, 101.9, 102.3, 102.1 | pass |
| L26 | (a) beta = 0.285, seed 800000 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 2482; sum/p - p_fold/ = 0.0339; rms z of p - p^T = 1.034 | report |
| L26 | (a) beta = 0.285, seed 800001 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 2589; sum/p - p_fold/ = 0.0581; rms z of p - p^T = 1.270 | report |
| L26 | (a) beta = 0.285, seed 800002 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 2683; sum/p - p_fold/ = 0.0366; rms z of p - p^T = 0.956 | report |
| L26 | (a) beta = 0.285, seed 800003 (all1): ergodicity record | report (caption) | sign changes of n1 - n2: 2489; sum/p - p_fold/ = 0.0307; rms z of p - p^T = 0.865 | report |
| L26 | (a) beta = 0.285, seed 800004 (all2): ergodicity record | report (caption) | sign changes of n1 - n2: 2490; sum/p - p_fold/ = 0.0352; rms z of p - p^T = 0.982 | report |
| L26 | (b) beta = 0.275, seed 800010 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 1553; sum/p - p_fold/ = 0.0334; rms z of p - p^T = 0.913 | report |
| L26 | (b) beta = 0.275, seed 800011 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 1586; sum/p - p_fold/ = 0.0824; rms z of p - p^T = 1.377 | report |
| L26 | (b) beta = 0.275, seed 800012 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 1705; sum/p - p_fold/ = 0.0979; rms z of p - p^T = 1.746 | report |
| L26 | (b) beta = 0.275, seed 800013 (all1): ergodicity record | report (caption) | sign changes of n1 - n2: 1590; sum/p - p_fold/ = 0.0747; rms z of p - p^T = 1.352 | report |
| L26 | (b) beta = 0.275, seed 800014 (all2): ergodicity record | report (caption) | sign changes of n1 - n2: 1585; sum/p - p_fold/ = 0.0335; rms z of p - p^T = 0.881 | report |
| L26 | (c) beta = 0.265, seed 800020 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 779; sum/p - p_fold/ = 0.1068; rms z of p - p^T = 1.474 | report |
| L26 | (c) beta = 0.265, seed 800021 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 764; sum/p - p_fold/ = 0.0568; rms z of p - p^T = 1.027 | report |
| L26 | (c) beta = 0.265, seed 800022 (empty): ergodicity record | report (caption) | sign changes of n1 - n2: 844; sum/p - p_fold/ = 0.1745; rms z of p - p^T = 2.124 | report |
| L26 | (c) beta = 0.265, seed 800023 (all1): ergodicity record | report (caption) | sign changes of n1 - n2: 826; sum/p - p_fold/ = 0.0490; rms z of p - p^T = 0.952 | report |
| L26 | (c) beta = 0.265, seed 800024 (all2): ergodicity record | report (caption) | sign changes of n1 - n2: 760; sum/p - p_fold/ = 0.0310; rms z of p - p^T = 0.833 | report |
| L27 | parity of P_N(m) (TL3, R3) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L28 | [AHR] Fig. 3 / Fig. 4 (VL5, R3) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L29 | N = 10, beta = 0.2675: f_N(d) vs exact on 10 parity-paired bins, T^2 over 40 seeds (full covariance) | T^2: F(10,30) in two-sided 99.73 %; no abs(z) > 4.48 | F = 1.538 in [0.144, 4.066]? p = 0.175; abs(z) > 4.48: 0; max abs(z) = 2.54; covariance condition number 1.3e+03 | pass |
| L29 | N = 10, beta = 0.2675: max /f_KMC - f_exact/ | report | 3.35e-04 | report |
| L29 | N = 10, beta = 0.2675: same, block errors with cells in quadrature (ignores cell covariance) | diagnostic | chi2 = 85.0, dof = 9, interval [1.2, 27.1], abs(z) > 4: 0 | report |
| L29 | N = 10, beta = 0.275: f_N(d) vs exact on 10 parity-paired bins, T^2 over 40 seeds (full covariance) | T^2: F(10,30) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.530 in [0.144, 4.066]? p = 0.855; abs(z) > 4.48: 0; max abs(z) = 1.63; covariance condition number 2.0e+03 | pass |
| L29 | N = 10, beta = 0.275: max /f_KMC - f_exact/ | report | 1.81e-04 | report |
| L29 | N = 10, beta = 0.275: same, block errors with cells in quadrature (ignores cell covariance) | diagnostic | chi2 = 40.7, dof = 9, interval [1.2, 27.1], abs(z) > 4: 0 | report |
| L29 | N = 8, beta = 0.2675: f_N(d) vs exact on 8 parity-paired bins, T^2 over 40 seeds (full covariance) | T^2: F(8,32) in two-sided 99.73 %; no abs(z) > 4.48 | F = 2.419 in [0.108, 4.299]? p = 0.036; abs(z) > 4.48: 0; max abs(z) = 2.87; covariance condition number 8.4e+02 | pass |
| L29 | N = 8, beta = 0.2675: max /f_KMC - f_exact/ | report | 2.77e-04 | report |
| L29 | N = 8, beta = 0.2675: same, block errors with cells in quadrature (ignores cell covariance) | diagnostic | chi2 = 69.7, dof = 7, interval [0.7, 23.6], abs(z) > 4: 1 | report |
| L29 | N = 8, beta = 0.275: f_N(d) vs exact on 8 parity-paired bins, T^2 over 40 seeds (full covariance) | T^2: F(8,32) in two-sided 99.73 %; no abs(z) > 4.48 | F = 0.970 in [0.108, 4.299]? p = 0.477; abs(z) > 4.48: 0; max abs(z) = 1.60; covariance condition number 2.5e+02 | pass |
| L29 | N = 8, beta = 0.275: max /f_KMC - f_exact/ | report | 1.41e-04 | report |
| L29 | N = 8, beta = 0.275: same, block errors with cells in quadrature (ignores cell covariance) | diagnostic | chi2 = 21.8, dof = 7, interval [0.7, 23.6], abs(z) > 4: 0 | report |
| L30 | barrier sampling (TL3, R3) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L31 | size trend of f_N (TL3, R3) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L32 | barrier vs flip time (optional; needs TL3) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L33 | N = 10: tau_ACF (estimator 1; 5 seeds x T = 10000 tau_exact; 2500 blocks of 20 tau; 72 lags in window) | 182.105000056 within 3 sigma | 183.2586099 +- 8.8 (z = +0.13) | pass |
| L33 | N = 10: tau_ACF vs tau_ens | 3 sigma | z = -0.53 | pass |
| L33 | N = 10: tau_ens (estimator 2, 2000 runs from all1, T = 5 tau_exact, bootstrap over runs) | 182.105000056 within 3 sigma | 206.1534456 +- 43 (z = +0.56) | pass |
| L33 | N = 12: tau_ACF (estimator 1; 5 seeds x T = 10000 tau_exact; 2500 blocks of 20 tau; 71 lags in window) | 267.743658068 within 3 sigma | 267.9621969 +- 11 (z = +0.02) | pass |
| L33 | N = 12: tau_ACF vs tau_ens | 3 sigma | z = -1.00 | pass |
| L33 | N = 12: tau_ens (estimator 2, 2000 runs from all1, T = 5 tau_exact, bootstrap over runs) | 267.743658068 within 3 sigma | 314.7102098 +- 45 (z = +1.03) | pass |
| L33 | N = 4: tau_ACF (estimator 1; 5 seeds x T = 10000 tau_exact; 2500 blocks of 20 tau; 69 lags in window) | 34.2871552761 within 3 sigma | 32.88289925 +- 1.6 (z = -0.86) | pass |
| L33 | N = 4: tau_ACF vs tau_ens | 3 sigma | z = +0.37 | pass |
| L33 | N = 4: tau_ens (estimator 2, 2000 runs from all1, T = 5 tau_exact, bootstrap over runs) | 34.2871552761 within 3 sigma | 30.26260572 +- 6.8 (z = -0.59) | pass |
| L33 | N = 6: tau_ACF (estimator 1; 5 seeds x T = 10000 tau_exact; 2500 blocks of 20 tau; 75 lags in window) | 68.1642505784 within 3 sigma | 71.49793767 +- 3.7 (z = +0.91) | pass |
| L33 | N = 6: tau_ACF vs tau_ens | 3 sigma | z = +0.82 | pass |
| L33 | N = 6: tau_ens (estimator 2, 2000 runs from all1, T = 5 tau_exact, bootstrap over runs) | 68.1642505784 within 3 sigma | 60.53267183 +- 13 (z = -0.59) | pass |
| L33 | N = 8: tau_ACF (estimator 1; 5 seeds x T = 10000 tau_exact; 2500 blocks of 20 tau; 69 lags in window) | 116.590173492 within 3 sigma | 110.7740404 +- 5.3 (z = -1.09) | pass |
| L33 | N = 8: tau_ACF vs tau_ens | 3 sigma | z = -0.01 | pass |
| L33 | N = 8: tau_ens (estimator 2, 2000 runs from all1, T = 5 tau_exact, bootstrap over runs) | 116.590173492 within 3 sigma | 110.9453848 +- 26 (z = -0.22) | pass |
| L34 | N = 40: factor-2 trap, tau_res / tau_ACF | 2 within 3 sigma (4 if the 1/2 were forgotten in tau_res/2) | 2.055 +- 0.224 (z vs 2: +0.25) | pass |
| L34 | N = 40: three estimators (2000 R5 runs; 4516 residences) | 3 sigma pairwise | tau_ACF 7616.2 +- 8.2e+02; tau_ens 8298.9 +- 2.4e+03; tau_res/2 7825.5 +- 1.1e+02; tau_ACF vs tau_ens: z = -0.27, tau_ACF vs tau_res/2: z = -0.25, tau_ens vs tau_res/2: z = +0.20 | pass |
| L34 | N = 80: factor-2 trap, tau_res / tau_ACF | 2 within 3 sigma (4 if the 1/2 were forgotten in tau_res/2) | 2.250 +- 0.197 (z vs 2: +1.27) | pass |
| L34 | N = 80: three estimators (2000 R5 runs; 4164 residences) | 3 sigma pairwise | tau_ACF 1.8943e+05 +- 1.6e+04; tau_ens 1.72e+05 +- 3e+04; tau_res/2 2.1308e+05 +- 3.2e+03; tau_ACF vs tau_ens: z = +0.51, tau_ACF vs tau_res/2: z = -1.42, tau_ens vs tau_res/2: z = -1.36 | pass |
| L35 | N = 100: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 9.835e+05 vs 1.272e+06 (+1.09 sigma) | FAIL |
| L35 | N = 10: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 183.3 vs 185.6 (+0.27 sigma) | pass |
| L35 | N = 120: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 5.65e+06 vs 4.758e+06 (-0.80 sigma) | pass |
| L35 | N = 12: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 268 vs 261.4 (-0.62 sigma) | pass |
| L35 | N = 20: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 870.4 vs 857.7 (-0.13 sigma) | pass |
| L35 | N = 40: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 7616 vs 7633 (+0.02 sigma) | pass |
| L35 | N = 4: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 32.88 vs 32.53 (-0.21 sigma) | pass |
| L35 | N = 60: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 3.495e+04 vs 3.173e+04 (-0.96 sigma) | pass |
| L35 | N = 6: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 71.5 vs 72.77 (+0.35 sigma) | pass |
| L35 | N = 80: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 1.894e+05 vs 1.63e+05 (-1.62 sigma) | FAIL |
| L35 | N = 8: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1 | change < 1 sigma | 110.8 vs 108.2 (-0.47 sigma) | pass |
| L36 | N = 100: error blocks of estimator 1 (20 tau_guess each, fixed before the runs) | >= 10 blocks of >= 10 measured tau (D.4) | 250 blocks of 15.7 tau | pass |
| L36 | N = 100: run length in measured tau (per seed / total), telegraph flips per seed (thresholds +-m*, m* = 37.5 = half the arm tip /m/ = 75) | >= 50 tau and >= 50 flips per run | 785 / 3924 tau; flips 354..414 (sign changes of m 362..418) | pass |
| L36 | N = 10: run length in measured tau (per seed / total), sign changes of m per seed | >= 50 tau and >= 50 flips per run | 9937 / 49685 tau; flips 10728..11220 | pass |
| L36 | N = 120: error blocks of estimator 1 (20 tau_guess each, fixed before the runs) | >= 10 blocks of >= 10 measured tau (D.4) | 125 blocks of 11.9 tau | pass |
| L36 | N = 120: run length in measured tau (per seed / total), telegraph flips per seed (thresholds +-m*, m* = 45 = half the arm tip /m/ = 90) | >= 50 tau and >= 50 flips per run | 296 / 1482 tau; flips 175..210 (sign changes of m 175..210) | pass |
| L36 | N = 12: run length in measured tau (per seed / total), sign changes of m per seed | >= 50 tau and >= 50 flips per run | 9992 / 49959 tau; flips 11396..11518 | pass |
| L36 | N = 20: error blocks of estimator 1 (20 tau_guess each, fixed before the runs) | >= 10 blocks of >= 10 measured tau (D.4) | 500 blocks of 20.5 tau | pass |
| L36 | N = 20: run length in measured tau (per seed / total), telegraph flips per seed (thresholds +-m*, m* = 7 = half the arm tip /m/ = 14) | >= 50 tau and >= 50 flips per run | 2048 / 10239 tau; flips 837..924 (sign changes of m 2100..2282) | pass |
| L36 | N = 40: error blocks of estimator 1 (20 tau_guess each, fixed before the runs) | >= 10 blocks of >= 10 measured tau (D.4) | 500 blocks of 18.6 tau | pass |
| L36 | N = 40: run length in measured tau (per seed / total), telegraph flips per seed (thresholds +-m*, m* = 14.5 = half the arm tip /m/ = 29) | >= 50 tau and >= 50 flips per run | 1859 / 9295 tau; flips 850..932 (sign changes of m 1376..1498) | pass |
| L36 | N = 4: run length in measured tau (per seed / total), sign changes of m per seed | >= 50 tau and >= 50 flips per run | 10427 / 52135 tau; flips 6750..6977 | pass |
| L36 | N = 60: error blocks of estimator 1 (20 tau_guess each, fixed before the runs) | >= 10 blocks of >= 10 measured tau (D.4) | 500 blocks of 20.3 tau | pass |
| L36 | N = 60: run length in measured tau (per seed / total), telegraph flips per seed (thresholds +-m*, m* = 22 = half the arm tip /m/ = 44) | >= 50 tau and >= 50 flips per run | 2030 / 10152 tau; flips 806..870 (sign changes of m 950..1055) | pass |
| L36 | N = 6: run length in measured tau (per seed / total), sign changes of m per seed | >= 50 tau and >= 50 flips per run | 9534 / 47669 tau; flips 8530..9048 | pass |
| L36 | N = 80: error blocks of estimator 1 (20 tau_guess each, fixed before the runs) | >= 10 blocks of >= 10 measured tau (D.4) | 500 blocks of 18.8 tau | pass |
| L36 | N = 80: run length in measured tau (per seed / total), telegraph flips per seed (thresholds +-m*, m* = 30 = half the arm tip /m/ = 60) | >= 50 tau and >= 50 flips per run | 1877 / 9387 tau; flips 817..844 (sign changes of m 855..916) | pass |
| L36 | N = 8: run length in measured tau (per seed / total), sign changes of m per seed | >= 50 tau and >= 50 flips per run | 10525 / 52625 tau; flips 10085..10428 | pass |
| L37 | N = 100: series spacing T/K = tau_guess/40 vs measured tau | T/K <= tau/20 | T/K = 1.929e+04 = tau/51.0 | pass |
| L37 | N = 10: series spacing T/K = tau_exact/40 vs measured tau | T/K <= tau/20 | T/K = 4.553 = tau/40.3 | pass |
| L37 | N = 120: series spacing T/K = tau_guess/40 vs measured tau | T/K <= tau/20 | T/K = 8.374e+04 = tau/67.5 | pass |
| L37 | N = 12: series spacing T/K = tau_exact/40 vs measured tau | T/K <= tau/20 | T/K = 6.694 = tau/40.0 | pass |
| L37 | N = 20: series spacing T/K = tau_guess/40 vs measured tau | T/K <= tau/20 | T/K = 22.28 = tau/39.1 | pass |
| L37 | N = 40: series spacing T/K = tau_guess/40 vs measured tau | T/K <= tau/20 | T/K = 177 = tau/43.0 | pass |
| L37 | N = 4: series spacing T/K = tau_exact/40 vs measured tau | T/K <= tau/20 | T/K = 0.8572 = tau/38.4 | pass |
| L37 | N = 60: series spacing T/K = tau_guess/40 vs measured tau | T/K <= tau/20 | T/K = 887 = tau/39.4 | pass |
| L37 | N = 6: series spacing T/K = tau_exact/40 vs measured tau | T/K <= tau/20 | T/K = 1.704 = tau/42.0 | pass |
| L37 | N = 80: series spacing T/K = tau_guess/40 vs measured tau | T/K <= tau/20 | T/K = 4446 = tau/42.6 | pass |
| L37 | N = 8: series spacing T/K = tau_exact/40 vs measured tau | T/K <= tau/20 | T/K = 2.915 = tau/38.0 | pass |
| L38 | N = 10: log10 tau (KMC tau_ACF) vs [EFGM-L] Fig. 4 reading | +-0.15 | 2.263 +- 0.021 vs 2.26 (diff +0.003) | pass |
| L38 | N = 160: log10 tau vs [EFGM-L] Fig. 4 (7.80) | +-0.15 | R4 at N = 160 not run (scope, user 2026-11-29) | not done (scope) |
| L38 | N = 20: log10 tau (KMC tau_ACF) vs [EFGM-L] Fig. 4 reading | +-0.15 | 2.940 +- 0.048 vs 2.95 (diff -0.010) | pass |
| L38 | N = 40: log10 tau (KMC tau_ACF) vs [EFGM-L] Fig. 4 reading | +-0.15 | 3.882 +- 0.047 vs 3.85 (diff +0.032) | pass |
| L38 | N = 5: log10 tau (exact (no KMC run)) vs [EFGM-L] Fig. 4 reading | +-0.15 | 1.695 +- 0.000 vs 1.70 (diff -0.005) | pass |
| L38 | N = 80: log10 tau (KMC tau_ACF) vs [EFGM-L] Fig. 4 reading | +-0.15 | 5.277 +- 0.037 vs 5.25 (diff +0.027) | pass |
| L39 | N = 100: tau_ACF (estimator 1; 5 seeds x T = 1000 tau_guess; 250 blocks; 93 lags in window) | report | 9.8348e+05 +- 2.6e+05 (26.9 %) | report |
| L39 | N = 120: tau_ACF (estimator 1; 5 seeds x T = 500 tau_guess; 125 blocks; 110 lags in window) | report | 5.6501e+06 +- 1.1e+06 (19.7 %) | report |
| L39 | N = 20: tau_ACF (estimator 1; 5 seeds x T = 2000 tau_guess; 500 blocks; 69 lags in window) | report | 870.41 +- 97 (11.1 %) | report |
| L39 | N = 40: tau_ACF (estimator 1; 5 seeds x T = 2000 tau_guess; 500 blocks; 76 lags in window) | report | 7616.2 +- 8.2e+02 (10.8 %) | report |
| L39 | N = 60: tau_ACF (estimator 1; 5 seeds x T = 2000 tau_guess; 500 blocks; 71 lags in window) | report | 34951 +- 3.4e+03 (9.6 %) | report |
| L39 | N = 80: tau_ACF (estimator 1; 5 seeds x T = 2000 tau_guess; 500 blocks; 75 lags in window) | report | 1.8943e+05 +- 1.6e+04 (8.6 %) | report |
| L39 | stretched exponential ln tau = a + c N^y, N = 20-80 | report y; [EFGM-L]: y drifts upward with N | y = 0.687 (1 sigma 0.559..0.818), chi2 = 2.26 / 1 | report |
| L39 | stretched exponential ln tau = a + c N^y, N >= 20 | report y; [EFGM-L]: y drifts upward with N | y = 0.854 (1 sigma 0.780..0.929), chi2 = 4.71 / 3 | report |
| L39 | stretched exponential ln tau = a + c N^y, N >= 40 | report y; [EFGM-L]: y drifts upward with N | y = 1.131 (1 sigma 0.981..1.280), chi2 = 0.19 / 2 | report |
| L39 | weighted fit ln tau = a + b N, estimator 1, N = 40, 60, 80, 100, 120 | report b | b = 0.08223 +- 0.00237, a = 5.585 +- 0.170, chi2 = 0.95 / 3 | report |
| L40 | [EFGM] Figs. 2b-5b (VL2, R7) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L41 | [AHR] Figs. 9-10 (VL3, R8) | - | not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10 | not done (scope) |
| L42 | L4 reproducibility files (remade by every run): current folder-6 build | current build | 2 of 2 | pass |
| L42 | binary that made the stage-8 run files (user rule: PC build of folder-6 build.bat; the stage-8 build, correction 2026-11-30) | one PC build (Windows) for all files | 3 files: tasep2_plain.exe made by '6) Two-Species BKL Monte Carlo/build.bat' on Windows; exe_sha256 0a6ef648f7c7...; 360 files: tasep2.exe made by '6) Two-Species BKL Monte Carlo/build.bat' on Windows; exe_sha256 7bcea9594de0... | pass |
| L42 | ensemble header R5_N10_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | ensemble header R5_N12_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | ensemble header R5_N40_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | ensemble header R5_N4_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | ensemble header R5_N6_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | ensemble header R5_N80_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | ensemble header R5_N8_b0.15_all1_ensemble.csv: driver, source hash, build, run args | present | missing: none | pass |
| L42 | run-file headers: N, 7 rates, t_warm, T, seed, init, version, flags, driver, build | all present | 345 of 345 complete | pass |
| L43 | captions regenerated by fig_largeN.py | identical | identical | pass |
| L44 | (1) identical content inside folder 8 (36 files: on disk without raw run outputs, plus tracked) | none | none | pass |
| L44 | (2) tracked file outside folder 8 identical to a folder-8 file (142 tracked outside; '-- Plain Codes/txt/' copies excluded, project rules section 5) | none | none | pass |
| L44 | folder 8: no tasep2.c / *.exe / *.o / _v2, _new, _old, copy, (1), final | none | none | pass |
| L44 | one PNG per figure name in figures/ | no duplicates | 6 PNGs, duplicates: none | pass |
| L44 | pre-existing identical tracked files outside folder 8 (not deleted or moved) | report | [['1) One-Species TASEP Exact/Ref Figures/BE_fig15.png', '2) One-Species BKL Monte Carlo/Ref Figures/BE_fig15.png'], ['1) One-Species TASEP Exact/Ref Figures/CMZ_fig2.png', '2) One-Species BKL Monte Carlo/Ref Figures/CMZ_fig2.png']] | report |
| L45 | plain-code identity: TL1_kmc_p_n1n2_N200_YYfig1.png | pixel-identical (bytes may differ in metadata) | byte-identical | pass |
| L45 | plain-code identity: TL2_kmc_shock_profiles_N100_YYfig2.png | pixel-identical (bytes may differ in metadata) | byte-identical | pass |
| L45 | plain-code identity: TL4_kmc_exact_flip_time_vs_N_b0.15.png | pixel-identical (bytes may differ in metadata) | byte-identical | pass |

545 pass, 13 FAIL, 69 reported / not tested.
