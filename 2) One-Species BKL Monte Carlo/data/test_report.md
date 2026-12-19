## Note: profile pass rule changed after the first full run

The first full run (2026-11-27) judged density profiles with a diagonal chi^2 over the sites
of one run. It produced seven failures: K6 N=50 HD chi2/dof = 4.91, K6 N=50 MC 2.17,
K6 N=100 coex 0.55, K7 a=b=0.5 0.36, K8 N=10 2.93, K8 N=50 3.91, K11 LD 1.89 (no point
beyond 4 sigma; every single-number test passed). Independent seeds showed no bias: over
20 seeds at coex N=100 the per-run diagonal chi2/dof ranged 0.05-4.06; for 20 fresh seeds
at N=50 HD the seed-averaged profile had max|z| = 2.21 and n_mean z rms = 0.97. Cause: the
sites of one run are correlated (shock position, total particle number), so a diagonal
chi^2 is far too narrow. Replaced (KMC_1SPECIES.md Part G) by Hotelling's T^2 with the site
covariance from block profiles, plus "no point beyond 4 sigma"; the diagonal chi2/dof is
still printed as a diagnostic, not a criterion.

Block-length rule v2 (design choices, standard practice, not from the article): tau_int of
the slow observable (n on the open chain, n_half = particles on sites 1..N/2 on the ring)
from its 4096 micro-block means (batch means), Sokal window c = 6, converted to time with
tau = tau_blocks * l_micro * Var(block means) / Var(observable), the variance exact (P(n);
hypergeometric on the ring); accepted if sqrt(2(2W+1)/M) <= 10 %; then L = 10 tau_int,
m = ceil(L/l_micro), B = floor(4096/m); B <= p -> RUN TOO SHORT. Otherwise FALLBACK: m = 20
(B = 204, last 16 micro-blocks unused), result INCONCLUSIVE. Paired tests use m = max over
both runs. Ring: the slow mode is a travelling density wave, so its autocorrelation
oscillates and tau_int underestimates it; there L = 10 max(tau_int, P), with the circulation
period P = N/|1-2 rho|, rho = M/N (no block rule at rho = 1/2). r1 = lag-1 autocorrelation
of the B block means of the slow observable: diagnostic only; INVESTIGATE in AUTO mode if
abs(r1 - 0.55 tau_int/L) > 3/sqrt(B) on the open chain (0.55: our fit, single-exponential
model, design choice), and if abs(r1) > 3/sqrt(B) on the ring.

Changes from rule v1 (same day, after the first T^2 run, in which all 24 profile tests came
out INCONCLUSIVE under v1):
- condition "micro-block length <= tau_int" removed: micro-blocks longer than tau_int are
  already independent, and the batch-means estimate above does not need finer resolution
  (checked: micro-block tau_int agrees with a fine n(t) series within 8 %);
- ring observable n_half instead of site 1: n is conserved on the ring, and a single site
  misses the slow travelling density mode (period N/(1-2 rho) = 250 at N = 100, M = 30),
  which gave r1 = -0.049 > 3/sqrt(4096) (INVESTIGATE) under v1;
- coexistence N = 100 profile runs (K5/K6 and K11) lengthened to T = 2e7, because at
  T = 1e7 the tau_int error was 11 % > 10 %; the 10 % threshold was kept;
- ring block length L = 10 max(tau_int, P): with n_half alone tau_int = 7.3 at N = 100,
  M = 30 (the oscillating autocorrelation cancels in the integral), L = 244 and r1 = -0.129
  (INVESTIGATE); re-binning showed T^2 passing at every block length (p = 0.40-0.64);
- INVESTIGATE flag on the open chain compares r1 with its expected value 0.55 tau_int/L:
  at B = 4096 the bare limit 3/sqrt(B) = 0.047 is below the r1 expected at L/tau = 10-20
  (0.03-0.055), so it fired on correct data (K8 N=10 recheck pair 3, r1 = +0.061).

Block rule used in this report: default rule v2.

| test | expected | measured +/- error | pass/fail |
|---|---|---|---|
| K5 J N=10 LD | J = 0.159967 | 0.159666 +/- 0.00031 (z = -0.96) | pass |
| K6 rho_i N=10 LD | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 2.076 in [0.158, 2.886]? p = 0.023; abs(z)>5.1: 0; diag chi2/dof = 1.90 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=10 LD | 0 | -1e-06 +/- 8.9e-06 (z = -0.11) | pass |
| K5 J N=10 HD | J = 0.159967 | 0.160002 +/- 0.00036 (z = +0.10) | pass |
| K6 rho_i N=10 HD | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 1.097 in [0.158, 2.886]? p = 0.360; abs(z)>5.1: 0; diag chi2/dof = 1.52 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=10 HD | 0 | -1e-06 +/- 9.3e-06 (z = -0.11) | pass |
| K5 J N=10 MC | J = 0.279164 | 0.279277 +/- 0.00021 (z = +0.54) | pass |
| K6 rho_i N=10 MC | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 1.346 in [0.158, 2.886]? p = 0.199; abs(z)>5.1: 0; diag chi2/dof = 1.65 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=10 MC | 0 | 2e-06 +/- 8.6e-06 (z = +0.23) | pass |
| K5 J N=10 coex | J = 0.14654 | 0.146514 +/- 7.5e-05 (z = -0.35) | pass |
| K6 rho_i N=10 coex | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 0.902 in [0.158, 2.886]? p = 0.530; abs(z)>5.1: 0; diag chi2/dof = 2.04 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=10 coex | 0 | -5.55112e-18 +/- 1.6e-06 (z = -0.00) | pass |
| K5 J N=50 LD | J = 0.16 | 0.160204 +/- 0.00032 (z = +0.64) | pass |
| K6 rho_i N=50 LD | T^2: F(50,1998) two-sided 99.73 %; none > 5.1 sigma | F = 1.016 in [0.502, 1.723]? p = 0.443; abs(z)>5.1: 0; diag chi2/dof = 0.73 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=50 LD | 0 | -2e-06 +/- 1.6e-05 (z = -0.12) | pass |
| K5 J N=50 HD | J = 0.16 | 0.159183 +/- 0.00036 (z = -2.28) | pass |
| K6 rho_i N=50 HD | T^2: F(50,1998) two-sided 99.73 %; none > 5.1 sigma | F = 1.058 in [0.502, 1.723]? p = 0.364; abs(z)>5.1: 0; diag chi2/dof = 4.91 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=50 HD | 0 | 3e-06 +/- 2.1e-05 (z = +0.15) | pass |
| K5 J N=50 MC | J = 0.256989 | 0.256932 +/- 0.00015 (z = -0.38) | pass |
| K6 rho_i N=50 MC | T^2: F(50,974) two-sided 99.73 %; none > 5.1 sigma | F = 1.134 in [0.499, 1.740]? p = 0.246; abs(z)>5.1: 0; diag chi2/dof = 2.17 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=50 MC | 0 | -5e-06 +/- 1.9e-05 (z = -0.27) | pass |
| K5 J N=50 coex | J = 0.156916 | 0.156949 +/- 8e-05 (z = +0.41) | pass |
| K6 rho_i N=50 coex | T^2: F(50,769) two-sided 99.73 %; none > 5.1 sigma | F = 1.081 in [0.497, 1.749]? p = 0.329; abs(z)>5.1: 0; diag chi2/dof = 1.12 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=50 coex | 0 | 4e-07 +/- 4.3e-06 (z = +0.09) | pass |
| K5 J N=100 LD | J = 0.16 | 0.160315 +/- 0.00027 (z = +1.15) | pass |
| K6 rho_i N=100 LD | T^2: F(100,924) two-sided 99.73 %; none > 5.1 sigma | F = 0.926 in [0.617, 1.517]? p = 0.682; abs(z)>5.1: 0; diag chi2/dof = 1.03 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=100 LD | 0 | -1.3e-05 +/- 2.3e-05 (z = -0.56) | pass |
| K5 J N=100 HD | J = 0.16 | 0.159997 +/- 0.00027 (z = -0.01) | pass |
| K6 rho_i N=100 HD | T^2: F(100,924) two-sided 99.73 %; none > 5.1 sigma | F = 1.131 in [0.617, 1.517]? p = 0.189; abs(z)>5.1: 0; diag chi2/dof = 0.65 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=100 HD | 0 | 1e-06 +/- 2.9e-05 (z = +0.03) | pass |
| K5 J N=100 MC | J = 0.253611 | 0.253483 +/- 0.00011 (z = -1.12) | pass |
| K6 rho_i N=100 MC | T^2: F(100,309) two-sided 99.73 %; none > 5.1 sigma | F = 0.890 in [0.596, 1.595]? p = 0.751; abs(z)>5.1: 0; diag chi2/dof = 1.17 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=100 MC | 0 | 4e-06 +/- 1.9e-05 (z = +0.21) | pass |
| K5 J N=100 coex | J = 0.15843 | 0.158388 +/- 4.7e-05 (z = -0.90) | pass |
| K6 rho_i N=100 coex | T^2: F(100,355) two-sided 99.73 %; none > 5.1 sigma | F = 1.075 in [0.600, 1.580]? p = 0.315; abs(z)>5.1: 0; diag chi2/dof = 0.18 (diagnostic, not a criterion) | pass |
| K9 J_entry - J_exit N=100 coex | 0 | 1.8e-06 +/- 7.3e-06 (z = +0.25) | pass |
| K2 N=1 LD J | J = 0.15 | 0.149769 +/- 0.00024 (z = -0.96) | pass |
| K2 N=1 LD rho_1 | rho = 0.25 | 0.249493 +/- 0.00069 (z = -0.73) | pass |
| K2 N=1 MC J | J = 0.4 | 0.400361 +/- 0.00047 (z = +0.76) | pass |
| K2 N=1 MC rho_1 | rho = 0.5 | 0.499604 +/- 0.00039 (z = -1.01) | pass |
| K3 ring N=10 M=3 J | J = 0.233333 | 0.233273 +/- 0.00021 (z = -0.28) | pass |
| K3 ring N=10 M=3 rho_i = M/N (p = N-1) | T^2: F(9,2039) two-sided 99.73 %; none > 5.1 sigma | F = 1.517 in [0.138, 3.025]? p = 0.136; abs(z)>5.1: 0; diag chi2/dof = 0.80 (diagnostic, not a criterion) | pass |
| K3 ring N=100 M=30 J | J = 0.212121 | 0.21217 +/- 7.5e-05 (z = +0.66) | pass |
| K3 ring N=100 M=30 rho_i = M/N (p = N-1) | T^2: F(99,273) two-sided 99.73 %; none > 5.1 sigma | F = 0.943 in [0.591, 1.612]? p = 0.628; abs(z)>5.1: 0; diag chi2/dof = 0.91 (diagnostic, not a criterion) | pass |
| K4 N=4 LD P(config), 16 configs | chi2/dof in [0.24, 2.45], none > 5.1 sigma | chi2/dof = 15.6/15 = 1.04; abs(z)>3: 0 (exp. 0.04); abs(z)>5.1: 0; max abs(z) = 1.73; constraint: sum P = 1 | pass |
| K4 N=4 HD P(config), 16 configs | chi2/dof in [0.24, 2.45], none > 5.1 sigma | chi2/dof = 15.9/15 = 1.06; abs(z)>3: 0 (exp. 0.04); abs(z)>5.1: 0; max abs(z) = 2.36; constraint: sum P = 1 | pass |
| K4 N=4 MC P(config), 16 configs | chi2/dof in [0.24, 2.45], none > 5.1 sigma | chi2/dof = 9.7/15 = 0.64; abs(z)>3: 0 (exp. 0.04); abs(z)>5.1: 0; max abs(z) = 1.53; constraint: sum P = 1 | pass |
| K4 N=4 coex P(config), 16 configs | chi2/dof in [0.24, 2.45], none > 5.1 sigma | chi2/dof = 15.2/15 = 1.02; abs(z)>3: 0 (exp. 0.04); abs(z)>5.1: 0; max abs(z) = 1.69; constraint: sum P = 1 | pass |
| K7 N=50 a=0.5 b=0.5 J = ab | J = 0.25 | 0.250184 +/- 8.9e-05 (z = +2.07) | pass |
| K7 N=50 a=0.5 b=0.5 rho_i = a | T^2: F(50,462) two-sided 99.73 %; none > 5.1 sigma | F = 1.138 in [0.493, 1.777]? p = 0.249; abs(z)>5.1: 0; diag chi2/dof = 0.36 (diagnostic, not a criterion) | pass |
| K7 N=50 a=0.3 b=0.7 J = ab | J = 0.21 | 0.209993 +/- 0.0003 (z = -0.02) | pass |
| K7 N=50 a=0.3 b=0.7 rho_i = a | T^2: F(50,1315) two-sided 99.73 %; none > 5.1 sigma | F = 0.929 in [0.500, 1.732]? p = 0.615; abs(z)>5.1: 0; diag chi2/dof = 0.78 (diagnostic, not a criterion) | pass |
| K8 particle-hole N=10 (LD vs HD, paired blocks) | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 2.582 in [0.158, 2.886]? p = 0.004; abs(z)>5.1: 0; diag chi2/dof = 2.93 (diagnostic, not a criterion) | pass |
| K8 particle-hole N=50 (LD vs HD, paired blocks) | T^2: F(50,1998) two-sided 99.73 %; none > 5.1 sigma | F = 1.134 in [0.502, 1.723]? p = 0.243; abs(z)>5.1: 0; diag chi2/dof = 3.91 (diagnostic, not a criterion) | pass |
| K8 particle-hole N=100 (LD vs HD, paired blocks) | T^2: F(100,924) two-sided 99.73 %; none > 5.1 sigma | F = 1.118 in [0.617, 1.517]? p = 0.212; abs(z)>5.1: 0; diag chi2/dof = 0.80 (diagnostic, not a criterion) | pass |
| K8 N=10 recheck, seed pair 1 (seeds 800, 801) | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 2.119 in [0.158, 2.886]? p = 0.020; abs(z)>5.1: 0; diag chi2/dof = 1.00 (diagnostic, not a criterion) | pass |
| K8 N=10 recheck, seed pair 2 (seeds 802, 803) | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 0.442 in [0.158, 2.886]? p = 0.926; abs(z)>5.1: 0; diag chi2/dof = 0.38 (diagnostic, not a criterion) | pass |
| K8 N=10 recheck, seed pair 3 (seeds 804, 805) | T^2: F(10,4086) two-sided 99.73 %; none > 5.1 sigma | F = 0.954 in [0.158, 2.886]? p = 0.482; abs(z)>5.1: 0; diag chi2/dof = 0.40 (diagnostic, not a criterion) | pass |
| K8 N=10 recheck summary (original p = 0.004) | p < 0.01 does not repeat | p = 0.020, 0.926, 0.482 | reported (original p = 0.004 was a chance fluctuation) |
| K10 slope of rms(J - J_exact) vs T, MC N=100 | -0.5 | -0.547 +/- 0.026 (z = -1.80); rms/quoted at T=1e6: 1.09 | pass |
| K11 J_exit N=100 LD: 2 t_warm vs t_warm | difference 0 | -0.000615 +/- 0.00043 (z = -1.42) | pass |
| K11 rho_bulk N=100 LD: 2 t_warm vs t_warm | difference 0 | -0.0013 +/- 0.00082 (z = -1.59) | pass |
| K11 rho_i N=100 LD: 2 t_warm vs t_warm (paired blocks) | T^2: F(100,924) two-sided 99.73 %; none > 5.1 sigma | F = 0.945 in [0.617, 1.517]? p = 0.632; abs(z)>5.1: 0; diag chi2/dof = 1.89 (diagnostic, not a criterion) | pass |
| K11 J_exit N=100 HD: 2 t_warm vs t_warm | difference 0 | -0.000136 +/- 0.00044 (z = -0.31) | pass |
| K11 rho_bulk N=100 HD: 2 t_warm vs t_warm | difference 0 | +3.2e-05 +/- 0.0007 (z = +0.05) | pass |
| K11 rho_i N=100 HD: 2 t_warm vs t_warm (paired blocks) | T^2: F(100,924) two-sided 99.73 %; none > 5.1 sigma | F = 1.028 in [0.617, 1.517]? p = 0.411; abs(z)>5.1: 0; diag chi2/dof = 0.69 (diagnostic, not a criterion) | pass |
| K11 J_exit N=100 MC: 2 t_warm vs t_warm | difference 0 | +0.000384 +/- 0.00016 (z = +2.44) | pass |
| K11 rho_bulk N=100 MC: 2 t_warm vs t_warm | difference 0 | +0.00103 +/- 0.0017 (z = +0.59) | pass |
| K11 rho_i N=100 MC: 2 t_warm vs t_warm (paired blocks) | T^2: F(100,309) two-sided 99.73 %; none > 5.1 sigma | F = 0.900 in [0.596, 1.595]? p = 0.730; abs(z)>5.1: 0; diag chi2/dof = 1.01 (diagnostic, not a criterion) | pass |
| K11 J_exit N=100 coex: 2 t_warm vs t_warm | difference 0 | +6.68e-05 +/- 7.8e-05 (z = +0.86) | pass |
| K11 rho_bulk N=100 coex: 2 t_warm vs t_warm | difference 0 | -0.00496 +/- 0.0064 (z = -0.77) | pass |
| K11 rho_i N=100 coex: 2 t_warm vs t_warm (paired blocks) | T^2: F(100,355) two-sided 99.73 %; none > 5.1 sigma | F = 1.083 in [0.600, 1.580]? p = 0.297; abs(z)>5.1: 0; diag chi2/dof = 0.55 (diagnostic, not a criterion) | pass |
| K12 coex N=100 J_exit: scatter of 20 seeds vs quoted errors | chi2/19 in [0.30, 2.26] | chi2/dof = 23.6/19 = 1.24; std/mean quoted = 1.06 | pass |
| K12 coex N=100 J, mean of 20 seeds | J = 0.15843 | 0.158453 +/- 1.6e-05 (z = +1.42) | pass |
| K12 coex N=100 rho_bulk: scatter of 20 seeds vs quoted errors | chi2/19 in [0.30, 2.26] | chi2/dof = 23.7/19 = 1.25; std/mean quoted = 1.08 | pass |
| K12 MC N=100 J_exit: scatter of 20 seeds vs quoted errors | chi2/19 in [0.30, 2.26] | chi2/dof = 23.4/19 = 1.23; std/mean quoted = 1.07 | pass |
| K12 MC N=100 J, mean of 20 seeds | J = 0.253611 | 0.253574 +/- 2.4e-05 (z = -1.55) | pass |
| K12 MC N=100 rho_bulk: scatter of 20 seeds vs quoted errors | chi2/19 in [0.30, 2.26] | chi2/dof = 10.2/19 = 0.54; std/mean quoted = 0.68 | pass |
| K12 plateau coex J_exit: error at B=20 / max over block lengths | plateau (no criterion; see tau_int check) | B10:8.4e-05 B20:7.7e-05 B40:7.3e-05 B80:9e-05 B160:9.1e-05 B320:8.8e-05 B640:8.9e-05 B1280:9.1e-05 | reported |
| K12 plateau coex n_mean: error at B=20 / max over block lengths | plateau (no criterion; see tau_int check) | B10:0.59 B20:0.53 B40:0.53 B80:0.54 B160:0.48 B320:0.46 B640:0.43 B1280:0.38 | reported |
| K12 plateau coex rho_bulk: error at B=20 / max over block lengths | plateau (no criterion; see tau_int check) | B10:0.0092 B20:0.0082 B40:0.0081 B80:0.0081 B160:0.0072 B320:0.0068 B640:0.0064 B1280:0.0056 | reported |
| K12 coex n_mean: block error (B=20) vs sqrt(2 tau_int Var(n)/T) | ratio 1 within 3 x 0.16 | tau_int = 3647, ratio = 1.07 | pass |
| K13 transient rho_i(t) N=1 LD vs analytic | chi2/dof in [0.50, 1.72], none > 4 sigma | chi2/dof = 29.1/49 = 0.59; abs(z)>3: 0 (exp. 0.13); abs(z)>4: 0; max abs(z) = 1.71; 49 of 50 (site,time) points used | pass |
| K13 transient rho_i(t) N=1 MC vs analytic | chi2/dof in [0.50, 1.72], none > 4 sigma | chi2/dof = 40.6/49 = 0.83; abs(z)>3: 0 (exp. 0.13); abs(z)>4: 0; max abs(z) = 2.07; 49 of 50 (site,time) points used | pass |
| K13 transient rho_i(t) N=4 LD vs exp(Lt)P(0) | chi2/dof in [0.72, 1.33], none > 4 sigma | chi2/dof = 204.5/196 = 1.04; abs(z)>3: 0 (exp. 0.53); abs(z)>4: 0; max abs(z) = 2.96; 196 of 200 (site,time) points used | pass |
| K13 transient rho_i(t) N=4 MC vs exp(Lt)P(0) | chi2/dof in [0.72, 1.33], none > 4 sigma | chi2/dof = 218.9/196 = 1.12; abs(z)>3: 1 (exp. 0.53); abs(z)>4: 0; max abs(z) = 3.14; 196 of 200 (site,time) points used | pass |
| K13 transient rho_i(t) N=10 LD vs exp(Lt)P(0) | chi2/dof in [0.82, 1.20], none > 4 sigma | chi2/dof = 537.3/485 = 1.11; abs(z)>3: 2 (exp. 1.31); abs(z)>4: 0; max abs(z) = 3.36; 485 of 500 (site,time) points used | pass |
| K13 transient rho_i(t) N=10 MC vs exp(Lt)P(0) | chi2/dof in [0.82, 1.20], none > 4 sigma | chi2/dof = 554.6/486 = 1.14; abs(z)>3: 2 (exp. 1.31); abs(z)>4: 0; max abs(z) = 3.86; 486 of 500 (site,time) points used | pass |
| K14 naive J, LD N=100 | J = 0.16 | 0.160189 +/- 0.00033 (z = +0.58) | pass |
| K14 J naive - J bkl, LD N=100 | 0 | -0.000126 +/- 0.00043 (z = -0.30) | pass |
| K14 rho_i naive vs bkl, LD N=100 (paired blocks) | T^2: F(100,924) two-sided 99.73 %; none > 5.1 sigma | F = 0.892 in [0.617, 1.517]? p = 0.762; abs(z)>5.1: 0; diag chi2/dof = 0.65 (diagnostic, not a criterion) | pass |
| K14 cost (recorded, no criterion) | - | naive: 1.02e+08 attempts, 8.57e+07 rejected, 10.8 s; bkl: 1.64e+07 events, 2.14 s | reported |
| K15 --cond vs plain, same seed: J, rho_i, P(n), blocks | bit-identical text | identical = True; extra section rows: [1100] | pass |
| K15 --profile-blocks vs plain, same seed: J, rho_i, P(n), blocks | bit-identical text | identical = True; extra section rows: [4096] | pass |
| K15 --cond --profile-blocks vs plain, same seed: J, rho_i, P(n), blocks | bit-identical text | identical = True; extra section rows: [1100, 4096] | pass |
| K16 reproducibility: same seed twice, all sections but cpu time | bit-identical text | identical = True | pass |
| K17 compact vs teaching version, 8 cases (all options, both methods, ring, transient) | identical output except CPU time | differing cases: none | pass |

Profile tests: block-length rule (paired tests list run 1 / run 2)

| test | mode | tau_int +/- rel. err. | W | L | L/tau_int | B | r1 | notes |
|---|---|---|---|---|---|---|---|---|
| K6 rho_i N=10 LD | AUTO | 11.08 +/- 7% | 976.6 | 244.1 | 22 | 4096 | +0.021 (exp. +0.025) |  |
| K6 rho_i N=10 HD | AUTO | 10.33 +/- 6% | 732.4 | 244.1 | 23.6 | 4096 | +0.022 (exp. +0.023) |  |
| K6 rho_i N=10 MC | AUTO | 9.398 +/- 6% | 732.4 | 244.1 | 26 | 4096 | +0.008 (exp. +0.021) |  |
| K6 rho_i N=10 coex | AUTO | 49.97 +/- 7% | 9766 | 2441 | 48.9 | 4096 | +0.012 (exp. +0.011) |  |
| K6 rho_i N=50 LD | AUTO | 47.37 +/- 7% | 976.6 | 488.3 | 10.3 | 2048 | +0.059 (exp. +0.053) |  |
| K6 rho_i N=50 HD | AUTO | 42.35 +/- 7% | 976.6 | 488.3 | 11.5 | 2048 | +0.031 (exp. +0.048) |  |
| K6 rho_i N=50 MC | AUTO | 93.56 +/- 7% | 1221 | 976.6 | 10.4 | 1024 | +0.060 (exp. +0.053) |  |
| K6 rho_i N=50 coex | AUTO | 1027 +/- 7% | 1.221e+04 | 1.221e+04 | 11.9 | 819 | +0.018 (exp. +0.046) |  |
| K6 rho_i N=100 LD | AUTO | 81.43 +/- 7% | 976.6 | 976.6 | 12 | 1024 | +0.022 (exp. +0.046) |  |
| K6 rho_i N=100 HD | AUTO | 90.24 +/- 7% | 1221 | 976.6 | 10.8 | 1024 | +0.061 (exp. +0.051) |  |
| K6 rho_i N=100 MC | AUTO | 243.9 +/- 10% | 2197 | 2441 | 10 | 409 | +0.018 (exp. +0.055) |  |
| K6 rho_i N=100 coex | AUTO | 4058 +/- 9% | 3.906e+04 | 4.395e+04 | 10.8 | 455 | +0.027 (exp. +0.051) |  |
| K3 ring N=10 M=3 rho_i = M/N (p = N-1) | AUTO | 1.481 +/- 6% | 732.4 | 488.3 | 330 | 2048 | +0.008 (exp. +0.000) | ring: circulation period P = 25, L = 10 max(tau, P) |
| K3 ring N=100 M=30 rho_i = M/N (p = N-1) | AUTO | 7.332 +/- 5% | 488.3 | 2686 | 366 | 372 | -0.034 (exp. +0.000) | ring: circulation period P = 250, L = 10 max(tau, P) |
| K7 N=50 a=0.5 b=0.5 rho_i = a | AUTO | 173.7 +/- 9% | 1709 | 1953 | 11.2 | 512 | +0.034 (exp. +0.049) |  |
| K7 N=50 a=0.3 b=0.7 rho_i = a | AUTO | 64.16 +/- 7% | 976.6 | 732.4 | 11.4 | 1365 | +0.026 (exp. +0.048) |  |
| K8 particle-hole N=10 (LD vs HD, paired blocks) | AUTO | 11.08 +/- 7% / 10.33 +/- 6% | 976.6 / 732.4 | 244.1 | 22 / 23.6 | 4096 | +0.021 (exp. +0.025) / +0.022 (exp. +0.023) |  |
| K8 particle-hole N=50 (LD vs HD, paired blocks) | AUTO | 47.37 +/- 7% / 42.35 +/- 7% | 976.6 / 976.6 | 488.3 | 10.3 / 11.5 | 2048 | +0.059 (exp. +0.053) / +0.031 (exp. +0.048) |  |
| K8 particle-hole N=100 (LD vs HD, paired blocks) | AUTO | 81.43 +/- 7% / 90.24 +/- 7% | 976.6 / 1221 | 976.6 | 12 / 10.8 | 1024 | +0.022 (exp. +0.046) / +0.061 (exp. +0.051) |  |
| K8 N=10 recheck, seed pair 1 (seeds 800, 801) | AUTO | 10.02 +/- 6% / 11.31 +/- 7% | 732.4 / 976.6 | 244.1 | 24.4 / 21.6 | 4096 | +0.040 (exp. +0.023) / +0.017 (exp. +0.025) |  |
| K8 N=10 recheck, seed pair 2 (seeds 802, 803) | AUTO | 12.31 +/- 7% / 10.17 +/- 7% | 976.6 / 976.6 | 244.1 | 19.8 / 24 | 4096 | +0.014 (exp. +0.028) / +0.027 (exp. +0.023) |  |
| K8 N=10 recheck, seed pair 3 (seeds 804, 805) | AUTO | 11.3 +/- 7% / 12.24 +/- 7% | 976.6 / 976.6 | 244.1 | 21.6 / 20 | 4096 | +0.061 (exp. +0.025) / +0.033 (exp. +0.028) |  |
| K11 rho_i N=100 LD: 2 t_warm vs t_warm (paired blocks) | AUTO | 81.43 +/- 7% / 79.73 +/- 7% | 976.6 / 976.6 | 976.6 | 12 / 12.2 | 1024 | +0.022 (exp. +0.046) / +0.018 (exp. +0.045) |  |
| K11 rho_i N=100 HD: 2 t_warm vs t_warm (paired blocks) | AUTO | 90.24 +/- 7% / 75.27 +/- 7% | 1221 / 976.6 | 976.6 | 10.8 / 13 | 1024 | +0.061 (exp. +0.051) / -0.034 (exp. +0.042) |  |
| K11 rho_i N=100 MC: 2 t_warm vs t_warm (paired blocks) | AUTO | 243.9 +/- 10% / 231.1 +/- 10% | 2197 / 2197 | 2441 | 10 / 10.6 | 409 | +0.018 (exp. +0.055) / -0.005 (exp. +0.052) |  |
| K11 rho_i N=100 coex: 2 t_warm vs t_warm (paired blocks) | AUTO | 4058 +/- 9% / 3712 +/- 9% | 3.906e+04 / 3.418e+04 | 4.395e+04 | 10.8 / 11.8 | 455 | +0.027 (exp. +0.051) / +0.016 (exp. +0.046) |  |
| K14 rho_i naive vs bkl, LD N=100 (paired blocks) | AUTO | 81.43 +/- 7% / 86.41 +/- 7% | 976.6 / 976.6 | 976.6 | 12 / 11.3 | 1024 | +0.022 (exp. +0.046) / +0.001 (exp. +0.049) |  |

92 pass, 5 reported; wall time 6 s for 18 fresh runs (224 outputs reused with --reuse)
Runtime reference: a fresh full run (no --reuse) regenerates all 226 runs (K10: 140, K12: 41 incl. the T = 1e7 coexistence seeds, two T = 2e7 coexistence runs, 24 runs with 4096 micro-blocks) in 303 s wall, 1443 s CPU on 18 workers (2026-11-28); a run with --reuse only regenerates the runs whose outputs are missing, hence the much shorter times.
