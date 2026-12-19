# Test report: tasep2_exact.py version 1.1

Specification: EXACT_2SPECIES.md, Part C. Generated 2026-11-30 16:02:36; runtime 81.4 s; NumPy 2.5.5, SciPy 1.18.1.
One-species reference: tasep1_exact.py version 1.0 (1) One-Species TASEP Exact).

| test | expected | measured | pass/fail |
|---|---|---|---|
| E1 column sums of L (N=1..8, 5 rate sets) | <= 1e-12 | 1.8e-15 | pass |
| E1b nnz(L) = 3^(N-1)(N+6), N=1..10 | exact | equal | pass |
| E2 naive vs fast generator (N=1..5, 5 rate sets) | exactly 0 | 0.0e+00 | pass |
| E3 \|sum P - 1\| (N=4,6,8, 5 rate sets) | <= 1e-12 | 1.1e-16 | pass |
| E3 min P | >= -1e-14 | 2.24e-66 | pass |
| E3 max\|LP\| | <= 1e-12 | 1.2e-15 | pass |
| E4 entry = bond = exit current, both species | <= 1e-12 | 1.9e-14 | pass |
| E5 beta=1: J vs delta Z_{N-1}/Z_N (N=2..8, 4 (alpha,delta)) | <= 1e-13 | 1.7e-15 | pass |
| E6 beta=alpha=delta=1: J vs (N+1)/(2(2N+1)), N=2..8 | <= 1e-13 | 9.4e-16 | pass |
| E6b integer Z_N = C(2N+1,N), Z_{N-1}/Z_N = (N+1)/(2(2N+1)) | exact | equal | pass |
| A.1 caveat: complex b at delta = 2.5, 3 (N=5) | <= 1e-13 | 9.4e-16 | pass |
| E7 alpha2=0: J vs one-species DEHP (N=4,6,8) | <= 1e-13 | 7.5e-16 | pass |
| E7 alpha2=0: rho1(i) vs one-species profile | <= 1e-13 | 9.8e-15 | pass |
| E7 alpha2=0: <n2> | <= 1e-13 | 5.2e-16 | pass |
| E8 alpha=1e6 vs delta J_1sp(beta/delta), N=4,6,8 (sparse LU) | rel <= 1e-6 | 3.3e-07 | pass |
| E9 CP symmetry at beta1=beta2 (P, <n>, J, rho; N=4,6,8) | <= 1e-12 | 1.2e-15 | pass |
| E9b S^2 = 1; S L(r) S = L(swapped r), off-diagonal (generic rates, N=5) | exactly 0 | 0.0e+00 | pass |
| E9b same, diagonal (summation order differs) | <= 1e-15 | 8.9e-16 | pass |
| E10 power iteration vs sparse LU (N=4,6,8, 3 rate sets) | <= 1e-13 | 2.6e-14 | pass |
| E11 Part D reference values (12-digit entries) | <= 1e-10 | 5.1e-13 | pass |
| E11 D.1 profiles rho1(i), N=4,6 (printed to 9 decimals) | same 9 decimals | max dev 4.8e-10 | pass |
| B.6 E1, E2 (ARPACK) vs table, N=4,6,8 (9 decimals) | same 9 decimals | equal | pass |
| B.6 ARPACK vs dense eigvals, N=4,6,8 | <= 1e-10 | 6.8e-14 | pass |
| F.2 ln[P(0)/P(1)], N=4,6,8 (3 decimals) | 0.280, 0.108, 0.045 | 0.280, 0.108, 0.045 | pass |
| G.1 F7 slowest CP-odd rate, beta=0.15, N=4,5,6,8,10 (9 decimals) | Part G table | equal | pass |
| E13 delta=2, alpha=beta=1: \|\|L u\|\|, u = 3^-N (N=2,4,6,8) | <= 1e-15 | 1.1e-18 | pass |
| E13 \|\|P - u\|\| (power iteration) | <= 1e-14 | 0.0e+00 | pass |
| E13 control: delta = 2.01 is not uniform (N=6) | \|\|L u\|\| >> 1e-15 | 2.7e-05 | pass |
| E12 Floquet lambda1 = 1 (N=6, tau=10..120) | <= 1e-9 | 7.3e-15 | pass |
| E12 max\|P(tau) - P(0)\| | <= 1e-12 | 2.5e-15 | pass |
| E12 max\|P(tau/2) - S P(0)\| | <= 1e-12 | 1.2e-15 | pass |
| E12 max\|<n1>(t+tau/2) - <n2>(t)\| | <= 1e-12 | 3.0e-14 | pass |
| E12 E.4 table (\|lambda2\| 4 digits, rest 6 decimals) | same digits | equal | pass |
| E12 expm_multiply vs dense expm (N=6, tau/2=15) | <= 1e-12 | 3.8e-17 | pass |
| E.3 lobe areas \|A\| (tau=30,120,300; 5 decimals) | 0.00529, 0.07879, 0.07944 | 0.00529, 0.07879, 0.07944 | pass |
| E.3 lobes equal and opposite: max\|A1 + A2\| | <= 1e-12 | 2.6e-13 | pass |
| E14 floquet_schedule = floquet, square wave (N=6, tau=10..120): max\|P(c,t_i)\| diff | <= 1e-12 | 4.8e-15 | pass |
| E14 same: max\|Floquet multipliers\| diff (3 leading) | <= 1e-12 | 0.0e+00 | pass |

38/38 passed.

Notes. Steady states use uniformised power iteration (B.3), except E8 (alpha = 1e6) and the E10 reference, which use sparse LU: at alpha = 1e6 the uniformisation constant is ~1e6 while the slow modes are O(1), so the otherwise excellent power iteration would need ~1e6 sweeps (a stiff problem). Power-iteration stopping rule: estimated L1 tail d r/(1-r) < 1e-14, r = median of the last 5 step ratios (B.3, revised 2026-11-28); E10 tolerance 1e-13 (revised the same day); guards of B.3 (start vector returned if ||LP||_inf <= 1e-15; raise when stalled or r > 0.9999). E9b is an extra check, not in the specification. Values that the specification prints with fewer than 12 digits are tested by rounding to the printed digits.
