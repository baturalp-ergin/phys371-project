# MUTACO extensions: pilots (stage 26)

Folder `code/26) Two Species MUTACO Extensions/`. Written 2026-12-20 **before any run**. Follows stage 25 (`HYST_MUTACO.md`, [H25]).
User rule (2026-12-20): total 2-3 h, pilots only, exact simulators only (N <= 6), no scaling up, KMC at most one final check.
All numbers here are exact (no random numbers), so no error bars; the Fisher noise model is stated. These are **information-theory pilots**
(Cramer-Rao bounds from the exact response Jacobian), not new MUTACO runs: they test whether an idea has signal before spending 20-min MUTACO runs.

## Common
- Simulator: `exact_loop` of stage 25 (N = 5, 243 states). Noise model: sigma_j = 0.01 max(|y_j|, rms_j), rms_j = rms of y_j over the domain grid.
- Fisher F = J^T diag(1/sigma^2) J, J by central differences (step 2 % of the range). Cramer-Rao std of parameter p: sqrt([F^-1]_pp) / range_p.
  "Recoverable" at a point: CR std <= 0.05 of the range.
- Domain: (delta, beta0) in [0.6, 2] x [0.22, 0.32] on a 7 x 7 grid; design (tau/N, dbeta, beta0) on 5^3.

## Ideas, predictions, tests (verdicts fixed now)
| id | idea | pilot | expected | pass rule |
|---|---|---|---|---|
| I1 | identifiability map (idea 3) | CR std of (delta, beta0) over the grid, baseline response = 20 areas of [H25] P1 | recoverable on >= 70 % of the grid | report fraction; pass if >= 0.70 |
| I2 | loop-shape responses (idea 2) | add spread/N and |d1|/N at the same 20 conditions (60 numbers) | median CR std smaller by >= 30 % than I1 | pass if reduction >= 30 % |
| I3 | drive design observability + full loop m(t) (idea 2 / full loop) | CR std of (tau/N, dbeta, beta0) with the 8 numbers of [H25] P3; then add 20 samples of d(t)/N | beta0 CR std > 0.25 range on part of the domain (as the valley extent 0.29); adding d(t) cuts the median beta0 CR std by >= 30 % | pass if both |
| I4 | condition-choosing (idea 6) | candidates: tau/N in {1,2,3,4.5,6,8,10,14,20,30,40} x dbeta in {0.03,0.05,0.1} (33 areas); greedy D-optimal choice of 4 conditions vs 4 evenly spaced (tau/N = 2, 6, 14, 40 at dbeta 0.1), at 9 theta points | greedy median CR std (mean of the two params) lower by >= 20 % | pass if >= 20 % |
| I5 | loop finder (idea 7) | onset tau_c/N (first sign change of A1(tau)) and tau at the largest |A1|, N = 4, 5, 6, delta = 1, beta0 = 0.275, dbeta = 0.1; then tau_c/N at the 9 theta points for N = 5 | tau_c/N between 6 and 12 for each N; the N-dependence reported | pass if inside [6, 12] |
| I6 | mean-field as the cheap fidelity (idea 4/5) | no new run: read the stored stage-11 test M39 (`11) .../data` test report): MF onset (linear-fit rule) vs the KMC onset (stage 9 D29, one lobe) at dbeta = 0.1 and 0.05 | within 25 % at dbeta = 0.1 | pass per dbeta if |MF - KMC|/KMC <= 0.25 |
| I7 | defect position, telegraph vs square, ratchet drive, Langmuir rates, other systems (ideas 8-11) | not done (need KMC or new code) | - | not tested; future work |

## Verdict rule
An idea "has signal" only if its pass rule holds. A failed pilot is reported as a negative result and the idea is dropped; nothing is scaled up.
A pass is a statement about **information** (Cramer-Rao), not about MUTACO's search; it says a MUTACO run is worth doing.

## Addendum B1 (2026-12-20, after the pilots; user: "go", time cap 4-5 h)
I8 (real MUTACO test of idea 6, fixed designs only; the MUTACO loop is not modified): for targets 0-7 of stage-25 P1 (same theta*, same noise 1 %, variant-C GP options),
MUTACO B40 with a **4-number response** at (a) the 4 greedy conditions of I4, (b) 4 evenly spaced conditions (dbeta 0.1, tau/N = 2, 6, 14, 40). Metrics as stage 25
(e_theta, held-out e_A, Sobol-40 of the same response as reference). Expected: greedy median e_theta <= even median e_theta (pass if lower and paired Wilcoxon p < 0.05;
otherwise "no difference shown"). The stage-25 20-area result is the third reference (not paired by design).
