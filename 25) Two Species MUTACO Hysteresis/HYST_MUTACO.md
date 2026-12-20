# MUTACO applied to hysteresis loops (stage 25)

Folder: `code/25) Two Species MUTACO Hysteresis/`. Written 2026-12-20 **before any run** (verdict rules below are fixed now).
Reference [MU]: Karadeniz et al., arXiv:2610.04619v2 (MUTACO). Stage 23 [S23] = `23) Two Species MUTACO/` (adapter, B40 profile, baselines).
Rule: MUTACO's search loop is used unchanged (B40: 16 scrambled Sobol + 24 sequential, same non-default policies as S23:
`structural_symmetric_materialization_v1`, `best_ranked_unevaluated_raw_v1`). Only simulators and responses are new.
Claim allowed: "MUTACO [MU] applied to hysteresis-loop responses and to drive design". Not claimed: any change to MUTACO.

## 0. What is new relative to [MU] and [S23]
[MU] matches scalar/summary responses of oscillator systems; [S23] matched spread and follow fraction of the driven TASEP.
Here the response is the **hysteresis-loop area** (one-lobe rule, CLAUDE.md §2) and loop-shape numbers, and in P3 the
unknowns are the **drive** (an inverse-design problem), not the microscopic rates. Also new: noise-free (exact) simulators.

## 1. Common conventions
- Loop area: signed A1 of `tasep2_exact.lobe_areas` (exact) or the C `[phase_summary]` A1 with jackknife error (KMC), divided by N².
  Area orientation is kept (sign changes at the onset); this is the smooth choice.
- Drive: square wave, β1 = β0 − Δβ s, β2 = β0 + Δβ s; α1 = α2 = 1; swap δ (default 1).
- Budget per search: 40 simulator calls. Seeds: root 2 500 000 + target index.

## P1. Exact small N, noise-free, many targets
- Simulator `ExactAreaSimulator`: N = 5 (3⁵ = 243 states; N = 6 costs 1.3 s per point = 40× more, so N = 5 is the documented
  shrink to afford ≥ 30 targets; one N = 6 cross-check call is made, test E2). Half-period Floquet map as stage 14, with δ in the rates
  (`ex.article_rates(β1, β2, 1, δ)`).
- Hidden θ = (δ, β0), domain δ ∈ [0.6, 2], β0 ∈ [0.22, 0.32] (S23 domain). `deterministic = True`.
- Response (20 numbers): A1/N² at τ/N ∈ {1, 2, 3, 4.5, 6, 8, 10, 14, 20, 30} × Δβ ∈ {0.05, 0.1}.
  Held-out τ/N ∈ {1.5, 2.5, 5, 7, 12, 25, 40} (same Δβ) are never used by the search.
- Targets: 30 scrambled-Sobol points (seed 2 500 000) in the inner 80 % of the domain.
- Methods per target, 40 calls each, same first 16 Sobol points: (1) MUTACO B40, (2) Sobol-40 (best observed MAE), (3) scalar BO
  (S23 `bo_propose`: SingleTaskGP on −MAE, qLogNEI), as S23 §H.
- Zero noise is passed to MUTACO as is (no jitter added by us). If its GP fit fails we record the failure; only then a second variant with
  multiplicative synthetic noise 1 % (documented as a separate variant, never mixed in).
- Metrics: e_θ = max over (δ, β0) of |θ̂ − θ*|/range; e_A = rms over held-out τ and Δβ of (A(θ̂) − A(θ*)) divided by rms of A(θ*) over the
  same points; MAE of the 20-response at θ̂ (log10). Uncertainty: median with bootstrap 68 % interval over targets; paired Wilcoxon.

## P2. KMC N = 100 (noisy), area response
- Simulator `AreaKMCSimulator`: folder-6 `tasep2.exe` v1.3, same run lengths as S23 (T = max(200 τ, 2·10⁵), warm-up ≥ 20 periods and
  ≥ 5·10⁴), 10 seeds (inits cycled empty/all1/all2), N = 100, slow bond at N/2.
- Hidden θ = (δ, β0, r), domain δ ∈ [0.6, 2], β0 ∈ [0.22, 0.32], r ∈ [0.1, 1] (S23 §I wide domain).
- Response (10 numbers): A1/N² at τ ∈ {400, 700, 1000, 1500, 2500} (τ/N = 4 … 25) × Δβ ∈ {0.05, 0.1}; seed mean, error = max(seed sem, jackknife).
  Held-out τ ∈ {550, 1200, 2000}.
- Targets: T1 = (0.8, 0.29, 0.7) (the S23 target), T2 = (1.2, 0.26, 0.5). MUTACO B40 and Sobol-40 on each (BO if time allows).
- Metrics: θ̂ − θ* in units of range with the final-GP valley width where available; held-out A(τ) of a fresh 10-seed simulation at θ̂ against y*
  at θ*, with errors.

## P3. Inverse design of the drive
- Fixed model δ = 1, α = 1, r = 1, N = 5 (exact). Hidden **drive** θ_d = (τ/N, Δβ, β0), domain τ/N ∈ [3, 30], Δβ ∈ [0.03, 0.12], β0 ∈ [0.22, 0.32].
- Response (8 numbers): A1/N², spread/N, first-harmonic amplitude |d1|/N and phase lag φ of ⟨n1 − n2⟩, and the four quarter-period means of ⟨n1 − n2⟩/N.
- Targets: 4 Sobol points in the inner 80 % of the domain (seed 2 500 100). MUTACO B40 and Sobol-40.
- Uniqueness: after each run, the exact response is computed on a 13 × 13 × 13 grid; the valley is the set with normalised MAE ≤ 5 % of the
  response standard deviation over the grid. Report the valley's extent per parameter (range units) and the number of connected components
  (simple face-connectivity labelling). Degenerate if any extent > 0.25 or components > 1.
- Optional (only if time remains, else "not tested"): KMC N = 100 on one target.

## P4. Mean-field simulator — not done (decided in advance: time).

## Tests (expected values fixed now)
| id | test | expected |
|---|---|---|
| E1 | my exact A1 (δ = 1) vs stage-14 `floquet_phase`, 6 points | max difference ≤ 1e-12 |
| E2 | my exact A1 vs stage-22 `exact_lk.floquet` (δ ≠ 1: 0.6, 2; N = 4, 2 points) and one N = 6 point vs stage-14 | difference ≤ 1e-9 |
| E3 | same θ twice, exact simulator | bit-identical 20-vector |
| K1 | KMC area reader at N = 5 vs exact N = 5, τ/N = 12, 20, Δβ = 0.1 (10 seeds) | within 3σ, sign equal |
| P1a | MUTACO runs complete 40 observations | ≥ 27 of 30 targets |
| P1b | median e_θ over completed targets | ≤ 0.10 (pass); 0.10–0.25 partial; > 0.25 fail |
| P1c | median e_A | ≤ 0.05 |
| P1d | MUTACO vs Sobol-40 and vs BO: median final response MAE, paired Wilcoxon | MUTACO "better" only if p < 0.05 and median lower; else "no difference shown" |
| P2a | T1, T2: |δ̂ − δ*|, |β̂0 − β0*| ≤ 0.1 range, per target | report count of 4; r: report |
| P2b | held-out A(τ) at θ̂ vs y*: relative rms | ≤ 0.10, with error |
| P3a | design response MAE at θ̂ ≤ 2 % of response std (all 4 targets) | report count of 4 |
| P3b | uniqueness rule above | report per target |

## Verdict rule (fixed now)
"MUTACO applies to hysteresis problems" = P1a, P1b and P1c pass **and** P2b passes on ≥ 1 of 2 targets. "MUTACO is better than baselines" is
claimed only through P1d. Anything else is reported as a failure of the stated kind. No test value or tolerance is changed after seeing data.

## Compute estimate (≤ 2 h total, 20 cores)
P1: ≈ 0.5 s per call; MUTACO GP fits ≈ 5–10 min per run; 30 runs on 8 processes (2 torch threads each) ≈ 40 min. P2: 2 targets × (40 calls × ~6 s
+ GP) ≈ 30 min. P3: 4 runs ≈ 15 min + grids 5 min. If the first P1 run takes > 15 min, targets are reduced to 20 and this is stated.

## Addendum A1 (2026-12-20, after the first runs; the verdict rule above is unchanged)
- First attempt (noise-free target 0, 2 and noise 1 % target 4; files in `data/failed_attempt1/`): MUTACO ended `GP_FIT_FAILED` after
  19-21 observations, on [MU]'s covariance symmetry guard (asymmetry 1e-14 against an effective guard of 3e-15; GP scale 2e-3), or
  "all attempts to fit the model have failed". Sobol-40 and scalar BO ran normally. These two failures count in P1a as failures.
- A2: [MU]'s own declared `GPFitConfig` options are tried on target 4 only (variants vA: recovery policy `graph_m20_sequential_recovery_v1`;
  vB: that plus `task_variance_floor` 1e-4 (`standardized_absolute_v1`); vC: floor 1e-3 alone). The first variant that completes 40
  observations is used for all 30 targets and is named in every table; the source of MUTACO is not patched. P1a counts completion under that variant.
- A2 result (target 4, 1 % noise): vA (graph-M20 profile) COMPLETED 40 obs (e_theta 0.002, 1269 s, 3 concurrent jobs); vC (floor 1e-3, reference scale 6.28, epsilon 8)
  COMPLETED 40 obs (e_theta 0.004, 1316 s); vB (floor 1e-4) PROPOSAL_FAILED at obs 17. **vC is used for the rest** (declared MUTACO options only; it is
  the smallest change). Cost: a run takes ~20 min wall, so the compute budget forces **P1: 10 targets (not 30), P2: target T1 only, P3: 2 targets**;
  P1a threshold is therefore "all completed variant runs reach 40 observations" and the "27 of 30" rule is replaced by "10 of 10". All other rules unchanged.
  Total compute will exceed the 2 h estimate; this is stated in the report.
- A3 (P2, after the first P2 start crashed on NaN): at N = 100 and tau = 400, 700 (below the onset tau/N ~ 6.5) several seeds have no two diagonal
  crossings, so the C jackknife area is NaN. Pooling now uses the finite seeds (>= 3 needed; otherwise area 0 with the typical seed error). The first P2 raw
  folder was deleted. The seed-level area noise at tau <= 1000 is of the size of the signal; this is a finding of the area response, not a code issue.

## Addendum A4 (2026-12-20, second round; rules above unchanged)
Step 1 of the extension list: P1 targets 10-29 with the same variant C (floor 1e-3), same seeds rule, to reach the 30 targets of P1 (the 10 earlier targets 0-9 stay).
Pilot-first rule for the later ideas (loop-shape responses, identifiability map, mean-field simulator, multi-fidelity, condition choice, loop finder, drive type,
defect position, ratchet, other systems): each starts with one cheap pilot; it is continued only if the pilot shows the expected effect, otherwise it is reduced or stopped and reported.
- A4 cut (same day, user: total time 2-3 h): only targets 10-14 of the second P1 round are kept (running, one round); targets 15-29 were stopped before finishing and
  not used. P1 therefore has 15 targets (0-9 and 10-14 if they finish); P2 stays at one target, no second KMC target, no P2 baselines. Spec thresholds unchanged.

## Addendum A5: PRE-REGISTERED confirmation vs scalar BO (written 2026-12-20 before the runs; no extension after looking)
- Why: at 10 targets MUTACO did not beat BO (6/10, p = 0.23); at 15 targets (5 added after seeing that) it did (11/15, p = 0.022). That is optional stopping, so it is confirmed afresh.
- Design: **10 new exact N = 5 targets**, scrambled Sobol targets from root seed 2 600 000 (none of the earlier targets), 1 % noise, same simulator, response (20 areas), domain, B40,
  variant-C GP options (variance floor), same Sobol-40 / scalar BO baselines; seeds seed = 2 600 000 + 1000 (k + 1). Files `conf_P1n_t0..9.json`.
- Test: one-sided paired Wilcoxon on log10 final response MAE (exact response at theta_hat vs the exact target), MUTACO lower than BO, **p < 0.05 and MUTACO median lower -> "MUTACO beats BO confirmed"**;
  otherwise "not confirmed". Also reported: wins/10, median e_theta both methods. If a MUTACO run fails to complete, it counts as a loss (BO wins that target). The 10 targets are final; no more are added.

### A5 result (2026-12-20)
10 fresh targets (root 2 600 000): 9 MUTACO runs completed, 1 ended GP_FIT_FAILED (counted as a loss, as pre-registered). MUTACO beat scalar BO on 7 of 10; median final response MAE
1.1e-6 (MUTACO, completed runs) against 2.5e-6 (BO); median e_theta 0.0074 against 0.017. One-sided paired Wilcoxon with the failed run as a loss: p = 0.25 (failed run as a loss; 9 completed runs only: p = 0.082); **rule p < 0.05 not met -> "MUTACO beats BO: not confirmed"** . Taken together with the earlier 15 targets the direction is the same (MUTACO lower), but the pre-registered
confirmation does not reach significance. The earlier "11/15, p = 0.022" is therefore reported as exploratory.

## Addendum A6: second confirmation (40 targets): NOT RUN, withdrawn (2026-12-20)
A 40-target repeat was written into this spec after A5 and then withdrawn before any result existed (it came from a misreading of "make it 40", which meant the MUTACO budget B40).
Repeating the test right after A5 failed would also be repeated testing. **A5 stays the final word: MUTACO beats scalar BO is not confirmed.** No A6 output exists.

## Addendum A7: second KMC target T3 with baselines (written 2026-12-20, 15:36 local, BEFORE any run; no extension after looking)
- Target T3 = (delta, beta0, r) = (1.5, 0.25, 0.35), N = 100 KMC, slow bond at N/2 (new point, inside the inner 80 % of the P2 domain; T1 = (0.8, 0.29, 0.7) is the first). Seeds: ROOT + 5000 + 100*2 (new, k = 2); target response y* = 10 seeds at theta*.
- Methods: MUTACO B40 (same settings as P1, variance floor: `task_variance_floor_policy = standardized_absolute_v1`, `task_variance_floor = 1e-3`, provenance fields reference scale 6.28, epsilon multiplier 8 as in variant C of A2; the first launch without them was rejected as CONFIGURATION_INVALID after 31 s and relaunched), scalar BO (24 steps after the same first 16 scrambled-Sobol points, as P1),
  Sobol-40 (best observed MAE of 40 scrambled-Sobol points). Each method's theta_hat gets one fresh 10-seed simulation (new seeds) and a 10-seed held-out run at tau in {550, 1200, 2000}.
- Time cap: 1 h for the whole task. MUTACO and BO run first, in parallel; Sobol-40 (its 24 extra points) runs last in the baseline process and is reported "not run" if the cap would be crossed (hard stop of runs at 16:15 local; task started 15:31 local). No restart after the stop.
- Metrics per method: |delta_hat - delta*|/range, |beta0_hat - beta0*|/range, |r_hat - r*|/range; fresh response MAE against y* (with sem-based error); held-out relative rms e_A with error.
- Pass rule (per method, single target, no statistics possible): **recovered** if |delta| and |beta0| errors <= 0.1 range (as P2a) AND e_A <= 0.10 (as P2b). r: reported only.
- Comparison rule: "MUTACO better than a baseline on T3" only if its fresh response MAE is lower than the baseline's by more than 2 sigma of the difference; otherwise "no difference shown". One target is an illustration, not a significance test; no claim about methods in general.

### A7 result (2026-12-20; target T3 = (1.5, 0.25, 0.35), N = 100 KMC; table `data/P2b_report.md`, script `analyze25_p2b.py`)
MUTACO B40 completed 40 observations (938 s); BO 40 calls and Sobol-40 40 points completed (cap not reached; nothing skipped).
| method | d_delta/range | d_beta0/range | d_r/range (report) | fresh response MAE +- err | held-out e_A +- err | recovered |
|---|---|---|---|---|---|---|
| MUTACO | +0.301 | -0.151 | +0.243 | 6.5e-4 +- 2.8e-4 | 0.073 +- 0.015 | **FAIL** (parameters off by > 0.1 range) |
| scalar BO | +0.095 | -0.035 | +0.071 | 5.0e-4 +- 2.6e-4 | 0.045 +- 0.014 | pass |
| Sobol-40 | +0.113 | -0.004 | +0.267 | 6.6e-4 +- 2.7e-4 | 0.026 +- 0.013 | FAIL (delta 0.113) |
Comparison rule (2 sigma on fresh MAE): MUTACO vs BO -0.4 sigma, MUTACO vs Sobol-40 +0.0 sigma: **no difference shown**. All three theta_hat reproduce the response within noise
(MAE ~ 5-7e-4, e_A <= 0.073 <= 0.10), so on this target the area response at N = 100 does not identify (delta, beta0) to 0.1 range: the valley is wider than the parameter tolerance.
MUTACO does not recover T3 and is not better than the baselines; this is one target and no general claim is made. No test value or rule was changed.
