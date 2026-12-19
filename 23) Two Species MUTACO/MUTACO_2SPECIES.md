# Two-species TASEP as a MUTACO inverse problem (stage 23)

Folder: `code/23) Two Species MUTACO/`. Status: **approved 18 Dec (with fixes below)**. Small extension (2 figures, ≤ 1 h compute). Execution: no intermediate STOPs once approved (Batur's standing rule); STOP only on a real problem.
Reference [MU]: Karadeniz, Korkmaz, Turhan, Tekin & Keser, "MUTACO: Simulator-Efficient Response Matching in
Stochastic Nonlinear Systems", arXiv:2610.04619v2; code github.com/aydinCkeser/MUTACO (BSD-3), installed in
`code/.venv_mutaco` (torch 2.12.1 CPU, botorch 0.18.1, gpytorch 1.15.2, mutaco 0.1.0.dev0; wheel in `code/mutaco_setup/`).

## 0. Question and claim
Which microscopic parameters of the driven bridge can be recovered from its macroscopic driven response, with a
simulation budget of 40 KMC calls? We use [MU]'s own search loop unchanged; we only write the simulator adapter.
Allowed claim: "We applied MUTACO [MU] to the two-species TASEP." Not claimed: any improvement of MUTACO.

## A. Physics and predictions (before any run)
Map onto [MU] (their Sec. II): hidden parameters θ = (δ, β₀, r) ↔ their (μ_W, μ_K, μ_A, CV_K); driving conditions
(τ/N, Δβ) ↔ their (F, Φ); response y(θ) ↔ their (⟨ω̄⟩, ⟨M⟩).
- δ = swap rate (couples the species; sets the flip time τ_K and thus the onset) — expected **identifiable**.
- β₀ = mean exit rate (sets the distance from the symmetry-breaking boundary, the shock speed and the spread) —
  expected **identifiable**.
- r = slow-bond rate at b = N/2 — expected **weakly or non-identifiable** near r* = 0.7: the bridge is boundary-limited
  (bond capacity r/(1+r)² ≥ current ≈ 0.2), consistent with the stage-21 SB result (to be re-checked in test M2).
  If confirmed, this is the physics result: the bulk defect is invisible to boundary-driven responses.
- Known risk for [MU]: the response has a sharp onset near τ/N ≈ 6.5 and non-Gaussian flip statistics; [MU] assumes a
  smooth GP response and Gaussian noise (their Sec. VII). Report honestly if the GP fit is poor there.

## B. Setup (documented choices, approve or change)
| item | choice | reason |
|---|---|---|
| domain | δ ∈ [0.6, 2], β₀ ∈ [0.22, 0.32], r ∈ [0.4, 1] (identity transform, as [MU] requires) | δ ≤ 0.5 jams (stage 22: current ≈ δ/4, no hysteresis), a discontinuity outside the smooth-GP assumption; β₀ ≤ 0.32 keeps away from the HL boundary ≈ 0.33; β₀ − Δβ > 0 |
| response (20 numbers, as [MU]) | spread Δ̄/N and follow fraction P_f at τ ∈ {220, 390, 700, 1250, 2240} (τ/N = 2.2, 3.9, 7.0, 12.5, 22.4) × Δβ ∈ {0.05, 0.1}; each = mean over the 3 seeds | spread = paper observable (the project rules §2, 100 phase points); P_f ≈ their sync order parameter; grid spans the onset; τ = stage-16 Q1 points so M2 compares P_f directly (fix 2) |
| one call | N = 100, 3 seeds (inits empty, all1, all2; MT seeds derived from the [MU] context), 10 (τ, Δβ) points → 30 KMC tasks, T = max(200 τ, 2×10⁵) (periods rounded up to a multiple of 20 blocks) after warm-up ≥ 20 periods and ≥ 5×10⁴ (stage-9 rule) | quick mode; seeds give the noise level; estimate ≈ 4×10⁸ events ≈ 20–40 s wall per call |
| KMC | folder-6 `tasep2.exe` v1.3 (the exe stage 21 used) by relative path; `--drive β0 Δβ τ`, `--slow-bond 50 r`, δ = positional argument 6, α1 = α2 = 1 | no new C code |
| hidden target | θ* = (0.8, 0.29, 0.7) (interior, away from the jam boundary); target y* = one separate call at θ* (purpose "target", own seed) | one illustrative target, as their Fig. 3; [MU] needs a fixed physical target vector |
| MUTACO profile | their B40 profile: 16 scrambled Sobol + 24 sequential, root seed 2 300 000, CPU, float64; transform z-score ddof 1, floor 1e-12; GP task-diagonal Gaussian (correlated multitask); acquisition scrambled-Sobol raw 64, restarts 4, 8 iterations, lr 0.05, α 0.1, τ_int 1e-8, β 2; recommendation `continuous_posterior_mean_physical_l1_mae` | paper settings |

## C. Steps (model per step)
1. **S1 adapter + timing** (Opus medium): `mutaco23.py` = class with `capabilities` and `evaluate(θ, context)` (seed
   from the context) that runs the 30 KMC tasks on 14 workers and returns the 20-vector; time one call. STOP.
2. **S2 forward response + sensitivity** (Sonnet medium): y(θ) at θ*, (1.0, 0.275, 0.9) and (1.5, 0.25, 0.55); central
   differences ±10 % of each parameter range (±0.14, ±0.010, ±0.06) at those 3 points → 21 calls, all inside the domain. STOP.
3. **S3 MUTACO B40 on θ*** (Sonnet medium): run [MU] `run_sequential`; save observations, recommended θ̂, final GP. STOP.
4. **S4 figures + report** (Opus medium). STOP.

## D. Run time (14 workers; one call ≈ 0.5–1 min wall, timed in S1)
S2 = 21 calls ≈ 10–20 min; S3 = 40 calls ≈ 20–40 min (+ GP fits < 5 min); total ≤ 1 h. If one call > 1.5 min: N = 50
or T = 100 periods (ask first).

## E. Tests
| id | test | expected |
|---|---|---|
| M1 | adapter: same θ and seed twice | identical 20-vector |
| M2 | adapter at (δ, β₀, r) = (1, 0.275, 1): (a) spread vs stage-15 SP1 (Δβ = 0.1, τ = 190, 360, 690, 1340, 1860; one extra call on that grid); (b) P_f vs stage-16 Q1 raw runs (same reader) at the 10 response points | agree within 2σ (15 comparisons: at most 1 in 10 beyond 2σ, none beyond 3σ) |
| M3 | noise: seed sem per component vs response range over the 21 S2 calls; S/N_p = ‖y(θ+h_p) − y(θ−h_p)‖ / ‖√2 σ‖ (mean over the 3 points) | report; S/N ≥ 3 for δ, β₀ |
| M4 | sensitivity norms (as [MU] Fig. 10), derivative in range-normalised θ | ‖∂y/∂δ‖, ‖∂y/∂β₀‖ ≫ ‖∂y/∂r‖ (≫ read as ratio ≥ 3; prediction, report either way) |
| M5 | B40: response MAE of a fresh simulation at θ̂ vs target y* | ≤ 2 × seed noise (mean over components of the sem of the 3-seed mean) (report-type) |
| M6 | recovered θ̂ − θ* per parameter, in units of the range | δ, β₀ ≤ 0.1; r: report (expected larger) |
| M7 | θ* passes [MU]'s compatibility test under the final GP (`evaluate_confidence_geometry`, latent posterior, β = 2) | pass |

## F. Figures (PNG 300 dpi, `figures/`)
- **MU1 "The bridge as a MUTACO problem"**: (a) Δ̄/N and P_f vs τ/N, two Δβ, three θ, seed bands (as [MU] Fig. 2);
  (b) sensitivity norms per parameter at the 3 points (as [MU] Fig. 10).
- **MU2 "MUTACO reconstruction"**: (a) target vs simulated response at θ̂ (as [MU] Fig. 3); (b) θ̂ vs θ* per parameter,
  normalised to the range, with the 16 + 24 evaluated points shown in the (δ, β₀) plane.

## F2. Spec fixes before the run (18 Dec, Batur: "make sure no mistakes left then start")
1. KMC path: `tasep2_v13.c` does not exist; stage 21 used folder-6 `tasep2.exe` v1.3 (same options). 2. Response τ grid moved to the
stage-16 Q1 points nearest the old {2, 4, 7, 12, 20} N so P_f has a direct reference; SP1 has no Δβ = 0.05 and no series, so M2 is split.
3. P_f for the square wave = fraction of half-periods whose end sign of m = n1 − n2 equals the favoured sign of that half (stage-21
`tg_run` rule, ties ½; half ends and favoured sign from stage-16 `protB.half_index`, `favoured`). 4. Warm-up also ≥ 5×10⁴ (stage-9 rule).
5. Target y* from one separate simulation at θ*. 6. M2–M5, M7 metrics made explicit (multiple-comparison rule for M2).
Calls: 2 (M1) + 2 (M2) + 21 (S2) + 1 target + 40 (B40) + 1 fresh (M5) = 67.

## F3. Run notes (18 Dec): S1, S2 done; S3 STOPPED after 3 attempts
- One call ≈ 5 s wall on 14 workers (spec estimate 20–40 s). S1: M1 pass, M2 pass (15/15 within 2σ). S2: 21 calls, 113 s.
  M3 FAIL (β0 S/N 2.2 < 3; δ 3.0; r 0.9), M4 report: norms δ 0.82, β0 0.69, r 0.27 (ratio 2.5 < 3).
- S3 run 1: GP fit failed at obs 27 on MUTACO's absolute covariance-symmetry guard (asymmetry 2.9e-10 > 1e-10, relative 6e-11).
  Run 2 (`covariance_validation_policy = structural_symmetric_materialization_v1`): stopped at obs 20 on an exact-duplicate
  proposal. Run 3 (+ `duplicate_policy = best_ranked_unevaluated_raw_v1`): "All attempts to fit the model have failed" at obs 27.
- Root cause (run 3 data): component P_f(Δβ = 0.1, τ = 2240) = 1.000 exactly in 24 of 27 observations (saturated); the other 3 are corner
  points. After z-scoring, this task is a constant plus 3 outliers, so its GP task noise collapses. P_f(0.1, 1250) is close (3 ties).
  Proposed fix (needs approval): drop or replace the saturated P_f(0.1, 2240) channel (e.g. use mean |n1 − n2|/N there), then rerun S3.
- **Proposed change, run pending Batur's final OK (coordinator brief 18 Dec 16:23):** (1) channel P_f(0.1, 2240) → Q = ⟨|n1 − n2|⟩/N
  at the same point (protA `one_run` Q, seed sem); still 20 responses. (2) 10 seeds per point (inits cycled empty/all1/all2), y* also
  10 seeds; S1 (M1, M2) stays as run with 3 seeds. (3) S2 and S3 rerun; S3 keeps the run-3 MUTACO options (structural symmetry check,
  `best_ranked_unevaluated_raw_v1`); MUTACO source not patched. (4) New report check SAT: per component, fraction of S2 + S3 observations
  at an exact bound and std across observations vs median seed sem. M3 tolerance unchanged.

- Run 4 (F3 change, 18 Dec): S3 COMPLETED (40 obs, 865 s); M3 now passes (10 seeds); M7 FAIL: θ* and θ̂ both incompatible
  (‖r‖² 4.0 vs ρ² 0.63). Hypothesis: the latent radius omits the seed noise of y*. **M7b** (report-type, added after the fail,
  coordinator 18 Dec): same test with ρ² + ‖σ*‖² (σ* = seed sem of y* in z-units of the frozen transform); M7 stays as recorded.
  Result: M7b also fails (‖σ*‖² = 0.23 only), so the noise hypothesis is refuted. Diagnosis: one component, P_f(Δβ 0.1, τ 1250)
  (≈ 0.99, a steep near-saturated step), carries 3.2 of the 4.0 residual (1.8 z-units, GP mean vs y*); next P_f(0.05, 2240) 0.4.
  The smooth GP cannot follow that step; nearest observation to θ* is 0.21 range away (max norm).

## H. MU3 benchmark: does MUTACO beat equal-budget baselines? (Batur 18 Dec: "compare it with other methods and say whether it survives")
- Targets: T1 = θ* = (0.8, 0.29, 0.7) (reuses the S3 run); T2 = (1.2, 0.315, 0.8) (near the HL boundary); T3 = (0.65, 0.26, 0.9)
  (near the jam boundary). y* = one 10-seed call per target (seeds ROOT+1, +11, +21).
- Methods, 40 calls each, same 16-point initial design per target (MUTACO's own scrambled Sobol for that target; the 16 initial
  responses of the MUTACO run are reused, not re-simulated):
  (1) MUTACO B40 as S3. (2) Sobol-40: the same scrambled Sobol engine and seed drawn to 40 points (first 16 identical);
  θ̂ = best observed physical MAE ([MU] `recommend_best_observed_physical_mae`). (3) Scalar BO: BoTorch `SingleTaskGP` on
  −MAE (physical), `qLogNoisyExpectedImprovement`, q = 1, raw 64, restarts 4 (MUTACO's acquisition budget), 24 rounds; θ̂ = best
  observed MAE. Not run: [MU]'s composite MC-NEI comparator (`mutaco.comparators`), because the installed runner has no hook for it
  and the package ships no scalar qLogNEI; (3) is the standard scalar BO it stands for (documented choice).
- Metrics per run: (i) primary: MAE of a fresh 10-seed call at θ̂ vs y* ([MU] Eq. 31), error √Σ(σ_f² + σ*²)/20; noise floor
  F = mean_j √(2/π)·√(σ_f,j² + σ*,j²) (the expected MAE at θ̂ = θ*); (ii) |θ̂ − θ*|/range per parameter; (iii) M7, M7b (MUTACO only);
  (iv) best observed MAE vs calls 16/24/32/40 (from logs, no extra calls).
- **Verdict rule (fixed before running):** MUTACO survives if its fresh MAE is ≤ both baselines on ≥ 2 of 3 targets and within
  2F on those targets; otherwise it does not survive.
- Runs: part A = MUTACO T2, T3 (`mutaco23.py s4a`, ~30 min); part B = Sobol + BO × 3 (`s4b`, 144 calls + 6 fresh, ~35 min).
- Tests: M8 every run has 40 observations; M9 every fresh MAE has a finite seed error > 0; M10 verdict computed by the rule above.
  Figure MU3: (a) fresh MAE per target × method, noise floor as a band; (b) |θ̂ − θ*|/range per parameter × method; (c) best MAE vs calls.
- Caveat: "≤" comparisons are not significance tests.
- **Extension (Batur 18 Dec 18:09: "honestly compare all 4 … show failure or not … do not fit anything"; written before the new runs):**
  (4) ABC: rejection ABC on the same 40 Sobol simulations (no extra calls): distance = physical MAE to y*, keep the 10 nearest
  (25 %), Epanechnikov weights with bandwidth = 10th distance; θ̂ = weighted posterior mean, posterior std reported per parameter;
  then the same fresh check. (NPE via `sbi` only if Batur approves the install; not installed now.) No regression adjustment
  (20 summaries > 10 accepted points). Repeatability: T1 again with MUTACO root seeds 2 300 001 and 2 300 002 for all 4 methods
  (same y*; new Sobol design per root seed). No channel swaps or response changes; M7/M7b failure reported as a finding.
  **Verdict rule (4 methods):** MUTACO survives if its fresh MAE is ≤ all 3 baselines on ≥ 2 of 3 targets (root seed 2 300 000)
  AND, on T1, its mean fresh MAE over the 3 root seeds is below each baseline's mean by more than the larger of the two
  standard errors over seeds (sd/√3). Otherwise it does not survive. Part C = repeatability runs (`s4c`, ~55 min).

- **Run notes (19 Dec, resume at normal priority, Batur):** the interrupted T2 run was restarted from its first call (same seeds).
  Runs are independent, so `mutaco23.py s4r <run id 1-5>` does one run (MUTACO, then Sobol and BO); two run side by side with 7
  workers each (seeds are per task, so worker count does not change results). Raw output of each MUTACO run now has its own folder.
  Search settings, targets, seeds and the verdict rule are unchanged.
- **Figure MU4 (valley, no extra simulations):** predicted physical MAE to y* from the final MUTACO GP on a 41 × 41 × 13 grid, minimised
  over the third parameter, with the contour at map minimum + F (the minimum itself can lie above F). T2, T3 and the repeats save the map from the live GP; S3's GP was not saved, so T1 uses a refit of its 40
  stored observations (`s4v`; ‖r‖² 4.37 vs 4.01, ρ² 0.639 vs 0.630, prediction at θ̂ within 0.0053): same valley, not bit-identical.

- **NPE (19 Dec, written before any NPE or ABC result; also the F3 record of the install):** `sbi` 0.28.0 installed from PyPI into `.venv_mutaco`
  (Batur delegated the choice 18 Dec 21:37 UTC: "whatever u think is more logical just start and do"), every package already
  present pinned (torch 2.12.1, botorch 0.18.1, gpytorch 1.15.2 unchanged). Method (5) NPE: `sbi.inference.NPE` with sbi defaults
  (MAF, sbi's own z-scoring, 10 % validation, early stopping), uniform prior on the domain, trained on the same 40 Sobol simulations as
  ABC; 10 000 posterior samples at y*; θ̂ = posterior mean, std reported; one fresh call. Training seed = ROOT + 10000·run + 6000; 4 more training
  seeds give the spread of θ̂ over training (no simulator calls; not used for θ̂). No tuning.
  **Verdict:** the rule above is unchanged and "each baseline" means all of Sobol, scalar BO, NPE and ABC (the strictest reading);
  the report also says whether dropping ABC or NPE would change it.

- **Results (19 Dec, all 5 runs complete, 25/25 with 40 observations).** Fresh MAE ± seed error (response units):

  | run | MUTACO | Sobol | scalar BO | NPE | ABC | F |
  |---|---|---|---|---|---|---|
  | T1 | 0.0050 ± 0.0013 | 0.0099 ± 0.0013 | 0.0052 ± 0.0012 | 0.0263 ± 0.0013 | 0.0056 ± 0.0012 | 0.0042 |
  | T2 | 0.0030 ± 0.0013 | 0.0033 ± 0.0012 | 0.0036 ± 0.0013 | 0.0043 ± 0.0013 | 0.0128 ± 0.0013 | 0.0042 |
  | T3 | 0.0036 ± 0.0012 | 0.0120 ± 0.0012 | 0.0071 ± 0.0012 | 0.0491 ± 0.0013 | 0.0203 ± 0.0014 | 0.0037 |
  | T1, mean of 3 root seeds ± sd/√3 | 0.0042 ± 0.0004 | 0.0077 ± 0.0015 | 0.0045 ± 0.0010 | 0.0194 ± 0.0035 | 0.0076 ± 0.0011 | |

  **Verdict (rule above): MUTACO does not survive.** Part (i) holds (lowest MAE on 3 of 3 targets); part (ii) fails against scalar BO only
  (T1 advantage 0.0003 < scatter 0.0010). Dropping ABC or NPE does not change it.
- **Where MUTACO failed:** (1) no advantage over scalar BO on T1 beyond run-to-run scatter (BO is better on root seed 2 300 001);
  (2) r is not recovered: error +0.50, +0.29, +0.31 of the range on T1, −0.36 on T2, −0.21 on T3, and the valley maps are open over the
  full r range; (3) M7/M7b fail in 4 of 5 runs (pass on T3 only); (4) on T2 no sequential call beat the best initial point.
- **Caveats:** T1 and T2 fresh MAEs are near F, so most differences there are within error; only T3 separates MUTACO from scalar BO (≈ 2σ, one run).
  r* of T1 is the centre of the domain, so the small r errors of NPE and ABC on T1 are the prior mean, not information (their r std 0.13–0.18,
  uniform prior 0.173). NPE has 36 training + 4 validation simulations, far below its usual use; θ̂ = posterior mean can fall off a curved valley.

## I. Observability threshold of the slow bond (written 19 Dec 2026, before any run of this section; Batur 11:05 UTC: "do it please. both")
**Question.** MUTACO never recovers r (§H). Our explanation (§A): the bridge is boundary-limited, so the response ignores the slow bond until
the bond becomes the bottleneck. This section tests that explanation and can refute it.
- **Physics.** Mean-field capacity of a bond with rate factor r: j_max(r) = r/(1 + r)² (densities 1/(1+r) and r/(1+r) on the two sides).
  It limits the flow when j_max(r) < J, J = per-species current: r_c = [1 − 2J − √(1 − 4J)]/(2J). J ≈ 0.16 (stage 21) gives r_c ≈ 0.25.
  r_c is also computed from our own period-mean J1 at the base point. Assumptions: one-species formula (exact projection only for δ = 1; here
  δ = 0.8), MF capacity, period-mean J.
- **Predictions.** (P1) S/N_r < 1 for r ≥ 0.4 and > 3 for r ≤ r_c. (P2) On the wide domain r ∈ [0.1, 1] MUTACO recovers r* = 0.2 within 0.1 of
  the r range (|r̂ − r*| ≤ 0.09) but not r* = 0.7 (control). If S/N_r does not rise near r_c, the boundary-limited explanation is wrong and we say so.
- **Known weak points of P1, stated in advance.** (i) The drive raises one exit rate to β₀ + Δβ = 0.34 or 0.39 for half of each period; the
  low-density current β(1 − β) = 0.224 or 0.238 then gives r_c ≈ 0.52 or 0.64, so a gradual, earlier onset is possible. (ii) S/N of a pure-noise
  difference is ≈ 1 by construction, so "S/N < 1" means "no signal", not "small signal", and values slightly above 1 can be noise.
  (iii) A prediction that uses h = 0.03 cannot be compared in size with M3 (h = 0.06).
- **Runs.** (a) `s5a`: δ = 0.8, β₀ = 0.29, r ∈ {0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.55, 0.70, 0.85, 1.00}, at each the 20-vector at r and r ± 0.03
  (30 calls, 10 seeds, same adapter and channels; r = 1.03 is a slightly fast bond, allowed by BKL); S/N_r = ‖y(r+h) − y(r−h)‖ / √Σ(σ₊² + σ₋²) as in M3;
  J1, J2 = period means over the run, averaged over the 10 drive points. Seeds ROOT + 70 000 + call index. (b) `s5b w1 | w2`: B40 on δ ∈ [0.6, 2],
  β₀ ∈ [0.22, 0.32], r ∈ [0.1, 1], root seed and settings of S3; W1 θ* = (0.8, 0.29, 0.2) (own y*), W2 θ* = (0.8, 0.29, 0.7) (y* of S3); fresh call at θ̂;
  valley maps from the live GPs. No tuning.
- **Budget curves (no runs).** Best **observed** physical MAE to y* after n = 1…40 calls, from the logged MU3 runs: MUTACO, Sobol, scalar BO. NPE and ABC use
  the Sobol simulations, so they share its curve. The **fresh** MAE at the final θ̂ (40 calls) is shown as a separate marker for all five
  methods; the GP-recommended θ̂ at 16, 24, 32 calls was never simulated, so no fresh curve exists. T1 = mean over 3 root seeds, band = sd/√3.
  The observed best is the minimum of noisy values and therefore slightly optimistic.
- **Tests.** M11 r-scan complete (30 calls) with finite errors; M12 P1 (report-type); M13 P2 (report-type); M14 r_c from measured J1 against 0.25 (report).
- **Figures.** MU5 budget curves (T1–T3). MU6: (a) S/N_r vs r, (b) J1 vs r with j_max(r), (c) r̂ vs r* on the wide domain with the valley range of r.
  MU7: valley maps of W1 and W2 (as MU4).

- **Results (19 Dec; s5a 326 s on 14 workers, s5b 2 runs side by side 1370 s).**

  | r | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 0.40 | 0.55 | 0.70 | 0.85 | 1.00 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | S/N_r | 9.1 | 12.9 | 15.7 | 16.5 | 12.7 | 2.7 | 0.7 | 0.7 | 1.1 | 0.7 |
  | J1 | 0.0689 | 0.0960 | 0.1187 | 0.1369 | 0.1479 | 0.1529 | 0.1527 | 0.1524 | 0.1531 | 0.1529 |
  | J1/j_max | 0.83 | 0.85 | 0.85 | 0.86 | 0.83 | 0.75 | 0.67 | 0.63 | 0.62 | 0.61 |

  - **P1 (M12): fails as written, the mechanism holds.** S/N > 3 for all r ≤ r_c and noise level for r ≥ 0.55, but r = 0.40 gives 2.7 (predicted < 1);
    1.1 at r = 0.85 is noise level. The switch-on lies between r = 0.30 and 0.55, above r_c = 0.231 ± 0.001 (M14, from J1 = 0.1524 at r = 0.7).
    It coincides with the current: J1 is flat (0.153) for r ≥ 0.4 and falls below. So the bond is seen when it starts to limit the current.
  - **Why above r_c (post hoc, not a prediction):** when the bond limits, the measured current is only ≈ 0.85 j_max, so MF overestimates the capacity;
    0.855 j_max(r) = 0.153 gives r ≈ 0.30. The peak-current argument (i) may add to the early onset; not separated here.
  - **P2 (M13): fails as written.** W1 (r* = 0.2): r̂ = 0.135, inside the 0.09 tolerance, but not a good recovery: β̂₀ = 0.231 against 0.29, fresh MAE
    0.0219 ± 0.0011 = 7 F, M7 fails, and the valley in r (0.10 to 0.175) excludes r*. W2 (r* = 0.7): r̂ = 0.740, close by the criterion, but the valley
    spans 0.55 to 1, so this is a lucky point inside a flat valley: the data give only a lower bound r ≳ 0.55, consistent with (a).
  - Single target and single root seed per case; the W1 valley comes from a GP that fits poorly there, so its edges are not reliable.
  - **Budget curves (MU5):** best observed MAE at 40 calls T1 / T2 / T3: MUTACO 0.0103 / 0.0035 / 0.0049, Sobol 0.0071 / 0.0035 / 0.0113, scalar BO 0.0032 / 0.0035 / 0.0062.
    MUTACO is faster only on T3 (0.0054 at 24 calls, BO 0.0175); on T1 its observed best hardly improves after the initial design, its good final θ̂ comes from the GP mean, not from a visited point.

## G. Changes, caveats, possible extras
- Changes: none to existing stages; new folder only. `.venv_mutaco/` is git-ignored.
- Caveats: jammed regime δ ≤ 0.5 excluded from the domain (discontinuous response); one target only (no statistics over targets); quick-mode noise; the GP smoothness assumption is tested,
  not guaranteed; identifiability is local (around θ*), as in [MU].
- Possible extras: 3 targets (+≈ 80 min); B100 profile; Fano factor as a third observable.
