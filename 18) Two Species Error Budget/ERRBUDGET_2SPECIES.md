# Two-species TASEP: final error budget and estimator systematics (stage 18)

Status: **spec written, waiting for Batur's approval (STOP 1). Nothing run.** Written 2026-12-18.
Coordinator method calls (2026-12-17, pending Batur's spec approval): σ_stat rule B.1.3 accepted; H6 out;
second RNG out (appendix note only); EB3d (N = 800 onset) included. Runs start on the coordinator's go
after stage 17 and the stage-13 follow-up finish.
Extension numbers follow the project plan: **E22** error budget (statistical errors, autocorrelation,
transient, finite size, algorithm and RNG checks, one table for every headline number of stages 9–17) and
**E23** estimator systematics (shock speed, hysteresis onset, extremum positions, threshold choices).
**Full precision** (not quick mode): this stage carries the graded verification and error analysis.

**Start condition (Batur, 2026-12-17):** runs start **only when the PC is free** (stage 17 and the stage-13
follow-up finished), so this stage never divides the CPU with another stage. Step 1 (existing data,
Python only, ≤ 2 workers) may run earlier only if the coordinator says the PC has spare cores.
Stages 9–17 folders are **read-only** (read in place, never copied). The stage-13 H6 traffic-light scan
is **not** part of this stage: it is a physics question being finished by the stage-13 follow-up, not an
error-analysis item; its final numbers enter the table (§F) as one row.

**Read first:** the project rules (§4 findings, §7 validation ladder); `6) …/KMC_2SPECIES.md` §E (error-bar rules,
B4, B13); `9) …/DRIVEN_2SPECIES.md` (**[DS]**: D23 letters, D26 collapse, D29 onset and its fixed window,
D30); `13) …/CROUND_2SPECIES.md` (**[CR]**: locator, `speed_window`, H2, H3); `15) …/AMPLITUDE_2SPECIES.md`
(**[SA]**: window / jump-robust / averaged-front speeds, §7); `16) …/DRIVEPROT_B_2SPECIES.md` §H (**[PB]**);
`17) …/EXISTING_2SPECIES.md` (**[EX]**: E18 onset vs N); `BKL_METHOD.md`.

**Model per step:** step 1 (existing-data audit, synthetic estimator tests, tests V1–V12) **Opus, medium**;
step 2 (production runs EB1–EB6, run driver only) **Sonnet, medium**; step 3 (finite-size and estimator
analysis, tests V13–V30) **Opus, high**; step 4 (error table, figures, captions) **Opus, medium**; commit
**Sonnet, low**.

**Throughput (stage 13):** 6.6×10⁶ BKL events per CPU s; ≈ 0.18·N events per time unit (18 at N = 100).
Every pool worker sets `OMP_NUM_THREADS=1` (also MKL, OPENBLAS) before NumPy; high process priority
allowed (Batur, 2026-12-17); **≤ 14 workers** when the PC is free.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `ERRBUDGET_2SPECIES.md`, `ERRBUDGET_FIGURES.md` | this spec, figures |
| `errbudget.py` | run driver (families EB1–EB6), readers, statistics toolkit (τ_int, blocking, jackknife, bootstrap, MSER), estimators (onset, shock speed, extrema), finite-size fits, `--table` builds the final error table |
| `synth.py` | synthetic trajectories with known answers for the estimator tests (§B.4) |
| `test_errbudget.py` | tests V1–V30 → `data/test_report_errbudget.md` |
| `fig_errbudget.py` | figures FD1–FD8 → `data/fig_summary_errbudget.txt` |

**No change to `tasep2.c`** (v1.2 has `--method naive`, `--series`, `--blocks`, `--phase-bins`,
`--snapshots`, `--config-hist`, `--warm-periods`). Reused read-only: `9) …/driven.py` (`drive_lengths`,
lobe areas), `13) …/cround.py` (locator, readers, run helper), `15) …/sdamp.py` (`point_robust`),
`15) …/xcheck.py` (averaged front), `5) …/tasep2_exact.py`; copied code only inside BEGIN/END COPY markers (V1).
Seeds: base **1 800 000 + 1000·family + k**.

---

## A. Physics and predictions (written before any run)

### A.1 What an error bar must contain
Every headline number x is reported as x ± σ_stat ± σ_sys (finite size stated separately):
- **σ_stat** — statistical: finite run length and finite number of seeds. Sources: correlated samples
  (shock position, sign of m = (n₁ − n₂)/N), the slow static flip (2.1×10⁴ at N = 200), seed-to-seed
  offset ε_s (the project rules §4).
- **σ_sys** — systematic, split into named parts: S1 estimator definition, S2 fit window or range, S3 grid
  resolution (τ grid), S4 transient (warm-up), S5 threshold choices (m*, jam cut, leg cut 0.2N), S6 algorithm
  and RNG (expected zero; tested, not assumed). Each S-part = half the range over a pre-registered set of
  reasonable choices (fixed in §B before any result is seen), unless one choice is shown to be biased by a
  synthetic test (§B.4); then that choice is dropped, with the reason.
- **Finite size** is not an error but a dependence: numbers are quoted at the N they were measured, with
  the extrapolation x(∞) and its fit-form uncertainty where the scaling is clear (§A.4).
- **Model differences** (MF, FP, exact small N vs KMC) are physics, not errors: separate column.

### A.2 Statistical errors and autocorrelation (E22)
Integrated autocorrelation time τ_int of the period-level series (per-period ⟨n₁ − n₂⟩, per-period spread
contribution, per-period loop area, exit counts), Sokal automatic window (c = 5), cross-checked by the
Flyvbjerg–Petersen blocking plateau. Error of a mean: σ² = 2τ_int Var/n.
**Predictions:** (i) τ/N ≲ 3 (locked, sign of m survives many periods): τ_int of the sign of m in periods
≈ t_flip/τ ≈ 2×10⁴/140 ≈ 150 periods at τ = 140 (N = 200); stage-9's 20 blocks of ~100 periods are then
shorter than 2τ_int and **block errors underestimate by ≈ 1.5–2×**; the stage-9 rule "larger of block and
seed errors" should have rescued them because seeds are independent (to be checked, V13). (ii) τ/N ≳ 8
(following): τ_int ≲ 2 periods, block and seed errors agree within 20 %. (iii) Near the onset
(τ/N ≈ 6–9, P_sw ≈ 1/2, [PB] E35) correlations are short (P_sw = 1/2 is maximal randomness), so no critical
slowing in the period series; but the **loop area** is a small difference of large numbers there, so its
relative error peaks at the onset.

### A.3 Transient (E22)
The profile relaxes in ≈ N/v + N ≈ 5N time units; the sign of m needs a flip time to forget the initial
condition. Warm-up rule used so far: ≥ 20 periods and ≥ 5×10⁴·N/200. Truncation point by MSER-5
(White 1997): minimise the standard error of the remaining mean over the cut. **Prediction:** MSER cut ≤ 5
periods for τ ≥ N and ≤ 5×10⁴ time units at τ < N, i.e. inside the rule; warm-up bias < 0.2σ_stat for every
headline number. Exception risk: at τ/N ≲ 1 with init all1 the system starts in a leg and stays there for
t_flip ≈ 2×10⁴: harmless for symmetric observables (pooled over both inits), not for per-seed ε_s.

### A.4 Finite size (E22)
Quantities measured at N = 200 (article) and the τ/N scaling claimed by [YY] Fig. 6. Known: Δ̄/N minimum at
τ/N = 1.55–1.61 for N = 50–400 (D26, N-independent within error); maximum drifts 3.40 → 3.03; P_sw = 1/2
point 9.5 → 8.0 for N = 50 → 400 ([PB]); one-lobe onset 8.2 (N = 100, [EX] step 1) vs 6.64 ± 0.02 (N = 200, D29).
Fit forms (all three tried, pre-registered): x(N) = x∞ + a/N; x∞ + a/√N; x∞ + a·N^−ω (ω free, only with
≥ 4 N). The spread of x∞ over forms with acceptable χ² is the extrapolation uncertainty.
**Predictions:** (i) onset: a/N form gives x∞ ≈ 5.1 from the two known points (8.2 − 6.64 = a/200 → a ≈ 310);
a/√N gives x∞ ≈ 2.9. Physically the onset is where a half-period suffices for the shock to cross,
τ/2 ≈ N/v + boundary layers of fixed width ℓ, so τ_c/N ≈ 2/v + 2ℓ/(vN): **the 1/N form is the physical one**,
with 2/v = 6.9 (v = 0.29) or 8.7 (v = 0.23) as the limit. A limit near 5 would mean the onset is not
the crossing condition. (ii) letter positions in τ/N: N-independent within 5 % for A–D except at N = 50.
(iii) P_sw = 1/2 point converges to ≈ 7.9 ± 0.2 (1/N form).
Part of the onset difference may be the fit window (A.5 (ii)), so the finite-size fit uses the
window-robust onset definitions only.

### A.5 Estimator systematics (E23)
**(i) Shock speed at Δβ = 0.1.** Four numbers exist for the same physical setting: window fit 0.289 ± 0.006,
jump-robust 0.23, phase-averaged front 0.245 ± 0.005 (level-dependent ±20 %), MF front 0.2766 (steady
0.283); H2 steady 0.298 ± 0.001 (500 periods). The statistical errors are 10–60× smaller than the spread,
so the spread is a **definition question**. Target quantity (defined before any run): the speed of an
isolated domain wall far from both ends, V_RH = (J_R − J_L)/(ρ_R − ρ_L) (Rankine–Hugoniot, with J and ρ of
the measured plateaus on each side). Stage 13 H3 shows a crossing profile 0.129 → 0.278 → 0.320 → 0.066:
acceleration after the switch, a fast middle, slowing at the far wall. Each estimator weights these
phases differently: the window fit takes the middle, the robust fit and the averaged front include the
slow ends. **Predictions:** the slow phases occupy fixed lengths ℓ ≈ 20–40 sites, so the estimator
differences shrink ∝ 1/N, and all estimators converge to one v∞ for N → ∞; v∞ = V_RH within 3 %; the
window fit is closest at finite N. If the differences do not shrink with N, the estimators measure
different physical quantities (then all are reported, with their definitions, and none is called "the"
shock speed). The MF front speed 0.283 is then compared with v∞, not with any finite-N estimator.
**(ii) Hysteresis onset.** D29's definition: zero of a straight line through the initial rise of the
one-lobe A/N², points with 0.002 ≤ A/N² ≤ 0.01 (window fixed in advance). The rise is rounded at small N
(crossover broader), so a fixed A/N² window samples a curved part at N = 100 and a straight part at
N = 200. **Prediction:** the window spread of the onset is ≈ ±0.5 at N = 100 and ≈ ±0.1 at N = 200, so a
part of 8.2 − 6.64 is S2, not finite size. Window-robust alternatives (pre-registered): (a) inflection
point (max slope of a smooth sigmoid fit, A/N² = A_s/(1 + e^{−(x − x₀)/w}), x = τ/N); (b) threshold
crossings at A/N² = 0.005, 0.01, 0.02 (A_s-scaled versions: 10 %, 25 %, 50 % of the saturated area at
that N); (c) the [PB] P_sw = 1/2 point and the ⟨|Q_dyn|⟩ half-way point as independent locators of the
same crossover. The finite-size answer uses (a) and the A_s-scaled thresholds.
**(iii) Extremum positions** (letters A–D, D26 min/max): parabola through 5 points (current) vs 7 points vs
cubic smoothing spline; S3 also from halving the τ grid (every second point dropped).
**(iv) Threshold choices:** P_sw with m* and 1.5 m* ([PB]); leg/corner cut 0.2N vs 0.15N, 0.25N ([CR]);
jam definition ([CR]); locator density level for the shock (0.5 ± 0.1 of the plateau jump).

### A.6 Algorithm and RNG (E22 S6)
BKL and naive random-sequential updating sample the same master equation, so all stationary and
time-dependent averages must agree within errors; the naive method costs more CPU per unit time.
MT19937 is checked by its reference output; independence of seed streams (consecutive integer seeds
through `init_genrand`) is tested on the data (cross-correlation of runs with seeds k and k + 1 ≈ 0).
**Prediction:** all S6 tests pass; S6 = 0 in the table (stated as "tested, no effect within x σ").

---

## B. Method

### B.1 Statistics toolkit (one implementation, used for every number)
1. Per run: period-level (or block-level) series; τ_int by Sokal windowing; blocking curve; block length
   = ⌈5τ_int⌉ periods (minimum 1); σ_block = std of block means/√n_b.
2. Per point: seed means x_s with σ_s; **σ_seed** = std(x_s)/√n_seeds; consistency χ²_seed = Σ (x_s − x̄)²/σ_s²
   against χ²_{n−1} (99.73 % interval). R = σ_seed/σ_block (honesty ratio).
3. **Final σ_stat rule (proposed change, needs approval at STOP 1):** with n_seeds ≥ 10, σ_stat = σ_seed
   (model-free, all correlations included), σ_block only as the check (R reported); with fewer seeds, the
   old rule "larger of block and seed errors" stays. Stages 9–17 numbers keep their rule; the table shows
   both where they differ.
4. Nonlinear estimators (Δ̄, loop areas, fit parameters, extremum positions, onsets): delete-one jackknife
   over seeds for error and bias; bias-corrected value reported only if |bias| > 0.5σ (flag, no silent
   correction). Fit-derived points (onsets, extrema, x∞): bootstrap over seeds (2000 resamples, fixed seed
   20261218), 68 % percentile interval.
5. Transient: MSER-5 on per-period series of every EB1 run (runs start with **no warm-up**, §B.2); headline
   numbers recomputed with cuts 0, MSER, 20 periods, 100 periods; S4 = largest shift beyond the MSER cut.
6. Run length: σ_stat against T for T = T_full/2^k (k = 0–4) on EB1: slope −1/2 expected (V16).

### B.2 Runs (folder-6 `tasep2.exe` v1.2 in place; α = δ = 1, β₀ = 0.275; inits alternate empty/all1)

| family | purpose | settings | runs | est. CPU |
|---|---|---|---|---|
| EB1 | σ_stat honesty, τ_int, transient, run length | N = 200; Δβ = 0.1 at τ ∈ {140, 300, 610, 1330, 2000}; Δβ = 0.05 at τ ∈ {300, 1500}; **20 seeds**; `--warm-periods 0`, run max(2000 periods, 2×10⁶) + 100 periods; `--blocks periods --phase-bins 100 --series 20·periods` | 7 × 20 = 140 | ≈ 35 min |
| EB2 | static reference (flip time, τ_int at τ → 0) | N = 100, 200 static β₀, T = 10⁷, 20 seeds, `--series` spacing 10 | 40 | ≈ 25 min |
| EB3a | finite-size onset, Δβ = 0.1 | N ∈ {50, 100, 200}; 13 τ/N linear in [4, 12]; **10 seeds**; DR rule (warm 20 periods, 2000 periods), `--phase-bins 100 --blocks periods` | 3 × 13 × 10 = 390 | ≈ 50 min |
| EB3b | same, N = 400 | 13 τ/N in [4, 12], 10 seeds | 130 | ≈ 2.5 h |
| EB3c | finite-size onset, Δβ = 0.05 | N ∈ {100, 200}; 12 τ/N linear in [4, 30]; 10 seeds (N = 50, 400 from [EX] EX3, 3 seeds, cross-check only) | 240 | ≈ 1.5 h |
| EB4 | shock-speed estimators vs N | Δβ ∈ {0.1, 0.05}; N ∈ {200, 400, 800, 1600}; τ = 25N (full crossing in a half-period for both Δβ); 8 seeds; warm 5 periods, 100 periods; `--series` spacing 2 time units; `--snapshots` 200 per period in the first 10 periods (configuration locator) | 4 × 2 × 8 = 64 | ≈ 65 min |
| EB5 | BKL vs naive | `--method naive` and `bkl`, same arguments: N = 100 static β₀ and square wave Δβ = 0.1, τ = 700, T = 2×10⁶; N = 6 square wave τ = 30 with `--config-hist` (exact by `tasep2_exact.py`); 20 seeds each | 2 × 3 × 20 = 120 | ≈ 25 min |
| EB6 | seed-stream and seed-offset check | EB1 point τ = 610 repeated with seeds 2 800 000 + k (far offset), 20 seeds | 20 | ≈ 4 min |

| EB3d | finite-size onset, N = 800 (included: coordinator, 2026-12-17) | Δβ = 0.1, 7 τ/N linear in [5, 10], 6 seeds, DR rule | 42 | ≈ 3.3 h |

**Total ≈ 10.9 h CPU ≈ 50 min wall on 14 workers (≈ 100 min on 7).** Largest family EB3d ≈ 15 min wall on
14 workers. Each family is timed on its slowest task first; if one would exceed 1 h wall, fewer τ points
(never fewer seeds), after reporting. Raw runs not tracked by Git (EB4 N = 1600 series ≈ 2×10⁶ rows per run).

### B.3 Analysis of existing data (step 1, no KMC)
1. Re-derive σ_stat for the headline numbers of stages 9, 13, 15, 16 that have per-block or per-period data on
   disk (DR1, DR2, DR3, SC families, Q1/Q2): τ_int, R, χ²_seed with the §B.1 toolkit.
2. Onset window study on DR1 (N = 200), DR3 (N = 50, 100, 300, 400) and [EX] products: onset on a grid of
   windows (lower 0.001–0.004, upper 0.006–0.02, 0.001 steps) → S2 per N (FD3 heat map); alternatives (a)–(c)
   of A.5 (ii).
3. Shock-speed estimators applied **to the same runs** (stage-13 SC files at τ = 2000, 5000 and stage-15 SP
   files): window, jump-robust, averaged front at levels 0.4/0.5/0.6, configuration locator from snapshots,
   V_RH from measured plateaus. Paired differences per half-period crossing (shared noise cancels), with
   seed errors.
4. Extremum-position alternatives (A.5 (iii)) on DR1/DR3.

### B.4 Synthetic tests of the estimators (`synth.py`)
Trajectories with a known answer, analysed by exactly the production code:
- **Shock:** x(t) = position of a walker with drift profile v(x) = v∞·(1 − e^{−x/ℓ})(1 − e^{−(N−x)/ℓ}),
  diffusion D (from [FP] B), start at a wall, locator noise σ_loc, sampling as EB4; v∞ = 0.29, ℓ = 30,
  N = 200–1600. Each estimator's bias vs N is known exactly → shows which estimator converges and how fast.
- **Onset:** A/N²(τ/N) from a sigmoid with known x₀, width w(N) ∝ N^{−1/2}, noise from the measured
  σ_stat, the real τ grid → bias of the line-fit onset and of (a)–(c) as functions of w.
- **Extrema:** parabola/spline on a known smooth curve with the real grid and noise.
- **Statistics:** AR(1) series with known τ_int (1, 10, 100) and known mean → τ_int estimator, blocking,
  MSER and jackknife reproduce the truth (V5–V8).

### B.5 Final error table (`errbudget.py --table`)
One row per headline number (§F list, frozen at STOP 1): id, stage, quantity, N, value, σ_stat (rule,
n_seeds, R), S1–S6 parts, σ_sys (quadrature of the parts), finite-size note or x∞, model comparison, status
(passed / report / not tested), source file and line. Products: `data/TE22_error_budget.csv` and
`data/TE22_error_budget.md` (report-ready). Numbers are **read from the stage product CSVs or test
reports** by path, never retyped; a row whose source is missing is "not tested", not filled by hand.

---

## C. Tests (`test_errbudget.py` → `data/test_report_errbudget.md`)

| id | test | expected |
|---|---|---|
| V1 | BEGIN/END COPY blocks byte-identical to their sources | exact |
| V2 | MT19937 reference output (`mt19937ar.out`, first 1000 integers and doubles) from the folder-6 build | exact |
| V3 | regression: one stage-9 DR1 run (same args, seed) reproduced by the current exe | bit-identical summary rows (version/CPU lines excepted) |
| V4 | `--warm-periods 0` + post-hoc cut of 20 periods vs a run with `--warm-periods 20`, same seed | same physics within 3σ (not bit-identical: different RNG positions; report) |
| V5 | τ_int estimator on AR(1) with τ_int = 1, 10, 100 (10⁶ samples, 50 replicas) | mean within 5 %, quoted error honest (χ²) |
| V6 | blocking plateau on the same AR(1) | plateau error within 10 % of exact |
| V7 | MSER-5 on AR(1) with a known exponential transient | cut within [1, 3] relaxation times in ≥ 90 % of replicas |
| V8 | jackknife bias on a known nonlinear estimator (√ of a mean of squares, as Δ̄) | bias within 10 % of the analytic O(1/n) term |
| V9 | synthetic shock: every estimator → v∞ as N → ∞; bias at N = 200 reported | report; the estimator(s) with bias < 2 % at N = 200 named |
| V10 | synthetic onset: line-fit bias vs width w; alternatives (a), (b) | report; pre-registered choice confirmed or dropped with reason |
| V11 | stage-9 numbers re-derived by the toolkit from DR1 equal the D23/D26/D29 values | same within 0.1σ (same estimator) |
| V12 | existing-data honesty ratio R for DR1/DR2/DR3 | report; flag every τ with R > 1.5 (block errors too small) |
| V13 | EB1 honesty: χ²_seed in 99.73 % interval (20 seeds) for ⟨n₁⟩, ⟨n₂⟩, J₁, J₂, Δ̄, A₁ at all 7 points | ≥ 40 of 42 inside (expected 41.9) |
| V14 | EB1: R = σ_seed/σ_block with block length 5τ_int | 0.7 ≤ R ≤ 1.4 at every point |
| V15 | EB1: τ_int of sign(m) per period vs t_flip/τ (EB2 flip time) at τ = 140, 300 | within 30 % (report beyond) |
| V16 | σ_stat ∝ T^{−1/2} (EB1, k = 0–4) | fitted slope −0.5 ± 0.1 |
| V17 | transient: shift of every EB1 headline number between MSER cut and 100-period cut | < 1σ_stat |
| V18 | CP symmetry: ⟨n₁⟩ = ⟨n₂⟩ (pooled inits) at all EB1 points | within 3σ |
| V19 | EB2 static N = 200: flip time vs [FP] 2.1×10⁴ and J vs stage-8 value | within 2σ (20 % for the flip time, L30 standard) |
| V20 | EB5 N = 6: naive and BKL configuration histograms vs exact Floquet-averaged distribution | Hotelling T² inside 99.73 % (28 reachable cells, B4 rule) for both |
| V21 | EB5 N = 100: naive − BKL for ⟨n₁⟩, J₁, Δ̄, A₁ (static and driven) | each within 3σ; χ²/dof ≤ 2 over all; CPU ratio reported |
| V22 | EB6: far-offset seeds vs EB1 seeds at τ = 610 | all observables within 3σ |
| V23 | seed-stream independence: cross-correlation of per-period m between seeds k, k + 1 (EB1) | |ρ| < 3/√n_periods for ≥ 95 % of pairs |
| V24 | EB3 onset at N = 200 (Δβ = 0.1, D29 definition) vs D29 6.64 ± 0.02 | within 3σ (combined) |
| V25 | EB3: window-robust onset (a) vs N: 1/N, 1/√N, N^−ω fits | report x∞ per form, χ²/dof; physical-form prediction A.4 (i) checked |
| V26 | onset S2 (window spread) at N = 100 vs N = 200 | report; prediction ±0.5 / ±0.1 |
| V27 | EB4: estimator differences vs 1/N (Δβ = 0.1, 0.05) | report: slope and intercept; converge (intercept 0 within 2σ) or not |
| V28 | EB4: v∞ (common extrapolation) vs V_RH from plateaus at N = 1600 | within 3 % |
| V29 | v∞ vs MF front speed 0.2833 (Δβ 0.1), 0.1321 (0.05) | report ratio |
| V30 | every table row has a source path that exists and a status | 100 % (rows without data = "not tested") |

Reported (no pass/fail): τ_int maps, R per point, MSER cuts, all S-parts, x∞ per fit form, estimator
convergence curves, CPU cost ratio naive/BKL.

---

## D. STOPs

**STOP 1 (spec approval):** this file and `ERRBUDGET_FIGURES.md`; approval of the σ_stat rule change
(B.1.3), the pre-registered estimator sets (A.5) and the headline list (§F). On approval: one line for
stage 18 in the project rules §5 (outside this folder, needs the go).
**STOP 2 (after step 1):** toolkit, `synth.py`, tests V1–V12, existing-data honesty and onset-window study,
synthetic estimator verdicts, timing of one task per family. No production runs before this report and
before the PC is free.
**STOP 3 (after step 2):** EB1–EB6 (with EB3d) done; tests V13–V24.
**STOP 4 (after step 3–4):** V25–V30; final error table; figures FD1–FD8; captions from
`data/fig_summary_errbudget.txt`; AI_LOG line; proposed commit (not committed without approval).

---

## E. Reference values

| Quantity | Value | Source |
|---|---|---|
| one-lobe onset τ/N, N = 200 | 6.64 ± 0.02 (Δβ 0.1), 7.41 ± 0.12 (0.05); window 0.002–0.01 | [DS] D29 |
| one-lobe onset τ/N, N = 100 | 8.2 (Δβ 0.1) | [EX] step 1 (read from its product CSV) |
| shock speed Δβ = 0.1 | window 0.289 ± 0.006, robust 0.23, averaged front 0.245 ± 0.005, H2 0.298 ± 0.001 | [SA] §7, [CR] H2 |
| MF front speed | 0.2833 (0.1), 0.1321 (0.05); transient front 0.2766 | [MF] |
| shock speed vs τ (old estimator) | 0.206 ± 0.010 (τ 2000), 0.278 ± 0.006 (τ 5000) | [DS] D30 |
| Δ̄/N min / max τ/N | 1.55–1.61 / 3.03–3.40 (N 50–400) | [DS] D26 |
| P_sw = 1/2 | 9.5, 8.9, 8.4, 8.1, 8.0 (N 50–400, Δβ 0.1) | [PB] §H |
| static flip time, N = 200 | 2.1×10⁴ | [FP] |
| throughput | 6.6×10⁶ events per CPU s | stage 13 |

Literature (check each citation before the report): Sokal, *Monte Carlo methods in statistical mechanics*
(Cargèse lectures, 1996) — τ_int windowing; Flyvbjerg & Petersen, J. Chem. Phys. 91, 461 (1989) —
blocking; White, Simulation 69, 323 (1997) — MSER; Efron & Tibshirani, *An Introduction to the Bootstrap*
(1993); Janke, NIC Series 10, 423 (2002) — errors in MC.

---

## F. Headline numbers for the final table (frozen at STOP 1; add or drop here only)

| stage | numbers |
|---|---|
| 9 | letters A–D positions and values (D23); Δ̄/N min and max per N (D26); one-lobe onsets (D29, both Δβ); saturated one-lobe A/N² |
| 10 | pulse base rate β = 0.2675; end-of-period leg weight 0.46 |
| 11 | MF τ_c/N 5.823 / 35.1; MF front speed 0.2833 / 0.1321; MF/KMC area ratio (deterministic: only numerical-convergence error, dt and grid halving) |
| 12 | A_b/Δρ = 0.289; C1 vs KMC letter ratios (model column) |
| 13 | H2 steady speed 0.298 / 0.143; H7 J0 = 0.1499 and lag 327–338; H5 max A/N²; H8 circulation at N = 50; H6 final result (from the stage-13 follow-up) |
| 14 | exact τ*/N (N = 6–10); three-state amplitude/lag errors (exact: numerical tolerance only) |
| 15 | v(Δβ) per estimator; E34 boundary points; E9 onsets at other β₀; E41 FDT ratio |
| 16 | ⟨|Q_dyn|⟩ half-way 7.3 / 13.5; P_sw = 1/2 points; ratchet reversal τ/N = 36; C_σ(30) |
| 17 | onset vs N (both Δβ); throughput J(τ) optimum; Fano factor; SR gain (from its product CSVs when committed) |

---

## G. Run-time estimates

| Part | Estimate |
|---|---|
| Step 1: toolkit, synth, existing-data audit, V1–V12 | ≈ 30 min (I/O bound, ≤ 2 workers) |
| Step 2: EB1–EB6 (with EB3d) | ≈ 10.9 h CPU ≈ 50 min wall on 14 workers (100 min on 7) |
| Step 3: analysis, V13–V30 | ≈ 15 min |
| Step 4: table, figures | ≈ 10 min |
| **Total** | **≈ 1.8 h wall with the PC to itself; no family above ≈ 15 min wall on 14 workers** |

---

## H. Output, Git, AI log
Tracked: `data/TE22_error_budget.csv`, `data/TE22_error_budget.md`, `data/TE23_onset_methods.csv`,
`data/TE23_shock_estimators.csv`, `data/TE22_honesty.csv`, test report, captions. Raw runs ignored.
txt copies of `errbudget.py`, `synth.py`, test and figure scripts in `-- Plain Codes/txt/` in the same
commit. Commit only after approval at STOP 4 (`git add -- <paths>`). One AI_LOG line per session.

---

## I. Changes, caveats, possible extras

**Choices made (open to change at STOP 1):**
1. σ_stat rule change for n_seeds ≥ 10 (seed scatter, blocks as check) — B.1.3.
2. Target shock speed defined as V_RH of an isolated wall; estimators judged by convergence with N
   (EB4 up to N = 1600) and by synthetic tests, not by agreement with MF.
3. Finite-size onset from window-robust definitions (inflection, A_s-scaled thresholds); the D29 fixed
   window kept for comparison with stage 9.
4. 20 seeds only where honesty is tested (EB1, EB2, EB5, EB6); 10 for finite size; 8 for EB4 (long runs).
5. H6 traffic lights left to the stage-13 follow-up (physics, not error analysis); only its final number
   enters the table.
6. No second RNG (ext 24): it needs a C change (compile-time generator switch in `tasep2.c`, another
   stage's file). Seed-offset and stream-independence tests (V22, V23) are used instead; the report
   appendix gets one note saying a second generator was not tested and why.

**Caveats:** (1) systematic parts are half-ranges over pre-registered choices: they measure sensitivity, not
a true error; (2) finite-size extrapolations with 5 N (50–800) and two-parameter forms are suggestive, not proven;
(3) stage-17 rows depend on stage 17 finishing first; (4) model differences (MF, FP) are not added to
errors; (5) EB4 at N = 1600 uses 8 seeds and 100 periods: enough for the mean speed, not for the speed
distribution.

**Possible extras:** second RNG via a compile switch (ext 24, needs approval for a
`tasep2.c` change); error table for the article's own numbers (digitised curves) to compare uncertainties;
update-scheme dependence (parallel/sublattice, plan item 18) — needs new C.

---

## J. Results (2026-12-18, run straight through on Batur's go, normal priority)

**Runs:** 1704 (EB1–EB6 plus **EB3e**, 8 dense onset points per N added in step 2 because the 13-point grid
left < 4 points in the D29 window). **Changes during the run:** (1) EB1 used one block per period at first; tasep2's
jackknife over blocks is O(B²), so τ = 140 runs (14 400 blocks) took ~15 min each. Now ≤ 1000 blocks of k whole periods,
and the per-period stroboscopic samples come from `--series` (20 phases per period). EB1 spread/area are therefore
20-phase versions, used only for the honesty tests. (2) Seeds: 18 000 000 + 100 000·family + 100·point + k (the spec's
1000·family scheme did not fit). (3) Onset estimators drop the points below the |A| minimum (the loop **reverses**
there, signed area < 0), and a window-free estimator was added: the **zero crossing of the signed one-lobe area**.
(4) EB5 compares naive and BKL with each other at N = 6 (BKL vs exact was already checked in stage 6). Tests:
`data/test_report_errbudget.md` (16 pass / 8 FAIL / 6 report). Table: `data/TE22_error_budget.md` (34 rows, all
source values verified).

**Statistical errors.** Means of n, J are honest: R = σ_seed/σ_block = 0.75–1.33, χ²_seed inside the 99.73 % interval
at 42/42. **Loop-area block (jackknife) errors are about 2× too large** (R_A = 0.44–0.60 at 5 of 7 points; stage-9
area errors R ≈ 0.3, V12). The stage 9–17 area errors were therefore conservative. The static flip time
at N = 200 is 2.15 ± 0.06 × 10⁴ (V19 pass); under the drive the sign memory is 3–8× shorter (V15 fail, A.2 (i)
prediction wrong). Error ∝ T^−1/2 holds for n, J and spread (slope −0.50 ± 0.02). The area falls more slowly (−0.36), because short runs bias the loop.

**Transient.** The rule cut (≥ 20 periods, ≥ 5×10⁴ time units) against a 100-period cut shifts every headline number by ≤ 0.81σ.
MSER-5 picks much later cuts in the locked regime (up to 2905 periods at τ = 300). There it reacts to the slow sign
flips, not to a transient, and comparing different data subsets gives shifts up to 2.3σ (V17 fail, see caveats).

**Finite size, onset (Δβ = 0.1).** D29 line fit: 8.09 (N 50), 7.22 (100), 6.630 ± 0.012 (200; stage 9 6.64,
V24 pass), 6.250 (400), 5.991 (800). Zero crossing of the signed area: 6.52, 6.41, 6.19, 6.02 (N 100–800).
**The two definitions converge at large N** (difference 0.70 → 0.03), so the D29 window effect is a small-N effect.
Fit-window spread S2: 0.41, 0.28, 0.05, 0.15, 0.27. Extrapolation: x∞ = 6.04 ± 0.12 (1/N), 5.26 ± 0.26 (1/√N), 5.5 ± 0.7
(N^−ω). All fits are acceptable, so **x∞ ≈ 5.3–6.0**: between the article's "5" and MF 5.82, form-dependent. The coordinator's
"8.2 at N = 100" is not reproduced: stage 17 gives 7.26 and this stage 7.22 ± 0.02. Δβ = 0.05: N = 200 D29 8.28 ± 0.24
on the coarse grid vs stage-9 7.41 ± 0.12 (dense grid); its S2 = 1.9 shows the 0.05 onset is window-dominated.

**Shock speed (E23).** Window fit 0.290–0.297 for N = 200–1600 (v∞ = 0.291 ± 0.002, MF 0.283, ratio 1.03).
Jump-robust 0.22–0.24, averaged front 0.264 → 0.247. V from the measured plateaus 0.211 → 0.243. At Δβ = 0.1 the differences
**do not vanish as N → ∞** (intercepts −0.068, −0.048), so the estimators measure different things. The window fit
measures the steady middle of the crossing, the others include the slow start. At Δβ = 0.05 the estimators converge
(v∞ = 0.127 ± 0.004 vs V_RH 0.124, MF 0.132). Report wording: "steady front speed 0.29 (window), crossing-averaged 0.23–0.25".

**Algorithm and RNG.** MT reference passes. The stage-9 file is reproduced bit for bit. Far-offset seeds agree (≤ 1.2σ).
Naive vs BKL: 16 of 17 pulls < 2σ, one 3.16σ (spread, N = 100 driven); N = 6 distribution χ² 27.8/27. Naive
costs 4.4–6.0× more CPU per unit time.

**Fails, explained (no tolerance changed):** V7 (MSER cuts at ~0.6 Tr for a 2σ transient: it stops once the bias is
below the noise; the criterion [1, 3] Tr was too strict); V14 (real: area jackknife overestimates the error); V15 (real:
the drive shortens the sign memory); V16 (area only, finite-run loop bias); V17 (MSER cut reacts to slow flips; subsets
differ); V21 (one 3.16σ pull out of 17, p ≈ 3 %; proposed fix: rerun that point with 40 seeds); V23 (per-block m is
autocorrelated, so 3/√n is too strict a threshold; an effective-n version would be the fix); V28 (real: at Δβ = 0.1 the window speed
is not the plateau V_RH).

**Possible extras:** V21 rerun with 40 seeds (≈ 5 min); V23 with effective n; denser Δβ = 0.05 onset grid at N = 100–400.

**Correction note (2026-12-19, stage 24):** the window-fit shock speed 0.29 at Δβ = 0.1 is partly an artefact of the wall finder: it follows the
majority species and jumps from the old queue to the new one when the majority flips. With the species fixed, at N = 400: old queue 0.269,
new queue 0.245 (second-class particle). See `24) Two Species Delta-beta Transition/TRANSITION_2SPECIES.md` §7. The text above is unchanged.
