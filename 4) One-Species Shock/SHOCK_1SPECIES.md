# One-species TASEP: shock velocity and diffusion (specification)

Workplan item A3 of the project rules §6. Builds on the two finished one-species stages:
the KMC program (`KMC_1SPECIES.md`, cited below as [K]) and the exact solutions
(`EXACT_1SPECIES.md`, cited as [EX]). Read `BKL_METHOD.md` first; this file adds only what
is specific to the shock.

Purpose: measure the motion of a single domain wall (shock) in the one-species TASEP and
compare it with domain-wall theory. This is the first stage whose reference is a *theory*
rather than an exact result, and the first stage that measures a **time-dependent**
quantity, so it is also the rehearsal for the driven two-species runs: the same ensemble
protocol, the same time grid and the same conversion from particle number to shock position
are used there.

Three code files are produced for this stage:
1. teaching version `tasep1_shock.c` (this folder),
2. compact final version (final folder; identical results for the same seed),
3. `fig_shock_1species.py`: the figures of Parts I and J, plus the least-squares fits.

The simulation core (bond list, event selection, RNG) is **not rewritten**: it is the one
built in [K] Part B, compiled into this program unchanged. Test S1 below enforces that.

---

## A. Model and the shock

Model exactly as in [K] Part A (entry α, bulk hop 1, exit β, N sites, open chain).

For α < ½ and β < ½ the two ends impose different bulk densities, and the lattice separates
into a low-density region on the left and a high-density region on the right, joined by a
sharp front (the shock, or domain wall). The plateau values and currents are the large-N
phase results of [EX] A.4 (status: **exact in the N → ∞ limit**):

    ρ_L = α,        J_L = α(1−α)        (left plateau)
    ρ_R = 1 − β,    J_R = β(1−β)        (right plateau)
    Δρ  = ρ_R − ρ_L = 1 − α − β > 0

On the coexistence line α = β < ½ the two currents are equal, the wall does not drift, and
it performs a pure random walk; its wandering is what produces the flat P(n) of thesis
Fig. 4.5 and the linear *average* profile of [EX] A.4. Off the line (α ≠ β, both < ½) the
wall drifts.

---

## B. Domain-wall theory (status: approximate theory, not exact)

Source: A. B. Kolomeisky, G. M. Schütz, E. B. Kolomeisky, J. P. Straley,
J. Phys. A **31**, 6911 (1998) — **not in the project files; the derivation below is our
own** (written 2026-11-28 from the standard domain-wall picture, not copied from the paper).

**Derivation (domain-wall random walk).** Plateaus ρ_L = α on sites 1…x and ρ_R = 1 − β on
sites x+1…N, Δρ = ρ_R − ρ_L = 1 − α − β > 0, bulk currents J_L = ρ_L(1 − ρ_L) = α(1 − α)
and J_R = ρ_R(1 − ρ_R) = β(1 − β). The particle number of a configuration with the wall at
x is

    n(x) = ρ_L x + ρ_R (N − x)   ⇒   dn/dx = −Δρ,

so one lattice step of the wall changes n by ∓Δρ (a step to the right removes Δρ particles).

1. *Mean motion from particle conservation.* Far from the wall the plateaus carry their bulk
   currents, so particles enter at rate J_L (through the left plateau) and leave at rate
   J_R: d⟨n⟩/dt = J_L − J_R. With dn = −Δρ dx this gives v = d⟨x⟩/dt = (J_R − J_L)/Δρ.
2. *The walker model (the approximation).* The wall is taken as a single random walker
   with unit steps, independent Poisson steps to the right at rate D₊ and to the left at
   rate D₋. A step right changes n by −Δρ, a step left by +Δρ, so matching the two
   particle fluxes separately — the outflow J_R is carried by right steps, the inflow J_L
   by left steps —

       D₊ Δρ = J_R,   D₋ Δρ = J_L   ⇒   D₊ = J_R / Δρ,   D₋ = J_L / Δρ.

3. *Mean and variance of the walk.* For independent Poisson steps of size ±1,
   ⟨x(t)⟩ − x(0) = (D₊ − D₋) t and Var[x(t)] = (D₊ + D₋) t ≡ 2Dt, hence

       v = D₊ − D₋ = (J_R − J_L)/Δρ,       D = (D₊ + D₋)/2 = (J_R + J_L)/(2Δρ).

What is assumed, and why this is only approximate: v follows from step 1 alone (exact for
the mean, given the plateaus); D needs step 2, i.e. that the wall moves in independent unit
steps whose rates are fixed by the two separate fluxes. Correlations of the plateau
currents, the finite width of the wall and the step size (the wall need not move by
exactly one site per Δρ of particles) are all neglected, so D is a model prediction, not
an exact result.

With the plateau values of Part A the velocity simplifies **identically**:

    J_R − J_L = (β − α)(1 − α − β) = (β − α) Δρ   ⇒   v = β − α,
    D = [α(1−α) + β(1−β)] / [2(1 − α − β)].

Sign convention: v > 0 means the wall moves towards the right (towards site N), i.e. the
high-density region grows backwards. Both formulas assume the wall is far from both
boundaries and that the plateaus have reached their asymptotic values.

**Important caveat (do not overstate this test).** If the shock position is obtained from
the particle number through a *linear* relation with slope −Δρ (estimator E2 below), then
v = β − α follows identically from current conservation,

    d⟨n⟩/dt = J_in − J_out = J_L − J_R = −(β − α) Δρ   ⇒   d⟨x_s⟩/dt = β − α,

and therefore tests the bookkeeping of the program, not domain-wall theory. The physical
content of the theory is tested only by (i) the diffusion coefficient D and (ii) the
velocity of the *profile-based* shock position (estimator E1). State this in the report.

**Numerical pre-check of these formulas** (done while writing this spec, with an
independent throwaway BKL code, 400 runs per point, x_s from estimator E2):

| N | α | β | v measured | v theory | D measured | D theory |
|---|---|---|---|---|---|---|
| 200 | 0.1 | 0.3 | 0.2009 | 0.2 | 0.238 | 0.25 |
| 400 | 0.1 | 0.1 | −0.0003 | 0 | 0.116 | 0.1125 |

So v is reproduced to about 0.5 %, and D agrees to about 5 % with deviations in *both*
directions. Expect the same order of agreement; do not tune anything to improve it.

---

## C. Shock position: three estimators (our design choice)

The article and the thesis do not give a unique definition. Implement all three; report v
and D from E1 (primary) and E2 (cross-check), and use E3 only as an illustration.

- **E1 — calibrated particle number (primary).** Measure the profiles conditioned on the
  particle number, ρ_n(i), as already specified in [K] Part C. For each n, define x_s(n) as
  the position where ρ_n(i) crosses the midpoint (ρ_L + ρ_R)/2 of its own two plateaus
  (linear interpolation between neighbouring sites). This is the definition of the thesis,
  caption of Fig. 4.4. The measured table n → x_s(n) is then used to convert the time
  series n(t) of the production runs into x_s(t).
- **E2 — naive linear conversion (cross-check).** x_s = (ρ_R N − n)/Δρ, i.e. the same
  relation with the assumed slope dn/dx_s = −Δρ. Cheap, no calibration run, but biased:
  the thesis data (Fig. 4.4, N = 50, α = β = 0.1) show a measured slope of about −1.1 where
  this assumption gives −0.8.
- **E3 — single-run midpoint.** Midpoint crossing of the instantaneous profile of one run,
  after smoothing over a window of w = 5–10 sites. Very noisy for a single configuration;
  keep it for one illustrative figure only. *Superseded (agreed 2026-11-28): E3 is now the
  least-squares step of the configuration and the real test of v; see Part K.*

The difference between E1 and E2 is a result of this stage, not an error to be removed:
report both slopes and the resulting v and D (test S6).

---

## D. Run protocol

**Initial condition** (our choice, must be recorded in the header): `--init wall`, the sharp
wall — sites 1…N/2 empty, sites N/2+1…N occupied. A sharp step is used rather than
plateaus pre-filled at ρ_L and ρ_R so that the initial state is reproducible without extra
parameters; the plateaus build up during the relaxation time below, which is why the first
part of the trajectory is discarded.

**Ensemble, not time average.** v and D are properties of the *ensemble* of trajectories, so
this stage runs M independent trajectories with different seeds (seed = seed0 + run index)
and averages over runs at fixed time, instead of averaging over time within one run.
Proposed M = 400 (estimate; S7 checks whether it is enough).

**Time grid.** Record n(t) on a uniform grid t_k = k·T/n_obs, k = 1…n_obs, using the
time-weighted rule of `BKL_METHOD.md` §6: when a drawn Δt crosses one or more grid times,
the *current* configuration is the one recorded at those times. Proposed n_obs = 30–50.

**Relaxation window.** Only the part of the trajectory where (i) the plateaus have formed
and (ii) the wall is far from both ends may be fitted. Proposed window:
t_min = 10 N^{1/2} (estimate, to be replaced by the measured plateau-formation time) and
x_s(t) within [0.15 N, 0.85 N] on average. Both limits are parameters of the fit script,
and test S7 varies them.

**Parameter points.**

| point | α | β | expected v | expected D | purpose |
|---|---|---|---|---|---|
| S-a | 0.1 | 0.1 | 0 | 0.1125 | pure diffusion, coexistence line |
| S-b | 0.1 | 0.2 | +0.1 | 0.1786 | slow drift to the right |
| S-c | 0.1 | 0.3 | +0.2 | 0.25 | faster drift, tests the sign |
| S-d | 0.3 | 0.1 | −0.2 | 0.25 | mirror of S-c (particle–hole, [EX] A.5) |

N = 100, 200, 400 at point S-a; N = 200 at the others.

**Cost estimate (estimate, measure and report the real number).** The number of events per
unit time is ≈ Σ_i ρ_i(1−ρ_i); for a wall between 0.1 and 0.9 this is ≈ 0.09 N. For N = 200,
T = 600 and M = 400 runs: ≈ 0.09·200·600·400 ≈ 4×10⁶ events — seconds of CPU time. The
calibration runs for E1 (long single runs at α = β, [K] Part D) dominate the cost of this
stage, not the ensemble runs.

---

## E. Measurements

Per run, after the warm-up/relaxation window has been *recorded but not fitted*:
- n(t_k): particle number on the time grid (needed for ⟨x_s⟩ and Var[x_s]).
- Accumulate Σ_runs n(t_k) and Σ_runs n(t_k)² separately, so that the ensemble mean and
  variance at each grid time are available without storing all trajectories.
  Store the full n(t_k) table as well if M·n_obs ≤ 10⁶ (needed for bootstrap errors, Part F).
- The conditioned profiles ρ_n(i) and P(n) come from the long steady-state runs of [K]
  Part C at α = β, not from these ensemble runs.
- One trajectory per parameter point is dumped in full (all sites, ~20 times) for the
  illustrative figure with estimator E3.

---

## F. Errors

- v and D come from weighted least-squares straight-line fits of ⟨x_s(t_k)⟩ and
  Var[x_s(t_k)] against t_k.
- The points of these fits are **strongly correlated in time** (the same M trajectories are
  used at every t_k), so the naive least-squares error underestimates the uncertainty.
  Use a **bootstrap over runs**: resample the M trajectories with replacement B = 200 times,
  refit, and take the standard deviation of the resulting v and D. Report the bootstrap
  errors; also report the naive fit errors so the difference is visible.
- Sanity scale: for the variance of a variance, σ(Var)/Var ≈ √(2/M) ≈ 7 % at M = 400, which
  is the floor on the per-point error of the D fit.
- Every number reported with an error bar ([K] Part E rule).
- Pass rules are those of [K] Part G: single numbers within 3σ; correlated multi-point
  comparisons (profiles, P(n)) by Hotelling T² with the automatic block length (rule v2,
  [K] Part E); the "no point beyond 4σ" rule uses the t-distribution limit of the error
  bars actually used (5.10 for 20 blocks).

---

## G. What this stage hands to later stages

- The calibration table n ↔ x_s and the estimator code are reused for the two-species
  shock and for the driven runs.
- v and D are the input parameters of the domain-wall (tridiagonal random walker) and
  Fokker–Planck reduced models listed in the project rules §6 C and on the extension slides.

---

## H. Validation tests

| # | Test | Reference | Status of the reference | Pass criterion |
|---|---|---|---|---|
| S1 | Core identity: `tasep1_shock --init empty` vs. `tasep1`, same seed, same parameters | [K] program | our own code | bit-identical J and ρ_i |
| S2 | Exact P(n) at N = 10, α = β = 0.2 | master equation, [EX] B.3 | exact | [K] Part G rule for correlated points: Hotelling T² from block P(n) (one constraint, Σ P = 1: drop one n), plus no point beyond the t-adjusted 4σ limit |
| S3 | P(n) plateau at N = 50, α = β = 0.1 | uniform wall position ⇒ P(n) ≈ 1/[N(1−2α)] = 1/40 = 0.025; thesis Fig. 4.5 shows ≈ 0.024 | asymptotic argument + published figure | plateau within 10 % of 1/[N(1−2α)] |
| S4 | Time-averaged profile on the coexistence line is linear | [EX] A.3 (finite N, exact) and A.4 ([DEHP] (66)) | exact at finite N | Hotelling T² against the finite-N exact profile, block length from the rule v2 of [K] Part E (coexistence: T = 2×10⁷ at N = 100). **Not** a diagonal χ²: this is exactly the case where it failed in [K] |
| S5 | Velocity, points S-b, S-c, S-d | v = β − α (Part B) | identity under E2; theory under E1 | E2: within 3σ. E1: within 10 %, difference reported, not tuned |
| S6 | Calibration slope | dn/dx_s from the measured table vs. the assumed −Δρ | our measurement vs. assumption | report both; expect a steeper measured slope (thesis: ≈ −1.1 vs. −0.8 at N = 50) |
| S7 | Robustness | v, D vs. the fit window, vs. n_obs, vs. M, and vs. N (100, 200, 400) at point S-a | internal | all consistent within bootstrap errors |
| S8 | Particle–hole symmetry | v(α,β) = −v(β,α), D(α,β) = D(β,α) ([EX] A.5) | exact symmetry of the model | within 3σ |
| S9 | Diffusion coefficient | D of Part B | approximate theory | report the ratio D_meas/D_DWT; agreement to ~10 % expected, deviations discussed, never forced |

| U1–U4 | Unit tests (added 2026-11-28): E3 on hand-built configurations — U1 sharp wall at known x, U2 ties (incl. two that the version-1.1 equality test missed), U3 Bernoulli walls vs an exact rational-arithmetic reference; U4 `--init bernoulli`: mean n(0) = αx0 + (1−β)(N−x0) | exact / analytic | our own code | U1–U3 identical; U4 within 3σ (over 20000 seeds) |

Also in S6 (reported): the in-ensemble calibration slope at S-a, N = 50 (question 5), against
the thesis value ≈ −1.1 and the 1/N extrapolation of the in-ensemble S-a slopes at N = 100,
200, 400. Rows of S9 whose criterion is the curvature c (not D/D_DWT) carry the status
"pass (c test)" / "FAIL (c test)".

S1–S4, U1–U4 and S8 are hard tests (exact references or an internal identity) and must
pass. `test_shock_1species.py --s1` runs S1 and U1–U4 alone (fresh, under a minute).
S5 (E1 part), S6 and S9 are comparisons with theory: their outcome is a *result* of the
stage.

---

## I. Published figures to reproduce

Reference images in this folder's `Ref Figures/`. All three come from the Yeşil thesis
Sec. 4.1 and **move here from `KMC_1SPECIES.md`** (they were T1–T3 there), because they are
shock measurements. Parameters: N = 50, α = β = 0.1, no driving.

| # | Original figure | Reference image | What to reproduce | What must match |
|---|---|---|---|---|
| TS1 | Thesis Fig. 4.3: shock profiles ρ_n(i), n = 10, 15, …, 40 | `Yesil_thesis_fig4_3.png` | conditioned profiles ρ_n(i) vs. i | error-function-shaped steps whose position moves left as n grows; same step positions |
| TS2 | Thesis Fig. 4.4, main panel | `Yesil_thesis_fig4_4.png` | n vs. x_s from the midpoints of ρ_n(i) (estimator E1) | approximately linear, decreasing, same range; deviations near the boundaries; report the fitted slope |
| TS3 | Thesis Fig. 4.5: P(n) | `Yesil_thesis_fig4_5.png` | time-weighted P(n), n = 0…50 | flat plateau ≈ 0.024 for roughly 10 ≲ n ≲ 40, falling to 0 at both ends (see S3) |

Notes carried over unchanged from the earlier spec:
- The vertical axis of Fig. 4.3 runs from 0.01 to 0.11 while the densities should run from
  α = 0.1 to 1−β = 0.9. The thesis does not state the normalization used for this plot.
  Compare step shapes and positions, not absolute values, and report our normalization.
  (Open question for Prof. Yalabık.)
- The insets of Fig. 4.4 (sinusoidal driving, τ = 120) belong to the driven stage.
- These are Monte Carlo results: agreement is judged within our error bars and the visual
  precision of the published plots.

**Comparison with the thesis (2026-11-28, review item 10).** Values read off the published
images by eye (±0.3 site, ±0.5 particle); ours from `data/calib_steady_N50.csv` and S3.
Check images: `Ref Figures/Yesil_thesis_fig4_{3,4,5}_check.png`.

| n | 10 | 15 | 20 | 25 | 30 | 35 | 40 |
|---|---|---|---|---|---|---|---|
| thesis Fig. 4.3: midpoint (axis 0…49) | 43.8 | 37.4 | 30.9 | 24.5 | 17.9 | 10.5 | 5.1 |
| ours: x_s(n), sites 1…N | 44.10 | 37.88 | 31.70 | 25.49 | 19.30 | 13.13 | 6.89 |

- **TS1 (Fig. 4.3): matches in shape and, up to about one site, in position.** Same
  error-function steps, same order and spacing. Ours lie 0.3–1.4 sites to the right for
  n ≤ 30 and 1.8–2.6 for n = 35, 40. The thesis axis starts at i = 0, so its sites are
  probably numbered 0…N−1; with +1 the difference is −0.7…+0.4 for n ≤ 30. The slope
  implied by Fig. 4.3 is (40 − 10)/(5.1 − 43.8) = −0.78, close to ours, −0.807 ± 0.0001.
  The normalization (plateaus ≈ 0.0125 and 0.1 instead of 0.1 and 0.9, ratio 8 instead
  of 9) is still unexplained (question 1).
- **TS2 (Fig. 4.4): does not match, and does not follow from the thesis's own Fig. 4.3.**
  The thesis plots n at integer x_s = 5…48 (n = 43 at x_s = 10, n = 6 at x_s = 40: slope
  ≈ −1.23 over 10…40; n = 0 for x_s ≤ 4 and at 49, an artefact of empty bins). By Fig. 4.3,
  n = 40 has its midpoint at x ≈ 5 and n = 10 at x ≈ 44, which gives slope −0.78. Ours is
  linear with −0.807 over 0.2N…0.8N, n = 46 at x_s = 1.3 down to n = 4 at x_s = 50, and has
  no zero artefacts. The integer steps suggest that Fig. 4.4 was made with a different
  procedure, e.g. ⟨n⟩ binned by an integer x_s taken from single configurations. That is
  our hypothesis, not checked; it is behind questions 2, 3 and 5.
- **TS3 (Fig. 4.5): matches.** The plateau is 0.02468 ± 0.00036 for n = 20…30 (thesis
  ≈ 0.0244, flat from n ≈ 10 to 40). Both fall to 0 at both ends over about 10 particles
  with the same shape. Our curve is noisier: the thesis run is longer and shows no error
  bars.

---

## J. Presentation figures

Prefix **PS**. Conventions as in [K] Part H: KMC = points, theory = lines, axis labels with
symbols, parameters in the legend. **Figure style (agreed after the [K] figures):** one colour
per parameter point S-a…S-d, used in every PS figure; KMC as plain dots (no error bars when
they are smaller than the dots); the statistical uncertainty, where it matters, as a light
shaded band around the theory line instead of error-bar caps; inward ticks on all four
sides with minor ticks; no numbers printed inside the plot area; legends in empty space,
without a frame. Reuse `sci_ticks()` and the save settings of `fig_validation_kmc_1species.py`.

**Figure file format.** The presentation and report figures (the PE/PK/PS series, i.e. the
ones that go into the Overleaf document) are written as **PNG at 300 dpi**
(`savefig(..., dpi=300)`), one file per figure, named after its ID. Not PDF: the report is
assembled in Overleaf from image files. Not JPG either: JPEG compression blurs thin lines
and axis text, while Overleaf embeds PNG exactly like any other image and the files stay
small for line plots. Validation and cross-check figures may stay in any format.


| # | Slide | Figure |
|---|---|---|
| PS1 | One species: shock velocity and diffusion (left panel) | ⟨x_s(t)⟩ vs. t for points S-a…S-d, with the straight-line fits. Slide version `PS1_shock_mean_position.png`: E3 only (dots, fit line, bootstrap band), no title, legend S-a…S-d only (8 pt), no numbers in the panel; the values of v, N, M and β−α are the caption line in `data/fig_summary_shock.txt`. Report version `PS1_shock_mean_position_report.png`: E3 and E2, v in the legend |
| PS2 | One species: shock velocity and diffusion (right panel) | Var[x_s(t)] vs. t for the same points, with the fits. Slide version `PS2_shock_variance.png`: E3 only (dots, fit, bootstrap band), S-b at N = 400 from all 14 seed sets pooled (M = 5600, whole grid), no title, legend S-a…S-d only (8 pt), no numbers in the panel; 2D, the DWT value (approximate theory), N, M and the note that S-c and S-d coincide (particle–hole symmetry) are the caption line in `data/fig_summary_shock.txt`. Report version `PS2_shock_variance_report.png`: E3 and E2, first seeds, values in the legend |
| PS3 | backup | the ρ_n(i) family (TS1) with the measured midpoints marked |
| PS4 | backup | n vs. x_s (TS2) with both the measured slope and the assumed −Δρ line |
| PS5 | backup | P(n) (TS3) with the 1/[N(1−2α)] plateau drawn as a horizontal line |
| PS6 | backup | one single trajectory: snapshots of ρ_i at ~6 times, illustrating the wall and estimator E3 |
| PS7 | report | D/D_DWT of E3 for 5 points: S-a (weighted mean over N = 100, 200, 400), S-b N = 400 and N = 800 (14 seed sets pooled), S-c N = 400, S-d N = 400; dot inside a light shaded ±1σ box (bootstrap), no error bars, line at 1 labelled "DWT", no title or legend; caption line in `data/fig_summary_shock.txt` (`PS7_D_over_DWT_report.png`). The earlier full version (every main ensemble, E3 filled, E2 open, pooled S-b diamonds, error bars) is kept as `PS7_D_over_DWT_report_full.png` |

PS3–PS5 take N, α, β from the thesis-point parameters of the script (`TS_N`, `CAL_A`,
`CAL_B`), with −Δρ and 1/[N(1−α−β)] computed from them.

The deck's slide "One species: shock velocity and diffusion" uses PS1 and PS2 only.
PS3–PS6 are backup material for questions.
PS1–PS6 follow the common slide style of `KMC_1SPECIES.md` Part H (no title, units on the
axes: t in 1/hop rate, x_s in sites; caption lines in `data/fig_summary_shock.txt`); PS4 and
PS5 show the ±1σ of the points as a light band, PS6 keeps the time of each panel as a small
panel heading.

---

## K. Interface and output

```
tasep1_shock N alpha beta T n_obs runs seed0 [--init wall|empty|bernoulli x0]
             [--cond-window t_lo t_hi] [--dump-traj k] [--out file.csv]
tasep1_shock --steady M N alpha beta t_warm T seed [any tasep1 option]
tasep1_shock --e3 alpha beta 0011...      (E3 of one configuration; unit tests U1-U3)
```

**Version 1.2 (2026-11-28, review fixes; physics unchanged):**
- Ensemble mode accepts only shock parameters, α < ½ and β < ½ (otherwise "invalid
  parameters"); `--steady` has no such check (S1 uses β = 0.6).
- E1 is implemented **in Python only** (`fig_shock_1species.py`: the calibration table is
  applied to n(t_k) of `[runs]` by `xs_converter`). The C program's E1 columns
  (`mean_xs_E1`, `var_xs_E1`), the `[calib]` section and the `--calib` option were removed,
  because no test or figure read them.
- E3 ties: s(x) = m(x) − c(N − x) is evaluated from the integer count m(x) and two values
  count as equal when |s − best| < 10⁻⁹. Version 1.1 compared a running floating-point sum
  with `==` and missed exact ties when c is not a binary fraction (c = 0.4, 0.45, 0.6 at
  S-c, S-b, S-d; U2 shows two such cases). The distinct values of s differ by at least
  1/q for c = p/q (0.05 here), so the tolerance cannot merge different values.

**Design choice (agreed 2026-11-28, not from the article):**
- `--steady M` runs the unchanged `tasep1` steady state (same arguments, same output, test
  S1) and appends `[P_n_blocks]`: P(n) in M equal-time micro-blocks, aligned with
  `--profile-blocks M`, for the T² test of S2 and the plateau error of S3.
- `--cond-window t_lo t_hi` measures ρ_n(i) inside the ensemble (time-weighted over
  [t_lo, t_hi] of every run, with the core's own measurement code), in 8 groups of runs
  (r mod 8), for the in-ensemble E1 calibration at S-b, S-c, S-d (and the cross-check at
  S-a). It does not change the trajectories (checked in S1).
- `--init bernoulli x0` (design choice, agreed 2026-11-28): sites 1…x0 occupied with
  probability α, sites x0+1…N with probability 1−β (the plateau product measures), drawn with
  `genrand_res53()` right after `init_genrand(seed0 + r)`. Used at S-b, S-c, S-d instead of
  the sharp empty|full wall, at **N = 400**, with x0 = N/2 − vT/2 and the longest T (multiple
  of 10) with |v|T/2 + 3√(2DT) < 0.4N: S-b T = 1710, x0 = 114; S-c T = 940, x0 = 106;
  S-d T = 940, x0 = 294. S-a keeps the sharp wall (N = 100, 200, 400). The first N = 200
  sharp-wall runs at S-b, S-c, S-d are kept only for the in-ensemble E1 negative result.
  S-b also at **N = 800** with the same rule (T = 4100, x0 = 195, seeds 1000000+r): a
  finite-size check of D, not shown in PS1/PS2. Repeats with new seeds (role "rep"):
  S-b N = 400 (seeds 1100000+r) and N = 800 (seeds 1200000+r), same T and x0, pooled with
  the first seeds of the same N (M = 800) for the S-b decision (Part L). Validation sets
  (role "val"): 12 more per N (seeds 2001000 + 1000k and 3001000 + 1000k, k = 0..11, i.e.
  first seeds 2001000..2012000 and 3001000..3012000), pass 1 only, E2 and E3 only; with the
  main and rep sets 14 per N, for the error check of c and the pooled fits (S9).
  Role "q5" (2026-11-28): S-a at N = 50, sharp wall, T = 0.06 N² = 150, seeds 50000+r,
  with the `--cond-window` pass, for the in-ensemble calibration slope of question 5 (S6).
- **E3, redefined (agreed 2026-11-28):** least-squares step of the configuration itself,
  x = argmax_x Σ_{i>x} (τ_i − c), c = (ρ_L + ρ_R)/2 = (α + 1 − β)/2, no smoothing window;
  ties: mean of the first and last argmax. Computed for every run at every grid time
  (`[runs_E3]`, and mean/var in `[grid]`). E3 v is the real test of v = β − α (E2 v is an
  identity); PS1 and the report version of PS2 show E2 and E3, the slide version of PS2
  E3 only; E1 is not shown.
- `[fits]` is written by `fig_shock_1species.py` to `data/shock_fits.csv`, because the fits,
  the calibration and the bootstrap are done in Python.

Output CSV, `#` header lines listing N, α, β, T, n_obs, runs, seed0, initial condition,
estimators, program version, compile flags and measured run time;
then the sections:

```
# [grid]  k, t, mean_n, var_n, mean_xs_E2, var_xs_E2, mean_xs_E3, var_xs_E3
# [profile_t] k, t, rho_1..rho_N    (ensemble mean instantaneous profile; measured t_min)
# [runs]  run, n_0..n_nobs          (every run, if runs (n_obs+1) <= 1e6; bootstrap)
# [runs_E3] run, x_0..x_nobs        (E3 of every run, same condition)
# [cond_groups] g, n, time, rho_1..rho_N   (only with --cond-window)
# [traj]  run, t, i, tau_i          (only with --dump-traj)
# [stats] events, MCS, t_final, cpu_seconds, events_per_cpu_second
# [fits]  quantity, value, err_bootstrap, err_naive, theory_value   (data/shock_fits.csv)
```

---

## L. Self-check

**Possible mistakes in this spec.**
- The relaxation-window estimate t_min = 10 N^{1/2} is a guess with no derivation; the
  plateau-formation time should be measured (S7) and the number replaced.
- E1 uses a calibration measured in the *steady state* at α = β, then applies it to a
  *transient* ensemble at α ≠ β. The conditioned profiles may differ between the two
  situations; S6 and S7 can expose this but do not prove it is harmless. This is the
  weakest methodological point of the stage.
- M = 400 and n_obs = 30–50 are estimates taken from my own pre-check, not from the thesis.
- The bootstrap-over-runs error is correct for the ensemble but says nothing about
  systematic error from the fit window; S7 is the only guard.

**Overstatement risks flagged in the text.** v = β−α under estimator E2 is an identity, not
a test of domain-wall theory (Part B); D is a theory comparison and is expected to deviate
by a few percent in either direction (my pre-check: −5 % and +3 %).

**Results that change this self-check (2026-11-28, design choices agreed with the team).**
- The in-ensemble E1 calibration (ρ_n(i) measured inside the transient ensemble) is biased
  by regression dilution: plateau particle-number noise flattens x_s(n). At N = 200 with
  the sharp start the slopes were dn/dx_s ≈ −1.0 (S-b) and −2.2 (S-c, S-d) instead of −Δρ,
  and v_E1 came out 32–74 % low. Kept in the report as a negative result.
- t_min with the Bernoulli start: plateaus exist from t = 0, so the front criterion does
  not apply; t_min = first grid time from which the E3 fits of v and D agree within 2σ
  (paired bootstrap) with the fits over the second half of the window (design choice).
- S-b diffusion (round 3): E3 D/D_DWT = 1.148 ± 0.058 (N = 400) and 1.098 ± 0.053
  (N = 800), no N trend (z = −0.64). At N = 400 Var[x_s] (E3) bends upward late
  (c t² term z = +3.0; window end halved z = −3.1, the same feature); not at N = 800
  (z = −0.65). Fewer than 0.3 % of the runs pass 0.9 N, so the exit boundary is not the
  cause. DWT is an approximate theory; nothing was tuned.
- S-b decision (round 4, rule fixed before the runs: pool all seeds per N; pooled E3
  D/D_DWT within 2σ of 1 and c consistent with 0 → fluctuation; ≥ 3σ → open result):
  new seeds give E3 D/D_DWT = 0.950 ± 0.042 (N = 400) and 0.955 ± 0.047 (N = 800); pooled
  1.052 ± 0.039 (z = +1.35, c: z = +2.00) and 1.028 ± 0.036 (z = +0.79, c: z = −2.73).
  **S-b excess not reproduced; consistent with a fluctuation.** The original FAIL rows are
  kept with this note. The c t² test failed 3 times in 8 single ensembles, with both signs
  (+3.02, −3.48 among them). Check of its error (round 5, agreed 2026-11-28): 12 more seed
  sets per N at S-b (role "val", pass 1 only, E2/E3), 14 independent sets per N with the
  main and rep sets, common window 0..T. Seed-to-seed sd of c / mean bootstrap error:
  1.15 (E3) and 0.91 (E2) at N = 400, 0.98 (E3) and 0.59 (E2, error too large) at N = 800;
  the sd of 14 values is itself uncertain by ±20 %. RMS z: 1.08, 0.98, 1.19, 0.56. A
  bootstrap with the weights recomputed in every resample gives the same errors (within
  1 %); GLS with the 4th-moment covariance was also validated but not adopted (kept the
  bootstrap). So the error of c is right; the two |z| ≈ 3 values are isolated; the FAIL
  rows are kept with this note, threshold unchanged. (The explanation "c is heavier-tailed
  than Gaussian" was a hypothesis; it was tested in round 6, see below, and is not
  supported.) Final curvature test, all 14 sets pooled (M = 5600):
  E3 c = (1.6 ± 6.5)·10⁻⁶ (z = +0.24) at N = 400 and (−5.1 ± 2.5)·10⁻⁶ (z = −2.07) at
  N = 800; pooled E3 D/D_DWT = 1.021 ± 0.015 (N = 400) and 0.998 ± 0.014 (N = 800).
- E2 diffusion carries a deterministic bias: Var(x_E3 − x_E2) follows the plateau number
  noise [x α(1−α) + (N−x) β(1−β)]/Δρ², which changes as the wall moves, so D_E2 is shifted
  by v[α(1−α) − β(1−β)]/(2Δρ²): −4 % of D_DWT at S-b, −13 % at S-c and S-d. Measured
  drift of Var(x_E3 − x_E2): 118 → 84 at S-b N = 400 (predicted 114 → 90). S9 reports
  the predicted shift against the measured (D_E2 − D_E3)/D_DWT (paired bootstrap): S-b
  −0.040 vs +0.095 ± 0.061 (N = 400) and −0.097 ± 0.046 (N = 800); S-c, S-d −0.133 vs
  −0.213 ± 0.078 and −0.005 ± 0.074 (|z| ≤ 2.2, the D difference is noisy).

- Round 6 (review fixes, 2026-11-28, physics and pass rules unchanged):
  - *E3 ties* (Part K, version 1.2): the rerun changes E3 only at S-b, S-c, S-d (c = 0.45,
    0.4, 0.6; S-a has c = 0.5, exact in binary, and is unchanged): S-c v 0.20107 → 0.20139,
    D/D_DWT 0.958 → 0.961; S-d v −0.20014 → −0.19988, D/D_DWT 0.963 → 0.960; S-b N = 400
    D 0.2050 → 0.2051; the pooled S-b values and every pass/fail status are unchanged.
  - *Heavy-tail check of the c test.* 2000 synthetic ensembles per N (M = 400 Gaussian
    walkers with the pooled E3 v and D, Gaussian start offset and white E3-sized position
    noise from the pooled lag-1 increments; same grid, fit and bootstrap): |z_c| > 3 in
    0.60 ± 0.17 % (N = 400) and 0.30 ± 0.12 % (N = 800), sd(z) = 1.03 and 1.04 (normal:
    0.27 %, 1). The measured displacement x_E3(T) − x_E3(0) has excess kurtosis
    −0.011 ± 0.065 (N = 400) and +0.067 ± 0.065 (N = 800): the walker is Gaussian within
    errors. **Heavier tails of c are not supported.** The bootstrap error is right for
    Gaussian walkers too (sd(z) ≈ 1.03). The two |z| ≈ 3 sets are among the four that
    started the check; the 24 validation sets, run afterwards, have none. Under the
    synthetic rate, one value above 3 in 14 sets has probability 0.08 (N = 400) and 0.04
    (N = 800). So the two FAILs are best read as statistical fluctuations picked out by
    looking; we keep them as FAIL, with this note.
  - *Q5, in-ensemble calibration at the thesis size* (S-a, N = 50, sharp wall, T = 150):
    dn/dx_s = −1.109 ± 0.024, against the thesis's ≈ −1.1 (+0.8 %). The 1/N line through
    the in-ensemble S-a slopes at N = 100, 200, 400 (−0.959, −0.875, −0.837; χ² = 0.06
    for 1 dof) extrapolates to −1.116 ± 0.029 at N = 50 (z = +0.18) and to s_∞ = −0.797
    for N → ∞. The steady-state calibration gives −0.807 at every N. So the thesis value
    −1.1 is what an *in-ensemble* calibration (profiles conditioned on n inside the
    relaxing ensemble from the sharp wall) gives at N = 50. It is a finite-size effect of
    that calibration and tends to −Δρ = −0.8 for large N. This is our reading, not the
    thesis's statement (question 5).
  - *t_min of the Bernoulli rule over the 14 S-b sets:* 0 in 13 of 14 at N = 400 (one set
    726.75, T = 1710) and in 12 of 14 at N = 800 (205 and 1332.5, T = 4100). The rule is
    kept as measured, with no change after the fact. The pooled S-b fits use the whole
    grid for all sets (S9).
  - *Report table:* a "|" inside a cell (|z|) broke the markdown table of
    `test_report_shock.md` in the S7 and S9 rows; cells are now escaped (`\|`). The
    numbers are unchanged.

**Windows environment (2026-11-28).** In the Spyder runtime Python on the user's PC
(`spyder-6/envs/spyder-runtime`), `numpy.linalg.lstsq` (called by `np.polyfit`) dies with
"Windows fatal exception: code 0xc06d007f" (a DLL procedure not found: broken BLAS/LAPACK
build in that environment); the full test run therefore stopped silently after
calib_steady_N50.csv (first polyfit). Found with the probe in run_check.bat and
faulthandler. Not a bug of our code; the PC data are identical to the Linux runs. S1
(`--s1`, no LAPACK) passes 5/5 on Windows. The full suite needs a Python whose numpy
LAPACK works (a different environment); nothing was installed.

**Questions for Prof. Yalabık.**
1. How was ρ_n(i) normalized in thesis Fig. 4.3 (axis 0.01–0.11 instead of 0.1–0.9)?
2. Which definition of the shock position was used for Fig. 4.4 — the midpoint of the
   conditioned profile, or a fit of an error function to it?
3. Is the measured slope ≈ −1.1 in Fig. 4.4 (vs. the naive −0.8) understood, i.e. is it a
   finite-size effect at N = 50, or a consequence of the chosen definition of x_s?
4. For the later driven runs, should x_s be taken from the calibrated particle number (E1)
   throughout, since n is the quantity the article itself reports?
5. Our steady-state calibration at N = 50, α = β = 0.1 gives dn/dx_s = −0.807 ± 0.0001
   (−0.803, −0.801, −0.801 at N = 100, 200, 400), i.e. the naive −Δρ = −0.8, while
   thesis Fig. 4.4 shows about −1.1. Which definition of x_s, or which normalization of n,
   gives −1.1? *Our test (round 6):* an in-ensemble calibration at N = 50, i.e. profiles
   conditioned on n inside the ensemble relaxing from the sharp wall, gives −1.109 ± 0.024.
   That matches the thesis and the 1/N trend of our in-ensemble slopes, which tend to
   −0.80. Was Fig. 4.4 made from such transient runs? The thesis's own Fig. 4.3 implies
   −0.78 (Part I).
