# One-species TASEP with BKL kinetic Monte Carlo (C): specification

Read the general method file (BKL kinetic Monte Carlo) first; this file only adds what is
specific to the one-species TASEP. Purpose of this stage: build and validate the KMC on a
model with an exact solution before moving to two species.

Three code files are produced for this stage:
1. teaching version of the simulation (working folder),
2. compact final version (final folder; identical results for the same seed),
3. a validation figure script (Python) that puts KMC results on the published exact figures
   and produces the presentation figures (Parts G and H).

Exact references for the tests are in the one-species exact-solution file
(Parts A–F there; cited below as [EX]). The shock (domain wall) measurements that used to
be Part F and figures T1–T3 of this file now have their own specification,
`SHOCK_1SPECIES.md` (workplan item A3; cited below as [SH]); the program built here is the
one it reuses.

---

## A. Model

Open lattice of N sites, τ_i ∈ {0,1}, i = 1..N.
- Entry: if τ_1 = 0, a particle enters at site 1 with rate α.
- Hop: if τ_i = 1 and τ_{i+1} = 0, the particle hops to i+1 with rate 1.
- Exit: if τ_N = 1, the particle leaves with rate β.
Time is in units of the inverse hop rate. This is the model of Derrida et al. (1993),
Eqs. (1)–(3).

Ring mode (test only): N sites on a circle, fixed number M of particles, hop rate 1,
no entry or exit; the hop from site N goes to site 1.

---

## B. Events and data structures

- **Active bonds.** Bond i means (i, i+1). It is active if τ_i = 1 and τ_{i+1} = 0.
  Store active bonds in an array `active[0..n_active−1]` with an index map `pos[i]`
  (−1 if inactive). Add: append and set `pos`. Remove: move the last element into the
  freed slot and update its `pos`. Both O(1).
- **Boundary events.** Entry is present if τ_1 = 0; exit is present if τ_N = 1.
- **Total rate.** R = α·[τ_1 = 0] + β·[τ_N = 1] + n_active.
- **Selection.** With u2 ∈ [0,1): x = u2·R. If entry is present and x < α → entry.
  Otherwise subtract α (if present); if exit is present and x < β → exit. Otherwise
  subtract β (if present) and take `active[(int)(x)]`, which is uniform over active bonds
  because x is uniform in [0, n_active). Guard against the index n_active (round-off).
- **Local update.** After a change at site i, recheck bonds (i−1, i) and (i, i+1)
  (only those that exist). Entry changes site 1; exit changes site N; a hop on bond i
  changes sites i and i+1, so recheck bonds i−1, i, i+1.
- **Counters.** Use 64-bit integers for event counts.
- **Random generator.** The verified `mt19937ar.c` is used unmodified, wrapped in its own
  translation unit (`mt19937ar_lib.c`: `#define main mt19937ar_reference_main`, then
  `#include "mt19937ar.c"`), with `mt19937ar.h` declaring prototypes only. This matters:
  `mt19937ar.c` defines `N` (624) and `M` (397), which are our lattice size and our ring
  particle number, so that file must never be included into any other translation unit.
  K1 is then a call to `mt19937ar_reference_main()` from the test program.

R > 0 always holds on the open chain (an empty lattice still allows entry), so Δt is
always finite. In ring mode there are no boundary events, bond N means (N, 1), and R =
n_active > 0 as long as 0 < M < N.

---

## C. Time loop and measurements

Per step (general method file, Secs. 3 and 6):
1. Δt = −ln(u1)/R with u1 ∈ (0,1].
2. If past the warm-up: add the current configuration's contributions over Δt.
3. t += Δt; select and apply the event; update the bond list and R.

Measured after the warm-up t_warm, over the measuring time T:
- **Density profile ρ_i:** time-weighted occupation of each site (lazy per-site
  accumulation: store the last change time of each site).
- **Current J:** number of exits / T. Also count entries; entries/T must agree with it within
  errors (current conservation). Optionally also hops across the middle bond / T.
- **Particle-number distribution P(n), n = 0..N:** time-weighted histogram.
- **Bulk density:** average of ρ_i over the middle third of the lattice
  (i from N/3 to 2N/3), used for the phase diagram.
- **Profiles conditioned on the particle number, ρ_n(i):** for each n, the time-weighted
  average of τ_i over the periods when the lattice holds exactly n particles (an N×(N+1)
  accumulator). Needed by the shock stage ([SH], estimator E1 and figures TS1–TS2).
- **Time series of n(t) for the error analysis:** the particle number sampled on a uniform
  time grid (default 10⁴ points over the measuring time), written to the output. Used for
  the autocorrelation function and the block-averaging plateau (Part E, figure PK6).
- **Configuration histogram (small N only, N ≤ 10):** time-weighted probability of each of
  the 2^N configurations, for test K4.

Initial configuration: empty lattice (default; record it in the output header).

---

## D. Warm-up and run length

Results must not depend on the warm-up: always check by doubling t_warm.
Rough guide for the relaxation time (to be confirmed by that check):
- LD and HD phases: of order N/|v|, the time for a domain wall to cross the lattice
  (|v| = |β − α|, domain-wall theory).
- Maximal current phase: grows like N^{3/2} (dynamical exponent z = 3/2; Chou, Mallick &
  Zia 2011).
- Coexistence line α = β < ½: the shock wanders diffusively, crossing time of order N²/D
  (D from [SH] Part B). For N = 100 and α = β = 0.2 this is of order 10⁴–10⁵ time units, so
  these runs must be much longer than the others.
Choose T as many times the relaxation time; the error analysis (Part E) shows if it is enough.

Cost estimate: the number of events per unit time is R, roughly N·ρ(1−ρ) + O(1), i.e.
about N/4 in the maximal-current phase. N = 100 and T = 10⁶ is therefore of order
2–3 × 10⁷ events (seconds of CPU time). Report the measured run time.

---

## E. Errors

- Block averaging within each run: B = 20 equal blocks of the measuring time; increase
  the block length until the error estimate stops growing (general method file, Sec. 7).
- Independent runs with different seeds for the final numbers; report mean ± standard error.
- Every reported number carries an error bar.
- **Autocorrelation function** of the n(t) time series, C(s) = ⟨n(t)n(t+s)⟩ − ⟨n⟩²,
  normalized by C(0), and the integrated autocorrelation time τ_int = Σ C(s)/C(0) up to the
  first zero crossing. Consistency check: the block-averaging plateau must agree with
  Var(mean) ≈ 2 τ_int Var(n)/T (general method file, Sec. 7).
- **Honesty of the error bars (test K12):** the quoted error must describe the actual
  scatter between independent runs, not only scale correctly with T. Run K12 at the
  **coexistence point** α = β = 0.2, N = 100 (MC optionally as a cheap second case):
  MC has a short correlation time, so block errors are honest there almost by
  construction and the test proves little; coexistence is where they can fail.
- **Block profiles for the multi-site tests (`--profile-blocks M`, rule v2).** During the
  run the density profile is accumulated in M = 4096 equal-time micro-blocks of length
  ℓ = T/M (about 3 MB at N = 100). The block length cannot be fixed in advance, because
  τ_int is measured from the same run; it is chosen afterwards, in the analysis:
  1. **τ_int** of the slowest observable, from the M micro-block means (batch means):
     τ_int = τ_b · ℓ · Var(micro-block means)/Var(n), where τ_b is the integrated
     autocorrelation time of the micro-block series with Sokal's automatic window
     (smallest W with W ≥ 6 τ_b). Observable: n(t) on the open chain; on the ring, where n
     is conserved, n_half = particles on sites 1…N/2. Micro-blocks longer than τ_int are
     allowed: they are already independent, and the batch-means estimate needs no finer
     resolution.
  2. **Accept τ_int** only if its relative error √(2(2W+1)/M) ≤ 10 %.
  3. **Block length:** open chain L = 10 τ_int; ring L = 10·max(τ_int, N/|1−2ρ|), ρ = M_ring/N.
     On the ring the slow mode is a density wave circulating with period N/|1−2ρ|; its
     autocorrelation oscillates, so τ_int (where the lobes cancel) underestimates it. At
     ρ = ½ on the ring there is no rule: stop. Merge ⌈L/ℓ⌉ micro-blocks per block,
     B = ⌊M/⌈L/ℓ⌉⌋. Paired tests (K8, K11, K14) use the larger L of the two runs.
  4. **Outcome:** B > N → AUTO, Part G's T² applies; B ≤ N → RUN TOO SHORT (state the
     T needed, never shrink L); τ_int not accepted → FALLBACK (fixed B ≈ 200 and the
     Flyvbjerg–Petersen plateau printed), result INCONCLUSIVE, never pass.
  5. **r₁** = lag-1 autocorrelation of the B block means: a diagnostic, never a gate.
     INVESTIGATE (do not fail) if |r₁ − 0.55 τ_int/L| > 3/√B on the open chain, or
     |r₁| > 3/√B on the ring. The term 0.55 τ_int/L is the residual correlation expected
     for correct data under a single-exponential correlation (our fit: r₁ = 0.31, 0.13,
     0.054, 0.040, 0.030 at L = 2, 5, 10, 14, 20 τ_int). A flag with the gate satisfied
     means a slow mode τ_int missed. Do **not** use a fixed r₁ limit: with correlation
     injected between blocks (p = 100, B = 200) T² false-alarms 1.3 % at r₁ = 0.10, 7 % at
     0.15, 24 % at 0.21, 70 % at 0.30.
  Report next to every profile test: mode, τ_int ± error, W, L, L/τ_int, B, r₁, flag.
  The quoted per-site errors stay the B = 20 ones of the first bullet, kept as separate
  bookkeeping. The flag must not change anything else: same seed with and without it gives
  bit-identical J and ρ_i (test K15).
  *Status:* c = 6, the 10 % accuracy, L = 10 τ_int, M = 4096, the ring period rule and the
  0.55 coefficient are our design choices (standard practice, not from the article).
  Coexistence at N = 100 needs T = 2×10⁷ to meet the 10 % rule.

---

## F. Shock velocity and diffusion → moved

The shock measurements (wall initial condition, x_s(t), v and D against domain-wall theory)
are specified in `SHOCK_1SPECIES.md`, workplan item A3. This program supplies what that
stage needs: the `--init wall` initial condition, the conditioned profiles ρ_n(i), P(n) and
the n(t) time series. Nothing is removed from the code — only the analysis and the figures
live in the other file.

---

## G. Validation tests (all must pass before moving on)

### Pass criteria

**Single numbers** (a current, one density, a difference that should vanish): within 3σ of
the exact value, using the quoted error.

**Many numbers at once** (a whole profile, a set of configuration probabilities): "every
point within 3σ" is wrong — with 100 sites it fails by chance about a quarter of the time.
Two different rules apply, depending on whether the points are correlated.

- *Independent points* (configuration probabilities, K4): χ² over all points, passing
  inside the two-sided 99.73 % interval of the χ² distribution. **Subtract the
  constraints from the dof**: 16 configuration probabilities that sum to 1 give dof = 15,
  not 16; the same holds for any P(n) comparison and for the ring profile, where
  Σ_i ρ_i = M. Report the number of points beyond 3σ next to the expected 0.27 %.
- *Correlated points* (any density profile from a single run: K3, K6, K7, K8, K11, K14):
  the per-site deviations within one run are **not** independent — a shift of the shock,
  or a fluctuation of the total particle number, moves every site together, so a diagonal
  χ² is far too narrow. Measured by simulation on synthetic block profiles with one
  dominant collective mode, a diagonal χ² rejects *correct* data 46 % of the time at
  N = 100, B = 200, and 9 % at N = 20. Use **Hotelling's T²** instead, with the site
  covariance estimated from the B block profiles of Part E:

      T² = B (x̄ − μ)ᵀ S⁻¹ (x̄ − μ),     (B − N) T² / [N (B − 1)] ~ F(N, B − N),

  passing inside the two-sided 99.73 % interval of that F distribution. In the same
  simulation this holds its nominal 0.27 % false-alarm rate and still detects an injected
  profile bias 100 % of the time, so nothing is given up in sensitivity.

**In addition, for every multi-point test:** no single point beyond 4σ. T² judges the
profile as a whole and can dilute one bad site, which is exactly how a boundary-site bug
would look. The diagonal χ²/dof is still reported as a diagnostic number, explicitly
marked as *not* a pass criterion.

*Status of this rule:* our design choice, adopted after the first full run of the suite,
where the diagonal criterion produced seven failures that independent seeds showed to be
free of bias. The change, its justification and the original numbers must be recorded in
the test report — a criterion relaxed after it fails has to be visibly justified.

| # | Test | Exact reference | Pass criterion |
|---|---|---|---|
| K1 | RNG | `Mersenne Twister/mt19937ar.out` (official reference output) | identical output (integers and reals) |
| K2 | N = 1 | J = αβ/(α+β), ρ_1 = α/(α+β) | within 3σ |
| K3 | Ring, M particles, N sites | J = M(N−M)/[N(N−1)], ρ_i = M/N ([EX] A.6) | J within 3σ; profile by T² (dof reduced by the constraint Σρ_i = M) |
| K4 | Full distribution, N = 4 | P(configuration) from the master equation ([EX] Part B) | χ² with dof = 15 (the 16 probabilities sum to 1); note that they are also mutually correlated |
| K5 | Current, open chain | J_N = Z_{N−1}/Z_N ([EX] A.2) at N = 10, 50, 100 | within 3σ |
| K6 | Profile, open chain | ρ_i from [EX] A.3 at N = 10, 50, 100 | T² |
| K7 | Exact special points | α+β = 1 → ρ_i = α; α = β = ½ → J = ¼ ([EX] C.2, A3–A4) | J within 3σ; profile by T². At α+β = 1 the exact steady state is a product measure ([DEHP] Sec. 4(i)), so this is the one profile whose equal-time site correlations vanish: a failure on the *low* side there means the quoted errors are conservative, not that the sites are correlated — report it as such |
| K8 | Particle–hole symmetry | ρ_i(α,β) = 1 − ρ_{N+1−i}(β,α) ([EX] A5) | T² |
| K9 | Conservation | entry current = exit current | within 3σ |
| K10 | Convergence | error of J vs. measuring time T | slope −1/2 on a log–log plot |
| K11 | Warm-up independence | results with t_warm and 2 t_warm | J and ρ_bulk within 3σ; profile by T² |
| K12 | Honesty of the error bars | 20 independent seeds at **coexistence**, N = 100 (Part E); scatter of J and ρ_bulk vs. the quoted per-run errors; also the block-length plateau and the comparison with √(2 τ_int Var(n)/T) | χ² over 19 dof inside the two-sided 99.73 % interval; plateau reported |
| K13 | Time dependence | ensemble-averaged transient ρ_i(t) from an empty lattice vs. the exact P(t) = e^{Lt}P(0) ([EX] Part F); at N = 1 the analytic ρ(t) = [α/(α+β)](1 − e^{−(α+β)t}) | χ² over the (site, time) points, with the caveat that points sharing a trajectory are correlated, so the spread is wider than textbook; no point beyond 4σ |
| K14 | Rejection-based cross-check | same observables with `--method naive` (general method file, Sec. 9) | J within 3σ; profile by T²; attempt and rejection counts and CPU times recorded (they are the data for figure PK7) |
| K15 | Flags change nothing | same seed, with and without `--cond` and `--profile-blocks` | bit-identical J, ρ_i, P(n) and block output |
| K16 | Reproducibility | the same seed run twice | bit-identical output apart from the recorded CPU time |

ρ_i(t_k) in K13 is the **instantaneous** configuration at t_k, averaged over independent
runs — not a time-weighted average. This is the opposite convention to every other
measurement in the program, so it must be stated in the CSV header, or someone will later
"fix" it into a time-weighted average.

K13 is the only test here that can detect an error in the *waiting time*: K2–K9 are
steady-state quantities, which the general method file, Sec. 2, shows stay correct even with
the deterministic Δt = 1/R in place of −ln(u)/R. Since the whole project is about the
response to a drive of period τ, K13 must pass before any time-dependent stage. The
sensitivity of K13 is itself testable, and should be demonstrated once: a scratch build
using the deterministic Δt = 1/R must fail K13 while still passing the steady-state profile
test. Record that number in the report.

Parameter points (all phases):
- LD: α = 0.2, β = 0.6
- HD: α = 0.6, β = 0.2
- MC: α = β = 0.8
- Coexistence: α = β = 0.2 (expect a linear average profile; long runs, Part D)

### Published Monte Carlo figures to reproduce → moved
The thesis figures 4.3–4.5 (shock profiles ρ_n(i), n vs. x_s, P(n)), their reference images
and their pass criteria are now in `SHOCK_1SPECIES.md` Part I (TS1–TS3).

### Published figures with KMC points (validation figure script)
- **F1** (Blythe & Evans Fig. 15): KMC J at N = 2, 5, 10, 20, 50, 100 for (α,β) = (1,1) and
  (1,1/3), with error bars, on top of the exact curves.
- **F2** (Chou, Mallick & Zia Fig. 2a, L = 10): KMC J along two cuts of the surface
  (e.g. β = 1 with α varied, and α = β), on top of the exact cuts.

---

## H. Presentation figures (KMC side)

Same parameter points and axes as the exact figures ([EX] Part E), so they can be overlaid.

| # | Slide | Figure |
|---|---|---|
| PK1 | One species: kinetic Monte Carlo | ρ(i) vs. i for LD, HD, MC (N = 100), dots with a shaded ±1σ band |
| PK2 | One species: kinetic Monte Carlo | phase-diagram heatmap of ρ_bulk(α,β) on a 10×10 grid (N = 100) |
| PK3 | One species: comparison | J_KMC vs. J_exact at the test points (dots; the errors are smaller than the dots, stated in the caption) |
| PK4 | One species: comparison | difference map |ρ_bulk,KMC − ρ_bulk,exact|/σ on the same grid |
| PK5 | One species: comparison | error of J vs. run length T, log–log, with a T^{−1/2} reference line |
| PK6 | Extensions: statistical errors (left panel) | autocorrelation C(s)/C(0) of n(t) together with the block-averaging error estimate vs. block length, showing the plateau (N = 100, one point per phase) |
| PK7 | Extensions: which method is the most accurate? | BKL vs. the rejection-based scheme (general method file, Sec. 9): error of J against the exact value vs. CPU time, both methods, several run lengths |

The comparison figures PC1, PC2 (backup), PK3 and PK5 are written to
`3) Comparison of BKL and Exact/`; all presentation figures of the one-species stage are also
made by the compact script `-- Plain Codes/fig_1species.py` (identical PNGs).

The shock figures ⟨x_s(t)⟩ and Var[x_s(t)] are PS1–PS2 of `SHOCK_1SPECIES.md`.

**Common slide style (all presentation figures PE1, PE2, PK1, PK2, PC1, PC2, PK3, PK5, PS1–PS6).** No title; data = dots, exact or theory = lines (dashed for an approximate theory); uncertainty as light shaded bands or boxes, no error-bar lines or caps; inward ticks on all four sides with minor ticks; the same font sizes in every figure (axis labels 10 pt, tick labels 9 pt, legend 8 pt); short frameless legend in empty space; no numbers or text inside the plot area: parameters and results go to the caption lines (`caption <file>: …`) of the summary files `1) …/data/fig_summary_exact.txt`, `2) …/data/fig_summary.txt` and `4) …/data/fig_summary_shock.txt`; axis labels with units where they exist (t and T in 1/hop rate, x_s in sites, site i). The style is the dict `PRES_RC` of the figure scripts (`RC` in `-- Plain Codes/fig_1species.py`); The validation figures F1–F4 (exact, and with KMC points), PK4, PK6 and PK7 use the same style (3D surfaces of F2/F3 in the viridis colour map instead of the original jet, phase regions named LD/HD/MC only, panel letters (a)–(c), no minor-tick labels on log axes); the shock thesis checks TS1–TS3 and the shock report versions keep their own style.

PC2 (backup): signed deviation z = (ρ_KMC − ρ_exact)/σ of ρ_bulk on the 10×10 grid as a
diverging colour map with the fixed range −3…3 (colour bar labelled z) and the phase
boundaries drawn, next to a small panel with the histogram of the 100 z values and the
standard normal density; χ²/dof in the caption.

**Figure file format.** The presentation and report figures (the PE/PK/PS series, i.e. the
ones that go into the Overleaf document) are written as **PNG at 300 dpi**
(`savefig(..., dpi=300)`), one file per figure, named after its ID. Not PDF: the report is
assembled in Overleaf from image files. Not JPG either: JPEG compression blurs thin lines
and axis text, while Overleaf embeds PNG exactly like any other image and the files stay
small for line plots. Validation and cross-check figures may stay in any format.


---

## I. Interface and output

Suggested command line:
```
tasep1 N alpha beta t_warm T seed [--ring M] [--blocks B] [--init empty|wall]
       [--method bkl|naive] [--series k] [--transient runs t_max n_times]
       [--cond] [--profile-blocks M] [--out file.csv]
```
Output CSV: `#` header lines with N, α, β, t_warm, T, seed, blocks, initial condition,
program version and compile flags; then sections for J (mean, error, entry and exit
currents), ρ_i (i, mean, error), P(n), the n(t) time series (`--series k`), the ensemble transient
ρ_i(t) (`--transient`, for K13), event count, rejected-attempt count (naive method only)
and run time. `--cond` (conditioned profiles ρ_n(i), O(N) per entry and exit, off by
default) and `--profile-blocks M` (the M micro-block profiles of Part E) add their own sections;
neither may change the random sequence or any other result (K15).
