# Two-species TASEP: reduced Fokker–Planck model of the driven system (stage 12)

Stage 12 is extension group G5 of the plan: **E5** thesis Fokker–Planck model (solver check),
**E4** a Fokker–Planck model of the order parameter built from our own Monte Carlo, **E6** a
stochastic-trajectory version of the same model, **E39** the effective potential landscape and
**E42** the exactly solvable driven walker in a box. It is the second theory layer after mean field
(stage 11): mean field has no noise and cannot give the spread Δ̄; this model has noise and gives
Δ̄(τ), the loops and A(τ) directly.

**Read first:** the project rules; `11) Two Species Mean Field/MEANFIELD_2SPECIES.md` (**[MF]**: Parts
A.3, A.4 with the corrected D, C.1–C.2, the results of STOP 4); `9) Two Species Large N Driven/
DRIVEN_2SPECIES.md` (**[DS]**: observables, TD4/TD7/TD8 products, D29, D30);
`8) Two Species Large N/LARGEN_2SPECIES.md` (**[L2S]**: p(n₁, n₂), conditioned profiles, L13);
`4) One-Species Shock/SHOCK_1SPECIES.md` (**[SH]** Part B, domain-wall theory).
Figures: companion file **`FOKKERPLANCK_FIGURES.md`** (**[FPF]**).

**References** (main project folder, `../../`; never copy): **[YT]** Yeşil thesis Ch. 4.1
(Eqs. 4.1–4.5, Table 4.1, Figs. 4.1, 4.2); **[YY]**; **[AHR]** Sec. 2–4 (order parameter
d = n₁ − n₂, "free energy functional" f_L(d) = −(1/L) ln P(d), Fig. 15);
**[CMZ]** Chou–Mallick–Zia Sec. 2 (master equation vs Fokker–Planck); Friedrich–Peinke-type
Kramers–Moyal estimation is standard (cite a textbook in the report; no PDF needed).

**Run-time rule (user, 2026-12-16):** no single family or part may take more than about 1 h of
computing; design it faster up front (coarser grid, shorter runs, fewer sizes) instead of asking
mid-run. Every family below is sized for that; time one task first and scale (Part G).

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `FOKKERPLANCK_2SPECIES.md`, `FOKKERPLANCK_FIGURES.md` | this file, figures TF1–TF6, VF1–VF2 |
| `fokkerplanck.py` | library + run driver (Parts B–D) |
| `test_fokkerplanck.py` | tests F1–F40 → `data/test_report_fokkerplanck.md` |
| `fig_fokkerplanck.py` | figures → `data/fig_summary_fokkerplanck.txt` |
| `figures/`, `data/`, `Ref Figures/` | as stages 8–11 (new crop: [YT] Fig. 4.1 only) |

**Rules.**
- Python for everything in this folder. **No C change.** New KMC runs (Part C) use the existing
  folder-6 executable `6) Two-Species BKL Monte Carlo/tasep2.exe` (as stage 8; corrected 2026-12-17: was "stage-9
  executable built from 9) …/tasep2.c"), called in place with options that already exist;
  never rebuild it here. If the executable is missing or an option is not there, stop and ask.
  Build the command lines with the run-command code of `9) …/driven.py`, copied with markers.
- **Imports (read-only, by path):** `5) …/tasep2_exact.py` (`lobe_areas`, `cp_permutation`);
  `11) …/meanfield.py` (closed-form helpers only: `closed_form`, `J_onespecies`, DWT functions).
  Never edit another stage's files.
- **Copies with BEGIN/END COPY markers** (as [MF] Part 0): the stage-8 readers (`read_output`,
  `table`, `quantity`, `stat`, `hval`, `p_matrix`, `cond_profiles`, `pool`, `pooled_scalar`), the
  stage-9 run-command builder, the stage-8 figure helpers (`PRES_RC`, `plt_setup`, …). Byte
  identity is test F33.
- **Read in place, never write:** stage-8/9/11 data products.
- Parallel runs: `multiprocessing.Pool`, workers = max(1, os.cpu_count() − 2), `__main__` guard.
- Figures: PNG 300 dpi, no text inside the plot area, light bands instead of error bars, the
  stage-11 colour code (KMC light green markers, exact black, mean field purple/orange, and a new
  fixed colour for this model).

---

## A. Physics

### A.1 The reduced coordinate and the reduced model
Coordinate: the order parameter **d = n₁ − n₂ ∈ {−N, …, N}** ([AHR]). Every entry or exit changes
d by ±1; hops and swaps do not change it. So d is a birth–death process, but **not a Markov one**:
its rates depend on hidden variables (profile shape, n₁ + n₂). The model assumes they do:

    dP_d/dt = w⁺_{d−1} P_{d−1} + w⁻_{d+1} P_{d+1} − (w⁺_d + w⁻_d) P_d,   zero flux at d = ±N.

Equivalent Fokker–Planck form: ∂_t P = −∂_d[A(d) P] + ∂_d²[B(d) P], A = w⁺ − w⁻ (drift),
B = (w⁺ + w⁻)/2 (diffusion), w^± = B ± A/2. The discrete (birth–death) form is the one solved: it
is positive, conserves probability exactly, and is the natural discretisation (Chang–Cooper /
Scharfetter–Gummel for unit steps).

### A.2 Where A and B come from: measured, not fitted
A(d) and B(d) are measured from KMC trajectories with constant rates by **Kramers–Moyal
estimation** (Part C.3): A(d) = ⟨Δd⟩/Δt, B(d) = ⟨Δd²⟩/(2Δt), conditioned on d(t) = d,
extrapolated to Δt → 0. Measured for:
- **0**: the static rates (β₀, β₀) → A₀, B₀;
- **both**: the first-half drive rates (β₀ − Δβ, β₀ + Δβ) → A_b = A₀ + δA_b;
- **R**: only the species-1 exit changed, (β₀ − Δβ, β₀) → δA_R ("right boundary" on the n₁ > n₂ leg);
- **L**: only the species-2 exit changed, (β₀, β₀ + Δβ) → δA_L ("left boundary" on that leg).
The second-half rates follow by CP: A_{second}(d) = −A_{first}(−d), B_{second}(d) = B_{first}(−d).
B is taken from the static set unless test F36 shows the drive changes it by more than 5 %.

### A.3 Two driven models
- **Model C0 (Markov, no memory):** A(d, t) = A₀(d) + δA_b(d) s(t), with the CP rule for s = −1.
  The drive switches the drift instantly everywhere.
- **Model C1 (retarded, the [YT] idea made quantitative):** a change of a boundary rate reaches the
  shock only after the signal has crossed the plateau between them:

      A(d, t) = A₀(d) + δA_R(d) s(t − T_R(d)) + δA_L(d) s(t − T_L(d)),
      T_L(d) = x(d)/v_L,   T_R(d) = (N − x(d))/|v_R|,   v_{L,R} = 1 − 2ρ_{L,R}  (kinematic velocities),

  with x(d) the shock position on the leg (C.4) and ρ_L, ρ_R the plateaus measured at N = 200,
  β₀ = 0.275 (FK1 with `--cond`). Where no shock exists (the LL corner, |d| < d_c with x(d)
  outside [0, N]) the delays are 0. For d < 0 everything follows by CP.
- **The physics question of the stage:** does the Markov model C0 already give the A–D structure
  of Δ̄(τ) and the hysteresis onset, or is the retardation (C1) needed? Either answer is a result.

### A.4 From P(d, t) to the observables of [YY]
From the static KMC p(n₁, n₂) at β₀ (stage 8 TL1, N = 200, read in place) take, for each d, the
conditional mean and variance of S = n₁ + n₂: m_S(d), v_S(d). With n₁ = (S + d)/2, n₂ = (S − d)/2:

    ⟨n₁⟩(t) = Σ_d P(d,t) (m_S(d) + d)/2,     Var n₁(t) = Σ_d P(d,t)[v_S(d)/4 + ((m_S(d)+d)/2)²] − ⟨n₁⟩²,

and the same for n₂ with −d. Then Δ̄ ([YY] Eq. for the spread, 100 phase points), the loops
⟨n₁⟩–⟨n₂⟩, the one-lobe area (`lobe_areas`, the the project rules §2 rule). **Assumption (state it in
the report):** the conditional statistics of S at fixed d are not changed by the drive. Also
report the cleaner quantity Var d(t) directly, and compare it with KMC if the stage-9 phase data
contain the covariance of n₁ and n₂ (check; if not, say so).

### A.5 The driven walker in a box (E42, exact baseline)
Walker on sites 0 … L, reflecting ends, hop rates D ± v s(t)/2. Exactly solvable (periodic state =
eigenvector of the one-period map; continuum limit by eigenfunction series). With v = the
domain-wall speed and D the domain-wall diffusion, it is the simplest "shock in a box" model.
Expected (and a test): the response amplitude grows **monotonically** with τ and saturates — no
resonance-like structure ([YT] Ch. 4.1 says the same for memoryless overdamped motion). Any
structure in C0/C1 therefore comes from the state dependence of A, B or from the delays.

### A.6 The thesis model (E5)
[YT] Eq. (4.4): ∂_θP = Γ ∂_z[P (dV_e/dz − ε cos(2πz/λ) sin θ)] + 𝒟 ∂_z²P, V_e flat for |z| < 1/2 and
quadratic outside with range x₀/L; mesh 256 on the interval plus 3x₀ on each side; Fourier
coefficients C, S of ⟨z⟩(θ) (Eq. 4.5). **The thesis does not give Γ, 𝒟, ε.** This model is used
(i) to validate the PDE solver on a published, qualitatively known result, and (ii) to show what
"retarded boundary force" means. Choose Γ, 𝒟 (document them) so that the extrema of [YT] Fig. 4.1
at x₀/L = 0.08 fall near λ ≈ 0.6 (A) and λ ≈ 1.6 (B); ε small (linear response; test F10).

---

## B. Numerics

### B.1 Generator and time stepping
Sparse tridiagonal generator Q(t) of A.1 on 2N + 1 states. Time stepping: **Crank–Nicolson**
(unconditionally stable; tridiagonal solve per step, `scipy.linalg.solve_banded`), dt aligned to the
switches and the 100 phase points exactly as [MF] C.1 (dt = τ/(100k), dt_max = 1.0, decided by F4).
For C1 the drift changes inside a half-period (different delays per d): evaluate the drive at the
middle of each step (second order).

### B.2 Periodic state (no slow convergence: the model is linear)
- **C0 and the walker:** the one-period map M = e^{Q₋τ/2} e^{Q₊τ/2} by dense `scipy.linalg.expm`
  (2N + 1 ≤ 801 states); periodic state = eigenvector of M with eigenvalue 1, normalised. Exact
  reference.
- **C1 (and C0 as a check):** time stepping over one period as a matrix-free operator; periodic
  state by **GMRES** on (M − I) restricted to Σ P = 0 perturbations (or power iteration
  accelerated by GMRES); stop at ‖M P − P‖₁ < 1e-12. Report the number of matvecs.
- Then propagate once more over a period to get P(d, t_i) at the 100 phase points.

### B.3 Static checks
Stationary state of the birth–death chain in closed form: P_{d+1}/P_d = w⁺_d / w⁻_{d+1} (exact for
1D zero-flux chains). Slowest relaxation: the second eigenvalue of Q₀ (dense `eigvals` or
`eigs` shift-invert); 1/|λ₁| is the model's flip time.

### B.4 Stochastic versions (E6)
- **Gillespie** simulation of the birth–death chain of C0 (rates piecewise constant in each
  half-period; restart the clock at each switch): exact sampler of the same model.
- **Langevin** (Euler–Maruyama) of the continuous version: dd = A dt + sqrt(2B) dW, reflecting at
  ±N, dt = 0.05 and 0.1 (weak convergence check).
Both only at 3 τ values (Part D, family FG), as an independent check of the deterministic solver.

---

## C. KMC input runs and Kramers–Moyal estimation

### C.1 Runs (existing folder-6 executable `6) …/tasep2.exe`, options already in `tasep2.c`; corrected 2026-12-17: was "stage-9 executable")
All N = 200, α₁ = α₂ = δ = γ = 1, β₀ = 0.275, the same random-number conventions as stage 9.

| Family | Rates (β₁, β₂) | Δβ | Purpose | Runs |
|---|---|---|---|---|
| FK1 | (0.275, 0.275) | — | A₀, B₀; P_stat(d); plateaus (`--cond`, [L2S] L13 window adapted to N = 200: sites 21–50 and 151–180, n₁ = 90–120); flip time | 8 seeds, long, dense `--series` |
| FK2 | (0.175, 0.375), (0.225, 0.325) | 0.1, 0.05 | δA_b | relaxation ensembles (C.2) |
| FK3 | (0.175, 0.275), (0.275, 0.375) and (0.225, 0.275), (0.275, 0.325) | 0.1, 0.05 | δA_R, δA_L | relaxation ensembles (C.2) |

### C.2 Relaxation ensembles (covering every d)
With asymmetric rates the stationary state sits near one end, so long stationary runs never visit
most d. Use ensembles of short runs started from **both** ends: half from `all1`, half from
`all2` (and, if available, from symmetric starts), each run long enough to cross the system
(T_run = 4N/|V|, with V the quasi-static domain-wall speed of [MF] Part F; cap 4000), dense series.
Discard the first t_burn = 100 time units of each run (atypical start-up profiles).

### C.3 Kramers–Moyal estimation (Ch. 4 least squares, Ch. 5 numerical differentiation)
From the series d(t) sampled every δt = 1 time unit: for lags Δt = 1, 2, 4, 8 compute the
conditional moments M₁(d, Δt) = ⟨d(t+Δt) − d(t) | d(t) = d⟩ and M₂ = ⟨(…)² | …⟩ with bins of
width 2 in d. Estimates A = M₁/Δt, B = (M₂ − M₁²)/(2Δt), extrapolated to Δt → 0 by a linear fit
in Δt over the lags 1–4 (report the slope: it measures the non-Markovian memory). Errors by
bootstrap over runs (FK2/FK3) or seeds (FK1). Bins with fewer than 200 samples: flagged; fill by
the CP partner if that is well sampled, else by linear interpolation between good bins (count
and list them).

### C.4 Shock position on the leg
x(d) = (ρ₊ N − ⟨n₁ | d⟩)/(ρ₊ − ρ₋), with ⟨n₁ | d⟩ = (m_S(d) + d)/2 from FK1 p(n₁, n₂) and ρ±
the FK1 plateaus at N = 200; x outside [0, N] → "no shock" (corner).

---

## D. Model runs (all cheap; deterministic unless stated)

| Family | Model | N | Δβ | τ grid | Notes |
|---|---|---|---|---|---|
| FW | walker (A.5) | L = 200 | v = 0.17646, 0.07309; D = 0.4855 | τ/N: 0.1–50 (log, 40 points) | Part F xcheck values |
| FT | thesis Eq. 4.4 | — | — | λ 0.2–1.8 (step 0.02), x₀/L = 0.08, 0.2, 0.5, 1 | parameter choice documented |
| FC0 | C0 | 200 | 0.1, 0.05 | the stage-9 DR1/DR2 τ values (read them from the DR files) | dense expm |
| FC1 | C1 | 200 | 0.1, 0.05 | same | CN + GMRES |
| FG | Gillespie + Langevin of C0 | 200 | 0.1 | τ = 300, 610, 2000 | 10⁴ periods per τ or ≤ 15 min each |

---

## E. Tests (`test_fokkerplanck.py`)

Kinds as in [MF] Part E: exact / conv / xcheck / sanity / report.

### E.1 Solver
| # | Test | Kind | Pass |
|---|---|---|---|
| F1 | Generator columns sum to 0; Σ P conserved over 10⁴ CN steps | exact | 1e-13 |
| F2 | Positivity: min P ≥ −1e-14 after any period (CN with dt ≤ dt_max) | exact | — |
| F3 | Stationary state of a random chain = the closed form P_{d+1}/P_d = w⁺_d/w⁻_{d+1} | exact | 1e-12 |
| F4 | CN vs dense expm over one period (C0, τ = 100, 1000, 10⁴): error vs dt, order 2 | conv | order 2 ± 0.2; error at dt_max ≤ 1e-6 in Δ̄ relative |
| F5 | GMRES periodic state = dense-monodromy eigenvector (C0) | exact | 1e-10 |
| F6 | Coarse-graining: bins of width 1 vs 2 in the KM estimate → Δ̄ change | report | relative change |

### E.2 Walker (E42)
| # | Test | Kind | Pass |
|---|---|---|---|
| F7 | Discrete walker periodic amplitude vs the Part F prototype values | xcheck | 1e-3 absolute |
| F8 | Discrete vs continuum eigenfunction series (L = 200, 800) | conv | difference decreasing with L |
| F9 | Amplitude monotone in τ for every v (no structure) | exact | monotone on the grid |

### E.3 Thesis model (E5)
| # | Test | Kind | Pass |
|---|---|---|---|
| F10 | Linear response: C, S at ε and 2ε differ by a factor 2 | conv | within 1e-3 relative |
| F11 | Static solution = Boltzmann form exp(−Γ V_e/𝒟) | exact | 1e-10 |
| F12 | Qualitative [YT] Fig. 4.1: non-monotonic C, S vs λ; amplitude grows as x₀/L falls; extrema near λ ≈ 0.6 and 1.6 for x₀/L = 0.08 with the chosen Γ, 𝒟 | report | check figure with the crop |

### E.4 KMC input and Kramers–Moyal
| # | Test | Kind | Pass |
|---|---|---|---|
| F13 | FK1 P(d) vs the projection of stage-8 R1 p(n₁, n₂) (same rates) | sanity | χ²/dof ≤ 2 |
| F14 | KM lag dependence: A, B at Δt = 1, 2, 4, 8; extrapolation slope | report | table; B > 0 everywhere |
| F15 | CP: A₀(−d) = −A₀(d), B₀(−d) = B₀(d) | sanity | ≥ 90 % of bins within 2σ |
| F16 | Stationary state of (A₀, B₀) vs KMC P_stat(d) | report + sanity | χ²/dof ≤ 3 (the model's first real test) |
| F17 | Model flip time 1/\|λ₁\| vs KMC flip time (sign changes of d in FK1; stage-9 TK3 ≈ 1.2×10⁴) | report | ratio |
| F18 | Domain-wall theory on the legs: A₀ vs −Δρ·V and B₀ vs Δρ²·D ([SH] D with the factor ½) using FK1 plateaus | report | links to [MF] M26 (factor ≈ 20 there) |
| F19 | FK1 plateaus ρ± at N = 200, β = 0.275 vs mean field (α₁* = 0.3024, 0.725) | report | with σ |
| F20 | Additivity: δA_R + δA_L vs δA_b | report | rms relative difference |
| F36 | Drive dependence of B: B_b vs B₀ | report | if > 5 %, use B_s(t) in C0/C1 and say so |

### E.5 Driven models
| # | Test | Kind | Pass |
|---|---|---|---|
| F21 | CP of the periodic state: P(d, t + τ/2) = P(−d, t) | exact | 1e-10 |
| F22 | C1 with all delays set to 0 equals C0 built from δA_R + δA_L | exact | 1e-10 |
| F23 | τ → 0: periodic state → stationary state of the time-averaged drift; τ → ∞: end of each half-period → stationary state of that half's rates | conv | trend; ≤ 1e-3 at the ends of the grid |
| F24 | Static mapping check: A.4 at the static state vs KMC ⟨n_k⟩, Var n_k of R1 | sanity | 5 % |
| F25 | Δ̄(τ/N) C0 vs KMC TD4: positions of A–D (parabola, as stage 9) and values | report | table |
| F26 | Δ̄(τ/N) C1 vs KMC TD4 | report | the central result |
| F27 | A(τ/N) C0, C1 vs KMC TD8 and mean field (stage-11 TM5 product) | report | rms on τ/N ≥ 25; onset by the D29 rules |
| F28 | Loops C0, C1 vs KMC TD7 | report | rms per phase point |
| F29 | Δβ = 0.05: F25–F27 again | report | — |
| F30 | Var d(t): model vs KMC (only if the stage-9 phase data allow it) | report | — |

### E.6 Stochastic versions (E6)
| # | Test | Kind | Pass |
|---|---|---|---|
| F31 | Gillespie of C0 vs the deterministic C0 solution: Δ̄ and ⟨n₁⟩(t_i) at τ = 300, 610, 2000 | exact (statistical) | within 3σ |
| F32 | Langevin (dt = 0.1, 0.05) vs C0 | conv / report | difference shrinking with dt |

### E.7 Landscape (E39)
| # | Test | Kind | Pass |
|---|---|---|---|
| F37 | U(d) = −ln P(d) from R1 at β = 0.265, 0.275, 0.285 (N = 200) and from FK2 (tilted) | report | figure TF1 |
| F38 | Quasi-potential Φ(d) = −∫A₀/B₀ dd + ln B₀ vs U(d) at 0.275 | report | same function within errors? |

### E.8 Bookkeeping
| # | Test | Pass |
|---|---|---|
| F33 | Copied blocks byte-identical | identical |
| F34 | Headers (rates, N, τ, Δβ, model, dt, tolerances, source files, versions) | present |
| F35 | Captions from data | identical on regeneration |
| F39 | No duplicates; txt copies (the project rules §5) | none / present |
| F40 | Run time per family logged; 1-h rule kept | logged |

**Sensitivity demonstrations** (temp folder only): (1) remove the CP sign flip in the second half
→ F21 fails; (2) open the zero-flux ends → F1 fails; (3) one step straddling a switch → F4's order
drops; (4) set every delay to 0 in C1 → F22 passes and F26 becomes F25 (shows what retardation does).

---

## F. Reference values (independent prototype, project chat, 2026-12-16)

Driven walker (A.5), sites 0 … 200, hop rates D ± v s/2 with D = 0.4855 (domain-wall D with
mean-field plateaus at 0.275, factor ½), periodic state by dense expm of the one-period map,
100 phase points. Amplitude = max − min of ⟨x⟩ over the period; ⟨x⟩ at t = 0 and τ/2.

| v | τ/N | amplitude | ⟨x⟩(0) | ⟨x⟩(τ/2) |
|---|---|---|---|---|
| 0.17646 | 0.5 | 8.6873 | 95.6564 | 104.3436 |
| 0.17646 | 1 | 17.3065 | 91.3467 | 108.6533 |
| 0.17646 | 2 | 34.4613 | 82.7694 | 117.2306 |
| 0.17646 | 5 | 85.2607 | 57.3696 | 142.6304 |
| 0.17646 | 10 | 163.4166 | 18.2917 | 181.7083 |
| 0.17646 | 20 | 195.4948 | 2.2526 | 197.7474 |
| 0.17646 | 50 | 195.4973 | 2.2513 | 197.7487 |
| 0.07309 | 0.5 | 3.5908 | 98.2046 | 101.7954 |
| 0.07309 | 1 | 7.1358 | 96.4321 | 103.5679 |
| 0.07309 | 2 | 14.1528 | 92.9236 | 107.0764 |
| 0.07309 | 5 | 34.8736 | 82.5632 | 117.4368 |
| 0.07309 | 10 | 68.6142 | 65.6929 | 134.3071 |
| 0.07309 | 20 | 131.4786 | 34.2607 | 165.7393 |
| 0.07309 | 50 | 187.5768 | 6.2116 | 193.7884 |

Monotone in τ for both v, as A.5 expects. (Mean-field front speeds from stage 11: 0.2833 and
0.1321 after the transient; the quasi-static values above are the [MF] Part F V.)

---

## G. Run-time estimates and the 1-h rule

| Family | Estimate (pool, 14 workers) | How it is kept ≤ 1 h |
|---|---|---|
| FK1 | 10–20 min | time one seed first; choose T_run so 8 seeds fit in 20 min (aim ≥ 100 flips in total) |
| FK2 + FK3 | 15–30 min | 6 rate sets; ensemble size chosen from one timed run (aim 200 runs per set) |
| KM estimation | < 5 min | vectorised histograms |
| FW, FT | < 5 min | dense expm, small matrices |
| FC0 | < 5 min | dense expm (401 states), about 120 τ per Δβ |
| FC1 | 10–20 min | CN + GMRES, ≤ 50 matvecs per τ |
| FG | 15–30 min | 3 τ, stop each at 15 min |
| Tests + figures | ≈ 10 min | — |
| **Total** | **≈ 1.5–2 h wall** | no part above 30 min |

If any family's first timed task predicts more than its row, shrink the family (fewer seeds,
shorter runs, fewer τ) before running, and report the change.

---

## H. Output, Git, AI log
As [MF] Part I. Products: `data/TF1_landscape.csv`, `TF2_km_coefficients.csv`,
`TF3_walker.csv`, `TF4_spread_vs_tau.csv`, `TF5_area_loops.csv`, `TF6_thesis_model.csv`,
`VF*_*.csv`, test report, captions. Raw KMC series untracked. Commit only after approval at the
last stop; propose the the project rules lines then; copy the main PNGs to
`figures\12) Two Species - Fokker-Planck` if approved. One AI_LOG line per session.

## I. Order of work, with stops
1. Copies, solver (B.1–B.3), walker (FW), thesis model (FT); tests F1–F12, F33. **STOP 1.**
2. KMC runs FK1–FK3 (time one task each first), KM estimation (C.3), x(d) (C.4); tests F13–F20,
   F36–F38; figures TF1, TF2. **STOP 2:** show TF1, TF2 and the KM tables (this is where the
   model is decided).
3. FC0, FC1, FG; tests F21–F32; figures TF3–TF6, VF1, VF2; captions; full test run; txt copies.
   **STOP 3:** commit after approval.

---

## J. Changes from the earlier plan, caveats, possible extras

**Changes:**
1. The coordinate is d = n₁ − n₂ (the [AHR] order parameter), not the shock position x: d covers
   both legs and the LL corner, so one equation describes the whole boomerang and its flips.
2. Drift and diffusion are **measured from KMC** (Kramers–Moyal), not taken from domain-wall
   theory: stage 11 (M26) showed that domain-wall theory with mean-field rates gives a drift 20×
   too strong at the transition. Domain-wall theory is kept as a comparison (F18).
3. The retardation of [YT] is built from measured kinematic speeds and split boundary responses
   (δA_R, δA_L), not from a fitted force; C0 vs C1 isolates its effect.
4. The thesis model is a solver check only: its parameters Γ, 𝒟, ε are not in the thesis.
5. New KMC runs (FK1–FK3) with the existing executable; no C change.

**Caveats:**
- d is not Markovian; the model assumes it is (C0) or adds a crude memory (C1). The Δt-slope of
  the Kramers–Moyal estimates (F14) measures how wrong that is.
- The observables need the conditional statistics of n₁ + n₂ at fixed d; the drive may change
  them (A.4 assumption).
- Relaxation ensembles start from atypical states; the burn-in helps but does not remove all bias.
- Only N = 200; the τ/N scaling is not tested in this stage (a second N needs new FK runs).
- Reference values cover only the walker; everything else is new.

**Possible extras (not in this stage):**
- A second size (N = 100) to test the τ/N collapse of the model (FK runs ≈ 20 min).
- A 2D Fokker–Planck model in (n₁, n₂) (removes the A.4 assumption; ≈ 40 000 states, still cheap
  with sparse solvers).
- The two-state model (extension 38) as the coarsest version of the same chain (three states).
- Sine drive in the model (prepares extension 10 and the harmonic hypothesis from stage 11 TM8).

## K. Results (steps 1-3, STOP 3 approved)

Suite: 54 pass / 0 FAIL / 54 report. Coarse lag 32 is a documented choice; micro and coarse agree in the results.

- **B(dt) has no plateau**: d = n1 - n2 is not Markov (FK1 median B falls from 0.346 at lag 1 to 0.244 at lag 512, -13 % from lag 32 to 512).
- **C0 fails even at tau -> 0** (spread 25.6 against 51.9): with fast switching the hidden profile sees averaged rates (drift A0), but C0 averages the two half-period drifts instead.
- **C1** (retarded boundary responses, split of dA_b): spread 43-53 at tau/N = 0.3-5, letters A and C at 0.63-0.65 and 1.39-1.40 (KMC 0.70, 1.55; about 10 %), D (4.0 against 3.12) and the magnitudes off; one-lobe area about 10x too small (0.0055 against 0.063), likely the A.4 assumption that the S statistics stay at their static values. Note: C1 at the smallest tau (0.5) also gives 25.6, as C0, because the delays exceed tau there; the wiggles at tau/N < 0.5 come from the same cause.
- Flip time of the static chain against KMC: micro 0.68, coarse 0.84.
- Stochastic versions (Gillespie, Langevin) reproduce C0 to under 0.5 %.

