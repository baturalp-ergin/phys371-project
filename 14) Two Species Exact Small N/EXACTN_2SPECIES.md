# Two-species TASEP: exact small N — Floquet spread, Floquet spectrum, flux loops, three-state model (stage 14)

Stage 14 is extension group G6 plus extension 38: everything here is **exact** (master equation,
3^N states, no random numbers). **E15** exact Floquet spread Δ̄ and lobe area against τ;
**E16** complex eigenvalues of the static generator and of the Floquet map (oscillating
relaxation, pulse response); **E17** probability-flux loops in the (n₁, n₂) plane without noise
(stage 13 H8 saw circulation only at N = 50); **E38** the minimal three-state Markov model
(leg 1, LL corner, leg 2) with an exact 3 × 3 Floquet map, built from the exact chain.

**Quick mode (Batur, 17 Dec 2026):** modest sizes and fewer points; figures publication quality.
No KMC runs in this stage (another thread runs KMC on the PC): at most 7 pool workers.

**Read first:** the project rules; `5) …/EXACT_2SPECIES.md` (**[EX2]** Parts B, E: generator, Floquet,
`lobe_areas`, B.6 gaps, F7 flip time); `13) …/CROUND_2SPECIES.md` (**[CR]** A.6, H8: flux
definitions, leg/corner cut |d| = 0.2N); `10) …/PULSE_2SPECIES.md` (**[PR]** P14, P15: the
oscillation question); `12) …/FOKKERPLANCK_2SPECIES.md` (**[FP]**: d is not Markov). Figures:
**`EXACTN_FIGURES.md`**.

**Model per step:** step 1 (spec, library, tests X1–X12) **Opus, medium**; step 2 (scans,
figures, report) **Opus, medium** (Sonnet would do for the scans alone).

**Run-time rule:** no part above about 1 h; time one task first. Every pool worker sets
`OMP_NUM_THREADS=1` (also MKL, OPENBLAS) before importing NumPy. ≤ 7 workers.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `EXACTN_2SPECIES.md`, `EXACTN_FIGURES.md` | this file, figures |
| `exactn.py` | library + scans (Parts B–E), teaching style |
| `test_exactn.py` | tests X1–X12, R1–R8, K1–K2 → `data/test_report_exactn.md` |
| `fig_exactn.py` | figures XF1–XF7 → `figures/`, captions `data/fig_captions_exactn.txt` |

**Imports (read-only, by path):** `5) …/tasep2_exact.py` (`build_generator`, `article_rates`,
`Rates`, `site_values`, `cp_permutation`, `propagate`, `propagate_grid`, `floquet`,
`steady_state_lu`, `lobe_areas`); `13) …/cround.py` (`static_flux_expectation`, `flux_fields`,
`flux_summary` for the KMC N = 50 / 200 comparison). Nothing is written outside folder 14
(except the txt copies of the test and figure scripts in `-- Plain Codes/txt/` at the commit).

---

## A. Physics

Notation as [EX2]: P(c, t), dP/dt = L P; square wave L(t) = L₁ for 0 ≤ t mod τ < τ/2 (β₁ = β₀ − Δβ,
β₂ = β₀ + Δβ), L₂ afterwards; β₀ = 0.275, Δβ = 0.05 and 0.1; α = δ = 1.

### A.1 The half-period map (used everywhere)
CP symmetry S (swap species and mirror the lattice) maps L₁ to L₂ = S L₁ S. So the period map
M = e^{L₂τ/2} e^{L₁τ/2} = H², with the **half-period map** H = S e^{L₁τ/2}.
- The periodic state P₀ is the eigenvector of H with eigenvalue +1 (then P(τ/2) = S P₀).
- Floquet multipliers μ_k = η_k², η_k eigenvalues of H. A real **negative** η is a mode that
  changes sign each half-period (a slow CP-odd mode that is flipped by the drive); a complex
  pair η = |η|e^{±iθ} is an oscillation at a frequency not locked to the drive.
- Cost: one exponential per map application instead of two, and the second half-period of
  every phase-resolved quantity follows by symmetry: ⟨n₁⟩(t + τ/2) = ⟨n₂⟩(t), Δ₁²(t + τ/2) = Δ₂²(t).
- Methods (from the size): N ≤ 7 dense (`scipy.linalg.expm`, full spectrum with
  `numpy.linalg.eigvals`, 2187 × 2187 at N = 7, ≈ 16 s per τ); N = 8, 10 sparse (H as a
  `LinearOperator` on `expm_multiply`, ARPACK k = 6), ≈ 1–80 s per τ at N = 10 (cost ∝ τ).

### A.2 E15 — exact Floquet spread Δ̄(τ) and lobe area
Δ̄² = (1/100) Σ_i [Δ₁²(t_i) + Δ₂²(t_i)] (the project rules §2); lobe area by the one-lobe rule.
**Limits (exact, used as tests):**
- τ → 0: the system feels the time-averaged generator (L₁ + L₂)/2 = L(β₀) (rates are linear in
  β), so Δ̄ → Δ̄_stat(β₀, β₀) with corrections O(τ).
- τ → ∞: each half-period is in the stationary state of its own generator except for a
  relaxation transient, so Δ̄² → Var n₁ + Var n₂ of the stationary state of L₁ (same for L₂ by CP),
  with a correction ∝ t_relax/τ.

**Predictions (before the runs):** at β₀ the static state is a broken-symmetry double peak
(two legs), so Var n_k is large; the tilted state sits on one leg. Hence Δ̄ should **fall**
from Δ̄_stat(β₀) to Δ̄_stat(tilt) as τ grows (stage-5 E4 at N = 6, Δβ = 0.1: 2.44 → 2.19 from
τ = 10 to 120). The [YY] letters A–D (large-N KMC, τ/N = 0.70, 0.91, 1.55, 3.12) come from the
shock crossing the lattice; at N ≤ 10 the shock has no room to travel, so we **expect no
letters**, a smooth curve, and a lobe area that grows from 0 (τ → 0) to a maximum and then falls
as 1/τ (a Debye-type response). **Question:** does Δ̄/N or A/N² against τ/N show any trend with N
(4, 6, 8, 10) toward the large-N shape?

### A.3 E16 — complex eigenvalues, oscillating relaxation
The generator is not symmetric and the stationary state breaks detailed balance (E17), so its
eigenvalues can be complex (a reversible chain has only real eigenvalues). [YY] report an
"oscillatory damping" after a pulse; stage 10 found two maxima at only 2σ ([PR] P14).
- **Static spectrum** (dense, N = 4–7; ARPACK k = 12 at N = 8, 10) at β = 0.275 and the pulse
  base 0.2675: slowest real modes (odd flip rate E_odd, even rate), first complex pair
  λ = −γ ± iω: its rank, γ, ω, quality Q = ω/γ.
- **Floquet spectrum** of H against τ (N = 6 dense, N = 8 sparse): sign of η₁, the first complex
  pair of H, and its rate −2 ln|η|/τ and phase.
- **Exact pulse response** at small N (protocol of [PR] D10 scaled to N = 8: from the static
  state at 0.2675, β₁ = 0.535 for Δt = 10, then relax): ⟨n₁⟩(t) − ⟨n₁⟩_∞ and the conditional
  quantity δ₁(t) = P(n₁ < N/2, t) − P_∞ ; number of extrema; decomposition onto eigenmodes
  (weight of the complex pairs).

**Predictions:** slowest two modes real (the CP-odd flip and the even leg/corner mode); complex
pairs further down with Q ≲ 1; the pulse response therefore has at most one weak overshoot at
small N. The H spectrum: η₁ < 0 real for all τ (the flip mode is driven), complex pairs only at
short τ where several modes overlap. If true, a large-N oscillation (if real) must come from shock
motion (a travelling front), not from a single slow complex mode.

### A.4 E17 — exact probability-flux loops in (n₁, n₂)
From the exact stationary P(c): per cell (n₁, n₂) the expected rate of each boundary event
(`cround.static_flux_expectation`); net currents K₁, K₂ and plaquette curl ω exactly as [CR] A.6
(`cround.flux_fields`, with T = 1 and the rates in place of counts). Sizes N = 4, …, 11 (12 if
the LU solve fits in the time; time it).
**Exact properties (tests):** divergence zero at every cell; ω(n₁, n₂) = −ω(n₂, n₁) at β₁ = β₂
(CP); Σ ω = 0. **Measured:** circulation Γ₁ = Σ ω on leg 1 (d ≥ 0.2N), Γ₂, Γ_corner; peak |ω|;
N-dependence (power law fit) and its extrapolation to N = 50 against stage-13 KMC
(Γ₁ = 2.22e-4 ± 2.0e-5, Γ₂ = −2.34e-4 ± 2.2e-5). **Expected KMC R:** R = Σ(ω + ωᵀ)²/Σ(ω² + ωᵀ²)
is 0 for the exact field; with independent noise of variance σ² per plaquette, R ≈ 2σ²/(⟨ω²⟩ + σ²)
— use the KMC seed scatter for σ² to check that R = 0.70 (N = 50) and 1.00 (N = 200) are
consistent with an exact antisymmetric field plus noise.
**Prediction:** two counter-rotating vortices, one per leg (CP), currents running out along a leg
and back through the corner; |Γ| decreasing with N.

### A.5 E38 — three-state Markov model with an exact 3 × 3 Floquet map
States X ∈ {1, C, 2}: leg 1 (d = n₁ − n₂ ≥ d_c), corner (|d| < d_c), leg 2 (d ≤ −d_c);
d_c = 0.2N ([CR] H8). Chain 1 ⇄ C ⇄ 2 with rates a (1 → C), b (C → 1), c (C → 2), e (2 → C).
**Parameters from the exact generator (spectral lumping, documented choice):** for a static
generator L, take its region weights π_X (stationary state) and its two slowest non-zero
eigenvalues λ₁, λ₂; solve the four equations π₁a = π_C b, π₂e = π_C c, a + b + c + e = −(λ₁ + λ₂),
ab... (the 3 × 3 determinant of the non-zero block) = λ₁λ₂ for (a, b, c, e). This keeps both the
weights and the two slowest time scales exactly. Comparison lumping: flux lumping
k_{XY} = (exact probability flux X → Y)/π_X (known to overestimate rates by recrossing).
Observable: d(t) = Σ_X p_X(t) d̄_X with d̄_X the conditional mean of d in region X in the
static state at β₀ (time-independent; documented choice — the first draft took the current half's
stationary state, which makes d jump at every switch and gives a finite amplitude as τ → 0: rejected).
Drive: Q₁ from L₁, Q₂ = CP of Q₁; P₀ from the 3 × 3 half-period map (as A.1).
**Compare with the exact chain** (N = 6, 8, 10, both Δβ, τ grid of E15): first harmonic of
⟨d⟩(t): amplitude |d̂₁| and phase lag φ (relative to s(t)); the d-loop area ∮⟨d⟩ ds-type measure
is not defined for 3 states, so amplitude and lag carry the comparison.
**Prediction:** the model is a Debye relaxor: |d̂₁| rises from 0 to the step value as
τ ≫ 1/λ₁, the lag peaks at ωτ_relax ~ 1. It should match the exact chain at long τ (flip-
dominated) and fail at short τ, where motion inside a leg (the shock position) dominates — the
same failure the one-variable Fokker–Planck model showed ([FP] C0).

---

## B. Code (`exactn.py`, functions)
`half_map_dense(N, β₀, Δβ, τ)`, `half_map_sparse(...)` → H and P₀; `floquet_phase(N, β₀, Δβ, τ)` →
P(t_i), ⟨n_k⟩, Δ_k², Δ̄, lobe areas, η spectrum; `static_spectrum(N, β, k)`;
`pulse_response(N, base, βp, Δt, t_max)`; `flux_exact(N, β)` → K₁, K₂, ω, Γ's;
`regions(N)`, `lump_spectral(L, N)`, `lump_flux(L, N)`, `three_state_floquet(Q1, dbar, τ)`;
`first_harmonic(t, y, τ)`; scan drivers `scan_e15`, `scan_e16`, `scan_e17`, `scan_e38` writing
the product CSVs (header with parameters, method, program, version, time).

## C. Scans (quick mode)
| Family | Content | Grid |
|---|---|---|
| XS15 | Δ̄, lobe area, ⟨d⟩ harmonic, η₁…η₆ | N = 4, 6 (dense), 8 (sparse): 24 τ/N log-spaced in [0.05, 50]; N = 10: 10 τ/N in [0.1, 12]; Δβ = 0.05, 0.1 |
| XS15z | τ*/N where the signed one-lobe area changes sign (added after XS15 showed it; brentq, bracket from XS15) | every (N, Δβ) with a sign change |
| XS16 | static spectra; pulse response | N = 4–8 (+ 10 sparse), β = 0.275, 0.2675; pulse N = 6, 8 |
| XS17 | exact flux fields | N = 4–11 (12 if timed ≤ 10 min), β = 0.275 (+ 0.265, 0.285 at N = 10) |
| XS38 | lumped rates, 3 × 3 Floquet | same N, Δβ, τ as XS15 (3 × 3: free) |

## D. Tests (`test_exactn.py`)
Kinds: exact / xcheck / sanity / report.

| # | Test | Kind | Pass |
|---|---|---|---|
| X1 | Stage-5 reference `E4_floquet_N6_db0.100.csv`: Δ̄ and lobe areas at τ = 10, 30, 60, 120 reproduced (dense and sparse) | exact | 1e-9 relative |
| X2 | H-map vs folder-5 `floquet()` (M-map): P₀ and ⟨n_k⟩(t_i) at N = 6 (dense) and N = 8 (sparse), 2 τ | exact | 1e-9 |
| X3 | μ_k = η_k²: dense eigenvalues of M vs squares of eigenvalues of H, N = 5 | exact | 1e-10 |
| X4 | Dense vs sparse H spectrum (6 leading η), N = 7, one τ | xcheck | 1e-8 |
| X5 | τ → 0: Δ̄(τ = 0.01N) vs Δ̄_stat(β₀), N = 6, 8 | exact limit | 1e-3 relative |
| X6 | τ → ∞: Δ̄(τ) − Δ̄_∞ ∝ 1/τ: ratio at τ and 2τ (τ = 200N) | sanity | 2 ± 0.1 |
| X7 | Static spectrum: conjugate pairs, Σλ = trace L, λ₀ = 0; dense vs ARPACK slowest 6 at N = 7 | exact | 1e-9 |
| X8 | Pulse response: expm_multiply transient vs eigen-decomposition reconstruction, N = 6 | xcheck | 1e-8 |
| X9 | Flux: divergence at every cell; Σω; CP antisymmetry ω = −ωᵀ (β₁ = β₂), N = 4–10 | exact | 1e-11, scaled by the largest gross event rate (first set at 1e-13; measured 2.9e-13 = round-off of the stationary P, amplified by cond(L) ≈ 10³; 1e-11 approved 17 Dec 2026) |
| X10 | Flux at N = 6 vs stage-13 G12 exact rates (same function; independent recount from the generator columns) | exact | 1e-14 |
| X11 | Three-state lumping reproduces π_X, λ₁, λ₂ of its input generator; rates positive | exact | 1e-10 |
| X12 | Three-state Floquet: Q₁ = Q₂ gives the static state; P₀ of H₃ = P₀ of M₃; CP of d(t) | exact | 1e-12 |
| R1 | **E15:** Δ̄(τ/N) and A/N² for N = 4–10, both Δβ: limits, extrema, any letter-like structure; trend with N | report | central |
| R2 | E15: one-lobe area maximum and value against N; τ*/N of the area sign change (XS15z) vs KMC onset 6.64 / 7.41 | report | — |
| R3 | **E16:** static: first complex pair (rank, γ, ω, Q) per N, both β; slowest modes real? | report | — |
| R4 | E16: H spectrum against τ: sign of η₁, first complex pair, its rate and phase | report | — |
| R5 | E16: pulse response: extrema count, weight of complex modes, time scale vs N/0.2 | report | — |
| R6 | **E17:** Γ₁, Γ₂, Γ_corner, peak \|ω\|, power-law N-fit and extrapolation to N = 50 vs KMC; vortex sense | report | — |
| R7 | E17: expected R from exact ω + KMC noise vs measured R (N = 50, 200) | report | — |
| R8 | **E38:** lumped rates per N; |d̂₁| and φ against τ, model vs exact; τ range where they agree to 10 % | report | central |
| K1 | Product CSV headers: parameters, method, program, version | — | present |
| K2 | txt copies of test and figure scripts in `-- Plain Codes/txt/` (at the commit) | — | identical |

**Sensitivity demonstrations** (in the test file, temp only): (1) drop the S in H → X1 fails;
(2) swap a and b in the lumping → X11 fails; (3) out₁ taken from the target cell → X9 fails.

## E. Reference values
| Quantity | Value | Source |
|---|---|---|
| Δ̄, N = 6, Δβ = 0.1, τ = 10, 30, 60, 120 | 2.44199, 2.42282, 2.35158, 2.19117 | [EX2] E4 |
| Lobe area, same | 5.70e-4, 5.29e-3, 2.06e-2, 7.88e-2 (abs) | [EX2] E4 |
| KMC hysteresis onset τ/N | 6.4–6.6 (N = 200) | stage 9 |
| KMC circulation N = 50, β = 0.275 | Γ₁ = 2.22e-4 ± 2.0e-5, Γ₂ = −2.34e-4 ± 2.2e-5, R = 0.70 ± 0.01 | stage 13 H8 |
| KMC pulse oscillation | maxima at t = 140 and 360 (N = 100), 2σ | stage 10 P14 |
| Flip time (β = 0.15) | τ_flip = 34.3 … 116.6, N = 4 … 8 | [EX2] F7 |

## F. Run-time estimates
| Part | Estimate |
|---|---|
| Tests X1–X12 | ≈ 3 min |
| XS15 (N ≤ 8: 2 × 3 × 24 τ; N = 10: 20 τ) | ≈ 15 min on 7 workers (N = 10 dominates) |
| XS16, XS17, XS38 | ≈ 10 min |
| Figures | ≈ 2 min |
| **Total** | **≈ 30 min wall** |

## G. Output, Git, AI log
Products in `data/`: `XS15_floquet_scan.csv`, `XS16_static_spectra.csv`, `XS16_floquet_eta.csv`,
`XS16_pulse.csv`, `XS17_flux_summary.csv`, `XS17_flux_N10.csv`, `XS38_three_state.csv`,
`test_report_exactn.md`, `fig_captions_exactn.txt`. Raw data are small; `data/` stays
git-ignored as in every stage (the report and captions are force-added as before). No commit
without Batur's OK; propose the commit and the the project rules §5/§7 lines at the STOP. One AI_LOG line.

## H. Order of work, with stops
1. **(Opus, medium)** Spec (this file), `exactn.py` core, tests X1–X12. Batur asked to go on
   without a stop unless a test fails.
2. **(Opus, medium)** Scans XS15–XS38, R1–R8, figures XF1–XF7, captions. **STOP:** report,
   propose commit.

---

## I. Changes, caveats, possible extras

**Changes from the earlier plan:**
1. Floquet through the **half-period map** H (CP symmetry): half the cost, and the sign of η₁ is
   directly visible.
2. E38's rates come from the exact chain by **spectral lumping** (weights + two slowest rates),
   not by fitting KMC; the KMC version is an extra.
3. E17 is static only (the driven, period-averaged flux is an extra).
4. Added after the scan (not predicted): family XS15z, the τ where the one-lobe area changes sign.
5. E38 observable: d̄_X fixed at the β₀ static state (A.5), not the half's own state.
6. X9: scaled by the gross event rate, and tolerance 1e-13 → 1e-11 (round-off; approved 17 Dec 2026).

**Caveats:**
- N ≤ 10 (11–12 for the flux): no shock plateau exists; every statement is about small systems.
  Extrapolations to N = 50/200 are hypotheses, marked as such.
- The three-state model needs a cut d_c; at N = 6, d_c = 1.2 puts only d = 0, ±1 in the corner.
  Results are reported per N; the cut is not tuned.
- d̄_X is fixed (static state at β₀); the conditional mean inside a leg moves with the drive
  (the shock position) — exactly the intra-leg motion the model leaves out.
- Exact flux equals KMC counts/T only in expectation; R for KMC includes noise (R7 treats it).

**Possible extras (not in this stage):**
- Driven, period-averaged and phase-resolved flux loops (N = 8).
- Three-state model with KMC rates at N = 50/200 (stage-13 SC6 counts, stage-12 flip times).
- N = 12 Floquet with a GPU-free Krylov–Schur restart (≈ 1 h; only if R1 shows an N-trend).
- Sine drive in the exact chain (link to stage 15/16 protocols).
