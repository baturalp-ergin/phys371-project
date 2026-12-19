# Two-species TASEP: new ideas: telegraph drive, second-class shock tracking, slow bond, one-species drive, swap rate, letter scaling (stage 21)

Status: **spec only, nothing run.** Written 2026-12-18. Lean mode (Batur): runs straight through with no STOPs; it
stops only if a core validation test (Z1–Z8) fails, then reports with a proposed fix. Runs start only after stage 20
has finished its KMC (one family at a time, ≤ 14 workers, **normal priority**). Quick mode (Batur 17 Dec): N = 100,
3 seeds (≈ 2/3 of the usual 4), 15 τ points, MF/exact exploration before KMC, publication-quality figures.
Budget ≤ 2 h wall for the whole stage; every family < 1 h wall (estimates in §D: each family ≤ 10 min wall).

**Read first:** the project rules; `15) …/DRIVEPROT_A_2SPECIES.md` (**[PA]**: SP1 grid `protA.E34_TAUS` = 15 log τ/N in
[0.5, 50], spread/one-lobe/onset analysis, SP2 β₀ scan); `15) …/AMPLITUDE_2SPECIES.md` (**[AM]**: v(Δβ) = 3.9 Δβ^1.13);
`16) …/DRIVEPROT_B_2SPECIES.md` (**[PB]**: Q_dyn per period, E35 P_sw(τ), E36 duty cycle, E33 front width);
`18) …/ERRBUDGET_2SPECIES.md` (**[EB]**: EB4 shock-speed estimators vs N, letter positions vs N);
`19) …/OPTIONAL_2SPECIES.md` (**[OP]**: E21 width vs N); `11) …/MEANFIELD_2SPECIES.md` (**[MF]**: `rhs`, `rk4_step`, any δ).

**Model per step:** step 1 (C v1.3 options, `exact21.py`, MF wrappers, tests Z1–Z12, timing of one task per family)
**Opus, medium** (new C and physics code); step 2 (families TG, OS, SB, DL, SC) **Sonnet, medium**; step 3 (analysis,
fits, figures, interpretation, report) **Opus, medium**; commit **Sonnet, low**.

---

## 0. Scope, drops/merges, code layout

| Item | Decision | Reason |
|---|---|---|
| N1 telegraph drive | **keep** (family TG) | new; tests whether the A–D letters are timing (coherence) effects |
| N2 asymmetric duty cycle | **drop** | [PB] E36 ran the zero-mean duty cycle p = 0.25 (+ mirror); a non-zero-mean duty cycle = E36 wave + static bias h = Δβ(1 − 2p), which stage 20 P2 measures |
| N3 second-class particle | **keep** (family SC) | resolves the method dependence of the shock speed (0.29 vs 0.23–0.25, [EB]) with a microscopic shock position |
| N4 slow bond | **keep** (family SB) | new |
| N5 N-scaling of A–D letters | **reanalysis only** | letter positions vs N already in [EB] (N-independent within 5 % except N = 50); left: the τ ∝ N/v(Δβ) collapse across Δβ on [PA] SP1 data, 0 runs |
| N6 shock speed vs N | **drop** | [EB] EB4 (N 200–1600, two Δβ) and [AM] (vs Δβ); N3 adds the second-class estimator at N 100–400 |
| N7 drive one species' exit only | **keep** (family OS) | new; breaks the G symmetry of the drive |
| N8 β₀ scan | **drop** | [PA] SP2 / E9 (β₀ 0.225–0.35, Δβ 0.05, N 100) |
| N9 shock width / wall diffusion | **merge into N3** | [PB] E33 (front width ∝ √t) and [OP] E21 (width vs N) measured averaged fronts; the second-class particle gives the wall diffusion constant D directly |
| N10 swap rate δ ≠ 1 | **keep** (family DL) | new for the β-driven bridge (stage 13 E29 used δ = 0.1 only in the traffic-light model) |

| File | Content |
|---|---|
| `NEWIDEAS_2SPECIES.md` | this spec (figures in §F) |
| `newideas.py` | run drivers (TG, OS, SB, DL, SC), readers, analysis (spread, one-lobe, onset by the [PA] rule, Q_dyn, follow fraction, renewal prediction, second-class MSD), MF wrappers (telegraph PDMP, slow bond, one-species, δ) |
| `exact21.py` | exact small-N generators by rule enumeration: telegraph-enlarged (2·3^N), slow bond, any δ, with one or two second-class particles |
| `test_newideas.py` | tests Z1–Z20 → `data/test_report_newideas.md` |
| `fig_newideas.py` | figures → `data/fig_summary_newideas.txt` |

**C change (needs Batur's approval of this spec; edits folder 6):** `tasep2.c` v1.2 → **v1.3**, three options, every
existing command line bit-identical (Z1):
- `--telegraph beta0 dbeta tau`: two drive states (β₁, β₂) = (β₀ ∓ Δβ, β₀ ± Δβ); dwell times exponential with mean
  τ/2, drawn from the same MT stream at each switch (memoryless ⇒ exact; reuses the switch-time rule of the project rules §3).
  `--blocks dwells`: one line per dwell (state, duration, ∫n₁dt, ∫n₂dt, n₁ and n₂ at the end).
- `--slow-bond b r`: all exchanges across bond (b, b+1) (hop1, hop2, swap) at r × their rate; own BKL class;
  r = 1 skips the option (bit-identical).
- `--second-class k x1 [x2]`: at t = 0 insert k = 1 or 2 tagged particles (replace the occupant of site x). Rules
  (choice, documented): X₁ = second-class for species 1: X₁0 → 0X₁ (1), 1X₁ → X₁1 (1), X₁2 → 2X₁ (δ);
  X₂ mirror: 0X₂ → X₂0 (1), X₂2 → 2X₂ (1), 1X₂ → X₂1 (δ); X₁X₂ → X₂X₁ (δ). At δ = 1 X₁ is a hole for species 2 and a
  particle for holes, so the rule is the standard one. A tagged particle on an entry site is a hole for the entering
  species: entry is allowed if the next site inward is empty and pushes X there. Output: x₁(t), x₂(t) on the `--series` grid.
- `--sc-leg` (drive mode, the SC family): X₁ is put on the rightmost empty site at the start of every first half-period
  (when the species-1 shock forms at site N) and removed at the half-period switch.
  **Step-1 finding:** a permanent tagged particle biases the open lattice: it collects at the right end and delays
  species-2 entry (N = 100, Δβ 0.1: n₂ −3; Δβ 0.05: n₂ −10, growing ∝ N). Two tagged particles can deadlock the
  lattice. The per-leg tracker leaves n₁, n₂, J₁ within ≈ 1–2σ at Δβ 0.1 (n shift ≈ 0.6) but still tips the
  near-bistable state at Δβ 0.05 (n₁ − n₂ shift ≈ 9), so SC uses Δβ 0.1 and 0.15 (Z10 quantifies the shift).
Plain code (`-- Plain Codes/tasep2.c`) is updated after the tests pass, same rule as stage 13 v1.2.

Drive convention (the project rules §2): β₀ = 0.275, α = 1, δ = 1 unless stated. Common grid: τ/N = `protA.E34_TAUS`
(15 log-spaced in [0.5, 50]), N = 100, seeds 3 (base 2 100 000; inits empty, all1, all2), run length
T = max(2000 τ, 10⁶), warm-up ≥ 20 periods and ≥ 5×10⁴. Square-wave control = [PA] SP1 (OS, SB, DL) and [PB] Q1 (TG: P_sw, P_back, |Q| at Δβ 0.05, 0.1),
no rerun.

---

## A. Physics and predictions (written before any run)

### A.1 N1 — telegraph drive (family TG)
Same two states and same mean period as the square wave, but Poisson switching (rate 2/τ). The joint process
(configuration, drive state) is a time-homogeneous Markov chain: its exact stationary state exists at small N (Z3).
Observables: follow fraction P_f = P(sgn m at the end of a dwell = sign favoured by that dwell); ⟨m⟩ conditioned on
state and age a since the last switch; ⟨|m|⟩; dwell-averaged Q per dwell (as Q_dyn).
- **H1a (renewal):** if the system forgets between dwells, P_f(τ) = ∫₀^∞ P_sw(2d) (2/τ) e^{−2d/τ} dd, with P_sw(τ') the
  square-wave switching probability per half-period ([PB] E35, logistic fit, Δβ 0.1). Deviations = memory of the shock
  position at the switch.
- **H1b:** the A–D letters (spread extrema at fixed τ/N) are timing effects ⇒ absent or strongly smeared under the
  telegraph drive; the onset becomes a broad crossover (exponential dwell tail: P(d > N/v) = e^{−2N/(vτ)}).
- **H1c (MF):** the piecewise-deterministic MF (MF ODE with exponential dwells) gives a smooth P_f(τ) with no
  sharp onset, unlike the abrupt MF square-wave onset 5.82 ([MF]).

### A.2 N3 + N9 — second-class particle shock tracking (family SC)
A second-class particle is drawn into shocks (characteristics converge), so x₁(t) is a microscopic shock position.
- **Validation (one species, α₂ = 0, static):** domain-wall theory / Ferrari–Fontes (1994): V = β − α,
  Var x(t)/t → [α(1 − α) + β(1 − β)]/(1 − α − β) (cite; formula re-derived in the report from the DW random walk with
  D_r = β(1−β)/(1−α−β), D_l = α(1−α)/(1−α−β)). At α = β = 0.2: V = 0, Var/t = 0.533.
- **H3a:** in the driven bridge (Δβ 0.1, 0.15; 0.05 dropped, §0) the mean x₁(t) over a half-period is linear during the crossing; its
  slope v_2c is one estimator-free shock speed. Prediction: v_2c lies between the window-fit (0.29) and the
  profile estimators (0.23–0.25) of [EB] at Δβ = 0.1, and is N-independent within errors (N 100–400).
- **H3b (N9):** Var x₁(t) along the crossing grows as 2Dt with D from DW theory using the measured plateau densities
  ρ₋, ρ₊ on both sides: 2D = [j₋ + j₊]/(ρ₊ − ρ₋) (j = ρ(1−ρ) of species 1 including the species-2 correction measured
  from the profiles). The averaged-front width of [PB] E33 should equal √(2Dt) ⊗ the intrinsic width.
- **Perturbation check:** two tagged particles in N ≥ 100 sites change spread and currents by O(1/N) (Z10).

### A.3 N4 — slow bond (family SB)
One bond in the middle (b = N/2) with rate r for all exchanges. Static one-species MF: the bond carries at most
j_max(r) ≈ r/(1 + r)² (MF; Janowsky–Lebowitz 1992 for the exact discussion). With the two-species static current
≈ 0.2 per species at β₀, the defect is irrelevant for r ≳ 0.6 and controls the state for r ≲ 0.4 (MF estimate, to be
fixed in step 1 from the static MF profiles).
- **H4a (r ≥ 0.6):** the shock is delayed at the defect (local pinning time) ⇒ hysteresis onset τ_c/N moves up;
  letters shift by the extra crossing time.
- **H4b (r = 0.4):** the system splits into two half-lattices; the drive acts on each half ⇒ letters at roughly half
  the τ/N of r = 1, and a density jump at b in the static state.
- r ∈ {0.8, 0.6, 0.4}; r = 1 = SP1.

### A.4 N7 — drive one species' exit only (family OS)
β₁ = β₀ − Δβ s(t), β₂ = β₀ fixed. Breaks G = (A↔B)∘(t → t + τ/2): ⟨m⟩ over a period need not vanish.
- **H7a:** if the dynamics is set by the exit-rate difference β₂ − β₁, OS at Δβ = 0.2 (swing ±0.2 of the difference)
  reproduces the symmetric Δβ = 0.1 structure (spread, onset, letters) within errors; deviations measure the effect of
  the oscillating sum β₁ + β₂.
- **H7b:** the period mean of m is non-zero (favouring species 2 at Δβ = 0.2 because β₁ spends half the time at 0.475,
  above the HL boundary ≈ 0.33 of [PA] E9) — the drive is rectified.
- Δβ ∈ {0.1, 0.2}; β₁ ∈ [0.075, 0.475].

### A.5 N10 — swap rate δ (family DL)
Passing rate δ couples the species. Small δ: species block each other ⇒ larger static flip time τ_K(δ), stronger
symmetry breaking.
- **H10a:** onset τ_c/N increases as δ decreases; if switching is flip-limited, τ_c tracks τ_K(δ) (static runs give τ_K).
- **H10b:** δ = 2 ⇒ weaker coupling, onset moves down, spread smaller.
- **H10c (MF):** MF ([MF], any δ) gives the static phase diagram shift and the onset trend first; KMC checks the sign.
- δ ∈ {0.25, 0.5, 2}; δ = 1 = SP1. Static τ_K: N = 100, β₁ = β₂ = β₀, 4 δ (incl. 1).

### A.6 N5 — letter scaling τ ∝ N/v (reanalysis)
Collapse test of Δ̄/N against τ v(Δβ)/N on [PA] SP1 (6 Δβ, N 100), v from [AM]. Pre-check from known numbers: onset
8.2 (Δβ 0.1, v 0.289) vs 11.0 (0.04, v 0.103) ⇒ τ_c v/N = 2.37 vs 1.13: the **onset does not collapse**. Expected:
letters A–B (crossing-controlled) collapse better than C–D and the onset (flip-controlled). Fit τ_letter ∝ v^{−p}.

---

## B. Method
- **Exact (step 1):** `exact21.py` builds the sparse generator from the rules of §0 (3^N states; 2·3^N telegraph;
  N·3^{N−1} with one X). N = 6: stationary state (telegraph), Floquet period map (square wave, slow bond, δ) as stage 14,
  transient e^{Lt}P₀ for X. Used only for validation (Z2–Z5) and for the N = 6 telegraph P_f curve.
- **MF (step 1, before KMC):** [MF] `rhs`/`rk4_step` reused by BEGIN/END COPY; slow bond = r on one bond current;
  telegraph = RK4 with exponential dwells (2000 dwells per τ, 15 τ); OS and δ = schedule/parameter changes. Output:
  onset, P_f, static profiles. Used to pick nothing new: grids are fixed here; MF is a prediction column.
- **KMC (step 2):** families of §D, one at a time; `--blocks periods` (square schedules) or `--blocks dwells` (TG);
  `--phase-bins 100 --phase-profile` as SP1 for spread and one-lobe areas.
- **Analysis (step 3):** spread Δ̄, one-lobe area, onset by the [PA] rule, letters by the [EB] parabola rule; errors = larger
  of seed scatter and block error; P_f with binomial + seed errors; renewal integral by quadrature of the [PB] logistic
  (parameter errors propagated by 200 bootstrap draws); SC: mean and variance of x₁(t − t_switch) across half-periods,
  crossing window = central 60 % of the trajectory, slope and 2D by weighted fits.

---

## C. Tests (→ `data/test_report_newideas.md`)

| ID | Test | Expected | Type |
|---|---|---|---|
| Z1 | v1.3 regression: B18 command set and stage-13 K1–K4 commands, old exe vs new exe | bit-identical output | exact |
| Z2 | `exact21` with plain rules reproduces stage-5 / stage-14 N = 6 static and Floquet ⟨n₁⟩, J₁ | 1e-10 | exact |
| Z3 | TG KMC N = 6 (τ = 30, 60; 10⁷ time units, 3 seeds): ⟨n₁⟩ per drive state vs exact stationary | within 3σ | xcheck |
| Z4 | SB KMC N = 6 (r = 0.4; static at β 0.2/0.35, 20 seeds; and τ = 30): ⟨n_i⟩ profile vs exact | χ²/dof < 2 | xcheck |
| Z5 | SC KMC N = 6 (one X₁, static): ⟨x₁(t)⟩ transient vs exact e^{Lt}P₀ at 9 times; N = 5 static profiles with X₁ (β 0.2/0.35) | within 3σ; χ²/dof < 2 | xcheck |
| Z6 | DL KMC N = 6 (δ = 0.25, 2; τ = 30): ⟨n₁⟩, J₁ vs exact Floquet | within 3σ | xcheck |
| Z7 | SC one-species validation N = 600, α = β = 0.2, windows ≥ 150 sites from the ends: V = 0, slope of Var vs lag | 0 ± 3σ; 0.533 within 10 % | theory |
| Z8 | SC one-species N = 2000, α = 0.3, β = 0.2 (mirror of 0.2/0.3: longer window): V = −0.1 | within 3σ | theory |
| Z9 | `--slow-bond b 1` and `--telegraph` with mean dwell → ∞ (τ = 10⁹) vs plain static run | bit-identical / within 3σ | exact |
| Z10 | SC perturbation: spread and J₁ with vs without X (N 100, 200, Δβ 0.1) | within 2σ | physics |
| Z11 | MF telegraph PDMP: τ → 0 limit = MF static at β₀; dwell histogram exponential (KS p > 0.01) | 1e-6; pass | conv |
| Z12 | TG dwell lengths from `--blocks dwells`: mean τ/2, exponential (KS) | within 3σ; p > 0.01 | stat |
| Z13 | OS Δβ = 0.1 control: τ → ∞ limit of ⟨m⟩ equals the static averages at β₁ = 0.175 and 0.375 | within 3σ | limit |
| Z14 | DL δ = 1 point (one τ) reproduces SP1 | within 3σ | xcheck |
| Z15 | H1a renewal prediction vs TG P_f | report (χ²/dof) | report |
| Z16 | H1b letters present/absent (spread extrema significance) | report | report |
| Z17 | H3a v_2c vs [EB] estimators; H3b 2D vs DW theory | report | report |
| Z18 | H4a/H4b onset vs r; H7a OS(0.2) vs symmetric(0.1); H7b ⟨m⟩ ≠ 0 | report | report |
| Z19 | H10a/b onset vs δ, τ_K(δ); MF vs KMC sign | report | report |
| Z20 | N5 collapse: χ²/dof of the collapse per letter, exponent p | report | report |

Failed core test (Z1–Z8) → stop and report; others: continue and report (Batur 16:26 rule).

---

## D. Runs and run time (14 workers, normal priority, plan 3×10⁶ events/s per worker)

Rate ≈ 0.18·N events per time unit (N = 100: 18). One 15-point τ scan, one seed: ΣT ≈ 4×10⁷ time units ≈ 7×10⁸ events
≈ 4 min CPU; longest task (τ/N = 50) ≈ 60 s.

| family | item | runs | est. CPU | longest task | est. wall |
|---|---|---|---|---|---|
| exact + MF | Z2–Z6 refs, MF predictions | — | ≈ 15 min | ≈ 1 min | ≈ 5 min |
| TG | N1: Δβ {0.1, 0.05} × 15 τ × 3 seeds (+ N = 6 checks) | 90 (+6) | ≈ 25 min | ≈ 60 s | ≈ 3 min |
| OS | N7: Δβ {0.1, 0.2} × 15 × 3 | 90 | ≈ 25 min | ≈ 60 s | ≈ 3 min |
| SB | N4: r {0.8, 0.6, 0.4} × 15 × 3 + static 3 r × 3 seeds (T 5×10⁶) | 135 + 9 | ≈ 40 min | ≈ 60 s | ≈ 4 min |
| DL | N10: δ {0.25, 0.5, 2} × 15 × 3 + static τ_K 4 δ × 3 (T 10⁷) | 135 + 12 | ≈ 50 min | ≈ 70 s | ≈ 5 min |
| SC | N3/N9: validation = tests Z7, Z8; driven Δβ {0.1, 0.15} × N {100, 200, 400} × 6 seeds, τ = 25N, 200 periods, `--sc-leg`; control without X 2 × 2 N × 6 | 36 + 24 | ≈ 30 min | ≈ 55 s | ≈ 4 min |
| N5 | reanalysis | 0 | — | — | ≈ 2 min |
| total | | ≈ 550 KMC | ≈ 3 h CPU | | **≈ 25 min compute (≈ 40 min with ±50 % throughput); ≈ 1.5–2 h with C build, tests, figures** |

Time the longest task of each family first. If a family would exceed 1 h wall (not expected): drop τ/N = 50 and 36,
then use 2 seeds; report the change. Raw runs not tracked by Git.

---

## E. Reference values

| Quantity | Value | Source |
|---|---|---|
| onset τ_c/N, N 100, square | 8.2 (Δβ 0.1), 11.0 (0.04) | [PA] |
| P_sw = ½ at τ/N (Δβ 0.1, N 100) | 8.9 | [PB] E35 |
| v(Δβ) | 3.9 Δβ^1.13 (Δβ ≤ 0.1); 0.29 window-fit, 0.23–0.25 profile at 0.1 | [AM], [EB] |
| MF shock speed | 0.2833 (0.1), 0.1321 (0.05) | [AM] |
| MF onset (square, Δβ 0.1) | 5.823 | [MF] |
| static flip time τ_K (δ = 1) | 5.6×10³ (N 100) | [PB] |
| letters in τ/N | N-independent within 5 % (N ≥ 100); C at τ/N ≈ 1.5 | [EB], [PA] |
| E36 ratchet (duty 0.25) | R = +0.03…0.05 (τ/N 7–22), reversal at 36 | [PB] |
| second-class Var/t, α = β = 0.2 | 0.533 | DW theory / Ferrari–Fontes 1994 |
| slow-bond MF bound | j_max ≈ r/(1 + r)² | Janowsky–Lebowitz 1992 (MF) |

---

## F. Figures (PNG 300 dpi, bands not bars, captions from `data/fig_summary_newideas.txt`)

Main (4): **NX1** telegraph vs square: P_f(τ/N) (KMC Δβ 0.1/0.05, renewal prediction band, MF PDMP) and spread Δ̄/N with the
SP1 square-wave curve (letters marked by axis ticks, not text). **NX2** second-class tracking: mean x₁(t) over a half-period
(N 100–400, scaled by N) and Var x₁ vs t with the DW-theory line; inset-free second panel v_2c vs N against the [EB]
estimators. **NX3** onset τ_c/N vs r (slow bond) and vs δ (two panels, MF and KMC). **NX4** one-species drive: spread and
one-lobe area vs τ/N, OS(0.2) vs symmetric(0.1) vs OS(0.1).
Appendix: NX5 N5 collapse; NX6 slow-bond static profiles (KMC, MF, exact N = 6); NX7 τ_K(δ); NX8 one-species
second-class validation (MSD vs t).

---

## G. Changes, caveats, possible extras

**Step-1 changes (18 Dec):** TG uses Δβ 0.1/0.05 (not 0.04) so that [PB] Q1 gives P_sw, P_back for the renewal
prediction at both amplitudes; SC uses one tagged X₁ (deadlock of two, §0) with boundary cycling (§0); X inserted at t = 0; Z13 compares the half-period ends at τ/N = 50 with static runs of each leg (not a τ → ∞ limit);
 Z4/Z5 static checks at
asymmetric exit rates (the slow n₁ ↔ n₂ flip mode at β₀ moves all sites together and made a site χ² meaningless); Z7
conditions on windows away from the ends (the wall reflects there); Z8 mirrored. No tolerance changed.

**Choices made:** (1) Dropped N2, N6, N8; merged N9 into N3; N5 reanalysis only (table §0). (2) One C version bump
(v1.3) instead of separate programs: three options, old commands bit-identical; this edits folder 6 and the plain
code, so approving this spec approves that edit. (3) Second-class rules of §0 are a choice (standard at δ = 1).
(4) Square-wave controls reuse [PA] SP1 (same N, grid, seeds rule), no rerun. (5) SC uses N 100–400 and τ = 25N (as EB4)
because a full crossing per half-period is needed; it is cheap. (6) Telegraph mean period = τ (mean dwell τ/2).

**Caveats:** (1) N = 100 with 3 seeds: letters near C (shallow dip) may not be resolved; reported as "not resolved", not as
absent. (2) The renewal prediction ignores memory between dwells by construction; a mismatch is a result. (3) The slow-bond
threshold r_c is an MF estimate; exact r_c for one species is still debated (Janowsky–Lebowitz; Basu–Sidoravicius–Sly
2014 proved any r < 1 matters for one species) — only the qualitative split is claimed. (4) Two tagged particles perturb at
O(1/N) (Z10). (5) Throughput uncertain ±50 %.

**Possible extras:** TG at N = 200 (size dependence of P_f, ≈ 10 min wall); slow bond at two positions (b = N/4); duty-cycle
p-scan as a combination of E36 and stage-20 bias data; δ → 0 jamming (absorbing states need care); second-class particle in
the α-driven case (no A–D structure there, stage 13).

Results (18 Dec): core Z1–Z9, Z12 passed 10/10; Z11, Z14 passed. Z10 FAILED (max |z| 3.55): the per-leg tracker shifts n2 by −0.2 to −0.9, a small real bias of the tagged particle; kept as a caveat, tolerance unchanged. Z13 FAILED (|z| 34.7) only for Δβ 0.1 leg 1, which has not relaxed by τ/N = 50 (−49.9 vs static −54.2); proposed fix: compare relaxed legs only or use a longer τ. Z15 renewal χ²/dof 151: the renewal model always underestimates P_f (memory). The 15-point grid leaves too few points for the [PA] fit, so onsets use the half-area x_half (SP1 baseline 14.64 ± 0.06). Do not compare x_half with [PA] onsets.
