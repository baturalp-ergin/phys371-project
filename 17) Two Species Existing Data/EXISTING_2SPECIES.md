# Two-species TASEP: analyses of existing data — throughput, onset vs N, stochastic resonance, current noise (stage 17)

Status: **done (2026-12-18), results in Part K.** Spec written 2026-12-17, accepted by Batur the same day. Runs start only after
stages 14 and 15 have finished on the PC (the coordinator says when). Extension numbers follow the
project plan: **E14** throughput (mean current against τ), **E18** hysteresis onset against N, **E20**
stochastic-resonance test, **E37** exit-current noise and Fano factor. (E14 here is the plan's
extension, not test E14 of folder 5.)

**Idea of the stage:** most of the answers are already on disk. Stage 9 wrote, for every run, the
`[current]` block (mean exit/entry currents with block errors), a `[blocks]` table (exit counts per
block), the `[phase_summary]` (spread, lobe areas) and a `[series]` of (t, n₁, n₂). Step 1 uses only
these files. New KMC runs are small and are listed in Part C with the reason each one is needed.

**Read first:** the project rules; `9) …/DRIVEN_2SPECIES.md` (**[DS]**: families DR1–DR8, run-length rule,
D9 lobe ergodicity, D29 onset rule); `8) …/LARGEN_2SPECIES.md` (**[LN]**: R1 static runs, telegraph
thresholds L36); `11) …/MEANFIELD_2SPECIES.md` (**[MF]**: periodic orbits, τ_c/N = 5.823 abrupt at
Δβ = 0.1, 35.1 at 0.05); `15) …/AMPLITUDE_2SPECIES.md` §7 (shock speeds) and `DRIVEPROT_A_2SPECIES.md`
(**[PA]**: families SP1, SP5); `16) …/DRIVEPROT_B_2SPECIES.md` (**[PB]**: families Q1, Q2).
Figures: **`EXISTING_FIGURES.md`**.

**Model per step:** step 1 (existing data only: readers, E14, E18 at Δβ = 0.1, E37 block scan, E20
flip times, synthetic tests) **Sonnet, medium**; step 2 (exact tilted generator, Fano validation,
MF spinodal, calibration runs) **Opus, medium**; step 3 (production runs, SR analysis,
interpretation, figures) **Opus, medium** (Sonnet would do for the runs alone); commit **Sonnet, low**.

**Quick mode (Batur, 2026-12-17):** new runs at N = 100, 3 seeds (≈ 2/3 of 4), ≈ 15 τ points,
publication-quality figures. Two exceptions, both cheap and stated in Part C: E18 needs a second N at
Δβ = 0.05 (N = 400, not on disk anywhere), and the E20 test varies N by design (N is the noise knob).

**Run-time rule:** no family above ≈ 1 h wall; time one task first. Every pool worker sets
`OMP_NUM_THREADS=1` (also MKL, OPENBLAS) before NumPy; **≤ 7 workers** while other stages use the PC.
Cost model (stage 13/15): ≈ 0.18 N events per time unit, 6.6×10⁶ events per CPU second.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `EXISTING_2SPECIES.md`, `EXISTING_FIGURES.md` | this spec, figures |
| `existing.py` | readers for stage-8/9/15/16 run files (read in place), analyses of Parts A–D, run driver for Part C |
| `fcs_exact.py` | exact small-N counting statistics (tilted generator, Part A.4) |
| `test_existing.py` | tests Y1–Y26 → `data/test_report_existing.md` |
| `fig_existing.py` | figures FE1–FE8 → `data/fig_summary_existing.txt` |

No change to `tasep2.c` and no edit of any other stage. Reused read-only by path:
`6) …/tasep2.exe` (v1.2), `5) …/tasep2_exact.py` (`moves_fast`, `build_generator`, `steady_state`,
`lobe_areas`), `9) …/driven.py` (D29 onset rule, `drive_lengths`), `11) …/meanfield.py` (orbits,
static solutions), `13) …/cround.py` (run helper, readers). Copied helpers carry BEGIN/END COPY
markers (Y1). Folder 17 gets `data/`, `figures/`, `Ref Figures/` as every stage.

---

## A. Physics and predictions (written before any analysis)

Model, drive and phase points as the project rules §2. Total throughput J_tot = J₁ + J₂ (exit currents,
time averages over whole periods). Reference numbers below were read from the files on 2026-12-17
(single files, no errors yet; step 1 replaces them by seed means with errors).

### A.1 E14 — throughput against τ
Limits (established by construction): τ → 0 the system sees β₁ = β₂ = β₀, so J_tot → the static
value at β₀ (R1, N = 200: J₁ + J₂ ≈ 0.323); τ → ∞ each half-period relaxes to the static asymmetric
state (0.175, 0.375) or its mirror, so J_tot → 0.1444 + 0.0824 = **0.2268** (DR7, Δβ = 0.1) and
0.1743 + 0.1039 = 0.2782 (Δβ = 0.05). Existing points: τ = 20 → 0.317, τ = 10⁴ → 0.2555.
Physical reading: under the slow drive the species with the small exit rate (β₀ − Δβ) is exit-limited,
J ≈ β(1 − β) = 0.144, and the other species is held at low density by the blocked bridge; the drive
therefore **lowers** throughput by up to 30 %.
**Hypotheses (to test):** (i) J_tot(τ) is monotone between the limits; (ii) above the onset, each
switch costs or gains a fixed charge C (the transient lasts ~N/v), so J_tot − J_∞ ≈ 2C/τ ∝ N/τ:
the curves for different N collapse in τ/N (test Y7); (iii) any extremum lies at the hysteresis onset
(residual of (ii)). **Symmetry test:** the period-mean J₁ and J₂ are equal by CP (Y5).

### A.2 E18 — hysteresis onset against N
Onset τ_c by the stage-9 D29 rule (straight line through the points with 0.002 ≤ A/N² ≤ 0.01, zero
of the line; one-lobe area, both-lobe area also reported). Known: N = 200, 6.64 ± 0.02 (Δβ = 0.1),
7.41 ± 0.12 (0.05); [YY] text 5; MF 5.823 / 35.1. Picture: the loop opens when the shock moves a
finite fraction of the system within τ/2, so τ_c ∝ N/v (ballistic): 2/v = 6.7 at Δβ = 0.1 (v = 0.298)
is close to 6.64; at Δβ = 0.05, 2/v = 14 but the onset is 7.4, so the opening needs only a partial
excursion there (noise-assisted; **open question**).
**Hypotheses:** (H18a) τ_c/N = c_∞ + b N^{−1/2} (finite-size correction from shock wandering
√(Dτ) ∝ √N); c_∞ compared with MF 5.823 and with 2/v; (H18b, alternative) diffusive, τ_c ∝ N²,
rejected if τ_c/N is constant within 15 % over N = 50–400. **Prediction:** b > 0 (KMC above MF at
N = 200), so **no N in 50–400 gives the text's 5**; the 5 is then a reading/definition difference
(compare stage 9: [YY] Fig. 8 shows both lobes).

### A.3 E37 — exit-current noise, Fano factor
Q_k(T) = exit count of species k in a window of length T (whole periods). Fano factor
F_k(T) = Var Q_k(T)/⟨Q_k(T)⟩; F_∞ = lim F(T) for T ≫ all correlation times. F = 1 for a Poisson
process. **Static bistable state (prediction):** J₁ switches between J_a (majority) and J_b (minority)
at rate r = 1/τ_K each way (telegraph), giving
F_tel = (J_a − J_b)² τ_K / (4 J̄)   (from Var Q = 2T ∫₀^∞ (ΔJ/2)² e^{−2rt} dt).
With τ_K ≈ 1.2–2.1×10⁴ (N = 200, β₀; TK3 / [PB]) and ΔJ ≈ 0.05, F_tel ≈ 10–10²: **the flip
dominates the species current noise**, while it largely cancels in J_tot (CP swaps J_a and J_b),
so F_tot = O(1). **Under the drive:** τ ≪ τ_K → static value; τ above the onset → flips are slaved
to the drive, per-period counts are almost deterministic, F₁ drops to O(1); **near the onset**
(intermittent lobe choice, skipped switches) F₁ is enhanced — hypothesis: F₁(τ) has a peak or a step
at τ_c, i.e. the current noise is a measurable order-parameter-like signature of the transition.
Limitation (stated): windows are whole periods, so noise on scales below τ is not measured without a
C change.

### A.4 E37 — exact small-N counting statistics (validation)
Tilted generator L(s): the off-diagonal rates of rule (c) (species-1 exit, `moves_fast`) are
multiplied by e^s. Static: scaled cumulant generating function λ(s) = largest eigenvalue of L(s);
J₁ = λ′(0), Var-rate = λ″(0), F₁ = λ″(0)/λ′(0). Driven: one-period tilted map
M(s) = e^{L₂(s)τ/2} e^{L₁(s)τ/2}, λ(s) = ln μ_max(s)/τ. Derivatives by central differences
(s = ±10⁻³, ±2×10⁻³, Richardson) and checked against the perturbative formula λ″(0) from the
fundamental matrix (Y14). N = 6 (729 states): seconds.

### A.5 E20 — stochastic resonance test
SR = noise-assisted hopping between two states synchronised by a **weak** periodic signal. Our
Δβ = 0.05, 0.1 are **supra-threshold** (the shock crosses deterministically; stage 15), so the
stage-9 data can only show locking, not SR. Here the noise is intrinsic and set by N (noise ~ 1/N,
barrier ∝ N): the natural test is **system-size stochastic resonance** at fixed weak amplitude h₀.
Two-state reduction (McNamara–Wiesenfeld 1989), d = n₁ − n₂ = ±x_m, escape rates
W_±(t) = r_K e^{±κ h(t)}, square wave of amplitude h₀ (fundamental h₁ = 4h₀/π), ω = 2π/τ:
- response amplitude A₁ = x_m κ h₁ · 2r_K / √(4r_K² + ω²), phase lag φ = arctan(ω / 2r_K);
- signal-to-noise ratio SNR ∝ r_K (κ h₁)² (independent of ω in linear response).
With r_K ∝ e^{−aN} and κ ∝ N^γ: **SNR(N) ∝ N^{2γ} e^{−aN} has a maximum at N*_SNR = 2γ/a,
independent of τ**; the spectral amplification η = (A₁/h₁)² peaks where 2r_K(N) ≈ ω (depends on τ).
a, γ, x_m come from static calibration runs (EX4), so the prediction has **no free parameter**.
Sub-threshold condition: h₀ < h_s, the MF spinodal (largest asymmetry at which the disfavoured CP
state is still locally stable at β₀ = 0.275; from `meanfield.py`, step 2). Hypotheses: (i) a maximum
of SNR(N) exists (SR present); (ii) its position agrees with 2γ/a within errors if the two-state
reduction holds — d is not Markov ([FP]), so a disagreement is itself a result. Contrast: in the
supra-threshold stage-9 data the residence-time first-peak strength P₁ (fraction of residence times in
[τ/4, 3τ/4]) → 1 above the onset (locking, no resonance).

---

## B. Data inventory (read in place, never copied)

| Ext | Data on disk | Source | What it gives | Enough? |
|---|---|---|---|---|
| E14 | DR1 (Δβ 0.1, N 200, 119 τ, 2–4 seeds), DR2 (0.05, N 200), DR3 (0.1, N 50/100/300/400, τ/N 0.125–10, 2+ seeds), DR5 (τ ≤ 10), DR7 (static asym.), R1 (static β₀, 5 seeds) | stages 9, 8 | `[current]` J₁, J₂ ± block error | **yes**; [PA] SP1 (N 100, 6 Δβ) adds Δβ dependence if available |
| E18 | DR1 + DR3 (Δβ 0.1, N 50–400); DR2 (0.05, N 200) | stage 9 | `[phase_summary]` A1, A2 | **Δβ 0.1 yes**; Δβ 0.05 needs a second and third N: N 100 from [PA] SP1 / [PB] Q1 when run, **N 400 and N 50 are new (EX3)** |
| E37 | `[blocks]` of all DR files: 20 blocks of 10⁶ time units (N 200) | stage 9 | F at T = 10⁶ ≫ τ_K, ±20–30 % per τ | **scan yes**; F(T) window dependence and the small-N validation need EX1, EX2 |
| E20 | `[series]` of DR3 at τ/N ≤ 0.25, DR5, R1 (fast drive ≈ static β₀) | stages 9, 8 | flip time τ_K(N), N = 50–400 (spacing T/20000) | calibration only; **SR itself needs weak-drive runs (EX4–EX6)**; [PA] SP5 (h₀ 0.01/0.02, 10 ω, N 100) used if available |

Series resolution caveat: stage-9 series spacing is T/20000 (100 time units at small τ, τ/10 at
τ ≥ 1000), enough for τ_K ≳ 10³ and for residence times at τ ≥ 1000 only.
Overlap with stage 16 (read only, nothing shared in code): [PB] Q1 (Δβ 0.05, N 100) and Q2 (Δβ 0.1,
N 50/200/400 near the onset) are extra E18 points and are used as a cross-check (Y11) if they exist.

---

## C. New runs (folder-6 `tasep2.exe` v1.2, called in place; seeds 1 7f0 000 + 100·point + k, f = family digit)

| Family | Ext | Why needed | Settings | Runs | Est. |
|---|---|---|---|---|---|
| EX1 | E37 | KMC Fano vs exact | N = 6: static β₀; square wave Δβ = 0.1, τ = 30, 120; T = 10⁶, `--blocks 10000` | 3 × 4 seeds | 2 min |
| EX2 | E37 | F(T) window dependence; DR has 20 blocks only | N = 100, Δβ = 0.1, 15 τ/N log in [0.25, 50]; static β₀ (T = 10⁷); stage-9 run length rule scaled to N; `--phase-bins 2 --blocks B`, B = min(periods, 4000); plus N = 200 at τ = 140, 1000, 5000 (check vs DR1, Y16) | 15 × 3 + 3 + 3 × 2 | ≈ 25 min CPU, < 5 min wall |
| EX3 | E18 | Δβ = 0.05 at N ≠ 200 is nowhere on disk | Δβ = 0.05, N = 400 and N = 50, 12 τ/N linear in [4, 30], `--phase-bins 100`, DR rule; one N = 200 point at τ/N = 10 (Y12) | 2 × 12 × 3 + 2 | ≈ 2.5 h CPU (N 400 ≈ 200 s/run), ≈ 25 min wall |
| EX4 | E20 | τ_K(N), κ(N), x_m(N) at β₀ = 0.275 | static, N ∈ {40, 60, 80, 100, 120, 140}, h ∈ {0, 0.01} (β₁,₂ = β₀ ∓ h), T ≥ max(10⁶, 200 τ_K), `--series` spacing 10 | 6 × 2 × 3 | ≈ 5 min CPU |
| EX5 | E20 | system-size SR | square wave h₀ (default 0.01; set below h_s/2 at STOP 3), two periods τ* and 4τ* (τ* = π/r_K(100) from EX4), same N grid, ≥ 200 periods and ≥ 100 τ_K, `--phase-bins 100 --series` ≥ 40 points per period; linearity: h₀ and 2h₀ at N = 100 | 6 × 2 × 3 + 6 | ≈ 15 min CPU |
| EX6 | E20 | frequency dependence at N = 100 | only if [PA] SP5 is not on disk: 10 τ log in [0.2, 20]·τ_K(100), h₀ as EX5 | 10 × 3 | ≈ 10 min CPU |

Total ≈ 3.5 h CPU, ≈ 45 min wall on 7 workers. Each family is timed on one task first and shrunk
(fewer τ, never fewer seeds) if it would exceed 1 h wall. Raw run files are not tracked by Git.

---

## D. Analysis (`existing.py`)

1. **Readers** for `[current]`, `[blocks]`, `[phase_summary]`, `[phase]`, `[series]`; parse only these
   sections (3.2 GB of stage-9 files: line scan, no full load). Per τ: seed means; error = the larger
   of the block error and the seed sem (as stages 9/13).
2. **E14:** J₁, J₂, J_tot vs τ/N per (N, Δβ); fit J_tot − J_∞ = 2C/τ for τ/N ≥ 2·τ_c/N; collapse in τ/N.
   MF throughput along the periodic orbit (`meanfield.py`, N = 200) as a comparison curve.
3. **E18:** D29 rule (copied with markers from `driven.py`, or imported) per N and Δβ; error by
   bootstrap over seeds and τ points; fit of H18a (weighted), χ²/dof; H18b test.
4. **E37:** per run Q_b = J_b × length_b; F(T_w) for T_w = m × block length (m = 1, 2, 4, … , B/20),
   unbiased variance of non-overlapping windows, seed means removed per seed (CP offset ε_s); error:
   χ²-based (√(2/(n−1)) relative) combined with seed scatter. Species 1, species 2, total. Static
   ΔJ = J_a − J_b from blocks shorter than τ_K, split by the sign of the block mean of d.
5. **E20:** telegraph signal from d(t) with thresholds ±x_m/2 ([LN] L36 rule); residence times →
   r_K = 1/⟨T_res⟩; κ from ln(W₊/W₋) = 2κh at h = 0.01; fits ln τ_K = c + aN and ln κ = c′ + γ ln N.
   Driven: A₁, φ from the first harmonic of the phase table ⟨d⟩(t_i) − ε_s; SNR from a Welch
   periodogram of d(t) over segments of whole periods (signal = line power minus interpolated
   background, noise = background at ω); residence-time histograms and P₁.

---

## E. Tests (`test_existing.py` → `data/test_report_existing.md`)

Kinds: exact / xcheck / sanity / report. Expected values and tolerances fixed here; never changed
without approval.

| # | Test | Kind | Pass |
|---|---|---|---|
| Y1 | COPY blocks byte-identical to their named sources | exact | identical |
| Y2 | Σ_b J_b·len_b / T = `[current]` J (each species, entry and exit), all files used | exact | 1e-12 relative |
| Y3 | Entry vs exit count per run: \|Q_in − Q_out\| ≤ N | exact | all runs |
| Y4 | Reader reproduces stage-9 TD4/TD8 numbers on DR1/DR2 (spread, areas) | exact | 1e-10 |
| Y5 | CP: seed-mean J₁ − J₂ = 0 within 3σ at each τ | sanity | ≥ 95 % of τ points; failures listed with the D9 ergodicity flag |
| Y6 | Limits: J_tot at DR5/smallest τ vs static R1; at τ = 10⁴ above DR7 and approaching it | xcheck / report | first within 3σ; second reported |
| Y7 | E14 large-τ law: J_tot − J_∞ vs 1/τ (χ²/dof); collapse of DR3 N = 50–400 in τ/N (rms deviation) | report | — |
| Y8 | E14: MF throughput vs KMC | report | ratio table |
| Y9 | E18: D29 onsets of stage 9 reproduced (N = 200: 6.64 ± 0.02, 7.41 ± 0.12; both lobes 6.58, 6.64) | exact | same numbers (1e-10) |
| Y10 | E18: τ_c/N vs N, fits H18a/H18b, c_∞ vs MF 5.823 and 2/v; any N giving 5 | report | the central E18 result |
| Y11 | E18: [PB] Q2 / [PA] SP1 / [PB] Q1 onsets (if on disk) vs ours at the same N | xcheck | within 3σ |
| Y12 | EX3 N = 200 point vs DR2 area at τ/N = 10 | xcheck | within 3σ |
| Y13 | Fano estimator on synthetic data: Poisson (F = 1) and telegraph with known r, ΔJ (F_tel) | exact/conv | within 2σ; bias < 2 % |
| Y14 | Exact λ′(0) = steady-state J₁ (static and Floquet, N = 6); λ″(0) by Richardson vs perturbative formula | exact | 1e-10; 1e-6 |
| Y15 | EX1: KMC F₁ (largest windows) vs exact λ″/λ′, N = 6, three cases | xcheck | within 3σ |
| Y16 | EX2 N = 200 points: F at T_w = 10⁶ vs the DR1 block estimate | xcheck | within 3σ |
| Y17 | Window plateau: F(T_w) constant within 2σ over the three largest windows | sanity | yes, else F reported as a lower bound and flagged |
| Y18 | Static F₁ vs telegraph estimate F_tel (measured ΔJ, τ_K, J̄); F_tot ≪ F₁ | report | ratio |
| Y19 | E37 vs τ/N: position of the peak/step of F₁ vs the D29 onset | report | — |
| Y20 | Residence-time estimator on a synthetic telegraph signal (sampled as our series) | exact/conv | r within 2 % |
| Y21 | τ_K at N = 200 (R1, DR5) vs TK3 1.2×10⁴ and [PB] 2.1×10⁴ (ACF); EX4 N = 100 vs DR3 fast-drive N = 100 | report | ratios (definitions differ: residence vs ACF) |
| Y22 | MF spinodal h_s at β₀ = 0.275 (N = 100, 200); EX5 h₀ < h_s/2 | sanity | yes |
| Y23 | EX5 linearity: A₁(2h₀)/A₁(h₀) = 2 | xcheck | within 3σ |
| Y24 | SR: SNR(N) maximum exists; N*_SNR (parabola in ln SNR) vs 2γ/a; same N* at τ* and 4τ* | report | the central E20 result |
| Y25 | SR: A₁(ω), φ(ω) at N = 100 vs two-state theory (no free parameter); η(N) peak position | report | ratio table |
| Y26 | Bookkeeping: headers (parameters, seeds, SHA of tasep2.c), captions from data, txt copies, run times logged, 1-h rule | present | — |

**Sensitivity demonstrations** (temp folder only): (1) seed means not removed before F → F inflated
by the ε_s spread (Y16 fails); (2) tilting rule (d) instead of (c) → Y15 fails for species 1;
(3) residence times without thresholds (raw sign changes) → r_K too large (Y20 fails).

---

## F. Reference values

| Quantity | Value | Source |
|---|---|---|
| Static J₁ + J₂, β₀ = 0.275, N = 200 | ≈ 0.323 (5 seeds, single-file values 0.316–0.323) | stage 8 R1 |
| Static asymmetric J₁ + J₂ | 0.2268 (0.175/0.375), 0.2782 (0.225/0.325) | stage 9 DR7 |
| Driven J₁ + J₂, Δβ = 0.1 | 0.317 (τ = 20), 0.2555 (τ = 10⁴) | stage 9 DR1 |
| Onset τ_c/N, N = 200 | 6.64 ± 0.02 / both lobes 6.58 ± 0.01 (0.1); 7.41 ± 0.12 / 6.64 ± 0.06 (0.05) | [DS] D29 |
| MF τ_c/N | 5.823 (0.1, abrupt), 35.1 (0.05, continuous) | [MF] |
| Shock speed v (window fit) | 0.298 ± 0.001 (0.1), 0.143 ± 0.001 (0.05) | stages 13, 15 |
| Static flip time N = 200, β₀ | ≈ 1.2×10⁴ (TK3), 2.1×10⁴ (ACF) | stage 9, [PB] |
| MF pitchfork (symmetric β) | β = 1/3 | [MF] M3 |

---

## G. Run-time estimates

| Part | Estimate |
|---|---|
| Step 1: readers, E14, E18 (Δβ 0.1), E37 block scan, τ_K from series, Y1–Y11, Y13, Y20 | ≈ 20 min (I/O bound) |
| Step 2: fcs_exact, EX1, EX2, MF spinodal, EX4, Y14–Y18, Y21, Y22 | ≈ 30 min wall |
| Step 3: EX3, EX5, (EX6), Y12, Y19, Y23–Y26, figures | ≈ 45 min wall |
| **Total** | **≈ 1.5–2 h wall, no family above 30 min wall** |

---

## H. Output, Git, AI log
Products (tracked): `data/TE14_throughput.csv`, `TE18_onset_vs_N.csv`, `TE37_fano.csv`,
`TE37_fano_windows.csv`, `TE20_calibration.csv`, `TE20_sr.csv`, test report, captions. Raw runs not
tracked. Commit only after approval at STOP 4 (`git add -- <paths>`); propose the the project rules §5 line
for folder 17 then. txt copies of `existing.py`, `fcs_exact.py`, test and figure scripts in
`-- Plain Codes/txt/` in the same commit. One AI_LOG line per session.

## I. Order of work, with stops
- **STOP 1:** this spec (approval).
- **Step 1 (Sonnet, medium, existing data only, may run before stages 14/15 finish because it uses
  no KMC):** readers; E14 all families; E18 Δβ = 0.1 (DR1 + DR3); E37 block scan; τ_K(N) from fast-drive
  series; Y1–Y11, Y13, Y20, Y21. **STOP 2:** first results, decision on EX2–EX6 grids.
- **Step 2 (Opus, medium):** `fcs_exact.py`; EX1, EX2; MF spinodal; EX4; Y14–Y18, Y22.
  **STOP 3:** choose h₀ and τ* for EX5 from the numbers.
- **Step 3 (Opus, medium):** EX3, EX5, EX6 if needed; Y12, Y19, Y23–Y26; figures FE1–FE8; captions.
  **STOP 4:** report, proposed commit.

---

## J. Changes, caveats, possible extras

**Changes from the plan:** (1) E20 is tested as **system-size** SR (N as the noise knob), because the
noise cannot be tuned independently in this model and the stage-9 drives are supra-threshold; the
frequency version is kept as a secondary test (EX6/SP5). (2) E37 uses whole-period count windows
from the existing `--blocks` option (no C change); sub-period noise is out of scope. (3) E18 at
Δβ = 0.05 needs new N = 50/400 runs; Δβ = 0.1 is fully on disk.

**Caveats:**
- Stage-9 files have 20 blocks: F from them has ±20–30 % per τ point; it is a scan, not a precision
  number (EX2 gives the precise curve at N = 100).
- The D29 onset depends on the fixed A/N² window; at small N (50) the window may contain few points
  (stated per N; if < 5 points, the window is not changed silently — reported and asked).
- Residence-time flip times and ACF flip times differ by definition (factor ~2 possible).
- Two-state SR theory assumes Markov hopping; d is not Markov ([FP]), so Y24/Y25 test the reduction,
  they do not assume it.
- Fast-drive runs (τ/N ≤ 0.25) are only approximately static at β₀ (Y21 checks).
- Inputs from stages 15/16 (SP1, SP5, Q1, Q2) are optional; if they are not on disk, the related
  tests are reported as "not tested" and EX6 replaces SP5.

**Possible extras (not in this stage):** exact open-TASEP current variance (Lazarescu–Mallick) as a
one-species check of the Fano code; sub-period noise (needs an exit-time list in C); E37 for the
α-drive (stage 13 SC3 blocks, zero cost); N = 800 point for E18 at Δβ = 0.1 (≈ 1 h CPU).

---

## K. Results (2026-12-18), changes, caveats, possible extras

**Runs:** EX1 12, EX2 54, EX3 74, EX4 39, EX5 39 files (≤ 14 workers; each family < 30 min wall). Tests
(`data/test_report_existing.md`): **16 pass / 0 FAIL / 13 report / 2 not tested** (Y8 MF throughput not run;
Y11 no comparable other-stage onset).

**E14 (throughput):** J₁ + J₂ = 0.3231 (static β₀) → 0.3225 at τ = 0.5 (Y6 pass, 2.0σ) → a plateau ≈ 0.31 for
τ/N = 0.25–10 (small dip near 0.25) → 0.2556 at τ/N = 50 → 0.2269 (τ → ∞, DR7). Curves for N = 50–400
coincide in τ/N within rms 0.002 (not within the 10⁻⁴ errors). The pure C/(τ/N) tail is rejected
(χ²/dof ≈ 2400): τ/N ≤ 50 is not yet asymptotic. CP: J₁ = J₂ at 99.4–100 % of points (Y5).

**E18 (onset vs N, Δβ = 0.1):** τ_c/N = 8.10 (N 50), 7.26 (100), 6.64 (200), 6.37 (300), 6.22 (400);
c + b N^{−1/2}: c = 5.20 ± 0.06 (χ²/dof 0.05); c + b/N: 5.94 ± 0.03 (χ²/dof 5.8). τ_c/N falls with N
(H18b diffusive rejected); no N gives 5, but the N^{−1/2} extrapolation (5.2) is close to the [YY] text
value and the 1/N one (5.9) to MF 5.82 — the data do not decide the large-N limit (numerical observation).
Δβ = 0.05: 9.69 ± 0.51 (N 50), 7.41 ± 0.15 (200), 7.25 ± 0.85 (400; 6 points in the window).

**E37 (Fano):** static β₀ F₁ = 261 ± 38 (N 200), F_tot = 0.79 ± 0.17: the CP flips make species-1 noise
huge (telegraph estimate at N = 100: 77 vs measured ≥ 95 ± 13, ratio 1.2) while the total current is
sub-Poissonian. Under the drive F₁ has **no peak at the onset**: it falls from ≈ 300 (fast drive) through a
sharp minimum F₁ ≈ 15 at τ/N ≈ 1.7 (the stage-15 spread-dip region) to < 10 at τ/N ≈ 8.3 and 0.7–0.9 at
τ/N ≥ 35. Exact N = 6 tilted-generator Fano factors (1.0605, 1.0284, 0.7748) agree with KMC (Y15).

**E20 (stochastic resonance):** τ_K(N) follows a **power law N^{1.88 ± 0.03}** (χ²/dof 1.2), not an
exponential (χ²/dof 30) at β₀ = 0.275; κ ∝ N^{1.00 ± 0.05}. With h₀ = 0.0025 (0.18 h_s, MF spinodal
h_s = 0.0138) the SNR has an **interior maximum in N** (SR present): N* = 58 ± 7 (τ* = 28400) and 105 ± 8
(4τ*), 4.3σ apart, whereas linear two-state theory predicts a τ-independent N* (78 ± 4 for the exponential
fit) or no maximum (power law, SNR ∝ N^{0.12}). A₁ and the phase lag follow the two-state formula within
10–30 % (A₁ low at large N). Linearity A₁(2h₀)/A₁(h₀) = 2.08 ± 0.19 (Y23 pass). Interpretation (hypothesis):
the τ-dependence of N* comes from intra-leg relaxation (d is not Markov, [FP]).

**Changes from the plan:** (1) telegraph thresholds ±0.2 N (the [CR]/stage-14 leg cut), because the |d|
mode at β₀ = 0.275 is near the corner and "half the arm tip" gave irregular values; (2) SNR normalised per
unit frequency (the per-bin ratio grows with segment length); (3) seeds formula corrected (above); (4) EX4 got
an N = 200 static point (Y21 anchor); (5) EX6 not needed (stage-15 SP5 on disk); (6) Y13 synthetic telegraph
lengthened to 800 windows after a 2.0σ first result (tolerance unchanged); (7) EX2's N = 200 τ = 140 runs are
too short for T_w = 10⁶, so Y16 compares the plateau points τ = 1000, 5000 only.

**Caveats:** stage-9 Fano values have ±20–30 % per point; F₁ at fast drive and static N = 100 are lower
bounds (no window plateau, Y17); the D29 onset at Δβ = 0.05, N = 50/400 rests on 6–7 points; flip times depend on
the threshold definition (residence 3.4×10⁴ vs ACF 2.1×10⁴ at N = 200); fast drives slow the flips by ≈ 40 %
(N = 100); stage-9 `rise_onset` mis-handles a 3-point window (unpacks polyfit; only n ≤ 3, never used in
stage 9 results) — guarded here, not edited there.

**Possible extras:** MF throughput along the orbit (Y8); finer τ/N grid at Δβ = 0.05 for N = 50/400;
N = 800 point for E18; SR at a third period to map N*(τ); exact counting statistics for N = 8.
