# Two-species TASEP: appendix checks and models — second RNG, BKL vs naive (driven), Langmuir kinetics + drive, motor transport δ < 1 (stage 22)

Status: **step 1 done (code written; smoke-tested on Linux at 1 % run length), KMC not run.** Written 2026-12-18; step-1 changes in §G. Extension list items **24, 25, 27, 30** (`01_PROJECT_OVERVIEW.md`).
**Ultra-quick, appendix-only** (Batur 17 Dec 15:11): N = 50, 2 seeds, 8 τ/N points; errors still required (blocks × seeds),
every test passed / failed / not tested. **Lean mode:** runs straight through with no STOPs; it stops only if a core
validation test (Z1–Z7) fails, then reports with a proposed fix. Starts the moment stage 21 ends (Batur 18 Dec 09:48),
one family at a time, ≤ 14 workers, **normal priority**. Budget ≈ 20 min total (≈ 6 min compute).

**Read first:** the project rules; `6) …/KMC_2SPECIES.md` (**[K2]**: options, B8 exact point, B15 naive static check, `BKL_METHOD.md` §9);
`5) …/EXACT_2SPECIES.md` (**[EX2]**: solver with δ, Floquet, `lobe_areas`); `18) …/ERRBUDGET_2SPECIES.md` (**[EB]**: D29 onset
rule, N = 50 onset 8.09); `11) …/MEANFIELD_2SPECIES.md` (**[MF]**); stage 21 spec §N10 (swap rate δ ≠ 1, overlap with item 30).

**Model per step:** step 1 (new code: `rng_alt.c`, `tasep2_lk.c`, `exact_lk.py`, `appendix.py`, tests Z1–Z7, timing of one task
per family) **Opus, medium**; step 2 (families B0, RA, NV, LK, MT) **Sonnet, medium**; step 3 (analysis, figures, report)
**Sonnet, medium**; commit **Sonnet, low**.

**Throughput plan:** 3×10⁶ events/s per worker, ≈ 0.18·N events per time unit at β ≈ 0.275. Pool workers set
`OMP_NUM_THREADS=1` (MKL, OPENBLAS) before NumPy. `tasep2.c` v1.2 source **unchanged**; folders 5, 6, 11, 18, 21 read-only.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `APPENDIX_2SPECIES.md` | this spec (figures in §F) |
| `rng_alt.c` | item 24: drop-in replacement for `mt19937ar_lib.c` exporting `init_genrand`, `genrand_res53` from **xoshiro256\*\*** (Blackman–Vigna 2018, public domain), state seeded by splitmix64(seed); res53 = (x >> 11)·2⁻⁵³ |
| `build.bat` | `tasep2_alt.exe` = folder-6 `tasep2.c` (by relative path) linked with `rng_alt.c`; `tasep2_lk.exe`; flags as the project rules §3 |
| `tasep2_lk.c` | item 27: compact BKL for the bridge model + Langmuir kinetics (below), square-wave drive, stroboscopic phase points t_i = iτ/100, block errors; uses `../Mersenne Twister/mt19937ar_lib.c` |
| `exact_lk.py` | exact generator (3^N states) with δ, ω_A, ω_D for N ≤ 6; static P and Floquet P(t_i) via `expm` |
| `appendix.py` | run drivers (families §D), readers, Δ̄ and lobe areas (`5) …/tasep2_exact.lobe_areas` by relative import), D29 onset, z-score comparisons |
| `test_appendix.py` | tests Z1–Z20 → `data/test_report_appendix.md` |
| `fig_appendix.py` | figures AP1–AP3 → `data/fig_summary_appendix.txt` |

Drive: β₁ = β₀ − Δβ s(t), β₂ = β₀ + Δβ s(t); β₀ = 0.275, **Δβ = 0.1 only**, α = γ = 1, δ = 1 unless stated.
τ/N grid (8): {0.5, 1.5, 3, 5, 7, 10, 15, 30}. Driven run: P = 4×10⁶/τ measured periods (rounded to a multiple of
B = 20 blocks, ≥ 200), W = max(20, 2×10⁵/τ) warm periods, `--init empty`. Error = combined over 2 seeds × 20 blocks
(seed spread checked against block error; report the larger).

---

## A. Physics and predictions (written before any run)

### A.1 Item 24 — second random-number generator
If the KMC results depend only on the model, an independent, well-tested generator (xoshiro256\*\*, different
algorithm family from MT19937) must give the same expectation values. Linking the **unchanged** `tasep2.c` with a
different RNG isolates the generator as the only change.
- **H24:** all observables (J₁, J₂, ⟨n₁⟩, Δ̄, one-lobe area A) agree within 3σ; the z-score distribution over the
  8 τ/N × observables has mean 0 ± 0.35 and variance compatible with 1 (χ²/dof test).
Caveat: this detects gross RNG defects only; MT19937 is already validated by its reference output (B1/K1).

### A.2 Item 25 — BKL vs naive (rejection) under driving
Stage 6 B15 compared the two only for the static model. Under driving the naive method uses the uniformisation
bound R_max = (N + 3)·r_max with rejection; the switch rule (no event at the switch, the project rules §3) must still
hold, since uniformised Poisson clocks are memoryless. Same Markov process ⇒ same statistics, different cost.
- **H25a:** naive and BKL agree within 3σ for all driven observables (8 τ/N).
- **H25b:** cost ratio CPU_naive/CPU_BKL ≈ (N + 3)·r_max / ⟨R⟩ × (cost per attempt / cost per BKL event) — predicted
  ≈ 3–8 at N = 50; measured and reported with the rejection fraction (expected ≈ 1 − ⟨R⟩/R_max ≈ 0.8).

### A.3 Item 27 — Langmuir kinetics (LK) + periodic drive
Model: in the bulk (all N sites) an empty site becomes species s at rate ω_A (s = 1, 2 each), an s particle detaches
at rate ω_D; mesoscopic scaling ω_A,D = Ω_A,D/N (Parmeggiani–Franosch–Frey 2003) so LK competes with boundaries.
Choice: **ω_A = ω_D/2** ⇒ single-site isotherm ρ₁ = ρ₂ = ω_A/(ω_D + 2ω_A) = 1/4, total 1/2: species-symmetric and at
the particle–hole point, so LK adds no bias. Ω ≡ Ω_D ∈ {0, 0.1, 0.3, 1}.
MF (x ∈ [0, 1], δ = 1): ∂_t ρ₁ + N⁻¹∂_x[ρ₁(1 − ρ₁)] = N⁻¹[Ω_A(1 − ρ₁ − ρ₂) − Ω_D ρ₁] (species 2 mirrored).
LK relaxes the density towards 1/4 per species on the time N/Ω, an extra channel next to shock motion (time N/v,
v ≈ 0.29).
- **H27a:** at fixed τ/N the one-lobe area A falls monotonically with Ω.
- **H27b (estimate, order of magnitude):** onset τ_c(Ω)/τ_c(0) ≈ v/(v + Ω) — memory is lost by whichever channel
  is faster. Tested only as a trend (8 τ points at N = 50).
- **H27c:** static profiles (no drive) show a localised domain wall away from the ends for Ω ≳ 0.3 (PFF picture).

### A.4 Item 30 — motor transport, swap rate δ < 1
Bidirectional motors on one track pass each other slowly: δ < 1. MF current J₁ = ρ₁(1 − ρ₁ − ρ₂) + δρ₁ρ₂ =
ρ₁[1 − ρ₁ − (1 − δ)ρ₂]: the other species becomes a partial obstacle.
- **H30a:** static J_tot(δ) increases monotonically with δ; exact N = 6 and KMC N = 6 agree; N = 50 KMC follows the trend.
- **H30c (added after the step-1 smoke test, a numerical observation to confirm):** for δ ≲ 0.5 the bridge jams
  (ρ₁ ≈ ρ₂ ≈ ½ in the bulk) and J₁ = δρ₁ρ₂ ≈ δ/4, bulk-limited; the boundary-limited current (≈ 0.15 at β₀) takes over
  near δ_c ≈ 0.6. In the jam the drive cannot move a shock, so no hysteresis loop is expected (δ = 0.3 driven = control).
- **H30b:** slower passing slows the boundary-driven shock ⇒ onset τ_c/N increases as δ decreases.
**Overlap with stage 21 N10:** runs are not reused (stage 21 file names unknown when this was coded; MT costs ≈ 1 min);
item 30 adds the motor framing, the jam check and the exact J(δ) test.

---

## B. Method

**B.1 RNG (24).** `tasep2_alt.exe` = same source, other RNG object. Python reimplementation of xoshiro256\*\* +
splitmix64 for cross-check (Z1). The CSV header still says "init_genrand"; `appendix.py` appends `# rng = xoshiro256**`
to every alt output (documented, source unchanged).
**B.2 Naive (25).** `tasep2.exe --method naive`, same command otherwise; record attempts, rejections, CPU time.
**B.3 LK (27).** `tasep2_lk.c`: BKL classes = folder-6 bond classes (hop1, hop2, swap) + three site classes (empty,
species 1, species 2) kept in O(1) swap-remove index lists; boundary terms as tasep2; same switch rule; outputs
stroboscopic ⟨n₁⟩(t_i), ⟨n₂⟩(t_i), exit currents, block errors, header as the project rules §3. Static mode prints the profile
(10 blocks).
**B.4 Motor (30).** `tasep2.exe` with positional δ.
**B.5 Analysis.** Δ̄, one-lobe area A (the project rules §2), D29 onset (linear interpolation of the A-sign criterion as [EB]);
onset error by bootstrap of the 8 points within their errors. **Onset estimator (changed in step 1):** stage 18
`abs0.005` — first crossing of A/N² through 0.005 above the area minimum (the 4-point D29 window does not fit an
8-point grid); nan = A/N² never reaches 0.005. z = (x_a − x_b)/√(σ_a² + σ_b²).

---

## C. Tests (→ `data/test_report_appendix.md`)

| ID | Test | Expected | Type |
|---|---|---|---|
| Z1 | `rng_alt.c` first 10⁴ outputs vs Python xoshiro256\*\* (seeds 1, 2) | bit-identical | exact |
| Z2 | alt RNG: mean, variance, lag-1 correlation of 10⁶ u; χ² of 100 bins | 1/2, 1/12, 0 within 4σ; p > 10⁻³ | conv |
| Z3 | `exact_lk.py` with ω = 0 vs `tasep2_exact.py` (N = 4, static and Floquet τ = 30) | 1e-10 | exact |
| Z4 | `exact_lk.py`: hops off (α = β = γ = δ = 0) ⇒ site densities 1/4, 1/4 | 1e-12 | exact |
| Z5 | `tasep2_lk` vs `exact_lk` N = 4, Ω = 1 (ω = 0.25): static J₁, ⟨n₁⟩; driven τ = 30 ⟨n₁⟩(t_i) by χ²/dof | 3σ; χ²/dof < 2 | xcheck |
| Z6 | `tasep2_lk` Ω = 0 vs `tasep2` (B0) N = 50 at 8 τ/N: Δ̄, A | within 3σ | xcheck |
| Z7 | naive driven N = 6, τ = 30 vs exact Floquet ⟨n₁⟩(t_i) | χ²/dof < 2 | exact |
| Z8 | alt RNG static N = 6 vs exact J₁ ([K2] working point) | within 3σ | exact |
| Z9 | H24: alt vs MT, N = 50, 8 τ/N, (J₁, ⟨n₁⟩, Δ̄, A): mean z, χ²/dof | \|mean z\| < 0.35; χ²/dof < 1.6 (32 dof) | xcheck |
| Z10 | H25a: naive vs BKL, same as Z9 | same | xcheck |
| Z11 | H25b: CPU ratio and rejection fraction | report (predicted 3–8; ≈ 0.8) | report |
| Z12 | B0 abs0.005 onset (N = 50) vs [EB] abs0.005 = 9.95 ± 0.03 | within ± 1.0 (coarse grid) | xcheck |
| Z13 | LK symmetry: ⟨n₁ − n₂⟩ period mean = 0 at every Ω, τ | within 3σ | symmetry |
| Z14 | H27a monotonic A(Ω) at τ/N ∈ {3, 5, 7} | report | report |
| Z15 | H27b onset ratio vs v/(v + Ω) | report | report |
| Z16 | H27c static profiles | report | report |
| Z17 | exact J(δ) N = 6 vs KMC N = 6 at δ = 0.1, 0.5 | within 3σ | exact |
| Z18 | H30a monotonic J_tot(δ) (exact N = 4, 6; KMC N = 50); H30c J₁/(δ/4) | report | report |
| Z19 | H30b onset vs δ (incl. reused stage 21 data, if any) | report | report |
| Z20 | CP symmetry ⟨n₁ − n₂⟩ = 0 for δ < 1 runs | within 3σ | symmetry |

Failed core test (Z1–Z7) → stop and report with a proposed fix; others: continue and report.

---

## D. Runs and run time (14 workers, normal priority)

N = 50 driven run: ≈ 0.18·50·(4×10⁶ + warm) ≈ 3.8×10⁷ events ≈ 13 s.

| family | item | runs | est. CPU | longest task | est. wall |
|---|---|---|---|---|---|
| exact | 27, 30, tests | N ≤ 6 generators | < 1 min | — | < 1 min |
| B0 baseline (MT, BKL) | 24, 25, 27, 30 | 8 τ × 2 seeds = 16 (+ 2 static N = 6) | ≈ 4 min | 13 s | ≈ 20 s |
| RA alt RNG | 24 | 16 + 2 static N = 6 | ≈ 4 min | 13 s | ≈ 20 s |
| NV naive | 25 | 16 + 2 (N = 6, τ = 30) | ≈ 16 min (≈ 5× BKL, to be timed) | ≈ 70 s | ≈ 1.5 min |
| LK | 27 | 3 Ω × 16 + Ω = 0 (Z6) 16 + 4 static + 2 (Z5) = 70 | ≈ 17 min | 15 s | ≈ 1.5 min |
| MT motor | 30 | δ ∈ {0.3, 0.7} × 16 = 32 + static δ ∈ {0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1} × 2 = 14 + 4 (N = 6) | ≈ 10 min | 13 s | ≈ 1 min |
| total | | 190 KMC + exact | ≈ 50 min CPU | | **≈ 6 min compute; ≈ 20 min with build, tests, figures** |

Time the longest task of each family first (naive at τ/N = 30). If the naive ratio is > 15×, halve its P (report it).
Measured on Linux (step 1): 1.1×10⁷ events/s, naive 4.4× BKL, LK 2× tasep2 per event, so the estimates above are
conservative. Raw runs not tracked by Git.

---

## E. Reference values

| Quantity | Value | Source |
|---|---|---|
| D29 onset τ_c/N, N = 50, Δβ 0.1 | 8.09 (8.10 [EXD]) | [EB] |
| static exact J₁ etc. at δ = 0.6 point | B8 values | [K2] |
| static flip time | ≈ 1.5×10³ at N = 50 (from 5.6×10³ at N = 100, ∝ N^1.88) | [PB], [EXD] |
| steady shock speed (Δβ 0.1) | 0.29–0.298 (method-dependent 0.23–0.29) | stages 9, 18 |
| Langmuir isotherm | ρ_s = ω_A/(ω_D + 2ω_A) = 1/4 | this spec A.3 |
| LK domain-wall localisation | Parmeggiani, Franosch, Frey, PRL 90, 086601 (2003) | literature |
| bridge model with δ | Evans, Foster, Godrèche, Mukamel, PRL 74, 208 (1995) | literature |
| xoshiro256\*\* | Blackman & Vigna, ACM TOMS 47, 36 (2021) | literature |

---

## F. Figures (appendix only; PNG 300 dpi, bands not bars, captions from `data/fig_summary_appendix.txt`)

**AP1** Δ̄ and A vs τ/N for MT-BKL, xoshiro-BKL, MT-naive (N = 50, Δβ 0.1); second panel z-scores vs τ/N (band ±2).
**AP2** A vs τ/N for Ω ∈ {0, 0.1, 0.3, 1}; second panel static profiles ρ₁(x), ρ₂(x) for the same Ω.
**AP3** static J₁(δ) (exact N = 4, 6 lines; KMC N = 6, 50 points with bands; jam line δ/4); second panel A vs τ/N for δ ∈ {0.3, 0.7, 1}.

---

## G. Changes, caveats, possible extras

**Choices made:** (1) Item 24 swaps the RNG at link time, so `tasep2.c` is not edited (stage 20/21 use it); header
"init_genrand" line is corrected by an appended `# rng` line. (2) Item 27 needs bulk attach/detach, which `tasep2.c`
lacks: a compact new `tasep2_lk.c` instead of editing folder 6; validated by exact N = 4 (Z5) and against `tasep2` at
Ω = 0 (Z6). (3) LK at ω_A = ω_D/2 (neutral isotherm 1/4 + 1/4); mesoscopic scaling Ω/N. (4) Item 30 reuses stage 21
N10 data where it overlaps. (5) Δβ = 0.1 only; errors from 20 blocks × 2 seeds.
**Caveats:** (1) 8 τ points at N = 50: onsets are coarse (expect ±0.5–1 in τ/N); trends only, no scaling claims.
(2) N = 50 is far from the large-N limit (onset 8.09 vs limit 5.3–6.0). (3) Item 24 detects only gross RNG
defects. (4) Compact "-- Plain Codes" versions of `rng_alt.c`, `tasep2_lk.c` are not planned for an appendix stage
(the project rules §5 rule needs Batur's OK to skip; txt copies of test and figure scripts are still made).
**Step-1 changes (coordinator-approved lean mode, documented here):** (a) driven δ = {0.3, 0.7} instead of {0.1, 0.3}
(smoke test: δ ≤ 0.5 is jammed, so both old values would show no loop); static grid + 0.3, 0.7. (b) Onset estimator
abs0.005 instead of D29 (B.5); Z12 reference 9.95, tolerance ± 1.0. (c) Z2 uses 10⁶ numbers. (d) No stage-21 reuse.
(e) Plain Codes versions skipped (Batur OK via coordinator, 18 Dec). (f) Smoke test (1 % length, Linux): Z1–Z5, Z7 (full
length), Z8–Z10, Z17 pass; Z13 failed at 1 % length (blocks shorter than the flip time), to be re-checked at full length.
**Extra caveats:** a fixed-level onset mixes loop size and onset: when LK shrinks the loop, the 0.005 level is reached
later or never, so Z15 is read together with A(τ/N) (Z14). Z5/Z7 use mean z² over 100 correlated phase points
(tolerance 2 is approximate).
**Possible extras:** LK at N = 100, 200 for an onset trend in N; asymmetric isotherm (ω_A ≠ ω_D/2) that biases total
density; MF LK onset from `11) …/meanfield.py` with source terms; δ < 1 combined with LK (motors with binding).
