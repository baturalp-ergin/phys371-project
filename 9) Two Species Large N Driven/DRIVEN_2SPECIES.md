# Two-species TASEP at large N under the periodic drive (stage 9): code, runs and tests

Stage 9 of the project (workplan B9, driven part): the reproduction of [YY] Figs. 3–8.
Read first: the project rules, `BKL_METHOD.md`, `6) Two-Species BKL Monte Carlo/KMC_2SPECIES.md`
(**[K2S]**, especially Part D, the drive), `5) Two-Species TASEP Exact/EXACT_2SPECIES.md`
(**[EX2]**, Part E, Floquet) and `8) Two Species Large N/LARGEN_2SPECIES.md` (**[L2S]**).
Figures, references and pass criteria: the companion file **`DRIVEN_FIGURES.md`** (**[DF]**).
The pulse response ([YY] Figs. 9–12) is stage 10, `10) Two Species Pulse Response/PULSE_2SPECIES.md`
(**[PU]**); its C additions are made **here**, together with those of stage 9 (Part B).

References: **[YY]** Yeşil & Yalabık, PRE 93, 012123 (2016) = `../Article.pdf`;
**[YT]** Yeşil, PhD thesis (Bilkent 2016), Ch. 4.2 (same figures, Figs. 4.11–4.16);
[EFGM-L], [EFGM], [AHR], [EPSZ] as in [L2S]. PDFs are in the parent folder; never copy them.

---

## 0. Scope and code layout

**One C program.** All runs use `6) Two-Species BKL Monte Carlo/tasep2.c`, extended once at the
start of this stage by the three additions of Part B. They are options: a run that does not use
them must produce **bit-identical** output to the stage-8 binary (test D2). That keeps every
result of stages 6–8 valid without reruns. Build with folder 6's `build.bat`; never copy the
source, the binary or the `.o` files into folder 9.

**Python of this stage.** The user's decision: the parts of the stage-8 Python that are identical
in function are **copied verbatim** into the stage-9 files (not imported), so that each stage
folder is self-contained. Rules for the copies (Part G lists exactly what is copied):
- every copied block is wrapped in
  `# BEGIN COPY from "8) Two Species Large N/<file>" v<version>, function <name>; do not edit here`
  … `# END COPY`;
- a copied block is never modified in folder 9. If it needs a change, change it in folder 8
  first (with its own tests), then re-copy;
- test D4 checks byte identity of every copied block against its source.

| File | Content |
|---|---|
| `DRIVEN_2SPECIES.md` | this file |
| `DRIVEN_FIGURES.md` | figures TD3–TD8, physics figures, verification figures [DF] |
| `digitize_yy_driven.py` | **already written and run**: reads [YY] Figs. 3–12 from the vector paths of `../Article.pdf`; writes `Ref Figures/` here (Figs. 3–8) and in folder 10 (Figs. 9–12) |
| `driven.py` | run driver + analysis library (copied blocks + new code, Part F) |
| `test_driven.py` | tests D1–D34 (Part E) |
| `fig_driven.py` | figures of [DF] |
| `Ref Figures/`, `figures/`, `data/` | as in stage 8 |

---

## A. Physics and definitions

Drive ([YY] Eq. 1, the project rules §2): β₁(t) = β₀ − Δβ s(t), β₂(t) = β₀ + Δβ s(t),
s(t) = sgn[sin(2πt/τ)], β₀ = 0.275, all other rates 1. In the first half-period species 1 exits
more slowly (it accumulates). Time origin t = 0 at the switch to s = +1. N = 200 unless stated
([YY] Sec. III: "all figures display results for system size N = 200, except where N
dependence is stated"). Δβ = 0.1 unless stated (Fig. 3 caption, Figs. 4, 7 by the text).

Stroboscopic phase averages ([K2S] D.1): at t_i = iτ/100, i = 0…99, averaged over periods:
⟨n_k⟩_{t_i}, Δ_k²(t_i) = ⟨n_k²⟩_{t_i} − ⟨n_k⟩²_{t_i}, spread Δ̄ = sqrt(Σ_i [Δ₁² + Δ₂²]/100).
**The variance is across periods at a fixed phase** (period-to-period fluctuation), not within
a period.

Hysteresis area ([YY] Sec. III, the project rules §2): A = Σ_{t_i} ⟨n₂⟩_{t_i} Δ⟨n₁⟩_{t_i} over one
lobe of the figure eight, lobes separated at the self-intersection on the diagonal (already in
`tasep2.c`, `[phase_summary]` A1, A2).

**Finding from the digitised reference data (Part D.2): [YY]'s Fig. 8 "A" is twice the lobe
area of the loops of their own Fig. 7.** For τ = 2000, 3000, 4000, 5000 the ratio is 2.01, 2.01,
2.00, 2.00. So [YY] plot the area of **both** lobes (|A₁| + |A₂|), or define A differently from
their text. Compare our data with both readings (test D24); do not change our definition.

Expected limits (tests D17, D18; [YY] does not show them):
- **τ → 0:** the system sees the time-averaged rates β₁ = β₂ = β₀ = 0.275, so Δ̄ → the static
  spread sqrt(Var n₁ + Var n₂) at 0.275. From stage 8 (TL1 panel b, N = 200): **52.03**.
- **τ → ∞:** each half-period relaxes to the static asymmetric state (β₁, β₂) = (0.175, 0.375)
  (or (0.225, 0.325) for Δβ = 0.05) and its CP mirror, so Δ̄ → that static spread. Measure it by
  a static run (family DR7). [YY] Fig. 4 inset reaches ≈ 12 at τ = 10⁴ and is still falling.

---

## B. The three additions to `tasep2.c` (made once, here)

All three go into the folder-6 teaching version **and** the compact copy in `-- Plain Codes/`
(B18 identity must hold). Re-run all of B1–B18 afterwards (test D1).

**B.1 Stroboscopic joint histogram at chosen times** — `--strobe-times t1,t2,…` (times within
the period, 0 ≤ t_j < τ, any values, not only multiples of τ/100). At every period's instant t_j
add the current (n₁, n₂) to histogram j. Output section `[strobe_p]`: j, t_j, n₁, n₂, count,
p, error (blocks of whole periods). Needed for [YY] Fig. 3 (here) and Figs. 9, 12 (stage 10).
Implementation note: the instants are crossed inside the event loop exactly as the existing
stroboscopic points of `--phase-bins` (same code path; reuse it, do not write a second one).

**B.2 Conditioned profiles at the strobe times** — with `--cond` and `--strobe-times`, also
accumulate ρ_{n₁}(i, t_j) = ⟨[τ_i = 1] | n₁, n₁ > n₂⟩ at each instant t_j (instantaneous
configuration, not time-weighted). Section `[strobe_cond]`. Needed for [YY] Figs. 10–11.

**B.3 Piecewise-constant drive schedule** — generalise the drive from the symmetric square wave
to a schedule of K pieces per period: `--schedule tau d1:b1:b2,d2:b1:b2,…` (durations summing to
τ, each with its own β₁, β₂). The square wave is the schedule
`tau (tau/2):(β0−Δβ):(β0+Δβ),(tau/2):(β0+Δβ):(β0−Δβ)`; keep `--drive beta0 dbeta tau` as the
short form that builds exactly this schedule. Needed for the pulse (stage 10):
`--schedule 10000 100:0.535:β0,9900:β0:β0`. Switch handling exactly as [K2S] D (if t + Δt passes
the next switch: no event, t = switch time, change rates, redraw) — exact by memorylessness.

Exact counterpart (folder 5, `tasep2_exact.py`): `floquet_schedule(N, pieces, times)` with
M = Π_k exp(L_k d_k) (Krylov `expm_multiply`, as `floquet`), returning P(c, t_j) at the requested
times. New test **E14** there: for the square-wave schedule it reproduces `floquet()` to ≤ 1e-12.
This re-opens stage 5 only for that function; all E-tests must still pass.

**Regression rule (test D2):** with none of the new options, output is bit-identical to the
stage-8 binary for the same arguments and seed — static and square-wave runs alike. `--drive`
must also be bit-identical to the equivalent `--schedule` (same RNG stream).

---

## C. Runs (all on the PC, folder-6 binary; analysis in the cloud, as stage 8)

Events per unit time ≈ 0.24 N (48 at N = 200); PC ≈ 1.4×10⁷ events/s. Seeds of this stage
start at 900 000. Warm-up: ≥ 20 periods **and** ≥ 5×10⁴ time units (the static flip time at
N = 200, β = 0.275 is ≈ 1.2×10⁴, TK3). Run length per τ point: ≥ 2000 periods **and**
≥ 2×10⁶ time units (≥ 2×10⁶·N/200 for other N). Two seeds per point (inits empty and all1), so
that lobe-ergodicity can be checked (D9) and seed scatter gives an error check (D21).

| Family | [YY] | N | Δβ | τ grid | Options | Cost (est.) |
|---|---|---|---|---|---|---|
| DR1 | Figs. 4, 7, 8 (Δβ = 0.1) | 200 | 0.1 | 20…2000 step 20; 2500…10000 step 500 | `--drive`, `--phase-bins 100`, `--series 20000` | ≈ 1 h |
| DR2 | Figs. 5, 8 (Δβ = 0.05) | 200 | 0.05 | 20…3500 step 20; 4000…10000 step 500 | same | ≈ 1.2 h |
| DR3 | Fig. 6 | 50, 100, 300, 400 (200 = DR1) | 0.1 | τ/N = 0.125…10 step 0.125 | same | ≈ 1.5 h |
| DR4 | Fig. 3 | 200 | 0.1 | τ = 140, 190, 300, 610, 2900 | `--strobe-times 0,τ/4,τ/2,3τ/4`, 2×10⁴ periods | ≈ 15 min |
| DR5 | τ → 0 limit (D17) | 200 | 0.1 | τ = 0.5, 1, 2, 5, 10 | same as DR1 | minutes |
| DR6 | validation at small N (D6–D8, D10–D13) | 6 | 0.1 | τ = 30, 120; pulse schedule | `--strobe-times`, `--cond`, `--schedule` | minutes |
| DR7 | τ → ∞ limit (D18) | 200 | static (0.175, 0.375), (0.225, 0.325) | — | static, 5 seeds, T = 2×10⁷ | ≈ 15 min |
| DR8 | shock speed (PD2 in [DF]) | 200 | 0.1 | τ = 2000, 5000 | `--series` with T/K ≤ 2 time units over ≥ 50 periods | ≈ 15 min |

Points of DR1/DR2 at the [YY] letters (τ = 140, 190, 300, 610, 2900) and the Fig. 7 periods
(500, 1000, 2000, 3000, 4000, 5000) must be on the grid exactly. Estimate the total before
starting; if a family exceeds its estimate by more than 2×, stop and report.

Reuse, never duplicate: DR1 serves Figs. 4, 7 and 8; DR2 serves Figs. 5 and 8; the N = 200 curve of
Fig. 6 is DR1. A rerun overwrites the same file (deterministic names, Part H).

---

## D. Reference data

### D.1 Digitised [YY] figures (vector paths, exact read-out)
`digitize_yy_driven.py` (run once, needs PyMuPDF) wrote to `Ref Figures/`:
`YY_fig3.png … YY_fig8.png` (4× crops) and

| File | Content |
|---|---|
| `YY_fig3_contours_digitized.json` | 20 panels (τ × t), every contour piece in (n₁, n₂); red = time t, green dashed = t + τ/4 |
| `YY_fig4_digitized.csv` | Δ̄(τ), main (τ ≤ 2000, 77 points) and inset (2000…10⁴) |
| `YY_fig5_digitized.csv` | Δ̄(τ) for Δβ = 0.05 and 0.1 |
| `YY_fig6_digitized.csv` | Δ̄/N against τ/N for N = 50, 100, 200, 300, 400 |
| `YY_fig7_digitized.csv` | loops ⟨n₂⟩ against ⟨n₁⟩ in drawing order, τ = 500 … 5000 |
| `YY_fig8_digitized.csv` | A/N² against τ/N for both Δβ, main and inset |

Calibration on the tick marks of each frame (label-to-tick residual ≤ 0.4 % of the axis span).

### D.2 Read-out summary (the numbers tests compare with)

| Quantity | [YY] value (read) |
|---|---|
| Fig. 4 letters | A τ = 140: Δ̄ = 41.6; B 190: 55.1; C 300: 23.2 (global minimum); D 610: 65.0 (global maximum) |
| Fig. 4 first point | τ ≈ 20: Δ̄ ≈ 57 |
| Fig. 5, Δβ = 0.05 | maximum 56.6 at τ ≈ 630; value at τ = 3500: 34.9 |
| Fig. 5, Δβ = 0.1 | identical to Fig. 4 where they overlap (max 65.0 at 610) |
| Fig. 6 minima | at τ/N = 1.50 for N = 200, 300, 400 (Δ̄/N = 0.116, 0.075, 0.059); maxima at τ/N ≈ 3.0 (0.306–0.352) |
| Fig. 7 | loops for τ = 500 … 5000; one lobe (diagonal split): τ = 2000: 523, 3000: 1322, 4000: 2232, 5000: 2507 particles² |
| Fig. 8 | A/N² saturates at 0.1256 (Δβ = 0.1) and ≈ 0.045 at τ/N = 50 (Δβ = 0.05); inset minimum −0.0013 at τ/N ≈ 5.75 (Δβ = 0.1) |
| Fig. 8 vs Fig. 7 | **A(Fig. 8) = 2.00 × one lobe of Fig. 7** at τ = 2000–5000 (Part A) |
| Fig. 3 extents | per panel in the JSON; e.g. τ = 300 (compact, point C): red contours within n₁, n₂ ≈ 22…85 at all four times |

### D.3 Numbers from our own earlier stages
- Static spread at β = 0.275, N = 200 (TL1 panel b, stage 8): sqrt(Var n₁ + Var n₂) = 52.03
  (panel a, 0.285: 42.06; panel c, 0.265: 61.93; panel d, (0.265, 0.285): 19.76).
- Exact Floquet at N = 6, τ = 10, 30, 60, 120, Δβ = 0.1: [EX2] E.4 (B10 reference values).

---

## E. Tests (`test_driven.py`, report `data/test_report_driven.md`)

Pass criteria as [L2S] Part F (3σ; χ² in the 99.73 % interval; Hotelling T² for correlated
sets). "Report" = number in the report and caption, no pass/fail.

### E.1 Code integrity (the C additions)
| # | Test | Pass |
|---|---|---|
| D1 | B1–B18 of [K2S] with the extended code, teaching and compact versions | all as before |
| D2 | **Regression:** same arguments and seed, no new option → output bit-identical to the stage-8 binary: static N = 200 (R1 arguments), square wave N = 6 and N = 200; and `--drive` ≡ equivalent `--schedule` | bit-identical (CPU time excepted) |
| D3 | SHA-256 of `tasep2.c` (new) in every run header; the stage-8 binary kept only in the system temp folder for D2, never in the repository | present |
| D4 | Every `BEGIN COPY … END COPY` block in folder 9 is byte-identical to its source function in folder 8 | identical |
| D5 | New options change nothing else: N = 100, same seed, with/without `--strobe-times`, `--cond` | all pre-existing sections bit-identical |

### E.2 Exact checks at N = 6 (family DR6)
| # | Test | Pass |
|---|---|---|
| D6 | `[strobe_p]` at t = 0, τ/4, τ/2, 3τ/4 against the exact Floquet P(n₁, n₂, t_j) (marginal of P(c, t_j)), τ = 30, 120 | χ² per histogram |
| D7 | Identity: strobe means at t_j = iτ/100 equal `[phase]` ⟨n_k⟩(t_i) of the same run | round-off (same instants, same samples) |
| D8 | B10 rerun with the new binary | as B10 |
| D10 | Pulse schedule (β₁ = 0.535 for 100 of τ = 10⁴ is too slow at N = 6; use τ = 120, 10:0.535:0.275, 110:0.275:0.275) against `floquet_schedule` at 6 times | χ² |
| D11 | Pulse with β₁,pulse = β₀ equals the static run statistically | T² on p(n₁, n₂) |
| D12 | `[strobe_cond]` sum rule Σ_i ρ_{n₁}(i, t_j) = n₁ | relative 1e-12 |
| D13 | `floquet_schedule` = `floquet` for the square wave (E14 in folder 5) | ≤ 1e-12 |

### E.3 Internal consistency at N = 200 (families DR1–DR5)
| # | Test | Pass |
|---|---|---|
| D9 | CP identity under drive (B11): ⟨n₁⟩(t + τ/2) = ⟨n₂⟩(t) at every τ point | χ² per τ; a failing τ is flagged as non-ergodic (one lobe sampled), reported with its run length, never silently dropped |
| D14 | Lobe areas equal and opposite, A₁ = −A₂ | 3σ per τ |
| D15 | Diagonal crossings half a period apart | within one phase bin |
| D16 | Δ̄ recomputed from the per-period series equals `[phase_summary]` spread | round-off |
| D17 | **τ → 0:** Δ̄(τ = 0.5 … 10) approaches the static 52.03 (D.3) | report the approach; Δ̄(0.5) within 3σ of 52.03 (combined errors) |
| D18 | **τ → ∞:** Δ̄(τ = 10⁴) against the static spread of family DR7 | report the remaining difference and whether it shrinks between τ = 5000 and 10⁴ |
| D19 | Warm-up doubling at τ = 610 and 2900 | changes < 2σ |
| D20 | Run-length doubling at τ = 300 and 610 | changes < 2σ |
| D21 | Error honesty: seed scatter against block errors at τ = 140, 300, 610, 2900 | χ² |
| D22 | Init independence at τ = 2900 (empty, all1, all2) | T² on ⟨n₁⟩(t_i) |

### E.4 Against [YY] (digitised data, Part D)
| # | Test | Pass |
|---|---|---|
| D23 | Fig. 4: positions of the letters A–D as extrema of our Δ̄(τ) (parabola through the 5 points around each extremum, error by bootstrap) and their values | position within ± 20 (their grid ≈ 10–20) and value within 5 %; otherwise report |
| D24 | Fig. 8: our A/N² against theirs with A read as **one lobe** and as **both lobes** (Part A) | report both rms; state which matches |
| D25 | Fig. 5: extrema positions independent of Δβ ([YY] claim) | report the shifts with errors |
| D26 | Fig. 6: collapse of Δ̄/N against τ/N; positions of the minimum (τ/N ≈ 1.5) and maximum (≈ 3.0) for each N | report; compare with D.2 |
| D27 | Fig. 7: loops against the digitised loops, distance per phase point | rms distance ≤ 3 particles, else report |
| D28 | Fig. 3: per panel the number of components and the extents of the outer and inner region against the JSON (contour levels of [YY] are not stated: use 75 % / 25 % as Fig. 1 and say so) | topology equal; extents within ± 15 particles, else report |
| D29 | Hysteresis onset τ/N ≈ 5 and speed N/τ ≈ 0.2 ([YY]); our onset defined as the τ/N where A/N² first exceeds 0.01 | report |
| D30 | Shock speed measured directly (DR8, [DF] PD2) against 0.2 | report |

**Corrections (2026-11-30, user), after STOP 3.**
- **D9:** tested by Hotelling T² on the block values of d(t) = ⟨n₁⟩(t + τ/2) − ⟨n₂⟩(t) in 10 phase
  groups (the 20 blocks of both seeds, p = 10 < B = 40): the 100 phase points are strongly
  correlated, so a χ² over them is not χ²(100).
- **D14:** the per-seed excess (8 of 318 beyond 3σ against ≈ 0.9 expected) came from block errors
  that are too small at short τ (correlated periods). The period-to-period autocorrelation of
  A₁ + A₂ (signed area of the whole loop per block) is measured on reruns of the same trajectories
  with up to 400 blocks (family D14A); D14 then uses blocks ≥ 10 τ_int and the jackknife of the sum
  A₁ + A₂ (covariance included), per seed. No pooling as a substitute; failing τ are reported.
- **D15:** tested only on loops whose amplitude max|⟨n₁⟩ − ⟨n₂⟩| exceeds 5σ: the crossing phase is
  undefined when the loop is smaller than its noise. The criterion is fixed by signal-to-noise, not
  by the outcome; the excluded τ are listed in the report.
- **D23:** the value at each letter is also reported raw (our point at the letter's τ, no parabola).
- **D29:** the onset is also defined as the zero of a straight line fitted to the initial rise of
  A/N², using the points with 0.002 ≤ A/N² ≤ 0.01 (window fixed in advance), applied identically to
  ours and to the digitised [YY] curve; both onsets are compared with the text's τ/N ≈ 5.

**Corrections (2026-12-01, user), after the stage-9 commit.** They supersede the D14 and D15
items of the 2026-11-30 block above and the D14/D15 rows of the E.3 table.
- **D15, diagnosis.** The earlier explanation of the failing loops (four diagonal crossings per
  loop, so pairs of crossings that are not half a period apart) was **wrong**: every loop above
  the 5σ cut has exactly two crossings. The mirror pairs (c, ≈ 98 − c) come from a constant
  per-seed offset ε_s = period mean of d(t) = ⟨n₁⟩(t) − ⟨n₂⟩(t): an offset moves the two zeros of
  d(t) symmetrically about the extremum instead of shifting them together, so they are no longer
  τ/2 apart although the loop shape obeys CP.
- **D15a (per seed):** the crossings of d(t) − ε_s must be τ/2 apart, tolerance max(2 phase bins,
  3σ of the crossing time) as before; all crossings, even number, greedy pairing; loops with
  amplitude ≤ 5σ excluded and listed (unchanged).
- **D15b (ensemble):** within each run family and τ, the offsets ε_s must be consistent with zero
  across the seeds: χ² of ε_s / σ(ε_s) (σ from the block values) with dof = number of seeds, inside
  the two-sided 99.73 % interval.
- **D14:** the χ² window on the per-seed z is kept; the fixed 4σ point rule is replaced by a
  multiple-testing (Šidák) threshold at 1 % family-wise: |z|max ≤ z*, with
  2[1 − Φ(z*)] · N_loops = 0.01. The many-block reruns (family D14A) use their own τ_int for the
  block length. The outlier τ = 120, seed 900010 (DR1, z = −5.4 with its own τ_int) was rerun
  with 3× the periods (that seed only, DR1 file and D14A file; `driven.SEED_FACTOR`).

**Result (2026-12-02), D23 letter A.** Letter A is at τ = 140.7 ± 1.9 with Δ̄ = 45.12 ± 0.95,
+8.5 % against [YY] (41.6), outside the 5 % target; letters B–D are within 5 % (−0.6 %, −4.5 %,
−0.8 %). Before the τ = 120 correction (DR1 seed 900010 rerun with 3× periods: Δ̄(120) =
47.02 ± 1.94 → 49.20 ± 0.24) it was +6.7 % (τ = 139.8 ± 1.9, Δ̄ = 44.37 ± 1.06); the corrected
point moved the extremum of the parabola through the 5 points around A. The raw value at τ = 140
is 43.05 ± 1.27 (+3.5 %). Classified as a measured discrepancy, not a code error.

**Result (2026-12-02), D15b: resolved by more seeds.** Two τ failed the per-τ χ² with 2 seeds.
Follow-up (user, 2026-12-02): 4 new seeds each (same family and settings, inits alternating empty /
all1; `driven.EXTRA_SEEDS`), then D15b on all 6 seeds pooled. No figure was redrawn.

| family | τ | seed | ε_s ± σ |
|---|---|---|---|
| DR2 (Δβ = 0.05) | 2380 | 901240 / 901241 (before) | −6.14 ± 1.68 / +1.54 ± 2.73 |
| | | 901740 / 901741 / 901742 / 901743 (new) | −1.42 ± 2.18 / +0.63 ± 2.76 / +2.60 ± 1.48 / +1.30 ± 2.91 |
| DR1 (Δβ = 0.1) | 540 | 900054 / 900055 (before) | +0.11 ± 13.57 / −0.24 ± 16.00 |
| | | 900554 / 900555 / 900556 / 900557 (new) | +20.53 ± 12.82 / +20.11 ± 10.47 / +13.43 ± 13.71 / −9.58 ± 11.12 |

χ² of ε_s/σ: DR2 τ = 2380: 13.7/2 (upper tail) before → 17.5/6 after; DR1 τ = 540: 0.0/2 (lower
tail) before → 8.0/6 after; both inside the 99.73 % interval, so D15b passes for all τ (DR1 119/119,
DR2 190/190). The two failures were finite statistics with 2 seeds: one seed with a large offset at
τ = 2380, and two offsets near zero by chance at τ = 540, where the block errors are large (slow
switching). The TD points at these τ change slightly with 6 seeds (not redrawn): DR1 τ = 540,
Δ̄ = 64.03 ± 0.91 → 61.87 ± 0.90, A = 4.09 ± 0.79 → 3.68 ± 0.85; DR2 τ = 2380,
Δ̄ = 36.63 ± 0.57 → 36.49 ± 0.30, A = 97.85 ± 6.09 → 95.37 ± 3.60.

### E.5 Bookkeeping
| # | Test | Pass |
|---|---|---|
| D31 | Headers complete ([L2S] L42 + drive schedule, strobe times) | present |
| D32 | Captions regenerated from data, no hand-typed numbers | identical |
| D33 | **No duplicates:** no C source, binary or `.o` in folder 9; no `_v2`, `_new`, `(1)`, `copy`, `final` names; one PNG per figure name; the only duplicated code is the marked COPY blocks (D4) | none |
| D34 | Plain codes: `-- Plain Codes/fig_2species.py` redraws TD4, TD6, TD8 (the slide figures) identically | identical |

**Known, accepted difference (2026-12-02), D34.** TE/TK/TC/TL PNGs rendered on the PC differ from the committed renders only in fonts and environment; the committed versions are authoritative. The TK3 input is not on disk, so TK3 cannot be re-rendered. Do not re-render or overwrite any of these PNGs.

**Sensitivity demonstrations** (scratch copies in the system temp folder, never in the repository):
(1) strobe at t + τ/2 instead of t → D6 must fail; (2) swap β₁/β₂ in one schedule piece → D10 must
fail; (3) one-lobe area doubled → D14 must fail.

---

## F. Analysis (`driven.py`)

New functions (beyond the copies of Part G): reader for `[phase]`, `[phase_summary]`,
`[strobe_p]`, `[strobe_cond]`; Δ̄(τ) table with errors (jackknife over blocks of periods, and
seed scatter); extremum locator (parabola through 5 points, bootstrap); loop and lobe areas
(re-using the `tasep2` A1, A2 and checking them, D14–D15); τ/N scaling table; Fig. 3 HPD
regions per panel (copied `hpd_region`, `components`); shock speed: n₁(t) from `--series`,
mapped to the shock position with the stage-8 relation x_s(n₁) (TL2 data, read in place), speed
= slope of x_s(t) during the crossing between the two states.

---

## G. Copied verbatim from stage 8 (the user's decision)

Copy these, unchanged, with the BEGIN/END COPY markers (Part 0). Everything else is new.

| Into | From | Functions / constants |
|---|---|---|
| `driven.py` | `8) …/largeN.py` v1.3 | `fmt`, `Run`, `sha256`, `run_args_line`, `is_current`, `build_line`, `NO_RUN`, `run_one`, `execute`, `seeds`, `inits`, `read_output`, `table`, `quantity`, `stat`, `hval`, `p_matrix`, `profile`, `profile_blocks`, `series`, `pool`, `pooled_scalar`, `pooled_p`, `pooled_profile`, `hpd_region`, `components`, `cond_profiles`, `p_plus` |
| `test_driven.py` | `8) …/test_largeN.py` | `report`, `check_z`, `chi2_verdict`, `zmax_t`, `hotelling`, `t2_report`, `write_report`, `git_index`, `blob_sha1`, `REQUIRED_HEADER` (then extended in a new constant, not edited), `BAD_NAME` |
| `fig_driven.py` | `8) …/fig_largeN.py` v1.1 | `PRES_RC`, `plt_setup`, `outline`, `square_axes`, `letter`, `letter_above`, `csv_header`, `hpd`, `mpl_color` |

Paths that differ (`HERE`, `DATA`, run families, seeds) are new code, not edits of copies.
If a copied function needs a parameter it does not have, write a new wrapper around it.

**Correction (2026-11-30, user), Part G.** `csv_header` is dropped from the `fig_driven.py` list:
its fields are those of static runs (T per seed, t_warm) and do not fit the drive products.
`fig_driven.py` writes its products with a new `product_header`: product name, N, all rates and
the drive schedule (β₀, Δβ, τ or the `--schedule` string), periods and warm-up periods per seed,
seeds and inits, strobe times where used, the pooled run files, and the `driven.py` /
`fig_driven.py` versions. The other eight blocks are copied as listed (test D4).
Also (2026-11-30, user): the stage-8 `run_one` and `write_report` were made stage-neutral in
folder 8 (driver name from `__file__`, `REPORT_TITLE` / `ROW_PREFIX` constants), output
byte-identical, before being copied; `inits` is not used here (`inits_dr` gives empty, all1).

---

## H. Output, Git, AI log

Names: `data/<family>_N<N>_db<dbeta>_tau<tau>_s<seed>[_<init>].csv`. Pooled products:
`data/TD4_spread_N200_db0.1.csv`, `data/TD5_spread_N200.csv`, `data/TD6_spread_scaled.csv`,
`data/TD7_loops_N200.csv`, `data/TD8_area_N200.csv`, `data/TD3_strobe_p_N200.csv`.
Captions: `data/fig_summary_driven.txt`. Tracked (force-added): the test report, the captions
and the pooled products above; raw run files stay untracked.
`git add -- "<path>"` always; commit only after the user approves; the project rules only on request.
Txt copies per the project rules §5: `test_driven.py`, `fig_driven.py` and the compact `tasep2.c`
in `-- Plain Codes/txt/`. One AI_LOG line per session.

**Correction (2026-11-30, user).** The earlier text also asked for txt copies of `driven.py` and
of the teaching `tasep2.c`; the project rules §5 covers only the codes of `-- Plain Codes/` and the
test and figure scripts of each stage, so those two get no txt copy.

---

## I. Order of work, with stops

1. C additions B.1–B.3 in both versions; exact `floquet_schedule` + E14 (folder 5).
   Family DR6; tests D1–D3, D5–D8, D10–D13 on the PC/cloud. **STOP 1**: report, no long runs before approval.
2. Copy the Part G blocks; test D4. Families DR5, DR7 (cheap limits). **STOP 2.**
3. Families DR1, DR2, DR4 → TD3, TD4, TD5, TD7, TD8; tests D9, D14–D16, D19–D25, D27–D29.
   **STOP 3**: show the figures.
4. Families DR3, DR8 → TD6, PD2; tests D26, D30. Captions, full test run. **STOP 4** for the commit.
