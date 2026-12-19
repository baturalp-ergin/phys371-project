# Two-species TASEP: drive protocols A — other β₀, sine drive, dynamical phase diagram, FDT ratio (stage 15, part 2)

Status: **step 1 done (STOP 1), production runs not started.** Written 2026-12-17; step 1 = tools, tests P1–P5, MF prediction table, timing. Part 1 of stage 15
(E13, shock speed against Δβ) is `AMPLITUDE_2SPECIES.md` (run, results in its §7). Extension numbers
follow the project plan: **E9** other β₀ (other points of the phase diagram), **E10** sinusoidal drive
and FFT, **E34** dynamical phase diagram in (τ/N, Δβ), **E41** FDT-violation ratio.

**Read first:** the project rules; `9) …/DRIVEN_2SPECIES.md` (**[DS]**: families DR1/DR8, spread, one-lobe
area D29, onset τ/N ≈ 6.4–6.6 (Δβ = 0.1), 7.4 (0.05)); `11) …/MEANFIELD_2SPECIES.md` (**[MF]**:
periodic orbits, τ_c/N = 5.823 abrupt (0.1), 35.1 continuous (0.05), β_HL = 0.32896, pitchfork 1/3);
`12) …/FOKKERPLANCK_2SPECIES.md` (**[FP]**, d = n₁ − n₂ not Markov); `6) …/KMC_2SPECIES.md`
(`--schedule`, `--series`, `--phase-bins`); `AMPLITUDE_2SPECIES.md` (locator warning: x̂ jumps at Δβ ≥ 0.15).

**Model per step:** step 1 (exploration, tools, tests) **Sonnet, medium**; step 2 (E9 + E34 runs and
analysis) **Sonnet, medium**; step 3 (E10 + E41, interpretation) **Opus, medium** (the FDT definition
and the linear-response checks need care); commit step Sonnet, low.

**Quick mode (Batur, 2026-12-17):** N = 100, 4 seeds (stage 9: 2, stage 13: 4), ≈ 15 τ points instead of 25, MF/FP exploration before KMC, figures
publication-quality. Full-precision numbers for the core results stay as in stages 9/13.
**Run-time rule:** no family above ≈ 1 h; time one task first. Throughput measured in stage 13:
6.6×10⁶ events per CPU second; events per time unit ∝ N, so a run of 10⁶ time units at N = 100 ≈ 3 s.
Every pool worker sets `OMP_NUM_THREADS=1` (also MKL, OPENBLAS) before NumPy; **≤ 7 workers** while the
other stage runs on the PC.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `DRIVEPROT_A_2SPECIES.md`, `DRIVEPROT_A_FIGURES.md` | this spec, figures |
| `protA.py` | run driver (builds `--drive` / `--schedule` / static `--series` runs) + analysis |
| `test_protA.py` | tests P1–P13 → `data/test_report_protA.md` |
| `fig_protA.py` | figures FB1–FB6 (+ stage-15 part 1: `fig_sdamp.py`) |
| `sdamp.py`, `xcheck.py` | part 1 (E13), done |

No change to `tasep2.c` is needed: the sine drive is a piecewise-constant schedule (M pieces) and the
FDT run uses the same schedule with small h. Reused read-only: `13) …/cround.py` (run helper, readers),
`9) …/driven.py` (spread, lobe areas, run-length rule `drive_lengths`), `11) …/meanfield.py` (orbits).
Stage-8/9 helper code is copied only with BEGIN/END COPY markers (test P1 byte identity).

---

## A. Physics and predictions (written before any run)

Drive generalisation: β₁(t) = β₀ − Δβ f(t), β₂(t) = β₀ + Δβ f(t), with f the square wave (stage 9) or
f = sin(2πt/τ) (E10); half-wave symmetry f(t + τ/2) = −f(t) and the CP symmetry (species and
mirror exchange) give d(t + τ/2) = −d(t) for d = ⟨n₁ − n₂⟩ up to the per-seed offset ε_s.

**A.1 E9 — other β₀.** Static phase structure ([MF]): broken (HL) below β_HL = 0.3290, symmetric above,
pitchfork 1/3; the finite-N crossover near β = 0.275 is the "TR" point of the article. Hypothesis (to
be tested): at fixed Δβ the hysteresis/dynamical-order onset τ_c/N *decreases* with β₀ moving toward the
transition (the broken state is less stable) and the loop disappears at β₀ ≳ β_HL; for β₀ < 0.25 the
broken state is long-lived, the loop opens at larger τ/N and its saturated area grows. Constraint
β₀ − Δβ > 0.

**A.2 E10 — sinusoidal drive.** f = sin: drive power is lower than the square wave (the fundamental of
a unit square wave has amplitude 4/π, so equal-fundamental comparison uses Δβ_sin = (4/π)Δβ_sq).
Predictions: (i) only **odd** harmonics of d(t) (half-wave symmetry; test P7); (ii) for τ ≪ relaxation time
the response is linear (A₁ ∝ Δβ, A₃/A₁ → 0); (iii) near the dynamical transition the response is
nonlinear (A₃/A₁ large, flip of the order of the loop). The sine loop onset τ_c/N(sin) is expected
larger than for the square wave at the same Δβ because the rates are near β₀ for part of the cycle.

**A.3 E34 — dynamical phase diagram (τ/N, Δβ).** Order parameters (as stage 9): spread Δ̄, one-lobe area A
(E.3 rule), dynamical order Q = ⟨|⟨n₁ − n₂⟩(t_i)|⟩_i / N (period-mean of the stroboscopic |d|/N). Phases:
(I) fast, symmetric-averaged (Q small, A → 0, τ/N ≪ 1); (II) hysteretic, partly ordered; (III) slow,
fully following (Q → saturated, A saturated). Boundary τ_c(Δβ)/N from the onset of A (linear fit as
D29). [MF] predicts abrupt at Δβ = 0.1 (5.823) and continuous at 0.05 (35.1); KMC onset 6.64 and 7.41.
Hypothesis: the boundary is a decreasing curve of Δβ that meets τ_c/N → ∞ near a small critical
amplitude Δβ_c; the nature (abrupt vs continuous) changes at an intermediate Δβ*, MF suggests
Δβ* between 0.05 and 0.1. MF is the guide for the grid; KMC fixes the boundary.

**A.4 E41 — FDT-violation ratio (definition proposed, to be confirmed by Batur).** Nonequilibrium state has
no temperature, so FDT is tested by comparing the linear response with the equilibrium-like relation.
Observable d(t) = n₁ − n₂ (the order parameter). Perturbation: exit asymmetry
h(t) = h₀ sin(ωt), β₁ = β₀ − h, β₂ = β₀ + h (the same coupling as the drive, E10 at small h₀).
Response χ(ω) = d̃(ω)/h̃(ω) (lock-in on the first harmonic). Spectral density
S(ω) = ∫ dt e^{iωt} ⟨δd(0) δd(t)⟩, the Fourier transform of the **time correlation** of d in the unperturbed
steady state at β₀ (not the equal-time variance; from `--series`, Wiener–Khinchin with block averaging).
Equilibrium FDT: Im χ(ω) = ω S(ω)/(2 T) with constant T. We report
**T_eff(ω) = ω S(ω) / (2 Im χ(ω))** (the unknown conjugate-force normalisation is absorbed; only the
ω-dependence is meaningful); FDT holds iff T_eff is independent of ω. **Violation ratio
R(ω) = T_eff(ω)/T_eff(ω_hi)**, with ω_hi the highest measured frequency. Whether T_eff has a
high-frequency plateau is **checked, not assumed**: the plateau test (T_eff over the top three frequencies
constant within error) is a reported item, and R is then normalised to that plateau; if there is none, R
is reported against ω_hi and labelled so. Hypothesis (not an assumption): R ≈ 1 only at high ω (boundary shot
noise: [FP] B non-Markov short-lag noise); R(ω) deviates strongly at ω ≲ 1/τ_relax and near β₀ where the
state flips. The sign and size are *unknown beforehand*; this is exploratory (report-type tests only).

---

## B. Method

**B.1 Runs (quick mode, N = 100, α = 1, δ = 1).** Run lengths by the stage-9 rule scaled to N:
warm-up ≥ 20 periods and ≥ 5×10⁴·N/200 time units; run ≥ 2000 periods and ≥ 2×10⁶·N/200 time units, in
20 blocks (error = block jackknife and seed sem, the larger). Seeds: 4 (empty, all1, empty, all1 inits as stage 13). Reference: stage 9 DR1 used 2 seeds per point (`N_SEEDS = 2`, more near the letters)
with ≥ 2000 periods; stage 13 used 4. Per-seed statistics are the stage-9 ones (≥ 1×10⁶ time units at N = 100). `--phase-bins 100` for the stroboscopic/binned phase table, as DR1.

| family | extension | grid | runs | est. CPU |
|---|---|---|---|---|
| SP1 | E34 | Δβ ∈ {0.02, 0.04, 0.06, 0.08, 0.10, 0.12}; τ/N: 15 log-spaced in [0.5, 50] (τ = 50 … 5000, `protA.E34_TAUS`), square wave, β₀ = 0.275 | 6 × 15 × 4 = 360 | ≈ 30 min CPU, ≈ 5 min on 7 workers (timed: τ = 5000, 21 s) |
| SP2 | E9 | β₀ ∈ {0.225, 0.25, 0.275, 0.30, 0.325, 0.35}; Δβ = 0.05; τ/N: 15 log in [0.5, 60] (τ = 50 … 6000) | 6 × 15 × 4 = 360 | ≈ 1 h CPU, ≈ 9 min on 7 workers (timed: β₀ = 0.30, τ = 6000, 46 s) |
| SP3 | E10 | sine, Δβ_sin ∈ {0.05, 0.0637 (= 4/π·0.05), 0.1}, β₀ = 0.275; τ/N: 15 log; M = 40 pieces | 3 × 15 × 4 = 180 | ≈ 20 min CPU (timed: τ = 1000, 9 s) |
| SP4 | E10 check | M = 10, 20, 40, 80 at one τ/N (= 10), Δβ_sin = 0.1 | 4 × 4 = 16 | 5 min |
| SP5 | E41 | static β₀ = 0.275, N = 100: `--series` time series (8 seeds, 5×10⁶ time units, timed 15.6 s each) for S(ω); then h₀ = 0.01, 0.02 at 10 ω (τ = 2π/ω from 100 to 10⁴, M = 40 pieces), 8 seeds, ≥ 500 periods for τ ≤ 2000 and ≥ 200 for longer τ, and ≥ 2×10⁵ time units each | 2 × 10 × 8 + 8 | ≈ 1–2 h CPU |

Cost estimate from stage 13: 175.7×10⁶ events in 5.02×10⁶ time units at N = 200 (35 events per time
unit; ≈ 18 at N = 100) and 6.6×10⁶ events per CPU s, so 10⁶ time units at N = 100 ≈ 2.7 s; the long-τ
runs (τ/N = 50, ≥ 2000 periods = 10⁷ time units) take ≈ 30 s each. Totals above are rough and are
re-timed on one task before each family (Run-time rule); if a family exceeds 1 h on the machine
its grid is reduced (fewer τ, not fewer seeds), after reporting.

**B.2 MF/FP exploration first (step 1, seconds).** `meanfield.py` periodic-orbit solver on the SP1/SP2 grids
(N = 100): τ_c/N(Δβ, β₀) and abrupt/continuous character; for E10 the MF response harmonics A_k(τ);
for E41 the MF linear response χ_MF(ω) (small-signal limit of the orbit). Output = prediction table
before KMC, committed to `data/` as CSV and compared in the analysis (H-tests).

**B.3 Analysis.** Spread Δ̄(τ/N), one-lobe area A (stage-9 D29 code, copied with markers), Q; onset by
linear fit of A vs τ/N in the rising stretch (D29 procedure, window stated); Fourier: DFT of the 100-point
stroboscopic d(t_i) per period → A_k, phases; averaged over periods and seeds, error by seeds. For E41
lock-in at ω on the full binned series; S(ω) from the unperturbed time series (time correlation, then Fourier transform: Wiener–Khinchin) with
block averaging; T_eff with propagated errors (seed jackknife).

---

## C. Tests

| id | test | expected |
|---|---|---|
| P1 | BEGIN/END COPY blocks byte-identical to stage 8/9 sources | exact; **not tested** if no copy blocks are used (step 1: stage code is imported by path) |
| P2 | SP1 point (N = 200, Δβ = 0.1, τ = 2000) reproduces stage-9 DR1 area and spread | within 3σ |
| P3 | square-wave `--schedule` (2 pieces) vs `--drive`: same seed, same output | bit-identical |
| P4 | N = 6, sine drive by the schedule with M pieces vs exact Floquet map of the same piecewise generator (`tasep2_exact.py`): stroboscopic ⟨n₁ − n₂⟩ | χ²/dof ≤ 2 over 20 phases (as G9–G12) |
| P5 | SP4: harmonic amplitudes A₁, A₃ converge in M | A₁: change M = 40 → 80 < 2 %; A₃ (≈ 1 % of A₁, 4 seeds give ±12 %): change within 3σ of the seed errors (criterion decided at STOP 1, 2026-12-17, coordinator on Batur's delegation; the 2 % rule is kept for A₁ only; step-1 result A₃: 8.3 % = 0.6σ → passes the revised criterion, not the original) |
| P6 | CP/half-wave symmetry: period-mean of ⟨d⟩ per seed = ε_s; ⟨d⟩(t + τ/2) + ⟨d⟩(t) = 2ε_s | within error |
| P7 | even harmonics of d(t) (sine and square) | A₂, A₄ = 0 within 3σ; test on the complex Fourier coefficient averaged over seeds (|c_k| of a noisy signal is positively biased) |
| P8 | E34 onset at Δβ = 0.1, 0.05 (N = 100) vs stage-9 values (N = 200) in τ/N | report; τ/N scaling holds within 15 % (stage 9 Fig. 6 criterion) |
| P9 | MF vs KMC onset and saturated area (each grid point) | report (MF saturated area 7–10 % above KMC at Δβ = 0.1/0.05) |
| P10 | E9 at β₀ = 0.275, Δβ = 0.05 vs SP1 (same point) | agree within 3σ |
| P11 | E41 linearity: χ(ω) at h₀ = 0.01 vs 0.02 | agree within 3σ at each ω |
| P12 | E41 equilibrium sanity: one-species TASEP ring or N = 6 exact (static two-species detailed-balance point if available) gives T_eff = const | not tested unless a detailed-balance point is found — then "not tested" is reported honestly |
| P13 | E41 high-frequency plateau of T_eff (top three ω) | report: plateau yes/no, with errors; R normalised accordingly |

Reported (no pass/fail): phase boundary τ_c(Δβ)/N, order-of-transition character (hysteresis in the
Δβ-sweep), harmonic ratios A₃/A₁, T_eff(ω), R(ω).

---

## D. STOPs

**STOP 1 (spec approval).** This file. Corrected 2026-12-17 per Batur (E41 uses S(ω), the spectral density; high-frequency limit checked, not assumed). Quick-mode grids as in B.1.
**STOP 2 (after step 1):** tools `protA.py`, tests P1–P5 and the MF prediction table; timing of one task per
family; no production runs before the numbers.
**STOP 3 (after step 2):** SP1/SP2 results (E34 phase diagram, E9), tests P8–P10; MF vs KMC.
**STOP 4 (after step 3):** SP3–SP5 (E10 FFT, E41), tests P6, P7, P11, P13, figures FB1–FB6, AI_LOG line,
proposed commit (not committed without approval); `/compact` and `/clear` guidance.

---

## E. References and reference values

| Quantity | Value | Source |
|---|---|---|
| MF τ_c/N (N = 200) | 5.823 (Δβ 0.1, abrupt), 35.1 (0.05, continuous) | [MF] |
| KMC onset τ/N | 6.64 ± 0.02 (0.1), 7.41 ± 0.12 (0.05) | [DS] D29 |
| β_HL, pitchfork | 0.3289563933, 1/3 | [MF] |
| steady shock speed (N = 200) | 0.298 (0.1), 0.143 (0.05) window fit; method dependent, see AMPLITUDE §7 | stage 13, 15 |
| throughput | 6.6×10⁶ events per CPU s | stage 13 |

## F. Changes, caveats, possible extras (to be filled after the runs)

Caveats known now: (1) E41 definition (T_eff = ωS/(2 Im χ), S the spectral density of the time correlation) is the standard generalised-FDT form, applied here to the exit-asymmetry coupling; the conjugate-force normalisation is unknown, so only the ω-dependence is meaningful; (2) the sine
schedule is piecewise constant (checked by P4/P5); (3) N = 100 shifts the finite-size TR point, so β₀
values are not directly the N = 200 ones (P8/P10 test this); (4) the shock-locator warning of stage 15
part 1 means no shock-speed numbers are taken from SP1–SP3 unless the robust fit is used.
Possible extras: sawtooth/asymmetric duty-cycle drive (stage 16 candidate), N-scaling of the E34 boundary
(N = 50, 200), mean-field linear response for the whole E41 ω range.

---

## G. Step-1 results (STOP 1, 17 Dec)

Tools `protA.py` v0.1 and `test_protA.py`; tests **P2, P3, P4 passed; P5 A₁ passed, A₃ failed the 2 % criterion (noise); P1 not tested;
P7 preview (even harmonics) is a report** (`data/test_report_protA.md`). Timing (N = 100, one process): SP1 τ = 5000, 21 s; SP2 (β₀ = 0.30)
τ = 6000, 46 s; SP3 sine τ = 1000 M = 40, 9 s; SP5 static 5×10⁶ time units, 16 s.
**MF prediction table** `data/MF_prediction_table.csv` (stage-11 orbit solver, N = 100, IC L and S, T_max = max(20τ, 2×10⁴), 180 points,
20 min on 7 workers; 67 of 360 orbits "not converged", mostly near the boundary). Class sequence along τ/N (L locked, F following, ? not
converged), grid `protA.E34_TAUS` / `E9_TAUS`, IC L:
- Δβ = 0.02: locked up to τ/N = 50 (boundary beyond the grid); 0.04: boundary between 36 and 50; 0.06: 18.6 – 36; 0.08: 6.9 – 25.9;
  0.10: 5.0 – 18.6 (stage 11 N = 200: 5.823, abrupt); 0.12: irregular (locked, following alternate between 1.3 and 10).
  At Δβ = 0.05 (β₀ = 0.275): 30.3 – 42.6 (stage 11 N = 200: 35.1, continuous).
- β₀ at Δβ = 0.05: boundary the same grid interval (30.3 – 42.6) for β₀ = 0.225, 0.25, 0.275, 0.30; β₀ = 0.325 locked only to τ/N ≈ 4 and irregular above;
  β₀ = 0.35 no order (Q_max/N = 0.11), consistent with β_HL = 0.329.
Consequences for the spec: (i) the E9 hypothesis "onset decreases toward the transition" is **not** supported by MF below β₀ = 0.30: MF
predicts a flat boundary and a collapse only within ≈ 0.03 of β_HL; the KMC test is whether finite-N fluctuations change this. (ii) The
boundary grid is too coarse (15 points) to fix τ_c/N to better than a factor 1.4; STOP 2 adds a bisection refinement around the MF boundary
(+4 τ points per Δβ, +4 per β₀) in the same quick mode. (iii) The Δβ = 0.12 irregularity needs a check of the MF run (T_max, kick size) before it is
used as a prediction.

## H. STOP 2 results (17 Dec): SP1 (E34) and SP2 (E9) at N = 100, 4 seeds

Runs: SP1 127 τ points × 6 Δβ, SP2 126 τ points × 6 β₀ (508 + 504 runs, the base grid plus 3 points inside every MF class change),
18 + 19 min wall on 6 workers. Products: `data/SP1_summary.csv`, `SP2_summary.csv`, `boundary_protA.csv`, figures FB1–FB3,
`data/fig_summary_protA.txt`. Q = ⟨|n₁ − n₂|⟩/N (stroboscopic), onset τ₀/N = zero of the linear fit of |A| over 0.2–0.8 A_sat
(window chosen here, stage 9 used its own D29 window), half-order τ_½/N where Q reaches Q(τ_max)/2.
**E34 (numerical observations):** onset τ₀/N = 11.0 ± 0.7 (Δβ = 0.04), 9.7 ± 0.4 (0.06), 8.9 ± 0.2 (0.08), 8.2 ± 0.1 (0.10); no loop within
the grid at Δβ = 0.02 (A_sat = 14); the half-order scale decreases 23.7 → 14.0 for Δβ = 0.02 → 0.12. MF class changes lie much later at small Δβ
(36–50 at Δβ = 0.04), as in stage 9 (KMC linear-fit onset 7.41 vs MF 35.1 at Δβ = 0.05, N = 200). The Δβ = 0.1 onset at N = 100 (8.2)
differs from the N = 200 value 6.64 (stage 9, different fit window): not a tested size effect.
**Re-entrance (Δβ = 0.12):** MF has a following window at τ/N ≈ 1.3–1.9 (edges 1.0–1.3 and 1.9–2.6). KMC shows **no loop** there (|A| ≈ 0.2 like its
neighbours) but the **spread Δ̄ drops from 28.7 to 21.6 between τ/N = 1.0 and 1.3, stays low to 1.9 and rises to 31 at 2.6**; the dip deepens with Δβ
(24.6, 23.2, 21.6 for Δβ = 0.08, 0.10, 0.12 at τ/N = 1.3). The edges coincide with the MF class changes. Hypothesis: the MF window is the
mean-field image of the known A–D spread structure (letter C at τ/N ≈ 1.5), not a hysteresis loop.
**E9:** Q(τ_max) falls smoothly from 0.49 (β₀ = 0.225) to 0.30 (0.35) with no collapse at β_HL = 0.329 (finite N); onset 10.0 ± 0.7 (0.275),
10.5 ± 0.6 (0.30), 10.7 ± 0.6 (0.325), 11.7 ± 0.6 (0.35) (not defined for β₀ ≤ 0.25: the area rises too abruptly for the fit window);
the half-order scale 24.2–25.2 is the same for all β₀. MF (flat boundary up to β₀ = 0.30, collapse near β_HL) is only partly confirmed: the
hypothesis A.1 "onset decreases toward the transition" is **not** supported (weak increase). Test P8 (N = 100 vs stage 9 onset in τ/N) = report: 8.2 vs 6.64
(23 % apart, more than the 15 % scaling criterion, but fit window differs) — flagged, not resolved.

## I. STOP 3/4 results (17 Dec): SP3 (E10 sine drive) and SP5 (E41 FDT ratio), N = 100

SP3: 4 drives (sine 0.05, 0.0637, 0.10 with M = 40 exact piece averages; square 0.05) × 22 τ × 4 seeds = 352 runs, 16 min on 6 workers.
SP5: static β₀ = 0.275 series (8 seeds, 5×10⁶ time units, dt = 25) and sine modulation h₀ = 0.01, 0.02 at 10 ω (τ = 100 … 9000), 8 seeds,
≥ 10⁶ time units each: 168 runs, 3 min. Products: `data/SP3_summary.csv`, `SP5_fdt.csv`, figures FB4–FB6, `fig_summary_protA.txt`.
Test report (`test_protA.py`, 6 passed, 2 failed, 3 report, 1 not tested): **P6 passed** (half-wave residual χ²/dof 0.07, all 88 points ≤ 2; the block errors are
dominated by slow common-mode fluctuations that cancel in the residual, so the test is not stringent); **P7 report** (even harmonics A₂/A₁ ≤ 0.4 %, essentially zero);
**P11 failed** (19 of 20 values of χ at h₀ = 0.01 vs 0.02 agree, one at 3.6σ; with 20 comparisons one 3σ outlier has probability ≈ 5 %); **P13 report**:
T_eff over the top three ω is **not** constant (χ²/dof 2.85); **P5 A₃ failed the original 2 %, passes the revised 3σ criterion**; P1 not tested.
**E10 (numerical observations):** (i) the fundamental of ⟨n₁ − n₂⟩ is identical for the sine drive of amplitude 4Δβ/π and the square wave Δβ (A₁ = 58.4 vs 59.9 sites at
τ/N = 50, same curve over the whole range): the fundamental responds only to the fundamental of the drive. (ii) A₁ ∝ (τ/N)^~0.9 with no resonance peak up to τ/N = 50.
(iii) The third harmonic of the square wave appears at τ/N ≈ 3 (linear response to the drive's own 1/3 harmonic), that of the sine drive only at τ/N ≈ 10–15 (A₃/A₁ ≤ 0.05
against 0.11): nonlinearity is weak. (iv) Hysteresis onset τ₀/N = 10.3 ± 0.4 (square 0.05), 10.5 ± 0.5 (sine 0.0637, equal fundamental), 8.4 ± 0.3 (sine 0.1; square 0.08: 8.9 ± 0.2):
the onset follows the **fundamental amplitude** of the drive, not its shape. (v) The spread dip at τ/N = 1.0–1.9 exists for the sine drive too, shallower (25.8 → 26.2 at equal fundamental).
**E41 (numerical observations, reading to be treated as a hypothesis):** Im χ(ω) ∝ 1/ω (ω Im χ = 1.1–1.4) and S(ω) ∝ 1/ω² over ω = 7×10⁻⁴ … 6×10⁻²: d = n₁ − n₂ behaves like a free random walker driven with a
mobility (the shock drift) — then T_eff = ωS/(2 Im χ) = D/μ is constant (Einstein relation). Measured T_eff = 0.189 ± 0.005 (ω ≤ 0.013, 7 points, χ²/dof 0.74; h₀ = 0.02: 0.188 ± 0.005),
rising to 0.240 ± 0.013 at ω = 0.063, i.e. **R(ω_hi)/R_low = 1.27 ± 0.08 (3σ)**: an FDT violation of about 25 % appears only at the highest frequency (shortest times,
shot-noise region of the boundaries; [FP] B). T_eff is in units of sites (d = n₁ − n₂, h = exit-rate asymmetry), its absolute value has no further meaning.
Caveats: S(ω) is estimated from a series sampled every 25 time units (aliasing above the Nyquist frequency 0.126 adds noise power at the top frequencies); the lock-in uses the stroboscopic (instantaneous)
d(t_i), the same instants for all seeds; the response at the lowest ω has Re χ ≠ 0 (restoring force, relaxation time ≈ 1300) while T_eff stays flat, so the constant T_eff is not a trivial consequence of χ ∝ 1/ω alone.
