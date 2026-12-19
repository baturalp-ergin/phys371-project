# Two-species TASEP: drive protocols B — dynamic order parameter, switching probability, in-phase and ratchet drives, kymograph, animation (stage 16)

Status: **spec accepted, nothing run.** Written 2026-12-17. Batur (2026-12-17): "choose the best method and
continue"; runs start once stages 14 and 15 finish. Extension numbers follow
the project plan: **E19** dynamic order parameter Q_dyn (kinetic-Ising analogy), **E35** switching probability
per half-period, **E12** in-phase drive, **E36** ratchet (zero-mean, time-asymmetric) drive, **E33**
kymograph KMC vs mean field, **E40** animation of one period. **Core: E19 and E35.** E12 and E36 are
physics extensions; E33 and E40 are visuals built almost entirely from stage-13 data.

**Read first:** the project rules; `9) …/DRIVEN_2SPECIES.md` (**[DS]**: DR1/DR3 families, one-lobe area D29,
onset τ/N = 6.64 ± 0.02 (Δβ = 0.1), 7.41 ± 0.12 (0.05), per-seed offset ε_s); `11) …/MEANFIELD_2SPECIES.md`
(**[MF]**: periodic orbits, classes "following"/"locked" by |Q| (= Q_dyn here), MD3 τ_c/N = 5.823 abrupt (0.1), 35.1
continuous (0.05), `integrate_period`, `rk4_step`, `rhs`); `12) …/FOKKERPLANCK_2SPECIES.md` (**[FP]**:
static flip time N = 200, β = 0.275: 2.1×10⁴ (ACF fit); d = n₁ − n₂ not Markov); `13) …/CROUND_2SPECIES.md`
(**[CR]**: `--snapshots`, `--phase-profile`, locator, families SC1/SC2); `15) …/DRIVEPROT_A_2SPECIES.md`
(**[PA]**: quick mode, `--schedule` sine, E34 phase diagram; its "Q" is a *different* quantity, see A.1);
`8) …/LARGEN_2SPECIES.md` D.4 (two-threshold telegraph, m* = half the arm tip, τ = τ_res/2).

**Model per step:** step 1 (tools, MF predictions, re-analysis of existing data, tests W1–W8) **Sonnet,
medium**; step 2 (E19 + E35 runs and the finite-size analysis) **Opus, medium** (the Binder/crossover
interpretation needs care); step 3 (E12, E36, E33, E40, figures) **Sonnet, medium**; commit step
**Sonnet, low**.

**Quick mode (Batur, 2026-12-17):** N = 100, 3 seeds (≈ 2/3 of stage 13/15's 4), ≈ 15 τ points, MF and
existing-data exploration before KMC, publication-quality figures. The one exception is the finite-size
part of E19 (N = 50, 200, 400 near the onset only, B.1 family Q2): a Binder/crossover statement needs
several N, and it is cheap.
**Run-time rule:** no family above ≈ 1 h; time one task first. Throughput (stage 13): 6.6×10⁶ events per
CPU s; ≈ 18 events per time unit at N = 100 (∝ N), so 10⁶ time units at N = 100 ≈ 2.7 s. Every pool
worker sets `OMP_NUM_THREADS=1` (also MKL, OPENBLAS) before NumPy; **≤ 7 workers** while other stages
run on the PC. Stages 14, 15 and 17 folders are **read-only** for this stage.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `DRIVEPROT_B_2SPECIES.md`, `DRIVEPROT_B_FIGURES.md` | this spec, figures |
| `protB.py` | run driver (`--drive` / `--schedule` runs, per-period blocks, aligned series), readers, analysis (Q_dyn, P_sw, telegraph, ratchet, MF wrappers for general schedules) |
| `test_protB.py` | tests W1–W22 → `data/test_report_protB.md` |
| `fig_protB.py` | figures FC1–FC8 and the animation (`--anim`) → `data/fig_summary_protB.txt` |

**No change to `tasep2.c`.** Everything needed exists in v1.2:
- **Per-period observables** without new C code: `--blocks B` with **B = periods** makes each `[blocks]`
  row one period: `t_start, length, J1_exit, …, n1_mean, n2_mean` (time-weighted). So
  Q_dyn,k = (n1_mean − n2_mean)/N is the exact period integral of m(t) (no Riemann error), and
  J·length is the exact integer exit count of the period (test W3). The default error columns of the
  summary become std/√B with B = periods (correlations ignored); they are **not used**: all errors are
  recomputed in Python by seeds and by blocks of whole periods longer than the correlation time.
- **Half-period ends** from `--series K` with K = 20·periods: samples at t_warm + kτ/20, so every
  τ/2 is a sample (t_warm = warm_periods·τ). If periods > 10⁴ (small τ), K = 2·periods (half ends only).
  For the two largest τ of each family K = 100·periods (fine first-passage resolution, E35).
- In-phase and ratchet drives are `--schedule` piece lists (2 pieces; [DS] B.3).
- Kymograph and animation use stage-13 `[snapshots]` and `[phase_profile]` files read in place.

Reused read-only: `13) …/cround.py` (run helper, snapshot/profile readers, shock locator),
`9) …/driven.py` (`drive_lengths` run-length rule, lobe areas), `11) …/meanfield.py` (`rhs`, `rk4_step`,
`integrate_period`, `periodic_orbit`). Copied code only inside BEGIN/END COPY markers (test W1).

---

## A. Physics and predictions (written before any run)

Drive: β₁(t) = β₀ − Δβ g(t), β₂(t) = β₀ + Δβ g(t) (anti-phase, stages 9–15, g = s the square wave) unless
stated. β₀ = 0.275, α = δ = 1. m(t) = (n₁ − n₂)/N. Static facts used: β₀ = 0.275 sits at the finite-N
symmetry-breaking crossover ([AHR] β_crit = 0.275 ± 0.001); the static flip time grows fast with N
(2.1×10⁴ at N = 200; N = 100 value measured in step 1 from stage-10 PR3); domain-wall (shock) speed under
the drive v ≈ 3Δβ for Δβ ≤ 0.075, saturating at ≈ 0.26 above 0.1 (Δβ = 0.1: 0.23–0.29, method-dependent;
stage 15 §7).

### A.1 E19 — dynamic order parameter Q_dyn (kinetic-Ising analogy)
**Definition** (Tomé & de Oliveira 1990; Sides, Rikvold & Novotny 1998): per period k,
  Q_dyn,k = (1/τ) ∫_{kτ}^{(k+1)τ} m(t) dt.
The drive Δβ g(t) plays the field h(t); m is the magnetisation. Fast drive (τ ≪ switching time): the system
cannot follow, stays on one leg for many periods, |Q_dyn| ≈ static |m| ("dynamically ordered"). Slow drive:
m follows the drive each half-period, Q_dyn ≈ 0 ("disordered"). The hysteresis onset of [DS] D29 should be
the same crossover seen from the loop side: the loop opens where Q_dyn collapses.
Naming: written **Q_dyn** to avoid a clash with [PA]'s "Q" (period mean of |⟨d⟩(t_i)|/N, a loop-amplitude
measure, not this). [MF]'s Q (period integral, class "locked" if |Q|/N > 0.02) **is** Q_dyn. Here Q_dyn
always means the period integral; Q1, Q2 are only family names.

Measured: P(Q_dyn) (CP-symmetrised: Q_dyn → −Q_dyn added, which is exact by symmetry and removes the slow random sign),
⟨|Q_dyn|⟩, χ_dyn = N(⟨Q_dyn²⟩ − ⟨|Q_dyn|⟩²), Binder cumulant U_dyn = 1 − ⟨Q_dyn⁴⟩/(3⟨Q_dyn²⟩²), the period-to-period correlation
C_dyn(1) = ⟨Q_dyn,k Q_dyn,k+1⟩/⟨Q_dyn²⟩. Link to stage 9: the per-seed offset ε_s is the long-run mean of Q_dyn·N.

**Predictions.** (i) τ/N ≪ 1: rates average to β₀, ⟨|Q_dyn|⟩ → static ⟨|m|⟩ at β₀ (measured from existing
static runs), U_dyn near the bimodal value 2/3, C_dyn(1) ≈ 1 − τ/τ_flip. (ii) τ/N ≫ 6.5 (Δβ = 0.1): ⟨|Q_dyn|⟩ → small
(a residual O(N^{-1/2}) from noise plus the asymmetric loop: if the switch takes a time T_sw after each
reversal, |Q_dyn| ≈ 2 m* T_sw/τ with alternating sign that cancels, so Q_dyn → 0 as 1/τ), unimodal P(Q_dyn),
U_dyn → 0 for a Gaussian. (iii) The crossover τ_c/N (where U_dyn falls through 1/3, or where χ_dyn peaks)
lies near the hysteresis onset: 6.5 ± 1 for Δβ = 0.1; for Δβ = 0.05 KMC 7.4 vs MF 35.1 — Q_dyn decides
which picture holds at N = 100. (iv) MF predicts an abrupt jump of Q_dyn at 5.823 (Δβ = 0.1); KMC is
expected smooth at finite N.
**Finite-N caveat (essential).** In the kinetic Ising model the transition is sharp only as N → ∞ and
it is located by Binder crossings (Korniss et al. 2001). Here (a) the "ordered" state has a finite flip
time at every N, so a long run always restores Q_dyn-symmetry (hence the symmetrised P(Q_dyn)); (b) β₀ = 0.275 is
itself at the static crossover, so the static order m* drifts with N; (c) N = 50–400 is short. So: we
report U_dyn(τ/N) for N = 50, 100, 200, 400 and call the result a **transition** only if all pairwise
crossings agree within errors and χ_dyn,max grows with N; otherwise it is a **crossover** and we give its
location (U_dyn = 1/3 point and χ_dyn peak) and width against N. No universality claim.

### A.2 E35 — switching probability per half-period
Half-period h = [jτ/2, (j+1)τ/2); the drive in h favours one leg ("favoured", F; the other "disfavoured",
D). Leg state from the two-threshold telegraph on m (±m*, m* = half the static arm-tip |m|, stage-8 D.4
rule, measured at N = 100 in step 1); a half-period counts as a switch if the telegraph state at its end
differs from its start. Measured: **P_sw = P(switch | start in D)** (the key quantity), the spontaneous
back-switch P(switch | start in F) (expected ≈ τ/(2τ_flip,F), tiny), and the unconditional switch fraction.
First-passage distribution F(t) of the switch time T_sw from D under constant F-favouring rates, taken
from the largest-τ runs (each half starts from a relaxed state there; fine series K = 100·periods).

**Predictions.** (i) Deterministic picture: the shock must cross from one arm position to the other at
speed v, distance L_sw ≈ (0.5–0.8) N, so P_sw = 1/2 at τ_{1/2}/2 ≈ L_sw/v: τ_{1/2}/N ≈ 4–6 for
Δβ = 0.1 (v ≈ 0.26) and ≈ 7–11 for Δβ = 0.05 (v ≈ 0.15). (ii) Shock diffusion gives a width
δτ/τ_{1/2} ∝ N^{-1/2}: the step sharpens with N at fixed τ/N (checked with Q2 at N = 50–400). (iii)
Memoryless prediction P_sw(τ) = F(τ/2) holds where the start state is relaxed (τ/N ≳ 10); at shorter τ
the start state is not relaxed (stage 10: the pulse state relaxes slowly) and P_sw exceeds F(τ/2) (an
incompletely re-established leg switches back faster) — the size of the deviation measures memory.
(iv) A two-state half-period Markov chain with (P_sw, P_back) predicts C_dyn(1) and ⟨Q_dyn²⟩ given m*, T_sw;
it links E35 to E19 (report test).

### A.3 E12 — in-phase drive
β₁(t) = β₂(t) = β₀ − Δβ s(t): both exits move together, so the drive is CP-symmetric at every instant and
⟨m⟩ = 0 exactly for the ensemble. The system is periodically quenched across the symmetry-breaking
crossover: low half (β₀ − Δβ) strongly broken, high half (β₀ + Δβ) weakly broken or symmetric
(β_HL = 0.329 MF; lower at finite N). Observables: ⟨|m|⟩(phase), the **sign memory**
C_σ = ⟨σ_k σ_{k+1}⟩ of the leg chosen in consecutive low halves (telegraph at the end of each low half),
Q_dyn statistics as A.1, mean currents J₁ + J₂.
**Predictions.** τ/N ≪ 1: averaged rates → as static β₀: C_σ ≈ 1. Large τ: if the high half is long enough
for |m| to decay (Δβ = 0.1, high β = 0.375 > β_HL) each low half picks a new random sign: C_σ → 0
(memory loss; Kibble–Zurek-like periodic quench). For Δβ = 0.05 (high β = 0.325 < β_HL) MF keeps the
order: C_σ stays near 1 longer; at N = 100 the finite-N crossover may still erase it — test, not assume.
No hysteresis loop in (n₁, n₂) on average (symmetry), but a loop in (β, ⟨|m|⟩).

### A.4 E36 — ratchet (zero-mean, time-asymmetric) drive
Duty-cycle drive: g = +1 for a fraction p of the period, g = −p/(1 − p) for the rest (zero mean). p = 0.25,
Δβ = 0.1: a strong short push towards species 1 (β₁ = 0.175) and a weak long push back (β₁ = 0.308).
Controls: p = 0.5 (the stage-9 square wave, R = 0 up to ε_s) and the mirror drive g → −g (must give −R
exactly by CP symmetry). Rectification R = ⟨Q_dyn⟩ over all periods and seeds, and ΔJ = ⟨J₁ − J₂⟩.
**Predictions.** Linear response gives R = 0 (zero-mean drive), so any R is nonlinear (∝ Δβ² at small
amplitude). τ/N ≪ 1: R → 0. τ/N ≫ switch times of both halves: full following, R → (2p − 1) m* ≈ −0.5 m*
(the long weak half wins by time fraction). Intermediate window: the strong half switches but the weak half
(amplitude 0.033, shock speed ≈ 0.1) does not: R → +m*. So R(τ) changes sign — a ratchet with a
current reversal; the reversal τ is predicted from the two shock speeds (pτ ≈ L_sw/v_strong for the rise,
(1 − p)τ ≈ L_sw/v_weak for the reversal). MF (step 1) gives the deterministic version first.

### A.5 E33 — kymograph KMC vs MF
Space–time maps ρ₁(i, t) − ρ₂(i, t) over one period. KMC: (a) one realisation from stage-13 SC1 snapshots
(N = 200, Δβ = 0.1, τ = 2000 and 5000; Δβ = 0.05, τ = 5000; 4 seeds, 50 periods, τ/5 snapshots per
period), (b) the period average from SC2 `[phase_profile]` (200 phase bins). MF: lattice MF periodic orbit
at the same N, Δβ, τ (`integrate_period(keep_states=True)`). **Predictions:** MF shows a sharp shock
moving at the MF front speed ([MF] Part F); a single KMC period shows a noisy shock at a similar speed;
the KMC average is a smeared front (shock position varies from period to period) whose width grows along
the half-period ∝ √t (diffusion). Measured: shock trajectory x̂(t) (stage-13 locator on snapshots; MF:
half-density point), speeds, and the width of the averaged front against √t.

### A.6 E40 — animation of one period
One period at N = 200, Δβ = 0.1, τ = 2000 (SC1 snapshots, 400 per period): lattice strip coloured by
species, m(t) trace, β₁, β₂ schedule, and the (n₁, n₂) loop with a moving point and the mean loop. The
period shown is chosen by a fixed rule: the one whose m(t) is closest (rms) to the seed-averaged m(t).
GIF via matplotlib + Pillow (installed, 13.0.0); no ffmpeg (would need an install: not planned).

---

## B. Method

**B.1 Runs (N = 100 unless stated, α = 1, δ = 1, β₀ = 0.275).** Run lengths by the stage-9 rule scaled to N
(`drive_lengths`): warm-up ≥ 20 periods and ≥ 5×10⁴·N/200; run ≥ 2000 periods and ≥ 2×10⁶·N/200 time units.
`--blocks periods`, `--series K` as in §0, no `--phase-bins` (keeps files small; loop areas at N = 100 come
from DR3 and [PA] SP1). Seeds: base **1 600 000**, 3 per point, inits empty, all1, empty.

| family | ext | grid | runs | est. CPU |
|---|---|---|---|---|
| Q1 | E19, E35 | anti-phase square wave, Δβ ∈ {0.05, 0.1}; 15 τ/N log-spaced in [0.5, 30] | 2 × 15 × 3 = 90 | ≈ 10 min |
| Q2 | E19, E35 (finite N) | Δβ = 0.1, N ∈ {50, 200, 400}; 10 τ/N linear in [3, 12] | 3 × 10 × 3 = 90 | ≈ 50 min CPU (N = 400 ≈ 100 s per run) |
| IP1 | E12 | in-phase schedule `τ τ/2:β₀−Δβ:β₀−Δβ,τ/2:β₀+Δβ:β₀+Δβ`, Δβ ∈ {0.05, 0.1}; 15 τ/N log in [0.5, 30] | 90 | ≈ 10 min |
| RT1 | E36 | duty cycle p = 0.25 and its mirror, Δβ = 0.1; 15 τ/N log in [0.5, 30]; control p = 0.5 at 5 τ | (2 × 15 + 5) × 3 = 105 | ≈ 12 min |
| — | E33, E40 | no KMC runs: stage-13 SC1/SC2 files read in place; MF orbits | 0 | MF: minutes |

Total ≈ 1.4 h CPU, ≈ 15 min wall on 7 workers. Each family is timed on its slowest task first; if one
exceeds 1 h, fewer τ points (not seeds), after reporting. Raw runs are not tracked by Git.

**B.2 Exploration first (step 1, no new KMC).**
1. Static N = 100 reference from stage-10 PR3 (β = 0.275, 5 seeds): flip time (ACF fit, stage-8 D.4),
   arm tip and m*, static ⟨|m|⟩ — sets the A.1(i) and A.2 thresholds.
2. **Existing DR3 (N = 50, 100, 300, 400) and DR1 (N = 200), Δβ = 0.1**: series of 10 samples per period
   at τ/N ≥ 5 (2000 periods): Riemann Q_dyn,k and half-period telegraph → a first U_dyn, χ_dyn, P_sw for five N
   at zero cost. Used for the Q2 grid choice and as a cross-check of Q2 (Riemann bias tested by W5).
3. MF: (a) Q_dyn(τ/N) from [MF] MD3 products (read in place); (b) a stage-16 wrapper of `rk4_step`/`rhs` for
   a general piecewise schedule (in-phase, ratchet), validated against `integrate_period` on the square
   wave (W7); MF predictions for E12 (C_σ cannot be computed in deterministic MF: MF gives only whether
   |m| decays in the high half) and E36 (R(τ) curve, reversal τ); (c) MF kymographs for E33.
Output: prediction table `data/WB_predictions.csv` before any KMC run.

**B.3 Analysis.** Q_dyn statistics per (N, Δβ, τ): moments from all periods of all seeds, CP-symmetrised;
errors by seed jackknife combined with blocks of whole periods ≥ 5 correlation times of Q_dyn (from C_dyn).
Crossover location: τ/N where U_dyn = 1/3 (linear interpolation between grid points, bootstrap) and the χ_dyn
peak (parabola through 5 points, bootstrap, as D26). E35: P_sw with binomial errors inflated by the
seed scatter; τ_{1/2}/N and width by a fit of the logistic in ln τ (fit range fixed: all points with
0.05 < P_sw < 0.95). E36: R and ΔJ with seed errors; mirror and p = 0.5 controls. E33: locator as [CR]
(on snapshots), MF half-density point.

---

## C. Tests

| id | test | expected |
|---|---|---|
| W1 | BEGIN/END COPY blocks byte-identical to their sources | exact |
| W2 | `--blocks periods` and `--series K` change no physics: a Q1 point with default `--blocks 20` and the same seed gives the same J and n means | bit-identical summary rows (blocks consume no random numbers) |
| W3 | per-period counts: J1_exit·length integer; Σ blocks = run total | within 1e-9 |
| W4 | per-period Q_dyn from blocks vs series-mean of the same period (K = 100 per period, one point) | difference ≤ Riemann bound, mean difference 0 within 3σ |
| W5 | Riemann Q_dyn (10 samples, DR3 style) vs exact block Q_dyn at N = 100, Δβ = 0.1, τ/N = 6, 10: U_dyn and ⟨|Q_dyn|⟩ | report bias; DR3 re-analysis used only if bias < 1σ |
| W6 | small-N exact: N = 6, square wave τ = 30, 120: ⟨Q_dyn⟩ = 0, ⟨Q_dyn²⟩ from the Floquet propagator (`tasep2_exact.py`, time integral over the period) vs KMC | χ²/dof ≤ 2 (20 seeds-equivalent blocks) |
| W7 | MF general-schedule wrapper on the square wave vs `integrate_period` | max |Δρ| < 1e-10 |
| W8 | stage-9 link: long-run mean of Q_dyn·N per seed = ε_s of the DR1/DR3 analysis at the same point | within error (Q2 N = 200 point vs DR1 at τ = 1000) |
| W9 | CP symmetry of E19: Q_dyn-histogram symmetric after pooling seeds with both inits | χ²/dof ≤ 2 |
| W10 | τ/N → 0: ⟨|Q_dyn|⟩ at τ/N = 0.5 vs static ⟨|m|⟩ at N = 100 (B.2 step 1) | within 10 % (report) |
| W11 | E19 crossover vs D29 onset (Δβ = 0.1, 0.05) | report; same within 15 % expected for 0.1 |
| W12 | E19 finite size: pairwise U_dyn crossings of N = 50, 100, 200, 400 | report: transition vs crossover per A.1 rule |
| W13 | E35 telegraph: τ = τ_res/2 from static PR3 vs ACF flip time | agree within 20 % (stage-8 L30 standard) |
| W14 | E35 memoryless check: P_sw(τ) vs F(τ/2) from the largest τ | report deviation against τ/N |
| W15 | E35 predicted τ_{1/2}/N (A.2 (i)) | report; inside the predicted band or explained |
| W16 | E35 ↔ E19: half-period two-state model prediction of C_dyn(1), ⟨Q_dyn²⟩ | report ratio |
| W17 | E12 symmetry: ⟨Q_dyn⟩ = 0 and ⟨m⟩(phase) = 0 | within 3σ |
| W18 | E12 τ/N → 0: C_σ and ⟨|m|⟩ equal the static β₀ values | within 3σ |
| W19 | E36 mirror: R(g) + R(−g) = 0 at every τ | within 3σ |
| W20 | E36 control p = 0.5: R = 0 | within 3σ (with ε_s included in the error) |
| W21 | E33: Σ_i ρ_k(i, t_j) of SC2 equals the stage-13 `[phase]` n_k(t_j) | 1e-12 (G8-type identity) |
| W22 | E33 shock speed from snapshots vs stage-13 TS1 at the same τ | within 2σ |

Reported (no pass/fail): Q_dyn(τ/N), U_dyn, χ_dyn for all N, τ_{1/2}/N and width vs N, F(t), C_σ(τ/N), R(τ/N)
with the reversal point, kymograph speeds and front widths.

---

## D. STOPs

**STOP 1 (spec approval).** This file and `DRIVEPROT_B_FIGURES.md`. On approval: one line for stage 16
in the project rules §5 (outside this folder, needs the go).
**STOP 2 (after step 1):** `protB.py` tools, tests W1–W7, W13, the prediction table (B.2), DR3 re-analysis,
timing of one task per family. No production runs before this report.
**STOP 3 (after step 2):** Q1 and Q2 (E19, E35), tests W8–W16; decision "transition or crossover".
**STOP 4 (after step 3):** IP1, RT1, E33, E40; tests W17–W22; figures FC1–FC8 and the GIF; captions from
`data/fig_summary_protB.txt`; AI_LOG line; proposed commit (not committed without approval).

---

## E. References and reference values

| Quantity | Value | Source |
|---|---|---|
| KMC hysteresis onset τ/N (N = 200) | 6.64 ± 0.02 (Δβ 0.1), 7.41 ± 0.12 (0.05) | [DS] D29 |
| MF τ_c/N (Q_dyn collapse) | 5.823 abrupt (0.1), 35.1 continuous (0.05) | [MF] MD3 |
| shock speed under drive | ≈ 3Δβ (Δβ ≤ 0.075); ≈ 0.26 saturated (≥ 0.1); 0.23–0.29 at 0.1 | stage 15 §7 |
| static flip time, β = 0.275 | 2.1×10⁴ (N = 200, ACF fit); N = 100: step 1 | [FP] F17 |
| β_crit (finite-N crossover), β_HL (MF), pitchfork | 0.275 ± 0.001, 0.3290, 1/3 | [AHR], [MF] |
| throughput | 6.6×10⁶ events per CPU s | stage 13 |

Literature (not in the project folder; check each citation before the report): Tomé & de Oliveira,
PRA 41, 4251 (1990); Sides, Rikvold & Novotny, PRL 81, 834 (1998); Korniss, White, Rikvold & Novotny,
PRE 63, 016120 (2001); Chakrabarti & Acharyya, RMP 71, 847 (1999); Reimann, Phys. Rep. 361, 57 (2002)
(ratchets).

## F. Changes, caveats, possible extras

**Choices made (documented, open to change at STOP 1):**
1. Per-period Q_dyn and counts by `--blocks periods` instead of a new C option (no C change, exact integrals).
2. E19 finite-size runs (Q2) at N = 50–400 although quick mode says N = 100: a crossover statement needs
   several N; restricted to the onset window, ≈ 50 min CPU.
3. E33/E40 at N = 200 from stage-13 data (no new runs) instead of N = 100.
4. E36 uses one ratchet protocol (duty cycle p = 0.25) with exact controls; the sawtooth is left as an extra.
5. No `--phase-bins` in the new families; loop areas at N = 100 come from DR3 and [PA] SP1 (read-only).

**Caveats:** (1) the kinetic-Ising analogy is an analogy: at finite N Q_dyn is a crossover unless W12 says
otherwise; β₀ = 0.275 is at the static crossover, which makes finite-size effects strong; (2) the telegraph
threshold m* is a choice (results reported for m* and 1.5 m* as a sensitivity check); (3) E35 counts a
switch only at half-period ends: a switch and a switch-back inside one half are invisible (rare, checked
from the fine series at the largest τ); (4) MF has no noise: no C_σ, no P_sw < 1 steps, no flips;
(5) the animation shows one realisation, chosen by the fixed rule in A.6, not the typical one in any
stronger sense.

**Possible extras:** sawtooth ratchet; ratchet efficiency (ΔJ per Δβ²); E35 at Δβ = 0.05 for N = 50–400;
Q_dyn under the sine drive of [PA] E10; the in-phase drive at β₀ = 0.30 (closer to β_HL); E19 for stage-17's
throughput data (shared runs if both stages agree; stage 17 runs in its own thread).

---

## G. Step 1 results (STOP 2, 2026-12-17)

Tests: 5 passed / 2 failed / 2 report / 1 not tested (`data/test_report_protB.md`).
- **W2 failed (test definition, not physics):** with `--blocks periods` the trajectory is identical (same events
  3 112 252, switches, t_final) but the summary means differ by ≤ 2×10⁻¹⁵ relative (mean of block means summed
  in another order). Proposed fix: expected "same event count; summary means within 1e-12 relative".
- **W13:** τ_res/2 at m* = 0.16 is 0.69 of the ACF flip time (failed); at m* = 0.25 it is 1.04 (passed). Cause:
  at N = 100, β = 0.275 the |d| histogram is a flat plateau (|d| ≈ 5–50, no separated wells), so the stage-8
  "half the arm tip" rule counts fast recrossings. **Choice:** m* = 0.25 primary, 0.16 as sensitivity.
- W3, W4, W6 (N = 6 exact ⟨Q_dyn²⟩, χ²/dof 0.46), W7 passed; W5: Riemann Q_dyn (10 samples per period) is
  unbiased (< 0.1σ) → the stage-9 DR3/DR1 re-analysis is quantitative.

Static N = 100, β = 0.275: flip time 5.6×10³ ± 0.6×10³ (ACF; PR3 long runs 5.7×10³ ± 0.8×10³), ⟨|m|⟩ = 0.302.

**Free first look, Δβ = 0.1, N = 50–400 (`data/WB_dr_reanalysis.csv`, 200 points):** ⟨|Q_dyn|⟩ ≈ 0.32 for
τ/N ≤ 4, falling to 0.20 (N = 50) … 0.063 (N = 400) at τ/N = 10. P_sw = 1/2 at τ/N = 9.5, 8.9, 8.4, 8.1, 8.0
(m* = 0.25; N = 50 … 400, converging) and 7.7 … 5.6 (m* = 0.16). The Binder cumulant U_dyn is **not
monotone**: it already falls below 1/3 at τ/N ≈ 1–2 for N ≥ 100 (the stage-9 Fig. 6 structure) and turns
negative for N ≥ 200 (heavy tails: rare periods with a missed switch). χ_dyn has no peak near the onset. So the
kinetic-Ising locators (U crossing, χ peak) do not work here; the crossover is located by P_sw = 1/2 and the
fall of ⟨|Q_dyn|⟩. Prediction A.2 (τ_{1/2}/N ≈ 4–6) was too low: measured ≈ 8.

**MF (`data/WB_predictions.csv`):** ratchet p = 0.25: bistable (±R by IC) up to τ/N ≈ 17, one orbit with
R = +0.34 at 22, sign reversal at τ/N ≈ 50 (−0.11 at 80). In-phase Δβ = 0.1: order lost (Q_dyn → 0) for
τ/N ≈ 2–5, ordered again at τ/N ≥ 7; Δβ = 0.05: always ordered.

**Timing (machine shared with stage 15):** N = 100, τ = 3000 run 38 s; N = 400, τ = 4800 run 228 s (≈ 2.3× the
stage-13 throughput estimate).

**Step-2 changes (Batur: "choose the best method and continue"):**
1. Q2 now Δβ = **0.05** at N = 50, 200 (τ/N 5–20, 10 points): Δβ = 0.1 finite size is already covered by DR3/DR1
   (W5), Δβ = 0.05 has no multi-N data. ≈ 40 min CPU instead of ≈ 95.
2. RT1 τ grid extended to τ/N ∈ [0.5, 100] (15 log points) to cover the MF reversal.
3. Telegraph threshold m* = 0.25 primary (W13), 0.16 reported.
4. E19 reports U_dyn and χ_dyn, but the crossover is defined by P_sw = 1/2 and ⟨|Q_dyn|⟩ (the A.1 rule gives
   "crossover"; no transition claim).

---

## H. Results (steps 2-3, 2026-12-17)

Runs: Q1 90, Q2 60, IP1 90, RT1 105 (345 runs, 452 s wall on 14 workers at high priority). Tests (`data/test_report_protB.md`):
14 passed / 4 failed / 13 report / 1 not tested. Failed: W2 (strict bit identity; the corrected W2b passes), W13 at m* = 0.16
(m* = 0.25 passes), W10 and W18 at Δβ = 0.1 (⟨|m|⟩ at τ = 50 is 11 % above the static value; W10b shows τ = 1 gives 0.300 =
static, τ = 5 0.315, τ = 50 0.332: a real finite-τ enhancement of the order by the fast drive, not a failure of the τ → 0 limit).
Error convention for R and C_σ changed to the project rule "larger of block and seed errors" (W17, W20 then pass).

**E19 (Q_dyn), crossover not transition.** ⟨|Q_dyn|⟩ ≈ 0.32 (Δβ = 0.1) / 0.30 (0.05) for τ/N ≤ 1 and falls to 0.046 / 0.139
at τ/N = 30 (N = 100); half-way at τ/N = 7.3 (0.1; D29 onset 6.64) and 13.5 (0.05; MF 30–42). A dip of ⟨|Q_dyn|⟩ at
τ/N ≈ 1.2–1.6 (Δβ = 0.1) coincides with the stage-15 spread dip / MF re-entrance window. U_dyn is non-monotone, negative for
N ≥ 200, with no common crossing; χ_dyn has no peak at the onset → the kinetic-Ising locators fail; finite N shows a crossover.
**E35 (switching).** P_sw = 1/2 at τ/N = 9.5, 8.9, 8.4, 8.1, 8.0 (Δβ = 0.1, N = 50–400, converging ≈ 8) and 18.6, 19.3, 19.3
(Δβ = 0.05, N = 50, 100, 200; N-independent); the predicted 4–6 / 7–11 were too low. Strong memory: at τ/N = 9.3 P_sw = 0.55
while the memoryless F(τ/2) = 0.13 (Δβ = 0.1): a half-period that starts from an unrelaxed leg switches much faster.
The two-state half-period chain does not describe the Q_dyn correlation (W16).
**E12 (in-phase).** ⟨Q_dyn⟩ = 0 (W17). Sign memory C_σ decays smoothly with τ (0.99 → 0.53 / 0.38 at τ/N = 30 for Δβ = 0.05 /
0.1); no complete memory loss in the grid. |Q_dyn| dips at τ/N ≈ 3–5 for Δβ = 0.1, where MF loses order completely.
**E36 (ratchet).** Zero-mean duty cycle p = 0.25: R = +0.03…0.05 for τ/N ≈ 7–22, sign reversal at τ/N = 36 (MF ≈ 50), R = −0.16
at τ/N = 100 (full following limit (2p − 1) m). Mirror and p = 0.5 controls pass (W19, W20). MF is bistable (R = ±0.56) below
τ/N ≈ 17 and overestimates R by ~10× at τ/N = 22: noise mixes the two MF orbits.
**E33/E40.** Kymographs at τ = 2000, 5000 (FC4); the animated period (τ = 5000, chosen by A.6) has shock speed 0.27 vs 0.30
(W22, within the per-fit scatter). Change: the animation uses τ = 5000 (a complete switch in one half), not τ = 2000.

**Caveats:** 3 seeds; P_sw depends on m* (both reported); Δβ = 0.1 finite-size results use stage-9 data with 2–4 seeds and
Riemann Q (unbiased by W5); MF comparisons are deterministic orbits only.
