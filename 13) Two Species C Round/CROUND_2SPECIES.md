# Two-species TASEP: the C round — entry-rate drives, configurations, fluxes (stage 13)

Stage 13 is extension group G7 of the plan: one shared change to `tasep2.c`, then six
extensions that need it: **E7** shock speed from configurations (settles the τ-dependence of
stage 9 D30), **E8** boundary-signal (kinematic wave) speed, **E11** entry-rate drive,
**E29** single-lane bridge with traffic lights, **E31** one-species translation with a pulsed
initiation rate, **E17** probability-flux loops in the (n₁, n₂) plane.

**Read first:** the project rules; `6) …/KMC_2SPECIES.md` (**[K2S]**, events, interface, B-tests);
`9) …/DRIVEN_2SPECIES.md` (**[DS]** Part B = how the last C change was made and tested, D30,
D29, families DR1/DR8); `12) …/FOKKERPLANCK_2SPECIES.md` (**[FP]**: FK1 plateaus, A_b/Δρ);
`11) …/MEANFIELD_2SPECIES.md` (**[MF]** Part F front speeds). Figures: **`CROUND_FIGURES.md`**.
References (main folder `../../`): **[YY]**, **[ED]** Erickson et al. (bridge traffic),
**[CMZ]** (translation, TASEP with pulsed initiation), **[PSS]** Popkov–Salerno–Schütz (periodic
boundary driving).

**Model per step:** step 1 (C change, regression, small-N exact) **Opus, medium**; step 2
(shock and wave runs) **Sonnet, medium**; step 3 (drives, bridge, translation, flux, commit)
**Sonnet, medium** (Opus if H2 or H4 look odd).

**Run-time rule:** no family or part above about 1 h of computing; time one task first and size
the family to its Part G row before the long runs. Every pool worker sets `OMP_NUM_THREADS=1`
(also MKL, OPENBLAS) before importing NumPy.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `13) Two Species C Round/CROUND_2SPECIES.md`, `CROUND_FIGURES.md` | this file, figures |
| `cround.py` | run driver + analysis (Parts C–F) |
| `test_cround.py` | tests G1–G14, H1–H8, K1–K4 → `data/test_report_cround.md` |
| `fig_cround.py` | figures TS1–TS6, VS1–VS2 → `data/fig_summary_cround.txt` |
| `6) Two-Species BKL Monte Carlo/tasep2.c` → **v1.2** | the C change (Part B), teaching version |
| `-- Plain Codes/tasep2.c` | the same change, compact version (B18 identity) |

**Writes outside folder 13 (approved by this spec):** `6) …/tasep2.c`, its `build.bat` only if
needed, its `tasep2.exe` (rebuilt), `-- Plain Codes/tasep2.c` and its txt copy. Nothing else in
another stage folder. If the stage-9 precedent shows that a new `tasep2.c` SHA breaks an older
stage's test (header SHA checks, `is_current`), report it at STOP 1 with the old stage's own
precedent (stage 9 changed the file after stage 8) and do not edit the older stage.

**Imports (read-only, by path):** `5) …/tasep2_exact.py` (generator, steady state, `lobe_areas`);
`11) …/meanfield.py` (front speeds, one-species MF if present). **Copies with BEGIN/END COPY
markers** naming the real source file: stage-8 readers and run-command blocks (as stage 12),
stage-8 figure helpers. Byte identity is K1.

---

## A. Physics

### A.1 E7 — shock speed from configurations
Stage 9 D30 mapped n₁(t) to a shock position through the static relation x_s(n₁). After a switch
n₁ changes by two processes: the shock moves, and the plateaus relax to the new boundary rates.
The mapping counts both as shock motion, so the speed came out τ-dependent (0.206 ± 0.010 at
τ = 2000, 0.278 ± 0.006 at τ = 5000). Here the shock is located in each configuration.

**Locator** (Python, from snapshots): on the species-1-dominant leg (n₁ > n₂) take the species-1
occupation σ_i = [τ_i = 1]; fit a two-level step: x̂ = argmin_x Σ_i (σ_i − ρ_L[i ≤ x] − ρ_R[i > x])²
with both levels free (O(N) by cumulative sums). Accept only fits with ρ_R − ρ_L ≥ 0.2 and
x̂ ∈ [10, N − 10]; otherwise "no shock". On the other leg use [τ_i = 2] mirrored (CP).
Smoothing: none in the locator; the speed fit uses all accepted points.

**Speed:** in each half-period, the accepted x̂(t) of one realisation; speed = slope of a straight
line through the window where x̂ moves monotonically from within 20 sites of one end to within 20
of the other (define the window from the phase-averaged x̂, the same for all periods). Errors: over
periods (blocks) and seeds.

**Predictions:** mean-field front speed after the transient 0.2833 (Δβ = 0.1), 0.1321 (0.05)
([MF]); FP driven drift A_b/Δρ = 0.289 ([FP] F18). Quasi-static domain-wall speed 0.176/0.073.
**Question:** is the configuration-based speed independent of τ (for half-periods long enough
to cross)? If yes, the D30 τ-dependence was the estimator.

### A.2 E8 — boundary signals (kinematic waves)
After a switch at the right end (β₁ changes), the change enters the high-density plateau and
travels left at the kinematic speed v_R = 1 − 2ρ_R < 0; at the left end it travels right at
v_L = 1 − 2ρ_L > 0. These are the delays used by [FP] C1. Static plateaus at β₀ = 0.275, N = 200
([FP] F19): ρ₋ = 0.29657, ρ₊ = 0.72373 → v = +0.4069, −0.4475.
**Measurement:** phase-resolved profiles ρ_k(i, t) (C option `--phase-profile`); for each site in
the plateau, the time after the switch at which ρ(i, t) has made half its change (linear
interpolation in t); speed = slope of site against that time. Compare with 1 − 2ρ of the
plateau it travels through (measured just before the switch) and with mean field.

### A.3 E11 — entry-rate drive
Drive the entry rates instead of the exit rates, with the same sign convention (species 1
favoured in the first half): α₁ = α₀ + Δα s(t), α₂ = α₀ − Δα s(t), α₀ = 1, β₁ = β₂ = β₀ = 0.275,
δ = γ = 1. **Amplitude calibration (no KMC fitting):** choose Δα so that the mean-field static
asymmetry |Q|/N of the first-half rates equals that of the β drive with Δβ = 0.1, and likewise
for 0.05 (stage-11 closed form, `meanfield.closed_form` or its solver with α ≠ 1; if it does not
accept α ≠ 1, solve the stage-11 lattice MF with the given rates). Report both Δα values.
**Question:** is the [YY] structure (A–D, onset τ/N ≈ 6.6) a property of the bridge model under
any boundary drive, or specific to the exit rates? Entry changes act on the low-density side;
the shock must then be pushed from the other end.

### A.4 E29 — single-lane bridge with traffic lights ([ED] model with a drive)
One lane, two directions: species 1 enters left only on green-1, species 2 enters right only on
green-2. Schedule of 4 pieces per period: green-1 (α₁ = 1, α₂ = 0) for (1 − r)τ/2, all-red
(α₁ = α₂ = 0) for rτ/2, green-2 (α₁ = 0, α₂ = 1) for (1 − r)τ/2, all-red for rτ/2; β₁ = β₂ = 1.
δ = 1 (two lanes in effect: passing allowed) and δ = 0.1 (rare passing places). δ = 0 is not
used: a full bridge 1…12…2 is absorbing (total rate 0). Observables: throughput
J = (J₁ + J₂)/2 time-averaged, the fraction of time the bridge is jammed (no exit within the
last N time units), against τ/N for r = 0 and 0.1. **Question:** optimal light period; how the
optimum depends on passing (δ) and on the clearance time r.

### A.5 E31 — one species, pulsed initiation (translation, l = 1)
One-species limit of the same code: α₂ = 0, β₂ irrelevant (no species 2 ever enters), δ unused.
Initiation-limited (low-density) state: β₁ = 1, α₁(t) = α₀(1 + ε s(t)), α₀ = 0.2, ε = 0.5.
Exit current J_out(t) = β₁⟨τ_N = 1⟩(t) from the phase profile (exact in expectation, no new
counter). Observables: amplitude and phase lag of J_out against τ; the response is carried by a
kinematic wave with speed 1 − 2ρ = 0.6 → transit time N/0.6. Mean field: stage-11 one-species
MF driven by the same α(t) if present (report if not). **Question:** low-pass filtering of a
pulsed input by a transport lane (protein output against initiation frequency).

### A.6 E17 — probability-flux loops in (n₁, n₂)
The stationary state of the bridge model breaks detailed balance; in the reduced (n₁, n₂) plane
the probability current is a divergence-free field with loops ([CMZ] Sec. on non-equilibrium
fluxes; Zia–Schmittmann). The C counter records, per state (n₁, n₂), the time spent and the
number of each boundary event (in₁, out₁, in₂, out₂). Net currents:
K₁(n₁+½, n₂) = [#in₁(n₁, n₂) − #out₁(n₁+1, n₂)]/T, K₂ likewise in n₂. Stationarity: the discrete
divergence vanishes at every state (test). Circulation: ω(n₁+½, n₂+½) = the curl around each
plaquette. **Question:** do the currents circulate along the boomerang (between the two legs
through the LL corner), and does the circulation change sign under CP?

---

## B. The change to `tasep2.c` (v1.1 → v1.2), made once, here

All four additions go into the folder-6 teaching version **and** `-- Plain Codes/tasep2.c`
(B18 identity). Header version 1.2, comment line "Version 1.2 adds …" like 1.1.

**B.1 Entry rates per schedule piece.** `--schedule` pieces may have 5 fields
`d:b1:b2:a1:a2` instead of 3. All pieces of one schedule use the same field count. With 3 fields
the entry rates stay the positional α₁, α₂ (exact old behaviour). `set_piece_rates` also sets
α₁, α₂ when the piece has them. `finish_schedule` checks a1, a2 ≥ 0. Header: print the full
schedule with α. `--drive` unchanged. `naive_rmax` / `step_rate` must use the current piece's
rates (check: the naive method must stay exact when α changes).

**B.2 Snapshots** `--snapshots K M`: the full configuration (string of N digits 0/1/2) at
K instants. Drive mode: phase-locked instants t = jτ/K (j = 0 … K−1) of the first M measured
periods (M = 0 means all). Steady mode: the K instants of the `--series` grid
t_k = t_warm + kT/K (M ignored), so a snapshot and a series point are the same instant.
Section `[snapshots]`: `t,n1,n2,config`. Refuse (usage error) if K·M·N > 4×10⁸ characters.
Same instant-crossing code path as the stroboscopic points (no second path).

**B.3 Phase-resolved profiles** `--phase-profile` (needs `--drive` or `--schedule`): at the
K_phase stroboscopic points (same instants as `[phase]`), accumulate [τ_i = 1] and [τ_i = 2] for
every site, averaged over measured periods, errors over the B blocks of whole periods. Section
`[phase_profile]`: `j,t,i,rho1,err1,rho2,err2`.

**B.4 Flux counters** `--flux`: per state (n₁, n₂): time spent (time-weighted, measuring window
only) and the counts of in₁, out₁, in₂, out₂ events that start from that state. Arrays of
(N+1)² entries. Section `[flux]`: `n1,n2,time,in1,out1,in2,out2`, only states with time > 0.
Works in steady and drive mode (drive: accumulated over all phases).

**Regression rule (test G2):** with none of the new options and 3-field schedules, output is
bit-identical to the v1.1 binary for the same arguments and seed (CPU time and the version /
SHA header lines excepted). The new options consume no random numbers, so every pre-existing
section is bit-identical with them switched on (G4). A 5-field schedule whose a1, a2 equal the
positional α₁, α₂ is bit-identical to the 3-field one (G3).

**Exact counterpart:** no change to folder 5. In folder 13, build each piece's generator with
`tasep2_exact` (read-only; use its rate arguments for α per piece; if the builder cannot take
the entry rates, stop and report) and form the one-period map M = Π_k exp(L_k d_k) for N = 6.

---

## C. Runs (folder-6 `tasep2.exe` v1.2, called in place; N = 200 unless stated)

| Family | Ext. | Settings | τ values | Output options | Target time |
|---|---|---|---|---|---|
| SC0 | all | N = 6: square wave Δβ = 0.1 (τ = 30, 120); α-drive (Δα from A.3, τ = 30, 120); bridge schedule r = 0.1 (τ = 30); static β₀ (flux) | — | `--phase-profile`, `--strobe-times`, `--flux`, `--snapshots` | minutes |
| SC1 | E7 | Δβ = 0.1: τ = 1000, 1500, 2000, 3000, 5000, 10⁴; Δβ = 0.05: τ = 3000, 5000, 10⁴ | 9 | `--snapshots (τ/5) 50`, 52 periods (2 warm), 4 seeds | ≤ 20 min |
| SC2 | E8, E33 data | Δβ = 0.1: τ = 2000, 5000; Δβ = 0.05: τ = 5000 | 3 | `--phase-bins 200 --phase-profile`, periods as DR1 for that τ, 4 seeds | ≤ 20 min |
| SC3 | E11 | α-drive, both amplitudes | 25 log-spaced τ/N in [0.1, 50] plus τ = 140, 190, 300, 610, 2900 | as DR1 (`--phase-bins 100`); periods/seeds by the `driven.py` rule | ≤ 30 min per amplitude |
| SC4 | E29 | N = 100; δ = 1, 0.1; r = 0, 0.1 | 12 log-spaced τ/N in [0.05, 20] | `--schedule` 4 pieces, `[current]`, `--flux` off; 4 seeds, ≥ 200 periods and ≥ 2×10⁵ time units | ≤ 15 min |
| SC5 | E31 | one species (α₂ = 0), α₀ = 0.2, ε = 0.5, β₁ = 1 | 12 log-spaced τ/N in [0.05, 20] | `--schedule` 2 pieces with α, `--phase-bins 100 --phase-profile`, 4 seeds | ≤ 15 min |
| SC6 | E17 | static β₀ = 0.275: N = 200 (8 seeds, T as [FP] FK1), N = 50 (8 seeds); also β = 0.265 and 0.285 at N = 200 | — | `--flux` | ≤ 15 min |

Time one task per family first; shrink (fewer seeds, periods or τ) before the long runs if a
family would exceed its row, and say so. Raw run files and snapshots are not tracked by Git.
Snapshot size check before SC1: K·M·N per run (τ = 10⁴: 2000·50·200 = 2×10⁷ characters).

---

## D. Analysis (`cround.py`)

Readers for `[snapshots]`, `[phase_profile]`, `[flux]` and the α schedule header; the locator
and speed fit of A.1; the half-change times and speed fit of A.2; for SC3 the Δ̄(τ), one-lobe A
(`tasep2_exact.lobe_areas`), letters (parabola through 5 points) and D29 onsets (both rules),
using the stage-9 functions copied with markers or re-implemented and checked against TD4/TD8
(K3); for SC4 throughput and jam fraction; for SC5 amplitude and phase lag of J_out by a
one-harmonic fit; for SC6 currents, divergence, curl.

---

## E. Tests (`test_cround.py`)

Kinds: exact / conv / xcheck / sanity / report, as before.

### E.1 The C change
| # | Test | Kind | Pass |
|---|---|---|---|
| G1 | Teaching and compact v1.2 build with `-Wall -Wextra`, no warnings | exact | none |
| G2 | Regression: v1.1 vs v1.2, same arguments and seed, no new options: static N = 200 (R1 args), square wave N = 6 and 200, pulse schedule (stage 10 args), `--method naive` N = 6 | exact | bit-identical (CPU, version, SHA lines excepted) |
| G3 | 5-field schedule with a = positional α ≡ 3-field schedule | exact | bit-identical |
| G4 | `--snapshots`, `--phase-profile`, `--flux` switched on: all pre-existing sections unchanged | exact | bit-identical |
| G5 | Folder-6 B1–B18 with v1.2 (teaching and compact) | exact | all as before |
| G6 | Steady mode: n₁, n₂ counted from each snapshot string = the `[series]` point at the same instant; and = the `t,n1,n2` columns | exact | all equal |
| G7 | Σ_i ρ₁(i, t_j) = stroboscopic ⟨n₁⟩(t_j) of `[phase]` (same for species 2) | exact | 1e-12 |
| G8 | Drive mode with M = all: mean of snapshots at phase j = `[phase_profile]` at j | exact | 1e-12 |
| G9 | N = 6 α-drive (SC0): strobe p(n₁, n₂) and ⟨n_k⟩(t_i) vs exact Floquet of the α-schedule | xcheck | χ²/dof ≤ 2 |
| G10 | N = 6 phase profiles (β-drive and α-drive) vs exact Floquet profiles | xcheck | χ²/dof ≤ 2 |
| G11 | N = 6 bridge schedule (4 pieces, α = 0 pieces) vs exact Floquet | xcheck | χ²/dof ≤ 2 |
| G12 | N = 6 static flux: counts/T vs exact rate × P(n₁, n₂) per state and event | xcheck | χ²/dof ≤ 2 |
| G13 | Flux stationarity: divergence at every state = 0 within 3σ (N = 6 and 200) | sanity | ≥ 99 % of states |
| G14 | Σ over states of in₁ counts / T = J₁ entry current of `[current]` | exact | 1e-12 relative |

### E.2 Physics
| # | Test | Kind | Pass |
|---|---|---|---|
| H1 | Locator check: static R1-type run (N = 200, β = 0.275), x̂ from snapshots vs x(n₁) of [FP] C.4 at the same instants: mean difference and scatter | report | — |
| H2 | **E7:** speed against τ (SC1) with errors, both Δβ; vs MF 0.2833/0.1321, FP 0.289, old D30 0.206/0.278; τ-independence: slope of speed vs 1/τ with error | report | the central number of the stage |
| H3 | Transient: x̂(t) in the first 10 % of the crossing, time to reach the steady speed, vs MF transient ([MF] TM7) | report | — |
| H4 | **E8:** kinematic speeds (SC2) on both sides vs 1 − 2ρ of the measured plateau and vs mean field | report | ratio with error |
| H5 | **E11:** Δ̄(τ/N), A(τ/N), letters, D29 onsets of the α-drive vs the β-drive TD4/TD8 (stage 9, read in place); Δα values | report | table |
| H6 | **E29:** throughput and jam fraction vs τ/N; optimum τ/N for each (δ, r) | report | table |
| H7 | **E31:** amplitude and phase lag of J_out vs τ/N; vs transit time N/0.6 and vs MF | report | table |
| H8 | **E17:** circulation along the boomerang (sum of curl on each leg, LL corner), CP antisymmetry ω(n₁, n₂) vs −ω(n₂, n₁) at β₀; β = 0.265, 0.285 | report | — |

### E.3 Bookkeeping
| # | Test | Pass |
|---|---|---|
| K1 | Copied blocks byte-identical to their named sources | identical |
| K2 | Headers: parameters, schedule with α, SHA-256 of `tasep2.c` v1.2, version | present |
| K3 | Re-implemented stage-9 analysis on stage-9 DR1 data reproduces TD4/TD8 numbers | 1e-10 |
| K4 | Captions from data; txt copies (`tasep2_c.txt`, test and figure scripts); run times logged, 1-h rule kept | identical / present / logged |

**Sensitivity demonstrations** (temp folder only): (1) α per piece ignored in `set_piece_rates`
→ G9 fails; (2) snapshot instant shifted by one event → G6 fails; (3) out₁ counted from the
post-event state → G12 and G13 fail.

---

## F. Reference values

| Quantity | Value | Source |
|---|---|---|
| Old KMC shock speed (n₁ mapping) | 0.206 ± 0.010 (τ = 2000), 0.278 ± 0.006 (τ = 5000) | stage 9 D30 |
| MF front speed after transient | 0.2833 (Δβ = 0.1), 0.1321 (0.05) | [MF] |
| MF quasi-static domain-wall speed | 0.176 (Δβ = 0.1), 0.073 (0.05) | [MF] Part F |
| FP driven drift / Δρ | 0.289 | [FP] F18 |
| Static plateaus N = 200, β₀ = 0.275 | ρ₋ = 0.29657 ± 0.00073, ρ₊ = 0.72373 ± 0.00036 | [FP] F19 |
| Kinematic speeds from them | +0.4069, −0.4475 | 1 − 2ρ |
| D29 onsets, β-drive (one lobe) | linear fit 6.64 ± 0.02 / 7.41 ± 0.12; threshold 9.2 / 25 | stage 9, corrected |
| [YY] letters, β-drive Δβ = 0.1 (τ/N) | 0.70, 0.91, 1.55, 3.12 | stage 9 TD4 |
| One species, α₀ = 0.2, β = 1 (static, large N) | J = α(1 − α) = 0.16, ρ = 0.2, v = 0.6 | exact |

---

## G. Run-time estimates

| Part | Estimate |
|---|---|
| C change + G1–G8, G14 + B1–B18 | ≈ 30 min (mostly the B-suite) |
| SC0 + G9–G13 | ≈ 10 min |
| SC1, SC2 | ≈ 20 + 20 min |
| SC3 | ≈ 2 × 30 min |
| SC4, SC5, SC6 | ≈ 15 min each |
| Analysis, figures, suite | ≈ 15 min |
| **Total** | **≈ 3 h wall, no part above 30 min** |

---

## H. Output, Git, AI log
As stage 12. Products: `data/TS1_shock_speed.csv`, `TS2_kinematic_waves.csv`,
`TS3_entry_drive.csv`, `TS4_bridge.csv`, `TS5_translation.csv`, `TS6_flux_N200.csv`,
`VS*_*.csv`, test report, captions. Commit only after approval at the last stop (one commit for
the C change can be proposed at STOP 1). Propose the the project rules lines then (folder 13, the
new options of `tasep2.c` in §5, validation ladder line). Copy main PNGs to
`figures\13) Two Species - C Round` if approved. One AI_LOG line per session.

## I. Order of work, with stops
1. **(Opus, medium)** Part B in both versions; build; G1–G8, G14, B1–B18 (G5); SC0 and
   G9–G13; K1, K2. **STOP 1:** report, propose the commit of the C change.
2. **(Sonnet, medium)** SC1, SC2; H1–H4; figures TS1, TS2, VS1. **STOP 2.**
3. **(Sonnet, medium)** SC3–SC6; H5–H8, K3, K4; figures TS3–TS6, VS2; captions; full suite;
   txt copies. **STOP 3:** commit after approval.

---

## J. Changes from the earlier plan, caveats, possible extras

**Changes:**
1. Shock positions come from **snapshots analysed in Python**, not from a shock finder in C:
   the C change stays small, and the same snapshots serve the kymograph (E33) and the animation
   (E40) in stage 16.
2. E8 uses a **phase-resolved profile** accumulated in C instead of many snapshots (much less
   output, exact averages).
3. E31 needs no current counter: J_out(t) = β₁⟨τ_N = 1⟩(t) from the phase profile.
4. E17 counters added here (flux loops), so stage 14 compares them with the exact small-N flux.
5. The α amplitude of E11 is calibrated by mean field, not fitted to KMC.

**Caveats:**
- The locator assumes one shock in one species; in the LL corner and during flips it rejects
  the fit (the speed uses the moving part only). Its bias against the n₁ mapping is H1.
- E8 half-change times are blurred by shock motion if the shock is near the site; use only
  sites ≥ 20 sites away from the phase-averaged shock.
- E29 at δ = 0.1 can still jam for long times at short τ; the run length must cover several
  jam times (report the jam fraction and its error).
- Changing `tasep2.c` changes its SHA: older stages' header checks may flag their old files.
  Follow the stage-9 precedent; never rerun or edit an older stage here.

**Possible extras (not in this stage):**
- Shock diffusion constant from the snapshot x̂(t) at fixed rates (direct D for [FP] F18).
- Space-time correlation of the two kinematic waves (do they meet the shock at the times
  [FP] C1 assumed?).
- E29 with unequal green times (asymmetric demand) and the throughput–fairness trade-off.
- E17 under the drive, phase-resolved (flux per phase bin).

**Correction note (2026-12-19, stage 24):** the window-fit shock speed 0.298 (H2) at Δβ = 0.1 is partly an artefact of the wall finder: it follows the
majority species and jumps from the old queue to the new one when the majority flips. With the species fixed, at N = 400: old queue 0.269,
new queue 0.245 (second-class particle). See `24) Two Species Delta-beta Transition/TRANSITION_2SPECIES.md` §7. The text above is unchanged.
