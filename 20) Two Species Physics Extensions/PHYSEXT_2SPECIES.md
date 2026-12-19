# Two-species TASEP: physics extensions — period doubling, bias-field response, Floquet current large deviations, ramp lag, kinetic uncertainty (stage 20)

Status: **done 2026-12-18** (results in Part H; tests 14 pass / 1 fail (U7, explained) / 3 report). Written 2026-12-18. Lean mode (Batur): runs straight through with no STOPs;
it stops only if a core validation test (U1–U6) fails, then reports with a proposed fix. Runs start only after
stages 18 and 19 have finished their KMC (one family at a time, ≤ 14 workers, **normal priority**).
Items P1–P5 come from the thread "Research physics-deepening extensions" (17 Dec). Full precision is not needed
(quick mode); budget ≤ ~2 h wall for the whole stage, every family < 1 h wall.

**Read first:** the project rules; `16) …/DRIVEPROT_B_2SPECIES.md` (**[PB]**: Q_dyn, U_dyn, χ_dyn, families Q1/Q2/IP1,
`--blocks periods`, `--series 20·periods`; result: kinetic-Ising locators fail at N ≤ 400, crossover not transition);
`17) …/EXISTING_2SPECIES.md` (**[EXD]**: `fcs_exact.py` tilted generator A.4, Fano E37, τ_K ∝ N^1.88);
`14) …/EXACTN_2SPECIES.md` (**[XN]**: dense/sparse Floquet maps, spectra); `15) …/DRIVEPROT_A_2SPECIES.md`
(**[PA]**: sine schedule with M pieces, SP1/SP3 loop areas, FDT T_eff); `11) …/MEANFIELD_2SPECIES.md` (**[MF]**).

**Model per step:** step 1 (tools: Fourier/lag/response analysis, tilted-SCGF wrapper, tests U1–U8, timing of one
task per family) **Opus, medium** (new physics code); step 2 (KMC families BF, RP; exact family LD) **Sonnet,
medium**; step 3 (analysis, fits, figures, interpretation, report) **Opus, medium**; commit **Sonnet, low**.

**Throughput plan:** 3×10⁶ events/s per worker (stage 19 rule), ≈ 0.18·N events per time unit at β ≈ 0.275.
Every pool worker sets `OMP_NUM_THREADS=1` (MKL, OPENBLAS) before NumPy. KMC is `tasep2.c` v1.2 **unchanged**.
Folders 6, 11, 14–17 are read-only (reuse by relative path or BEGIN/END COPY blocks).

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `PHYSEXT_2SPECIES.md` | this spec (figures in §F; no separate FIGURES file) |
| `physext.py` | run drivers (BF bias schedule, RP triangle schedule), readers, P1 Fourier analysis, P2 response, P4 lag/area, P5 KUR |
| `scgf_exact.py` | P3: tilted Floquet SCGF λ(s) for J₁, J₋ = J₁ − J₂, J_tot; wraps `17) …/fcs_exact.py` and `14) …/exactn.py` |
| `test_physext.py` | tests U1–U18 → `data/test_report_physext.md` |
| `fig_physext.py` | figures → `data/fig_summary_physext.txt` |

Drive convention (the project rules §2): β₁ = β₀ − Δβ s(t) + h, β₂ = β₀ + Δβ s(t) − h; β₀ = 0.275, α = δ = 1.
Combined symmetry **G** = (A↔B) ∘ (t → t + τ/2) maps the h = 0 drive onto itself; h breaks G.

---

## A. Physics and predictions (written before any run)

### A.1 P1 — period doubling of G-even observables (time-crystal-like response)
G maps m = (n₁ − n₂)/N to −m(t + τ/2) and n_tot = n₁ + n₂ to n_tot(t + τ/2). In a G-symmetric state (drive
"followed") every G-even observable repeats with period **τ/2**: only even harmonics (2ω, 4ω, …) of n_tot.
In the locked state (system stays on one leg for many periods, Q_dyn ≠ 0) G is broken: n_tot acquires an
**odd harmonic at ω** whose sign follows the leg. Per period k: c_j,k = (1/20) Σ_{i=0}^{19} n_tot(t_k + iτ/20)
e^{−2πi j i/20}; projected a_k = Re(c_1,k e^{−iθ*}), θ* = phase that maximises |corr(a_k, Q_dyn,k)|.
- **H1a:** corr(a_k, Q_dyn,k) ≥ 0.8 in magnitude for τ/N below the onset (same Z₂ as Q_dyn, seen in a species-blind observable).
- **H1b:** R(τ) = (⟨|c₁|²⟩ − floor)/(⟨|c₂|²⟩ − floor) ≫ 1 for τ/N ≪ 7, ≲ 1 for τ/N ≫ 8 (Δβ = 0.1); floor = mean |c_j|² for j = 7–9.
- **H1c:** ensemble-mean ⟨c₁⟩ = 0 within 3σ everywhere (G is restored by flips; the doubling is spontaneous).
- **H1d:** sign lifetime ℓ (periods; e-folding of ⟨sgn a_k sgn a_{k+l}⟩) grows with N at fixed τ/N below onset, ∝ τ_K(N)/τ ~ N^0.88 if flips are the static ones.
- **Control:** in-phase drive (IP1) has no G symmetry: c₁ ≠ 0 is forced by the drive, not spontaneous; a_k must not correlate with Q_dyn sign.
Caveat (stated in the report): the response is subharmonic relative to the τ/2 symmetry period, **not** to the drive
period τ; and ℓ is finite at every N. So the claim is "time-crystal-like", not a discrete time crystal.

### A.2 P2 — static bias field h: response susceptibility vs N (Ising-class test)
h is the field conjugate to Q_dyn (kinetic Ising: bias field H_b, Robb et al. 2007). Measured per point:
χ_h = −⟨Q_dyn⟩(h)/h (sign: h > 0 lowers species-1 density, so ⟨Q_dyn⟩ < 0); fluctuation χ_dyn = N var(Q_dyn) at h = 0;
ratio X = χ_h/(N·var Q_dyn) (equilibrium: X = 1/T; compare with [PA] T_eff = 0.189); U_dyn at h = 0 as [PB].
- **H2a (transition):** χ_h has a peak near τ_c/N whose height grows as N^{γ/ν} (2D-Ising-like γ/ν = 7/4 is not expected in a 1D-boundary-driven system; any power with χ²/dof < 3 counts).
- **H2b (crossover, favoured by [PB]):** χ_h is monotone in τ/N (largest in the locked regime, ∝ N·m*²·τ_K-limited), no peak at the onset; growth with N set by τ_K(N).
- **H2c:** linear window: χ_h(h = 0.0025) = χ_h(0.005) within 2σ at N ≤ 100; at N = 400 in the locked regime nonlinearity expected (response saturates at m*) — itself a finite-size signature.
h values ≤ 0.005 < h_s/2 (static MF spinodal h_s = 0.0138, [EXD]).

### A.3 P3 — Floquet tilted generator: current large deviations (exact, N ≤ 8)
Tilted generator L(s): exit-1 rates × e^{s} (rule (c)), exit-2 rates × e^{±s} (rule (d)); one-period map
M(s) = e^{L₂(s)τ/2} e^{L₁(s)τ/2}; SCGF λ(s) = ln μ_max(s)/τ (Barato–Chetrite 2018). Currents: J₁ (validation
against [EXD]), J_tot (G-even), J₋ = J₁ − J₂ (G-odd, the current analogue of Q_dyn; CP maps s → −s, so λ₋ is even in s).
- **H3a:** static and fast drive: λ₋(s) follows the telegraph form λ = −r + √(r² + (sΔJ/2)²) with r = flip rate
  from the spectral gap ([XN] XS16); curvature λ₋''(0) ∝ τ_K grows steeply with N → a kink at s = 0 as N → ∞
  (first-order dynamical phase transition in the s-ensemble, Lazarescu 2017).
- **H3b:** slow drive (τ/N ≫ τ*/N ≈ 7.4–7.9 at N = 6–10, [XN]): λ₋ analytic with small curvature, weakly N-dependent.
- **H3c:** the crossover of λ₋''(0)/N vs τ/N sits near the exact hysteresis sign change τ*/N of [XN].
- J_tot: smooth, sub-Poissonian (F_tot < 1), no N-sensitive kink. (TASEP is irreversible: no Gallavotti–Cohen symmetry; not tested.)

### A.4 P4 — hysteresis area and slow-ramp lag scaling
Triangle drive h(t) of amplitude Δβ = 0.1 (staircase of M = 200 pieces per period, step 0.002 < h_s/6); ramp rate
r = 4Δβ/τ. Lag: h_sw = drive value at the half-period's switch (first zero crossing of m after the drive crosses 0).
Area: A_h = ∮ m dh per period.
- **H4a (MF, verification):** delayed saddle-node bifurcation ⇒ h_sw − h_s ∝ r^{2/3} and A_h − A₀ ∝ ω^{2/3}
  (Jung, Gray, Roy, Mandel PRL 65, 1873 (1990)). MF exponent must be 0.667 ± 0.03 (test U7).
- **H4b (KMC):** r^{2/3} only at fast ramps; at slow ramps noise-activated switching occurs before the spinodal,
  h_sw falls below h_s (Kramers regime) — the crossover ramp rate r_× decreases with N (noise ~ 1/N).
- **H4c (existing data):** fit A ∝ ω^a Δβ^b on [PA] SP3 (sine, 3 amplitudes) and SP1 (square, 6 Δβ) one-lobe areas, N = 100
  (Rao, Krishnamurthy, Pandit 1990 form); square waves have no ramp, so no 2/3 law is expected there.

### A.5 P5 — kinetic uncertainty relation (KUR)
The TUR needs finite entropy production; TASEP has none finite (no reverse hops), so the TUR is inapplicable.
KUR (Garrahan 2017; Di Terlizzi & Baiesi 2019): Var(Q_T)/⟨Q_T⟩² ≥ 1/⟨K_T⟩ with K = all jumps ⇔ **F ≥ J/a**
(a = activity per time). Proven for time-homogeneous Markov chains; under periodic drive it is a numerical observation.
- **H5:** satisfied with a large margin (a ≈ 0.18·N ≫ J, so J/a ~ 10⁻²); margin F·a/J is smallest in the locked-to-drive
  regime (F₁ → 0.7–0.9, [EXD]) and huge in the bistable regime (F₁ ~ 10²). Physical point: bulk hops dominate the activity
  but not the boundary current, so the KUR is loose; reported as a negative-but-informative result.

---

## B. Method

**B.1 Existing data (no runs).** P1: [PB] Q1 (N = 100, Δβ 0.05/0.1, 15 τ/N in [0.5, 30]), Q2 (N 50/200/400, τ/N 3–12),
IP1 (control); series at t_warm + kτ/20 (check alignment, U9). P4c: [PA] SP1, SP3 areas. P5: [EXD] `TE37_fano.csv` plus the
`events` and elapsed-time lines of the same run files (check whether `events` counts the warm-up; if yes subtract with
a·t_warm from a warm-free run, U16).

**B.2 Family BF (P2; also P1 at N ≠ 100).** Schedule `τ τ/2:β₀−Δβ+h:β₀+Δβ−h,τ/2:β₀+Δβ+h:β₀−Δβ−h`, Δβ = 0.1,
h ∈ {0, 0.0025, 0.005}; N ∈ {50, 100, 200, 400}; τ/N ∈ {0.5, 1.21, 2.92, 5.26, 7.06, 9.48, 12.7, 17.1} (= a subset of
[PB] Q1, so N = 100, h = 0 reproduces Q1: U10); 3 seeds (base 2 000 000; inits empty, all1, all2). Run length
T = max(2000 τ, 2 × 2×10⁶·N/200), warm-up ≥ 20 periods and ≥ 5×10⁴·N/200. `--blocks periods` (exact Q_dyn per period).
`--series min(20·periods, 10⁵)` only for h = 0, seed 1 (P1 uses it only where K = 20·periods; caps disk at ≈ 100 MB).
χ_h by CP symmetry from +h only (⟨Q⟩(−h) = −⟨Q⟩(h) exactly); errors = larger of seed scatter and block error.

**B.3 Family LD (P3, exact).** N = 4, 6 dense (`expm`, `eigvals`), N = 8 sparse (ARPACK k = 1 on M(s) as a
LinearOperator with `expm_multiply`). Δβ = 0.1; τ/N: 12 log-spaced in [0.1, 50] plus static; s ∈ [−2, 2] (41 points)
plus ±{1, 2}×10⁻³ for derivatives (Richardson, as [EXD] A.4). Currents J₁, J₋, J_tot. Activity a exactly:
a = Σ_x P_x Σ_{y≠x} W_xy (period-averaged), for P5.

**B.4 Family RP (P4).** Triangle staircase, M = 200 pieces (check the command-line length on Windows, ≈ 5 kB < 32 kB,
in U12), Δβ = 0.1; τ/N: 10 log-spaced in [3, 300]; N = 100, 200 (3 seeds), N = 400 (2 seeds); `--periods 200
--warm-periods 10`, `--series 200·periods` (40 000 samples). MF: [PB] general-schedule wrapper of `rk4_step`/`rhs`
on the same schedule and on the continuous ramp (staircase effect, U8), τ/N 30 points in [3, 3000].

**B.5 Analysis.** P1 per-period FFT of n_tot (20 samples), θ* fit, R(τ/N), ℓ by ACF of sgn a_k; P2 χ_h, χ_dyn, X, U_dyn;
power-law fits by weighted least squares with leave-one-N-out spread; P3 λ(s), λ''(0), telegraph fit (r from the gap, ΔJ
free); P4 h_sw(r), A_h(ω) fits of h_sw = h* + c r^ν and A − A₀ = c' ω^ν' (fast-ramp half of the grid, and all points);
P5 margin F·a/J for J₁ and J_tot.

---

## C. Tests (→ `data/test_report_physext.md`)

| ID | Test | Expected | Type |
|---|---|---|---|
| U1 | `scgf_exact`: λ(0) = 0; λ'(0) = J₁ exact (stage 5) at N = 6 static and τ = 30 | 1e-8 | exact |
| U2 | λ''(0)/λ'(0) reproduces [EXD] Y15 N = 6 Fano values (1.0605, 1.0284, 0.7748) | 1e-4 relative | exact |
| U3 | CP check: λ₋(s) = λ₋(−s); λ for J₂ tilt = λ for J₁ tilt | 1e-9 | exact |
| U4 | N = 6: dense vs sparse λ(s) at 3 (s, τ) | 1e-8 | xcheck |
| U5 | BF schedule with h = 0 vs `--drive` (same seed) | bit-identical summary | exact |
| U6 | Fourier analysis on synthetic series (known c₁, c₂, white noise): recovered R and θ* | within 2σ | conv |
| U7 | MF lag exponent on the continuous ramp | 0.667 ± 0.03 | theory |
| U8 | MF staircase (M = 200) vs continuous ramp: h_sw | difference < 5 % | conv |
| U9 | P1 series alignment: sample times = t_warm + kτ/20 | exact | exact |
| U10 | BF N = 100, h = 0 reproduces [PB] Q1 ⟨\|Q_dyn\|⟩ at the 8 shared τ/N | within 3σ | xcheck |
| U11 | ⟨Q_dyn⟩(h = 0) = 0 and ensemble ⟨c₁⟩ = 0 (H1c) | within 3σ | symmetry |
| U12 | RP command line accepted; schedule echo in the header equals the input | exact | exact |
| U13 | sign of χ_h positive at all points (h > 0 favours species 2) | all > 0 or within 2σ of 0 | physics |
| U14 | H2c linearity χ_h(0.0025) vs χ_h(0.005) | report (per N, per τ) | report |
| U15 | KMC Fano (stage 17 EX1, N = 6) vs exact λ''(0)/λ'(0) for J_tot | within 2σ | xcheck |
| U16 | activity a from KMC events vs exact a at N = 6 | within 1 % | xcheck |
| U17 | H1a–H1d, H2a/H2b, H3a–H3c, H4b, H5 verdicts | report | report |
| U18 | P4c exponents a, b with χ²/dof | report | report |

Failed core test (U1–U6) → stop and report; others: continue and report (Batur 16:26 rule).

---

## D. Runs and run time (14 workers, normal priority, plan 3×10⁶ events/s per worker)

| family | item | runs | est. CPU | longest task | est. wall |
|---|---|---|---|---|---|
| existing | P1, P4c, P5 | 0 | — | — | ≈ 5 min (I/O) |
| LD | P3 (+P5 exact) | 117 sweeps (3 N × 13 τ × 3 currents, 45 s-values each) | ≈ 1 h (N = 8 dominates) | ≈ 2 min | ≈ 10 min |
| MF | P4 | 30 orbits × 2 | minutes | — | ≈ 2 min |
| BF | P2 (+P1) | 4 × 8 × 3 × 3 = 288 | ≈ 5.7 h (N = 400: 4.3 h) | ≈ 330 s (N 400, τ/N 17.1) | ≈ 30 min |
| RP | P4 | (2 × 3 + 2) × 10 = 80 | ≈ 1.2 h (N = 400: 48 min) | ≈ 580 s (N 400, τ/N 300) | ≈ 12 min |
| total | | 368 KMC + exact | ≈ 8 h CPU | | **≈ 1 h compute; ≈ 1.5 h with build, tests, figures** |

Time the longest task of each family first. If BF would exceed 1 h wall: drop h = 0.005 at N = 50, 100 first, then
N = 400 to the 5 points τ/N ≥ 5.26; report the change. Raw runs not tracked by Git.

---

## E. Reference values

| Quantity | Value | Source |
|---|---|---|
| onset τ_c/N (Δβ 0.1) | 8.10, 7.26, 6.64, 6.37, 6.22 (N 50–400) | [EXD] E18 |
| P_sw = ½ at τ/N (Δβ 0.1) | 9.5, 8.9, 8.4, 8.1, 8.0 (N 50–400) | [PB] E35 |
| ⟨\|Q_dyn\|⟩ (N 100, Δβ 0.1) | ≈ 0.32 (τ/N ≤ 1), 0.046 (τ/N 30); dip at 1.2–1.6 | [PB] |
| U_dyn, χ_dyn | no common crossing, no peak at onset (N ≤ 400) | [PB] |
| static flip time τ_K | 5.6×10³ (N 100), 2.1×10⁴ (N 200), ∝ N^1.88 | [PB], [EXD] |
| MF static spinodal h_s | 0.0138 | [EXD] E20 |
| exact hysteresis sign change τ*/N | 7.9 → 7.4 (N 6–10) | [XN] |
| N = 6 exact Fano (Y15) | 1.0605, 1.0284, 0.7748 | [EXD] |
| F₁ (KMC, N 200) | 261 ± 38 static; min ≈ 15 at τ/N 1.7; 0.7–0.9 at τ/N ≥ 35 | [EXD] E37 |
| FDT effective temperature | T_eff = 0.189 | [PA] E41 |
| MF onset τ_c/N (Δβ 0.1) | 5.823 (abrupt) | [MF] |
| saddle-node lag / area exponent | 2/3 | Jung et al. 1990 |

---

## F. Figures (PNG 300 dpi, bands not bars, captions from `data/fig_summary_physext.txt`)

Main (4, extension budget): **PX1** R(τ/N) and |corr(a, Q_dyn)| for Δβ 0.05/0.1 (N = 100) with IP1 control, inset-free;
second panel ℓ vs N. **PX2** χ_h and χ_dyn vs τ/N for N = 50–400 (log y), onset band from [EXD]. **PX3** λ₋(s) at fast /
near-onset / slow drive (N = 8) with telegraph fit; second panel λ₋''(0)/N vs τ/N for N = 4, 6, 8. **PX4** h_sw − h_s vs r
(log–log) for MF and KMC N = 100/200/400 with slope-2/3 guide line.
Appendix: PX5 A ∝ ω^a Δβ^b collapse (SP1/SP3); PX6 KUR margin F·a/J vs τ/N (exact + KMC).

---

## G. Changes, caveats, possible extras

**Choices made:** (1) P2 uses Δβ = 0.1 only and CP symmetry instead of ±h runs. (2) P1 at N ≠ 100 only where the capped
series still has 20 samples per period (τ/N ≳ 3); the ordered side comes from [PB] Q1 (N = 100). (3) P3 at N ≤ 8 (6561
states); N = 10 (59 049) left out for cost. (4) P4 uses a triangle staircase (no C change) and Δβ = 0.1 only. (5) P5 uses
existing KMC data plus exact N ≤ 8; no reverse rates. (6) Figures listed here, not in a separate FIGURES file. (7) U6 reference corrected (Batur, 18 Dec, "go U6"): for n_tot ∝ cos(2πi/K − θ₀) the DFT gives c₁ = (A₁/2) s e^{−iθ₀}, so the expected θ* is −θ₀ (mod π), not +θ₀; the tolerance is the spec's "within 2σ" with a jackknife error on θ* (first run used +θ₀ and an invented fixed 0.05, measured θ* + θ₀ = −0.015 ± 0.010). (8) BF τ/N grid = the [PB] Q1 values 0.5, 1.2, 2.9, 5.2, 7.0, 9.3, 12.5, 16.7 (the B.2 list 1.21 … 17.1 is not exactly a Q1 subset; Q1 values keep U10 at equal τ). (9) [PB] Q2 is Δβ = 0.05 at N = 50, 200 (τ/N 5–20), not N 50/200/400 at Δβ 0.1 as in B.1 (stage-16 STOP 2 change); P1 at N ≠ 100 uses Q2 and BF. (10) MF ramp orbits with BDF (sparse analytic Jacobian, rtol 1e-9) instead of the RK4 wrapper: RK4 at dt 0.1 needs 3×10⁶ steps per period at τ/N = 3000. h_sw = ramp clock Δβ tri(t/τ) at the zero of m (MF staircase, continuous and KMC alike), so the 0.002 staircase steps do not quantise h_sw. (11) LD: full s-grid at N = 8 too (timed ≤ 3 min per task), plus one near-onset point τ*/N (XS15z) for N = 6, 8. (12) BF memory cap (resource change): tasep2 keeps per block the (n₁, n₂) histogram (G = (N+1)(N+2)/2 cells) plus both profiles, 8(G + 2N) bytes per block; one block per period needs 26 GB at N = 400, τ/N = 0.5, and the first BF launch exhausted the 32 GB of RAM (runs failed with "out of memory"). Rule: blocks = periods where 8(G + 2N)·periods ≤ 0.8 GB, else k periods per block (periods rounded up to a multiple of k, < 0.1 % longer) and the h = 0 runs write 20 samples per period, from which Q_dyn per period is the Riemann mean ([PB] riemann_Q). Affected: N = 100 τ/N 0.5; N = 200 τ/N ≤ 2.9; all N = 400. ⟨Q⟩(h) (χ_h) is unaffected; N⟨Q²⟩, U and ⟨|Q|⟩ at those points carry the 20-sample discretisation (checked by U10 at N = 100, τ/N 0.5 against [PB] Q1 exact blocks). (13) Run headers: the folder-6 working copy of tasep2.c was changed to v1.3 by the stage-21 session (18 Dec, uncommitted); the exe that ran is the unchanged v1.2 build (exe_sha256 9a8a4580…), so headers record the SHA of the committed v1.2 source (git HEAD).

**Caveats:** (1) [PB] already found that Binder/χ_dyn locators fail at N ≤ 400; P2 may confirm a crossover rather than
find a class — that is a valid result. (2) N ≤ 8 cannot show a true kink; P3 gives trends with N only. (3) The KUR
for time-periodic driving is not proven; P5 is a numerical observation. (4) The time-crystal language needs the caveat
of A.1. (5) Throughput on 14 workers is uncertain by ±50 % (stage 16 ran faster than plan at high priority).

**Possible extras:** N = 10 sparse for P3 (≈ 1 h CPU); small reverse rate q to test the periodic-drive TUR (Koyuk–Seifert;
needs a C change); P6 rigidity (spectral gap vs N, mostly stage 14 reuse); P2 at Δβ = 0.05; ramp at Δβ = 0.05.


---

## H. Results (18 Dec) — numerical observations

Runs: LD 123 exact sweeps (18 min wall), MF 60 ramp orbits + 6 size-check orbits, BF 288 KMC runs (18 min wall, after the memory-cap
rerun, G(12)), RP 80 KMC runs (4 min wall); existing data P1 (64 stage-16 points), P4c (stage-15 SP1/SP3), P5 (629 stage-9/17 rows).
Every family stayed under 1 h; no drop of spec D was needed. Products in `data/`: `LD_scgf.csv`, `LD_derivs.csv`, `P3_telegraph_fits.csv`,
`MF_ramp.csv`, `MF_ramp_Ncheck.csv`, `P1_fourier_existing.csv`, `P1_fourier_bf.csv`, `P2_bias_response.csv`, `P4_ramp_kmc.csv`,
`P4c_area_fit.csv`, `P5_kur_kmc.csv`, `verdicts_physext.txt`, `test_report_physext.md`, `fig_summary_physext.txt`.

**P1 (period doubling).** The projected first harmonic a_k of n_tot carries the Q_dyn sign (corr 0.18–0.82 below onset at Δβ 0.1, against
≤ 0.06 for the in-phase control; ⟨c₁⟩ = 0 within 2.5σ at all 60 anti-phase points). H1a (≥ 0.8 below onset) is **not supported**: the
correlation is *largest above onset* (0.88–0.98), where it comes from the per-period response delay (a late switch shifts both Q_k and the
phase of n_tot), not from a broken symmetry. R ≫ 1 below onset (5–7) and < 1 only at τ/N ≥ 12.5–16.7 (H1b partly), but R also contains
slow-noise power at ω. The sign lifetime ℓ does **not** grow with N (BF τ/N 5.2: 4.8, 7.8, 6.0, 3.4 periods for N 50–400; H1d not
supported). Reading: the n_tot subharmonic is a slaved image of Q_dyn, not an independent time-crystal-like order.

**P2 (bias field).** χ_h is positive everywhere (U13) and **non-monotonic in τ/N with its maximum at τ/N = 2.9, not at the onset**
(43, 82, 149, 200 for N = 50–400, ∝ N^≈0.75), a deep minimum at τ/N = 1.2 (the [PB] |Q| dip), and an N-independent plateau χ_h ≈ 15–20 in
the followed regime. No peak at τ_c/N (H2a not supported; H2b crossover, with the structure set by the locked-state flip dynamics). The
linear window breaks at N ≥ 200 in the locked regime (χ(0.0025)/χ(0.005) = 1.49 and 1.83 at τ/N 2.9; H2c). The response/fluctuation ratio
X = χ_h/(N⟨Q²⟩) = 4.9–5.7 in the locked regime for N ≤ 200, close to 1/T_eff = 5.3 of the stage-15 FDT analysis, rising to 7–8.6 in the
followed regime: an FDT-like relation holds for the period-averaged order parameter where the dynamics is two-state-like.

**P3 (current large deviations, exact N ≤ 8).** Static λ₋''(0) = 0.288, 0.433, 0.619 (N = 4, 6, 8) grows with the inverse CP-odd gap
(H3a); the telegraph form fits λ₋(s) on |s| ≤ 1 to ≈ 1 % with free r, but the fitted r is ≈ 5× gap/2 (with r fixed by the gap the rms
is 5 %): the slow flip carries the curvature but the s-dependence is not purely two-state at N = 8. Slow drive: λ₋''(0) = 0.153, 0.154,
0.151 (N-independent, H3b supported). The crossover (log-midpoint) sits at τ/N = 16.4–16.6 for all N, about twice the exact hysteresis
sign change τ*/N = 7.5–7.9 (H3c not supported as stated; the drop starts near τ/N ≈ 3–5). J₁: λ'(0) equals the exact current to
1e-12 and the N = 6 Fano values of stage 17 are reproduced (U1, U2).

**P4 (ramp lag).** MF h_s(N) = 0.013792 for N = 50, 100, 200. The MF lag scales as **h_sw − h_s ∝ r^0.508 ± 0.001**, not r^{2/3} (U7 failed):
at fixed τ it grows as N^{1/2} (ratios 1.49, 1.45 per doubling of N; `MF_ramp_Ncheck.csv`). Hypothesis consistent with both: after the fold
the domain wall must cross the system at a speed ∝ (h − h_s), so (h − h_s)² ∝ r N, i.e. lag ∝ (rN)^{1/2}; the saddle-node 2/3 law would need
the escape time to dominate the transit time, which at N ≥ 50 it does not. KMC: h_sw at fixed τ/N is nearly N-independent (0.027, 0.030,
0.031 at τ/N 300 for N 100–400), as (rN)^{1/2} = (4Δβ/(τ/N))^{1/2} predicts, and lies below the MF value (0.043) — noise-assisted early
switching that weakens as N grows; it never falls below h_s on the grid (H4b only partly: the Kramers regime h_sw < h_s is not reached at
τ/N ≤ 300). Switching probability per half rises from 0 (τ/N 3) to 1 (τ/N ≥ 39). P4c: A ∝ ω^a Δβ^b gives a = −0.43 ± 0.07, b = 1.60 ± 0.11
(square) and a = −0.95 ± 0.11, b = 2.33 ± 0.23 (sine) but χ²/dof = 511 and 156: a single power law does not describe the areas.

**P5 (KUR).** F a/J ≥ 1 everywhere: minimum 121 for J₁ and 12.6 for J_tot over 629 KMC points; exact N ≤ 8 margins 8–20. The bound is loose
because the activity is dominated by bulk hops (a ≈ 0.27 N) that do not cross the boundary. KMC activity agrees with the exact one at N = 6
to < 0.1 % (U16).

**Tests (data/test_report_physext.md): 14 pass / 1 fail / 3 report / 0 not tested.** U7 failed (MF exponent 0.508, explained above as a
physics result, not a numerical error: U8 shows the staircase and continuous ramps agree to 0.13 %, and the BDF orbits are converged).
