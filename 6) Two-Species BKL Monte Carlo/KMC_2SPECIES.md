# Two-species TASEP (bridge model) with BKL kinetic Monte Carlo (C): specification

Read `BKL_METHOD.md` first; this file adds only what is specific to the two-species model.
Covers workplan items A4 (constant rates) and A7 (square-wave drive). The exact references for
every test are in `EXACT_2SPECIES.md`, cited below as **[EX2]**; the one-species files are
`KMC_1SPECIES.md` (cited as [K1S]) and `EXACT_1SPECIES.md` ([EX]).

Three code files are produced for this stage:
1. teaching version of the simulation (working folder),
2. compact final version (final folder; identical results for the same seed),
3. a validation figure script (Python) producing Parts H and I.

The program of [K1S] is **not** reused: the state is ternary and the event structure differs.
What is reused unchanged is `Mersenne Twister/` and the measurement and error machinery
(Parts E–F below follow [K1S] Parts D–E).

---

## A. Model

Open lattice of N sites, τ_i ∈ {0, 1, 2}: 0 = empty, 1 = species 1 (moves right), 2 = species 2
(moves left); site 1 is the left end. Rules, rates and the driving protocol are **defined once**
in [EX2] Part 0 — do not restate them here, read them there, so that the two codes cannot drift
apart. In the article α₁ = α₂ = γ₁ = γ₂ = δ = 1 and only β₁, β₂ vary.

The code must nevertheless keep all seven rates as independent parameters: tests B6–B8 need
α₂ = 0, α = 10⁶ and δ ≠ 1, and the [EPSZ] extension scans δ.

---

## B. Events and data structures

Each bond i = (i, i+1) is in **at most one** of three mutually exclusive states, because the
three bulk conditions on (τ_i, τ_{i+1}) are disjoint:

| list | condition | rate |
|---|---|---|
| `hop1[]` | (τ_i, τ_{i+1}) = (1, 0) | γ₁ |
| `hop2[]` | (τ_i, τ_{i+1}) = (0, 2) | γ₂ |
| `swap[]` | (τ_i, τ_{i+1}) = (1, 2) | δ |

So a **single** index map `pos[i]` plus a tag `kind[i] ∈ {none, hop1, hop2, swap}` suffices, with
the same O(1) append / swap-with-last removal as [K1S] Part B.

Four single boundary events:

| event | present if | rate |
|---|---|---|
| entry of species 1 at the left | τ₁ = 0 | α₁ |
| entry of species 2 at the right | τ_N = 0 | α₂ |
| exit of species 1 at the right | τ_N = 1 | β₁ |
| exit of species 2 at the left | τ₁ = 2 | β₂ |

**Total rate**

    R = γ₁·n_hop1 + γ₂·n_hop2 + δ·n_swap
        + α₁·[τ₁=0] + α₂·[τ_N=0] + β₁·[τ_N=1] + β₂·[τ₁=2]

**Selection.** With u₂ ∈ [0,1), x = u₂·R: walk the four boundary events first (subtracting each
present rate), then the three class blocks; inside a class take `list[(int)(x/rate)]`, which is
uniform over that class. Guard against the index n_class from round-off. Keep the classes
separate even when all the rates are 1 — merging them is a premature optimisation that breaks
tests B6–B8.

**Local update.** A bulk event on bond i changes sites i and i+1: recheck bonds i−1, i, i+1 and,
if i = 1 or i+1 = N, the boundary flags at that end. A boundary event changes site 1 (or N):
recheck bond 1 (or N−1) and the flags at that end. Never rebuild the whole list.

**R > 0 always**: an empty lattice still allows both entries. Counters must be 64-bit.

---

## C. Measurements

As [K1S] Part C, with the two-species additions. All time-weighted unless stated.

- **Density profiles** ρ₁(i), ρ₂(i) (hole density follows); lazy per-site accumulation.
- **Currents** J₁ = (exits of species 1)/T, J₂ = (exits of species 2)/T. Entries must agree with
  exits within errors (test B9). Optionally the bond currents of [EX2] B.4.
- **Joint distribution p(n₁, n₂):** time-weighted histogram on an (N+1)×(N+1) grid. This is the
  article's central object ([YY] Figs. 1, 3).
- **Folded histogram** [p(n₁,n₂) + p(n₂,n₁)] / 2 — the average, so it stays normalised. At large N the run is *not* ergodic on the run time
  scale — the flip time between the two symmetry-related states grows exponentially with N
  ([EFGM-L]) — so a single run samples one lobe only. [EPSZ] fold the histogram for exactly this
  reason, using the rigorous finite-N symmetry of [EX2] §0.1. Output both.
- **Configuration histogram** for N ≤ 8 (3⁸ = 6561): time-weighted probability of every
  configuration, for test B4. Index as in [EX2] B.1, c = Σ τ_i 3^{i−1}.
- **Conditioned profiles ρ_{n₁}(i):** time-weighted average of [τ_i = 1] over the periods when
  the lattice holds exactly n₁ particles of species 1 **and** n₁ > n₂ (the article restricts the
  average to one leg of the boomerang; [YY] Fig. 2 and the sentence above it).
- **Time series** n₁(t), n₂(t) on a uniform time grid (default 10⁴ points) for the error analysis.

Initial configuration: empty lattice by default; record it in the header. For large-N runs in
the broken regime also offer `--init all1` and `--init all2`, and check that the folded
histogram does not depend on the choice (it must not, within errors).

---

## D. The drive (the part no steady-state test can validate)

Switch times t_s = k·τ/2, k = 1, 2, 3, …  Procedure, exactly as `BKL_METHOD.md` §5.1 and
[YY] Sec. II:

1. draw Δt with the current R;
2. **if t + Δt > t_s:** accumulate measurements up to t_s, set t = t_s, apply **no event**,
   switch β₁ ↔ β₂, recompute R, and draw a fresh Δt;
3. otherwise apply the event normally.

This is exact (memorylessness), not an approximation — say so in a comment, or someone will
later "fix" it.

Keep an integer period counter plus the time within the current period; do not accumulate t over
10⁹ events and take `fmod` (`BKL_METHOD.md` §10).

### D.1 Phase-resolved sampling — two estimators, and they are not the same

| estimator | definition | matches |
|---|---|---|
| **stroboscopic** | the **instantaneous** configuration at t_i = i·τ/100, i = 0…99 | the exact Floquet P(t_i) of [EX2] E.2 |
| binned | Δt-weighted average over the bin [t_i, t_{i+1}) | `BKL_METHOD.md` §6, smoothed over τ/100 |

`BKL_METHOD.md` §6 prescribes the binned one; the exact reference and [YY]'s own wording
("averages at 100 time values t_i = iτ/100") are the stroboscopic one. **Implement both.** Use
the stroboscopic estimator for Δ̄, for the hysteresis loop and for test B10; report the binned
one alongside, and quote their difference as the size of the smoothing. This is the same
instantaneous-vs-time-weighted trap as [K1S] test K13 — state the convention in the CSV header.

### D.2 Derived quantities

Δ̄ and the hysteresis area A exactly as [EX2] E.3 and the project rules §2 (100 phase bins,
i = 0…99, divide by 100).

---

## E. Warm-up and run length

Results must not depend on the warm-up; always check by doubling it.

- **Static, small N (≤ 8):** relaxation is fast; the slowest rate is |Re λ₂| of L, available
  exactly from [EX2]. Use t_warm ≥ 20/|Re λ₂|.
- **Static, large N at β₀ = 0.275:** this is near the transition, where the slow mode is the
  wandering of the shock and the flip between the two lobes. The flip time grows **exponentially**
  with N ([EFGM-L] Fig. 4), so at N = 200 the run will not flip at all. Do not treat a
  non-flipping run as unconverged; fold the histogram instead (Part C) and state the run time.
- **Driven:** discard whole periods (20 by default) and measure over whole periods, which are
  the natural blocks (`BKL_METHOD.md` §7).

**Measured run-length guidance** (reference implementation, N = 6, α = δ = 1, β = 0.275;
1 MCS = N² = 36 events, [YY] Sec. II):

| events | MCS | rms relative error of P(c) | max relative error |
|---|---|---|---|
| 10⁵ | 2.8×10³ | 0.169 | 0.675 |
| 10⁶ | 2.8×10⁴ | 0.053 | 0.244 |
| 10⁷ | 2.8×10⁵ | 0.016 | 0.059 |

The scaling is the expected 1/√(events). 10⁷ events is enough for a clean figure TC1 and costs
seconds in C. Driven, at τ = 30 and Δβ = 0.1, measured max_i |⟨n₁⟩(t_i) − exact|:
0.054 (2×10³ periods), 0.012 (2×10⁴), 0.009 (2×10⁵) — consistent with the per-bin statistical
error 1.7/√(periods) and a max over 100 bins.

---

## F. Errors

Exactly as [K1S] Part E: block averaging with the τ_int-based block length, 20 independent
seeds for final numbers, autocorrelation of n₁(t), every reported number with an error bar.
Two additions:

- Whole drive periods are the blocks for every driven quantity.
- Near β₀ = 0.275 the slow mode is the shock position, so τ_int is large and the naive error is
  badly optimistic. The honesty test (B13) must be run **at the working point β = 0.275**, not at
  a comfortable one — this is the two-species analogue of [K1S]'s choice of the coexistence point.

Pass criteria for single numbers (3σ), for independent many-point sets (χ², dof reduced by the
constraints) and for correlated profiles (Hotelling's T² over the B block profiles) are taken
over unchanged from [K1S] Part G, including the "no single point beyond 4σ" addition.

---

## G. Validation tests

Parameter points:
- **symmetric working point:** α₁ = α₂ = γ = δ = 1, β₁ = β₂ = 0.275, N = 6 and 8
- **asymmetric (first half-period at Δβ = 0.1):** β₁ = 0.175, β₂ = 0.375
- **β = 1 line:** α = δ = 1, β₁ = β₂ = 1
- **one-species limit:** α₂ = 0, α₁ = 1, β₁ = 0.275
- **[EFGM-L] Fig. 2 points:** α = δ = 1, β = 0.1 (hd-ld) and β = 0.333 (ld-ld), N = 256
- **article:** N = 50…400, β₀ = 0.275, Δβ = 0.05 and 0.1

| # | Test | Reference | Pass criterion |
|---|---|---|---|
| B1 | RNG | `mt19937ar.out` (already passed as K1) | identical output |
| B2 | N = 1 | one site is both ends, so only the four boundary events exist. Exactly: P₀ = 1/(1 + α₁/β₁ + α₂/β₂), P₁ = (α₁/β₁)P₀, P₂ = (α₂/β₂)P₀, J₁ = α₁P₀, J₂ = α₂P₀. At α = 1, β₁ = β₂ = 0.275: P = (0.120879120879, 0.439560439560, 0.439560439560), J₁ = J₂ = 0.120879120879 | within 3σ |
| B3 | Currents and profiles, N = 6 and 8, symmetric point | [EX2] D.1: J = 0.148156268043 and ⟨n₁⟩ = 2.401433699944 at N = 6; ρ₁(i) listed there | J within 3σ; profile by T² |
| B4 | **Full configuration distribution, N = 6** | [EX2] Part B, all 729 probabilities | χ² with dof = 728 (they sum to 1); report counts beyond 3σ against the expected 0.27 % (≈ 2 of 729) and beyond 4σ against 0.046. **Primary gate:** Hotelling's T² on p(n₁,n₂), using only the **28 reachable cells** (n₁ + n₂ ≤ N, i.e. C(N+2,2) = 28 at N = 6), dof reduced by 1 for normalisation; needs B > 28 block histograms |
| B5 | Asymmetric point, N = 4, 6, 8 | [EX2] D.2 | J₁, J₂ within 3σ |
| B6 | **β = 1 closed form** | [EX2] A.1: J_N = (N+1)/(2(2N+1)), e.g. 7/26 at N = 6 | within 3σ at N = 2, 4, 6, 8 |
| B7 | **α₂ = 0 reduction** | [EX2] D.3 / [EX] Part A | J within 3σ; ⟨n₂⟩ = 0 exactly (no species-2 event may ever fire) |
| B8 | **Every event class exercised with its own rate.** Run the listed point, *and* a second with γ₁ ≠ γ₂ (e.g. 1.2 and 0.8) so the two hop classes differ too — the point below leaves γ₁ = γ₂ = 1, which the earlier wording "all seven rates distinct" did not deliver | exact solver at (α₁,α₂,β₁,β₂,δ) = (0.7, 1.3, 0.4, 0.9, 0.6), γ = 1: at N = 6, J₁ = 0.177683773165, J₂ = 0.161695012412, ⟨n₁⟩ = 3.040974473001, ⟨n₂⟩ = 1.986956016058; at N = 4, J₁ = 0.182823836754, J₂ = 0.171247626500 | J₁, J₂ within 3σ; profiles by T² |
| B9 | Conservation and symmetry | entry current = exit current for each species; at β₁ = β₂, ⟨n₁⟩ = ⟨n₂⟩ and J₁ = J₂ within errors; ρ₂(i) = ρ₁(N+1−i) | within 3σ / T² |
| B10 | **Drive, phase-resolved, N = 6** | [EX2] E.4: Δ̄ and ⟨n₁⟩ at t = 0, τ/4, τ/2, 3τ/4 for τ = 10, 30, 60, 120 at Δβ = 0.1 | Δ̄ and each ⟨n₁⟩(t_i) within 3σ, stroboscopic estimator |
| B11 | **CP identity under drive** | ⟨n₁⟩(t + τ/2) = ⟨n₂⟩(t) ([EX2] §0.1, fact 2) | within 3σ at N = 6 **and at N = 200** — the only drive check that works at the article's sizes. **Caveat:** the identity holds for the true periodic state, which is the average over *both* symmetry-related lobes. At large N a run that never crosses between them samples one lobe only and will fail B11 for a physical reason, not a coding one. Before concluding anything, confirm the run is ergodic over the period (the folded and unfolded histograms must agree within errors). At the article's parameters the drive itself carries the system across — [YY] Figs. 3 and 7 show loops spanning both legs — but at small τ or very large N it may not |
| B12 | Convergence | error of J, and of ⟨n₁⟩(t_i), vs run length | slope −1/2 on log–log |
| B13 | Warm-up independence and honesty of the error bars | 20 seeds at β = 0.275, N = 100; scatter vs quoted errors; block plateau vs 2τ_int Var/T | χ² over 19 dof inside the 99.73 % interval |
| B14 | Initial-condition independence | empty vs all1 vs all2, folded histogram, N = 100 | T² on the folded p(n₁,n₂) |
| B15 | Rejection-based cross-check | `--method naive` (`BKL_METHOD.md` §9) | J within 3σ; profile by T²; record attempts, rejections, CPU time |
| B16 | Flags change nothing | same seed with and without `--cond`, `--profile-blocks` | bit-identical output |
| B17 | Reproducibility | same seed twice | bit-identical apart from the recorded CPU time |

**B10 and B11 are the reason this stage exists.** B1–B9 are steady-state quantities, and
`BKL_METHOD.md` §2 shows those stay correct even with a wrong waiting time and would not notice
a sign error in s(t), an off-by-one half-period, or a mis-binned phase.

**Correction (2026-11-29): B10 and B11 do not have the same reach.** An earlier version of this
spec said a scratch build with the half-periods exchanged must fail both. It fails only B10.
Exchanging the half-periods replaces the drive by itself shifted by τ/2, so the periodic state
becomes P′(t) = P(t + τ/2) — verified exactly, 6.7×10⁻¹⁵ — and the CP identity
⟨n₁⟩(t + τ/2) = ⟨n₂⟩(t) is invariant under that shift. B11 therefore **cannot** detect a phase or
sign error in the drive; it tests the drive's CP *structure*, not its phase. B10 sees it
immediately (Δ⟨n₁⟩ = 1.088 at t₀ and t_{τ/2}).

So demonstrate the sensitivity with **two** scratch builds, as [K1S] does once for K13:
1. half-periods exchanged → must fail B10, pass B11, pass B3;
2. a fault that breaks the CP structure (e.g. β₂ left at β₀, undriven) → must fail both B10 and
   B11, and still pass B3.

---

## H. Published figures to reproduce (validation script)

Reference images in `Ref Figures/`.

| # | Original | Parameters | What must match |
|---|---|---|---|
| F9 | [EFGM-L] Fig. 2: density profiles | α = δ = 1; β = 0.1 (hd-ld) and 0.333 (ld-ld); run **shorter than the flip time**, otherwise the profiles symmetrise. **N is not stated in the caption**; the axis runs to 250, and [EFGM] Figs. 4b–5b use N = 256, so take N = 256 and say so. Note also that [EFGM] Fig. 4b uses β = 0.3, not 0.333, for the Monte Carlo ld-ld panel | flat bulk; hd-ld has ρ₂ > ½ > ρ₁; ld-ld has both < ½ |
| F10 | [EFGM-L] Fig. 3: time series of J₂ − J₁ | α = δ = 1, β = 0.15, N = 80 | visible flips, sign changes |
| F11 | [YY] Fig. 1: p(n₁,n₂) | N = 200; (β₁,β₂) = (0.285,0.285), (0.275,0.275), (0.265,0.265), (0.265,0.285) | boomerang shape; contours at 75 % and 25 %; the three symmetric panels must differ visibly |
| F12 | [YY] Fig. 2: shock profiles ρ_{n₁}(i) | N = 100, α = 1, β = 0.2675, n₁ = 30…80, restricted to n₁ > n₂ | error-function shapes; n₁ < 40 and n₁ > 70 deviate |
| F13 | [YY] Figs. 4–6: Δ̄ vs τ, and Δ̄/N vs τ/N | N = 200, Δβ = 0.05 and 0.1; then N = 50…400 | extrema near τ = 140, 190, 300, 610; collapse in τ/N |
| F14 | [YY] Figs. 7–8: hysteresis loop and area | N = 200, τ = 500…5000 | figure-eight; large-scale hysteresis from τ ≈ 5N |

F11 is the first real target of this stage; F13 and F14 are the core of the article reproduction
(workplan B9) and may lag. Note in the F11 caption that the exact solver cannot resolve the three
symmetric panels at N ≤ 12 ([EX2] F.2) — that contrast is the point of the ceiling slide.

---

## I. Presentation figures (KMC side)

| # | Slide | Figure |
|---|---|---|
| TK1 | Two species: BKL | ρ₁(i), ρ₂(i) at N = 6 and 8, dots with a shaded ±1σ band, over the exact lines of TE1 |
| TK2 | Two species: BKL | p(n₁,n₂) heat map at N = 6 |
| **TC1** | **Two species: comparison** | **P_BKL(c) against P_exact(c) for all 729 states, log–log, with the y = x line.** One panel; this is the headline verification figure. Dynamic range 6.9×10⁻⁵ … 4.0×10⁻² ([EX2] D.1), i.e. 2.8 decades |
| TC2 | Two species: driven | ⟨n₁⟩(t), ⟨n₂⟩(t) over one period at N = 6, τ = 30, Δβ = 0.1: KMC dots on the exact lines of TE4 |
| TK3 | Ceiling / large N | p(n₁,n₂) at N = 200, β = 0.275, next to the N = 6 panel of TK2 |

TC1 and TC2 go in `7) Comparison of BKL and Exact (Two Species)/`.

**Figure standard: see [EX2] §G.0, which applies in full to this stage too.** These are journal
figures, not plots; the crops in `Ref Figures/` are the visual standard, and our panels must be
directly comparable to the published ones. In particular: `PRES_RC`; PNG at 300 dpi; dots for
KMC, lines for exact; **no error-bar lines or caps** — uncertainty as light shaded bands; no
numbers or text inside the plot area (parameters go to the caption lines of
`data/fig_summary_2species.txt`); inward ticks on all four sides; viridis, never jet; legible in
greyscale.

Two that matter here: every p(n₁,n₂) panel (TK2, TK3, F11) uses **contours enclosing 75 % and
25 % of the total probability**, as [YY] Fig. 1, not a bare heat map — otherwise F11 cannot be
compared with the original at all. TC1 is log–log with equal aspect and a thin unlabelled y = x
line.

---

## J. Interface and output

```
tasep2 N alpha1 alpha2 beta1 beta2 delta t_warm T seed
       [--gamma1 g] [--gamma2 g]
       [--drive beta0 dbeta tau] [--periods P] [--warm-periods W] [--phase-bins 100]
       [--init empty|all1|all2] [--method bkl|naive] [--series k]
       [--config-hist] [--cond] [--profile-blocks M] [--out file.csv]
```

Output CSV: `#` header lines with N, all seven rates, the drive parameters, t_warm, T (or the
number of periods), the seed, the initial condition, **the phase-resolved estimator used
(stroboscopic or binned)**, the program version and the compile flags; then sections for J₁ and
J₂ (mean, error, entry and exit counts), ρ₁(i), ρ₂(i), p(n₁,n₂), the folded histogram, the
configuration histogram (`--config-hist`, N ≤ 8), the conditioned profiles (`--cond`), the
phase-resolved ⟨n₁⟩(t_i), ⟨n₂⟩(t_i), Δ₁²(t_i), Δ₂²(t_i), Δ̄ and A, the n₁(t), n₂(t) series
(`--series k`), event counts, rejected attempts (naive only) and run time.

Build as the project rules §3: `gcc -O2 -std=c11 -Wall -Wextra -o tasep2 tasep2.c
"../Mersenne Twister/mt19937ar_lib.c" -lm`. Never `-ffast-math`.
