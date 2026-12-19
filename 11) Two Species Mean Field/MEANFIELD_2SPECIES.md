# Two-species TASEP: mean-field and domain-wall theory (stage 11, first extension)

Stage 11 is the first extension of the project (extension group G4 of the plan: E1 static mean
field, E2 time-dependent mean field, E3 domain-wall theory). It also closes workplan item A6
("static mean-field phase diagram, root finding"), which was skipped, and the
"mean-field (static, time-dependent, BVP profile); domain-wall" item of the project rules §6 C.

**Read first:** the project rules; `5) Two-Species TASEP Exact/EXACT_2SPECIES.md` (**[EX2]**: Part 0
model and CP symmetry, Part D reference values, Part E Floquet); `8) Two Species Large N/
LARGEN_2SPECIES.md` (**[L2S]**); `9) Two Species Large N Driven/DRIVEN_2SPECIES.md` (**[DS]**);
`4) One-Species Shock/SHOCK_1SPECIES.md` (**[SH]**, domain-wall theory for one species).
Figures: the companion file **`MEANFIELD_FIGURES.md`** (**[MFF]**).

**References** (PDFs in the main project folder, `../../` from this folder; never copy them):
- **[EFGM-L]** Evans, Foster, Godrèche, Mukamel, PRL 74, 208 (1995): Eqs. (2)–(3), Fig. 1 (the
  mean-field (α, β) phase diagram at q = 1).
- **[EFGM]** same authors, J. Stat. Phys. 80, 69 (1995): Sec. 3, Eqs. (3.1)–(3.16); Figs. 4a, 5a
  (mean-field profiles, N = 32); Fig. 8 (mean-field hysteresis in α at q = 0.5).
- **[AHR]** Arndt, Heinzel, Rittenberg, J. Stat. Phys. 90, 783 (1998): Sec. 1 (mean-field phases
  A–D, symmetric solution unstable below β = 1/3), Sec. 2 (β_crit = 0.275 ± 0.001 at α = 1;
  Table I: β_crit for other α), Sec. 4 and App. C (CP-breaking term h, h_crit = 0.2281 at β = 0.1
  "obtained in mean field", Fig. 20 mean-field phase diagram at h = 0.1).
- **[BE]** Blythe & Evans (2007), Sec. 2.2 (lattice and continuum mean field, domain walls).
- **[PSS]** Popkov, Salerno, Schütz, PRE 78, 011122 (2008): mean field gets the sawtooth state
  qualitatively but misplaces the transition frequency (correlations neglected).
- **[YY]**, **[YT]** as in the project rules.

**What this stage is, and is not.** Mean field (MF) neglects all correlations and all noise. It is
deterministic: no flips between the two broken states, no period-to-period scatter. It therefore
**cannot** produce the spread Δ̄ of [YY] Figs. 3–6; that needs the Fokker–Planck stage (group G5).
It **can** produce: the phase diagram, plateau densities, currents, effective entry rates, the
mean loops ⟨n₁⟩(t), ⟨n₂⟩(t), the hysteresis area A(τ), a locking transition τ_c, and the drift
velocity of a domain wall. The comparison with the exact solution and with our Monte Carlo
(BKL) data is the main product. The three-way comparison KMC / MF / Fokker–Planck comes after G5;
here we only establish that MF is comparable with both references and how far off it is.

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `MEANFIELD_2SPECIES.md` | this file |
| `MEANFIELD_FIGURES.md` | figures TM1–TM7, VM1–VM3 ([MFF]) |
| `meanfield.py` | library and run driver (Parts B–D) |
| `test_meanfield.py` | tests M1–M50 (Part E), report `data/test_report_meanfield.md` |
| `fig_meanfield.py` | figures of [MFF], captions `data/fig_summary_meanfield.txt` |
| `Ref Figures/` | only new crops (EFGM-L Fig. 1, AHR Fig. 20); the EFGM Fig. 4, 5 crops are already in `8) Two Species Large N/Ref Figures/` — read them there, never copy |
| `figures/`, `data/` | as in stages 8–10 |

**Rules.**
- **Python only** (the project rules §3: everything except the KMC is Python). No C code and **no new
  KMC runs** in this stage. KMC and exact data of earlier stages are read **in place**.
- **Interpreter:** python.org Python 3.12 on the PC (the project rules §3), NumPy, SciPy, matplotlib.
- **Imports (read-only):** `5) Two-Species TASEP Exact/tasep2_exact.py` (v1.1) and
  `1) One-Species TASEP Exact/tasep1_exact.py` (v1.0), imported by path the same way folder 5
  imports folder 1. Functions used: `article_rates`, `build_generator`, `steady_state`,
  `steady_state_lu`, `observables`, `solve`, `floquet`, `floquet_schedule`, `lobe_areas`,
  `site_values`, `cp_permutation`; `tasep1_exact.current`, `density_profile`,
  `large_N_limits`. **Never edit these files from this stage.** If one needs a change, stop and ask.
  (Design choice: the exact solver is a validated library, too large to copy; the stage-9 copy
  rule is kept for the small helpers below.)
- **Copies (verbatim, with markers):** from `8) Two Species Large N/largeN.py` v1.3:
  `read_output`, `table`, `quantity`, `stat`, `hval`, `p_matrix`, `profile`, `cond_profiles`,
  `pool`, `pooled_scalar`, `p_plus`; from `8) …/fig_largeN.py` v1.1: `PRES_RC`, `plt_setup`,
  `outline`, `square_axes`, `letter`, `letter_above`, `mpl_color`. Markers exactly as in [DS]
  Part 0: `# BEGIN COPY from "8) Two Species Large N/<file>" v<version>, function <name>; do not
  edit here` … `# END COPY`. A copied block is never modified here (test M45).
- **Hysteresis lobes:** always `tasep2_exact.lobe_areas` (the the project rules §2 rule: split at the
  diagonal crossings). One definition for exact, KMC and MF.
- **Parallel runs (Windows):** `multiprocessing.Pool`, workers = max(1, os.cpu_count() − 2),
  every entry point under `if __name__ == "__main__":`. One task = one (family, N, Δβ, τ, IC).
  Deterministic results: the output of a task must not depend on the number of workers (M48).

---

## A. Physics and definitions

### A.1 Lattice mean field (any α, β, γ, δ)

Model and labels as [EX2] Part 0 (species 1 enters at site 1 with α₁, exits at site N with β₁;
species 2 enters at N with α₂, exits at 1 with β₂; swap 12 → 21 with δ; hops γ₁, γ₂).
Mean field replaces every pair average by a product ([EFGM] Eq. 3.1). With p_i = ⟨τ_i = 1⟩,
m_i = ⟨τ_i = 2⟩, h_i = 1 − p_i − m_i:

    species-1 bond current  J1_i = p_i (γ₁ h_{i+1} + δ m_{i+1}),            i = 1 … N−1
    species-2 bond current  J2_i = m_{i+1} (γ₂ h_i + δ p_i)   (leftward across bond i, i+1)
    boundaries              J1_0 = α₁ h_1,   J1_N = β₁ p_N,   J2_N = α₂ h_N,   J2_0 = β₂ m_1
    dp_i/dt = J1_{i−1} − J1_i,          dm_i/dt = J2_i − J2_{i−1},          i = 1 … N

This is [EFGM] Eqs. (3.3)–(3.5) with q = δ and general γ. Unknowns: 2N. For N = 1 the system is
**identical** to the exact master equation (one site has no correlations): this is a free exact
test (M9, M28). At δ = 2, α = β = γ = 1 the exact state is the uniform product measure
([EX2] A.1, test E13), so mean field is exact there too: p_i = m_i = 1/3 (M10).

### A.2 Closed form for δ = γ = 1 (N → ∞)

With δ = γ = 1 the bulk decouples: species 1 sees species 2 as holes, J1_i = p_i (1 − p_{i+1}).
Each species is a one-species TASEP; the coupling is only through the effective entry rates
([EFGM-L] Eq. 3; [EFGM] Sec. 3.1):

    α₁* = J₁ / (J₁/α₁ + J₂/β₂),        α₂* = J₂ / (J₂/α₂ + J₁/β₁).

(Derivation: J₁ = α₁(1 − p₁ − m₁) = α₁*(1 − p₁) and J₂ = β₂ m₁.) With the one-species mean-field
current J(a, b) = a(1−a) if a < b, a < 1/2 (LD); b(1−b) if b < a, b < 1/2 (HD); 1/4 if
a, b ≥ 1/2 (MC); a(1−a) on a = b < 1/2 (coexistence), the self-consistency is
J₁ = J(α₁*, β₁), J₂ = J(α₂*, β₂). Solution branches:

| Branch | Content | Closed-form facts at α₁ = α₂ = 1, β₁ = β₂ = β |
|---|---|---|
| symmetric | J₁ = J₂, α* = αβ/(α+β) ([EFGM] 3.12–3.14) | LD for β < 1, MC for β ≥ 1; **unstable below β = 1/3** ([AHR] Sec. 1) |
| ld-ld (asymmetric) | both LD, J₁ ≠ J₂ | with u² = J₂/J₁: (u − 1)(βu² + (β−1)u + β) = 0, so the asymmetric roots exist only for β < 1/3 (pitchfork at β = 1/3); valid while both α* < β |
| hd-ld ("HL") | species 1 HD: J₁ = β₁(1−β₁); species 2 LD: α₂* = 1 − sqrt(1 − β₁) (for α₂ = 1) | exists for β < β_HL = 1 − s², s⁴ + s³ = 1: **β_HL = 0.328956393296** |

So at α = 1 mean field has: MC (β ≥ 1), symmetric LD (1/3 < β < 1), ld-ld (0.328956 < β < 1/3:
the "tiny regime" TR of [YY], [EFGM-L] "appears as a line"), hd-ld (β < 0.328956). **The exact /
Monte Carlo transition is at β_crit = 0.275 ± 0.001** ([AHR] Sec. 2; our stage 5 F6). Mean field
therefore places the transition about 0.054 too high, and **β₀ = 0.275 of [YY] lies deep in the
mean-field broken phase**. This shift is a result to show, not a bug (M3, M16).

### A.3 How mean field is compared with the exact and KMC results (CP symmetrisation)

At finite N the exact stationary state is CP-symmetric ([EX2] 0.1) and the long KMC runs sample
both legs of the boomerang. Mean field instead sits in **one** of the two mirror broken states.
The comparable mean-field quantity is the **CP average of the two mirror stable states** (weights
1/2 each, exact by CP):

    static:  X_sym = ½ [X(state) + X(S·state)]     (S as [EX2] 0.1)
    driven:  n₁,sym(t) = ½ [n₁(t) + n₂(t + τ/2)],   n₂,sym(t) = ½ [n₂(t) + n₁(t + τ/2)]

The driven formula uses that S·x(t + τ/2) is also a periodic orbit ([EX2] 0.1, fact 2). For a
"following" orbit (one that already obeys x(t + τ/2) = S x(t)) the average changes nothing. **Every
comparison table reports both the raw mean-field value and the symmetrised one.** What the
symmetrisation cannot repair: mean field has no weight in the LL corner and no transition paths
between the legs.

### A.4 Domain-wall theory (DWT) and velocities

For a one-species shock with plateaus ρ_L (left) and ρ_R (right), currents J = ρ(1 − ρ):

    drift       V = (J_R − J_L) / (ρ_R − ρ_L) = 1 − ρ_L − ρ_R        (= β − α* for ρ_L = α*, ρ_R = 1 − β)
    diffusion   D = (J_L + J_R) / (2 (ρ_R − ρ_L))                      ([SH] Part B; validated there to ≈ 2 %)
                (wall hop rates J_R/Δρ and J_L/Δρ; D is their mean. Corrected 2026-12-16, factor 1/2,
                see [SH] Part B: the earlier text had no factor 2 in the denominator)
    kinematic (collective) velocity of a small density signal:  v_c(ρ) = 1 − 2ρ

For species 1 on the n₁ > n₂ leg, ρ_L = α₁* and ρ_R = 1 − β₁, with α₁* from A.2 evaluated with the
current rates (quasi-static assumption: species 2 has relaxed). The shock moves right (species-1
domain shrinks) if V > 0. After a drive switch from (β₀ − Δβ, β₀ + Δβ) to (β₀ + Δβ, β₀ − Δβ), the
quasi-static prediction for the speed of the wall is V = β₁ − α₁* with the new rates (Part F).

Expected roles (hypotheses, from the analysis in the project chat):
- V is proportional to Δβ (≈ 0.176 at Δβ = 0.1, ≈ 0.073 at Δβ = 0.05).
- v_c does not depend on Δβ to first order (≈ 0.40 in the species-1 LD region, −0.45 in the HD
  region, 0.70 for species 2 at β₀ = 0.275).
- The KMC onset of hysteresis by the linear-fit rule (stage 9 D29, one lobe: 6.64 ± 0.02 at Δβ = 0.1,
  7.41 ± 0.12 at Δβ = 0.05; both lobes 6.58 and 6.64; corrected 2026-12-16, was "6.6 for both Δβ")
  depends only weakly on Δβ; the threshold rule (A/N² > 0.01: 9.2 and 25) does. Which time scale does mean
  field reproduce? That is the physics question of Part E.5.

### A.5 Observables (same definitions as the project rules §2 and [DS])
- Static: ρ₁(i), ρ₂(i), J₁, J₂ (exit currents), n_k = Σ_i ρ_k(i), α₁*, α₂*, phase label.
- Driven: n₁(t_i), n₂(t_i) at t_i = iτ/100 (i = 0 … 99; s = +1 for i < 50, time origin at the
  switch to s = +1, as `tasep2.c`); dynamic order parameter **Q = (1/τ)∮(n₁ − n₂)dt** (integrated
  on the fine time grid, not only at the 100 phase points); one-lobe area |A| from the symmetrised
  loop (`lobe_areas`, mean of |A₁| and |A₂|, as stage 9 TD8); loop amplitude max_i|n₁,sym − n₂,sym|.
- No spread Δ̄ (mean field has no fluctuations). Do not compute a "spread" from the two mirror
  orbits; it would be a meaningless number.

---

## B. Static mean field: numerics

### B.1 Closed form (`closed_form(a1, a2, b1, b2)`)
Return **all** solution branches (symmetric, ld-ld pair, hd-ld pair, MC) with labels, J₁, J₂, α₁*,
α₂*, bulk densities, and a validity flag for every condition of A.2 ([EFGM] 3.13, 3.16). Root
finding: `scipy.optimize.brentq` for 1D problems (hd-ld: α₂* from J₂ = α₂*(1 − α₂*)), `fsolve`
with several starting points plus a final `brentq` polish for the 2D ld-ld system; verify every
returned solution by back-substitution (residual ≤ 1e-13). Use the analytic u-equation of A.2 as
an independent check at α = 1 (M3).

### B.2 Lattice right-hand side and Jacobian
`rhs(x, N, r)` vectorised (no Python loop over sites), returning dx/dt and the bond currents.
`jacobian(x, N, r)`: analytic, `scipy.sparse` (each J1_i, J2_i depends on 4 variables; nnz ≈ 12N).
Check against a central finite difference (M14).

### B.3 Fixed points — three independent routes (they must agree, M13)
1. **Newton** (Ch. 1–2): solve rhs(x) = 0 with the sparse Jacobian (`spsolve`), damped (halve the
   step until the residual decreases; clip to 0 ≤ p, m, p + m ≤ 1), stop at ‖rhs‖∞ < 1e-13.
   Starting guesses from the closed form (step or flat profiles with the branch's bulk densities).
   Newton also converges to **unstable** states; that is needed for the symmetric state below
   β = 1/3.
2. **ODE relaxation** (Ch. 6): RK4 of Part C until ‖rhs‖∞ < 1e-12. Reaches stable states only.
3. **Symmetric subspace:** relaxation with projection x ← ½(x + S x) after every step (reaches the
   symmetric state even when it is unstable; slow, used only as a check of route 1 at N ≤ 50).

### B.4 Stability
Eigenvalues of the Jacobian at each fixed point: dense `numpy.linalg.eigvals` for 2N ≤ 400; for
larger N, `scipy.sparse.linalg.eigs` (k = 6, 'LR') checked against dense at N = 100–200 (M15).
Classify stable (all Re λ < −1e-10), unstable (some Re λ > 1e-10), marginal. Report the leading
eigenvalue and whether its eigenvector is CP-odd (‖S v + v‖ ≈ 0) or CP-even.

### B.5 Finite-N mean-field instability locus β_sym(N)
At α = 1: the β where the leading eigenvalue at the symmetric fixed point crosses zero, by
`brentq` on β ∈ [0.05, 0.40] (xtol 1e-7) for N = 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 30, 50, 100,
200, 400. Compare with the exact finite-N loci of stage 5 (TE6 Binder crossings, read
`5) …/data/TE6_binder_crossings_vs_delta.csv` in place, δ = 1 rows) and with β_crit = 0.275 (M16).

### B.6 Continuum boundary-value problem (Ch. 7)
Continuum limit of A.1 for δ = γ = 1 (per species, lattice units): J = ρ(1 − ρ) − ½ dρ/dx, i.e.
dρ/dx = 2[ρ(1 − ρ) − J] on x ∈ [0, N+1] with ρ(0) = α*, ρ(N+1) = 1 − β ([BE] Sec. 2.2;
reservoir sites 0 and N+1). Solve with `scipy.integrate.solve_bvp` with J as an unknown parameter
(collocation; plain forward shooting is unstable and is **not** to be used), outer 2D root
finding on (J₁, J₂) through α₁*, α₂*. State the boundary-site convention in the code and the
report; compare with the lattice Newton solution (M17).

### B.7 Mean-field phase diagram (α, β), symmetric rates
Boundaries by root finding: MC/LD: αβ/(α + β) = 1/2; LD/ld-ld: the pitchfork (existence of an
asymmetric root of the 2D system, bracket by bisection on β at fixed α); ld-ld/hd-ld: α₁* = β on
the asymmetric branch. α from 0.05 to 2 (≥ 80 points, denser near 0), β from 0.01 to 2.
Overlay with [EFGM-L] Fig. 1 (M5).

---

## C. Time-dependent mean field: numerics

### C.1 Integrator (Ch. 6)
Classical RK4, fixed step. **Every switch time and every phase point is a step boundary:**
dt = τ/(100 k), k = ceil(τ/(100 dt_max)), dt_max = 0.1 (M27 decides; if dt_max = 0.1 fails, use
0.05 and update the run-time table). Assert in the code that no step straddles a switch (an
RK4 step across a discontinuity of the rates drops to first order: sensitivity demonstration 3).
Cross-check against `scipy.integrate.solve_ivp(method="DOP853", rtol=1e-12, atol=1e-14)` integrated
piecewise between switches (M27). Rates per half-period: s = +1 for t ∈ [0, τ/2):
β₁ = β₀ − Δβ, β₂ = β₀ + Δβ; then the reverse (as `tasep2.c` and [EX2] 0).

### C.2 Periodic orbit
Iterate whole periods from an initial condition until the stroboscopic residual
‖x(t + τ) − x(t)‖∞ < 1e-9, with at least 3 periods and at most T_max = max(50 τ, 2×10⁵) time
units. Record the number of periods used and the final residual. Not converged at T_max (expected
only within ±5 % of τ_c: critical slowing down) → flag "not converged" in the product and the
report; never drop the point silently.

### C.3 Initial conditions and classification (two ICs at every τ)
- **L** (locked candidate): the static hd-ld fixed point at β₀ (species 1 dominant).
- **S** (symmetric): the symmetric fixed point at β₀ plus a CP-odd perturbation of 1e-6.
Classify each converged orbit: **following** if |Q| < 1e-6 N and ‖x(t+τ/2) − S x(t)‖∞ < 1e-7;
**locked** if |Q|/N > 0.02; otherwise "intermediate" (flag). If L and S converge to different
orbits, record **coexistence** (mean-field hysteresis in τ) — report it, do not resolve it.

### C.4 Locking threshold τ_c
For each (N, Δβ, β₀): bracket τ_c from the grid (last locked / first following point from IC L),
then bisection on τ/N to a bracket width of 0.005 (Δβ = 0.1) or 0.02 (Δβ = 0.05). Report the
bracket, the periods used at both ends, and whether IC S gives the same bracket.

### C.5 Floquet multipliers (optional, M33; Ch. 12)
At converged following orbits near τ_c: leading multipliers of the linearised period map by
matrix-free Arnoldi (`scipy.sparse.linalg.eigs`, `LinearOperator`, matvec = central finite
difference of one period with ε = 1e-6 relative, k = 3). Expected: the leading CP-odd multiplier
reaches 1 at τ_c (pitchfork of periodic orbits). τ_c from μ₁(τ) = 1 (`brentq`) is a second
estimate of C.4.

### C.6 Domain-wall front tracking in mean-field profiles
Front position x_f(t) = argmax over the bulk (sites 6 … N−5) of the gradient g_i = p_{i+1} − p_i,
refined to sub-site accuracy by the parabola through g_{k−1}, g_k, g_{k+1}; valid only if
g_k > 0.05 (a front exists). Front speed = slope of a least-squares fit (Ch. 4) of x_f(t) over the
window where the front is at least 20 sites from both ends. **Validate the tracker first** on a
one-species shock (M41) before using it on two species.

### C.7 Apparent speed (the stage-9 D30 estimator applied to mean field)
Apply the D30 estimator to the mean-field n₁(t): x_s = (ρ₊N − n₁)/(ρ₊ − ρ₋), ρ₋ = 0.3006,
ρ₊ = 0.7241, keep 0 < x_s < N, fit |slope| between 30 % and 70 % of each half-period's
excursion. **Use the stage-9 code itself:** find the estimator in `9) …/driven.py` (or
`test_driven.py`); if it is a standalone function, copy it with markers (M45); if not,
re-implement it from [DS] Part F and the PD2 caption and test it on the stage-9 DR8 data: it must
reproduce 0.206 ± 0.010 (τ = 2000) and 0.278 ± 0.006 (τ = 5000) from those files (M43a). Only
then apply it to mean-field trajectories (sampled every 2 time units, as DR8).

---

## D. Data read in place (comparison targets)

| Source (read in place) | Quantities | Used by |
|---|---|---|
| exact solver (folder 5), N = 1 … 10 | J₁, J₂, ⟨n_k⟩, ρ_k(i), Floquet ⟨n_k⟩(t_i) | M9, M10, M19–M21, M28, M36 |
| [EX2] Part D tables (D.1, D.2), E.4 | fixed numbers (copy them into the test, cite) | M19, M20, M36 |
| `5) …/data/TE6_binder_crossings_vs_delta.csv` | exact finite-N transition loci (δ = 1) | M16, TM4 |
| `5) …/data/F7_flip_time.csv` | not used here (flips are absent in MF; mention only) | — |
| `8) …/data/R6_*_b1_*.csv` (β = 1), `R6_*_b0.275_*` (α₂ = 0), `VL1_kmc_vs_exact_anchors.csv` | J vs N for the β = 1 line and the one-species reduction | M12, M25 |
| `8) …/data/R1_N200_*.csv` (β = 0.265, 0.275, 0.285; (0.265, 0.285)) | J₁, J₂, ⟨n_k⟩, ⟨\|n₁ − n₂\|⟩, p(n₁, n₂) | M23 |
| `8) …/data/TL2_cond_N100_b0.2675.csv` and `R2_N100_b0.2675_*` | ρ₋, ρ₊ (the [L2S] L13 definitions: sites 11…25 and 76…90, n₁ = 45…60), p(n₁) on the leg | M24, M26 |
| `9) …/data/DR7_*` (static (0.175, 0.375), (0.225, 0.325), N = 200, 5 seeds) | J₁, J₂, ⟨n₁⟩, ⟨n₂⟩ | M22 |
| `9) …/data/TD8_area_N200.csv` | KMC one-lobe A/N² vs τ/N, both Δβ (with errors) | M37, TM5 |
| `9) …/data/TD7_loops_N200.csv` | KMC loops, τ = 500 … 5000 | M38, TM6 |
| `9) …/data/test_report_driven.md` rows D29, D30 | onsets; shock speeds | M39, M43 |
| `9) …/data/DR8_*` | n₁(t) series for the D30 estimator check | M43a |

Read with the copied readers; never write into another stage's folder. If a file is missing,
stop and report its path (do not rerun KMC).

---

## E. Tests (`test_meanfield.py`, report `data/test_report_meanfield.md`)

Five kinds of criterion, fixed before running:
- **exact** — identity, must hold to round-off (tolerance stated);
- **conv** — numerical convergence (a stated trend or order);
- **xcheck** — agreement with the independent chat-side prototype values of Part F within the
  stated tolerance; a failure means **one of the two codes is wrong**: find out which, report both,
  never tune to match;
- **sanity** — a loose band that only catches gross code errors (it is **not** a physics verdict);
- **report** — a number with its comparison, in the report and the caption, no pass/fail.

### E.1 Closed form (N → ∞)
| # | Test | Kind | Pass |
|---|---|---|---|
| M1 | One-species J(a, b): the four regimes, continuity across a = 1/2, b = 1/2, a = b | exact | 1e-15 |
| M2 | Every returned branch satisfies its own equations (back-substitution) on a 40 × 40 (α, β) grid | exact | residual ≤ 1e-13 |
| M3 | At α = 1: pitchfork at β = 1/3 (asymmetric roots appear below it, u-equation of A.2); β_HL = 1 − s², s⁴ + s³ = 1 | exact / xcheck | 1e-10; β_HL = 0.328956393296 |
| M4 | CP map: closed_form(a2, a1, b2, b1) = species-swapped closed_form(a1, a2, b1, b2), all branches | exact | 1e-14 |
| M5 | (α, β) phase diagram vs [EFGM-L] Fig. 1 crop | report | visual overlay (check figure); state that the PRL figure is read by eye |
| M6 | AHR Fig. 20 (h = 0.1) and h_crit = 0.2281 at β = 0.1 (optional): **first read [AHR] Eqs. (1.2)–(1.3) for the definition of h.** If h is an exit-rate (or entry-rate) asymmetry that `closed_form` can express, reproduce Fig. 20 and h_crit; else skip and say why | xcheck / report | h_crit within 1e-3 if implemented |
| M7 | [AHR] Table I β_crit(α) (exact/MC) vs mean-field β_HL(α) and β_sym(α) | report | table and TM1 overlay |

### E.2 Lattice mean field, static
| # | Test | Kind | Pass |
|---|---|---|---|
| M8 | Telescoping: Σ_i dp_i/dt = J1_0 − J1_N, Σ_i dm_i/dt = J2_N − J2_0 for random states (N = 1, 7, 50) | exact | 1e-14 |
| M9 | N = 1 equals the exact master equation (stationary): three rate sets incl. α₁ ≠ α₂, δ ≠ 1 | exact | 1e-12 |
| M10 | δ = 2, α = β = γ = 1: fixed point p = m = 1/3 at N = 2, 5, 20, 50, and = exact uniform measure (E13) | exact | 1e-12 |
| M11 | α₂ = 0: m ≡ 0 is invariant; species-1 profile equals an independent one-species mean-field code path (scalar recursion p_{i+1} = 1 − J/p_i with J found by `brentq` on the exit condition) at N = 10, 100, 1000; closed form equals `tasep1_exact.large_N_limits` | exact | 1e-12; 1e-14 |
| M12 | β = 1 line (α = 1, δ = 1): lattice MF J(N) vs exact (N+1)/(2(2N+1)) and KMC R6, N = 50 … 400; both → 1/4 | conv / report | MF and exact → 1/4 (report the relative deviation vs N) |
| M13 | Newton = ODE relaxation = symmetric-subspace route, where applicable: hd-ld at 0.275 (N = 200), symmetric at 0.275 (Newton vs route 3, N = 20, 50), LD at 0.40, MC at β = 2, D.2 rates (0.175, 0.375) | exact | ‖Δx‖∞ ≤ 1e-10 |
| M14 | Analytic sparse Jacobian vs central finite difference (N = 7, 50; random interior states) | exact | rel. 1e-7 |
| M15 | Stability at N = 200: hd-ld stable; symmetric at 0.275 unstable with one CP-odd unstable mode; symmetric at 0.40 stable; `eigs` vs dense agree | exact / report | eigenvalues 1e-8; leading eigenvalue reported |
| M16 | β_sym(N) locus (B.5) for N = 2 … 400 | xcheck / conv / report | prototype values (Part F) within 1e-4; β_sym(N) → 1/3 (|β_sym(400) − 1/3| < 1e-5); compare with TE6 loci and 0.275 |
| M17 | Continuum BVP vs lattice Newton at N = 100, 200, 400, 800 (δ = γ = 1; β = 0.275 hd-ld, 0.40 LD, β = 2 MC) | conv | |J_BVP − J_lat| decreasing ∝ 1/N or faster; bulk profiles within 0.01 away from 5 boundary sites at N ≥ 400 |
| M18 | [EFGM] Figs. 4a (β = 0.333, ld-ld) and 5a (β = 0.1, hd-ld), mean field at N = 32, q = 1: our lattice MF profiles p, m, h vs the crops (`8) …/Ref Figures/EFGM_fig4.png`, `EFGM_fig5.png`) | report (+ sanity) | check figure; bulk values read from the crop (state the reading uncertainty); sanity: |Δ| ≤ 0.03 in the bulk |

### E.3 Mean field against the exact solution
| # | Test | Kind | Pass |
|---|---|---|---|
| M19 | N = 2 … 10, β = 0.275: J, ⟨n⟩, ρ₁(i) — raw symmetric state, raw broken state(s), CP-symmetrised — vs exact (D.1 values at N = 4, 6, 8) | xcheck / report | N = 6 prototype values within 1e-6 (Part F); report error vs N |
| M20 | D.2 rates (0.175, 0.375), N = 4, 6, 8: J₁, J₂, ⟨n₁⟩, ⟨n₂⟩ vs exact | xcheck / report | N = 6 prototype within 1e-6 |
| M21 | Smallest N with mean-field bistability at β = 0.275 vs the exact AHR order parameter ln[P(0)/P(1)] > 0 for all N ≤ 12 ([EX2] F.2) | report | statement: mean field breaks the symmetry from N = 5 at 0.275 (β_sym(5) = 0.2978 > 0.275), the exact state never does |

### E.4 Mean field against the KMC (data read in place)
| # | Test | Kind | Pass |
|---|---|---|---|
| M22 | DR7 static asymmetric, N = 200: J₁, J₂, ⟨n₁⟩/N, ⟨n₂⟩/N vs lattice MF (species-1-dominant state, no symmetrisation: the KMC state is explicitly broken) | report + sanity | sanity: J₁ within 5 %, J₂ within 20 %, ⟨n₁⟩ within 10 %, ⟨n₂⟩ within 35 % |
| M23 | R1 static N = 200 (0.265, 0.275, 0.285 and (0.265, 0.285)): J₁ + J₂, ⟨n₁ + n₂⟩, ⟨\|n₁ − n₂\|⟩ vs CP-symmetrised MF | report | state that MF is in its broken phase at all three β while KMC is not at 0.285 |
| M24 | TL2 plateaus (N = 100, β = 0.2675, [L2S] L13 definitions): ρ₋ (KMC) vs α₁* (MF), ρ₊ vs 1 − β | report | prototype: α₁* = 0.29819, 1 − β = 0.7325; KMC 0.3006, 0.7241 (stage 8). This explains [L2S]'s "ρ₋ ≠ β" as the effective entry rate — say so only if the numbers support it |
| M25 | One-species reduction (α₂ = 0, β₁ = 0.275) and β = 1 anchors: MF as a third column next to exact and KMC (VL1 product) | report | — |
| M26 | DWT stationary test: from R2 (N = 100, 0.2675) the leg-conditioned P(n₁) mapped to x_s; ln P(x_s) slope vs V/D of MF-DWT (prototype V = −0.0307, D ≈ 0.47; corrected 2026-12-16, factor 1/2, see [SH] Part B; was 0.93) | report | report both slopes; a large mismatch is the expected sign that MF drift is not the KMC drift at the transition |

### E.5 Time-dependent mean field
| # | Test | Kind | Pass |
|---|---|---|---|
| M27 | RK4 order: error vs dt over one period from the hd-ld state (N = 50, τ = 100, Δβ = 0.1; aligned steps dt = τ/(100k), k = 3, 5, 10, 20, 40, i.e. dt = 0.333 … 0.025) against DOP853; switch-alignment assertion active | conv / xcheck | fitted order 4.0 ± 0.3 (prototype 4.12); max error in n₁(t_i) at dt = 0.1 ≤ 1e-7 particles (prototype 3.2e-8) |
| M28 | N = 1 driven: MF periodic state = exact Floquet state (dense `scipy.linalg.expm` of the 3 × 3 generators from `build_generator(1, r)`; ARPACK cannot do n = 3) at τ = 1, 10, 100 | exact | 1e-10 |
| M29 | Periodic orbit: stroboscopic residual < 1e-9; particle balance ∮(J_in − J_out)dt = 0 per species | exact | 1e-8 relative |
| M30 | CP: following orbits obey x(t + τ/2) = S x(t); for locked orbits, S x(t + τ/2) integrated from its own start is again periodic (mirror orbit) | exact | 1e-7 |
| M31 | Limits at N = 200: τ → 0 (τ = 0.5, 1, 2): orbit amplitude → 0 and Q/N → the static hd-ld value at β₀ (prototype 0.568935543 = n₁/N − n₂/N of Part F; corrected 2026-12-16, was the rounded 0.56893; tolerance 5e-9); τ → ∞ (τ = 10⁴, 2×10⁴): end-of-half-period state → static asymmetric fixed point | conv | trend monotone; difference at τ = 2×10⁴ ≤ 1e-3 N |
| M32 | Locking threshold τ_c/N at N = 200 | xcheck | Δβ = 0.1 in [5.70, 5.92] (prototype 5.75–5.875); Δβ = 0.05 in [31.5, 33.6] (prototype 32.0–33.1) |
| M33 | (optional) Floquet multiplier μ₁(τ) of following orbits; τ_c from μ₁ = 1 vs M32 | report | — |
| M34 | N-scaling: τ_c/N for N = 50, 100, 200, 300, 400, both Δβ | report | constant within 5 %? state what is seen |
| M35 | Matched working point: β₀ = 0.331 (centre of the MF ld-ld window), Δβ = 0.1 and 0.05: τ_c and A(τ) | report | — |
| M36 | N = 6 driven vs exact [EX2] E.4 (τ = 10, 30, 60, 120): symmetrised ⟨n₁⟩ at t = 0, τ/4, τ/2, 3τ/4 | xcheck / report | τ = 30 and 120 prototype values within 1e-5 (Part F); report the deviations from exact |
| M37 | A/N² vs τ/N against KMC TD8, both Δβ: rms difference on the saturated part (τ/N ≥ 25) and the full curve | xcheck / report | saturation A/N² within 2 % of prototype (0.0675, 0.0239); report the KMC difference (prototype: +8 % and +6 %) |
| M38 | Loops vs KMC TD7 (τ = 500, 1000, 2000, 3000, 4000, 5000): rms distance per phase point, symmetrised MF | report | — |
| M39 | Onset comparison: MF τ_c vs the KMC onsets of D29 (linear-fit rule, one lobe, 6.64 / 7.41, corrected 2026-12-16, was 6.6 / 6.6; threshold rule 9.2 / 25), and the naive drift estimate 2N/V | report | the central physics statement of the stage: which KMC onset follows the mean-field drift scale, and which does not |

### E.6 Domain-wall theory
| # | Test | Kind | Pass |
|---|---|---|---|
| M40 | V identity: (J_R − J_L)/(ρ_R − ρ_L) = 1 − ρ_L − ρ_R = β − α* | exact | 1e-14 |
| M41 | Front tracker on one species (α₂ = 0), N = 600: (α, β) = (0.2, 0.3) and (0.3, 0.2), start from a step at site 300: lattice-MF front speed vs V = β − α | conv | within 1 % after the transient (window stated) |
| M42 | Two species, N = 200: start at the static hd-ld state of the first half-period rates, switch the rates, track the front: speed vs quasi-static V (0.17646 for Δβ = 0.1, 0.07309 for Δβ = 0.05) | report | report speed, window and the transient; quasi-static DWT is an approximation |
| M43a | The D30 estimator code reproduces the stage-9 numbers from the DR8 files | exact | 0.206 ± 0.010, 0.278 ± 0.006 (same code, same data) |
| M43 | Apparent (D30) speed of mean-field trajectories at τ = 2000 and 5000 (both Δβ) vs the MF front speed (M42 tracker) | report | the test of the estimator-bias hypothesis for the τ-dependence of D30: report both speeds |
| M44 | Kinematic velocities and τ_kin = 2N/\|v_c\| (LD and HD sides of species 1, species 2) at β₀ and in both half-period states | report | table |

### E.7 Bookkeeping
| # | Test | Pass |
|---|---|---|
| M45 | Copied blocks byte-identical to their sources (and the D30 estimator if copied) | identical |
| M46 | Headers: program, version, all rates, N, τ, Δβ, β₀, IC, dt, k, periods used, residual, tolerance | present |
| M47 | Captions generated from the data, no hand-typed numbers | identical on regeneration |
| M48 | Determinism: one MD1 task run with 1 worker and with the pool gives byte-identical output | identical |
| M49 | No duplicates (no `_v2`, `_new`, `(1)`, dated copies; one PNG per figure name); txt copies per the project rules §5 | none / present |
| M50 | Run time per family logged (wall, CPU, workers) against Part H; if a family exceeds its estimate by > 2×, stop and report | logged |

**Sensitivity demonstrations** (scratch copies in the system temp folder, never in the repository):
(1) exchange β₁ and β₂ in the boundary terms → M9 and M28 must fail;
(2) drop the δ term of the bond currents → M10 must fail;
(3) let one RK4 step straddle the switch (dt not dividing τ/100) → M27's fitted order must drop
toward 1 and M28 must fail;
(4) symmetrise the driven loop with n₂(t) instead of n₂(t + τ/2) → M30/M37 must degrade.

---

## F. Reference values (independent prototype, project chat, 2026-12-16)

Computed by the author in the project chat with an independent ≈150-line NumPy prototype (RK4,
dt = 0.1 with phase-point alignment, dense finite-difference Jacobian, simple bisection). They
are **cross-checks, not truth** (kind "xcheck" in Part E): if the stage code disagrees beyond the
stated tolerance, find which code is wrong before going on, and report both values.

**Closed form (α = 1, δ = γ = 1):**

| Quantity | Value |
|---|---|
| s (s⁴ + s³ = 1); β_HL = 1 − s² | 0.8191725134; **0.3289563933** |
| pitchfork of the symmetric state | β = 1/3 exactly; ld-ld window 0.32896 < β < 1/3 |
| hd-ld at β = 0.275 | J₁ = 0.199375, J₂ = 0.1264693183, α₁* = 0.3024208395, α₂* = 0.1485306817 |
| hd-ld at β = 0.2675 | α₁* = 0.29819, 1 − β = 0.7325, V = β − α₁* = −0.03069 |
| static (0.175, 0.375), species 1 dominant | J₁ = 0.144375, J₂ = 0.0832951062, α₁* = 0.3939341285, α₂* = 0.0917048938 |
| static (0.225, 0.325), species 1 dominant | J₁ = 0.174375, J₂ = 0.1053408431, α₁* = 0.3497989273, α₂* = 0.1196591569 |
| after the switch, Δβ = 0.1: rates (0.375, 0.175), species 1 still HD | α₁* = 0.1985411189 < β₁ → V = **0.1764588811** |
| after the switch, Δβ = 0.05: rates (0.325, 0.225) | α₁* = 0.2519065329 → V = **0.0730934671** |
| kinematic velocities at β₀ = 0.275 (hd-ld) | species 1 LD: 0.3952; HD: −0.4500; species 2 LD: 0.7029 |

**Lattice mean field:**

| Quantity | Value |
|---|---|
| N = 1, any rates | equals exact to 1e-13 |
| δ = 2, α = β = 1, N = 8 | max\|p − 1/3\| = 8e-15 |
| N = 200, β = 0.275, hd-ld (from all1 or from symmetric + 1e-6) | J₁, J₂ equal the closed form to 1e-12; n₁/N = 0.719552065, n₂/N = 0.150616522 |
| N = 200, symmetric state at 0.275 | unstable: a 1e-6 CP-odd perturbation reaches hd-ld after ≈ 2.7×10⁴ time units |
| N = 4, β = 0.275 | unique symmetric state: J = 0.1657361484, n = 1.5357416796 (exact: 0.143171791569, 1.658273974923) |
| N = 6, β = 0.275 | symmetric (unstable): J = 0.1688451380, n = 2.0324523464; broken: J₁ = 0.1959084513, J₂ = 0.1315870426, n₁ = 3.2400645825, n₂ = 1.3791206325; CP-symmetrised: J = 0.1637477470, n = 2.3095926075 (exact: 0.148156268043, 2.401433699944) |
| N = 6, CP-symmetrised ρ₁(i) | 0.2408059, 0.2774484, 0.3339171, 0.3952280, 0.4667469, 0.5954464 (exact D.1: 0.3131, 0.3335, 0.3621, 0.4001, 0.4538, 0.5388) |
| N = 6, D.2 rates (0.175, 0.375) | J₁ = 0.1443589283, J₂ = 0.0833356532, n₁ = 4.6903620149, n₂ = 0.6981529708 (exact: 0.140748, 0.087662, 4.385804, 0.834395) |
| β_sym(N) (B.5) | N = 2: none in [0.05, 0.40]; 3: 0.17082; 4: 0.25634; 5: 0.29776; 6: 0.31772; 8: 0.33079; 10: 0.33297; 20, 50, 100: 0.33333 |

**Driven mean field (β₀ = 0.275):**

| Quantity | Value |
|---|---|
| N = 6, τ = 30 (locked from both ICs), symmetrised ⟨n₁⟩ at t = 0, τ/4, τ/2, 3τ/4 | 1.748613, 2.342927, 2.941974, 2.305637 (exact E.4: 1.877466, 2.471777, 2.965601, 2.342728) |
| N = 6, τ = 120 (following) | 0.701173, 2.790135, 4.673914, 1.365288 (exact: 1.010925, 3.257247, 4.113532, 1.591606) |
| N = 200, Δβ = 0.1: classification | τ/N = 2, 5 locked (Q/N = 0.538, 0.500); τ/N = 8, 12 following |
| N = 200 locking threshold τ_c/N | Δβ = 0.1: **5.75–5.875**; Δβ = 0.05: **32.0–33.1** |
| N = 200 symmetrised one-lobe A/N², Δβ = 0.1 | τ/N = 8: 0.01154; 10: 0.02116; 15: 0.04321; 20: 0.06688; 30: 0.06753; 50: 0.06720 |
| N = 200 symmetrised one-lobe A/N², Δβ = 0.05 | τ/N = 20: 0.00204 (locked, Q/N = 0.32); 30: 0.01722 (Q/N = 0.10); 40: 0.02394; 50: 0.02390 |
| KMC (TD8) for comparison, Δβ = 0.1 | τ/N = 8: 0.00535; 10: 0.01297; 15: 0.03333; 20: 0.05578; 30: 0.06295; 50: 0.06266 |
| KMC (TD8), Δβ = 0.05 | τ/N = 20: 0.00662; 30: 0.01499; 40: 0.02087; 50: 0.02250 |
| prototype speed (N = 200, 0.57 s per 1000 time units) | numpy RK4, dt = 0.1, one core of the cloud sandbox |

Prototype front-speed numbers are **not** quoted: the prototype tracker was not validated (that
is what M41 is for).

---

## G. Runs (families; deterministic, no seeds)

File names: `data/<family>_N<N>_db<Δβ>_b0<β₀>_tau<τ>_<IC>.csv` (static: `data/MS<k>_...`).
Every task writes one file; a rerun overwrites it.

| Family | Purpose | N | Δβ | Grid | ICs |
|---|---|---|---|---|---|
| MS1 | closed form, phase diagram (B.7) | ∞ | — | α 0.05–2 (≥ 80), β 0.01–2 | — |
| MS2 | lattice fixed points (M9–M15, M19, M20, M22–M25) | 1–800 | — | the β, rate sets of the tests | Newton + ODE |
| MS3 | β_sym(N) locus (B.5) | 2–400 | — | 15 sizes | Newton |
| MS4 | continuum BVP (B.6) | 100–800 | — | 3 β | — |
| MD0 | driven validation (M27, M28, M36) | 1, 6, 50 | 0.1 | τ = 1–120 | L, S |
| MD1 | main driven scan | 200 | 0.1 | τ/N: 0.1–5 step 0.25; 5–7 step 0.1; 7–12 step 0.5; 15, 20, 25, 30, 40, 50; plus τ = 140, 190, 300, 610, 2900 ([YY] letters) and 500, 1000, … 5000 ([YY] Fig. 7) | L, S |
| MD2 | second amplitude | 200 | 0.05 | τ/N: 0.25–25 step 1; 25–40 step 0.5; 45, 50, 60; plus the Fig. 7 τ values | L, S |
| MD3 | τ_c bisection (C.4) | 50, 100, 200, 300, 400 | 0.1, 0.05 | bisection | L (S at N = 200) |
| MD4 | N-scan of A(τ/N) | 50, 100, 300, 400 | 0.1 | τ/N: 1, 2, 3, 4, 5, 5.5, 6, 6.5, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50 | L |
| MD5 | matched working point β₀ = 0.331 | 200 | 0.1, 0.05 | 30 τ/N points spanning the threshold | L, S |
| MD6 | DWT runs (M41–M43) | 600 (one species), 200 | 0.1, 0.05 | switch transients; τ = 2000, 5000 trajectories every 2 time units | — |
| MD7 | Floquet multipliers (optional, C.5) | 200 | 0.1 | 10 τ near τ_c | following orbits |

## H. Run-time estimates

Basis: the prototype runs at 0.57 s per 1000 time units for N = 200 (one core, dt = 0.1); assume
≈ 0.4 s (N ≤ 100), 0.6 s (N = 200), 0.9 s (N = 400). Cost of a driven point = (periods used) ×
τ × that rate; periods used: 3–5 far from τ_c, up to 100 within ±5 % of τ_c (critical slowing
down), capped by T_max (C.2). The PC (i7-13700H) is probably as fast per core or faster.

| Family | Single process | Pool, 8–16 workers | Notes |
|---|---|---|---|
| MS1 | < 1 min | — | closed form only |
| MS2 | 2–5 min | — | Newton is milliseconds; ODE relaxations dominate |
| MS3 | 3–10 min | 1–2 min | ≈ 25 `brentq` steps × 15 sizes; dense eigvals at N ≤ 200 |
| MS4 | < 2 min | — | `solve_bvp` |
| MD0 | 2–5 min | — | includes the DOP853 references |
| MD1 | 60–90 min | 8–15 min | ≈ 70 τ points × 2 ICs; the dense block near τ_c is the slow part |
| MD2 | 90–150 min | 12–20 min | larger τ and a wider slow region (threshold ≈ 32 N) |
| MD3 | 60–120 min | 10–20 min | 10 independent bisections; N = 400 is ≈ 4× N = 200 |
| MD4 | 60–90 min | 8–15 min | 72 points, cost ∝ N·τ ∝ N² at fixed τ/N |
| MD5 | 40–70 min | 6–12 min | |
| MD6 | 5–15 min | — | |
| MD7 (optional) | 20–40 min | 5–10 min | ≈ 30 matvecs per point, one period each |
| Test suite (reusing products) | ≈ 10–15 min | — | |
| Figures | ≈ 2 min | — | |
| **Total** | **≈ 6–10 h** | **≈ 1–1.5 h wall** | run MD1–MD5 with the pool, or overnight |

Before MD1–MD5: time 3 MD1 points (one far from τ_c, two near it) and update this table in the
report (M50). If a family runs more than 2× over, stop and report.

---

## I. Output, Git, AI log

- Products (tracked, force-added): `data/TM1_phase_diagram.csv`, `data/TM2_plateaus.csv`,
  `data/TM3_static_vs_beta.csv`, `data/TM4_small_N.csv`, `data/TM5_area_Q_vs_tau.csv`,
  `data/TM6_loops.csv`, `data/TM7_speeds.csv`, `data/VM*_*.csv`, `data/test_report_meanfield.md`,
  `data/fig_summary_meanfield.txt`. Per-task run files stay untracked.
- Product headers: name, N, all rates, β₀, Δβ, grid, ICs, dt rule, tolerances, the source files
  of every KMC / exact number used, the `meanfield.py` / `fig_meanfield.py` versions.
- Git: `git add -- "<path>"` always; commit only after the user approves at STOP 4.
- Txt copies (the project rules §5): `test_meanfield.py` and `fig_meanfield.py` in
  `-- Plain Codes/txt/`. No compact `-- Plain Codes/` version of `meanfield.py` unless the user
  asks (design choice: the stage is analysis-only).
- the project rules: do **not** edit; at STOP 4 propose the lines for its file table, §5 layout and §7
  validation ladder, and wait for approval.
- One AI_LOG line per session.
- Figures collection (`<project folder>/figures/`, outside the repository):
  at STOP 4 ask whether to copy the main PNGs into a new folder `11) Two Species - Mean Field`.

---

## J. Order of work, with stops

1. Read the files of "Read first"; create the copies (M45). Closed form (B.1), lattice RHS and
   Jacobian (B.2), Newton and ODE fixed points (B.3), stability (B.4). Tests M1–M4, M8–M11,
   M13–M15, M40. Family MS2 (part). **STOP 1:** report, including every xcheck.
2. β_sym(N) (B.5), BVP (B.6), phase diagram (B.7); MS1, MS3, MS4. Tests M5–M7, M12, M16–M26;
   figures TM1–TM4, VM1. **STOP 2:** show TM1–TM4.
3. Time-dependent engine (C.1–C.4). MD0 first: M27–M31, M36. Then time 3 MD1 points (M50), then
   MD1, MD2: M32, M37–M39; figures TM5, TM6, VM2. **STOP 3:** show TM5, TM6 and the run times.
4. MD3–MD6 (MD7 if approved): M33–M35, M41–M44; TM7, VM3; captions; full test run; txt copies.
   **STOP 4:** commit after approval; propose the the project rules lines.

---

## K. Changes from the earlier plan, caveats, possible extras

**Changes (made in this specification):**
1. The plateau comparison uses β = 0.2675, N = 100: the stage-8 plateaus ρ₋ = 0.3006, ρ₊ = 0.7241
   (used by D30) were measured there, not at 0.275. Mean field gives 0.29819 and 0.7325 at 0.2675.
2. Added workplan item A6 (static phase diagram by root finding), the finite-N instability locus
   β_sym(N) (eigenvalues + root finding) and the continuum BVP (the project rules §6 C "BVP profile").
3. All comparisons with exact and KMC use the CP-symmetrised mean-field state (A.3); raw values are
   reported too.
4. No spread Δ̄ in this stage (mean field has no fluctuations); Δ̄ waits for Fokker–Planck (G5).
5. The exact solvers are imported read-only instead of copied (only small helpers are copied).
6. A second working point, β₀ = 0.331 (inside the mean-field ld-ld window), gives the mean-field
   drive the same position relative to its own transition as β₀ = 0.275 has for the KMC.

**Caveats:**
- Mean field puts the transition at 0.329 (hd-ld) / 1/3 (pitchfork), the exact value is 0.275.
  At β₀ = 0.275 every mean-field difference mixes "approximation error" with "distance to the
  transition"; MD5 separates the two only roughly.
- Mean field is deterministic: no flips, no Δ̄, locked states must be symmetrised by hand, and
  the LL corner of the boomerang is missing.
- Part F values come from a quick prototype, not from validated project code.
- The quasi-static domain-wall speed ignores the relaxation of species 2 after a switch.
- [EFGM-L] and [EFGM] are probably scanned PDFs: the figure checks are visual overlays with a
  stated reading uncertainty, not digitised vector data.
- The definition of h in [AHR] is not checked yet (M6 is optional for that reason).
- Run times are extrapolated from the cloud sandbox.

**Possible extras (not in this stage unless asked):**
- Mean field with δ ≠ 1 (the lattice engine already allows it): motor transport, extension 30.
- One-species traffic-light drive (α₂ = 0, β₁ switched): mean-field side of extension 26 ([PSS]).
- The dynamic order parameter Q and its locking transition is the mean-field version of
  extension 19 (kinetic-Ising dynamic phase transition).
- Mean-field entry-rate drive: amplitude calibration for extension 11.
