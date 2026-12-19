# Stage 15 — Shock speed against drive amplitude Δβ (extension E13)

Approved by Batur 2026-12-17 (plan in thread). Model/rates/drive as the project rules §2; tools reused
read-only from stage 13 (`13) …/cround.py`: `locate`, `speed_window`, readers, run helper) and the
folder-6 `tasep2` v1.2 exe. No stage-13 file is edited. Numbering: stage 14 is unused, this is
folder 15 as the coordinator asked.

## 1. Question
Does the steady shock speed v in the symmetry-broken driven state depend on Δβ?
Known: v = 0.298 ± 0.001 (Δβ = 0.1), 0.143 ± 0.001 (0.05) [stage 13 H2]; MF 0.2833 / 0.1321;
FP 0.289 (0.1).

## 2. Physics and prediction (hypothesis, to be tested)
Domain wall between a species-1 plateau ρ_L and ρ_R: v = (J_R − J_L)/(ρ_R − ρ_L), J = ρ(1 − ρ).
After a switch the exit-limited plateau ρ ≈ 1 − β moves with β₁,₂ = β₀ ∓ Δβ, so ρ_R − ρ_L ∝ Δβ and the
current difference is of the same order: v ≈ c·Δβ, c ≈ 2.8–3.0 (existing points 2.86 and 2.98 for
KMC, 2.64 and 2.83 for MF), with weak upward curvature. Not tested before Δβ ≠ 0.05, 0.1.
Expected failure of the full-crossing picture at small Δβ (crossing time N/v exceeds τ/2 unless τ
is increased; below some Δβ the wall is pinned by noise/hysteresis). Large Δβ: limit Δβ < β₀ = 0.275.

## 3. Method
Same as stage 13 A.1/H2: snapshots → two-level step locator → x̂(t) → CP-folded half-periods →
window (speed_window) → straight-line fit per half-period → speed = mean, error = larger of
sem over fits and sem over seeds. Extra outputs per point: measured plateaus ρ_L, ρ_R in the window
and the domain-wall value V_dwt = (J_R − J_L)/(ρ_R − ρ_L) from them; speed of even vs odd half-periods
(CP check); excursion span of x̂ (sites) as a "full crossing" flag (span ≥ 0.6 N).

## 4. Runs (N = 200, β₀ = 0.275, α = 1, δ = 1, 6 seeds, 2 warm + 60 measured periods)
τ = 400/Δβ (≈ 6 × MF crossing time N/(3Δβ)), rounded to a multiple of 100. Snapshot spacing dt = 5
(Δβ ≤ 0.1) or 2 (Δβ > 0.1; ≥ 60 snapshots per crossing). Seeds 6, 2 warm + 60 measured periods.
(Run as done; the plan above said "4 seeds" in the stage-13 style, 6 were used.)

| Δβ | 0.02 | 0.03 | 0.05 | 0.075 | 0.10 | 0.15 | 0.20 | 0.25 |
|---|---|---|---|---|---|---|---|---|
| τ | 20000 | 13300 | 8000 | 5300 | 4000 | 2700 | 2000 | 1600 |

τ-independence checks: Δβ = 0.02 at τ = 30000; Δβ = 0.25 at τ = 3200, 6400, 12800; Δβ = 0.15 at τ = 5400, 10800 (the last four added after the first result, see §7).
Inits cycle empty/all1/empty/all1/empty/all1 (as stage 13). Seeds 1501000 + 10 p + k, p = point index in `sdamp.POINTS`.
Cost: stage 13 timing 5×10⁶ time units = 27 s CPU; whole scan ≈ 5 min CPU on ≤ 14 workers
(OMP_NUM_THREADS=1). Disk ≈ 0.6 GB (data/ not in Git).

## 5. Tests / expected values
| id | test | expected |
|---|---|---|
| A1 | Δβ = 0.1 (τ = 4000) and 0.05 (τ = 8000) vs stage-13 values | 0.298 ± 0.001 and 0.143 ± 0.001, agree within 3σ combined |
| A2 | CP check: even vs odd half-period speeds | agree within 3σ |
| A3 | τ-independence at Δβ = 0.02, 0.25 | speeds at the two τ agree within 3σ |
| A4 | speed against MF 0.2833/0.1321 (0.1/0.05) | report |
| A5 | v(Δβ) fit v = c Δβ^p (weighted); p = 1 would mean linear | report c, p with errors, χ²/dof; done for Δβ ≤ 0.1 only (c = 3.9 ± 0.2, p = 1.13 ± 0.02, χ²/dof 4.7), not meaningful above because of saturation |
| A6 | V_dwt (measured plateaus) vs measured v | report ratio |

## 6. Figures (list)
FA1 v vs Δβ: window fit, jump-robust rising branch, domain-wall V from measured plateaus, MF front (0.05, 0.1),
line v = β₀. FA2 x̂(t) in one half-period for Δβ = 0.05, 0.15, 0.25. (FA3 dropped.) Captions from data. PNG 300 dpi, bands not error bars.

## 7. Results (17 Dec), changes, caveats, possible extras
**Run (N = 200, 6 seeds, 60 periods; 14 points, < 1 min wall):** window-fit speeds (stage-13 method) 0.0475 ± 0.0016
(Δβ = 0.02, τ = 20000), 0.0692 ± 0.0025 (0.03), 0.1403 ± 0.0024 (0.05), 0.2085 ± 0.0029 (0.075), 0.2893 ± 0.0062 (0.1).
A1 pass (1.4σ, 1.0σ), A3 pass at Δβ = 0.02 and 0.15, A2 one point failed (Δβ = 0.15, 3.2σ).
**Locator artifact (numerical observation):** for Δβ ≥ 0.15 two walls coexist and x̂ jumps between them; the window fit
then returns 0.46–1.2 (not physical, v > 1). `sdamp.point_robust` (continuous runs of x̂, trimmed ends) gives the rising
branch 0.255 ± 0.002 (0.15) and 0.259 ± 0.002 (0.25, τ-independent for τ = 3200–12800); falling branch −0.14 / −0.27.
**Saturation hypothesis:** v → β₀ = 0.275 (ρ_L → 0, V = 1 − ρ_R, ρ_R ≈ 1 − β₀); phase-averaged front (`xcheck.py`)
0.278 ± 0.002 at Δβ = 0.25.
**Method dependence at Δβ = 0.1 (the speed there is method-dependent; the stage-13 headline 0.298 is unchanged):**
window fit 0.289 ± 0.006, jump-robust 0.23, phase-averaged front 0.245 ± 0.005 (level-dependent ±20 %), MF front 0.2766 (steady 0.283); at Δβ = 0.075: window 0.2085, robust 0.2045, averaged front 0.194, MF 0.2312 (steady 0.234); at 0.05 MF 0.1318.
MF front speed keeps rising at 0.15 (0.32, local 0.36 not steady) and has no hd-ld start state at 0.25, so MF does not show the saturation.
KMC/MF ratio: 1.06 (0.05), 0.89 (0.075): continuing that trend suggests ≈ 0.24–0.27 at 0.1, below the window value; suggestive only, nothing decided.
**Not done:** stage-13 headline not changed (no correction note until Batur decides); figures FA1, FA2 drawn, not inspected;
tests as a script (test_sdamp.py), AI_LOG line, Plain Codes copies, commit.
**Possible extras:** tagged second-class particle at Δβ = 0.075–0.1 (needs a C change, ~1 h); N = 100 repeat for size dependence.

**Correction note (2026-12-19, stage 24):** the window-fit shock speed 0.289 at Δβ = 0.1 is partly an artefact of the wall finder: it follows the
majority species and jumps from the old queue to the new one when the majority flips. With the species fixed, at N = 400: old queue 0.269,
new queue 0.245 (second-class particle). See `24) Two Species Delta-beta Transition/TRANSITION_2SPECIES.md` §7. The text above is unchanged.
