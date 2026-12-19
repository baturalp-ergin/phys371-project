# Figures — stage 16 (drive protocols B)

Spec: `DRIVEPROT_B_2SPECIES.md` (E19, E35, E12, E36, E33, E40). Style: the project rules §6 (axis labels with units,
legend, parameters in the caption; light bands instead of error bars; no text inside the plot area; PNG
300 dpi; captions written from data in `data/fig_summary_protB.txt`). Output in `figures/` (stage folder)
and the collection `…\figures\16) Two Species Drive Protocols B\`. Budget: **≤ 4 main-report figures**
(marked M); the rest go to the appendix (A) or the slides (S).

| id | ext | content | data | use |
|---|---|---|---|---|
| FC1 | E19 | (a) ⟨\|Q_dyn\|⟩ against τ/N, Δβ = 0.05 and 0.1 (N = 100, bands), MF Q_dyn dashed, D29 onset marked by a vertical line; (b) symmetrised P(Q_dyn) at three τ/N (ordered, crossover, following) | Q1, [MF] MD3 | M |
| FC2 | E19 | finite size: (a) U_dyn against τ/N for N = 50, 100, 200, 400; (b) χ_dyn against τ/N, same N | Q1, Q2 (DR3 re-analysis as open symbols if W5 passes) | M |
| FC3 | E35 | P_sw (start in disfavoured leg) against τ/N for N = 50–400 (Δβ = 0.1) and N = 100 (0.05); memoryless prediction F(τ/2) dashed; predicted τ_{1/2}/N band from the shock speed shaded lightly | Q1, Q2 | M |
| FC4 | E33 | kymograph of m(i, t) = ρ₁ − ρ₂ over one period, N = 200, Δβ = 0.1, τ = 2000: KMC single period, KMC period average, MF orbit; common colour scale; MF and KMC shock trajectories overlaid as lines | stage-13 SC1/SC2, MF | M |
| FC5 | E36 | rectification R = ⟨Q_dyn⟩ and ΔJ = ⟨J₁ − J₂⟩ against τ/N, duty cycle p = 0.25 and mirror; p = 0.5 control points; MF curve dashed; predicted reversal τ marked | RT1, MF | A (M if the reversal is clear) |
| FC6 | E12 | in-phase drive: sign memory C_σ and ⟨\|m\|⟩ against τ/N, Δβ = 0.05 and 0.1; static β₀ values as horizontal lines | IP1 | A |
| FC7 | E35/E19 | first-passage distribution F(t) of the switch time at the largest τ (N = 100, both Δβ) and the two-state-model check of C_dyn(1) | Q1 | A |
| FC8 | E40 | storyboard: six frames of the animated period (lattice strip, m(t), β schedule, loop point) | stage-13 SC1 | S |
| GIF | E40 | `figures/AN1_one_period_N200_db0.1_tau2000.gif`, 100 frames, 10 fps, ≤ 10 MB | stage-13 SC1 | S |

Appendix candidates: Q2 kymographs at Δβ = 0.05 (τ = 5000), Riemann vs exact Q_dyn (W5), telegraph threshold
sensitivity (m* vs 1.5 m*), per-seed ⟨Q_dyn⟩ against ε_s (W8).
