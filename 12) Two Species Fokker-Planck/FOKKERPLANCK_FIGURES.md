# Two-species TASEP, reduced Fokker–Planck model: figures (stage 12)

Companion to `FOKKERPLANCK_2SPECIES.md` (**[FP]**). Figure standard as stage 11
(`11) …/MEANFIELD_FIGURES.md` §0): PNG 300 dpi, no text/numbers/arrows inside the plot area, light
±1σ bands (no error bars), named positions as top/right axis ticks, captions written from data,
stage-11 colour code plus one fixed colour for this model (C0 solid, C1 dashed in the same colour).

## TF1 — effective potential landscape (E39)
`figures/TF1_potential_landscape_N200.png`. (a) U(d) = −ln P(d) from R1 at β = 0.265, 0.275,
0.285 (N = 200), shifted to min 0, d/N on the x-axis. (b) at β₀ = 0.275: the static U and the
tilted U of the two first-half rate sets (FK2, Δβ = 0.1 and 0.05), plus the model's
quasi-potential Φ (F38) as a line. Caption: depth of the wells, flatness at 0.275, the tilt.

## TF2 — measured drift and diffusion
`figures/TF2_km_coefficients_N200.png`. (a) A₀(d) and A_b(d) (Δβ = 0.1) with bands; domain-wall
prediction on the legs as thin dashed lines (F18). (b) B₀(d) with bands and the domain-wall B.
(c) δA_R, δA_L and δA_b (additivity, F20). Caption: lag dependence summary (F14).

## TF3 — driven walker in a box (E42)
`figures/TF3_driven_walker.png`. (a) Amplitude of ⟨x⟩ against τ/N for v = 0.176 and 0.073
(discrete, lines; continuum series, markers). (b) ⟨x⟩(t) over one period at three τ/N.
Caption: monotone response, saturation near τ/N ≈ 2/v·(L/N) (state the number), Part F check.

## TF4 — spread against τ: model against KMC (main slide)
`figures/TF4_spread_vs_tau_N200.png`. (a) Δβ = 0.1, (b) Δβ = 0.05: Δ̄/N against τ/N (log axis),
KMC TD4 markers with bands, C0 solid, C1 dashed; [YY] letters A–D as top-axis ticks.
Caption: positions and values of the extrema in each (F25, F26, F29).

## TF5 — hysteresis: three layers against KMC
`figures/TF5_area_loops_three_way_N200.png`. (a) one-lobe A/N² against τ/N: KMC (TD8), mean field
(stage-11 TM5 product), C0, C1. (b) loops at τ = 1000, 2000, 5000: KMC, mean field, C1.
Caption: F27, F28; the onset by the D29 rules for each model.

## TF6 — thesis model (E5)
`figures/TF6_thesis_model_YT_fig41.png`, crop `Ref Figures/YT_fig4.1.png`, check overlay.
Four panels (x₀/L = 0.08, 0.2, 0.5, 1): C (dotted) and S (solid) against λ.
Caption: the chosen Γ, 𝒟, ε; what matches qualitatively (F12).

## VF1 — solver validation
`figures/VF1_solver_validation.png`. (a) CN error against dt (order 2, F4). (b) Stationary C0
state against the closed form (F3) and against KMC P_stat(d) (F16).

## VF2 — stochastic checks (E6)
`figures/VF2_gillespie_langevin.png`. ⟨n₁⟩(t_i) and Δ̄ at τ = 300, 610, 2000: deterministic C0
(line), Gillespie (markers with bands), Langevin dt = 0.1 and 0.05.

## Slides
Main: TF4 (left) + TF1 (right). Extra: TF5; TF2; TF3 + TF6; VF1 + VF2.
