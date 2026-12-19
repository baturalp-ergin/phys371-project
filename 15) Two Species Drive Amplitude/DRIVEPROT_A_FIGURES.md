# Figures — stage 15 (amplitude scan, drive protocols A)

Spec: `AMPLITUDE_2SPECIES.md` (E13), `DRIVEPROT_A_2SPECIES.md` (E9, E10, E34, E41). Style: the project rules §6
(axis labels with units, legend, parameters in the caption; light bands instead of error bars; no text
inside the plot area; PNG 300 dpi; captions written from data). Output in `figures/`
(stage folder) and the collection `…\figures\15) …`. Budget: ≤ 6 main-report extension figures for this
stage; the rest go to the appendix.

| id | ext | content | data | status |
|---|---|---|---|---|
| FA1 | E13 | speed v against Δβ: window fit, jump-robust fit, domain-wall V from plateaus, MF front, line v = β₀ | `data/AM1_speed_vs_dbeta.csv`, `point_robust` | drawn, not inspected |
| FA2 | E13 | fitted wall position x̂(t) in one half-period, Δβ = 0.05, 0.15, 0.25 (shows the two-wall jumps) | AM runs | drawn, not inspected |
| FA3 | E13 | (dropped: v/Δβ and V_dwt/v are in FA1's data; not drawn) | – | not drawn |
| FB1 | E34 | dynamical phase diagram: colour map of A/A_sat (or Q) in (τ/N, Δβ) with the boundary τ_c/N(Δβ) (line, band) and MF boundary (dashed) | SP1, MF table | planned |
| FB2 | E34 | hysteresis area A against τ/N for all Δβ (curves, bands), onset points marked | SP1 | planned |
| FB3 | E9 | onset τ_c/N and saturated area against β₀ (two panels, MF dashed); β_HL marked | SP2, MF | planned |
| FB4 | E10 | stroboscopic loops d(t) for sine vs square at equal fundamental, three τ/N | SP3, SP1 | planned |
| FB5 | E10 | harmonic amplitudes A₁, A₃ against τ/N (sine and square), A₃/A₁ inset | SP3 | planned |
| FB6 | E41 | T_eff(ω) = ωS(ω)/(2 Im χ) and R(ω) = T_eff/T_eff(ω_hi) against ω (log axis), both h₀; MF linear response dashed | SP5 | planned |

Captions are written from `data/fig_summary_protA.txt` (numbers read from the products, not typed).
Appendix candidates: M-convergence (SP4), τ/N scaling of E34 at N = 50 / 200, per-seed offsets ε_s.
