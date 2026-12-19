# Figures — stage 19 (optional extensions: E21 width against N, E26 traffic light)

Spec: `OPTIONAL_2SPECIES.md`. Style: the project rules §6 (axis labels with units, legend, parameters in the caption; light
bands instead of error bars; no text or numbers inside the plot area; PNG 300 dpi; captions written from data in
`data/fig_summary_optional.txt`). Output in `figures/` (stage folder) and the collection
`…\figures\19) Two Species Optional\`. Budget: **≤ 2 main-report figures** (marked M, the best of each extension);
the rest go to the appendix (A). No figure is produced before its tests have run.

| id | ext | content | data | use |
|---|---|---|---|---|
| FO1 | E26 | mean exit current J (and ρ_eff = ½(1 + √(1 − 4J)) on a second axis) against T = 1/ν, α = 1: KMC N = 100 and 400 (bands), exact N = 8 (line), lattice MF (dashed), digitised [PSS] Fig. 5 (open symbols), limits ¼ and ⅛ as thin horizontal lines | O1, exact, MF, PSS_fig5.csv | M |
| FO2 | E26 | LD/HD jump at α = 0.3: ⟨ρ⟩ and J against T, N = 100 and 400; MF and Burgers D = 0.9 curves; digitised [PSS] Fig. 10 points; ν\* of each marked by vertical lines | O2, MF, PSS_fig10.csv | A (M if the jump is clean) |
| FO3 | E26 | critical input current: J against α at T = 100 and 400 (N = 400), the line J = α(1−α) and the plateau ⅛, λ_c = 0.1464 vertical | O3 | A |
| FO4 | E26 | period-resolved density profile ρ(x, phase) at N = 400, T = 100 (colour map or four phases), inviscid-Burgers tooth envelope (Eqs. 9–12) overlaid | O4 | A |
| FS1 | E21 | normalised order parameter Φ(β) = (⟨\|m\|⟩ − φ_sym)/(φ_ord − φ_sym) for N = 50, 100, 200, 400 (bands), exact N = 8, 10 dashed; the two [ERI] markers β₁ = 0.2735 and β₂(500) = 0.284 as vertical lines | ST1, ST2, EX | M |
| FS2 | E21 | susceptibility χ_s(β) = N(⟨m²⟩ − ⟨\|m\|⟩²) for the same N | ST1, ST2 | A |
| FS3 | E21 | width against N, log–log: w₈₀₂₀ and w_χ, fit lines, reference slopes −0.63 ([ERI]) and −1 (first-order rounding), exact small-N points open | ST1, ST2, EX | M (with FS1 as one two-panel figure if the budget needs it) |
| FS4 | E21 | β_{1/2}(N) and β_χ(N) against N, with β₁ = 0.2735 and the [ERI] β₂(500) marked; shift exponent fit | ST1, ST2 | A |
| FS5 | E21 | Binder cumulant U_s(β) for the four N (crossing test, report-type) | ST1, ST2 | A |

Appendix candidates: Riemann/series-spacing sensitivity of the moments, the 80–20 level-choice sensitivity (S9),
flip-time check per task (S6), MF vs KMC comparison for E26 (V12).
