# Figures — stage 18 (error budget and estimator systematics)

Spec: `ERRBUDGET_2SPECIES.md` (E22, E23). Style: the project rules §6 (axis labels with units, legend, parameters in
the caption; light bands instead of error bars; no text inside the plot area; PNG 300 dpi; captions written
from data in `data/fig_summary_errbudget.txt`). Output in `figures/` and the collection
`…\figures\18) Two Species Error Budget\`. Budget: **≤ 2 main-report figures** (M) plus the error table
(report table, not a figure); the rest appendix (A) or slides (S).

| id | ext | content | data | use |
|---|---|---|---|---|
| FD1 | E23 | shock-speed estimators (window, jump-robust, averaged front, configuration locator, V_RH) against 1/N, N = 200–1600, Δβ = 0.1 and 0.05 (two panels); common extrapolation as a line, MF front speed as a dashed horizontal line | EB4 | M |
| FD2 | E22/E23 | hysteresis onset τ_c/N against 1/N: D29 line fit, inflection point, A_s-scaled thresholds, P_sw = 1/2 ([PB]); 1/N fit with band; Δβ = 0.1 and 0.05 | EB3, DR3, [EX], [PB] | M |
| FD3 | E23 | onset against fit window (lower × upper A/N² bound), heat maps for N = 100 and 200, same colour scale; D29 window marked by its outline | DR1, DR3, EB3 | A |
| FD4 | E22 | honesty: (a) τ_int of sign(m) and of per-period area against τ/N (N = 200); (b) R = σ_seed/σ_block against τ/N with the 0.7–1.4 band | EB1, EB2, DR1 | A |
| FD5 | E22 | transient: MSER-5 curve and running mean of per-period ⟨n₁ − n₂⟩ for empty and all1 starts at τ = 140 and 2000 | EB1 | A |
| FD6 | E22 | σ_stat against run length T (log-log), five observables, T^−1/2 guide line | EB1 | A |
| FD7 | E22 | BKL vs naive: pulls (naive − BKL)/σ for all observables, histogram with the unit Gaussian; inset-free, CPU ratio in the caption | EB5 | A |
| FD8 | E22 | error-budget chart: for each headline number, relative σ_stat and S1–S6 parts as horizontal stacked bars (log scale) | TE22 table | S (A) |

Appendix candidates: synthetic-estimator bias curves (V9, V10); extremum-position method spread (A.5 iii);
seed cross-correlation histogram (V23).
