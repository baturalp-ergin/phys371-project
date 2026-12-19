# Stage 17 figures (existing-data analyses)

Rules: the project rules and project §6 — PNG 300 dpi, axis labels with units, legends, parameters in the
caption, captions written from data (`data/fig_summary_existing.txt`), light bands instead of error
bars, no text or numbers inside the plot area. Report budget: stage 17 proposes **at most 2 main
figures** (FE1 or FE3, and FE2 or FE4, chosen at STOP 4 by Batur); the rest go to the appendix.

| Id | Content | Data | Main/appendix |
|---|---|---|---|
| FE1 | E14: J₁ + J₂ vs τ/N, Δβ = 0.1 for N = 50–400 (collapse), Δβ = 0.05 at N = 200; static β₀ and τ → ∞ (DR7) limits as legend-labelled horizontal lines; MF curve | DR1–DR3, DR5, DR7, R1 | main candidate |
| FE2 | E18: τ_c/N vs N^{−1/2}, Δβ = 0.1 and 0.05, H18a fit band; MF 5.823, 2/v and [YY] 5 as labelled lines | DR1, DR3, DR2, EX3 | main candidate |
| FE3 | E37: F₁ and F_tot (T_w = 10⁶) vs τ/N, N = 200 (DR scan) and N = 100 (EX2); static values; D29 onset as a labelled vertical line | DR1/DR2 blocks, EX2 | main candidate |
| FE4 | E20: (a) SNR vs N at τ* and 4τ* with the two-state prediction; (b) A₁ and phase lag vs ωτ_K at N = 100 with the two-state curve | EX4, EX5, EX6/SP5 | main candidate |
| FE5 | E37: F(T_w) vs T_w (static, three τ), plateau check | EX2 | appendix |
| FE6 | E20 calibration: ln τ_K vs N (fit), κ vs N (log-log), x_m vs N | EX4, DR3 fast drive | appendix |
| FE7 | Residence-time histograms in units of τ: sub-threshold (EX5) vs supra-threshold (DR1, τ ≥ 1000) | EX5, DR1 | appendix |
| FE8 | N = 6 validation: KMC F₁(T_w) vs exact λ″/λ′ (three cases) | EX1, `fcs_exact.py` | appendix |
