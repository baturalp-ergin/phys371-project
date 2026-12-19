# Two-species TASEP at large N under the periodic drive: figures (stage 9)

Companion to `DRIVEN_2SPECIES.md` (**[DS]**: families DR1–DR8, tests D1–D34, reference data
Part D). References as there.

**Main figures: the reproductions of [YY] Figs. 3–8 (TD3–TD8).** Every reproduction gets three
files, as in stages 4, 5 and 8: `figures/<name>.png` (ours, clean),
`Ref Figures/YY_fig<k>.png` (the published crop, already there) and
`Ref Figures/YY_fig<k>_check.png` (ours with the digitised published data overlaid).
Two physics figures (PD1, PD2) and three verification figures (VD1–VD3) back them up.

## 0. Figure standard

As stage 8 (`8) Two Species Large N/LARGEN_FIGURES.md` §0): PNG 300 dpi, `PRES_RC`; KMC as markers or lines with light
±1σ bands, no error-bar lines; exact results as lines under the markers; published data as thin
grey dashed lines or open grey markers; no stars; **no text, numbers or arrows inside the plot
area** (letters A–E of Fig. 4 go on the top axis as tick labels, outside the frame); axis labels
with units (τ and t in units of the inverse hop rate, particle numbers in particles); viridis,
distinguish series by style first; never smooth, never drop points; captions from the data.

---

## TD3 — [YY] Fig. 3: p(n₁, n₂, t) at four phases for five periods

**File:** `figures/TD3_kmc_strobe_p_N200_YYfig3.png`; check `Ref Figures/YY_fig3_check.png`.
**Data:** DR4 (`[strobe_p]`) → `data/TD3_strobe_p_N200.csv`.
Grid 5 × 4 as [YY]: rows τ = 140, 190, 300, 610, 2900 (the letters A–E of Fig. 4), columns
t = 0, τ/4, τ/2, 3τ/4. Square panels, axes 0…N with ticks 0, N/2, N; labels only on the outer
panels; the τ of each row as a label left of the row (outside the frames), the t of each column
below it. In each panel, as [YY]: the 75 % and 25 % highest-probability outlines at t (solid,
dark) and at t + τ/4 (dashed, light). No heat map (twenty panels: outlines only, as [YY]).
Check figure: our outlines in black, the digitised [YY] contours in grey, same grid.
Caption: N, Δβ, β₀, periods and events per row, warm-up; the HPD masses; that [YY] do not state
their contour levels; test D28 per row.

## TD4 — [YY] Fig. 4: spread Δ̄ against τ (main slide)

**File:** `figures/TD4_kmc_spread_vs_tau_N200_YYfig4.png`; check `YY_fig4_check.png`.
**Data:** DR1 (+ DR5 for τ < 20) → `data/TD4_spread_N200_db0.1.csv`.
Two panels side by side instead of [YY]'s inset (insets are clutter at slide size):
(a) τ = 0…2000, (b) τ = 2000…10⁴. Markers with ±1σ band; y in particles. Letters A–E as
top-axis tick labels at τ = 140, 190, 300, 610 (panel a) and 2900 (panel b). In panel (a) the
τ → 0 limit (static spread at β = 0.275, 52.03, stage 8) as a thin dotted horizontal line at the
left edge; in panel (b) the τ → ∞ limit (static (0.175, 0.375), DR7) likewise. Check figure:
the digitised [YY] curve as a grey dashed line on both panels.
Caption: N, Δβ, β₀, per-point periods and events, warm-up, stroboscopic estimator, error
method; letters' positions and values with errors against [YY] (D23); the two limits (D17, D18).

## TD5 — [YY] Fig. 5: Δ̄(τ) for Δβ = 0.05 and 0.1

**File:** `figures/TD5_kmc_spread_vs_tau_dbeta_N200_YYfig5.png`; check `YY_fig5_check.png`.
**Data:** DR1 + DR2 → `data/TD5_spread_N200.csv`. One panel, τ = 0…3500, the two amplitudes in
two styles (circles / squares, two viridis tones), bands. Caption: D25 (positions of the
extrema for both Δβ, with errors).

## TD6 — [YY] Fig. 6: Δ̄/N against τ/N, N = 50 … 400 (main slide)

**File:** `figures/TD6_kmc_spread_scaled_N50-400_YYfig6.png`; check `YY_fig6_check.png`.
**Data:** DR3 + DR1 → `data/TD6_spread_scaled.csv`. One panel, τ/N = 0…10, five N in
viridis dark → light with line styles, bands. Caption: positions of the minimum (≈ 1.5) and
maximum (≈ 3.0) per N with errors (D26), and the quality of the collapse.

## TD7 — [YY] Fig. 7: hysteresis loops ⟨n₂⟩ against ⟨n₁⟩

**File:** `figures/TD7_kmc_loops_N200_YYfig7.png`; check `YY_fig7_check.png`.
**Data:** DR1 at τ = 500, 1000, 2000, 3000, 4000, 5000 → `data/TD7_loops_N200.csv`. Square
panel, both axes 0…180 particles, the six loops in viridis + line styles, the diagonal as a thin
grey line; 100 stroboscopic points per loop (markers every 10th point; the point t = 0 marked
by a larger open marker so the direction of travel can be read from the caption). Caption: lobe
areas A₁, A₂ per τ with errors (D14), crossing phases (D15), D27.

## TD8 — [YY] Fig. 8: hysteresis area A/N² against τ/N (main slide)

**File:** `figures/TD8_kmc_area_vs_tau_N200_YYfig8.png`; check `YY_fig8_check.png`.
**Data:** DR1 + DR2 → `data/TD8_area_N200.csv`. Two panels: (a) τ/N = 0…50, (b) the zoom
τ/N = 0…8 (instead of [YY]'s inset). One-lobe area |A₁| (our definition, the project rules §2),
both Δβ. **Check figure in two panels:** [YY]'s curve over ours read as one lobe, and over
2|A₁| (both lobes). The caption states which matches (D24) and the factor 2.00 found between
[YY]'s own Figs. 7 and 8 ([DS] Part A). Caption also: onset τ/N (D29) and speed N/τ.

---

## Physics figures (report and extra slides)

### PD1 — Δ̄(τ) between its two limits
Fold into TD4 (the two dotted limit lines); no separate file unless the limits need a log-τ
axis to be seen: then `figures/PD1_kmc_spread_limits_N200.png`, τ from 0.5 to 10⁴ on a log axis,
Δ̄ with the two static limits as horizontal lines. Shows that the article's curve sits between
the fast-drive limit (the static symmetric state) and the slow-drive limit (the static
asymmetric state), and how it approaches them.

### PD2 — shock speed under the drive (our addition, proposal)
**File:** `figures/PD2_kmc_shock_position_vs_t_N200.png`. Data DR8.
(a) n₁(t) over three periods at τ = 2000 and 5000 (thin lines), (b) the shock position
x_s(t) obtained from n₁ with the stage-8 relation x_s(n₁) (TL2), during the switch between the
two states; the slope (sites per unit time) with its error, against [YY]'s 0.2 as a thin grey
dashed horizontal line in a (c) panel of speed against τ. Caption: definition, mapping, D30.

## Verification figures

### VD1 — stroboscopic histograms against exact Floquet, N = 6 (required)
`figures/VD1_kmc_vs_exact_strobe_p_N6.png`: P(n₁) marginals at t = 0, τ/4, τ/2, 3τ/4 for
τ = 30, exact lines, KMC markers; tests D6, D7.

### VD2 — pulse schedule against exact, N = 6 (required; used by stage 10)
`figures/VD2_kmc_vs_exact_pulse_schedule_N6.png`: ⟨n₁⟩(t) over one period of the short pulse
schedule of D10, exact line, KMC markers.

### VD3 — CP identity and lobe symmetry across τ (required)
`figures/VD3_kmc_cp_identity_vs_tau_N200.png`: (a) χ²/dof of ⟨n₁⟩(t + τ/2) = ⟨n₂⟩(t) against τ
(D9); (b) (A₁ + A₂)/σ against τ (D14). Points beyond the 3σ line are the non-ergodic ones; the
caption lists them.

---

## Slides

- **"Spread Δ̄ vs. drive period τ"** (main): TD4 (left), TD3 (right; the distributions at the
  letters A–E). Takeaway on the main slide only.
- **"Finite-size scaling and hysteresis"** (main): TD6 (left), TD8 (right).
- **Extra slides, captions only:** TD5 + TD7; PD2 + VD1.

## Captions file

`data/fig_summary_driven.txt`, one line per PNG, written by `fig_driven.py` from the data.
