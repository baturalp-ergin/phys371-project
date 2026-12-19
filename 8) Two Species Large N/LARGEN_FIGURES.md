# Two-species TASEP at large N: figures

> **Scope note (2026-11-29, user).** Done in this stage: TL1, TL2, TL4, VL1, VL4. Not done (scope):
> TL3, VL2, VL3, VL5–VL8 and the runs R3, R7, R8, R10 (and N = 160 in R4). Their sections below
> are kept unchanged for a later stage.

Companion to `LARGEN_2SPECIES.md` (cited **[L2S]**: runs R1–R10, analysis Part D, reference data
Part E, tests L1–L45). References as there: [YY], [EFGM-L], [EFGM], [AHR], [EPSZ].

**Main figures: the reproductions of [YY] Fig. 1 (TL1) and [YY] Fig. 2 (TL2).** They are the
target of this stage. Two reproductions alone are not enough to trust large-N data that no exact
method can reach, so the stage adds:
- two **physics figures** (TL3, TL4) for the report and the extra slides, each tied to a
  published figure **and** to our exact small-N results;
- **verification figures** (VL1–VL8) that check the large-N code against exact any-N results,
  against the exact solver through the same analysis code, and against four more published
  figures. VL1–VL5 are required; VL6–VL8 are optional.

Every reproduced published figure gets three files, as stages 4–5 did:
`figures/<name>.png` (ours, clean), `Ref Figures/<SRC>_fig<k>.png` (the published crop) and
`Ref Figures/<SRC>_fig<k>_check.png` (ours with the published data overlaid, or side by side for
raster crops).

---

## 0. Figure standard

[EX2] §G.0 applies in full, plus the standing rules of this project:
- PNG, 300 dpi, `PRES_RC` style; journal figures, not plots. Each must survive the PRE test: could
  it be printed in the article next to the original?
- **KMC: markers or lines with light shaded ±1σ bands. No error-bar lines, no caps.**
- **Exact results: lines**, drawn under the KMC markers (white-rimmed markers).
- **Published values: open markers or thin grey dashed lines.** No stars, no decorative glyphs.
- **No text, numbers or arrows inside the plot area.** Parameters, run lengths, seeds and test
  outcomes go in the caption line of `data/fig_summary_largeN.txt`. Panel letters (a), (b) …
  outside the frame, top left.
- Axis labels with symbols and units (time in units of the inverse hop rate; densities and f
  dimensionless). Inward ticks on all four sides.
- Colour encodes data: viridis, dark → light with increasing N (or n₁). Distinguish series by
  marker or line style first, colour second; legible in greyscale.
- Never smooth data except where stated (TL1 outline selection, [L2S] D.2), never drop an
  awkward point, never extend a curve into an unsampled region.
- Captions say what is observed and how sure we are; hypotheses are labelled as such.

---

## TL1 — [YY] Fig. 1: joint distribution p(n₁, n₂), N = 200 (main)

**File:** `figures/TL1_kmc_p_n1n2_N200_YYfig1.png`; check `Ref Figures/YY_fig1_check.png`.
**Data:** R1 (5 seeds × T = 2×10⁷ per panel), pooled → `data/TL1_p_n1n2_N200.csv`.

**Layout.** 2 × 2 panels in the published order: (a) β₁ = β₂ = 0.285, (b) 0.275, (c) 0.265,
(d) (β₁, β₂) = (0.265, 0.285). Square panels, equal aspect, both axes 0 … N with ticks at 0, N/2, N
(numbers 0, 100, 200). Horizontal axis n₁, vertical n₂ (as [YY]: in (d) the blob sits at large n₁).
Shared axes, labels only on the outer panels.

**Content.**
- Heat map of p (viridis), cells with n₁ + n₂ > N blank (white). One colour scale per panel is
  acceptable because the panels differ by an order of magnitude in peak height; state it.
- Our highest-probability regions ([L2S] D.2) as in TK2/TK3: black outline with white halo,
  **dashed = 75 %, solid = 25 %**. The masses actually enclosed go in the caption.
- Symmetric panels (a–c): unfolded p (it is ergodic at these β, as TK3 was at 0.275; test L26).
  Panel (d) is never folded.

**Check figure** (`YY_fig1_check.png`): the same four panels without the heat map; our outlines in
black, the digitised [YY] contours (`YY_fig1_contours_digitized.json`) in thin grey, dashed for
75 % and dotted for 25 %. Side by side with the crop `YY_fig1.png`.

**What must match** (tests L19–L21, L25): masses within 1 %; topology per panel as [L2S] E.1
(corner band at 0.285, band along both arms at 0.275, **two separate tip blobs at 0.265**, single
blob at large n₁ in (d)); extents within ± 10 particles.

**Caption must state:** N, all rates, T, seeds, events, warm-up; the enclosed masses; per symmetric
panel the number of sign changes of n₁ − n₂ and Σ|p − p_fold|; that (d) is unfolded; the outcome
of L20/L21 (e.g. "same topology as [YY] in all four panels; extents agree within … particles").
If L20 fails in a panel, say so in the caption and keep the figure; do not tune contour levels.

**Physics sentence for the caption (observed, not assumed):** as β decreases, the high-probability
region moves from the corner (both species low, (a)) to the two arm tips ((c)), i.e. onto the two
symmetry-related broken states; in (d) the species that exits more slowly fills the lattice.

---

## TL2 — [YY] Fig. 2: shock profiles ρ_{n₁}(i), N = 100, β = 0.2675 (main)

**Files:** `figures/TL2_kmc_shock_profiles_N100_YYfig2.png` (slide, one panel) and
`figures/TL2_kmc_shock_profiles_N100_YYfig2_report.png` (two panels);
check `Ref Figures/YY_fig2_check.png`.
**Data:** R2 (`--cond`, 5 seeds × T = 4×10⁷) → `data/TL2_cond_N100_b0.2675.csv`.

**Panel (a) (both versions).** ρ_{n₁}(i) against site i = 1 … 100 for the published set
n₁ = 30, 40, 45, 50, 55, 60, 65, 70, 80. Lines with ±1σ bands, viridis dark (30) → light (80),
alternating solid/dashed so neighbours are distinguishable in greyscale. Identify n₁ by a
discrete colour bar to the right of the frame (ticks at the nine values), not by labels in the
plot. Axes: i from 0 to 100; ρ from 0.2 to 0.9 (as [YY]).

**Panel (b) (report version only).** Shock midpoint x_s(n₁) against n₁ for all n₁ with
x_s inside 5 … 95: markers with ±1σ band; thin line of slope −1/(ρ₊ − ρ₋) through the weighted
centre of n₁ = 45 … 60 (test L14); the published x_s from [L2S] E.1 as open grey squares (with
the abscissa shift +1). Axes: n₁ (particles), x_s (site).

**Check figure** (`YY_fig2_check.png`): our nine curves with the digitised published curves
(`YY_fig2_digitized.csv`, published i + 1 = our i) as thin grey dashed lines. If test L15 finds the
published labels fit better as n₁ − 1, draw a second panel with that pairing; both panels titled
outside the frame ("label n₁", "label n₁ − 1").

**What must match** (L11, L14–L16): the sum rule exactly; error-function shapes with plateaus
ρ₋ ≈ 0.29 and ρ₊ ≈ 0.73; curves for n₁ < 40 and n₁ > 70 deviate from the shape of the others
([YY] caption); per-curve rms against the published curve ≤ 0.01 for the better label pairing.

**Caption must state:** N, β, all rates, T, seeds, events; definition of the conditioning
(n₁ > n₂, one arm of the boomerang, time-weighted); ρ₋ and ρ₊ with errors and their comparison
with β and 1 − β (L13); the shock slope against −1/(ρ₊ − ρ₋); the result of L15 **including the
n₁ − 1 finding** (every published curve sums to n₁ − 1, ours to n₁ exactly) and that the published
abscissa is zero-based.

**Why it matters for the next stage.** Each curve is one position of a shock; n₁ is the shock
coordinate. The drive moves this shock. [YY] Fig. 11 compares driven profiles directly with
Fig. 2, so TL2 is the reference the drive stage will use.

---

## TL3 — effective potential f_N(d) across the transition (physics, extra slide)

**File:** `figures/TL3_kmc_effective_potential_N50-400.png`; check (for the [AHR] part)
`Ref Figures/AHR_fig3_check.png` comes from VL5.
**Data:** R3 + R1 (N = 200) → `data/TL3_fef.csv`.

**Definition** ([L2S] B, D.3): f_N(d) = −(1/N) ln P_N(Nd), d = (n₁ − n₂)/N, parity-paired bins,
shifted to min f = 0. This is the "free energy functional" of [AHR] Eq. (1.11), and the
"potential" in which [YY] (Sec. II) describe the shock as random-walking.

**Layout.** Three panels side by side, sharing the y axis: β = 0.265, 0.275, 0.285 (the β values
of TL1, so the two figures read together). x: d from −0.8 to 0.8; y: f_N(d) − min f, common range
chosen from the data (expected ≲ 0.01; do not clip). Lines N = 50, 100, 200, 400 (viridis dark →
light, line styles solid/dashed/dash-dot/dotted), ±1σ bands. Unsampled bins left empty (gaps in
the line), never bridged.

**What to look for (hypotheses; the caption reports what is observed):**
- 0.265: two minima at ±d* that sharpen with N (broken phase; the barrier height Δf is what makes
  τ grow like e^{NΔf}, cf. TL4 and test L32).
- 0.275: a flat bottom (first-order coexistence: P_N(d) nearly uniform between the arms, the shock
  wanders freely). [AHR] identify the transition by exactly this flatness.
- 0.285: [EPSZ] predict a shallow double well near d = 0 at moderate N (their "ld/ld" phase) that
  disappears as N grows (β₂(L) moves down towards 0.2735). If our N = 50 … 400 show the wells
  shrinking with N, that is a direct reproduction of the [EPSZ] finite-size result; if not, say
  so.

**Caption must state:** definition, bin pairing and its reason (L27), N set, runs, seeds,
events per N, which bins are unsampled and why (L30), that symmetric runs are folded (exact CP),
and the size trend (L31) as observed.

---

## TL4 — flip time τ(N): the symmetry breaking is real (physics, extra slide)

**File:** `figures/TL4_kmc_exact_flip_time_vs_N_b0.15.png`; check
`5) Two-Species TASEP Exact/Ref Figures/EFGM-L_fig4.png` (existing crop; do not copy) with
`Ref Figures/EFGM-L_fig4_check.png` (ours overlaid on a log₁₀ axis identical to theirs).
**Data:** R4, R5; exact from `5) Two-Species TASEP Exact/data/F7_flip_time.csv` (read in place)
→ `data/TL4_flip_time.csv`.

**Layout.** One panel. x: N, linear, 0 … 170 (0 … 130 if N = 160 is not run). y: τ, logarithmic,
in units of the inverse hop rate.
- Exact (stage 5, N = 4 … 12): filled black circles joined by a thin black line.
- KMC, stationary autocorrelation estimator ([L2S] D.4-1): white-rimmed viridis circles with a
  ±1σ band joined across N.
- KMC, ensemble-decay ([EFGM-L] method, D.4-2) at N = 6, 10, 40, 80: open squares.
- KMC, τ_res/2 (D.4-3) at N ≥ 40: open triangles.
- [EFGM-L] Fig. 4 readings ([L2S] E.3): open grey diamonds.
- Weighted fit ln τ = a + bN over N ≥ 40: thin dashed line over its fit range only.

**What must match** (L33–L38): KMC = exact at N ≤ 12 (3σ); the three estimators agree; [EFGM-L]
within ± 0.15 in log₁₀ τ.

**Caption must state:** β = 0.15 and all rates; definition τ = 1/(slowest CP-odd rate) and why all
three estimators measure it (and the factor 2 for residence times); runs, seeds, flips per point;
b with error, and the stretched-exponential remark of [EFGM-L] with our y (L39); the meaning:
at finite N the state is exactly symmetric, but the time to restore the symmetry grows
exponentially with N, so for N → ∞ the broken state is permanent.

**Why β = 0.15 and not 0.275:** it is the published point (exact and [EFGM-L] anchors). At 0.275
the flips at N = 200 are frequent (TK3: 1626 sign changes in T = 2×10⁷), which is why [YY] can
drive the system there. One sentence in the caption.

---

## Verification figures

### VL1 — exact anchors at any N (required)
**File:** `figures/VL1_kmc_vs_exact_largeN_anchors.png`. Data R6.
(a) Relative deviation J_KMC/J_exact − 1 against N = 50 … 400 for the β = 1 line (circles; exact
(N+1)/(2(2N+1))) and the α₂ = 0 reduction (squares; Derrida), ±1σ bands, thin zero line.
(b) ρ₁(i) at N = 200, α₂ = 0, β₁ = 0.275: exact Derrida profile as a line, KMC markers every
5th site plus all of the first and last 10 sites. Tests L5, L6.

### VL2 — [EFGM] Monte Carlo profiles, N = 256 (required)
**File:** `figures/VL2_kmc_profiles_N256_EFGM.png`; crops `Ref Figures/EFGM_fig2.png` …
`EFGM_fig5.png`; check `Ref Figures/EFGM_profiles_check.png` (side by side, same axes).
2 × 2 panels: β = 2 (power-law symmetric, [EFGM] Fig. 2b), 0.4 (low-density symmetric, Fig. 3b),
0.3 (ld-ld, Fig. 4b), 0.1 (hd-ld, Fig. 5b). Each: ρ₁(i) solid, ρ₂(i) dashed, hole density
ρ₀(i) = 1 − ρ₁ − ρ₂ dotted, against i = 1 … 256, y from 0 to 1 (their axes). Broken panels: the
short-run profile (T ≈ 0.2 τ, from all1, as [EFGM] did) as lines, the full folded profile as thin
grey lines. Test L40. Caption: run lengths against the measured τ at N = 256.

### VL3 — [AHR] Figs. 9–10: species-2 profiles at and below the transition (required)
**File:** `figures/VL3_kmc_rho2_vs_i_over_L_AHR.png`; crops `AHR_fig9.png`, `AHR_fig10.png`.
(a) β = 0.275, (b) β = 0.26; ρ₂ against i/L for L = 50, 100, 200 (line styles), ±1σ bands; in
(a) the straight line of [AHR] Eq. (3.4) as a thin grey dashed line (take the equation from the
paper; if it has free parameters, fit them and say so). Test L41. Physics: at the transition the
shock is delocalised over the whole lattice, so the *average* profile is a straight line; below
it the profile has plateaus. This is the same shock as TL2, seen without conditioning.

### VL4 — bridge: the large-N analysis code on exact small-N data (required)
**File:** `figures/VL4_kmc_vs_exact_cond_profiles_fef_N10.png`. Data R9 and the stage-5 solver.
(a) Conditioned profiles ρ_{n₁}(i) at N = 10, β = 0.2675, all n₁ with P₊(n₁) ≥ 10⁻³: exact lines
(computed from the stage-5 P(c)), KMC white-rimmed markers. (b) f_N(d) at N = 8 and 10, exact
lines, KMC markers. Tests L12, L29. This is the figure that justifies trusting TL2 and TL3: the
same functions in `largeN.py` produce both.

### VL5 — [AHR] Fig. 3: f_L(d) at β = 0.3 (required)
**File:** `figures/VL5_kmc_fef_b0.3_AHRfig3.png`; crop `AHR_fig3.png`, check `AHR_fig3_check.png`.
f_L(d) − f_L(0) against d for L = 200, 400 (600, 1000 optional; ask first, cost ∝ L³), in
[AHR]'s convention (shifted by f_L(0), not by the minimum). Test L28.

### VL6 — [EPSZ] Fig. 1: majority and minority densities vs β (optional, ask first)
**File:** `figures/VL6_kmc_rho_maj_min_vs_beta_EPSZ.png`. Data R10.
Position of the global maximum of the folded p(n₁, n₂)/N, majority (filled) and minority (open)
density, against β = 0.265 … 0.295 for N = 200, 400; [EPSZ] β₁ = 0.2735 as a thin grey dashed
vertical line and their L = 500 panel as the crop. Tests whether the (hd/ld)–(ld/ld) jump sits at
the same β for our sizes.

### VL7 — Binder cumulant at large N (optional)
**File:** `figures/VL7_kmc_binder_N50-200.png`. U_N(β) for N = 50, 100, 200 from R1/R3 (and R10 if
run), with the exact N = 8, 10 curves of stage 5 (`F8_binder_scan.csv`, read in place) as thin
lines. Purpose: continue TE6/TC6 to large N and show where the crossings go (stage 5: converging
from below, extrapolations 0.29–0.44 depending on the model). Caveat in the caption: near a
first-order transition U_N need not cross cleanly.

### VL8 — [EFGM-L] Fig. 3: flips in time (optional, slide illustration)
**File:** `figures/VL8_kmc_d_vs_t_N80_b0.15.png`; crop `EFGM-L_fig3.png`.
d(t) = (n₁ − n₂)/N against t for one run at N = 80, β = 0.15, averaged over windows of 1000 MCS as
[EFGM-L] did. They plot the current difference; we plot the density difference, which they
report behaves the same way. Say so in the caption.

---

## Slides

- **Main slide "Two Species: Large N":** TL1 (left), TL2 (right). Takeaway line on the main
  slide only, e.g. "At N = 200 the distribution splits into two broken states; each state is a
  shock whose position is set by n₁."
- **Extra slide:** TL3 (left), TL4 (right), captions only.
- **Backup:** VL4 (why the large-N analysis is trusted), VL1, VL2, VL8.

Report: TL1–TL4 in the results; VL1–VL5 in a validation subsection or appendix.

---

## Captions file

`data/fig_summary_largeN.txt`, one line per PNG:
`caption <file>.png: <what is plotted>; <all parameters>; <runs, seeds, events, warm-up>;
<error method>; <test outcomes with numbers>; <data files>`, written by `fig_largeN.py` from the
data (test L43). No number is typed by hand.
