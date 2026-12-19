# Two-species TASEP, mean-field and domain-wall theory: figures (stage 11)

Companion to `MEANFIELD_2SPECIES.md` (**[MF]**: Parts A–K, tests M1–M50, reference values Part F).
References as there.

## 0. Figure standard

As stage 9 (`9) Two Species Large N Driven/DRIVEN_FIGURES.md` §0), with the copied `PRES_RC`:
- PNG, 300 dpi (raster for every main and report figure); square or 4:3 panels as stated.
- **Mean field = lines** (theory). Raw broken state solid, CP-symmetrised state solid in a second
  tone, unstable symmetric state dashed. **KMC = markers with light ±1σ bands** (no error-bar lines,
  no caps). **Exact = black** (thin line, or filled black circles at small N, under the markers).
  Published data: thin grey dashed lines or open grey markers.
- **No text, numbers or arrows inside the plot area.** Named positions (τ_c, [YY] letters,
  β_crit, β_HL) go on the top or right axis as tick labels, outside the frame (as the letters of
  TD4). Panel letters outside the frame.
- Axis labels with units: τ and t in units of the inverse hop rate, particle numbers in particles,
  sites in sites, speeds in sites per unit time. Viridis; distinguish series by style first.
- Never smooth, never drop points; unconverged driven points (C.2) are drawn as open markers and
  listed in the caption.
- Captions are written by `fig_meanfield.py` from the data into `data/fig_summary_meanfield.txt`.
- Every reproduction of a published figure gets three files: ours (`figures/`), the crop
  (`Ref Figures/`, or the existing crop in folder 8, read in place) and a `_check.png` overlay.

---

## TM1 — mean-field phase diagram ([EFGM-L] Fig. 1)

**File:** `figures/TM1_mf_phase_diagram_EFGM-L_fig1.png`; crop `Ref Figures/EFGM-L_fig1.png`
(new, from the PRL PDF in the main folder); check `Ref Figures/EFGM-L_fig1_check.png`.
**Data:** MS1 → `data/TM1_phase_diagram.csv`.
(a) The (α, β) plane, 0 … 2 on both axes, symmetric rates: the mean-field boundaries MC/LD,
LD/ld-ld (pitchfork), ld-ld/hd-ld as lines; regions identified by tick labels on the right axis
or in the caption, not by text in the plot. (b) Zoom β = 0.25 … 0.35 for α = 0.3 … 2: the narrow
ld-ld window between the two lower lines; [AHR] Table I β_crit(α) as open grey diamonds; the KMC
working point (α, β) = (1, 0.275) as a filled black marker.
Caption: equations of the boundaries (A.2), β_HL = 0.32896 and 1/3 at α = 1, the [AHR] values, and
the statement that mean field places the transition ≈ 0.054 above the exact value (M3, M7).

## TM2 — plateau densities: the effective entry rate

**File:** `figures/TM2_mf_vs_kmc_plateaus_N100_b0.2675.png`. **Data:** TL2 product (stage 8,
in place) and MS2 → `data/TM2_plateaus.csv`.
(a) KMC conditioned profiles ρ_{n₁}(i) of TL2 for n₁ = 45, 50, 55, 60 (thin lines with bands,
viridis); mean-field plateau levels α₁* (lower) and 1 − β (upper) as dashed horizontal lines;
the one-species expectation ρ₋ = β as a thin grey dotted line. (b) α₁*(β) and 1 − β against
β = 0.15 … 0.33 (mean-field lines), with the single KMC pair (β = 0.2675) as markers with errors;
β_crit and β_HL as top-axis ticks.
Caption: M24 numbers; the [L2S] L13 definitions of ρ±; what the comparison shows.

## TM3 — static currents and order parameter against KMC, N = 200

**File:** `figures/TM3_mf_vs_kmc_static_N200.png`. **Data:** R1, DR7 (in place), MS2 →
`data/TM3_static_vs_beta.csv`.
(a) Mean current (J₁ + J₂)/2 against β = 0.15 … 0.40: lattice mean field at N = 200 (raw broken
branch, symmetric branch dashed where unstable), KMC R1 markers (β = 0.265, 0.275, 0.285).
(b) ⟨|n₁ − n₂|⟩/N against β: mean field (|n₁ − n₂|/N of the broken branch; 0 on the symmetric),
KMC R1 markers. (c) The asymmetric static points (DR7: (0.175, 0.375), (0.225, 0.325)): J₁, J₂,
n₁/N, n₂/N as paired bars or markers, mean field vs KMC (no text in the plot; values in the
caption).
Caption: M22, M23; the mean-field broken phase extends to 0.329, the KMC one does not.

## TM4 — small N: mean field against the exact solution

**File:** `figures/TM4_mf_vs_exact_small_N.png`. **Data:** MS2, MS3, exact solver, TE6 (in place)
→ `data/TM4_small_N.csv`.
(a) J and ⟨n⟩/N at β = 0.275 against N = 2 … 10: exact (black circles and line), mean field
CP-symmetrised (line), mean-field symmetric state (dashed). (b) The instability locus β_sym(N)
(mean field, N = 2 … 400, log N axis) with the exact finite-N loci of TE6 (δ = 1, open black
circles) and horizontal lines at 0.275 (thin black) and 1/3 (thin grey dashed).
Caption: M16, M19, M21; mean field breaks the symmetry from N = 5 at β = 0.275 and its locus
reaches 1/3 by N ≈ 20, while the exact loci climb slowly toward 0.275.

## TM5 — hysteresis area and locking against KMC (main slide)

**File:** `figures/TM5_mf_vs_kmc_area_Q_vs_tau_N200.png`. **Data:** MD1, MD2, TD8 (in place) →
`data/TM5_area_Q_vs_tau.csv`.
(a) Δβ = 0.1, (b) Δβ = 0.05: one-lobe |A|/N² against τ/N = 0 … 50 (or 60): KMC TD8 markers with
bands; mean field, CP-symmetrised, as a line; mean-field τ_c as a top-axis tick; the KMC onsets
of D29 (linear-fit rule, threshold rule) as further top-axis ticks. (c) Mean-field dynamic order
parameter Q/N against τ/N for both amplitudes (lines), with coexistence ranges (C.3) shaded light
grey if any.
Caption: M32, M37, M39; the τ_c values with brackets; the saturation values and their KMC
difference; the statement of which KMC onset scales like the mean-field drift.

## TM6 — loops: mean field against KMC

**File:** `figures/TM6_mf_vs_kmc_loops_N200.png`. **Data:** MD1, TD7 (in place) →
`data/TM6_loops.csv`.
2 × 2 square panels, τ = 1000, 2000, 3000, 5000 (Δβ = 0.1); axes ⟨n₁⟩, ⟨n₂⟩ from 0 to 180
particles; KMC loop as markers every 10th phase point (t = 0 open, larger); mean field
CP-symmetrised loop as a line; the diagonal as a thin grey line.
Caption: M38 rms distances; the direction of travel; which τ are locked in mean field.

## TM7 — domain-wall speeds

**File:** `figures/TM7_dwt_shock_speeds.png`. **Data:** MD6, D30 (in place) →
`data/TM7_speeds.csv`.
(a) Mean-field front position x_f(t) after a switch, Δβ = 0.1 and 0.05 (lines), with the
quasi-static domain-wall slopes V as thin dashed lines over the fit window only. (b) Speeds:
domain-wall V (from the closed form), mean-field front speed (M42), mean-field apparent speed
(D30 estimator, M43) at τ = 2000 and 5000, and the KMC D30 values (markers with bands), against
Δβ or τ as appropriate (two small panels if clearer).
Caption: M40–M44; the estimator-bias question for D30.

---

## Verification figures

### VM1 — static numerics
`figures/VM1_mf_static_convergence.png`: (a) |J_lattice(N) − J_closed form| against N (log–log)
for hd-ld (β = 0.275), LD (0.40), MC (β = 2); (b) continuum BVP minus lattice (J and bulk profile)
against N (M17); (c) β = 1 line: J_MF(N) and the exact (N+1)/(2(2N+1)) against 1/N, KMC R6 markers
(M12).

### VM2 — driven numerics
`figures/VM2_mf_driven_validation.png`: (a) RK4 error against dt (log–log) with the fitted order
(M27); (b) N = 6: symmetrised mean-field ⟨n₁⟩(t_i) and exact Floquet ⟨n₁⟩(t_i) over one period at
τ = 30 and 120 (M36); (c) N = 1: mean field minus exact over one period (round-off level, M28).

### VM3 — tracker and estimator checks
`figures/VM3_front_tracker_and_D30_check.png`: (a) one-species front position against t with the
exact domain-wall slope (M41); (b) the D30 estimator applied to the stage-9 DR8 files, reproducing
0.206 and 0.278 (M43a).

---

## Slides

- **"Mean field against Monte Carlo: hysteresis"** (main): TM5 (left), TM1 (right).
- **Extra slides, captions only:** TM2 + TM4; TM3 + TM6; TM7 + VM2.

## Captions file

`data/fig_summary_meanfield.txt`, one line per PNG, written by `fig_meanfield.py` from the data.
