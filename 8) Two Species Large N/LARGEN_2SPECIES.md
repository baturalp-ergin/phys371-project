# Two-species TASEP at large N (static, constant rates): code, runs and tests

Stage 8 of the project (workplan B9, static part). Read first: the project rules, `BKL_METHOD.md`,
`6) Two-Species BKL Monte Carlo/KMC_2SPECIES.md` (cited **[K2S]**) and
`5) Two-Species TASEP Exact/EXACT_2SPECIES.md` (**[EX2]**). The figures of this stage, with their
reference figures and pass criteria, are specified in the companion file **`LARGEN_FIGURES.md`**
(cited **[FIG]**). This file says how to produce the data and how to prove it is right.

References: **[YY]** Yeşil & Yalabık, PRE 93, 012123 (2016) = `../Article.pdf`;
**[EFGM-L]** Evans, Foster, Godrèche & Mukamel, PRL 74, 208 (1995); **[EFGM]** the same authors,
J. Stat. Phys. 80, 69 (1995); **[AHR]** Arndt, Heinzel & Rittenberg, J. Stat. Phys. 90, 783 (1998);
**[EPSZ]** Erickson, Pruessner, Schmittmann & Zia, J. Phys. A 38, L659 (2005). The PDFs are in the
parent folder `Phys 371 Proje/` (one level above `code/`); read them there, do not copy them.

The periodic drive is **not** part of this stage. It is the next stage (spread, hysteresis);
this stage gives it the static baseline it needs.

---

## 0. Scope and what is reused

**No new C code.** Everything this stage needs is already implemented and validated in
`6) Two-Species BKL Monte Carlo/tasep2.c` (157 tests passed, [K2S] Part G):
`--cond` (conditioned profiles ρ_{n₁}(i) on n₁ > n₂), `--init empty|all1|all2`,
`--series K` (instantaneous n₁(t), n₂(t)), the folded histogram, block errors, `--profile-blocks`.

- Build with `6) Two-Species BKL Monte Carlo/build.bat` and call `../6) Two-Species BKL Monte
  Carlo/tasep2.exe` (on Linux: `tasep2`) by relative path.
- **Do not copy** `tasep2.c`, the executable or `mt19937ar_lib.o` into this folder. One source,
  one binary.
- If a measurement turns out to be missing in the C code, **stop and ask** before changing
  `tasep2.c`; any change there re-opens stage 6 (all of B1–B18 must be re-run, and B18
  identity with `-- Plain Codes/tasep2.c` must still hold).

New files in `8) Two Species Large N/` (all Python):

| File | Content |
|---|---|
| `LARGEN_2SPECIES.md` | this file |
| `LARGEN_FIGURES.md` | figure specification [FIG] |
| `digitize_ref_figs.py` | already written: reads the vector paths of [YY] Figs. 1–2 from `../Article.pdf` and writes the reference data in `Ref Figures/` |
| `largeN.py` | run driver (calls `tasep2.exe`, one function per run family) **and** the analysis library (Part D) |
| `test_largeN.py` | tests L1–L45 (Part F); `--quick` runs the subset that takes < 5 min |
| `fig_largeN.py` | figures TL1–TL4 and VL1–VL8 of [FIG] |
| `Ref Figures/` | reference crops and digitised data (Part E) |
| `figures/` | our PNGs |
| `data/` | run outputs (ignored by Git except the files listed in Part H) |

---

## A. Physics this stage must show

At finite N the steady state is **exactly** CP-symmetric ([EX2] §0.1): ⟨n₁ − n₂⟩ = 0 at every β.
Spontaneous symmetry breaking is a statement about N → ∞ at times shorter than the flip time.
Small N (stages 5–7) cannot show it; this stage must. Four questions, one figure each:

1. **What does the broken state look like?** p(n₁, n₂) at N = 200 is a boomerang; the arms are
   the two symmetry-related states ([YY] Fig. 1 → TL1).
2. **What is a point on an arm?** A shock in species 1 between a low-density region at the entry
   and a high-density region at the exit; n₁ fixes the shock position ([YY] Fig. 2 → TL2).
3. **Where is the transition and what kind is it?** The effective potential
   f_N(d) = −(1/N) ln P_N(d), d = (n₁ − n₂)/N ([AHR] Eq. 1.11): double well below β_c, flat
   bottom at β_c (first-order, freely wandering shock), single well above (→ TL3).
4. **Is the breaking real?** The flip time τ(N) grows exponentially with N ([EFGM-L] Fig. 4) and
   connects to the exact small-N values of stage 5 (→ TL4).

Established reference numbers (use as checks, never as inputs):
- β_c = 0.275(1) at α = δ = 1 ([AHR], from L ≤ 11 and Monte Carlo, Fig. 14).
- [EPSZ] at γ = δ = 1: the (hd/ld)–(ld/ld) transition at β₁ ≈ 0.2735, nearly independent of L;
  the (ld/ld)–(symmetric) transition β₂(L) moves down with L, β₂(500) ≈ 0.284,
  β₂(L) − β₁ ∝ L^−0.63; the (ld/ld) phase is a finite-size effect.
- Our exact finite-size crossings at δ = 1 converge from below: 0.2011 (6,7), 0.2333 (7,8),
  0.2544 (8,9), 0.2687 (9,10) (stage 5, TE6).

Consequence for [YY] Fig. 1: at N = 200, β = 0.285 may lie in the finite-size (ld/ld) window
(the [EPSZ] power law suggests β₂(200) ≈ 0.29). This is a **hypothesis to test**, not an
assumption; the captions describe what is observed.

---

## B. Definitions (all time-weighted, as [K2S] Part C)

| Symbol | Definition | Source in the C output |
|---|---|---|
| p(n₁,n₂) | fraction of time with n₁, n₂ particles | `[p]` section |
| p_fold | [p(n₁,n₂) + p(n₂,n₁)]/2 | `[p_folded]` |
| P_N(m) | Σ p(n₁,n₂) over n₁ − n₂ = m | from p |
| d | (n₁ − n₂)/N | — |
| f_N(d) | −(1/N) ln P_N(Nd), shifted so that min f = 0 | from p |
| ρ_{n₁}(i) | ⟨[τ_i = 1] \| n₁, n₁ > n₂⟩ | `[cond]` |
| P₊(n₁) | Σ_{n₂<n₁} p(n₁,n₂): time weight of each conditioned curve | from p |
| x_s(n₁) | shock midpoint: site where ρ_{n₁}(i) crosses (ρ₋ + ρ₊)/2, linear interpolation | from cond |
| ρ₋, ρ₊ | plateau densities of species 1 at the entry and exit side, mean of ρ_{n₁}(i) over i = 11…25 and i = 76…90 for n₁ = 45…60 | from cond |
| U_N | 1 − ⟨m⁴⟩/(3⟨m²⟩²), m = n₁ − n₂ | from p |
| τ(N) | flip time = 1/(slowest CP-odd relaxation rate) ([EX2] F7 rules) | Part D.4 |

**Parity.** n₁ − n₂ and n₁ + n₂ have the same parity, and P_N(m) shows an even/odd zigzag
(stage 5 found it at small N). For f_N use bins of width 2 in m: pairs (2k, 2k+1) and their mirror
(−2k, −2k−1), so that every bin contains one even and one odd value and the folded f is symmetric.
Report the zigzag amplitude before pairing (test L27).

**Fold only what is symmetric.** p_fold is legitimate for β₁ = β₂ (exact CP symmetry). It is
**never** used for the asymmetric panel (β₁, β₂) = (0.265, 0.285).

---

## C. Runs

Rates: α₁ = α₂ = γ₁ = γ₂ = δ = 1 unless stated; β₁ = β₂ = β. Seeds of this stage start at
800 000 (stage 6 used lower ranges); record them. Default init: empty; every family has at least
one all1 and one all2 run (test L22). Events per second on the PC ≈ 1.4×10⁷ (TK3: 9.54×10⁸
events in 70 s at N = 200); at N = 200, β = 0.275 there are ≈ 48 events per unit time.

| Family | Purpose | N | β | t_warm | T per seed | Seeds | Flags | Cost (est.) |
|---|---|---|---|---|---|---|---|---|
| R1 | TL1 ([YY] Fig. 1) | 200 | 0.285, 0.275, 0.265, and (β₁,β₂) = (0.265, 0.285) | 10⁵ | 2×10⁷ | 5 | `--series 20000 --profile-blocks 20` | ≈ 25 min |
| R2 | TL2 ([YY] Fig. 2) | 100 | 0.2675 | 10⁵ | 4×10⁷ | 5 | `--cond --series 20000` | ≈ 10 min |
| R3 | TL3 (f_N) | 50, 100, 400 (200 = R1) | 0.265, 0.275, 0.285 | 10⁵ (N ≤ 100), 4×10⁵ (N = 400) | 5×10⁷ (N ≤ 100), 10⁸ (N = 400) | 5 | `--series 20000` | ≈ 2.5 h |
| R4 | TL4 (τ) | 4, 6, 8, 10, 12, 20, 40, 60, 80, 100, 120; optional 160 | 0.15 | 20 τ_guess | 10⁴ τ_guess (N ≤ 12), ≥ 100 τ_guess (N ≥ 20) | 5 | `--series K` with T/K = τ_guess/40 | ≈ 1 h; N = 160 ≈ 3 h |
| R5 | τ by ensemble decay ([EFGM-L] method) | 4, 6, 8, 10, 12, 40, 80 | 0.15 | 0 | 5 τ_guess | 2000 (N ≤ 12), 500–2000 | `--init all1 --series 200` | ≈ 20 min |
| R6 | VL1 exact anchors | 50, 100, 200, 400 | β = 1; and α₂ = 0, β₁ = 0.275 | 10⁴; at N = 400 also 2×10⁴ and 4×10⁴ | 10⁷ | 5 | `--profile-blocks 20` | ≈ 25 min |
| R7 | VL2 ([EFGM] profiles) | 256 | 2, 0.4, 0.3, 0.1 | 10⁴ | see note | 5 | `--series 20000` | ≈ 15 min |
| R8 | VL3 ([AHR] Figs. 9–10) | 50, 100, 200 | 0.275, 0.26 | 10⁵ | 5×10⁷ | 5 | — | ≈ 30 min |
| R9 | VL4 bridge to exact | 8, 10 | 0.2675, 0.275 | 10³ | 1.25×10⁷ | 40 | `--cond --series 20000` | ≈ 5 min |
| R10 | VL6 optional ([EPSZ] Fig. 1) | 200, 400 | 0.265…0.295 step 0.0025 | as R3 | as R3 | 3 | — | ≈ 3 h, ask first |

**Correction (2026-11-29): R4, R5, R6, R9.** (i) R4 at N ≤ 12: T = 10⁴ τ_exact per seed (was
≥ 100 τ_guess; 100 τ gives τ to ≈ 10 %, too weak to catch a factor-2 error) and series spacing
T/K = τ_guess/40 (was ≤ τ_guess/20: with K set at exactly τ_exact/20, every N whose measured τ
came out below τ_exact failed L37 by a hair; τ/40 gives L37 a factor-2 margin). (ii) R5 also at
N = 4, 8, 12, 2000 runs each, so that L33 has estimator 2 at every N = 4…12. Seeds
8 040 000 + 10 000 j + k with j = 0, 1, 2, 3, 4 for N = 6, 10, 4, 8, 12. The 2000 runs of one N
are collected by `largeN.py` into one file `data/R5_N<N>_b0.15_all1_ensemble.csv` (every seed
listed, one build and one source hash checked); the raw run files are then deleted. (iii) R6 with
`--profile-blocks 20` (for the T² of L6 and L10; the flag is inert, L3), and at N = 400 the
warm-up doubling of [K2S] Part E: t_warm = 10⁴, 2×10⁴, 4×10⁴, 5 independent seeds each
(805 230…, 805 430… at β = 1; 805 330…, 805 530… at α₂ = 0). (iv) R9 as 40 seeds × T = 1.25×10⁷
(was 5 × 10⁸, same cost) so that L12 and L29 can use the full covariance over seeds; seeds
808 000 + 10 j + k for k < 5 (the first design's files, overwritten) and 808 100 + 50 j + (k − 5)
for k = 5…39; init all1 for k mod 5 = 3, all2 for k mod 5 = 4.

τ_guess for R4/R5: the exact value for N ≤ 12 ([EX2] D/F7 table, Part E.3 below); above that the
[EFGM-L] Fig. 4 reading (Part E.3), and once two KMC points exist, extrapolate. Re-run a point
whose run length came out below 50 measured τ.

**Correction (2026-11-29), R4 and R5 at large N** (user, STOP 2). R4 at N = 20, 40, 60, 80, 100, 120
(N = 160 not run): τ_guess from the [EFGM-L] readings of Part E.3, log₁₀ τ interpolated linearly
in N; T = 2000 τ_guess per seed for N ≤ 80, 1000 τ_guess at N = 100, 500 τ_guess at N = 120 (cost),
t_warm = 20 τ_guess, series spacing τ_guess/40, seeds 803 050 + 10 j + k (j = 0…5 for N = 20…120).
R5 also at N = 40 and 80: 2000 runs each, T = 5 τ_guess, seeds 8 090 000 + k and 8 100 000 + k,
collected into the ensemble files as at N ≤ 12. Estimated cost 4.9 core-hours.

R7 note: β = 0.3 and 0.1 are broken phases. [EFGM] measured them for a time **shorter than the
flip time** (their Sec. 4); do the same (start from all1, T ≈ 0.2 τ(256)), **and** record the full
run so the folded profile can be shown too. β = 2 and 0.4 are symmetric; ordinary runs.

**Reuse, do not duplicate.** R1's three symmetric runs are the N = 200 data of TL3. R2 and R9 are
read by both TL2 and the tests. A rerun overwrites the same file (names are deterministic,
Part G). Never write `_v2`, `_new`, `(1)` or dated copies.

**Where to run.** C runs on the PC. The Python analysis uses fits (`np.polyfit`, `curve_fit`),
which crash in Spyder's runtime Python (the project rules §3): run `test_largeN.py` and `fig_largeN.py`
in the cloud or with the python.org install.

---

## D. Analysis (in `largeN.py`)

### D.1 Reading
One parser for the `tasep2` CSV sections (`[p]`, `[p_folded]`, `[cond]`, `[blocks]`,
`[profile_blocks]`, `[series]`, header). Pool seeds by averaging time-weighted quantities with
weights T; errors from the scatter over seeds **and** from blocks, and report both (they must
agree, test L24).

### D.2 Contours (TL1)
Highest-probability regions exactly as TK2/TK3: the smallest set of cells taken in order of
decreasing p that reaches 75 % (and 25 %) of the probability. For outlines at N = 200, select the
cells on p smoothed with a Gaussian of 1.5 cells (removes single-cell noise only); the enclosed
masses quoted are those of the unsmoothed p. Return, per level: enclosed mass, number of connected
components (4-connectivity), and the n₁, n₂ extents of each component.

### D.3 Effective potential (TL3)
P_N(m) from p; parity-paired bins (Part B); f = −(1/N) ln P, shifted to min f = 0.
σ_f = σ_P/(N·P) from block or seed scatter. Plot only bins with σ_f/|f − f_min| ≤ 0.2 or
σ_P/P ≤ 0.2; never interpolate across unsampled bins (the barrier at d = 0 may be unsampled at
large N below β_c, which is itself the physics; say so in the caption).

### D.4 Flip time (TL4)
Three estimators. Use all three where they apply; they must agree (test L30).

1. **Stationary autocorrelation** C(t) = ⟨m(0)m(t)⟩/⟨m²⟩ from the `[series]` of a long run
   (FFT method, mean known to be 0 by symmetry, do not subtract the sample mean). Fit
   ln C(t) linearly on the window C ∈ [0.3, 0.05]; τ = −1/slope. At late times C is dominated by
   the slowest odd mode, so this is the [EX2] τ_flip.
2. **Ensemble decay** ([EFGM-L] method): from `--init all1`, ⟨m(t)⟩ over R5 runs; fit
   ln⟨m(t)⟩ on the same relative window.
3. **Residence time** (N ≥ 40 only): two-threshold telegraph signal, state switches when m crosses
   ±m*, m* = half the arm-tip value of |m|; τ_res = mean residence. For a symmetric telegraph
   process the autocorrelation decays as exp(−2t/τ_res), so **τ = τ_res/2**. Forgetting the 2 is
   the trap this estimator exists to catch.

Errors: estimator 1 by blocks of whole series (≥ 10 blocks of ≥ 10 τ each); estimator 2 by
bootstrap over runs; estimator 3 by the scatter of residence times / √(number of flips).

### D.5 Conditioned profiles (TL2)
From `[cond]`, curves n₁ = 30, 40, 45, 50, 55, 60, 65, 70, 80 (the [YY] set) with their errors.
Derived: ρ₋, ρ₊, x_s(n₁), and the slope dx_s/dn₁ by a weighted linear fit over n₁ = 45…60.
Domain-wall prediction from conservation: a shock with plateaus ρ₋ (left) and ρ₊ (right) moves by
−1/(ρ₊ − ρ₋) sites per added particle.

### D.6 Binder cumulant (VL7, optional)
U_N from p; error by jackknife over seeds. Needs only even moments of m, so it is unaffected by
lobe sampling (but not by poor sampling inside a lobe). Near a first-order transition U_N can dip
below zero; do not force a crossing.

---

## E. Reference data

### E.1 [YY] Figs. 1 and 2 are vector graphics
Both figures are vector paths in `Article.pdf`, so `digitize_ref_figs.py` reads the **plotted
points exactly** (not a hand digitisation). Run it once; it writes to `Ref Figures/`:
`YY_fig1.png`, `YY_fig2.png` (4× crops), `YY_fig1_contours_digitized.json`,
`YY_fig2_digitized.csv`. It needs PyMuPDF (`pip install pymupdf`).

**Fig. 2 (N = 100, β = 0.2675), read-out:**

| n₁ label | x_s (ρ = 0.5 crossing, published abscissa) | ρ at i = 10 | ρ at i = 90 | Σ_i ρ (100 points) |
|---|---|---|---|---|
| 30 | 93.1 | 0.253 | 0.434 | 28.75 (99 points) |
| 40 | 75.8 | 0.289 | 0.669 | 39.00 |
| 45 | 64.3 | 0.292 | 0.723 | 44.00 |
| 50 | 52.9 | 0.292 | 0.729 | 49.00 |
| 55 | 41.9 | 0.290 | 0.732 | 54.00 |
| 60 | 30.7 | 0.300 | 0.730 | 59.00 |
| 65 | 19.2 | 0.373 | 0.731 | 64.00 |
| 70 | 8.2 | 0.532 | 0.736 | 69.00 |
| 80 | — | 0.783 | 0.796 | 79.00 |

Three findings from this read-out, each a test below:
- The published abscissa runs **0…99**: their sites are zero-based. Our site i = published i + 1.
- Plateaus ρ₋ ≈ 0.29, ρ₊ ≈ 0.73. ρ₊ agrees with 1 − β = 0.7325; ρ₋ is **not** β = 0.2675, so
  the one-species coexistence picture (ρ₋ = β) does not hold here. That difference is a
  two-species effect; measure it, do not assume it.
- Shock-position slope (n₁ = 45…60): −2.24 sites per particle, against −1/(ρ₊ − ρ₋) = −2.28.
  Domain-wall conservation holds in the published data.
- **Every complete published curve sums to n₁ − 1.00, not n₁.** Our estimator obeys
  Σ_i ρ_{n₁}(i) = n₁ exactly (test L11). So either their labels are offset by one or their
  estimator differs. Do **not** change our code to match. Compare with the label taken as n₁ and as
  n₁ − 1 (test L15) and report which fits; the caption of TL2 must state the finding.

**Fig. 1 (N = 200), contour read-out** (red = 75 %, green dashed = 25 %; extents in particle
numbers; the plotted paths are split into pieces by their contouring program, so judge
topology on the crop, not on the piece count):

| Panel | (β₁, β₂) | 75 % region | 25 % region |
|---|---|---|---|
| (a) | (0.285, 0.285) | one boomerang, n₁, n₂ ∈ 22…143 | one L-shaped band at the corner, n₁, n₂ ∈ 28…92 |
| (b) | (0.275, 0.275) | one boomerang, n₁, n₂ ∈ 23…150 | one band along both arms, n₁, n₂ ∈ 26…146 |
| (c) | (0.265, 0.265) | one boomerang, n₁, n₂ ∈ 20…158 | **two** separate blobs at the arm tips: n₁ ∈ 88…151 with n₂ ∈ 24…36, and the mirror |
| (d) | (0.265, 0.285) | one blob, n₁ ∈ 108…158, n₂ ∈ 20…40 | one blob, n₁ ∈ 134…152, n₂ ∈ 25…34 |

So as β drops the 25 % region moves from the corner (a) to both full arms (b) to the two tips (c):
the probability concentrates on the two broken states. In (d), β₁ < β₂ (species 1 leaves more
slowly) and species 1 is the majority.

### E.2 Figures read from raster crops (render with PyMuPDF from the PDFs in the parent folder)
Save as `Ref Figures/<AUTHOR>_fig<k>.png`, as stages 4–5 did.

| Crop | Source | Use |
|---|---|---|
| `AHR_fig3.png` | [AHR] Fig. 3, p. 790: f_L(d) at β = 0.3, L = 200, 400, 600, 1000, shifted by f_L(0) | VL5, test L28 |
| `AHR_fig4.png` | [AHR] Fig. 4, p. 790: minima of f_L(d) vs β, L = 100…600, with mean field | test L28 |
| `AHR_fig9.png`, `AHR_fig10.png` | [AHR] Figs. 9–10, p. 796: ρ₂(i), L = 50, 100, 200, at β = 0.275 (straight line, their Eq. 3.4) and 0.26 | VL3 |
| `AHR_fig14.png` | [AHR] Fig. 14, p. 800: phase diagram (α, β) from Monte Carlo | caption context only |
| `EFGM_fig2.png` … `EFGM_fig5.png` | [EFGM] Figs. 2b–5b (pp. 87–88): Monte Carlo profiles, N = 256, α = q = 1, β = 2, 0.4, 0.3, 0.1 | VL2 |
| `EFGM-L_fig3.png` | [EFGM-L] Fig. 3: J₋ − J₊ vs t, N = 80, β = 0.15 | VL8 optional (slides) |
| `EPSZ_fig1.png` | [EPSZ] Fig. 1, p. L662: ρ_maj, ρ_min of the global maximum of P_L vs β, L = 500…32000 | VL6 optional |

`EFGM-L_fig4.png` already exists in `5) Two-Species TASEP Exact/Ref Figures/`. **Use it from
there; do not copy it.**

Before a crop is used in a test, write the numbers you read from it into the test report (with
the reading uncertainty), then compare. Never adjust a reading after seeing our result.

### E.3 Flip-time anchors (β = 0.15, α = δ = 1)

| N | exact τ (stage 5, `F7_flip_time.csv`) | [EFGM-L] Fig. 4, log₁₀ τ (read, ± 0.05) |
|---|---|---|
| 4 | 34.287 | — |
| 5 | 49.548 | 1.70 |
| 6 | 68.164 | — |
| 8 | 116.590 | — |
| 10 | 182.105 | 2.26 |
| 12 | 267.744 | — |
| 20 | — | 2.95 |
| 40 | — | 3.85 |
| 80 | — | 5.25 |
| 160 | — | 7.80 |

The Fig. 4 axis is log₁₀ (stage 5 established this: log₁₀ 49.548 = 1.695, log₁₀ 182.105 = 2.260),
and the time unit is ours (hop rate 1). Fig. 4's caption does not restate β; stage 5 took
β = 0.15 from their Fig. 3, and the two exact matches confirm it.

### E.4 Exact large-N anchors (any N)
- β₁ = β₂ = 1, α = δ = 1: J_N = (N + 1)/(2(2N + 1)) ([EX2] A.1). N = 50: 0.252475247525;
  100: 0.251243781095; 200: 0.250623441397; 400: 0.250312109863.
- α₂ = 0, α₁ = 1, β₁ = 0.275: one-species TASEP (Derrida), `1) One-Species TASEP Exact/tasep1_exact.py`
  `current`, `density_profile`. J = 0.199375001682 (N = 50), 0.199375000000 to 12 digits
  (N = 100, 200, 400); ρ₁(1) = 0.800625, bulk 0.725. ⟨n₂⟩ = 0 exactly.

---

## F. Tests (`test_largeN.py`)

Pass criteria as [K2S] Part F: single numbers within 3σ; independent sets by χ² inside the
99.73 % interval with no point beyond 4σ; correlated profiles by Hotelling's T² over blocks.
"Report" means the number goes in the report with no pass/fail; it feeds a caption.
Write `data/test_report_largeN.md` with every number, the run files used, and the time.

### F.1 Reuse integrity
| # | Test | Pass |
|---|---|---|
| L1 | Build from folder 6 passes B1 (RNG) and B18 (teaching = compact output) | as stage 6 |
| L2 | SHA-256 of `tasep2.c` at run time equals the committed version; written into every run log | equal |
| L3 | Flags change nothing: N = 100, same seed with and without `--cond`, `--series`, `--profile-blocks` | `[p]` bit-identical |
| L4 | Reproducibility: same seed twice at N = 200 | bit-identical apart from CPU time |

**Correction (2026-11-30), L2.** The stage-8 data were made by `tasep2.c` at commit d9a4dfe;
stage 9 extends `tasep2.c` (new options, output without them bit-identical: test D2 of stage 9).
L2 therefore compares the SHA-256 recorded in every stage-8 run file with
`git show d9a4dfe:"6) Two-Species BKL Monte Carlo/tasep2.c"`, not with the working file.

### F.2 Exact anchors at large N (VL1)
| # | Test | Pass |
|---|---|---|
| L5 | β = 1 line: J₁, J₂ vs (N+1)/(2(2N+1)) at N = 50, 100, 200, 400 | 3σ each, χ² over 8 |
| L6 | α₂ = 0: J vs Derrida, ρ₁(i) vs exact profile (T² on 30 site groups) and its global mode at N = 50, 200, 400; n₂ ≡ 0 (no species-2 event fires); warm-up doubling at N = 400 | 3σ; T²; 3σ; exact zero; 3σ |
| L7 | Exit relation: J₁ = β₁ ρ₁(N) and J₂ = β₂ ρ₂(1) (exit counts vs boundary densities), every run of R1–R3 | 3σ |
| L8 | Entry relation: J₁ = α₁ [1 − ρ₁(1) − ρ₂(1)], same runs | 3σ |
| L9 | Histogram–profile identity: Σ n₁ p(n₁,n₂) = Σ_i ρ₁(i) | relative 10⁻¹² (identity of two accumulators) |
| L10 | Symmetry, ergodic symmetric runs: J₁ = J₂, ρ₂(i) = ρ₁(N+1−i) (T² on 30 site groups, global mode separately), p(n₁,n₂) = p(n₂,n₁) (rms z over cell pairs ≈ 1) | 3σ; T²; 3σ; \|rms z − 1\| ≤ 3σ_boot (bootstrap over seeds) |

**Correction (2026-11-29), L6 and L10 profiles.** T² on the raw profile needs B ≫ N blocks
(N = 400 with 100 blocks is singular). The profile is therefore reduced to 30 site groups: sites
1…5 and N − 4…N each their own group (the boundary structure), the N − 10 interior sites in
20 groups of equal size (sizes differ by one where 20 does not divide N − 10); T² over the
5 × 20 block profiles, F(30, 70). The global density mode, to which every site contributes
alike, is tested separately: the mean of ρ₁ (L6) or of ρ₂(i) − ρ₁(N+1−i) (L10) over
i = N/4…3N/4, against exact (L6) or 0 (L10), within 3σ (block error over the 100 blocks; the
seed-scatter z is reported beside it). Warm-up doubling (L6 at α₂ = 0, with L5 at β = 1):
J and the bulk density at t_warm = 10⁴, 2×10⁴ and 4×10⁴ against exact and pairwise, 3σ each.

**Correction (2026-11-29), L10 p-symmetry.** The tolerance 1 ± 3/√(2·pairs) assumes independent
cells. Neighbouring cells of p(n₁,n₂) are correlated, which widens the spread of rms z but does
not move its mean. The pass interval is now 1 ± 3σ_boot, σ_boot the spread of the pooled rms z
under resampling the seeds with replacement (2000 resamples); the former fixed tolerance is
reported beside it.

### F.3 Conditioned profiles (TL2)
| # | Test | Pass |
|---|---|---|
| L11 | **Sum rule** Σ_i ρ_{n₁}(i) = n₁ for every n₁ in the output | relative 10⁻¹² (exact identity of the lazy accumulation; a failure is a flush bug) |
| L12 | Bridge to exact (R9): ρ_{n₁}(i) at N = 8 and 10 vs exact conditioned profiles computed from the stage-5 P(c) (accumulate P over configurations with given n₁ and n₁ > n₂) | T² per n₁ over the 40 seeds |
| L13 | Plateaus: ρ₊ vs 1 − β = 0.7325 | report the difference with σ; it is a physics result, not a code check |
| L14 | Shock slope dx_s/dn₁ vs −1/(ρ₊ − ρ₋) with our own ρ± | 3σ |
| L15 | Against [YY] Fig. 2 (digitised): per curve rms(ours − published) with the published label read as n₁ and as n₁ − 1, published i + 1 = our i | report both; the better one has rms ≤ 0.01 (line resolution ≈ 0.003, their visible noise ≈ 0.005); if neither does, stop and report |
| L16 | Tail bins: each n₁ of the set has nonzero time in ≥ 90 % of the blocks; relative error of ρ_{n₁}(i) ≤ 2 % in the bulk | both |
| L17 | n₁ > n₂ restriction: recompute from runs started all1 and all2 | T² per n₁ (the restriction makes the lobe irrelevant) |

**Correction (2026-11-29), L12.** `tasep2` writes no block-resolved `[cond]`, so the T² runs over
seeds: R9 has 40 seeds (Part C), each giving one ρ_{n₁}(i). Hotelling T² per n₁ with the full
covariance over seeds; site N is dropped because the sum rule Σ_i ρ_{n₁}(i) = n₁ makes the
covariance singular, so the dimension is N − 1 ≤ 9 ≪ 40; F(N − 1, 41 − N). Outlier limit
t(39) at the Gaussian 4σ tail (4.48). n₁ = N (ρ ≡ 1) is checked exactly.

**Correction (2026-11-29), L14** (user, STOP 2). Reclassified from a 3σ test to "report". Measured
dx_s/dn₁ = −2.255 ± 0.006 against −1/(ρ₊ − ρ₋) = −2.362 with the Part B windows, and −2.236 with
plateaus taken only from curves whose shock lies ≥ 35 sites from the window (a diagnostic chosen
after seeing the data, not a redefinition). The prediction assumes plateau densities independent
of the shock position, but the entry-side plateau drifts with n₁ (0.28–0.30 in TL2); the TL2
caption states this.

**Correction (2026-11-29), L16 and L17** (user, STOP 2). `tasep2` writes no block-resolved
`[cond]`. L16: "time at n₁" per block is read from the `[series]` samples (20 equal blocks per run;
a block counts if one sample has that n₁ with n₁ > n₂); the relative error uses the pooled block
error of `[cond]`. L17: R2 has one all1 and one all2 run, so a T² is not possible; the two curves are
compared on 10 groups of 10 sites by χ²(10), the group error bracketed between sites fully
correlated within a group (σ_g = mean σᵢ, the verdict) and independent sites (σ_g = √(Σσᵢ²)/10,
reported).

### F.4 p(n₁, n₂) (TL1)
| # | Test | Pass |
|---|---|---|
| L18 | Σ p = 1; p = 0 for n₁ + n₂ > N | round-off |
| L19 | HPD masses within 1 % of 75 % and 25 % (discreteness) | yes |
| L20 | **Topology** vs [YY] Fig. 1 (Part E.1): number of components of each level per panel; tip blobs at 0.265; single corner band at 0.285 | equal; if different, run-length doubling (L23) first, then report |
| L21 | Extents vs the digitised contours (Part E.1) | each extent within ± 10 particles (their contouring and smoothing are unknown; our cell outlines are ± 1); report all |
| L22 | Init independence at N = 200, β = 0.275 and 0.265: empty vs all1 vs all2, folded p | T² on the 75 % region cells |
| L23 | Run-length doubling: extents and masses stable | changes < 2σ (seed scatter) |
| L24 | Error honesty (B13 at large N): 20 seeds at N = 200, β = 0.275, scatter of ⟨\|m\|⟩ vs quoted block error | χ² over 19 dof in the 99.73 % interval |
| L25 | Asymmetric panel: not folded; ⟨n₁⟩ > ⟨n₂⟩ for β₁ = 0.265 < β₂ = 0.285 | sign; a swapped argument order fails here |
| L26 | Ergodicity record per symmetric run: sign changes of m, Σ\|p − p_fold\|, rms z of p − pᵀ | report in the caption |

**Correction (2026-11-29), L22 to L24** (user, STOP 2). `tasep2` writes no block-resolved `[p]`.
L22: the 75 % region of the pooled folded p is cut into 6 bins of equal folded mass in |m|; per
run, 20 blocks of the `[series]` give the fraction of samples in each bin; the all1 and all2 runs
are compared with the empty runs by a two-sample Hotelling T², F(6, B − 7), for R1 and again for
L23. L23: run family L23 = the four R1 panels with T = 4×10⁷ per seed, seeds 810 200 + 10 p + k,
inits as R1; extents (union of the components) and the mass of the R1 region are compared with
R1, σ = seed scatter of single-seed values/√5, pass < 2σ (extents: or ≤ 1 particle). L24: the 5
R1 runs of panel (b) plus run family L24, 15 seeds 810 100…810 114 (N = 200, β = 0.275,
T = 2×10⁷, init empty); ⟨|n₁ − n₂|⟩ per seed from p, its block error from 20 blocks of the
`[series]`.

### F.5 Effective potential (TL3)
| # | Test | Pass |
|---|---|---|
| L27 | Parity: zigzag amplitude of P_N(m) (even vs odd m) before pairing; after pairing, f_N symmetric | report amplitude; symmetry by T² on unfolded ergodic runs |
| L28 | [AHR] Fig. 3 (β = 0.3, L = 200, 400): f_L(d) − f_L(0) vs the crop; minima position vs [AHR] Fig. 4 | minima within the reading error; shape reported |
| L29 | Bridge to exact: f_N(d) at N = 8, 10 from KMC vs from the exact p(n₁,n₂) | T² over the 40 seeds |
| L30 | Barrier sampling: crossings of m = 0 per run; mark unsampled bins | report |
| L31 | Size trend: f_N − f_{N/2} per β | report (feeds the caption; no assumption about the limit) |
| L32 | Barrier vs flip time (optional, the strongest physics cross-check): at β = 0.15, barrier Δf_N = f_N(0) − f_N(d_min) for N = 40, 60, 80 against the slope b of ln τ vs N from TL4 | report Δf and b; agreement within 30 % would support τ ∝ e^{NΔf} |

**Correction (2026-11-29), L29.** The block χ² combined the cells of p(n₁,n₂) in quadrature,
ignoring their covariance, and was too large where the seed scatter was not. L29 is now Hotelling
T² over the 40 R9 seeds on the parity-paired P_N (f_N is a function of it), full covariance,
dimension = number of paired bins (8 or 10); the block χ² is kept as a diagnostic.

### F.6 Flip time (TL4)
| # | Test | Pass |
|---|---|---|
| L33 | KMC τ vs exact τ (stage 5) at N = 4, 6, 8, 10, 12, estimators 1 and 2 | 3σ each |
| L34 | Estimators agree: τ_ACF, τ_ens, τ_res/2 at N = 40, 80 | 3σ pairwise; a factor 2 between τ_res and τ_ACF means the 1/2 was forgotten |
| L35 | Fit-window independence: window [0.3, 0.05] vs [0.2, 0.02] | changes < 1σ |
| L36 | Run length ≥ 50 measured τ (≥ 50 flips) at every N | yes, else rerun |
| L37 | Series resolution T/K ≤ τ/20 (R4 sets T/K = τ_guess/40) | yes |
| L38 | Against [EFGM-L] Fig. 4 (E.3) | log₁₀ τ within ± 0.15 at N = 5, 10, 20, 40, 80 (and 160 if run) |
| L39 | Growth law: weighted fit ln τ = a + bN on N ≥ 40; stretched-exponential exponent y from N ≥ 20 | report b, y; [EFGM-L] saw y drift upward with N |

**Correction (2026-11-29), L33.** Estimator 1 at N = 4…12 and estimator 2 at N = 4…12 (R5 now
covers 4, 6, 8, 10, 12), each within 3σ of exact; at N ≤ 12 the R4 run length 10⁴ τ gives
τ_ACF to 3–7 % (the noise of C(t) near the lower end of the fit window, C = 0.05; precision
∝ 1/√T), accepted by the user; the TL4 caption states it.

**Correction (2026-11-29), L37.** R4 sets the spacing T/K = τ_guess/40, so that the criterion
T/K ≤ τ/20, judged with the measured τ, holds with a factor-2 margin; the criterion is unchanged.

### F.7 Literature profiles
| # | Test | Pass |
|---|---|---|
| L40 | [EFGM] Figs. 2b–5b, N = 256 (VL2): bulk densities (mean over i = 64…192) vs values read from the crops | within ± 0.02 of the readings; β = 2 and 0.4 symmetric within 3σ; at 0.1 ρ_maj > ½ > ρ_min; at 0.3 both < ½ |
| L41 | [AHR] Fig. 9 (VL3): ρ₂(i) at β = 0.275 is linear in the bulk; profiles for L = 50, 100, 200 collapse in i/L | linear-fit residuals consistent with σ (χ²); collapse by χ² between sizes |

### F.8 Bookkeeping
| # | Test | Pass |
|---|---|---|
| L42 | Every CSV header: N, all seven rates, t_warm, T, seed, init, program version, compile flags; driver version of `largeN.py` | present |
| L43 | Every number in `fig_summary_largeN.txt` is regenerated by `fig_largeN.py` from the data files (no hand-typed numbers) | regenerate and diff |
| L44 | **No duplicates:** no `tasep2.c`, `*.exe`, `*.o` in this folder; no file names matching `_v[0-9]`, `_new`, `_old`, `copy`, `(1)`, `final`; one PNG per figure name in `figures/`; hash check: (1) no two files with the same content inside this folder, (2) no file elsewhere (tracked, `git ls-files`) identical to a file of this folder, the `-- Plain Codes/txt/` copies excluded | none found |
| L45 | Plain-code identity (after approval of the figures): `-- Plain Codes/fig_2species.py` redraws TL1–TL4 byte-identical (pixel-identical if only PNG metadata differs) | identical |

**Correction (2026-11-30), L42.** The build check applies to the stage-8 run files, made by the
stage-8 build (source at commit d9a4dfe, see L2). The two L4 reproducibility files, which every
run of L4 deletes and remakes, are checked separately: they must carry the current folder-6 build.

**Correction (2026-11-29), L44.** The earlier hash check over all tracked files could not pass:
the `-- Plain Codes/txt/` copies are byte-identical to their sources by the the project rules §5 rule,
and two reference crops (`BE_fig15.png`, `CMZ_fig2.png`) are pre-existing duplicates in folders 1
and 2. The check is now (1) and (2) above, with the txt copies excluded; (1) covers the files of
this folder on disk (raw run outputs in `data/`, untracked and distinct by seed, excepted) and the
tracked ones. Other identical groups elsewhere are listed in the report as pre-existing and are not
deleted or moved.

`--quick`: L1–L4, L9, L11, L18, L19, L42–L44 and L33 at N = 4, 6 only.

**Sensitivity demonstrations** (as [K2S] did for B10/B11), each in a scratch copy in the system
temp folder, never in the repository:
1. Fold the asymmetric panel by mistake → L25 must fail.
2. Drop the factor 1/2 in τ_res → L34 must fail.
3. Read the published Fig. 2 abscissa as one-based → L15 rms must get worse for all curves.

---

## G. Output and naming

`data/<family>_N<N>_b<beta1>[_b2<beta2>]_s<seed>[_<init>].csv`, e.g.
`data/R1_N200_b0.265_b20.285_s800004.csv`. Pooled analysis products:
`data/TL1_p_n1n2_N200.csv` (pooled p, folded p, per panel), `data/TL2_cond_N100_b0.2675.csv`,
`data/TL3_fef.csv`, `data/TL4_flip_time.csv`, `data/VL*_*.csv`. Every derived CSV starts with the
`#` header lines, the list of run files it pools, and the analysis version.

Captions: one file, `data/fig_summary_largeN.txt`, one `caption <file>.png: …` line per figure,
same style as `fig_summary_2species.txt`.

---

## H. Git

Tracked: the `.md` files, `.py` files, `Ref Figures/`, `figures/`, and, force-added because
`data/` is ignored, only the small files the figures and plain codes read:
`data/test_report_largeN.md`, `data/fig_summary_largeN.txt`, `data/TL1_p_n1n2_N200.csv`,
`data/TL2_cond_N100_b0.2675.csv`, `data/TL3_fef.csv`, `data/TL4_flip_time.csv`. Raw run files
stay untracked.

Always `git add -- "<path>"` (or `git add -f -- "<path>"` for data). Commit only after the user
approves. Do not touch the project rules (the user maintains it) or `KMC_2SPECIES.md`.
`KMC_2SPECIES.md` Part H items F9, F11 and F12 are carried out here (as VL2, TL1, TL2); F10 is the
optional VL8; F13–F14 belong to the drive stage.

Text copies: `test_largeN.py` and `fig_largeN.py` get byte-identical copies
`-- Plain Codes/txt/test_largeN_py.txt` and `fig_largeN_py.txt` (the project rules §5 rule), refreshed in
the same commit as any change.

AI log: one line per session in `AI_LOG.md` (model, task, what was verified and how).

---

## I. Order of work

1. Build (L1), `digitize_ref_figs.py`, render the crops of E.2, write the readings into the report.
2. `--quick` tests, then R9 + L12, L29, L33 (the bridges to exact: they validate every analysis
   function before it touches large-N data).
3. R6 + F.2 (exact anchors at large N).
4. R1, R2 → TL1, TL2 and F.3, F.4. **Show TL1 and TL2 to the user before continuing.**
5. R3, R4, R5 → TL3, TL4 and F.5, F.6.
6. R7, R8 → VL2, VL3 and F.7. R10 only if the user asks.
7. Captions, full test run, report, then ask for the commit.
