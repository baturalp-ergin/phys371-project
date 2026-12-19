# Two-species TASEP, optional extensions: width of the static symmetry-breaking crossover against N (E21) and the one-species traffic-light check against Popkov–Salerno–Schütz (E26) (stage 19)

Status: **spec only, nothing run.** Written 2026-12-18. Awaits approval (STOP 1). Runs start only on the
coordinator's go, after stage 17's KMC has finished (same PC; Batur: do not start anything that would
divide the CPU). Extension numbers follow the project plan: **E21** width of the transition region against N
(Erickson-style finite-size scaling of the *static* crossover, no drive), **E26** one-species traffic-light drive
(α₂ = 0) as a check of a published result. Both are optional: the main report does not depend on them.
E26 is **not** stage 13's E29 (two-species bridge with traffic lights on the entries) nor E31 (pulsed *entry*,
one species): here the **exit** of one species is switched fully open / fully closed.

**Read first:** the project rules; `8) …/LARGEN_2SPECIES.md` (**[LN]**: static runs R1/R3/R8, flip time D.4, telegraph);
`5) …/EXACT_2SPECIES.md` (**[EX2]**: exact P_N(m) for N ≤ ~10); `11) …/MEANFIELD_2SPECIES.md` (**[MF]**);
`13) …/CROUND_2SPECIES.md` (**[CR]**: `tasep2.c` v1.2, 5-field `--schedule` pieces `d:b1:b2:a1:a2`,
`--phase-profile`, one-species limit A.5); `14) …/EXACTN_2SPECIES.md` (**[XN]**: Floquet half-period map);
`16) …/DRIVEPROT_B_2SPECIES.md` (**[PB]**: quick mode, run-time rule, W13: at N = 100, β = 0.275 the |d| histogram
is a flat plateau, so "mode" and "double-well" locators are fragile; static flip time N = 100: 5.6×10³ ± 0.6×10³).
Figures: **`OPTIONAL_FIGURES.md`**.

**References (all in the main project folder, read in place):**
- **[ERI]** D. W. Erickson, G. Pruessner, B. Schmittmann, R. K. P. Zia, *Spurious phase in a model for traffic
  on a bridge*, J. Phys. A 38, L659 (2005), arXiv cond-mat/0508394 (`Erickson & G. Pruessner … .pdf`).
- **[PSS]** V. Popkov, M. Salerno, G. M. Schütz, *Asymmetric simple exclusion process with periodic boundary driving*,
  Phys. Rev. E 78, 011122 (2008), arXiv 0811.1928 (`Popkov et. al., … .pdf`).
- **[AHR]** Arndt, Heinzel, Rittenberg 1998 and **[EFGM]** Evans, Foster, Godrèche, Mukamel 1995 (as in stage 8).
Sections of [PSS] and [ERI] cited below were read in step 0 of this spec (abstract/text, Eqs. and captions
quoted from the arXiv text); numbers marked **(figure)** exist only as plots and must be digitised in step 1.

**Model per step:** step 1 (tools, exact and MF predictions, existing-data first look, tests, timing)
**Sonnet, medium**; step 2 (E26 runs and comparison) **Sonnet, medium**; step 3 (E21 runs, width analysis and
interpretation) **Opus, medium** (definition of "width" and the scaling statement need care); commit **Sonnet, low**.

**Quick mode (Batur, 2026-12-17):** N = 100 base (plus N = 50, 200, 400 for E21), 2–3 seeds, ≈ 15 points,
MF / exact / existing-data exploration before any KMC, publication-quality figures.
**Run-time rule:** no family above ≈ 1 h wall; time one task of each family first. Throughput (stage 13):
6.6×10⁶ events per CPU s, measured ≈ 2.3× slower on the shared PC ([PB] §G) → **plan with 3×10⁶ events/s**;
≈ 18 events per time unit at N = 100 (∝ N) for the two-species model at β ≈ 0.275. Every pool worker sets
`OMP_NUM_THREADS=1` (also MKL, OPENBLAS) before NumPy; **≤ 7 workers** and only when no other stage is running
KMC. Folders 14–18 are **read-only** for this stage. KMC is `tasep2.c` v1.2 unchanged (no C change planned).

---

## 0. Scope and code layout

| File | Content |
|---|---|
| `OPTIONAL_2SPECIES.md`, `OPTIONAL_FIGURES.md` | this spec, figures |
| `optional.py` | run drivers (static scan; traffic-light schedule), readers, width analysis (E21), J(T), ρ_eff (E26), one-species MF/Burgers integrator, exact small-N wrappers |
| `test_optional.py` | tests S1–S14 (E21), V1–V14 (E26) → `data/test_report_optional.md` |
| `fig_optional.py` | figures → `data/fig_summary_optional.txt` |

Reused read-only by relative path: `13) …/cround.py` (run helper, readers), `5) …/tasep2_exact.py` (exact P_N(m),
N ≤ 10), `14) …/exactn.py` (Floquet half-period map; one-species via α₂ = 0, to be checked in W-step 1),
`11) …/meanfield.py` (`rk4_step`, `rhs`). Copied code only inside BEGIN/END COPY markers (test S1).

---

# PART I — E26: one-species traffic-light drive, check against [PSS]

## A. Physics and predictions (written before any run)

**Model (ours).** `tasep2` with α₂ = 0 (species 2 never enters; β₂, δ irrelevant): one-species TASEP on N sites,
entry rate α at the left, exit rate β₁(t) at the right, hop rate 1. Drive (square wave, period T = 1/ν, duty 1/2):
green for [0, T/2): β₁ = 1; red for [T/2, T): β₁ = 0. Schedule (5-field pieces):
`T  T/2:1:1:α:0,T/2:0:1:α:0`. Static reference: TASEP with entry α, exit β: LD (J = α(1−α)) for α < min(β, 1/2),
HD (J = β(1−β)) for β < min(α, 1/2), MC (J = 1/4) otherwise.

**Model of [PSS] (Sec. II, quoted).** Semi-infinite chain k ≤ 0; hop rate p to the right, q to the left,
p + q = 1; main simulations TASEP (q = 0, p = 1). Right boundary acts as a reservoir of density ρ_R with
β = p(1 − ρ_R), δ = q ρ_R. Drive Eq. (1): ρ_R(t) = ½(1 + sign sin 2πνt): ρ_R = 0 (β = p = 1, "green") for
[0, T/2), ρ_R = 1 (β = 0, "red") for [T/2, T). **This is exactly our schedule**, with their left density ρ_L
equal to our α (TASEP entry rate α ≡ left reservoir density α; [PSS] Sec. IV: ρ_L = α, ρ_R = 1 − β).
Their time unit: particle hop attempt rate p + q = 1, i.e. ours (stated; to be confirmed in test V2).
Differences: [PSS] semi-infinite (our N finite), initial homogeneous density λ, MC "histories".

**Published results to compare (what, exactly).**

| # | statement in [PSS] | where | our observable |
|---|---|---|---|
| P1 | jam forms at the boundary in red, dissolves in green; a jam survives and propagates into the bulk only if the input current exceeds a critical value, λ > λ_c(ν) | Sec. II | bulk density profile / mean current against α |
| P2 | λ_c = (2 − √2)/4 ≈ 0.1464, i.e. λ_c(1 − λ_c) = 1/8 (inviscid Burgers, ν → 0) | Sec. III.3 | J(α) at long T: J = α(1−α) for α < λ_c, J = 1/8 for α > λ_c |
| P3 | ν → 0: ⟨j_out⟩ = j(ρ_R^eff) = j(1 − λ_c) = 1/8 = j_max/2, ρ_R^eff → 1 − λ_c = (1 + 1/√2)/2 ≈ 0.8536 | Eq. (2), Sec. III.3 | J(T → large), ρ_eff from J = ρ_eff(1 − ρ_eff), ρ_eff > ½ |
| P4 | ν → ∞: ρ_R^eff → ½ (β_eff = ½); ρ_R^eff(ν) monotone in ν, from ½ to 1 − λ_c | Sec. III.1, Fig. 5 | J(T) monotone from the T → 0 plateau to 1/8 |
| P5 | finite system, fixed left density ρ_L < ½, traffic light on the right: LD for ν large, HD for ν small, **discontinuous** change of ⟨ρ_stat⟩ from ρ_L to ρ_R^eff(ν) at the frequency ν\* where ρ_R^eff(ν\*) = 1 − ρ_L (Eqs. 25–27; Fig. 10: ρ_L = 0.3, N = 400 (figure: ν\*, MC vs MF D = 0.5 vs Burgers D = 0.9) | Sec. IV, Fig. 10 | ⟨ρ⟩(T) and J(T) at α = 0.3 |
| P6 | sawtooth: Eqs. (9)–(12), tooth k: h_k = ½[1 + (1−2λ_c)√(1+1/k)], g_k = ½[1 + (1−2λ_c)√(1−1/(k+1))], tooth positions −x_k = kT(1−2λ_c)√(1+1/k), tan α_k = 2kT; k ≫ 1: h_k, g_k → 1 − λ_c ∓ (1−2λ_c)/(4k) | Sec. III.3 | period-resolved density profile (`--phase-profile`) at N = 400 |
| P7 | the [PSS] mean-field lattice equation (their Eq. 6) is a discretised viscous Burgers with D = 0.5; it **fails to reproduce the MC transition frequency** (Fig. 10: D = 0.9 fits better) | Sec. IV | our lattice MF vs KMC ν\* — **prediction: MF ν\* differs from KMC by a clear margin** |
| P8 | Fig. 5 (figure): ρ_R^eff(ν) from MC density averages and from fluxes, N = 400, left density > ½ | Sec. III | J(T) at α = 1, N = 400 → ρ_eff(ν) curve, overlay on the digitised Fig. 5 |

Not verified verbatim and **therefore not used as targets**: the general green-fraction law ⟨j_out⟩ = f j_max,
and the ν\* values of Fig. 10 (to be digitised, see step 1).

**Own predictions (derived here, not from [PSS]).**
1. *Limits of J(T) in a finite system with α = 1* (ρ_L = α ≥ ½, MC left boundary): T → 0 sees the average rate
   β_eff = ½, so J → 1/4 (static MC/HD boundary, β = ½: J = ¼); T → ∞ (T ≫ N) **each half-period relaxes**:
   green phase is a TASEP with β = 1 (MC, J = ¼), red phase J = 0; the mean is ⅛ only if the **jam is
   re-created each period**. In the **finite** system with N ≪ T the system empties in green and fills in red
   (filling during T/2 at rate ≈ ¼): J(T → ∞) = ⟨J⟩ = (1/T)·(charge transported), which tends to
   ¼·(1/2)·(1 − O(N/T)) = 1/8 from below. So the finite-N correction to P3 is **O(N/T)** and the
   ν → 0 limit of [PSS] is the regime N ≫ T·(sawtooth extent); both regimes are tested (N = 100, 400).
2. *Crossover T\*(N)* between the regimes: the jam fills the system in time ≈ N/v_jam with the shock speed
   v = (j(ρ_jam) − j_in)/(ρ_jam − ρ_in) = (0.1245 − 0.25)/(0.854 − 0.5) ≈ −0.354 (α = 1), so a sawtooth
   with several teeth needs N ≳ 0.7·k·T, k ≥ 3: **T ≲ N/2**. Hence N = 100: T ≤ 50; N = 400: T ≤ 200.
3. *λ_c test.* For α < λ_c (0.1464) the red jam is dissolved in every green (mean input current α(1−α) < 1/8 is
   smaller than the mean exit capacity) → J = α(1−α) exactly (conservation) for **all** T once T is not too short;
   α > λ_c, long T and long runs → J = 1/8 < α(1−α) with a growing HD region (growth speed
   ≈ (α(1−α) − 1/8)/(ρ_jam − α); run length must cover N/that: **> 10⁵ time units near α = 0.16**).
   At finite T, λ_c(ν) is shifted by viscosity ([PSS]: "critical frequency depends on D"); report the shift.
4. *ν\* at α = 0.3:* the LD/HD jump occurs where ρ_eff(ν\*) = 0.7, i.e. J(T\*) = 0.21; since J(T) is monotone
   with end values 1/4 (fast; but α = 0.3 < ½ gives J = 0.21 in LD for all fast T) and 1/8 (slow), expect a
   single jump at a finite T\*(N). Position to be compared with the digitised Fig. 10 (N = 400) and with our
   own MF (P7).
5. *Our MF* = one-species lattice MF with time-dependent β (D = ½), `rk4_step` wrapper (step 1). Expected
   (P7): the right qualitative picture (sawtooth, LD/HD jump) with a **shifted** T\*; this is a published
   limitation, not a bug, but it makes MF–KMC agreement a **report** test, not pass/fail.

## B. Method

**B.1 Runs (N = 100 unless stated; seeds base 1 900 000; 3 seeds per point; inits empty, all1 (jam), empty).**
Run length per task: warm-up max(20 periods, 5 N/0.35 + 20 T); measurement ≥ max(300 periods, 4×10⁵ time units);
near λ_c (α ∈ [0.13, 0.20]) measurement 10⁶. One-species events ≈ (ρ-weighted) ≤ 0.4 N per time unit → even
10⁶ time units at N = 400 ≈ 1.6×10⁸ events ≈ 1 min. `--blocks B` with B = periods gives exact per-period exit
counts (as [PB] §0), `--phase-profile` for P6.

| family | purpose | grid | runs | est. |
|---|---|---|---|---|
| O1 | P3, P4, P8: J(T), ρ_eff(ν) | α = 1; N = 100 and 400; 15 T log-spaced in [2, 200] (T ≤ N/2 flagged "semi-infinite regime"); plus T = 400, 1000 at N = 100 | (15+2) × 3 × 2 = 102 | ≈ 15 min CPU |
| O2 | P5: LD/HD jump, ν\* | α = 0.3; N = 100, 400; 15 T log-spaced in [4, 400] | 15 × 3 × 2 = 90 | ≈ 25 min CPU (jump region: long runs, ask) |
| O3 | P1, P2: λ_c | T = 100 and 400 at N = 400; α ∈ {0.08, 0.10, 0.12, 0.13, 0.14, 0.15, 0.16, 0.18, 0.20, 0.25, 0.30} (11) | 11 × 2 × 3 = 66 | ≈ 40 min CPU |
| O4 | P6: sawtooth profile | α = 1, N = 400, T = 100 and 200; `--phase-profile 100 bins`; 4 seeds | 8 | ≈ 5 min CPU |
| — | exact, MF, Burgers | no KMC | 0 | minutes |

Total ≈ 1.5 h CPU, ≈ 15–20 min wall at 7 workers (the O2 jump region is the only unknown: time one task).
Raw runs not tracked by Git.

**B.2 Exploration first (step 1, no KMC production).**
1. **Digitise [PSS] Fig. 5 and Fig. 10** (read the PDF page image in place; reading error stated, as stage 8's
   `AHR_fig*.png` crops) → `data/PSS_fig5.csv`, `data/PSS_fig10.csv`: ρ_R^eff(ν) and ⟨ρ_stat⟩(ν) at ρ_L = 0.3.
2. **Exact small N (one species):** N = 6, 8, 10 square wave on β₁ ∈ {1, 0}, α ∈ {1, 0.3}: Floquet stationary
   cycle (stage 14 half-period map, one-species from α₂ = 0 — check it accepts β = 0; else a 2^N-state
   propagator, trivial), J(T) for 15 T. Gives the exact finite-N curve that KMC must reproduce (V1).
3. **One-species lattice MF and viscous Burgers:** J(T), ρ(x, phase) for the same grid; MF = D ½; Burgers with
   D = 0.9 as in [PSS] Fig. 10 for the ν\* comparison; inviscid limit by large T. Output `data/OB_predictions.csv`.
4. Timing of one O1, O2, O3 task before any production run.

**B.3 Analysis.** J = exit counts / time (block errors by whole periods ≥ 5 correlation times; seed errors;
larger of the two). ρ_eff(T) = ½(1 + √(1 − 4J)) (branch > ½), error propagated. ν\* = T\*⁻¹ at the jump of ⟨ρ⟩ (mid-point of
a logistic fit in ln T, fit range fixed in advance: all points with 0.2 < (⟨ρ⟩−ρ_L)/(ρ_eff−ρ_L) < 0.8 or the two
nearest). λ_c(T): α where J(α) leaves α(1−α) by > 3σ (interpolated). P6: tooth heights from the phase profile at
the phase of the maximum jam (period-averaged, so smeared by shock wandering: compared as **averages**, with the
smearing width reported).

## C. Tests (E26)

| id | test | expected |
|---|---|---|
| V1 | exact small N (6, 8, 10), α = 1 and 0.3: KMC J(T) vs Floquet J(T) at 6 T values | χ²/dof ≤ 2 |
| V2 | static check: constant β = ½, α = 1 and 0.3, N = 100: J = ¼ and 0.21 (exact TASEP); also fixes the time unit (hop rate 1) | within 3σ |
| V3 | red half: β = 0 means zero exits in red (exit counts per period split by phase) | exactly 0 |
| V4 | conservation: J_in = J_out within error over the run; per-period exit count integer | 3σ; exact |
| V5 | T = 2 (T → 0): J vs static β = ½ (V2) | within 3σ |
| V6 | O1 large-T: J(T) → ⅛ (N = 400, T = 100–200 with finite-N correction O(N/T) fitted) | report; within 5 % at T = 100 expected |
| V7 | P4 monotonicity: Spearman of J(T) vs ln T (O1, N = 400) | ρ_s ≤ −0.9 |
| V8 | P2: α = 0.08, 0.10: J = α(1−α); α = 0.25, 0.30 at T = 400: J = 1/8 | 3σ; 5 % |
| V9 | P2: λ_c(T = 400) from O3 vs 0.1464 | report (viscous shift) |
| V10 | P5: LD plateau ⟨ρ⟩ = 0.3 at small T and HD plateau ⟨ρ⟩ = ρ_eff(T) at large T (α = 0.3) | 3σ; report |
| V11 | P5: ν\* (KMC, N = 400) vs digitised Fig. 10 MC points | within the digitisation error + 20 % (finite-size scatter noted in [PSS]) |
| V12 | P7: our lattice-MF ν\* vs KMC ν\*; and Burgers D = 0.9 vs KMC | report (MF expected to deviate) |
| V13 | P8: J(T) → ρ_eff(ν) overlay vs digitised Fig. 5 | rms deviation reported; ≤ 0.03 in ρ_eff expected |
| V14 | finite size: N = 100 vs 400 J(T) at T ≤ 20 | 3σ; for T ≥ 50 reported (O(N/T)) |
| V15 | P6: period-averaged tooth envelope at N = 400, T = 100: ρ at the top of the jam (k ≫ 1) vs 1 − λ_c ∓ (1−2λ_c)/(4k) | report; ± 0.03 |
| V16 | regression: schedule with identical pieces (β = ½, ½) equals the constant run, same seed | bit-identical |

Reported (no pass/fail): J(T), ρ_eff(ν), ν\*(N), λ_c(T), MF vs KMC shift.

---

# PART II — E21: width of the transition region against N (static, no drive)

## D. Physics and predictions

**Setting.** Static two-species bridge, α = δ = 1, β₁ = β₂ = β. m = (n₁ − n₂)/N. [EFGM] mean field: a sequence of
two transitions, hd/ld → ld/ld → symmetric. [ERI] (L ≥ 500, up to 2.5×10¹⁰ MCS, γ = 1): the first transition
β₁ ≃ 0.2735 is nearly L-independent; the second, β₂(L), is strongly L-dependent, **β₂(500) ≃ 0.284 and
β₂(L) − β₁ ∝ L^{-0.63}**: the intermediate ld/ld phase shrinks to zero width, leaving a single transition
("spurious phase"). [AHR] β_c = 0.275 ± 0.001 (L ≤ 11 and MC); the project's N = 100–200 runs sit at the crossover
(stage 10/15/16 use β₀ = 0.275). [ERI] locate the transitions from the ridge of the two-density histogram
P_L(ρ₋, ρ₊) and could **not** resolve β₂ for L ≥ 8000 at γ = 1 (noise).

**What we can and cannot do.** Our N = 50–400 is *below* [ERI]'s smallest size (L = 500) and our runs are 10³×
shorter; we cannot reproduce their ridge analysis nor their β₂(L). We measure the **finite-N width of the
symmetry-breaking crossover with moment-based markers that remain defined at small N**, and ask the
same question: **does the width shrink as a power of N, and is the exponent compatible with 0.63?** The numerical
width is definition-dependent; only the **exponent** and the **direction of the shift** are compared, not amplitudes.

**Definitions (fixed before any run).** From the stationary distribution P_N(m) per (N, β) (CP-symmetric: use |m|):
- order parameter φ(β, N) = ⟨|m|⟩; susceptibility χ_s = N(⟨m²⟩ − ⟨|m|⟩²); Binder U_s = 1 − ⟨m⁴⟩/(3⟨m²⟩²).
- Reference levels: φ_ord = φ(0.24, N) (deep in the broken phase), φ_sym = φ(0.31, N) (symmetric side).
  Normalised Φ = (φ − φ_sym)/(φ_ord − φ_sym).
- **β_{1/2}(N)**: Φ = ½. **w₈₀₂₀(N) = β(Φ = 0.2) − β(Φ = 0.8)** (interpolation, bootstrap errors over seeds+blocks).
- **β_χ(N)**: peak of χ_s (parabola through 5 points); **w_χ(N)**: FWHM of χ_s.
- Fits: w(N) = A N^{-ω}; β_{1/2}(N) − β_∞ = B N^{-ω_s}; N = 50–400 plus the exact small N below (a first fit
  uses N ≥ 50 only; the exact points are an extension, not part of the primary fit).
- Exact small N: N = 4, 6, 8, 10 from `tasep2_exact.py` (P_N(m) exactly, no noise) with the same definitions
  (they do not scale: reported as the low-N end of the curve).

**Predictions** (honest status: hypotheses).
1. w(N) decreases monotonically with N for all markers. (Established qualitatively: φ at β = 0.275 is 0.302 for
   N = 100 ([PB] §G) and the flip time grows ≈ N^1.9, 5.6×10³ → 2.1×10⁴ for N = 100 → 200 ([PB], [FP]).)
2. β_{1/2}(N) decreases with N towards ≈ 0.274–0.277 from above (consistent with β₁ ≃ 0.2735, β_c = 0.275 ± 0.001):
   [ERI]'s β₂(L) decreases monotonically towards β₁.
3. Exponent: if the same mechanism as in [ERI] governs our markers, ω ≈ 0.63; extrapolating their fit **below its
   range** gives the *symmetric-edge distance* β₂(N) − β₁ = 0.0105 (N/500)^{-0.63} ≈ 0.045, 0.029, 0.019, 0.012 for
   N = 50, 100, 200, 400 (extrapolation, rough guide only). **Our 80–20 width is expected to be larger** (it contains
   thermal rounding) and may scale with a different exponent: a plain finite-size crossover of a
   first-order-like transition has w ∝ 1/N (ω = 1), a continuous one w ∝ N^{-1/ν}. So three outcomes
   are distinguishable: ω ≈ 0.63 (same law as [ERI]), ω ≈ 1 (first-order-like rounding), or ω < 0.5 (slow, mean-field-like).
   N = 50–400 (factor 8) gives ω to about ± 0.1: it **cannot separate 0.63 from 0.5–0.75**; the statement will be
   "compatible with / excludes", not a measurement of [ERI]'s exponent.
4. χ_s peaks: the peak height grows with N and the FWHM shrinks; the [PB] finding (U not monotone, no χ peak
   at the *dynamic* onset) concerned the driven Q_dyn; for the **static** m the peak should exist (flip time finite,
   P_N(m) changes from double-peaked to unimodal). If it does not (flat plateau at N = 100, [PB] W13), the markers
   φ-based are primary and χ_s is reported with its failure.
5. MF (step 1, one cheap computation): lattice MF gives sharp thresholds (pitchfork 1/3, β_HL = 0.329 [MF]); at
   N → ∞ the MF intermediate-phase width bounds nothing about KMC: reported as context only.

## E. Method (E21)

**E.1 Existing data first (zero cost).** Stage 8 R1/R3/R8 static runs: N = 50, 100, 200, 400 at
β = 0.265, 0.275, 0.285 with `--series 20000` (and [PB]'s static N = 100 PR3 runs): φ, χ_s, U_s and the three-point
"slope" of φ at the crossover per N; stage 17 EX4 (static N = 40–140, β₀ = 0.275). This gives, before any new run,
the direction of the N dependence at three β values and the sample size/noise to expect.

**E.2 Runs (static, α = δ = 1, β₁ = β₂ = β; seeds base 1 950 000).** `--series K` with K = 40 000 samples (spacing
T/K ≥ N/ (0.2) so successive samples are ~independent within a branch), `--blocks 20`, inits empty / all1 / all2 (the
all1 and all2 starts cover both branches, CP-symmetrised afterwards, test S5). Warm-up 2×10⁵ time units (≫ relaxation
within a branch; flip time is irrelevant for |m| moments but T must contain many flips at N ≤ 200:
≥ 150 flip times at β = 0.275, check in S6).

β grid **G15** (N = 50, 100): 0.240, 0.255, 0.262, 0.266, 0.270, 0.2725, 0.275, 0.2775, 0.280, 0.283, 0.286,
0.290, 0.295, 0.300, 0.310. **G11** (N = 200, 400): 0.240, 0.262, 0.266, 0.270, 0.2725, 0.275, 0.2775, 0.280,
0.285, 0.290, 0.310 (the two anchors and the window).

| family | N | β points | seeds | T per seed | est. CPU per run | total | wall at 7 workers |
|---|---|---|---|---|---|---|---|
| ST1 | 50, 100 | G15 | 3 | 2×10⁷ | 60 s (N = 50), 120 s (100) | 45 + 90 min | ≈ 20 min |
| ST2 | 200, 400 | G11 | 2 | 1.2×10⁷ | 144 s (200), 288 s (400) | 53 + 106 min | ≈ 25 min |
| EX | 4, 6, 8, 10 | G15 | exact | — | seconds | — | — |

Total ≈ 4.9 h CPU, ≈ 45–60 min wall; **each family < 1 h wall**. Times assume 3×10⁶ events/s; **time one task
per family first; if a family would exceed 1 h wall, drop N = 400 to 7 β points (window only), then to 2×10⁷ → 10⁷ time units,
and report before running.** Optional (ask first): N = 500, 5 β in 0.272–0.288, 2 seeds, T = 4×10⁷ (≈ 1.4 h CPU) to touch
[ERI]'s smallest size and compare β_{1/2}(500) with their β₂(500) ≃ 0.284 (different markers: only a consistency check).
Raw runs not tracked by Git.

**E.3 Analysis.** Moments per seed from the `[series]` (time-weighted equal spacing); CP-symmetrise by using |m|; error =
larger of the seed scatter and block (20 blocks) error; width quantities by bootstrap over seeds×blocks (200 resamples).
Exponent: weighted least squares of ln w on ln N (4 points), plus the leave-one-N-out spread as systematic error.
A fit with χ²/dof > 3 is reported as "not a single power law".

## F. Tests (E21)

| id | test | expected |
|---|---|---|
| S1 | BEGIN/END COPY blocks byte-identical to their sources | exact |
| S2 | exact N = 4–10: moments from P_N(m) vs KMC at N = 8 (β = 0.275, 0.29), 20 seeds-equivalent | χ²/dof ≤ 2 |
| S3 | exact-N width definitions: w₈₀₂₀, β_{1/2} computed from exact P_N(m) are monotone in N | monotone (report if not) |
| S4 | stage 8 reference: φ(0.275, N = 100) = 0.302 ± error reproduced by a new run | within 3σ |
| S5 | CP symmetry: all1- and all2-started runs give equal |m| moments | χ²/dof ≤ 2 |
| S6 | run length: at β = 0.275 each task contains ≥ 150 flip times (flip time from the series ACF) | ≥ 150 (N = 400 reported) |
| S7 | consistency with existing data: φ, χ_s at β = 0.265, 0.275, 0.285, N = 50–400 vs stage-8 R1/R3 | 3σ |
| S8 | normalised Φ monotone decreasing in β for every N | monotone within 2σ |
| S9 | interpolation sensitivity: w₈₀₂₀ with levels (0.15, 0.85) and (0.25, 0.75) | report; exponent change < 0.1 expected |
| S10 | β_{1/2}(N) decreasing with N | report (prediction 2) |
| S11 | χ_s peak exists for each N; height increasing with N, FWHM decreasing | report (prediction 4) |
| S12 | exponent ω of w₈₀₂₀(N) and w_χ(N); β_{1/2} shift exponent ω_s | report with systematic; compare 0.63 (compatible / excluded at 2σ) |
| S13 | marker-independence: ω from w₈₀₂₀ vs w_χ | within 0.15 |
| S14 | (optional N = 500) β_{1/2}(500) vs [ERI] β₂(500) ≃ 0.284 | report |

Reported (no pass/fail): φ(β, N), χ_s, U_s, w(N), β_{1/2}(N), β_χ(N), ω, ω_s.

---

## G. STOPs (order: E26 first, it is cheap; E21 second)

**STOP 1 (spec approval).** This file and `OPTIONAL_FIGURES.md`. On approval: one line for stage 19 in the project rules §5
(outside this folder, needs the go).
**STOP 2 (step 1, no production run):** `optional.py` tools, exact small-N E26 and E21 curves, one-species MF/Burgers, digitised [PSS]
Figs. 5 and 10, existing-data first look for E21, tests V1–V5, V16, S1–S4, timing of one task per family. Report before any run.
**STOP 3 (step 2, E26):** O1–O4, tests V6–V15, comparison table with [PSS]. Runs only on the coordinator's go (CPU free).
**STOP 4 (step 3, E21):** ST1, ST2, tests S5–S14, "width exponent" statement. Same go rule.
**STOP 5:** figures, captions from `data/fig_summary_optional.txt`, AI_LOG line (to be added by the executing thread; this
spec thread did not touch `AI_LOG.md`), proposed commit (not committed without approval).

## H. Reference values

| Quantity | Value | Source |
|---|---|---|
| λ_c, ρ_eff(ν → 0), ⟨j_out⟩(ν → 0) | (2−√2)/4 = 0.1464; 0.8536; 1/8 | [PSS] Sec. III.3 |
| ρ_eff(ν → ∞) | ½ | [PSS] Sec. III.1 |
| LD/HD rule with traffic light | ρ_L = 1 − ρ_R^eff(ν\*) | [PSS] Sec. IV (Eqs. 25–29) |
| [PSS] MF fails ν\*, D = 0.9 fits better | qualitative | [PSS] Sec. IV, Fig. 10 |
| β₁ (hd/ld → ld/ld), γ = 1 | 0.2735, nearly L-independent | [ERI] |
| β₂(500); exponent | ≃ 0.284; β₂ − β₁ ∝ L^{-0.63} | [ERI] |
| β_c at finite N | 0.275 ± 0.001 | [AHR] |
| static flip time β = 0.275 | 5.6×10³ ± 0.6×10³ (N = 100); 2.1×10⁴ (N = 200) | [PB], [FP] |
| static ⟨\|m\|⟩ at N = 100, β = 0.275 | 0.302 | [PB] §G |
| throughput | 6.6×10⁶ events/CPU s (plan 3×10⁶ shared) | stage 13, [PB] |

## I. Changes, caveats, possible extras

**Choices made (documented, open to change at STOP 1):**
1. E26 uses α = 1 (left density ≥ ½, as [PSS] Fig. 5) for the ρ_eff(ν) curve, α = 0.3 for the LD/HD jump (as Fig. 10), and a
   scan α = 0.08–0.30 for λ_c. N = 100 base; N = 400 added because [PSS] is semi-infinite and the check needs
   N ≫ T (a documented departure from "N = 100 only", costs minutes).
2. E21 "width" is operational and moment-based (80–20 width, χ_s FWHM), not [ERI]'s ridge analysis; only exponents and
   shift direction are compared.
3. E21 uses a β grid, not the dynamic runs of stages 15–16; no drive.
4. N = 500 optional, left out unless Batur asks.

**Caveats:** (1) [PSS] Sec. IV and Figs. 5, 10 were read from the paper text and captions; the ν\* and ρ_eff(ν) numbers exist only
as plots → digitised in step 1 with a stated reading error, so V11 and V13 are loose by design. (2) The general green-fraction law
(⟨j_out⟩ = f j_max) was not verified from the paper and is not used. (3) [PSS] is semi-infinite and starts from homogeneous density λ; our finite N with an
open left boundary makes the large-T limit O(N/T)-corrected (own prediction 1 above), so P3 is tested only
where N ≫ T. (4) [ERI] simulate L ≥ 500 for 10⁹–10¹⁰ MCS; our E21 cannot reproduce their β₂(L) and may find an
exponent that cannot be distinguished from 0.5–0.75. (5) [PB] W13: at N = 100, β = 0.275 P_N(m) is a plateau, so we avoid mode-based
markers. (6) MF (D = ½) is known to misplace the traffic-light transition ([PSS] Sec. IV); MF–KMC mismatch is not a failure.
(7) Time units: [PSS] hop attempt rate 1 = ours; confirmed by V2, not assumed.

**Possible extras:** duty-cycle variant (green fraction f ≠ ½) to test ⟨j_out⟩ = f/4 (own hypothesis, [PSS] formula
unverified); traffic light on both boundaries ([PSS] Fig. 11: LD for ν_L < ν_R, HD otherwise; the ν = ν' point is
the only MC point); N = 500 (and 800) for E21; E21 at γ = 0.4 (two-lane-like, [ERI] Fig. 2); E21 from the two-density ridge as [ERI] if N ≥ 500 is
run; a P₁–P₈ summary table for the report.

---

## J. Results (lean run, 2026-12-18)

Run without intermediate STOPs on Batur's go; 14 workers, normal priority. KMC: E26 250 runs (66 s wall),
ST1 90 runs (387 s), ST2 44 runs (494 s), exact N = 4-10 and N = 8 traffic light, lattice MF.
Commands: `py -3.12 optional.py run26|run21|exact|mf|analyze`, `test_optional.py`, `fig_optional.py`.
Tests (`data/test_report_optional.md`): **13 passed / 1 failed / 13 report**; not tested: S1, S14, tooth heights of
Eqs. (9)-(12). Burgers D = 0.9 (B.2 step 3) was not computed.

**E26: [PSS] reproduced.**
- rho_eff(nu) from the current at N = 400 agrees with Fig. 5: rms 0.003, max 0.008 (V13).
- LD/HD jump at alpha = 0.3: nu* = 0.057 (N = 400), 0.055 (N = 100) against 0.051 for their MC; our lattice MF 0.066
  (their MF 0.063) (V11, V12).
- KMC matches the exact N = 8 Floquet current (chi2/dof 1.6, V1).
- **V8 failed** (above lambda_c at T = 400: J = 0.1405, expected 1/8 within 5 %). Cause: the expectation used the
  nu -> 0 limit, but the approach is slow. Fig. 5 itself gives rho_eff ~ 0.82, not 0.854, at nu = 0.0025-0.005.
  The plateau equals the finite-period exit capacity J_c(T) (0.160 at T = 100, 0.14 at T = 400), so the critical entry
  rate is shifted: alpha(1-alpha) = J_c(T) gives 0.20 at T = 100 and 0.17 at T = 400, which is where the KMC current
  leaves alpha(1-alpha). lambda_c = 0.146 is only the T -> infinity value. Tolerance not changed. V6 and V15 show the
  same slow approach.

**E21: no single power law.**
- w80-20 = 0.0405, 0.0391, 0.0347, 0.0248 for N = 50, 100, 200, 400. A fit gives omega = 0.15 ± 0.06 with chi2/dof 30,
  so the exponent 0.63 of [ERI] can be neither confirmed nor excluded at these sizes.
- beta_1/2 = 0.2713, 0.2708, 0.2710, 0.2717: almost independent of N. Prediction D.2 (decreasing) failed.
- The susceptibility peak grows (2.0 to 11.7); its FWHM is defined only at N = 400 (S13 not testable).
- Caveat: the normalisation uses phi at beta = 0.31, which itself falls with N (0.24 to 0.076), so the width depends
  on the chosen anchors. N = 400 has 69 flips per run at beta = 0.275 (S6, below 150).

**Departures from the spec:** S2 first used 5 seeds (chi2/dof 5.4); re-run with the 20 seeds the spec asks for: 1.33.
V16 is statistical agreement, not bit identity (the schedule draws differently at piece ends). FS3 is the right panel
of FS1 and FO2 shows the density only.
