# Stage 24 — At which drive amplitude do the shock-speed estimators split?

Asked by Batur 2026-12-19 ("find a transition value of delta beta"; direct order, so no STOPs). Model, rates, drive: the project rules §2.
Reused read-only: stage-13 `cround.py` (locator, speed window), stage-15 `sdamp.py`/`xcheck.py` (window, robust, front),
stage-18 EB4 runs, stage-21 `newideas.sc_run` (second-class tracker), folder-6 `tasep2` v1.3. No C change.

## 1. Question and hypotheses
Known: Δβ = 0.05, estimators agree as N → ∞ (0.127); Δβ = 0.1, window fit W = 0.29, others 0.23–0.25 ([18] §J, [21]).
- **H1 (transients):** the split appears when the slow start after the switch is a sizeable fraction of the trip time N/v.
  A start-up time that does not grow with N predicts a split ∝ 1/N. (Stage 18 already found that the split at 0.1 does not vanish as N → ∞.)
- **H2 (two walls):** after a switch there are two walls at once: the OLD queue (previous majority species) dissolves and the NEW queue
  (other species, other end) grows. The stage-13 locator follows the species that is in the majority at that instant. If the
  majority flips before the old queue is gone, x̂ jumps from the old wall to the new one and a straight-line fit over the jump is too steep.
  Seen in stage-15 data at Δβ = 0.1 before this spec was written (exploratory look, 3 seeds): within the W window (t = 495–820)
  the share of configurations with the old majority falls from 0.98 to about 0.5. So H2 is data-suggested; the new runs test it.
  H2 criterion: Δβ* is where t_flip (majority change) = t_exit (old wall reaches 0.9 N).

## 2. Estimators (folded frame: every half-period starts at a switch; CP maps leg 2 onto leg 1)
| name | definition | wall |
|---|---|---|
| W | stage-13/15 window fit on the majority locator | old, then mixed |
| R | stage-15 jump-robust rising branch | old (runs ≥ 30 sites only: selects fast runs when v is small) |
| F | stage-15 phase-averaged front, level 0.5, 0.2N–0.8N | new |
| S | second-class particle, passage 0.6N → 0.2N (stage 21), separate runs | new |
| O | same window fit as W, locator fixed on the OLD species | old only |
| Nw | same window fit, locator fixed on the NEW species (N − x̂) | new only |
| Np | passage 0.6N → 0.2N of the NEW-species locator (same definition as S, no tagged particle) | new only |
O, Nw, Np are new. They call `cround.locate` with the other species set to empty.
Errors: 12 seeds, sem; differences between snapshot estimators paired per seed (S unpaired).

## 3. Transition value: definitions fixed before the runs
- T1: smallest Δβ of the grid where the gap W − X > 2σ there and at every larger Δβ (X = R, F, S, O). Depends on the run length.
- T2: Δβ where (W − O)/O crosses 10 % (linear interpolation, seed bootstrap). Does not depend on the run length.
- T3: Δβ where t_flip = t_exit (interpolated). The physical criterion of H2.
A gradual onset is reported as a range, not as a sharp value.

## 4. Runs (β₀ = 0.275, α = δ = 1, τ = 25N as stages 18 and 21)
Δβ = 0.05, 0.06, …, 0.12 (8 values); N = 200, 400; 12 seeds. Family SN: 60 periods, snapshots every 10 time units.
Family SC: `--sc-leg`, 200 periods, 400 samples per period. 2 × 192 runs, about 15 min at ≤ 7 workers (MUTACO runs at the same time).
Seeds 24 000 000 + 100 000 fam + 100 point + k. First part: stage-15 scan (Δβ 0.02–0.25, N = 200) re-read, no new runs.

## 5. Tests
| id | test | expected |
|---|---|---|
| D1 | W, R, F at Δβ = 0.05, 0.1 vs stage 18 (same N, τ) | within 3σ |
| D2 | S at Δβ = 0.1 vs stage 21 (0.2333 ± 0.0038, 0.2432 ± 0.0008) | within 3σ |
| D3 | synthetic configurations with known speeds of both walls (0.25, 0.25): O and Nw | within 3 % |
| D4 | same synthetic data: W | report (H2 predicts W > 0.25) |
| D5 | O, leg 1 vs leg 2 | within 3σ |
| D6 | tagged particle: leg-1 mean of n1 − n2 with and without it | report |
| D7 | W and O, stage-15 runs (τ = 400/Δβ) vs the new runs | report |

## 6. Figures
TR1 speeds of all estimators vs Δβ (two panels, N). TR2 relative gap (W − O)/O and share of fits with a majority flip.
TR3 t_flip and t_exit vs Δβ. PNG 300 dpi, bands, captions from data.

## 7. Results (19 Dec), changes, caveats, possible extras
Runs: 384 (SN 165 s, SC 465 s wall, 7 workers). Tests: 15 passed, 0 failed, 19 report (`data/test_report_transition.md`).
Tables: `data/TR1_speeds.csv`, `data/TR2_transition.csv`, `data/analyse_log.txt`, `data/old_log.txt`.

**Transition value.** There is no sharp transition. W starts below the other estimators at Δβ = 0.05 and overtakes them:
| | N = 200 | N = 400 |
|---|---|---|
| W = O | 0.0786 ± 0.0011 | 0.0759 ± 0.0004 |
| W = S | 0.0757 ± 0.0010 | 0.0694 ± 0.0011 |
| T1: W − R, F, S, O > 2σ from | 0.08, 0.10, 0.08, 0.09 | 0.07, 0.08, 0.08, 0.08 |
| W = 1.1 S | 0.0838 ± 0.0008 | 0.0790 ± 0.0004 |
| T2: W = 1.1 O | 0.0971 ± 0.0009 | 0.0996 ± 0.0007 |
| T3: t_flip = t_exit | 0.0629 ± 0.0011 | 0.0657 ± 0.0006 |
Working value: **Δβ* ≈ 0.08, gradual between about 0.07 and 0.10.** Errors are statistical (seeds) only.

**Interpretation.**
- H2 supported. At Δβ = 0.1, N = 400: W = 0.2961 ± 0.0010, O = 0.2688 ± 0.0005, S = 0.2453 ± 0.0005. W and O are the same fit on the same
  runs; only the species rule differs, so W − O is an artefact of the majority switch. The synthetic data give W = 0.311 for true speeds 0.25.
  The remaining O − S compares two different walls (old queue shrinking, new queue growing) with two different definitions.
- T3 (0.063–0.066) lies below the point where W exceeds O (0.076–0.079): the flip before exit is a precursor, not the exact criterion.
  Flips are already frequent at 0.05 (0.20, 0.35 of the fits) without making W too large there.
- H1 not supported as the main cause. The start-up share of the trip grows with Δβ (t_start·O/N: 0.37 → 0.64 at N = 200, 0.35 → 0.54 at N = 400, for
  0.05 → 0.1), but the start-up time itself grows with N (480 → 800 at 0.1), and W − O does not halve from N = 200 to 400 (0.030 → 0.027).
- O against the domain-wall value V = 1 − ρ_L − ρ_R, ρ_R = 1 − (β₀ + Δβ): 3–10 % below V for Δβ ≥ 0.06, 15–18 % below at 0.05.
  In the stage-15 runs O keeps rising to 0.40 at Δβ = 0.25 (V with β capped at 1/2: 0.49), so stage 15's "saturation at β₀" does not hold for the old queue.

**Corrections to the premise.** (1) "All estimators agree at 0.05" holds only for N → ∞ (stage 18). At N = 200 and 400 they spread over 0.11–0.18
there, in the opposite order. (2) W = 0.29 near MF 0.283 at Δβ = 0.1 is partly a coincidence: W passes through that value with a growing artefact.

**Changes after seeing data.** H2 and O were motivated by stage-15 data before the new runs. Added after the first look: V, the level-0 crossings (W = X),
a floor at site 60 for the synthetic new wall (without it W had no window). Fig. TR1 drops F above 0.1, where its level is below the plateau.
**Caveats.** (1) Nw is not used: the new wall accelerates, so one straight line does not describe it (Np agrees with S within about 2 % at N = 400, Δβ 0.07–0.12).
(2) The tagged particle shifts n₁ − n₂ strongly below 0.08 (D6), so S is unreliable there. (3) R keeps only runs ≥ 30 sites, which selects fast runs at small Δβ.
(4) W and O depend on τ at 0.05 (τ = 5000 vs 8000: W 0.108 vs 0.140). Δβ* is for τ = 25N; the stage-15 scan (τ = 400/Δβ) also gives W < O at 0.075 and W 10 % above O at 0.1.
(5) The subset W_noflip is selection-biased and proves nothing alone.
**Decision (Batur, 2026-12-19):** the specs of stages 13, 15 and 18 keep their text and get a dated correction note (old queue O = 0.269, new queue S = 0.245, N = 400).
**Possible extra:** N = 800 for the N trend of Δβ*.
