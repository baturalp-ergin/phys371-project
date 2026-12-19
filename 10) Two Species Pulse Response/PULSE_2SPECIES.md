# Two-species TASEP: response to a boundary pulse (stage 10) — code, runs, tests and figures

Stage 10 reproduces [YY] Sec. IV, Figs. 9–12. One file covers code, runs, tests and figures
(the stage is smaller than 8 and 9). Read first: the project rules,
`9) Two Species Large N Driven/DRIVEN_2SPECIES.md` (**[DS]**; its Part B adds the C options
this stage uses, and its test D10 validates the pulse schedule against the exact solution) and
`8) Two Species Large N/LARGEN_2SPECIES.md` (**[L2S]**).

**Start only after stage 9's STOP 1** (C additions validated). No new C code in this stage.

---

## 0. Code layout

Same rules as [DS] Part 0: one C program (`tasep2.c` of folder 6, called by relative path, never
copied); Python blocks that are identical to stage 8/9 code are **copied verbatim** with
`BEGIN COPY … END COPY` markers and checked by test P1; everything else is new.

| File | Content |
|---|---|
| `PULSE_2SPECIES.md` | this file |
| `pulse.py` | run driver + analysis (copied blocks: the `driven.py` list of [DS] Part G that applies, plus `cond_profiles`, `p_plus`) |
| `test_pulse.py` | tests P1–P26 |
| `fig_pulse.py` | figures TP9–TP12, PP1 |
| `Ref Figures/` | **already filled** by `9) …/digitize_yy_driven.py`: `YY_fig9.png … YY_fig12.png` and `YY_fig9_digitized.csv … YY_fig12_digitized.csv` (vector read-out) |

---

## A. The protocol ([YY] Sec. IV) and what it leaves open

- A constant perturbation of the exit rate of species 1 only: **β₁ = 0.535 for Δt = 100** at
  the start of every period **τ = 10 000**; for the rest of the period, and for β₂ always, the
  base rate. Repeated for 10⁷ MCS ([YY]); 1 MCS = N² events, so 10¹¹ events at N = 100.
- **N = 100** (Fig. 12 caption; the axes of Figs. 9–11 end at 100).
- Time t is measured from the start of the pulse; t = 10 000 is the end of the period, i.e. the
  state just before the next pulse (≈ steady, [YY] Fig. 9 caption).
- Schedule (C option of [DS] B.3): `--schedule 10000 100:0.535:B,9900:B:B` with B the base rate.

**Open point 1 — the base rate B.** [YY] do not state it. Two candidates: β₀ = 0.275 (the
working point of Sec. III) or 0.2675 (their Fig. 2, also at N = 100). Evidence already in hand
(computed while writing this file, from the digitised curves and our stage-8 data at 0.2675,
`8) …/data/TL2_cond_N100_b0.2675.csv`): their t = 10 000 curves match our **static 0.2675**
data — Fig. 10 (ρ₃₀) rms 0.0063 and Fig. 11 (ρ₆₅) rms 0.0078 when their label n₁ is read as our
n₁ − 1, and Fig. 9 P(n₁) rms 0.0006 with no shift. **Not yet tested against 0.275.** Test P2
decides; run both bases (families PR1, PR2), and use the one P2 selects for the figures, stating
the other in the caption.

**Open point 2 — the pulse length.** [YY] say Δt = 100 over τ = 10 000; the thesis ([YT]
Sec. 4.2.3) says both "one tenth of a period" and "t = 0.01τ". Use [YY]'s Δt = 100 (= 0.01τ) and
note the thesis inconsistency in the report.

**Findings from the digitised references (record in the report, test against our data):**
- Figs. 10–11: every published curve sums to **n₁ − 1** (ρ₃₀ curves to 29.00, ρ₆₅ to 64.00), as
  in Fig. 2 (stage 8): the label offset is systematic in [YY].
- Fig. 9: P(n₁, t) is normalised to 1 over the leg n₂ < n₁ (all four curves sum to 1.000), and
  its n₁ axis is **not** offset (best match with shift 0).
- Fig. 12: the first x tick label reads "100" but its tick is at t = 200 (ticks every 200 from
  200 to 1400; axis 0…1500). Peak times: δ₁ for n₁ > 50 at t ≈ 260 (0.00251), for n₁ < 50 at
  t ≈ 360 (0.00154); inset (all n₁) at t ≈ 300 (0.00388).

---

## B. Measurements (all with existing or stage-9 options)

| Quantity | Definition | Source |
|---|---|---|
| P(n₁, t) | Σ_{n₂<n₁} p(n₁, n₂, t), normalised to 1 on the leg ([YY] Sec. IV) | `[strobe_p]` |
| ρ_{n₁}(i, t) | ⟨[τ_i = 1] \| n₁, n₁ > n₂⟩ at the instant t | `[strobe_cond]` |
| P(n₁, ∞) | (a) the strobe at t = 0 (= 10 000, end of period); (b) the static run at B | both, compared (P6) |
| δ₁(t) | Σ_{n₁} [P(n₁, t) − P(n₁, ∞)]² ([YY] Eq. 2); split n₁ < 50 and n₁ > 50; n₁ = 50 in neither (state it) | derived |
| w(t) | weight of the leg n₁ > n₂: Σ_{n₁>n₂} p(n₁, n₂, t) (PP1) | `[strobe_p]` |

Strobe times: 0, 120, 300, 1500 (Figs. 9–11) and 0, 20, 40, …, 1500 (76 times, δ₁ curve).
Conditioned profiles at 0, 120, 300, 1500 for n₁ = 29, 30, 64, 65 (both pairings of the offset).

**The noise-floor trap of δ₁.** δ₁ is a sum of squares of estimated differences, so statistical
noise adds a positive bias: E[δ̂₁] = δ₁ + Σ_{n₁} [Var P̂(n₁, t) + Var P̂(n₁, ∞)]. Estimate the floor
from the block variances, report δ₁ raw and floor-subtracted, and choose the number of periods so
that the floor is ≤ 10 % of δ₁ at t = 1500 ([YY]: ≈ 5×10⁻⁴). A pilot run (1000 periods) sets it.

---

## C. Runs

| Family | Purpose | N | Base B | Schedule | Periods | Cost (est.) |
|---|---|---|---|---|---|---|
| PR1 | Figs. 9–12 | 100 | 0.2675 | pulse | from the pilot; ≈ 10⁵ (≈ 2.4×10¹⁰ events) | ≈ 30 min |
| PR2 | same, other base | 100 | 0.275 | pulse | same | ≈ 30 min |
| PR3 | P(n₁, ∞) static, B = 0.275 | 100 | 0.275 | static, `--cond` | T = 4×10⁷, 5 seeds | ≈ 10 min |
| — | static B = 0.2675 | 100 | 0.2675 | — | **reuse stage-8 R2 in place** (`8) …/data`), do not rerun | 0 |

Two seeds per family (inits empty, all1); warm-up ≥ 20 periods. Seeds from 1 000 000.
The N = 6 validation of the pulse schedule is stage 9's DR6/D10; do not repeat it.

---

## D. Tests (`test_pulse.py`, report `data/test_report_pulse.md`)

| # | Test | Pass |
|---|---|---|
| P1 | Copied blocks byte-identical to their sources | identical |
| P2 | **Base rate:** our t = 10 000 (strobe t = 0) curves for B = 0.2675 and 0.275 against [YY] Figs. 9–11 at t = 10 000 | report rms for both; the smaller one is used; if neither has rms ≤ 0.01 (profiles) / 0.001 (P), stop and report |
| P3 | Sum rule Σ_i ρ_{n₁}(i, t) = n₁ | relative 1e-12 |
| P4 | Leg normalisation Σ_{n₁} P(n₁, t) = 1 | round-off |
| P5 | Schedule check in the run: fraction of time with β₁ = 0.535 equals 100/10 000 | to 1e-9 (from the header bookkeeping) |
| P6 | P(n₁, ∞) from the end-of-period strobe against the static run at B | T² (if it fails, the period is too short to relax: report) |
| P7 | δ₁ noise floor ≤ 10 % of δ₁ at t = 1500 | yes, else more periods |
| P8 | Period doubling: δ₁(t) and P(n₁, 300) stable | changes < 2σ |
| P9 | Seed scatter against block errors (P(n₁, 300), δ₁ at 5 times) | χ² |
| P10 | Init independence (empty vs all1) | T² on P(n₁, 300) |
| P11 | Fig. 9 against [YY] (P(n₁, t) at 120, 300, 1500, 10 000) | rms per curve ≤ 0.001, else report |
| P12 | Figs. 10–11 against [YY], label read as n₁ and as n₁ − 1 | report both rms; expect n₁ − 1 (stage 8 finding); ≤ 0.015 for the better pairing (their curves carry visible noise ≈ 0.01) |
| P13 | Fig. 12: peak times and heights of δ₁ (n₁ > 50, n₁ < 50, all) | times within ± 40, heights within 20 %, else report |
| P14 | Oscillation of the n₁ < 50 relaxation ([YY]'s main claim): number of local maxima of δ₁ (n₁ < 50) for t ≤ 1500, with errors | report (≥ 2 maxima reproduces their "oscillatory damping") |
| P15 | Time scale of the oscillation against N/τ ≈ 0.2, i.e. ≈ N/0.2 = 500 | report |
| P16 | Large-n₁ recovery exponential ([YY]): fit δ₁(n₁ > 50) for t ≥ 400 | report the rate and fit quality |
| P17 | Thesis length inconsistency recorded | in the report |
| P18 | Headers, captions from data, no duplicates (as [DS] D31–D33) | as there |

**Correction (2026-11-30, user), P2.** The profile threshold rms ≤ 0.01 was set before our own
single-instant noise was known (≈ 0.015 per site at t = 10 000 with 10⁵ samples). The base rate is
decided by Fig. 9 (rms ≤ 0.001 for the chosen base). The profiles of Figs. 10–11 are tested by
χ² of ours − theirs against the combined noise: our per-site σ plus theirs, estimated from the
roughness of their curve (rms of second differences / √6); rms and χ² are reported for both
pairings and both bases, the χ² of the chosen base and pairing n₁ − 1 is the gate.

**Correction (2026-11-30, user), P6.** The static errors are the seed scatter (the block errors of
the static runs are about 2× too small: blocks shorter than the flip time). If P6 still fails it
is a "report": at that base the system has not relaxed within τ = 10⁴ (leg weight at the end of
the period below the static 0.50). δ₁(t) is computed with P(n₁, ∞) both from the end-of-period
strobe and from the static run; TP12 shows both and its caption states which one matches [YY].

---

## E. Figures (same standard as stage 9, [DS] figures file §0)

| File | [YY] | Content |
|---|---|---|
| `figures/TP9_kmc_P_n1_t_N100_YYfig9.png` | Fig. 9 | P(n₁, t) at t = 120, 300, 1500, 10 000; lines with bands, viridis by t; check `YY_fig9_check.png` |
| `figures/TP10_kmc_rho30_t_N100_YYfig10.png` | Fig. 10 | ρ_{n₁}(i, t) for the n₁ that P12 selects (30 or 29); check with both pairings |
| `figures/TP11_kmc_rho65_t_N100_YYfig11.png` | Fig. 11 | the same for 65 (or 64) |
| `figures/TP12_kmc_delta1_t_N100_YYfig12.png` | Fig. 12 | δ₁(t), (a) split n₁ < 50 / > 50, (b) all n₁ (instead of [YY]'s inset); floor-subtracted with the floor as a thin dotted line |
| `figures/PP1_kmc_leg_weight_t_N100.png` | — | physics extra: leg weight w(t) after the pulse, and ⟨n₁⟩(t), ⟨n₂⟩(t); shows how much probability the pulse moves to the other leg and how fast it returns, against the static flip time at N = 100 |

Captions (`data/fig_summary_pulse.txt`) state the base rate chosen by P2 and the evidence, the
pulse length decision, the n₁ − 1 pairing, the noise floor and the run statistics.

**Slides:** "Pulse response" (main): TP9 (left), TP12 (right). Extra slide, captions only:
TP10 + TP11.

---

## F. Order of work

1. After stage 9's STOP 1: pilot (1000 periods, B = 0.2675) → noise floor → number of periods.
2. PR1, PR2, PR3; tests P2–P10. **STOP 1**: report the base-rate decision and the floor.
3. Figures and P11–P18. **STOP 2** for the commit (`git add --`; txt copies in
   `-- Plain Codes/txt/`; one AI_LOG line).
