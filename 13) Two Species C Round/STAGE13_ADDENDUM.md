# Stage 13 addendum (17 Dec 2026)

The closed spec `CROUND_2SPECIES.md` is not changed. This note records the decisions taken after the stage-13 report.

## H6 traffic lights, extended scan (E29, N = 100, δ = 0.1)
- New runs `data/sc4x/` (`cround.sc4x_runs`): τ/N = 30, 50, 75, 100, 150, 200 for r = 0 and 0.1; same rules as SC4 (4 seeds, ≥ 200 periods, ≥ 2×10⁵ time units); seeds from a separate block (SC4 + 500000). 48 runs, 43 s with 4 workers. `sc4_table()` appends them for δ = 0.1; `TS4_bridge.csv` and the TS4 figure now include them. δ = 1 is unchanged (optimum at the grid edge τ/N = 0.05).
- r = 0 (no red light): J rises monotonically, 0.0253 (τ/N 0.05) → 0.0319 (20) → 0.0446 (30) → 0.0882 (100) → 0.1076 (200). No optimum in the scanned range; it is still rising at τ/N = 200 (numerical observation).
- r = 0.1 (red light 10 % of each half period): J has a real but weak interior maximum at τ/N = 50, J = 0.11581 ± 0.00003, then falls slowly: 0.11523 (75), 0.11494 (100), 0.11473 (150), 0.11462 (200). The maximum is about 1 % above the long-τ plateau, and the sem is 10–100 times smaller than that difference. The 3-point parabola of `optimum()` gives τ/N = 60 and J = 0.1177, above every measured J, so it overshoots on this coarse grid; quote the grid maximum τ/N = 50 (range 30–75).
- Jam fraction (< 1 expected exit in the last N time units) for r = 0.1 is smallest near τ/N = 50 (0.044), and 0.073 at 100 and 0.088 at 200. For r = 0 it falls monotonically, 0.13 at 100 and 0.065 at 200. The jam-fraction minimum at τ/N = 0.05 in the old table is the grid edge of the short-τ end; at long τ the fraction falls again after the τ/N ≈ 3–7 maximum (0.36), so jam fraction is not monotone in τ.
- Interpretation (hypothesis, not tested): the red light gives the bridge time to empty so that each green half starts from a free bridge (no stuck jam); a very long τ has the same effect, but the long green half-period then lets the standing jam rebuild, so the benefit is lost.

## Other open items, decisions
- **H5 (α drive)**: the claim "no A–D structure" is stated only for Δβ = 0.05, where Δα = 0.684 matches the target asymmetry. Δβ = 0.1 (Δα = 1.0, the maximum reachable, switches species 2 off) is reported as "amplitude not matched" and not used for the claim.
- **H8 (flux loops)**: signal only at N = 50, noise-limited at N = 200 (would need about 100 times longer runs). Closed by the stage-14 exact small-N flux (two counter-rotating vortices); no further KMC.
- **H4 (kinematic speed formula)**: the Burgers formula holds in KMC only at τ = 2000 (ratios 0.67–0.86); at τ = 5000 the moving shock dominates, while mean field matches (ratio 1.01). One appendix sentence only, no main figure.
- **H7 (pulsed initiation)**: the one-species mean field is not computed and the short-τ lag is known only mod τ. Kept as a stated limitation.

## Changes, caveats, possible extras
- Changes: `cround.py` (`SC4X_TAU_OVER_N`, `sc4x_runs`, `sc4_point(sub=)`, `sc4_table` appends sc4x), `test_cround.py` (`test_H6` also runs sc4x), figure TS4, `TS4_bridge.csv`.
- Caveat: `data/test_report_cround.md` was not regenerated (the full suite was not rerun); the H6 report line of the table above supersedes it. Full-suite rerun: not tested.
- Caveat: sem over 4 seeds only; the r = 0.1 maximum is small (1 %), so a different jam definition might shift its position.
- Possible extra: r = 0.2 and a finer τ/N grid between 30 and 100 would pin the optimum; also N = 200 to see the scaling of τ_opt with N.
