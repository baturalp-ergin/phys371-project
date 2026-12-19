# Exact solutions for the one-species TASEP: specification

Python 3 (NumPy, SciPy, matplotlib). These codes are the exact benchmarks for the
one-species kinetic Monte Carlo. Three files are produced for this stage:
1. teaching version of the solver,
2. compact final version,
3. `fig_validation_1species.py`, which recreates published figures (Part D).
The solver also produces the exact curves and data for our presentation figures (Part E).

Sources (abbreviations used below):
- [DEHP] B. Derrida, M. R. Evans, V. Hakim, V. Pasquier, J. Phys. A 26, 1493 (1993).
- [BE] R. A. Blythe, M. R. Evans, J. Phys. A 40, R333 (2007).
- [CMZ] T. Chou, K. Mallick, R. K. P. Zia, Rep. Prog. Phys. 74, 116601 (2011).

---

## Part 0 — Model

Open lattice of N sites, τ_i ∈ {0,1}.
- Entry: if site 1 is empty, a particle enters with rate α.
- Bulk: a particle at i hops to i+1 with rate 1 if i+1 is empty.
- Exit: a particle at site N leaves with rate β.
This is exactly [DEHP] Eqs. (1)–(3). Time is measured in units of the inverse hop rate.

Ring variant (used only as an extra test): N sites on a circle, M particles, hop rate 1,
no entry or exit.

---

## Part A — Closed-form results for the open chain

### A.1 Normalization [DEHP (39); BE (3.60); CMZ (22)]
Ballot numbers

    B_{N,p} = p (2N − 1 − p)! / ( N! (N − p)! ),   1 ≤ p ≤ N,

    Z_N = Σ_{p=1}^{N} B_{N,p} Σ_{q=0}^{p} α^{−q} β^{−(p−q)},    Z_0 = 1.

The inner sum equals (β^{−p−1} − α^{−p−1})/(β^{−1} − α^{−1}) as printed in [DEHP] (39);
the sum form needs no special case at α = β.

### A.2 Current [DEHP (57)]
    J_N = Z_{N−1} / Z_N   (same on every bond, at entry and at exit).

### A.3 Density profile [DEHP (43)–(44); BE (3.65)]
For 1 ≤ i ≤ N−1:

    ρ_i = Σ_{n=1}^{N−i} B_{n,1} Z_{N−n}/Z_N  +  (Z_{i−1}/Z_N) Σ_{p=1}^{N−i} B_{N−i,p} β^{−(p+1)},

and ρ_N = Z_{N−1} / (β Z_N). (B_{n,1} = C_{n−1}, a Catalan number.)

### A.4 Large-N limits [DEHP (58)–(66)]
| Phase | Region | J_∞ | Bulk density |
|---|---|---|---|
| Low density (LD) | α < ½, α < β | α(1−α) | α |
| High density (HD) | β < ½, β < α | β(1−β) | 1−β |
| Maximal current (MC) | α ≥ ½, β ≥ ½ | 1/4 | 1/2 |
| Coexistence line | α = β < ½ | α(1−α) | linear: ρ(x) = α + x(1−2α), x = i/N |

### A.5 Numerics
Z_N grows like X^N (X up to 1/[α(1−α)]) and overflows double precision for N of order a
few hundred. Work with logarithms: log B via `scipy.special.gammaln`, sums via log-sum-exp,
ratios Z_{N−n}/Z_N = exp(log Z_{N−n} − log Z_N). All terms are positive, so no cancellation.
Verify the log version against exact rational arithmetic (`fractions.Fraction`) for a few
moderate N at rational α, β.

### A.6 Ring (extra exact result)
On a ring all configurations with M particles are equally likely, so ρ = M/N and
the current per bond is J = M(N−M) / [N(N−1)] (exact at every N).

---

## Part B — Master equation for small N (independent exact check)

### B.1 States and generator
Configuration ↔ integer c = Σ_i τ_i 2^{i−1} (2^N states). For each configuration list all
allowed transitions (target, rate) with the rules of Part 0.
Generator: dP/dt = L P; L[c′, c] = rate(c → c′) for c′ ≠ c; L[c, c] = −Σ_{c′} rate(c → c′).
Columns sum to zero. Build with `scipy.sparse`.

### B.2 Steady state
Solve L P = 0 with Σ P = 1 (replace one row of L by ones, right-hand side e_last;
`scipy.sparse.linalg.spsolve`). Checks: residual ‖LP‖ < 1e−10, P ≥ −1e−14, Σ P = 1.

### B.3 Observables
ρ_i = Σ_c τ_i(c) P(c); J = β ρ_N (exit current); full distribution P(c) (used to test the
KMC configuration by configuration at N = 4); particle-number distribution P(n).

### B.4 Spectrum (optional)
The eigenvalue of L closest to zero (after 0) gives the relaxation time 1/|Re λ_1|.
Dense `numpy.linalg.eig` is fine up to N ≈ 12.

### B.5 Size
N ≤ 20 is easy (2^20 ≈ 10^6 states, sparse); N ≤ 12 is enough for all comparisons.

---

## Part C — Tests

### C.1 Internal consistency (must hold to ~1e−12)
- J = α(1 − ρ_1) = β ρ_N (current conservation, [DEHP] (17)).
- Part A and Part B agree for N ≤ 12 (J and every ρ_i).

### C.2 Literature checks
| # | Check | Source | Expected |
|---|---|---|---|
| A1 | Small-N polynomials | [DEHP] (40) | Z_1 = α⁻¹+β⁻¹; Z_2 = α⁻²+α⁻¹β⁻¹+β⁻²+α⁻¹+β⁻¹ |
| A2 | α = β = 1 | [DEHP] Sec. 10; [CMZ] below (22) | Z_N = Catalan C_{N+1} = 2, 5, 14, 42, 132 (N = 1..5); J_N = (N+2)/[2(2N+1)] |
| A3 | α + β = 1 | [DEHP] Sec. 4(i), end of Sec. 9 | ρ_i = α for all i; J = αβ at every N |
| A4 | α = β = ½ | [DEHP] Sec. 6, case (b′) | Z_N = 4^N, so J = 1/4 at every N |
| A5 | Particle–hole symmetry | [DEHP] (67) | ρ_i(α,β) = 1 − ρ_{N+1−i}(β,α) |
| A6 | Large-N current | [DEHP] (58)–(60) | table A.4 |
| A7 | Large-N bulk density | [DEHP] (63)–(65) | table A.4 |
| A8 | Coexistence line | [DEHP] (66) | linear profile, table A.4 |

A1–A5 are exact at finite N (tolerance ~1e−12). A6–A8 are N → ∞ limits: check that the
deviation shrinks as N grows (N = 50, 100, 200, 400).

---

## Part D — Published figures to recreate (`fig_validation_1species.py`)

Reference images of the original figures are provided in `Ref Figures/`. Use the same axes,
ranges and parameters as the original, and save each figure next to the reference image for
side-by-side comparison.

| # | Original figure | Reference image | Parameters | What must match |
|---|---|---|---|---|
| F1 | [BE] Fig. 15: current J vs. system size N | `BE_fig15.png` | N = 1..100; (α,β) = (1,1) and (1,1/3); axes N ∈ [0,100], J ∈ [0.22, 0.40] | J(2) = 0.400 and 0.235; decay to 1/4 and 2/9; slower decay for α = β = 1 (MC) than for α = 1, β = 1/3 (HD) |
| F2 | [CMZ] Fig. 2(a): exact J(α,β) at L = 10 | `CMZ_fig2.png` (left panel) | 3D surface, α, β ∈ [0,1] | shape of the surface; maximum ≈ 0.3 at α = β = 1 |
| F3 | [CMZ] Fig. 2(b),(c): L → ∞ current and phase diagram | `CMZ_fig2.png` (middle, right) | J_∞ from table A.4 | flat top J = 1/4 for α, β ≥ ½; kinks along α = β < ½ and α, β = ½ |
| F4 | Phase diagram ([DEHP] Fig. 1; [BE] Fig. 5) | (sketch in `CMZ_fig2.png`, right) | LD, HD, MC regions | boundaries α = β < ½, α = ½, β = ½ |

Notes:
- F1 is the strongest, quantitative test. Values already checked: J_2 = 0.4000 and 0.2353
  from Part A agree with the curves' starting points.
- Later, the one-species KMC adds points with error bars on F1 and on cuts through F2.
- None of the exact papers plots finite-N density profiles; profiles are validated by
  Part B and the checks A3, A5, A8.

---

## Part E — Presentation figures (exact side)

These are the figures planned for the slides "One species: exact solution" and
"One species: comparison". Part F additionally supplies the exact ρ_i(t) curve used on the
KMC side for test K13 (backup material, no slide of its own). Same parameter points and axes as the KMC figures, so the two can
be overlaid (KMC = points with error bars, exact = lines).

| # | Slide | Figure | Parameters | Output |
|---|---|---|---|---|
| PE1 | One species: exact solution | Exact density profile ρ(i) vs. i | N = 100; LD (α,β) = (0.2, 0.6), HD (0.6, 0.2), MC (0.8, 0.8); optional coexistence (0.2, 0.2) | one panel, three or four lines; data as CSV |
| PE2 | One species: exact solution | Exact phase diagram: heatmap of the bulk density ρ_bulk(α,β) | N = 100; grid α, β ∈ {0.05, 0.10, …, 0.95} (or the same 10×10 grid as the KMC); bulk = average of ρ_i over the middle third of the lattice | heatmap with the N → ∞ boundaries (α = β < ½, α = ½, β = ½) drawn on top; data as CSV |
| PE3 | One species: comparison | Exact current J at the KMC test points | same points as P1 and as the KMC J-test | CSV only (the comparison plot itself is made from KMC + exact data) |
| PE4 | One species: comparison | Exact ρ_bulk on the KMC grid | same grid as the KMC phase diagram | CSV only (used for the difference map |ρ_KMC − ρ_exact|/σ) |

Plot conventions (all slides): exact results as lines, KMC as dots; axis labels with symbols (i, ρ(i), α, β, J); parameters (N, α, β) in the caption lines, not in the plot. **Common slide style (all presentation figures PE1, PE2, PK1, PK2, PC1, PC2, PK3, PK5, PS1–PS6).** No title; data = dots, exact or theory = lines (dashed for an approximate theory); uncertainty as light shaded bands or boxes, no error-bar lines or caps; inward ticks on all four sides with minor ticks; the same font sizes in every figure (axis labels 10 pt, tick labels 9 pt, legend 8 pt); short frameless legend in empty space; no numbers or text inside the plot area: parameters and results go to the caption lines (`caption <file>: …`) of the summary files `1) …/data/fig_summary_exact.txt`, `2) …/data/fig_summary.txt` and `4) …/data/fig_summary_shock.txt`; axis labels with units where they exist (t and T in 1/hop rate, x_s in sites, site i). The style is the dict `PRES_RC` of the figure scripts (`RC` in `-- Plain Codes/fig_1species.py`); The validation figures F1–F4 (exact, and with KMC points), PK4, PK6 and PK7 use the same style (3D surfaces of F2/F3 in the viridis colour map instead of the original jet, phase regions named LD/HD/MC only, panel letters (a)–(c), no minor-tick labels on log axes); the shock thesis checks TS1–TS3 and the shock report versions keep their own style.

**Figure file format.** The presentation and report figures (the PE/PK/PS series, i.e. the
ones that go into the Overleaf document) are written as **PNG at 300 dpi**
(`savefig(..., dpi=300)`), one file per figure, named after its ID. Not PDF: the report is
assembled in Overleaf from image files. Not JPG either: JPEG compression blurs thin lines
and axis text, while Overleaf embeds PNG exactly like any other image and the files stay
small for line plots. Validation and cross-check figures may stay in any format.


The other comparison figure on the slides, error vs. run length (log–log, t^{−1/2} reference
line), needs only the exact value of J at one test point (from PE3) plus the KMC runs.

---

## Part F — Time-dependent solution for small N (reference for the simulated time)

Needed by test K13 of `KMC_1SPECIES.md` and by the later driven stages. Same generator L as
Part B. 
### F.1 Transient from a given initial state
P(t) = e^{Lt} P(0), with `scipy.sparse.linalg.expm_multiply` (no dense exponential; N ≤ 12
is comfortable). With P(0) = δ at the empty configuration, output ρ_i(t) = Σ_c τ_i(c) P(c,t)
and ⟨n⟩(t) on a chosen time grid.

Checks: Σ_c P(c,t) = 1 to ~1e−12 at every t; P(t) tends to the Part B steady state;
at N = 1 the analytic ρ(t) = [α/(α+β)](1 − e^{−(α+β)t}) is reproduced to ~1e−12.

### F.2 Relaxation rate
The slowest rate is |Re λ₁|, with λ₁ the eigenvalue of L closest to zero after 0 (B.4).
Check that the late-time decay of |ρ_i(t) − ρ_i(∞)| follows e^{−|Re λ₁| t}.

### F.3 Why this part exists
Every other result in this file, and every test K2–K9 of `KMC_1SPECIES.md`, is a
steady-state quantity, and `BKL_METHOD.md` §2 shows those stay correct even if the waiting
time is drawn incorrectly (e.g. the deterministic Δt = 1/R). Part F is the reference that
tests the simulated time itself, before any periodic drive is added.

---

## Output
CSV files in the folder's `data/` subfolder, each starting with `#` header lines listing all
parameters, N, the method and the tolerances. Figures in the folder's figure subfolder, in the format fixed in Part E.
