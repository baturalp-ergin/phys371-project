# Exact solutions for the two-species TASEP (bridge model): specification

Python 3 (NumPy, SciPy, matplotlib). These codes are the exact benchmarks for the
two-species kinetic Monte Carlo (`KMC_2SPECIES.md`) and cover workplan items A5 and A8.
Three files are produced for this stage:
1. teaching version of the solver,
2. compact final version,
3. `fig_validation_2species.py`, which recreates published figures (Part G).

Sources (abbreviations used below):
- [YY] A. F. Yeşil, M. C. Yalabık, Phys. Rev. E **93**, 012123 (2016). The article.
- [EFGM-L] M. R. Evans, D. P. Foster, C. Godrèche, D. Mukamel, Phys. Rev. Lett. **74**, 208 (1995).
- [EFGM] the same authors, J. Stat. Phys. **80**, 69 (1995). **Contains the exact matrix-product
  solution used in Part A.**
- [AHR] P. F. Arndt, T. Heinzel, V. Rittenberg, J. Stat. Phys. **90**, 783 (1998).
  Same model; diagonalises the generator up to L = 11; source of β₀ = 0.275.
- [EPSZ] D. W. Erickson, G. Pruessner, B. Schmittmann, R. K. P. Zia, J. Phys. A **38**, L659 (2005).
- [DEHP] B. Derrida, M. R. Evans, V. Hakim, V. Pasquier, J. Phys. A **26**, 1493 (1993).

> **Note on [AHR].** This paper is *the same model as the article* (their Eqs. 1.1–1.3 are
> [EFGM]'s, with an extra CP-breaking boundary parameter h that is zero in the symmetric case),
> not a related one. It performs exactly the calculation specified here, at exactly these sizes
> (spectra up to L = 11). Their Table I gives β_crit = 0.275(1) at α = 1, which **coincides with
> the article's working point β₀ = 0.275**, and [YY] cites them as ref. [18]; the article does
> not say where the number came from, so treat the coincidence as strong evidence, not as a
> documented fact. Either way, treat [AHR] as the primary published benchmark for this stage,
> not as optional extension reading.

All reference numbers in Parts C–E were computed with two independent implementations of the
generator (a naive tuple/dict one and a vectorised base-3 one) which agree bit-for-bit, and were
cross-checked against the analytic results of Part A. They are correct as printed.

---

## Part 0 — Model

Open lattice of N sites, τ_i ∈ {0, 1, 2}: 0 = empty, 1 = species 1 (moves right),
2 = species 2 (moves left). Site 1 is the left end. This is [EFGM] Eqs. (1.1)–(1.3), with
[EPSZ] Eq. (1) giving the clearest statement of the rules:

| # | Transition | Rate | Name |
|---|---|---|---|
| (a) | (0)₁ → (1)₁ | α₁ | species 1 enters at the left |
| (b) | (0)_N → (2)_N | α₂ | species 2 enters at the right |
| (c) | (1)_N → (0)_N | β₁ | species 1 exits at the right |
| (d) | (2)₁ → (0)₁ | β₂ | species 2 exits at the left |
| (e) | (1)_i (2)_{i+1} → (2)_i (1)_{i+1} | δ | opposite species swap |
| (f) | (1)_i (0)_{i+1} → (0)_i (1)_{i+1} | γ₁ | species 1 hops right |
| (g) | (0)_i (2)_{i+1} → (2)_i (0)_{i+1} | γ₂ | species 2 hops left |

In the article **α₁ = α₂ = γ₁ = γ₂ = δ = 1**; only β₁ and β₂ are varied. The swap rate δ is
called q in [EFGM] and γ in [EPSZ]; the three are the same parameter. Time is in units of the
inverse bulk hop rate.

**Driving** ([YY] Eq. 1): β₁(t) = β₀ − Δβ s(t), β₂(t) = β₀ + Δβ s(t), s(t) = sgn[sin(2πt/τ)],
β₀ = 0.275, Δβ ∈ {0.05, 0.1}. In the **first half-period** s = +1, so β₁ = β₀ − Δβ (species 1
exits more slowly) and β₂ = β₀ + Δβ. Note that Eq. (1) is a **square wave**; the text of [YY]
Sec. IV and its Conclusion call it "sinusoidal" in three places. This is a wording slip in the
paper — implement Eq. (1).

### 0.1 The CP symmetry (used throughout)

Let **S** be the involution that exchanges the species labels (1 ↔ 2) *and* reverses the lattice
(i → N+1−i). Then, exactly,

    S L(α₁, α₂, β₁, β₂, δ) S⁻¹ = L(α₂, α₁, β₂, β₁, δ),   and   S² = 1.

With α₁ = α₂ this gives three facts that the code must exploit and test:

1. At β₁ = β₂ the stationary state is **rigorously CP-symmetric at every finite N**:
   P(c) = P(S c), ⟨n₁⟩ = ⟨n₂⟩, J₁ = J₂, ρ₂(i) = ρ₁(N+1−i). *There is no symmetry breaking at
   finite N.* The broken phase of [EFGM-L] is an N → ∞ / t ≪ τ_flip statement.
2. Under the drive, L₂ = S L₁ S⁻¹, so the periodic state obeys **P(t + τ/2) = S P(t)**. Only half
   a period need ever be propagated, and ⟨n₁⟩(t + τ/2) = ⟨n₂⟩(t).
3. Fact 2 is why the hysteresis loop of [YY] Fig. 7 is a symmetric figure-eight. It is also a
   check that works in the **Monte Carlo at any N**, including N = 200 (test B9 of
   `KMC_2SPECIES.md`).

---

## Part A — Exact analytic benchmarks

Unlike the one-species model, the bridge model has **no closed-form solution at the working
point** (α = δ = 1, β ≈ 0.275). "Exact" there means numerically exact: no sampling noise, only
round-off. But three surfaces of parameter space *are* solvable in closed form, and all three
are reachable by the same solver. They are the real validation of this stage.

### A.1 β₁ = β₂ = 1, any α, any δ — matrix product [EFGM] Sec. 2.2

Weights are given by a matrix-product ansatz; everything reduces to

    Z_N = ⟨W| G^N |V⟩,

with ⟨W| = |V⟩ = e₀ and G the semi-infinite tridiagonal matrix ([EFGM] Eq. 2.29)

    G₀₀ = 2δ + δ/α,   G₀₁ = G₁₀ = sqrt(δ(2 − δ)),
    G_ii = 2  (i ≥ 1),  G_{i,i+1} = G_{i+1,i} = 1  (i ≥ 1).

Then, since β = 1 makes the exit current equal to the boundary density ([EFGM] Eq. 2.52),

    **J = δ · Z_{N−1} / Z_N**     (exact at every finite N).

Truncating G at dimension N+3 is exact, because G^N applied to e₀ never reaches index > N.

**A free exact check at δ = 2 (test E13).** [EFGM] note below their Eq. (2.14) that D and E
commute when q = 2, so the matrices collapse to scalars and the steady state becomes a **product
measure**. With α₁ = α₂ = β₁ = β₂ = 1 that product measure is the **uniform** one:

    P(c) = 3^(-N)  for every configuration c,   at alpha = beta = 1, delta = 2.

Verified: ‖L·u‖ = 0 exactly at N = 2 and 4, 1.1×10⁻¹⁸ at N = 6, and the property fails as soon as
any rate is changed (α = 2, β = 0.5 or δ = 1 all give ‖L·u‖ ~ 10⁻³…10⁻¹). This is the cheapest
whole-generator test there is — it needs no reference data at any N — so run it first when
debugging. It is also a trap for iterative solvers: see the guard in B.3.

**Caveat for δ > 2.** b² = δ(2−δ) is negative there, so a real `sqrt` returns NaN. Z_N stays
real regardless, because every path from index 0 back to index 0 uses b an even number of
times; implement b with a **complex** square root (or carry b² symbolically). Verified: at
α = 1, N = 5, δ = 2.5 and 3.0 the complex form reproduces the solver exactly while the real
form gives NaN. The article uses δ = 1, so this only matters if the δ-scan of [EPSZ] is
extended above 2.

**Special case α = β = δ = 1.** Here b² = δ(2−δ) = 1 and G is rational, giving integers:

    Z_N = C(2N+1, N) = 3, 10, 35, 126, 462, 1716, 6435, 24310, …   (N = 1, 2, …)
    **J_N = (N + 1) / ( 2(2N + 1) )**

(verified in exact rational arithmetic). Compare the one-species result at α = β = 1,
J_N = (N+2)/(2(2N+1)) (`EXACT_1SPECIES.md` check A2): the two differ by one in the numerator.
This is the single cleanest test of the two-species solver.

| N | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| J_N | 3/10 | 2/7 | 5/18 | 3/11 | 7/26 | 4/15 | 9/34 |
| decimal | 0.3 | 0.285714285714 | 0.277777777778 | 0.272727272727 | 0.269230769231 | 0.266666666667 | 0.264705882353 |

### A.2 α → ∞, any β, δ — one-species reduction [EFGM] Sec. 2.1

With α = ∞ a hole at a boundary is filled immediately, so the steady state contains no holes:
the 3^N space collapses to 2^N. Calling species 2 a "hole", the model becomes a one-species
TASEP with bulk hop rate δ and entry = exit = β. Rescaling time by δ, it is the one-species
TASEP with α_eff = β_eff = β/δ, for which `EXACT_1SPECIES.md` Part A gives J exactly.

In practice set α = 10⁶ and expect agreement to O(1/α) ≈ 10⁻⁶.

**Implementation note for A.2 and A.3.** Do not re-derive the Derrida formulas: **import**
`1) One-Species TASEP Exact/tasep1_exact.py`, which is already validated, and record which
version was imported. Check it has no heavy module-level code before importing.

### A.3 α₂ = 0 — the other one-species reduction

If species 2 can never enter, every state containing a species-2 particle is transient and the
unique stationary state lives in the species-2-free sector. That sector is *exactly* the
one-species TASEP with entry α₁, hop γ₁, exit β₁. This check is listed in the project rules §7
("Two species, large N | limit α2 = 0 (→ Derrida)") and holds to machine precision, not O(1/α).
It is the cheapest and sharpest of the three.

### A.4 Exact symmetries (free checks, no reference data needed)

- columns of L sum to zero;
- Σ_c P(c) = 1;
- J measured on every bond, at the entry and at the exit, is the same number;
- the CP relations of §0.1.

---

## Part B — Master equation for small N

### B.1 States and encoding

Configuration ↔ integer **c = Σ_{i=1}^{N} τ_i 3^{i−1}** (3^N states; site 1 carries the lowest
power, as in `EXACT_1SPECIES.md` B.1). For N = 3 the first indices are
c = 0 → (0,0,0), 1 → (1,0,0), 2 → (2,0,0), 3 → (0,1,0), 4 → (1,1,0), …

### B.2 Generator

dP/dt = L P, with L[c′, c] = rate(c → c′) for c′ ≠ c and L[c, c] = −Σ_{c′} rate(c → c′).
Build with `scipy.sparse` from the seven rules of Part 0. The number of stored entries is
exactly **nnz(L) = 3^{N−1}(N + 6)** (verified for N = 1…10): each state allows on average
(N+3)/3 moves — 2/3 from each boundary site and 1/3 from each of the N−1 bonds — plus one
diagonal entry per column. Use it as a build-time assertion; a wrong count means a missing or
duplicated rule. (At N = 12 this is 3 188 646, not the ≈ 2.7 M that a flat "5 · 3^N" estimate
would suggest.)
Cross-check the fast implementation against a deliberately naive one (tuples + dict, no base-3
arithmetic) at N ≤ 5 for at least four different rate sets; they must agree **exactly** (0.0),
not approximately. Compare the local structure with [AHR] Appendix B, whose basis order is
|0⟩, |+⟩, |−⟩.

### B.3 Steady state — use a matrix-free solver

**Do not use `spsolve` on the normalised system beyond N ≈ 8.** Measured on this problem
(α = δ = 1, β = 0.275): sparse LU takes 3.6 s at N = 8, **156 s at N = 9**, and is impractical
at N ≥ 10 — the base-3 ordering causes severe fill-in.

Use **uniformised power iteration** instead, which needs only matrix–vector products:

    Ω = 1.05 · max_c |L[c,c]|
    P ← (I + L/Ω) P,  renormalise Σ P = 1

**Stopping rule — the step size is not the error.** An earlier version of this spec said "stop
when the step falls below 1e−14"; that is wrong and it made tests E4–E7 fail at 6e−13…2e−11.
The iteration converges linearly with ratio r ≈ 0.92…0.96 here, so the error remaining after a
step of size d is about d·r/(1−r), i.e. **15 to 25 times larger than the step**. Stop on the
estimated tail instead:

    d_k = ||P_k − P_{k−1}||_1,   r = median of the last 5 ratios d_k/d_{k−1}
    stop when  r < 1  and  d_k · r/(1−r) < 1e−14

Guards (all required):
1. **Already stationary.** Check ‖LP‖_∞ first: if it is ≤ 1e−14, return at once, whatever the
   step history. This is not hypothetical — at α = β = 1, δ = 2 the uniform start *is* the exact
   answer (A.1, test E13), so d sits at ~1e−18 from sweep one, never decreases, no ratios ever
   form, and a rule based only on step ratios loops forever. This case is on the F5 grid.
2. Ignore ratios from sweeps where d increased; keep iterating while r ≥ 1.
3. If r > 0.9999, or if d fails to decrease for 100 consecutive sweeps while ‖LP‖_∞ is still
   above 1e−12, stop and **raise**, reporting N, the rates, d, r and ‖LP‖ — never loop and never
   return silently. (Stiffness defeating the method is the E8 case.)

Use the L1 norm for d, the natural one for a probability vector; use the ∞-norm for the residual.

Optional refinement, not required: with r in hand, Aitken extrapolation (add d·r/(1−r) along the
last step direction) buys the same digits for free.

Cost: this is only 10–15 % more sweeps than the broken rule but about 10× more accurate — at
N = 8 the error against LU drops from 1.9×10⁻¹⁴ to 2.7×10⁻¹⁵, and at β = 1 the deviation from the
matrix product of A.1 drops from 6.1×10⁻¹⁴ to 1.0×10⁻¹⁵.

The method is monotone, keeps P ≥ 0, and uses O(nnz) memory. Measured with the rule above at
α = δ = 1, β = 0.275:

| N | states | time | iterations | r | max‖LP‖ | error vs LU |
|---|---|---|---|---|---|---|
| 4 | 81 | 0.01 s | 474 | 0.918 | 4×10⁻¹⁶ | 1.7×10⁻¹⁵ |
| 6 | 729 | 0.02 s | 1 183 | 0.962 | 1×10⁻¹⁶ | 2.0×10⁻¹⁵ |
| 8 | 6 561 | 0.12 s | 2 277 | 0.936 | 9×10⁻¹⁷ | 2.7×10⁻¹⁵ |
| 10 | 59 049 | 1.9 s | 4 500 | 0.956 | 4×10⁻¹⁷ | — |
| 11 | 177 147 | 7.3 s | 5 361 | 0.957 | 2×10⁻¹⁷ | — |
| 12 | 531 441 | 52 s | 6 987 | 0.942 | 2×10⁻¹⁷ | — |

**Exception — test E8 (α = 10⁶) is too stiff for this iteration.** There Ω ≈ 10⁶ while the slow
modes are O(1), so (I + L/Ω) needs of order 10⁶ sweeps. Use **sparse LU** for that one test; it
only runs at N ≤ 8, where LU costs 3.6 s. Worth a sentence in the report: a stiff problem
defeating an otherwise excellent iterative method is a PHYS 371 observation in its own right.

**Warning (observed, must be guarded against).** `scipy.sparse.linalg.eigs(L, k=1, which='LR')`
silently returned a *wrong* eigenvector at N = 7 and N = 8 (an eigenvector whose components sum
to ≈ 0, so normalising by Σ P produced values of order 10¹¹) while working correctly at
N = 6, 9, 10, 11, 12. If an Arnoldi route is used at all, always assert
|λ| < 1e−10, |Σ P| > 0.1, min P > −1e−12 and max‖LP‖ < 1e−10 before accepting the result.

### B.4 Observables

- ρ₁(i) = Σ_c [τ_i(c) = 1] P(c), ρ₂(i) likewise; hole density 1 − ρ₁ − ρ₂.
- Exit currents J₁ = β₁ ρ₁(N), J₂ = β₂ ρ₂(1).
- Bond currents J₁(i) = ⟨ [τ_i = 1] ( [τ_{i+1} = 0] + δ [τ_{i+1} = 2] ) ⟩ — must equal J₁.
- n₁(c), n₂(c) and the **joint distribution p(n₁, n₂)** = Σ_c δ_{n₁,n₁(c)} δ_{n₂,n₂(c)} P(c).
- The full vector P(c) itself: this is what tests the KMC configuration by configuration.

### B.5 Size

N ≤ 12 is reachable with B.3 on a laptop. For this project **N = 6 is the working size**
(729 states, every state well sampled by the KMC) and N = 8 the confirmation size;
N = 10–12 exist only to quantify the 3^N ceiling (Part F.3) and for F6/F8.

### B.6 Spectrum: the slowest non-zero modes (needed for F6 and F7)

Figures F6 and F7 need E₁ and E₂, the two slowest non-zero relaxation rates. Dense
`numpy.linalg.eigvals` is fine to N = 8 (6561²) and hopeless beyond. Shift-invert `eigs`
needs an LU and dies with it (B.3). Use **uniformisation** instead:

    Ω = max_c |L[c,c]|,      P = I + L/Ω

makes P column-stochastic, so every eigenvalue lies in the closed unit disc and the *slowest*
modes of L become the *largest-magnitude* eigenvalues of P — exactly what ARPACK does well:

    mu, _ = eigs(P, k=4, which='LM')      ->      lambda(L) = Ω (mu − 1)

Sort by decreasing Re λ; assert that the first is 0 to 1e−8 (that is the stationary state),
then E₁ = −Re λ₂, E₂ = −Re λ₃. Verified against dense `eigvals`, exact to all printed digits:

| N | E₁ | E₂ | time |
|---|---|---|---|
| 4 | 0.058395521 | 0.275328756 | <0.01 s |
| 6 | 0.031521271 | 0.140367441 | 0.01 s |
| 8 | 0.019703091 | 0.085068796 | 0.06 s |
| 9 | 0.016143561 | 0.068982767 | 0.40 s |
| 10 | 0.013466243 | 0.057072918 | 1.3 s |
| 11 | 0.011401934 | 0.048005785 | 5.7 s |

(all at α = δ = 1, β = 0.275). A 20-point β scan at L = 11 therefore costs about two minutes,
so F6 can be run at [AHR]'s full range L = 4…11 — do not cap it at 8.

Do **not** try to get E₁ by naive power iteration on the CP-odd sector: L is strongly
non-normal, the norm ratio overshoots 1 for hundreds of iterations, and an early convergence
test returns a confidently wrong number (this was tried and it failed).

---

## Part C — Tests

Tolerance 1e−12 unless stated. Report as a table in `data/test_report_exact2.md`.

| # | Test | Expected |
|---|---|---|
| E1 | columns of L sum to zero | ≤ 1e−12 |
| E2 | naive vs fast generator, N ≤ 5, ≥ 4 rate sets | **exactly 0** |
| E3 | Σ P = 1, min P ≥ −1e−14, ‖LP‖_∞ ≤ 1e−12 | — |
| E4 | bond currents = exit current, all bonds | ≤ 1e−12 |
| E5 | **β = 1 benchmark**, J vs δ Z_{N−1}/Z_N, N = 2…8, for (α, δ) = (1,1), (2,1), (0.6,0.7), (1,1.5) | ≤ 1e−13 (measured 3.7e−15) |
| E6 | **β = 1, α = δ = 1 closed form** J_N = (N+1)/(2(2N+1)), N = 2…8 | ≤ 1e−13 |
| E7 | **α₂ = 0 reduction** vs `EXACT_1SPECIES.md` Part A, N = 4, 6, 8 | ≤ 1e−13 (measured 4e−16) |
| E8 | **α = 10⁶ reduction** vs one-species with α_eff = β_eff = β/δ | **relative** error ≤ 1e−6 (measured 2.5e−7, the expected O(1/α)) |
| E9 | CP symmetry at β₁ = β₂: max\|P − S·P\|, \|⟨n₁⟩−⟨n₂⟩\|, \|J₁−J₂\|, \|ρ₂(i) − ρ₁(N+1−i)\| | ≤ 1e−12 |
| E10 | power iteration vs sparse LU, N ≤ 8 | ≤ 1e−13 (measured 2.7e−15 with the stopping rule of B.3) |
| E11 | reference values of Part D reproduced | ≤ 1e−10 |
| E12 | Floquet: λ₁ = 1; ‖P(τ) − P(0)‖; ‖P(τ/2) − S P(0)‖; Krylov vs dense `expm` at N = 6 | ≤ 1e−12 |
| E13 | **δ = 2 product measure**: at α₁ = α₂ = β₁ = β₂ = 1, δ = 2 the exact stationary state is the *uniform* one, P(c) = 3^−N for every c. Check at N = 2, 4, 6, 8 | ‖L·u‖ ≤ 1e−15 and ‖P − u‖ ≤ 1e−14 |

---

## Part D — Reference values (computed and verified; use as fixed test targets)

### D.1 Symmetric working point: α₁ = α₂ = 1, δ = 1, β₁ = β₂ = 0.275

| N | J₁ = J₂ | ⟨n₁⟩ = ⟨n₂⟩ |
|---|---|---|
| 4 | 0.143171791569 | 1.658273974923 |
| 6 | **0.148156268043** | **2.401433699944** |
| 8 | 0.151080895760 | 3.114500471772 |

ρ₁(i) at N = 6, i = 1…6:

    0.313093666  0.333499804  0.362141254  0.400101473  0.453847437  0.538750066

and ρ₂(i) = ρ₁(7−i). At N = 4: 0.336203512, 0.372450954, 0.428994813, 0.520624697.

Individual state probabilities at N = 6 (configuration written left to right, τ₁…τ₆):

| configuration | P |
|---|---|
| 000000 (empty) | 3.086639051443e−04 |
| 111111 (all species 1) | 4.006436511843e−02 |
| 222222 (all species 2) | 4.006436511843e−02 |
| 111222 | 1.314187531570e−03 |
| 222111 | 5.516889189084e−03 |
| 121212 | 1.021205766752e−03 |

The most probable states are 111111 and 222222 (equal, by CP); the least probable has
P = 6.907644167069e−05. The distribution therefore spans **2.8 decades**, which is the useful
dynamic range of the log–log KMC comparison plot (figure TC1).

### D.2 Asymmetric point (= first half-period at Δβ = 0.1): β₁ = 0.175, β₂ = 0.375

| N | J₁ | J₂ | ⟨n₁⟩ | ⟨n₂⟩ |
|---|---|---|---|---|
| 4 | 0.136228052069 | 0.092067580223 | 2.814360179186 | 0.676525755173 |
| 6 | 0.140748375888 | 0.087661832977 | 4.385804223921 | 0.834395158116 |
| 8 | 0.142701073360 | 0.085123080243 | 5.999183488551 | 0.984625821307 |

Here β₁ ≠ β₂ breaks CP explicitly, so J₁ ≠ J₂ is required, not forbidden.

### D.3 α₂ = 0 reduction (test E7), α₁ = 1, β₁ = 0.275

J = 0.201296138899 (N = 4), 0.200101836447 (N = 6), 0.199689232618 (N = 8);
these equal the one-species DEHP values to 2×10⁻¹⁶, with ⟨n₂⟩ = 0 to machine precision.

---

## Part E — Time-dependent solution and Floquet analysis (workplan A8)

Extends `EXACT_1SPECIES.md` Part F to two species. This is the reference that validates the
**drive implementation** of the KMC; no steady-state test can do that.

### E.1 Transient

P(t) = e^{Lt} P(0) with `scipy.sparse.linalg.expm_multiply`. Never form a dense e^L.
Verified at N = 6 against dense `scipy.linalg.expm`: agreement 10⁻¹³.

### E.2 Floquet map for the square wave

Over one period, with L₁ the generator of the first half (β₁ = β₀ − Δβ, β₂ = β₀ + Δβ) and
L₂ that of the second half,

    M = e^{L₂ τ/2} e^{L₁ τ/2}        (rightmost factor acts first)

- The periodic state is the eigenvector of M with eigenvalue 1, obtained from
  `eigs(LinearOperator(matvec = M·v), k=3, which='LM')`. **Assert λ₁ = 1 to 1e−9.**
- |λ₂| gives the decay per period; the relaxation rate is −ln|λ₂| / τ.
- Because L₂ = S L₁ S⁻¹ (§0.1), **P(τ/2) = S P(0)** exactly. Use it as a check and to halve the
  propagation.
- Phase-resolved distributions: P(t_i) at t_i = i τ/100, i = 0…99, by stepping
  `expm_multiply(L_k · τ/100, ·)`, switching the generator at i = 50.

### E.3 Derived observables ([YY] Sec. III; the project rules §2)

    Δ_k²(t_i) = ⟨n_k²⟩_{t_i} − ⟨n_k⟩²_{t_i}
    Δ̄ = sqrt( Σ_{i=0}^{99} [Δ₁²(t_i) + Δ₂²(t_i)] / 100 )

**Hysteresis area — "one lobe" made precise.** [YY] and the project rules §2 both write
A = Σ_i ⟨n₂⟩ Δ⟨n₁⟩ "over one lobe" / "over one wing" without defining the lobe. Two wrong
readings to avoid, and the right rule:

- *Wrong:* split at the drive's half-period (i = 0…49 and 50…99). Those arcs run from (a,b) to
  (b,a), so they are **open**; Σ ⟨n₂⟩ Δ⟨n₁⟩ over them is an area *under* a curve, not an
  enclosed area, and it comes out two orders of magnitude too large (at N = 6, τ = 30: 2.57
  instead of 0.0053).
- *Right:* the lobes of the figure-eight are separated by the **self-intersections, which lie on
  the diagonal** ⟨n₁⟩ = ⟨n₂⟩. Find the two phases where ⟨n₁⟩ − ⟨n₂⟩ changes sign (interpolate
  linearly for the crossing point); by the CP identity they are automatically **exactly half a
  period apart**, though *not* at the drive's half-period boundary (measured at N = 6: phase
  indices 22 and 72 for τ = 30, 13 and 63 for τ = 120, 5 and 55 for τ = 300). Close each arc
  with its two crossing points and take the enclosed area, e.g. by the shoelace formula.

Verification: the two lobes must have **equal and opposite** signed area. Measured agreement
|A₁| − |A₂| ≈ 10⁻¹⁵. Reference values at N = 6, Δβ = 0.1: |A| = 0.00529 (τ = 30), 0.07879
(τ = 120), 0.07944 (τ = 300), i.e. A/N² = 1.5e−4, 2.2e−3, 2.2e−3 — two orders of magnitude
below the published N = 200 values of [YY] Fig. 8, and already saturated by τ/N ≈ 20.

A is not needed by any test or figure of *this* stage (it belongs to [YY] Fig. 8, workplan B9),
but define it here so that the exact and Monte Carlo codes cannot disagree later.

### E.4 Reference values, N = 6, β₀ = 0.275, Δβ = 0.1

| τ | \|λ₂\| | Δ̄ | ⟨n₁⟩(0) | ⟨n₁⟩(τ/4) | ⟨n₁⟩(τ/2) | ⟨n₁⟩(3τ/4) |
|---|---|---|---|---|---|---|
| 10 | 7.381e−01 | 2.441993 | 2.234736 | 2.400486 | 2.580506 | 2.408647 |
| 30 | 3.965e−01 | 2.422821 | 1.877466 | 2.471777 | 2.965601 | 2.342728 |
| 60 | 1.041e−01 | 2.351577 | 1.448975 | 2.658182 | 3.464604 | 2.148570 |
| 120 | 5.927e−03 | 2.191168 | 1.010925 | 3.257247 | 4.113532 | 1.591606 |

In every case λ₁ = 1.000000000000, ‖P(τ) − P(0)‖ ≤ 3×10⁻¹⁶ and
max_i |⟨n₁⟩(t_i + τ/2) − ⟨n₂⟩(t_i)| ≤ 1.2×10⁻¹⁴.

Cost of one Floquet eigen-solve (eigs with Krylov matvecs):

| N | τ = 30 | τ = 300 |
|---|---|---|
| 6 | 0.4 s | 1.7 s |
| 8 | 1.7 s | 6.7 s |
| 10 | 15 s | 71 s |

A 20-point τ-scan is therefore ~30 s at N = 6, ~2 min at N = 8 and ~20 min at N = 10: all
feasible. Use N = 6 for the KMC comparison and N = 8–10 for the ceiling discussion.

---

## Part F — What this stage can and cannot show

Write these three statements into the report; they are results, not excuses.

**F.1 There is no symmetry breaking at finite N** (§0.1). Any figure of [EFGM-L] or [EFGM] that
shows unequal densities or currents for the two species (PRL Fig. 2, JSP Figs. 2b–5b, the open
circles of JSP Fig. 7) is a *finite-time, metastable* average, not a steady-state one. The exact
solver cannot reproduce them even in principle, and saying so is the point.

**F.2 At N ≤ 12 the phase structure of the article does not yet exist.** Two different
observables are used in the literature and they **disagree at small N**; say which one you mean.

- *[AHR]'s order parameter* is the free-energy functional f(d) = −ln P(d) of the number
  difference d = n₁ − n₂. Since P(d) = P(−d) exactly (§0.1), the curvature at d = 0 has the sign
  of ln[P(0)/P(1)]: positive ⇒ single minimum at d = 0 (symmetric), negative ⇒ double well
  (broken). Computed exactly at β = 0.275, ln[P(0)/P(1)] = +0.280, +0.108, +0.045, +0.019,
  +0.007 for N = 4, 6, 8, 10, 12 — **positive at every size**, decreasing towards zero. By this
  criterion the small systems are in the symmetric phase at the working point, and the double
  well only begins to appear at N ≥ 10 and only for β ≲ 0.2.
- *[EPSZ]'s order parameter* is the position of the peak of the two-dimensional folded histogram.
  By that criterion the maximum of p(n₁,n₂) at N = 12, β = 0.275 already sits off the diagonal,
  at (2,8)/(8,2), with corr(n₁,n₂) = −0.76.

These are not contradictory: the 2-D peak lies off the diagonal while the 1-D marginal P(d)
still peaks at d = 0, because P(0) sums over the whole long diagonal. **Do not quote the
anticorrelation as evidence of symmetry breaking** — the constraint n₁ + n₂ ≤ N produces strong
negative correlation on its own.

What *is* unambiguous is the **β-insensitivity**. At N = 12 the distributions at β = 0.265,
0.275 and 0.285 — three visibly different panels in [YY] Fig. 1 at N = 200 — have the same
argmax and a total-variation distance of only 0.038 between the outer two; as contour plots they
are indistinguishable. The exact numbers do still move smoothly (⟨|n₁−n₂|⟩ = 4.839, 4.706,
4.577), so a trend can be plotted; what is missing at small N is the *qualitative* change.
Do **not** claim "no boomerang at small N" either — that is a third statement, and false.

**F.3 The ceiling.** Exact cost ~3^N against KMC cost ~N² per MCS:

    3^8  = 6 561        (0.13 s)
    3^12 = 531 441      (26 s)
    3^50 ≈ 7 × 10^23    (the smallest size in [YY] Fig. 6)

Memory (estimated from nnz = 3^{N−1}(N+6); **measured only up to N = 12**): the sparse matrix
needs ≈ 0.12 GB at N = 13, 0.38 GB at N = 14, 1.2 GB at N = 15 and 3.8 GB at N = 16, plus about
three state vectors (0.34 GB each at N = 16). So N ≈ 14 is comfortable on a laptop, N ≈ 16 is
the practical ceiling on a workstation. Time is not the binding constraint until roughly there.
This is the quantitative justification for the Monte Carlo.

---

## Part G — Figures

### G.0 Figure standard

**These are journal figures, not plots.** The crops in `Ref Figures/` are the visual standard:
before drawing anything, look at the corresponding published figure and match its axes, ranges,
aspect and labelling. A reader should be able to put our figure beside the original and compare
them without re-reading either caption.

Full style (identical to `EXACT_1SPECIES.md` Part E and `KMC_1SPECIES.md` Part H — restated here
so this file stands alone; it is the dict `PRES_RC` of the figure scripts):

- No title. Data = dots; exact results or theory = lines (dashed for an approximate theory).
- Uncertainty as light shaded bands or boxes. **Never error-bar lines or caps.**
- Inward ticks on all four sides, with minor ticks.
- Same font sizes in every figure: axis labels 10 pt, tick labels 9 pt, legend 8 pt.
- Short frameless legend placed in empty space.
- **No numbers or text inside the plot area.** Parameters and results go to the caption lines
  (`caption <file>: …`) of `data/fig_summary_2species.txt`.
- Axis labels carry units where they exist (t and τ in 1/hop rate, site i, rates dimensionless).
- Presentation and report figures (TE/TK/TC series): **PNG at 300 dpi**, one file per figure,
  named after its ID. Not PDF (the report is assembled in Overleaf from images) and not JPG
  (compression blurs thin lines and axis text). Validation figures may stay in any format.
- Colour maps: viridis, never jet. Keep figures legible in greyscale and to colour-blind readers;
  never let colour alone carry meaning that a line style or marker could carry.

Conventions specific to this stage:

- **Joint distributions** (TE2, and any p(n₁,n₂) panel): draw **contours enclosing 75 % and 25 %
  of the total probability**, exactly as [YY] Fig. 1, so our panels are directly comparable to
  theirs. A bare heat map is not comparable. Axes labelled n₁ and n₂ over 0…N, equal aspect.
- **TC1** (P_BKL against P_exact): log–log, **equal aspect**, the y = x line drawn thin and
  unlabelled, axis range covering the full 2.8-decade dynamic range of D.1 and nothing more.
- **F6** (gaps vs β): match [AHR] Fig. 6 — E₁ and E₂ as separate marker styles, one curve per L,
  β on x. Mark β_crit = 0.275 as a thin vertical line, unlabelled inside the axes.
- **F7** (flip time): log y, linear N, our exact points as filled markers on their published curve.
- **F5**: see the drawing rules below, including the instruction *not* to colour-code round-off.

Reference images of the published figures go in `Ref Figures/`. The four source papers are **one
level above `code/`**, in the main project folder (the coding agent's working folder does not see them):
`- Evans, Foster, Godrèche & Mukamel, "Asymmetric exclusion model with two species…pdf"` (F5),
`Arndt et. al., First-order phase transitions…pdf` (F6),
`- Evans et. al., Spontaneous Symmetry Breaking in a One Dimensional Driven Diffusive System…pdf` (F7),
`Erickson & G. Pruessner & B. Schmittmann & R. K. P. Zia, Spurious phase…pdf` (F8).
Until the crops are placed in `Ref Figures/`, produce our own figures and skip the `_check`
overlays — do not invent the reference curves.

### G.1 Validation figures (`fig_validation_2species.py`)

| # | Original | Parameters | What must match |
|---|---|---|---|
| F5 | [EFGM] Fig. 1, the β = 1 phase diagram (exact) | δ on x ∈ [0,3], α on y ∈ [0,4], as in the original | see the drawing rules below |
| F6 | [AHR] Fig. 6, first two gaps E₁, E₂ vs β at α = 1, from spectra up to L = 11 | β ∈ [0.26, 0.30], L = 4…11 | E₁ → 0 below β_crit; β_crit ≈ 0.275; z = 2 at β_crit |
| F7 | [EFGM-L] Fig. 4, flip time τ(N) **vs N** (log y, linear N), β fixed | N = 4, 5, 6, 8, 10 (11–12 are cheap too). **The Fig. 4 caption does not restate the rates**; the natural reading is those of their Fig. 3 (α = δ = 1, β = 0.15). State the assumption in the caption | see the τ_flip rules below |
| F8 | [EPSZ] Fig. 1 extended downwards: β₂(N), the symmetric ↔ broken crossover | N = 4…12 | **open question — do not expect agreement.** See the warning below |

F6 and F7 are **direct hits**: same method, same sizes, published numbers.

**F5 drawing rules.** Boundary: the power-law phase is δ/α ≤ (δ−2)² with δ < 2, i.e.
**α ≥ δ/(δ−2)²**, so the power-law region lies *above* the curve α = δ/(δ−2)². The curve climbs
steeply (α_c = 0.222, 1.000, 6.000, 45.0 at δ = 0.5, 1.0, 1.5, 1.8) and leaves an α ≤ 4 frame at
δ ≈ 1.41; clip it there, do not extend the axis. For δ ≥ 2 the whole column is the exponential
phase — no boundary. Reproduce [EFGM]'s bold "line of shock configurations" along the top edge
(α → ∞) for δ > 2. Label the two regions; do not use their jet colours.
Dots: our (α, δ) grid, each point the direct solve checked against the matrix product of A.1.
Measured over α ∈ [0.25, 4] × δ ∈ [0.25, 3] at N = 6, including δ = 1.99, 2.00, 2.01, 2.5, 3.0,
the worst relative difference is **2.7×10⁻¹⁴**. So plot the grid as plain uniform dots with the
four E5 benchmark points as larger filled markers, and put the worst-case number in the caption.
**Do not colour-code the deviation** — a scale spanning 10⁻¹⁶ to 10⁻¹⁴ shows round-off, not
physics, and reads as structure that is not there.

**F7 τ_flip rules.** [EFGM-L] obtain τ(N) from the decay of the *ensemble-averaged current
difference*, which is a CP-**odd** observable, so τ_flip = 1/(slowest **odd** rate) — not
automatically 1/E₁. Get the modes from B.6 with k = 6, then classify each eigenvector by
comparing max|v − v∘S| with max|v + v∘S|, and take the slowest odd one. Verified at
α = δ = 1, β = 0.15: the slowest non-zero mode *is* odd at N = 4, 5, 6, 8, 10 — but check the
parity rather than assuming it, because it need not hold in the symmetric phase.

Reference values (α = δ = 1, β = 0.15):

| N | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|
| slowest odd rate | 0.029165441 | 0.020182619 | 0.014670447 | 0.008577052 | 0.005491337 |
| τ_flip | 34.287 | 49.548 | 68.164 | 116.590 | 182.105 |

The local slope of ln τ against N falls from 0.37 (N = 4→5) to 0.22 (N = 8→10) — i.e. growth
slower than a pure exponential, which is exactly what [EFGM-L] report ("maybe like exp(aN^γ)
with γ < 1") and attribute to finite-size effects. Say so: it is a real agreement, not a
coincidence, and it is the strongest result this stage gets from five cheap points.

**F8 needs care — an earlier draft of this spec got it wrong.** Two warnings:

1. *Use a continuous order parameter.* The peak position of the folded histogram is quantised in
   steps of 1/N and is useless below N ≈ 12. Use the sign change of ln[P(0)/P(1)] (F.2 above),
   which is smooth in β and is [AHR]'s own criterion.
2. *Do not extrapolate the [EPSZ] fit down to these sizes.* Their β₂(L) − β₁ ∝ L^−0.63 was fitted
   at L ≥ 500 and **decreases** with L (0.284 at L = 500 → 0.2735 as L → ∞). Extrapolating it 50×
   outside its range gives 0.40 at L = 10, which matches nothing here.
3. **ln[P(0)/P(1)] is parity-contaminated at these sizes — do not read a trend from it.**
   Since n₁ − n₂ ≡ n₁ + n₂ (mod 2), every state of the fully-occupied sector n₁ + n₂ = N has
   d ≡ N (mod 2). That sector carries a large share of the probability at small N (measured at
   β = 0.275: 39 %, 31 %, 25 %, 20 %, 16 %, 13 % for N = 5…10), and **all** of it sits in one
   parity class. So for odd N the d = 0 bin is starved relative to d = 1 and f is pushed down;
   f alternates in sign with N exactly: −0.165, +0.108, −0.072, +0.045, −0.034, +0.019 at
   N = 5…10. The sign changes therefore split into two unrelated branches — odd N: 0.5737 (N = 9),
   0.4236 (N = 11), falling; even N: 0.1717 (N = 10), 0.2343 (N = 12), rising — and neither is a
   finite-size trend toward anything. An earlier version of this spec read the even-N pair as
   "β₂ increasing with N"; that was looking at one parity class only.
4. **Use the Binder cumulant of d instead**, U = 1 − ⟨d⁴⟩/(3⟨d²⟩²). It is built from whole
   moments, so single-bin parity cancels: measured curves for N = 7 and 9 sit smoothly among
   N = 6, 8, 10 with no alternation. The pairwise crossings U_N = U_{N+1} then form a clean
   monotone sequence rising toward the published transition:

   | pair | 6–7 | 7–8 | 8–9 | 9–10 |
   |---|---|---|---|---|
   | β* | 0.2011 | 0.2333 | 0.2544 | 0.2687 |

   compared with [AHR] β_crit = 0.275(1) and [EPSZ] β₁ = 0.2735. Naive Aitken extrapolation of
   those four gives ≈ 0.29–0.30, so do not quote an extrapolated value from four points — but the
   sequence itself, monotone, parity-free and approaching 0.275 from below using only N ≤ 10, is
   a real finite-size result and a far better F8 than the sign-change plot. Keep the parity
   finding as a second panel: it is an instructive artifact, not a mistake.

So F8 has two panels: the Binder crossings (the result) and the parity-split sign changes (the
artifact that explains why the obvious order parameter fails). Both are cheap — everything above
used N ≤ 10 only.

### G.2 Presentation figures (exact side)

| # | Slide | Figure | Parameters |
|---|---|---|---|
| TE1 | Two species: exact | ρ₁(i), ρ₂(i), hole density vs i | N = 6 and 8; β = 0.275; one panel |
| TE2 | Two species: exact | p(n₁, n₂) as a heat map | N = 6; β = 0.275 |
| TE3 | Two species: comparison | exact P(c) for all 729 states, as CSV | N = 6; β = 0.275 (feeds TC1) |
| TE4 | Two species: driven | ⟨n₁⟩(t), ⟨n₂⟩(t) over one period | N = 6; Δβ = 0.1; τ = 30 (feeds TC2) |

Style, fonts and file format exactly as `EXACT_1SPECIES.md` Part E (`PRES_RC`; PNG at 300 dpi;
lines for exact, dots for KMC; no numbers inside the plot area; no error-bar caps —
uncertainty as light shaded bands).

---

## Output

CSV files in this folder's `data/` subfolder, each beginning with `#` header lines listing N,
all rates, the method, the solver tolerance and the code version. Figures in `figures/`.
Test results in `data/test_report_exact2.md`.

**Git.** `data/` is ignored except for three files, which must be **tracked** because later
stages read them across folder boundaries:
`data/test_report_exact2.md`, the TE3 CSV of all 3^N exact P(c) at N = 6 (feeds TC1 of
`KMC_2SPECIES.md`), and the Part E Floquet reference CSV (feeds TC2).

**Also produced:** a compact copy in `-- Plain Codes/` plus `-- Plain Codes/fig_2species.py`,
mirroring `fig_1species.py`, with byte-identical `.txt` copies in `-- Plain Codes/txt/`. The
teaching version carries the physics explanations inline; the compact version stays clean.
