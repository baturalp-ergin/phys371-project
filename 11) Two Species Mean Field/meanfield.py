"""meanfield.py - stage 11: two-species TASEP, mean field and domain-wall theory. Library and
run driver.

Specification: MEANFIELD_2SPECIES.md ([MF]; closed form B.1, lattice mean field B.2-B.4,
domain-wall theory A.4, run families Part G) and MEANFIELD_FIGURES.md.
Python only, no KMC runs. The exact solvers of folders 5 and 1 are imported read-only by path
(never edited from here). The functions between "BEGIN COPY" and "END COPY" are verbatim copies
of stage-8 code (readers for the KMC data used in later steps; test M45): never edit them here.

  python meanfield.py MS2                 static lattice fixed points (step-1 part of MS2)
  python meanfield.py MS1 MS3 MS4         phase diagram (B.7), beta_sym/beta_osc (B.5), BVP (B.6)
  python meanfield.py PRODUCTS            data/TM2-TM4, VM1 CSVs (needs MS3, MS4 files)
  python meanfield.py MD0 | MD1 | MD2      driven mean field (C.1-C.4): validation, dbeta = 0.1, 0.05
  python meanfield.py DPRODUCTS           data/TM5, TM6 CSVs (needs MD1, MD2 run files)
  python meanfield.py MS2 --workers 1     one process (determinism check)

State vector of the lattice mean field: x = (p_1 ... p_N, m_1 ... m_N), p_i = <tau_i = 1>,
m_i = <tau_i = 2>, holes h_i = 1 - p_i - m_i. Rates: the namedtuple Rates of tasep2_exact
(alpha1 alpha2 beta1 beta2 delta gamma1 gamma2). Time in units of the inverse hop rate.

Run the analysis with the python.org Python 3.12 (project rules section 3).
"""

import importlib.util
import math
import os
import re
import sys
import time
from multiprocessing import Pool

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq, fsolve

PROGRAM = "meanfield.py"
VERSION = "1.2"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
STAGE1 = os.path.join(HERE, "..", "1) One-Species TASEP Exact")
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
STAGE8 = os.path.join(HERE, "..", "8) Two Species Large N")


def load(name, path):
    """Import a validated solver of another stage by path, read-only (as folder 5 does)."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module              # so that its classes (Rates) pickle for the pool
    spec.loader.exec_module(module)
    return module


X2 = load("tasep2_exact", os.path.join(STAGE5, "tasep2_exact.py"))   # v1.1, exact two species
X1 = load("tasep1_exact", os.path.join(STAGE1, "tasep1_exact.py"))   # v1.0, exact one species
Rates = X2.Rates
article_rates = X2.article_rates


def num(x):
    """Number in a file name: 0.275 -> '0.275', 2.0 -> '2'."""
    return f"{x:g}"


# =============================================================================
# A.2 / B.1 -- closed form (N -> infinity), delta = gamma = 1
# =============================================================================

PHASES = ("ld", "hd", "mc")
TOL_FLAG = 1e-12          # equality tolerance of the validity conditions (A.2: a = b is LD and HD)


def J_onespecies(a, b):
    """One-species mean-field current J(a, b)   [A.2].

    LD a(1-a) for a < b, a < 1/2;  HD b(1-b) for b < a, b < 1/2;  MC 1/4 for a, b >= 1/2;
    coexistence a = b < 1/2: a(1-a) (= b(1-b))."""
    if a >= 0.5 and b >= 0.5:
        return 0.25
    if a <= b:
        return a * (1.0 - a)
    return b * (1.0 - b)


def phase_onespecies(a, b):
    """Phase label of J_onespecies: 'mc', 'ld' (incl. the coexistence line a = b) or 'hd'."""
    if a >= 0.5 and b >= 0.5:
        return "mc"
    return "ld" if a <= b else "hd"


def effective_entry(J1, J2, a1, a2, b1, b2):
    """alpha1* = J1/(J1/a1 + J2/b2), alpha2* = J2/(J2/a2 + J1/b1)   [EFGM-L Eq. 3; A.2].

    A species with entry rate 0 has J = 0 and alpha* = 0."""
    a1s = 0.0 if a1 == 0.0 else J1 / (J1 / a1 + J2 / b2)
    a2s = 0.0 if a2 == 0.0 else J2 / (J2 / a2 + J1 / b1)
    return a1s, a2s


def fixed_current(phase, b):
    """Current of a species whose phase fixes it: HD b(1-b), MC 1/4."""
    return b * (1.0 - b) if phase == "hd" else 0.25


def _single_ld(a, J_other, b_other):
    """alpha* of the one LD species when the other current is fixed: root in (0, 1/2] of
    g(s) = s/a + J_other/(b_other (1 - s)) - 1 (from s = J/(J/a + J_other/b_other), J = s(1-s)).
    Returns [] if there is no root (g increases, so at most one)."""
    if a == 0.0:
        return [0.0]
    g = lambda s: s / a + J_other / (b_other * (1.0 - s)) - 1.0
    if g(0.0) >= 0.0 or g(0.5) < 0.0:
        return []
    return [brentq(g, 0.0, 0.5, xtol=1e-17, rtol=8.9e-16, maxiter=500)]


def _ldld_reduced(s1, a1, a2, b1, b2):
    """ld-ld system reduced to s1 = alpha1*: equation 1 gives J2 = b2 (1-s1)(1 - s1/a1), its LD
    root s2 = (1 - sqrt(1 - 4 J2))/2 <= 1/2; returns (G, s2) with G = equation 2 at (s1, s2):
        F1 = s1/a1 + s2(1-s2)/(b2(1-s1)) - 1,   F2 = s2/a2 + s1(1-s1)/(b1(1-s2)) - 1."""
    c = b2 * (1.0 - s1) * (1.0 - s1 / a1)
    disc = 1.0 - 4.0 * c
    s2 = 0.5 * (1.0 - np.sqrt(np.where(disc >= 0, disc, np.nan)))
    G = s2 / a2 + s1 * (1.0 - s1) / (b1 * (1.0 - s2)) - 1.0
    return G, s2


def _ldld_F(v, a1, a2, b1, b2):
    s1, s2 = v
    return [s1 / a1 + s2 * (1 - s2) / (b2 * (1 - s1)) - 1, s2 / a2 + s1 * (1 - s1) / (b1 * (1 - s2)) - 1]


def _ldld_roots(a1, a2, b1, b2, n_grid=20001):
    """All ld-ld solutions (s1, s2), both in (0, 1/2]: sign changes of the reduced G on a fine
    grid plus fsolve from several starts, every root polished by brentq on G   [B.1]."""
    if a1 == 0.0 or a2 == 0.0:                          # one species absent: J = 0, s = 0
        s1 = 0.0 if a1 == 0.0 else min(a1, 1.0)
        s2 = 0.0 if a2 == 0.0 else min(a2, 1.0)
        return [(s1, s2)] if s1 <= 0.5 and s2 <= 0.5 else []
    hi = min(a1, 0.5)
    G = lambda s: float(_ldld_reduced(s, a1, a2, b1, b2)[0])
    s = hi * np.linspace(1e-9, 1.0, n_grid)
    g = _ldld_reduced(s, a1, a2, b1, b2)[0]
    roots = []
    ok = np.isfinite(g[:-1]) & np.isfinite(g[1:])
    for k in np.nonzero(ok & (np.sign(g[:-1]) * np.sign(g[1:]) <= 0) & (g[:-1] != g[1:]))[0]:
        roots.append(brentq(G, s[k], s[k + 1], xtol=1e-17, rtol=8.9e-16, maxiter=500))
    for start in ((0.1, 0.1), (0.3, 0.05), (0.05, 0.3), (0.2, 0.2), (0.45, 0.1), (0.1, 0.45),
                  (0.4, 0.4), (0.02, 0.02)):
        v, info, ier, msg = fsolve(_ldld_F, start, args=(a1, a2, b1, b2), xtol=1e-14,
                                   full_output=True)
        if ier != 1 or not (0.0 < v[0] <= hi) or not (0.0 < v[1] <= 0.5):
            continue
        G0, s2 = _ldld_reduced(v[0], a1, a2, b1, b2)
        if not np.isfinite(G0) or abs(s2 - v[1]) > 1e-6:   # root of the other (s2 > 1/2) branch
            continue
        r0, d = v[0], 1e-7
        while d < 1e-3:                                     # polish: smallest bracket by brentq
            lo, up = max(r0 - d, 1e-12), min(r0 + d, hi)
            glo, gup = G(lo), G(up)
            if np.isfinite(glo) and np.isfinite(gup) and glo * gup <= 0:
                r0 = brentq(G, lo, up, xtol=1e-17, rtol=8.9e-16, maxiter=500)
                break
            d *= 10
        roots.append(r0)
    out = []
    for r0 in sorted(roots):
        if not any(abs(r0 - q) < 1e-7 for q in out):
            out.append(r0)
    pairs = [(r0, float(_ldld_reduced(r0, a1, a2, b1, b2)[1])) for r0 in out]
    if a1 == a2 and b1 == b2:
        # CP-symmetric rates: the symmetric root is s = a b/(a + b) exactly [EFGM 3.12]. Near the
        # pitchfork the reduced G is nearly tangent there and brentq leaves |s1 - s2| ~ 1e-14 or
        # more, so the numerical copy is replaced by the exact root (asymmetric roots are >= 1e-5
        # away for |beta - 1/3| >= 1e-10).
        s_sym = a1 * b1 / (a1 + b1)
        pairs = [q for q in pairs if abs(q[0] - s_sym) >= 1e-7 or abs(q[1] - s_sym) >= 1e-7]
        if s_sym <= 0.5:
            pairs.append((s_sym, s_sym))
        pairs.sort()
    return pairs


def _valid(phase, a_star, b):
    """Validity condition of one species in a phase   [A.2; EFGM 3.13, 3.16]."""
    if phase == "ld":
        return a_star <= b + TOL_FLAG and a_star <= 0.5 + TOL_FLAG
    if phase == "hd":
        return b <= a_star + TOL_FLAG and b <= 0.5 + TOL_FLAG
    return a_star >= 0.5 - TOL_FLAG and b >= 0.5 - TOL_FLAG


def _bulk(phase, a_star, b):
    return a_star if phase == "ld" else (1.0 - b if phase == "hd" else 0.5)


def _branch(ph1, ph2, J1, J2, a1, a2, b1, b2, s=None):
    """Assemble one solution: alpha* from the definition (or the LD root s), flags, residual."""
    f1, f2 = effective_entry(J1, J2, a1, a2, b1, b2)
    a1s = f1 if s is None or s[0] is None else s[0]
    a2s = f2 if s is None or s[1] is None else s[1]
    # back-substitution: the alpha* definitions and each species' phase current
    Jph = [a * (1 - a) if ph == "ld" else fixed_current(ph, b)
           for ph, a, b in ((ph1, a1s, b1), (ph2, a2s, b2))]
    resid = max(abs(a1s - f1), abs(a2s - f2), abs(J1 - Jph[0]), abs(J2 - Jph[1]))
    v1, v2 = _valid(ph1, a1s, b1), _valid(ph2, a2s, b2)
    sym = (a1 == a2 and b1 == b2 and abs(J1 - J2) <= 1e-12 and abs(a1s - a2s) <= 1e-12)
    return {"label": f"{ph1}-{ph2}", "phases": (ph1, ph2), "J1": J1, "J2": J2,
            "a1s": a1s, "a2s": a2s, "rho1": _bulk(ph1, a1s, b1), "rho2": _bulk(ph2, a2s, b2),
            "valid1": v1, "valid2": v2, "valid": v1 and v2 and a1s >= 0 and a2s >= 0,
            "symmetric": sym, "residual": resid,
            "root_cond": _root_cond(ph1, ph2, a1s, a2s, J1, J2, a1, a2, b1, b2)}


def _root_cond(ph1, ph2, a1s, a2s, J1, J2, a1, a2, b1, b2):
    """||J^-1||_2 of the equations that determine the branch's unknown alpha* (sensitivity of the
    root to round-off in the equations; M4): 2 x 2 for ld-ld (central difference of F1, F2),
    1/|g'(s)| for one LD species, 0 when both currents are fixed (no root is solved)."""
    if ph1 == "ld" and ph2 == "ld":
        if a1 == 0.0 or a2 == 0.0:
            return 0.0
        h = 1e-7
        F = lambda v: np.array(_ldld_F(v, a1, a2, b1, b2))
        Jm = np.column_stack([(F([a1s + h, a2s]) - F([a1s - h, a2s])) / (2 * h),
                              (F([a1s, a2s + h]) - F([a1s, a2s - h])) / (2 * h)])
        smin = np.linalg.svd(Jm, compute_uv=False)[-1]   # ||J^-1||_2 = 1/sigma_min (inf if singular)
        return float(np.inf) if smin == 0 else float(1.0 / smin)
    if ph1 == "ld" and a1 != 0.0:             # g(s) = s/a1 + J2/(b2 (1 - s)) - 1
        return float(1.0 / abs(1.0 / a1 + J2 / (b2 * (1.0 - a1s) ** 2)))
    if ph2 == "ld" and a2 != 0.0:
        return float(1.0 / abs(1.0 / a2 + J1 / (b1 * (1.0 - a2s) ** 2)))
    return 0.0


def closed_form(a1, a2, b1, b2):
    """All N -> infinity mean-field solutions for delta = gamma = 1   [B.1].

    One entry per solution of each phase pair (phase of species 1, phase of species 2) in
    {ld, hd, mc}^2 (several for ld-ld: the symmetric root and the asymmetric pair), each with
    J1, J2, alpha1*, alpha2*, bulk densities rho1 (species 1) and rho2 (species 2), validity
    flags per species and the back-substitution residual. LD effective entry rates are the
    LD root alpha* <= 1/2 of J = alpha*(1 - alpha*); a root above 1/2 is not an LD solution.
    HD is not tried for an exit rate b > 1/2 (J = b(1-b) is then not an HD current)."""
    out = []
    with np.errstate(divide="ignore", invalid="ignore"):
        _closed_form_loop(out, a1, a2, b1, b2)
    return out


def _closed_form_loop(out, a1, a2, b1, b2):
    for ph1 in PHASES:
        for ph2 in PHASES:
            if (ph1 == "hd" and b1 > 0.5) or (ph2 == "hd" and b2 > 0.5):
                continue                                # no HD phase for an exit rate above 1/2
            if ph1 != "ld" and ph2 != "ld":            # both currents fixed by the exit rates
                out.append(_branch(ph1, ph2, fixed_current(ph1, b1), fixed_current(ph2, b2),
                                   a1, a2, b1, b2))
            elif ph1 == "ld" and ph2 != "ld":          # 1D: alpha1* from J2 fixed (brentq)
                J2 = fixed_current(ph2, b2)
                for s1 in _single_ld(a1, J2, b2):
                    out.append(_branch(ph1, ph2, s1 * (1 - s1), J2, a1, a2, b1, b2, (s1, None)))
            elif ph2 == "ld" and ph1 != "ld":          # 1D: alpha2* from J1 fixed (brentq)
                J1 = fixed_current(ph1, b1)
                for s2 in _single_ld(a2, J1, b1):
                    out.append(_branch(ph1, ph2, J1, s2 * (1 - s2), a1, a2, b1, b2, (None, s2)))
            else:                                       # 2D ld-ld (fsolve + brentq polish)
                for s1, s2 in _ldld_roots(a1, a2, b1, b2):
                    out.append(_branch(ph1, ph2, s1 * (1 - s1), s2 * (1 - s2), a1, a2, b1, b2,
                                       (s1, s2)))


def pick_branch(sols, which):
    """'sym': the valid symmetric solution; otherwise the first solution with that label."""
    for s in sols:
        if which == "sym" and s["symmetric"] and not s["valid"]:
            continue
        if (which == "sym" and s["symmetric"]) or s["label"] == which:
            return s
    raise ValueError(f"no {which} branch")


# =============================================================================
# A.4 -- domain-wall theory
# =============================================================================

def dwt_velocity(rho_L, rho_R):
    """Drift of a one-species domain wall: V = (J_R - J_L)/(rho_R - rho_L), J = rho(1 - rho)."""
    return (rho_R * (1 - rho_R) - rho_L * (1 - rho_L)) / (rho_R - rho_L)


def dwt_diffusion(rho_L, rho_R):
    """Diffusion constant of the wall: D = (J_L + J_R)/(2 (rho_R - rho_L)), the mean of the wall hop rates
    J_R/drho and J_L/drho ([SH] Part B; [MF] A.4 corrected 2026-12-16, factor 1/2)."""
    return (rho_L * (1 - rho_L) + rho_R * (1 - rho_R)) / (2 * (rho_R - rho_L))


# =============================================================================
# B.2 -- lattice mean field: right-hand side and analytic sparse Jacobian
# =============================================================================

def split(x, N):
    return x[:N], x[N:]


def cp_map(x):
    """S x: exchange species and reverse the lattice, (p_i, m_i) -> (m_{N+1-i}, p_{N+1-i})   [EX2 0.1]."""
    N = x.shape[0] // 2
    return np.concatenate((x[N:][::-1], x[:N][::-1]))


def rhs(x, N, r):
    """dx/dt of the lattice mean field [A.1] and the bond currents.

    J1[k], k = 0..N: species-1 current across bond (k, k+1) (k = 0: entry, k = N: exit).
    J2[k], k = 0..N: species-2 current, leftward across bond (k, k+1) (k = N: entry, 0: exit)."""
    p, m = x[:N], x[N:]
    h = 1.0 - p - m
    J1 = np.empty(N + 1)
    J2 = np.empty(N + 1)
    J1[0] = r.alpha1 * h[0]                                      # 0 -> 1 at site 1
    J1[N] = r.beta1 * p[N - 1]                                   # 1 -> 0 at site N
    J1[1:N] = p[:-1] * (r.gamma1 * h[1:] + r.delta * m[1:])      # 10 -> 01 and 12 -> 21
    J2[N] = r.alpha2 * h[N - 1]                                  # 0 -> 2 at site N
    J2[0] = r.beta2 * m[0]                                       # 2 -> 0 at site 1
    J2[1:N] = m[1:] * (r.gamma2 * h[:-1] + r.delta * p[:-1])     # 02 -> 20 and 12 -> 21
    dx = np.concatenate((J1[:-1] - J1[1:], J2[1:] - J2[:-1]))   # dp_i, dm_i (continuity)
    return dx, J1, J2


def f_rhs(x, N, r):
    return rhs(x, N, r)[0]


def jacobian(x, N, r):
    """Analytic Jacobian d(dx/dt)/dx as CSR: divergence matrices times the sparse derivatives
    of the bond currents (each bulk J depends on 4 variables)   [B.2]."""
    p, m = x[:N], x[N:]
    h = 1.0 - p - m
    k = np.arange(1, N)                    # bulk bonds (k, k+1); left site index k-1, right k
    # dJ1/dx: rows = bonds 0..N, columns = (p_1..p_N, m_1..m_N)
    r1 = [0, 0, N] + [*k, *k, *k]
    c1 = [0, N, N - 1] + [*(k - 1), *k, *(N + k)]
    v1 = ([-r.alpha1, -r.alpha1, r.beta1]
          + [*(r.gamma1 * h[1:] + r.delta * m[1:]),      # d/dp_left
             *(-r.gamma1 * p[:-1]),                       # d/dp_right
             *(p[:-1] * (r.delta - r.gamma1))])           # d/dm_right
    dJ1 = sp.csr_matrix((v1, (r1, c1)), shape=(N + 1, 2 * N))
    # dJ2/dx
    r2 = [0, N, N] + [*k, *k, *k]
    c2 = [N, N - 1, 2 * N - 1] + [*(N + k), *(k - 1), *(N + k - 1)]
    v2 = ([r.beta2, -r.alpha2, -r.alpha2]
          + [*(r.gamma2 * h[:-1] + r.delta * p[:-1]),     # d/dm_right
             *(m[1:] * (r.delta - r.gamma2)),             # d/dp_left
             *(-r.gamma2 * m[1:])])                       # d/dm_left
    dJ2 = sp.csr_matrix((v2, (r2, c2)), shape=(N + 1, 2 * N))
    eye = np.arange(N)
    D1 = sp.csr_matrix((np.r_[np.ones(N), -np.ones(N)], (np.r_[eye, eye], np.r_[eye, eye + 1])),
                       shape=(N, N + 1))                  # dp_i = J1_{i-1} - J1_i
    return sp.vstack((D1 @ dJ1, -D1 @ dJ2)).tocsr()      # dm_i = J2_i - J2_{i-1}


def observables(x, N, r):
    """Particle numbers and exit / entry currents of a mean-field state."""
    dx, J1, J2 = rhs(x, N, r)
    p, m = x[:N], x[N:]
    return {"n1": float(p.sum()), "n2": float(m.sum()), "J1": float(J1[N]), "J2": float(J2[0]),
            "J1_in": float(J1[0]), "J2_in": float(J2[N]), "residual": float(np.max(np.abs(dx)))}


# =============================================================================
# B.3 -- fixed points: Newton, ODE relaxation, symmetric subspace
# =============================================================================

def clip_state(x, N):
    """Project onto 0 <= p, m and p + m <= 1."""
    p, m = np.clip(x[:N], 0.0, 1.0), np.clip(x[N:], 0.0, 1.0)
    s = p + m
    over = s > 1.0
    p[over] /= s[over]
    m[over] /= s[over]
    return np.concatenate((p, m))


def flat_start(N, rho1, rho2):
    """Flat profiles with a closed-form branch's bulk densities (starting guess, B.3)."""
    return np.concatenate((np.full(N, rho1), np.full(N, rho2)))


def newton(x0, N, r, tol=1e-13, max_iter=200):
    """Damped Newton on rhs(x) = 0 with the sparse Jacobian (spsolve): halve the step until the
    residual decreases; clip to the physical simplex; stop at ||rhs||_inf < tol   [B.3 route 1].
    Converges to unstable fixed points as well."""
    x = clip_state(np.array(x0, float), N)
    f = f_rhs(x, N, r)
    res = float(np.max(np.abs(f)))
    it = 0
    while res >= tol and it < max_iter:
        dx = spla.spsolve(jacobian(x, N, r).tocsc(), -f)
        lam = 1.0
        while True:
            xn = clip_state(x + lam * dx, N)
            fn = f_rhs(xn, N, r)
            rn = float(np.max(np.abs(fn)))
            if rn < res or lam < 1e-10:
                break
            lam *= 0.5
        it += 1
        if rn >= res:                        # no decrease even for a tiny step: round-off floor
            break
        x, f, res = xn, fn, rn
    return x, {"iterations": it, "residual": res, "converged": res < tol}


def rk4_step(x, dt, N, r, k1):
    """Classical RK4 step (k1 = rhs(x) given, it is also the residual)   [C.1]."""
    k2 = f_rhs(x + 0.5 * dt * k1, N, r)
    k3 = f_rhs(x + 0.5 * dt * k2, N, r)
    k4 = f_rhs(x + dt * k3, N, r)
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def relax(x0, N, r, dt=0.1, tol=1e-14, t_max=2e6, symmetric=False, window=2000.0):
    """ODE relaxation by RK4 until ||rhs||_inf <= tol (user decision 2026-12-16: 1e-14), or the
    round-off floor: no new minimum below 0.9 x the best residual within a whole window of
    `window` time units   [B.3 routes 2 and 3].

    symmetric=True: project x <- (x + S x)/2 after every step (route 3, symmetric subspace)."""
    x = np.array(x0, float)
    if symmetric:
        x = 0.5 * (x + cp_map(x))
    t, best, win_best, t_win, status = 0.0, np.inf, np.inf, 0.0, "t_max"
    while True:
        k1 = f_rhs(x, N, r)
        res = float(np.max(np.abs(k1)))
        if res <= tol:
            status = "tol"
            break
        best = min(best, res)
        if t - t_win >= window:
            if best > 0.9 * win_best:
                status = "floor"
                break
            win_best, t_win = best, t
        if t >= t_max:
            break
        x = rk4_step(x, dt, N, r, k1)
        if symmetric:
            x = 0.5 * (x + cp_map(x))
        t += dt
    return x, {"time": t, "residual": res, "status": status, "dt": dt, "tol": tol,
               "window": window}


# =============================================================================
# B.4 -- stability
# =============================================================================

def cp_parity(v, tol=1e-8):
    """'odd' if S v = -v, 'even' if S v = v, else 'none' (relative to ||v||)."""
    n = np.linalg.norm(v)
    Sv = cp_map(v)
    if np.linalg.norm(Sv + v) <= tol * n:
        return "odd"
    if np.linalg.norm(Sv - v) <= tol * n:
        return "even"
    return "none"


def stability(x, N, r, dense=None, k=6):
    """Eigenvalues of the Jacobian at a fixed point: dense eig for 2N <= 400, else ARPACK eigs
    (k, 'LR') and shift-invert for the eigenvalue of smallest modulus   [B.4].

    Returns the class (stable: all Re < -1e-10; unstable: some Re > 1e-10; else marginal), the
    leading eigenvalue, its CP parity, the number of unstable modes and lambda_slow (smallest
    |lambda|, for the error estimate ||rhs|| / |lambda_slow|)."""
    Jm = jacobian(x, N, r)
    dense = (2 * N <= 400) if dense is None else dense
    if dense:
        w, V = np.linalg.eig(Jm.toarray())
        slow = w[np.argmin(np.abs(w))]
        lam_slow = float(abs(slow))
    else:
        w, V = spla.eigs(Jm.tocsc(), k=k, which="LR", tol=1e-14, ncv=max(4 * k + 1, 40),
                         maxiter=100000)
        w0 = spla.eigs(Jm.tocsc(), k=1, sigma=0.0, which="LM", tol=1e-14,
                       return_eigenvectors=False)
        slow = w0[np.argmin(np.abs(w0))]
        lam_slow = float(abs(slow))
    order = np.argsort(-w.real)
    w, V = w[order], V[:, order]
    lead = w[0]
    n_unst = int(np.sum(w.real > 1e-10))
    cls = "unstable" if n_unst else ("stable" if lead.real < -1e-10 else "marginal")
    return {"class": cls, "lead": complex(lead), "parity": cp_parity(V[:, 0]),
            "n_unstable": n_unst, "lam_slow": lam_slow, "slow_eig": complex(slow), "eigs": w[:k], "dense": dense}


def eig_condition(A):
    """Dense eigenvalues w and their condition numbers kappa_k = ||y_k|| ||x_k|| / |y_k^H x_k|
    (left / right eigenvectors), plus ||A||_2."""
    import scipy.linalg as sla
    w, VL, VR = sla.eig(A, left=True, right=True)
    kap = (np.linalg.norm(VL, axis=0) * np.linalg.norm(VR, axis=0)
           / np.abs(np.einsum("ij,ij->j", VL.conj(), VR)))
    return w, kap, float(np.linalg.norm(A, 2))


# =============================================================================
# CP symmetrisation of a mean-field state [A.3] and small-N states
# =============================================================================

def cp_average(x, N, r):
    """CP average of a state and its mirror S x (weights 1/2) [A.3]: J, n per species (equal),
    rho1(i) = (p_i + m_{N+1-i})/2. For a symmetric state it changes nothing."""
    o = observables(x, N, r)
    p, m = x[:N], x[N:]
    return {"J": 0.5 * (o["J1"] + o["J2"]), "n": 0.5 * (o["n1"] + o["n2"]),
            "rho1": 0.5 * (p + m[::-1]), "abs_dn": abs(o["n1"] - o["n2"])}


def state(N, b1, b2, branch, alpha=1.0, x0=None):
    """Newton fixed point of the article rates started from a closed-form branch (flat profiles)."""
    r = article_rates(b1, b2, alpha)
    if x0 is None:
        cf = pick_branch(closed_form(alpha, alpha, b1, b2), branch)
        x0 = flat_start(N, cf["rho1"], cf["rho2"])
    x, info = newton(x0, N, r)
    return x, info, r


# =============================================================================
# B.5 -- finite-N instability loci beta_sym(N) (pitchfork) and beta_osc(N) (complex pair)
# =============================================================================

def cp_blocks(A, N):
    """CP-even and CP-odd blocks of a matrix that commutes with S (Jacobian at a symmetric state):
    S pairs index k (p_{k+1}) with 2N-1-k (m_{N-k}); basis (e_k +- e_{2N-1-k})/sqrt 2, k < N.
    Exact block-diagonalisation, so every eigenvalue carries its CP parity without eigenvectors."""
    k = np.arange(N)
    j = 2 * N - 1 - k
    even = 0.5 * (A[np.ix_(k, k)] + A[np.ix_(k, j)] + A[np.ix_(j, k)] + A[np.ix_(j, j)])
    odd = 0.5 * (A[np.ix_(k, k)] - A[np.ix_(k, j)] - A[np.ix_(j, k)] + A[np.ix_(j, j)])
    return even, odd


def symmetric_modes(N, beta, alpha=1.0):
    """Spectrum at the symmetric fixed point, split exactly into CP-even and CP-odd blocks (dense
    eigvals of two N x N blocks, all N <= 400): leading REAL CP-odd eigenvalue (the symmetry-breaking
    pitchfork mode), leading complex pair (max Re among |Im| > 1e-9) with its parity, and max Re
    over all eigenvalues (the prototype's choice)."""
    x, info, r = state(N, beta, beta, "sym", alpha)
    A = jacobian(x, N, r).toarray()
    asym = float(np.max(np.abs(x - cp_map(x))))
    even, odd = cp_blocks(A, N)
    w = {"even": np.linalg.eigvals(even), "odd": np.linalg.eigvals(odd)}
    out = {"N": N, "beta": beta, "newton_res": info["residual"], "asym": asym,
           "commute": float(np.max(np.abs(A[::-1, ::-1] - A)))}   # S A S - A (S = full reversal)
    ro = w["odd"].real[np.abs(w["odd"].imag) <= 1e-9]
    out["real_odd"] = float(ro.max()) if ro.size else np.nan
    allw = np.r_[w["even"], w["odd"]]
    out["max_re"] = float(allw.real.max())
    out["n_unstable"] = int(np.sum(allw.real > 1e-10))
    best = None
    for par in ("even", "odd"):
        c = w[par][np.abs(w[par].imag) > 1e-9]
        if c.size:
            z = c[np.argmax(c.real)]
            if best is None or z.real > best[0].real:
                best = (z, par)
    if best:
        out.update(cplx_re=float(best[0].real), cplx_im=float(abs(best[0].imag)), cplx_parity=best[1])
    else:
        out.update(cplx_re=np.nan, cplx_im=np.nan, cplx_parity="none")
    return out


def _crossings(f, lo=0.05, hi=0.40, step=0.01, xtol=1e-7):
    """All zero crossings of f on [lo, hi]: sign changes on a grid, then brentq (xtol)."""
    grid = np.round(np.arange(lo, hi + step / 2, step), 10)
    v = np.array([f(b) for b in grid])
    out = []
    for k in range(len(grid) - 1):
        if np.isfinite(v[k]) and np.isfinite(v[k + 1]) and v[k] * v[k + 1] < 0:
            out.append((brentq(f, grid[k], grid[k + 1], xtol=xtol), "down" if v[k] > 0 else "up"))
    return out, grid, v


def ms3_task(N):
    """beta_sym(N): zero crossing of the leading real CP-odd eigenvalue; beta_osc(N): of the leading
    complex pair; and, for the comparison with the prototype, of max Re over all eigenvalues."""
    t0 = time.perf_counter()
    res = {"N": N}
    cache = {}

    def modes(b):
        if b not in cache:
            cache[b] = symmetric_modes(N, b)
        return cache[b]
    for key, field in (("sym", "real_odd"), ("osc", "cplx_re"), ("maxre", "max_re")):
        cr, grid, v = _crossings(lambda b: modes(b)[field])
        res[key] = cr
        res[key + "_grid"] = v
    # parity and period of the complex pair at its crossing(s)
    res["osc_info"] = [modes(b) for b, _ in res["osc"]]
    res["max_commute"] = max(m["commute"] for m in cache.values())
    res["n_evals"] = len(cache)
    res["seconds"] = time.perf_counter() - t0
    return res


MS3_NS = [2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 30, 50, 100, 200, 400]


def write_ms3(results):
    path = os.path.join(DATA, "MS3_beta_sym_osc.csv")
    os.makedirs(DATA, exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write(f"# MS3: finite-N mean-field instability loci of the symmetric fixed point, alpha = 1,\n"
                f"#   beta1 = beta2 = beta, delta = gamma = 1; program {PROGRAM} {VERSION}\n"
                f"# beta_sym: zero crossing of the leading REAL CP-odd eigenvalue (pitchfork; user\n"
                f"#   decision 2026-12-16); beta_osc: of the leading complex pair (max Re over |Im| > 1e-9);\n"
                f"#   beta_maxre: of max Re over all eigenvalues (the prototype's definition)\n"
                f"# method: grid beta = 0.05 ... 0.40 step 0.01, brentq xtol 1e-7 in each sign change;\n"
                f"#   symmetric state by Newton (tol 1e-13) from the closed-form flat profile; dense\n"
                f"#   numpy.linalg.eig at every N (also N = 400, 2N = 800: mode parities need all vectors)\n"
                f"# direction: 'down' = unstable below, stable above (eigenvalue + -> - with beta)\n")
        f.write("N,locus,beta,direction,im_at_crossing,period_2pi_over_im,parity,seconds\n")
        for res in results:
            for key in ("sym", "osc", "maxre"):
                if not res[key]:
                    f.write(f"{res['N']},{key},none,,,,,{res['seconds']:.2f}\n")
                for k, (b, d) in enumerate(res[key]):
                    if key == "osc":
                        mi = res["osc_info"][k]
                        f.write(f"{res['N']},{key},{b!r},{d},{mi['cplx_im']!r},"
                                f"{2 * np.pi / mi['cplx_im']!r},{mi['cplx_parity']},{res['seconds']:.2f}\n")
                    else:
                        f.write(f"{res['N']},{key},{b!r},{d},,,{'odd' if key == 'sym' else ''},"
                                f"{res['seconds']:.2f}\n")
    return path


def read_ms3():
    rows = {}
    with open(os.path.join(DATA, "MS3_beta_sym_osc.csv")) as f:
        for line in f:
            if line.startswith("#") or line.startswith("N,"):
                continue
            c = line.rstrip("\n").split(",")
            rows.setdefault((int(c[0]), c[1]), []).append(
                None if c[2] == "none" else {"beta": float(c[2]), "dir": c[3],
                                             "im": float(c[4]) if c[4] else np.nan,
                                             "period": float(c[5]) if c[5] else np.nan, "parity": c[6]})
    return rows


# =============================================================================
# B.6 -- continuum boundary-value problem (delta = gamma = 1)
# =============================================================================

def bvp_species(a_star, b, N, tol=1e-10):
    """One species in the continuum limit: d rho/dx = 2 [rho(1 - rho) - J] on x in [0, N+1],
    rho(0) = alpha* (reservoir site 0), rho(N+1) = 1 - beta (reservoir site N+1); lattice site i
    is x = i. J is an unknown parameter (collocation, scipy solve_bvp)   [B.6; BE Sec. 2.2].
    Returns (J, sol) or (nan, sol) if solve_bvp fails."""
    from scipy.integrate import solve_bvp
    L = N + 1.0
    rL, rR = a_star, 1.0 - b
    ph = phase_onespecies(a_star, b)
    xs = np.unique(np.r_[np.linspace(0, L, 401), np.linspace(0, 20, 81), L - np.linspace(0, 20, 81)])
    if ph == "ld":                           # flat at alpha*, layer at the exit
        k = 2 * abs(1 - 2 * rL) + 0.2
        y = rL + (rR - rL) * np.exp(-k * (L - xs))
    elif ph == "hd":                         # flat at 1 - beta, layer at the entrance
        k = 2 * abs(1 - 2 * rR) + 0.2
        y = rR + (rL - rR) * np.exp(-k * xs)
    else:                                    # MC: from alpha* down to 1/2, then to 1 - beta
        y = 0.5 + (rL - 0.5) * np.exp(-xs / 3.0) + (rR - 0.5) * np.exp(-(L - xs) / 3.0)
    J0 = J_onespecies(a_star, b)
    fun = lambda x, y, p: 2.0 * (y[0] * (1.0 - y[0]) - p[0])[None, :]
    bc = lambda ya, yb, p: np.array([ya[0] - rL, yb[0] - rR])
    sol = solve_bvp(fun, bc, xs, y[None, :], p=[J0], tol=tol, max_nodes=200000)
    return (float(sol.p[0]) if sol.success else np.nan), sol


def bvp_two_species(r, N, J_start, tol=1e-10):
    """Two species, delta = gamma = 1: the bulks decouple; the outer 2D root finding on (J1, J2)
    makes J_k = J_bvp(alpha_k*(J1, J2), beta_k) with alpha* of A.2. Species 2 is solved in its
    own coordinate y = N+1-x (it enters at x = N+1)."""
    def F(J):
        a1s, a2s = effective_entry(J[0], J[1], r.alpha1, r.alpha2, r.beta1, r.beta2)
        return [bvp_species(a1s, r.beta1, N, tol)[0] - J[0], bvp_species(a2s, r.beta2, N, tol)[0] - J[1]]
    J, info, ier, msg = fsolve(F, J_start, xtol=1e-13, full_output=True)
    a1s, a2s = effective_entry(J[0], J[1], r.alpha1, r.alpha2, r.beta1, r.beta2)
    s1, s2 = bvp_species(a1s, r.beta1, N, tol)[1], bvp_species(a2s, r.beta2, N, tol)[1]
    i = np.arange(1, N + 1, dtype=float)
    rho1 = s1.sol(i)[0]
    rho2 = s2.sol(N + 1.0 - i)[0]           # m_i at lattice site i is y = N+1-i
    return {"J1": float(J[0]), "J2": float(J[1]), "a1s": a1s, "a2s": a2s, "rho1": rho1,
            "rho2": rho2, "converged": ier == 1, "residual": float(np.max(np.abs(F(J))))}


MS4_CASES = [(N, b, br) for b, br in ((0.275, "hd-ld"), (0.40, "sym"), (2.0, "sym"))
             for N in (100, 200, 400, 800)]


MS4_DIST = (5, 10, 20, 40)   # M17: max |rho_bvp - rho_lat| over the sites at distance >= d from the nearer end


def ms4_task(case):
    N, b, br = case
    t0 = time.perf_counter()
    x, info, r = state(N, b, b, br)
    o = observables(x, N, r)
    bv = bvp_two_species(r, N, [o["J1"], o["J2"]])
    core = slice(5, N - 5)                   # sites 6 ... N-5
    i = np.arange(1, N + 1)
    dist = np.minimum(i, N + 1 - i)          # distance of site i from the nearer boundary (reservoir at 0, N+1)
    dif = np.maximum(np.abs(bv["rho1"] - x[:N]), np.abs(bv["rho2"] - x[N:]))
    prof_d = {d: float(np.max(dif[dist >= d])) for d in MS4_DIST}
    return {"prof_d": prof_d, "case": case, "J1_lat": o["J1"], "J2_lat": o["J2"], "J1_bvp": bv["J1"], "J2_bvp": bv["J2"],
            "prof_max": float(max(np.max(np.abs(bv["rho1"][core] - x[:N][core])),
                                  np.max(np.abs(bv["rho2"][core] - x[N:][core])))),
            "prof_max_all": float(max(np.max(np.abs(bv["rho1"] - x[:N])), np.max(np.abs(bv["rho2"] - x[N:])))),
            "converged": bv["converged"], "bvp_residual": bv["residual"], "newton_res": info["residual"],
            "seconds": time.perf_counter() - t0}


def write_ms4(results):
    path = os.path.join(DATA, "MS4_bvp_vs_lattice.csv")
    os.makedirs(DATA, exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write(f"# MS4: continuum BVP (B.6) vs lattice Newton, alpha = delta = gamma = 1, beta1 = beta2;\n"
                f"#   program {PROGRAM} {VERSION}; continuum d rho/dx = 2[rho(1-rho) - J] on [0, N+1],\n"
                f"#   rho(0) = alpha*, rho(N+1) = 1 - beta (reservoir sites 0, N+1; site i at x = i), species 2\n"
                f"#   in y = N+1-x; scipy solve_bvp tol 1e-10, outer fsolve on (J1, J2) xtol 1e-13\n"
                f"# prof_max: max |rho_bvp - rho_lattice| over sites 6 ... N-5, both species; prof_max_all: all sites;\n"
                f"# prof_d<d>: the same over the sites at distance >= d from the nearer boundary, distance = min(i, N+1-i)\n")
        f.write("N,beta,branch,J1_lat,J2_lat,J1_bvp,J2_bvp,dJ_max,prof_max,prof_max_all,converged,"
                "bvp_residual,seconds," + ",".join(f"prof_d{d}" for d in MS4_DIST) + "\n")
        for q in results:
            N, b, br = q["case"]
            dJ = max(abs(q["J1_bvp"] - q["J1_lat"]), abs(q["J2_bvp"] - q["J2_lat"]))
            f.write(f"{N},{b},{br},{q['J1_lat']!r},{q['J2_lat']!r},{q['J1_bvp']!r},{q['J2_bvp']!r},{dJ!r},"
                    f"{q['prof_max']!r},{q['prof_max_all']!r},{q['converged']},{q['bvp_residual']!r},"
                    f"{q['seconds']:.2f}," + ",".join(repr(q["prof_d"][d]) for d in MS4_DIST) + "\n")
    return path


# =============================================================================
# B.7 -- mean-field (alpha, beta) phase diagram, symmetric rates (and the AHR h-model, M6)
# =============================================================================

def beta_mc_ld(alpha):
    """MC/LD: alpha* = alpha beta/(alpha + beta) = 1/2 on the symmetric branch -> beta = alpha/(2 alpha - 1)."""
    return alpha / (2 * alpha - 1) if alpha > 0.5 else np.nan


def n_asym_ldld(alpha, beta):
    return sum(1 for s in closed_form(alpha, alpha, beta, beta) if s["label"] == "ld-ld" and not s["symmetric"])


def beta_pitchfork(alpha, grid=None, xtol=1e-10):
    """LD / ld-ld: the largest beta at which asymmetric ld-ld roots exist (bisection on existence,
    [B.7]); nan if none in [0.01, 2]."""
    grid = np.linspace(0.01, 2.0, 400) if grid is None else grid
    has = np.array([n_asym_ldld(alpha, b) > 0 for b in grid])
    if not has.any():
        return np.nan
    k = np.nonzero(has)[0][-1]
    if k == len(grid) - 1:
        return np.nan
    lo, hi = grid[k], grid[k + 1]
    while hi - lo > xtol:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if n_asym_ldld(alpha, mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


def beta_pitchfork_analytic(alpha):
    """Independent check: zero of the antisymmetric eigenvalue of the 2D ld-ld Jacobian at the
    symmetric root s = alpha beta/(alpha + beta): beta(1 - s)/alpha = 1 - 3 s (derived here)."""
    f = lambda b: b * (1 - alpha * b / (alpha + b)) / alpha - (1 - 3 * alpha * b / (alpha + b))
    g = np.linspace(0.005, 2.0, 2000)
    v = np.array([f(b) for b in g])
    k = np.nonzero(v[:-1] * v[1:] < 0)[0]
    return brentq(f, g[k[-1]], g[k[-1] + 1], xtol=1e-14) if k.size else np.nan


def alpha1_star_hdld(a1, a2, b1, b2):
    sols = [s for s in closed_form(a1, a2, b1, b2) if s["label"] == "hd-ld"]
    return sols[0]["a1s"] if sols else np.nan


def beta_hl(alpha):
    """ld-ld / hd-ld: alpha1*(hd-ld branch) = beta (brentq on a grid bracket); nan if none."""
    f = lambda b: alpha1_star_hdld(alpha, alpha, b, b) - b
    g = np.linspace(0.005, 0.5, 200)
    v = np.array([f(b) for b in g])
    ok = np.isfinite(v[:-1]) & np.isfinite(v[1:]) & (v[:-1] * v[1:] < 0)
    k = np.nonzero(ok)[0]
    return brentq(f, g[k[-1]], g[k[-1] + 1], xtol=1e-14) if k.size else np.nan


def valid_set(a1, a2, b1, b2):
    """Set of valid closed-form solutions (ld-ld split into sym / asym): the generic phase label."""
    out = set()
    for s in closed_form(a1, a2, b1, b2):
        if s["valid"]:
            out.add(s["label"] + (":sym" if s["symmetric"] else ""))
    return frozenset(out)


def set_boundaries(alpha, rates, betas, xtol=1e-9):
    """Every beta where valid_set(rates(alpha, beta)) changes (grid, then bisection): the region
    boundaries of a mean-field phase diagram without assuming which phases occur (M5, M6)."""
    S = [valid_set(*rates(alpha, b)) for b in betas]
    out = []
    for k in range(len(betas) - 1):
        if S[k] != S[k + 1]:
            lo, hi, slo = betas[k], betas[k + 1], S[k]
            while hi - lo > xtol:
                mid = 0.5 * (lo + hi)
                if valid_set(*rates(alpha, mid)) == slo:
                    lo = mid
                else:
                    hi = mid
            out.append((0.5 * (lo + hi), tuple(sorted(slo)), tuple(sorted(S[k + 1]))))
    return out


def rates_sym(alpha, beta):
    return alpha, alpha, beta, beta


def rates_ahr(h):
    """[AHR] Eqs. (1.2)-(1.3): negative particles (our species 2) exit at site 1 with beta(1 - h),
    positive (species 1) at site L with beta(1 + h); both enter with alpha."""
    return lambda alpha, beta: (alpha, alpha, beta * (1 + h), beta * (1 - h))


def h_crit(beta, alpha=1.0):
    """[AHR] Sec. 4: spinodal h where the unfavoured hd-ld state (species 1 HD) stops being valid:
    alpha1*(hd-ld) = beta(1 + h)."""
    f = lambda h: alpha1_star_hdld(alpha, alpha, beta * (1 + h), beta * (1 - h)) - beta * (1 + h)
    g = np.linspace(0.0, 0.9, 901)
    v = np.array([f(h) for h in g])
    k = np.nonzero(np.isfinite(v[:-1]) & np.isfinite(v[1:]) & (v[:-1] * v[1:] < 0))[0]
    return brentq(f, g[k[0]], g[k[0] + 1], xtol=1e-14) if k.size else np.nan


AHR_TABLE1 = [(0.25, 0.1865, 0.0005), (0.50, 0.259, 0.001), (0.75, 0.274, 0.001), (1.00, 0.275, 0.001),
              (1.25, 0.269, 0.001), (1.50, 0.264, 0.001), (1.75, 0.258, 0.002), (2.00, 0.253, 0.001)]
# [AHR] Table I: beta_crit(alpha) (exact / Monte Carlo), read from the scanned PDF (page 792)


def ms1_alphas():
    """alpha from 0.05 to 2: 100 geometric points (dense near 0) plus the [AHR] Table I alphas."""
    return np.unique(np.round(np.r_[np.geomspace(0.05, 2.0, 100), [a for a, _, _ in AHR_TABLE1]], 12))


def ms1_task(alpha):
    t0 = time.perf_counter()
    return {"alpha": alpha, "mc_ld": beta_mc_ld(alpha), "pitchfork": beta_pitchfork(alpha),
            "pitchfork_analytic": beta_pitchfork_analytic(alpha), "hl": beta_hl(alpha),
            "sets": set_boundaries(alpha, rates_sym, np.geomspace(0.01, 2.0, 1000)),
            "sets_ahr": set_boundaries(alpha, rates_ahr(0.1), np.geomspace(0.01, 2.0, 1000)),
            "seconds": time.perf_counter() - t0}


def write_ms1(results):
    path = os.path.join(DATA, "TM1_phase_diagram.csv")
    os.makedirs(DATA, exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write(f"# TM1: mean-field (alpha, beta) phase diagram, alpha1 = alpha2 = alpha, beta1 = beta2 = beta,\n"
                f"#   delta = gamma = 1, N -> infinity (closed form B.1); program {PROGRAM} {VERSION}\n"
                f"# mc_ld: alpha beta/(alpha + beta) = 1/2; pitchfork: largest beta with asymmetric ld-ld roots\n"
                f"#   (bisection xtol 1e-10); pitchfork_analytic: beta(1 - s)/alpha = 1 - 3 s, s = alpha beta/(alpha+beta);\n"
                f"#   hl: alpha1*(hd-ld) = beta (brentq xtol 1e-14); nan = none in [0.01, 2]\n"
                f"# set boundaries: every beta where the set of valid closed-form solutions changes (1000-point\n"
                f"#   geometric grid 0.01-2, bisection 1e-9); 'sym' = h = 0, 'ahr_h0.1' = [AHR] Eqs. (1.2)-(1.3), h = 0.1\n")
        f.write("kind,alpha,beta,below,above\n")
        for q in results:
            a = float(q["alpha"])
            for k in ("mc_ld", "pitchfork", "pitchfork_analytic", "hl"):
                f.write(f"{k},{a!r},{float(q[k])!r},,\n")
            for tag, key in (("set_sym", "sets"), ("set_ahr_h0.1", "sets_ahr")):
                for b, lo, hi in q[key]:
                    f.write(f"{tag},{a!r},{float(b)!r},{' '.join(lo)},{' '.join(hi)}\n")
    return path


def read_ms1():
    rows = []
    with open(os.path.join(DATA, "TM1_phase_diagram.csv")) as f:
        for line in f:
            if line.startswith("#") or line.startswith("kind,"):
                continue
            c = line.rstrip("\n").split(",")
            rows.append((c[0], float(c[1]), float(c[2]), c[3], c[4]))
    return rows


# =============================================================================
# Step 2 comparisons: mean field against the exact solver and the KMC (data read in place) [E.3, E.4]
# =============================================================================

STAGE9 = os.path.join(HERE, "..", "9) Two Species Large N Driven")


def stage_files(stage, pattern):
    import glob
    return sorted(glob.glob(os.path.join(stage, "data", pattern)))


def broken_state(N, b1, b2, alpha=1.0, x0=None):
    """Stable species-1-dominant state: RK4 relaxation (to ||rhs|| <= 1e-10) from x0 or from the
    closed-form hd-ld flat profile, then Newton (tol 1e-13). For beta1 = beta2 returns None if the
    flow ends on the CP-symmetric state (no broken state)."""
    r = article_rates(b1, b2, alpha)
    if x0 is None:
        cf = pick_branch(closed_form(alpha, alpha, b1, b2), "hd-ld")
        x0 = flat_start(N, cf["rho1"], cf["rho2"])
    x, ri = relax(x0, N, r, tol=1e-10)
    x, info = newton(x, N, r)
    info["relax"] = ri
    o = observables(x, N, r)
    if b1 == b2 and abs(o["n1"] - o["n2"]) < 1e-8 * N:
        return None, info, r
    return x, info, r


def exact_small(N, b1, b2):
    """Exact stationary state (folder-5 solver, its default B.3 power iteration; the LU route takes
    minutes at N = 10)."""
    return X2.solve(N, article_rates(b1, b2))


def small_n_table(beta=0.275, Ns=range(2, 11)):
    """M19 / TM4(a): exact, MF symmetric, MF broken (species 1 dominant) and CP-symmetrised MF."""
    rows = []
    for N in Ns:
        ex = exact_small(N, beta, beta)
        xs, si, r = state(N, beta, beta, "sym")
        os_ = observables(xs, N, r)
        st = stability(xs, N, r, dense=True)
        xb, bi, _ = broken_state(N, beta, beta, x0=xs + np.r_[np.full(N, 1e-3), np.full(N, -1e-3)])
        row = {"N": N, "J_ex": float(0.5 * (ex["J1"] + ex["J2"])), "n_ex": float(0.5 * (ex["n1"] + ex["n2"])),
               "rho1_ex": np.asarray(ex["rho1"]), "J_sym": 0.5 * (os_["J1"] + os_["J2"]),
               "n_sym": 0.5 * (os_["n1"] + os_["n2"]), "sym_class": st["class"], "sym_res": si["residual"]}
        if xb is None:
            row.update(broken=False, J1=np.nan, J2=np.nan, n1=np.nan, n2=np.nan,
                       J_cp=row["J_sym"], n_cp=row["n_sym"], rho1_cp=0.5 * (xs[:N] + xs[N:][::-1]))
        else:
            ob = observables(xb, N, r)
            cp = cp_average(xb, N, r)
            row.update(broken=True, J1=ob["J1"], J2=ob["J2"], n1=ob["n1"], n2=ob["n2"], J_cp=cp["J"],
                       n_cp=cp["n"], rho1_cp=cp["rho1"], broken_class=stability(xb, N, r, dense=True)["class"],
                       broken_res=bi["residual"])
        rows.append(row)
    return rows


def d2_table(b1=0.175, b2=0.375, Ns=(4, 6, 8)):
    """M20: D.2 rates, species-1-dominant MF state (no symmetrisation: CP is broken explicitly)."""
    rows = []
    for N in Ns:
        ex = exact_small(N, b1, b2)
        x, info, r = broken_state(N, b1, b2)
        o = observables(x, N, r)
        rows.append({"N": N, "J1": o["J1"], "J2": o["J2"], "n1": o["n1"], "n2": o["n2"], "res": info["residual"],
                     "J1_ex": ex["J1"], "J2_ex": ex["J2"], "n1_ex": ex["n1"], "n2_ex": ex["n2"]})
    return rows


def kmc_static(files):
    """Seed-pooled J1, J2 (exit), n1, n2, n1 + n2 and <|n1 - n2|> of tasep2 run files.
    Returns {name: (mean, err_blocks, err_seeds)}; |n1 - n2| from [p_joint] (seed scatter only)."""
    outs = [read_output(f) for f in files]
    w = [hval(o, "T") for o in outs]
    res = {k: tuple(map(float, pooled_scalar(outs, q))) for k, q in (("J1", "J1_exit"), ("J2", "J2_exit"),
                                                  ("n1", "n1_mean"), ("n2", "n2_mean"))}
    ad, sm, js = [], [], []
    for o in outs:
        P, _ = p_matrix(o)
        n1, n2 = np.indices(P.shape)
        ad.append(float(np.sum(np.abs(n1 - n2) * P)) / float(P.sum()))
        sm.append(quantity(o, "n1_mean")[0] + quantity(o, "n2_mean")[0])
        js.append(quantity(o, "J1_exit")[0] + quantity(o, "J2_exit")[0])
    res["abs_dn"] = tuple(map(float, pool(ad, np.zeros(len(ad)), w)))
    res["n_sum"] = tuple(map(float, pool(sm, [quantity(o, "n1_mean")[1] + quantity(o, "n2_mean")[1] for o in outs], w)))
    res["J_sum"] = tuple(map(float, pool(js, [quantity(o, "J1_exit")[1] + quantity(o, "J2_exit")[1] for o in outs], w)))
    res["files"] = [os.path.basename(f) for f in files]
    return res


def err(t):
    """Quoted KMC error: the larger of the block and the seed-scatter estimates (stage 8 rule)."""
    return max(t[1], t[2])


R1_SETS = [(0.265, 0.265), (0.275, 0.275), (0.285, 0.285), (0.265, 0.285)]
DR7_SETS = [(0.175, 0.375), (0.225, 0.325)]


def r1_files(b1, b2):
    tag = f"R1_N200_b{b1}_s8" if b1 == b2 else f"R1_N200_b{b1}_b2{b2}_s8"
    return stage_files(STAGE8, tag + "*.csv")


def dr7_files(b1, b2):
    return stage_files(STAGE9, f"DR7_N200_b{b1}_b2{b2}_s9*.csv")


def static_vs_kmc(N=200):
    """M22, M23 / TM3: MF (broken, raw and CP-symmetrised) against R1 and DR7."""
    rows = []
    for kind, sets, files in (("R1", R1_SETS, r1_files), ("DR7", DR7_SETS, dr7_files)):
        for b1, b2 in sets:
            x, info, r = broken_state(N, b1, b2)
            o = observables(x, N, r)
            cp = cp_average(x, N, r)
            rows.append({"kind": kind, "b1": b1, "b2": b2, "mf": o, "cp": cp, "newton_res": info["residual"],
                         "kmc": kmc_static(files(b1, b2)), "stable": stability(x, N, r, dense=True)["class"]})
    return rows


def beta_scan_N200(N=200):
    """TM3 (a, b): broken branch by continuation in beta from 0.15 (warm-started Newton, stability
    of every point), symmetric branch from the closed form, beta = 0.15 ... 0.40."""
    betas = np.unique(np.round(np.r_[np.arange(0.15, 0.40001, 0.005), np.arange(0.320, 0.3345, 0.0005),
                                     [1 / 3 - 1e-4, 1 / 3 + 1e-4]], 10))
    rows, xb, b_prev = [], None, None
    for b in map(float, betas):
        r = article_rates(b, b)
        xs, si, _ = state(N, b, b, "sym")
        os_ = observables(xs, N, r)
        row = {"beta": b, "J_sym": 0.5 * (os_["J1"] + os_["J2"]), "n_sym": 0.5 * (os_["n1"] + os_["n2"]) / N,
               "sym_class": stability(xs, N, r)["class"], "broken": False}
        if xb is not None or b == betas[0]:
            xb = broken_state(N, b, b)[0] if xb is None else continue_branch(xb, N, b_prev, b)
            if xb is None:                   # hd-ld -> ld-ld: restart from the closed-form ld-ld root
                ll = [q for q in closed_form(1, 1, b, b) if q["label"] == "ld-ld" and not q["symmetric"]
                      and q["valid"] and q["rho1"] > q["rho2"]]
                if ll:
                    xb, info = newton(flat_start(N, ll[0]["rho1"], ll[0]["rho2"]), N, r)
                    row["restart"] = b
            o = observables(xb, N, r) if xb is not None else {"n1": 0.0, "n2": 0.0, "residual": 1.0}
            if xb is not None and abs(o["n1"] - o["n2"]) > 1e-6 * N and o["residual"] < 1e-12:
                row.update(broken=True, J_b=0.5 * (o["J1"] + o["J2"]), dn_b=abs(o["n1"] - o["n2"]) / N,
                           n_b=0.5 * (o["n1"] + o["n2"]) / N, b_class=stability(xb, N, r)["class"])
            else:
                xb = None
        rows.append(row)
        b_prev = b
    return rows


def continue_branch(x, N, b0, b1, tol=1e-12):
    """Natural continuation of a symmetric-rate fixed point from beta = b0 to b1: Newton from x; if it
    fails, the same in 2, 4, ... 1024 equal sub-steps (the species-1 shock crosses the lattice
    quickly near beta_HL); None if every attempt fails."""
    for k in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        y, ok = x.copy(), True
        for b in np.linspace(b0, b1, k + 1)[1:]:
            y, info = newton(y, N, article_rates(float(b), float(b)))
            if info["residual"] > tol:
                ok = False
                break
        if ok:
            return y
    return None


def tl2_plateaus():
    """[L2S] L13 plateaus from the TL2 product header (stage 8, in place)."""
    import re
    path = os.path.join(STAGE8, "data", "TL2_cond_N100_b0.2675.csv")
    with open(path) as f:
        head = "".join(line for line in f if line.startswith("#"))
    m = re.search(r"rho_minus = ([\d.]+) \+- ([\d.]+), rho_plus = ([\d.]+) \+- ([\d.]+)", head)
    return {"rho_minus": (float(m.group(1)), float(m.group(2))),
            "rho_plus": (float(m.group(3)), float(m.group(4))), "path": path}


def leg_distribution(files):
    """Per-seed leg-conditioned P(n1) (n1 > n2, CP-pooled with the mirror leg: (P_+(n) + P_+^T(n))/2,
    normalised on the leg)."""
    out = []
    for f in files:
        P, _ = p_matrix(read_output(f))
        leg = 0.5 * (p_plus(P) + p_plus(P.T))
        out.append(leg / leg.sum())
    return np.array(out)


def dwt_leg_test(beta=0.2675, N=100, window=(45, 60)):
    """M26: ln P(x_s) slope on the leg vs V/D. n1 -> x_s = (rho_+ N - n1)/(rho_+ - rho_-) with the KMC
    plateaus (TL2); the fit window is the [L2S] L13 window n1 = 45 ... 60; error = seed scatter."""
    files = stage_files(STAGE8, f"R2_N{N}_b{beta}_s8*.csv")
    pl = tl2_plateaus()
    rm, rp = pl["rho_minus"][0], pl["rho_plus"][0]
    legs = leg_distribution(files)
    n = np.arange(window[0], window[1] + 1)
    xs = (rp * N - n) / (rp - rm)
    slopes = [np.polyfit(xs, np.log(L[n]), 1)[0] for L in legs]
    cf = pick_branch(closed_form(1, 1, beta, beta), "hd-ld")
    rL, rR = cf["a1s"], 1 - beta
    V, D = dwt_velocity(rL, rR), dwt_diffusion(rL, rR)
    JL, JR = rL * (1 - rL), rR * (1 - rR)
    # DWT slope V/D from the measured KMC plateaus (TL2), error by propagating the plateau errors
    pV = lambda a, b: dwt_velocity(a, b) / dwt_diffusion(a, b)
    (em, ep), h = (pl["rho_minus"][1], pl["rho_plus"][1]), 1e-7
    gm = (pV(rm + h, rp) - pV(rm - h, rp)) / (2 * h)
    gp = (pV(rm, rp + h) - pV(rm, rp - h)) / (2 * h)
    return {"slope": float(np.mean(slopes)), "slope_err": float(np.std(slopes, ddof=1) / math.sqrt(len(slopes))),
            "slopes": slopes, "V": V, "D": D, "ln_JR_JL": math.log(JR / JL),
            "files": [os.path.basename(f) for f in files], "rho_L": rL, "rho_R": rR,
            "kmc_rho": (rm, rp), "V_kmc": dwt_velocity(rm, rp), "D_kmc": dwt_diffusion(rm, rp),
            "slope_kmc_plateaus": pV(rm, rp), "slope_kmc_plateaus_err": math.hypot(gm * em, gp * ep)}


def beta1_line(Ns=(50, 100, 200, 400)):
    """M12: beta = 1 line (alpha = 1): lattice MF J(N), exact (N+1)/(2(2N+1)) ([EFGM]), KMC from VL1."""
    vl1 = read_vl1()
    rows = []
    for N in Ns:
        x, info, r = state(N, 1.0, 1.0, "sym")
        o = observables(x, N, r)
        k1, k2 = vl1[("J", "beta1", N, "J1")], vl1[("J", "beta1", N, "J2")]
        rows.append({"N": N, "J_mf": 0.5 * (o["J1"] + o["J2"]), "J_ex": (N + 1) / (2 * (2 * N + 1)),
                     "J_kmc": 0.5 * (k1["kmc"] + k2["kmc"]),
                     "J_kmc_err": 0.5 * (max(k1["err_blocks"], k1["err_seeds"]) + max(k2["err_blocks"], k2["err_seeds"])),
                     "res": info["residual"]})
    return rows


def read_vl1():
    path = os.path.join(STAGE8, "data", "VL1_kmc_vs_exact_anchors.csv")
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or line.startswith("section,"):
                continue
            c = line.rstrip("\n").split(",")
            out[(c[0], c[1], int(c[2]), c[3])] = {"kmc": float(c[4]), "err_blocks": float(c[5]),
                                                  "err_seeds": float(c[6]), "exact": float(c[7])}
    return out


def m25_table():
    """M25: MF next to exact and KMC for every VL1 row (alpha2 = 0 one-species reduction with
    beta1 = 0.275; beta = 1 line). MF for alpha2 = 0: rates alpha1 = 1, alpha2 = 0, beta1 = beta2 = 0.275."""
    vl1 = read_vl1()
    cache, rows = {}, []
    for (sec, system, N, q), v in vl1.items():
        if (system, N) not in cache:
            if system == "alpha2_0":
                r = Rates(1.0, 0.0, 0.275, 0.275, 1.0, 1.0, 1.0)
                x, info = newton(flat_start(N, 0.725, 0.0), N, r)
            else:
                x, info, r = state(N, 1.0, 1.0, "sym")
            cache[(system, N)] = (x, observables(x, N, r), info["residual"])
        x, o, res = cache[(system, N)]
        mf = o[q] if sec == "J" else float(x[int(q.split()[1]) - 1])
        rows.append({"section": sec, "system": system, "N": N, "quantity": q, "mf": mf, **v, "res": res})
    return rows


def convergence_table(Ns=(10, 20, 50, 100, 200, 400, 800)):
    """VM1 (a): |J_lattice(N) - J_closed form| for hd-ld (0.275), LD (0.40), MC (2)."""
    rows = []
    for b, br in ((0.275, "hd-ld"), (0.40, "sym"), (2.0, "sym")):
        cf = pick_branch(closed_form(1, 1, b, b), br)
        for N in Ns:
            x, info, r = (broken_state(N, b, b)[0], {"residual": 0}, article_rates(b, b)) if br == "hd-ld" \
                else state(N, b, b, br)
            o = observables(x, N, article_rates(b, b))
            rows.append({"beta": b, "branch": br, "N": N, "dJ1": abs(o["J1"] - cf["J1"]),
                         "dJ2": abs(o["J2"] - cf["J2"]), "res": o["residual"]})
    return rows


def efgm_profiles(N=32):
    """M18: lattice MF profiles p, m, h at N = 32, alpha = q = 1 ([EFGM] Figs. 4a, 5a): beta = 0.333
    and 0.1, the species-1-dominant state: Newton from the closed-form ld-ld (0.333) or hd-ld (0.1)
    asymmetric root (flat profiles)."""
    out = {}
    for b, br in ((0.333, "ld-ld"), (0.1, "hd-ld")):
        r = article_rates(b, b)
        cf = [q for q in closed_form(1, 1, b, b) if q["label"] == br and not q["symmetric"] and q["valid"]
              and q["rho1"] > q["rho2"]][0]
        x, info = newton(flat_start(N, cf["rho1"], cf["rho2"]), N, r)
        out[b] = {"p": x[:N], "m": x[N:], "h": 1 - x[:N] - x[N:], "res": info["residual"],
                  "class": stability(x, N, r, dense=True)["class"]}
    return out


def pitchfork_check(alphas):
    return [(a, beta_pitchfork(a), beta_pitchfork_analytic(a)) for a in alphas]


# =============================================================================
# Products (Part I): data/TM2-TM4 and VM1 CSVs, written from the builders above
# =============================================================================

def _hdr(f, lines):
    for s in lines:
        f.write(f"# {s}\n")


def write_products():
    os.makedirs(DATA, exist_ok=True)
    t0 = time.perf_counter()
    # TM2
    pl = tl2_plateaus()
    with open(os.path.join(DATA, "TM2_plateaus.csv"), "w", newline="\n") as f:
        _hdr(f, [f"TM2: plateau densities, alpha = delta = gamma = 1, beta1 = beta2 = beta; {PROGRAM} {VERSION}",
                 "mean field: alpha1* of the closed-form hd-ld branch (A.2) and 1 - beta (N -> infinity)",
                 f"KMC (beta = 0.2675, N = 100): [L2S] L13 plateaus read from {os.path.relpath(pl['path'], HERE)}",
                 f"kmc,0.2675,rho_minus,{pl['rho_minus'][0]},{pl['rho_minus'][1]}",
                 f"kmc,0.2675,rho_plus,{pl['rho_plus'][0]},{pl['rho_plus'][1]}"])
        f.write("beta,alpha1_star,one_minus_beta\n")
        for b in map(float, np.round(np.arange(0.15, 0.33001, 0.0025), 10)):
            s = [q for q in closed_form(1, 1, b, b) if q["label"] == "hd-ld"]
            a = s[0]["a1s"] if s and s[0]["valid"] else np.nan
            f.write(f"{b!r},{a!r},{1 - b!r}\n")
    # TM3
    scan, stat = beta_scan_N200(), static_vs_kmc()
    with open(os.path.join(DATA, "TM3_static_vs_beta.csv"), "w", newline="\n") as f:
        _hdr(f, [f"TM3: static N = 200, alpha = delta = gamma = 1; {PROGRAM} {VERSION}",
                 "[scan] beta1 = beta2 = beta: MF symmetric branch (Newton from the closed form; class from B.4) and",
                 "  the species-1-dominant broken branch (continuation from 0.15, warm-started Newton); J = (J1+J2)/2,",
                 "  n = (n1+n2)/(2N), dn = |n1-n2|/N",
                 "[points] KMC R1 (stage 8) and DR7 (stage 9), seeds pooled (largeN.pool, weights T); err = max(blocks,",
                 "  seed scatter); |n1-n2| from [p_joint], seed scatter only; MF raw = species-1-dominant state,",
                 "  cp = CP average (A.3; identical for the CP-invariant J1+J2, n1+n2, |n1-n2|)",
                 "files: " + " ".join(f for row in stat for f in row["kmc"]["files"])])
        rs = [q["beta"] for q in scan if "restart" in q]
        _hdr(f, [f"broken branch restarted from the closed-form ld-ld root at beta = {rs} (natural continuation of",
                 "  the hd-ld state fails there: the species-1 shock crosses the lattice near beta_HL = 0.32896)"])
        f.write("# [scan]\nbeta,J_sym,n_sym,sym_class,broken,J_b,n_b,dn_b,b_class\n")
        for q in scan:
            f.write(f"{q['beta']!r},{q['J_sym']!r},{q['n_sym']!r},{q['sym_class']},{q['broken']},"
                    + (f"{q['J_b']!r},{q['n_b']!r},{q['dn_b']!r},{q['b_class']}\n" if q["broken"] else ",,,\n"))
        f.write("# [points]\nkind,b1,b2,quantity,mf,mf_cp,kmc,kmc_err_blocks,kmc_err_seeds\n")
        for q in stat:
            o, cp, k = q["mf"], q["cp"], q["kmc"]
            vals = {"J1": (o["J1"], cp["J"]), "J2": (o["J2"], cp["J"]), "n1": (o["n1"], cp["n"]),
                    "n2": (o["n2"], cp["n"]), "J_sum": (o["J1"] + o["J2"], 2 * cp["J"]),
                    "n_sum": (o["n1"] + o["n2"], 2 * cp["n"]), "abs_dn": (abs(o["n1"] - o["n2"]), cp["abs_dn"])}
            for name, (raw, sym) in vals.items():
                f.write(f"{q['kind']},{q['b1']},{q['b2']},{name},{raw!r},{sym!r},{k[name][0]!r},{k[name][1]!r},"
                        f"{k[name][2]!r}\n")
    # TM4
    small, ms3 = small_n_table(), read_ms3()
    te6 = read_te6()
    with open(os.path.join(DATA, "TM4_small_N.csv"), "w", newline="\n") as f:
        _hdr(f, [f"TM4: small N, alpha = delta = gamma = 1; {PROGRAM} {VERSION}",
                 "[small_N] beta = 0.275: exact (tasep2_exact.solve, B.3 power iteration), MF symmetric state, MF broken",
                 "  (species 1 dominant; ODE from the symmetric state + CP-odd tilt 1e-3, Newton), CP-symmetrised (A.3);",
                 "  J per species, n per species",
                 "[locus] MS3 beta_sym(N) (real CP-odd mode) and beta_osc(N) (leading complex pair); TE6 exact Binder",
                 "  crossings (delta = 1) read from 5) .../data/TE6_binder_crossings_vs_delta.csv"])
        f.write("# [small_N]\nN,J_ex,n_ex,J_sym,n_sym,sym_class,broken,J1,J2,n1,n2,J_cp,n_cp\n")
        for q in small:
            f.write(f"{q['N']},{q['J_ex']!r},{q['n_ex']!r},{q['J_sym']!r},{q['n_sym']!r},{q['sym_class']},"
                    f"{q['broken']},{q['J1']!r},{q['J2']!r},{q['n1']!r},{q['n2']!r},{q['J_cp']!r},{q['n_cp']!r}\n")
        f.write("# [locus]\nsource,N,beta\n")
        for N in MS3_NS:
            for key in ("sym", "osc"):
                v = ms3[(N, key)][0]
                f.write(f"mf_{key},{N},{'none' if v is None else repr(v['beta'])}\n")
        for pair, b in te6:
            f.write(f"exact_TE6,{pair},{b!r}\n")
    # VM1
    conv, ms4, b1l, m25 = convergence_table(), read_ms4(), beta1_line(), m25_table()
    with open(os.path.join(DATA, "VM1_static_convergence.csv"), "w", newline="\n") as f:
        _hdr(f, [f"VM1: static numerics, alpha = delta = gamma = 1; {PROGRAM} {VERSION}",
                 "[conv] |J_lattice(N) - J_closed form| per species (hd-ld: species-1-dominant state from the ODE + Newton)",
                 "[bvp] MS4 rows (continuum BVP vs lattice, B.6)",
                 "[beta1] beta = 1 line: MF (Newton), exact (N+1)/(2(2N+1)), KMC R6 = (J1+J2)/2 from VL1 (stage 8),",
                 "  err = mean of max(err_blocks, err_seeds) of J1 and J2",
                 "[m25] every VL1 row with the MF value (alpha2 = 0: alpha1 = 1, beta1 = 0.275, m = 0)"])
        f.write("# [conv]\nbeta,branch,N,dJ1,dJ2,residual\n")
        for q in conv:
            f.write(f"{q['beta']},{q['branch']},{q['N']},{q['dJ1']!r},{q['dJ2']!r},{q['res']!r}\n")
        f.write("# [bvp]\nN,beta,branch,dJ_max,prof_max,prof_max_all\n")
        for q in ms4:
            f.write(f"{q['N']},{q['beta']},{q['branch']},{q['dJ_max']!r},{q['prof_max']!r},{q['prof_max_all']!r}\n")
        f.write("# [beta1]\nN,J_mf,J_exact,J_kmc,J_kmc_err\n")
        for q in b1l:
            f.write(f"{q['N']},{q['J_mf']!r},{q['J_ex']!r},{q['J_kmc']!r},{q['J_kmc_err']!r}\n")
        f.write("# [m25]\nsection,system,N,quantity,mf,exact,kmc,err_blocks,err_seeds\n")
        for q in m25:
            f.write(f"{q['section']},{q['system']},{q['N']},{q['quantity']},{q['mf']!r},{q['exact']!r},{q['kmc']!r},"
                    f"{q['err_blocks']!r},{q['err_seeds']!r}\n")
    return time.perf_counter() - t0


def read_te6():
    out = []
    with open(os.path.join(STAGE5, "data", "TE6_binder_crossings_vs_delta.csv")) as f:
        for line in f:
            if line.startswith("#") or line.startswith("delta,"):
                continue
            d, pair, b = line.strip().split(",")
            if float(d) == 1.0:
                out.append((pair, float(b)))
    return out


def read_ms4():
    rows = []
    with open(os.path.join(DATA, "MS4_bvp_vs_lattice.csv")) as f:
        for line in f:
            if line.startswith("#") or line.startswith("N,"):
                continue
            c = line.rstrip("\n").split(",")
            rows.append({"N": int(c[0]), "beta": float(c[1]), "branch": c[2], "J1_lat": float(c[3]),
                         "J2_lat": float(c[4]), "J1_bvp": float(c[5]), "J2_bvp": float(c[6]), "dJ_max": float(c[7]),
                         "prof_max": float(c[8]), "prof_max_all": float(c[9]), "converged": c[10] == "True",
                         "prof_d": {d: float(v) for d, v in zip(MS4_DIST, c[13:13 + len(MS4_DIST)])}})
    return rows


def read_sections(path):
    """{section: list of row dicts} for the products written above ('# [name]' then a header line)."""
    out, sec, cols = {}, None, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                sec, cols = line[3:line.index("]")], None
                out[sec] = []
            elif line.startswith("#"):
                continue
            elif sec is None and cols is None:
                cols, sec = line.split(","), "main"
                out[sec] = []
            elif cols is None:
                cols = line.split(",")
            else:
                out[sec].append(dict(zip(cols, line.split(","))))
    return out


# =============================================================================
# Family MS2 (step 1 part): lattice fixed points at N = 20 ... 200   [Part G]
# =============================================================================

# (N, beta1, beta2, branch, routes); alpha1 = alpha2 = delta = gamma = 1 (article rates)
MS2_CASES = [
    (200, 0.275, 0.275, "hd-ld", ("newton", "ode")),
    (200, 0.275, 0.275, "sym", ("newton",)),
    (20, 0.275, 0.275, "sym", ("newton", "symproj")),
    (40, 0.275, 0.275, "sym", ("newton", "symproj")),
    (50, 0.275, 0.275, "sym", ("newton", "symproj")),
    (200, 0.40, 0.40, "sym", ("newton", "ode")),
    (200, 2.0, 2.0, "sym", ("newton", "ode")),
    (200, 0.175, 0.375, "hd-ld", ("newton", "ode")),
]


def ms2_path(N, b1, b2, branch):
    return os.path.join(DATA, f"MS2_N{N}_b{num(b1)}_{num(b2)}_{branch}.csv")


def ms2_task(case):
    """One MS2 fixed point: closed-form start, Newton, the second route, stability; writes
    the run file and returns its results."""
    N, b1, b2, branch, routes = case
    r = article_rates(b1, b2)
    t0 = time.perf_counter()
    cf = pick_branch(closed_form(r.alpha1, r.alpha2, b1, b2), branch)
    x0 = flat_start(N, cf["rho1"], cf["rho2"])
    xn, inf_n = newton(x0, N, r)
    st = stability(xn, N, r)
    res = {"case": case, "rates": r, "closed_form": cf, "x_newton": xn, "newton": inf_n,
           "stability": st, "obs": observables(xn, N, r)}
    for route in routes[1:]:
        # window: >= 3 decay times of the slowest mode, so a slow decay is not taken for a floor
        win = max(2000.0, 3.0 / st["lam_slow"])
        xr, inf_r = relax(x0, N, r, symmetric=(route == "symproj"), window=win)
        inf_r["route"] = route
        inf_r["dx_vs_newton"] = float(np.max(np.abs(xr - xn)))
        inf_r["err_estimate"] = inf_r["residual"] / st["lam_slow"]
        res["x_route"], res["route"] = xr, inf_r
    res["seconds"] = time.perf_counter() - t0
    write_ms2(res)
    return res


def write_ms2(res):
    N, b1, b2, branch, routes = res["case"]
    r, cf, st, o = res["rates"], res["closed_form"], res["stability"], res["obs"]
    os.makedirs(DATA, exist_ok=True)
    head = [("program", f"{PROGRAM} version {VERSION}"), ("family", "MS2"), ("N", N)]
    head += [(k, getattr(r, k)) for k in r._fields]
    head += [("branch", branch), ("closed_form_label", cf["label"]),
             ("closed_form_alpha1_star", repr(cf["a1s"])), ("closed_form_alpha2_star", repr(cf["a2s"])),
             ("start", "flat profiles at the closed-form bulk densities"),
             ("start_rho1", repr(cf["rho1"])), ("start_rho2", repr(cf["rho2"])),
             ("routes", " ".join(routes)), ("newton_tol", "1e-13"),
             ("newton_iterations", res["newton"]["iterations"]),
             ("newton_residual_inf", repr(res["newton"]["residual"])),
             ("J1", repr(o["J1"])), ("J2", repr(o["J2"])), ("n1", repr(o["n1"])), ("n2", repr(o["n2"])),
             ("stability", st["class"]), ("leading_eigenvalue", repr(st["lead"])),
             ("leading_mode_cp", st["parity"]), ("n_unstable", st["n_unstable"]),
             ("lambda_slow_abs", repr(st["lam_slow"])),
             ("eigen_solver", "numpy.linalg.eig (dense)" if st["dense"] else "scipy eigs")]
    if "route" in res:
        q = res["route"]
        head += [(f"{q['route']}_{k}", repr(q[k]) if isinstance(q[k], float) else q[k])
                 for k in ("dt", "tol", "window", "time", "residual", "status", "dx_vs_newton",
                           "err_estimate")]
    head += [("seconds", f"{res['seconds']:.2f}"), ("python", sys.version.split()[0]),
             ("numpy", np.__version__)]
    xn = res["x_newton"]
    xr = res.get("x_route", np.full(2 * N, np.nan))
    _, J1, J2 = rhs(xn, N, r)
    with open(ms2_path(N, b1, b2, branch), "w", newline="\n") as f:
        for k, v in head:
            f.write(f"# {k} = {v}\n")
        f.write("# [profile]\ni,p,m,p_route,m_route\n")
        for i in range(N):
            f.write(f"{i + 1},{float(xn[i])!r},{float(xn[N + i])!r},{float(xr[i])!r},{float(xr[N + i])!r}\n")
        f.write("# [bonds]\nk,J1,J2\n")
        for k in range(N + 1):
            f.write(f"{k},{float(J1[k])!r},{float(J2[k])!r}\n")


# =============================================================================
# C.1-C.4 -- time-dependent mean field: square-wave drive, periodic orbits, classification
# =============================================================================

DT_MAX = 0.1              # C.1 (M27 decides; 0.1 passes or the step-3 report says otherwise)
N_PHASE = 100             # phase points t_i = i tau/100, i = 0..99
STROBE_TOL = 1e-9         # C.2 stroboscopic residual ||x(t + tau) - x(t)||_inf
MIN_PERIODS = 3
Q_FOLLOW, MIRROR_TOL, Q_LOCK = 1e-6, 1e-7, 0.02   # C.3: following |Q| < 1e-6 N and mirror < 1e-7; locked |Q|/N > 0.02
KICK = 1e-6               # C.3 IC S: CP-odd perturbation of the symmetric state


def drive_rates(beta0, dbeta, s, alpha=1.0):
    """[YY] Eq. 1: beta1 = beta0 - dbeta s, beta2 = beta0 + dbeta s (s = +1 in the first half-period)."""
    return article_rates(beta0 - dbeta * s, beta0 + dbeta * s, alpha)


def phase_steps(tau, dt_max=DT_MAX):
    """C.1: dt = tau/(100 k), k = ceil(tau/(100 dt_max)): every phase point and both switches are step ends."""
    k = max(1, int(math.ceil(tau / (N_PHASE * dt_max) - 1e-9)))
    return k, tau / (N_PHASE * k)


def rk4_stages(x, dt, N, r):
    """One classical RK4 step; also returns the stage average xbar = (x1 + 2 x2 + 2 x3 + x4)/6, so that
    the RK4 integral of any linear functional L over the step is dt L(xbar) (Q and the boundary currents)."""
    k1 = f_rhs(x, N, r)
    x2 = x + 0.5 * dt * k1
    k2 = f_rhs(x2, N, r)
    x3 = x + 0.5 * dt * k2
    k3 = f_rhs(x3, N, r)
    x4 = x + dt * k3
    k4 = f_rhs(x4, N, r)
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), (x + 2.0 * x2 + 2.0 * x3 + x4) / 6.0


def integrate_period(x0, N, beta0, dbeta, tau, k, keep_states=False, alpha=1.0):
    """RK4 over one period from x0 at t = 0 (switch to s = +1). Returns x(tau), x(tau/2), n1, n2 at the
    100 phase points, the RK4 integrals of x over each half-period (vector), and optionally x(t_i)."""
    dt = tau / (N_PHASE * k)
    half = N_PHASE // 2 * k                               # steps per half-period
    assert abs(half * dt - 0.5 * tau) <= 1e-12 * tau, "C.1: a step straddles the switch"
    x = np.array(x0, float)
    n1 = np.empty(N_PHASE)
    n2 = np.empty(N_PHASE)
    X = np.empty((N_PHASE, 2 * N)) if keep_states else None
    ints = [np.zeros(2 * N), np.zeros(2 * N)]
    x_half = None
    for h, s in enumerate((+1, -1)):
        r = drive_rates(beta0, dbeta, s, alpha)          # rates constant on the whole half-period
        acc = ints[h]
        comp = np.zeros(2 * N)                           # Kahan compensation (user, STOP 4): the running sum of
        for j in range(half):
            i, rem = divmod(h * half + j, k)
            if rem == 0:                                 # phase point t_i (a step boundary)
                n1[i], n2[i] = x[:N].sum(), x[N:].sum()
                if keep_states:
                    X[i] = x
            x, xbar = rk4_stages(x, dt, N, r)
            y = dt * xbar - comp                         # up to 1e5 terms loses ~1e-8 to round-off otherwise
            tsum = acc + y
            comp = (tsum - acc) - y
            acc[:] = tsum
        if h == 0:
            x_half = x.copy()
    return {"x_end": x, "x_half": x_half, "n1": n1, "n2": n2, "ints": ints, "X": X, "k": k, "dt": dt}


def period_integrals(out, N, beta0, dbeta, tau, alpha=1.0):
    """Q = (1/tau) int (n1 - n2) dt and the boundary-current integrals over one period (RK4-exact)."""
    I = out["ints"][0] + out["ints"][1]
    Q = (I[:N].sum() - I[N:].sum()) / tau
    J = {"J1_in": 0.0, "J1_out": 0.0, "J2_in": 0.0, "J2_out": 0.0}
    for h, s in enumerate((+1, -1)):
        r, A = drive_rates(beta0, dbeta, s, alpha), out["ints"][h]
        T = 0.5 * tau
        J["J1_in"] += r.alpha1 * (T - A[0] - A[N])              # alpha1 h_1
        J["J1_out"] += r.beta1 * A[N - 1]                       # beta1 p_N
        J["J2_in"] += r.alpha2 * (T - A[N - 1] - A[2 * N - 1])  # alpha2 h_N
        J["J2_out"] += r.beta2 * A[N]                           # beta2 m_1
    return Q, J


def symmetrised_loop(n1, n2):
    """CP-symmetrised loop (A.3, A.5): the orbit and its mirror S x(t + tau/2) with weights 1/2."""
    sh = N_PHASE // 2
    return 0.5 * (n1 + np.roll(n2, -sh)), 0.5 * (n2 + np.roll(n1, -sh))


def one_lobe(n1s, n2s):
    """One-lobe |A| = (|A1| + |A2|)/2 of the symmetrised loop with tasep2_exact.lobe_areas (project rules 2)."""
    try:
        A1, A2, _ = X2.lobe_areas(n1s, n2s)
    except AssertionError:
        return np.nan, np.nan, np.nan
    return 0.5 * (abs(A1) + abs(A2)), A1, A2


def ic_state(N, beta0, ic, alpha=1.0):
    """C.3 initial conditions. L: the static species-1-dominant state at beta0 (broken_state; the
    symmetric state where no broken state exists). S: symmetric state + CP-odd kick 1e-6 (p + 1e-6, m - 1e-6)."""
    if ic == "L":
        x, _, _ = broken_state(N, beta0, beta0, alpha)
        if x is not None:
            return x, "static species-1-dominant state at beta0"
        x, _, _ = state(N, beta0, beta0, "sym", alpha)
        return x, "symmetric state at beta0 (no broken state at this N)"
    x, _, _ = state(N, beta0, beta0, "sym", alpha)
    kick = np.concatenate((np.full(N, KICK), np.full(N, -KICK)))
    return clip_state(x + kick, N), f"symmetric state at beta0 + CP-odd kick {KICK:g} (p + kick, m - kick)"


def periodic_orbit(x0, N, beta0, dbeta, tau, tol=STROBE_TOL, min_periods=MIN_PERIODS, t_max=None,
                   dt_max=DT_MAX, alpha=1.0):
    """C.2 with the step-3 rule for stalls: iterate whole periods until ||x(t+tau) - x(t)|| < tol
    ("period-tau"); if instead ||x(t+2 tau) - x(t)|| < tol while the one-period residual stays large,
    "period-2"; at T_max = max(50 tau, 2e5) "not converged" if the sequence is still a transient: the residual
    still falls (median of the last tenth of the periods below half that of the tenth before) or n1(0) drifts
    monotonically over the last tenth (slow passage); otherwise "quasi-periodic/irregular".
    Never forces a class: the stroboscopic sequence is returned for inspection."""
    k, dt = phase_steps(tau, dt_max)
    t_max = max(50 * tau, 2e5) if t_max is None else t_max
    max_periods = max(min_periods, int(math.ceil(t_max / tau - 1e-9)))
    x = np.array(x0, float)
    hist = [x]                                           # last three stroboscopic states
    seq = []                                             # (period, res1, res2, n1(0), n2(0))
    last = None
    status = None
    for per in range(1, max_periods + 1):
        out = integrate_period(x, N, beta0, dbeta, tau, k, alpha=alpha)
        xn = out["x_end"]
        r1 = float(np.max(np.abs(xn - x)))
        r2 = float(np.max(np.abs(xn - hist[-2]))) if len(hist) >= 2 else np.nan
        seq.append((per, r1, r2, float(xn[:N].sum()), float(xn[N:].sum())))
        out["x_start"] = x
        last = out
        hist = (hist + [xn])[-3:]
        x = xn
        if per >= min_periods and r1 < tol:
            status = "period-tau"
            break
        if per >= min_periods + 1 and r2 < tol and r1 > 1e3 * tol:
            status = "period-2"
            break
    if status is None:
        r = np.array([s[1] for s in seq])
        m = max(5, len(r) // 10)
        dn = np.diff([s[3] for s in seq[-m - 1:]])
        falling = len(r) >= 2 * m and np.median(r[-m:]) < 0.5 * np.median(r[-2 * m:-m])
        drifting = len(dn) > 0 and (np.all(dn > 0) or np.all(dn < 0))
        if falling or drifting:
            status = "not converged"
        else:
            status = "quasi-periodic/irregular"
    return {"status": status, "periods": len(seq), "time": len(seq) * tau, "res1": seq[-1][1],
            "res2": seq[-1][2], "seq": seq, "last": last, "k": k, "dt": dt, "t_max": t_max}


def classify(orb, N, beta0, dbeta, tau, alpha=1.0):
    """C.3 class of a period-tau orbit from its last period: following / locked / intermediate."""
    last = orb["last"]
    Q, J = period_integrals(last, N, beta0, dbeta, tau, alpha)
    mirror = float(np.max(np.abs(last["x_half"] - cp_map(last["x_start"]))))
    n1s, n2s = symmetrised_loop(last["n1"], last["n2"])
    A, A1, A2 = one_lobe(n1s, n2s)
    if abs(Q) < Q_FOLLOW * N and mirror < MIRROR_TOL:
        last_cls = "following"
    elif abs(Q) / N > Q_LOCK:
        last_cls = "locked"
    else:
        last_cls = "intermediate"
    cls = last_cls if orb["status"] == "period-tau" else "-"
    return {"class": cls, "last_period_class": last_cls, "Q": Q, "mirror": mirror, "A": A, "A1": A1, "A2": A2,
            "amplitude": float(np.max(np.abs(n1s - n2s))), "J": J, "n1s": n1s, "n2s": n2s}


def md_path(fam, N, dbeta, beta0, tau, ic):
    return os.path.join(DATA, f"{fam}_N{N}_db{dbeta:g}_b0{beta0:g}_tau{tau:g}_{ic}.csv")


def md_task(task):
    """One driven task (family, N, dbeta, beta0, tau, IC): periodic orbit, classification, run file.
    The file holds no timing, so it is identical for any number of workers (M48)."""
    fam, N, dbeta, beta0, tau, ic = task
    t0 = time.perf_counter()
    x0, ic_text = ic_state(N, beta0, ic)
    orb = periodic_orbit(x0, N, beta0, dbeta, tau)
    c = classify(orb, N, beta0, dbeta, tau)
    last = orb["last"]
    path = md_path(fam, N, dbeta, beta0, tau, ic)
    os.makedirs(DATA, exist_ok=True)
    pt = orb["status"] == "period-tau"
    summ = [("status", orb["status"]), ("class", c["class"]), ("last_period_class", c["last_period_class"]),
            ("last_period_Q_over_N", c["Q"] / N), ("periods", orb["periods"]),
            ("time_units", orb["time"]), ("res1", orb["res1"]), ("res2", orb["res2"]),
            ("Q", c["Q"] if pt else np.nan), ("Q_over_N", c["Q"] / N if pt else np.nan),
            ("mirror_residual", c["mirror"]), ("A_one_lobe", c["A"] if pt else np.nan),
            ("A1", c["A1"] if pt else np.nan), ("A2", c["A2"] if pt else np.nan),
            ("A_over_N2", c["A"] / N ** 2 if pt else np.nan), ("amplitude", c["amplitude"] if pt else np.nan)]
    summ += [(f"int_{key}", float(v)) for key, v in c["J"].items()]
    summ += [("dn1", float(last["x_end"][:N].sum() - last["x_start"][:N].sum())),
             ("dn2", float(last["x_end"][N:].sum() - last["x_start"][N:].sum()))]
    with open(path, "w", newline="\n") as f:
        f.write(f"# {fam}: driven lattice mean field, {PROGRAM} {VERSION}\n"
                f"# N = {N}; alpha1 = alpha2 = 1, delta = gamma1 = gamma2 = 1; beta0 = {beta0}; dbeta = {dbeta}; "
                f"tau = {tau!r}\n"
                f"# drive: s = +1 for t in [0, tau/2): beta1 = beta0 - dbeta, beta2 = beta0 + dbeta; then reversed\n"
                f"# IC {ic}: {ic_text}\n"
                f"# integrator: RK4, dt = tau/(100 k), k = {orb['k']}, dt = {orb['dt']!r} (dt_max {DT_MAX}); "
                f"switches and phase points are step ends\n"
                f"# periodic orbit (C.2): stroboscopic residual tol {STROBE_TOL:g}, >= {MIN_PERIODS} periods, "
                f"T_max = {orb['t_max']:g}; stalls: period-2 test ||x(t+2tau) - x(t)|| < tol\n"
                f"# classes (C.3): following |Q| < {Q_FOLLOW:g} N and mirror residual < {MIRROR_TOL:g}; locked "
                f"|Q|/N > {Q_LOCK}; Q, areas only for period-tau orbits\n"
                f"# sections: phase = the last period integrated; x0, xhalf = x(0), x(tau/2) of that period; strobe: "
                f"res1 = ||x_k - x_(k-1)||, res2 = ||x_k - x_(k-2)||, n1, n2 at t = 0\n")
        f.write("# [summary]\nkey,value\n")
        for key, v in summ:
            f.write(f"{key},{float(v)!r}\n" if isinstance(v, (float, np.floating)) else f"{key},{v}\n")
        f.write("# [phase]\ni,t,n1,n2,n1_sym,n2_sym\n")
        for i in range(N_PHASE):
            f.write(f"{i},{float(i * tau / N_PHASE)!r},{float(last['n1'][i])!r},{float(last['n2'][i])!r},"
                    f"{float(c['n1s'][i])!r},{float(c['n2s'][i])!r}\n")
        f.write("# [x0]\nsite,p,m\n")
        for i in range(N):
            f.write(f"{i + 1},{float(last['x_start'][i])!r},{float(last['x_start'][N + i])!r}\n")
        f.write("# [xhalf]\nsite,p,m\n")
        for i in range(N):
            f.write(f"{i + 1},{float(last['x_half'][i])!r},{float(last['x_half'][N + i])!r}\n")
        f.write("# [strobe]\nperiod,res1,res2,n1,n2\n")
        for s in orb["seq"]:
            f.write(f"{s[0]},{s[1]!r},{s[2]!r},{s[3]!r},{s[4]!r}\n")
    return {"task": task, "seconds": time.perf_counter() - t0, "status": orb["status"],
            "class": c["class"] if c["class"] != "-" else f"({c['last_period_class']})",
            "periods": orb["periods"], "path": path}


def read_md(path):
    """Run file of md_task: {'summary': {...}, 'phase': array dict, 'x0', 'xhalf', 'strobe'}."""
    secs = read_sections(path)
    summ = {}
    for row in secs["summary"]:
        v = row["value"]
        try:
            summ[row["key"]] = float(v) if row["key"] not in ("status", "class", "last_period_class") else v
        except ValueError:
            summ[row["key"]] = v
    arr = lambda rows: {k: np.array([float(r[k]) for r in rows]) for k in rows[0]} if rows else {}
    out = {"summary": summ, "phase": arr(secs["phase"]), "strobe": arr(secs["strobe"])}
    for s in ("x0", "xhalf"):
        a = arr(secs[s])
        out[s] = np.concatenate((a["p"], a["m"]))
    return out


# ---- M27: RK4 order against DOP853 -------------------------------------------------------------

def dop853_period(x0, N, beta0, dbeta, tau, alpha=1.0):
    """Reference: scipy DOP853 (rtol 1e-12, atol 1e-14) piecewise between the switches; n1, n2 at t_i."""
    from scipy.integrate import solve_ivp
    n1, n2 = np.empty(N_PHASE), np.empty(N_PHASE)
    x = np.array(x0, float)
    half = N_PHASE // 2
    for h, s in enumerate((+1, -1)):
        r = drive_rates(beta0, dbeta, s, alpha)
        te = np.arange(half) * tau / N_PHASE
        sol = solve_ivp(lambda t, y: f_rhs(y, N, r), (0.0, 0.5 * tau), x, method="DOP853", rtol=1e-12,
                        atol=1e-14, t_eval=np.r_[te, 0.5 * tau])
        n1[h * half:(h + 1) * half] = sol.y[:N, :half].sum(axis=0)
        n2[h * half:(h + 1) * half] = sol.y[N:, :half].sum(axis=0)
        x = sol.y[:, -1]
    return n1, n2, x


M27_KS = (3, 5, 10, 20, 40)


def m27_task(N=50, beta0=0.275, dbeta=0.1, tau=100.0):
    """RK4 error vs dt over one period from the static hd-ld state; writes data/MD0_..._rk4order.csv."""
    t0 = time.perf_counter()
    x0, _, _ = broken_state(N, beta0, beta0)
    ref1, ref2, xref = dop853_period(x0, N, beta0, dbeta, tau)
    rows = []
    for k in M27_KS:
        out = integrate_period(x0, N, beta0, dbeta, tau, k)
        rows.append((k, tau / (N_PHASE * k), float(np.max(np.abs(out["n1"] - ref1))),
                     float(np.max(np.abs(out["n2"] - ref2))), float(np.max(np.abs(out["x_end"] - xref)))))
    path = os.path.join(DATA, f"MD0_N{N}_db{dbeta:g}_b0{beta0:g}_tau{tau:g}_rk4order.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# MD0 / M27: RK4 (aligned steps dt = tau/(100 k)) vs scipy DOP853 (rtol 1e-12, atol 1e-14, "
                f"piecewise between switches) over one period from the static hd-ld state; {PROGRAM} {VERSION}\n"
                f"# N = {N}; beta0 = {beta0}; dbeta = {dbeta}; tau = {tau!r}; errors: max over the 100 phase points\n"
                "k,dt,err_n1,err_n2,err_x_end\n")
        for row in rows:
            f.write(",".join(repr(v) if isinstance(v, float) else str(v) for v in row) + "\n")
    return {"task": ("M27",), "seconds": time.perf_counter() - t0, "path": path}


# ---- families --------------------------------------------------------------------------------

B0 = 0.275


def md0_tasks():
    t = [("MD0", 1, 0.1, B0, tau, "L") for tau in (1.0, 10.0, 100.0)]
    t += [("MD0", 6, 0.1, B0, tau, ic) for tau in (10.0, 30.0, 60.0, 120.0) for ic in ("L", "S")]
    t += [("MD0", 50, 0.1, B0, 100.0, "L")]
    t += [("MD0", 200, 0.1, B0, tau, "L") for tau in (0.5, 1.0, 2.0, 1e4, 2e4)]      # M31 limits
    return t


def tau_grid(N, dbeta):
    """Part G grids (tau/N, rounded to 1e-6) plus the [YY] letter and Fig. 7 tau values; extra points for the
    Part F cross-checks: tau/N = 2 (MD1), 20 (MD2)."""
    if dbeta == 0.1:
        g = np.r_[np.arange(0.1, 5.0 - 1e-9, 0.25), np.arange(5.0, 7.0 + 1e-9, 0.1),
                  np.arange(7.5, 12.0 + 1e-9, 0.5), [15, 20, 25, 30, 40, 50], [2.0]]
        extra = [140, 190, 300, 610, 2900]
    else:
        g = np.r_[np.arange(0.25, 25.0 - 1e-9, 1.0), np.arange(25.0, 40.0 + 1e-9, 0.5), [45, 50, 60], [20.0]]
        extra = []
    taus = {round(float(v) * N, 6) for v in g} | {float(v) for v in extra} | {500.0 * j for j in range(1, 11)}
    return sorted(taus)


MD4_N = (50, 100, 300, 400)
MD4_GRID = (1, 2, 3, 4, 5, 5.5, 6, 6.5, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50)
MD8_N = (100, 200, 400)


def md8_grid():
    """MD8 (user, STOP 3): tau/N = 0.3 ... 3.0 in steps of 0.05."""
    return [round(0.3 + 0.05 * j, 6) for j in range(55)]


def md_tasks(fam):
    if fam in ("MD1", "MD2"):
        N, dbeta = 200, {"MD1": 0.1, "MD2": 0.05}[fam]
        return [(fam, N, dbeta, B0, tau, ic) for tau in tau_grid(N, dbeta) for ic in ("L", "S")]
    if fam == "MD4":                                     # N-scan of A(tau/N), IC L (Part G)
        return [(fam, N, 0.1, B0, round(v * N, 6), "L") for N in MD4_N for v in MD4_GRID]
    if fam == "MD8":                                     # low-tau features vs N (user, STOP 3)
        return [(fam, N, 0.1, B0, round(v * N, 6), ic) for N in MD8_N for v in md8_grid() for ic in ("L", "S")]
    raise ValueError(fam)


def md_cost_key(task):
    """Queue order: longest first (near tau_c and large tau), for load balance."""
    fam, N, dbeta, _, tau, _ = task
    tc = {0.1: 5.8, 0.05: 32.5}.get(dbeta, 1e9) * N
    near = abs(tau / tc - 1) < 0.06
    return -(max(50 * tau, 2e5) if near else 5 * tau) * N           # cost per time unit grows with N


def write_runtimes(fam, res, wall, workers):
    """M50 log: data/<fam>_runtimes.csv (wall, CPU per task, workers)."""
    path = os.path.join(DATA, f"{fam}_runtimes.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# {fam} run times; wall {wall:.1f} s with {workers} workers; CPU sum "
                f"{sum(r['seconds'] for r in res):.1f} s; {PROGRAM} {VERSION}\n")
        f.write("task,seconds,status,class,periods\n")
        for r in res:
            f.write(f"{'|'.join(str(v) for v in r['task'])},{r['seconds']:.2f},{r.get('status', '')},"
                    f"{r.get('class', '')},{r.get('periods', '')}\n")
    return path


def done_file(task):
    """--resume: a run file of the current format (has last_period_class) is complete (written at task end)."""
    p = md_path(*task)
    if not os.path.exists(p):
        return False
    with open(p) as f:
        return "last_period_class" in f.read(4000)


def run_driven(fam, workers=None, tasks=None, resume=False):
    t0 = time.perf_counter()
    workers = workers_default() if workers is None else workers
    if tasks is None:
        tasks = md0_tasks() if fam == "MD0" else md_tasks(fam)
    if resume:
        skipped = [t for t in tasks if done_file(t)]
        tasks = [t for t in tasks if not done_file(t)]
        print(f"{fam}: resume, {len(skipped)} tasks already done, {len(tasks)} to run", flush=True)
        if not tasks:
            return [], 0.0
    tasks = sorted(tasks, key=md_cost_key)
    jobs = [(md_task, t) for t in tasks] + ([(m27_task, None)] if fam == "MD0" else [])
    if workers == 1:
        res = [_call(j) for j in jobs]
    else:
        with Pool(min(workers, len(jobs))) as pool:
            res = pool.map(_call, jobs, chunksize=1)
    wall = time.perf_counter() - t0
    if not (resume and skipped):                         # a partial resume must not overwrite the full log
        write_runtimes(fam, res, wall, workers)
    return res, wall


def m29_identity_task(path):
    """One period from the stored x0 of a run file: n(end) - n(start) per species (the M29 identity needs
    x(tau), which the step-3 files do not hold) and the recomputed residual (must equal the stored res1)."""
    d = read_md(path)
    s, x0 = d["summary"], d["x0"]
    N = len(x0) // 2
    hd = open(path).read(1500)
    tau = float(re.search(r"tau = ([^\n]+)", hd).group(1))
    dbeta = float(re.search(r"dbeta = ([^;]+);", hd).group(1))
    beta0 = float(re.search(r"beta0 = ([^;]+);", hd).group(1))
    k, _ = phase_steps(tau)
    o = integrate_period(x0, N, beta0, dbeta, tau, k)
    xe = o["x_end"]
    _, J = period_integrals(o, N, beta0, dbeta, tau)
    return {"path": os.path.basename(path), "N": N, "J": J, "dn1": float(xe[:N].sum() - x0[:N].sum()),
            "dn2": float(xe[N:].sum() - x0[N:].sum()), "res1": float(np.max(np.abs(xe - x0))),
            "res1_stored": float(s["res1"])}


def write_m29_identity(workers=None):
    """data/M29_identity.csv: dn1, dn2 over the stored last period of every MD0-MD2 run file (backfill)."""
    import glob
    files = sorted(f for fam in ("MD0", "MD1", "MD2", "MD3", "MD4", "MD5", "MD8")
                   for f in glob.glob(os.path.join(DATA, f"{fam}_N*_[LS].csv")))
    files.sort(key=lambda f: -os.path.getsize(f))
    workers = workers_default() if workers is None else workers
    with Pool(min(workers, len(files))) as pool:
        res = pool.map(m29_identity_task, files, chunksize=1)
    path = os.path.join(DATA, "M29_identity.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# M29 identity backfill: one period from each run file's x0 (all driven families), boundary-flux "
                f"integrals with Kahan-compensated accumulation (user, STOP 4), {PROGRAM} {VERSION}\n")
        f.write("file,N,dn1,dn2,res1_recomputed,res1_stored,int_J1_in,int_J1_out,int_J2_in,int_J2_out\n")
        for r in res:
            J = r["J"]
            f.write(f"{r['path']},{r['N']},{r['dn1']!r},{r['dn2']!r},{r['res1']!r},{r['res1_stored']!r},"
                    f"{float(J['J1_in'])!r},{float(J['J1_out'])!r},{float(J['J2_in'])!r},{float(J['J2_out'])!r}\n")
    return path


def _call(job):
    fn, arg = job
    return fn(arg) if arg is not None else fn()


# =============================================================================
# Step-3 products: TM5 (area, Q vs tau), TM6 (loops), VM2 (driven validation); comparisons with stage 9
# =============================================================================

def md_rows(fam, N=200):
    """Summary of every run file of a grid family (MD1, MD2, MD4, MD8) at one N: one dict per (tau, IC),
    with the parsed file under 'd'."""
    rows = []
    for t in md_tasks(fam):
        if t[1] != N:
            continue
        p = md_path(*t)
        if os.path.exists(p):
            d = read_md(p)
            rows.append(dict(d["summary"], tau=t[4], tN=t[4] / N, ic=t[5], d=d, N=N, dbeta=t[2]))
    return rows


def same_orbit(dL, dS, N):
    """Distance of two converged orbits, modulo the CP mirror S x(t + tau/2): min of ||xL(0) - xS(0)|| and
    ||xL(0) - S xS(tau/2)||."""
    return min(float(np.max(np.abs(dL["x0"] - dS["x0"]))), float(np.max(np.abs(dL["x0"] - cp_map(dS["xhalf"])))))


def coexistence(rows, tol=1e-6):
    """C.3: taus where IC L and IC S both give period-tau orbits that differ (beyond the mirror)."""
    by = {}
    for r in rows:
        by.setdefault(r["tau"], {})[r["ic"]] = r
    out = []
    for tau, q in sorted(by.items()):
        if len(q) == 2 and all(q[i]["status"] == "period-tau" for i in "LS"):
            dist = same_orbit(q["L"]["d"], q["S"]["d"], q["L"]["N"])
            out.append((tau, dist, q["L"]["class"], q["S"]["class"], dist > tol))
    return out


def tau_c_bracket(rows, ic="L", tentative=False, which="main"):
    """C.4 grid bracket in tau/N among the converged period-tau orbits of one IC (tentative=True also uses the
    last-period class of not-converged points). which = "main": (largest locked tau, first following tau above
    it), the threshold above which every orbit follows; which = "first": (last locked below the first following
    tau, first following tau), the literal C.4 reading, which picks a low-tau following window if one exists.
    Also lists the points in between."""
    q = sorted((r for r in rows if r["ic"] == ic), key=lambda r: r["tau"])
    cls = lambda r: r["class"] if r["status"] == "period-tau" else (r["last_period_class"] if tentative else "-")
    loc = [r["tN"] for r in q if cls(r) == "locked"]
    fol = [r["tN"] for r in q if cls(r) == "following"]
    if which == "main":
        lo = max(loc, default=np.nan)
        above = [t for t in fol if t > lo] if loc else fol
        if not above:
            return None
        hi = min(above)
    else:
        if not fol:
            return None
        hi = min(fol)
        lo = max((t for t in loc if t < hi), default=np.nan)
    between = [(r["tN"], r["status"], r["last_period_class"]) for r in q if lo < r["tN"] < hi]
    return lo, hi, between


PROTO_TOL, PROTO_QLOCK = 1e-7, 0.05      # the Part F prototype's settings (user, STOP 2: dt 0.1, tol 1e-7, |Q|/N > 0.05)


def proto_bracket(rows, ic="L"):
    """M32 like with like (user, STOP 3): our orbits re-read with the prototype's settings: converged if the
    final residual < 1e-7; locked if |Q|/N > 0.05 (Q of the last period), otherwise following. Bracket = (largest
    locked tau/N, first following tau/N above it); points in between are the unconverged ones."""
    q = sorted((r for r in rows if r["ic"] == ic), key=lambda r: r["tau"])
    cls = lambda r: ("-" if r["res1"] >= PROTO_TOL else
                     "locked" if abs(r["last_period_Q_over_N"]) > PROTO_QLOCK else "following")
    loc = [r["tN"] for r in q if cls(r) == "locked"]
    if not loc:
        return None
    lo = max(loc)
    hi = min((r["tN"] for r in q if cls(r) == "following" and r["tN"] > lo), default=np.nan)
    return lo, hi, [(r["tN"], f"res {r['res1']:.1e}") for r in q if lo < r["tN"] < hi]


def q_zero_fit(rows, ic="L", window=4.0):
    """Continuous locking transition (user, STOP 3): fit Q/N = c (tau_c - tau)^g (tau in units of N) by least
    squares to the converged period-tau points with Q/N > 0 within `window` tau/N below the zero; the zero is first
    located by the linear extrapolation of the last two such points. Mean field is deterministic, so the parameter
    errors (covariance scaled by the residual variance) measure the misfit of the power law, not noise.
    Returns tau_c, its error, g, its error, c, the linear zero, the points used and the rms residual."""
    from scipy.optimize import curve_fit
    q = sorted((r for r in rows if r["ic"] == ic and r["status"] == "period-tau" and r["Q_over_N"] > Q_FOLLOW),
               key=lambda r: r["tau"])
    t = np.array([r["tN"] for r in q])
    y = np.array([r["Q_over_N"] for r in q])
    z_lin = t[-1] + y[-1] * (t[-1] - t[-2]) / (y[-2] - y[-1])
    m = t >= z_lin - window
    t, y = t[m], y[m]
    f = lambda x, c, tc, g: c * np.clip(tc - x, 1e-12, None) ** g
    p, cov = curve_fit(f, t, y, p0=(y[0] / (z_lin - t[0]), z_lin, 1.0),
                       bounds=([0, t[-1] + 1e-9, 0.05], [np.inf, t[-1] + 10, 5]))
    e = np.sqrt(np.diag(cov))
    return {"tau_c": p[1], "tau_c_err": e[1], "g": p[2], "g_err": e[2], "c": p[0], "z_lin": z_lin,
            "points": list(zip(t, y)), "rms": float(np.sqrt(np.mean((f(t, *p) - y) ** 2)))}


def td8():
    """Stage-9 TD8 (in place): one-lobe A/N^2 vs tau/N per dbeta, rows with a finite area."""
    path = os.path.join(STAGE9, "data", "TD8_area_N200.csv")
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    a = np.genfromtxt(lines, delimiter=",", names=True)
    out = {}
    for db in (0.1, 0.05):
        m = (a["dbeta"] == db) & np.isfinite(a["A_over_N2"])
        out[db] = {"tN": a["tau_over_N"][m], "A": a["A_over_N2"][m], "err": a["A_over_N2_err"][m]}
    return out, path


def td7():
    path = os.path.join(STAGE9, "data", "TD7_loops_N200.csv")
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    a = np.genfromtxt(lines, delimiter=",", names=True)
    return {float(t): {k: a[k][a["tau"] == t] for k in ("i", "n1", "n1_err", "n2", "n2_err")}
            for t in np.unique(a["tau"])}, path


def d29_onsets():
    """Stage-9 D29 onsets (test_report_driven.md, in place): one-lobe threshold (i) and linear-fit (ii) rules."""
    import re
    path = os.path.join(STAGE9, "data", "test_report_driven.md")
    out = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.startswith("| D29 |"):
                continue
            db = 0.05 if "dbeta = 0.05" in line else 0.1
            thr = re.search(r"\(i\) one lobe ([\d.]+), both lobes ([\d.]+)", line)
            lin = re.search(r"ours one lobe ([\d.]+) \+- ([\d.]+).*?ours both lobes ([\d.]+) \+- ([\d.]+)", line)
            out[db] = {"threshold": float(thr.group(1)), "threshold_both": float(thr.group(2)),
                       "linear": (float(lin.group(1)), float(lin.group(2))),
                       "linear_both": (float(lin.group(3)), float(lin.group(4)))}
    return out, path


def mf_area_curve(rows, ic="L"):
    """tau/N, A/N^2 of the converged period-tau orbits (finite area) of one IC, sorted."""
    q = sorted((r for r in rows if r["ic"] == ic and r["status"] == "period-tau" and np.isfinite(r["A_over_N2"])),
               key=lambda r: r["tau"])
    return np.array([r["tN"] for r in q]), np.array([r["A_over_N2"] for r in q])


def onset_rules(tN, A):
    """The D29 rules applied to a curve: (i) first tau/N with A/N^2 > 0.01; (ii) zero of the straight line
    through the points with 0.002 <= A/N^2 <= 0.01 (rising part, before the first maximum)."""
    first = tN[np.argmax(A > 0.01)] if np.any(A > 0.01) else np.nan
    top = np.argmax(A)
    m = (A >= 0.002) & (A <= 0.01) & (np.arange(len(A)) <= top)
    if m.sum() >= 2:
        a, b = np.polyfit(tN[m], A[m], 1)
        lin = -b / a
    else:
        lin = np.nan
    return first, lin, int(m.sum())


def drift_scale(dbeta, beta0=B0):
    """Naive drift estimate tau/N = 2/V with the quasi-static DWT velocity after a switch (A.4, Part F)."""
    cf = pick_branch(closed_form(1, 1, beta0 + dbeta, beta0 - dbeta), "hd-ld")
    V = (beta0 + dbeta) - cf["a1s"]
    return V, 2.0 / V


def write_driven_products():
    t0 = time.perf_counter()
    kmc, kpath = td8()
    ons, opath = d29_onsets()
    # ---- TM5
    path = os.path.join(DATA, "TM5_area_Q_vs_tau.csv")
    with open(path, "w", newline="\n") as f:
        _hdr(f, [f"TM5: driven lattice mean field, N = 200, beta0 = {B0}, dbeta = 0.1 (MD1) and 0.05 (MD2), ICs L and "
                 f"S; {PROGRAM} {VERSION}",
                 f"RK4 dt = tau/(100 k) <= {DT_MAX}; stroboscopic tol {STROBE_TOL:g}, T_max = max(50 tau, 2e5); classes C.3; "
                 "Q and areas only for period-tau orbits (one-lobe |A| of the CP-symmetrised loop, tasep2_exact.lobe_areas)",
                 f"KMC: {kpath} (in place); onsets: {opath} rows D29 (in place)"])
        f.write("# [mf]\nfamily,dbeta,tau,tau_over_N,ic,status,class,last_period_class,periods,res1,Q_over_N,"
                "A_over_N2,amplitude\n")
        allrows = {}
        for fam in ("MD1", "MD2"):
            rows = md_rows(fam)
            allrows[fam] = rows
            for r in rows:
                f.write(f"{fam},{r['dbeta']},{r['tau']!r},{r['tN']!r},{r['ic']},{r['status']},{r['class']},"
                        f"{r['last_period_class']},{int(r['periods'])},{r['res1']!r},{r['Q_over_N']!r},"
                        f"{r['A_over_N2']!r},{r['amplitude']!r}\n")
        f.write("# [bracket]\nfamily,dbeta,ic,rule,lo,hi,points_between\n")
        for fam, rows in allrows.items():
            for ic in ("L", "S"):
                for which in ("main", "first"):
                    for tent in (False, True):
                        b = tau_c_bracket(rows, ic, tent, which)
                        rule = f"{which}_{'tentative' if tent else 'converged'}"
                        if b is None:
                            f.write(f"{fam},{rows[0]['dbeta']},{ic},{rule},nan,nan,\n")
                            continue
                        lo, hi, btw = b
                        f.write(f"{fam},{rows[0]['dbeta']},{ic},{rule},{lo!r},{hi!r},"
                                + " ".join(f"{t:g}:{s.replace(' ', '_')}:{c}" for t, s, c in btw) + "\n")
        f.write("# [coexistence]\nfamily,tau,distance,class_L,class_S,coexist\n")
        for fam, rows in allrows.items():
            for tau, dist, cL, cS, co in coexistence(rows):
                f.write(f"{fam},{tau!r},{dist!r},{cL},{cS},{co}\n")
        f.write("# [kmc]\ndbeta,tau_over_N,A_over_N2,A_over_N2_err\n")
        for db in (0.1, 0.05):
            for t, a, e in zip(kmc[db]["tN"], kmc[db]["A"], kmc[db]["err"]):
                f.write(f"{db},{float(t)!r},{float(a)!r},{float(e)!r}\n")
        f.write("# [onsets]\ndbeta,kmc_threshold,kmc_threshold_both,kmc_linear,kmc_linear_err,kmc_linear_both,"
                "kmc_linear_both_err,mf_threshold,mf_linear,mf_linear_points,V,two_over_V\n")
        for db, fam in ((0.1, "MD1"), (0.05, "MD2")):
            o = ons[db]
            thr, lin, npt = onset_rules(*mf_area_curve(allrows[fam]))
            V, tv = drift_scale(db)
            f.write(f"{db},{o['threshold']},{o['threshold_both']},{o['linear'][0]},{o['linear'][1]},"
                    f"{o['linear_both'][0]},{o['linear_both'][1]},{float(thr)!r},{float(lin)!r},{npt},{float(V)!r},{float(tv)!r}\n")
    # ---- TM6
    loops, lpath = td7()
    path6 = os.path.join(DATA, "TM6_loops.csv")
    with open(path6, "w", newline="\n") as f:
        _hdr(f, [f"TM6: loops, N = 200, dbeta = 0.1, beta0 = {B0}: MF CP-symmetrised (MD1, IC L) and KMC TD7 "
                 f"({lpath}, in place); {PROGRAM} {VERSION}"])
        f.write("tau,i,mf_n1_sym,mf_n2_sym,mf_status,mf_class,kmc_n1,kmc_n1_err,kmc_n2,kmc_n2_err\n")
        for tau in sorted(loops):
            d = read_md(md_path("MD1", 200, 0.1, B0, tau, "L"))
            k = loops[tau]
            for i in range(N_PHASE):
                f.write(f"{tau:g},{i},{float(d['phase']['n1_sym'][i])!r},{float(d['phase']['n2_sym'][i])!r},"
                        f"{d['summary']['status']},{d['summary']['class']},{float(k['n1'][i])!r},"
                        f"{float(k['n1_err'][i])!r},{float(k['n2'][i])!r},{float(k['n2_err'][i])!r}\n")
    return time.perf_counter() - t0


def exact_floquet_N1(tau, beta0=0.275, dbeta=0.1):
    """Exact N = 1 periodic state: dense expm of the 3 x 3 generators (build_generator(1, r))."""
    from scipy.linalg import expm, eig
    L1 = X2.build_generator(1, drive_rates(beta0, dbeta, +1)).toarray()
    L2 = X2.build_generator(1, drive_rates(beta0, dbeta, -1)).toarray()
    M = expm(L2 * tau / 2) @ expm(L1 * tau / 2)
    w, V = eig(M)
    P0 = V[:, np.argmin(np.abs(w - 1))].real
    P0 /= P0.sum()
    t = np.arange(N_PHASE) * tau / N_PHASE
    P = np.array([expm(L1 * ti) @ P0 if ti < tau / 2 else expm(L2 * (ti - tau / 2)) @ (expm(L1 * tau / 2) @ P0)
                  for ti in t])
    return P[:, 1], P[:, 2]                               # state c = tau_1: 1 = species 1, 2 = species 2


def orbit_N1(x, tau, dt_max):
    """N = 1 orbit iterated far below the C.2 stopping tolerance (residual < 1e-15)."""
    k, _ = phase_steps(tau, dt_max)
    for _ in range(2000):
        out = integrate_period(x, 1, 0.275, 0.1, tau, k)
        done = np.max(np.abs(out["x_end"] - x)) < 1e-15
        x = out["x_end"]
        if done:
            break
    return integrate_period(x, 1, 0.275, 0.1, tau, k)




def write_vm2():
    """VM2 product: RK4 order table (M27), N = 6 MF vs exact over one period (M36), N = 1 MF - exact (M28)."""
    path = os.path.join(DATA, "VM2_driven_validation.csv")
    rk = read_sections(os.path.join(DATA, "MD0_N50_db0.1_b00.275_tau100_rk4order.csv"))["main"]
    with open(path, "w", newline="\n") as f:
        _hdr(f, [f"VM2: driven numerics, beta0 = {B0}, dbeta = 0.1; {PROGRAM} {VERSION}",
                 "[rk4] M27 (from data/MD0_N50_db0.1_b00.275_tau100_rk4order.csv); [n6] N = 6 symmetrised MF <n1>(t_i) "
                 "(MD0, IC L) and exact Floquet <n1>(t_i) (tasep2_exact.floquet); [n1] N = 1 MF - exact (dense expm), "
                 "orbit iterated to a residual < 1e-15, RK4 with dt_max = 0.001 and with the production dt_max = 0.1"])
        f.write("# [rk4]\nk,dt,err_n1,err_n2\n")
        for r in rk:
            f.write(f"{r['k']},{r['dt']},{r['err_n1']},{r['err_n2']}\n")
        f.write("# [n6]\ntau,i,t,mf_n1_sym,exact_n1\n")
        for tau in (30.0, 120.0):
            d = read_md(md_path("MD0", 6, 0.1, B0, tau, "L"))
            ex = X2.floquet(6, B0, 0.1, tau)
            for i in range(N_PHASE):
                f.write(f"{tau:g},{i},{float(i * tau / N_PHASE)!r},{float(d['phase']['n1_sym'][i])!r},"
                        f"{float(ex['n1'][i])!r}\n")
        f.write("# [n1]\ntau,i,t,diff_n1_dt0.001,diff_n2_dt0.001,diff_n1_dt0.1,diff_n2_dt0.1\n")
        for tau in (1.0, 10.0, 100.0):
            d = read_md(md_path("MD0", 1, 0.1, B0, tau, "L"))
            e1, e2 = exact_floquet_N1(tau)
            o2, o1 = orbit_N1(d["x0"], tau, 0.001), orbit_N1(d["x0"], tau, DT_MAX)
            for i in range(N_PHASE):
                f.write(f"{tau:g},{i},{float(i * tau / N_PHASE)!r},{float(o2['n1'][i] - e1[i])!r},"
                        f"{float(o2['n2'][i] - e2[i])!r},{float(o1['n1'][i] - e1[i])!r},{float(o1['n2'][i] - e2[i])!r}\n")
    return path


def read_driven_products():
    return read_sections(os.path.join(DATA, "TM5_area_Q_vs_tau.csv"))


# =============================================================================
# Step 4: MD3 (tau_c bisection), MD5 (beta0 = 0.331), MD6 (domain-wall runs), MD7 (Floquet), M44
# =============================================================================

MD3_N = (50, 100, 200, 300, 400)
MD3_WIDTH = {0.1: 0.005, 0.05: 0.02}             # C.4 final bracket widths in tau/N
MD3_START = {0.1: (5.5, 6.5), 0.05: (33.0, 36.0)}  # first bracket (tau/N) where no grid exists; ends are checked
MD3_QGRID = [31.5 + 0.5 * j for j in range(9)]   # dbeta = 0.05: tau/N 31.5 ... 35.5 for the Q -> 0 fit (user, STOP 3)


def md3_eval(N, dbeta, tN, ic, beta0=B0, fam="MD3"):
    """One bisection point: run (or reuse) the orbit at tau = tN N; side = 'locked' or 'not' (following or
    intermediate); not-converged points use their last-period class and are flagged tentative."""
    tau = round(tN * N, 6)
    task = (fam, N, dbeta, beta0, tau, ic)
    for other in ("MD1", "MD2", "MD4"):                  # reuse a grid orbit of the same (N, dbeta, tau, IC)
        if done_file((other,) + task[1:]):
            task = (other,) + task[1:]
            break
    if not done_file(task):
        md_task(task)
    s = read_md(md_path(*task))["summary"]
    cls = s["class"] if s["status"] == "period-tau" else s["last_period_class"]
    return {"tN": tN, "tau": tau, "status": s["status"], "class": s["class"], "last_class": s["last_period_class"],
            "side": "locked" if cls == "locked" else "not", "tentative": s["status"] != "period-tau",
            "periods": int(s["periods"]), "Q_over_N": s["last_period_Q_over_N"]}


def md3_bisect(job):
    """C.4 bisection on tau/N for one (N, dbeta, IC): lo = locked side, hi = not locked. The start bracket is
    checked at both ends (moved outwards by its width until the sides hold); then halved to MD3_WIDTH."""
    N, dbeta, ic, lo, hi = job
    t0 = time.perf_counter()
    pts = []
    ev = lambda t: pts.append(md3_eval(N, dbeta, round(t, 6), ic)) or pts[-1]
    w = hi - lo
    a = ev(lo)
    while a["side"] != "locked" and lo - w > 0:
        lo -= w
        a = ev(lo)
    b = ev(hi)
    while b["side"] == "locked":
        hi += w
        b = ev(hi)
    while hi - lo > MD3_WIDTH[dbeta] + 1e-12:
        mid = round(0.5 * (lo + hi), 6)
        c = ev(mid)
        if c["side"] == "locked":
            lo, a = mid, c
        else:
            hi, b = mid, c
    path = os.path.join(DATA, f"MD3_bisect_N{N}_db{dbeta:g}_{ic}.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# MD3: C.4 bisection of the locking threshold, N = {N}, dbeta = {dbeta}, beta0 = {B0}, IC {ic}; "
                f"{PROGRAM} {VERSION}\n# sides: locked (class locked; not-converged points by their last-period "
                f"class, flagged tentative) / not locked (following or intermediate); width {MD3_WIDTH[dbeta]}\n")
        f.write(f"# bracket = [{lo!r}, {hi!r}]; periods at the ends {a['periods']}, {b['periods']}; tentative ends "
                f"{a['tentative']}, {b['tentative']}\n")
        f.write("tau_over_N,tau,status,class,last_period_class,side,tentative,periods,last_period_Q_over_N\n")
        for p in pts:
            f.write(f"{p['tN']!r},{p['tau']!r},{p['status']},{p['class']},{p['last_class']},{p['side']},"
                    f"{p['tentative']},{p['periods']},{p['Q_over_N']!r}\n")
    return {"task": ("MD3", N, dbeta, ic), "seconds": time.perf_counter() - t0, "status": "bracket",
            "class": f"[{lo:g}, {hi:g}]", "periods": len(pts), "lo": lo, "hi": hi, "ends": (a, b), "points": pts}


def md3_jobs():
    """One bisection per (N, dbeta) from IC L, and IC S at N = 200. Start brackets: the MD1 / MD2 grid at
    N = 200 (largest locked, first following above it), the MD4 grid for dbeta = 0.1 at the other N, else
    MD3_START (checked)."""
    jobs = []
    for db, fam in ((0.1, "MD1"), (0.05, "MD2")):
        for N in MD3_N:
            for ic in (("L", "S") if N == 200 else ("L",)):
                lo, hi = MD3_START[db]
                if N == 200:
                    b = tau_c_bracket(md_rows(fam), ic)
                    lo, hi = (b[0], b[1]) if b else (lo, hi)
                elif db == 0.1 and N in MD4_N:
                    b = tau_c_bracket(md_rows("MD4", N), "L")
                    lo, hi = (b[0], b[1]) if b else (lo, hi)
                elif db == 0.05:                         # the Q grid (run first) gives the start bracket
                    b = tau_c_bracket(md3_q_rows(N), "L", tentative=True)
                    lo, hi = (b[0], b[1]) if b else (lo, hi)
                jobs.append((N, db, ic, lo, hi))
    return jobs


def md3_qgrid_tasks():
    return [("MD3", N, 0.05, B0, round(v * N, 6), "L") for N in MD3_N for v in MD3_QGRID]


def read_md3(N, dbeta, ic="L"):
    path = os.path.join(DATA, f"MD3_bisect_N{N}_db{dbeta:g}_{ic}.csv")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        head = [ln for ln in f if ln.startswith("#")]
    m = re.search(r"bracket = \[([^,]+), ([^\]]+)\]; periods at the ends (\d+), (\d+); tentative ends (\w+), (\w+)",
                  "".join(head))
    rows = read_sections(path).get("main", [])
    return {"lo": float(m.group(1)), "hi": float(m.group(2)), "periods": (int(m.group(3)), int(m.group(4))),
            "tentative": (m.group(5) == "True", m.group(6) == "True"), "points": rows}


def md3_q_rows(N):
    """Rows (as md_rows) of the dbeta = 0.05 Q grid and every MD3 point at that N (for the Q -> 0 fit)."""
    import glob
    rows = []
    for p in glob.glob(os.path.join(DATA, f"MD3_N{N}_db0.05_b0{B0:g}_tau*_L.csv")):
        d = read_md(p)
        tau = float(re.search(r"_tau([^_]+)_L\.csv$", p).group(1))
        rows.append(dict(d["summary"], tau=tau, tN=tau / N, ic="L", d=d, N=N, dbeta=0.05))
    return sorted(rows, key=lambda r: r["tau"])


# --- MD5: matched working point beta0 = 0.331 --------------------------------------------------------------

B0_MATCHED = 0.331
MD5_COARSE = (0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 80)


def md5_coarse_tasks():
    return [("MD5", 200, db, B0_MATCHED, round(v * 200, 6), "L") for db in (0.1, 0.05) for v in MD5_COARSE]


def md5_fine_grid(dbeta):
    """30 tau/N points spanning the coarse bracket (IC L): from 0.6 lo to 1.4 hi, equally spaced."""
    q = []
    for v in MD5_COARSE:
        p = md_path("MD5", 200, dbeta, B0_MATCHED, round(v * 200, 6), "L")
        if os.path.exists(p):
            s = read_md(p)["summary"]
            q.append(dict(s, tN=v, ic="L", tau=v * 200))
    b = tau_c_bracket(q, "L", tentative=True)
    if b is None:
        return []
    lo, hi = 0.6 * b[0], 1.4 * b[1]
    return [round(lo + (hi - lo) * j / 29, 4) for j in range(30)]


def md5_tasks():
    return [("MD5", 200, db, B0_MATCHED, round(v * 200, 6), ic) for db in (0.1, 0.05)
            for v in sorted(set(md5_fine_grid(db)) | set(MD5_COARSE)) for ic in ("L", "S")]


def md5_rows(dbeta):
    import glob
    rows = []
    for p in glob.glob(os.path.join(DATA, f"MD5_N200_db{dbeta:g}_b0{B0_MATCHED:g}_tau*_[LS].csv")):
        m = re.search(r"_tau([^_]+)_([LS])\.csv$", p)
        d = read_md(p)
        tau = float(m.group(1))
        rows.append(dict(d["summary"], tau=tau, tN=tau / 200, ic=m.group(2), d=d, N=200, dbeta=dbeta))
    return sorted(rows, key=lambda r: (r["tau"], r["ic"]))


# --- MD6: domain-wall runs (C.6, C.7), M41-M43 --------------------------------------------------------------

def front_position(p, lo=6):
    """C.6: x_f = argmax over the bulk (sites lo ... N - 5) of g_i = p_(i+1) - p_i, refined by the parabola
    through g_(k-1), g_k, g_(k+1); returns (x_f in site units, g_k); x_f = nan if g_k <= 0.05 (no front).
    The gradient g_i sits between sites i and i + 1, i.e. at i + 1/2 (sites counted from 1)."""
    N = len(p)
    g = np.diff(p)                                   # g[j] = p_(j+2) - p_(j+1) (0-based p)
    j0, j1 = lo - 1, N - 5 - 1                       # bulk sites lo ... N - 5
    k = j0 + int(np.argmax(g[j0:j1]))
    if g[k] <= 0.05:
        return np.nan, float(g[k])
    a, b, c = g[k - 1], g[k], g[k + 1]
    den = a - 2 * b + c
    d = 0.5 * (a - c) / den if den != 0 else 0.0
    return k + 1.5 + d, float(b)


def run_constant(x0, N, r, t_end, every=2.0, dt=0.1):
    """RK4 at constant rates; states sampled every `every` time units (a multiple of dt)."""
    n = int(round(every / dt))
    x = np.array(x0, float)
    ts, xs = [0.0], [x.copy()]
    for j in range(1, int(round(t_end / every)) + 1):
        for _ in range(n):
            x, _ = rk4_stages(x, dt, N, r)
        ts.append(j * every)
        xs.append(x.copy())
    return np.array(ts), np.array(xs)


def front_speed(ts, xf, N, margin=20, t_skip=0.0):
    """Least-squares slope of x_f(t) (Ch. 4) over the window where the front is >= margin sites from both ends
    and t >= t_skip; returns slope, its standard error and the window."""
    m = np.isfinite(xf) & (xf >= margin) & (xf <= N - margin) & (ts >= t_skip)
    t, x = ts[m], xf[m]
    (a, b), cov = np.polyfit(t, x, 1, cov=True)
    return float(a), float(math.sqrt(cov[0, 0])), (float(t[0]), float(t[-1])), (float(x[0]), float(x[-1]))


M41_CASES = ((0.2, 0.3), (0.3, 0.2))


def m41_task(case):
    """One-species shock (alpha2 = 0, m = 0), N = 600, step at site 300: rho = alpha left, 1 - beta right."""
    a, b = case
    N = 600
    r = Rates(a, 0.0, b, 1.0, 1.0, 1.0, 1.0)
    p = np.where(np.arange(1, N + 1) <= 300, a, 1.0 - b)
    x0 = np.concatenate((p, np.zeros(N)))
    V = b - a
    t_end = 0.85 * 280 / abs(V) + 400
    ts, xs = run_constant(x0, N, r, t_end)
    xf = np.array([front_position(x[:N])[0] for x in xs])
    return {"case": case, "N": N, "V": V, "t": ts, "xf": xf}


def m42_task(dbeta):
    """Two species, N = 200: the static species-1-dominant state of the first-half rates, then the switch to
    the second-half rates; species-1 front x_f(t) every 2 time units."""
    N = 200
    x0, _, _ = broken_state(N, B0 - dbeta, B0 + dbeta)
    r = drive_rates(B0, dbeta, -1)
    V = drift_scale(dbeta)[0]
    t_end = 1.15 * N / V
    ts, xs = run_constant(x0, N, r, t_end)
    xf = np.array([front_position(x[:N])[0] for x in xs])
    n1 = xs[:, :N].sum(axis=1)
    return {"dbeta": dbeta, "N": N, "V": V, "t": ts, "xf": xf, "n1": n1}


def front_run(x0, N, r, t_max, every=2.0, dt=0.1, margin=20):
    """RK4 at constant rates from x0, species-1 front tracked every 2 time units; stops once the front has
    passed N - margin (or at t_max)."""
    n = int(round(every / dt))
    x = np.array(x0, float)
    ts, xf = [0.0], [front_position(x[:N])[0]]
    for j in range(1, int(round(t_max / every)) + 1):
        for _ in range(n):
            x, _ = rk4_stages(x, dt, N, r)
        ts.append(j * every)
        xf.append(front_position(x[:N])[0])
        if np.isfinite(xf[-1]) and xf[-1] > N - margin + 2:
            break
    return np.array(ts), np.array(xf)


def local_speeds(ts, xf, N, width=100.0, margin=20):
    """Front speed against the time since the switch: least-squares slope over consecutive windows of `width`
    time units, inside the bulk window (front >= margin sites from both ends)."""
    m = np.isfinite(xf) & (xf >= margin) & (xf <= N - margin)
    if m.sum() < 5:
        return []
    t, x = ts[m], xf[m]
    out = []
    a = t[0]
    while a + width <= t[-1] + 1e-9:
        w = (t >= a) & (t <= a + width)
        if w.sum() >= 5:
            out.append((float(a + width / 2), float(np.polyfit(t[w], x[w], 1)[0]), float(np.mean(x[w]))))
        a += width
    return out


M43B_STARTS = ("static", "tau2000", "tau5000")


def m43b_task(job):
    """M43 (user, STOP 3+): species-1 front after a switch to the second-half rates, from three prior states:
    the static first-half state (tau -> infinity; N = 200 and N = 1000) and the end of the first half-period of
    the converged IC L orbit at tau = 2000 and 5000 (x(tau/2) of the run file, N = 200)."""
    dbeta, start, N = job
    if start == "static":
        x0, _, _ = broken_state(N, B0 - dbeta, B0 + dbeta)
        cls = "static"
    else:
        tau = float(start[3:])
        d = read_md(md_path({0.1: "MD1", 0.05: "MD2"}[dbeta], N, dbeta, B0, tau, "L"))
        x0, cls = np.array(d["xhalf"], float), d["summary"]["class"]
    r = drive_rates(B0, dbeta, -1)
    V = drift_scale(dbeta)[0]
    ts, xf = front_run(x0, N, r, t_max=3.0 * N / V)
    return {"job": job, "class": cls, "V": V, "t": ts, "xf": xf, "N": N,
            "n1_start": float(x0[:N].sum()), "n2_start": float(x0[N:].sum())}


def m43b_jobs():
    return ([(db, s, 200) for db in (0.1, 0.05) for s in M43B_STARTS] + [(db, "static", 1000) for db in (0.1, 0.05)])


def write_m43b(workers=None):
    """data/M43_prior_state.csv: front speed vs prior state and vs the time since the switch."""
    t0 = time.perf_counter()
    workers = workers_default() if workers is None else workers
    jobs = m43b_jobs()
    with Pool(min(workers, len(jobs))) as pool:
        res = pool.map(m43b_task, jobs, chunksize=1)
        orb = pool.map(m43_orbit_task, [(db, tau) for db in (0.1, 0.05) for tau in M43_TAUS], chunksize=1)
    tl = tl2_plateaus()
    path = os.path.join(DATA, "M43_prior_state.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# M43 (user, STOP 3+): species-1 front after the switch to the second-half rates (beta1 = beta0 + "
                f"dbeta), C.6 tracker every 2 time units; prior state: static first-half state (tau -> infinity) or "
                f"x(tau/2) of the converged IC L orbit (tau = 2000, 5000); {PROGRAM} {VERSION}\n")
        f.write("# [summary]\ndbeta,start,N,prior_class,n1_start,n2_start,V,first_front_t,speed,speed_err,t_lo,t_hi,"
                "speed_first_half,speed_second_half\n")
        for r in res:
            db, s, N = r["job"]
            ok = np.isfinite(r["xf"])
            first = float(r["t"][ok][0]) if ok.any() else np.nan
            try:
                v, e, (t1, t2), _ = front_speed(r["t"], r["xf"], N)
                m = np.isfinite(r["xf"]) & (r["xf"] >= 20) & (r["xf"] <= N - 20)
                h = 0.5 * (t1 + t2)
                s1 = float(np.polyfit(r["t"][m & (r["t"] <= h)], r["xf"][m & (r["t"] <= h)], 1)[0])
                s2 = float(np.polyfit(r["t"][m & (r["t"] > h)], r["xf"][m & (r["t"] > h)], 1)[0])
            except (TypeError, ValueError, IndexError, np.linalg.LinAlgError):
                v = e = t1 = t2 = s1 = s2 = np.nan
            f.write(f"{db!r},{s},{N},{r['class']},{r['n1_start']!r},{r['n2_start']!r},{float(r['V'])!r},{first!r},"
                    f"{float(v)!r},{float(e)!r},{float(t1)!r},{float(t2)!r},{s1!r},{s2!r}\n")
        f.write("# [local]\ndbeta,start,N,t_center,speed,x_mean\n")
        for r in res:
            db, s, N = r["job"]
            for tc, v, xm in local_speeds(r["t"], r["xf"], N):
                f.write(f"{db!r},{s},{N},{tc!r},{v!r},{xm!r}\n")
        f.write("# [orbit]\ndbeta,tau,class,half,t_since_switch,front_speed,rh_speed,d30_speed,x_mean\n")
        for o in orb:
            db, tau = o["job"]
            for half, ts_, vf, rh, vd, xm in orbit_window_speeds(o["rows"], tau, tl["rho_minus"][0], tl["rho_plus"][0]):
                f.write(f"{db!r},{tau!r},{o['class']},{half},{ts_!r},{vf!r},{rh!r},{vd!r},{xm!r}\n")
        f.write("# [track]\ndbeta,start,N,t,x_f\n")
        for r in res:
            db, s, N = r["job"]
            for t, x in zip(r["t"], r["xf"]):
                f.write(f"{db!r},{s},{N},{float(t)!r},{float(x)!r}\n")
    return time.perf_counter() - t0


def m43_orbit_task(job):
    """M43 (user, STOP 3+): inside one period of the converged IC L orbit (N = 200): species-1 front x_f(t), the
    species-1 densities 10-30 sites left and right of it, and n1(t), every 2 time units."""
    dbeta, tau = job
    N = 200
    d = read_md(md_path({0.1: "MD1", 0.05: "MD2"}[dbeta], N, dbeta, B0, tau, "L"))
    k, dt = phase_steps(tau)
    n = int(round(2.0 / dt))
    x = np.array(d["x0"], float)
    steps = int(round(tau / dt))
    rows = []
    for j in range(steps + 1):
        if j % n == 0:
            p = x[:N]
            xf = front_position(p)[0]
            if np.isfinite(xf) and 35 <= xf <= N - 35:
                i = int(xf)
                rl, rr = float(p[i - 30:i - 10].mean()), float(p[i + 10:i + 30].mean())
            else:
                rl = rr = np.nan
            rows.append((j * dt, float(xf), rl, rr, float(p.sum())))
        if j < steps:
            s = +1 if j < steps // 2 else -1
            x, _ = rk4_stages(x, dt, N, drive_rates(B0, dbeta, s))
    return {"job": job, "class": d["summary"]["class"], "rows": np.array(rows)}


def orbit_window_speeds(rows, tau, rm, rp, width=100.0, margin=20, N=200):
    """Per window of `width` time units inside each half-period, with the front in the bulk (>= margin sites
    from both ends): true front speed (slope of x_f), Rankine-Hugoniot speed 1 - rho_L - rho_R (window mean)
    and the D30 speed -dn1/dt / (rho_+ - rho_-) with the fixed stage-9 densities."""
    t, xf, rl, rr, n1 = rows.T
    out = []
    for half, (a0, b0) in ((1, (0.0, tau / 2)), (2, (tau / 2, tau))):
        a = a0
        while a + width <= b0 + 1e-9:
            w = (t >= a) & (t <= a + width) & np.isfinite(xf) & (xf >= margin) & (xf <= N - margin)
            if w.sum() >= 0.9 * width / 2:
                vf = np.polyfit(t[w], xf[w], 1)[0]
                vd = -np.polyfit(t[w], n1[w], 1)[0] / (rp - rm)
                g = w & np.isfinite(rl)
                rh = float(np.mean(1 - rl[g] - rr[g])) if g.any() else np.nan
                out.append((half, a + width / 2 - a0, float(vf), rh, float(vd), float(np.mean(xf[w]))))
            a += width
    return out


M43_TAUS = (2000.0, 5000.0)


def mf_trajectory(fam, dbeta, tau, periods=2, every=2.0):
    """n1(t), n2(t) of the converged MF orbit (IC L run file x0), sampled every 2 time units over `periods`."""
    N = 200
    d = read_md(md_path(fam, N, dbeta, B0, tau, "L"))
    k, dt = phase_steps(tau)
    n = int(round(every / dt))
    assert abs(n * dt - every) < 1e-9, "sampling interval is not a multiple of dt"
    x = np.array(d["x0"], float)
    ts, n1, n2 = [0.0], [x[:N].sum()], [x[N:].sum()]
    steps = int(round(tau / dt))
    t = 0.0
    for _ in range(periods):
        for j in range(steps):
            s = +1 if j < steps // 2 else -1
            x, _ = rk4_stages(x, dt, N, drive_rates(B0, dbeta, s))
            t += dt
            if (j + 1) % n == 0:
                ts.append(round(t, 9))
                n1.append(x[:N].sum())
                n2.append(x[N:].sum())
    return np.array(ts), np.array(n1), np.array(n2), d["summary"]["class"]


def as_output(t, n1, n2, N, tau):
    """The header and [series] of a tasep2 output, so the copied stage-9 estimator reads MF trajectories."""
    return {"header": {"N": str(N), "tau": repr(tau), "t_warm": "0"},
            "series": (["t", "n1", "n2"], [[a, b, c] for a, b, c in zip(t, n1, n2)])}


def m43_task(job):
    fam, dbeta, tau = job
    t, n1, n2, cls = mf_trajectory(fam, dbeta, tau)
    tl = tl2_plateaus()
    v = shock_speeds(as_output(t, n1, n2, 200, tau), tl["rho_minus"][0], tl["rho_plus"][0])
    return {"job": job, "class": cls, "speeds": v, "t": t, "n1": n1}


def dr8_files():
    import glob
    return sorted(glob.glob(os.path.join(STAGE9, "data", "DR8_N200_db0.1_tau*_s*.csv")))


def m43a_speeds():
    """The copied D30 estimator on the stage-9 DR8 files (in place): mean +- standard error per tau."""
    tl = tl2_plateaus()
    res = {}
    for p in dr8_files():
        o = read_output(p)
        res.setdefault(hval(o, "tau"), []).append(shock_speeds(o, tl["rho_minus"][0], tl["rho_plus"][0]))
    out = {}
    for tau, vs in sorted(res.items()):
        v = np.concatenate(vs)
        out[tau] = (float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v))), len(v), len(vs))
    return out


def write_md6(workers=None):
    """MD6 products: data/MD6_fronts.csv (M41, M42 front positions) and data/TM7_speeds.csv (speeds)."""
    t0 = time.perf_counter()
    workers = workers_default() if workers is None else workers
    jobs = ([(m41_task, c) for c in M41_CASES] + [(m42_task, db) for db in (0.1, 0.05)]
            + [(m43_task, (fam, db, tau)) for fam, db in (("MD1", 0.1), ("MD2", 0.05)) for tau in M43_TAUS])
    with Pool(min(workers, len(jobs))) as pool:
        res = pool.map(_call, jobs, chunksize=1)
    m41 = [r for r in res if "case" in r]
    m42 = [r for r in res if "dbeta" in r and "case" not in r]
    m43 = [r for r in res if "job" in r]
    path = os.path.join(DATA, "MD6_fronts.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# MD6 fronts (C.6 tracker): M41 one species N = 600 (alpha2 = 0), step at site 300; M42 two species "
                f"N = 200 after the switch from the static first-half state; {PROGRAM} {VERSION}\n")
        f.write("# x_f = nan: no front (g_k <= 0.05)\nrun,t,x_f\n")
        for r in m41:
            for t, x in zip(r["t"], r["xf"]):
                f.write(f"M41_a{r['case'][0]:g}_b{r['case'][1]:g},{float(t)!r},{float(x)!r}\n")
        for r in m42:
            for t, x in zip(r["t"], r["xf"]):
                f.write(f"M42_db{r['dbeta']:g},{float(t)!r},{float(x)!r}\n")
    tl = tl2_plateaus()
    sp = os.path.join(DATA, "TM7_speeds.csv")
    with open(sp, "w", newline="\n") as f:
        f.write(f"# TM7 speeds (sites per unit time): DWT V, MF front speed (C.6 tracker, fit window: front >= 20 sites "
                f"from both ends, after t_skip), MF apparent D30 speed (copied stage-9 estimator on MF n1(t) every 2 "
                f"time units, rho-/+ = {tl['rho_minus'][0]}/{tl['rho_plus'][0]} from TL2), KMC D30 (DR8 files, "
                f"stage 9, in place); {PROGRAM} {VERSION}\n")
        f.write("# [m41]\ncase,V,speed,speed_err,t_lo,t_hi,x_lo,x_hi,rel_diff\n")
        for r in m41:
            v, e, (t1, t2), (x1, x2) = front_speed(r["t"], r["xf"], r["N"], t_skip=200.0)
            f.write(f"a{r['case'][0]:g}_b{r['case'][1]:g},{r['V']!r},{v!r},{e!r},{t1!r},{t2!r},{x1!r},{x2!r},"
                    f"{float((v - r['V']) / r['V'])!r}\n")
        f.write("# [m42]\ndbeta,V,speed,speed_err,t_lo,t_hi,x_lo,x_hi,rel_diff\n")
        for r in m42:
            v, e, (t1, t2), (x1, x2) = front_speed(r["t"], r["xf"], r["N"])
            f.write(f"{r['dbeta']!r},{float(r['V'])!r},{v!r},{e!r},{t1!r},{t2!r},{x1!r},{x2!r},{float((v - r['V']) / r['V'])!r}\n")
        f.write("# [m43]\ndbeta,tau,mf_class,n_crossings,speed_mean,speed_sem,speeds\n")
        for r in m43:
            _, db, tau = r["job"]
            v = r["speeds"]
            sem = float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else np.nan
            f.write(f"{db!r},{tau!r},{r['class']},{len(v)},{float(np.mean(v)) if len(v) else np.nan!r},{sem!r},"
                    + " ".join(f"{x:.6f}" for x in v) + "\n")
        f.write("# [kmc_d30]\ntau,speed_mean,speed_sem,n_crossings,n_files\n")
        for tau, (v, e, n, nf) in m43a_speeds().items():
            f.write(f"{tau!r},{v!r},{e!r},{n},{nf}\n")
    with open(os.path.join(DATA, "MD6_trajectories.csv"), "w", newline="\n") as f:
        f.write(f"# MD6: MF n1(t) of the converged IC L orbits (two periods, every 2 time units), N = 200; "
                f"{PROGRAM} {VERSION}\ndbeta,tau,t,n1\n")
        for r in m43:
            _, db, tau = r["job"]
            for t, n in zip(r["t"], r["n1"]):
                f.write(f"{db!r},{tau!r},{float(t)!r},{float(n)!r}\n")
    return time.perf_counter() - t0


def m44_table(N=200):
    """Kinematic velocities v_c = 1 - 2 rho of the bulk densities and tau_kin = 2N/|v_c|: at beta0 (hd-ld), in
    the static states of both half-periods, and in the quasi-static state just after the switch (species 1
    still HD, M40), for both amplitudes."""
    rows = []

    def add(state, sp, side, rho):
        v = 1.0 - 2.0 * rho
        rows.append((state, sp, side, rho, v, 2 * N / abs(v)))

    s = pick_branch(closed_form(1, 1, B0, B0), "hd-ld")
    add(f"beta0 = {B0} hd-ld", 1, "HD", 1 - B0)
    add(f"beta0 = {B0} hd-ld", 1, "LD side (alpha1*)", s["a1s"])
    add(f"beta0 = {B0} hd-ld", 2, "LD", s["rho2"])
    for db in (0.1, 0.05):
        b1, b2 = B0 - db, B0 + db
        s = pick_branch(closed_form(1, 1, b1, b2), "hd-ld")
        st = f"dbeta = {db}: first half ({b1:g}, {b2:g}), hd-ld"
        add(st, 1, "HD", 1 - b1)
        add(st, 1, "LD side (alpha1*)", s["a1s"])
        add(st, 2, "LD", s["rho2"])
        st = f"dbeta = {db}: second half ({b2:g}, {b1:g}), ld-hd (mirror)"
        add(st, 2, "HD", 1 - b1)
        add(st, 2, "LD side (alpha2*)", s["a1s"])
        add(st, 1, "LD", s["rho2"])
        a1s = [x for x in closed_form(1, 1, b2, b1) if x["label"] == "hd-ld"][0]["a1s"]
        st = f"dbeta = {db}: just after the switch ({b2:g}, {b1:g}), species 1 still HD (quasi-static, M40)"
        add(st, 1, "HD", 1 - b2)
        add(st, 1, "LD side (alpha1*)", a1s)
    return rows


# --- MD7: Floquet multipliers of following orbits (C.5) ------------------------------------------------------

MD7_GRID = tuple(round(5.6 + 0.1 * j, 6) for j in range(10))


def half_map(x, N, beta0, dbeta, tau, k):
    """G(x) = S Phi_(tau/2)(x): a following orbit is a fixed point of G (x(tau/2) = S x(0))."""
    dt = tau / (N_PHASE * k)
    r = drive_rates(beta0, dbeta, +1)
    for _ in range(N_PHASE // 2 * k):
        x, _ = rk4_stages(x, dt, N, r)
    return cp_map(x)


def following_orbit_nk(x_init, N, dbeta, tau, beta0=B0):
    """Newton-Krylov solution of G(x) = x (also for an unstable following orbit, below tau_c)."""
    from scipy.optimize import newton_krylov
    k, _ = phase_steps(tau)
    F = lambda x: half_map(x, N, beta0, dbeta, tau, k) - x
    x = newton_krylov(F, x_init, f_tol=1e-10, method="lgmres", maxiter=60)
    return x, float(np.max(np.abs(F(x))))


def floquet_half(x, N, dbeta, tau, beta0=B0, nev=4):
    """Leading eigenvalues of DG at the fixed point (matrix-free ARPACK, central differences, eps = 1e-6 ||x||);
    the full-period multipliers are their squares: DPhi_tau = (S DPhi_(tau/2))^2 on a following orbit (S^2 = 1)."""
    k, _ = phase_steps(tau)
    eps = 1e-6 * np.linalg.norm(x)
    mv = lambda v: (half_map(x + eps * v, N, beta0, dbeta, tau, k) - half_map(x - eps * v, N, beta0, dbeta, tau, k)) / (2 * eps)
    op = spla.LinearOperator((2 * N, 2 * N), matvec=lambda v: mv(np.real(v)), dtype=float)
    vals, vecs = spla.eigs(op, k=nev, which="LM", tol=1e-8)
    order = np.argsort(-np.abs(vals))
    vals, vecs = vals[order], vecs[:, order]
    parity = []
    for j in range(len(vals)):
        v = np.real(vecs[:, j]) if abs(vals[j].imag) < 1e-12 else np.real(vecs[:, j]) + np.imag(vecs[:, j])
        sv = cp_map(v)
        parity.append("odd" if np.linalg.norm(sv + v) < np.linalg.norm(sv - v) else "even")
    return vals, parity


def md7_task(tN, N=200, dbeta=0.1):
    """Following orbit at tau = tN N (Newton-Krylov from the converged following orbit of the nearest MD1 tau,
    else the symmetric state) and its leading multipliers. mu_1 = the leading real CP-odd multiplier, squared."""
    t0 = time.perf_counter()
    tau = round(tN * N, 6)
    rows = sorted((r for r in md_rows("MD1") if r["status"] == "period-tau" and r["class"] == "following"),
                  key=lambda r: abs(r["tN"] - tN))
    x_init = rows[0]["d"]["x0"] if rows else ic_state(N, B0, "S")[0]
    x, res = following_orbit_nk(np.array(x_init, float), N, dbeta, tau)
    lam, par = floquet_half(x, N, dbeta, tau)
    odd = [l for l, p in zip(lam, par) if p == "odd" and abs(l.imag) < 1e-9]
    mu1 = float(odd[0].real ** 2) if odd else np.nan
    return {"tN": tN, "tau": tau, "res": res, "lam": lam, "par": par, "mu1": mu1,
            "seconds": time.perf_counter() - t0, "x": x}


def write_md7(workers=None, brent=True):
    """MD7: multipliers at MD7_GRID, then tau_c from mu_1(tau) = 1 by brentq between the bracketing grid points."""
    t0 = time.perf_counter()
    workers = workers_default() if workers is None else workers
    with Pool(min(workers, len(MD7_GRID))) as pool:
        res = pool.map(md7_task, MD7_GRID, chunksize=1)
    extra, root = [], None
    if brent:
        from scipy.optimize import brentq
        g = [(r["tN"], r["mu1"] - 1) for r in res if np.isfinite(r["mu1"])]
        br = [(a, b) for (a, fa), (b, fb) in zip(g, g[1:]) if fa * fb < 0]
        if br:
            def f(tN):
                r = md7_task(round(tN, 6))
                extra.append(r)
                return r["mu1"] - 1
            root = brentq(f, *br[-1], xtol=1e-3)
    path = os.path.join(DATA, "MD7_floquet.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# MD7 (C.5): following orbits (Newton-Krylov on G = S Phi_(tau/2), f_tol 1e-10) and the leading "
                f"multipliers of DG (ARPACK, k = 4, central differences eps = 1e-6 ||x||); full-period multiplier = "
                f"lambda^2; N = 200, dbeta = 0.1, beta0 = {B0}; {PROGRAM} {VERSION}\n")
        f.write(f"# tau_c from mu_1 = 1 (brentq, xtol 1e-3): {root!r}; wall {time.perf_counter() - t0:.1f} s\n")
        f.write("tau_over_N,tau,residual,mu1,lambda_1,parity_1,lambda_2,parity_2,lambda_3,parity_3,lambda_4,parity_4,"
                "seconds\n")
        for r in sorted(res + extra, key=lambda r: r["tN"]):
            lam = ",".join(f"{l.real:.10f}{l.imag:+.10f}j,{p}" for l, p in zip(r["lam"], r["par"]))
            f.write(f"{r['tN']!r},{r['tau']!r},{r['res']!r},{r['mu1']!r},{lam},{r['seconds']:.1f}\n")
    return path, root


def oscillating_period(N, beta0=B0):
    """Period 2 pi / Im(lambda) of the leading complex (CP-even) mode of the symmetric state (dense)."""
    x, _, _ = state(N, beta0, beta0, "sym")
    lam = np.linalg.eigvals(jacobian(x, N, article_rates(beta0, beta0)).toarray())
    c = lam[np.abs(lam.imag) > 1e-9]
    l = c[np.argmax(c.real)]
    return float(2 * math.pi / abs(l.imag)), complex(l)


# --- MD8: low-tau features vs N (user, STOP 3; hypothesis test) --------------------------------------------

def kmc_extrema():
    """Stage-9 KMC spread extrema (test_report_driven.md, in place): D23 letters A-D at N = 200 as tau/N (+- err),
    and D26 minimum / maximum of Delta-bar/N against tau/N for each N."""
    path = os.path.join(STAGE9, "data", "test_report_driven.md")
    letters, d26 = {}, {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            m = re.match(r"\| D23 \| Fig\. 4 letter ([A-D]):.*?\| tau = ([\d.]+) \+- ([\d.]+)", line)
            if m:
                letters[m.group(1)] = (float(m.group(2)) / 200, float(m.group(3)) / 200)
            m = re.match(r"\| D26 \| Fig\. 6, N = (\d+):.*?minimum tau/N = ([\d.]+) \+- ([\d.]+).*?maximum tau/N = "
                         r"([\d.]+) \+- ([\d.]+)", line)
            if m:
                d26[int(m.group(1))] = {"min": (float(m.group(2)), float(m.group(3))),
                                        "max": (float(m.group(4)), float(m.group(5)))}
    return letters, d26, path


def md8_features(N):
    """Per IC: following windows (maximal runs of converged following orbits on the MD8 grid: first and last
    point, and the outer neighbours), and for IC L the local minima of Q/N among locked points (dips);
    not-converged points enter with their last-period values and are flagged."""
    rows = md_rows("MD8", N)
    out = {}
    for ic in ("L", "S"):
        q = sorted((r for r in rows if r["ic"] == ic), key=lambda r: r["tN"])
        t = [r["tN"] for r in q]
        fol = [r["status"] == "period-tau" and r["class"] == "following" for r in q]
        wins, j = [], 0
        while j < len(q):
            if fol[j]:
                k = j
                while k + 1 < len(q) and fol[k + 1]:
                    k += 1
                wins.append({"first": t[j], "last": t[k], "below": t[j - 1] if j > 0 else np.nan,
                             "above": t[k + 1] if k + 1 < len(q) else np.nan})
                j = k + 1
            else:
                j += 1
        Q = np.array([r["Q_over_N"] if r["status"] == "period-tau" else r["last_period_Q_over_N"] for r in q])
        mins = [{"tN": t[i], "Q": float(Q[i]), "converged": q[i]["status"] == "period-tau"}
                for i in range(1, len(q) - 1) if Q[i] > Q_LOCK and Q[i] < Q[i - 1] and Q[i] <= Q[i + 1]
                and Q[i] < 0.9 * max(Q[i - 1], Q[i + 1])]
        nc = [t[i] for i in range(len(q)) if q[i]["status"] != "period-tau"]
        out[ic] = {"windows": wins, "minima": mins, "not_converged": nc, "n": len(q),
                   "tN": t, "Q": Q, "status": [r["status"] for r in q], "class": [r["class"] for r in q]}
    return out


def write_md8_products():
    """data/TM8_low_tau_Q.csv: Q/N vs tau/N for N = 100, 200, 400 (both ICs) and the feature list."""
    letters, d26, kpath = kmc_extrema()
    path = os.path.join(DATA, "TM8_low_tau_Q.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# TM8 (MD8): mean-field Q/N vs tau/N at low tau, N = {', '.join(map(str, MD8_N))}, dbeta = 0.1, "
                f"beta0 = {B0}, ICs L and S; {PROGRAM} {VERSION}\n# KMC spread extrema from {kpath} (D23 letters, "
                f"N = 200, as tau/N): " + ", ".join(f"{k} {v[0]:.4f} +- {v[1]:.4f}" for k, v in sorted(letters.items()))
                + "\n# [q]\nN,ic,tau_over_N,status,class,Q_over_N\n")
        for N in MD8_N:
            ft = md8_features(N)
            for ic in ("L", "S"):
                g = ft[ic]
                for t, Q, s, c in zip(g["tN"], g["Q"], g["status"], g["class"]):
                    f.write(f"{N},{ic},{t!r},{s},{c},{float(Q)!r}\n")
        f.write("# [features]\nN,ic,kind,tau_over_N,lo,hi,Q_over_N\n")
        for N in MD8_N:
            ft = md8_features(N)
            for ic in ("L", "S"):
                for w in ft[ic]["windows"]:
                    f.write(f"{N},{ic},window,{0.5 * (w['first'] + w['last'])!r},{w['first']!r},{w['last']!r},0\n")
                for m in ft[ic]["minima"]:
                    f.write(f"{N},{ic},Q_minimum,{m['tN']!r},,,{m['Q']!r}\n")
        f.write("# [osc]\nN,T_osc,T_osc_over_N,lambda_re,lambda_im\n")
        for N in MD8_N:
            T, lam = oscillating_period(N)
            f.write(f"{N},{T!r},{T / N!r},{lam.real!r},{lam.imag!r}\n")
    return path


def workers_default():
    return max(1, (os.cpu_count() or 1) - 2)


def run_family(name, workers=None):
    """Run every task of a family with a process pool; order of results = order of tasks."""
    tasks, fn, writer = {"MS1": (list(ms1_alphas()), ms1_task, write_ms1),
                         "MS2": (MS2_CASES, ms2_task, None),
                         "MS3": (MS3_NS[::-1], ms3_task, write_ms3),
                         "MS4": (MS4_CASES[::-1], ms4_task, write_ms4)}[name]
    workers = workers_default() if workers is None else workers
    if workers == 1:
        res = [fn(c) for c in tasks]
    else:
        with Pool(min(workers, len(tasks))) as pool:
            res = pool.map(fn, tasks)
    if name in ("MS3", "MS4"):
        res = res[::-1]                      # tasks were queued largest first (load balance)
    if writer:
        writer(res)
    return res


# =============================================================================
# Copied verbatim from stage 8 (readers for KMC data, later steps; test M45)
# =============================================================================

# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function read_output; do not edit here
def read_output(path):
    """{'header': {key: value}, section: (columns, rows)} for one tasep2 CSV."""
    out, section, columns, rows = {"header": {}, "path": path}, None, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                if section:
                    out[section] = (columns, rows)
                section, columns, rows = line[3:line.index("]")], None, []
            elif line.startswith("#"):
                if " = " in line:
                    key, value = line[2:].split(" = ", 1)
                    out["header"].setdefault(key.strip(), value)
                elif ": " in line:
                    key, value = line[2:].split(": ", 1)
                    out["header"].setdefault(key.strip(), value)
            elif columns is None:
                columns = line.split(",")
            else:
                rows.append(line.split(","))
    if section:
        out[section] = (columns, rows)
    return out
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function table; do not edit here
def table(out, section):
    return np.array([[float(x) for x in row] for row in out[section][1]])
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function quantity; do not edit here
def quantity(out, name):
    for row in out["current"][1]:
        if row[0] == name:
            return float(row[1]), float(row[2])
    raise KeyError(name)
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function stat; do not edit here
def stat(out, name):
    for row in out["stats"][1]:
        if row[0] == name:
            return float(row[1])
    raise KeyError(name)
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function hval; do not edit here
def hval(out, key):
    return float(out["header"][key].split()[0])
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function p_matrix; do not edit here
def p_matrix(out):
    """p(n1, n2) and its block error as (N+1) x (N+1) arrays (unreachable cells 0)."""
    N = int(hval(out, "N"))
    P, E = np.zeros((N + 1, N + 1)), np.zeros((N + 1, N + 1))
    for r in out["p_joint"][1]:
        P[int(r[0]), int(r[1])], E[int(r[0]), int(r[1])] = float(r[2]), float(r[3])
    return P, E
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function profile; do not edit here
def profile(out):
    """rho1, err1, rho2, err2 as arrays over i = 1..N."""
    t = table(out, "profile")
    return t[:, 1], t[:, 2], t[:, 3], t[:, 4]
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function cond_profiles; do not edit here
def cond_profiles(out):
    """{n1: (rho(1..N), err(1..N))} from the [cond] section."""
    N = int(hval(out, "N"))
    res = {}
    for r in out["cond"][1]:
        n1, i = int(r[0]), int(r[1])
        if n1 not in res:
            res[n1] = (np.full(N, np.nan), np.full(N, np.nan))
        res[n1][0][i - 1], res[n1][1][i - 1] = float(r[2]), float(r[3])
    return res
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function pool; do not edit here
def pool(values, block_errors, weights=None):
    """Weighted mean of per-seed estimates; returns (mean, err_blocks, err_seeds).

    err_blocks: the per-run block errors combined; err_seeds: the scatter of the per-run
    values, std / sqrt(S) (weights equal) or the weighted analogue. Both are reported (L24)."""
    v, e = np.asarray(values, float), np.asarray(block_errors, float)
    w = np.ones(v.shape[0]) if weights is None else np.asarray(weights, float)
    w = w.reshape((-1,) + (1,) * (v.ndim - 1))
    W = w.sum(0)
    mean = (w * v).sum(0) / np.where(W > 0, W, 1)
    err_b = np.sqrt((w ** 2 * e ** 2).sum(0)) / np.where(W > 0, W, 1)
    S = v.shape[0]
    if S < 2:
        return mean, err_b, np.full_like(mean, np.nan)
    # standard error of a weighted mean of S independent estimates (equal weights: std/sqrt(S))
    err_s = np.sqrt((w ** 2 * (v - mean) ** 2).sum(0) * S / (S - 1)) / np.where(W > 0, W, 1)
    return mean, err_b, err_s
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function pooled_scalar; do not edit here
def pooled_scalar(outs, name):
    m = [quantity(o, name)[0] for o in outs]
    e = [quantity(o, name)[1] for o in outs]
    return pool(m, e, [hval(o, "T") for o in outs])
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function p_plus; do not edit here
def p_plus(p):
    """P_+(n1) = sum_{n2 < n1} p(n1, n2): time weight of each conditioned curve."""
    return np.tril(p, -1).sum(axis=1)
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function series; do not edit here
def series(out):
    """(t, n1, n2) of the [series] section."""
    s = table(out, "series")
    return s[:, 0], s[:, 1], s[:, 2]
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/fig_driven.py" v1.0, function x_shock; do not edit here
def x_shock(n1, N, rm, rp):
    """Domain wall between rho_- (left) and rho_+ (right) at x_s: n1 = rho_- x_s + rho_+ (N - x_s),
    so x_s = (rho_+ N - n1) / (rho_+ - rho_-) (review 2026-11-30: the N = 200 intercept; the
    plateau densities are the measured stage-8 ones). Valid only for 0 < x_s < N."""
    return (rp * N - n1) / (rp - rm)
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/fig_driven.py" v1.0, function shock_speeds; do not edit here
def shock_speeds(o, rm, rp, lo=0.3, hi=0.7):
    """D30: in every half-period, the crossing between the two states: x_s(t) from n1(t)
    ([series]), only where 0 < x_s < N, the part between 30 % and 70 % of the half-period's
    excursion; speed = abs(slope) of a straight-line fit of x_s(t) (sites per unit time)."""
    t, n1, n2 = L.series(o)
    N, tau, t0 = int(L.hval(o, "N")), L.hval(o, "tau"), L.hval(o, "t_warm")
    xs = x_shock(n1, N, rm, rp)
    half = np.floor((t - t0) / (tau / 2)).astype(int)
    v = []
    for h in np.unique(half):
        m = (half == h) & (xs > 0) & (xs < N)
        x, y = t[m], xs[m]
        if len(x) < 20:
            continue
        a, b = np.min(y), np.max(y)
        if b - a < 0.2 * N:
            continue
        sel = (y >= a + lo * (b - a)) & (y <= a + hi * (b - a))
        idx = np.nonzero(sel)[0]
        cut = np.nonzero(np.diff(idx) > 5)[0]
        idx = idx[:cut[0] + 1] if len(cut) else idx      # the crossing, not later fluctuations
        if len(idx) < 5:
            continue
        v.append(abs(np.polyfit(x[idx], y[idx], 1)[0]))
    return np.array(v)
# END COPY


# The copied stage-9 estimator calls L.series and L.hval (L = the stage-9 driven module there); here L is this
# module, whose copies of series and hval are byte-identical to the stage-8 originals (M45).
L = sys.modules[__name__]


def main(argv):
    workers = None
    if "--workers" in argv:
        workers = int(argv[argv.index("--workers") + 1])
    if "MD6" in argv:
        print(f"MD6: {write_md6(workers):.1f} s", flush=True)
    if "M43B" in argv:
        print(f"M43 prior-state fronts: {write_m43b(workers):.1f} s", flush=True)
    if "MD3" in argv:
        t0 = time.perf_counter()
        wk = workers_default() if workers is None else workers
        res, w1 = run_driven("MD3", wk, md3_qgrid_tasks(), resume=True)
        print(f"MD3 Q grid: {len(res)} tasks, {w1:.1f} s", flush=True)
        jobs = sorted(md3_jobs(), key=lambda j: -j[0] * (2 if j[1] == 0.1 else 1))
        with Pool(min(wk, len(jobs))) as pool:
            out = pool.map(md3_bisect, jobs, chunksize=1)
        wall = time.perf_counter() - t0
        write_runtimes("MD3", [dict(o, seconds=o["seconds"]) for o in out], wall, wk)
        for o in out:
            print(f"MD3 {o['task']}: [{o['lo']:g}, {o['hi']:g}], {len(o['points'])} points, {o['seconds']:.0f} s")
        print(f"MD3: {wall:.1f} s wall", flush=True)
    if "MD5" in argv:
        t0 = time.perf_counter()
        wk = workers_default() if workers is None else workers
        r1, _ = run_driven("MD5", wk, md5_coarse_tasks(), resume=True)
        r2, _ = run_driven("MD5", wk, md5_tasks(), resume=True)
        wall = time.perf_counter() - t0
        write_runtimes("MD5", r1 + r2, wall, wk)
        print(f"MD5: {len(r1) + len(r2)} tasks, {wall:.1f} s wall", flush=True)
    if "MD7" in argv:
        t0 = time.perf_counter()
        path, root = write_md7(workers)
        print(f"MD7: tau_c from mu_1 = 1: {root}; {time.perf_counter() - t0:.1f} s; {path}", flush=True)
    if "MD8PRODUCTS" in argv:
        print(f"MD8 products: {write_md8_products()}", flush=True)
    if "M29ID" in argv:
        print(f"M29 identity: {write_m29_identity(workers)}", flush=True)
    if "DPRODUCTS" in argv:
        print(f"products TM5, TM6: {write_driven_products():.1f} s; {write_vm2()}")
    if "PRODUCTS" in argv:
        print(f"products TM2, TM3, TM4, VM1: {write_products():.1f} s")
    for name in [a for a in argv if a in ("MD0", "MD1", "MD2", "MD4", "MD8")]:
        res, wall = run_driven(name, workers, resume="--resume" in argv)
        cnt = {}
        for r in res:
            key = (r.get("status", "M27"), r.get("class", ""))
            cnt[key] = cnt.get(key, 0) + 1
        print(f"{name}: {len(res)} tasks, {wall:.1f} s wall, CPU {sum(r['seconds'] for r in res):.1f} s; "
              + "; ".join(f"{k[0]} {k[1]}: {v}" for k, v in sorted(cnt.items())))
    for name in [a for a in argv if a.startswith("MS")]:
        t0 = time.perf_counter()
        results = run_family(name, workers)
        if name != "MS2":
            print(f"{name}: {len(results)} tasks, {time.perf_counter() - t0:.1f} s wall")
            continue
        for res in results:
            N, b1, b2, branch, _ = res["case"]
            line = (f"{name} N={N} b=({b1},{b2}) {branch}: {res['stability']['class']}, "
                    f"Newton res {res['newton']['residual']:.1e}")
            if "route" in res:
                q = res["route"]
                line += (f"; {q['route']} t={q['time']:.0f} res {q['residual']:.1e} "
                         f"({q['status']}), |dx| {q['dx_vs_newton']:.1e}")
            print(line + f"  [{res['seconds']:.1f} s]")
        print(f"{name}: {time.perf_counter() - t0:.1f} s wall")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
