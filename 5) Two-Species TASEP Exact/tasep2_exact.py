"""
tasep2_exact.py -- exact results for the two-species open TASEP (bridge model), teaching version.

Specification: EXACT_2SPECIES.md, Parts 0 (model, CP symmetry), A (analytic benchmarks),
B (master equation), C (tests), D (reference values) and E (square-wave drive, Floquet);
version 1.1 adds floquet_schedule (piecewise-constant drive, DRIVEN_2SPECIES.md B.3) and E14.
Python 3 + NumPy + SciPy. One-species reference: imports 1) One-Species TASEP Exact/tasep1_exact.py.

Model (Part 0): N sites, tau_i in {0, 1, 2} (0 empty, 1 moves right, 2 moves left).
  (a) 0 -> 1 at site 1, rate alpha1      (b) 0 -> 2 at site N, rate alpha2
  (c) 1 -> 0 at site N, rate beta1       (d) 2 -> 0 at site 1, rate beta2
  (e) 12 -> 21, rate delta   (f) 10 -> 01, rate gamma1   (g) 02 -> 20, rate gamma2
Time in units of the inverse bulk hop rate.

Usage (command line or Spyder "Run with arguments"):
  python tasep2_exact.py --test
        run every check of Part C (E1-E13) and E14 and write data/test_report_exact2.md
  python tasep2_exact.py N beta1 beta2 [--alpha1 a] [--alpha2 a] [--delta d] [--out f.csv]
        steady state: print J1, J2, <n1>, <n2>; write rho1(i), rho2(i) to a CSV
  python tasep2_exact.py --states N beta [--out f.csv]
        all 3^N exact P(c) at beta1 = beta2 = beta (figure TE3, feeds TC1 of KMC_2SPECIES.md)
  python tasep2_exact.py --floquet N beta0 dbeta tau [tau ...] [--out f.csv]
        periodic state under the square-wave drive, 100 phase points per period (Part E)
"""

import argparse
import importlib.util
import itertools
import os
import sys
import time
from fractions import Fraction
from math import comb
from collections import namedtuple

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

PROGRAM = "tasep2_exact.py"
VERSION = "1.1"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
ONE_SPECIES_FILE = os.path.join(HERE, "..", "1) One-Species TASEP Exact", "tasep1_exact.py")


def load_one_species():
    """Import the validated one-species solver (A.2, A.3); it has no module-level work."""
    spec = importlib.util.spec_from_file_location("tasep1_exact", ONE_SPECIES_FILE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


t1 = load_one_species()

# All seven rates of Part 0. The article uses alpha1 = alpha2 = delta = gamma1 = gamma2 = 1.
Rates = namedtuple("Rates", "alpha1 alpha2 beta1 beta2 delta gamma1 gamma2")


def article_rates(beta1, beta2, alpha=1.0, delta=1.0):
    """Rates of the article: only the exit rates differ from the defaults."""
    return Rates(alpha, alpha, beta1, beta2, delta, 1.0, 1.0)


# =============================================================================
# Part B.1 -- states: c = sum_i tau_i 3^(i-1), site 1 is the lowest base-3 digit
# =============================================================================

def site_values(N):
    """tau[c, i-1] = species on site i of configuration c (0, 1 or 2)   [B.1]."""
    c = np.arange(3 ** N)[:, None]
    return (c // 3 ** np.arange(N)[None, :]) % 3


def config_string(c, N):
    """Configuration written left to right, tau_1 ... tau_N (as in Part D.1)."""
    return "".join(str((c // 3 ** i) % 3) for i in range(N))


def cp_permutation(N):
    """S as an index map: S c = species swapped (1 <-> 2) and lattice reversed   [0.1].

    (S P)(c) = P(S c), because S is an involution (S^2 = 1).
    """
    tau = site_values(N)
    swapped = np.array([0, 2, 1])[tau[:, ::-1]]          # reverse sites, exchange 1 <-> 2
    return swapped @ (3 ** np.arange(N))


# =============================================================================
# Part B.2 -- generator dP/dt = L P, L[c', c] = rate(c -> c'), L[c, c] = -sum
# =============================================================================

def moves_fast(N, r):
    """All moves of all states at once: list of (sources, targets, rate) per rule   [Part 0].

    The order (a, b, c, d, then bonds 1..N-1) fixes the order in which escape rates are
    summed, so that the naive generator below gives a bit-identical diagonal (test E2).
    """
    tau = site_values(N)
    c = np.arange(3 ** N)
    p = 3 ** np.arange(N)                                # p[i-1] = 3^(i-1), weight of site i
    out = []
    first, last = tau[:, 0], tau[:, N - 1]
    out.append((c[first == 0], c[first == 0] + 1 * p[0], r.alpha1))            # (a) 0 -> 1, site 1
    out.append((c[last == 0], c[last == 0] + 2 * p[N - 1], r.alpha2))          # (b) 0 -> 2, site N
    out.append((c[last == 1], c[last == 1] - 1 * p[N - 1], r.beta1))           # (c) 1 -> 0, site N
    out.append((c[first == 2], c[first == 2] - 2 * p[0], r.beta2))             # (d) 2 -> 0, site 1
    for i in range(N - 1):                               # bond (i+1, i+2), digits i and i+1
        left, right = tau[:, i], tau[:, i + 1]
        m = (left == 1) & (right == 2)                   # (e) 12 -> 21: digit change (-1, +1)
        out.append((c[m], c[m] + 1 * p[i] - 1 * p[i + 1], r.delta))
        m = (left == 1) & (right == 0)                   # (f) 10 -> 01: (-1, +1)
        out.append((c[m], c[m] - 1 * p[i] + 1 * p[i + 1], r.gamma1))
        m = (left == 0) & (right == 2)                   # (g) 02 -> 20: (+2, -2)
        out.append((c[m], c[m] + 2 * p[i] - 2 * p[i + 1], r.gamma2))
    return out


def build_generator(N, r):
    """Sparse generator from the seven rules (vectorised base-3 version)   [B.2]."""
    rows, cols, vals = [], [], []
    escape = np.zeros(3 ** N)
    for src, tgt, rate in moves_fast(N, r):
        if rate == 0.0 or src.size == 0:
            continue
        rows.append(tgt); cols.append(src); vals.append(np.full(src.size, rate))
        escape[src] += rate                              # each state appears once per rule
    c = np.arange(3 ** N)
    rows.append(c); cols.append(c); vals.append(-escape)  # columns sum to zero
    L = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(3 ** N, 3 ** N))
    if min(r) > 0:                                       # B.2: exact count, all rates non-zero
        assert L.nnz == 3 ** (N - 1) * (N + 6), "wrong nnz: a rule is missing or duplicated"
    return L


def moves_naive(config, r):
    """Moves out of one configuration (a tuple), written directly from the rule table."""
    N = len(config)
    out = []

    def put(changes, rate):
        new = list(config)
        for site, value in changes:
            new[site] = value
        out.append((tuple(new), rate))

    if config[0] == 0:
        put([(0, 1)], r.alpha1)                          # (a)
    if config[N - 1] == 0:
        put([(N - 1, 2)], r.alpha2)                      # (b)
    if config[N - 1] == 1:
        put([(N - 1, 0)], r.beta1)                       # (c)
    if config[0] == 2:
        put([(0, 0)], r.beta2)                           # (d)
    for i in range(N - 1):
        pair = (config[i], config[i + 1])
        if pair == (1, 2):
            put([(i, 2), (i + 1, 1)], r.delta)           # (e)
        elif pair == (1, 0):
            put([(i, 0), (i + 1, 1)], r.gamma1)          # (f)
        elif pair == (0, 2):
            put([(i, 2), (i + 1, 0)], r.gamma2)          # (g)
    return out


def build_generator_naive(N, r):
    """Dense generator from tuples and a dict, without base-3 arithmetic   [B.2, test E2].

    States are ordered by sorting the reversed tuples (tau_N, ..., tau_1) lexicographically,
    which is the same order as c = sum tau_i 3^(i-1) without computing c.
    """
    states = sorted(itertools.product((0, 1, 2), repeat=N), key=lambda s: s[::-1])
    index = {s: k for k, s in enumerate(states)}
    L = np.zeros((len(states), len(states)))
    for s in states:
        escape = 0.0
        for new, rate in moves_naive(s, r):
            if rate == 0.0:
                continue
            L[index[new], index[s]] += rate
            escape += rate
        L[index[s], index[s]] = -escape
    return L


# =============================================================================
# Part B.3 -- steady state
# =============================================================================

def steady_state(L, tol=1e-14, max_iter=10 ** 7, P_start=None, info=None):
    """Uniformised power iteration P <- (I + L/Omega) P, Omega = 1.05 max|L_cc|   [B.3].

    Matrix-free (only L @ P) and keeps P >= 0. Stopping rule of B.3 (the step is not the error):
      d_k = ||P_k - P_(k-1)||_1, r = median of the last 5 ratios d_k/d_(k-1) (ratios from steps
      where d increased are ignored); stop when r < 1 and d_k r/(1-r) < tol, the estimated
      remaining error of a linearly converging iteration.
    Guards (B.3):
      1. the START vector is returned at once if ||L P||_inf <= 1e-15 (it is already the exact
         answer, e.g. the uniform product measure at alpha = beta = 1, delta = 2; test E13);
      2. ratios from sweeps where d increased are ignored; iterate while r >= 1;
      3. raise (never loop, never return silently) if r > 0.9999 (too stiff), or if d fails to
         decrease for 100 consecutive sweeps while ||L P||_inf > 1e-12; if it stalls with
         ||L P||_inf <= 1e-12 the iterate is at the round-off floor and is returned.
    P_start: optional initial vector (warm start). info: optional dict, receives r, d, tail.
    Returns (P, number of iterations).
    """
    omega = 1.05 * np.max(np.abs(L.diagonal()))
    n = L.shape[0]
    P = np.full(n, 1.0 / n) if P_start is None else P_start / P_start.sum()
    LP = L @ P
    if np.max(np.abs(LP)) <= 1e-15:                      # guard 1: start already stationary
        if info is not None:
            info.update(r=0.0, d=0.0, tail=0.0)
        return P, 0
    d_prev, ratios, flat = None, [], 0
    for it in range(1, max_iter + 1):
        P_new = P + LP / omega
        P_new /= P_new.sum()
        d = np.sum(np.abs(P_new - P))                    # L1 step
        P = P_new
        LP = L @ P
        if d_prev is not None and d < d_prev:            # guard 2: ignore increases of d
            ratios.append(d / d_prev)
            flat = 0
        else:
            flat += 1
            if flat >= 100:                              # guard 3: stalled
                res = np.max(np.abs(LP))
                if res > 1e-12:
                    raise RuntimeError(f"B.3: d = {d:.1e} stopped decreasing with ||LP|| = "
                                       f"{res:.1e} (size {n}, Omega {omega:.4g})")
                if info is not None:
                    info.update(r=float("nan"), d=d, tail=float("nan"))
                return P, it                             # round-off floor reached
        d_prev = d
        if len(ratios) >= 5:
            r = float(np.median(ratios[-5:]))
            if r > 0.9999:                               # guard 3: too stiff
                raise RuntimeError(f"B.3: r = {r:.6f} > 0.9999, too stiff for power iteration "
                                   f"(size {n}, Omega {omega:.4g}, d = {d:.1e}, "
                                   f"||LP|| = {np.max(np.abs(LP)):.1e})")
            if r < 1.0 and d * r / (1.0 - r) < tol:      # estimated tail below tol
                if info is not None:
                    info.update(r=r, d=d, tail=d * r / (1.0 - r))
                return P, it
    raise RuntimeError("power iteration did not converge")


def steady_state_lu(L):
    """Sparse LU on L P = 0 with the last row replaced by sum P = 1   [B.3; N <= 8 only]."""
    n = L.shape[0]
    A = L.tolil()
    A[n - 1, :] = np.ones(n)
    rhs = np.zeros(n)
    rhs[-1] = 1.0
    return spla.spsolve(A.tocsc(), rhs)


# =============================================================================
# Part B.4 -- observables
# =============================================================================

def observables(P, N, r):
    """Densities, currents and particle-number statistics of a distribution P   [B.4]."""
    tau = site_values(N)
    is1, is0, is2 = (tau == 1), (tau == 0), (tau == 2)
    rho1, rho2 = P @ is1, P @ is2                        # rho_k(i) = sum_c [tau_i = k] P(c)
    n1, n2 = is1.sum(axis=1), is2.sum(axis=1)            # particle numbers of each state
    # bond (i, i+1): species 1 crosses by 10 -> 01 (gamma1) or 12 -> 21 (delta),
    #                species 2 crosses (leftwards) by 02 -> 20 (gamma2) or 12 -> 21 (delta)
    J1_bond = P @ (r.gamma1 * (is1[:, :-1] & is0[:, 1:]) + r.delta * (is1[:, :-1] & is2[:, 1:]))
    J2_bond = P @ (r.gamma2 * (is0[:, :-1] & is2[:, 1:]) + r.delta * (is1[:, :-1] & is2[:, 1:]))
    p_joint = np.bincount(n1 * (N + 1) + n2, weights=P,
                          minlength=(N + 1) ** 2).reshape(N + 1, N + 1)   # p(n1, n2)
    return {
        "rho1": rho1, "rho2": rho2, "hole": 1.0 - rho1 - rho2,
        "J1": r.beta1 * rho1[N - 1], "J2": r.beta2 * rho2[0],          # exit currents
        "J1_in": r.alpha1 * (P @ is0[:, 0]), "J2_in": r.alpha2 * (P @ is0[:, N - 1]),
        "J1_bond": J1_bond, "J2_bond": J2_bond,
        "n1": P @ n1, "n2": P @ n2, "n1_sq": P @ n1 ** 2, "n2_sq": P @ n2 ** 2,
        "p_joint": p_joint,
    }


def p_difference(P, N):
    """P(d) of d = n1 - n2, returned as a dict d -> P(d)   [F.2, AHR order parameter]."""
    tau = site_values(N)
    d = (tau == 1).sum(axis=1) - (tau == 2).sum(axis=1)
    w = np.bincount(d + N, weights=P, minlength=2 * N + 1)
    return {k - N: w[k] for k in range(2 * N + 1)}


def log_P0_over_P1(P, N):
    """ln[P(d=0)/P(d=1)]: > 0 single well (symmetric), < 0 double well (broken)   [F.2]."""
    Pd = p_difference(P, N)
    return np.log(Pd[0] / Pd[1])


def solve(N, r, method="power"):
    """Steady state and its observables for one rate set."""
    L = build_generator(N, r)
    P = steady_state(L)[0] if method == "power" else steady_state_lu(L)
    obs = observables(P, N, r)
    obs.update(P=P, L=L)
    return obs


# =============================================================================
# Part B.6 -- slowest relaxation rates E1, E2 by uniformisation + ARPACK
# =============================================================================

def gaps(L, k=4):
    """E1, E2: the two slowest non-zero relaxation rates of L   [B.6].

    P = I + L/Omega (Omega = max|L_cc|) is column-stochastic; its largest-|mu| eigenvalues
    are the slowest modes of L, lambda = Omega (mu - 1). Returns (E1, E2, lambda_0).
    """
    omega = np.max(np.abs(L.diagonal()))
    Pmat = sp.identity(L.shape[0], format="csc") + L / omega
    mu = spla.eigs(Pmat, k=k, which="LM", v0=np.ones(L.shape[0]), return_eigenvectors=False)
    lam = omega * (mu - 1.0)
    lam = lam[np.argsort(-lam.real)]                     # lam[0] = 0 (stationary state)
    assert abs(lam[0]) < 1e-8, "B.6: leading eigenvalue is not 0"
    return -lam[1].real, -lam[2].real, lam[0]


def gaps_dense(L):
    """Same as gaps() by dense diagonalisation (N <= 8 only)   [B.6 check]."""
    lam = np.linalg.eigvals(L.toarray())
    lam = lam[np.argsort(-lam.real)]
    return -lam[1].real, -lam[2].real, lam[0]


def slowest_odd_rate(L, N, k=6):
    """Slowest CP-odd relaxation rate; tau_flip = 1 / rate   [G.1 F7].

    [EFGM-L] measure the flip time from the decay of the current difference, a CP-odd
    observable. Modes from B.6 (k = 6); eigenvector v is odd if max|v + v o S| < max|v - v o S|.
    Returns (rate, list of (rate, parity) for the k modes).
    """
    omega = np.max(np.abs(L.diagonal()))
    Pmat = sp.identity(L.shape[0], format="csc") + L / omega
    mu, V = spla.eigs(Pmat, k=k, which="LM", v0=np.ones(L.shape[0]))
    lam = omega * (mu - 1.0)
    order = np.argsort(-lam.real)
    lam, V = lam[order], V[:, order]
    assert abs(lam[0]) < 1e-8, "B.6: leading eigenvalue is not 0"
    S = cp_permutation(N)
    modes = []
    for j in range(k):
        v = V[:, j]
        odd = np.max(np.abs(v + v[S])) < np.max(np.abs(v - v[S]))
        modes.append((-lam[j].real, "odd" if odd else "even"))
    odd_rates = [rate for rate, parity in modes[1:] if parity == "odd"]
    if not odd_rates:
        raise RuntimeError("F7: no CP-odd mode among the k slowest; increase k")
    return odd_rates[0], modes


# =============================================================================
# Part A -- analytic benchmarks
# =============================================================================

def Z_matrix_product(N, alpha, delta):
    """Z_n = <W| G^n |V>, n = 0..N, for beta1 = beta2 = 1   [A.1, EFGM Eq. 2.29].

    G is tridiagonal: G00 = 2 delta + delta/alpha, G01 = G10 = b = sqrt(delta (2 - delta)),
    G_ii = 2, G_i,i+1 = 1 (i >= 1). b is complex for delta > 2; Z_n stays real.
    Truncation at dimension N+3 is exact.
    """
    dim = N + 3
    G = np.zeros((dim, dim), dtype=complex)
    G[0, 0] = 2 * delta + delta / alpha
    G[0, 1] = G[1, 0] = np.sqrt(complex(delta * (2 - delta)))
    for i in range(1, dim):
        G[i, i] = 2.0
        if i + 1 < dim:
            G[i, i + 1] = G[i + 1, i] = 1.0
    v = np.zeros(dim, dtype=complex)
    v[0] = 1.0                                           # |V> = e0
    Z = [1.0]
    for _ in range(N):
        v = G @ v
        Z.append(v[0])                                   # <W| = e0
    Z = np.array(Z)
    assert np.max(np.abs(Z.imag)) <= 1e-12 * np.max(np.abs(Z.real)), "Z_n not real"
    return Z.real


def J_matrix_product(N, alpha, delta):
    """J = delta Z_{N-1} / Z_N at beta = 1   [A.1, EFGM Eq. 2.52]."""
    Z = Z_matrix_product(N, alpha, delta)
    return delta * Z[N - 1] / Z[N]


def Z_integer(N):
    """Z_n for alpha = beta = delta = 1 in exact integer arithmetic (G has b = 1)   [A.1]."""
    dim = N + 3
    v = [1] + [0] * (dim - 1)
    Z = [1]
    for _ in range(N):
        w = [0] * dim
        for i in range(dim):
            diag = 3 if i == 0 else 2                    # G00 = 2 + 1 = 3, G_ii = 2
            w[i] += diag * v[i]
            if i + 1 < dim:
                w[i] += v[i + 1]
                w[i + 1] += v[i]
        v = w
        Z.append(v[0])
    return Z


# =============================================================================
# Part E -- square-wave drive and Floquet map
# =============================================================================

def drive_generators(N, beta0, dbeta):
    """L1 (first half, s = +1) and L2 (second half)   [YY Eq. 1, E.2]."""
    L1 = build_generator(N, article_rates(beta0 - dbeta, beta0 + dbeta))
    L2 = build_generator(N, article_rates(beta0 + dbeta, beta0 - dbeta))
    return L1, L2


def propagate(L, P, t):
    """P(t) = exp(L t) P(0) with expm_multiply; never a dense exp   [E.1].

    expm_multiply uses NumPy's global random generator for norm estimates; fixing its seed
    (and restoring it) makes the result bitwise reproducible, as in tasep1_exact.py.
    """
    state = np.random.get_state()
    np.random.seed(0)
    out = spla.expm_multiply(L * t, P)
    np.random.set_state(state)
    return out


def propagate_grid(L, P, t_stop, num):
    """P at num equally spaced times 0 .. t_stop (endpoint included), one expm_multiply call."""
    state = np.random.get_state()
    np.random.seed(0)
    out = spla.expm_multiply(L, P, start=0.0, stop=t_stop, num=num, endpoint=True)
    np.random.set_state(state)
    return out


def floquet(N, beta0, dbeta, tau, n_phase=100):
    """Periodic state of M = exp(L2 tau/2) exp(L1 tau/2) and its phase-resolved averages   [E.2].

    Returns a dict with lambda (3 leading Floquet multipliers), P0 = P(t_0), the phase points
    t_i = i tau/n_phase (i = 0..n_phase-1), P(t_i), <n_k>(t_i), Delta_k^2(t_i), P(tau), P(tau/2).
    """
    L1, L2 = drive_generators(N, beta0, dbeta)
    size = L1.shape[0]

    def M(v):                                            # rightmost factor acts first
        return propagate(L2, propagate(L1, v, tau / 2), tau / 2)

    op = spla.LinearOperator((size, size), matvec=M, dtype=float)
    lam, vec = spla.eigs(op, k=3, which="LM", v0=np.ones(size))
    order = np.argsort(-np.abs(lam))
    lam, vec = lam[order], vec[:, order]
    assert abs(lam[0] - 1.0) < 1e-9, "E.2: leading Floquet multiplier is not 1"
    P0 = vec[:, 0].real / vec[:, 0].real.sum()           # periodic state, sum P = 1

    half = n_phase // 2                                  # switch of the generator at i = 50
    first = propagate_grid(L1, P0, tau / 2, half + 1)    # t_0 .. t_50
    second = propagate_grid(L2, first[-1], tau / 2, half + 1)   # t_50 .. t_100
    P_t = np.vstack([first[:-1], second[:-1]])           # t_0 .. t_99
    tau_sites = site_values(N)
    n1, n2 = (tau_sites == 1).sum(axis=1), (tau_sites == 2).sum(axis=1)
    m1, m2 = P_t @ n1, P_t @ n2
    var1, var2 = P_t @ n1 ** 2 - m1 ** 2, P_t @ n2 ** 2 - m2 ** 2
    return {
        "lambda": lam, "P0": P0, "t": np.arange(n_phase) * tau / n_phase, "P_t": P_t,
        "n1": m1, "n2": m2, "var1": var1, "var2": var2,
        "P_half": first[-1], "P_period": second[-1], "L1": L1,
        "spread": np.sqrt(np.sum(var1 + var2) / n_phase),          # Delta-bar   [E.3]
    }


def floquet_schedule(N, pieces, times):
    """Periodic state of a piecewise-constant drive and P(c, t_j) at chosen times
    [DRIVEN_2SPECIES.md B.3; E.2 generalised].

    pieces: [(d_k, beta1_k, beta2_k), ...] in time order from t = 0 (all other rates 1);
    tau = sum d_k. Floquet map M = exp(L_K d_K) ... exp(L_1 d_1) (rightmost acts first),
    periodic state = eigenvector of M with eigenvalue 1, as in floquet(). P(t_j) for
    0 <= t_j < tau is propagated from the start of the piece that contains t_j.
    Returns a dict with lambda, P0, tau, t (= times), P_t (one row per time), P_period.
    """
    gens = [build_generator(N, article_rates(b1, b2)) for _, b1, b2 in pieces]
    durs = [float(d) for d, _, _ in pieces]
    size = gens[0].shape[0]

    def M(v):                                            # piece 1 acts first
        for L, d in zip(gens, durs):
            v = propagate(L, v, d)
        return v

    op = spla.LinearOperator((size, size), matvec=M, dtype=float)
    lam, vec = spla.eigs(op, k=3, which="LM", v0=np.ones(size))
    order = np.argsort(-np.abs(lam))
    lam, vec = lam[order], vec[:, order]
    assert abs(lam[0] - 1.0) < 1e-9, "B.3: leading Floquet multiplier is not 1"
    P0 = vec[:, 0].real / vec[:, 0].real.sum()           # periodic state, sum P = 1

    starts = np.concatenate([[0.0], np.cumsum(durs)])    # piece k covers [starts[k], starts[k+1])
    at_start = [P0]                                      # P at the start of every piece
    for L, d in zip(gens, durs):
        at_start.append(propagate(L, at_start[-1], d))
    P_t = []
    for t in times:
        if not 0.0 <= t < starts[-1]:
            raise ValueError(f"time {t} outside [0, tau)")
        k = int(np.searchsorted(starts, t, side="right")) - 1
        dt = t - starts[k]
        P_t.append(at_start[k].copy() if dt == 0.0 else propagate(gens[k], at_start[k], dt))
    return {"lambda": lam, "P0": P0, "tau": starts[-1], "t": np.asarray(times, float),
            "P_t": np.array(P_t), "P_period": at_start[-1]}


def lobe_areas(x, y):
    """Signed areas of the two lobes of the closed curve (x_i, y_i), i = 0..n-1   [E.3].

    The lobes are separated by the self-intersections on the diagonal x = y: find the two
    cyclic sign changes of d = x - y, interpolate linearly for the crossing points, close
    each arc with its two crossings and take the shoelace area. Returns (A1, A2, crossings).
    """
    n = len(x)
    d = x - y
    cross = []                                           # (index i, fraction f, point)
    for i in range(n):
        j = (i + 1) % n
        if d[i] == 0.0 or d[i] * d[j] < 0.0:
            f = d[i] / (d[i] - d[j])
            cross.append((i, f, (x[i] + f * (x[j] - x[i]), y[i] + f * (y[j] - y[i]))))
    assert len(cross) == 2, f"E.3: expected 2 diagonal crossings, found {len(cross)}"

    def arc(a, b):                                       # crossing a -> points -> crossing b
        pts = [a[2]]
        i = (a[0] + 1) % n
        while True:
            pts.append((x[i], y[i]))
            if i == b[0]:
                break
            i = (i + 1) % n
        pts.append(b[2])
        return np.array(pts)

    def shoelace(pts):
        xs, ys = pts[:, 0], pts[:, 1]
        return 0.5 * np.sum(xs * np.roll(ys, -1) - np.roll(xs, -1) * ys)

    A1 = shoelace(arc(cross[0], cross[1]))
    A2 = shoelace(arc(cross[1], cross[0]))
    return A1, A2, [c[0] for c in cross]


# =============================================================================
# Output
# =============================================================================

def write_csv(path, header_lines, column_names, columns):
    """Plain CSV: '#' header lines (program, version, parameters), then a column-name row."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write(f"# program: {PROGRAM} version {VERSION}\n")
        for line in header_lines:
            f.write(f"# {line}\n")
        f.write(",".join(column_names) + "\n")
        for row in zip(*columns):
            # repr(float) is the shortest string that reads back to the identical double
            f.write(",".join(repr(float(v)) if isinstance(v, (float, np.floating)) else str(v)
                             for v in row) + "\n")


METHOD_SS = ("method: B.3 uniformised power iteration, stop when the estimated L1 tail "
             "d r/(1-r) < 1e-14 (r = median of the last 5 step ratios)")


def rates_header(r):
    return [f"alpha1 = {r.alpha1!r}, alpha2 = {r.alpha2!r}, beta1 = {r.beta1!r}, "
            f"beta2 = {r.beta2!r}, delta = {r.delta!r}, gamma1 = {r.gamma1!r}, "
            f"gamma2 = {r.gamma2!r}"]


def write_states_csv(N, beta, out):
    """TE3: every configuration with its exact stationary probability."""
    r = article_rates(beta, beta)
    L = build_generator(N, r)
    P, iters = steady_state(L)
    tau = site_values(N)
    write_csv(out, [METHOD_SS,
                    f"N = {N}", *rates_header(r), f"iterations = {iters}",
                    f"max|LP| = {np.max(np.abs(L @ P)):.3e}",
                    "c = sum_i tau_i 3^(i-1); config = tau_1 ... tau_N (0 empty, 1, 2)"],
              ["c", "config", "n1", "n2", "P"],
              [list(range(3 ** N)), [config_string(c, N) for c in range(3 ** N)],
               list((tau == 1).sum(axis=1)), list((tau == 2).sum(axis=1)), list(P)])
    return out


def write_floquet_csv(N, beta0, dbeta, taus, out):
    """Part E reference: phase-resolved <n_k>(t_i) and Delta_k^2(t_i) for each tau (feeds TC2)."""
    header = ["method: E.2 Floquet map M = exp(L2 tau/2) exp(L1 tau/2), eigs on expm_multiply",
              f"N = {N}", f"beta0 = {beta0!r}, dbeta = {dbeta!r}, alpha1 = alpha2 = delta = "
              "gamma1 = gamma2 = 1", "first half-period: beta1 = beta0 - dbeta, "
              "beta2 = beta0 + dbeta; t_i = i tau/100",
              "eigs: k = 3, which = LM, v0 = ones; lambda1 = 1 asserted to 1e-9; "
              "expm_multiply with NumPy seed 0"]
    cols = [[] for _ in range(7)]
    for tau in taus:
        F = floquet(N, beta0, dbeta, tau)
        A1, A2, idx = lobe_areas(F["n1"], F["n2"])
        header.append(f"tau = {tau!r}: |lambda2| = {abs(F['lambda'][1]):.12e}, "
                      f"spread = {float(F['spread'])!r}, lobe areas = {float(A1)!r}, {float(A2)!r} "
                      f"(crossings after i = {idx[0]}, {idx[1]})")
        for i in range(len(F["t"])):
            for k, v in enumerate((tau, i, F["t"][i], F["n1"][i], F["n2"][i],
                                   F["var1"][i], F["var2"][i])):
                cols[k].append(v)
    write_csv(out, header, ["tau", "i", "t", "n1", "n2", "var_n1", "var_n2"], cols)
    return out


# =============================================================================
# Part C -- tests
# =============================================================================

TOL = 1e-12          # "exact at finite N" tolerance of Part C

RATE_SETS = {        # (alpha1, alpha2, beta1, beta2, delta, gamma1, gamma2)
    "article b=0.275": article_rates(0.275, 0.275),
    "article 0.175/0.375": article_rates(0.175, 0.375),
    "generic A": Rates(0.7, 1.3, 0.4, 0.9, 1.7, 0.6, 1.1),
    "generic B": Rates(2.0, 0.5, 1.0, 0.3, 0.8, 1.2, 0.9),
    "alpha2 = 0": Rates(1.0, 0.0, 0.275, 0.5, 1.0, 1.0, 1.0),
}


class TestTable:
    """Collects rows (test, expected, measured, pass/fail)."""

    def __init__(self):
        self.rows = []

    def add(self, name, expected, measured, passed):
        self.rows.append((name, expected, measured, "pass" if passed else "FAIL"))
        print(f"  {name}: {measured} [{'pass' if passed else 'FAIL'}]", flush=True)

    def n_fail(self):
        return sum(r[3] != "pass" for r in self.rows)

    def markdown(self):
        esc = lambda s: s.replace("|", "\\|")
        lines = ["| test | expected | measured | pass/fail |", "|---|---|---|---|"]
        lines += [f"| {esc(a)} | {esc(b)} | {esc(c)} | {d} |" for a, b, c, d in self.rows]
        return "\n".join(lines)


def same_digits(x, ref, decimals):
    """True if x, rounded to the printed decimals of ref, equals ref (printed-value test)."""
    return round(float(x), decimals) == ref


def test_E1(T):
    worst = 0.0
    for name, r in RATE_SETS.items():
        for N in (1, 2, 4, 6, 8):
            L = build_generator(N, r)
            worst = max(worst, np.max(np.abs(np.asarray(L.sum(axis=0)))))
    T.add("E1 column sums of L (N=1..8, 5 rate sets)", f"<= {TOL:.0e}", f"{worst:.1e}",
          worst <= TOL)
    ok = all(build_generator(N, RATE_SETS["generic A"]).nnz == 3 ** (N - 1) * (N + 6)
             for N in range(1, 11))
    T.add("E1b nnz(L) = 3^(N-1)(N+6), N=1..10", "exact", "equal" if ok else "differs", ok)


def test_E2(T):
    worst = 0.0
    for r in RATE_SETS.values():
        for N in range(1, 6):
            worst = max(worst, np.max(np.abs(build_generator(N, r).toarray()
                                             - build_generator_naive(N, r))))
    T.add("E2 naive vs fast generator (N=1..5, 5 rate sets)", "exactly 0", f"{worst:.1e}",
          worst == 0.0)


def test_E3_E4(T):
    worst_sum = worst_res = worst_bond = 0.0
    min_P = np.inf
    for r in RATE_SETS.values():
        for N in (4, 6, 8):
            S = solve(N, r)
            P, L = S["P"], S["L"]
            worst_sum = max(worst_sum, abs(P.sum() - 1))
            min_P = min(min_P, P.min())
            worst_res = max(worst_res, np.max(np.abs(L @ P)))
            J1_all = np.concatenate([[S["J1_in"]], S["J1_bond"], [S["J1"]]])
            J2_all = np.concatenate([[S["J2_in"]], S["J2_bond"], [S["J2"]]])
            worst_bond = max(worst_bond, np.ptp(J1_all), np.ptp(J2_all))
    T.add("E3 |sum P - 1| (N=4,6,8, 5 rate sets)", f"<= {TOL:.0e}", f"{worst_sum:.1e}",
          worst_sum <= TOL)
    T.add("E3 min P", ">= -1e-14", f"{min_P:.2e}", min_P >= -1e-14)
    T.add("E3 max|LP|", f"<= {TOL:.0e}", f"{worst_res:.1e}", worst_res <= TOL)
    T.add("E4 entry = bond = exit current, both species", f"<= {TOL:.0e}", f"{worst_bond:.1e}",
          worst_bond <= TOL)


def test_E5_E6(T):
    worst5 = worst6 = 0.0
    for alpha, delta in [(1, 1), (2, 1), (0.6, 0.7), (1, 1.5)]:
        r = Rates(alpha, alpha, 1.0, 1.0, delta, 1.0, 1.0)
        for N in range(2, 9):
            S = solve(N, r)
            J_mp = J_matrix_product(N, alpha, delta)
            worst5 = max(worst5, abs(S["J1"] - J_mp), abs(S["J2"] - J_mp))
            if alpha == 1 and delta == 1:
                worst6 = max(worst6, abs(S["J1"] - (N + 1) / (2 * (2 * N + 1))))
    T.add("E5 beta=1: J vs delta Z_{N-1}/Z_N (N=2..8, 4 (alpha,delta))", "<= 1e-13",
          f"{worst5:.1e}", worst5 <= 1e-13)
    T.add("E6 beta=alpha=delta=1: J vs (N+1)/(2(2N+1)), N=2..8", "<= 1e-13",
          f"{worst6:.1e}", worst6 <= 1e-13)
    Z = Z_integer(8)
    ok = all(Z[n] == comb(2 * n + 1, n) for n in range(1, 9)) and all(
        Fraction(Z[n - 1], Z[n]) == Fraction(n + 1, 2 * (2 * n + 1)) for n in range(2, 9))
    T.add("E6b integer Z_N = C(2N+1,N), Z_{N-1}/Z_N = (N+1)/(2(2N+1))", "exact",
          "equal" if ok else "differs", ok)
    big = max(abs(J_matrix_product(5, 1.0, d) - solve(5, Rates(1, 1, 1, 1, d, 1, 1))["J1"])
              for d in (2.5, 3.0))
    T.add("A.1 caveat: complex b at delta = 2.5, 3 (N=5)", "<= 1e-13", f"{big:.1e}",
          big <= 1e-13)


def test_E7(T):
    worst_J = worst_rho = worst_n2 = 0.0
    for N in (4, 6, 8):
        r = Rates(1.0, 0.0, 0.275, 0.275, 1.0, 1.0, 1.0)
        S = solve(N, r)
        worst_J = max(worst_J, abs(S["J1"] - t1.current(N, 1.0, 0.275)))
        worst_rho = max(worst_rho, np.max(np.abs(S["rho1"] - t1.density_profile(N, 1.0, 0.275))))
        worst_n2 = max(worst_n2, S["n2"])
    T.add("E7 alpha2=0: J vs one-species DEHP (N=4,6,8)", "<= 1e-13", f"{worst_J:.1e}",
          worst_J <= 1e-13)
    T.add("E7 alpha2=0: rho1(i) vs one-species profile", "<= 1e-13", f"{worst_rho:.1e}",
          worst_rho <= 1e-13)
    T.add("E7 alpha2=0: <n2>", "<= 1e-13", f"{worst_n2:.1e}", worst_n2 <= 1e-13)


def test_E8(T):
    """alpha = 1e6: power iteration is too stiff here (Omega ~ 1e6), so sparse LU   [B.3]."""
    worst = 0.0
    for beta, delta in [(0.275, 1.0), (0.6, 1.0), (0.3, 0.7), (1.0, 1.5)]:
        for N in (4, 6, 8):
            r = Rates(1e6, 1e6, beta, beta, delta, 1.0, 1.0)
            S = solve(N, r, method="lu")
            J_ref = delta * t1.current(N, beta / delta, beta / delta)
            worst = max(worst, abs(S["J1"] - J_ref) / J_ref, abs(S["J2"] - J_ref) / J_ref)
    T.add("E8 alpha=1e6 vs delta J_1sp(beta/delta), N=4,6,8 (sparse LU)", "rel <= 1e-6",
          f"{worst:.1e}", worst <= 1e-6)


def test_E9(T):
    worst = 0.0
    for r in [article_rates(0.275, 0.275), article_rates(0.6, 0.6),
              Rates(0.8, 0.8, 0.4, 0.4, 1.7, 1.0, 1.0), Rates(1.3, 1.3, 0.9, 0.9, 0.5, 0.7, 0.7)]:
        for N in (4, 6, 8):
            S = solve(N, r)
            P, perm = S["P"], cp_permutation(N)
            worst = max(worst, np.max(np.abs(P - P[perm])), abs(S["n1"] - S["n2"]),
                        abs(S["J1"] - S["J2"]), np.max(np.abs(S["rho2"] - S["rho1"][::-1])))
    T.add("E9 CP symmetry at beta1=beta2 (P, <n>, J, rho; N=4,6,8)", f"<= {TOL:.0e}",
          f"{worst:.1e}", worst <= TOL)
    ok = all(np.array_equal(cp_permutation(N)[cp_permutation(N)], np.arange(3 ** N))
             for N in (1, 2, 5))
    r = RATE_SETS["generic A"]
    rs = Rates(r.alpha2, r.alpha1, r.beta2, r.beta1, r.delta, r.gamma2, r.gamma1)
    perm = cp_permutation(5)
    L, Ls = build_generator(5, r).toarray(), build_generator(5, rs).toarray()
    diff = L[np.ix_(perm, perm)] - Ls
    off = np.max(np.abs(diff - np.diag(np.diag(diff))))
    dia = np.max(np.abs(np.diag(diff)))      # escape rates summed in another order: ~1 ulp
    T.add("E9b S^2 = 1; S L(r) S = L(swapped r), off-diagonal (generic rates, N=5)",
          "exactly 0", f"{off:.1e}", ok and off == 0.0)
    T.add("E9b same, diagonal (summation order differs)", "<= 1e-15", f"{dia:.1e}", dia <= 1e-15)


def test_E13(T):
    """alpha = beta = 1, delta = 2: D and E commute (EFGM, below Eq. 2.14), product measure,
    here the uniform one, P(c) = 3^-N exactly   [A.1 note, Part C]."""
    worst_Lu = worst_P = 0.0
    for N in (2, 4, 6, 8):
        r = Rates(1.0, 1.0, 1.0, 1.0, 2.0, 1.0, 1.0)
        L = build_generator(N, r)
        u = np.full(3 ** N, 3.0 ** -N)
        worst_Lu = max(worst_Lu, np.max(np.abs(L @ u)))
        worst_P = max(worst_P, np.max(np.abs(steady_state(L)[0] - u)))
    T.add("E13 delta=2, alpha=beta=1: ||L u||, u = 3^-N (N=2,4,6,8)", "<= 1e-15",
          f"{worst_Lu:.1e}", worst_Lu <= 1e-15)
    T.add("E13 ||P - u|| (power iteration)", "<= 1e-14", f"{worst_P:.1e}", worst_P <= 1e-14)
    L = build_generator(6, Rates(1.0, 1.0, 1.0, 1.0, 2.01, 1.0, 1.0))
    off = np.max(np.abs(L @ np.full(3 ** 6, 3.0 ** -6)))
    T.add("E13 control: delta = 2.01 is not uniform (N=6)", "||L u|| >> 1e-15", f"{off:.1e}",
          off > 1e-6)


def test_E10(T):
    worst = 0.0
    for r in (RATE_SETS["article b=0.275"], RATE_SETS["article 0.175/0.375"],
              RATE_SETS["generic A"]):
        for N in (4, 6, 8):
            L = build_generator(N, r)
            worst = max(worst, np.max(np.abs(steady_state(L)[0] - steady_state_lu(L))))
    T.add("E10 power iteration vs sparse LU (N=4,6,8, 3 rate sets)", "<= 1e-13",
          f"{worst:.1e}", worst <= 1e-13)


def test_E11(T):
    D1 = {4: (0.143171791569, 1.658273974923), 6: (0.148156268043, 2.401433699944),
          8: (0.151080895760, 3.114500471772)}
    D2 = {4: (0.136228052069, 0.092067580223, 2.814360179186, 0.676525755173),
          6: (0.140748375888, 0.087661832977, 4.385804223921, 0.834395158116),
          8: (0.142701073360, 0.085123080243, 5.999183488551, 0.984625821307)}
    D3 = {4: 0.201296138899, 6: 0.200101836447, 8: 0.199689232618}
    worst = 0.0
    for N, (J, n) in D1.items():
        S = solve(N, article_rates(0.275, 0.275))
        worst = max(worst, abs(S["J1"] - J), abs(S["J2"] - J), abs(S["n1"] - n), abs(S["n2"] - n))
        if N == 6:
            S6 = S
        if N == 4:
            S4 = S
    for N, vals in D2.items():
        S = solve(N, article_rates(0.175, 0.375))
        worst = max(worst, *(abs(S[k] - v) for k, v in zip(("J1", "J2", "n1", "n2"), vals)))
    for N, J in D3.items():
        worst = max(worst, abs(solve(N, Rates(1, 0, 0.275, 0.275, 1, 1, 1))["J1"] - J))
    states = {"000000": 3.086639051443e-04, "111111": 4.006436511843e-02,
              "222222": 4.006436511843e-02, "111222": 1.314187531570e-03,
              "222111": 5.516889189084e-03, "121212": 1.021205766752e-03}
    P6 = S6["P"]
    for s, p in states.items():
        c = sum(int(ch) * 3 ** i for i, ch in enumerate(s))
        worst = max(worst, abs(P6[c] - p))
    worst = max(worst, abs(P6.min() - 6.907644167069e-05))
    T.add("E11 Part D reference values (12-digit entries)", "<= 1e-10", f"{worst:.1e}",
          worst <= 1e-10)
    rho6 = [0.313093666, 0.333499804, 0.362141254, 0.400101473, 0.453847437, 0.538750066]
    rho4 = [0.336203512, 0.372450954, 0.428994813, 0.520624697]
    ok = (all(same_digits(x, v, 9) for x, v in zip(S6["rho1"], rho6))
          and all(same_digits(x, v, 9) for x, v in zip(S4["rho1"], rho4)))
    dev = max(np.max(np.abs(S6["rho1"] - rho6)), np.max(np.abs(S4["rho1"] - rho4)))
    T.add("E11 D.1 profiles rho1(i), N=4,6 (printed to 9 decimals)", "same 9 decimals",
          f"max dev {dev:.1e}", ok)
    # B.6 gap table and F.2 ln[P(0)/P(1)] (printed to 9 and 3 decimals)
    B6 = {4: (0.058395521, 0.275328756), 6: (0.031521271, 0.140367441),
          8: (0.019703091, 0.085068796)}
    ok = True
    dev = 0.0
    for N, (e1, e2) in B6.items():
        L = build_generator(N, article_rates(0.275, 0.275))
        E1, E2, _ = gaps(L)
        D1_, D2_, _ = gaps_dense(L)
        ok &= same_digits(E1, e1, 9) and same_digits(E2, e2, 9)
        dev = max(dev, abs(E1 - D1_), abs(E2 - D2_))
    T.add("B.6 E1, E2 (ARPACK) vs table, N=4,6,8 (9 decimals)", "same 9 decimals",
          "equal" if ok else "differs", ok)
    T.add("B.6 ARPACK vs dense eigvals, N=4,6,8", "<= 1e-10", f"{dev:.1e}", dev <= 1e-10)
    F2 = {4: 0.280, 6: 0.108, 8: 0.045}
    vals = {N: log_P0_over_P1(solve(N, article_rates(0.275, 0.275))["P"], N) for N in F2}
    ok = all(same_digits(vals[N], v, 3) for N, v in F2.items())
    T.add("F.2 ln[P(0)/P(1)], N=4,6,8 (3 decimals)", "0.280, 0.108, 0.045",
          ", ".join(f"{vals[N]:.3f}" for N in F2), ok)
    G7 = {4: 0.029165441, 5: 0.020182619, 6: 0.014670447, 8: 0.008577052, 10: 0.005491337}
    rates = {N: slowest_odd_rate(build_generator(N, article_rates(0.15, 0.15)), N)[0]
             for N in G7}
    ok = all(same_digits(rates[N], v, 9) for N, v in G7.items())
    T.add("G.1 F7 slowest CP-odd rate, beta=0.15, N=4,5,6,8,10 (9 decimals)",
          "Part G table", "equal" if ok else "differs", ok)


def test_E12(T):
    """Floquet at N = 6, beta0 = 0.275, dbeta = 0.1, tau = 10, 30, 60, 120   [E.2-E.4]."""
    E4 = {10: (7.381e-01, 2.441993, 2.234736, 2.400486, 2.580506, 2.408647),
          30: (3.965e-01, 2.422821, 1.877466, 2.471777, 2.965601, 2.342728),
          60: (1.041e-01, 2.351577, 1.448975, 2.658182, 3.464604, 2.148570),
          120: (5.927e-03, 2.191168, 1.010925, 3.257247, 4.113532, 1.591606)}
    N = 6
    lam_dev = per_dev = half_dev = sym_dev = 0.0
    table_ok = True
    S = cp_permutation(N)
    for tau, ref in E4.items():
        F = floquet(N, 0.275, 0.1, tau)
        lam_dev = max(lam_dev, abs(F["lambda"][0] - 1))
        per_dev = max(per_dev, np.max(np.abs(F["P_period"] - F["P0"])))
        half_dev = max(half_dev, np.max(np.abs(F["P_half"] - F["P0"][S])))
        sym_dev = max(sym_dev, np.max(np.abs(np.roll(F["n1"], -50) - F["n2"])))
        lam2 = float(f"{abs(F['lambda'][1]):.3e}")
        meas = (F["spread"], F["n1"][0], F["n1"][25], F["n1"][50], F["n1"][75])
        table_ok &= lam2 == ref[0] and all(same_digits(m, v, 6) for m, v in zip(meas, ref[1:]))
        if tau == 30:
            F30 = F
    T.add("E12 Floquet lambda1 = 1 (N=6, tau=10..120)", "<= 1e-9", f"{lam_dev:.1e}",
          lam_dev <= 1e-9)
    T.add("E12 max|P(tau) - P(0)|", f"<= {TOL:.0e}", f"{per_dev:.1e}", per_dev <= TOL)
    T.add("E12 max|P(tau/2) - S P(0)|", f"<= {TOL:.0e}", f"{half_dev:.1e}", half_dev <= TOL)
    T.add("E12 max|<n1>(t+tau/2) - <n2>(t)|", f"<= {TOL:.0e}", f"{sym_dev:.1e}", sym_dev <= TOL)
    T.add("E12 E.4 table (|lambda2| 4 digits, rest 6 decimals)", "same digits",
          "equal" if table_ok else "differs", table_ok)
    P_half_dense = sla.expm(F30["L1"].toarray() * 15.0) @ F30["P0"]
    dev = np.max(np.abs(propagate(F30["L1"], F30["P0"], 15.0) - P_half_dense))
    T.add("E12 expm_multiply vs dense expm (N=6, tau/2=15)", f"<= {TOL:.0e}", f"{dev:.1e}",
          dev <= TOL)
    areas = {}
    lobe_dev = 0.0
    for tau in (30, 120, 300):
        F = F30 if tau == 30 else floquet(N, 0.275, 0.1, tau)
        A1, A2, _ = lobe_areas(F["n1"], F["n2"])
        areas[tau] = abs(A1)
        lobe_dev = max(lobe_dev, abs(A1 + A2))
    ok = (same_digits(areas[30], 0.00529, 5) and same_digits(areas[120], 0.07879, 5)
          and same_digits(areas[300], 0.07944, 5))
    T.add("E.3 lobe areas |A| (tau=30,120,300; 5 decimals)", "0.00529, 0.07879, 0.07944",
          ", ".join(f"{areas[t]:.5f}" for t in (30, 120, 300)), ok)
    T.add("E.3 lobes equal and opposite: max|A1 + A2|", f"<= {TOL:.0e}", f"{lobe_dev:.1e}",
          lobe_dev <= TOL)


def test_E14(T):
    """floquet_schedule (DRIVEN_2SPECIES B.3) reproduces floquet() for the square wave:
    N = 6, beta0 = 0.275, dbeta = 0.1, tau = 10, 30, 60, 120, all 100 phase points."""
    N, b0, db = 6, 0.275, 0.1
    dev_P = dev_lam = 0.0
    for tau in (10, 30, 60, 120):
        F = floquet(N, b0, db, tau)
        G = floquet_schedule(N, [(tau / 2, b0 - db, b0 + db), (tau / 2, b0 + db, b0 - db)], F["t"])
        dev_P = max(dev_P, np.max(np.abs(G["P_t"] - F["P_t"])))
        dev_lam = max(dev_lam, np.max(np.abs(G["lambda"] - F["lambda"])))
    T.add("E14 floquet_schedule = floquet, square wave (N=6, tau=10..120): max|P(c,t_i)| diff",
          f"<= {TOL:.0e}", f"{dev_P:.1e}", dev_P <= TOL)
    T.add("E14 same: max|Floquet multipliers| diff (3 leading)", f"<= {TOL:.0e}",
          f"{dev_lam:.1e}", dev_lam <= TOL)


def run_tests(report_path=None):
    t0 = time.perf_counter()
    T = TestTable()
    print("Part B (E1-E4)"); test_E1(T); test_E2(T); test_E3_E4(T)
    print("Part A (E5-E8)"); test_E5_E6(T); test_E7(T); test_E8(T)
    print("Part C rest (E9-E11, E13)"); test_E9(T); test_E10(T); test_E11(T); test_E13(T)
    print("Part E (E12)"); test_E12(T)
    print("DRIVEN_2SPECIES B.3 (E14)"); test_E14(T)
    runtime = time.perf_counter() - t0
    n_fail = T.n_fail()
    print(f"\n{len(T.rows) - n_fail}/{len(T.rows)} passed, runtime {runtime:.1f} s")
    report_path = report_path or os.path.join(DATA_DIR, "test_report_exact2.md")
    os.makedirs(os.path.dirname(report_path), exist_ok=True)
    with open(report_path, "w", newline="\n") as f:
        f.write(f"# Test report: {PROGRAM} version {VERSION}\n\n")
        f.write(f"Specification: EXACT_2SPECIES.md, Part C. Generated "
                f"{time.strftime('%Y-%m-%d %H:%M:%S')}; runtime {runtime:.1f} s; "
                f"NumPy {np.__version__}, SciPy {__import__('scipy').__version__}.\n")
        f.write(f"One-species reference: tasep1_exact.py version {t1.VERSION} "
                f"(1) One-Species TASEP Exact).\n\n")
        f.write(T.markdown() + "\n\n")
        f.write(f"{len(T.rows) - n_fail}/{len(T.rows)} passed.\n\n")
        f.write("Notes. Steady states use uniformised power iteration (B.3), except E8 "
                "(alpha = 1e6) and the E10 reference, which use sparse LU: at alpha = 1e6 the "
                "uniformisation constant is ~1e6 while the slow modes are O(1), so the "
                "otherwise excellent power iteration would need ~1e6 sweeps (a stiff "
                "problem). Power-iteration stopping rule: estimated L1 tail d r/(1-r) < 1e-14, "
                "r = median of the last 5 step ratios (B.3, revised 2026-11-28); E10 tolerance "
                "1e-13 (revised the same day); guards of B.3 (start vector returned if ||LP||_inf <= "
                "1e-15; raise when stalled or r > 0.9999). E9b is an extra check, not in the "
                "specification. "
                "Values that the specification prints with fewer than 12 digits are tested by "
                "rounding to the printed digits.\n")
    print(f"wrote {report_path}")
    return n_fail


# =============================================================================
# Command line
# =============================================================================

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--test", action="store_true", help="run all Part C checks")
    ap.add_argument("--states", action="store_true", help="TE3: all exact P(c)")
    ap.add_argument("--floquet", action="store_true", help="Part E periodic state")
    ap.add_argument("values", nargs="*", type=float)
    ap.add_argument("--alpha1", type=float, default=1.0)
    ap.add_argument("--alpha2", type=float, default=1.0)
    ap.add_argument("--delta", type=float, default=1.0)
    ap.add_argument("--out", default=None, help="output path (default: data/...)")
    args = ap.parse_args(argv)
    v = args.values

    if args.test:
        return 1 if run_tests(args.out) else 0
    if args.states and len(v) == 2:
        N, beta = int(v[0]), v[1]
        out = args.out or os.path.join(DATA_DIR, f"TE3_exact_P_N{N}_b{beta:g}.csv")
        print(f"wrote {write_states_csv(N, beta, out)}")
        return 0
    if args.floquet and len(v) >= 4:
        N, beta0, dbeta, taus = int(v[0]), v[1], v[2], v[3:]
        out = args.out or os.path.join(DATA_DIR, f"E4_floquet_N{N}_db{dbeta:.3f}.csv")
        print(f"wrote {write_floquet_csv(N, beta0, dbeta, taus, out)}")
        return 0
    if len(v) == 3:
        N = int(v[0])
        r = Rates(args.alpha1, args.alpha2, v[1], v[2], args.delta, 1.0, 1.0)
        L = build_generator(N, r)
        P, iters = steady_state(L)
        S = observables(P, N, r)
        out = args.out or os.path.join(DATA_DIR, f"steady_N{N}_b{v[1]:g}_{v[2]:g}.csv")
        write_csv(out, [METHOD_SS,
                        f"N = {N}", *rates_header(r), f"iterations = {iters}",
                        f"J1 = {S['J1']!r}, J2 = {S['J2']!r}",
                        f"<n1> = {S['n1']!r}, <n2> = {S['n2']!r}"],
                  ["i", "rho1", "rho2", "hole"],
                  [list(range(1, N + 1)), list(S["rho1"]), list(S["rho2"]), list(S["hole"])])
        print(f"J1 = {S['J1']:.15g}  J2 = {S['J2']:.15g}  <n1> = {S['n1']:.15g}  "
              f"<n2> = {S['n2']:.15g}\nwrote {out}")
        return 0
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
