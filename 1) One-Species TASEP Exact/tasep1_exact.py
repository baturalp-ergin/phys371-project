"""
tasep1_exact.py -- exact results for the one-species open TASEP (teaching version).

Specification: EXACT_1SPECIES.md, Parts A (Derrida closed forms), B (master equation),
C (tests) and F (transient). Python 3 + NumPy + SciPy.

Model (Part 0): N sites, entry at site 1 with rate alpha, hop i -> i+1 with rate 1,
exit at site N with rate beta. Time in units of the inverse hop rate.

Usage (command line or Spyder "Run with arguments"):
  python tasep1_exact.py --test
        run every check of Parts C and F and print the pass/fail table
  python tasep1_exact.py N alpha beta [--out file.csv]
        print the exact current J and write the exact profile rho_i to a CSV
  python tasep1_exact.py --transient N alpha beta t_max n_times [--out file.csv]
        write rho_i(t) and <n>(t) from an empty lattice (Part F, reference for K13)
"""

import argparse
import os
import sys
import time
from fractions import Fraction
from math import factorial

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import gammaln, logsumexp

PROGRAM = "tasep1_exact.py"
VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")


# =============================================================================
# Part A -- closed-form results (Derrida, Evans, Hakim, Pasquier 1993)
# All large numbers are handled as logarithms (A.5): Z_N overflows for N ~ few hundred.
# =============================================================================

def log_ballot(n, p):
    """log B_{n,p}, B_{n,p} = p (2n-1-p)! / (n! (n-p)!), 1 <= p <= n   [A.1, DEHP (39)].

    n and p may be integers or integer arrays; factorials via log-Gamma: k! = Gamma(k+1).
    """
    n = np.asarray(n, dtype=float)
    p = np.asarray(p, dtype=float)
    return np.log(p) + gammaln(2 * n - p) - gammaln(n + 1) - gammaln(n - p + 1)


def log_inner_sums(N, alpha, beta):
    """log S_p for p = 0..N, with S_p = sum_{q=0}^{p} alpha^(-q) beta^(-(p-q))   [A.1].

    The sum form needs no special case at alpha = beta. S_p does not depend on n,
    so it is computed once and reused for every Z_n.
    """
    log_a, log_b = np.log(alpha), np.log(beta)
    log_S = np.empty(N + 1)
    for p in range(N + 1):
        q = np.arange(p + 1)
        log_S[p] = logsumexp(-q * log_a - (p - q) * log_b)   # log-sum-exp of positive terms
    return log_S


def log_Z_all(N, alpha, beta):
    """log Z_n for n = 0..N, Z_n = sum_{p=1}^{n} B_{n,p} S_p, Z_0 = 1   [A.1, DEHP (39)]."""
    log_S = log_inner_sums(N, alpha, beta)
    log_Z = np.zeros(N + 1)                       # log Z_0 = log 1 = 0
    for n in range(1, N + 1):
        p = np.arange(1, n + 1)
        log_Z[n] = logsumexp(log_ballot(n, p) + log_S[p])
    return log_Z


def current(N, alpha, beta, log_Z=None):
    """Exact steady-state current J_N = Z_{N-1} / Z_N   [A.2, DEHP (57)]."""
    if log_Z is None:
        log_Z = log_Z_all(N, alpha, beta)
    return np.exp(log_Z[N - 1] - log_Z[N])


def density_profile(N, alpha, beta, log_Z=None):
    """Exact density profile; returns rho with rho[i-1] = rho_i, i = 1..N   [A.3].

    For 1 <= i <= N-1 (DEHP (43)-(44), BE (3.65)):
      rho_i = sum_{n=1}^{N-i} B_{n,1} Z_{N-n}/Z_N
              + (Z_{i-1}/Z_N) sum_{p=1}^{N-i} B_{N-i,p} beta^(-(p+1))
    and rho_N = Z_{N-1} / (beta Z_N).
    """
    if log_Z is None:
        log_Z = log_Z_all(N, alpha, beta)
    log_b = np.log(beta)
    rho = np.empty(N)
    for i in range(1, N):
        m = N - i                                         # number of sites right of i
        n = np.arange(1, m + 1)
        term1 = np.sum(np.exp(log_ballot(n, 1) + log_Z[N - n] - log_Z[N]))  # B_{n,1} = Catalan
        p = np.arange(1, m + 1)
        log_term2 = (log_Z[i - 1] - log_Z[N]
                     + logsumexp(log_ballot(m, p) - (p + 1) * log_b))
        rho[i - 1] = term1 + np.exp(log_term2)
    rho[N - 1] = np.exp(log_Z[N - 1] - log_b - log_Z[N])  # last site
    return rho


def bulk_sites(N):
    """1-based sites of the 'middle third', i = ceil(N/3) .. floor(2N/3) (spec, Part E PE2).

    For N < 3 the middle third is empty; all sites are used instead.
    """
    lo, hi = -(-N // 3), (2 * N) // 3
    if hi < lo:
        lo, hi = 1, N
    return np.arange(lo, hi + 1)


def bulk_density(rho):
    """Average of rho_i over the middle third of the lattice (used for the phase diagram)."""
    N = len(rho)
    return float(np.mean(rho[bulk_sites(N) - 1]))


def large_N_limits(alpha, beta):
    """N -> infinity current and bulk density, table A.4 (DEHP (58)-(66))."""
    if alpha >= 0.5 and beta >= 0.5:
        return 0.25, 0.5                         # maximal current (MC)
    if alpha < beta:
        return alpha * (1 - alpha), alpha        # low density (LD)
    if beta < alpha:
        return beta * (1 - beta), 1 - beta       # high density (HD)
    return alpha * (1 - alpha), 0.5              # coexistence line alpha = beta < 1/2:
                                                 # linear profile, its average is 1/2


# ---- Exact rational arithmetic (A.5 cross-check of the log version) ----------------------

def ballot_exact(n, p):
    """B_{n,p} as an exact integer (Fraction)   [A.1]."""
    return Fraction(p * factorial(2 * n - 1 - p), factorial(n) * factorial(n - p))


def Z_exact_all(N, alpha, beta):
    """Z_n for n = 0..N in exact rational arithmetic; alpha, beta must be Fractions."""
    S = [sum(alpha ** (-q) * beta ** (-(p - q)) for q in range(p + 1)) for p in range(N + 1)]
    Z = [Fraction(1)]
    for n in range(1, N + 1):
        Z.append(sum(ballot_exact(n, p) * S[p] for p in range(1, n + 1)))
    return Z


def profile_exact(N, alpha, beta):
    """(J, [rho_1..rho_N]) in exact rational arithmetic, same formulas as A.2-A.3."""
    Z = Z_exact_all(N, alpha, beta)
    rho = []
    for i in range(1, N):
        m = N - i
        term1 = sum(ballot_exact(n, 1) * Z[N - n] for n in range(1, m + 1)) / Z[N]
        term2 = Z[i - 1] / Z[N] * sum(ballot_exact(m, p) * beta ** (-(p + 1))
                                      for p in range(1, m + 1))
        rho.append(term1 + term2)
    rho.append(Z[N - 1] / (beta * Z[N]))
    return Z[N - 1] / Z[N], rho


# =============================================================================
# Part B -- master equation for small N (independent of Part A)
# Configuration c = sum_i tau_i 2^(i-1): site i is bit (i-1) of the integer c.
# =============================================================================

def transitions(c, N, alpha, beta):
    """All allowed moves out of configuration c: list of (target, rate)   [B.1, rules of Part 0]."""
    moves = []
    if not (c & 1):                                   # site 1 empty -> entry, rate alpha
        moves.append((c | 1, alpha))
    for i in range(1, N):                             # bond (i, i+1): bits i-1 and i
        if (c >> (i - 1)) & 1 and not (c >> i) & 1:   # 1 0 -> 0 1, rate 1
            moves.append((c ^ (1 << (i - 1)) ^ (1 << i), 1.0))
    if (c >> (N - 1)) & 1:                            # site N occupied -> exit, rate beta
        moves.append((c ^ (1 << (N - 1)), beta))
    return moves


def build_generator(N, alpha, beta):
    """Sparse generator L, dP/dt = L P: L[c',c] = rate(c->c'), L[c,c] = -sum rates   [B.1]."""
    rows, cols, vals = [], [], []
    for c in range(2 ** N):
        escape = 0.0
        for target, rate in transitions(c, N, alpha, beta):
            rows.append(target); cols.append(c); vals.append(rate)
            escape += rate
        rows.append(c); cols.append(c); vals.append(-escape)   # columns sum to zero
    return sp.csc_matrix((vals, (rows, cols)), shape=(2 ** N, 2 ** N))


def occupation_matrix(N):
    """tau[c, i-1] = occupation of site i in configuration c (0 or 1)."""
    c = np.arange(2 ** N)[:, None]
    return ((c >> np.arange(N)[None, :]) & 1).astype(float)


def steady_state(L):
    """Solve L P = 0 with sum P = 1: last row of L replaced by ones, rhs = e_last   [B.2]."""
    n = L.shape[0]
    A = L.tolil()
    A[n - 1, :] = np.ones(n)
    rhs = np.zeros(n)
    rhs[-1] = 1.0
    return spla.spsolve(A.tocsc(), rhs)


def master_observables(N, alpha, beta):
    """Steady state of the master equation and its observables   [B.2-B.3].

    Returns a dict with P (all 2^N configurations), rho, J_exit = beta rho_N,
    J_entry = alpha (1 - rho_1), P_n (particle-number distribution) and the B.2 checks.
    """
    L = build_generator(N, alpha, beta)
    P = steady_state(L)
    tau = occupation_matrix(N)
    rho = P @ tau                                         # rho_i = sum_c tau_i(c) P(c)
    n_of_c = tau.sum(axis=1).astype(int)
    P_n = np.bincount(n_of_c, weights=P, minlength=N + 1)
    return {
        "P": P, "rho": rho, "P_n": P_n,
        "J_exit": beta * rho[N - 1], "J_entry": alpha * (1 - rho[0]),
        "residual": np.max(np.abs(L @ P)), "min_P": P.min(), "sum_P": P.sum(),
    }


def slowest_eigenvalue(L):
    """lambda_1: eigenvalue of L closest to zero after the zero eigenvalue   [B.4, F.2].

    Dense diagonalisation, fine for N <= 12.
    """
    ev = np.linalg.eigvals(L.toarray())
    ev = ev[np.argsort(-ev.real)]          # ev[0] ~ 0 (steady state), ev[1] = lambda_1
    return ev[1]


# =============================================================================
# Part F -- transient P(t) = exp(L t) P(0) (reference for the simulated time, test K13)
# =============================================================================

def transient(N, alpha, beta, t_max, n_times, P0=None):
    """P(t) on t = linspace(0, t_max, n_times), from P0 (default: empty lattice)   [F.1].

    Uses expm_multiply (action of the matrix exponential; no dense exp(L t)).
    Returns t, P_t [n_times x 2^N], rho_t [n_times x N], n_mean_t [n_times].
    """
    L = build_generator(N, alpha, beta)
    if P0 is None:
        P0 = np.zeros(2 ** N)
        P0[0] = 1.0                          # c = 0: empty lattice
    t = np.linspace(0.0, t_max, n_times)
    # expm_multiply estimates matrix norms with NumPy's global random generator; fixing its
    # seed (and restoring it afterwards) makes the result bitwise reproducible.
    state = np.random.get_state()
    np.random.seed(0)
    P_t = spla.expm_multiply(L, P0, start=0.0, stop=t_max, num=n_times, endpoint=True)
    np.random.set_state(state)
    rho_t = P_t @ occupation_matrix(N)       # rho_i(t) = sum_c tau_i(c) P(c,t)
    return t, P_t, rho_t, rho_t.sum(axis=1)


def rho_N1_analytic(t, alpha, beta):
    """N = 1 from empty: rho(t) = [alpha/(alpha+beta)] (1 - exp(-(alpha+beta) t))   [F.1]."""
    return alpha / (alpha + beta) * (1.0 - np.exp(-(alpha + beta) * t))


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
            f.write(",".join(repr(float(x)) if isinstance(x, float) else str(x) for x in row)
                    + "\n")


# =============================================================================
# Part C (and F) -- tests
# =============================================================================

TOL = 1e-12          # "exact at finite N" tolerance of Part C (~1e-12)
ROUNDOFF = 1e-13     # A6-A8: deviations below this are at the round-off floor (see report)


class TestTable:
    """Collects rows (test, expected, measured, pass/fail) and prints them."""

    def __init__(self):
        self.rows = []

    def add(self, name, expected, measured, passed):
        self.rows.append((name, expected, measured, "pass" if passed else "FAIL"))

    def show(self):
        w = [max(len(r[k]) for r in self.rows + [("test", "expected", "measured", "")])
             for k in range(3)]
        print(f"{'test':<{w[0]}} | {'expected':<{w[1]}} | {'measured':<{w[2]}} | result")
        for r in self.rows:
            print(f"{r[0]:<{w[0]}} | {r[1]:<{w[1]}} | {r[2]:<{w[2]}} | {r[3]}")
        n_fail = sum(r[3] != "pass" for r in self.rows)
        print(f"\n{len(self.rows) - n_fail}/{len(self.rows)} passed")
        return n_fail


def rel_err(a, b):
    return abs(a - b) / abs(b)


def test_fraction(T):
    """A.5: log version == exact rational arithmetic (J and every rho_i)."""
    worst = 0.0
    for a, b in [(Fraction(1, 5), Fraction(3, 5)), (Fraction(3, 5), Fraction(1, 5)),
                 (Fraction(4, 5), Fraction(4, 5)), (Fraction(1, 5), Fraction(1, 5)),
                 (Fraction(1, 3), Fraction(1, 2)), (Fraction(1), Fraction(1, 3))]:
        for N in (1, 2, 5, 10, 20, 40):
            J_ex, rho_ex = profile_exact(N, a, b)
            J = current(N, float(a), float(b))
            rho = density_profile(N, float(a), float(b))
            worst = max(worst, rel_err(J, float(J_ex)),
                        max(rel_err(r, float(re)) for r, re in zip(rho, rho_ex)))
    T.add("A.5 log vs Fraction (J, rho_i; N<=40)", f"rel < {TOL:.0e}", f"{worst:.1e}", worst < TOL)


def test_A1(T):
    """Z_1 = 1/a + 1/b; Z_2 = 1/a^2 + 1/(ab) + 1/b^2 + 1/a + 1/b   [DEHP (40)]."""
    worst_exact, worst_log = Fraction(0), 0.0
    for a, b in [(Fraction(1, 5), Fraction(3, 5)), (Fraction(2, 3), Fraction(1, 7)),
                 (Fraction(1), Fraction(1)), (Fraction(1, 2), Fraction(1, 2))]:
        Z1 = 1 / a + 1 / b
        Z2 = 1 / a**2 + 1 / (a * b) + 1 / b**2 + 1 / a + 1 / b
        Z = Z_exact_all(2, a, b)
        worst_exact = max(worst_exact, abs(Z[1] - Z1), abs(Z[2] - Z2))
        lZ = log_Z_all(2, float(a), float(b))
        worst_log = max(worst_log, rel_err(np.exp(lZ[1]), float(Z1)),
                        rel_err(np.exp(lZ[2]), float(Z2)))
    T.add("A1 Z_1, Z_2 polynomials (Fraction)", "0 exactly", str(worst_exact), worst_exact == 0)
    T.add("A1 Z_1, Z_2 polynomials (log)", f"rel < {TOL:.0e}", f"{worst_log:.1e}", worst_log < TOL)


def test_A2(T):
    """alpha = beta = 1: Z_N = Catalan C_{N+1}; J_N = (N+2)/[2(2N+1)]."""
    catalan = [2, 5, 14, 42, 132]
    Z = Z_exact_all(5, Fraction(1), Fraction(1))
    exact_ok = all(Z[N] == catalan[N - 1] for N in range(1, 6))
    T.add("A2 Z_N = 2,5,14,42,132 (Fraction)", "equal", "equal" if exact_ok else "differ", exact_ok)
    lZ = log_Z_all(400, 1.0, 1.0)
    worst_Z = max(rel_err(np.exp(lZ[N]), catalan[N - 1]) for N in range(1, 6))
    T.add("A2 Z_N = Catalan (log, N=1..5)", f"rel < {TOL:.0e}", f"{worst_Z:.1e}", worst_Z < TOL)
    worst_J = max(abs(np.exp(lZ[N - 1] - lZ[N]) - (N + 2) / (2 * (2 * N + 1)))
                  for N in range(1, 401))
    T.add("A2 J_N = (N+2)/[2(2N+1)], N=1..400", f"< {TOL:.0e}", f"{worst_J:.1e}", worst_J < TOL)


def test_A3(T):
    """alpha + beta = 1: rho_i = alpha for all i, J = alpha beta at every N."""
    worst = 0.0
    for a in (0.2, 0.35, 0.7):
        for N in (1, 2, 5, 10, 50, 100, 400):
            lZ = log_Z_all(N, a, 1 - a)
            rho = density_profile(N, a, 1 - a, lZ)
            worst = max(worst, abs(current(N, a, 1 - a, lZ) - a * (1 - a)),
                        np.max(np.abs(rho - a)))
    T.add("A3 alpha+beta=1: rho_i=alpha, J=alpha*beta", f"< {TOL:.0e}", f"{worst:.1e}", worst < TOL)


def test_A4(T):
    """alpha = beta = 1/2: Z_N = 4^N, so J = 1/4 at every N."""
    lZ = log_Z_all(400, 0.5, 0.5)
    N = np.arange(1, 401)
    worst_Z = np.max(np.abs(lZ[1:] - N * np.log(4)) / (N * np.log(4)))
    worst_J = np.max(np.abs(np.exp(lZ[:-1] - lZ[1:]) - 0.25))
    T.add("A4 alpha=beta=1/2: log Z_N = N log 4", f"rel < {TOL:.0e}", f"{worst_Z:.1e}", worst_Z < TOL)
    T.add("A4 alpha=beta=1/2: J = 1/4, N=1..400", f"< {TOL:.0e}", f"{worst_J:.1e}", worst_J < TOL)


def test_A5(T):
    """Particle-hole symmetry rho_i(alpha,beta) = 1 - rho_{N+1-i}(beta,alpha)   [DEHP (67)]."""
    worst = 0.0
    for a, b in [(0.2, 0.6), (0.3, 0.9), (0.75, 0.4), (0.2, 0.2)]:
        for N in (1, 2, 5, 10, 50, 100, 400):
            worst = max(worst, np.max(np.abs(density_profile(N, a, b)
                                             - (1 - density_profile(N, b, a)[::-1]))))
    T.add("A5 particle-hole symmetry", f"< {TOL:.0e}", f"{worst:.1e}", worst < TOL)


PHASE_POINTS = {"LD": (0.2, 0.6), "HD": (0.6, 0.2), "MC": (0.8, 0.8), "coex": (0.2, 0.2)}


def test_C1(T):
    """C.1: current conservation in Part A; Part A == Part B for N <= 12; B.2 checks."""
    points = list(PHASE_POINTS.values()) + [(1.0, 1 / 3), (0.3, 0.7), (1.0, 1.0)]
    worst_cons = 0.0
    for a, b in points:
        for N in (1, 2, 5, 12, 50, 100, 400):
            lZ = log_Z_all(N, a, b)
            J, rho = current(N, a, b, lZ), density_profile(N, a, b, lZ)
            worst_cons = max(worst_cons, abs(J - a * (1 - rho[0])), abs(J - b * rho[-1]))
    T.add("C.1 J = alpha(1-rho_1) = beta rho_N (A)", f"< {TOL:.0e}", f"{worst_cons:.1e}",
          worst_cons < TOL)

    worst_AB, worst_res, min_P, worst_sum, worst_BJ = 0.0, 0.0, 1.0, 0.0, 0.0
    for a, b in points:
        for N in range(1, 13):
            M = master_observables(N, a, b)
            worst_AB = max(worst_AB, abs(M["J_exit"] - current(N, a, b)),
                           np.max(np.abs(M["rho"] - density_profile(N, a, b))))
            worst_res = max(worst_res, M["residual"])
            min_P = min(min_P, M["min_P"])
            worst_sum = max(worst_sum, abs(M["sum_P"] - 1))
            worst_BJ = max(worst_BJ, abs(M["J_exit"] - M["J_entry"]))
    T.add("C.1 Part A == Part B (J, rho_i; N=1..12)", f"< {TOL:.0e}", f"{worst_AB:.1e}",
          worst_AB < TOL)
    T.add("B.2 residual max|L P|", "< 1e-10", f"{worst_res:.1e}", worst_res < 1e-10)
    T.add("B.2 min P", ">= -1e-14", f"{min_P:.1e}", min_P >= -1e-14)
    T.add("B.2 |sum P - 1|", f"< {TOL:.0e}", f"{worst_sum:.1e}", worst_sum < TOL)
    T.add("B.3 entry = exit current (Part B)", f"< {TOL:.0e}", f"{worst_BJ:.1e}", worst_BJ < TOL)


def shrinking(devs):
    """A6-A8 criterion: each deviation smaller than the previous one, unless both are
    already at the round-off floor (exponentially small corrections, LD/HD phases)."""
    return all(d2 < d1 or max(d1, d2) < ROUNDOFF for d1, d2 in zip(devs, devs[1:]))


def test_A6_A8(T, sizes=(50, 100, 200, 400)):
    """N -> infinity limits (table A.4): deviations must shrink as N grows."""
    for phase in ("LD", "HD", "MC"):
        a, b = PHASE_POINTS[phase]
        J_inf, rho_inf = large_N_limits(a, b)
        dJ, drho = [], []
        for N in sizes:
            lZ = log_Z_all(N, a, b)
            dJ.append(abs(current(N, a, b, lZ) - J_inf))
            drho.append(abs(bulk_density(density_profile(N, a, b, lZ)) - rho_inf))
        T.add(f"A6 |J_N - J_inf| {phase} N={sizes}", "shrinks",
              " ".join(f"{d:.1e}" for d in dJ), shrinking(dJ))
        T.add(f"A7 |rho_bulk - rho_inf| {phase}", "shrinks",
              " ".join(f"{d:.1e}" for d in drho), shrinking(drho))
    a, _ = PHASE_POINTS["coex"]
    d_lin, dJ = [], []
    for N in sizes:
        lZ = log_Z_all(N, a, a)
        x = np.arange(1, N + 1) / N
        rho = density_profile(N, a, a, lZ)
        d_lin.append(np.sqrt(np.mean((rho - (a + x * (1 - 2 * a))) ** 2)))   # RMS over sites
        dJ.append(abs(current(N, a, a, lZ) - a * (1 - a)))
    T.add("A6 |J_N - J_inf| coex", "shrinks", " ".join(f"{d:.1e}" for d in dJ), shrinking(dJ))
    T.add("A8 RMS(rho_i - linear) coex", "shrinks", " ".join(f"{d:.1e}" for d in d_lin),
          shrinking(d_lin))


def test_F(T):
    """Part F: normalisation, approach to the steady state, N = 1 analytic, decay rate."""
    # F.1 N = 1 analytic relaxation from an empty site
    worst = 0.0
    for a, b in [(0.6, 0.2), (0.3, 0.9), (1.0, 1.0)]:
        t, _, rho_t, _ = transient(1, a, b, 20.0, 201)
        worst = max(worst, np.max(np.abs(rho_t[:, 0] - rho_N1_analytic(t, a, b))))
    T.add("F.1 N=1 analytic rho(t)", f"< {TOL:.0e}", f"{worst:.1e}", worst < TOL)

    # F.1 normalisation and long-time limit; F.2 decay rate (N = 6, all phase points)
    worst_norm, worst_ss, worst_rate = 0.0, 0.0, 0.0
    N = 6
    for a, b in PHASE_POINTS.values():
        lam1 = slowest_eigenvalue(build_generator(N, a, b))
        rate = abs(lam1.real)
        t_max = 40.0 / rate                              # exp(-40) ~ 4e-18
        t, P_t, rho_t, _ = transient(N, a, b, t_max, 401)
        worst_norm = max(worst_norm, np.max(np.abs(P_t.sum(axis=1) - 1)))
        M = master_observables(N, a, b)
        worst_ss = max(worst_ss, np.max(np.abs(P_t[-1] - M["P"])))
        # F.2: late-time slope of log|rho_i(t) - rho_i(inf)| over the window 1e-9..1e-5
        for i in range(N):
            d = np.abs(rho_t[:, i] - M["rho"][i])
            w = (d > 1e-9) & (d < 1e-5)
            slope = np.polyfit(t[w], np.log(d[w]), 1)[0]
            worst_rate = max(worst_rate, abs(-slope - rate) / rate)
    T.add("F.1 |sum_c P(c,t) - 1| (N=6)", f"< {TOL:.0e}", f"{worst_norm:.1e}", worst_norm < TOL)
    T.add("F.1 P(t_max) -> Part B steady state", "< 1e-10", f"{worst_ss:.1e}", worst_ss < 1e-10)
    T.add("F.2 late decay rate vs |Re lambda_1|", "rel < 1e-3", f"{worst_rate:.1e}",
          worst_rate < 1e-3)


def run_tests():
    t0 = time.perf_counter()
    T = TestTable()
    test_fraction(T)
    test_A1(T); test_A2(T); test_A3(T); test_A4(T); test_A5(T)
    test_C1(T)
    test_A6_A8(T)
    test_F(T)
    n_fail = T.show()
    print(f"runtime: {time.perf_counter() - t0:.1f} s")
    return n_fail


# =============================================================================
# Command line
# =============================================================================

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--test", action="store_true", help="run all Part C and F checks")
    ap.add_argument("--transient", action="store_true", help="Part F: rho_i(t) from empty lattice")
    ap.add_argument("values", nargs="*", type=float, help="N alpha beta [t_max n_times]")
    ap.add_argument("--out", default=None, help="output CSV path (default: data/...)")
    args = ap.parse_args(argv)

    if args.test:
        return 1 if run_tests() else 0
    if len(args.values) < 3:
        ap.print_help()
        return 2
    N, alpha, beta = int(args.values[0]), args.values[1], args.values[2]
    params = [f"N = {N}", f"alpha = {alpha!r}", f"beta = {beta!r}"]

    if args.transient:
        t_max, n_times = args.values[3], int(args.values[4])
        t, _, rho_t, n_t = transient(N, alpha, beta, t_max, n_times)
        out = args.out or os.path.join(DATA_DIR, f"transient_N{N}_a{alpha:g}_b{beta:g}.csv")
        write_csv(out, ["method: Part F, P(t) = expm_multiply(L t) P(0), P(0) = empty lattice"]
                  + params + [f"t_max = {t_max!r}", f"n_times = {n_times}"],
                  ["t", "n_mean"] + [f"rho_{i}" for i in range(1, N + 1)],
                  [t, n_t] + [rho_t[:, i] for i in range(N)])
        print(f"wrote {out}")
        return 0

    log_Z = log_Z_all(N, alpha, beta)
    J, rho = current(N, alpha, beta, log_Z), density_profile(N, alpha, beta, log_Z)
    out = args.out or os.path.join(DATA_DIR, f"profile_N{N}_a{alpha:g}_b{beta:g}.csv")
    write_csv(out, ["method: Part A closed forms in log space (DEHP 1993)"] + params
              + [f"J = {J!r}", f"rho_bulk (sites {bulk_sites(N)[0]}..{bulk_sites(N)[-1]}) = "
                 f"{bulk_density(rho)!r}"],
              ["i", "rho"], [list(range(1, N + 1)), list(rho)])
    print(f"J = {J:.15g}   rho_bulk = {bulk_density(rho):.15g}\nwrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
