"""Exact results for the one-species open TASEP (compact version of
'1) One-Species TASEP Exact/tasep1_exact.py'; specification EXACT_1SPECIES.md, Parts A, B, C, F).

  python tasep1_exact.py --test
  python tasep1_exact.py N alpha beta [--out file.csv]
  python tasep1_exact.py --transient N alpha beta t_max n_times [--out file.csv]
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

PROGRAM = "tasep1_exact.py (compact)"
VERSION = "1.0"
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
PHASE_POINTS = {"LD": (0.2, 0.6), "HD": (0.6, 0.2), "MC": (0.8, 0.8), "coex": (0.2, 0.2)}


# ---- Part A: Derrida et al. (1993) closed forms, in logarithms ---------------------------

def log_ballot(n, p):
    n, p = np.asarray(n, dtype=float), np.asarray(p, dtype=float)
    return np.log(p) + gammaln(2 * n - p) - gammaln(n + 1) - gammaln(n - p + 1)


def log_Z_all(N, alpha, beta):
    """log Z_n, n = 0..N (DEHP 39)."""
    la, lb = np.log(alpha), np.log(beta)
    log_S = np.empty(N + 1)
    for p in range(N + 1):
        q = np.arange(p + 1)
        log_S[p] = logsumexp(-q * la - (p - q) * lb)
    log_Z = np.zeros(N + 1)
    for n in range(1, N + 1):
        p = np.arange(1, n + 1)
        log_Z[n] = logsumexp(log_ballot(n, p) + log_S[p])
    return log_Z


def current(N, alpha, beta, log_Z=None):
    log_Z = log_Z_all(N, alpha, beta) if log_Z is None else log_Z
    return np.exp(log_Z[N - 1] - log_Z[N])


def density_profile(N, alpha, beta, log_Z=None):
    """rho[i-1] = rho_i (DEHP 43-44)."""
    log_Z = log_Z_all(N, alpha, beta) if log_Z is None else log_Z
    lb = np.log(beta)
    rho = np.empty(N)
    for i in range(1, N):
        m = N - i
        n = np.arange(1, m + 1)
        term1 = np.sum(np.exp(log_ballot(n, 1) + log_Z[N - n] - log_Z[N]))
        p = np.arange(1, m + 1)
        rho[i - 1] = term1 + np.exp(log_Z[i - 1] - log_Z[N]
                                    + logsumexp(log_ballot(m, p) - (p + 1) * lb))
    rho[N - 1] = np.exp(log_Z[N - 1] - lb - log_Z[N])
    return rho


def bulk_sites(N):
    """Middle third, sites ceil(N/3)..floor(2N/3); all sites if N < 3."""
    lo, hi = -(-N // 3), (2 * N) // 3
    return np.arange(1, N + 1) if hi < lo else np.arange(lo, hi + 1)


def bulk_density(rho):
    return float(np.mean(rho[bulk_sites(len(rho)) - 1]))


def large_N_limits(alpha, beta):
    """(J_inf, rho_bulk_inf), table A.4; on the coexistence line the mean density is 1/2."""
    if alpha >= 0.5 and beta >= 0.5:
        return 0.25, 0.5
    if alpha < beta:
        return alpha * (1 - alpha), alpha
    if beta < alpha:
        return beta * (1 - beta), 1 - beta
    return alpha * (1 - alpha), 0.5


def ballot_exact(n, p):
    return Fraction(p * factorial(2 * n - 1 - p), factorial(n) * factorial(n - p))


def Z_exact_all(N, alpha, beta):
    S = [sum(alpha ** (-q) * beta ** (-(p - q)) for q in range(p + 1)) for p in range(N + 1)]
    return [Fraction(1)] + [sum(ballot_exact(n, p) * S[p] for p in range(1, n + 1))
                            for n in range(1, N + 1)]


def profile_exact(N, alpha, beta):
    Z = Z_exact_all(N, alpha, beta)
    rho = [sum(ballot_exact(n, 1) * Z[N - n] for n in range(1, N - i + 1)) / Z[N]
           + Z[i - 1] / Z[N] * sum(ballot_exact(N - i, p) * beta ** (-(p + 1))
                                   for p in range(1, N - i + 1))
           for i in range(1, N)]
    rho.append(Z[N - 1] / (beta * Z[N]))
    return Z[N - 1] / Z[N], rho


# ---- Part B: master equation, configuration c = sum_i tau_i 2^(i-1) ----------------------

def transitions(c, N, alpha, beta):
    moves = [(c | 1, alpha)] if not c & 1 else []
    moves += [(c ^ (1 << (i - 1)) ^ (1 << i), 1.0) for i in range(1, N)
              if (c >> (i - 1)) & 1 and not (c >> i) & 1]
    if (c >> (N - 1)) & 1:
        moves.append((c ^ (1 << (N - 1)), beta))
    return moves


def build_generator(N, alpha, beta):
    rows, cols, vals = [], [], []
    for c in range(2 ** N):
        escape = 0.0
        for target, rate in transitions(c, N, alpha, beta):
            rows.append(target); cols.append(c); vals.append(rate)
            escape += rate
        rows.append(c); cols.append(c); vals.append(-escape)
    return sp.csc_matrix((vals, (rows, cols)), shape=(2 ** N, 2 ** N))


def occupation_matrix(N):
    return ((np.arange(2 ** N)[:, None] >> np.arange(N)[None, :]) & 1).astype(float)


def steady_state(L):
    n = L.shape[0]
    A = L.tolil()
    A[n - 1, :] = np.ones(n)            # normalisation row
    rhs = np.zeros(n)
    rhs[-1] = 1.0
    return spla.spsolve(A.tocsc(), rhs)


def master_observables(N, alpha, beta):
    L = build_generator(N, alpha, beta)
    P = steady_state(L)
    tau = occupation_matrix(N)
    rho = P @ tau
    P_n = np.bincount(tau.sum(axis=1).astype(int), weights=P, minlength=N + 1)
    return {"P": P, "rho": rho, "P_n": P_n,
            "J_exit": beta * rho[N - 1], "J_entry": alpha * (1 - rho[0]),
            "residual": np.max(np.abs(L @ P)), "min_P": P.min(), "sum_P": P.sum()}


def slowest_eigenvalue(L):
    ev = np.linalg.eigvals(L.toarray())
    return ev[np.argsort(-ev.real)][1]


# ---- Part F: transient P(t) = exp(Lt) P(0) ------------------------------------------------

def transient(N, alpha, beta, t_max, n_times, P0=None):
    L = build_generator(N, alpha, beta)
    if P0 is None:
        P0 = np.zeros(2 ** N)
        P0[0] = 1.0
    t = np.linspace(0.0, t_max, n_times)
    state = np.random.get_state()       # expm_multiply's norm estimate is random: fix it
    np.random.seed(0)
    P_t = spla.expm_multiply(L, P0, start=0.0, stop=t_max, num=n_times, endpoint=True)
    np.random.set_state(state)
    rho_t = P_t @ occupation_matrix(N)
    return t, P_t, rho_t, rho_t.sum(axis=1)


def rho_N1_analytic(t, alpha, beta):
    return alpha / (alpha + beta) * (1.0 - np.exp(-(alpha + beta) * t))


def write_csv(path, header_lines, column_names, columns):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write(f"# program: {PROGRAM} version {VERSION}\n")
        f.writelines(f"# {line}\n" for line in header_lines)
        f.write(",".join(column_names) + "\n")
        for row in zip(*columns):
            f.write(",".join(repr(float(x)) if isinstance(x, float) else str(x) for x in row)
                    + "\n")


# ---- Part C / F tests ---------------------------------------------------------------------

TOL, ROUNDOFF = 1e-12, 1e-13


def rel_err(a, b):
    return abs(a - b) / abs(b)


def shrinking(devs):
    return all(d2 < d1 or max(d1, d2) < ROUNDOFF for d1, d2 in zip(devs, devs[1:]))


def run_tests():
    t0 = time.perf_counter()
    rows = []

    def add(name, expected, measured, ok):
        rows.append((name, expected, measured, "pass" if ok else "FAIL"))

    F = Fraction
    w = 0.0
    for a, b in [(F(1, 5), F(3, 5)), (F(3, 5), F(1, 5)), (F(4, 5), F(4, 5)),
                 (F(1, 5), F(1, 5)), (F(1, 3), F(1, 2)), (F(1), F(1, 3))]:
        for N in (1, 2, 5, 10, 20, 40):
            J_ex, rho_ex = profile_exact(N, a, b)
            rho = density_profile(N, float(a), float(b))
            w = max(w, rel_err(current(N, float(a), float(b)), float(J_ex)),
                    max(rel_err(r, float(re)) for r, re in zip(rho, rho_ex)))
    add("A.5 log vs Fraction (J, rho_i; N<=40)", f"rel < {TOL:.0e}", f"{w:.1e}", w < TOL)

    w_ex, w_log = F(0), 0.0
    for a, b in [(F(1, 5), F(3, 5)), (F(2, 3), F(1, 7)), (F(1), F(1)), (F(1, 2), F(1, 2))]:
        Z1, Z2 = 1 / a + 1 / b, 1 / a**2 + 1 / (a * b) + 1 / b**2 + 1 / a + 1 / b
        Z = Z_exact_all(2, a, b)
        w_ex = max(w_ex, abs(Z[1] - Z1), abs(Z[2] - Z2))
        lZ = log_Z_all(2, float(a), float(b))
        w_log = max(w_log, rel_err(np.exp(lZ[1]), float(Z1)), rel_err(np.exp(lZ[2]), float(Z2)))
    add("A1 Z_1, Z_2 polynomials (Fraction)", "0 exactly", str(w_ex), w_ex == 0)
    add("A1 Z_1, Z_2 polynomials (log)", f"rel < {TOL:.0e}", f"{w_log:.1e}", w_log < TOL)

    cat = [2, 5, 14, 42, 132]
    ok = all(z == c for z, c in zip(Z_exact_all(5, F(1), F(1))[1:], cat))
    add("A2 Z_N = 2,5,14,42,132 (Fraction)", "equal", "equal" if ok else "differ", ok)
    lZ = log_Z_all(400, 1.0, 1.0)
    w = max(rel_err(np.exp(lZ[N]), cat[N - 1]) for N in range(1, 6))
    add("A2 Z_N = Catalan (log, N=1..5)", f"rel < {TOL:.0e}", f"{w:.1e}", w < TOL)
    w = max(abs(np.exp(lZ[N - 1] - lZ[N]) - (N + 2) / (2 * (2 * N + 1))) for N in range(1, 401))
    add("A2 J_N = (N+2)/[2(2N+1)], N=1..400", f"< {TOL:.0e}", f"{w:.1e}", w < TOL)

    w = 0.0
    for a in (0.2, 0.35, 0.7):
        for N in (1, 2, 5, 10, 50, 100, 400):
            lZ = log_Z_all(N, a, 1 - a)
            w = max(w, abs(current(N, a, 1 - a, lZ) - a * (1 - a)),
                    np.max(np.abs(density_profile(N, a, 1 - a, lZ) - a)))
    add("A3 alpha+beta=1: rho_i=alpha, J=alpha*beta", f"< {TOL:.0e}", f"{w:.1e}", w < TOL)

    lZ, N = log_Z_all(400, 0.5, 0.5), np.arange(1, 401)
    w = np.max(np.abs(lZ[1:] - N * np.log(4)) / (N * np.log(4)))
    add("A4 alpha=beta=1/2: log Z_N = N log 4", f"rel < {TOL:.0e}", f"{w:.1e}", w < TOL)
    w = np.max(np.abs(np.exp(lZ[:-1] - lZ[1:]) - 0.25))
    add("A4 alpha=beta=1/2: J = 1/4, N=1..400", f"< {TOL:.0e}", f"{w:.1e}", w < TOL)

    w = 0.0
    for a, b in [(0.2, 0.6), (0.3, 0.9), (0.75, 0.4), (0.2, 0.2)]:
        for N in (1, 2, 5, 10, 50, 100, 400):
            w = max(w, np.max(np.abs(density_profile(N, a, b)
                                     - (1 - density_profile(N, b, a)[::-1]))))
    add("A5 particle-hole symmetry", f"< {TOL:.0e}", f"{w:.1e}", w < TOL)

    points = list(PHASE_POINTS.values()) + [(1.0, 1 / 3), (0.3, 0.7), (1.0, 1.0)]
    w = 0.0
    for a, b in points:
        for N in (1, 2, 5, 12, 50, 100, 400):
            lZ = log_Z_all(N, a, b)
            J, rho = current(N, a, b, lZ), density_profile(N, a, b, lZ)
            w = max(w, abs(J - a * (1 - rho[0])), abs(J - b * rho[-1]))
    add("C.1 J = alpha(1-rho_1) = beta rho_N (A)", f"< {TOL:.0e}", f"{w:.1e}", w < TOL)
    w_AB, w_res, min_P, w_sum, w_BJ = 0.0, 0.0, 1.0, 0.0, 0.0
    for a, b in points:
        for N in range(1, 13):
            M = master_observables(N, a, b)
            w_AB = max(w_AB, abs(M["J_exit"] - current(N, a, b)),
                       np.max(np.abs(M["rho"] - density_profile(N, a, b))))
            w_res, min_P = max(w_res, M["residual"]), min(min_P, M["min_P"])
            w_sum = max(w_sum, abs(M["sum_P"] - 1))
            w_BJ = max(w_BJ, abs(M["J_exit"] - M["J_entry"]))
    add("C.1 Part A == Part B (J, rho_i; N=1..12)", f"< {TOL:.0e}", f"{w_AB:.1e}", w_AB < TOL)
    add("B.2 residual max|L P|", "< 1e-10", f"{w_res:.1e}", w_res < 1e-10)
    add("B.2 min P", ">= -1e-14", f"{min_P:.1e}", min_P >= -1e-14)
    add("B.2 |sum P - 1|", f"< {TOL:.0e}", f"{w_sum:.1e}", w_sum < TOL)
    add("B.3 entry = exit current (Part B)", f"< {TOL:.0e}", f"{w_BJ:.1e}", w_BJ < TOL)

    sizes = (50, 100, 200, 400)
    for phase in ("LD", "HD", "MC"):
        a, b = PHASE_POINTS[phase]
        J_inf, rho_inf = large_N_limits(a, b)
        dJ, drho = [], []
        for N in sizes:
            lZ = log_Z_all(N, a, b)
            dJ.append(abs(current(N, a, b, lZ) - J_inf))
            drho.append(abs(bulk_density(density_profile(N, a, b, lZ)) - rho_inf))
        add(f"A6 |J_N - J_inf| {phase} N={sizes}", "shrinks", " ".join(f"{d:.1e}" for d in dJ),
            shrinking(dJ))
        add(f"A7 |rho_bulk - rho_inf| {phase}", "shrinks", " ".join(f"{d:.1e}" for d in drho),
            shrinking(drho))
    a = PHASE_POINTS["coex"][0]
    d_lin, dJ = [], []
    for N in sizes:
        lZ = log_Z_all(N, a, a)
        x = np.arange(1, N + 1) / N
        d_lin.append(np.sqrt(np.mean((density_profile(N, a, a, lZ) - (a + x * (1 - 2 * a))) ** 2)))
        dJ.append(abs(current(N, a, a, lZ) - a * (1 - a)))
    add("A6 |J_N - J_inf| coex", "shrinks", " ".join(f"{d:.1e}" for d in dJ), shrinking(dJ))
    add("A8 RMS(rho_i - linear) coex", "shrinks", " ".join(f"{d:.1e}" for d in d_lin),
        shrinking(d_lin))

    w = 0.0
    for a, b in [(0.6, 0.2), (0.3, 0.9), (1.0, 1.0)]:
        t, _, rho_t, _ = transient(1, a, b, 20.0, 201)
        w = max(w, np.max(np.abs(rho_t[:, 0] - rho_N1_analytic(t, a, b))))
    add("F.1 N=1 analytic rho(t)", f"< {TOL:.0e}", f"{w:.1e}", w < TOL)
    w_norm, w_ss, w_rate, N = 0.0, 0.0, 0.0, 6
    for a, b in PHASE_POINTS.values():
        rate = abs(slowest_eigenvalue(build_generator(N, a, b)).real)
        t, P_t, rho_t, _ = transient(N, a, b, 40.0 / rate, 401)
        M = master_observables(N, a, b)
        w_norm = max(w_norm, np.max(np.abs(P_t.sum(axis=1) - 1)))
        w_ss = max(w_ss, np.max(np.abs(P_t[-1] - M["P"])))
        for i in range(N):
            d = np.abs(rho_t[:, i] - M["rho"][i])
            win = (d > 1e-9) & (d < 1e-5)
            slope = np.polyfit(t[win], np.log(d[win]), 1)[0]
            w_rate = max(w_rate, abs(-slope - rate) / rate)
    add("F.1 |sum_c P(c,t) - 1| (N=6)", f"< {TOL:.0e}", f"{w_norm:.1e}", w_norm < TOL)
    add("F.1 P(t_max) -> Part B steady state", "< 1e-10", f"{w_ss:.1e}", w_ss < 1e-10)
    add("F.2 late decay rate vs |Re lambda_1|", "rel < 1e-3", f"{w_rate:.1e}", w_rate < 1e-3)

    wd = [max(len(r[k]) for r in rows + [("test", "expected", "measured")]) for k in range(3)]
    print(f"{'test':<{wd[0]}} | {'expected':<{wd[1]}} | {'measured':<{wd[2]}} | result")
    for r in rows:
        print(f"{r[0]:<{wd[0]}} | {r[1]:<{wd[1]}} | {r[2]:<{wd[2]}} | {r[3]}")
    n_fail = sum(r[3] != "pass" for r in rows)
    print(f"\n{len(rows) - n_fail}/{len(rows)} passed\nruntime: {time.perf_counter() - t0:.1f} s")
    return n_fail


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--transient", action="store_true")
    ap.add_argument("values", nargs="*", type=float)
    ap.add_argument("--out", default=None)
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
    s = bulk_sites(N)
    out = args.out or os.path.join(DATA_DIR, f"profile_N{N}_a{alpha:g}_b{beta:g}.csv")
    write_csv(out, ["method: Part A closed forms in log space (DEHP 1993)"] + params
              + [f"J = {J!r}", f"rho_bulk (sites {s[0]}..{s[-1]}) = {bulk_density(rho)!r}"],
              ["i", "rho"], [list(range(1, N + 1)), list(rho)])
    print(f"J = {J:.15g}   rho_bulk = {bulk_density(rho):.15g}\nwrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
