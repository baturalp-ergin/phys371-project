"""scgf_exact.py - stage 20, item P3: exact current large deviations of the square-wave-driven two-species
TASEP at small N (PHYSEXT_2SPECIES.md A.3, B.3).

Tilted generator L(s) = L0 + e^{s c1} A1 + e^{s c2} A2, where A1 holds the rule-(c) jumps (species 1 leaves at
site N), A2 the rule-(d) jumps (species 2 leaves at site 1) and L0 everything else (diagonal = all escape rates).
Currents (c1, c2): J1 (1, 0), J2 (0, 1), Jm = J1 - J2 (1, -1), Jtot = J1 + J2 (1, 1).
One-period map M(s) = exp(L2(s) tau/2) exp(L1(s) tau/2) (first half: beta1 = beta0 - dbeta); SCGF
lambda(s) = ln mu_max(M(s)) / tau (Barato-Chetrite 2018); static: lambda(s) = largest eigenvalue of L(s).
Derivatives at s = 0: 5-point central differences with h = 1e-3 (points +-1e-3, +-2e-3; spec B.3).
Activity a = period average of sum_x P_x(t) (escape rate of x) in the periodic state (exact, for P5).

Reuses read-only: `5) Two-Species TASEP Exact/tasep2_exact.py` (moves_fast, article_rates, cp_permutation),
`17) Two Species Existing Data/fcs_exact.py` (Y15 Fano values, test U2), via fcs_exact.tasep2_exact().
Usage: py -3.12 scgf_exact.py ld [workers]   (family LD -> data/LD_scgf.csv, data/LD_derivs.csv)
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import csv
import importlib.util
import math
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import expm

sys.dont_write_bytecode = True
VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
B0, DBETA = 0.275, 0.1                       # mean exit rate, drive amplitude (spec B.3)
H_FD = 1e-3                                  # finite-difference step in s (spec B.3)
DENSE_MAX = 6                                # N <= 6: dense expm + eigvals; N = 8: sparse power iteration
CURRENTS = {"J1": (1, 0), "J2": (0, 1), "Jm": (1, -1), "Jtot": (1, 1)}


def _load(name, rel):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", rel))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


FCS = _load("fcs_exact", "17) Two Species Existing Data/fcs_exact.py")
X = FCS.tasep2_exact()                       # stage-5 solver (same module object fcs_exact uses)


# ================================================================================================ generators
def split_generator(N, b1, b2):
    """Sparse (L0, A1, A2, esc): rule (c) jumps in A1, rule (d) jumps in A2, all other jumps plus the full
    diagonal -escape in L0 (moves_fast order: a, b, c, d, bonds). esc = escape rate of every state."""
    r = X.article_rates(b1, b2)
    n = 3 ** N
    parts = {0: ([], [], []), 1: ([], [], []), 2: ([], [], [])}
    esc = np.zeros(n)
    for k, (src, tgt, rate) in enumerate(X.moves_fast(N, r)):
        if rate == 0.0 or src.size == 0:
            continue
        esc[src] += rate
        g = 1 if k == 2 else (2 if k == 3 else 0)           # k = 2: rule (c); k = 3: rule (d)   [Part 0]
        parts[g][0].append(tgt)
        parts[g][1].append(src)
        parts[g][2].append(np.full(src.size, rate))
    mats = []
    for g in range(3):
        rows, cols, vals = parts[g]
        M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        mats.append(M)
    L0 = (mats[0] - sp.diags(esc)).tocsr()
    return L0, mats[1], mats[2], esc


def tilted(G, s, cur):
    """L(s) = L0 + e^{s c1} A1 + e^{s c2} A2 for the current cur = (c1, c2)."""
    L0, A1, A2, _ = G
    return (L0 + math.exp(s * cur[0]) * A1 + math.exp(s * cur[1]) * A2).tocsr()


class System:
    """Generators of one (N, tau) point. tau = None: static (beta1 = beta2 = B0); else square wave of DBETA."""

    def __init__(self, N, tau, dbeta=DBETA):
        self.N, self.tau = N, tau
        if tau is None:
            self.G = [split_generator(N, B0, B0)]
        else:
            self.G = [split_generator(N, B0 - dbeta, B0 + dbeta), split_generator(N, B0 + dbeta, B0 - dbeta)]
        self.dense = N <= DENSE_MAX
        self.v = None                                        # last Perron vector (warm start, sparse)


# ================================================================================================ SCGF
def _expm_mult(A, v, t):
    """exp(A t) v with expm_multiply; NumPy's global RNG fixed for bitwise reproducibility (as stage 5)."""
    st = np.random.get_state()
    np.random.seed(0)
    out = spla.expm_multiply(A * t, v)
    np.random.set_state(st)
    return out


def _power(apply, v0, tol=1e-14, maxit=200):
    """Perron eigenvalue of a nonnegative linear map: power iteration (1-norm, positive vector), warm-started; if it
    has not converged after maxit steps (small Floquet gap, e.g. fast drive), ARPACK (k = 1, 'LM') from the last
    vector. Both converge to the Perron root (positive eigenvector)."""
    v = np.abs(v0) / np.abs(v0).sum()
    mu_old = None
    for it in range(maxit):
        w = apply(v)
        mu = w.sum()                                         # w >= 0, |v|_1 = 1  ->  mu -> mu_max
        w = w / mu
        dv = np.abs(w - v).sum()
        v = w
        if mu_old is not None and abs(mu - mu_old) <= tol * abs(mu) and dv < 1e-11:
            return mu, v, it + 1
        mu_old = mu
    n = v.size
    op = spla.LinearOperator((n, n), matvec=apply, dtype=float)
    w, V = spla.eigs(op, k=1, which="LM", v0=v, tol=1e-14, ncv=30, maxiter=5000)
    x = np.real(V[:, 0])
    x = x / x.sum()
    if np.min(x) < -1e-10:
        raise RuntimeError("ARPACK did not return the Perron vector")
    return float(np.real(w[0])), np.abs(x), -1


def scgf(S, s, cur, shift=0.0, force_sparse=False):
    """lambda(s) for current cur at the point S. shift c: M is built from L - c I (no overflow at large tau);
    lambda = c + ln mu / tau. Dense: eigvals; sparse: power iteration warm-started from the last vector."""
    dense = S.dense and not force_sparse
    n = 3 ** S.N
    if S.tau is None:                                        # static: largest eigenvalue of L(s)
        L = tilted(S.G[0], s, cur)
        if dense:
            return float(np.max(np.linalg.eigvals(L.toarray()).real))
        T0 = 4.0 * S.N                                       # exp(L T0) has Perron eigenvalue exp(lambda T0)
        A = L - shift * sp.identity(n, format="csr")
        mu, S.v, _ = _power(lambda v: _expm_mult(A, v, T0), S.v if S.v is not None else np.ones(n))
        return shift + math.log(mu) / T0
    L1, L2 = (tilted(g, s, cur) for g in S.G)
    I = sp.identity(n, format="csr")
    if dense:
        h = S.tau / 2
        M = expm((L2 - shift * I).toarray() * h) @ expm((L1 - shift * I).toarray() * h)
        mu = float(np.max(np.abs(np.linalg.eigvals(M))))
        return shift + math.log(mu) / S.tau
    A1, A2 = L1 - shift * I, L2 - shift * I
    mu, S.v, _ = _power(lambda v: _expm_mult(A2, _expm_mult(A1, v, S.tau / 2), S.tau / 2),
                        S.v if S.v is not None else np.ones(n))
    return shift + math.log(mu) / S.tau


def derivatives(S, cur, h=H_FD):
    """lambda'(0), lambda''(0) by 5-point central differences (error O(h^4)); also lambda(0)."""
    f = {k: scgf(S, k * h, cur) for k in (0, 1, -1, 2, -2)}
    d1 = (8 * (f[1] - f[-1]) - (f[2] - f[-2])) / (12 * h)
    d2 = (-f[2] + 16 * f[1] - 30 * f[0] + 16 * f[-1] - f[-2]) / (12 * h * h)
    return f[0], d1, d2


def sweep(S, cur, s_grid):
    """lambda on s_grid, walking outward from s = 0 on each side; the shift follows a linear extrapolation of
    the previous two values (keeps mu near 1). Returns dict s -> lambda."""
    out = {0.0: scgf(S, 0.0, cur)}
    v0 = S.v
    for side in (+1, -1):
        S.v = v0
        pts = sorted([s for s in s_grid if side * s > 0], key=abs)
        prev = [(0.0, out[0.0])]
        for s in pts:
            if len(prev) >= 2:
                (sa, la), (sb, lb) = prev[-2], prev[-1]
                c = lb + (lb - la) / (sb - sa) * (s - sb)
            else:
                c = prev[-1][1]
            lam = scgf(S, s, cur, shift=c)
            out[s] = lam
            prev.append((s, lam))
    return out


# ================================================================================================ periodic state, gap, activity
def periodic_state(S):
    """Floquet periodic state P(0) (start of the first half), its second multiplier |mu_2| (dense only) and the
    exact period averages of the activity a and of the exit currents J1, J2."""
    n = 3 ** S.N
    gs = S.G if S.tau is not None else S.G * 2
    hs = (S.tau / 2,) * 2 if S.tau is not None else (2.0 * S.N,) * 2
    Ls = [(g[0] + g[1] + g[2]).tocsr() for g in gs]
    if S.dense:
        E = [expm(L.toarray() * h) for L, h in zip(Ls, hs)]
        w, V = np.linalg.eig(E[1] @ E[0])
        o = np.argsort(-np.abs(w))
        P0 = np.real(V[:, o[0]])
        mu2 = float(np.abs(w[o[1]]))
    else:
        _, P0, _ = _power(lambda v: _expm_mult(Ls[1], _expm_mult(Ls[0], v, hs[0]), hs[1]), np.ones(n))
        mu2 = np.nan
    P0 = P0 / P0.sum()
    acc = np.zeros(3)                                        # integrals of escape, J1 rate, J2 rate
    P = P0
    for (L0, A1, A2, esc), L, h in zip(gs, Ls, hs):
        obs = np.vstack([esc, np.asarray(A1.sum(axis=0)).ravel(), np.asarray(A2.sum(axis=0)).ravel()])
        # augmented generator [[L, 0], [obs, 0]]: the last rows integrate obs . P(t) over the piece
        top = sp.hstack([L, sp.csr_matrix((n, 3))])
        bot = sp.hstack([sp.csr_matrix(obs), sp.csr_matrix((3, 3))])
        Aug = sp.vstack([top, bot]).tocsr()
        y = _expm_mult(Aug, np.concatenate([P, np.zeros(3)]), h)
        P, acc = y[:n], acc + y[n:]
    T = sum(hs)
    a, J1, J2 = acc / T
    rate = -math.log(mu2) / T if S.dense and mu2 > 0 else np.nan     # slowest Floquet relaxation rate
    return {"P0": P0, "a": a, "J1": J1, "J2": J2, "gap": rate}


def static_odd_gap(N):
    """Slowest CP-odd relaxation rate of the static generator at B0 (stage-5 slowest_odd_rate)."""
    L = X.build_generator(N, X.article_rates(B0, B0))
    return X.slowest_odd_rate(L, N)[0]


# ================================================================================================ family LD (B.3)
LD_N = (4, 6, 8)
LD_TAU_OVER_N = tuple(float(x) for x in np.geomspace(0.1, 50.0, 12))
S_GRID = tuple(float(x) for x in np.round(np.linspace(-2.0, 2.0, 41), 10))
LD_CURRENTS = ("J1", "Jm", "Jtot")
X_ONSET = {4: None, 6: 7.8848, 8: 7.5070}   # exact tau*/N (XS15z, dbeta 0.1): extra near-onset point for PX3


def ld_tasks():
    """(N, tau or None, current, full s-grid?) for every point (full grid everywhere: timed N = 8 at <= 3 min)."""
    tasks = []
    for N in LD_N:
        xs = (None,) + LD_TAU_OVER_N + ((X_ONSET[N],) if X_ONSET[N] else ())
        for x in xs:
            for c in LD_CURRENTS:
                tasks.append((N, None if x is None else x * N, c, True))
    return tasks


def ld_task(task):
    N, tau, cur, full = task
    t0 = time.perf_counter()
    S = System(N, tau)
    l0, d1, d2 = derivatives(S, CURRENTS[cur])
    lam = sweep(S, CURRENTS[cur], S_GRID) if full else {}
    ps = periodic_state(S) if cur == "J1" else None
    return {"N": N, "tau": tau, "cur": cur, "lam0": l0, "d1": d1, "d2": d2, "lam": lam, "ps": ps,
            "seconds": time.perf_counter() - t0}


def run_ld(workers=14):
    from multiprocessing import Pool
    tasks = ld_tasks()
    tasks.sort(key=lambda t: -(t[0] * 1000 + (t[1] or 0) + (1e5 if t[3] else 0)))   # longest first
    t0 = time.time()
    with Pool(workers) as pool:
        res = pool.map(ld_task, tasks, chunksize=1)
    wall = time.time() - t0
    gaps = {N: float(static_odd_gap(N)) for N in LD_N}
    res.sort(key=lambda r: (r["N"], -1 if r["tau"] is None else r["tau"], r["cur"]))
    os.makedirs(DATA, exist_ok=True)
    head = (f"# scgf_exact.py {VERSION}: family LD, exact tilted Floquet SCGF lambda(s) = ln mu_max(M(s))/tau, "
            f"beta0 = {B0}, dbeta = {DBETA}; tau empty = static (beta1 = beta2 = beta0)\n"
            f"# N <= {DENSE_MAX}: dense expm + eigvals; N = 8: sparse power iteration (expm_multiply), tol 1e-14\n"
            f"# wall {wall:.0f} s on {workers} workers\n")
    with open(os.path.join(DATA, "LD_scgf.csv"), "w", newline="\n") as f:
        f.write(head + "N,tau,tau_over_N,current,s,lambda\n")
        for r in res:
            for s in sorted(r["lam"]):
                f.write(f"{r['N']},{'' if r['tau'] is None else repr(r['tau'])},"
                        f"{'' if r['tau'] is None else repr(r['tau'] / r['N'])},{r['cur']},{s!r},{r['lam'][s]!r}\n")
    with open(os.path.join(DATA, "LD_derivs.csv"), "w", newline="\n") as f:
        f.write(head + f"# d1 = lambda'(0), d2 = lambda''(0) (5-point, h = {H_FD}); F = d2/d1 (Fano); a = exact activity, "
                "J1, J2 = exact exit currents, gap = -ln|mu_2|/tau (Floquet, dense) - rows of current J1 only; "
                "static_odd_gap = slowest CP-odd rate of the static generator\n")
        f.write("N,tau,tau_over_N,current,lambda0,d1,d2,F,a,J1,J2,gap,static_odd_gap,seconds\n")
        for r in res:
            ps = r["ps"] or {}
            tau = "" if r["tau"] is None else repr(r["tau"])
            x = "" if r["tau"] is None else repr(r["tau"] / r["N"])
            F = r["d2"] / r["d1"] if r["d1"] != 0 else float("nan")
            f.write(f"{r['N']},{tau},{x},{r['cur']},{r['lam0']!r},{r['d1']!r},{r['d2']!r},{F!r},"
                    f"{ps.get('a', '')},{ps.get('J1', '')},{ps.get('J2', '')},{ps.get('gap', '')},"
                    f"{gaps[r['N']]!r},{r['seconds']:.1f}\n")
    print(f"LD: {len(res)} tasks, wall {wall:.0f} s, longest task {max(r['seconds'] for r in res):.0f} s")
    return res


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "ld"
    W = int(sys.argv[2]) if len(sys.argv) > 2 else 14
    if cmd == "ld":
        run_ld(W)
    elif cmd == "time":                                      # one N = 8 task (longest family member)
        t0 = time.perf_counter()
        r = ld_task((8, 50.0 * 8, "Jm", True))
        print(f"N = 8, tau/N = 50, Jm full grid: {time.perf_counter() - t0:.0f} s, d2 = {r['d2']:.6g}")
