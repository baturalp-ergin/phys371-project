"""exact21.py - exact small-N generators for stage 21 (NEWIDEAS_2SPECIES.md §0, §B).

Builds the master-equation generator L (dP/dt = L P, columns = from-states) of the two-species
bridge model by enumerating states and applying the rules once (EXACT_2SPECIES.md Part 0),
with the v1.3 additions of tasep2.c: a slow bond (rate factor r on one bond), any swap rate
delta, and one or two tagged second-class particles X1 = 3, X2 = 4. Used only to validate the
KMC options (tests Z2-Z6) and for the N = 6 telegraph follow fraction.
"""
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import expm

# Bulk exchange classes (tasep2.c bond_kind): pair (left, right) -> rate name.
PAIR_RATE = {(1, 0): 'g1', (3, 0): 'g1', (1, 3): 'g1',
             (0, 2): 'g2', (0, 4): 'g2', (4, 2): 'g2',
             (1, 2): 'd', (3, 2): 'd', (1, 4): 'd', (3, 4): 'd'}


def states(N, n_x=0):
    """All configurations (tuples, site 1 first) with exactly n_x tagged particles (0, 1, 2)."""
    out = []
    for c in itertools.product((0, 1, 2), repeat=N - n_x):
        if n_x == 0:
            out.append(c)
        else:
            for pos in itertools.permutations(range(N), n_x):
                s = list(c)
                for k, p in sorted(zip((3, 4)[:n_x], pos), key=lambda z: z[1]):
                    s.insert(p, k)
                out.append(tuple(s))
    return sorted(set(out))


def generator(N, a1, a2, b1, b2, delta=1.0, g1=1.0, g2=1.0, sb=0, sb_r=1.0, n_x=0):
    """Sparse generator L (CSC) and the state list. sb = slow bond (sb, sb+1), 1-based."""
    S = states(N, n_x)
    idx = {s: k for k, s in enumerate(S)}
    rate = {'g1': g1, 'g2': g2, 'd': delta}
    rows, cols, vals = [], [], []

    def add(k, s2, w):
        if w > 0:
            rows.append(idx[s2]); cols.append(k); vals.append(w)
            rows.append(k); cols.append(k); vals.append(-w)

    for k, s in enumerate(S):
        if s[0] == 0:                      # (a) species 1 enters at site 1
            add(k, (1,) + s[1:], a1)
        if s[-1] == 0:                     # (b) species 2 enters at site N
            add(k, s[:-1] + (2,), a2)
        if s[-1] == 1:                     # (c) species 1 leaves at site N
            add(k, s[:-1] + (0,), b1)
        if s[0] == 2:                      # (d) species 2 leaves at site 1
            add(k, (0,) + s[1:], b2)
        if s[0] >= 3 and N > 1 and s[1] == 0:    # v1.3: entry through X, X pushed inward
            add(k, (1, s[0]) + s[2:], a1)
        if s[-1] >= 3 and N > 1 and s[-2] == 0:
            add(k, s[:-2] + (s[-1], 2), a2)
        for b in range(N - 1):             # bulk: exchange of sites b, b+1
            r = PAIR_RATE.get((s[b], s[b + 1]))
            if r is None:
                continue
            w = rate[r] * (sb_r if b + 1 == sb else 1.0)
            s2 = list(s); s2[b], s2[b + 1] = s2[b + 1], s2[b]
            add(k, tuple(s2), w)
    L = sp.csc_matrix((vals, (rows, cols)), shape=(len(S), len(S)))
    return L, S


def stationary(L):
    """Null vector of L, normalised (sparse LU on L with one row replaced by normalisation)."""
    n = L.shape[0]
    A = L.tolil(copy=True)
    A[0, :] = np.ones(n)
    rhs = np.zeros(n); rhs[0] = 1.0
    p = spla.spsolve(A.tocsc(), rhs)
    return p / p.sum()


def observables(S):
    """n1, n2 per state and occupation indicator arrays rho1[i], rho2[i]."""
    A = np.array(S)
    return (A == 1).sum(1), (A == 2).sum(1), (A == 1).T.astype(float), (A == 2).T.astype(float)


def floquet_square(N, beta0, dbeta, tau, a1=1.0, a2=1.0, **kw):
    """Square wave: returns (P0, E1, S): periodic state at t = 0, half-period map of leg 1."""
    L1, S = generator(N, a1, a2, beta0 - dbeta, beta0 + dbeta, **kw)
    L2, _ = generator(N, a1, a2, beta0 + dbeta, beta0 - dbeta, **kw)
    E1 = expm(L1.toarray() * tau / 2)
    E2 = expm(L2.toarray() * tau / 2)
    M = E2 @ E1
    w, v = np.linalg.eig(M)
    p = np.real(v[:, np.argmin(abs(w - 1))])
    p = p / p.sum()
    return p, E1, E2, S


def period_means(N, beta0, dbeta, tau, K=100, a1=1.0, a2=1.0, **kw):
    """Time averages over one period of n1, n2 and the species-1 exit current J1 (= beta1 <tau_N=1>)."""
    p0, E1, E2, S = floquet_square(N, beta0, dbeta, tau, a1, a2, **kw)
    n1, n2, r1, r2 = observables(S)
    L1, _ = generator(N, a1, a2, beta0 - dbeta, beta0 + dbeta, **kw)
    L2, _ = generator(N, a1, a2, beta0 + dbeta, beta0 - dbeta, **kw)
    h = tau / K
    U1 = expm(L1.toarray() * h); U2 = expm(L2.toarray() * h)
    p = p0.copy(); acc = np.zeros(4)
    for i in range(K):            # midpoint-free trapezoid on K steps (K even)
        leg1 = i < K // 2
        b1 = beta0 - dbeta if leg1 else beta0 + dbeta
        q = (U1 if leg1 else U2) @ p
        for pp, wgt in ((p, 0.5), (q, 0.5)):
            acc += wgt * np.array([pp @ n1, pp @ n2, b1 * (pp @ r1[N - 1]), pp @ r1[0]]) / K
        p = q
    return dict(n1=acc[0], n2=acc[1], J1=acc[2])


def telegraph_generator(N, beta0, dbeta, tau, a1=1.0, a2=1.0, **kw):
    """Joint (drive state, configuration) generator: state 0 has beta1 = beta0 - dbeta.
    Switching rate k = 2/tau in both directions (mean dwell tau/2)."""
    L0, S = generator(N, a1, a2, beta0 - dbeta, beta0 + dbeta, **kw)
    L1, _ = generator(N, a1, a2, beta0 + dbeta, beta0 - dbeta, **kw)
    n = L0.shape[0]; k = 2.0 / tau
    I = sp.identity(n, format='csc')
    G = sp.bmat([[L0 - k * I, k * I], [k * I, L1 - k * I]], format='csc')
    return G, S


def telegraph_state_means(N, beta0, dbeta, tau, **kw):
    """<n1>, <n2> conditioned on each drive state, and the follow fraction P_f at dwell ends.
    P_f: probability that at a switch out of state 0 (1) the sign of n1 - n2 favoured by that
    state holds (state 0 favours species 2, since beta1 is low ... see note) - computed as
    the stationary probability of sgn(m) at switch times = stationary measure (Poisson clock,
    PASTA). Ties m = 0 count 1/2."""
    G, S = telegraph_generator(N, beta0, dbeta, tau, **kw)
    p = stationary(G)
    n = len(S); n1, n2, _, _ = observables(S)
    out = {}
    for st in (0, 1):
        q = p[st * n:(st + 1) * n]; w = q.sum()
        m = n1 - n2
        # state 0: beta1 low -> species 1 accumulates -> favoured sign m > 0
        fav = (m > 0) if st == 0 else (m < 0)
        out[st] = dict(weight=w, n1=q @ n1 / w, n2=q @ n2 / w,
                       Pf=(q @ (fav + 0.5 * (m == 0))) / w)
    out['Pf'] = 0.5 * (out[0]['Pf'] + out[1]['Pf'])
    return out


def x_transient(N, a1, a2, b1, b2, x0, times, init_state=None, **kw):
    """<x1(t)> for one X1 started at site x0 on configuration init_state (default empty)."""
    L, S = generator(N, a1, a2, b1, b2, n_x=1, **kw)
    if init_state is None:
        init_state = tuple(3 if i == x0 - 1 else 0 for i in range(N))
    p = np.zeros(len(S)); p[S.index(init_state)] = 1.0
    xpos = np.array([s.index(3) + 1 for s in S], float)
    return np.array([xpos @ spla.expm_multiply(L * t, p) for t in times])
