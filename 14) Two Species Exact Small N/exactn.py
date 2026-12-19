"""exactn.py - stage 14: exact small-N extensions E15, E16, E17, E38 (library + scans).

Specification: EXACTN_2SPECIES.md ([XN]) Parts A-C; figures EXACTN_FIGURES.md.
Everything here is exact (master equation on 3^N configurations), no random numbers.
Imports, read-only by path: folder 5 tasep2_exact.py (generator, Floquet, lobe areas) and folder 13
cround.py (exact flux expectation, flux fields, KMC flux summaries).
Run with python.org Python 3.12 (project rules section 3). Pool workers set OMP_NUM_THREADS=1 (also MKL,
OPENBLAS) before NumPy is imported; at most 7 workers (another thread runs KMC on the PC).

Usage:  py -3.12 exactn.py scan15 | scan15z | scan16 | scan17 | scan38 | all
"""

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import importlib.util
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla

PROGRAM = "exactn.py"
VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact", "tasep2_exact.py")
STAGE13 = os.path.join(HERE, "..", "13) Two Species C Round", "cround.py")
WORKERS = 7                                   # <= 7: the PC is shared with a KMC thread
B0 = 0.275                                    # drive centre beta0 (project rules section 2)
DBETAS = (0.05, 0.1)                          # drive amplitudes
N_PHASE = 100                                 # phase points t_i = i tau / 100
DENSE_MAX = 7                                 # N <= 7: dense expm and full spectrum   [XN A.1]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ex = _load("tasep2_exact", STAGE5)            # folder 5, read-only
_CR = None


def cround():
    """Folder-13 cround.py (read-only), loaded on first use."""
    global _CR
    if _CR is None:
        _CR = _load("cround", STAGE13)
    return _CR


# =============================================================================
# Basic pieces: generators, particle numbers, regions
# =============================================================================

def tilted_generator(N, b0, db):
    """L1: first half-period, beta1 = b0 - db, beta2 = b0 + db (other rates 1)   [YY Eq. 1]."""
    return ex.build_generator(N, ex.article_rates(b0 - db, b0 + db))


def static_generator(N, beta):
    """Generator at beta1 = beta2 = beta."""
    return ex.build_generator(N, ex.article_rates(beta, beta))


def numbers(N):
    """n1(c), n2(c) of every configuration."""
    tau = ex.site_values(N)
    return (tau == 1).sum(axis=1), (tau == 2).sum(axis=1)


def regions(N, dcut_frac=0.2):
    """Region of every configuration: 0 = leg 1 (d >= dc), 1 = corner (|d| < dc), 2 = leg 2 (d <= -dc),
    d = n1 - n2, dc = 0.2 N ([CR] H8 cut)   [XN A.5]."""
    n1, n2 = numbers(N)
    d = n1 - n2
    dc = dcut_frac * N
    return np.where(d >= dc, 0, np.where(d <= -dc, 2, 1))


def stationary(L):
    """Stationary state of a static generator. N <= 8: sparse LU (folder 5 B.3). Larger: the LU fill
    needs > 2 GB at N = 10, so use ARPACK on the uniformised matrix I + L/Omega (eigenvalue 1, as folder 5
    B.6), then one residual check ||L P||_inf <= 1e-12 max|L_cc|."""
    if L.shape[0] <= 3 ** 8:
        P = ex.steady_state_lu(L)
        return P / P.sum()
    import scipy.sparse as sp
    omega = np.max(np.abs(L.diagonal()))
    Pm = sp.identity(L.shape[0], format="csc") + L / omega
    mu, V = spla.eigs(Pm, k=2, which="LM", v0=np.ones(L.shape[0]), tol=1e-15, maxiter=100000)
    j = int(np.argmin(np.abs(mu - 1.0)))
    P = V[:, j].real
    P = P / P.sum()
    res = np.max(np.abs(L @ P))
    assert res <= 1e-12 * omega * np.max(P), f"stationary: residual {res:.2e}"
    return P


def moments(P_t, N):
    """<n1>, <n2>, Var n1, Var n2 for rows of P_t."""
    n1, n2 = numbers(N)
    m1, m2 = P_t @ n1, P_t @ n2
    return m1, m2, P_t @ n1 ** 2 - m1 ** 2, P_t @ n2 ** 2 - m2 ** 2


def static_spread(N, L):
    """sqrt(Var n1 + Var n2) of the stationary state of L (the tau -> 0 / infinity limits)   [XN A.2]."""
    m1, m2, v1, v2 = moments(stationary(L)[None, :], N)
    return float(np.sqrt(v1[0] + v2[0]))


# =============================================================================
# Half-period map H = S exp(L1 tau/2)   [XN A.1]
# =============================================================================

def _periodic_from_eig(eta, V):
    """Pick the eigenvector of eigenvalue +1 (the periodic state), normalised to sum 1."""
    j = int(np.argmin(np.abs(eta - 1.0)))
    assert abs(eta[j] - 1.0) < 1e-9, f"A.1: no eigenvalue +1 of H (closest {eta[j]})"
    P0 = V[:, j].real
    return P0 / P0.sum()


def half_map_dense(N, L1, tau, k=6):
    """Dense H (N <= 7): eta = all eigenvalues sorted by |eta| (largest first), P0, and
    the dense propagator over one phase step dt = tau/100 (used for the phase grid)."""
    S = ex.cp_permutation(N)
    A = L1.toarray()
    E = sla.expm(A * (tau / 2))
    H = E[S, :]                                          # (H v)(c) = (E v)(S c)
    eta, V = np.linalg.eig(H)
    order = np.argsort(-np.abs(eta))
    eta, V = eta[order], V[:, order]
    P0 = _periodic_from_eig(eta, V)
    E_dt = sla.expm(A * (tau / N_PHASE))
    return eta, P0, E_dt


def half_map_sparse(N, L1, tau, k=6):
    """Sparse H (N >= 8): ARPACK on a LinearOperator; each application is one expm_multiply."""
    S = ex.cp_permutation(N)
    size = L1.shape[0]

    def H(v):
        return ex.propagate(L1, v, tau / 2)[S]

    op = spla.LinearOperator((size, size), matvec=H, dtype=float)
    for kk in (k, 3):                                   # k = 6, fall back to 3 if ARPACK stalls
        try:
            eta, V = spla.eigs(op, k=kk, which="LM", v0=np.ones(size), tol=1e-13, maxiter=5000)
            break
        except spla.ArpackNoConvergence:
            continue
    order = np.argsort(-np.abs(eta))
    eta, V = eta[order], V[:, order]
    return eta, _periodic_from_eig(eta, V), None


def first_harmonic(y):
    """Complex first Fourier coefficient y1 = (2/n) sum_i y_i exp(-2 pi i i/n) of one period (n points)."""
    n = len(y)
    return 2.0 / n * np.sum(y * np.exp(-2j * np.pi * np.arange(n) / n))


def response(d):
    """Amplitude |d1| and phase lag phi of <d>(t) behind the drive s(t) = sgn sin(2 pi t/tau).
    s1 = -4i/pi (arg -pi/2); phi = arg s1 - arg d1 in (-pi, pi], > 0 means d lags."""
    d1 = first_harmonic(d)
    phi = np.angle(np.exp(1j * (-np.pi / 2 - np.angle(d1))))
    return abs(d1), float(phi)


def floquet_phase(N, b0, db, tau, k=6, force_sparse=False):
    """Periodic state of the square-wave drive and its phase-resolved averages   [XN A.1, A.2].

    Returns dict: eta (leading k eigenvalues of H), P0, n1, n2, var1, var2 at t_i (i = 0..99), spread,
    lobe areas A1, A2, response |d1|, phi of d = n1 - n2, method, seconds.
    """
    t0 = time.time()
    L1 = tilted_generator(N, b0, db)
    half = N_PHASE // 2
    if N <= DENSE_MAX and not force_sparse:
        eta, P0, E_dt = half_map_dense(N, L1, tau, k)
        rows = [P0]
        for _ in range(half - 1):                       # t_0 .. t_49 inside the first half
            rows.append(E_dt @ rows[-1])
        method = "dense expm + eig"
    else:
        eta, P0, _ = half_map_sparse(N, L1, tau, k)
        rows = list(ex.propagate_grid(L1, P0, tau / 2, half + 1)[:-1])
        method = "expm_multiply + ARPACK"
    P_first = np.array(rows)
    m1, m2, v1, v2 = moments(P_first, N)
    n1 = np.concatenate([m1, m2])                       # second half by CP: <n1>(t + tau/2) = <n2>(t)
    n2 = np.concatenate([m2, m1])
    var1 = np.concatenate([v1, v2])
    var2 = np.concatenate([v2, v1])
    spread = float(np.sqrt(np.sum(var1 + var2) / N_PHASE))
    A1, A2, _ = ex.lobe_areas(n1, n2)
    amp, phi = response(n1 - n2)
    return {"N": N, "db": db, "tau": tau, "eta": eta[:k], "P0": P0, "n1": n1, "n2": n2,
            "var1": var1, "var2": var2, "spread": spread, "A1": float(A1), "A2": float(A2),
            "d1": amp, "phi": phi, "method": method, "seconds": time.time() - t0}


# =============================================================================
# E16: static spectrum and pulse response   [XN A.3]
# =============================================================================

def static_spectrum(N, beta, k=12):
    """Slowest eigenvalues of the static generator (sorted by -Re). Dense for N <= 7 (all), else ARPACK
    on the uniformised matrix I + L/Omega (folder 5 B.6), k modes."""
    L = static_generator(N, beta)
    if N <= DENSE_MAX:
        lam = np.linalg.eigvals(L.toarray())
    else:
        import scipy.sparse as sp
        omega = np.max(np.abs(L.diagonal()))
        Pm = sp.identity(L.shape[0], format="csc") + L / omega
        mu = spla.eigs(Pm, k=k, which="LM", v0=np.ones(L.shape[0]), tol=1e-12,
                       return_eigenvectors=False)
        lam = omega * (mu - 1.0)
    return lam[np.argsort(-lam.real)]


def first_complex(lam, tol=1e-9):
    """(rank, gamma, omega, Q) of the slowest complex pair; rank counts modes from 0 (stationary)."""
    for j, z in enumerate(lam):
        if abs(z.imag) > tol:
            return j, -z.real, abs(z.imag), abs(z.imag) / -z.real
    return None


def pulse_initial(N, base, beta_p, dt_p):
    """State after the pulse: static state at base, then beta1 = beta_p for dt_p   [PR] D10 scaled."""
    L0 = static_generator(N, base)
    Lp = ex.build_generator(N, ex.article_rates(beta_p, base))
    P_inf = stationary(L0)
    return L0, P_inf, ex.propagate(Lp, P_inf, dt_p)


def pulse_response(N, base=0.2675, beta_p=0.535, dt_p=10.0, t_max=300.0, num=301):
    """Exact relaxation after the pulse (t measured from the end of the pulse): <n1>(t) - <n1>_inf
    and <d>(t), d = n1 - n2."""
    L0, P_inf, P_start = pulse_initial(N, base, beta_p, dt_p)
    P_t = ex.propagate_grid(L0, P_start, t_max, num)
    n1, n2 = numbers(N)
    t = np.linspace(0.0, t_max, num)
    return t, P_t @ n1 - P_inf @ n1, P_t @ (n1 - n2)


def pulse_modes(N, base=0.2675, beta_p=0.535, dt_p=10.0, t_max=300.0, num=301):
    """Eigenmode decomposition of the same relaxation (dense, N <= 7): <n1>(t) - <n1>_inf =
    sum_k w_k exp(lambda_k t). Returns t, total, real-mode part, complex-mode part, lam, w."""
    L0, P_inf, P_start = pulse_initial(N, base, beta_p, dt_p)
    lam, V = np.linalg.eig(L0.toarray())
    c = np.linalg.solve(V, P_start - P_inf)             # expansion of the deviation
    n1, _ = numbers(N)
    w = (n1 @ V) * c                                    # weight of each mode in <n1>
    t = np.linspace(0.0, t_max, num)
    terms = w[None, :] * np.exp(np.outer(t, lam))
    cx = np.abs(lam.imag) > 1e-9
    return (t, terms.sum(axis=1).real, terms[:, ~cx].sum(axis=1).real,
            terms[:, cx].sum(axis=1).real, lam, w)


def extrema(y):
    """Number of interior local extrema of a sampled curve."""
    dy = np.diff(y)
    s = np.sign(dy[np.abs(dy) > 1e-15 * max(1.0, np.max(np.abs(y)))])
    return int(np.sum(s[1:] != s[:-1]))


# =============================================================================
# E17: exact flux loops   [XN A.4]
# =============================================================================

def flux_expectation(N, rates):
    """Expected rate of each boundary event per cell (n1, n2): sum_c P(c) rate over the configurations of
    the cell where the event starts. Same as cround.static_flux_expectation (stage 13) but with stationary()
    above, so that N >= 9 works (test X10 compares the two at N = 6)."""
    L = ex.build_generator(N, rates)
    P = stationary(L)
    n1, n2 = numbers(N)
    tau = ex.site_values(N)
    first, last = tau[:, 0], tau[:, N - 1]
    ev = {"in1": (first == 0, rates.alpha1), "in2": (last == 0, rates.alpha2),
          "out1": (last == 1, rates.beta1), "out2": (first == 2, rates.beta2)}
    p = np.zeros((N + 1, N + 1))
    np.add.at(p, (n1, n2), P)
    out = {"P": p, "Pc": P}
    for name, (mask, rate) in ev.items():
        a = np.zeros((N + 1, N + 1))
        np.add.at(a, (n1[mask], n2[mask]), rate * P[mask])
        out[name] = a
    return out


def flux_exact(N, beta1, beta2=None, dcut_frac=0.2):
    """Exact stationary currents in (n1, n2): K1, K2, p, omega as [CR] A.6 (cround.flux_fields with T = 1
    and expected rates in place of counts); circulations on leg 1, leg 2, corner; peak |omega|."""
    beta2 = beta1 if beta2 is None else beta2
    cr = cround()
    r = ex.article_rates(beta1, beta2)
    fx = flux_expectation(N, r)
    fl = {}
    for a in range(N + 1):
        for b in range(N + 1 - a):
            fl[(a, b)] = (fx["P"][a, b], fx["in1"][a, b], fx["out1"][a, b], fx["in2"][a, b], fx["out2"][a, b])
    K1, K2, p, om = cr.flux_fields(fl, N, 1.0)
    n = np.arange(N + 2)
    d = n[:, None] - n[None, :]
    dc = dcut_frac * N
    return {"K1": K1, "K2": K2, "p": p, "om": om, "fx": fx,
            "leg1": om[d >= dc].sum(), "leg2": om[d <= -dc].sum(), "corner": om[np.abs(d) < dc].sum(),
            "total": om.sum(), "peak": np.max(np.abs(om))}


def divergence(K1, K2):
    """Net outflow of each cell: K1(n1,n2) - K1(n1-1,n2) + K2(n1,n2) - K2(n1,n2-1)."""
    div = K1 + K2
    div[1:, :] -= K1[:-1, :]
    div[:, 1:] -= K2[:, :-1]
    return div


# =============================================================================
# E38: three-state model   [XN A.5]
# =============================================================================

def region_weights(P, reg):
    return np.array([P[reg == x].sum() for x in range(3)])


def lump_flux(L, P, reg):
    """Flux lumping: k_XY = (exact probability flux X -> Y)/pi_X; returns 3 x 3 generator Q (Q[Y, X])."""
    Lc = L.tocoo()
    Q = np.zeros((3, 3))
    m = Lc.row != Lc.col
    np.add.at(Q, (reg[Lc.row[m]], reg[Lc.col[m]]), Lc.data[m] * P[Lc.col[m]])
    np.fill_diagonal(Q, 0.0)
    Q /= region_weights(P, reg)[None, :]
    Q -= np.diag(Q.sum(axis=0))
    return Q


def chain_generator(a, b, c, e):
    """3-state chain 1 <-> C <-> 2: a = 1->C, b = C->1, c = C->2, e = 2->C; Q[Y, X] = rate X -> Y."""
    return np.array([[-a, b, 0.0], [a, -b - c, e], [0.0, c, -e]])


def slowest_rates(L, N, k=4):
    """Two slowest non-zero relaxation rates of a static generator (dense N <= 7, else ARPACK)."""
    if N <= DENSE_MAX:
        lam = np.linalg.eigvals(L.toarray())
        lam = lam[np.argsort(-lam.real)]
        return -lam[1].real, -lam[2].real, abs(lam[1].imag) + abs(lam[2].imag)
    E1, E2, _ = ex.gaps(L, k=k)
    return E1, E2, 0.0


def lump_spectral(L, P, reg, N):
    """Spectral lumping (documented choice, [XN] A.5 as implemented): keep the region weights pi_X exactly,
    the corner split b/c of the flux lumping, and the slowest relaxation rate E1 of L exactly (one overall
    rate scale). Returns Q, (a, b, c, e), E1, E2 (exact chain) and the model's second rate."""
    pi = region_weights(P, reg)
    Qf = lump_flux(L, P, reg)
    kappa = Qf[0, 1] / Qf[2, 1]                         # b/c: corner -> leg 1 over corner -> leg 2
    b, c = kappa, 1.0                                   # unit scale first
    a, e = b * pi[1] / pi[0], c * pi[1] / pi[2]         # stationarity pi1 a = piC b, pi2 e = piC c
    lam = np.sort(-np.linalg.eigvals(chain_generator(a, b, c, e)).real)
    E1, E2, _ = slowest_rates(L, N)
    s = E1 / lam[1]                                     # scale so the model's slowest rate is E1
    a, b, c, e = s * a, s * b, s * c, s * e
    Q = chain_generator(a, b, c, e)
    lam = np.sort(-np.linalg.eigvals(Q).real)
    return Q, (a, b, c, e), E1, E2, lam[2]


def conditional_d(P, reg, N):
    """Mean d = n1 - n2 inside each region for distribution P."""
    n1, n2 = numbers(N)
    d = n1 - n2
    return np.array([np.sum(P[reg == x] * d[reg == x]) / P[reg == x].sum() for x in range(3)])


def three_state_floquet(Q1, dbar, tau):
    """Exact 3 x 3 Floquet: Q2 = Pi Q1 Pi (swap legs), H3 = Pi exp(Q1 tau/2). Returns <d>(t_i), i = 0..99,
    with d(t) = sum_X p_X(t) dbar_X in the first half and d(t + tau/2) = -d(t) (CP), and p0."""
    Pi = np.array([2, 1, 0])
    H3 = sla.expm(Q1 * (tau / 2))[Pi, :]
    w, V = np.linalg.eig(H3)
    p0 = _periodic_from_eig(w, V)
    E_dt = sla.expm(Q1 * (tau / N_PHASE))
    p, d = p0, []
    for _ in range(N_PHASE // 2):
        d.append(p @ dbar)
        p = E_dt @ p
    d = np.array(d)
    return np.concatenate([d, -d]), p0


def three_state_model(N, b0, db, dcut_frac=0.2):
    """Lumped models (spectral and flux) of the first-half generator L1 and the static generator at b0."""
    reg = regions(N, dcut_frac)
    L1 = tilted_generator(N, b0, db)
    P1 = stationary(L1)
    Qs, rates, E1, E2, E2_model = lump_spectral(L1, P1, reg, N)
    Qf = lump_flux(L1, P1, reg)
    L0 = static_generator(N, b0)
    P0 = stationary(L0)
    Q0, rates0, E1_0, E2_0, E2m_0 = lump_spectral(L0, P0, reg, N)
    return {"reg": reg, "Q_spec": Qs, "rates": rates, "E1": E1, "E2": E2, "E2_model": E2_model,
            "Q_flux": Qf, "dbar": conditional_d(P0, reg, N), "dbar_half": conditional_d(P1, reg, N),
            "pi": region_weights(P1, reg),
            "static_rates": rates0, "static_E1": E1_0, "static_E2": E2_0, "static_E2_model": E2m_0,
            "static_pi": region_weights(P0, reg)}


# =============================================================================
# Scans (Part C) and CSV output
# =============================================================================

def header_lines(lines):
    import platform
    return [f"program: {PROGRAM} version {VERSION}", f"python {platform.python_version()}, numpy {np.__version__}",
            "rates: alpha1 = alpha2 = delta = gamma1 = gamma2 = 1; drive beta1 = b0 - db s(t), beta2 = b0 + db s(t), "
            "s = sgn sin(2 pi t/tau), b0 = 0.275"] + lines


def write_csv(name, lines, columns, rows):
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, name)
    with open(path, "w", newline="") as f:
        for h in header_lines(lines):
            f.write(f"# {h}\n")
        f.write(",".join(columns) + "\n")
        for r in rows:
            f.write(",".join(repr(float(v)) if isinstance(v, (float, np.floating)) else str(v) for v in r) + "\n")
    return path


def read_csv(name):
    path = os.path.join(DATA, name)
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f if not l.startswith("#")]
    cols = lines[0].split(",")
    rows = [l.split(",") for l in lines[1:]]
    out = {}
    for j, c in enumerate(cols):
        vals = [r[j] for r in rows]
        try:
            out[c] = np.array([float(v) for v in vals])
        except ValueError:
            out[c] = np.array(vals)
    return out


def e15_grid():
    """(N, db, tau) of family XS15 [XN C]: N = 4, 6, 8: 24 tau/N log-spaced in [0.05, 50]; N = 10: 10 in [0.1, 12]."""
    tasks = []
    for N in (4, 6, 8):
        for x in np.logspace(np.log10(0.05), np.log10(50.0), 24):
            for db in DBETAS:
                tasks.append((N, db, float(x * N)))
    for x in np.logspace(np.log10(0.1), np.log10(12.0), 10):
        for db in DBETAS:
            tasks.append((10, db, float(x * 10)))
    return tasks


def _e15_task(task):
    N, db, tau = task
    F = floquet_phase(N, B0, db, tau)
    eta = list(F["eta"]) + [np.nan] * (6 - len(F["eta"]))
    row = [N, db, tau, tau / N, F["spread"], F["A1"], F["A2"], F["d1"], F["phi"]]
    for z in eta:
        row += [complex(z).real, complex(z).imag]
    return row + [F["method"].replace(",", ";"), F["seconds"]]


def scan15(workers=WORKERS):
    """Family XS15: spread, lobe areas, d response and the H spectrum against tau."""
    tasks = sorted(e15_grid(), key=lambda t: -t[0] * t[2])   # longest first
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(_e15_task, tasks))
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    cols = ["N", "dbeta", "tau", "tau_over_N", "spread", "A1", "A2", "d1_amp", "d1_phase"]
    for j in range(1, 7):
        cols += [f"eta{j}_re", f"eta{j}_im"]
    cols += ["method", "seconds"]
    limits = []
    for N in (4, 6, 8, 10):
        s0 = static_spread(N, static_generator(N, B0))
        for db in DBETAS:
            limits.append(f"N = {N}, dbeta = {db}: spread(tau->0) = {s0!r}, "
                          f"spread(tau->inf) = {static_spread(N, tilted_generator(N, B0, db))!r}")
    path = write_csv("XS15_floquet_scan.csv",
                     ["method: half-period map H = S exp(L1 tau/2) [XN A.1]; N <= 7 dense expm + eig, "
                      "N >= 8 expm_multiply + ARPACK (k = 6, tol 1e-13)",
                      "spread and one-lobe areas as project rules section 2; d1 = first harmonic of <n1 - n2>(t_i), "
                      "d1_phase = lag behind s(t) (rad)", "eta_k: leading eigenvalues of H, mu_k = eta_k^2"] + limits
                     + [f"wall time {time.time() - t0:.1f} s, {workers} workers"], cols, rows)
    print(f"XS15: {len(rows)} points, {time.time() - t0:.0f} s -> {path}")
    return path


def scan16():
    """Family XS16: static spectra (N = 4..8, 10; beta = 0.275, 0.2675), H spectra come from XS15;
    pulse response at N = 6, 7 (modes) and 8 (transient only)."""
    t0 = time.time()
    rows = []
    for beta in (0.275, 0.2675):
        for N in (4, 5, 6, 7, 8, 10):
            lam = static_spectrum(N, beta, k=12 if N > DENSE_MAX else 0)
            fc = first_complex(lam)
            for j, z in enumerate(lam[:40]):
                rows.append([beta, N, j, z.real, z.imag])
            print(f"  beta {beta} N {N}: first complex {fc}", flush=True)
    p1 = write_csv("XS16_static_spectra.csv",
                   ["method: dense eigvals (N <= 7, all modes; first 40 listed) or ARPACK k = 12 on I + L/Omega (N >= 8)",
                    "modes sorted by -Re lambda; mode 0 = stationary"],
                   ["beta", "N", "mode", "re", "im"], rows)
    rows = []
    for N in (6, 7, 8):
        t, dn1, dd = pulse_response(N)
        if N <= DENSE_MAX:
            _, tot, real_part, cx_part, lam, w = pulse_modes(N)
        else:
            real_part = cx_part = np.full_like(t, np.nan)
        for j in range(len(t)):
            rows.append([N, t[j], dn1[j], dd[j], real_part[j], cx_part[j]])
    p2 = write_csv("XS16_pulse.csv",
                   ["method: exact transient (expm_multiply); protocol: static state at beta = 0.2675, then beta1 = 0.535 for dt = 10, then relax at 0.2675 "
                    "([PR] D10 scaled); t from the end of the pulse",
                    "dn1 = <n1>(t) - <n1>_inf, d = <n1 - n2>(t); real/complex = parts of dn1 from real/complex modes "
                    "(dense eig, N <= 7)"],
                   ["N", "t", "dn1", "d", "dn1_real_modes", "dn1_complex_modes"], rows)
    print(f"XS16: {time.time() - t0:.0f} s -> {p1}, {p2}")
    return p1, p2


def scan17(Ns=(4, 5, 6, 7, 8, 9, 10)):
    """Family XS17: exact flux summaries against N (beta = 0.275; 0.265, 0.285 at N = 10) and the N = 10 field."""
    t0 = time.time()
    rows = []
    for beta in (0.275, 0.265, 0.285):
        for N in (Ns if beta == 0.275 else (10,)):
            ts = time.time()
            F = flux_exact(N, beta)
            div = divergence(F["K1"], F["K2"])
            scale = np.max(np.abs(np.concatenate([F["K1"].ravel(), F["K2"].ravel()])))
            rows.append([beta, N, F["leg1"], F["leg2"], F["corner"], F["total"], F["peak"],
                         np.max(np.abs(F["om"] + F["om"].T)) / F["peak"], np.max(np.abs(div)) / scale,
                         time.time() - ts])
            print(f"  beta {beta} N {N}: leg1 {F['leg1']:.3e} peak {F['peak']:.3e}", flush=True)
            if N == 10 and beta == 0.275:
                field = F
    p1 = write_csv("XS17_flux_summary.csv",
                   ["method: exact stationary P (sparse LU N <= 8, ARPACK on I + L/Omega above); currents/curl as [CR] A.6 with expected rates (T = 1)",
                    "legs: d >= 0.2N, d <= -0.2N; corner |d| < 0.2N; cp_resid = max|om + om^T|/peak; "
                    "div_resid = max|divergence|/max|K|"],
                   ["beta", "N", "leg1", "leg2", "corner", "total", "peak", "cp_resid", "div_resid", "seconds"], rows)
    rows = []
    N = 10
    for a in range(N + 2):
        for b in range(N + 2):
            rows.append([a, b, field["p"][a, b], field["K1"][a, b], field["K2"][a, b], field["om"][a, b]])
    p2 = write_csv("XS17_flux_N10.csv", ["method: exact stationary currents (as XS17_flux_summary)", "N = 10, beta = 0.275; om[n1, n2] = curl of the plaquette with lower-left "
                                         "corner (n1, n2), counter-clockwise"],
                   ["n1", "n2", "p", "K1", "K2", "omega"], rows)
    print(f"XS17: {time.time() - t0:.0f} s -> {p1}, {p2}")
    return p1, p2


def scan38():
    """Family XS38: three-state models for each (N, db) of XS15 and their Floquet response on the XS15 taus."""
    t0 = time.time()
    xs = read_csv("XS15_floquet_scan.csv")
    rows, rate_lines = [], []
    for N in (4, 6, 8, 10):
        for db in DBETAS:
            M = three_state_model(N, B0, db)
            a, b, c, e = M["rates"]
            Qf = M["Q_flux"]
            rate_lines.append(
                f"N = {N}, db = {db}: spectral a b c e = {a:.6g} {b:.6g} {c:.6g} {e:.6g}; flux a b c e = "
                f"{Qf[1, 0]:.6g} {Qf[0, 1]:.6g} {Qf[2, 1]:.6g} {Qf[1, 2]:.6g}; E1 = {M['E1']:.6g}, E2 exact = "
                f"{M['E2']:.6g}, E2 model = {M['E2_model']:.6g}; pi = {np.round(M['pi'], 6).tolist()}; "
                f"dbar = {np.round(M['dbar'], 6).tolist()}; static: E1 = {M['static_E1']:.6g}, E2 = "
                f"{M['static_E2']:.6g}, E2 model = {M['static_E2_model']:.6g}")
            sel = (xs["N"] == N) & (xs["dbeta"] == db)
            for tau, amp, phi in zip(xs["tau"][sel], xs["d1_amp"][sel], xs["d1_phase"][sel]):
                ds, _ = three_state_floquet(M["Q_spec"], M["dbar"], tau)
                dfl, _ = three_state_floquet(M["Q_flux"], M["dbar"], tau)
                As, ps = response(ds)
                Af, pf = response(dfl)
                rows.append([N, db, tau, tau / N, amp, phi, As, ps, Af, pf])
    path = write_csv("XS38_three_state.csv",
                     ["method: three-state models, exact 3 x 3 Floquet (expm, half-period map)", "regions: leg 1 d >= 0.2N, corner |d| < 0.2N, leg 2 d <= -0.2N",
                      "spectral lumping: pi_X exact, corner split b/c from flux lumping, slowest rate E1 exact; "
                      "flux lumping: k_XY = flux X->Y / pi_X", "dbar_X: conditional mean of d in region X in the static "
                      "state at beta0 (time-independent; v1.0 draft used the half's own state, which makes d jump at "
                      "each switch and gives a non-zero amplitude at tau -> 0)"] + rate_lines,
                     ["N", "dbeta", "tau", "tau_over_N", "exact_amp", "exact_phase", "spec_amp", "spec_phase",
                      "flux_amp", "flux_phase"], rows)
    print(f"XS38: {time.time() - t0:.0f} s -> {path}")
    return path




# =============================================================================
# E15 addition: the sign reversal of the one-lobe area (found in XS15, [XN] I)
# =============================================================================

def lobe_first_half(N, b0, db, tau):
    """Signed one-lobe area A1 of lobe_areas (arc from the crossing in the first half to the one in the second
    half); the crossing indices stay in (0, 50) and (50, 100) on the whole XS15 grid, so the label is fixed."""
    F = floquet_phase(N, b0, db, tau)
    A1, A2, idx = ex.lobe_areas(F["n1"], F["n2"])
    assert 0 <= idx[0] < N_PHASE // 2 <= idx[1] < N_PHASE, f"crossings {idx}"
    return A1


def _zero_task(task):
    from scipy.optimize import brentq
    N, db, lo, hi = task
    f = lambda x: lobe_first_half(N, B0, db, x * N)
    x0 = brentq(f, lo, hi, xtol=1e-3)
    return [N, db, x0, lo, hi]


def scan15_zero(workers=WORKERS):
    """Family XS15z: tau*/N where the one-lobe area changes sign (loop orientation reverses), brackets from XS15."""
    xs = read_csv("XS15_floquet_scan.csv")
    tasks = []
    for N in (4, 6, 8, 10):
        for db in DBETAS:
            m = (xs["N"] == N) & (xs["dbeta"] == db)
            x, A = xs["tau_over_N"][m], xs["A1"][m]
            j = np.where(np.sign(A[:-1]) != np.sign(A[1:]))[0]
            if len(j):
                tasks.append((N, db, float(x[j[0]]), float(x[j[0] + 1])))
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(_zero_task, tasks))
    path = write_csv("XS15_area_zero.csv",
                     ["method: tau*/N = zero of the signed one-lobe area A1(tau) (brentq, xtol 1e-3 in tau/N), bracket from XS15",
                      f"wall time {time.time() - t0:.1f} s"],
                     ["N", "dbeta", "tau_star_over_N", "bracket_lo", "bracket_hi"], rows)
    print(f"XS15z: {len(rows)} zeros, {time.time() - t0:.0f} s -> {path}")
    return path



if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("scan15", "all"):
        scan15()
    if what in ("scan15z", "all"):
        scan15_zero()
    if what in ("scan16", "all"):
        scan16()
    if what in ("scan17", "all"):
        scan17()
    if what in ("scan38", "all"):
        scan38()
