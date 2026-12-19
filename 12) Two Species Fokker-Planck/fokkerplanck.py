"""fokkerplanck.py - stage 12: reduced Fokker-Planck models of the two-species TASEP. Library and run
driver.

Specification: FOKKERPLANCK_2SPECIES.md ([FP]) Parts A-I and FOKKERPLANCK_FIGURES.md ([FPF]).
Step 1 of [FP] Part I (v1.0): solver B.1-B.3, driven walker FW (A.5), thesis model FT (A.6).
Step 2 (v1.1): KMC input runs FK1-FK3 (C.1, C.2), Kramers-Moyal estimation (C.3), x(d) (C.4).
Step 3 adds the driven models C0 / C1 (Part D).

  python fokkerplanck.py FW          walker family: data/TF3_walker.csv (+ TF3b continuum check)
  python fokkerplanck.py FT          thesis model: data/TF6_thesis_model.csv (+ TF6b parameter scan)
  python fokkerplanck.py FT --fit    only the parameter scan of A.6 (linear response, seconds)
  python fokkerplanck.py FK1 FK2 FK3 KMC input runs (C.1, C.2; missing or stale files only)
  python fokkerplanck.py FC          FC0, FC1 (step 3): data/TF4_spread_vs_tau.csv, TF5_area_loops.csv
  python fokkerplanck.py KM          Kramers-Moyal estimation (C.3): data/TF2_km_coefficients.csv, TF2b;
                                     landscape and x(d): data/TF1_landscape.csv, TF2c_shock_position.csv

The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 code (marker =
the real source file and its VERSION; checked byte for byte by test F33): never edit them here.
Imports of other stages are read-only and lazy: folder 5 (tasep2_exact) and folder 11 (meanfield).
Run with python.org Python 3.12 (project rules section 3), not Spyder's runtime Python.
"""

import hashlib
import importlib.util
import math
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.linalg import expm, solve_banded
from scipy.sparse.linalg import LinearOperator, gmres

VERSION = "1.3"
HERE = os.path.dirname(os.path.abspath(__file__))
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
STAGE6 = os.path.join(HERE, "..", "6) Two-Species BKL Monte Carlo")
STAGE8 = os.path.join(HERE, "..", "8) Two Species Large N")
STAGE11 = os.path.join(HERE, "..", "11) Two Species Mean Field")
MAIN = os.path.join(HERE, "..", "..")                       # the project folder with the PDFs
EXT = ".exe" if os.name == "nt" else ""
EXE = os.path.join(STAGE6, "tasep2" + EXT)                  # existing executable (never rebuilt here)
TASEP2_C = os.path.join(STAGE6, "tasep2.c")
DATA = os.path.join(HERE, "data")
REF = os.path.join(HERE, "Ref Figures")
K_PHASE = 100                                               # phase points t_i = i tau / 100
DT_MAX = 1.0                                                # B.1: dt = tau / (100 k), dt_max = 1


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def exact2():
    """tasep2_exact.py (folder 5), imported read-only: lobe_areas, cp_permutation."""
    return load("tasep2_exact", os.path.join(STAGE5, "tasep2_exact.py"))


def meanfield():
    """meanfield.py (folder 11), imported read-only: closed_form, J_onespecies, DWT functions."""
    return load("meanfield", os.path.join(STAGE11, "meanfield.py"))


def workers_default():
    return max(1, (os.cpu_count() or 2) - 2)


# =============================================================================
# Copied verbatim from stage 8 (project rules folder rules; test F33)
# =============================================================================

# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function fmt; do not edit here
def fmt(x):
    """Number in a file name: 0.265 -> '0.265', 1.0 -> '1'."""
    return f"{x:g}"
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function Run; do not edit here
class Run:
    """One call of tasep2. Rates default to the article: alpha1 = alpha2 = delta = 1."""

    def __init__(self, family, N, b1, t_warm, T, seed, b2=None, init="empty", a1=1.0, a2=1.0,
                 delta=1.0, opts=(), exe=None, name=None):
        b2 = b1 if b2 is None else b2
        self.family, self.N, self.b1, self.b2, self.seed, self.init = family, N, b1, b2, seed, init
        self.a2, self.T, self.t_warm = a2, T, t_warm
        if name is None:                                       # Part G file name
            name = f"{family}_N{N}_b{fmt(b1)}" + (f"_b2{fmt(b2)}" if b2 != b1 else "")
            name += f"_s{seed}" + (f"_{init}" if init != "empty" else "")
        self.name = name
        self.path = os.path.join(DATA, name + ".csv")
        self.exe = exe or EXE
        self.args = [str(N)] + [repr(float(x)) for x in (a1, a2, b1, b2, delta, t_warm, T)]
        self.args += [str(seed)] + (["--init", init] if init != "empty" else [])
        self.args += [str(o) for o in opts]
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function sha256; do not edit here
def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function run_args_line; do not edit here
def run_args_line(r):
    return "# run_args = " + " ".join(r.args)
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function is_current; do not edit here
def is_current(r):
    """True if r.path exists and was made with exactly these arguments (stale files rerun)."""
    if not os.path.exists(r.path):
        return False
    with open(r.path) as f:
        for _ in range(5):
            if f.readline().rstrip("\n") == run_args_line(r):
                return True
    return False
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function build_line; do not edit here
def build_line(exe):
    """Which binary ran: the build of build.bat in folder 6 on this machine (user rule)."""
    return (f"# build = {os.path.basename(exe)} made by '6) Two-Species BKL Monte Carlo/build.bat' "
            f"on {platform.system()} ({platform.node()}); exe_sha256 {sha256(exe)}")
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function NO_RUN; do not edit here
NO_RUN = False    # True: never start tasep2 (analysis in the cloud of runs made on the PC)
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function run_one; do not edit here
def run_one(r):
    tmp = r.path + ".tmp"
    subprocess.run([r.exe] + r.args + ["--out", tmp], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(tmp) as f:
        body = f.read()
    # driver name from __file__ (stage-neutral refactor 2026-11-30, output byte-identical,
    # VERSION kept): a verbatim copy in a later stage names its own driver
    head = (f"# driver = {os.path.basename(__file__)} {VERSION}\n# tasep2_c_sha256 = {sha256(TASEP2_C)}\n"
            f"{run_args_line(r)}\n{build_line(r.exe)}\n")
    with open(r.path, "w", newline="\n") as f:                 # overwrite in place (Part G)
        f.write(head + body)
    os.remove(tmp)
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function execute; do not edit here
def execute(runs, reuse=True, workers=None):
    """Run what is missing (or stale), in parallel; return {name: parsed output}."""
    os.makedirs(DATA, exist_ok=True)
    todo = [r for r in runs if not (reuse and is_current(r))]
    if NO_RUN and todo:
        raise FileNotFoundError(f"{len(todo)} run files missing or stale (NO_RUN), first: "
                                f"{todo[0].name}; make them on the PC")
    workers = workers or max(1, (os.cpu_count() or 2))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run_one, todo))
    return {r.name: read_output(r.path) for r in runs}
# END COPY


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


# =============================================================================
# B.1 Generator and time stepping (birth-death chain, zero flux at both ends)
# =============================================================================
# Convention: dP/dt = Q P (columns sum to 0). State k = 0..n-1; wp[k] = rate k -> k+1,
# wm[k] = rate k -> k-1; wp[n-1] = wm[0] = 0 (zero flux). Banded layout of scipy.linalg.solve_banded
# with (l, u) = (1, 1): ab[0, k+1] = Q[k, k+1] = wm[k+1], ab[1, k] = Q[k, k], ab[2, k] = Q[k+1, k] = wp[k].

def rates_from_AB(A, B):
    """Birth-death rates of the Fokker-Planck form (A.1): w+- = B +- A/2, zero flux at the ends.
    A, B: arrays over the n states (d = -N..N for the TASEP chain). Raises if a rate is negative."""
    A, B = np.asarray(A, float), np.asarray(B, float)
    wp, wm = B + 0.5 * A, B - 0.5 * A
    wp[-1] = 0.0
    wm[0] = 0.0
    if wp.min() < 0.0 or wm.min() < 0.0:
        raise ValueError(f"negative rate (|A| > 2B somewhere): min w+ {wp.min():.3g}, min w- {wm.min():.3g}")
    return wp, wm


def banded_generator(wp, wm):
    """Q of the birth-death chain as a (3, n) banded array."""
    wp, wm = np.asarray(wp, float), np.asarray(wm, float)
    if wp[-1] != 0.0 or wm[0] != 0.0:
        raise ValueError("zero flux at the ends requires wp[-1] = wm[0] = 0")
    ab = np.zeros((3, len(wp)))
    ab[1] = -(wp + wm)
    ab[0, 1:] = wm[1:]
    ab[2, :-1] = wp[:-1]
    return ab


def dense_generator(ab):
    n = ab.shape[1]
    Q = np.diag(ab[1].copy())
    Q += np.diag(ab[0, 1:], 1)
    Q += np.diag(ab[2, :-1], -1)
    return Q


def band_mul(ab, p):
    """Q p for a banded Q; p is a vector (n) or a matrix (n, m)."""
    if p.ndim == 1:
        y = ab[1] * p
        y[:-1] += ab[0, 1:] * p[1:]
        y[1:] += ab[2, :-1] * p[:-1]
    else:
        y = ab[1][:, None] * p
        y[:-1] += ab[0, 1:][:, None] * p[1:]
        y[1:] += ab[2, :-1][:, None] * p[:-1]
    return y


class CNStep:
    """One Crank-Nicolson step (I - dt/2 Q) p' = (I + dt/2 Q) p, tridiagonal solve."""

    def __init__(self, ab, dt):
        self.ab, self.dt = ab, dt
        L = -0.5 * dt * ab
        L[1] += 1.0
        self.L = L

    def __call__(self, p):
        rhs = p + 0.5 * self.dt * band_mul(self.ab, p)
        return solve_banded((1, 1), self.L, rhs, check_finite=False)


def period_grid(tau, dt_max=DT_MAX, kmult=1):
    """B.1 / [MF] C.1: k steps per phase interval, dt = tau / (100 k), every switch and every
    phase point a step boundary. kmult refines (convergence tests)."""
    k = math.ceil(tau / (K_PHASE * dt_max)) * kmult
    return k, tau / (K_PHASE * k)


def cn_period(gen, tau, p0, dt_max=DT_MAX, kmult=1, record=False, cache=True):
    """Propagate p0 over one period t = 0 .. tau by Crank-Nicolson.

    gen(t_mid) -> banded generator valid at the mid-point t_mid of each step (second order for a
    drift that changes inside a half-period; for a piecewise constant square wave the mid-point
    never straddles a switch, because dt divides tau/2). cache=True keeps one CNStep per distinct
    generator object (the square wave has two). record=True also returns P(t_i), i = 0..99.
    """
    k, dt = period_grid(tau, dt_max, kmult)
    steps = {}
    p = np.array(p0, float)
    rec = [p.copy()] if record else None
    for i in range(K_PHASE * k):
        ab = gen((i + 0.5) * dt)
        st = steps.get(id(ab)) if cache else None
        if st is None:
            st = CNStep(ab, dt)
            if cache:
                steps[id(ab)] = st
        p = st(p)
        if record and (i + 1) % k == 0 and i + 1 < K_PHASE * k:
            rec.append(p.copy())
    return (p, np.array(rec)) if record else p


def square_gen(ab_first, ab_second, tau):
    """gen(t) of the square-wave drive: first half-period ab_first (s = +1), second ab_second."""
    return lambda t: ab_first if (t % tau) < 0.5 * tau else ab_second


# =============================================================================
# B.2 Periodic state
# =============================================================================

def monodromy_expm(ab_first, ab_second, tau):
    """Dense one-period map M = exp(Q2 tau/2) exp(Q1 tau/2) (exact for the square wave)."""
    Q1, Q2 = dense_generator(ab_first), dense_generator(ab_second)
    return expm(0.5 * tau * Q2) @ expm(0.5 * tau * Q1)


def eigvec_one(M):
    """Eigenvector of M with eigenvalue 1 (the eigenvalue closest to 1), real, normalised to sum 1.
    Returns (p, |lambda - 1|, gap to the next eigenvalue's modulus 1 - |lambda_2|)."""
    w, v = np.linalg.eig(M)
    k = int(np.argmin(np.abs(w - 1.0)))
    p = v[:, k]
    p = p / p.sum()
    others = np.delete(np.abs(w), k)
    return p.real, float(abs(w[k] - 1.0)), float(1.0 - others.max())


def monodromy_apply(apply_M, n):
    """Dense matrix of a linear operator (columns = images of unit vectors)."""
    M = np.empty((n, n))
    eye = np.eye(n)
    for j in range(n):
        M[:, j] = apply_M(eye[:, j])
    return M


def periodic_gmres(apply_M, p0, tol=1e-12, restart=60, max_restarts=40):
    """Periodic state of a linear one-period map M (mass conserving) by GMRES.

    Solve (M - I) q = (I - M) p0 on the perturbations with sum 0. M - I is singular on the full
    space (right null vector = the periodic state, which has sum 1); rounding errors of the order
    1e-14 per matvec would let GMRES wander along that null direction (the residual does not see
    it), so every vector is projected onto sum 0 (v -> v - sum(v)/n) before and after the
    matvec; the restricted operator is nonsingular. Stop at ||M p - p||_1 < tol.
    Returns (p, matvecs, residual_1norm)."""
    n = len(p0)
    p0 = np.asarray(p0, float) / np.sum(p0)
    count = [0]

    def proj(v):
        return v - v.sum() / n

    def mv(q):
        count[0] += 1
        q = proj(np.asarray(q, float))
        return proj(apply_M(q) - q)

    count[0] += 1
    Mp0 = apply_M(p0)
    b = proj(p0 - Mp0)
    q = np.zeros(n)
    res = float(np.abs(Mp0 - p0).sum())
    op = LinearOperator((n, n), matvec=mv, dtype=float)
    for _ in range(max_restarts):
        if res < tol:
            break
        q, _info = gmres(op, b, x0=q, rtol=0.0, atol=1e-3 * tol, restart=restart, maxiter=1)
        q = proj(q)
        count[0] += 1
        p = p0 + q
        res = float(np.abs(apply_M(p) - p).sum())
    return p0 + q, count[0], res


def spread_d(P, d):
    """mean and variance of d for each row of P (phase points x states)."""
    m = P @ d
    return m, P @ (d * d) - m * m


# =============================================================================
# B.3 Static checks
# =============================================================================

def stationary_closed(wp, wm):
    """Stationary state of a 1D zero-flux chain: P_{k+1} / P_k = w+_k / w-_{k+1} (exact)."""
    wp, wm = np.asarray(wp, float), np.asarray(wm, float)
    lg = np.concatenate([[0.0], np.cumsum(np.log(wp[:-1]) - np.log(wm[1:]))])
    lg -= lg.max()
    p = np.exp(lg)
    return p / p.sum()


def stationary_null(ab):
    """Stationary state from the null space of Q (independent route, dense)."""
    Q = dense_generator(ab)
    n = Q.shape[0]
    A = np.vstack([Q, np.ones((1, n))])
    b = np.zeros(n + 1)
    b[-1] = 1.0
    return np.linalg.lstsq(A, b, rcond=None)[0]


def flip_time(ab):
    """1 / |lambda_1| with lambda_1 the slowest nonzero eigenvalue of Q (birth-death: real spectrum)."""
    w = np.sort(np.linalg.eigvals(dense_generator(ab)).real)[::-1]
    return 1.0 / abs(w[1])


# =============================================================================
# A.5 / FW: the driven walker in a box
# =============================================================================
# Sites x = 0, h, ..., L (spacing h = 1/m), reflecting ends, hop rates D/h^2 +- v s/(2h): drift v s,
# diffusion D. m = 1 is the discrete walker of [FP] Part F; m > 1 refines the lattice (continuum limit).

WALKER_D = 0.4855                    # domain-wall D with mean-field plateaus at 0.275 (factor 1/2), Part F
WALKER_V = (0.17646, 0.07309)        # quasi-static domain-wall speeds at Delta beta = 0.1, 0.05
WALKER_L = 200


def walker_gens(L, D, v, m=1):
    n = m * L + 1
    r = D * m * m + 0.5 * v * m
    l = D * m * m - 0.5 * v * m
    if l < 0.0:
        raise ValueError("lattice too coarse: negative hop rate")
    wp, wm = np.full(n, r), np.full(n, l)
    wp[-1] = 0.0
    wm[0] = 0.0
    first = banded_generator(wp, wm)
    wp2, wm2 = np.full(n, l), np.full(n, r)
    wp2[-1] = 0.0
    wm2[0] = 0.0
    return first, banded_generator(wp2, wm2)


def walker_periodic(L, D, v, tau, m=1):
    """Periodic state of the walker by dense expm. Returns dict: x (grid), p0, <x>(t_i) i = 0..99,
    amplitude = max - min, x0 = <x>(0), xhalf = <x>(tau/2), gap, closure = ||P(tau) - P(0)||_1."""
    first, second = walker_gens(L, D, v, m)
    n = first.shape[1]
    x = np.arange(n) / m
    E1 = expm(dense_generator(first) * (0.5 * tau))
    E2 = E1[::-1, ::-1]                      # the second-half generator is the first reversed in x
    p0, err1, gap = eigvec_one(E2 @ E1)
    e1 = expm(dense_generator(first) * (tau / K_PHASE))
    e2 = e1[::-1, ::-1]
    xs, p = [], p0.copy()
    for i in range(K_PHASE):
        xs.append(float(x @ p))
        p = (e1 if i < K_PHASE // 2 else e2) @ p
    xs = np.array(xs)
    return {"x": x, "p0": p0, "xs": xs, "amplitude": float(xs.max() - xs.min()), "x0": float(xs[0]),
            "xhalf": float(xs[K_PHASE // 2]), "gap": gap, "closure": float(np.abs(p - p0).sum())}


def extrapolate_h(hs, fs):
    """h -> 0 limit of f(h) = f0 + a h + b h^2 from three lattice spacings (exact solve). A reflecting
    wall on a lattice of sites 0..L is a cell-centred wall, so the error is O(h) when the walker sits
    at the wall (saturated response) and O(h^2) otherwise; both terms are kept."""
    hs = np.asarray(hs, float)
    V = np.vander(hs, 3, increasing=True)
    return float(np.linalg.solve(V, np.asarray(fs, float))[0])


def walker_continuum(L, D, v, tau, ms=(1, 2, 4)):
    """Continuum limit by lattice refinement (m = 1, 2, 4) and extrapolation in h = 1/m
    (amplitude, x0, xhalf). Returns the extrapolated values and the raw values per m."""
    raw = {m: walker_periodic(L, D, v, tau, m) for m in ms}
    hs = [1.0 / m for m in ms]
    out = {"raw": {m: (raw[m]["amplitude"], raw[m]["x0"], raw[m]["xhalf"]) for m in ms}}
    for k in ("amplitude", "x0", "xhalf"):
        out[k] = extrapolate_h(hs, [raw[m][k] for m in ms])
    return out


def walker_series(L, D, v, tau, K=400, M=2400):
    """Continuum periodic state by the exact eigenfunction series (A.5). Robin problem for each sign
    s: P = exp(s a x) u, a = v / (2 D); u_0 = exp(s a x), u_n = cos k x + (s a / k) sin k x,
    k = n pi / L, eigenvalue -(D k^2 + v^2 / (4 D)). Stable only for P e = v L / D of order 10
    (the series has dynamic range exp(P e): beyond that the exponential gauge loses all digits;
    why the refinement route above is used at the Part F parameters)."""
    xq, wq = np.polynomial.legendre.leggauss(M)
    x = 0.5 * L * (xq + 1.0)
    w = 0.5 * L * wq
    a0 = v / (2.0 * D)
    k = np.arange(1, K) * np.pi / L
    lam = np.concatenate([[0.0], -(D * k * k + v * v / (4.0 * D))])
    basis = {}
    for s in (+1, -1):
        a = s * a0
        U = np.empty((M, K))
        U[:, 0] = np.exp(a * x)
        U[:, 1:] = np.cos(np.outer(x, k)) + (a / k) * np.sin(np.outer(x, k))
        norm = (U * U * w[:, None]).sum(axis=0)
        A = np.exp(a * x)[:, None] * U                      # P(x_j) = sum_n c_n e^{lam t} A_jn  (n >= 1)
        A[:, 0] = np.exp(2 * a * x)                         # n = 0: u_0 exp(a x)
        B = (U * (w * np.exp(-a * x))[:, None]).T / norm[:, None]
        basis[s] = (A, B)
    Ap, Bp = basis[+1]
    Am, Bm = basis[-1]

    def dec(t):
        return np.exp(lam * t)

    Cmat = (dec(0.5 * tau)[:, None] * (Bm @ Ap)) * dec(0.5 * tau)[None, :] @ (Bp @ Am)
    w_, v_ = np.linalg.eig(Cmat)
    j = int(np.argmin(np.abs(w_ - 1.0)))
    c = v_[:, j].real
    p = Am @ c
    p = p / (w @ p)
    xs = []
    for i in range(K_PHASE):
        xs.append(float(w @ (x * p)))
        A_, B_ = (Ap, Bp) if i < K_PHASE // 2 else (Am, Bm)
        p = A_ @ (dec(tau / K_PHASE) * (B_ @ p))
    xs = np.array(xs)
    return {"xs": xs, "amplitude": float(xs.max() - xs.min()), "x0": float(xs[0]),
            "xhalf": float(xs[K_PHASE // 2]), "eig1_err": float(abs(w_[j] - 1.0))}


# Part F reference values: (v, tau/N) -> (amplitude, <x>(0), <x>(tau/2))
PART_F = {
    (0.17646, 0.5): (8.6873, 95.6564, 104.3436), (0.17646, 1): (17.3065, 91.3467, 108.6533),
    (0.17646, 2): (34.4613, 82.7694, 117.2306), (0.17646, 5): (85.2607, 57.3696, 142.6304),
    (0.17646, 10): (163.4166, 18.2917, 181.7083), (0.17646, 20): (195.4948, 2.2526, 197.7474),
    (0.17646, 50): (195.4973, 2.2513, 197.7487),
    (0.07309, 0.5): (3.5908, 98.2046, 101.7954), (0.07309, 1): (7.1358, 96.4321, 103.5679),
    (0.07309, 2): (14.1528, 92.9236, 107.0764), (0.07309, 5): (34.8736, 82.5632, 117.4368),
    (0.07309, 10): (68.6142, 65.6929, 134.3071), (0.07309, 20): (131.4786, 34.2607, 165.7393),
    (0.07309, 50): (187.5768, 6.2116, 193.7884),
}


def walker_grid():
    """tau/N: 40 log-spaced points 0.1..50 plus the 7 Part F values (47 distinct points)."""
    g = set(np.round(np.logspace(-1, np.log10(50.0), 40), 6)) | {0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0}
    return sorted(g)


def fw_point(task):
    v, ton = task
    r = walker_periodic(WALKER_L, WALKER_D, v, ton * WALKER_L)
    return (v, ton, ton * WALKER_L, r["amplitude"], r["x0"], r["xhalf"], r["gap"], r["closure"])


def csv_header(f, what, extra=()):
    f.write(f"# {what}\n# program = fokkerplanck.py {VERSION}; stage 12 ([FP] Part {{B, D}})\n")
    f.write(f"# python {platform.python_version()}, numpy {np.__version__}; date {time.strftime('%Y-%m-%d')}\n")
    for line in extra:
        f.write(f"# {line}\n")


def run_fw(workers=None):
    import multiprocessing as mp
    tasks = [(v, t) for v in WALKER_V for t in walker_grid()]
    t0 = time.perf_counter()
    with make_pool(workers) as pool:
        rows = pool.map(fw_point, tasks)
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, "TF3_walker.csv")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "FW: driven walker in a box, periodic state by dense expm of the one-period map",
                   [f"model = walker, sites 0..L, L = {WALKER_L}, hop rates D +- v s/2 (drift v s, diffusion D)",
                    f"D = {WALKER_D}, v = {WALKER_V[0]} and {WALKER_V[1]} (Delta beta = 0.1, 0.05; [FP] Part F)",
                    "tau/N: 40 log-spaced 0.1..50 plus the 7 Part F values (46 distinct points); 100 phase points t_i = i tau/100",
                    "amplitude = max - min of <x>(t_i); x0 = <x>(0); xhalf = <x>(tau/2); gap = 1 - |mu_2| of the one-period map",
                    "closure = ||P(tau) - P(0)||_1 (consistency of the phase propagation)"])
        f.write("v,tau_over_N,tau,amplitude,x0,xhalf,gap,closure\n")
        for r in rows:
            f.write(f"{r[0]:g},{r[1]:.6g},{r[2]:.8g},{r[3]:.10f},{r[4]:.10f},{r[5]:.10f},{r[6]:.6e},{r[7]:.3e}\n")
    return rows, time.perf_counter() - t0


CONT_L = (200, 800)
CONT_TON = (1.0, 5.0, 20.0)


def fw_continuum_point(task):
    L, ton = task
    d = walker_periodic(L, WALKER_D, WALKER_V[0], ton * L, 1)
    c = walker_continuum(L, WALKER_D, WALKER_V[0], ton * L, (1, 2, 4))
    return (L, ton, d["amplitude"], c["amplitude"], *[c["raw"][m][0] for m in (1, 2, 4)],
            d["x0"], c["x0"])


def run_fw_continuum(workers=None):
    """F8 data: discrete walker against its continuum limit (lattice refinement m = 1, 2, 4 and
    extrapolation f0 + a h + b h^2), L = 200 and 800, v = 0.17646."""
    import multiprocessing as mp
    t0 = time.perf_counter()
    tasks = [(L, t) for L in CONT_L for t in CONT_TON]
    with make_pool(min(len(tasks), workers or workers_default())) as pool:
        rows = pool.map(fw_continuum_point, tasks)
    path = os.path.join(DATA, "TF3b_walker_continuum.csv")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "FW continuum check (F8): discrete walker (m = 1) against the continuum limit",
                   [f"D = {WALKER_D}, v = {WALKER_V[0]}; sites 0..L, spacing h = 1/m, hop rates D m^2 +- v m s/2",
                    "continuum value: extrapolation of f(h) = f0 + a h + b h^2 from m = 1, 2, 4 (reflecting wall = cell-centred, "
                    "so an O(h) term appears when the walker sits at the wall); the eigenfunction series agrees with this "
                    "route to 2e-6 at v L / D = 8 (test F8a); at v L / D = 72 and 290 the series is ill conditioned"])
        f.write("L,tau_over_N,amp_discrete,amp_continuum,amp_m1,amp_m2,amp_m4,x0_discrete,x0_continuum\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]:g}," + ",".join(f"{x:.8f}" for x in r[2:]) + "\n")
    return rows, time.perf_counter() - t0


# =============================================================================
# A.6 / FT: the thesis model [YT] Eq. (4.4)
# =============================================================================
# dP/dtheta = Gamma d_z [ P (V'(z) - eps cos(2 pi z / lam) sin(theta)) ] + Dif d_z^2 P.
# The force term multiplies P (physical Fokker-Planck form, [YT] Eq. 4.1; the printed Eq. 4.4 has the
# bracket without P, read as a typo). Finite-volume (Scharfetter-Gummel) discretisation: the chain of
# B.1 with w+_j = Dif/h^2 B(-xi), w-_{j+1} = Dif/h^2 B(xi), B(x) = x / (exp(x) - 1) and xi the
# dimensionless drift of the cell; with xi built from the exact potential difference, the static
# state is exactly exp(-Gamma V / Dif) on the mesh (test F11).

THESIS_NMESH = 256
THESIS_STEPS = 400            # Crank-Nicolson steps per period of theta
THESIS_EPS = 1e-3             # linear-response amplitude (test F10)
# Gamma = Gam_hat lam / (2 pi), Dif = Dif_hat lam / (2 pi) ([YT] Table 4.1: both are proportional to 1/omega,
# i.e. to lam at fixed v and L); set by fit_thesis() and recorded in data/TF6b_thesis_fit.csv.
FIT_KAPPAS = tuple(np.round(np.logspace(0.0, 2.0, 9), 6))        # Gamma / Dif = Gam_hat / Dif_hat
FIT_DIFS = tuple(np.round(np.logspace(-1.0, 1.0, 17), 6))          # Dif_hat = D / (v L)
FIT_TARGET = (0.6, 0.65)       # [YT] Fig. 4.1, x0/L = 0.08: minimum of S (point A) and maximum of C


def bern(x):
    """B(x) = x / (exp(x) - 1), B(0) = 1, stable for large |x|."""
    x = np.asarray(x, float)
    out = np.ones_like(x)
    nz = np.abs(x) > 1e-8
    with np.errstate(over="ignore"):
        out[nz] = x[nz] / np.expm1(x[nz])
    small = ~nz
    out[small] = 1.0 - 0.5 * x[small]
    return out


def thesis_mesh(r, n=THESIS_NMESH):
    zmax = 0.5 + 3.0 * r
    z = np.linspace(-zmax, zmax, n)
    return z, z[1] - z[0]


def thesis_potential(z, r):
    """[YT] Eq. 4.2 scaled: 0 for |z| < 1/2, (|z| - 1/2)^2 / r^2 outside (r = x0 / L)."""
    return np.where(np.abs(z) < 0.5, 0.0, (np.abs(z) - 0.5) ** 2 / r ** 2)


def thesis_banded(r, lam, kappa, dif_hat, eps, sin_theta, mesh=None):
    """Banded generator at one value of sin(theta). Gamma = kappa dif; dif = dif_hat lam / (2 pi)."""
    z, h = mesh if mesh is not None else thesis_mesh(r)
    dif = dif_hat * lam / (2.0 * math.pi)
    gam = kappa * dif
    V = thesis_potential(z, r)
    zm = 0.5 * (z[:-1] + z[1:])
    xi = (-gam * np.diff(V) + gam * eps * h * np.cos(2.0 * math.pi * zm / lam) * sin_theta) / dif
    wp = np.zeros(len(z))
    wm = np.zeros(len(z))
    wp[:-1] = dif / h ** 2 * bern(-xi)
    wm[1:] = dif / h ** 2 * bern(xi)
    return banded_generator(wp, wm), (wp, wm)


def thesis_static(r, kappa, mesh=None):
    z, h = mesh if mesh is not None else thesis_mesh(r)
    ab, (wp, wm) = thesis_banded(r, 1.0, kappa, 1.0, 0.0, 0.0, (z, h))
    return stationary_closed(wp, wm)


def thesis_linear_response(r, lam, kappa, dif_hat, es=1e-6):
    """C and S per unit eps in the linear-response limit (frequency domain, exact for the mesh):
    z(theta) = Im(m e^{i theta}), S = Re(m) / 2, C = Im(m) / 2 ([YT] Eq. 4.5). Returns (C, S) / eps."""
    mesh = thesis_mesh(r)
    z, h = mesh
    ab0, (wp0, wm0) = thesis_banded(r, lam, kappa, dif_hat, 0.0, 0.0, mesh)
    P0 = stationary_closed(wp0, wm0)
    abp, _ = thesis_banded(r, lam, kappa, dif_hat, es, 1.0, mesh)
    abm, _ = thesis_banded(r, lam, kappa, dif_hat, -es, 1.0, mesh)
    Q1P0 = band_mul((abp - abm) / (2.0 * es), P0)
    n = len(z)
    # solve (i I - Q0) p = Q1 P0 with the banded complex solver
    L = -ab0.astype(complex)
    L[1] += 1j
    p = solve_banded((1, 1), L, Q1P0.astype(complex), check_finite=False)
    m = z @ p
    return 0.5 * m.imag, 0.5 * m.real


def thesis_period(r, lam, kappa, dif_hat, eps, steps=THESIS_STEPS):
    """Periodic state of the time-stepped model (Crank-Nicolson, sin(theta) evaluated at the mid-point
    of each step) from the dense one-period map. Returns dict with z(theta_i), C, S, P(0), gap."""
    mesh = thesis_mesh(r)
    z, h = mesh
    n = len(z)
    dth = 2.0 * math.pi / steps
    cache = {}
    M = np.eye(n)
    zs = np.empty(steps)
    Ms = []
    for i in range(steps):
        th = (i + 0.5) * dth
        ab, _ = thesis_banded(r, lam, kappa, dif_hat, eps, math.sin(th), mesh)
        M = CNStep(ab, dth)(M)
    p0, err1, gap = eigvec_one(M)
    # phase points: propagate once more from the periodic state, theta_i = i dth (end of step i - 1)
    p = p0.copy()
    zs[0] = z @ p
    for i in range(steps - 1):
        th = (i + 0.5) * dth
        ab, _ = thesis_banded(r, lam, kappa, dif_hat, eps, math.sin(th), mesh)
        p = CNStep(ab, dth)(p)
        zs[i + 1] = z @ p
    th_i = np.arange(steps) * dth
    C = float(np.mean(zs * np.cos(th_i)))
    S = float(np.mean(zs * np.sin(th_i)))
    return {"z": zs, "C": C, "S": S, "p0": p0, "gap": gap, "err1": err1}


LAMBDAS = np.round(np.arange(0.2, 1.8001, 0.02), 6)
X0_OVER_L = (0.08, 0.2, 0.5, 1.0)


def extrema_xy(y, x):
    """Interior local extrema of y(x) as (x, y) pairs."""
    y = np.asarray(y)
    return [(float(x[i]), float(y[i])) for i in range(1, len(y) - 1) if (y[i] - y[i - 1]) * (y[i + 1] - y[i]) < 0]


def peak(y, x, sign):
    """Position of the global minimum (sign = -1) or maximum (sign = +1) of y(x) over x < 1.2, refined
    by a parabola through the three points around it."""
    m = x < 1.2
    yy = np.where(m, sign * y, -np.inf)
    i = int(np.argmax(yy))
    if 0 < i < len(x) - 1:
        a, b, c = yy[i - 1], yy[i], yy[i + 1]
        den = a - 2.0 * b + c
        if den != 0.0:
            return float(x[i] + 0.5 * (x[1] - x[0]) * (a - c) / den)
    return float(x[i])


def fit_features(task):
    """Positions of the S minimum and the C maximum below lam = 1.2 (A.6 fit) for one (kappa, dif_hat)."""
    kappa, dif_hat = task
    CS = np.array([thesis_linear_response(0.08, lam, kappa, dif_hat) for lam in LAMBDAS])
    return peak(CS[:, 1], LAMBDAS, -1), peak(CS[:, 0], LAMBDAS, +1), float(CS[:, 1].min()), float(CS[-1, 1])


def fit_thesis(workers=None):
    """The documented choice of Gamma_hat, Dif_hat (A.6): the grid point minimising
    |lam(S min) - 0.6| + |lam(C max) - 0.65| at x0/L = 0.08. Returns (best, rows)."""
    import multiprocessing as mp
    tasks = [(k, d) for k in FIT_KAPPAS for d in FIT_DIFS]
    with make_pool(workers) as pool:
        feats = pool.map(fit_features, tasks)
    rows = [(k, d, a, c, abs(a - FIT_TARGET[0]) + abs(c - FIT_TARGET[1]), smin, s18)
            for (k, d), (a, c, smin, s18) in zip(tasks, feats)]
    best = min(rows, key=lambda r: r[4])
    return best, rows


# the result of fit_thesis() at version 1.0 (reproduced and compared by test F12)
THESIS_PARAMS = {"kappa": 1.778279, "dif_hat": 10.0}


def ft_point(task):
    r, lam = task
    k, d = THESIS_PARAMS["kappa"], THESIS_PARAMS["dif_hat"]
    c1, s1 = thesis_linear_response(r, lam, k, d)
    out = [r, lam, c1, s1]
    for eps in (THESIS_EPS, 2 * THESIS_EPS):
        t = thesis_period(r, lam, k, d, eps)
        out += [t["C"] / eps, t["S"] / eps]
    return tuple(out)


def run_ft(workers=None, fit=True):
    import multiprocessing as mp
    t0 = time.perf_counter()
    os.makedirs(DATA, exist_ok=True)
    best, rows = fit_thesis(workers)
    with open(os.path.join(DATA, "TF6b_thesis_fit.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "FT parameter scan (A.6): kappa = Gamma/Dif and Dif_hat = D/(vL), x0/L = 0.08, linear response",
                   [f"target: S minimum at lam = {FIT_TARGET[0]} (point A), C maximum at lam = {FIT_TARGET[1]} ([YT] Fig. 4.1)",
                    "score = |lam_Smin - 0.6| + |lam_Cmax - 0.65|; lam grid 0.2..1.8 step 0.02, positions refined by a parabola; "
                    "peaks searched below lam = 1.2",
                    f"best: kappa = {best[0]:g}, dif_hat = {best[1]:g}, score = {best[4]:.4f}"])
        f.write("kappa,dif_hat,lam_Smin,lam_Cmax,score,S_min_per_eps,S_at_1.8_per_eps\n")
        for r in rows:
            f.write(",".join(f"{x:.6g}" for x in r) + "\n")
    tasks = [(r, lam) for r in X0_OVER_L for lam in LAMBDAS]
    with make_pool(workers) as pool:
        pts = pool.map(ft_point, tasks)
    k, d = THESIS_PARAMS["kappa"], THESIS_PARAMS["dif_hat"]
    with open(os.path.join(DATA, "TF6_thesis_model.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "FT: thesis Fokker-Planck model [YT] Eq. (4.4), first Fourier components C and S of <z>(theta) per unit eps",
                   [f"mesh {THESIS_NMESH} points on |z| <= 1/2 + 3 x0/L, Scharfetter-Gummel finite volume, zero flux; "
                    f"Crank-Nicolson, {THESIS_STEPS} steps per period of theta, periodic state from the dense one-period map",
                    f"Gamma = kappa Dif, Dif = dif_hat lam / (2 pi); kappa = {k:g}, dif_hat = {d:g} (chosen to match [YT] Fig. 4.1, "
                    "see TF6b_thesis_fit.csv; the thesis does not give Gamma, Dif, eps)",
                    f"eps = {THESIS_EPS:g} and {2 * THESIS_EPS:g} (columns C_eps.., C_2eps..: the time-stepped model, divided by eps); "
                    "C_lin, S_lin: frequency-domain linear response (exact for the mesh, F12b)",
                    "C = mean(z cos theta), S = mean(z sin theta) over the period ([YT] Eq. 4.5; amplitude = 2 sqrt(C^2 + S^2))"])
        f.write("x0_over_L,lam,C_lin,S_lin,C_eps,S_eps,C_2eps,S_2eps\n")
        for p in pts:
            f.write(",".join(f"{x:.10g}" for x in p) + "\n")
    return best, pts, time.perf_counter() - t0


def crop_yt_fig41():
    """Crop of [YT] Fig. 4.1 (thesis PDF page 57 = PDF page index 70), 300 dpi, to Ref Figures/YT_fig4.1.png."""
    import glob
    import pymupdf
    pdf = glob.glob(os.path.join(MAIN, "*Tez*.pdf"))[0]
    page = pymupdf.open(pdf)[70]
    pix = page.get_pixmap(dpi=300, clip=pymupdf.Rect(118, 250, 556, 500))
    os.makedirs(REF, exist_ok=True)
    pix.save(os.path.join(REF, "YT_fig4.1.png"))


# =============================================================================
# Pools: one BLAS thread per worker (user, 2026-12-17)
# =============================================================================

BLAS_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")


def make_pool(workers=None):
    """multiprocessing.Pool whose workers start with OMP/MKL/OPENBLAS_NUM_THREADS = 1: the variables
    are set in the parent while the workers are spawned (they import numpy after that), then restored."""
    import multiprocessing as mp
    old = {k: os.environ.get(k) for k in BLAS_VARS}
    for k in BLAS_VARS:
        os.environ[k] = "1"
    try:
        pool = mp.Pool(workers or workers_default())
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return pool


# =============================================================================
# C.1 / C.2 KMC input runs (folder-6 tasep2.exe, called in place; no C change)
# =============================================================================

SEED0 = {"FK1": 920000, "FK2": 921000, "FK3": 922000, "F": 923000}
N_FK = 200
B0 = 0.275
FK1_SEEDS = 8
FK1_WARM = 1e4
FK1_T = 2e6                      # per seed; series every 1 time unit (K = T)
FK1_INITS = ["empty"] * 6 + ["all1", "all2"]
# relaxation ensembles: (label, beta1, beta2, Delta beta, kind)
RELAX_SETS = {
    "FK2": [("b0.1", 0.175, 0.375, 0.1, "both"), ("b0.05", 0.225, 0.325, 0.05, "both")],
    "FK3": [("R0.1", 0.175, 0.275, 0.1, "R"), ("L0.1", 0.275, 0.375, 0.1, "L"),
            ("R0.05", 0.225, 0.275, 0.05, "R"), ("L0.05", 0.275, 0.325, 0.05, "L")],
}
V_QS = {0.1: 0.17646, 0.05: 0.07309}           # [MF] Part F quasi-static domain-wall speeds
T_BURN = 100.0                                 # C.2: discarded start-up (= t_warm of the run)
T_CAP = 4000.0
RELAX_INITS = ("all1", "all2", "empty")        # empty = the symmetric start (d = 0)
RELAX_PER_INIT = 70                            # 210 runs per set (aim 200, [FP] C.2 / Part G)
RELAX_SEED_STRIDE = 250


def t_run(dbeta, N=N_FK):
    """C.2: long enough to cross the system, T_run = 4 N / |V|, capped at 4000."""
    return min(4.0 * N / V_QS[dbeta], T_CAP)


def fk1_runs():
    return [Run("FK1", N_FK, B0, FK1_WARM, FK1_T, SEED0["FK1"] + k, init=ini,
                opts=("--series", int(FK1_T), "--cond"))
            for k, ini in enumerate(FK1_INITS[:FK1_SEEDS])]


def relax_runs(family, per_init=RELAX_PER_INIT):
    out = []
    for j, (lab, b1, b2, db, kind) in enumerate(RELAX_SETS[family]):
        T = t_run(db)
        for i, ini in enumerate(RELAX_INITS):
            for k in range(per_init):
                seed = SEED0[family] + RELAX_SEED_STRIDE * j + per_init * i + k
                out.append(Run(family, N_FK, b1, T_BURN, T, seed, b2=b2, init=ini, opts=("--series", int(T))))
    return out


def set_runs(family, label, runs=None):
    lab = {s[0]: s for s in RELAX_SETS[family]}[label]
    return [r for r in (runs or relax_runs(family)) if r.b1 == lab[1] and r.b2 == lab[2]]


def run_missing(runs, workers=None):
    """Run what is missing or stale with the copied run_one (threads: tasep2 is a subprocess);
    unlike the copied execute, do not parse the outputs (series files are read by read_series)."""
    os.makedirs(DATA, exist_ok=True)
    todo = [r for r in runs if not is_current(r)]
    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=workers or workers_default()) as ex:
        list(ex.map(run_one, todo))
    return len(todo), time.perf_counter() - t0


def read_series(path):
    """(t, n1, n2) of the [series] section, fast (no per-line Python objects)."""
    with open(path) as f:
        text = f.read()
    a = text.index("# [series]")
    a = text.index("\n", text.index("\n", a) + 1) + 1          # skip the marker and the column line
    b = text.index("# [", a)
    arr = np.array(text[a:b].replace(",", " ").split(), dtype=float).reshape(-1, 3)
    return arr[:, 0], arr[:, 1].astype(int), arr[:, 2].astype(int)


def read_output_light(path, skip=("series",)):
    """read_output without the rows of the sections in `skip` (memory: FK1 series have 2e6 rows);
    the result has the same format, so the copied readers (p_matrix, cond_profiles, ...) apply."""
    out, section, columns, rows = {"header": {}, "path": path}, None, None, []
    with open(path) as f:
        for line in f:
            if line.startswith("# ["):
                if section:
                    out[section] = (columns, rows)
                section, columns, rows = line[3:line.index("]")], None, []
            elif line.startswith("#"):
                line = line.rstrip("\n")
                if " = " in line:
                    key, value = line[2:].split(" = ", 1)
                    out["header"].setdefault(key.strip(), value)
                elif ": " in line:
                    key, value = line[2:].split(": ", 1)
                    out["header"].setdefault(key.strip(), value)
            elif section in skip:
                continue
            elif columns is None:
                columns = line.rstrip("\n").split(",")
            else:
                rows.append(line.rstrip("\n").split(","))
    if section:
        out[section] = (columns, rows)
    return out


def p_d(out):
    """P(d), d = -N..N, from the time-weighted p(n1, n2) of one run, with the block error of the cells
    combined in quadrature (cells taken as independent)."""
    P, E = p_matrix(out)
    N = P.shape[0] - 1
    n = np.arange(N + 1)
    D = n[:, None] - n[None, :]
    pd = np.bincount((D + N).ravel(), weights=P.ravel(), minlength=2 * N + 1)
    ed = np.sqrt(np.bincount((D + N).ravel(), weights=(E ** 2).ravel(), minlength=2 * N + 1))
    return pd, ed


def s_given_d(P):
    """Conditional mean and variance of S = n1 + n2 at fixed d from p(n1, n2): m_S(d), v_S(d), P(d)."""
    N = P.shape[0] - 1
    n = np.arange(N + 1)
    D = (n[:, None] - n[None, :] + N).ravel()
    S = (n[:, None] + n[None, :]).ravel().astype(float)
    w = P.ravel()
    pd = np.bincount(D, weights=w, minlength=2 * N + 1)
    m1 = np.bincount(D, weights=w * S, minlength=2 * N + 1)
    m2 = np.bincount(D, weights=w * S * S, minlength=2 * N + 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mS = m1 / pd
        vS = m2 / pd - mS ** 2
    return mS, vS, pd


# =============================================================================
# C.3 Kramers-Moyal estimation
# =============================================================================

LAGS = (1, 2, 4, 8)
FIT_LAGS = (1, 2, 4)
MIN_SAMPLES = 200
N_BOOT = 200


def bins(N=N_FK, width=2):
    """CP-symmetric bins of d. width 2: {0}, {1, 2}, {3, 4}, ... and the mirror images (201 bins at
    N = 200; a partition of the integers into pairs cannot be CP-symmetric otherwise). width 1: d.
    Returns (index of each d = -N..N, bin centres)."""
    d = np.arange(-N, N + 1)
    if width == 1:
        return d + N, d.astype(float)
    j = (np.abs(d) + 1) // 2
    J = N // 2
    idx = np.sign(d) * j + J
    cj = np.arange(-J, J + 1)
    centre = np.sign(cj) * (2.0 * np.abs(cj) - 0.5) + 0.0          # + 0.0: no "-0"
    return idx, centre


def km_sums(d, N=N_FK, width=2, lags=LAGS):
    """Conditional sums for one series d(t_k) (spacing 1): count, sum of the increment, sum of its
    square, per lag and bin of d(t). Shape (len(lags), 3, nbins)."""
    idx, centre = bins(N, width)
    nb = len(centre)
    out = np.zeros((len(lags), 3, nb))
    b = idx[d + N]
    for i, L in enumerate(lags):
        inc = (d[L:] - d[:-L]).astype(float)
        bb = b[:-L]
        out[i, 0] = np.bincount(bb, minlength=nb)
        out[i, 1] = np.bincount(bb, weights=inc, minlength=nb)
        out[i, 2] = np.bincount(bb, weights=inc * inc, minlength=nb)
    return out


def km_from_sums(S, lags=LAGS, fit_lags=FIT_LAGS):
    """A(lag), B(lag) per bin and the extrapolation to lag -> 0 (linear fit over fit_lags).
    S: summed sums (len(lags), 3, nbins). Returns dict."""
    lags = np.asarray(lags, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        n = S[:, 0]
        M1 = S[:, 1] / n
        M2 = S[:, 2] / n
        A = M1 / lags[:, None]
        B = (M2 - M1 ** 2) / (2.0 * lags[:, None])
    sel = np.array([list(lags).index(L) for L in fit_lags])
    x = lags[sel]
    X = np.vstack([np.ones_like(x), x]).T
    pinv = np.linalg.pinv(X)                       # rows: intercept, slope
    A0 = pinv @ A[sel]
    B0 = pinv @ B[sel]
    return {"n": n, "A_lag": A, "B_lag": B, "A": A0[0], "A_slope": A0[1], "B": B0[0], "B_slope": B0[1]}


def km_estimate(per_run, n_boot=N_BOOT, seed=12):
    """KM estimate with bootstrap errors over the runs (rows of per_run, shape (R, lags, 3, nbins))."""
    tot = per_run.sum(axis=0)
    est = km_from_sums(tot)
    rng = np.random.default_rng(seed)
    R = per_run.shape[0]
    boots = {k: [] for k in ("A", "B", "A_slope", "B_slope")}
    flat = per_run.reshape(R, -1)
    for _ in range(n_boot):
        w = np.bincount(rng.integers(0, R, R), minlength=R).astype(float)
        e = km_from_sums((w @ flat).reshape(tot.shape))
        for k in boots:
            boots[k].append(e[k])
    for k in boots:
        est[k + "_err"] = np.nanstd(np.array(boots[k]), axis=0, ddof=1)
    est["runs"] = R
    return est


def fill_bins(est, centre, cp_partner=False):
    """C.3: bins with fewer than MIN_SAMPLES lag-1 samples. FK1 (cp_partner): take the CP partner
    (A -> -A(-d), B -> B(-d)) where that is well sampled; otherwise (and for the asymmetric sets)
    linear interpolation between good bins (constant beyond the last good bin). Returns the filled
    A, B, their errors and the lists of filled bins by method."""
    good = est["n"][0] >= MIN_SAMPLES
    A, B = est["A"].copy(), est["B"].copy()
    Ae, Be = est["A_err"].copy(), est["B_err"].copy()
    via_cp, via_interp = [], []
    nb = len(centre)
    if cp_partner:
        for k in np.nonzero(~good)[0]:
            m = nb - 1 - k
            if good[m]:
                A[k], B[k], Ae[k], Be[k] = -est["A"][m], est["B"][m], est["A_err"][m], est["B_err"][m]
                via_cp.append(float(centre[k]))
    ok = good.copy()
    for c in via_cp:
        ok[int(np.argmin(np.abs(centre - c)))] = True
    bad = np.nonzero(~ok)[0]
    if bad.size:
        gi = np.nonzero(ok)[0]
        for arr in (A, B, Ae, Be):
            arr[bad] = np.interp(centre[bad], centre[gi], arr[gi])
        via_interp = [float(centre[k]) for k in bad]
    return {"A": A, "B": B, "A_err": Ae, "B_err": Be, "good": good, "via_cp": via_cp, "via_interp": via_interp}


def on_states(values, centre, N=N_FK):
    """Bin values -> the integer states d = -N..N (linear interpolation in the bin centres)."""
    return np.interp(np.arange(-N, N + 1, dtype=float), centre, values)


# =============================================================================
# KMC analysis: sums per run, plateaus, x(d), flips
# =============================================================================

def series_d(path, t_min=None):
    t, n1, n2 = read_series(path)
    d = n1 - n2
    if t_min is not None:
        d = d[t >= t_min]
    return d


def _sums_task(task):
    path, width, lags = task
    return km_sums(series_d(path), width=width, lags=lags)


def per_run_sums(paths, width=2, workers=None, lags=LAGS):
    with make_pool(min(len(paths), workers or workers_default())) as pool:
        return np.array(pool.map(_sums_task, [(p, width, lags) for p in paths]))


# =============================================================================
# Long-lag Kramers-Moyal (step 3, decision 1): micro (lag -> 0) vs coarse (lag dt_c)
# =============================================================================

LONG_LAGS = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512)
PLATEAU_TOL = 0.05                 # B changes by < 5 % per doubling of the lag


def km_long(width=2, workers=None, lags=LONG_LAGS, n_boot=N_BOOT, seed=13):
    """A(lag), B(lag) per bin with bootstrap errors (runs / seeds) for FK1 and the 6 relaxation sets.
    Returns {set: dict(n, A_lag, B_lag, A_lag_err, B_lag_err, runs)} and the bin centres."""
    _, centre = bins(N_FK, width)
    sets = {"0": [r.path for r in fk1_runs()]}
    for fam in ("FK2", "FK3"):
        runs = relax_runs(fam)
        for lab, *_ in RELAX_SETS[fam]:
            sets[lab] = [r.path for r in set_runs(fam, lab, runs)]
    out = {}
    lg = np.asarray(lags, float)
    for lab, paths in sets.items():
        per = per_run_sums(paths, width, workers, lags)
        R = per.shape[0]
        tot = per.sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            def ab(S):
                n = S[:, 0]
                M1, M2 = S[:, 1] / n, S[:, 2] / n
                return M1 / lg[:, None], (M2 - M1 ** 2) / (2.0 * lg[:, None])
            A, B = ab(tot)
            rng = np.random.default_rng(seed)
            flat = per.reshape(R, -1)
            bA, bB = [], []
            for _ in range(n_boot):
                w = np.bincount(rng.integers(0, R, R), minlength=R).astype(float)
                a, b = ab((w @ flat).reshape(tot.shape))
                bA.append(a), bB.append(b)
        out[lab] = {"n": tot[:, 0], "A_lag": A, "B_lag": B, "A_lag_err": np.nanstd(bA, axis=0, ddof=1),
                    "B_lag_err": np.nanstd(bB, axis=0, ddof=1), "runs": R}
    return out, centre


def fk1_outputs():
    return [read_output_light(r.path) for r in fk1_runs()]


PLATEAU_SITES = ((21, 50), (151, 180))         # [FP] C.1: the L13 window adapted to N = 200
PLATEAU_N1 = (90, 120)


def plateaus(outs):
    """rho- (sites 21-50) and rho+ (sites 151-180) of the n1 > n2 conditioned profiles, n1 = 90..120,
    per seed (mean over the n1 values present and the sites), pooled over seeds (equal weights):
    (mean, error = seed scatter / sqrt(S)) for each."""
    per = []
    for o in outs:
        cp = cond_profiles(o)
        lo, hi = [], []
        for n1 in range(PLATEAU_N1[0], PLATEAU_N1[1] + 1):
            if n1 in cp:
                rho = cp[n1][0]
                lo.append(np.nanmean(rho[PLATEAU_SITES[0][0] - 1:PLATEAU_SITES[0][1]]))
                hi.append(np.nanmean(rho[PLATEAU_SITES[1][0] - 1:PLATEAU_SITES[1][1]]))
        per.append((np.mean(lo), np.mean(hi), len(lo)))
    per = np.array(per)
    S = len(per)
    res = {}
    for k, name in enumerate(("rho_minus", "rho_plus")):
        res[name] = (float(per[:, k].mean()), float(per[:, k].std(ddof=1) / math.sqrt(S)))
    res["per_seed"] = per
    return res


def shock_position(P, rho_m, rho_p, N=N_FK):
    """C.4: x(d) = (rho+ N - <n1|d>) / (rho+ - rho-), <n1|d> = (m_S(d) + d)/2; nan outside [0, N]."""
    mS, vS, pd = s_given_d(P)
    d = np.arange(-N, N + 1)
    n1 = 0.5 * (mS + d)
    x = (rho_p * N - n1) / (rho_p - rho_m)
    x_in = np.where((x >= 0) & (x <= N), x, np.nan)
    return x, x_in, n1, mS, vS, pd


def flip_time_kmc(ds, dt=1.0, mstar=None):
    """Stage-8 estimator 3 (telegraph residence, factor 1/2) on the d series: thresholds +-mstar,
    mstar = half the position of the maximum of P(d) for d > 0. Returns (tau, err, n residences, mstar)."""
    if mstar is None:
        allv = np.concatenate(ds)
        h = np.bincount(np.abs(allv))
        mstar = 0.5 * int(np.argmax(h[1:]) + 1)
    res = []
    for d in ds:
        idx = np.nonzero(np.abs(d) >= mstar)[0]
        s = np.sign(d[idx])
        sw = idx[1:][s[1:] != s[:-1]] * dt
        res.extend(np.diff(sw))
    res = np.asarray(res, float)
    return 0.5 * res.mean(), 0.5 * res.std(ddof=1) / math.sqrt(res.size), int(res.size), mstar


def mfpt(wp, wm, a, b):
    """Mean first-passage time of the birth-death chain from state a to state b < a (closed form)."""
    pi = stationary_closed(wp, wm)
    # T(a -> b) for b < a: sum over k = b+1..a of (1 / (wm[k] pi[k])) sum_{j >= k} pi[j]
    tail = np.cumsum(pi[::-1])[::-1]
    k = np.arange(b + 1, a + 1)
    return float(np.sum(tail[k] / (wm[k] * pi[k])))


# =============================================================================
# The whole step-2 analysis (cached in memory per call; products written by run_km)
# =============================================================================

def km_all(width=2, workers=None):
    """KM estimates for FK1 (bootstrap over seeds) and every relaxation set (bootstrap over runs)."""
    _, centre = bins(N_FK, width)
    res = {}
    paths = [r.path for r in fk1_runs()]
    sums = per_run_sums(paths, width, workers)
    est = km_estimate(sums)
    res["0"] = (est, fill_bins(est, centre, cp_partner=True))
    for fam in ("FK2", "FK3"):
        runs = relax_runs(fam)
        for lab, *_ in RELAX_SETS[fam]:
            paths = [r.path for r in set_runs(fam, lab, runs)]
            sums = per_run_sums(paths, width, workers)
            est = km_estimate(sums)
            res[lab] = (est, fill_bins(est, centre))
    return res, centre


def run_fk(families=("FK1", "FK2", "FK3"), workers=None):
    log = {}
    for fam in families:
        runs = fk1_runs() if fam == "FK1" else relax_runs(fam)
        n, t = run_missing(runs, workers)
        log[fam] = (len(runs), n, t)
        print(f"{fam}: {len(runs)} runs, {n} made, {t:.1f} s")
    return log


def write_km_products(res, centre, extra=()):
    """data/TF2_km_coefficients.csv (extrapolated A, B, errors, slopes, counts, flags per set and bin)
    and data/TF2b_km_lags.csv (A, B at every lag)."""
    with open(os.path.join(DATA, "TF2_km_coefficients.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Kramers-Moyal drift A(d) and diffusion B(d) of d = n1 - n2 (C.3), N = 200, beta0 = 0.275",
                   ["sets: 0 = FK1 (0.275, 0.275); b0.1, b0.05 = FK2 first-half rates (beta0 - db, beta0 + db); "
                    "R0.1, R0.05 = FK3 (beta0 - db, beta0); L0.1, L0.05 = FK3 (beta0, beta0 + db)",
                    "A = M1/dt, B = (M2 - M1^2)/(2 dt) per lag dt = 1, 2, 4, 8 (series every 1 time unit); "
                    "extrapolated to dt -> 0 by a linear fit over dt = 1, 2, 4 (slope reported)",
                    "bins of d: {0}, {1,2}, {3,4}, ... and mirror images (CP-symmetric, width 2); centre = mean of the pair",
                    f"errors: bootstrap ({N_BOOT}) over seeds (FK1) or runs (FK2/FK3); bins with < {MIN_SAMPLES} lag-1 "
                    "samples flagged: filled by the CP partner (FK1) or by linear interpolation (flag column)",
                    f"runs: FK1 {FK1_SEEDS} seeds x T = {FK1_T:g} (t_warm {FK1_WARM:g}); relaxation sets "
                    f"{len(RELAX_INITS) * RELAX_PER_INIT} runs each ({RELAX_PER_INIT} per start {', '.join(RELAX_INITS)}), "
                    f"T_run = min(4N/|V|, {T_CAP:g}), t_burn = {T_BURN:g}",
                    f"executable: {os.path.relpath(EXE, HERE)} (called in place)"] + list(extra))
        f.write("set,d_centre,n_lag1,A,A_err,A_slope,A_slope_err,B,B_err,B_slope,B_slope_err,A_filled,B_filled,flag\n")
        for lab, (est, fil) in res.items():
            for k, c in enumerate(centre):
                flag = "cp" if c in fil["via_cp"] else ("interp" if c in fil["via_interp"] else "")
                f.write(f"{lab},{c:g},{int(est['n'][0][k])},{est['A'][k]:.6e},{est['A_err'][k]:.3e},"
                        f"{est['A_slope'][k]:.4e},{est['A_slope_err'][k]:.3e},{est['B'][k]:.6e},{est['B_err'][k]:.3e},"
                        f"{est['B_slope'][k]:.4e},{est['B_slope_err'][k]:.3e},{fil['A'][k]:.6e},{fil['B'][k]:.6e},{flag}\n")
    with open(os.path.join(DATA, "TF2b_km_lags.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Kramers-Moyal A and B of d at each lag (F14), same sets and bins as TF2_km_coefficients.csv")
        f.write("set,d_centre,lag,n,A,B\n")
        for lab, (est, fil) in res.items():
            for i, L in enumerate(LAGS):
                for k, c in enumerate(centre):
                    f.write(f"{lab},{c:g},{L},{int(est['n'][i][k])},{est['A_lag'][i][k]:.6e},{est['B_lag'][i][k]:.6e}\n")


def run_km(workers=None):
    t0 = time.perf_counter()
    res, centre = km_all(2, workers)
    write_km_products(res, centre)
    return res, centre, time.perf_counter() - t0


# =============================================================================
# Step-2 analysis: P(d), landscape (E39), plateaus, x(d), DWT, flip time
# =============================================================================

R1_BETAS = (0.265, 0.275, 0.285)
FK2_LATE_T = 2100.0                    # TF1(b): late samples t >= 2100 of the FK2 runs ...
FK2_LATE_INITS = ("all1", "empty")     # ... started from all1 or empty (the all2 runs at db = 0.05 are still crossing)


def r1_paths(beta):
    import glob
    pat = os.path.join(STAGE8, "data", f"R1_N200_b{fmt(beta)}_s*.csv")
    return sorted(p for p in glob.glob(pat) if "_b2" not in os.path.basename(p))


def pd_pool(outs):
    """P(d) per run from p(n1, n2), pooled with equal weights: (mean, seed error, per-run array)."""
    per = np.array([p_d(o)[0] for o in outs])
    S = len(per)
    return per.mean(axis=0), per.std(axis=0, ddof=1) / math.sqrt(S), per


def fk2_late_pd(label, N=N_FK):
    """Histogram P(d) of the late samples of one FK2 set (t >= FK2_LATE_T, starts FK2_LATE_INITS),
    with the run-to-run error."""
    runs = [r for r in set_runs("FK2", label) if r.init in FK2_LATE_INITS]
    per = []
    for r in runs:
        t, n1, n2 = read_series(r.path)
        d = (n1 - n2)[t >= FK2_LATE_T]
        per.append(np.bincount(d + N, minlength=2 * N + 1) / d.size)
    per = np.array(per)
    return per.mean(axis=0), per.std(axis=0, ddof=1) / math.sqrt(len(per)), len(runs)


def neg_log(P, E):
    """U = -ln P shifted to min 0, error E / P; nan where P = 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        U = -np.log(np.where(P > 0, P, np.nan))
        Ue = E / P
    return U - np.nanmin(U), Ue


def quasi_potential(A, B, Ae=None, N=N_FK):
    """F38: Phi(d) = -int A/B dd + ln B on the states (trapezoid, from d = 0), min shifted to 0, and
    its error from the A errors (bins independent: cumulative sum of (Ae/B)^2 outward from 0)."""
    d = np.arange(-N, N + 1, dtype=float)
    f = A / B
    I = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]))])
    I -= I[N]
    Phi = -I + np.log(B)
    out = Phi - Phi.min()
    if Ae is None:
        return out, None
    g = (Ae / B) ** 2
    right = np.concatenate([[0.0], np.cumsum(g[N + 1:])])
    left = np.concatenate([np.cumsum(g[:N][::-1])[::-1], [0.0]])
    err = np.sqrt(np.concatenate([left[:-1], [0.0], right[1:]]))
    return out, err


def model_chain(A, B):
    """Birth-death rates of (A, B) on d = -N..N; |A| > 2B (estimation noise) is clipped to |A| = 2B
    and counted. Returns (wp, wm, number clipped)."""
    A = np.asarray(A, float).copy()
    lim = 2.0 * np.asarray(B, float)
    nclip = int(np.sum(np.abs(A) > lim))
    A = np.clip(A, -lim, lim)
    wp, wm = rates_from_AB(A, B)
    return wp, wm, nclip


def dwt_leg(rho_m, rho_p):
    """DWT on the n1 > n2 leg ([MF] A.4, [SH] B with the factor 1/2): shock drift V = 1 - rho- - rho+,
    D = (J_L + J_R) / (2 drho); d = n1 - n2 moves by -drho per site of shock motion:
    A_DWT = -drho V, B_DWT = drho^2 D."""
    dr = rho_p - rho_m
    V = 1.0 - rho_m - rho_p
    D = (rho_m * (1 - rho_m) + rho_p * (1 - rho_p)) / (2.0 * dr)
    return {"V": V, "D": D, "drho": dr, "A": -dr * V, "B": dr * dr * D}


def step2(width=2, workers=None):
    """Everything the step-2 tests and figures need (about 1 minute)."""
    res, centre = km_all(width, workers)
    outs = fk1_outputs()
    P_fk1, E_fk1, per_fk1 = pd_pool(outs)
    pl = plateaus(outs)
    Psum = sum(p_matrix(o)[0] for o in outs) / len(outs)
    x, x_in, n1d, mS, vS, pd = shock_position(Psum, pl["rho_minus"][0], pl["rho_plus"][0])
    ds = [series_d(r.path) for r in fk1_runs()]
    flip = flip_time_kmc(ds)
    r1 = {}
    for b in R1_BETAS:
        o = [read_output_light(p) for p in r1_paths(b)]
        r1[b] = pd_pool(o) + (len(o),)
    fk2 = {lab: fk2_late_pd(lab) for lab, *_ in RELAX_SETS["FK2"]}
    st = {lab: (on_states(fil["A"], centre), on_states(fil["B"], centre),
                on_states(fil["A_err"], centre), on_states(fil["B_err"], centre)) for lab, (est, fil) in res.items()}
    return {"km": res, "centre": centre, "st": st, "P_fk1": P_fk1, "E_fk1": E_fk1, "per_fk1": per_fk1,
            "plateaus": pl, "x": x, "x_in": x_in, "n1_d": n1d, "mS": mS, "vS": vS, "flip": flip, "r1": r1,
            "fk2": fk2, "outs_fk1": outs}


def write_step2_products(s):
    """data/TF1_landscape.csv and data/TF2c_shock_position.csv."""
    N = N_FK
    d = np.arange(-N, N + 1)
    A0, B0, Ae, _ = s["st"]["0"]
    Phi, Phe = quasi_potential(A0, B0, Ae)
    with open(os.path.join(DATA, "TF1_landscape.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Effective potential landscape U(d) = -ln P(d), d = n1 - n2, N = 200 (E39, F37, F38)",
                   ["R1: stage-8 runs read in place (8) Two Species Large N/data/R1_N200_b<beta>_s*.csv, p_joint projected on d, "
                    "seed scatter); FK1: this stage, 8 seeds",
                    f"FK2 late: samples t >= {FK2_LATE_T:g} of the FK2 runs started from {', '.join(FK2_LATE_INITS)} (relaxed toward "
                    "the stationary state of the first-half rates)",
                    "Phi: quasi-potential -int A0/B0 dd + ln B0 of the KM coefficients (FK1), error from the A0 errors",
                    "U and Phi shifted to min 0 within each source"])
        f.write("source,beta1,beta2,d,P,P_err,U,U_err\n")
        for b in R1_BETAS:
            P, E = s["r1"][b][0], s["r1"][b][1]
            U, Ue = neg_log(P, E)
            for k in range(len(d)):
                if P[k] > 0:
                    f.write(f"R1,{b:g},{b:g},{d[k]},{P[k]:.6e},{E[k]:.3e},{U[k]:.6f},{Ue[k]:.4f}\n")
        U, Ue = neg_log(s["P_fk1"], s["E_fk1"])
        for k in range(len(d)):
            if s["P_fk1"][k] > 0:
                f.write(f"FK1,0.275,0.275,{d[k]},{s['P_fk1'][k]:.6e},{s['E_fk1'][k]:.3e},{U[k]:.6f},{Ue[k]:.4f}\n")
        for lab, b1, b2, db, kind in RELAX_SETS["FK2"]:
            P, E, _ = s["fk2"][lab]
            U, Ue = neg_log(P, E)
            for k in range(len(d)):
                if P[k] > 0:
                    f.write(f"FK2_late,{b1:g},{b2:g},{d[k]},{P[k]:.6e},{E[k]:.3e},{U[k]:.6f},{Ue[k]:.4f}\n")
        for k in range(len(d)):
            f.write(f"Phi,0.275,0.275,{d[k]},,,{Phi[k]:.6f},{Phe[k]:.4f}\n")
    pl = s["plateaus"]
    with open(os.path.join(DATA, "TF2c_shock_position.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Shock position on the leg x(d) (C.4) and the conditional statistics of S = n1 + n2 at fixed d (A.4)",
                   [f"FK1 p(n1, n2) pooled over 8 seeds; plateaus rho- = {pl['rho_minus'][0]:.5f} +- {pl['rho_minus'][1]:.5f} "
                    f"(sites {PLATEAU_SITES[0][0]}-{PLATEAU_SITES[0][1]}), rho+ = {pl['rho_plus'][0]:.5f} +- {pl['rho_plus'][1]:.5f} "
                    f"(sites {PLATEAU_SITES[1][0]}-{PLATEAU_SITES[1][1]}), n1 = {PLATEAU_N1[0]}-{PLATEAU_N1[1]}, n1 > n2 profiles",
                    "x = (rho+ N - <n1|d>) / (rho+ - rho-); x_in = x inside [0, N], else empty (no shock: the corner)"])
        f.write("d,P_d,m_S,v_S,n1_given_d,x,x_in\n")
        for k in range(len(d)):
            xi = "" if np.isnan(s["x_in"][k]) else f"{s['x_in'][k]:.4f}"
            f.write(f"{d[k]},{s['P_fk1'][k]:.6e},{s['mS'][k]:.6f},{s['vS'][k]:.6f},{s['n1_d'][k]:.6f},{s['x'][k]:.4f},{xi}\n")


def acf_kmc(ds, lags):
    """Normalised autocorrelation C(t) = <d(0) d(t)> / <d^2> of the d series (mean 0 by CP), pooled over
    seeds, at the integer lags `lags` (series spacing 1); FFT per seed."""
    num = np.zeros(len(lags))
    cnt = np.zeros(len(lags))
    var = 0.0
    nv = 0
    for d in ds:
        x = d.astype(float)
        n = x.size
        F = np.fft.rfft(x, 2 * n)
        ac = np.fft.irfft(F * np.conj(F))[:n]
        num += ac[lags]
        cnt += n - np.asarray(lags)
        var += float(x @ x)
        nv += n
    return (num / cnt) / (var / nv)


def acf_model(wp, wm, lags):
    """The same C(t) for the stationary birth-death chain (dense expm on a uniform lag grid)."""
    ab = banded_generator(wp, wm)
    n = ab.shape[1]
    N = (n - 1) // 2
    d = np.arange(-N, N + 1, dtype=float)
    P = stationary_closed(wp, wm)
    var = float(P @ d ** 2)
    step = lags[1] - lags[0]
    E = expm(dense_generator(ab) * step)
    v = d * P
    out = []
    for _ in lags:
        out.append(float(d @ v) / var)
        v = E @ v
    return np.array(out)


def tau_from_acf(t, C, hi=0.8, lo=0.2):
    """Correlation times from C(t): exponential fit of ln C over hi >= C >= lo (first passage below lo),
    and the integral of C up to the first lag with C < 0.02."""
    t, C = np.asarray(t, float), np.asarray(C, float)
    end = int(np.argmax(C < lo)) if np.any(C < lo) else len(C)
    sel = (np.arange(len(C)) < end) & (C <= hi) & (C > 0)
    slope = np.polyfit(t[sel], np.log(C[sel]), 1)[0]
    e2 = int(np.argmax(C < 0.02)) if np.any(C < 0.02) else len(C)
    integ = float(np.trapezoid(C[:e2], t[:e2]))
    return -1.0 / slope, integ


def c0_spread(A_first, B, tau):
    """Spread of d over the period for the square-wave model C0 (dense expm): sqrt(mean_i Var d(t_i))."""
    N = (len(A_first) - 1) // 2
    d = np.arange(-N, N + 1, dtype=float)
    wp1, wm1, n1 = model_chain(A_first, B)
    wp2, wm2, n2 = model_chain(-A_first[::-1], B[::-1])
    f, s_ = banded_generator(wp1, wm1), banded_generator(wp2, wm2)
    p0, _, _ = eigvec_one(monodromy_expm(f, s_, tau))
    e1 = expm(dense_generator(f) * (tau / K_PHASE))
    e2 = expm(dense_generator(s_) * (tau / K_PHASE))
    P, p = [], p0
    for i in range(K_PHASE):
        P.append(p)
        p = (e1 if i < K_PHASE // 2 else e2) @ p
    m, v = spread_d(np.array(P), d)
    return math.sqrt(v.mean()), n1 + n2


# =============================================================================
# Step 3: variants (micro / coarse KM), model inputs, C0 and C1, observables
# =============================================================================

VARIANTS = ("micro", "coarse")
SMOOTH_W = 5                           # bins (width 2) of the moving average of the C1 weights
SOURCES_TD = os.path.join(HERE, "..", "9) Two Species Large N Driven", "data")
SOURCES_MF = os.path.join(STAGE11, "data")
S_TAIL_MIN_P = 1e-5                    # P(d) above which m_S, v_S come from the FK1 p(n1, n2)
S_TAIL_MIN_N = 200                     # samples per d needed in the FK2 tail estimate


def coarse_lag(res_long, centre):
    """Delta t_c = the smallest lag such that the median B(lag) of FK1 over the well-sampled bins |d| < 100
    changes by less than PLATEAU_TOL at every later doubling. Returns (lag or None, medians, changes)."""
    e = res_long["0"]
    g = (e["n"][0] >= MIN_SAMPLES) & (np.abs(centre) < 100)
    Bm = np.array([np.nanmedian(e["B_lag"][i][g]) for i in range(len(LONG_LAGS))])
    ch = np.abs(Bm[1:] / Bm[:-1] - 1.0)
    for i in range(len(ch)):
        if np.all(ch[i:] < PLATEAU_TOL):
            return LONG_LAGS[i], Bm, ch
    return None, Bm, ch


def variant_bins(res_micro, res_long, centre, dt_c):
    """Bin-level arrays (A, B, A_err, B_err, filled-flags dict) per variant and rate set. micro: the
    lag -> 0 extrapolation of step 2 (km_all); coarse: A(dt_c), B(dt_c) with the same filling."""
    j = LONG_LAGS.index(dt_c)
    out = {"micro": {}, "coarse": {}}
    for lab, (est, fil) in res_micro.items():
        out["micro"][lab] = fil
    for lab, e in res_long.items():
        est = {"n": e["n"], "A": e["A_lag"][j], "B": e["B_lag"][j], "A_err": e["A_lag_err"][j], "B_err": e["B_lag_err"][j]}
        out["coarse"][lab] = fill_bins(est, centre, cp_partner=(lab == "0"))
    return out


def smooth_bins(x, w=SMOOTH_W):
    """Moving average over w bins (edges: the bins that exist)."""
    k = np.ones(w)
    return np.convolve(np.nan_to_num(x), k, "same") / np.convolve(np.isfinite(x).astype(float), k, "same")


def c1_weights(vb, db, centre):
    """Decision 4 (user, STOP 2): w_R = dA_R / (dA_R + dA_L) from the smoothed dA_R, dA_L (FK3 sets) at bin level,
    made CP-consistent (w_R(d) = 1 - w_R(-d); CP maps the R-boundary at d to the L-boundary at -d), clipped
    to [0, 1]. Returns (w at the bins, counts dict)."""
    A0, e0 = vb["0"]["A"], vb["0"]["A_err"]
    AR, eR = vb["R" + db]["A"], vb["R" + db]["A_err"]
    AL, eL = vb["L" + db]["A"], vb["L" + db]["A_err"]
    dR, dL = AR - A0, AL - A0
    den = dR + dL
    eden = np.sqrt(eR ** 2 + eL ** 2 + 4.0 * e0 ** 2)
    num, dS = smooth_bins(dR), smooth_bins(den)
    eS = eden / math.sqrt(SMOOTH_W)
    small = np.abs(dS) < 2.0 * eS
    with np.errstate(divide="ignore", invalid="ignore"):
        w = num / dS
    w = np.where(np.isfinite(w), w, 0.5)
    w = 0.5 * (w + 1.0 - w[::-1])
    outside = (w < 0.0) | (w > 1.0)
    w = np.clip(w, 0.0, 1.0)
    return w, {"bins": len(w), "small_den": int(small.sum()), "clipped": int(outside.sum()),
               "small_and_clipped": int((small & outside).sum())}


def delays(x_in, rho_m, rho_p, N=N_FK):
    """T_L = x/v_L, T_R = (N - x)/|v_R|, v = 1 - 2 rho (A.3) on the n1 > n2 leg where the shock exists
    (x_in finite); zero elsewhere (corner); d < 0 by CP: T_R(-d) = T_L(d), T_L(-d) = T_R(d)."""
    d = np.arange(-N, N + 1)
    vL, vR = 1.0 - 2.0 * rho_m, abs(1.0 - 2.0 * rho_p)
    TL, TR = np.zeros(len(d)), np.zeros(len(d))
    ok = (d > 0) & np.isfinite(x_in)
    TL[ok] = x_in[ok] / vL
    TR[ok] = (N - x_in[ok]) / vR
    TL, TR = np.where(d < 0, TR[::-1], TL), np.where(d < 0, TL[::-1], TR)
    return TR, TL


def driven_arrays(vb, db, centre, x_in, plat, scheme="moment"):
    """Everything C0 and C1 need for one variant and Delta beta (db = '0.1' or '0.05'), on the states d = -N..N.
    A0s: A0 made odd in d (A0 and B0 are CP-symmetric; the CP average halves the noise);
    dplus = A_b - A0s (first half), dminus(d) = -dplus(-d) (second half, CP); Bp = B_b (first half; B_s(t)),
    second half B_b(-d)."""
    A0 = on_states(vb["0"]["A"], centre)
    A0s = 0.5 * (A0 - A0[::-1])
    Ab, Bb = on_states(vb["b" + db]["A"], centre), on_states(vb["b" + db]["B"], centre)
    w, wc = c1_weights(vb, db, centre)
    wR = on_states(w, centre)
    TR, TL = delays(x_in, plat["rho_minus"][0], plat["rho_plus"][0])
    dplus = Ab - A0s
    return {"A0s": A0s, "Ab": Ab, "Bp": Bb, "dplus": dplus, "wR": wR, "TR": TR, "TL": TL, "weights": wc, "scheme": scheme}


def rates_clipped(A, B):
    """w+- = B +- A/2 with |A| <= 2B enforced (estimation noise; the count is reported by clip_count)."""
    lim = 2.0 * B
    A = np.clip(A, -lim, lim)
    wp, wm = B + 0.5 * A, B - 0.5 * A
    wp[-1] = 0.0
    wm[0] = 0.0
    return wp, wm


def clip_count(A, B, scheme="moment"):
    return int(np.sum(np.abs(A) > 2.0 * B)) if scheme == "moment" else 0


SCHEME = {"micro": "moment", "coarse": "sg"}


def rates_sg(A, B):
    """Scharfetter-Gummel (exponentially fitted) rates for unit steps (A.1): between d and d + 1 the drift A and the
    diffusion B are taken at the midpoint, w+ = B g(x), w- = B g(-x), g(x) = x / (1 - e^-x), x = A/B. Positive for
    any A/B; w+ - w- = A exactly; w+/w- = e^x, so the closed-form stationary state is exp(int A/B); for |A| << B it is
    B +- A/2 up to O(A^2/B). Needed for the coarse variant, where |A| > 2B in many bins (w+- = B +- A/2 would be negative)."""
    A, B = np.asarray(A, float), np.asarray(B, float)
    Ah, Bh = 0.5 * (A[:-1] + A[1:]), 0.5 * (B[:-1] + B[1:])
    x = Ah / Bh
    with np.errstate(divide="ignore", invalid="ignore"):
        gp = np.where(np.abs(x) < 1e-9, 1.0 + 0.5 * x, x / -np.expm1(-x))
        gm = np.where(np.abs(x) < 1e-9, 1.0 - 0.5 * x, -x / -np.expm1(x))
    wp, wm = np.zeros(len(A)), np.zeros(len(A))
    wp[:-1] = Bh * gp
    wm[1:] = Bh * gm
    return wp, wm


def rates_scheme(A, B, scheme):
    """'moment': w+- = B +- A/2 clipped at |A| = 2B (micro); 'sg': Scharfetter-Gummel (coarse)."""
    return rates_sg(A, B) if scheme == "sg" else rates_clipped(A, B)


def c0_chains(arr):
    """Banded generators of the first and second half-period of C0 (CP for the second)."""
    A1, B1, sc = arr["Ab"], arr["Bp"], arr["scheme"]
    return (banded_generator(*rates_scheme(A1, B1, sc)), banded_generator(*rates_scheme(-A1[::-1], B1[::-1], sc)),
            clip_count(A1, B1, sc))


def driven_gen(arr, tau, delayed=True):
    """gen(t) of model C1: A(d, t) = A0s + w_R dA_R'(s(t - T_R)) + (1 - w_R) dA_L'(s(t - T_L)) with
    dA_k'(+1) = dplus, dA_k'(-1) = dminus = -dplus(-d); B(d, t) = B_b(d) first half, B_b(-d) second half
    (undelayed s(t)). delayed=False: all delays 0 (then C1 = C0, test F22)."""
    A0s, dp, wR = arr["A0s"], arr["dplus"], arr["wR"]
    dm = -dp[::-1]
    Bp, Bm = arr["Bp"], arr["Bp"][::-1]
    TR = arr["TR"] if delayed else np.zeros_like(wR)
    TL = arr["TL"] if delayed else np.zeros_like(wR)
    h = 0.5 * tau
    wL = 1.0 - wR
    sc = arr["scheme"]

    def gen(t):
        sR = ((t - TR) % tau) < h
        sL = ((t - TL) % tau) < h
        A = A0s + wR * np.where(sR, dp, dm) + wL * np.where(sL, dp, dm)
        B = Bp if (t % tau) < h else Bm
        return banded_generator(*rates_scheme(A, B, sc))
    return gen


def c0_phases(arr, tau):
    """C0 periodic state by the dense one-period map (exact) and P(d, t_i), i = 0..99. Returns (P, clipped)."""
    ab1, ab2, ncl = c0_chains(arr)
    p0, _, _ = eigvec_one(monodromy_expm(ab1, ab2, tau))
    e1 = expm(dense_generator(ab1) * (tau / K_PHASE))
    e2 = expm(dense_generator(ab2) * (tau / K_PHASE))
    P, p = [], p0
    for i in range(K_PHASE):
        P.append(p)
        p = (e1 if i < K_PHASE // 2 else e2) @ p
    return np.array(P), ncl


def c1_phases(arr, tau, p0, dt_max=DT_MAX, kmult=1, tol=1e-12, delayed=True):
    """C1 periodic state: CN over one period as the operator, GMRES (B.2); returns (P(t_i), matvecs, residual)."""
    gen = driven_gen(arr, tau, delayed)
    apply = lambda p: cn_period(gen, tau, p, dt_max, kmult, cache=False)
    p, mv, res = periodic_gmres(apply, p0, tol=tol)
    _, P = cn_period(gen, tau, p, dt_max, kmult, record=True, cache=False)
    return P, mv, res


def c0_phases_cn(arr, tau, p0, dt_max=DT_MAX, kmult=1, tol=1e-12):
    """C0 by the same CN + GMRES route (square_gen): for F22 the same numerical path as C1."""
    ab1, ab2, _ = c0_chains(arr)
    gen = square_gen(ab1, ab2, tau)
    apply = lambda p: cn_period(gen, tau, p, dt_max, kmult)
    p, mv, res = periodic_gmres(apply, p0, tol=tol)
    _, P = cn_period(gen, tau, p, dt_max, kmult, record=True)
    return P, mv, res


# --- the observables of A.4 -------------------------------------------------------------------------------

def s_tail_sums(paths, N=N_FK, t_min=FK2_LATE_T):
    """Sums of 1, S, S^2 per d >= 0 over the samples with d >= 0 and t >= t_min of FK2-type series."""
    cnt, s1, s2 = np.zeros(N + 1), np.zeros(N + 1), np.zeros(N + 1)
    for p in paths:
        t, n1, n2 = read_series(p)
        k = (t >= t_min) & (n1 >= n2)
        d, S = (n1 - n2)[k], (n1 + n2)[k].astype(float)
        cnt += np.bincount(d, minlength=N + 1)
        s1 += np.bincount(d, weights=S, minlength=N + 1)
        s2 += np.bincount(d, weights=S * S, minlength=N + 1)
    return cnt, s1, s2


def s_stats(s2):
    """m_S(d), v_S(d) over d = -N..N (even in d, CP). FK1 p(n1, n2) wherever P(d) >= S_TAIL_MIN_P (d >= 0 and the
    mirror d < 0 averaged); beyond that, from the late samples of the FK2 first-half sets (d > 0, both
    Delta beta pooled, runs started from all1 and empty); remaining gaps filled by the nearest valid d.
    Returns (mS, vS, source label per d >= 0)."""
    N = N_FK
    d = np.arange(-N, N + 1)
    mS, vS, pd = s2["mS"], s2["vS"], s2["P_fk1"]
    pos = np.arange(N, 2 * N + 1)
    neg = np.arange(N, -1, -1)
    ok = (pd[pos] >= S_TAIL_MIN_P) & (pd[neg] >= S_TAIL_MIN_P)
    m0 = np.where(ok, 0.5 * (mS[pos] + mS[neg]), np.nan)
    v0 = np.where(ok, 0.5 * (vS[pos] + vS[neg]), np.nan)
    src = np.where(ok, "FK1", "").astype("U8")
    paths = [r.path for lab in ("b0.1", "b0.05") for r in set_runs("FK2", lab) if r.init in FK2_LATE_INITS]
    cnt, a, b = s_tail_sums(paths)
    with np.errstate(invalid="ignore", divide="ignore"):
        mt = a / cnt
        vt = b / cnt - mt ** 2
    use = (~ok) & (cnt >= S_TAIL_MIN_N)
    m0[use], v0[use], src[use] = mt[use], vt[use], "FK2"
    bad = ~np.isfinite(m0)
    if bad.any():
        good = np.nonzero(~bad)[0]
        for arr in (m0, v0):
            arr[bad] = arr[good[np.argmin(np.abs(good[None, :] - np.nonzero(bad)[0][:, None]), axis=1)]]
        src[bad] = "nearest"
    full = lambda x: np.concatenate([x[:0:-1], x])
    return full(m0), full(v0), full(src)


def observables(P, mS, vS, N=N_FK):
    """<n_k>(t_i), Var n_k(t_i), the spread (project rules section 2), Var d(t_i) and the one-lobe area of A.4."""
    d = np.arange(-N, N + 1, dtype=float)
    n1, n2 = 0.5 * (mS + d), 0.5 * (mS - d)
    q = 0.25 * vS
    m1, m2 = P @ n1, P @ n2
    V1, V2 = P @ (q + n1 ** 2) - m1 ** 2, P @ (q + n2 ** 2) - m2 ** 2
    md = P @ d
    out = {"m1": m1, "m2": m2, "V1": V1, "V2": V2, "spread": float(math.sqrt(np.mean(V1 + V2))),
           "var_d": P @ d ** 2 - md ** 2, "mean_d": md}
    try:
        A1, A2, _ = exact2().lobe_areas(m1, m2)
        out["area"] = 0.5 * (abs(A1) + abs(A2)) / N ** 2
        out["lobe_ratio"] = A1 / A2
    except AssertionError:
        out["area"], out["lobe_ratio"] = float("nan"), float("nan")
    return out


def model_point(task):
    """One tau of one model: task = (kind, arrays, mS, vS, tau, kwargs). kind 'C0' or 'C1'."""
    kind, arr, mS, vS, tau, kw = task
    t0 = time.perf_counter()
    P0, ncl = c0_phases(arr, tau)
    info = {"clipped": ncl}
    if kind == "C0":
        P = P0
    else:
        P, mv, res = c1_phases(arr, tau, P0[0], **kw)
        info.update(matvecs=mv, residual=res)
    o = observables(P, mS, vS)
    o.update(info, tau=tau, kind=kind, seconds=time.perf_counter() - t0)
    o["P_t0"] = P[0]
    return o


# =============================================================================
# Step 3: KMC references (stage 9 / 11 products read in place), the model families FC0 / FC1
# =============================================================================

def rd_td(path):
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    return np.genfromtxt(lines, delimiter=",", names=True)


def read_sections(path):
    """Stage-11 style product: '# [name]' marks a section whose first line is the column header.
    Returns {name: (columns, rows)} of strings."""
    out, name, cols = {}, None, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                name, cols = line[3:line.index("]")], None
                out[name] = ([], [])
            elif line.startswith("#") or not line:
                continue
            elif name is not None:
                if cols is None:
                    cols = line.split(",")
                    out[name] = (cols, [])
                else:
                    out[name][1].append(line.split(","))
    return out


def kmc_spread_area(db):
    """Stage-9 KMC spread and one-lobe area of d = n1 - n2 ... as products: TD8 (both dbeta) and TD4 (dbeta = 0.1,
    tau from 0.5), read in place; TD4 values win where both have the tau. Errors: jackknife over blocks."""
    rows = {}
    a = rd_td(os.path.join(SOURCES_TD, "TD8_area_N200.csv"))
    srcs = [a[a["dbeta"] == db]]
    if db == 0.1:
        srcs.append(rd_td(os.path.join(SOURCES_TD, "TD4_spread_N200_db0.1.csv")))
    for r in srcs:
        for i in range(len(r["tau"])):
            rows[float(r["tau"][i])] = (float(r["spread"][i]), float(r["spread_err_blocks"][i]),
                                        float(r["A_over_N2"][i]), float(r["A_over_N2_err"][i]))
    t = np.array(sorted(rows))
    v = np.array([rows[x] for x in t])
    return {"tau": t, "tN": t / N_FK, "spread": v[:, 0], "spread_err": v[:, 1], "area": v[:, 2], "area_err": v[:, 3]}


def mf_area(db):
    """Stage-11 TM5 product (in place): mean-field one-lobe A/N^2 of the converged period-tau orbits, IC L."""
    sec = read_sections(os.path.join(SOURCES_MF, "TM5_area_Q_vs_tau.csv"))["mf"]
    cols = sec[0]
    ix = {c: i for i, c in enumerate(cols)}
    rows = [r for r in sec[1] if float(r[ix["dbeta"]]) == db and r[ix["ic"]] == "L" and r[ix["status"]] == "period-tau"
            and r[ix["A_over_N2"]] not in ("nan", "")]
    rows.sort(key=lambda r: float(r[ix["tau"]]))
    return (np.array([float(r[ix["tau_over_N"]]) for r in rows]), np.array([float(r[ix["A_over_N2"]]) for r in rows]))


def tau_grid(db):
    """FC0 / FC1 grid: every tau of the KMC spread and area products (stage-9 DR1 / DR2 values) and 100 extra
    log-spaced values 20 ... 10^4 (denser extrema)."""
    k = kmc_spread_area(db)["tau"]
    extra = np.round(np.logspace(np.log10(20), 4, 100), 1)
    return np.array(sorted(set(k.tolist()) | set(extra.tolist())))


LOOP_TAUS = (500.0, 1000.0, 2000.0, 3000.0, 5000.0)
LETTERS = {"A": ("min", 0.703), "B": ("max", 0.907), "C": ("min", 1.550), "D": ("max", 3.125)}   # stage-9 D23, tau/N


def onset_rules(tN, A):
    """The D29 rules (stage 9 / 11): (i) first tau/N with A/N^2 > 0.01; (ii) zero of the straight line through the
    rising points with 0.002 <= A/N^2 <= 0.01 (before the first maximum). Returns (i, ii, points used)."""
    tN, A = np.asarray(tN, float), np.asarray(A, float)
    ok = np.isfinite(A)
    tN, A = tN[ok], A[ok]
    first = tN[np.argmax(A > 0.01)] if np.any(A > 0.01) else np.nan
    top = np.argmax(A)
    m = (A >= 0.002) & (A <= 0.01) & (np.arange(len(A)) <= top)
    if m.sum() >= 2:
        a, b = np.polyfit(tN[m], A[m], 1)
        return first, -b / a, int(m.sum())
    return first, np.nan, int(m.sum())


def extrema_list(tN, y, prom):
    """Local maxima and minima of y(tN) with prominence >= prom, positions and values refined by a parabola
    through 5 points (the stage-9 D23 rule). Returns [(tN, value, 'max' or 'min')], sorted by tN."""
    from scipy.signal import find_peaks
    out = []
    for sign, kind in ((1, "max"), (-1, "min")):
        idx, _ = find_peaks(sign * y, prominence=prom)
        for i in idx:
            lo, hi = max(0, i - 2), min(len(y), i + 3)
            if hi - lo >= 5:
                c = np.polyfit(tN[lo:hi], y[lo:hi], 2)
                x = -c[1] / (2 * c[0])
                if tN[lo] <= x <= tN[hi - 1]:
                    out.append((float(x), float(np.polyval(c, x)), kind))
                    continue
            out.append((float(tN[i]), float(y[i]), kind))
    return sorted(out)


def match_letters(ext, window=0.4):
    """For each [YY] letter the extremum of the right type nearest to its tau/N within +-window (relative)."""
    res = {}
    for L, (kind, pos) in LETTERS.items():
        c = [e for e in ext if e[2] == kind and abs(e[0] / pos - 1) <= window]
        res[L] = min(c, key=lambda e: abs(e[0] - pos)) if c else None
    return res


# --- inputs of step 3 and the families --------------------------------------------------------------------

def step3_inputs(workers=None, s2=None):
    """Everything the models need (about 1.5 minutes): step-2 analysis, long-lag KM, the coarse lag, variants,
    S statistics, model arrays for both Delta beta."""
    s2 = s2 or step2(workers=workers)
    res_long, centre = km_long(workers=workers)
    dtc, Bm, ch = coarse_lag(res_long, centre)
    if dtc is None:
        raise RuntimeError("no plateau of B up to lag 512: report the long-lag table (decision 1)")
    vbs = variant_bins(s2["km"], res_long, centre, dtc)
    mS, vS, src = s_stats(s2)
    arrs = {(v, db): driven_arrays(vbs[v], db, centre, s2["x_in"], s2["plateaus"], SCHEME[v])
            for v in VARIANTS for db in ("0.1", "0.05")}
    return {"s2": s2, "res_long": res_long, "centre": centre, "dt_c": dtc, "B_median": Bm, "B_change": ch,
            "vbs": vbs, "mS": mS, "vS": vS, "S_source": src, "arrs": arrs}


def fc_tasks(inp, kinds=("C0", "C1")):
    tasks = []
    for v in VARIANTS:
        for db in ("0.1", "0.05"):
            for tau in tau_grid(float(db)):
                for kind in kinds:
                    tasks.append(((v, db), (kind, inp["arrs"][(v, db)], inp["mS"], inp["vS"], float(tau), {})))
    return tasks


def _fc_point(task):
    key, t = task
    o = model_point(t)
    o["key"] = key
    return o


def run_fc(inp=None, workers=None, kinds=("C0", "C1")):
    """FC0 and FC1: periodic states for both models, both variants, both Delta beta on the tau grid.
    Writes data/TF4_spread_vs_tau.csv and data/TF5_area_loops.csv. Returns (points, seconds)."""
    inp = inp or step3_inputs(workers)
    tasks = fc_tasks(inp, kinds)
    tasks.sort(key=lambda kt: -kt[1][4])                           # long tau first (load balance)
    t0 = time.perf_counter()
    with make_pool(workers) as pool:
        pts = pool.map(_fc_point, tasks, chunksize=1)
    secs = time.perf_counter() - t0
    write_fc_products(pts, inp, secs)
    return pts, secs


def write_fc_products(pts, inp, secs):
    note = [f"variants: micro = KM coefficients extrapolated to lag 0 (lags 1-4); coarse = KM at lag dt_c = {inp['dt_c']} "
            f"(smallest lag after which the median B of FK1 changes < {PLATEAU_TOL:.0%} per doubling, bins |d| < 100)",
            "models: C0 (A.3, drift switches instantly), C1 (A.3 with delays T_R = (N - x)/|v_R|, T_L = x/v_L and the split "
            "dA_R' = w_R dA_b, dA_L' = (1 - w_R) dA_b); B_s(t): B_b(d) in the first half, B_b(-d) in the second half "
            "(decision 3); rates: micro w+- = B +- A/2 with |A| clipped to 2B (column clipped = bins clipped in the first half), "
            "coarse Scharfetter-Gummel (rates_sg; |A| > 2B in many bins at the coarse lag)",
            f"periodic state: C0 dense one-period map; C1 Crank-Nicolson dt <= {DT_MAX:g}, GMRES to ||M p - p||_1 < 1e-12",
            f"observables A.4: m_S(d), v_S(d) from FK1 p(n1, n2) where P(d) >= {S_TAIL_MIN_P:g}, else from the late FK2 samples; "
            f"phase points t_i = i tau / 100; pool wall time {secs:.0f} s"]
    pts = sorted(pts, key=lambda o: (o["key"], o["kind"], o["tau"]))
    with open(os.path.join(DATA, "TF4_spread_vs_tau.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Spread of n_k over one period and Var d, driven models C0 / C1 (FC0, FC1), N = 200, beta0 = 0.275", note)
        f.write("variant,dbeta,model,tau,tau_over_N,spread,spread_over_N,mean_var_d,area_over_N2,lobe_ratio,matvecs,residual,"
                "clipped_first_half,seconds\n")
        for o in pts:
            v, db = o["key"]
            mv = o.get("matvecs", "")
            res = f"{o['residual']:.3e}" if "residual" in o else ""
            f.write(f"{v},{db},{o['kind']},{o['tau']:g},{o['tau'] / N_FK:.6g},{o['spread']:.6f},{o['spread'] / N_FK:.7f},"
                    f"{np.mean(o['var_d']):.4f},{o['area']:.6e},{o['lobe_ratio']:.5f},{mv},{res},{o['clipped']},{o['seconds']:.2f}\n")
    with open(os.path.join(DATA, "TF5_area_loops.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Loops <n1>(t_i), <n2>(t_i) of the driven models C0 / C1 at the loop periods (TD7 taus), dbeta = 0.1", note)
        f.write("variant,dbeta,model,tau,i,t,n1,n2,var_n1,var_n2\n")
        for o in pts:
            v, db = o["key"]
            if db == "0.1" and o["tau"] in LOOP_TAUS:
                for i in range(K_PHASE):
                    f.write(f"{v},{db},{o['kind']},{o['tau']:g},{i},{i * o['tau'] / K_PHASE:g},{o['m1'][i]:.5f},{o['m2'][i]:.5f},"
                            f"{o['V1'][i]:.4f},{o['V2'][i]:.4f}\n")


def read_fc():
    """data/TF4_spread_vs_tau.csv -> {(variant, dbeta, model): dict of arrays sorted by tau}."""
    a = np.genfromtxt([ln for ln in open(os.path.join(DATA, "TF4_spread_vs_tau.csv"), encoding="utf-8") if not ln.startswith("#")],
                      delimiter=",", names=True, dtype=None, encoding="utf-8")
    out = {}
    for key in sorted({(r["variant"], str(r["dbeta"]), r["model"]) for r in a}):
        m = (a["variant"] == key[0]) & (a["dbeta"].astype(str) == key[1]) & (a["model"] == key[2])
        o = np.argsort(a["tau"][m])
        out[key] = {c: a[c][m][o] for c in ("tau", "tau_over_N", "spread", "spread_over_N", "mean_var_d", "area_over_N2")}
    return out


def read_loops():
    a = np.genfromtxt([ln for ln in open(os.path.join(DATA, "TF5_area_loops.csv"), encoding="utf-8") if not ln.startswith("#")],
                      delimiter=",", names=True, dtype=None, encoding="utf-8")
    out = {}
    for key in sorted({(r["variant"], r["model"], float(r["tau"])) for r in a}):
        m = (a["variant"] == key[0]) & (a["model"] == key[1]) & (a["tau"] == key[2])
        out[key] = {c: a[c][m] for c in ("t", "n1", "n2", "var_n1", "var_n2")}
    return out


def kmc_loops():
    """Stage-9 TD7 loops (in place): {tau: dict(i, n1, n1_err, n2, n2_err)}."""
    a = rd_td(os.path.join(SOURCES_TD, "TD7_loops_N200.csv"))
    return {float(t): {k: a[k][a["tau"] == t] for k in ("i", "n1", "n1_err", "n2", "n2_err")} for t in np.unique(a["tau"])}


def mf_loops():
    """Stage-11 TM6 loops (in place): {tau: dict(i, mf_n1_sym, mf_n2_sym)}, the CP-symmetrised mean-field orbit."""
    with open(os.path.join(SOURCES_MF, "TM6_loops.csv"), encoding="utf-8") as f:
        a = np.genfromtxt([ln for ln in f if not ln.startswith("#")], delimiter=",", names=True, dtype=None, encoding="utf-8")
    return {float(t): {k: a[k][a["tau"] == t] for k in ("i", "mf_n1_sym", "mf_n2_sym")} for t in np.unique(a["tau"])}




# =============================================================================
# Step 3: long-lag product, model bootstrap (F16), stochastic versions FG (B.4)
# =============================================================================

def write_longlag_products(inp):
    """data/TF2d_km_longlags.csv: A(lag), B(lag) with bootstrap errors at lags 1 ... 512, all sets and bins."""
    res, centre = inp["res_long"], inp["centre"]
    with open(os.path.join(DATA, "TF2d_km_longlags.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "Long-lag Kramers-Moyal: A(dt) = M1/dt, B(dt) = (M2 - M1^2)/(2 dt) at dt = 1 ... 512 (step 3, decision 1)",
                   [f"same sets, bins, runs and bootstrap ({N_BOOT}) as TF2_km_coefficients.csv; no filling of poorly sampled bins "
                    f"(n < {MIN_SAMPLES} at lag 1 flagged by the n column only)",
                    f"coarse lag dt_c = {inp['dt_c']}: smallest lag after which the median B(dt) of FK1 over the well-sampled bins "
                    f"|d| < 100 changes by < {PLATEAU_TOL:.0%} per doubling at every later doubling; medians "
                    + ", ".join(f"{L}: {b:.4f}" for L, b in zip(LONG_LAGS, inp["B_median"])),
                    "relaxation sets (b, R, L) are not stationary: at long lags the increments include the relaxation toward "
                    "the stationary state and the reflection at the ends"])
        f.write("set,d_centre,lag,n,A,A_err,B,B_err\n")
        for lab, e in res.items():
            for i, L in enumerate(LONG_LAGS):
                for k, c in enumerate(centre):
                    f.write(f"{lab},{c:g},{L},{int(e['n'][i][k])},{e['A_lag'][i][k]:.6e},{e['A_lag_err'][i][k]:.3e},"
                            f"{e['B_lag'][i][k]:.6e},{e['B_lag_err'][i][k]:.3e}\n")


def fk1_model_bootstrap(dt_c, n_boot=N_BOOT, workers=None, seed=14):
    """F16 (decision 5): the stationary state of the model chain (A0, B0) of each variant with its bootstrap error:
    FK1 per-seed sums are resampled, every replica goes through the KM estimate, the bin filling and the
    closed-form stationary state. Returns {variant: (P central, P std over replicas)}."""
    per = per_run_sums([r.path for r in fk1_runs()], 2, workers, LONG_LAGS)
    _, centre = bins(N_FK, 2)
    j = LONG_LAGS.index(dt_c)
    lg = float(dt_c)

    def chain_P(S, variant):
        if variant == "micro":
            e = km_from_sums(S[:len(LAGS)], LAGS, FIT_LAGS)
            A, B, n = e["A"], e["B"], e["n"]
        else:
            with np.errstate(invalid="ignore", divide="ignore"):
                M1, M2 = S[j, 1] / S[j, 0], S[j, 2] / S[j, 0]
            A, B, n = M1 / lg, (M2 - M1 ** 2) / (2.0 * lg), S[:, 0]
        z = np.zeros_like(A)
        fil = fill_bins({"n": n, "A": A, "B": B, "A_err": z, "B_err": z}, centre, cp_partner=True)
        Af, Bf = on_states(fil["A"], centre), on_states(fil["B"], centre)
        Af, Bf = 0.5 * (Af - Af[::-1]), 0.5 * (Bf + Bf[::-1])
        return stationary_closed(*rates_scheme(Af, Bf, SCHEME[variant]))

    rng = np.random.default_rng(seed)
    R = per.shape[0]
    flat = per.reshape(R, -1)
    out = {}
    for v in VARIANTS:
        P0 = chain_P(per.sum(axis=0), v)
        reps = []
        for _ in range(n_boot):
            w = np.bincount(rng.integers(0, R, R), minlength=R).astype(float)
            reps.append(chain_P((w @ flat).reshape(per.shape[1:]), v))
        out[v] = (P0, np.std(reps, axis=0, ddof=1))
    return out


def gillespie_hist(wp_h, wm_h, tau, p0, R, seed, G=20):
    """Exact Gillespie sampler of C0 (B.4): R independent walkers started from the model's periodic state p0 at
    t = 0, one period; clocks redrawn at the switch. Returns hist (G groups, K phase points, states) of counts."""
    rng = np.random.default_rng(seed)
    n = len(p0)
    x = rng.choice(n, size=R, p=np.clip(p0, 0.0, None) / np.clip(p0, 0.0, None).sum())
    K = K_PHASE
    hist = np.zeros((G, K, n))
    grp = np.arange(R) % G

    def rec(j):
        hist[:, j, :] = np.bincount(grp * n + x, minlength=G * n).reshape(G, n)

    rec(0)
    te = rng.exponential(1.0 / (wp_h[0] + wm_h[0])[x])
    for j in range(1, K + 1):
        half = 0 if j <= K // 2 else 1
        wp, wm = wp_h[half], wm_h[half]
        T = j * tau / K
        while True:
            idx = np.nonzero(te <= T)[0]
            if idx.size == 0:
                break
            xi = x[idx]
            up = rng.random(idx.size) < wp[xi] / (wp[xi] + wm[xi])
            x[idx] = xi + np.where(up, 1, -1)
            xn = x[idx]
            te[idx] += rng.exponential(1.0 / (wp[xn] + wm[xn]))
        if j < K:
            rec(j)
        if j == K // 2:
            te = T + rng.exponential(1.0 / (wp_h[1] + wm_h[1])[x])
    return hist


def langevin_hist(arr, tau, dt, p0, R, seed, G=20):
    """Euler-Maruyama of dd = A dt + sqrt(2 B) dW (A, B interpolated linearly in d; reflecting at +-N), one
    period from the model's periodic state at t = 0. Returns hist like gillespie_hist (d rounded to the state)."""
    rng = np.random.default_rng(seed)
    N = N_FK
    d = np.arange(-N, N + 1.0)
    n = len(d)
    A1, B1, A2, B2 = arr["Ab"], arr["Bp"], -arr["Ab"][::-1], arr["Bp"][::-1]
    m = int(round(tau / K_PHASE / dt))
    if abs(m * dt - tau / K_PHASE) > 1e-9:
        raise ValueError("dt must divide tau/100")
    x = rng.choice(n, size=R, p=np.clip(p0, 0.0, None) / np.clip(p0, 0.0, None).sum()) - N + rng.uniform(-0.5, 0.5, R)
    hist = np.zeros((G, K_PHASE, n))
    grp = np.arange(R) % G
    sq = math.sqrt(2.0 * dt)
    for j in range(K_PHASE):
        hist[:, j, :] = np.bincount(grp * n + np.clip(np.rint(x).astype(int) + N, 0, n - 1), minlength=G * n).reshape(G, n)
        A, B = (A1, B1) if j < K_PHASE // 2 else (A2, B2)
        for _ in range(m):
            x = x + np.interp(x, d, A) * dt + np.sqrt(np.interp(x, d, B)) * sq * rng.standard_normal(R)
            x = np.where(x > N, 2 * N - x, x)
            x = np.where(x < -N, -2 * N - x, x)
    return hist


def hist_observables(hist, mS, vS):
    """Observables of the pooled histogram and the group-to-group error of the spread and of <n1>(t_i)."""
    P = hist.sum(axis=0)
    P = P / P.sum(axis=1, keepdims=True)
    o = observables(P, mS, vS)
    G = hist.shape[0]
    sp, m1 = [], []
    for g in range(G):
        Pg = hist[g] / hist[g].sum(axis=1, keepdims=True)
        og = observables(Pg, mS, vS)
        sp.append(og["spread"])
        m1.append(og["m1"])
    o["spread_err"] = float(np.std(sp, ddof=1) / math.sqrt(G))
    o["m1_err"] = np.std(m1, axis=0, ddof=1) / math.sqrt(G)
    return o


FG_TAUS = (300.0, 610.0, 2000.0)


def _fg_task(task):
    """One tau of the stochastic checks: Gillespie (R = 40000 walkers), Langevin dt = 0.1 and 0.05 (R = 20000)."""
    arr, mS, vS, tau, seed, rg, rl = task
    t0 = time.perf_counter()
    P, ncl = c0_phases(arr, tau)
    ab1, ab2, _ = c0_chains(arr)
    w1 = rates_scheme(arr["Ab"], arr["Bp"], arr["scheme"])
    w2 = rates_scheme(-arr["Ab"][::-1], arr["Bp"][::-1], arr["scheme"])
    det = observables(P, mS, vS)
    g = hist_observables(gillespie_hist((w1[0], w2[0]), (w1[1], w2[1]), tau, P[0], rg, seed), mS, vS)
    tg = time.perf_counter() - t0
    out = {"tau": tau, "det": det, "gillespie": g, "seconds_gillespie": tg, "langevin": {}}
    for dt in (0.1, 0.05):
        t1 = time.perf_counter()
        out["langevin"][dt] = hist_observables(langevin_hist(arr, tau, dt, P[0], rl, seed + 1), mS, vS)
        out["langevin"][dt]["seconds"] = time.perf_counter() - t1
    return out


def run_fg(inp, workers=None, rg=40000, rl=20000):
    """FG: C0 (micro, dbeta = 0.1) against its Gillespie and Langevin versions at tau = 300, 610, 2000."""
    arr = inp["arrs"][("micro", "0.1")]
    tasks = [(arr, inp["mS"], inp["vS"], tau, SEED0["F"] + 10 * k, rg, rl) for k, tau in enumerate(FG_TAUS)]
    t0 = time.perf_counter()
    with make_pool(min(len(tasks), workers or workers_default())) as pool:
        res = pool.map(_fg_task, tasks, chunksize=1)
    return res, time.perf_counter() - t0




# =============================================================================
# Step 3: products of the stochastic checks and of the solver validation (VF2, VF1)
# =============================================================================

def write_fg_products(res, secs, rg=40000, rl=20000):
    """data/VF2_stochastic.csv: <n1>(t_i) and the spread of the deterministic C0, the Gillespie sampler and the Langevin versions."""
    with open(os.path.join(DATA, "VF2_stochastic.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "FG: stochastic versions of C0 (micro, dbeta = 0.1, B_s(t)) against the deterministic periodic state (B.4)",
                   [f"Gillespie: {rg} independent walkers per tau started from the periodic state P(d, 0), one period, 20 groups (errors: "
                    f"group-to-group / sqrt(20)); Langevin: Euler-Maruyama dt = 0.1 and 0.05, {rl} walkers, A and B interpolated linearly in d, "
                    "reflecting ends; observables by the A.4 mapping",
                    f"pool wall time {secs:.0f} s; seeds {SEED0['F']} + 10 k (Gillespie), + 1 (Langevin)"])
        f.write("tau,method,i,n1,n1_err,spread,spread_err\n")
        for r in res:
            sets = [("deterministic", r["det"], np.zeros(K_PHASE), 0.0), ("gillespie", r["gillespie"], r["gillespie"]["m1_err"], r["gillespie"]["spread_err"])]
            sets += [(f"langevin_{dt:g}", r["langevin"][dt], r["langevin"][dt]["m1_err"], r["langevin"][dt]["spread_err"]) for dt in (0.1, 0.05)]
            for name, o, e, se in sets:
                for i in range(K_PHASE):
                    f.write(f"{r['tau']:g},{name},{i},{o['m1'][i]:.5f},{e[i]:.5f},{o['spread']:.5f},{se:.5f}\n")


def write_vf1(inp, workers=None):
    """data/VF1_solver_validation.csv: (a) CN against the dense one-period map of C0 (micro, dbeta = 0.1) vs the time step, tau = 100, 1000,
    10000; (b) the stationary state of both variants (closed form), the null-space solve (micro) and the KMC FK1 P(d)."""
    arr = inp["arrs"][("micro", "0.1")]
    mS, vS = inp["mS"], inp["vS"]
    rows = []
    for tau in (100.0, 1000.0, 10000.0):
        P0, _ = c0_phases(arr, tau)
        sp0 = observables(P0, mS, vS)["spread"]
        seen = set()
        for dt_max, kmult in ((4.0, 1), (2.0, 1), (1.0, 1), (1.0, 2), (1.0, 4)):
            k, dt = period_grid(tau, dt_max, kmult)
            if round(dt, 9) in seen:
                continue
            seen.add(round(dt, 9))
            P, _, _ = c0_phases_cn(arr, tau, P0[0], dt_max=dt_max, kmult=kmult)
            rows.append((tau, dt, float(np.abs(P - P0).max()), abs(observables(P, mS, vS)["spread"] - sp0) / sp0))
    s2 = inp["s2"]
    d = np.arange(-N_FK, N_FK + 1)
    Pm = stationary_closed(*rates_scheme(*[a for a in state_pair(inp, "micro")], SCHEME["micro"]))
    Pc = stationary_closed(*rates_scheme(*[a for a in state_pair(inp, "coarse")], SCHEME["coarse"]))
    Pn = np.abs(stationary_null(banded_generator(*rates_scheme(*state_pair(inp, "micro"), SCHEME["micro"]))))
    Pn = Pn / Pn.sum()
    with open(os.path.join(DATA, "VF1_solver_validation.csv"), "w", encoding="utf-8", newline="\n") as f:
        csv_header(f, "VF1: solver validation (F4, F3, F16)",
                   ["kind = cn: Crank-Nicolson periodic state (GMRES) of C0 (micro, dbeta = 0.1) vs the dense one-period map: max |dP| over the "
                    "100 phase points and the relative change of the spread, against the time step dt = tau/(100 k)",
                    "kind = stationary: closed-form stationary state of (A0s, B0s) of each variant, the null-space solve of the micro generator "
                    "(P_null, lstsq, absolute values) and the KMC FK1 P(d) with the seed scatter"])
        f.write("kind,tau,dt,max_dP,spread_rel,d,P_kmc,P_kmc_err,P_micro,P_coarse,P_null\n")
        for r in rows:
            f.write(f"cn,{r[0]:g},{r[1]:.6g},{r[2]:.4e},{r[3]:.4e},,,,,,\n")
        for k in range(len(d)):
            f.write(f"stationary,,,,,{d[k]},{s2['P_fk1'][k]:.6e},{s2['E_fk1'][k]:.3e},{Pm[k]:.6e},{Pc[k]:.6e},{Pn[k]:.6e}\n")
    return rows


def state_pair(inp, variant):
    """(A0s, B0s): the CP-symmetrised static drift and diffusion of one variant on the states."""
    vb, centre = inp["vbs"][variant]["0"], inp["centre"]
    A0, B0 = on_states(vb["A"], centre), on_states(vb["B"], centre)
    return 0.5 * (A0 - A0[::-1]), 0.5 * (B0 + B0[::-1])


def main(argv):
    names = [a for a in argv if not a.startswith("--")]
    if "FW" in names:
        rows, t = run_fw()
        print(f"FW: {len(rows)} points, {t:.1f} s")
        rows, t = run_fw_continuum()
        print(f"FW continuum: {len(rows)} points, {t:.1f} s")
    for fam in ("FK1", "FK2", "FK3"):
        if fam in names:
            run_fk((fam,))
    if "FC" in names:
        pts, secs = run_fc()
        print(f"FC0/FC1: {len(pts)} points, {secs:.0f} s; slowest {max(o['seconds'] for o in pts):.1f} s")
    if "FG" in names or "VF" in names or "LL" in names:
        t0 = time.perf_counter()
        inp = step3_inputs()
        print(f"step-3 inputs: {time.perf_counter() - t0:.0f} s")
        if "LL" in names:
            write_longlag_products(inp)
            print("TF2d_km_longlags.csv written")
        if "VF" in names:
            rows = write_vf1(inp)
            print(f"VF1: {len(rows)} CN rows")
        if "FG" in names:
            res, secs = run_fg(inp)
            write_fg_products(res, secs)
            print(f"FG: {secs:.0f} s; spreads " + "; ".join(f"tau {r['tau']:g}: det {r['det']['spread']:.2f} gil {r['gillespie']['spread']:.2f} lan {r['langevin'][0.1]['spread']:.2f}/{r['langevin'][0.05]['spread']:.2f}" for r in res))
    if "KM" in names:
        res, centre, t = run_km()
        print(f"KM: {len(res)} sets, {t:.1f} s")
        t0 = time.perf_counter()
        write_step2_products(step2())
        print(f"TF1, TF2c: {time.perf_counter() - t0:.1f} s")
    if "FT" in names:
        if "--fit" in argv:
            best, rows = fit_thesis()
            print("best", best)
        else:
            best, pts, t = run_ft()
            print(f"FT: best fit kappa {best[0]:g}, dif_hat {best[1]:g}; {len(pts)} points, {t:.1f} s")
        crop_yt_fig41()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
