"""cround.py - stage 13: run driver, readers and exact references for the C round (E7, E8, E11, E29,
E31, E17). Library.

Specification: CROUND_2SPECIES.md ([CR]) Parts B-F, figures CROUND_FIGURES.md.
Step 1 (v0.1): run helper for folder-6 tasep2 v1.2 (run files with a header like stage 8), readers
for the new sections [snapshots], [phase_profile], [flux]; the exact side (Part B "Exact counterpart"):
Floquet map of a piecewise-constant schedule with entry rates per piece, built from
tasep2_exact.build_generator (read-only import of folder 5), static flux expectations.
Later steps add the analysis of Part D.

The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 code (marker = the
real source file and its VERSION; checked byte for byte by test K1): never edit them here.
Run with python.org Python 3.12 (project rules section 3), not Spyder's runtime Python. Every pool worker
sets OMP_NUM_THREADS=1 (also MKL, OPENBLAS) before importing NumPy.
"""

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import glob
import hashlib
import importlib.util
import platform
import subprocess
import sys

import numpy as np
import scipy.sparse.linalg as spla

VERSION = "0.1"
HERE = os.path.dirname(os.path.abspath(__file__))
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
STAGE6 = os.path.join(HERE, "..", "6) Two-Species BKL Monte Carlo")
EXT = ".exe" if os.name == "nt" else ""
EXE = os.path.join(STAGE6, "tasep2" + EXT)                  # folder-6 teaching version v1.2 (never rebuilt here)
EXE_PLAIN = os.path.join(STAGE6, "tasep2_plain" + EXT)      # compact version v1.2 (built by build.bat)
TASEP2_C = os.path.join(STAGE6, "tasep2.c")
DATA = os.path.join(HERE, "data")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_EXACT = None


def exact2():
    """tasep2_exact.py (folder 5), imported read-only."""
    global _EXACT
    if _EXACT is None:
        _EXACT = load("tasep2_exact", os.path.join(STAGE5, "tasep2_exact.py"))
    return _EXACT


# =============================================================================
# Copied verbatim from stage 8 (project rules folder rules; test K1)
# =============================================================================

# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function sha256; do not edit here
def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function build_line; do not edit here
def build_line(exe):
    """Which binary ran: the build of build.bat in folder 6 on this machine (user rule)."""
    return (f"# build = {os.path.basename(exe)} made by '6) Two-Species BKL Monte Carlo/build.bat' "
            f"on {platform.system()} ({platform.node()}); exe_sha256 {sha256(exe)}")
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


# =============================================================================
# Runs: one call of tasep2, with the run-file header of stage 8 (driver, SHA, run_args, build)
# =============================================================================

def run_args_text(args):
    return "# run_args = " + " ".join(str(a) for a in args)


def run_file(args, path, exe=None):
    """Run tasep2 with args (list), write path = 4 header lines + the program output; return path."""
    exe = exe or EXE
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    subprocess.run([exe] + [str(a) for a in args] + ["--out", tmp], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(tmp) as f:
        body = f.read()
    head = (f"# driver = {os.path.basename(__file__)} {VERSION}\n# tasep2_c_sha256 = {sha256(TASEP2_C)}\n"
            f"{run_args_text(args)}\n{build_line(exe)}\n")
    with open(path, "w", newline="\n") as f:
        f.write(head + body)
    os.remove(tmp)
    return path


# =============================================================================
# Readers of the new sections (v1.2): read_output() gives {section: (columns, rows)}
# =============================================================================

def snapshots(out):
    """[snapshots] -> (t, n1, n2, config strings)."""
    cols, rows = out["snapshots"]
    return (np.array([float(r[0]) for r in rows]), np.array([int(r[1]) for r in rows]),
            np.array([int(r[2]) for r in rows]), [r[3] for r in rows])


def phase_profile(out):
    """[phase_profile] -> arrays rho1, err1, rho2, err2 of shape (K, N) and the times t_j (K)."""
    a = table(out, "phase_profile")
    K = int(a[:, 0].max()) + 1
    N = int(a[:, 2].max())
    shape = (K, N)
    return (a[:, 3].reshape(shape), a[:, 4].reshape(shape), a[:, 5].reshape(shape),
            a[:, 6].reshape(shape), a[:, 1].reshape(shape)[:, 0])


def flux(out):
    """[flux] -> dict (n1, n2) -> (time, in1, out1, in2, out2)."""
    return {(int(r[0]), int(r[1])): (float(r[2]),) + tuple(int(x) for x in r[3:7])
            for r in out["flux"][1]}


# =============================================================================
# Exact side (Part B "Exact counterpart"): generators with entry rates per piece
# =============================================================================

def piece_generator(N, b1, b2, a1=1.0, a2=1.0, delta=1.0):
    """Sparse generator of one schedule piece: exit rates b1, b2 and entry rates a1, a2 (other
    rates 1, as the article). tasep2_exact.build_generator takes all seven rates (namedtuple)."""
    ex = exact2()
    return ex.build_generator(N, ex.Rates(a1, a2, b1, b2, delta, 1.0, 1.0))


def floquet_alpha(N, pieces, times):
    """Periodic state of a schedule with exit AND entry rates per piece, and P(c, t_j).

    pieces: [(d_k, b1_k, b2_k, a1_k, a2_k), ...] in time order from t = 0. Same construction as
    tasep2_exact.floquet_schedule (folder 5, DRIVEN B.3): M = exp(L_K d_K) ... exp(L_1 d_1), P0 =
    eigenvector of eigenvalue 1, P(t_j) propagated from the start of the piece that contains t_j.
    Returns dict lambda, P0, tau, t, P_t (one row per time), P_period.
    """
    ex = exact2()
    gens = [piece_generator(N, b1, b2, a1, a2) for _, b1, b2, a1, a2 in pieces]
    durs = [float(p[0]) for p in pieces]
    size = gens[0].shape[0]

    def M(v):
        for L, d in zip(gens, durs):
            v = ex.propagate(L, v, d)
        return v

    op = spla.LinearOperator((size, size), matvec=M, dtype=float)
    lam, vec = spla.eigs(op, k=3, which="LM", v0=np.ones(size))
    order = np.argsort(-np.abs(lam))
    lam, vec = lam[order], vec[:, order]
    assert abs(lam[0] - 1.0) < 1e-9, "leading Floquet multiplier is not 1"
    P0 = vec[:, 0].real / vec[:, 0].real.sum()
    starts = np.concatenate([[0.0], np.cumsum(durs)])
    at_start = [P0]
    for L, d in zip(gens, durs):
        at_start.append(ex.propagate(L, at_start[-1], d))
    P_t = []
    for t in times:
        if not 0.0 <= t < starts[-1]:
            raise ValueError(f"time {t} outside [0, tau)")
        k = int(np.searchsorted(starts, t, side="right")) - 1
        dt = t - starts[k]
        P_t.append(at_start[k].copy() if dt == 0.0 else ex.propagate(gens[k], at_start[k], dt))
    return {"lambda": lam, "P0": P0, "tau": starts[-1], "t": np.asarray(times, float),
            "P_t": np.array(P_t), "P_period": at_start[-1]}


def state_numbers(N):
    """(n1, n2) of every configuration c (base-3 index of tasep2_exact)."""
    tau = exact2().site_values(N)
    return (tau == 1).sum(axis=1), (tau == 2).sum(axis=1)


def cell_probabilities(P, N):
    """p[n1, n2] from the configuration probabilities P(c)."""
    n1, n2 = state_numbers(N)
    p = np.zeros((N + 1, N + 1))
    np.add.at(p, (n1, n2), P)
    return p


def mean_numbers(P, N):
    """<n1>, <n2> from P(c) (or from rows of P_t)."""
    n1, n2 = state_numbers(N)
    P = np.atleast_2d(P)
    return P @ n1, P @ n2


def site_profiles(P, N):
    """rho_1(i), rho_2(i), i = 1..N, from P(c) (rows of P allowed -> shape (rows, N))."""
    tau = exact2().site_values(N)
    P = np.atleast_2d(P)
    return P @ (tau == 1).astype(float), P @ (tau == 2).astype(float)


def static_flux_expectation(N, rates):
    """Exact stationary rate x probability per cell (n1, n2) and event (Part E, G12).

    rates: tasep2_exact.Rates. Returns dict with P[n1, n2] and the four arrays in1, out1, in2,
    out2 [N+1, N+1] = sum_c P(c) rate over configurations of the cell from which the event
    starts (rules (a), (c), (b), (d) of Part 0), i.e. the expected count per unit time.
    """
    ex = exact2()
    L = ex.build_generator(N, rates)
    P = ex.steady_state_lu(L)
    P = P[0] if isinstance(P, tuple) else P
    n1, n2 = state_numbers(N)
    tau = ex.site_values(N)
    first, last = tau[:, 0], tau[:, N - 1]
    ev = {"in1": (first == 0, rates.alpha1), "in2": (last == 0, rates.alpha2),
          "out1": (last == 1, rates.beta1), "out2": (first == 2, rates.beta2)}
    out = {"P": cell_probabilities(P, N), "Pc": P}
    for name, (mask, rate) in ev.items():
        a = np.zeros((N + 1, N + 1))
        np.add.at(a, (n1[mask], n2[mask]), rate * P[mask])
        out[name] = a
    return out


# =============================================================================
# Step 2: run families SC1 (E7), SC2 (E8), static snapshots for H1 (Part C)
# =============================================================================

import math
from concurrent.futures import ThreadPoolExecutor

B0 = 0.275
SEED_SC = {"SC1": 1301000, "SC2": 1302000, "H1": 1303000}
SC1_POINTS = [(t, 0.1) for t in (1000, 1500, 2000, 3000, 5000, 10000)] + [(t, 0.05) for t in (3000, 5000, 10000)]
SC2_POINTS = [(2000, 0.1), (5000, 0.1), (5000, 0.05)]
N_SEEDS_SC = 4
SC1_PERIODS = 500                                   # measured periods of SC1 (spec 50; 10x by the user, 2026-12-17)
INITS_SC = ("empty", "all1", "empty", "all1")      # documented choice (not in the article): as stage 9 (empty, all1)


def dr_lengths(N, tau, blocks=20):
    """Stage 9 rule (driven.drive_lengths, DRIVEN_2SPECIES Part C): warm-up >= 20 periods and >= 5e4 time
    units; run >= 2000 periods and >= 2e6 N/200 time units, rounded up to a multiple of the blocks."""
    warm = max(20, math.ceil(5e4 / tau - 1e-9))
    periods = max(2000, math.ceil(2e6 * N / 200 / tau - 1e-9))
    return warm, blocks * math.ceil(periods / blocks)


def tname(x):
    return f"{x:g}"


def sc1_runs():
    """SC1: list of (name, args). 52 periods (2 warm), snapshots every 5 time units (K = tau/5 per period)."""
    runs = []
    for p, (tau, db) in enumerate(SC1_POINTS):
        for k in range(N_SEEDS_SC):
            seed = SEED_SC["SC1"] + 10 * p + k
            runs.append((f"SC1_db{tname(db)}_tau{tau}_s{k}",
                         [200, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", B0, db, tau, "--periods", SC1_PERIODS,
                          "--warm-periods", 2, "--blocks", 10, "--series", 0, "--init", INITS_SC[k],
                          "--snapshots", tau // 5, SC1_PERIODS]))
    return runs


def sc2_runs():
    runs = []
    for p, (tau, db) in enumerate(SC2_POINTS):
        warm, periods = dr_lengths(200, tau)
        for k in range(N_SEEDS_SC):
            seed = SEED_SC["SC2"] + 10 * p + k
            runs.append((f"SC2_db{tname(db)}_tau{tau}_s{k}",
                         [200, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", B0, db, tau, "--periods", periods,
                          "--warm-periods", warm, "--blocks", 20, "--series", 0, "--init", INITS_SC[k],
                          "--phase-bins", 200, "--phase-profile"]))
    return runs


def h1_runs(T=2e6, K=4000):
    """Static R1-type runs (N = 200, beta = 0.275), snapshots on the series grid (steady mode)."""
    return [(f"H1_static_N200_s{k}", [200, 1, 1, B0, B0, 1, 1e5, T, SEED_SC["H1"] + k, "--init", INITS_SC[k],
                                      "--series", K, "--snapshots", K, 0, "--blocks", 20]) for k in range(N_SEEDS_SC)]


def execute(runs, workers=14, subdir=""):
    """Run what is missing (file absent or run_args differ); parallel; returns {name: path}."""
    out, todo = {}, []
    for name, args in runs:
        path = os.path.join(DATA, subdir, name + ".csv")
        out[name] = path
        cur = False
        if os.path.exists(path):
            with open(path) as f:
                cur = any(f.readline().rstrip("\n") == run_args_text(args) for _ in range(5))
        if not cur:
            todo.append((args, path))
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda ap: run_file(ap[0], ap[1]), todo))
    return out


# =============================================================================
# Step 2 analysis: locator and shock speed (A.1), kinematic waves (A.2)
# =============================================================================

RHO_M, RHO_P = 0.29657, 0.72373     # static plateaus N = 200, beta0 = 0.275 ([FP] F19; also CROUND Part F)


def config_array(o):
    """[snapshots] -> uint8 array (M, K, N) (period-major, time-ordered; drive mode, M = all measured periods)."""
    t, n1, n2, cf = snapshots(o)
    arr = np.frombuffer("".join(cf).encode(), dtype=np.uint8).reshape(len(cf), -1) - ord("0")
    return t, arr


def locate(arr):
    """Two-level step fit (A.1) of every configuration in arr (S, N) on its dominant leg.

    n1 > n2: sigma_i = [tau_i = 1]; n2 > n1: sigma_i = [tau_i = 2] with the sites mirrored (CP);
    n1 = n2: no shock. x = argmin over x of sum_i (sigma_i - rhoL [i <= x] - rhoR [i > x])^2, both
    levels free (cumulative sums, O(N)); accepted only if rhoR - rhoL >= 0.2 and 10 <= x <= N - 10.
    Returns d = n1 - n2, x (float, nan = no shock), rhoL, rhoR.
    """
    S, N = arr.shape
    d = (arr == 1).sum(axis=1) - (arr == 2).sum(axis=1)
    sig = np.where((d > 0)[:, None], arr == 1, arr[:, ::-1] == 2).astype(np.float64)
    cs = np.cumsum(sig, axis=1)
    tot = cs[:, -1:]
    x = np.arange(1, N)
    sl = cs[:, :N - 1]
    sr = tot - sl
    res = tot - sl ** 2 / x - sr ** 2 / (N - x)           # residual of the free-level fit (sigma binary)
    k = np.argmin(res, axis=1)
    xh = (k + 1).astype(float)
    rows = np.arange(S)
    rl, rr = sl[rows, k] / xh, sr[rows, k] / (N - xh)
    bad = (d == 0) | (rr - rl < 0.2) | (xh < 10) | (xh > N - 10)
    xh[bad] = np.nan
    return d, xh, rl, rr


def sc1_collect(tau, db, subdir="sc1"):
    """x-hat of all seeds: array (seeds, M, K) in the dominant-leg frame, and d, accepted fraction."""
    X, D = [], []
    for k in range(N_SEEDS_SC):
        o = read_output(os.path.join(DATA, subdir, f"SC1_db{tname(db)}_tau{tau}_s{k}.csv"))
        t, arr = config_array(o)
        K = tau // 5
        xs, ds = [], []
        for c in range(0, arr.shape[0], 20000):                     # chunks: memory
            d, xh, rl, rr = locate(arr[c:c + 20000])
            xs.append(xh)
            ds.append(d)
        X.append(np.concatenate(xs).reshape(-1, K))
        D.append(np.concatenate(ds).reshape(-1, K))
    return np.array(X), np.array(D)


def smooth_circ(m, w):
    """Circular running mean of width w that ignores nan (returns nan where nothing valid)."""
    h = m.size
    ok = np.isfinite(m)
    v = np.where(ok, m, 0.0)
    kern = np.ones(w)
    num = sum(np.roll(v, s) for s in range(-(w // 2), w - w // 2))
    den = sum(np.roll(ok.astype(float), s) for s in range(-(w // 2), w - w // 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def speed_window(Fold, frac_min=0.3, delta=20.0, lohi=None):
    """Window of the speed fit (A.1) from the phase-averaged x-hat of the folded half-periods Fold (n, h).

    The CP-folded phase-mean m(phi) rises between its minimum and its maximum (the shock leaves one
    end and approaches the other). Window = the phases of that rising stretch where m lies within
    [min + d, max - d], d = min(20, 0.2 span) sites (the spec asks 20 sites from the ends; when the mean
    excursion is shorter than the lattice the window shrinks to the central 60 % of the excursion).
    Phases with fewer than frac_min accepted fits are invalid. lohi = (f0, f1): instead the window
    min + f0 span ... min + f1 span (H3 sub-windows). Returns dict (j0 = first phase index of the
    stretch counted from the folded origin, a, b = window indices after the roll, ...) or None."""
    n, h = Fold.shape
    fin = np.isfinite(Fold)
    frac = fin.mean(axis=0)
    with np.errstate(all="ignore"):
        m = np.where(frac >= frac_min, np.nanmean(Fold, axis=0), np.nan)
    ms = smooth_circ(m, max(3, h // 50))
    if not np.isfinite(ms).any():
        return None
    j0 = int(np.nanargmin(ms))
    mr = np.roll(ms, -j0)
    valid = np.isfinite(mr)
    jmax = int(np.nanargmax(np.where(valid, mr, -np.inf)))
    span = mr[jmax] - mr[0]
    d = min(delta, 0.2 * span)
    ks = np.arange(jmax + 1)
    lo, hi = (mr[0] + d, mr[jmax] - d) if lohi is None else (mr[0] + lohi[0] * span, mr[0] + lohi[1] * span)
    inside = ks[(mr[:jmax + 1] >= lo) & (mr[:jmax + 1] <= hi) & valid[:jmax + 1]]
    if inside.size < 3:
        return None
    return {"j0": j0, "a": int(inside[0]), "b": int(inside[-1]), "jmax": jmax, "span": float(span),
            "xmin": float(mr[0]), "xmax": float(mr[jmax]), "xa": float(mr[inside[0]]), "xb": float(mr[inside[-1]]),
            "delta": float(d), "mean": ms}


def shock_speed(tau, db, dt=5.0, subdir="sc1", min_frac=0.6, lohi=None):
    """H2: shock speed from the straight-line fit of x-hat(t) in the window, per half-period, per seed.

    Returns dict: speed (mean over all fits), err_fit (sem over the fits, assumes independent half-periods),
    err_seed (std over seeds / sqrt(seeds)), per-seed means, n fits, window data."""
    X, D = sc1_collect(tau, db, subdir)                    # (S, M, K)
    S, M, K = X.shape
    h = K // 2
    halves = np.concatenate([X[:, :, :h], X[:, :, h:]], axis=1)         # (S, 2M, h): both halves, CP-folded
    win = speed_window(halves.reshape(-1, h), lohi=lohi)
    out = {"tau": tau, "db": db, "win": win, "accepted": float(np.isfinite(X).mean())}
    if win is None:
        out.update(speed=np.nan, err_fit=np.nan, err_seed=np.nan, n=0, seed_means=[np.nan] * S)
        return out
    ja, jb = win["j0"] + win["a"], win["j0"] + win["b"]
    fits, per_seed = [], []
    for s in range(S):
        flat = X[s].reshape(-1)
        sl = []
        for n in range(2 * M - 2):
            lo, hi = n * h + ja, n * h + jb
            if hi >= flat.size:
                break
            y = flat[lo:hi + 1]
            ok = np.isfinite(y)
            if ok.sum() < max(5, min_frac * y.size):
                continue
            t = dt * np.arange(lo, hi + 1)[ok]
            sl.append(np.polyfit(t, y[ok], 1)[0])
        per_seed.append(sl)
        fits += sl
    fits = np.array(fits)
    sm = np.array([np.mean(p) if len(p) else np.nan for p in per_seed])
    out.update(speed=float(fits.mean()), err_fit=float(fits.std(ddof=1) / np.sqrt(fits.size)), n=int(fits.size),
               err_seed=float(np.nanstd(sm, ddof=1) / np.sqrt(np.isfinite(sm).sum())), seed_means=sm.tolist(),
               t_window=(dt * ja, dt * jb))
    return out


def speed_vs_inverse_tau(rows):
    """Weighted straight-line fit speed = v_inf + c / tau over the rows (dicts with tau, speed, err); returns
    (v_inf, err, slope c, err c, chi2, dof)."""
    t = np.array([r["tau"] for r in rows], float)
    y = np.array([r["speed"] for r in rows])
    e = np.array([r["err"] for r in rows])
    A = np.vstack([np.ones_like(t), 1.0 / t]).T / e[:, None]
    coef, res, rk, sv = np.linalg.lstsq(A, y / e, rcond=None)
    cov = np.linalg.inv(A.T @ A)
    chi2 = float(np.sum(((A @ coef) - y / e) ** 2))
    return coef[0], float(np.sqrt(cov[0, 0])), coef[1], float(np.sqrt(cov[1, 1])), chi2, len(t) - 2


def locator_check(subdir="h1"):
    """H1: x-hat from static snapshots (n1 > n2, accepted) vs x(n1) = (rho+ N - n1)/(rho+ - rho-) ([FP] C.4,
    the plateaus of Part F). Returns (x-hat, x-map, n accepted, n snapshots) pooled over the seeds."""
    xs, xm, nsn = [], [], 0
    for k in range(N_SEEDS_SC):
        o = read_output(os.path.join(DATA, subdir, f"H1_static_N200_s{k}.csv"))
        t, n1, n2, cf = snapshots(o)
        arr = np.frombuffer("".join(cf).encode(), dtype=np.uint8).reshape(len(cf), -1) - ord("0")
        d, xh, rl, rr = locate(arr)
        sel = np.isfinite(xh) & (d > 0)
        xs.append(xh[sel])
        xm.append(((RHO_P * 200 - n1) / (RHO_P - RHO_M))[sel])
        nsn += len(cf)
    return np.concatenate(xs), np.concatenate(xm), sum(len(a) for a in xs), nsn


def half_change_times(r, tj, jend, min_change=0.15):
    """A.2: per site the time after the switch (phase 0) at which rho(i, t) has made half of its change
    up to phase jend (linear interpolation in t); nan if the total change is < min_change.
    r: (K, N) phase profile. Returns times (N) and the change (N)."""
    K, N = r.shape
    y = r[:jend + 1]
    y0, y1 = y[0], y[-1]
    ch = y1 - y0
    mid = 0.5 * (y0 + y1)
    sgn = np.sign(ch)
    above = (y - mid) * sgn >= 0
    first = np.argmax(above, axis=0)
    out = np.full(N, np.nan)
    for i in range(N):
        if abs(ch[i]) < min_change or not above[:, i].any():
            continue
        k = first[i]
        if k == 0:
            out[i] = tj[0]
            continue
        f = (mid[i] - y[k - 1, i]) / (y[k, i] - y[k - 1, i])
        out[i] = tj[k - 1] + f * (tj[k] - tj[k - 1])
    return out, ch


def linear_segments(th, min_len=30, step=5, ratio=0.5):
    """Contiguous site runs on which t_h(i) is linear with one sign: grown greedily from the left; a run
    ends when the next `step` sites change the local slope dt/di by more than `ratio` (relative) or its
    sign. Returns a list of (i_first, i_last) 0-based, runs of at least min_len sites."""
    N = th.size
    ok = np.isfinite(th)
    segs, i = [], 0
    while i < N - step:
        if not (ok[i] and ok[i + step]):
            i += 1
            continue
        j, s0 = i, (th[i + step] - th[i]) / step
        while j + step < N and ok[j + step] and (th[j + step] - th[j]) / step * np.sign(s0 if s0 else 1) > 0 \
                and abs((th[j + step] - th[j]) / step - s0) <= ratio * abs(s0):
            j += step
        if j - i >= min_len:
            segs.append((i, j))
        i = j if j > i else i + 1
    return segs


OLD_D30 = {2000: (0.206, 0.010), 5000: (0.278, 0.006)}      # stage 9 D30 (n1 mapping), Delta beta = 0.1
MF_FRONT = {0.1: (0.2833, 0.2766), 0.05: (0.1321, 0.1318)}   # [MF] Part F / M42 window mean (spec value, window mean)
FP_DRIFT = {0.1: 0.289}                                      # [FP] F18 A_b / Delta rho


def ts1_rows():
    """H2 table rows (dicts) for all SC1 points: speed, errors (fit sem, seed sem, used = the larger)."""
    rows = []
    for tau, db in SC1_POINTS:
        r = shock_speed(tau, db)
        w = r["win"]
        rows.append({"dbeta": db, "tau": tau, "tau_over_N": tau / 200, "speed": r["speed"],
                     "err_fit": r["err_fit"], "err_seed": r["err_seed"],
                     "err": max(r["err_fit"], r["err_seed"]) if np.isfinite(r["err_fit"]) else np.nan,
                     "n_fits": r["n"], "span": w["span"] if w else np.nan, "x_min": w["xmin"] if w else np.nan,
                     "x_max": w["xmax"] if w else np.nan, "win_x_lo": w["xa"] if w else np.nan,
                     "win_x_hi": w["xb"] if w else np.nan, "accepted": r["accepted"],
                     "old_D30": OLD_D30.get(tau, (np.nan, np.nan))[0] if db == 0.1 else np.nan,
                     "old_D30_err": OLD_D30.get(tau, (np.nan, np.nan))[1] if db == 0.1 else np.nan})
    return rows


def ts1_slopes(rows):
    """1/tau fits per Delta beta over the points whose mean excursion crosses (span >= 100 sites) and over all >= 3000."""
    out = []
    for db in (0.1, 0.05):
        for label, sel in (("span>=100", lambda r: r["span"] >= 100), ("tau>=3000", lambda r: r["tau"] >= 3000)):
            rr = [r for r in rows if r["dbeta"] == db and np.isfinite(r["speed"]) and sel(r)]
            if len(rr) >= 2:
                v, ev, c, ec, chi2, dof = speed_vs_inverse_tau(rr)
                out.append({"dbeta": db, "set": label, "n_points": len(rr), "v_inf": v, "v_inf_err": ev, "slope_1_over_tau": c,
                            "slope_err": ec, "chi2": chi2, "dof": dof})
    return out


def write_table_csv(path, header_lines, rows, columns):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="\n") as f:
        for h in header_lines:
            f.write(f"# {h}\n")
        f.write(",".join(columns) + "\n")
        for r in rows:
            f.write(",".join(f"{r[c]:.8g}" if isinstance(r[c], (float, np.floating)) else str(r[c]) for c in columns) + "\n")


_MF = {}


def mf_module():
    """Stage-11 meanfield.py imported by relative path (read only)."""
    if "m" not in _MF:
        import importlib.util
        path = os.path.join(HERE, "..", "11) Two Species Mean Field", "meanfield.py")
        spec = importlib.util.spec_from_file_location("meanfield_s11", path)
        m = importlib.util.module_from_spec(spec)
        sys.modules["meanfield_s11"] = m
        spec.loader.exec_module(m)
        _MF["m"] = m
    return _MF["m"]


def mf_phase_profiles(tau, db, N=200):
    """Stage-11 converged periodic orbit (MD1/MD2, IC L, from its x0) integrated over one period with the
    stage-11 RK4 and its step rule; returns (rho1 (100, N), rho2 (100, N), t_j) at the 100 phase points
    (rho2(i) = m_i, rho1(i) = p_i)."""
    m = mf_module()
    fam = {0.1: "MD1", 0.05: "MD2"}[db]
    d = m.read_md(m.md_path(fam, N, db, m.B0, tau, "L"))
    k, dt = m.phase_steps(tau)
    x = np.array(d["x0"], float)
    r1, r2 = [], []
    for j in range(100 * k + 1):
        if j % k == 0 and j < 100 * k:
            r1.append(x[:N].copy())
            r2.append(x[N:].copy())
        if j < 100 * k:
            s = +1 if j < 50 * k else -1
            x, _ = m.rk4_stages(x, dt, N, m.drive_rates(m.B0, db, s))
    return np.array(r1), np.array(r2), tau * np.arange(100) / 100


def shock_track(r, width=5, jump=0.2):
    """Position (1-based site) of the steepest rise or fall of a profile at every phase: argmax |r(i+w) - r(i-w)|
    if the jump is >= `jump`, else nan. r: (K, N)."""
    K, N = r.shape
    d = np.abs(r[:, 2 * width:] - r[:, :-2 * width])
    i = np.argmax(d, axis=1)
    ok = d[np.arange(K), i] >= jump
    return np.where(ok, i + width + 1.0, np.nan)


def segment_rows(R, tj, tag, db, tau, margin=20, errs=True):
    """Linear segments of the half-change times of rho1 / rho2 (R = {1: [profiles], 2: [...]}, one profile per
    seed; a single entry for mean field). A site is used only if it is >= `margin` sites from the steepest-gradient
    shock of the same profile at the time t_h(i) of its half change. Burgers prediction v = 1 - rho_before -
    rho_after (species 2 with the sign reversed), rho_before = profile at the switch (phase 0), rho_after =
    phase K/2 - 1, both averaged over the same sites of the segment."""
    rows = []
    jend = len(tj) // 2 - 1
    for sp in (1, 2):
        r = np.mean(R[sp], axis=0)
        th, ch = half_change_times(r, tj, jend)
        sh = shock_track(r)
        dtj = tj[1] - tj[0]
        near = np.zeros(th.size, bool)
        for i in range(th.size):
            if np.isfinite(th[i]):
                x_sh = sh[min(jend, int(round(th[i] / dtj)))]
                near[i] = np.isfinite(x_sh) and abs((i + 1) - x_sh) < margin
        thm = np.where(near, np.nan, th)
        for a, b in linear_segments(thm):
            i = np.arange(a, b + 1)
            ok = np.isfinite(thm[i])
            if ok.sum() < 5:
                continue
            pf = np.polyfit(thm[i][ok], i[ok] + 1, 1)
            v = pf[0]
            if len(R[sp]) > 1:
                vs = []
                for rr in R[sp]:
                    t2, _ = half_change_times(rr, tj, jend)
                    t2 = np.where(near, np.nan, t2)
                    o2 = np.isfinite(t2[i])
                    vs.append(np.polyfit(t2[i][o2], i[o2] + 1, 1)[0])
                err = float(np.std(vs, ddof=1) / np.sqrt(len(vs)))
            else:
                res = (i[ok] + 1) - np.polyval(pf, thm[i][ok])
                err = float(np.sqrt(np.sum(res ** 2) / (ok.sum() - 2) / np.sum((thm[i][ok] - thm[i][ok].mean()) ** 2)) * abs(v) ** 2)
            pre, post = float(r[0, a:b + 1].mean()), float(r[jend, a:b + 1].mean())
            sgn = 1.0 if sp == 1 else -1.0
            pred = sgn * (1 - pre - post)
            rows.append({"source": tag, "dbeta": db, "tau": tau, "species": sp, "site_lo": a + 1, "site_hi": b + 1,
                         "n_sites": int(ok.sum()), "speed": float(v), "err": err, "rho_before": pre, "rho_after": post,
                         "pred": pred, "ratio": v / pred if abs(pred) > 1e-9 else np.nan,
                         "pred_static": -0.4475 if v < 0 else 0.4069, "t_lo": float(th[a]), "t_hi": float(th[b])})
    return rows


def wave_rows():
    """H4: KMC (SC2 seed mean) and stage-11 mean field, all SC2 points."""
    rows = []
    for tau, db in SC2_POINTS:
        R = {1: [], 2: []}
        for k in range(N_SEEDS_SC):
            o = read_output(os.path.join(DATA, "sc2", f"SC2_db{tname(db)}_tau{tau}_s{k}.csv"))
            r1, e1, r2, e2, tj = phase_profile(o)
            R[1].append(r1)
            R[2].append(r2)
        rows += segment_rows(R, tj, "KMC", db, tau)
        try:
            m1, m2, tm = mf_phase_profiles(tau, db)
            rows += segment_rows({1: [m1], 2: [m2]}, tm, "MF", db, tau)
        except Exception as e:                              # MD1/MD2 file missing: say so, skip
            rows.append({"source": f"MF n/a ({type(e).__name__})", "dbeta": db, "tau": tau, "species": 0, "site_lo": 0, "site_hi": 0,
                         "n_sites": 0, "speed": np.nan, "err": np.nan, "rho_before": np.nan, "rho_after": np.nan, "pred": np.nan,
                         "ratio": np.nan, "pred_static": np.nan, "t_lo": np.nan, "t_hi": np.nan})
    return rows


# =============================================================================
# Step 3: SC3-SC6 (E11, E29, E31, E17)
# =============================================================================

SEED_SC.update({"SC3": 1303500, "SC4": 1304000, "SC5": 1305000, "SC6": 1306000})
DALPHA = {0.1: 1.0, 0.05: 0.6843942110996608}   # A.3 (this stage): 0.05 matched to the MF asymmetry 0.6553; 0.1 unreachable (max 0.725 at 1.0)


def asym_mf(a1, a2, b1, b2):
    """A.3: MF static asymmetry |Q|/N = rho1 - rho2 of the single hd-ld branch of the stage-11 closed form."""
    v = [s for s in mf_module().closed_form(a1, a2, b1, b2) if s["valid"] and s["label"] == "hd-ld"]
    assert len(v) == 1
    return v[0]["rho1"] - v[0]["rho2"]


def calibrate_dalpha():
    """Returns {dbeta: (target, dalpha or nan, achieved)}."""
    from scipy.optimize import brentq
    res = {}
    for db in (0.1, 0.05):
        t = asym_mf(1, 1, B0 - db, B0 + db)
        top = asym_mf(2, 0, B0, B0)
        da = brentq(lambda d: asym_mf(1 + d, 1 - d, B0, B0) - t, 0.05, 1.0, xtol=1e-12) if top >= t else np.nan
        res[db] = (t, da, asym_mf(1 + DALPHA[db], 1 - DALPHA[db], B0, B0))
    return res


def sc3_taus(N=200):
    t = {int(round(x * N)) for x in np.logspace(np.log10(0.1), np.log10(50), 25)}
    t |= {140, 190, 300, 610, 2900}
    return sorted(t)


def alpha_schedule(tau, da, b=B0, a0=1.0):
    h = tau / 2
    return f"{h:g}:{b}:{b}:{a0 + da:.12g}:{a0 - da:.12g},{h:g}:{b}:{b}:{a0 - da:.12g}:{a0 + da:.12g}"


def sc3_runs():
    runs = []
    for db, da in DALPHA.items():
        for k, tau in enumerate(sc3_taus()):
            warm, periods = dr_lengths(200, tau)
            n_seeds = 2
            if 1000 <= tau <= 1600:                   # long-correlation points, as stage 9 (10x periods, 4 seeds)
                periods, n_seeds = 10 * periods, 4
            for j in range(n_seeds):
                seed = SEED_SC["SC3"] + (0 if db == 0.1 else 5000) + 10 * k + j
                runs.append((f"SC3_db{tname(db)}_tau{tau}_s{j}",
                             [200, 1, 1, B0, B0, 1, 0, 0, seed, "--schedule", tau, alpha_schedule(tau, da), "--periods", periods,
                              "--warm-periods", warm, "--blocks", 20, "--phase-bins", 100, "--init", INITS_SC[j]]))
    return runs


def bridge_schedule(tau, r):
    g, red = (1 - r) * tau / 2, r * tau / 2
    p = [f"{g:.12g}:1:1:1:0"]
    if r > 0:
        p.append(f"{red:.12g}:1:1:0:0")
    p.append(f"{g:.12g}:1:1:0:1")
    if r > 0:
        p.append(f"{red:.12g}:1:1:0:0")
    return ",".join(p)


SC4_N = 100


def sc4_taus(N=SC4_N):
    return sorted({int(round(x * N)) for x in np.logspace(np.log10(0.05), np.log10(20), 12)})


def sc4_k(tau):                                        # snapshots per period: spacing tau/K <= 5 time units (min 4)
    return max(4, int(math.ceil(tau / 5.0)))


def sc4_runs():
    """N = 100, delta = 1, 0.1; r = 0, 0.1; 4 seeds; >= 200 periods and >= 2e5 time units (measured), warm 20 periods
    and >= 5e3 time units. Snapshots on the period grid (all periods) for the jam fraction."""
    runs = []
    for d_i, delta in enumerate((1.0, 0.1)):
        for r_i, r in enumerate((0.0, 0.1)):
            for k, tau in enumerate(sc4_taus()):
                periods = max(200, int(math.ceil(2e5 / tau)))
                periods = 20 * int(math.ceil(periods / 20))
                warm = max(20, int(math.ceil(5e3 / tau)))
                K = sc4_k(tau)
                for j in range(4):
                    seed = SEED_SC["SC4"] + 1000 * (2 * d_i + r_i) + 10 * k + j
                    runs.append((f"SC4_d{tname(delta)}_r{tname(r)}_tau{tau}_s{j}",
                                 [SC4_N, 1, 1, 1, 1, delta, 0, 0, seed, "--schedule", tau, bridge_schedule(tau, r), "--periods", periods,
                                  "--warm-periods", warm, "--blocks", 20, "--init", "empty", "--snapshots", K, periods]))
    return runs


SC4X_TAU_OVER_N = (30, 50, 75, 100, 150, 200)                   # stage-13 addendum (H6): delta = 0.1 only, r = 0, 0.1; tau/N beyond the SC4 grid


def sc4x_runs():
    """Addendum to SC4: same runs as sc4_runs (N = 100, delta = 0.1, 4 seeds, snapshots on the period grid) for tau/N = 30..200.
    Same lengths rule as SC4 (>= 200 periods, >= 2e5 time units); timed: 1.2 s for 40 periods at tau = 1e4.
    Seeds from a separate block (SC4 + 500000 + ...), existing SC4 seeds untouched. Data in data/sc4x."""
    runs = []
    for r_i, r in enumerate((0.0, 0.1)):
        for k, x in enumerate(SC4X_TAU_OVER_N):
            tau = int(x * SC4_N)
            periods = 20 * int(math.ceil(max(200, math.ceil(2e5 / tau)) / 20))
            warm = max(20, int(math.ceil(5e3 / tau)))
            K = sc4_k(tau)
            for j in range(4):
                seed = SEED_SC["SC4"] + 500000 + 1000 * r_i + 10 * k + j
                runs.append((f"SC4_d0.1_r{tname(r)}_tau{tau}_s{j}",
                             [SC4_N, 1, 1, 1, 1, 0.1, 0, 0, seed, "--schedule", tau, bridge_schedule(tau, r), "--periods", periods,
                              "--warm-periods", warm, "--blocks", 20, "--init", "empty", "--snapshots", K, periods]))
    return runs


SC5_A0, SC5_EPS = 0.2, 0.5


def sc5_taus(N=200):
    return sorted({int(round(x * N)) for x in np.logspace(np.log10(0.05), np.log10(20), 12)})


def sc5_runs():
    runs = []
    for k, tau in enumerate(sc5_taus()):
        warm, periods = dr_lengths(200, tau)
        h = tau / 2
        sch = f"{h:g}:1:1:{SC5_A0 * (1 + SC5_EPS):.12g}:0,{h:g}:1:1:{SC5_A0 * (1 - SC5_EPS):.12g}:0"
        for j in range(4):
            runs.append((f"SC5_tau{tau}_s{j}", [200, 1, 1, 1, 1, 1, 0, 0, SEED_SC["SC5"] + 10 * k + j, "--schedule", tau, sch,
                                               "--periods", periods, "--warm-periods", warm, "--blocks", 20, "--phase-bins", 100,
                                               "--phase-profile", "--init", INITS_SC[j]]))
    return runs


def sc6_runs():
    runs = []
    for tag, N, b, T in (("b0.275_N200", 200, 0.275, 2e6), ("b0.275_N50", 50, 0.275, 2e6),
                         ("b0.265_N200", 200, 0.265, 2e6), ("b0.285_N200", 200, 0.285, 2e6)):
        for j in range(8):
            runs.append((f"SC6_{tag}_s{j}", [N, 1, 1, b, b, 1, 1e5, T, SEED_SC["SC6"] + 100 * len(runs) // 8 + j, "--flux",
                                            "--init", INITS_SC[j % 4], "--blocks", 20]))
    return runs


# =============================================================================
# H5: E11 analysis (stage-9 functions in place; rise_onset copied)
# =============================================================================

_DRV = {}


def drv_module():
    """Stage-9 driven.py imported by relative path (read only: pool, extremum, LETTERS, phase_summary)."""
    if "m" not in _DRV:
        path = os.path.join(HERE, "..", "9) Two Species Large N Driven", "driven.py")
        spec = importlib.util.spec_from_file_location("driven_s9", path)
        m = importlib.util.module_from_spec(spec)
        sys.modules["driven_s9"] = m
        spec.loader.exec_module(m)
        _DRV["m"] = m
    return _DRV["m"]


# BEGIN COPY from "9) Two Species Large N Driven/test_driven.py" v1.0, function rise_onset; do not edit here
def rise_onset(x, y, lo=0.002, hi=0.01):
    """Zero crossing of a least-squares line through the initial rise: the points from the first
    with y >= lo up to the last before y first exceeds hi. Returns (tau/N at y = 0, error, n)."""
    order = np.argsort(x)
    x, y = np.asarray(x)[order], np.asarray(y)[order]
    i0 = int(np.argmax(y >= lo))
    i1 = int(np.argmax(y > hi)) if np.any(y > hi) else len(y)
    sel = slice(i0, i1)
    xs, ys = x[sel], y[sel]
    if len(xs) < 2:
        return (np.nan, np.nan, len(xs))
    c, cov = np.polyfit(xs, ys, 1, cov=len(xs) > 3)
    x0 = -c[1] / c[0]
    if len(xs) > 3:
        g = np.array([c[1] / c[0] ** 2, -1 / c[0]])
        e = float(np.sqrt(g @ cov @ g))
    else:
        e = np.nan
    return (float(x0), e, len(xs))
# END COPY


def sc3_row(outs):
    """Pooled spread and one-lobe area of one tau point: the stage-9 point_row recipe (driven.point_row) on the files
    `outs` (read_output dicts) without its header lookups; returns the same quantities as TD4/TD8."""
    d = drv_module()
    s = [d.phase_summary(o) for o in outs]
    sp, sp_b, sp_s = d.pool([x["spread"] for x in s], [x["spread_err"] for x in s])
    ok = [x for x in s if x["crossings"] == 2 and np.isfinite(x["A1_err"]) and np.isfinite(x["A2_err"])]
    a = [0.5 * (abs(x["A1"]) + abs(x["A2"])) for x in ok]
    ae = [0.5 * math.hypot(x["A1_err"], x["A2_err"]) for x in ok]
    A, A_b, A_s = d.pool(a, ae) if ok else (np.nan, np.nan, np.nan)
    return {"seeds": len(outs), "spread": float(sp), "spread_err_b": float(sp_b), "spread_err_s": float(sp_s),
            "A": float(A), "A_err_b": float(A_b), "A_err_s": float(A_s), "crossings": [int(x["crossings"]) for x in s]}


def sc3_table(db):
    """Rows of the alpha drive (SC3) of one amplitude: tau, tau/N, spread, A, errors."""
    rows = []
    for tau in sc3_taus():
        files = sorted(glob.glob(os.path.join(DATA, "sc3", f"SC3_db{tname(db)}_tau{tau}_s*.csv")))
        if not files:
            continue
        r = sc3_row([read_output(f) for f in files])
        r.update(tau=tau, tau_over_N=tau / 200.0)
        r["err"] = max(r["spread_err_b"], r["spread_err_s"] if np.isfinite(r["spread_err_s"]) else 0.0)
        r["A_err"] = max(r["A_err_b"], r["A_err_s"] if np.isfinite(r["A_err_s"]) else 0.0)
        rows.append(r)
    return rows


def td_rows(path):
    """Stage-9 product CSV (TD4 / TD8) -> list of dicts (floats), header comments skipped."""
    rows = []
    with open(path) as f:
        cols = None
        for line in f:
            if line.startswith("#"):
                continue
            v = line.strip().split(",")
            if cols is None:
                cols = v
            else:
                rows.append({c: float(x) for c, x in zip(cols, v)})
    return rows


def beta_rows(db):
    """TD4 (db = 0.1) or the db rows of TD8 (0.05, 0.1): dicts tau, spread, err, A/N^2 ..."""
    base = os.path.join(HERE, "..", "9) Two Species Large N Driven", "data")
    if db == 0.1:
        rows = td_rows(os.path.join(base, "TD4_spread_N200_db0.1.csv"))
    else:
        rows = [r for r in td_rows(os.path.join(base, "TD8_area_N200.csv")) if abs(r["dbeta"] - db) < 1e-9]
    for r in rows:
        r["err"] = max(r["spread_err_blocks"], r["spread_err_seeds"] if np.isfinite(r["spread_err_seeds"]) else 0.0)
    return rows


LETTER_RULES = {"A": ("min", 140, 40.0), "B": ("max", 190, 40.0), "C": ("min", 300, 80.0), "D": ("max", 610, 150.0)}


def letters_of(tau, y, e):
    """Stage-9 letter rule (fig_driven.letter_table): extremum via 5-point parabola near the [YY] position."""
    d = drv_module()
    out = {}
    tau, y, e = (np.asarray(v, float) for v in (tau, y, e))
    for k, (kind, near, win) in LETTER_RULES.items():
        sel = np.where(np.abs(tau - near) <= win)[0]
        if len(sel) < 1 or len(tau) < 5:
            out[k] = (np.nan,) * 5
            continue
        out[k] = d.extremum(tau, y, e, near, kind, win)
    return out


def onsets(x, a):
    """D29 rules (i) first tau/N with A/N^2 > 0.01 (one lobe), (ii) rise_onset line zero; x = tau/N, a = A/N^2."""
    x, a = np.asarray(x), np.asarray(a)
    good = np.isfinite(a)
    x, a = x[good], a[good]
    order = np.argsort(x)
    x, a = x[order], a[order]
    k1 = int(np.argmax(a > 0.01)) if np.any(a > 0.01) else None
    try:
        ro = rise_onset(x, a)
    except (IndexError, ValueError):                 # stage-9 rise_onset unpacks polyfit(cov=False) wrongly for <= 3 points
        ro = (np.nan, np.nan, 0)
    return (float(x[k1]) if k1 is not None else np.nan), ro


# =============================================================================
# H6: E29 bridge (throughput, jam fraction from snapshots)
# =============================================================================

JAM_THRESH = (0.5, 1.0, 2.0)       # expected exits in the last N time units below which the bridge counts as jammed (documented choice)


def jam_fractions(o, N=SC4_N, thresholds=JAM_THRESH):
    """Jam fraction of one run from the snapshots (a contiguous grid of spacing dt = tau/K over all measured periods).
    Instantaneous exit rate e = beta1 [site N holds species 1] + beta2 [site 1 holds species 2] (beta = 1); the
    expected number of exits in the window of the last N time units W = sum e dt. The bridge is 'jammed' at a snapshot
    if W < threshold (the state with essentially no exit in the last N time units); windows start after the first N time
    units. Returns {threshold: fraction}."""
    t, n1, n2, cf = snapshots(o)
    arr = np.frombuffer("".join(cf).encode(), dtype=np.uint8).reshape(len(cf), -1) - ord("0")
    e = (arr[:, -1] == 1).astype(float) + (arr[:, 0] == 2).astype(float)
    dt = float(t[1] - t[0])
    nw = int(round(N / dt))
    cs = np.concatenate([[0.0], np.cumsum(e)]) * dt
    W = cs[nw:] - cs[:-nw]
    return {th: float(np.mean(W < th)) for th in thresholds}


def sc4_point(delta, r, tau, sub="sc4"):
    """Pooled over 4 seeds: throughput J = (J1 + J2)/2 (exits, [current]) and the jam fractions; error = sem over seeds
    and the combined block errors (the larger)."""
    Js, Je, jams = [], [], []
    for j in range(4):
        o = read_output(os.path.join(DATA, sub, f"SC4_d{tname(delta)}_r{tname(r)}_tau{tau}_s{j}.csv"))
        cur = {row[0]: (float(row[1]), float(row[2])) for row in o["current"][1]}
        Js.append(0.5 * (cur["J1_exit"][0] + cur["J2_exit"][0]))
        Je.append(0.5 * math.hypot(cur["J1_exit"][1], cur["J2_exit"][1]))
        jams.append(jam_fractions(o))
    d = drv_module()
    J, Jb, Js_ = d.pool(Js, Je)
    row = {"delta": delta, "r": r, "tau": tau, "tau_over_N": tau / SC4_N, "J": float(J), "J_err": float(max(Jb, Js_))}
    for th in JAM_THRESH:
        v = [x[th] for x in jams]
        row[f"jam{th:g}"] = float(np.mean(v))
        row[f"jam{th:g}_err"] = float(np.std(v, ddof=1) / math.sqrt(len(v)))
    return row


def sc4_table():
    """SC4 rows; for delta = 0.1 the addendum rows (data/sc4x, tau/N = 30..200) are appended when present."""
    rows = []
    for delta in (1.0, 0.1):
        for r in (0.0, 0.1):
            rows += [sc4_point(delta, r, tau) for tau in sc4_taus()]
            if delta == 0.1 and os.path.isdir(os.path.join(DATA, "sc4x")):
                rows += [sc4_point(delta, r, int(x * SC4_N), "sc4x") for x in SC4X_TAU_OVER_N]
    return rows


def optimum(x, y, e, kind="max", n_boot=2000, seed=12345):
    """Optimum of y(x) (x on a log grid): grid extremum, then the vertex of a parabola in ln x through it and its
    neighbours (3 points; edge -> grid value); error by parametric bootstrap with robust spread."""
    x, y, e = map(np.asarray, (x, y, e))
    k = int(np.argmax(y) if kind == "max" else np.argmin(y))
    if k == 0 or k == len(x) - 1:
        return float(x[k]), np.nan, float(y[k]), float(e[k]), True
    idx = [k - 1, k, k + 1]
    lx = np.log(x[idx])

    def vertex(yy):
        c = np.polyfit(lx - lx[1], yy, 2)
        if c[0] == 0:
            return np.nan, np.nan
        v = -c[1] / (2 * c[0])
        return float(np.exp(lx[1] + v)), float(np.polyval(c, v))

    x0, y0 = vertex(y[idx])
    rng = np.random.default_rng(seed)
    bs = np.array([vertex(y[idx] + e[idx] * rng.standard_normal(3)) for _ in range(n_boot)])
    bs = bs[np.isfinite(bs).all(1)]
    hw = lambda v: float(0.5 * (np.percentile(v, 84) - np.percentile(v, 16)))
    return x0, hw(bs[:, 0]), y0, hw(bs[:, 1]), False


# =============================================================================
# H7: E31 pulsed initiation (amplitude and lag of J_out)
# =============================================================================

def harmonic_fit(t, y, tau):
    """y(t) = y0 + a sin(wt) + b cos(wt) (w = 2 pi/tau): returns y0, amplitude, lag phi (J ~ sin(wt - phi), 0 <= phi < 2 pi)."""
    w = 2 * math.pi / tau
    A = np.vstack([np.ones_like(t), np.sin(w * t), np.cos(w * t)]).T
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    amp = math.hypot(c[1], c[2])
    phi = math.atan2(-c[2], c[1]) % (2 * math.pi)
    return float(c[0]), amp, phi


def sc5_point(tau):
    """J_out(t_j) = beta1 rho1(N, t_j) per seed (beta1 = 1); one-harmonic fit per seed; mean and sem over 4 seeds.
    Input: alpha(t) = a0 (1 + eps s(t)), its fundamental (4/pi) a0 eps sin(wt)."""
    pars = []
    prof = []
    for j in range(4):
        o = read_output(os.path.join(DATA, "sc5", f"SC5_tau{tau}_s{j}.csv"))
        r1, e1, r2, e2, tj = phase_profile(o)
        J = r1[:, -1]
        prof.append(J)
        pars.append(harmonic_fit(tj, J, tau))
    P = np.array(pars)
    n = len(P)
    # phase: unwrap around the circular mean before the sem
    phi = P[:, 2]
    ref = math.atan2(np.sin(phi).mean(), np.cos(phi).mean())
    dphi = (phi - ref + math.pi) % (2 * math.pi) - math.pi
    qs = (1 - 2 * SC5_A0) * SC5_A0 * SC5_EPS * 4 / math.pi        # quasi-static amplitude of J (dJ/dalpha = 1 - 2 alpha)
    prof = np.array(prof)
    return {"tau": tau, "tau_over_N": tau / 200, "J0": float(P[:, 0].mean()), "J0_err": float(P[:, 0].std(ddof=1) / math.sqrt(n)),
            "amp": float(P[:, 1].mean()), "amp_err": float(P[:, 1].std(ddof=1) / math.sqrt(n)),
            "gain": float(P[:, 1].mean() / qs), "gain_err": float(P[:, 1].std(ddof=1) / math.sqrt(n) / qs),
            "phase": float((ref + dphi.mean()) % (2 * math.pi)), "phase_err": float(dphi.std(ddof=1) / math.sqrt(n)),
            "lag_time": float(((ref + dphi.mean()) % (2 * math.pi)) / (2 * math.pi) * tau), "profile": prof.mean(axis=0),
            "profile_err": prof.std(axis=0, ddof=1) / math.sqrt(n)}


def sc5_table():
    return [sc5_point(t) for t in sc5_taus()]


# =============================================================================
# H8: E17 probability-flux loops
# =============================================================================

def flux_fields(fl, N, T):
    """Net currents K1[n1, n2] (n1 -> n1 + 1) = [in1(n1, n2) - out1(n1 + 1, n2)]/T, K2[n1, n2] (n2 -> n2 + 1) likewise,
    time fraction p, and the plaquette curl omega[n1, n2] (counter-clockwise around the square with lower-left corner
    (n1, n2)): K1(n1, n2) + K2(n1 + 1, n2) - K1(n1, n2 + 1) - K2(n1, n2). Arrays (N + 2) x (N + 2), zero outside."""
    S = N + 2
    in1, out1, in2, out2, tm = (np.zeros((S, S)) for _ in range(5))
    for (a, b), v in fl.items():
        tm[a, b], in1[a, b], out1[a, b], in2[a, b], out2[a, b] = v
    K1 = np.zeros((S, S))
    K2 = np.zeros((S, S))
    K1[:-1, :] = in1[:-1, :] - out1[1:, :]
    K2[:, :-1] = in2[:, :-1] - out2[:, 1:]
    K1 /= T
    K2 /= T
    om = np.zeros((S, S))
    om[:-1, :-1] = K1[:-1, :-1] + K2[1:, :-1] - K1[:-1, 1:] - K2[:-1, :-1]
    return K1, K2, tm / T, om


def flux_runs(tag):
    return [read_output(os.path.join(DATA, "sc6", f"SC6_{tag}_s{j}.csv")) for j in range(8)]


def flux_summary(tag, N, dcut_frac=0.2):
    """Per seed: curl sums over leg 1 (d = n1 - n2 >= dcut), leg 2 (d <= -dcut) and the corner (|d| < dcut) on the plaquettes
    whose four corners are reachable states; the CP test R = sum (om + om^T)^2 / sum (om^2 + (om^T)^2); the divergence
    check. Returns per-seed arrays and the mean omega field."""
    outs = flux_runs(tag)
    dcut = dcut_frac * N
    n = np.arange(N + 2)
    d = n[:, None] - n[None, :]
    valid = (n[:, None] + n[None, :]) <= N - 1                  # plaquette corner (n1+1, n2+1) needs n1 + n2 + 2 <= N: use <= N-2? edges beyond are zero
    res = {"leg1": [], "leg2": [], "corner": [], "R": [], "total": [], "pos_leg1": [], "neg_leg1": []}
    oms, ps = [], []
    for o in outs:
        T = float(o["header"]["T"])
        K1, K2, p, om = flux_fields(flux(o), N, T)
        oms.append(om)
        ps.append(p)
        res["leg1"].append(om[d >= dcut].sum())
        res["leg2"].append(om[d <= -dcut].sum())
        res["corner"].append(om[np.abs(d) < dcut].sum())
        res["total"].append(om.sum())
        omt = om.T
        res["R"].append(float(((om + omt) ** 2).sum() / ((om ** 2 + omt ** 2).sum())))
        res["pos_leg1"].append(om[d >= dcut][om[d >= dcut] > 0].sum())
        res["neg_leg1"].append(om[d >= dcut][om[d >= dcut] < 0].sum())
    res = {k: np.array(v) for k, v in res.items()}
    res["om_mean"] = np.mean(oms, axis=0)
    res["p_mean"] = np.mean(ps, axis=0)
    res["seeds"] = len(outs)
    return res
