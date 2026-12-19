"""physext.py - stage 20: physics extensions (PHYSEXT_2SPECIES.md). Library + command line.

P1 period doubling of the G-even observable n_tot (per-period Fourier analysis of existing stage-16 series and of BF)
P2 static bias field h: response chi_h, fluctuation N var Q_dyn, ratio X (KMC family BF)
P4 triangle-ramp lag h_sw(r) and loop area (KMC family RP; mean field on the same staircase and on the continuous ramp);
   P4c exponents of A ~ omega^a dbeta^b on stage-15 SP1/SP3 areas
P5 kinetic uncertainty relation margin F a / J (stage-17 Fano data + run-file event counts; exact from scgf_exact.py)
P3 is in scgf_exact.py.

Reuses read-only by relative path: 13) cround.py (exe path, readers), 16) protB.py (per-period blocks, Q_dyn moments,
jackknife), 11) meanfield.py (rhs, Jacobian, Newton, states). KMC: folder-6 tasep2.exe v1.2, unchanged, NORMAL priority.
Usage: py -3.12 physext.py time_bf | bf | time_rp | rp | mf | analyse [workers]
Every worker sets OMP_NUM_THREADS=1 (also MKL, OPENBLAS) before importing NumPy.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import csv
import glob
import importlib.util
import math
import pickle
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.dont_write_bytecode = True
VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
ROOT = os.path.join(HERE, "..")
S15 = os.path.join(ROOT, "15) Two Species Drive Amplitude", "data")
S16 = os.path.join(ROOT, "16) Two Species Drive Protocols B", "data")
S17 = os.path.join(ROOT, "17) Two Species Existing Data", "data")


def _load(name, rel):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


pB = _load("protB_s16", "16) Two Species Drive Protocols B/protB.py")
cr = sys.modules["cround_s13"]                        # loaded by protB

B0, DB = 0.275, 0.1                                    # mean exit rate, drive amplitude
WORKERS = 14                                           # Batur: <= 14 pool workers, normal priority


# ================================================================================================ runs (B.2, B.4)
_C_SHA = None


def c_sha():
    """SHA-256 of the committed tasep2.c v1.2 (git HEAD), the source of the folder-6 tasep2.exe that runs here.
    The folder-6 working copy of tasep2.c was changed to v1.3 by the stage-21 session (18 Dec, uncommitted) while
    tasep2.exe stayed the v1.2 build (exe_sha256 in the build line)."""
    global _C_SHA
    if _C_SHA is None:
        src = subprocess.run(["git", "-C", ROOT, "show", "HEAD:6) Two-Species BKL Monte Carlo/tasep2.c"],
                             capture_output=True, check=True).stdout
        import hashlib
        _C_SHA = hashlib.sha256(src).hexdigest() + " (git HEAD, v1.2)"
    return _C_SHA


def run_file(args, path, attempts=3):
    """Run tasep2 (folder 6, v1.2) at NORMAL priority; file = 4 header lines (driver, C SHA, run_args, build) + output.
    A failed launch (non-zero exit, e.g. a transient file lock) is retried; stderr goes to data/run_errors.txt."""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    flags = subprocess.NORMAL_PRIORITY_CLASS if os.name == "nt" else 0
    for k in range(attempts):
        pr = subprocess.run([cr.EXE] + [str(a) for a in args] + ["--out", tmp], creationflags=flags,
                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if pr.returncode == 0:
            break
        with open(os.path.join(DATA, "run_errors.txt"), "a") as f:
            f.write(f"{time.strftime('%H:%M:%S')} {os.path.basename(path)} attempt {k + 1}: exit {pr.returncode}: "
                    f"{pr.stderr.strip()}\n")
        time.sleep(5)
    else:
        raise RuntimeError(f"tasep2 failed {attempts} times: {path}")
    with open(tmp) as f:
        body = f.read()
    head = (f"# driver = physext.py {VERSION}\n# tasep2_c_sha256 = {c_sha()}\n"
            f"{cr.run_args_text(args)}\n{cr.build_line(cr.EXE)}\n")
    with open(path, "w", newline="\n") as f:
        f.write(head + body)
    os.remove(tmp)
    return path


def is_current(path, args):
    if not os.path.exists(path):
        return False
    with open(path) as f:
        return any(f.readline().rstrip("\n") == cr.run_args_text(args) for _ in range(5))


def execute(runs, workers=WORKERS):
    """runs: list of (path, args), longest first; runs what is missing or stale. Returns the number started."""
    todo = [(p, a) for p, a in runs if not is_current(p, a)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda pa: run_file(pa[1], pa[0]), todo))
    return len(todo)


def schedule_text(pieces):
    """'d:b1:b2,...' in round-trip precision (as stage-9 driven.schedule_text)."""
    return ",".join(":".join(repr(float(x)) for x in p) for p in pieces)


# ---- family BF: square wave plus static bias h (spec B.2)
BF_N = (50, 100, 200, 400)
BF_X = (0.5, 1.2, 2.9, 5.2, 7.0, 9.3, 12.5, 16.7)       # = the [PB] Q1 tau/N values (spec values 1.21 ... 17.1 rounded
BF_H = (0.0, 0.0025, 0.005)                             #   onto Q1 so that N = 100, h = 0 compares at equal tau: U10)
BF_INITS = ("empty", "all1", "all2")
BF_SEED = 2000000
BF_SERIES_CAP = 100000


def bf_pieces(tau, h, db=DB):
    """beta1 = b0 - db s + h, beta2 = b0 + db s - h, s = +1 in the first half (h > 0 disfavours species 1)."""
    return [(tau / 2, B0 - db + h, B0 + db - h), (tau / 2, B0 + db + h, B0 - db - h)]


def bf_lengths(N, tau):
    """T = max(2000 tau, 2 x 2e6 N/200); warm >= 20 periods and >= 5e4 N/200 (spec B.2). Returns (warm, periods)."""
    warm = max(20, math.ceil(5e4 * N / 200 / tau - 1e-9))
    per = max(2000, math.ceil(2 * 2e6 * N / 200 / tau - 1e-9))
    return warm, per


def bf_tau(N, x):
    return round(x * N, 6)


MEM_CAP = 0.8e9                                         # bytes per tasep2 process for the per-block arrays


def bf_layout(N, tau):
    """(warm, periods, blocks, per-period series?) under the memory cap. tasep2 keeps per block the (n1, n2)
    histogram (G = (N+1)(N+2)/2 cells) and both profiles: 8 (G + 2N) bytes per block, i.e. 0.65 MB per block at
    N = 400, so one block per period (spec B.2) needs 26 GB at N = 400, tau/N = 0.5. Rule (resource change, documented
    in spec G): blocks = periods where 8 (G + 2N) periods <= MEM_CAP; otherwise k periods per block (periods rounded
    up to a multiple of k) and the h = 0 runs also write 20 samples per period, from which Q_dyn per period is the
    Riemann mean (protB.riemann_Q)."""
    warm, per = bf_lengths(N, tau)
    G = (N + 1) * (N + 2) // 2
    bmax = int(MEM_CAP // (8 * (G + 2 * N)))
    if per <= bmax:
        return warm, per, per, False
    k = math.ceil(per / bmax)
    per = k * math.ceil(per / k)
    return warm, per, per // k, True


def bf_args(N, tau, h, k):
    warm, per, B, riemann = bf_layout(N, tau)
    seed = BF_SEED + 1000 * BF_N.index(N) + 100 * BF_X.index(round(tau / N, 6)) + 10 * BF_H.index(h) + k
    a = [N, 1, 1, 0, 0, 1, 0, 0, seed, "--schedule", tau, schedule_text(bf_pieces(tau, h)),
         "--warm-periods", warm, "--periods", per, "--blocks", B, "--init", BF_INITS[k], "--phase-bins", 2]
    if h == 0.0 and riemann:                            # per-period Q_dyn from 20 samples per period (all seeds)
        a += ["--series", 20 * per]
    elif h == 0.0 and k == 1:                           # series only for h = 0, seed index 1 (P1), capped (spec B.2)
        a += ["--series", min(20 * per, BF_SERIES_CAP)]
    return a


def bf_path(N, tau, h, k):
    return os.path.join(DATA, "bf", f"BF_N{N}_x{tau / N:g}_h{h:g}_s{k}.csv")


def bf_runs():
    runs = [(bf_path(N, bf_tau(N, x), h, k), bf_args(N, bf_tau(N, x), h, k))
            for N in BF_N for x in BF_X for h in BF_H for k in range(3)]
    return sorted(runs, key=lambda r: -bf_cost(r[1]))


def bf_cost(args):
    N, warm, per, tau = args[0], args[args.index("--warm-periods") + 1], args[args.index("--periods") + 1], args[10]
    return N * N * (warm + per) * tau


# ---- family RP: triangle staircase (spec B.4)
RP_M = 200
RP_X = tuple(float(x) for x in np.geomspace(3.0, 300.0, 10))
RP_SEEDS = {100: 3, 200: 3, 400: 2}
RP_INITS = ("empty", "all1", "all2")
RP_SEED = 2100000


def tri(u):
    """Triangle wave of period 1: 0 at u = 0 rising to 1 at 1/4, -1 at 3/4."""
    u = np.mod(u, 1.0)
    return np.where(u < 0.25, 4 * u, np.where(u < 0.75, 2 - 4 * u, 4 * u - 4))


def rp_g(M=RP_M, db=DB):
    """Drive value g_i of piece i (midpoint of the triangle); beta1 = b0 - g, beta2 = b0 + g (g > 0 favours species 1)."""
    return db * tri((np.arange(M) + 0.5) / M)


def rp_pieces(tau, M=RP_M):
    d = tau / M
    return [(d, B0 - g, B0 + g) for g in rp_g(M)]


def rp_tau(N, x):
    return float(round(x * N))


def rp_args(N, tau, k):
    seed = RP_SEED + 1000 * N // 100 + 10 * [round(rp_tau(N, x)) for x in RP_X].index(round(tau)) + k
    return [N, 1, 1, 0, 0, 1, 0, 0, seed, "--schedule", tau, schedule_text(rp_pieces(tau)),
            "--warm-periods", 10, "--periods", 200, "--blocks", 200, "--series", RP_M * 200,
            "--init", RP_INITS[k], "--phase-bins", 2]


def rp_path(N, tau, k):
    return os.path.join(DATA, "rp", f"RP_N{N}_tau{tau:g}_s{k}.csv")


def rp_runs():
    runs = [(rp_path(N, rp_tau(N, x), k), rp_args(N, rp_tau(N, x), k))
            for N in RP_SEEDS for x in RP_X for k in range(RP_SEEDS[N])]
    return sorted(runs, key=lambda r: -(r[1][0] ** 2 * r[1][10]))


# ================================================================================================ readers
def read(path):
    return cr.read_output(path)


def hnum(out, key):
    return float(out["header"][key].split()[0])


def stats_value(out, key):
    for row in out["stats"][1]:
        if row[0] == key:
            return float(row[1])
    raise KeyError(key)


def body_after_header(path):
    """Output sections from '# [current]' on, without the CPU-time lines (U5 identity)."""
    with open(path) as f:
        lines = f.read().split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("# [current]"))
    return [l for l in lines[i:] if not l.startswith(("cpu_seconds", "events_per_cpu_second"))]


# ================================================================================================ P1 (A.1)
def period_fourier(t, n1, n2, tau, t_warm, K=20, Nn=None):
    """Per-period DFT of n_tot (and of m) from series sampled at t_warm + i tau/K (U9 checks alignment).
    Returns c[k, j] = (1/K) sum_i n_tot(t_k + i tau/K) e^{-2 pi i j i/K}, j = 0..K/2, and per-period mean of m."""
    dt = tau / K
    i0 = np.rint((t - t_warm) / dt).astype(np.int64)
    if np.max(np.abs((t - t_warm) - i0 * dt)) > 1e-6 * tau:
        raise ValueError("series not aligned with t_warm + k tau/K")
    P = len(t) // K
    nt = (n1 + n2)[: P * K].reshape(P, K)
    c = np.fft.rfft(nt, axis=1) / K
    m = ((n1 - n2)[: P * K].reshape(P, K)).mean(1) / (Nn or 1)
    return c, m


def theta_star(c1, q):
    """Phase that maximises |corr(Re(c1 e^{-i theta}), q)|: direction of the OLS coefficients of q on (Re, Im)."""
    X = np.column_stack([c1.real - c1.real.mean(), c1.imag - c1.imag.mean()])
    b = np.linalg.lstsq(X, q - q.mean(), rcond=None)[0]
    return math.atan2(b[1], b[0])


def sign_lifetime(a_list, lmax=None):
    """C(l) = <sgn a_k sgn a_k+l> pooled over seeds; lifetime = lag where C falls to C(1)/e (e-folding of the slow
    part after the white-noise drop at l = 1), linear interpolation; lower bound flag if never reached."""
    sg = [np.sign(a) for a in a_list]
    P = min(len(s) for s in sg)
    lmax = lmax or max(2, P // 4)
    C = np.array([np.mean(np.concatenate([s[:-l] * s[l:] for s in sg])) for l in range(1, lmax)])
    target = C[0] / math.e
    below = np.nonzero(C < target)[0]
    if C[0] <= 0.05:
        return float("nan"), C, False
    if below.size == 0:
        return float(lmax), C, True
    j = below[0]
    if j == 0:
        return 1.0, C, False
    l0, l1 = j, j + 1                                    # lags of C[j-1], C[j]
    y0, y1 = C[j - 1], C[j]
    return float(l0 + (y0 - target) / (y0 - y1) * (l1 - l0)), C, False


def p1_point(paths, Nn, tau, K=20):
    """P1 quantities at one point from runs with --blocks periods and --series K per period."""
    c_all, q_all, cs = [], [], []
    for p in paths:
        o = read(p)
        t, n1, n2 = pB.series(o)
        c, m = period_fourier(t, n1, n2, tau, hnum(o, "t_warm"), K, Nn)
        q = pB.per_period(o, Nn)["Q"]
        q = q[: len(c)] if len(q) >= len(c) else m        # multi-period blocks (BF memory cap): Riemann m per period
        c_all.append(c)
        q_all.append(q)
    r = p1_stats(c_all, q_all)
    r.update({"N": Nn, "tau": tau, "tau_over_N": tau / Nn})
    return r


def p1_stats(c_all, q_all):
    """P1 statistics from per-period harmonics c_all[seed][k, j] and Q_dyn q_all[seed][k]."""
    C = np.concatenate(c_all)
    Q = np.concatenate(q_all)
    th = theta_star(C[:, 1], Q)
    a = [np.real(c[:, 1] * np.exp(-1j * th)) for c in c_all]
    corr = float(np.corrcoef(np.concatenate(a), Q)[0, 1])
    pw = np.mean(np.abs(C) ** 2, axis=0)
    floor = float(np.mean(pw[7:10]))
    R = (pw[1] - floor) / (pw[2] - floor) if pw[2] - floor > 0 else float("inf")
    # errors: jackknife over seed x 10 block groups (whole periods)
    groups = [(cc[g], qq[g]) for cc, qq in zip(c_all, q_all) for g in np.array_split(np.arange(len(cc)), 10)]
    jR, jc, jt = [], [], []
    for i in range(len(groups)):
        Cs = np.concatenate([g[0] for k, g in enumerate(groups) if k != i])
        Qs = np.concatenate([g[1] for k, g in enumerate(groups) if k != i])
        pws = np.mean(np.abs(Cs) ** 2, axis=0)
        fl = np.mean(pws[7:10])
        jR.append((pws[1] - fl) / (pws[2] - fl) if pws[2] - fl > 0 else np.nan)
        ths = theta_star(Cs[:, 1], Qs)
        jt.append((ths - th + math.pi / 2) % math.pi - math.pi / 2)          # theta* is defined modulo pi
        jc.append(np.corrcoef(np.real(Cs[:, 1] * np.exp(-1j * ths)), Qs)[0, 1])
    G = len(groups)
    jk = lambda v: float(math.sqrt((G - 1) / G * np.nansum((np.array(v) - np.nanmean(v)) ** 2)))
    c1m, c1e = pB._jk_mean([c[:, 1].real for c in c_all])
    c1mi, c1ei = pB._jk_mean([c[:, 1].imag for c in c_all])
    ell, Cl, lower = sign_lifetime(a)
    return {"periods": len(Q), "theta": th, "theta_err": jk(jt), "corr": corr,
            "corr_err": jk(jc), "R": R, "R_err": jk(jR), "pw1": pw[1], "pw2": pw[2], "floor": floor,
            "c1_re": c1m, "c1_re_err": c1e, "c1_im": c1mi, "c1_im_err": c1ei, "ell": ell, "ell_lower_bound": lower,
            "C1_sign": float(Cl[0])}


def p1_existing_jobs():
    """[PB] Q1 (N = 100, both dbeta), Q2 (dbeta 0.05, N 50/200), IP1 (control): files with 20 samples per period."""
    jobs = []
    for fam, sub in (("Q1", "q1"), ("Q2", "q2"), ("IP1", "ip1")):
        for p in sorted(glob.glob(os.path.join(S16, sub, f"{fam}_*_s0.csv"))):
            stem = os.path.basename(p)[:-7]
            paths = [os.path.join(S16, sub, f"{stem}_s{k}.csv") for k in range(3)]
            with open(p) as f:
                hdr = [f.readline() for _ in range(3)][2]
            per = int(hdr.split("--periods ")[1].split()[0])
            K = int(hdr.split("--series ")[1].split()[0])
            if K != 20 * per:
                continue
            Nn = int(stem.split("_N")[1].split("_")[0])
            tau = float(stem.split("_tau")[1])
            db = float(stem.split("_db")[1].split("_")[0]) if fam != "IP1" else float(stem.split("_ip")[1].split("_")[0])
            jobs.append((fam, db, Nn, tau, paths))
    return jobs


def _p1_job(job):
    fam, db, Nn, tau, paths = job
    r = p1_point(paths, Nn, tau)
    r.update({"fam": fam, "dbeta": db})
    return r


def p1_bf_jobs():
    """BF h = 0, seed index 1 series where 20 samples per period survive the cap."""
    jobs = []
    for N in BF_N:
        for x in BF_X:
            tau = bf_tau(N, x)
            _, per = bf_lengths(N, tau)
            if 20 * per <= BF_SERIES_CAP and os.path.exists(bf_path(N, tau, 0.0, 1)):
                jobs.append(("BF", DB, N, tau, [bf_path(N, tau, 0.0, 1)]))
    return jobs


# ================================================================================================ P2 (A.2)
def bf_q(N, tau, h, k):
    """Per-period Q_dyn of one BF run: exact block means where blocks = periods; else (h = 0) the Riemann mean of
    the 20-per-period series; else (h > 0, multi-period blocks) the block means (for the mean of Q only)."""
    o = read(bf_path(N, tau, h, k))
    per = int(hnum(o, "periods"))
    B = int(hnum(o, "blocks"))
    if B == per:
        return pB.per_period(o, N)["Q"]
    if h == 0.0 and "series" in o:                 # (tasep2 writes a default 10^4-point series otherwise)
        t, n1, n2 = pB.series(o)
        q, spp = pB.riemann_Q(t, n1, n2, tau, hnum(o, "t_warm"), N)
        return q
    return pB.per_period(o, N)["Q"]


def bf_point(job):
    """chi_h at each h > 0 (CP symmetry: <Q>(-h) = -<Q>(h)), Q_dyn moments at h = 0, X ratio."""
    N, x = job
    tau = bf_tau(N, x)
    row = {"N": N, "tau": tau, "tau_over_N": x}
    for h in BF_H:
        qs = [bf_q(N, tau, h, k) for k in range(3)]
        mq, eq = pB._jk_mean(qs)
        row[f"meanQ_h{h:g}"], row[f"meanQ_h{h:g}_err"] = mq, eq
        row[f"meanQ_seeds_h{h:g}"] = ";".join(f"{q.mean():.4f}" for q in qs)
        if h > 0:
            row[f"chi_h{h:g}"], row[f"chi_h{h:g}_err"] = -mq / h, eq / h
        else:
            st = pB.qstats(qs, N)
            for k in ("absQ", "Q2", "U", "chi"):
                row[k], row[k + "_err"] = st[k], st[k + "_err"]
            row["chi_full"], row["chi_full_err"] = N * st["Q2"], N * st["Q2_err"]
            row["tcorr_periods"] = st["tcorr_periods"]
    for h in BF_H[1:]:
        row[f"X_h{h:g}"] = row[f"chi_h{h:g}"] / row["chi_full"]
        row[f"X_h{h:g}_err"] = abs(row[f"X_h{h:g}"]) * math.hypot(row[f"chi_h{h:g}_err"] / row[f"chi_h{h:g}"],
                                                                  row["chi_full_err"] / row["chi_full"])
    return row


# ================================================================================================ P4 KMC (A.4)
def rp_halves(t, n1, n2, t_warm, tau, Nn, M=RP_M, m_th=0.15):
    """Switches of the KMC loop. Samples at piece starts t_warm + k tau/M. Rising window: from the drive minimum
    (piece 3M/4 of the previous period) to the end of the positive part (piece M/2). A switch = telegraph state
    (thresholds +-m_th) goes from -1 to +1 inside the window; h_sw = drive value of the piece in which m last
    crossed 0 before that. Falling half mirrored (m -> -m, g -> -g). Returns list of h_sw (nan = no switch) and
    the loop areas sum_i m(t_i) (g_i - g_{i-1}) per period."""
    g = rp_g(M)
    m = (n1 - n2) / Nn
    if np.max(np.abs((t - t_warm) / (tau / M) - np.arange(len(t)))) > 1e-6:
        raise ValueError("RP series not at the piece starts")
    P = len(m) // M
    out = []
    for sign in (+1, -1):
        for p in range(1, P):
            if sign > 0:                 # rising: g minimum (piece 3M/4 of period p-1) -> g back to 0 (piece M/2 of p)
                lo, hi = (p - 1) * M + 3 * M // 4, p * M + M // 2
            else:                        # falling: g maximum (piece M/4 of period p) -> end of period p
                lo, hi = p * M + M // 4, (p + 1) * M
            if hi > P * M:
                continue
            seg = sign * m[lo:hi]
            state, seen_minus, hsw = 0, False, np.nan
            for i, v in enumerate(seg):
                if v <= -m_th:
                    state, seen_minus = -1, True
                elif v >= m_th and seen_minus:
                    j = i
                    while j > 0 and seg[j - 1] >= 0:
                        j -= 1
                    if j > 0:                                         # m crossed 0 between samples j-1 and j
                        fr = -seg[j - 1] / (seg[j] - seg[j - 1])
                        hsw = sign * DB * float(tri((lo + j - 1 + fr) / M))   # continuous ramp clock at the crossing
                    break
            out.append((sign, hsw, seen_minus))
    dg = g - np.roll(g, 1)
    A = [float(np.sum(m[p * M:(p + 1) * M] * dg)) for p in range(P)]
    return out, np.array(A)


def rp_point(job):
    """Lag and area at one (N, tau): pooled over seeds; errors = sem over halves (switches) / periods."""
    N, tau = job
    hs, A, nhalf = [], [], 0
    for k in range(RP_SEEDS[N]):
        o = read(rp_path(N, tau, k))
        t, n1, n2 = pB.series(o)
        halves, Ak = rp_halves(t, n1, n2, hnum(o, "t_warm"), tau, N)
        hs += [h for _, h, _ in halves]
        nhalf += len(halves)
        A.append(Ak)
    hs = np.array(hs)
    ok = np.isfinite(hs)
    Aall = np.concatenate(A)
    mA, eA = pB._jk_mean(A)
    return {"N": N, "tau": tau, "tau_over_N": tau / N, "r": 4 * DB / tau, "omega": 2 * math.pi / tau,
            "halves": nhalf, "P_switch": ok.mean(), "h_sw": float(np.mean(hs[ok])) if ok.any() else np.nan,
            "h_sw_err": float(np.std(hs[ok], ddof=1) / math.sqrt(ok.sum())) if ok.sum() > 1 else np.nan,
            "h_sw_sd": float(np.std(hs[ok], ddof=1)) if ok.sum() > 1 else np.nan,
            "A": mA, "A_err": eA, "A_sd_period": float(np.std(Aall, ddof=1))}


# ================================================================================================ P4 mean field (B.4)
def mf():
    return cr.mf_module()


def mf_rates(g):
    return mf().article_rates(B0 - g, B0 + g, 1.0)


def mf_m(x, N):
    return float((x[:N].sum() - x[N:].sum()) / N)


def mf_stable(x, N, g):
    J = mf().jacobian(x, N, mf_rates(g)).toarray()
    return float(np.max(np.linalg.eigvals(J).real))


def mf_spinodal(N, dg0=1e-3, tol=1e-9):
    """Static MF spinodal h_s(N): continue the unfavoured species-2-dominant state (m < 0) in g > 0 by Newton until
    it stops existing (Newton fails, m jumps or the state turns unstable); bisect the last step down to tol."""
    M = mf()
    x = M.cp_map(M.ic_state(N, B0, "L")[0])               # species-2-dominant static state at g = 0
    g, dg = 0.0, dg0

    def ok_at(gn, xs):
        xn, info = M.newton(xs, N, mf_rates(gn))
        good = info["converged"] and mf_m(xn, N) < 0 and abs(mf_m(xn, N) - mf_m(xs, N)) < 0.05 \
            and mf_stable(xn, N, gn) < 0
        return good, xn
    while dg > tol:
        good, xn = ok_at(g + dg, x)
        if good:
            g, x = g + dg, xn
        else:
            dg /= 2
    return g, x


def mf_ramp_orbit(N, tau, kind="cont", max_periods=10, rtol=1e-9, atol=1e-11):
    """Periodic orbit of the MF under the triangle ramp g(t) = DB tri(t/tau) (continuous) or its M = 200 staircase,
    from the species-2-dominant state at g = 0. BDF (sparse analytic Jacobian, meanfield.jacobian); RK4 at
    dt = 0.1 would need 3e6 steps per period at tau/N = 3000. Per period: h_sw (rising: first upward zero of m
    in (0, tau/2), g at that time; falling mirrored), loop area A = closed integral of m dg."""
    from scipy.integrate import solve_ivp
    M = mf()
    x = M.cp_map(M.ic_state(N, B0, "L")[0])
    gp = rp_g()
    if kind == "cont":
        edges = [0.0, tau / 4, 3 * tau / 4, tau]
        segs = [(edges[i], edges[i + 1], None) for i in range(3)]
    else:
        d = tau / RP_M
        segs = [(i * d, (i + 1) * d, gp[i]) for i in range(RP_M)]
    hist = []
    for per in range(max_periods):
        ts, ms, gs = [], [], []
        x_start = x.copy()
        for a, b, gc in segs:
            gfun = (lambda t: DB * float(tri(t / tau))) if gc is None else (lambda t, gc=gc: gc)
            f = lambda t, y: M.f_rhs(y, N, mf_rates(gfun(t)))
            jac = lambda t, y: M.jacobian(y, N, mf_rates(gfun(t)))
            sol = solve_ivp(f, (a, b), x, method="BDF", jac=jac, rtol=rtol, atol=atol, dense_output=True)
            tt = np.linspace(a, b, 401 if gc is None else 5)
            yy = sol.sol(tt)
            ts.append(tt)
            ms.append((yy[:N].sum(0) - yy[N:].sum(0)) / N)
            gs.append(DB * tri(tt / tau) if gc is None else np.full(tt.size, gc))
            x = sol.y[:, -1]
        t = np.concatenate(ts)
        m = np.concatenate(ms)
        gcont = DB * tri(t / tau)
        if kind == "cont":
            A = float(np.trapezoid(m, gcont))
        else:
            mstart = np.array([mm[0] for mm in ms])
            A = float(np.sum(mstart * (gp - np.roll(gp, 1))))
        hsw = []
        for sign, lo, hi in ((+1, 0.0, tau / 2), (-1, tau / 2, tau)):
            sel = (t > lo) & (t < hi)
            mm, tt = sign * m[sel], t[sel]
            j = np.nonzero((mm[:-1] < 0) & (mm[1:] >= 0))[0]
            if j.size:
                j = j[0]
                tc = tt[j] - mm[j] * (tt[j + 1] - tt[j]) / (mm[j + 1] - mm[j])
                hsw.append(sign * DB * float(tri(tc / tau)))
            else:
                hsw.append(np.nan)
        hist.append((np.nanmean(hsw) if np.isfinite(hsw).any() else np.nan, A, hsw))
        res = float(np.max(np.abs(x - x_start)))
        if per >= 1 and res < 1e-7:
            break
    return {"N": N, "tau": tau, "kind": kind, "h_sw": float(hist[-1][0]), "h_rise": hist[-1][2][0], "h_fall": hist[-1][2][1],
            "A": hist[-1][1], "periods": per + 1, "residual": res}


def mf_hs():
    """Static MF spinodal h_s(N = 100) from the header of data/MF_ramp.csv."""
    import re
    with open(os.path.join(DATA, "MF_ramp.csv")) as f:
        return float(re.search(r"h_s\(N = \d+\) = ([0-9.eE+-]+)", f.read()).group(1))


MF_X = tuple(float(x) for x in np.geomspace(3.0, 3000.0, 30))


def _mf_job(job):
    N, x, kind = job
    t0 = time.perf_counter()
    r = mf_ramp_orbit(N, x * N, kind)
    r["seconds"] = time.perf_counter() - t0
    return r


def run_mf(workers=WORKERS, N=100):
    from multiprocessing import Pool
    t0 = time.time()
    hs, _ = mf_spinodal(N)
    jobs = [(N, x, k) for x in MF_X[::-1] for k in ("cont", "stair")]
    with Pool(workers) as pool:
        res = pool.map(_mf_job, jobs, chunksize=1)
    res.sort(key=lambda r: (r["kind"], r["tau"]))
    with open(os.path.join(DATA, "MF_ramp.csv"), "w", newline="\n") as f:
        f.write(f"# physext.py {VERSION}: MF periodic orbits under the triangle ramp g(t) = {DB} tri(t/tau), "
                f"beta1 = {B0} - g, beta2 = {B0} + g, N = {N}; cont = continuous ramp, stair = M = {RP_M} staircase "
                f"(piece midpoints); BDF rtol 1e-9; h_sw = ramp clock DB tri(t/tau) at the zero of m\n"
                f"# static MF spinodal h_s(N = {N}) = {hs!r} (Newton continuation, tol 1e-9); wall {time.time() - t0:.0f} s\n")
        f.write("kind,N,tau,tau_over_N,r,omega,h_sw,h_rise,h_fall,A,periods,residual,seconds\n")
        for r in res:
            f.write(f"{r['kind']},{N},{r['tau']!r},{r['tau'] / N!r},{4 * DB / r['tau']!r},{2 * math.pi / r['tau']!r},"
                    f"{r['h_sw']!r},{r['h_rise']!r},{r['h_fall']!r},{r['A']!r},{r['periods']},{r['residual']:.2e},"
                    f"{r['seconds']:.1f}\n")
    print(f"MF: h_s(N={N}) = {hs:.6f}; {len(res)} orbits, wall {time.time() - t0:.0f} s, "
          f"longest {max(r['seconds'] for r in res):.0f} s")
    return hs, res


def _mf_ncheck_job(job):
    N, tau = job
    hs, _ = mf_spinodal(N)
    r = mf_ramp_orbit(N, tau, "cont")
    return N, tau, hs, r["h_sw"]


def run_mf_ncheck(workers=6):
    """Size check of the slow-ramp lag (interpretation of U7): continuous ramp at fixed tau = 1.5e5 and 3e5
    (r = 2.7e-6, 1.3e-6) for N = 50, 100, 200. Domain-wall transit (wall speed ~ (h - h_s)) predicts
    h_sw - h_s ~ (r N)^(1/2), i.e. a ratio sqrt(2) per doubling of N; a saddle-node bottleneck predicts no N dependence."""
    jobs = [(N, tau) for N in (50, 100, 200) for tau in (1.5e5, 3e5)]
    res = pool_map(_mf_ncheck_job, jobs, workers)
    with open(os.path.join(DATA, "MF_ramp_Ncheck.csv"), "w", newline="\n") as f:
        f.write(f"# physext.py {VERSION}: MF continuous triangle ramp (dbeta {DB}) at fixed tau, N = 50/100/200; "
                "h_s = static MF spinodal of each N; lag = h_sw - h_s\nN,tau,r,h_s,h_sw,lag\n")
        for N, tau, hs, h in res:
            f.write(f"{N},{tau:g},{4 * DB / tau!r},{hs!r},{h!r},{h - hs!r}\n")
    for N, tau, hs, h in res:
        print(f"N {N} tau {tau:g}: h_s {hs:.5f}, lag {h - hs:.5f}")
    return res


# ================================================================================================ fits
def wls(x, y, e):
    """Weighted linear least squares y = a + b x; returns (a, b, cov, chi2/dof)."""
    w = 1 / np.asarray(e) ** 2
    Am = np.column_stack([np.ones_like(x), x])
    cov = np.linalg.inv(Am.T @ (Am * w[:, None]))
    p = cov @ (Am.T @ (w * y))
    dof = max(1, len(x) - 2)
    chi = float(np.sum(w * (y - Am @ p) ** 2) / dof)
    return p[0], p[1], cov, chi


def power_fit(x, y, e=None):
    """log y = log c + nu log x (weights from relative errors; unweighted if e is None)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ly = np.log(y)
    le = np.ones_like(ly) if e is None else np.asarray(e) / y
    a, b, cov, chi = wls(np.log(x), ly, le)
    scale = math.sqrt(chi) if e is None else max(1, math.sqrt(chi))        # unweighted: residual-based error
    return {"nu": b, "nu_err": math.sqrt(cov[1, 1]) * scale,
            "c": math.exp(a), "chi2dof": chi, "n": len(x)}


def free_offset_fit(x, y, e=None):
    """y = y0 + c x^nu (3 parameters, scipy curve_fit)."""
    from scipy.optimize import curve_fit
    f = lambda x, y0, c, nu: y0 + c * x ** nu
    p0 = (y[np.argmin(x)], (y.max() - y.min()) / max(x) ** 0.67, 0.67)
    p, cov = curve_fit(f, x, y, p0=p0, sigma=e, absolute_sigma=e is not None, maxfev=20000)
    return {"y0": p[0], "c": p[1], "nu": p[2], "nu_err": math.sqrt(cov[2, 2]), "y0_err": math.sqrt(cov[0, 0])}


# ================================================================================================ P4c (A.4, existing SP1/SP3)
def p4c():
    """A = c omega^a dbeta^b on stage-15 one-lobe areas (N = 100) with A > 3 A_err; separately for the square wave
    (SP1, 6 dbeta) and the sine (SP3, 3 amplitudes); weighted LS in logs, errors scaled by sqrt(chi2/dof)."""
    out = {}
    for name, fn, kcol in (("square_SP1", "SP1_summary.csv", "dbeta"), ("sine_SP3", "SP3_summary.csv", "amp")):
        rows = list(csv.DictReader(l for l in open(os.path.join(S15, fn)) if not l.startswith("#")))
        if name == "sine_SP3":
            rows = [r for r in rows if r["kind"] == "sin"]
        sel = [r for r in rows if r["A"] not in ("nan", "") and float(r["A"]) > 3 * float(r["A_err"]) > 0]
        A = np.array([float(r["A"]) for r in sel])
        eA = np.array([float(r["A_err"]) for r in sel])
        w = np.array([2 * math.pi / float(r["tau"]) for r in sel])
        d = np.array([float(r[kcol]) for r in sel])
        X = np.column_stack([np.ones_like(w), np.log(w), np.log(d)])
        W = (A / eA) ** 2
        cov = np.linalg.inv(X.T @ (X * W[:, None]))
        p = cov @ (X.T @ (W * np.log(A)))
        chi = float(np.sum(W * (np.log(A) - X @ p) ** 2) / max(1, len(A) - 3))
        s = math.sqrt(max(1.0, chi))
        out[name] = {"a": p[1], "a_err": math.sqrt(cov[1, 1]) * s, "b": p[2], "b_err": math.sqrt(cov[2, 2]) * s,
                     "chi2dof": chi, "n": len(A), "omega_range": (w.min(), w.max()),
                     "points": list(zip(w, d, A, eA))}
    return out


# ================================================================================================ P5 KUR (A.5)
def p5_kmc():
    """Margin F a / J for the stage-17 E37 rows (stage-9 runs, 20 blocks): a = events / t_final from the cached run
    files (events include the warm-up: same activity in the periodic state; the initial transient from the empty
    lattice is < t_warm / t_final of the time), J1 and Jtot from [current]."""
    rows = list(csv.DictReader(l for l in open(os.path.join(S17, "TE37_fano.csv")) if not l.startswith("#")))
    caches = {}
    for fam in ("DR1", "DR2", "DR3"):
        fn = os.path.join(S17, f"cache_{fam}.pkl")
        if os.path.exists(fn):
            with open(fn, "rb") as f:
                caches[fam] = pickle.load(f)
    out = []
    for r in rows:
        fam, N, db, tau = r["family"], int(r["N"]), float(r["dbeta"]), float(r["tau"])
        outs = [o for p, o in caches.get(fam, {}).items()
                if f"_N{N}_" in os.path.basename(p) and _tau_of(p) == tau and _db_of(p) == db]
        if not outs:
            continue
        a = np.mean([stats_value(o, "events") / stats_value(o, "t_final") for o in outs])
        J1 = np.mean([_q(o, "J1_exit") for o in outs])
        J2 = np.mean([_q(o, "J2_exit") for o in outs])
        F1, e1, Ft, et = (float(r[k]) for k in ("F1", "F1_err", "Ftot", "Ftot_err"))
        out.append({"family": fam, "N": N, "dbeta": db, "tau": tau, "tau_over_N": tau / N, "a": a, "J1": J1,
                    "Jtot": J1 + J2, "F1": F1, "F1_err": e1, "Ftot": Ft, "Ftot_err": et,
                    "margin1": F1 * a / J1, "margin1_err": e1 * a / J1,
                    "margin_tot": Ft * a / (J1 + J2), "margin_tot_err": et * a / (J1 + J2)})
    return out


def _q(o, name):
    for row in o["current"][1]:
        if row[0] == name:
            return float(row[1])
    raise KeyError(name)


def _tau_of(p):
    return float(os.path.basename(p).split("_tau")[1].split("_")[0])


def _db_of(p):
    b = os.path.basename(p)
    return float(b.split("_db")[1].split("_")[0]) if "_db" in b else float("nan")


def ex1_activity():
    """U16: KMC activity of the stage-17 EX1 runs (N = 6): events / t_final, mean +- sem over 4 seeds per case."""
    res = {}
    for case in ("static", "tau30", "tau120"):
        v = []
        for p in sorted(glob.glob(os.path.join(S17, "runs", f"EX1_N6_{case}_s*.csv"))):
            o = read(p)
            v.append(stats_value(o, "events") / stats_value(o, "t_final"))
        res[case] = (float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v))), len(v))
    return res


# ================================================================================================ tables
def write_rows(name, header, rows):
    path = os.path.join(DATA, name)
    with open(path, "w", newline="\n") as f:
        f.write(f"# physext.py {VERSION}: {header}\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()} for r in rows)
    return path


def pool_map(fn, jobs, workers):
    from multiprocessing import Pool
    with Pool(workers) as pool:
        return pool.map(fn, jobs, chunksize=1)


def analyse_existing(workers=WORKERS):
    """P1 on [PB] Q1/Q2/IP1, P4c, P5 (KMC side)."""
    rows = pool_map(_p1_job, p1_existing_jobs(), workers)
    rows.sort(key=lambda r: (r["fam"], r["dbeta"], r["N"], r["tau"]))
    write_rows("P1_fourier_existing.csv", "P1 per-period Fourier analysis of n_tot (20 samples per period) on stage-16 "
               "Q1, Q2, IP1 (3 seeds each); corr = corr(a_k, Q_dyn,k) at theta*; R = (|c1|^2 - floor)/(|c2|^2 - floor), "
               "floor = mean |c_j|^2, j = 7-9; c1 = ensemble mean of c_1; ell = sign lifetime of a_k (periods, "
               "e-folding of C(l)/C(1)); errors jackknife over seed x 10 block groups", rows)
    pc = p4c()
    with open(os.path.join(DATA, "P4c_area_fit.csv"), "w", newline="\n") as f:
        f.write(f"# physext.py {VERSION}: P4c fit A = c omega^a dbeta^b on stage-15 one-lobe areas, N = 100, points with "
                "A > 3 A_err; errors scaled by sqrt(chi2/dof) when > 1\nset,a,a_err,b,b_err,chi2dof,n,omega_min,omega_max\n")
        for k, v in pc.items():
            f.write(f"{k},{v['a']:.6g},{v['a_err']:.3g},{v['b']:.6g},{v['b_err']:.3g},{v['chi2dof']:.3g},{v['n']},"
                    f"{v['omega_range'][0]:.4g},{v['omega_range'][1]:.4g}\n")
    k5 = p5_kmc()
    if k5:
        write_rows("P5_kur_kmc.csv", "P5 KUR margin F a / J (>= 1 if the KUR holds) for the stage-17 E37 rows; "
                   "a = events / t_final (stage-9 run files via the stage-17 cache), J from [current]", k5)
    print(f"existing: P1 {len(rows)} points, P4c {', '.join(f'{k} a = {v['a']:.3f} b = {v['b']:.3f}' for k, v in pc.items())}, "
          f"P5 {len(k5)} rows")
    return rows, pc, k5


def analyse_bf(workers=WORKERS):
    rows = pool_map(bf_point, [(N, x) for N in BF_N for x in BF_X], workers)
    write_rows("P2_bias_response.csv", "P2 family BF: <Q_dyn>(h) per h (jackknife over seed x 10 blocks, larger of block "
               "and seed errors), chi_h = -<Q>(h)/h, |Q|, Q2, U, chi (= N(Q2 - |Q|^2), [PB]) and chi_full = N Q2 at h = 0, "
               "X = chi_h / chi_full", rows)
    p1 = pool_map(_p1_job, p1_bf_jobs(), workers)
    if p1:
        write_rows("P1_fourier_bf.csv", "P1 on BF h = 0, seed index 1 series (20 samples per period where the cap allows)", p1)
    return rows, p1


def analyse_rp(workers=WORKERS):
    rows = pool_map(rp_point, [(N, rp_tau(N, x)) for N in RP_SEEDS for x in RP_X], workers)
    write_rows("P4_ramp_kmc.csv", "P4 family RP (triangle staircase M = 200, dbeta 0.1): h_sw = ramp clock at the zero "
               "of m before a completed switch (telegraph +-0.15), mean +- sem over switched halves; P_switch = fraction of "
               "halves with a switch; A = loop area per period (jackknife)", rows)
    return rows


# ================================================================================================ timing, command line
def time_one(run, label):
    t0 = time.time()
    p = os.path.join(DATA, "timing", os.path.basename(run[0]))
    run_file(run[1], p)
    dt = time.time() - t0
    o = read(p)
    ev = stats_value(o, "events")
    print(f"{label}: {dt:.0f} s, {ev:.3g} events, {ev / dt:.3g} events/s")
    return dt


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "analyse"
    W = int(sys.argv[2]) if len(sys.argv) > 2 else WORKERS
    if cmd == "time_bf":
        r = bf_runs()[0]
        time_one(r, f"BF longest ({os.path.basename(r[0])})")
    elif cmd == "time_rp":
        r = rp_runs()[0]
        time_one(r, f"RP longest ({os.path.basename(r[0])})")
    elif cmd == "bf":
        t0 = time.time()
        n = execute(bf_runs(), W)
        print(f"BF: {n} runs started, wall {time.time() - t0:.0f} s")
    elif cmd == "rp":
        t0 = time.time()
        n = execute(rp_runs(), W)
        print(f"RP: {n} runs started, wall {time.time() - t0:.0f} s")
    elif cmd == "mf":
        run_mf(W)
    elif cmd == "mf_ncheck":
        run_mf_ncheck(W)
    elif cmd == "existing":
        analyse_existing(W)
    elif cmd == "analyse_bf":
        analyse_bf(W)
    elif cmd == "analyse_rp":
        analyse_rp(W)


# ================================================================================================ P3 analysis (A.3)
def ld_tables():
    d = list(csv.DictReader(l for l in open(os.path.join(DATA, "LD_derivs.csv")) if not l.startswith("#")))
    s = list(csv.DictReader(l for l in open(os.path.join(DATA, "LD_scgf.csv")) if not l.startswith("#")))
    return d, s


def telegraph(s, r, dJ):
    """Two-state telegraph SCGF: currents +-dJ/2, flips at rate r each way: lambda = -r + sqrt(r^2 + (s dJ/2)^2)."""
    return -r + np.sqrt(r * r + (s * dJ / 2) ** 2)


def ld_analysis():
    """lambda_-''(0) against tau/N per N, crossover tau/N (log-midpoint between static and tau/N = 50), telegraph fits
    of lambda_-(s) on |s| <= 1 (r fixed = static odd gap / 2 with dJ free; and r, dJ both free)."""
    from scipy.optimize import curve_fit
    d, s = ld_tables()
    out = {"curv": {}, "cross": {}, "tele": []}
    for N in (4, 6, 8):
        rows = [r for r in d if int(r["N"]) == N and r["current"] == "Jm"]
        st = [float(r["d2"]) for r in rows if r["tau"] == ""][0]
        dr = sorted((float(r["tau_over_N"]), float(r["d2"])) for r in rows if r["tau"] != "")
        x, y = np.array([a for a, _ in dr]), np.array([b for _, b in dr])
        out["curv"][N] = (st, x, y)
        target = math.sqrt(st * y[-1])
        j = np.nonzero(y < target)[0][0]
        lx = np.interp(math.log(target), [math.log(y[j]), math.log(y[j - 1])], [math.log(x[j]), math.log(x[j - 1])])
        out["cross"][N] = math.exp(lx)
        gap = float(rows[0]["static_odd_gap"])
        for key in sorted({r["tau_over_N"] for r in s if int(r["N"]) == N and r["current"] == "Jm"}):
            pts = sorted((float(r["s"]), float(r["lambda"])) for r in s
                         if int(r["N"]) == N and r["current"] == "Jm" and r["tau_over_N"] == key)
            ss, ll = np.array([a for a, _ in pts]), np.array([b for _, b in pts])
            m = np.abs(ss) <= 1.0
            p1, _ = curve_fit(lambda s_, dJ: telegraph(s_, gap / 2, dJ), ss[m], ll[m], p0=[0.15])
            p2, _ = curve_fit(telegraph, ss[m], ll[m], p0=[gap / 2, 0.15], bounds=([1e-6, 1e-4], [10, 10]))
            rms1 = float(np.sqrt(np.mean((telegraph(ss[m], gap / 2, p1[0]) - ll[m]) ** 2)))
            rms2 = float(np.sqrt(np.mean((telegraph(ss[m], *p2) - ll[m]) ** 2)))
            out["tele"].append({"N": N, "tau_over_N": key or "static", "gap_half": gap / 2, "dJ_fixed_r": p1[0],
                                "rms_fixed_r": rms1, "r_free": p2[0], "dJ_free": p2[1], "rms_free": rms2,
                                "lam_scale": float(np.max(np.abs(ll[m])))})
    write_rows("P3_telegraph_fits.csv", "P3 telegraph fits lambda = -r + sqrt(r^2 + (s dJ/2)^2) to the exact lambda_-(s), "
               "|s| <= 1; fixed r = static CP-odd gap / 2 (dJ free) and free (r, dJ); rms in lambda units", out["tele"])
    return out


# ================================================================================================ verdicts (U17)
def onset(N):
    """[EXD] E18 onset tau_c/N (dbeta 0.1) for N 50-400; N = 100 interpolated in log N."""
    ref = {50: 8.10, 100: 7.26, 200: 6.64, 300: 6.37, 400: 6.22}
    return ref.get(N, float(np.interp(math.log(N), np.log(list(ref)), list(ref.values()))))


def table(name):
    p = os.path.join(DATA, name)
    return list(csv.DictReader(l for l in open(p) if not l.startswith("#"))) if os.path.exists(p) else []


def verdicts():
    """One line per hypothesis (numerical observations), from the product tables -> data/verdicts_physext.txt."""
    F = lambda r, k: float(r[k])
    L = []
    p1 = table("P1_fourier_existing.csv")
    q = [r for r in p1 if r["fam"] == "Q1" and F(r, "dbeta") == 0.1]
    below = [r for r in q if F(r, "tau_over_N") < onset(100)]
    above = [r for r in q if F(r, "tau_over_N") > onset(100)]
    ip = [abs(F(r, "corr")) for r in p1 if r["fam"] == "IP1"]
    L.append(f"H1a: corr(a_k, Q_dyn) below onset (Q1 db 0.1, tau/N {F(below[0], 'tau_over_N'):g}-{F(below[-1], 'tau_over_N'):g}) "
             f"= {min(F(r, 'corr') for r in below):.2f}-{max(F(r, 'corr') for r in below):.2f} (< 0.8: NOT supported); "
             f"above onset {min(F(r, 'corr') for r in above):.2f}-{max(F(r, 'corr') for r in above):.2f}; IP1 control |corr| <= {max(ip):.2f}")
    L.append("H1b: R(tau/N) Q1 db 0.1 = " + ", ".join(f"{F(r, 'tau_over_N'):g}:{F(r, 'R'):.1f}" for r in q)
             + " (>> 1 below onset, < 1 only at 16.7: partly supported; R also contains slow-noise power at omega)")
    zc = [max(abs(F(r, 'c1_re') / F(r, 'c1_re_err')), abs(F(r, 'c1_im') / F(r, 'c1_im_err'))) for r in p1 if r["fam"] != "IP1"]
    L.append(f"H1c: ensemble <c1> = 0: max |z| = {max(zc):.1f} over {len(zc)} anti-phase points (supported); IP1 <c1> forced, "
             f"up to {max(abs(F(r, 'c1_re')) for r in p1 if r['fam'] == 'IP1'):.1f}")
    q2 = table("P1_fourier_bf.csv")
    ells = [(int(r["N"]), F(r, "tau_over_N"), F(r, "ell")) for r in q2]
    q2e = [(int(r["N"]), F(r, "tau_over_N"), F(r, "ell")) for r in p1 if r["fam"] == "Q2"]
    L.append("H1d: sign lifetime ell (periods): Q2 db 0.05 " + ", ".join(f"N{N} x{x:g}:{e:.1f}" for N, x, e in q2e if x <= 8)
             + "; BF db 0.1 " + ", ".join(f"N{N} x{x:g}:{e:.1f}" for N, x, e in ells if x <= 7.0)
             + " (grows with N far less than N^0.88: not supported)")
    bf = table("P2_bias_response.csv")
    if bf:
        txt = []
        for N in BF_N:
            r = sorted([x for x in bf if int(x["N"]) == N], key=lambda x: F(x, "tau_over_N"))
            c = [F(x, "chi_h0.0025") for x in r]
            k = int(np.argmax(c))
            txt.append(f"N{N}: max chi_h {c[k]:.3g} at tau/N {F(r[k], 'tau_over_N'):g}")
        L.append("H2: " + "; ".join(txt))
    ld = ld_analysis()
    st = [ld["curv"][N][0] for N in (4, 6, 8)]
    L.append(f"H3a: static lambda_-''(0) = {st[0]:.3f}, {st[1]:.3f}, {st[2]:.3f} (N 4, 6, 8; grows ~ 1/gap); telegraph fits in "
             "P3_telegraph_fits.csv")
    L.append("H3b: slow drive (tau/N 50) lambda_-''(0) = " + ", ".join(f"{ld['curv'][N][2][-1]:.3f}" for N in (4, 6, 8))
             + " (N-independent: supported)")
    L.append("H3c: crossover tau/N (log-midpoint) = " + ", ".join(f"N{N}: {ld['cross'][N]:.1f}" for N in (4, 6, 8))
             + " vs exact tau*/N 7.9 (N 6), 7.5 (N 8)")
    rp = table("P4_ramp_kmc.csv")
    if rp:
        L.append("H4b: KMC h_sw at the slowest ramp (tau/N 300) = " + ", ".join(
            f"N{x['N']}: {F(x, 'h_sw'):.4f} +- {F(x, 'h_sw_err'):.4f}" for x in rp if abs(F(x, "tau_over_N") - 300) < 1)
            + f" vs MF h_s(100) = 0.0138")
    k5 = table("P5_kur_kmc.csv")
    if k5:
        L.append(f"H5: KUR margin F a/J min = {min(F(r, 'margin1') for r in k5):.0f} (J1), {min(F(r, 'margin_tot') for r in k5):.1f} "
                 f"(J_tot) over {len(k5)} KMC points (KUR holds, loose)")
    with open(os.path.join(DATA, "verdicts_physext.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# physext.py {VERSION}: hypothesis verdicts (numerical observations)\n" + "\n".join(L) + "\n")
    print("\n".join(L))
    return L
