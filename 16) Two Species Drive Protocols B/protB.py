"""protB.py - stage 16: drive protocols B (E19 dynamic order parameter Q_dyn, E35 switching probability per
half-period, E12 in-phase drive, E36 ratchet drive; E33 kymograph and E40 animation are in fig_protB.py).
Library + command line.

Specification: DRIVEPROT_B_2SPECIES.md (quick mode N = 100). Step 1 (v0.1): run builders (per-period blocks,
period-aligned series), readers, Q_dyn statistics, two-threshold telegraph and half-period switching,
first-passage times, static flip time, mean field for a general piecewise schedule, re-analysis of stage-9 DR3/DR1.
Imports, read-only, by relative path (no copies): 13) cround.py (run helper, readers, exact generators),
9) driven.py (run-length rule, schedule text), 11) meanfield.py (via cround.mf_module).
Usage: py -3.12 protB.py step1 [workers] | time [workers] | q1 | q2 | ip1 | rt1 [workers]
Every worker sets OMP_NUM_THREADS=1 (also MKL, OPENBLAS) before importing NumPy.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import csv
import glob
import importlib.util
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.dont_write_bytecode = True
VERSION = "0.2"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", rel))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


cr = _load("cround_s13", "13) Two Species C Round/cround.py")
drv = _load("driven_s9", "9) Two Species Large N Driven/driven.py")

N, B0 = 100, 0.275
N_SEEDS = 3                                            # quick mode (spec B.1)
INITS = ("empty", "all1", "empty")
SEED_BASE = {"Q1": 1610000, "Q2": 1620000, "IP1": 1630000, "RT1": 1640000, "T": 1680000, "W": 1690000}
K_PHASE = 2                                            # minimum allowed: strobe at t = 0 and tau/2 only (spec 0)
STAGE10 = os.path.join(HERE, "..", "10) Two Species Pulse Response", "data")
STAGE15 = os.path.join(HERE, "..", "15) Two Species Drive Amplitude", "data")


# ================================================================================================ grids, runs
def tau_grid_log(lo, hi, n=15, Nn=N):
    """n log-spaced tau/N in [lo, hi] -> tau rounded to a multiple of 10 (Nn >= 100) or 5."""
    st = 10.0 if Nn >= 100 else 5.0
    return sorted({int(round(x * Nn / st) * st) for x in np.geomspace(lo, hi, n)})


def lengths(Nn, tau):
    """Stage-9 rule (driven.drive_lengths, blocks = 1): warm >= 20 periods and >= 5e4; run >= 2000 periods and
    >= 2e6 N/200 time units. Returns (warm, periods)."""
    return drv.drive_lengths(Nn, tau, 1)


def series_points(periods, fine=False):
    """Spec 0: 20 samples per period (2 if periods > 1e4); 100 per period for the fine (largest-tau) runs."""
    if fine:
        return 100 * periods
    return 20 * periods if periods <= 10000 else 2 * periods


def _tail(per, K, init):
    return ["--periods", per, "--blocks", per, "--series", K, "--init", init, "--phase-bins", K_PHASE]


def args_drive(Nn, b0, db, tau, seed, init, warm, per, K):
    """Anti-phase square wave (--drive); one block per period (B = periods)."""
    return [Nn, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", b0, db, tau, "--warm-periods", warm] + _tail(per, K, init)


def args_schedule(Nn, tau, pieces, seed, init, warm, per, K):
    return [Nn, 1, 1, 0, 0, 1, 0, 0, seed, "--schedule", tau, drv.schedule_text(pieces),
            "--warm-periods", warm] + _tail(per, K, init)


def inphase_pieces(b0, db, tau):
    """E12: beta1 = beta2 = b0 - db s(t) (low half first)."""
    return [(tau / 2, b0 - db, b0 - db), (tau / 2, b0 + db, b0 + db)]


def ratchet_pieces(b0, db, tau, p, sign=+1):
    """E36 duty cycle: g = +1 for p tau, -p/(1-p) for the rest (zero mean); beta1 = b0 - sign db g,
    beta2 = b0 + sign db g. sign = -1 is the mirror drive."""
    g2 = -p / (1.0 - p)
    return [(p * tau, b0 - sign * db, b0 + sign * db), ((1 - p) * tau, b0 - sign * db * g2, b0 + sign * db * g2)]


def seed_of(fam, i, k):
    """Seed of point i (position in the family list, fixed by the spec grids) and seed index k (< 10)."""
    return SEED_BASE[fam] + 10 * i + k


HIGH_UNTIL = (20, 15)          # Batur 2026-12-17: high priority and up to 14 workers until 20:15 local time
WORKERS_HIGH, WORKERS_NORMAL = 14, 7


def high_window():
    import datetime
    now = datetime.datetime.now()
    return (now.hour, now.minute) < HIGH_UNTIL


def run_file(args, path):
    """cround.run_file with the process priority class chosen at launch (HIGH inside the window) and this
    driver's name in the header; same header lines and output otherwise."""
    import subprocess
    exe = cr.EXE
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    flags = 0
    if os.name == "nt":
        flags = subprocess.HIGH_PRIORITY_CLASS if high_window() else subprocess.NORMAL_PRIORITY_CLASS
    subprocess.run([exe] + [str(a) for a in args] + ["--out", tmp], check=True, creationflags=flags,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(tmp) as f:
        body = f.read()
    head = (f"# driver = protB.py {VERSION}\n# tasep2_c_sha256 = {cr.sha256(cr.TASEP2_C)}\n"
            f"{cr.run_args_text(args)}\n{cr.build_line(exe)}\n")
    with open(path, "w", newline="\n") as f:
        f.write(head + body)
    os.remove(tmp)
    return path


def execute(runs, subdir="", workers=WORKERS_HIGH):
    """runs: list of (name, args). Runs what is missing (file absent or run_args differ); returns n started.
    Concurrency: up to `workers` inside the high-priority window, WORKERS_NORMAL after it (checked per launch)."""
    import threading
    cond = threading.Condition()
    active = [0]

    def job(ap):
        with cond:
            while active[0] >= (workers if high_window() else min(workers, WORKERS_NORMAL)):
                cond.wait(timeout=5)
            active[0] += 1
        try:
            run_file(ap[0], ap[1])
        finally:
            with cond:
                active[0] -= 1
                cond.notify_all()
    todo = []
    for name, args in runs:
        path = os.path.join(DATA, subdir, name + ".csv")
        cur = False
        if os.path.exists(path):
            with open(path) as f:
                cur = any(f.readline().rstrip("\n") == cr.run_args_text(args) for _ in range(5))
        if not cur:
            todo.append((args, path))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(job, todo))
    return len(todo)


# ---- families (production; STOP 2 decides)
Q1_DB = (0.05, 0.1)
Q1_TAUS = tau_grid_log(0.5, 30)
Q2_N = (50, 200)                                        # STOP 2 change: Delta beta = 0.1 finite size is covered by stage-9
Q2_X = (5.0, 6.5, 8.0, 9.5, 11.0, 12.5, 14.0, 16.0, 18.0, 20.0)   # DR3/DR1 (W5); Q2 now gives Delta beta = 0.05 at N = 50, 200
RT1_TAUS = tau_grid_log(0.5, 100)                       # STOP 2 change: MF reversal of R at tau/N ~ 50 (WB_predictions)


def drive_family(fam, points, b0=B0):
    """points: (Nn, db, tau, fine). -> list of (name, args)."""
    runs = []
    for i, (Nn, db, tau, fine) in enumerate(points):
        warm, per = lengths(Nn, tau)
        K = series_points(per, fine)
        for k in range(N_SEEDS):
            runs.append((f"{fam}_N{Nn}_db{db:g}_tau{tau:g}_s{k}",
                         args_drive(Nn, b0, db, tau, seed_of(fam, i, k), INITS[k], warm, per, K)))
    return runs


def q1_points():
    return [(N, db, t, t >= Q1_TAUS[-2]) for db in Q1_DB for t in Q1_TAUS]


def q2_points():
    return [(Nn, 0.05, x * Nn, False) for Nn in Q2_N for x in Q2_X]


def schedule_family(fam, items):
    """items: (tag, tau, pieces, fine)."""
    runs = []
    for i, (tag, tau, pieces, fine) in enumerate(items):
        warm, per = lengths(N, tau)
        K = series_points(per, fine)
        for k in range(N_SEEDS):
            runs.append((f"{fam}_N{N}_{tag}_tau{tau:g}_s{k}",
                         args_schedule(N, tau, pieces, seed_of(fam, i, k), INITS[k], warm, per, K)))
    return runs


def ip1_items():
    return [(f"ip{db:g}", t, inphase_pieces(B0, db, t), False) for db in Q1_DB for t in Q1_TAUS]


def rt1_items():
    it = [(f"p0.25s{'+' if s > 0 else '-'}", t, ratchet_pieces(B0, 0.1, t, 0.25, s), False) for s in (+1, -1) for t in RT1_TAUS]
    it += [("p0.5s+", t, ratchet_pieces(B0, 0.1, t, 0.5, +1), False) for t in RT1_TAUS[::3]]
    return it


# ================================================================================================ readers
def read(path):
    return cr.read_output(path)


def per_period(out, Nn):
    """[blocks] with one block per period -> dict of arrays: Q (= period integral of m), counts J*length."""
    b = cr.table(out, "blocks")
    cols = out["blocks"][0]
    c = {k: b[:, cols.index(k)] for k in cols}
    L = c["length"]
    return {"t0": c["t_start"], "len": L, "Q": (c["n1_mean"] - c["n2_mean"]) / Nn,
            "n1": c["n1_mean"], "n2": c["n2_mean"],
            "c1": c["J1_exit"] * L, "c2": c["J2_exit"] * L, "c1in": c["J1_entry"] * L, "c2in": c["J2_entry"] * L}


def series(out):
    s = cr.table(out, "series")
    return s[:, 0], s[:, 1], s[:, 2]


def hnum(out, key):
    return float(out["header"][key].split()[0])


# ================================================================================================ Q_dyn statistics (A.1)
def int_corr(x, kmax=None, cut=0.05):
    """Integrated correlation time (in samples) 1 + 2 sum C(k), summed while C > cut."""
    x = np.asarray(x, float)
    v = np.mean(x * x)
    if v == 0:
        return 1.0
    kmax = kmax or min(len(x) // 4, 5000)
    s = 1.0
    for k in range(1, kmax):
        c = np.mean(x[:-k] * x[k:]) / v
        if c < cut:
            break
        s += 2 * c
    return s


def _moments(qs, Nn):
    a = np.concatenate([np.abs(q) for q in qs])
    q2 = np.concatenate([q * q for q in qs])
    m1, m2, m4 = a.mean(), q2.mean(), (q2 * q2).mean()
    num = sum(float(np.sum(q[:-1] * q[1:])) for q in qs)
    den = sum(float(np.sum(q[:-1] ** 2)) for q in qs)
    return {"absQ": m1, "Q2": m2, "Q4": m4, "U": 1 - m4 / (3 * m2 * m2) if m2 > 0 else np.nan,
            "chi": Nn * (m2 - m1 * m1), "C1": num / den if den > 0 else np.nan,
            "meanQ": float(np.concatenate(qs).mean())}


def qstats(qs, Nn, max_blocks=10):
    """Moments of the CP-symmetrised Q_dyn distribution (odd moments vanish; even moments and |Q| unchanged),
    pooled over seeds. Errors: jackknife over groups = seeds x nb blocks of whole periods, nb = number of blocks
    of length >= 5 integrated correlation times (<= max_blocks, >= 1)."""
    tc = max(int_corr(q) for q in qs)
    P = min(len(q) for q in qs)
    nb = int(max(1, min(max_blocks, P // max(1, int(math.ceil(5 * tc))))))
    groups = [g for q in qs for g in np.array_split(q, nb)]
    full = _moments(qs, Nn)
    G = len(groups)
    jk = [_moments(groups[:i] + groups[i + 1:], Nn) for i in range(G)]
    res = dict(full)
    for k in full:
        v = np.array([j[k] for j in jk])
        res[k + "_err"] = float(math.sqrt((G - 1) / G * np.sum((v - v.mean()) ** 2))) if G > 1 else np.nan
    res.update({"tcorr_periods": tc, "groups": G, "blocks_per_seed": nb, "periods": int(sum(len(q) for q in qs))})
    return res


# ================================================================================================ telegraph, switching (A.2)
def telegraph(d, thr):
    """Two-threshold telegraph of d (particles): state +1 after d >= thr, -1 after d <= -thr, else unchanged;
    0 before the first crossing."""
    s = np.zeros(len(d), dtype=np.int8)
    cur = 0
    for i, x in enumerate(d):
        if x >= thr:
            cur = 1
        elif x <= -thr:
            cur = -1
        s[i] = cur
    return s


def half_index(t, t_warm, tau):
    """Index k of samples at t = t_warm + k tau/2 (None for samples between half ends)."""
    k = (t - t_warm) / (0.5 * tau)
    kr = np.round(k)
    ok = np.abs(k - kr) < 1e-6
    return ok, kr.astype(np.int64)


def favoured(k, kind="anti"):
    """Leg favoured during the half that STARTS at half end k (anti-phase square wave: s = +1, species 1, first)."""
    return np.where(k % 2 == 0, 1, -1)


def switching(t, d, tau, t_warm, thr):
    """Per half-period: start/end telegraph state. Returns counts for P_sw = P(switch | start D),
    P_back = P(switch | start F), and the unconditional switch fraction."""
    s = telegraph(d, thr)
    ok, k = half_index(t, t_warm, tau)
    ks, ss = k[ok], s[ok]
    if len(ks) < 3:
        return None
    cons = np.diff(ks) == 1
    k0, s0, s1 = ks[:-1][cons], ss[:-1][cons], ss[1:][cons]
    valid = (s0 != 0) & (s1 != 0)
    f = favoured(k0)
    dis = valid & (s0 == -f)
    fav = valid & (s0 == f)
    sw = s1 != s0
    return {"nD": int(dis.sum()), "swD": int((dis & sw).sum()), "nF": int(fav.sum()), "swF": int((fav & sw).sum()),
            "n": int(valid.sum()), "sw": int((valid & sw).sum())}


def first_passage(t, d, tau, t_warm, thr):
    """Switch times from the start of every half that starts in the disfavoured leg: time of the first sample
    inside the half with telegraph state = favoured leg (inf if none). Needs a fine series."""
    s = telegraph(d, thr)
    ok, k = half_index(t, t_warm, tau)
    idx = np.nonzero(ok)[0]
    out = []
    for a, b in zip(idx[:-1], idx[1:]):
        if k[b] != k[a] + 1 or s[a] == 0:
            continue
        f = favoured(np.array([k[a]]))[0]
        if s[a] != -f:
            continue
        hit = np.nonzero(s[a + 1:b + 1] == f)[0]
        out.append(t[a + 1 + hit[0]] - t[a] if len(hit) else np.inf)
    return np.array(out)


def pool_switch(rs):
    tot = {k: sum(r[k] for r in rs if r) for k in ("nD", "swD", "nF", "swF", "n", "sw")}
    out = dict(tot)
    for a, b, nm in (("swD", "nD", "Psw"), ("swF", "nF", "Pback"), ("sw", "n", "Pall")):
        p = tot[a] / tot[b] if tot[b] else np.nan
        # binomial error, inflated by the seed scatter if larger
        eb = math.sqrt(p * (1 - p) / tot[b]) if tot[b] else np.nan
        ps = [r[a] / r[b] for r in rs if r and r[b]]
        es = float(np.std(ps, ddof=1) / math.sqrt(len(ps))) if len(ps) > 1 else 0.0
        out[nm], out[nm + "_err"] = p, max(eb, es)
    return out


# ================================================================================================ static reference (B.2.1)
def acf_flip_time(ms, lo=0.3, hi=0.05):
    """Stage-8 D.4 estimator 1: C(t) = <m(0)m(t)>/<m^2> (mean 0 by symmetry, not subtracted), per seed by FFT,
    averaged; fit ln C linearly on C in [hi, lo]; tau = -1/slope (in samples)."""
    Cs = []
    for m in ms:
        n = len(m)
        f = np.fft.rfft(m, 2 * n)
        c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
        Cs.append(c / c[0])
    L = min(len(c) for c in Cs) // 4
    C = np.mean([c[:L] for c in Cs], axis=0)
    i1 = int(np.argmax(C < lo))
    i2 = int(np.argmax(C < hi))
    if i2 <= i1 + 1:
        return np.nan, C
    k = np.arange(i1, i2)
    slope = np.polyfit(k, np.log(C[i1:i2]), 1)[0]
    return -1.0 / slope, C


def arm_tip(d_all, Nn, smooth=2):
    """Arm tip = mode of the histogram of |d| (1-particle bins, running mean over 2*smooth+1 bins), |d| >= 1."""
    h = np.bincount(np.abs(d_all).astype(int), minlength=Nn + 1).astype(float)
    k = np.ones(2 * smooth + 1) / (2 * smooth + 1)
    hs = np.convolve(h, k, mode="same")
    hs[0] = 0
    return int(np.argmax(hs)), h


def residences(t, d, thr):
    """Residence times between telegraph switches (first incomplete one dropped)."""
    s = telegraph(d, thr)
    ch = np.nonzero((s[1:] != s[:-1]) & (s[:-1] != 0))[0] + 1
    return np.diff(t[ch]) if len(ch) > 1 else np.array([])


# ================================================================================================ mean field, general schedule (B.2.3)
def mf_mod():
    return cr.mf_module()


def mf_schedule_period(x0, Nn, pieces, dt_max=0.1, steps=None):
    """RK4 over one period of a piecewise schedule [(d, b1, b2), ...] from x0. Each piece: n = ceil(d/dt_max)
    equal steps (or steps[i]). Returns x(tau), the period integral of m (= Q_dyn in particles / N) and the
    states at piece ends; uses meanfield.rk4_stages (stage-11 integrator, same RK4)."""
    mf = mf_mod()
    x = np.array(x0, float)
    I = np.zeros(2 * Nn)
    ends = []
    tau = sum(p[0] for p in pieces)
    for i, (d, b1, b2) in enumerate(pieces):
        r = mf.article_rates(b1, b2, 1.0)
        n = steps[i] if steps else max(1, int(math.ceil(d / dt_max - 1e-9)))
        dt = d / n
        for _ in range(n):
            x, xbar = mf.rk4_stages(x, dt, Nn, r)
            I += dt * xbar
        ends.append(x.copy())
    Q = (I[:Nn].sum() - I[Nn:].sum()) / tau / Nn
    return x, Q, ends


def mf_schedule_orbit(x0, Nn, pieces, tol=1e-9, t_max=None, min_periods=3):
    tau = sum(p[0] for p in pieces)
    t_max = max(50 * tau, 2e5) if t_max is None else t_max
    x = np.array(x0, float)
    hist = []
    for per in range(1, int(math.ceil(t_max / tau)) + 1):
        xn, Q, ends = mf_schedule_period(x, Nn, pieces)
        r1 = float(np.max(np.abs(xn - x)))
        hist.append(Q)
        x = xn
        if per >= min_periods and r1 < tol:
            return {"status": "period-tau", "Q": Q, "periods": per, "ends": ends, "x": x, "res": r1}
    st = "period-2" if len(hist) > 4 and abs(hist[-1] - hist[-3]) < 1e-7 and abs(hist[-1] - hist[-2]) > 1e-5 else "not converged"
    return {"status": st, "Q": float(np.mean(hist[-2:])), "periods": per, "ends": ends, "x": x, "res": r1}


def mf_ic(Nn, b0, ic):
    return mf_mod().ic_state(Nn, b0, ic)[0]


def mf_mirror(x, Nn):
    return mf_mod().cp_map(x)


def _mf_task(task):
    kind, db, tau, ic = task
    if kind == "ratchet+":
        pcs = ratchet_pieces(B0, db, tau, 0.25, +1)
    elif kind == "ratchet-":
        pcs = ratchet_pieces(B0, db, tau, 0.25, -1)
    else:
        pcs = inphase_pieces(B0, db, tau)
    x0 = mf_ic(N, B0, "L")
    if ic == "R":
        x0 = mf_mirror(x0, N)
    orb = mf_schedule_orbit(x0, N, pcs, t_max=max(20 * tau, 2e4))
    e = orb["ends"]
    m_ends = [float((v[:N].sum() - v[N:].sum()) / N) for v in e]
    return (kind, db, tau, ic, orb["status"], orb["Q"], m_ends[0], m_ends[-1], orb["periods"])


# ================================================================================================ exact Q_dyn moments, small N (W6)
def exact_q_moments(Nn, pieces):
    """<Q> and <Q^2> of Q = (1/tau) int_period m dt in the periodic state, exactly: augmented generator
    [[L,0,0],[M,L,0],[0,m^T,0]] with M = diag(m): y' = L y + M P, z' = m.y, so <Q^2> = 2 z(tau)/tau^2 and
    <Q> = (1/tau) int m.P (also propagated)."""
    import scipy.sparse as sp
    ex = cr.exact2()
    n1, n2 = cr.state_numbers(Nn)
    m = (n1 - n2) / Nn
    S = 3 ** Nn
    fq = cr.floquet_alpha(Nn, [(d, b1, b2, 1.0, 1.0) for d, b1, b2 in pieces], [0.0])
    v = np.concatenate([fq["P0"], np.zeros(S), [0.0, 0.0]])
    Md = sp.diags(m)
    for d, b1, b2 in pieces:
        L = cr.piece_generator(Nn, b1, b2).tocsr()
        Z = sp.csr_matrix((S, S))
        top = sp.hstack([L, Z, sp.csr_matrix((S, 2))])
        mid = sp.hstack([Md, L, sp.csr_matrix((S, 2))])
        zr = sp.hstack([sp.csr_matrix((1, S)), sp.csr_matrix(m[None, :]), sp.csr_matrix((1, 2))])   # z' = m.y
        wr = sp.hstack([sp.csr_matrix(m[None, :]), sp.csr_matrix((1, S)), sp.csr_matrix((1, 2))])   # w' = m.P
        A = sp.vstack([top, mid, zr, wr]).tocsr()
        v = ex.propagate(A, v, d)
    tau = sum(p[0] for p in pieces)
    return v[-1] / tau, 2 * v[-2] / tau ** 2


# ================================================================================================ stage-9 re-analysis (B.2.2)
def dr_files(Nn):
    """{tau: [paths]} of stage-9 DR3 (N != 200) or DR1 (N = 200), Delta beta = 0.1."""
    pat = f"DR3_N{Nn}_db0.1_tau*_s*.csv" if Nn != 200 else "DR1_N200_db0.1_tau*_s*.csv"
    out = {}
    for p in glob.glob(os.path.join(drv.DATA, pat)):
        tau = float(os.path.basename(p).split("_tau")[1].split("_s")[0])
        out.setdefault(tau, []).append(p)
    return out


def riemann_Q(t, n1, n2, tau, t_warm, Nn):
    """Per-period Riemann mean of m from a series with an integer number of samples per period (aligned)."""
    dt = t[1] - t[0]
    spp = tau / dt
    if abs(spp - round(spp)) > 1e-9 or round(spp) < 2 or abs(((t[0] - t_warm) / dt) - round((t[0] - t_warm) / dt)) > 1e-9:
        return None
    spp = int(round(spp))
    m = (n1 - n2) / Nn
    k0 = int(round((t[0] - t_warm) / dt)) % spp
    m = m[(spp - k0) % spp:]
    P = len(m) // spp
    return m[:P * spp].reshape(P, spp).mean(axis=1), spp


M_STAR = (0.25, 0.16)      # telegraph thresholds in m units; primary 0.25 (tau_res/2 = ACF flip time, W13), 0.16 = stage-8 rule (sensitivity)


def _dr_point(job):
    Nn, tau, paths = job
    qs, sws = [], {th: [] for th in M_STAR}
    spp = None
    for p in paths:
        o = read(p)
        t, n1, n2 = series(o)
        tw = hnum(o, "t_warm")
        r = riemann_Q(t, n1, n2, tau, tw, Nn)
        if r is None:
            return None
        q, spp = r
        qs.append(q)
        for th in M_STAR:
            sws[th].append(switching(t, n1 - n2, tau, tw, th * Nn) if spp % 2 == 0 else None)
    st = qstats(qs, Nn)
    row = {"N": Nn, "tau": tau, "tau_over_N": tau / Nn, "seeds": len(paths), "samples_per_period": spp}
    for k in ("absQ", "Q2", "U", "chi", "C1"):
        row[k], row[k + "_err"] = st[k], st[k + "_err"]
    row["tcorr_periods"], row["groups"] = st["tcorr_periods"], st["groups"]
    for th in M_STAR:
        ps = pool_switch(sws[th]) if spp % 2 == 0 else None
        for k in ("Psw", "Pback"):
            row[f"{k}_m{th:g}"] = ps[k] if ps else np.nan
            row[f"{k}_m{th:g}_err"] = ps[k + "_err"] if ps else np.nan
    return row


def dr_reanalysis(workers=6, tmin_over_N=0.9):
    """B.2.2: Riemann Q_dyn statistics and half-period switching from stage-9 DR3 (N = 50, 100, 300, 400) and
    DR1 (N = 200), Delta beta = 0.1, points with an aligned series of >= 2 samples per period."""
    from multiprocessing import Pool
    jobs = []
    for Nn in (50, 100, 200, 300, 400):
        for tau, paths in sorted(dr_files(Nn).items()):
            if tau / Nn >= tmin_over_N and tau / Nn <= 12.01:
                jobs.append((Nn, tau, sorted(paths)))
    with Pool(workers) as pool:
        rows = [r for r in pool.map(_dr_point, jobs, chunksize=1) if r]
    path = os.path.join(DATA, "WB_dr_reanalysis.csv")
    with open(path, "w", newline="\n") as f:
        f.write(f"# protB.py {VERSION}: B.2.2 re-analysis of stage-9 DR3 (N = 50, 100, 300, 400) and DR1 (N = 200), dbeta = 0.1, "
                "beta0 = 0.275; Q_dyn = Riemann mean of m over each period from the aligned [series]; moments CP-symmetrised; "
                "errors jackknife over seed x block groups; P_sw = P(switch | start disfavoured), Pback = P(switch | start favoured), "
                f"two-threshold telegraph at +-m* N, m* in {M_STAR}\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    return rows


# ================================================================================================ step 2: family tables
def _q_point(job):
    """One (N, db, tau) point of a drive family: exact per-period Q_dyn statistics, switching for both
    thresholds, per-seed mean Q (offset eps_s / N), first-passage times (fine runs)."""
    fam, Nn, db, tau, fine = job
    paths = [os.path.join(DATA, fam.lower(), f"{fam}_N{Nn}_db{db:g}_tau{tau:g}_s{k}.csv") for k in range(N_SEEDS)]
    qs, sws, fpt = [], {th: [] for th in M_STAR}, []
    J = []
    for p in paths:
        o = read(p)
        pp = per_period(o, Nn)
        qs.append(pp["Q"])
        J.append((pp["c1"].sum() + pp["c2"].sum()) / pp["len"].sum())
        t, n1, n2 = series(o)
        tw = hnum(o, "t_warm")
        for th in M_STAR:
            sws[th].append(switching(t, n1 - n2, tau, tw, th * Nn))
        if fine:
            fpt.append(first_passage(t, n1 - n2, tau, tw, M_STAR[0] * Nn))
    st = qstats(qs, Nn)
    row = {"fam": fam, "N": Nn, "dbeta": db, "tau": tau, "tau_over_N": tau / Nn, "periods": st["periods"]}
    for k in ("absQ", "Q2", "U", "chi", "C1"):
        row[k], row[k + "_err"] = st[k], st[k + "_err"]
    row["tcorr_periods"], row["groups"] = st["tcorr_periods"], st["groups"]
    for th in M_STAR:
        ps = pool_switch(sws[th])
        for k in ("Psw", "Pback", "Pall"):
            row[f"{k}_m{th:g}"], row[f"{k}_m{th:g}_err"] = ps[k], ps[k + "_err"]
        row[f"nD_m{th:g}"] = ps["nD"]
    row["meanQ_seeds"] = ";".join(f"{q.mean():.4f}" for q in qs)
    row["J_total"] = float(np.mean(J))
    return row, (np.concatenate(fpt) if fine else None)


def family_table(fam, points, workers=6):
    from multiprocessing import Pool
    jobs = [(fam, Nn, db, tau, fine) for Nn, db, tau, fine in points]
    with Pool(workers) as pool:
        out = pool.map(_q_point, jobs, chunksize=1)
    rows = [r for r, _ in out]
    with open(os.path.join(DATA, f"{fam}_summary.csv"), "w", newline="\n") as f:
        f.write(f"# protB.py {VERSION} {fam}: exact per-period Q_dyn (blocks = periods), CP-symmetrised moments, errors "
                "jackknife over seed x block groups; P_sw = P(switch | start disfavoured), Pback = P(switch | start favoured), "
                f"Pall = unconditional, two-threshold telegraph at +-m* N, m* in {M_STAR}; meanQ_seeds = per-seed mean Q_dyn "
                "(= eps_s / N); J_total = (J1 + J2) exit current\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    with open(os.path.join(DATA, f"{fam}_first_passage.csv"), "w", newline="\n") as f:
        f.write(f"# protB.py {VERSION} {fam}: switch times from the start of halves that start in the disfavoured leg "
                f"(telegraph m* = {M_STAR[0]}), fine series (100 samples per period); inf = no switch in the half\n"
                "N,dbeta,tau,t_switch\n")
        for (fam_, Nn, db, tau, fine), (_, ft) in zip(jobs, out):
            if ft is not None:
                for x in ft:
                    f.write(f"{Nn},{db:g},{tau:g},{x:.6g}\n")
    return rows


# ================================================================================================ E33 kymograph, E40 animation data
STAGE13 = os.path.join(HERE, "..", "13) Two Species C Round", "data")


def sc1_period(tau, db, seed=0):
    """Stage-13 SC1 snapshots of one seed (N = 200): times, configs (M, K, N) and the period chosen by the A.6 rule
    (m(t) closest, rms, to the mean over the seed's periods of m(t), all periods in the lab frame)."""
    o = read(os.path.join(STAGE13, "sc1", f"SC1_db{db:g}_tau{tau}_s{seed}.csv"))
    t, arr = cr.config_array(o)
    K = int(tau // 5)
    M = arr.shape[0] // K
    arr = arr[:M * K].reshape(M, K, -1)
    m = ((arr == 1).sum(axis=2) - (arr == 2).sum(axis=2)) / arr.shape[2]
    mbar = m.mean(axis=0)
    j = int(np.argmin(np.sqrt(((m - mbar) ** 2).mean(axis=1))))
    return t[:M * K].reshape(M, K), arr, j, m


def lab_shock(cfg):
    """Shock position in the lab frame (site 1..N) of configurations (S, N): stage-13 locator on the dominant leg,
    mirrored back for species-2-dominant configurations."""
    d, x, rl, rr = cr.locate(cfg)
    Nn = cfg.shape[1]
    return np.where(d < 0, Nn + 1 - x, x), d


def sc2_average(tau, db):
    """Period-averaged rho1 - rho2 (K_phase = 200, N = 200) over the four SC2 seeds, and the W21 identity check."""
    R, dev = [], 0.0
    for k in range(4):
        o = read(os.path.join(STAGE13, "sc2", f"SC2_db{db:g}_tau{tau}_s{k}.csv"))
        r1, e1, r2, e2, tj = cr.phase_profile(o)
        ph = drv.phase(o)
        dev = max(dev, float(np.max(np.abs(r1.sum(axis=1) - ph["n1"]))), float(np.max(np.abs(r2.sum(axis=1) - ph["n2"]))))
        R.append(r1 - r2)
    return np.mean(R, axis=0), tj, dev


def mf_kymo(tau, db):
    r1, r2, tj = cr.mf_phase_profiles(tau, db, 200)
    return r1 - r2, tj, cr.shock_track(r1), cr.shock_track(r2)


# ================================================================================================ E12, E36 tables
def _jk_mean(qs, nb=10):
    """Mean over all periods of all seeds and its jackknife error over seed x block groups."""
    G = [g for q in qs for g in np.array_split(q, nb)]
    full = float(np.concatenate(qs).mean())
    jm = np.array([np.concatenate(G[:i] + G[i + 1:]).mean() for i in range(len(G))])
    ejk = float(math.sqrt((len(G) - 1) / len(G) * np.sum((jm - jm.mean()) ** 2)))
    sm = [float(np.mean(q)) for q in qs]
    es = float(np.std(sm, ddof=1) / math.sqrt(len(sm))) if len(sm) > 1 else 0.0
    return full, max(ejk, es)                       # project convention: the larger of block and seed errors


def _sched_point(job):
    fam, tag, tau = job
    paths = [os.path.join(DATA, fam.lower(), f"{fam}_N{N}_{tag}_tau{tau:g}_s{k}.csv") for k in range(N_SEEDS)]
    qs, dj, sig, mlow, mhigh = [], [], [], [], []
    for p in paths:
        o = read(p)
        pp = per_period(o, N)
        qs.append(pp["Q"])
        dj.append((pp["c1"] - pp["c2"]) / pp["len"])
        if fam == "IP1":
            t, n1, n2 = series(o)
            tw = hnum(o, "t_warm")
            ok, k = half_index(t, tw, tau)
            st = telegraph(n1 - n2, M_STAR[0] * N)
            ends_low = ok & (k % 2 == 1)                       # end of the low-beta half (first piece)
            ends_high = ok & (k % 2 == 0) & (k > 0)
            sg = st[ends_low].astype(float)
            sig.append(sg)
            mlow.append(np.abs(n1 - n2)[ends_low] / N)
            mhigh.append(np.abs(n1 - n2)[ends_high] / N)
    row = {"fam": fam, "tag": tag, "tau": tau, "tau_over_N": tau / N, "periods": int(sum(len(q) for q in qs))}
    row["R"], row["R_err"] = _jk_mean(qs)
    row["dJ"], row["dJ_err"] = _jk_mean(dj)
    row["R_seeds"] = ";".join(f"{q.mean():.4f}" for q in qs)
    st = qstats(qs, N)
    for k in ("absQ", "U", "chi", "C1"):
        row[k], row[k + "_err"] = st[k], st[k + "_err"]
    if fam == "IP1":
        prods = [g[:-1] * g[1:] for g in sig]
        prods = [p_[(p_ != 0)] for p_ in prods]
        row["C_sigma"], row["C_sigma_err"] = _jk_mean(prods)
        row["m_end_low"], row["m_end_low_err"] = _jk_mean(mlow)
        row["m_end_high"], row["m_end_high_err"] = _jk_mean(mhigh)
    return row


def sched_table(fam, items, workers=6):
    from multiprocessing import Pool
    jobs = [(fam, tag, tau) for tag, tau, _, _ in items]
    with Pool(workers) as pool:
        rows = pool.map(_sched_point, jobs, chunksize=1)
    with open(os.path.join(DATA, f"{fam}_summary.csv"), "w", newline="\n") as f:
        f.write(f"# protB.py {VERSION} {fam}: N = {N}, beta0 = {B0}, {N_SEEDS} seeds; R = <Q_dyn> (raw, not symmetrised), "
                "dJ = <J1 - J2> (exit), errors jackknife over seed x 10 block groups; R_seeds per seed; IP1: C_sigma = <s_j s_j+1> "
                f"of the telegraph state (m* = {M_STAR[0]}) at the ends of consecutive low-beta halves, m_end_low/high = <|m|> at "
                "the end of the low / high half\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    return rows


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "time"
    W = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    fams = {"q1": ("Q1", lambda: drive_family("Q1", q1_points())), "q2": ("Q2", lambda: drive_family("Q2", q2_points())),
            "ip1": ("IP1", lambda: schedule_family("IP1", ip1_items())), "rt1": ("RT1", lambda: schedule_family("RT1", rt1_items()))}
    if cmd == "time":
        tasks = {"Q1_db0.05_tau3000_fine": drive_family("Q1", [(N, 0.05, 3000, True)])[0],
                 "Q2_N400_tau4800": drive_family("Q2", [(400, 0.1, 4800, False)])[0],
                 "IP1_db0.1_tau3000": schedule_family("IP1", [("ip0.1", 3000, inphase_pieces(B0, 0.1, 3000), False)])[0],
                 "RT1_tau3000": schedule_family("RT1", [("p0.25s+", 3000, ratchet_pieces(B0, 0.1, 3000, 0.25), False)])[0]}

        def one(kv):
            k, (nm, args) = kv
            t0 = time.time()
            p = os.path.join(DATA, "timing", k + ".csv")
            run_file(args, p)
            return k, time.time() - t0, os.path.getsize(p) / 1e6
        with ThreadPoolExecutor(max_workers=W) as pool:
            for k, s, mb in pool.map(one, tasks.items()):
                print(f"{k}: wall {s:.1f} s, file {mb:.1f} MB")
    elif cmd == "mf":
        from multiprocessing import Pool
        tasks = [("ratchet+", 0.1, t, ic) for t in Q1_TAUS for ic in ("L", "R")] + \
                [("inphase", db, t, "L") for db in Q1_DB for t in Q1_TAUS]
        t0 = time.time()
        with Pool(W) as pool:
            rows = pool.map(_mf_task, tasks, chunksize=1)
        with open(os.path.join(DATA, "WB_predictions.csv"), "w", newline="\n") as f:
            f.write(f"# protB.py {VERSION}: B.2.3 mean-field periodic orbits (stage-11 lattice MF, RK4 dt <= 0.1) for general schedules, "
                    f"N = {N}, beta0 = {B0}; ratchet+ = duty cycle p = 0.25 (strong short push to species 1); IC L = static species-1 "
                    "state, R = its CP mirror; Q_over_N = period integral of m; m_first_end, m_last_end = m at the end of the first / last "
                    f"piece; t_max = max(20 tau, 2e4); wall {time.time() - t0:.0f} s\n"
                    "kind,dbeta,tau,tau_over_N,ic,status,Q_over_N,m_first_end,m_last_end,periods\n")
            for k, db, tau, ic, st, q, m1, m2, per in rows:
                f.write(f"{k},{db},{tau},{tau / N:.3f},{ic},{st},{q:.6g},{m1:.6g},{m2:.6g},{per}\n")
        print("MF:", len(rows), "orbits, wall", round(time.time() - t0), "s")
    elif cmd in ("t1", "t2"):
        fam = "Q1" if cmd == "t1" else "Q2"
        t0 = time.time()
        rows = family_table(fam, q1_points() if cmd == "t1" else q2_points(), W)
        print(f"{fam} table: {len(rows)} points, wall {time.time() - t0:.0f} s")
    elif cmd in ("t3", "t4"):
        fam = "IP1" if cmd == "t3" else "RT1"
        t0 = time.time()
        rows = sched_table(fam, ip1_items() if cmd == "t3" else rt1_items(), W)
        print(f"{fam} table: {len(rows)} points, wall {time.time() - t0:.0f} s")
    elif cmd == "dr":
        t0 = time.time()
        rows = dr_reanalysis(W)
        print(f"DR re-analysis: {len(rows)} points, wall {time.time() - t0:.0f} s")
    elif cmd == "all":
        t0 = time.time()
        rs = [(fam, r) for fam, mk in fams.values() for r in mk()]
        # one pool for all families (core first): subdir per family via the run name prefix
        by = {}
        for fam, r in rs:
            by.setdefault(fam, []).append(r)
        import threading
        ths = []
        n = 0
        for fam in ("Q1", "Q2", "IP1", "RT1"):
            n += execute(by[fam], fam.lower(), W)
            print(f"{fam} done, wall {time.time() - t0:.0f} s", flush=True)
        print(f"all: {len(rs)} runs ({n} started), wall {time.time() - t0:.0f} s")
    elif cmd in fams:
        fam, mk = fams[cmd]
        rs = mk()
        t0 = time.time()
        n = execute(rs, fam.lower(), W)
        print(f"{fam}: {len(rs)} runs ({n} started), wall {time.time() - t0:.0f} s")
