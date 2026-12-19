"""driven.py - stage 9: two-species TASEP at large N under the periodic drive. Run driver and
analysis library.

Specification: DRIVEN_2SPECIES.md (runs DR1-DR8 Part C, analysis Part F, copies Part G, names
Part H) and DRIVEN_FIGURES.md. One C program: every run calls the folder-6 binary
"../6) Two-Species BKL Monte Carlo/tasep2(.exe)" (built by build.bat there) by relative path.
The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 code (the
user's decision, Part G; checked byte for byte by test D4): never edit them here.

  python driven.py DR6           run (missing or stale) files of one family
  python driven.py DR6 --list    only list the runs
  python driven.py DR6 --force   rerun existing files in place

Run the analysis (and the test and figure scripts that import this module) with a python.org
install or in the cloud, not in Spyder's runtime Python (project rules section 3).
Every run file gets driver header lines on top of the tasep2 header (copied run_one):
  # driver = ... <VERSION>, # tasep2_c_sha256 = <hash of tasep2.c> (test D3), # run_args, # build
"""

import hashlib
import importlib.util
import math
import os
import platform
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
STAGE6 = os.path.join(HERE, "..", "6) Two-Species BKL Monte Carlo")
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
STAGE8 = os.path.join(HERE, "..", "8) Two Species Large N")
EXT = ".exe" if os.name == "nt" else ""
EXE = os.path.join(STAGE6, "tasep2" + EXT)                 # teaching version (all runs)
EXE_PLAIN = os.path.join(STAGE6, "tasep2_plain" + EXT)     # compact version (B18 identity)
MT_TEST = os.path.join(STAGE6, "mt_test" + EXT)            # test B1
TASEP2_C = os.path.join(STAGE6, "tasep2.c")
DATA = os.path.join(HERE, "data")

# Seeds of this stage start at 900 000 (Part C); one block of 1000 per family, "D" for tests.
SEED0 = {"DR1": 900000, "DR2": 901000, "DR3": 902000, "DR4": 903000, "DR5": 904000,
         "DR6": 905000, "DR7": 906000, "DR8": 907000, "D": 908000}
N_SEEDS = 2
B0 = 0.275                        # working point beta0 ([YY] Sec. III)
K_PHASE = 100                     # phase points t_i = i tau / 100


# =============================================================================
# Copied verbatim from stage 8 (Part G; test D4)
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


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function seeds; do not edit here
def seeds(family, k0=0, n=N_SEEDS):
    return [SEED0[family] + k0 + k for k in range(n)]
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function inits; do not edit here
def inits(n=N_SEEDS):
    """Every family has at least one all1 and one all2 run (test L22): seed 3 all1, seed 4 all2."""
    return ["empty"] * (n - 2) + ["all1", "all2"]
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


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function profile_blocks; do not edit here
def profile_blocks(out):
    """[profile_blocks] as two B x N arrays (rho1, rho2), one row per equal-time block."""
    N = int(hval(out, "N"))
    cols, rows = out["profile_blocks"]
    i1 = [cols.index(f"rho1_{i}") for i in range(1, N + 1)]
    i2 = [cols.index(f"rho2_{i}") for i in range(1, N + 1)]
    a = np.array([[float(r[j]) for j in i1 + i2] for r in rows])
    return a[:, :N], a[:, N:]
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function series; do not edit here
def series(out):
    """(t, n1, n2) of the [series] section."""
    s = table(out, "series")
    return s[:, 0], s[:, 1], s[:, 2]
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


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function pooled_p; do not edit here
def pooled_p(outs):
    Ps, Es = zip(*[p_matrix(o) for o in outs])
    return pool(np.array(Ps), np.array(Es), [hval(o, "T") for o in outs])
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function pooled_profile; do not edit here
def pooled_profile(outs):
    """(rho1, rho2) each as (mean, err_blocks, err_seeds)."""
    pr = [profile(o) for o in outs]
    w = [hval(o, "T") for o in outs]
    r1 = pool([p[0] for p in pr], [p[1] for p in pr], w)
    r2 = pool([p[2] for p in pr], [p[3] for p in pr], w)
    return r1, r2
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function hpd_region; do not edit here
def hpd_region(p, mass, smooth=0.0):
    """Smallest set of cells, in order of decreasing p (or of p smoothed with a Gaussian of
    `smooth` cells, outline selection only), whose UNSMOOTHED probability reaches `mass`.
    Returns (mask, enclosed mass)."""
    N = p.shape[0] - 1
    reach = np.add.outer(np.arange(N + 1), np.arange(N + 1)) <= N
    key = p
    if smooth > 0:
        from scipy.ndimage import gaussian_filter
        key = gaussian_filter(p, smooth, mode="constant")
    key = np.where(reach, key, -np.inf).ravel()
    order = np.argsort(-key, kind="stable")
    cum = np.cumsum(p.ravel()[order])
    k = int(np.searchsorted(cum, mass * cum[-1])) + 1
    mask = np.zeros(p.size, bool)
    mask[order[:k]] = True
    mask = mask.reshape(p.shape)
    return mask, float(p[mask].sum())
# END COPY


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function components; do not edit here
def components(mask):
    """4-connected components: list of dicts with n1 and n2 extents and cell counts."""
    from scipy.ndimage import label
    lab, n = label(mask)                         # default structure = 4-connectivity
    out = []
    for k in range(1, n + 1):
        a, b = np.nonzero(lab == k)
        out.append({"n1": (int(a.min()), int(a.max())), "n2": (int(b.min()), int(b.max())),
                    "cells": int(a.size)})
    out.sort(key=lambda c: -c["cells"])
    return out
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


# BEGIN COPY from "8) Two Species Large N/largeN.py" v1.3, function p_plus; do not edit here
def p_plus(p):
    """P_+(n1) = sum_{n2 < n1} p(n1, n2): time weight of each conditioned curve."""
    return np.tril(p, -1).sum(axis=1)
# END COPY


# =============================================================================
# Runs of this stage (new code): names of Part H, drive and schedule runs
# =============================================================================

def drive_run(family, N, dbeta, tau, seed, init="empty", periods=2000, warm=20, blocks=20,
              opts=(), exe=None, name=None):
    """Square-wave run ([YY] Eq. 1, --drive B0 dbeta tau); name Part H:
    <family>_N<N>_db<dbeta>_tau<tau>_s<seed>[_<init>]. The positional beta1, beta2, t_warm, T
    of tasep2 are unused under a drive (KMC_2SPECIES Part J) and passed as B0, B0, 0, 0."""
    if name is None:
        name = f"{family}_N{N}_db{fmt(dbeta)}_tau{fmt(tau)}_s{seed}"
        name += f"_{init}" if init != "empty" else ""
    o = ("--drive", B0, dbeta, tau, "--periods", periods, "--warm-periods", warm,
         "--blocks", blocks, "--phase-bins", K_PHASE) + tuple(opts)
    return Run(family, N, B0, 0.0, 0.0, seed, init=init, opts=o, exe=exe, name=name)


def schedule_text(pieces):
    """'d1:b1:b2,d2:b1:b2,...' with every number in round-trip precision (repr)."""
    return ",".join(":".join(repr(float(x)) for x in p) for p in pieces)


def schedule_run(family, N, tau, pieces, tag, seed, init="empty", periods=2000, warm=20,
                 blocks=20, opts=(), exe=None, name=None):
    """Piecewise-constant drive (--schedule tau pieces, DRIVEN_2SPECIES B.3); `tag` names the
    schedule in the file name: <family>_N<N>_<tag>_tau<tau>_s<seed>[_<init>]."""
    if name is None:
        name = f"{family}_N{N}_{tag}_tau{fmt(tau)}_s{seed}" + (f"_{init}" if init != "empty" else "")
    o = ("--schedule", tau, schedule_text(pieces), "--periods", periods, "--warm-periods", warm,
         "--blocks", blocks, "--phase-bins", K_PHASE) + tuple(opts)
    return Run(family, N, B0, 0.0, 0.0, seed, init=init, opts=o, exe=exe, name=name)


def inits_dr():
    """Part C: two seeds per point, initial configurations empty and all1 (new code; the copied
    inits(2) of stage 8 would give all1, all2)."""
    return ["empty", "all1"]


def square_pieces(dbeta, tau):
    """The schedule that --drive B0 dbeta tau builds (same doubles: B0 - dbeta, B0 + dbeta)."""
    return [(tau / 2, B0 - dbeta, B0 + dbeta), (tau / 2, B0 + dbeta, B0 - dbeta)]


def strobe_quarters(tau):
    """t = 0, tau/4, tau/2, 3 tau/4 (= phase points i = 0, 25, 50, 75; D6, D7, D8)."""
    return [0.0, tau / 4, tau / 2, 3 * tau / 4]


def strobe_opt(times):
    return ("--strobe-times", ",".join(repr(float(t)) for t in times))


# ---- DR6: validation at N = 6 (tests D6-D8, D10-D13) ------------------------------------------
DR6_TAUS = (10, 30, 60, 120)         # D8 = B10 (E.4 table); D6, D7, D12 at 30 and 120
DR6_PERIODS = {10: 400000, 30: 200000, 60: 200000, 120: 100000}
DR6_BLOCKS = 100
PULSE_N6 = [(10.0, 0.535, B0), (110.0, B0, B0)]     # D10: tau = 120, pulse 10 of 120
FLAT_N6 = [(10.0, B0, B0), (110.0, B0, B0)]         # D11: beta1 pulse = beta0
PULSE_TIMES_N6 = [0.0, 5.0, 10.0, 15.0, 40.0, 90.0]  # D10: 6 times (in, at the end of, after the pulse)
DR6_PULSE_PERIODS = 100000


def dr6_runs():
    s0 = SEED0["DR6"]
    runs = [drive_run("DR6", 6, 0.1, tau, s0 + k, periods=DR6_PERIODS[tau], blocks=DR6_BLOCKS,
                      opts=strobe_opt(strobe_quarters(tau)) + ("--cond", "--series", 0))
            for k, tau in enumerate(DR6_TAUS)]
    runs.append(schedule_run("DR6", 6, 120.0, PULSE_N6, "pulse0.535", s0 + 10,
                             periods=DR6_PULSE_PERIODS, blocks=DR6_BLOCKS,
                             opts=strobe_opt(PULSE_TIMES_N6) + ("--cond", "--series", 0)))
    # D11: beta1 pulse = beta0 against a static run; both with 200 profile blocks for T^2
    runs.append(schedule_run("DR6", 6, 120.0, FLAT_N6, "pulse0.275", s0 + 11,
                             periods=DR6_PULSE_PERIODS, blocks=DR6_BLOCKS,
                             opts=strobe_opt([0.0, 60.0]) + ("--profile-blocks", 200, "--series", 0)))
    T = DR6_PULSE_PERIODS * 120.0
    runs.append(Run("DR6", 6, B0, 1e3, T, s0 + 12, opts=("--profile-blocks", 200, "--series", 0),
                    name=f"DR6_N6_static_b{fmt(B0)}_s{s0 + 12}"))
    return runs


# ---- run lengths of Part C ----------------------------------------------------------------------
WARM_T, RUN_T, MIN_WARM_P, MIN_RUN_P, BLOCKS = 5e4, 2e6, 20, 2000, 20


def drive_lengths(N, tau, blocks=BLOCKS):
    """Part C: warm-up >= 20 periods and >= 5e4 time units; run >= 2000 periods and
    >= 2e6 N/200 time units, rounded up to a multiple of the blocks. Returns (warm, periods)."""
    warm = max(MIN_WARM_P, math.ceil(WARM_T / tau - 1e-9))
    periods = max(MIN_RUN_P, math.ceil(RUN_T * N / 200 / tau - 1e-9))
    return warm, blocks * math.ceil(periods / blocks)


LONG_FACTOR, LONG_SEEDS = 10, 4
# single seeds rerun with more periods (user, 2026-12-01): D14 outlier tau = 120 seed 900010
SEED_FACTOR = {("DR1", 120.0, 900010): 3}
EXTRA_SEEDS = {("DR1", 540.0): 6, ("DR2", 2380.0): 6}   # D15b follow-up 2026-12-02: 3x the seeds


def long_point(N, tau):
    """Long-correlation points (user review, 2026-11-30): N = 200 at tau = 1000-1600 and
    N = 300, 400 at tau/N = 2.5-4 get 10x the periods and 4 seeds (the D14/D15 failures and
    the TD6 spikes come from slow lobe flips there)."""
    return (N == 200 and 1000 - 1e-9 <= tau <= 1600 + 1e-9) or \
           (N in (300, 400) and 2.5 - 1e-9 <= tau / N <= 4 + 1e-9)


def drive_family(family, N, dbeta, taus, opts=("--series", 20000)):
    """Two seeds per tau point (inits empty, all1), seeds SEED0[family] + 2 k + j; at the
    long-correlation points 10x the periods and two more seeds (empty, all1), seeds
    SEED0[family] + 500 + 2 k + (j - 2). File names as before (the reruns overwrite)."""
    runs = []
    for k, tau in enumerate(taus):
        warm, periods = drive_lengths(N, tau)
        n_seeds = EXTRA_SEEDS.get((family, float(tau)), 2)
        if long_point(N, tau):
            periods, n_seeds = LONG_FACTOR * periods, LONG_SEEDS
        for j in range(n_seeds):
            ini = inits_dr()[j % 2]
            seed = SEED0[family] + 2 * k + j if j < 2 else SEED0[family] + 500 + 2 * k + (j - 2)
            f = SEED_FACTOR.get((family, float(tau), seed), 1)
            runs.append(drive_run(family, N, dbeta, tau, seed, init=ini, periods=f * periods,
                                  warm=warm, opts=opts))
    return runs


# ---- DR5: tau -> 0 limit (D17); DR7: tau -> infinity limit, static asymmetric states (D18) -------
DR5_TAUS = (0.5, 1, 2, 5, 10)
DR7_POINTS = [(0.175, 0.375), (0.225, 0.325)]     # (beta1, beta2) = (B0 -+ dbeta) for dbeta = 0.1, 0.05
DR7_T, DR7_WARM = 2e7, 1e5


def dr5_runs():
    return drive_family("DR5", 200, 0.1, DR5_TAUS)


def dr7_runs():
    out = []
    for p, (b1, b2) in enumerate(DR7_POINTS):
        for k, ini in enumerate(inits(5)):         # 5 seeds: 3 empty, all1, all2 (as stage 8)
            out.append(Run("DR7", 200, b1, DR7_WARM, DR7_T, SEED0["DR7"] + 10 * p + k, b2=b2,
                           init=ini, opts=("--series", 20000, "--profile-blocks", 20)))
    return out


# ---- DR1-DR4, DR8 (Part C table) ---------------------------------------------------------------
LETTERS = {"A": 140, "B": 190, "C": 300, "D": 610, "E": 2900}   # [YY] Fig. 4 (on the grid exactly)
FIG7_TAUS = (500, 1000, 2000, 3000, 4000, 5000)


def grid(*ranges, extra=()):
    """Union of arange(lo, hi + step/2, step) ranges and extra points, sorted, as ints/floats."""
    pts = {round(x, 6) for lo, hi, st in ranges for x in np.arange(lo, hi + st / 2, st)}
    pts |= {float(x) for x in extra}
    return sorted(int(x) if float(x).is_integer() else float(x) for x in pts)


DR1_TAUS = grid((20, 2000, 20), (2500, 10000, 500), extra=LETTERS.values())
DR2_TAUS = grid((20, 3500, 20), (4000, 10000, 500), extra=LETTERS.values())
DR3_NS = (50, 100, 300, 400)
DR3_TAU_N = [0.125 * k for k in range(1, 81)]                    # tau/N = 0.125 ... 10
DR4_PERIODS = 20000
DR8_TAUS, DR8_PERIODS, DR8_DT = (2000, 5000), 60, 2.0            # T/K <= 2 over >= 50 periods


def dr1_runs():
    return drive_family("DR1", 200, 0.1, DR1_TAUS)


def dr2_runs():
    return drive_family("DR2", 200, 0.05, DR2_TAUS)


def dr3_runs():
    runs = []
    for N in DR3_NS:
        taus = [N * x for x in DR3_TAU_N]
        runs += [r for r in drive_family("DR3", N, 0.1, taus)]
    return runs


def dr4_runs():
    runs = []
    for k, tau in enumerate(LETTERS.values()):
        warm, _ = drive_lengths(200, tau)
        for j, ini in enumerate(inits_dr()):
            runs.append(drive_run("DR4", 200, 0.1, tau, SEED0["DR4"] + 2 * k + j, init=ini,
                                  periods=DR4_PERIODS, warm=warm,
                                  opts=strobe_opt(strobe_quarters(tau)) + ("--series", 20000)))
    return runs


def dr8_runs():
    runs = []
    for k, tau in enumerate(DR8_TAUS):
        warm, _ = drive_lengths(200, tau)
        K = int(round(DR8_PERIODS * tau / DR8_DT))
        for j, ini in enumerate(inits_dr()):
            runs.append(drive_run("DR8", 200, 0.1, tau, SEED0["DR8"] + 2 * k + j, init=ini,
                                  periods=DR8_PERIODS, warm=warm, opts=("--series", K)))
    return runs


def dt_runs():
    """Test runs of E.3 (seeds SEED0["D"] + 100 ...): D19 warm-up doubled at tau = 610, 2900;
    D20 run length doubled at tau = 300, 610 (2 seeds each, empty and all1); D22 init all2 at
    tau = 2900. Names <test>_N200_db0.1_tau<tau>_s<seed>[_<init>]."""
    runs, s = [], SEED0["D"] + 100
    for test, taus, wf, pf in (("D19", (610, 2900), 2, 1), ("D20", (300, 610), 1, 2)):
        for tau in taus:
            warm, periods = drive_lengths(200, tau)
            for ini in inits_dr():
                runs.append(drive_run(test, 200, 0.1, tau, s, init=ini, periods=pf * periods,
                                      warm=wf * warm, opts=("--series", 20000)))
                s += 1
    warm, periods = drive_lengths(200, 2900)
    runs.append(drive_run("D22", 200, 0.1, 2900, s, init="all2", periods=periods, warm=warm,
                          opts=("--series", 20000)))
    return runs


D14A_TAUS = {"DR1": (120, 140, 300, 340, 610, 1000, 1300, 1820, 2000, 2900, 5000),
             "DR2": (140, 300, 610, 1000, 1120, 1780, 2000, 2340, 2380, 2580, 2880, 3060, 3080, 5000)}


def d14a_runs():
    """D14 follow-up (user, 2026-11-30): the same runs as DR1 / DR2 (same seed, init, periods,
    warm-up, hence the same trajectory) at selected tau, with up to 400 blocks (the largest
    divisor of the periods <= 400) so that the period-to-period autocorrelation of A1 + A2
    can be measured; --series 0. Names D14A_<original name>."""
    out = []
    for fam, taus in D14A_TAUS.items():
        for r in FAMILIES[fam]():
            a = r.args
            tau = float(a[a.index("--drive") + 3])
            if tau not in [float(t) for t in taus]:
                continue
            periods, warm = int(a[a.index("--periods") + 1]), int(a[a.index("--warm-periods") + 1])
            B = max(d for d in range(1, 401) if periods % d == 0)
            db = float(a[a.index("--drive") + 2])
            out.append(drive_run("D14A", 200, db, tau, r.seed, init=r.init, periods=periods,
                                 warm=warm, blocks=B, opts=("--series", 0), name="D14A_" + r.name))
    return out


FAMILIES = {"DR1": dr1_runs, "DR2": dr2_runs, "DR3": dr3_runs, "DR4": dr4_runs, "DR5": dr5_runs,
            "D14A": d14a_runs,
            "DT": dt_runs,
            "DR6": dr6_runs, "DR7": dr7_runs, "DR8": dr8_runs}


# =============================================================================
# Background batch with end markers in the system temp folder (user rule, 2026-11-29)
# =============================================================================

EVENTS_PER_TIME = 0.24           # events per unit time per site (Part C: 48 at N = 200)
EVENTS_PER_S = 5.0e6             # one process of the PC build, 18 workers busy (measured 2026-11-30: PR runs)


def run_cost(r):
    """Estimated events of a run: 0.24 N (t_warm + T), or periods tau for a drive."""
    a = r.args
    if "--drive" in a or "--schedule" in a:
        k = a.index("--drive") + 3 if "--drive" in a else a.index("--schedule") + 1
        tau = float(a[k])
        t = tau * (int(a[a.index("--periods") + 1]) + int(a[a.index("--warm-periods") + 1]))
    else:
        t = r.t_warm + r.T
    return EVENTS_PER_TIME * r.N * t


def batch_estimate(runs, workers):
    """Wall-time estimate in seconds: the longest run or the total over the workers."""
    c = [run_cost(r) / EVENTS_PER_S for r in runs]
    return max(max(c, default=0.0), sum(c) / workers)


def batch(runs, marker_dir, workers=None):
    """Run every missing or stale file of `runs` in parallel. Markers (never in the repository):
    batch_status.txt (plan, estimated finish) before the start, one batch_log.txt line per
    finished run (name, exit code, wall s), batch_FAILED.txt at once for a non-zero exit code
    (the batch continues), batch_DONE.txt at the end (runs, non-zero exit codes, wall)."""
    import threading
    import time
    from datetime import datetime, timedelta
    os.makedirs(marker_dir, exist_ok=True)
    for f in ("batch_status.txt", "batch_log.txt", "batch_DONE.txt", "batch_FAILED.txt"):
        if os.path.exists(os.path.join(marker_dir, f)):
            os.remove(os.path.join(marker_dir, f))
    todo = [r for r in runs if not is_current(r)]
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    est = batch_estimate(todo, workers)
    t0 = time.time()
    with open(os.path.join(marker_dir, "batch_status.txt"), "w") as f:
        f.write(f"start {datetime.now():%Y-%m-%d %H:%M:%S} (PC local time); {len(todo)} runs to make, "
                f"{len(runs) - len(todo)} current (reused); {workers} workers; estimated wall "
                f"{est / 60:.0f} min, finish about {datetime.now() + timedelta(seconds=est):%H:%M}\n")
        for r in runs:
            f.write(f"{r.name} {'(current)' if r not in todo else ''} {' '.join(r.args)}\n")
    lock, bad = threading.Lock(), []

    def one(r):
        s = time.time()
        try:
            run_one(r)
            code = 0
        except subprocess.CalledProcessError as e:
            code = e.returncode
        except Exception:                        # e.g. a missing binary: recorded, not raised
            code = -1
        with lock:
            with open(os.path.join(marker_dir, "batch_log.txt"), "a") as f:
                f.write(f"{r.name} exit {code} wall {time.time() - s:.1f} s\n")
            if code:
                bad.append(r.name)
                with open(os.path.join(marker_dir, "batch_FAILED.txt"), "a") as f:
                    f.write(f"{r.name} exit {code}\n")

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one, todo))
    with open(os.path.join(marker_dir, "batch_DONE.txt"), "w") as f:
        f.write(f"runs {len(todo)}, non-zero exit codes {len(bad)}, total wall "
                f"{time.time() - t0:.0f} s\n")
    return bad


# =============================================================================
# Reading the drive sections (new code; Part F)
# =============================================================================

def phase(out):
    """[phase] as a dict of arrays: i, t, n1, n1_err, n2, n2_err, var1, ... (stroboscopic),
    n1_bin, ... (binned)."""
    cols, rows = out["phase"]
    a = np.array([[float(x) for x in r] for r in rows])
    return {c: a[:, k] for k, c in enumerate(cols)}


def phase_summary(out, estimator="stroboscopic"):
    """[phase_summary] row of one estimator: spread, spread_err, A1, A1_err, A2, A2_err,
    crossings, cross_i1, cross_i2 (floats)."""
    cols, rows = out["phase_summary"]
    for r in rows:
        if r[0] == estimator:
            return {c: float(v) for c, v in zip(cols[1:], r[1:])}
    raise KeyError(estimator)


def strobe_times(out):
    """The strobe instants t_j of a run (header 'strobe_times')."""
    return [float(x) for x in out["header"]["strobe_times"].split()[0].split(",")]


def strobe_p(out):
    """{j: (t_j, P, E, C)}: [strobe_p] as (N+1) x (N+1) arrays of probability, block error and
    count; cells never visited have P = C = 0 and E = nan (no block estimate)."""
    N = int(hval(out, "N"))
    res = {}
    for j, t in enumerate(strobe_times(out)):
        res[j] = (t, np.zeros((N + 1, N + 1)), np.full((N + 1, N + 1), np.nan),
                  np.zeros((N + 1, N + 1)))
    for r in out["strobe_p"][1]:
        j, a, b = int(r[0]), int(r[2]), int(r[3])
        res[j][3][a, b], res[j][1][a, b], res[j][2][a, b] = float(r[4]), float(r[5]), float(r[6])
    return res


def strobe_cond(out):
    """{(j, n1): (rho(1..N), err(1..N))} from [strobe_cond]."""
    N = int(hval(out, "N"))
    res = {}
    for r in out["strobe_cond"][1]:
        key, i = (int(r[0]), int(r[2])), int(r[3])
        if key not in res:
            res[key] = (np.full(N, np.nan), np.full(N, np.nan))
        res[key][0][i - 1], res[key][1][i - 1] = float(r[4]), float(r[5])
    return res


def p_blocks(out):
    """[profile_blocks] p(n1, n2) of every block (N <= 8): B x C array over the reachable cells
    in the order n1 = 0..N, n2 = 0..N - n1, and the list of cells."""
    N = int(hval(out, "N"))
    cols, rows = out["profile_blocks"]
    cells = [(a, b) for a in range(N + 1) for b in range(N + 1 - a)]
    idx = [cols.index(f"p_{a}_{b}") for a, b in cells]
    return np.array([[float(r[k]) for k in idx] for r in rows]), cells


# =============================================================================
# Exact small-N references (stage 5, read in place)
# =============================================================================

_MODS = {}


def load(name, path):
    if name not in _MODS:
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _MODS[name] = mod
    return _MODS[name]


def exact2():
    return load("tasep2_exact", os.path.join(STAGE5, "tasep2_exact.py"))


def config_counts(N):
    """n1(c), n2(c) of every configuration c of the stage-5 encoding."""
    tau = exact2().site_values(N)
    return (tau == 1).sum(axis=1), (tau == 2).sum(axis=1)


def joint_from_configs(P, N):
    """p(n1, n2) = sum of P(c) over the configurations with those numbers ((N+1) x (N+1))."""
    n1, n2 = config_counts(N)
    out = np.zeros((N + 1, N + 1))
    np.add.at(out, (n1, n2), P)
    return out


def exact_schedule(N, pieces, times):
    """Exact periodic P(n1, n2, t_j) of a schedule (floquet_schedule of folder 5) and the
    Floquet dict itself."""
    F = exact2().floquet_schedule(N, pieces, times)
    return [joint_from_configs(P, N) for P in F["P_t"]], F


def exact_cond_at(P, N):
    """Exact rho_{n1}(i) = <[tau_i = 1] | n1, n1 > n2> of a distribution P(c): {n1: rho}."""
    tau = exact2().site_values(N)
    is1 = tau == 1
    n1, n2 = is1.sum(1), (tau == 2).sum(1)
    res = {}
    for a in range(1, N + 1):
        sel = (n1 == a) & (n2 < a)
        w = P[sel].sum()
        if w > 0:
            res[a] = P[sel] @ is1[sel] / w
    return res


# =============================================================================
# Analysis of the drive families (new code; Part F)
# =============================================================================

_READ = {}


HEAVY = ("series", "p_joint", "p_folded", "profile_blocks", "blocks", "cond", "config", "profile")


def out_of(path):
    """Parsed run file, cached (files are read, never made, by the analysis). For drive runs the
    large sections the analysis never uses are dropped after parsing (memory: about 1500 files
    are read; review 2026-11-30); static runs keep p_joint, DR8 keeps its series."""
    if path not in _READ:
        o = read_output(path)
        if "tau" in o["header"]:
            keep = {"series"} if os.path.basename(path).startswith("DR8_") else set()
            for k in HEAVY:
                if k not in keep:
                    o.pop(k, None)
        else:
            for k in ("series", "p_folded", "profile_blocks", "cond", "config"):
                o.pop(k, None)
        _READ[path] = o
    return _READ[path]


def drive_key(o):
    return int(hval(o, "N")), hval(o, "dbeta"), hval(o, "tau")


def points(runs):
    """{(N, dbeta, tau): [outputs]} of the run files of a family (missing files skipped)."""
    res = {}
    for r in runs:
        if os.path.exists(r.path):
            o = out_of(r.path)
            res.setdefault(drive_key(o), []).append(o)
    return dict(sorted(res.items()))


def point_row(outs):
    """Pooled quantities of one tau point (equal periods per seed): spread and mean lobe area
    |A| = (|A1| + |A2|) / 2 with block (jackknife) and seed errors; per seed A1 + A2 and the
    crossings for D14, D15."""
    s = [phase_summary(o) for o in outs]
    sp, sp_b, sp_s = pool([x["spread"] for x in s], [x["spread_err"] for x in s])
    ok = [x for x in s if x["crossings"] == 2 and np.isfinite(x["A1_err"]) and np.isfinite(x["A2_err"])]
    a = [0.5 * (abs(x["A1"]) + abs(x["A2"])) for x in ok]          # seeds with two crossings
    ae = [0.5 * math.hypot(x["A1_err"], x["A2_err"]) for x in ok]
    A, A_b, A_s = pool(a, ae) if ok else (np.nan, np.nan, np.nan)
    o = outs[0]
    return {"N": int(hval(o, "N")), "dbeta": hval(o, "dbeta"), "tau": hval(o, "tau"),
            "seeds": len(outs), "periods": int(hval(o, "periods")),
            "warm": int(hval(o, "warm_periods")), "events": float(np.mean([stat(x, "events") for x in outs])),
            "spread": float(sp), "spread_err_b": float(sp_b), "spread_err_s": float(sp_s),
            "A": float(A), "A_err_b": float(A_b), "A_err_s": float(A_s),
            "A1": [x["A1"] for x in s], "A2": [x["A2"] for x in s],
            "A1_err": [x["A1_err"] for x in s], "A2_err": [x["A2_err"] for x in s],
            "crossings": [int(x["crossings"]) for x in s],
            "cross": [(int(x["cross_i1"]), int(x["cross_i2"])) for x in s]}


def spread_table(runs):
    return [point_row(v) for v in points(runs).values()]


def err_tot(row, q="spread"):
    """Error used for comparisons: the larger of the block and the seed-scatter error."""
    e_s = row[f"{q}_err_s"]
    return max(row[f"{q}_err_b"], e_s if np.isfinite(e_s) else 0.0)


def extremum(tau, y, err, near, kind, window=80.0, n_boot=4000, seed=12345):
    """Extremum of y(tau) near `near`: the grid extremum (min or max) within +-window, a
    parabola through it and its two neighbours on each side (5 points), vertex position and
    value; errors by a parametric bootstrap of y with its errors. Returns
    (tau*, err, y*, err, grid tau of the extremum)."""
    tau, y, err = map(np.asarray, (tau, y, err))
    sel = np.where(np.abs(tau - near) <= window)[0]
    k = sel[np.argmin(y[sel]) if kind == "min" else np.argmax(y[sel])]
    k = min(max(k, 2), len(tau) - 3)
    idx = np.arange(k - 2, k + 3)

    def vertex(yy):
        c = np.polyfit(tau[idx] - tau[k], yy, 2)
        if c[0] == 0:
            return np.nan, np.nan
        x = -c[1] / (2 * c[0])
        return tau[k] + x, np.polyval(c, x)

    t0, y0 = vertex(y[idx])
    rng = np.random.default_rng(seed)
    bs = np.array([vertex(y[idx] + err[idx] * rng.standard_normal(5)) for _ in range(n_boot)])
    bs = bs[np.isfinite(bs).all(1)]
    # robust spread: half the 16-84 % interval (a flat top makes a few vertices run far away)
    hw = lambda v: float(0.5 * (np.percentile(v, 84) - np.percentile(v, 16)))
    return float(t0), hw(bs[:, 0]), float(y0), hw(bs[:, 1]), float(tau[k])


def loop(outs):
    """Pooled stroboscopic loop <n1>(t_i), <n2>(t_i) with errors (mean over seeds)."""
    ph = [phase(o) for o in outs]
    m1 = np.mean([p["n1"] for p in ph], 0)
    m2 = np.mean([p["n2"] for p in ph], 0)
    e1 = np.sqrt(np.sum([p["n1_err"] ** 2 for p in ph], 0)) / len(ph)
    e2 = np.sqrt(np.sum([p["n2_err"] ** 2 for p in ph], 0)) / len(ph)
    return m1, e1, m2, e2


def pooled_strobe(outs):
    """{j: (t_j, P, E)}: [strobe_p] histograms averaged over seeds (equal periods)."""
    S = [strobe_p(o) for o in outs]
    res = {}
    for j in S[0]:
        P = np.mean([s[j][1] for s in S], 0)
        E = np.sqrt(np.sum([np.nan_to_num(s[j][2]) ** 2 for s in S], 0)) / len(S)
        res[j] = (S[0][j][0], P, E)
    return res


# =============================================================================
# Command line
# =============================================================================

def main(argv):
    fams = [a for a in argv if a in FAMILIES]
    runs = [r for f in fams for r in FAMILIES[f]()]
    if "--list" in argv or "--estimate" in argv:
        for r in runs:
            print(r.name, " ".join(r.args), "(current)" if is_current(r) else "")
        todo = [r for r in runs if not is_current(r)]
        w = max(1, (os.cpu_count() or 2) - 2)
        print(f"{len(todo)} runs to make, {sum(run_cost(r) for r in todo):.3g} events, "
              f"estimated wall {batch_estimate(todo, w) / 60:.1f} min on {w} workers")
        return
    if "--batch" in argv:                 # markers in %TEMP%/tasep2_batch (user rule)
        import tempfile
        runs = sorted(runs, key=run_cost, reverse=True)      # longest first: shortest wall
        bad = batch(runs, os.path.join(tempfile.gettempdir(), "tasep2_batch"))
        print(f"batch done, {len(bad)} non-zero exit codes")
        return
    execute(runs, reuse="--force" not in argv)
    print(f"{len(runs)} runs of {', '.join(fams)} present in {DATA}")


if __name__ == "__main__":
    main(sys.argv[1:])
