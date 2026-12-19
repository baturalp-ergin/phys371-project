"""pulse.py - stage 10: two-species TASEP, response to a boundary pulse ([YY] Sec. IV,
Figs. 9-12). Run driver and analysis library.

Specification: PULSE_2SPECIES.md (protocol Part A, measurements Part B, runs Part C). One C
program: every run calls the folder-6 binary "../6) Two-Species BKL Monte Carlo/tasep2(.exe)"
by relative path (options --schedule, --strobe-times, --cond of DRIVEN_2SPECIES.md Part B).
The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 and stage-9
code (Part 0; checked byte for byte by test P1): never edit them here.

  python pulse.py PL             pilot (1000 periods, B = 0.2675)
  python pulse.py PR1 PR2 PR3 --batch   the STOP-1 families as one background batch
  python pulse.py PR1 --estimate list the runs and estimate the wall time

Run with the python.org install (py -3.12), not in Spyder's runtime Python (project rules section 3).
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
STAGE9 = os.path.join(HERE, "..", "9) Two Species Large N Driven")
EXT = ".exe" if os.name == "nt" else ""
EXE = os.path.join(STAGE6, "tasep2" + EXT)
EXE_PLAIN = os.path.join(STAGE6, "tasep2_plain" + EXT)
TASEP2_C = os.path.join(STAGE6, "tasep2.c")
DATA = os.path.join(HERE, "data")

# Seeds of this stage start at 1 000 000 (Part C), one block of 1000 per family; "P" for tests.
SEED0 = {"PL": 1000000, "PR1": 1001000, "PR2": 1002000, "PR3": 1003000, "P": 1004000}
N_SEEDS = 2
N = 100                           # Fig. 12 caption; axes of Figs. 9-11 end at 100
TAU = 10000.0                     # period of the pulse protocol
PULSE_DT, PULSE_BETA1 = 100.0, 0.535       # beta1 = 0.535 for 100 time units ([YY] Sec. IV)
BASES = {"PR1": 0.2675, "PR2": 0.275}      # open point 1: the base rate B (test P2 decides)
B0 = 0.275                        # positional beta of tasep2 (unused under a schedule)
K_PHASE = 100                     # phase points t_i = i tau/100 (bin = 100 = the pulse)
STROBE = [20.0 * k for k in range(76)]     # 0, 20, ..., 1500 (Part B; contains 120, 300)
WARM = 20                         # periods discarded (Part C)
EVENTS_PER_TIME = 0.24            # events per unit time per site
EVENTS_PER_S = 5.0e6              # one process of the PC build, 18 workers busy (measured 2026-11-30)
R2_STAGE8 = os.path.join(STAGE8, "data")   # static B = 0.2675: stage-8 R2, read in place


# =============================================================================
# Copied verbatim from stages 8 and 9 (Part 0; test P1)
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


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function inits_dr; do not edit here
def inits_dr():
    """Part C: two seeds per point, initial configurations empty and all1 (new code; the copied
    inits(2) of stage 8 would give all1, all2)."""
    return ["empty", "all1"]
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function schedule_text; do not edit here
def schedule_text(pieces):
    """'d1:b1:b2,d2:b1:b2,...' with every number in round-trip precision (repr)."""
    return ",".join(":".join(repr(float(x)) for x in p) for p in pieces)
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function schedule_run; do not edit here
def schedule_run(family, N, tau, pieces, tag, seed, init="empty", periods=2000, warm=20,
                 blocks=20, opts=(), exe=None, name=None):
    """Piecewise-constant drive (--schedule tau pieces, DRIVEN_2SPECIES B.3); `tag` names the
    schedule in the file name: <family>_N<N>_<tag>_tau<tau>_s<seed>[_<init>]."""
    if name is None:
        name = f"{family}_N{N}_{tag}_tau{fmt(tau)}_s{seed}" + (f"_{init}" if init != "empty" else "")
    o = ("--schedule", tau, schedule_text(pieces), "--periods", periods, "--warm-periods", warm,
         "--blocks", blocks, "--phase-bins", K_PHASE) + tuple(opts)
    return Run(family, N, B0, 0.0, 0.0, seed, init=init, opts=o, exe=exe, name=name)
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function strobe_opt; do not edit here
def strobe_opt(times):
    return ("--strobe-times", ",".join(repr(float(t)) for t in times))
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function strobe_times; do not edit here
def strobe_times(out):
    """The strobe instants t_j of a run (header 'strobe_times')."""
    return [float(x) for x in out["header"]["strobe_times"].split()[0].split(",")]
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function strobe_p; do not edit here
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
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function strobe_cond; do not edit here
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
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function run_cost; do not edit here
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
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function batch_estimate; do not edit here
def batch_estimate(runs, workers):
    """Wall-time estimate in seconds: the longest run or the total over the workers."""
    c = [run_cost(r) / EVENTS_PER_S for r in runs]
    return max(max(c, default=0.0), sum(c) / workers)
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function batch; do not edit here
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
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function load; do not edit here
def load(name, path):
    if name not in _MODS:
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _MODS[name] = mod
    return _MODS[name]
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function exact2; do not edit here
def exact2():
    return load("tasep2_exact", os.path.join(STAGE5, "tasep2_exact.py"))
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function config_counts; do not edit here
def config_counts(N):
    """n1(c), n2(c) of every configuration c of the stage-5 encoding."""
    tau = exact2().site_values(N)
    return (tau == 1).sum(axis=1), (tau == 2).sum(axis=1)
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function joint_from_configs; do not edit here
def joint_from_configs(P, N):
    """p(n1, n2) = sum of P(c) over the configurations with those numbers ((N+1) x (N+1))."""
    n1, n2 = config_counts(N)
    out = np.zeros((N + 1, N + 1))
    np.add.at(out, (n1, n2), P)
    return out
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/driven.py" v1.0, function _MODS; do not edit here
_MODS = {}
# END COPY


# =============================================================================
# Runs of this stage (new code)
# =============================================================================

def pulse_pieces(B):
    """Part A: beta1 = 0.535 for 100 time units at the start of every period, else B;
    beta2 = B always."""
    return [(PULSE_DT, PULSE_BETA1, B), (TAU - PULSE_DT, B, B)]


def pulse_run(family, B, seed, init="empty", periods=1000, blocks=20):
    return schedule_run(family, N, TAU, pulse_pieces(B), f"pulseB{fmt(B)}", seed, init=init,
                        periods=periods, warm=WARM, blocks=blocks,
                        opts=strobe_opt(STROBE) + ("--cond", "--series", 0))


PILOT_PERIODS = 1000
PR_PERIODS = 50000               # pilot (1000 periods): floor 4.6e-3 at t = 1500 (blocks and
                                  # multinomial agree), so 5e4 per seed x 2 seeds -> 4.6e-5 pooled,
                                  # <= 10 % of [YY] delta1(1500) ~ 5e-4 (Part B)


def pl_runs():
    return [pulse_run("PL", BASES["PR1"], SEED0["PL"], periods=PILOT_PERIODS)]


def pr_runs(family):
    if PR_PERIODS is None:
        raise RuntimeError("PR_PERIODS not set: run the pilot and the noise-floor estimate first")
    return [pulse_run(family, BASES[family], SEED0[family] + j, init=ini, periods=PR_PERIODS)
            for j, ini in enumerate(inits_dr())]


def pr3_runs():
    """Static B = 0.275, --cond, T = 4e7, 5 seeds (3 empty, all1, all2 as stage 8 R2)."""
    inis = ["empty"] * 3 + ["all1", "all2"]
    return [Run("PR3", N, 0.275, 1e5, 4e7, SEED0["PR3"] + k, init=ini,
                opts=("--cond", "--series", 20000)) for k, ini in enumerate(inis)]


def p8_runs():
    """Test P8 (period doubling): the chosen base B = 0.2675 (P2) with 2 x PR_PERIODS periods per
    seed, two seeds (empty, all1), seeds from SEED0["P"]."""
    return [pulse_run("P8", BASES["PR1"], SEED0["P"] + j, init=ini, periods=2 * PR_PERIODS)
            for j, ini in enumerate(inits_dr())]


def r2_stage8():
    """Stage-8 R2 (static B = 0.2675, N = 100, 5 seeds), read in place, never rerun here."""
    import glob
    return sorted(glob.glob(os.path.join(R2_STAGE8, "R2_N100_b0.2675_s*.csv")))


FAMILIES = {"PL": pl_runs, "PR1": lambda: pr_runs("PR1"), "PR2": lambda: pr_runs("PR2"),
            "PR3": pr3_runs, "P8": p8_runs}


# =============================================================================
# Analysis (new code; Part B)
# =============================================================================

def leg_P(P):
    """P(n1) = sum_{n2 < n1} p(n1, n2), normalised to 1 on the leg n2 < n1 ([YY] Sec. IV)."""
    leg = np.tril(P, -1).sum(axis=1)
    return leg / leg.sum()


def leg_weight(P):
    """w = sum_{n1 > n2} p(n1, n2) (PP1)."""
    return float(np.tril(P, -1).sum())


def leg_P_err(P, E, periods):
    """Error of the leg-normalised P(n1) from the cell errors (cells independent; the
    normalisation's own fluctuation is second order): sigma_P(n1) ~ sqrt(sum_n2 E^2) / w."""
    w = leg_weight(P)
    return np.sqrt(np.nansum(np.where(np.tril(np.ones_like(P), -1) > 0, E, 0.0) ** 2, axis=1)) / w


def delta1(Pt, Pinf, split=50):
    """[YY] Eq. 2: delta1 = sum_{n1} [P(n1, t) - P(n1, inf)]^2, split n1 < 50 and n1 > 50
    (n1 = 50 in neither); returns (below, above, all)."""
    d2 = (Pt - Pinf) ** 2
    n = np.arange(len(Pt))
    return float(d2[n < split].sum()), float(d2[n > split].sum()), float(d2.sum())


def noise_floor(Et, Einf, split=50):
    """Positive bias of delta1 from noise: sum_{n1} [Var P(n1, t) + Var P(n1, inf)] (Part B)."""
    v = Et ** 2 + Einf ** 2
    n = np.arange(len(v))
    return float(v[n < split].sum()), float(v[n > split].sum()), float(v.sum())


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
    if "--batch" in argv:
        import tempfile
        bad = batch(runs, os.path.join(tempfile.gettempdir(), "tasep2_batch_pulse"))
        print(f"batch done, {len(bad)} non-zero exit codes")
        return
    execute(runs, reuse="--force" not in argv)
    print(f"{len(runs)} runs of {', '.join(fams)} present in {DATA}")


if __name__ == "__main__":
    main(sys.argv[1:])
