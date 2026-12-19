"""largeN.py - stage 8: two-species TASEP at large N (static rates). Run driver and analysis.

Specification: LARGEN_2SPECIES.md (runs R1-R10 Part C, analysis Part D, naming Part G) and
LARGEN_FIGURES.md. No new C code: every run calls the stage-6 binary
"../6) Two-Species BKL Monte Carlo/tasep2(.exe)" (built by build.bat there) by relative path.

  python largeN.py R9            run (missing or stale) files of one family
  python largeN.py R6 R9 --list  only list the runs of these families
  python largeN.py R6rep --force rerun existing files of a family in place (reproducibility)
  python largeN.py R5 --prune    R5 runs, ensemble files, then delete the raw R5 files of
                                 every N whose ensemble file is complete

Run the analysis (and the test and figure scripts that import this module) in the cloud or
with a python.org install, not in Spyder's runtime Python (project rules section 3).
Every run file gets two driver header lines on top of the tasep2 header:
  # driver = largeN.py <VERSION>          (test L42)
  # tasep2_c_sha256 = <hash of tasep2.c>   (test L2)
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

VERSION = "1.3"
HERE = os.path.dirname(os.path.abspath(__file__))
STAGE6 = os.path.join(HERE, "..", "6) Two-Species BKL Monte Carlo")
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
STAGE1 = os.path.join(HERE, "..", "1) One-Species TASEP Exact")
EXT = ".exe" if os.name == "nt" else ""
EXE = os.path.join(STAGE6, "tasep2" + EXT)                 # teaching version (all runs)
EXE_PLAIN = os.path.join(STAGE6, "tasep2_plain" + EXT)     # compact version (test L1 = B18)
MT_TEST = os.path.join(STAGE6, "mt_test" + EXT)            # test B1
TASEP2_C = os.path.join(STAGE6, "tasep2.c")
DATA = os.path.join(HERE, "data")
F7_CSV = os.path.join(STAGE5, "data", "F7_flip_time.csv")  # exact tau_flip, N = 4..12 (read in place)
F8_CSV = os.path.join(STAGE5, "data", "F8_binder_scan.csv")

# Seeds of this stage start at 800 000 (Part C); one block of 1000 per family.
SEED0 = {"R1": 800000, "R2": 801000, "R3": 802000, "R4": 803000, "R5": 804000, "R6": 805000,
         "R7": 806000, "R8": 807000, "R9": 808000, "R10": 809000, "L": 810000}
N_SEEDS = 5


# =============================================================================
# Runs: naming (Part G), execution, driver header
# =============================================================================

def fmt(x):
    """Number in a file name: 0.265 -> '0.265', 1.0 -> '1'."""
    return f"{x:g}"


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


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def run_args_line(r):
    return "# run_args = " + " ".join(r.args)


def is_current(r):
    """True if r.path exists and was made with exactly these arguments (stale files rerun)."""
    if not os.path.exists(r.path):
        return False
    with open(r.path) as f:
        for _ in range(5):
            if f.readline().rstrip("\n") == run_args_line(r):
                return True
    return False


def build_line(exe):
    """Which binary ran: the build of build.bat in folder 6 on this machine (user rule)."""
    return (f"# build = {os.path.basename(exe)} made by '6) Two-Species BKL Monte Carlo/build.bat' "
            f"on {platform.system()} ({platform.node()}); exe_sha256 {sha256(exe)}")


NO_RUN = False    # True: never start tasep2 (analysis in the cloud of runs made on the PC)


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


# =============================================================================
# Run families (Part C table). Seeds: SEED0[family] + k.
# =============================================================================

def seeds(family, k0=0, n=N_SEEDS):
    return [SEED0[family] + k0 + k for k in range(n)]


def inits(n=N_SEEDS):
    """Every family has at least one all1 and one all2 run (test L22): seed 3 all1, seed 4 all2."""
    return ["empty"] * (n - 2) + ["all1", "all2"]


R1_PANELS = [(0.285, 0.285), (0.275, 0.275), (0.265, 0.265), (0.265, 0.285)]


def r1_runs():
    out = []
    for p, (b1, b2) in enumerate(R1_PANELS):
        for k, (s, ini) in enumerate(zip(seeds("R1", 10 * p), inits())):
            out.append(Run("R1", 200, b1, 1e5, 2e7, s, b2=b2, init=ini,
                           opts=("--series", 20000, "--profile-blocks", 20)))
    return out


def r2_runs():
    return [Run("R2", 100, 0.2675, 1e5, 4e7, s, init=ini, opts=("--cond", "--series", 20000))
            for s, ini in zip(seeds("R2"), inits())]


# Test families of F.4 (seeds SEED0["L"] + ...; 810001-810004 are the L1/L3/L4 runs)
L23_T = 4e7          # L23 run-length doubling: the R1 panels again with T = 2 x 2e7 per seed
L24_NEW = 15         # L24: 20 seeds at N = 200, beta = 0.275 = the 5 of R1 + 15 new ones


def l23_runs():
    out = []
    for p, (b1, b2) in enumerate(R1_PANELS):
        for s, ini in zip(seeds("L", 200 + 10 * p), inits()):
            out.append(Run("L23", 200, b1, 1e5, L23_T, s, b2=b2, init=ini,
                           opts=("--series", 20000, "--profile-blocks", 20)))
    return out


def l24_runs():
    return [Run("L24", 200, 0.275, 1e5, 2e7, s, opts=("--series", 20000, "--profile-blocks", 20))
            for s in seeds("L", 100, L24_NEW)]


R6_WARM = (1e4, 2e4, 4e4)    # warm-up doubling at N = 400 ([K2S] Part E; user, 2026-11-29)
R6_OPTS = ("--profile-blocks", 20)  # block profiles for the binned T^2 of L6 / L10 (inert, L3)
R6_EXTRA = 10      # user, 2026-11-29: 10 more seeds at N = 400, alpha2 = 0, t_warm = 1e4 (805140..)


def r6_runs(warm=False):
    """VL1 exact anchors: beta = 1 line, and alpha2 = 0 with beta1 = 0.275.

    warm=True: the warm-up doubling runs at N = 400, t_warm = 2e4 and 4e4 (t_warm = 1e4 are
    the ordinary runs); seeds 805230.., 805430.. (beta = 1) and 805330.., 805530.. (alpha2 = 0)."""
    out = []
    if warm:
        for w, tw in enumerate(R6_WARM[1:], start=1):
            for s, ini in zip(seeds("R6", 30 + 200 * w), inits()):
                out.append(Run("R6", 400, 1.0, tw, 1e7, s, init=ini, opts=R6_OPTS))
            for s in seeds("R6", 130 + 200 * w):
                out.append(Run("R6", 400, 0.275, tw, 1e7, s, a2=0.0, opts=R6_OPTS))
        return out
    for j, N in enumerate((50, 100, 200, 400)):
        for k, (s, ini) in enumerate(zip(seeds("R6", 10 * j), inits())):
            out.append(Run("R6", N, 1.0, 1e4, 1e7, s, init=ini, opts=R6_OPTS))
        for k, s in enumerate(seeds("R6", 100 + 10 * j)):
            out.append(Run("R6", N, 0.275, 1e4, 1e7, s, a2=0.0, opts=R6_OPTS))
    for s in seeds("R6", 140, R6_EXTRA):       # N = 400, alpha2 = 0: test of the first 5 seeds
        out.append(Run("R6", 400, 0.275, 1e4, 1e7, s, a2=0.0, opts=R6_OPTS))
    return out


def r6_first400():
    """The first five N = 400, alpha2 = 0 runs (seeds 805130..805134)."""
    return [r for r in r6_runs() if r.N == 400 and r.a2 == 0.0 and r.seed < 805140]


R9_SEEDS = 40        # user, 2026-11-29: 40 seeds x T = 1.25e7 (same cost as 5 x 1e8), seed T^2
R9_T = 1.25e7


def r9_seed(j, k):
    """k < 5 keeps the first design's seeds (same file names, overwritten); k >= 5 from 808100."""
    return SEED0["R9"] + (10 * j + k if k < 5 else 100 + 50 * j + (k - 5))


def r9_init(k):
    return {3: "all1", 4: "all2"}.get(k % 5, "empty")


def r9_runs():
    """VL4 bridge to exact: N = 8, 10 at beta = 0.2675 and 0.275."""
    out = []
    for j, (N, b) in enumerate([(8, 0.2675), (8, 0.275), (10, 0.2675), (10, 0.275)]):
        for k in range(R9_SEEDS):
            out.append(Run("R9", N, b, 1e3, R9_T, r9_seed(j, k), init=r9_init(k),
                           opts=("--cond", "--series", 20000)))
    return out


# R4 / R5: flip time at beta = 0.15 (Part C, D.4). tau_guess = exact value for N <= 12.
BETA_FLIP = 0.15
R4_SMALL = (4, 6, 8, 10, 12)
R4_T_OVER_TAU = 10000     # small N: T = 1e4 tau_guess (user, 2026-11-29: tau to ~1 %), blocks of 20 tau
R4_SERIES_RES = 40        # T / K = tau_guess / 40: L37 (T/K <= measured tau / 20) with a factor-2 margin


def tau_exact():
    """{N: tau_flip} from stage 5 F7_flip_time.csv (read in place)."""
    with open(F7_CSV) as f:
        rows = [line.strip().split(",") for line in f if not line.startswith("#")]
    col = rows[0]
    return {int(r[col.index("N")]): float(r[col.index("tau_flip")]) for r in rows[1:] if r[0]}


# Large N (user, 2026-11-29: N = 20 ... 120, not 160). tau_guess from the [EFGM-L] Fig. 4
# readings of Part E.3, log10 tau interpolated linearly in N; run length in units of tau_guess
# chosen for the cost (>= 100 tau_guess, Part C), series spacing tau_guess / 40 as at small N.
R4_LARGE = (20, 40, 60, 80, 100, 120)
R4_T_LARGE = {20: 2000, 40: 2000, 60: 2000, 80: 2000, 100: 1000, 120: 500}
EFGM_L_LOG10_TAU = {5: 1.70, 10: 2.26, 20: 2.95, 40: 3.85, 80: 5.25, 160: 7.80}   # Part E.3


def tau_guess(N):
    """Exact tau (stage 5) for N <= 12, else the [EFGM-L] readings interpolated in log10."""
    te = tau_exact()
    if N in te:
        return te[N]
    x = sorted(EFGM_L_LOG10_TAU)
    return float(10 ** np.interp(N, x, [EFGM_L_LOG10_TAU[k] for k in x]))


def r4_runs(Ns=R4_SMALL):
    out = []
    order = R4_SMALL + R4_LARGE                     # fixed seed block per N
    for N in Ns:
        j = order.index(N)
        tg = tau_guess(N)
        k_tau = R4_T_OVER_TAU if N in R4_SMALL else R4_T_LARGE[N]
        T = k_tau * tg
        K = int(round(k_tau * R4_SERIES_RES))
        for s, ini in zip(seeds("R4", 10 * j), inits()):
            out.append(Run("R4", N, BETA_FLIP, 20 * tg, T, s, init=ini, opts=("--series", K)))
    return out


R5_RUNS = 2000
R5_NS = (4, 6, 8, 10, 12)                       # user, 2026-11-29: estimator 2 at N = 4..12
R5_LARGE = (40, 80)                             # user, 2026-11-29: and at N = 40, 80
R5_J = {6: 0, 10: 1, 4: 2, 8: 3, 12: 4, 40: 5, 80: 6}   # fixed seed block per N


def r5_runs(Ns=R5_NS, n_runs=R5_RUNS):
    out = []
    for N in Ns:
        tg = tau_guess(N)
        for k in range(n_runs):
            s = SEED0["R5"] * 10 + 10000 * R5_J[N] + k   # 8 040 000 + ...: no clash with others
            out.append(Run("R5", N, BETA_FLIP, 0.0, 5 * tg, s, init="all1",
                           opts=("--series", 200)))
    return out


def ensemble_path(N):
    return os.path.join(DATA, f"R5_N{N}_b{fmt(BETA_FLIP)}_all1_ensemble.csv")


def ensemble_complete(N):
    """True if the ensemble file of N lists exactly the specified runs (every seed, in order),
    was made from runs with the specified arguments, and from one build and one source."""
    p = ensemble_path(N)
    if not os.path.exists(p):
        return False
    rs = r5_runs((N,))
    t, curves, hd = read_r5_ensemble(N)
    with open(p) as f:
        got = [int(line.split(",", 1)[0]) for line in f if line[0].isdigit()]
    return (got == [r.seed for r in rs] and hd.get("run_args of the first run") == " ".join(rs[0].args)
            and "build" in hd and "tasep2_c_sha256" in hd and all(c.size == t.size for c in curves))


def r5_pending(Ns=R5_NS):
    """R5 runs still needed: those of every N whose ensemble file is not complete."""
    return [r for N in Ns if not ensemble_complete(N) for r in r5_runs((N,))]


def prune_r5_raw(Ns=R5_NS):
    """Delete the raw R5 run files of every N whose ensemble file is complete (user approval
    2026-11-29: seeds are recorded in the ensemble file). Returns the number deleted."""
    n = 0
    for N in Ns:
        if ensemble_complete(N):
            for r in r5_runs((N,)):
                if os.path.exists(r.path):
                    os.remove(r.path)
                    n += 1
    return n


def write_r5_ensemble(Ns=R5_NS):
    """Collect the m(t) = n1 - n2 series of all R5 runs of one N into ONE file (raw data,
    no analysis), so that the cloud analysis needs one file instead of 2000. Each run's
    header is checked first: same tasep2.c hash, same build, args as specified.
    N whose ensemble is already complete are left as they are."""
    for N in Ns:
        if ensemble_complete(N):
            continue
        rs = r5_runs((N,))
        builds, shas, rows, t0 = set(), set(), [], None
        for r in rs:
            if not is_current(r):
                raise FileNotFoundError(f"R5 run missing or stale: {r.name}")
            o = read_output(r.path)
            builds.add(o["header"]["build"])
            shas.add(o["header"]["tasep2_c_sha256"])
            t, n1, n2 = series(o)
            t0 = t if t0 is None else t0
            if t.size != t0.size or np.any(t != t0):
                raise ValueError(f"R5 {r.name}: time grid differs")
            rows.append((r.seed, (n1 - n2).astype(int)))
        if len(builds) != 1 or len(shas) != 1:
            raise ValueError(f"R5 N = {N}: runs come from {len(builds)} builds / {len(shas)} sources")
        with open(ensemble_path(N), "w", newline="\n") as f:
            f.write(f"# driver = largeN.py {VERSION}\n")
            f.write(f"# tasep2_c_sha256 = {shas.pop()}\n# build = {builds.pop()}\n")
            f.write(f"# R5 ensemble ([EFGM-L] method): {len(rs)} runs, N = {N}, beta1 = beta2 = "
                    f"{BETA_FLIP}, alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, init all1, t_warm = 0, "
                    f"T = {rs[0].T!r}, --series 200; seeds {rs[0].seed}..{rs[-1].seed}\n")
            f.write(f"# run_args of the first run = {' '.join(rs[0].args)}\n")
            f.write("# rows: first row 't' = time grid; then one row per run: seed, m(t_k) = n1 - n2\n")
            f.write("t," + ",".join(repr(float(x)) for x in t0) + "\n")
            for seed, m in rows:
                f.write(f"{seed}," + ",".join(str(int(x)) for x in m) + "\n")


def read_r5_ensemble(N):
    """(t, list of m(t) arrays, header dict) from the R5 ensemble file."""
    hd, rows = {}, []
    with open(ensemble_path(N)) as f:
        for line in f:
            if line.startswith("#"):
                if " = " in line:
                    k, v = line[2:].rstrip("\n").split(" = ", 1)
                    hd.setdefault(k.strip(), v)
                continue
            rows.append(line.rstrip("\n").split(","))
    t = np.array([float(x) for x in rows[0][1:]])
    return t, [np.array([float(x) for x in r[1:]]) for r in rows[1:]], hd


FAMILIES = {"R1": r1_runs, "R2": r2_runs, "R4": r4_runs, "R5": r5_pending,
            "R6": lambda: r6_runs() + r6_runs(warm=True), "R9": r9_runs,
            "R6x": lambda: [r for r in r6_runs() if r.seed >= 805140 and r.seed < 805150],
            "R6rep": r6_first400, "L23": l23_runs, "L24": l24_runs,
            "R4L": lambda: r4_runs(R4_LARGE[::-1]),     # largest N first (longest runs)
            "R5L": lambda: r5_pending(R5_LARGE)}


# =============================================================================
# D.1 Reading tasep2 CSV files
# =============================================================================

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


def table(out, section):
    return np.array([[float(x) for x in row] for row in out[section][1]])


def quantity(out, name):
    for row in out["current"][1]:
        if row[0] == name:
            return float(row[1]), float(row[2])
    raise KeyError(name)


def stat(out, name):
    for row in out["stats"][1]:
        if row[0] == name:
            return float(row[1])
    raise KeyError(name)


def hval(out, key):
    return float(out["header"][key].split()[0])


def p_matrix(out):
    """p(n1, n2) and its block error as (N+1) x (N+1) arrays (unreachable cells 0)."""
    N = int(hval(out, "N"))
    P, E = np.zeros((N + 1, N + 1)), np.zeros((N + 1, N + 1))
    for r in out["p_joint"][1]:
        P[int(r[0]), int(r[1])], E[int(r[0]), int(r[1])] = float(r[2]), float(r[3])
    return P, E


def profile(out):
    """rho1, err1, rho2, err2 as arrays over i = 1..N."""
    t = table(out, "profile")
    return t[:, 1], t[:, 2], t[:, 3], t[:, 4]


def profile_blocks(out):
    """[profile_blocks] as two B x N arrays (rho1, rho2), one row per equal-time block."""
    N = int(hval(out, "N"))
    cols, rows = out["profile_blocks"]
    i1 = [cols.index(f"rho1_{i}") for i in range(1, N + 1)]
    i2 = [cols.index(f"rho2_{i}") for i in range(1, N + 1)]
    a = np.array([[float(r[j]) for j in i1 + i2] for r in rows])
    return a[:, :N], a[:, N:]


def site_groups(N, edge=5, n_mid=20):
    """Dimension reduction of a profile for T^2 (user, 2026-11-29): sites 1..edge and
    N-edge+1..N each their own group (boundary structure), the N - 2 edge interior sites in
    n_mid groups of equal size (sizes differ by at most one when n_mid does not divide them).
    Returns a list of 0-based index arrays."""
    mid = np.array_split(np.arange(edge, N - edge), n_mid)
    return ([np.array([i]) for i in range(edge)] + list(mid)
            + [np.array([i]) for i in range(N - edge, N)])


def bin_profile(x, groups):
    """Mean of x (..., N) over each site group -> (..., len(groups))."""
    x = np.asarray(x, float)
    return np.stack([x[..., g].mean(-1) for g in groups], axis=-1)


def bulk_slice(N):
    """Sites i = N/4 .. 3N/4 (1-based, inclusive) as a 0-based slice: the global density mode."""
    return slice(N // 4 - 1, (3 * N) // 4)


def series(out):
    """(t, n1, n2) of the [series] section."""
    s = table(out, "series")
    return s[:, 0], s[:, 1], s[:, 2]


# =============================================================================
# Pooling over seeds (weights T; errors from blocks AND from the scatter over seeds)
# =============================================================================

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


def pooled_scalar(outs, name):
    m = [quantity(o, name)[0] for o in outs]
    e = [quantity(o, name)[1] for o in outs]
    return pool(m, e, [hval(o, "T") for o in outs])


def pooled_p(outs):
    Ps, Es = zip(*[p_matrix(o) for o in outs])
    return pool(np.array(Ps), np.array(Es), [hval(o, "T") for o in outs])


def pooled_profile(outs):
    """(rho1, rho2) each as (mean, err_blocks, err_seeds)."""
    pr = [profile(o) for o in outs]
    w = [hval(o, "T") for o in outs]
    r1 = pool([p[0] for p in pr], [p[1] for p in pr], w)
    r2 = pool([p[2] for p in pr], [p[3] for p in pr], w)
    return r1, r2


# =============================================================================
# D.2 Highest-probability regions (TL1)
# =============================================================================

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


# =============================================================================
# D.3 Effective potential f_N(d) (TL3)
# =============================================================================

def p_of_m(p):
    """P_N(m), m = n1 - n2 = -N..N, from p(n1, n2); index m + N."""
    N = p.shape[0] - 1
    m = np.subtract.outer(np.arange(N + 1), np.arange(N + 1))
    return np.bincount((m + N).ravel(), weights=p.ravel(), minlength=2 * N + 1)


def p_of_m_err(E):
    """Block error of P_N(m), cell errors added in quadrature (cells treated as independent)."""
    N = E.shape[0] - 1
    m = np.subtract.outer(np.arange(N + 1), np.arange(N + 1))
    return np.sqrt(np.bincount((m + N).ravel(), weights=(E ** 2).ravel(), minlength=2 * N + 1))


def pair_bins(N):
    """Parity pairs of Part B: (2k, 2k+1) and the mirror (-2k, -2k-1), complete pairs only.
    m = 0 belongs to the two central bins (0, 1) and (0, -1). Returns a list of (m_a, m_b)."""
    bins = []
    for k in range(0, N // 2 + 1):
        if 2 * k + 1 <= N:
            bins.append((-2 * k, -2 * k - 1))
            bins.append((2 * k, 2 * k + 1))
    bins.sort(key=lambda b: b[0] + b[1])
    return bins


def paired(Pm, N, err=None):
    """Mean P over each parity pair; returns (d, P_pair[, err_pair]), d = mean m / N."""
    bins = pair_bins(N)
    d = np.array([(a + b) / (2.0 * N) for a, b in bins])
    P = np.array([0.5 * (Pm[a + N] + Pm[b + N]) for a, b in bins])
    if err is None:
        return d, P
    e = np.array([0.5 * math.hypot(err[a + N], err[b + N]) for a, b in bins])
    return d, P, e


def free_energy(P, N, err=None):
    """f = -(1/N) ln P, shifted to min f = 0; sigma_f = sigma_P / (N P). Empty bins -> nan."""
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(P > 0, -np.log(np.where(P > 0, P, 1.0)) / N, np.nan)
        f = f - np.nanmin(f)
        if err is None:
            return f
        return f, np.where(P > 0, err / (N * np.where(P > 0, P, 1.0)), np.nan)


def zigzag(Pm, N):
    """Even/odd zigzag of P_N(m): mean over interior sampled m of
    (-1)^m [ln P(m) - (ln P(m-1) + ln P(m+1)) / 2]  (> 0: even m favoured). Test L27."""
    vals = []
    for m in range(-N + 1, N):
        a, b, c = Pm[m - 1 + N], Pm[m + N], Pm[m + 1 + N]
        if a > 0 and b > 0 and c > 0:
            vals.append((-1) ** (m % 2) * (math.log(b) - 0.5 * (math.log(a) + math.log(c))))
    return float(np.mean(vals)) if vals else float("nan")


# =============================================================================
# D.5 Conditioned profiles (TL2, VL4)
# =============================================================================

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


def p_plus(p):
    """P_+(n1) = sum_{n2 < n1} p(n1, n2): time weight of each conditioned curve."""
    return np.tril(p, -1).sum(axis=1)


def pooled_cond(outs):
    """{n1: (mean, err_blocks, err_seeds, P_+ pooled)}; seeds weighted by T * P_+(n1)."""
    cps = [cond_profiles(o) for o in outs]
    pp = [p_plus(p_matrix(o)[0]) for o in outs]
    T = [hval(o, "T") for o in outs]
    res = {}
    for n1 in sorted(set().union(*cps)):
        have = [k for k in range(len(outs)) if n1 in cps[k]]
        w = [T[k] * pp[k][n1] for k in have]
        m, eb, es = pool([cps[k][n1][0] for k in have], [cps[k][n1][1] for k in have], w)
        if len(have) < 2:
            es = np.full_like(m, np.nan)
        res[n1] = (m, eb, es, float(np.sum(w) / np.sum(T)), len(have))
    return res


def plateaus(cond, n1s=range(45, 61), left=(11, 25), right=(76, 90)):
    """rho_-, rho_+ (Part B): mean of rho_{n1}(i) over the plateau windows, over n1s."""
    lo = [np.mean(cond[n][0][left[0] - 1:left[1]]) for n in n1s if n in cond]
    hi = [np.mean(cond[n][0][right[0] - 1:right[1]]) for n in n1s if n in cond]
    return float(np.mean(lo)), float(np.mean(hi))


def shock_midpoint(rho, level):
    """Site where rho(i) first crosses `level` upwards, linear interpolation (i = 1..N)."""
    for i in range(len(rho) - 1):
        if rho[i] < level <= rho[i + 1]:
            return (i + 1) + (level - rho[i]) / (rho[i + 1] - rho[i])
    return float("nan")


# =============================================================================
# D.4 Flip time (TL4)
# =============================================================================

def acf_blocks(m, block_len):
    """Per-block <m(0) m(t)> (mean NOT subtracted: <m> = 0 by CP), lags 0..block_len/2.
    Returns an array (blocks, lags)."""
    nb = m.size // block_len
    X = m[:nb * block_len].reshape(nb, block_len).astype(float)
    n = block_len
    F = np.fft.rfft(X, 2 * n, axis=1)
    ac = np.fft.irfft(F * np.conj(F), axis=1)[:, :n // 2]
    return ac / (n - np.arange(n // 2))[None, :]


def fit_window(t, y, hi=0.3, lo=0.05):
    """Slope of ln y vs t on the contiguous window from the first y <= hi down to the last
    y >= lo before y first drops below lo. Returns (tau = -1/slope, number of points)."""
    i0 = np.argmax(y <= hi)
    below = np.nonzero(y[i0:] < lo)[0]
    i1 = i0 + (below[0] if below.size else y.size - i0)
    k = np.arange(i0, i1)
    k = k[y[k] > 0]
    if k.size < 3:
        return float("nan"), int(k.size)
    s = np.polyfit(t[k], np.log(y[k]), 1)[0]
    return -1.0 / s, int(k.size)


def tau_acf(series_list, dt, block_len, hi=0.3, lo=0.05):
    """Estimator 1: tau from the pooled block ACF of m = n1 - n2; error by jackknife over
    all blocks of all runs. Returns (tau, err, blocks, points in window)."""
    A = np.vstack([acf_blocks(m, block_len) for m in series_list])
    t = dt * np.arange(A.shape[1])

    def est(rows):
        c = rows.mean(0)
        return fit_window(t, c / c[0], hi, lo)[0]
    tau = est(A)
    B = A.shape[0]
    tot = A.sum(0)
    jk = np.array([fit_window(t, (tot - A[b]) / (tot[0] - A[b, 0]), hi, lo)[0] for b in range(B)])
    err = math.sqrt((B - 1) / B * np.sum((jk - jk.mean()) ** 2))
    return tau, err, B, fit_window(t, A.mean(0) / A.mean(0)[0], hi, lo)[1]


def tau_ensemble(curves, t, n_boot=400, hi=0.3, lo=0.05, seed=12345):
    """Estimator 2 ([EFGM-L]): fit ln <m(t)>/<m(0)>; error by bootstrap over runs."""
    X = np.asarray(curves, float)
    def est(rows):
        c = rows.mean(0)
        return fit_window(t, c / c[0], hi, lo)[0]
    tau = est(X)
    rng = np.random.default_rng(seed)
    bs = [est(X[rng.integers(0, X.shape[0], X.shape[0])]) for _ in range(n_boot)]
    return tau, float(np.nanstd(bs, ddof=1)), X.shape[0]


# =============================================================================
# Exact references (stage 5 solver, one-species Derrida), loaded on demand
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


def exact1():
    return load("tasep1_exact", os.path.join(STAGE1, "tasep1_exact.py"))


def exact_static(N, beta1, beta2=None):
    """Stage-5 steady state P(c) and observables at the article rates."""
    te = exact2()
    return te.solve(N, te.article_rates(beta1, beta1 if beta2 is None else beta2))


def exact_cond(P, N):
    """Exact conditioned profiles from P(c): {n1: (rho(1..N), P_+(n1))}, n1 > n2."""
    tau = exact2().site_values(N)
    is1 = tau == 1
    n1, n2 = is1.sum(1), (tau == 2).sum(1)
    res = {}
    for a in range(1, N + 1):
        sel = (n1 == a) & (n2 < a)
        w = P[sel].sum()
        if w > 0:
            res[a] = (P[sel] @ is1[sel] / w, float(w))
    return res


# =============================================================================
# Command line
# =============================================================================

def main(argv):
    fams = [a for a in argv if a in FAMILIES]
    runs = [r for f in fams for r in FAMILIES[f]()]
    if "--list" in argv:
        for r in runs:
            print(r.name, " ".join(r.args), "(current)" if is_current(r) else "")
        return
    execute(runs, reuse="--force" not in argv)   # --force: rerun even current files (L4 check)
    for fam, Ns in (("R5", R5_NS), ("R5L", R5_LARGE)):
        if fam in fams:
            write_r5_ensemble(Ns)
            if "--prune" in argv:              # delete raw R5 files of complete ensembles
                print(f"{fam}: {prune_r5_raw(Ns)} raw files deleted (ensembles complete)")
    print(f"{len(runs)} runs of {', '.join(fams)} present in {DATA}")


if __name__ == "__main__":
    main(sys.argv[1:])
