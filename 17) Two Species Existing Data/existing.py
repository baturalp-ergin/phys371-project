"""existing.py - stage 17: analyses of existing data (E14 throughput, E18 onset vs N, E20 stochastic
resonance, E37 exit-current noise) and the run driver of the new families EX1-EX5.

Specification: EXISTING_2SPECIES.md (physics Part A, data Part B, runs Part C, analysis Part D).
Run files of stages 8, 9, 15 are read in place (never copied). New runs call the folder-6 binary
"../6) Two-Species BKL Monte Carlo/tasep2(.exe)" v1.2 by relative path.

  py -3.12 existing.py runs EX1 [EX2 ...]   run missing files of the families (<= 14 workers)
  py -3.12 existing.py cache                 parse the stage-8/9 files once into data/cache_*.pkl
  py -3.12 existing.py analyse               write the product CSVs TE*.csv
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"                       # project rule: one thread per pool worker

import glob
import hashlib
import importlib.util
import math
import pickle
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, "..")
STAGE5 = os.path.join(CODE, "5) Two-Species TASEP Exact")
STAGE6 = os.path.join(CODE, "6) Two-Species BKL Monte Carlo")
STAGE8 = os.path.join(CODE, "8) Two Species Large N")
STAGE9 = os.path.join(CODE, "9) Two Species Large N Driven")
STAGE11 = os.path.join(CODE, "11) Two Species Mean Field")
STAGE15 = os.path.join(CODE, "15) Two Species Drive Amplitude")
EXE = os.path.join(STAGE6, "tasep2" + (".exe" if os.name == "nt" else ""))
TASEP2_C = os.path.join(STAGE6, "tasep2.c")
DATA = os.path.join(HERE, "data")
RUNS = os.path.join(DATA, "runs")             # raw run files of this stage (not tracked by Git)

B0 = 0.275                                     # working point beta0 (project rules section 2)
WORKERS = 14


def load(name, path):
    """Import a module of another stage by path (read-only reuse, never copied)."""
    if name in sys.modules:
        return sys.modules[name]
    sys.path.insert(0, os.path.dirname(path))
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def driven():
    return load("driven", os.path.join(STAGE9, "driven.py"))


def test_driven():
    driven()
    return load("test_driven", os.path.join(STAGE9, "test_driven.py"))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


# =============================================================================
# Part C: run driver
# =============================================================================

def dr_lengths(N, tau, blocks=20):
    """Stage-9 run-length rule ([DS] Part C): warm-up >= 20 periods and >= 5e4 time units; run
    >= 2000 periods and >= 2e6 N/200 time units, rounded up to a multiple of the blocks."""
    warm = max(20, math.ceil(5e4 / tau - 1e-9))
    periods = max(2000, math.ceil(2e6 * N / 200 / tau - 1e-9))
    return warm, blocks * math.ceil(periods / blocks)


def drive_args(N, dbeta, tau, seed, init, periods, warm, blocks, extra=()):
    """tasep2 arguments of a square-wave drive run (positional beta1, beta2, t_warm, T unused)."""
    return [N, 1.0, 1.0, B0, B0, 1.0, 0.0, 0.0, seed, "--drive", B0, dbeta, tau,
            "--periods", periods, "--warm-periods", warm, "--blocks", blocks, "--init", init, *extra]


def static_args(N, b1, b2, T, seed, init, blocks, warm=1e5, extra=()):
    """tasep2 arguments of a static run (rates b1, b2; warm-up and T in time units)."""
    return [N, 1.0, 1.0, b1, b2, 1.0, warm, T, seed, "--blocks", blocks, "--init", init, *extra]


INITS = ("empty", "all1", "empty", "all1")   # documented choice, as stages 9/13/15
SEED0 = {"EX1": 1710000, "EX2": 1720000, "EX3": 1730000, "EX4": 1740000, "EX5": 1750000}


def seed_of(fam, point, k):
    """Seeds 1 7x0 000 + 100 point + k: distinct across families, points and seeds."""
    return SEED0[fam] + 100 * point + k


def blocks_for(periods, bmax=4000):
    """Largest block count <= bmax that divides the periods (blocks of whole periods)."""
    for b in range(min(periods, bmax), 0, -1):
        if periods % b == 0:
            return b
    return 1


def ex1_runs():
    """EX1 (E37 validation): N = 6, static beta0 and square wave dbeta = 0.1, tau = 30, 120;
    T = 1e6, many blocks; 4 seeds."""
    runs = []
    for k in range(4):
        s = seed_of("EX1", 0, k)
        runs.append((f"EX1_N6_static_s{s}", static_args(6, B0, B0, 1e6, s, INITS[k], 10000, warm=1e3)))
        for p, (tau, per) in enumerate(((30, 30000), (120, 8000)), start=1):
            s = seed_of("EX1", p, k)
            runs.append((f"EX1_N6_tau{tau}_s{s}",
                         drive_args(6, 0.1, tau, s, INITS[k], per, 50, blocks_for(per, 10000),
                                    ("--phase-bins", 2))))
    return runs


EX2_TAU_N = np.geomspace(0.25, 50, 15)


def ex2_runs():
    """EX2 (E37 windows): N = 100, dbeta = 0.1, 15 tau/N log-spaced in [0.25, 50], 3 seeds,
    --phase-bins 2, blocks of 1 period (<= 4000 blocks); static beta0 (T = 1e7); N = 200 checks."""
    runs = []
    for p, x in enumerate(EX2_TAU_N):
        tau = float(f"{100 * x:.4g}")
        warm, per = dr_lengths(100, tau, 1)
        per = 4000 * math.ceil(per / 4000) if per > 4000 else per
        for k in range(3):
            s = seed_of("EX2", p, k)
            runs.append((f"EX2_N100_tau{tau:g}_s{s}",
                         drive_args(100, 0.1, tau, s, INITS[k], per, warm, blocks_for(per), ("--phase-bins", 2))))
    for k in range(3):
        s = seed_of("EX2", 50, k)
        runs.append((f"EX2_N100_static_s{s}", static_args(100, B0, B0, 1e7, s, INITS[k], 10000)))
    for p, tau in enumerate((140, 1000, 5000), start=60):
        warm, per = dr_lengths(200, tau, 1)
        per = 4000 * math.ceil(per / 4000) if per > 4000 else per
        for k in range(2):
            s = seed_of("EX2", p, k)
            runs.append((f"EX2_N200_tau{tau}_s{s}",
                         drive_args(200, 0.1, tau, s, INITS[k], per, warm, blocks_for(per), ("--phase-bins", 2))))
    return runs


EX3_TAU_N = np.linspace(4, 30, 12)


def ex3_runs():
    """EX3 (E18): dbeta = 0.05, N = 400 and 50, 12 tau/N linear in [4, 30], 3 seeds, stage-9 rule,
    20 blocks, --phase-bins 100; plus N = 200 at tau/N = 10 (2 seeds, check against DR2)."""
    runs = []
    for N in (400, 50):
        for p, x in enumerate(EX3_TAU_N):
            tau = float(f"{N * x:.5g}")
            warm, per = dr_lengths(N, tau)
            for k in range(3):
                s = seed_of("EX3", p + (0 if N == 400 else 20), k)
                runs.append((f"EX3_N{N}_db0.05_tau{tau:g}_s{s}",
                             drive_args(N, 0.05, tau, s, INITS[k], per, warm, 20, ("--phase-bins", 100))))
    warm, per = dr_lengths(200, 2000.0)
    for k in range(2):
        s = seed_of("EX3", 40, k)
        runs.append((f"EX3_N200_db0.05_tau2000_s{s}",
                     drive_args(200, 0.05, 2000.0, s, INITS[k], per, warm, 20, ("--phase-bins", 100))))
    return runs


EX4_NS = (40, 60, 80, 100, 120, 140)


def ex4_runs():
    """EX4 (E20 calibration): static beta0 -+ h, h = 0 and 0.01, N = 40-140, 3 seeds, T = 2e6,
    series spacing 10 time units; plus N = 200, h = 0 (T = 4e6, flip-time anchor, Y21)."""
    runs = []
    for p, N in enumerate(EX4_NS):
        for q, h in enumerate((0.0, 0.01)):
            for k in range(3):
                s = seed_of("EX4", 2 * p + q, k)
                runs.append((f"EX4_N{N}_h{h:g}_s{s}",
                             static_args(N, B0 - h, B0 + h, 2e6, s, INITS[k], 20, extra=("--series", 200000))))
    for k in range(3):
        s = seed_of("EX4", 30, k)
        runs.append((f"EX4_N200_h0_s{s}", static_args(200, B0, B0, 4e6, s, INITS[k], 20, extra=("--series", 400000))))
    return runs


EX5_NS = EX4_NS


def ex5_runs(h0, tau1):
    """EX5 (system-size SR): square wave of amplitude h0 at tau* and 4 tau*, N = 40-140, 3 seeds,
    >= 200 periods and >= 2e6 time units, series with 40 points per period; linearity 2 h0 at N = 100."""
    runs = []
    pts = [(N, h0, tau) for N in EX5_NS for tau in (tau1, 4 * tau1)] + [(100, 2 * h0, tau1)]
    for p, (N, h, tau) in enumerate(pts):
        per = max(200, math.ceil(2e6 / tau))
        per = 20 * math.ceil(per / 20)
        for k in range(3):
            s = seed_of("EX5", p, k)
            runs.append((f"EX5_N{N}_h{h:g}_tau{tau:g}_s{s}",
                         drive_args(N, h, tau, s, INITS[k], per, 20, 20,
                                    ("--phase-bins", 100, "--series", 40 * per))))
    return runs


FAMILIES = {"EX1": ex1_runs, "EX2": ex2_runs, "EX3": ex3_runs, "EX4": ex4_runs}


def run_file(name, args):
    """Run tasep2 into data/runs/<name>.csv with 4 driver header lines (stage 13 format)."""
    path = os.path.join(RUNS, name + ".csv")
    tmp = path + ".tmp"
    subprocess.run([EXE] + [str(a) for a in args] + ["--out", tmp], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(tmp) as f:
        body = f.read()
    head = (f"# driver = existing.py {VERSION}\n# tasep2_c_sha256 = {sha256(TASEP2_C)}\n"
            f"# run_args = {' '.join(str(a) for a in args)}\n# exe_sha256 = {sha256(EXE)}\n")
    with open(path, "w", newline="\n") as f:
        f.write(head + body)
    os.remove(tmp)
    return path


def is_current(name, args):
    path = os.path.join(RUNS, name + ".csv")
    if not os.path.exists(path):
        return False
    with open(path) as f:
        return any(f.readline().rstrip("\n") == f"# run_args = {' '.join(str(a) for a in args)}"
                   for _ in range(4))


def execute(runs, workers=WORKERS):
    """Run the missing files (threads: each thread waits on one tasep2 process)."""
    os.makedirs(RUNS, exist_ok=True)
    todo = [(n, a) for n, a in runs if not is_current(n, a)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda na: run_file(*na), todo))
    return len(todo)


def run_path(name):
    return os.path.join(RUNS, name + ".csv")


# =============================================================================
# Part D.1: fast reader (only the sections this stage needs)
# =============================================================================

KEEP = ("current", "blocks", "phase_summary", "stats", "phase")


def read_light(path, keep=KEEP, series=False):
    """{'header', 'path', section: (columns, rows)} as stage-8 read_output, but rows are stored only
    for the sections in keep (and [series] if asked): the large sections are skipped while reading."""
    keep = set(keep) | ({"series"} if series else set())
    out, section, columns, rows = {"header": {}, "path": path}, None, None, []
    store = False
    with open(path) as f:
        for line in f:
            if line[0] == "#":
                line = line.rstrip("\n")
                if line.startswith("# ["):
                    if section and store:
                        out[section] = (columns, rows)
                    section, columns, rows = line[3:line.index("]")], None, []
                    store = section in keep
                elif " = " in line:
                    key, value = line[2:].split(" = ", 1)
                    out["header"].setdefault(key.strip(), value)
                elif ": " in line:
                    key, value = line[2:].split(": ", 1)
                    out["header"].setdefault(key.strip(), value)
            elif store:
                if columns is None:
                    columns = line.rstrip("\n").split(",")
                else:
                    rows.append(line.rstrip("\n").split(","))
    if section and store:
        out[section] = (columns, rows)
    if series and "series" in out:                       # compact: float32 array, not strings
        out["series"] = np.array(out["series"][1], dtype=float)
    return out


def hval(out, key):
    return float(out["header"][key].split()[0])


def quantity(out, name):
    for row in out["current"][1]:
        if row[0] == name:
            return float(row[1]), float(row[2])
    raise KeyError(name)


def blocks(out):
    """[blocks] as an array: b, t_start, length, J1_exit, J1_entry, J2_exit, J2_entry, n1, n2."""
    return np.array(out["blocks"][1], dtype=float)


# ---- which files: stage-9 families by the stage-9 run lists, stage 8 R1 by name ----------------

def family_paths(fam):
    D = driven()
    return [r.path for r in D.FAMILIES[fam]() if os.path.exists(r.path)]


def r1_paths():
    return sorted(glob.glob(os.path.join(STAGE8, "data", "R1_N200_b0.275_s*.csv")))


def sp1_paths():
    return sorted(glob.glob(os.path.join(STAGE15, "data", "**", "SP1_N100_b00.275_db*.csv"), recursive=True))


def sp5_paths():
    return sorted(glob.glob(os.path.join(STAGE15, "data", "**", "SP5_*.csv"), recursive=True))


def wants_series(path):
    """Series are kept only where flip times are measured: static runs and fast drives tau/N <= 0.5."""
    b = os.path.basename(path)
    if b.startswith(("R1_", "DR7_", "EX4_", "EX5_")):
        return True
    if b.startswith(("DR1_", "DR3_", "DR5_")):
        tau = float(b.split("_tau")[1].split("_")[0])
        N = int(b.split("_N")[1].split("_")[0])
        return tau / N <= 0.5
    return False


def _read_one(path):
    return path, read_light(path, series=wants_series(path))


def cache(name, paths, workers=3):
    """Parse the files once (process pool) and keep them in data/cache_<name>.pkl (not tracked)."""
    fn = os.path.join(DATA, f"cache_{name}.pkl")
    if os.path.exists(fn):
        with open(fn, "rb") as f:
            got = pickle.load(f)
        if set(got) >= set(paths):
            return got
    with ProcessPoolExecutor(max_workers=workers) as pool:
        got = dict(pool.map(_read_one, paths, chunksize=4))
    os.makedirs(DATA, exist_ok=True)
    with open(fn, "wb") as f:
        pickle.dump(got, f, protocol=pickle.HIGHEST_PROTOCOL)
    return got


def ex_outs(prefix, series=False):
    """Parsed new run files whose name starts with prefix (read once, kept in memory)."""
    paths = sorted(glob.glob(os.path.join(RUNS, prefix + "*.csv")))
    key = (prefix, series)
    if key not in _EX:
        _EX[key] = {p: read_light(p, series=series) for p in paths}
    return _EX[key]


_EX = {}


# =============================================================================
# Part D: pooling helpers
# =============================================================================

def pool(values, errors):
    """Equal-weight mean over seeds; error = larger of the combined block error and the seed sem
    (stages 9/13 rule)."""
    v, e = np.asarray(values, float), np.asarray(errors, float)
    m = float(v.mean())
    eb = float(np.sqrt(np.sum(e ** 2)) / len(v))
    es = float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0
    return m, max(eb, es)


def point_key(o):
    """(N, dbeta, tau) of a drive run; (N, beta1, beta2) for static runs (tau = inf)."""
    N = int(hval(o, "N"))
    if "tau" in o["header"]:
        return N, hval(o, "dbeta"), hval(o, "tau")
    return N, round(hval(o, "beta1"), 6), round(hval(o, "beta2"), 6)


def group(outs):
    g = {}
    for o in outs:
        g.setdefault(point_key(o), []).append(o)
    return dict(sorted(g.items()))


def block_rates(o):
    """Per block: J1, J2 (exit rates) and their lengths."""
    b = blocks(o)
    return b[:, 3], b[:, 5], b[:, 2]


# =============================================================================
# D.2 E14: throughput
# =============================================================================

def throughput_run(o):
    """(J1, J2, Jtot) of one run with block errors (time-weighted block means)."""
    j1, j2, L = block_rates(o)
    res = []
    for j in (j1, j2, j1 + j2):
        m = np.sum(j * L) / np.sum(L)
        e = np.sqrt(np.sum(L * (j - m) ** 2) / np.sum(L) / (len(j) - 1))
        res.append((m, e))
    d = j1 - j2
    md = np.sum(d * L) / np.sum(L)
    res.append((md, np.sqrt(np.sum(L * (d - md) ** 2) / np.sum(L) / (len(d) - 1))))
    return res


def throughput_point(outs):
    r = [throughput_run(o) for o in outs]
    return {name: pool([x[k][0] for x in r], [x[k][1] for x in r])
            for k, name in enumerate(("J1", "J2", "Jtot", "dJ"))}


def throughput_table(outs):
    rows = []
    for key, os_ in group(outs).items():
        t = throughput_point(os_)
        rows.append({"N": key[0], "dbeta": key[1], "tau": key[2], "seeds": len(os_), **t})
    return rows


def large_tau_fit(rows, J_inf, x_min):
    """Fit Jtot - J_inf = C / (tau/N) for tau/N >= x_min (weighted); returns C, err, chi2/dof, n."""
    x = np.array([r["tau"] / r["N"] for r in rows])
    y = np.array([r["Jtot"][0] for r in rows]) - J_inf[0]
    e = np.hypot([r["Jtot"][1] for r in rows], J_inf[1])
    s = x >= x_min
    u, y, e = 1 / x[s], y[s], e[s]
    w = 1 / e ** 2
    C = np.sum(w * u * y) / np.sum(w * u * u)
    eC = 1 / np.sqrt(np.sum(w * u * u))
    chi = np.sum(w * (y - C * u) ** 2) / max(len(u) - 1, 1)
    return float(C), float(eC), float(chi), int(len(u))


def collapse(rows_by_N, x_grid):
    """Collapse of Jtot(tau/N) across N: chi2/dof of each N against the N = 200 curve (interp)."""
    ref = rows_by_N[200]
    xr = np.array([r["tau"] / 200 for r in ref])
    yr = np.array([r["Jtot"][0] for r in ref])
    er = np.array([r["Jtot"][1] for r in ref])
    out = {}
    for N, rows in rows_by_N.items():
        if N == 200:
            continue
        x = np.array([r["tau"] / N for r in rows])
        y = np.array([r["Jtot"][0] for r in rows])
        e = np.array([r["Jtot"][1] for r in rows])
        s = (x >= x_grid[0]) & (x <= x_grid[1])
        d = y[s] - np.interp(x[s], xr, yr)
        ee = np.hypot(e[s], np.interp(x[s], xr, er))
        out[N] = (float(np.sum((d / ee) ** 2) / s.sum()), float(np.sqrt(np.mean(d ** 2))), int(s.sum()))
    return out


# =============================================================================
# D.3 E18: hysteresis onset (stage-9 D29 rule, imported)
# =============================================================================

def area_rows(outs):
    D = driven()
    return [D.point_row(v) for v in group(outs).values()]


def onset(rows, lobes=1, n_boot=2000, seed=17):
    """D29 rule (test_driven.rise_onset, imported) on A/N^2 vs tau/N; error = larger of the fit
    error and a parametric bootstrap over the point errors."""
    T = test_driven()
    rows = [r for r in rows if np.isfinite(r["A"])]
    x = np.array([r["tau"] / r["N"] for r in rows])
    N = rows[0]["N"]
    a = lobes * np.array([r["A"] for r in rows]) / N ** 2
    ea = lobes * np.array([max(r["A_err_b"], r["A_err_s"] if np.isfinite(r["A_err_s"]) else 0)
                           for r in rows]) / N ** 2
    try:
        x0, e0, n = T.rise_onset(x, a)
    except IndexError:          # stage-9 rise_onset unpacks polyfit wrongly when the window has 3 points
        return np.nan, np.nan, 3
    if n < 4:                                       # too few points in the window: no onset
        return np.nan, np.nan, n

    def one(y):
        try:
            return T.rise_onset(x, y)[0]
        except (IndexError, ValueError, np.linalg.LinAlgError):
            return np.nan

    rng = np.random.default_rng(seed)
    bs = np.array([one(a + ea * rng.standard_normal(len(a))) for _ in range(n_boot)])
    bs = bs[np.isfinite(bs)]
    eb = 0.5 * (np.percentile(bs, 84) - np.percentile(bs, 16)) if len(bs) > 10 else np.nan
    return x0, float(np.nanmax([e0, eb])), n


def fit_h18a(Ns, xs, es):
    """tau_c/N = c_inf + b N^-1/2 (weighted); returns c, ec, b, eb, chi2/dof."""
    u = np.asarray(Ns, float) ** -0.5
    A = np.vstack([np.ones_like(u), u]).T
    w = 1 / np.asarray(es) ** 2
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * np.asarray(xs)))
    chi = float(np.sum(w * (np.asarray(xs) - A @ p) ** 2) / max(len(u) - 2, 1))
    return float(p[0]), float(np.sqrt(cov[0, 0])), float(p[1]), float(np.sqrt(cov[1, 1])), chi


# =============================================================================
# D.4 E37: Fano factor from block counts
# =============================================================================

def fano_counts(q, m=1):
    """F = Var Q / <Q> over non-overlapping windows of m consecutive blocks; (F, rel. error, n)."""
    n = len(q) // m
    Q = q[: n * m].reshape(n, m).sum(1)
    if n < 3:
        return np.nan, np.nan, n
    return float(Q.var(ddof=1) / Q.mean()), float(np.sqrt(2 / (n - 1))), n


def run_counts(o):
    """Exit counts per block: species 1, species 2, total (J x length, rounded to integers)."""
    j1, j2, L = block_rates(o)
    q1, q2 = np.rint(j1 * L), np.rint(j2 * L)
    return q1, q2, q1 + q2


def fano_point(outs, m=1):
    """Seed-pooled F for species 1, 2 and total at window = m blocks; error = larger of the
    chi2 error and the seed sem."""
    res = {}
    for k, name in enumerate(("F1", "F2", "Ftot")):
        vals = [fano_counts(run_counts(o)[k], m) for o in outs]
        F = np.array([v[0] for v in vals])
        e = np.array([v[0] * v[1] for v in vals])
        res[name] = pool(F, e)
    res["Tw"] = float(np.mean(blocks(outs[0])[:, 2])) * m
    return res


def fano_windows(outs, n_min=20):
    """F(T_w) for m = 1, 2, 4, ... while >= n_min windows remain."""
    B = len(blocks(outs[0]))
    out, m = [], 1
    while B // m >= n_min:
        out.append(fano_point(outs, m))
        m *= 2
    return out


def plateau(ws, key="F1"):
    """Y17: the three largest windows agree within 2 sigma (max pairwise)."""
    t = ws[-3:]
    ok = all(abs(a[key][0] - b[key][0]) <= 2 * math.hypot(a[key][1], b[key][1]) for a in t for b in t)
    return ok


def static_dJ(o, xm):
    """J_a, J_b: block-mean J1 in blocks with d > xm/2 and d < -xm/2 (blocks shorter than tau_K)."""
    b = blocks(o)
    d = b[:, 7] - b[:, 8]
    a, c = b[d > xm / 2, 3], b[d < -xm / 2, 3]
    return float(a.mean()), float(c.mean()), int(len(a)), int(len(c))


# =============================================================================
# D.5 E20: telegraph signal, residence times, flip time
# =============================================================================

def arm_tip(d, N):
    """x_m: mode of the |d| histogram (bins of N/50, smoothed over 3 bins) = arm tip."""
    h, e = np.histogram(np.abs(d), bins=np.linspace(0, N, 51))
    hs = np.convolve(h, np.ones(3) / 3, mode="same")
    k = int(np.argmax(hs[1:])) + 1                    # skip the bin at |d| = 0
    return 0.5 * (e[k] + e[k + 1])


THR = 0.2   # telegraph thresholds +-0.2 N: the leg/corner cut of [CR] A.6 and stage 14 (documented choice;
            # the |d| mode at beta0 = 0.275 lies near the corner, so half the arm tip is not usable here)


def residences(t, d, thr):
    """Telegraph state with hysteresis thresholds +-thr ([LN] L36: half the arm tip); returns the
    residence times in the + and - states (first and last, censored, dropped)."""
    s = np.zeros(len(d), int)
    s[d >= thr], s[d <= -thr] = 1, -1
    idx = np.nonzero(s)[0]
    if len(idx) == 0:
        return np.array([]), np.array([])
    st = s[idx]
    ch = idx[1:][st[1:] != st[:-1]]                  # first sample of each new state
    tt = t[ch]
    sgn = s[ch]
    T = np.diff(tt)
    return T[sgn[:-1] == 1], T[sgn[:-1] == -1]


def flip_stats(outs):
    """Pooled residence statistics over seeds: tau_K = mean residence (both states), its error,
    T+ and T- means, number of residences, arm tip x_m."""
    Tp, Tm, xm = [], [], []
    for o in outs:
        s = o["series"]
        N = int(hval(o, "N"))
        d = s[:, 1] - s[:, 2]
        xm.append(arm_tip(d, N))
        p, m = residences(s[:, 0], d, THR * N)
        Tp += list(p)
        Tm += list(m)
    Tp, Tm = np.array(Tp), np.array(Tm)
    allT = np.concatenate([Tp, Tm])
    n = len(allT)
    f = lambda v: (float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v)))) if len(v) > 1 else (np.nan, np.nan)
    return {"tauK": f(allT), "Tp": f(Tp), "Tm": f(Tm), "n": n, "xm": float(np.mean(xm)),
            "spacing": float(np.median(np.diff(outs[0]["series"][:, 0])))}


def kappa(st, h):
    """kappa from ln(T+/T-) = 2 kappa h (two-state rates r e^{+-kappa h})."""
    (a, ea), (b, eb) = st["Tp"], st["Tm"]
    k = math.log(a / b) / (2 * h)
    return k, math.hypot(ea / a, eb / b) / (2 * h)


def linfit(x, y, e):
    """Weighted straight line y = c0 + c1 x; returns c0, c1, cov, chi2/dof."""
    A = np.vstack([np.ones_like(x), x]).T
    w = 1 / np.asarray(e) ** 2
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * y))
    chi = float(np.sum(w * (y - A @ p) ** 2) / max(len(x) - 2, 1))
    return float(p[0]), float(p[1]), cov, chi


# ---- driven SR analysis -------------------------------------------------------------------

def phase_table(o):
    cols, rows = o["phase"]
    a = np.array(rows, dtype=float)
    return {c: a[:, k] for k, c in enumerate(cols)}


def first_harmonic(o):
    """A1, phi of <d>(t_i) - eps_s (stroboscopic phase table, 100 points), complex amplitude
    c = (2/K) sum d_i e^{-i w t_i}; phase relative to the drive fundamental sin(w t)."""
    p = phase_table(o)
    d = p["n1"] - p["n2"]
    d = d - d.mean()
    K = len(d)
    th = 2 * np.pi * np.arange(K) / K
    a = 2 / K * np.sum(d * np.sin(th))
    b = 2 / K * np.sum(d * np.cos(th))
    return math.hypot(a, b), math.atan2(-b, a)        # d ~ A1 sin(th - phi)


def snr(o, tau):
    """SNR at the drive frequency from the series d(t): periodogram averaged over segments of
    8 whole periods (Welch, rectangular window); signal = line power minus the mean of the
    neighbouring 2x4 bins; noise = that mean per unit frequency (SNR in units of 1/time)."""
    s = o["series"]
    t, d = s[:, 0], s[:, 1] - s[:, 2]
    dt = float(np.median(np.diff(t)))
    per = int(round(tau / dt))
    seg = 8 * per
    n = len(d) // seg
    P = np.zeros(seg // 2 + 1)
    for k in range(n):
        x = d[k * seg:(k + 1) * seg]
        P += np.abs(np.fft.rfft(x - x.mean())) ** 2
    P /= n
    j = 8                                             # line of the drive: 8 periods per segment
    bg = np.concatenate([P[j - 5:j - 1], P[j + 2:j + 6]]).mean()
    # line power over the noise density bg / df (df = 1 / (seg dt)): SNR in units of 1/time, independent
    # of the segment length (the per-bin ratio grows with the segment length)
    return float((P[j] - bg) / bg / (seg * dt)), n


# =============================================================================
# Part D.6: the whole analysis -> product CSVs and data/results.pkl (read by tests and figures)
# =============================================================================

def cached(fam):
    with open(os.path.join(DATA, f"cache_{fam}.pkl"), "rb") as f:
        return list(pickle.load(f).values())


def write_csv(name, header, cols, rows):
    """Plain CSV with # header lines (project rules section 3)."""
    path = os.path.join(DATA, name)
    with open(path, "w", newline="\n") as f:
        f.write(f"# program = existing.py {VERSION}\n")
        for h in header:
            f.write(f"# {h}\n")
        f.write(",".join(cols) + "\n")
        for r in rows:
            f.write(",".join(f"{x:.10g}" if isinstance(x, (float, np.floating)) else str(x) for x in r) + "\n")
    return path


def e14(res):
    R1, DR7 = throughput_point(cached("R1")), {k: throughput_point(v) for k, v in group(cached("DR7")).items()}
    fams = {"DR1": cached("DR1"), "DR2": cached("DR2"), "DR3": cached("DR3"), "DR5": cached("DR5")}
    rows = {f: throughput_table(o) for f, o in fams.items()}
    jinf = {0.1: DR7[(200, 0.175, 0.375)]["Jtot"], 0.05: DR7[(200, 0.225, 0.325)]["Jtot"]}
    fits = {0.1: large_tau_fit(rows["DR1"], jinf[0.1], 2 * 6.64),
            0.05: large_tau_fit(rows["DR2"], jinf[0.05], 2 * 7.41)}
    byN = {200: rows["DR1"]}
    for N in (50, 100, 300, 400):
        byN[N] = [r for r in rows["DR3"] if r["N"] == N]
    res["e14"] = {"R1": R1, "DR7": DR7, "rows": rows, "jinf": jinf, "fits": fits,
                  "collapse": collapse(byN, (0.125, 10.0)), "byN": byN}
    out = []
    for f, rr in rows.items():
        for r in rr:
            out.append([f, r["N"], r["dbeta"], r["tau"], r["tau"] / r["N"], r["seeds"], *r["J1"], *r["J2"],
                        *r["Jtot"], *r["dJ"]])
    write_csv("TE14_throughput.csv", ["E14 throughput: exit currents J1, J2, Jtot = J1 + J2 (time averages over "
                                      "whole periods) of stage-9 runs; error = larger of block and seed error",
                                      f"static beta0 (R1) Jtot = {R1['Jtot'][0]:.6f} +- {R1['Jtot'][1]:.6f}; "
                                      f"tau -> inf (DR7) {jinf[0.1][0]:.6f} (dbeta 0.1), {jinf[0.05][0]:.6f} (0.05)"],
              ["family", "N", "dbeta", "tau", "tau_over_N", "seeds", "J1", "J1_err", "J2", "J2_err",
               "Jtot", "Jtot_err", "dJ", "dJ_err"], out)


def e18(res):
    sets = [(0.1, "DR3", N, [o for o in cached("DR3") if int(hval(o, "N")) == N]) for N in (50, 100)]
    sets += [(0.1, "DR1", 200, cached("DR1"))]
    sets += [(0.1, "DR3", N, [o for o in cached("DR3") if int(hval(o, "N")) == N]) for N in (300, 400)]
    sets += [(0.05, "EX3", 50, list(ex_outs("EX3_N50_").values())), (0.05, "DR2", 200, cached("DR2")),
             (0.05, "EX3", 400, list(ex_outs("EX3_N400_").values()))]
    sp1 = [o for o in cached("SP1") if abs(hval(o, "dbeta") - 0.1) < 1e-9]
    rows, curves = [], {}
    for db, src, N, outs in sets:
        ar = area_rows(outs)
        o1, o2 = onset(ar, 1), onset(ar, 2)
        rows.append([db, N, src, *o1, *o2])
        curves[(db, N)] = ar
    curves[("SP1", 100)] = area_rows(sp1)
    r1 = [r for r in rows if r[0] == 0.1]
    fit = fit_h18a([r[1] for r in r1], [r[3] for r in r1], [r[4] for r in r1])
    u = 1 / np.array([r[1] for r in r1], float)
    c0, c1, cov, chi = linfit(u, np.array([r[3] for r in r1]), np.array([r[4] for r in r1]))
    res["e18"] = {"rows": rows, "fit_sqrt": fit, "fit_inv": (c0, math.sqrt(cov[0, 0]), c1, math.sqrt(cov[1, 1]), chi),
                  "curves": curves}
    write_csv("TE18_onset_vs_N.csv", ["E18 hysteresis onset tau_c/N by the stage-9 D29 rule (line through "
                                      "0.002 <= A/N^2 <= 0.01, zero crossing); error = larger of fit and bootstrap",
                                      f"fit dbeta 0.1: tau_c/N = c + b N^-1/2: c = {fit[0]:.3f} +- {fit[1]:.3f}, "
                                      f"b = {fit[2]:.2f} +- {fit[3]:.2f}, chi2/dof {fit[4]:.2f}; "
                                      f"c + b/N: c = {c0:.3f} +- {math.sqrt(cov[0, 0]):.3f}, chi2/dof {chi:.2f}"],
              ["dbeta", "N", "source", "onset_one_lobe", "err", "n_points", "onset_both_lobes", "err2", "n2"], rows)


def e37(res):
    rows = []
    for fam in ("DR1", "DR2", "DR3"):
        for (N, db, tau), outs in group(cached(fam)).items():
            f = fano_point(outs)
            rows.append([fam, N, db, tau, tau / N, len(outs), f["Tw"], *f["F1"], *f["F2"], *f["Ftot"]])
    stat = {"R1": fano_point(cached("R1"))}
    for k, v in group(cached("DR7")).items():
        stat[f"DR7_{k[1]:g}_{k[2]:g}"] = fano_point(v)
    win = {k: fano_windows(v) for k, v in group(list(ex_outs("EX2_").values())).items()}
    import fcs_exact
    ex = fcs_exact.exact_cases()
    ex1 = {}
    for case in ("static", "tau30", "tau120"):
        o = list(ex_outs(f"EX1_N6_{case}_").values())
        ex1[case] = fano_windows(o)
    so = list(ex_outs("EX2_N100_static").values())
    dJ = [static_dJ(o, 2 * THR * 100) for o in so]
    Ja, Jb = float(np.mean([d[0] for d in dJ])), float(np.mean([d[1] for d in dJ]))
    res["e37"] = {"rows": rows, "static": stat, "windows": win, "exact": ex, "ex1": ex1, "dJ100": (Ja, Jb)}
    write_csv("TE37_fano.csv", ["E37 Fano factor F = Var Q / <Q> of exit counts in windows of T_w (whole periods), "
                                "from the 20 blocks of the stage-9 runs; seed means removed per seed",
                                "static: " + "; ".join(f"{k} F1 {v['F1'][0]:.3g} +- {v['F1'][1]:.2g}, Ftot "
                                                        f"{v['Ftot'][0]:.3g} +- {v['Ftot'][1]:.2g}" for k, v in stat.items())],
              ["family", "N", "dbeta", "tau", "tau_over_N", "seeds", "T_w", "F1", "F1_err", "F2", "F2_err",
               "Ftot", "Ftot_err"], rows)
    wr = []
    for k, ws in win.items():
        for w in ws:
            wr.append([k[0], k[1], k[2], w["Tw"], *w["F1"], *w["Ftot"]])
    for case, ws in ex1.items():
        for w in ws:
            wr.append([6, case, ex[case][2], w["Tw"], *w["F1"], *w["Ftot"]])
    write_csv("TE37_fano_windows.csv", ["E37 F(T_w) against the window length: EX2 (N = 100, 200; dbeta = 0.1; "
                                        "static rows: dbeta column = beta1) and EX1 (N = 6; column 3 = exact F1)"],
              ["N", "dbeta_or_case", "tau_or_exact", "T_w", "F1", "F1_err", "Ftot", "Ftot_err"], wr)


def e20(res):
    cal = {}
    for N in EX4_NS + (200,):
        for h in (0.0, 0.01):
            o = list(ex_outs(f"EX4_N{N}_h{h:g}_", series=True).values())
            if o:
                cal[(N, h)] = flip_stats(o)
                if h == 0.0:                                 # x_m: mean |d| on the legs (|d| > 0.2 N)
                    d = np.concatenate([x["series"][:, 1] - x["series"][:, 2] for x in o])
                    cal[(N, h)]["xleg"] = float(np.mean(np.abs(d[np.abs(d) > THR * N])))
    Ns = np.array(EX4_NS, float)
    tk = np.array([cal[(N, 0.0)]["tauK"] for N in EX4_NS])
    c0, a, cov_a, chi_a = linfit(Ns, np.log(tk[:, 0]), tk[:, 1] / tk[:, 0])
    z0, z, cov_z, chi_z = linfit(np.log(Ns), np.log(tk[:, 0]), tk[:, 1] / tk[:, 0])
    kN = [N for N in EX4_NS if cal[(N, 0.01)]["n"] >= 20]
    kp = np.array([kappa(cal[(N, 0.01)], 0.01) for N in kN])
    g0, gam, cov_g, chi_g = linfit(np.log(np.array(kN, float)), np.log(kp[:, 0]), kp[:, 1] / kp[:, 0])
    fast = {}
    for fam, sel in (("DR3", lambda o: hval(o, "tau") / hval(o, "N") <= 0.25), ("DR5", lambda o: True),
                     ("R1", lambda o: True)):
        for k, v in group([o for o in cached(fam) if sel(o) and "series" in o]).items():
            fast[(fam,) + k] = flip_stats(v)
    sr = {}
    for (N, h, tau), outs in group(list(ex_outs("EX5_", series=True).values())).items():
        A = [first_harmonic(o) for o in outs]
        S = [snr(o, tau)[0] for o in outs]
        sr[(N, h, tau)] = {"A1": pool([x[0] for x in A], [0] * len(A)), "phi": pool([x[1] for x in A], [0] * len(A)),
                           "snr": pool(S, [0] * len(S))}
    res["e20"] = {"cal": cal, "a": (a, math.sqrt(cov_a[1, 1]), chi_a), "z": (z, math.sqrt(cov_z[1, 1]), chi_z),
                  "gamma": (gam, math.sqrt(cov_g[1, 1]), chi_g, math.exp(g0)), "fast": fast, "sr": sr,
                  "kN": kN, "kappa": kp, "hs": None}
    rows = [[N, h, *cal[(N, h)]["tauK"], cal[(N, h)]["n"], *cal[(N, h)]["Tp"], *cal[(N, h)]["Tm"],
             cal[(N, h)].get("xleg", np.nan)] for (N, h) in cal]
    write_csv("TE20_calibration.csv", ["E20 calibration (EX4, static beta0 -+ h): residence times between the "
                                       "telegraph thresholds +-0.2 N; tau_K = mean residence",
                                       f"ln tau_K = c + a N: a = {a:.5f} +- {math.sqrt(cov_a[1, 1]):.5f} (chi2/dof {chi_a:.1f}); "
                                       f"tau_K ~ N^z: z = {z:.3f} +- {math.sqrt(cov_z[1, 1]):.3f} (chi2/dof {chi_z:.1f}); "
                                       f"kappa ~ N^gamma: gamma = {gam:.3f} +- {math.sqrt(cov_g[1, 1]):.3f}"],
              ["N", "h", "tauK", "tauK_err", "n_res", "T_plus", "T_plus_err", "T_minus", "T_minus_err", "x_leg"], rows)
    write_csv("TE20_sr.csv", ["E20 system-size SR (EX5): square wave amplitude h0 at tau; A1, phi = first harmonic "
                              "of <d>(t_i) (d ~ A1 sin(wt - phi)); SNR = line/background of the d(t) periodogram "
                              "(8-period segments), in 1/time units; errors = seed sem (3 seeds)"],
              ["N", "h0", "tau", "A1", "A1_err", "phi", "phi_err", "SNR", "SNR_err"],
              [[k[0], k[1], k[2], *v["A1"], *v["phi"], *v["snr"]] for k, v in sr.items()])


def analyse():
    res = {}
    for f in (e14, e18, e37, e20):
        f(res)
        print(f.__name__, "done")
    with open(os.path.join(DATA, "results.pkl"), "wb") as fh:
        pickle.dump(res, fh)
    return res


def results():
    with open(os.path.join(DATA, "results.pkl"), "rb") as fh:
        return pickle.load(fh)


def main(argv):
    if argv and argv[0] == "runs":
        for fam in argv[1:]:
            runs = FAMILIES[fam]()
            print(f"{fam}: {len(runs)} runs, {execute(runs)} new")
    elif argv and argv[0] == "ex5":
        h0, tau1 = float(argv[1]), float(argv[2])
        runs = ex5_runs(h0, tau1)
        print(f"EX5: {len(runs)} runs, {execute(runs)} new")
    elif argv and argv[0] == "cache":
        D = driven()
        for fam in ("DR1", "DR2", "DR3", "DR5", "DR7"):
            print(fam, len(cache(fam, family_paths(fam), workers=int(argv[1]) if len(argv) > 1 else 3)))
        print("R1", len(cache("R1", r1_paths())))
        print("SP1", len(cache("SP1", sp1_paths())))
    elif argv and argv[0] == "analyse":
        analyse()
    else:
        print(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
