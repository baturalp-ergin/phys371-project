"""errbudget.py - stage 18: final error budget (E22) and estimator systematics (E23).

Specification: ERRBUDGET_2SPECIES.md (physics Part A, method Part B, tests Part C, table Part F).
New runs call the folder-6 binary "../6) Two-Species BKL Monte Carlo/tasep2(.exe)" v1.2 by relative
path; files of stages 9, 15, 16, 17 are read in place (never copied).

  py -3.12 errbudget.py runs EB1 [EB2 ...]   run missing files of the families (14 workers, normal priority)
  py -3.12 errbudget.py analyse               all analyses -> data/results.pkl and the TE*.csv products
  py -3.12 errbudget.py table                 final error table data/TE22_error_budget.csv/.md
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"                       # project rule: one thread per pool worker

import csv
import glob
import hashlib
import importlib.util
import math
import pickle
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.dont_write_bytecode = True
VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, "..")
STAGE = {k: os.path.join(CODE, v) for k, v in {
    5: "5) Two-Species TASEP Exact", 6: "6) Two-Species BKL Monte Carlo", 9: "9) Two Species Large N Driven",
    13: "13) Two Species C Round", 15: "15) Two Species Drive Amplitude", 16: "16) Two Species Drive Protocols B",
    17: "17) Two Species Existing Data"}.items()}
EXE = os.path.join(STAGE[6], "tasep2" + (".exe" if os.name == "nt" else ""))
TASEP2_C = os.path.join(STAGE[6], "tasep2.c")
DATA = os.path.join(HERE, "data")
RUNS = os.path.join(DATA, "runs")             # raw run files (not tracked by Git)
B0 = 0.275                                     # working point beta0 (project rules section 2)
WORKERS = 14
INITS = ("empty", "all1")                      # alternate per seed (documented choice, stages 9-17)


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


def existing():
    return load("existing", os.path.join(STAGE[17], "existing.py"))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


# =============================================================================
# Part B.2: run families. Seeds 18 000 000 + 100 000 family + 100 point + k (all distinct).
# =============================================================================

def seed(fam, point, k):
    return 18_000_000 + 100_000 * fam + 100 * point + k


def dr_lengths(N, tau):
    """Stage-9 run-length rule: warm >= 20 periods and >= 5e4 time units; run >= 2000 periods and
    >= 2e6 N/200 time units (multiple of 20 blocks)."""
    warm = max(20, math.ceil(5e4 / tau - 1e-9))
    periods = max(2000, math.ceil(2e6 * N / 200 / tau - 1e-9))
    return warm, 20 * math.ceil(periods / 20)


def drive(N, db, tau, sd, init, periods, warm, blocks, extra=()):
    """tasep2 arguments of a square-wave drive run."""
    return [N, 1.0, 1.0, B0, B0, 1.0, 0.0, 0.0, sd, "--drive", B0, db, tau, "--periods", periods,
            "--warm-periods", warm, "--blocks", blocks, "--init", init, *extra]


def static(N, T, sd, init, blocks=20, warm=1e5, extra=()):
    return [N, 1.0, 1.0, B0, B0, 1.0, warm, T, sd, "--blocks", blocks, "--init", init, *extra]


EB1_POINTS = [(0.1, 140), (0.1, 300), (0.1, 610), (0.1, 1330), (0.1, 2000), (0.05, 300), (0.05, 1500)]


def eb1_pk(tau):
    """(periods P, periods per block k): P >= max(2000, 2e6/tau) + 100 and <= 1000 blocks of k whole
    periods (tasep2's jackknife over blocks is O(B^2): one block per period made tau = 140 runs ~50x slower)."""
    P0 = max(2000, math.ceil(2e6 / tau)) + 100
    k = math.ceil(P0 / 1000)
    return k * math.ceil(P0 / k), k


def eb1_args(p, db, tau, sd, init):
    P, k = eb1_pk(tau)                         # no warm-up: transient analysed post hoc (B.1.5)
    return drive(200, db, tau, sd, init, P, 0, P // k, ("--series", 20 * P))


def eb1():
    return [(f"EB1_db{db:g}_tau{tau}_s{k}", eb1_args(p, db, tau, seed(1, p, k), INITS[k % 2]))
            for p, (db, tau) in enumerate(EB1_POINTS) for k in range(20)]


def eb2():
    return [(f"EB2_N{N}_static_s{k}", static(N, 1e7, seed(2, p, k), INITS[k % 2], extra=("--series", 200000)))
            for p, N in enumerate((100, 200)) for k in range(20)]


def eb3_grid():
    """(N, dbeta, x = tau/N, seeds): EB3a/b (dbeta 0.1, N 50-400), EB3c (0.05, N 100, 200), EB3d (N 800)."""
    g = [(N, 0.1, x, 10) for N in (50, 100, 200, 400) for x in np.linspace(4, 12, 13)]
    g += [(N, 0.05, x, 10) for N in (100, 200) for x in np.linspace(4, 30, 12)]
    g += [(800, 0.1, x, 6) for x in np.linspace(5, 10, 7)]
    return g


def eb3e_grid():
    """EB3e (added in step 2): 8 dense points across the initial rise, so that the D29 window
    (0.002 <= A/N^2 <= 0.01) holds >= 4 points at every N; centre = stage-17 fit 5.2 + 20.5/sqrt(N)
    (dbeta 0.1), linear 6-12 for dbeta 0.05. N = 800: 6 seeds, 1000 periods (cost)."""
    g = [(N, 0.1, x, 10) for N in (50, 100, 200, 400)
         for x in np.round(np.linspace(-0.3, 0.75, 8) + 5.2 + 20.5 / math.sqrt(N), 3)]
    g += [(N, 0.05, x, 10) for N in (100, 200) for x in np.linspace(6.3, 11.7, 8)]
    g += [(800, 0.1, x, 6) for x in np.round(np.linspace(-0.3, 0.75, 8) + 5.2 + 20.5 / math.sqrt(800), 3)]
    return g


def eb3e():
    base = {(N, db, int(round(x * N))) for N, db, x, _ in eb3_grid()}
    out = []
    for p, (N, db, x, ns) in enumerate(eb3e_grid()):
        tau = int(round(x * N))
        if (N, db, tau) in base:               # same point already in the base grid: no duplicate
            continue
        warm, periods = dr_lengths(N, tau)
        if N == 800:
            periods = 1000
        out += [(eb3_name(N, db, tau, k), drive(N, db, tau, seed(7, p, k), INITS[k % 2], periods, warm, 20))
                for k in range(ns)]
    return out


def eb3_name(N, db, tau, k):
    return f"EB3_N{N}_db{db:g}_tau{tau}_s{k}"


def eb3(sub=None):
    out = []
    for p, (N, db, x, ns) in enumerate(eb3_grid()):
        part = "d" if N == 800 else ("c" if db == 0.05 else ("b" if N == 400 else "a"))
        if sub and part not in sub:
            continue
        tau = int(round(x * N))
        warm, periods = dr_lengths(N, tau)
        out += [(eb3_name(N, db, tau, k), drive(N, db, tau, seed(3, p, k), INITS[k % 2], periods, warm, 20))
                for k in range(ns)]
    return out


EB4_N, EB4_DB, EB4_SEEDS, EB4_DT = (200, 400, 800, 1600), (0.1, 0.05), 8, 10


def eb4_tag(db, tau, k):
    return f"AM_db{db:g}_tau{tau}_s{k}"         # stage-15 sdamp.tag format (its readers are reused)


def eb4():
    out = []
    for p, (N, db) in enumerate([(N, db) for N in EB4_N for db in EB4_DB]):
        tau = 25 * N
        for k in range(EB4_SEEDS):
            args = [N, 1, 1, 0, 0, 1, 0, 0, seed(4, p, k), "--drive", B0, db, tau, "--periods", 10,
                    "--warm-periods", 3, "--blocks", 10, "--series", 0, "--init", INITS[k % 2],
                    "--snapshots", tau // EB4_DT, 10]
            out.append((os.path.join("eb4", f"N{N}", eb4_tag(db, tau, k)), args))
    return out


def eb5():
    out = []
    pts = [("N100_static", static(100, 2e6, 0, "empty")),
           ("N100_tau700", drive(100, 0.1, 700, 0, "empty", 2860, 72, 20)),
           ("N6_tau30", drive(6, 0.1, 30, 0, "empty", 33340, 20, 20))]
    for p, (nm, a) in enumerate(pts):
        for k in range(20):
            for m in ("bkl", "naive"):
                b = list(a)
                b[8] = seed(5, p, k)
                b[b.index("empty")] = INITS[k % 2]
                out.append((f"EB5_{nm}_{m}_s{k}", b + ["--method", m]))
    return out


def eb6():
    db, tau = 0.1, 610
    return [(f"EB6_db{db:g}_tau{tau}_s{k}", eb1_args(2, db, tau, 2_800_000 + k, INITS[k % 2])) for k in range(20)]


FAMILIES = {"EB1": eb1, "EB2": eb2, "EB3a": lambda: eb3("a"), "EB3b": lambda: eb3("b"),
            "EB3c": lambda: eb3("c"), "EB3d": lambda: eb3("d"), "EB4": eb4, "EB5": eb5, "EB6": eb6, "EB3e": lambda: eb3e()}


def run_path(name):
    return os.path.join(RUNS, name + ".csv")


def args_text(args):
    return "# run_args = " + " ".join(str(a) for a in args)


def is_current(name, args):
    path = run_path(name)
    if not os.path.exists(path):
        return False
    with open(path) as f:
        return any(f.readline().rstrip("\n") == args_text(args) for _ in range(4))


def run_file(name, args):
    """Run tasep2 into data/runs/<name>.csv with 4 driver header lines (stage 13/17 format)."""
    path = run_path(name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    flags = subprocess.NORMAL_PRIORITY_CLASS if os.name == "nt" else 0   # Batur 2026-12-17: normal priority
    subprocess.run([EXE] + [str(a) for a in args] + ["--out", tmp], check=True, creationflags=flags,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(tmp) as f:
        body = f.read()
    head = (f"# driver = errbudget.py {VERSION}\n# tasep2_c_sha256 = {sha256(TASEP2_C)}\n"
            f"{args_text(args)}\n# exe_sha256 = {sha256(EXE)}\n")
    with open(path, "w", newline="\n") as f:
        f.write(head + body)
    os.remove(tmp)


def cost(args):
    """Rough cost (events) for largest-first ordering: 0.18 N events per time unit."""
    N = float(args[0])
    if "--drive" in args:
        tau = float(args[args.index("--drive") + 3])
        t = tau * (float(args[args.index("--periods") + 1]) + float(args[args.index("--warm-periods") + 1]))
    else:
        t = float(args[6]) + float(args[7])
    return 0.18 * N * t * (4 if "naive" in args else 1)


def execute(runs, workers=WORKERS, log=None):
    todo = sorted([r for r in runs if not is_current(*r)], key=lambda r: -cost(r[1]))
    done = [0]

    def one(r):
        run_file(*r)
        done[0] += 1
        if log:
            with open(log, "a") as f:
                f.write(f"{done[0]}/{len(todo)} {r[0]}\n")

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one, todo))
    return len(todo)


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "runs":
    fams = sys.argv[2:]
    allruns = [r for f in fams for r in FAMILIES[f]()]
    print(f"{len(allruns)} runs, est. {sum(cost(a) for _, a in allruns) / 1e7 / 3600:.2f} h CPU at 1e7 events/s")
    n = execute(allruns, log=os.path.join(DATA, "run_log.txt"))
    print("executed:", n)
    sys.exit(0)


# =============================================================================
# Part B.1: statistics toolkit (one implementation for every number)
# =============================================================================

def acf(x):
    """Normalised autocorrelation function by FFT (biased estimator, standard for tau_int)."""
    x = np.asarray(x, float) - np.mean(x)
    n = x.size
    f = np.fft.rfft(x, 2 * n)
    a = np.fft.irfft(f * np.conj(f))[:n]
    return a / a[0] if a[0] > 0 else np.zeros(n)


def tau_int(x, c=5.0):
    """Integrated autocorrelation time (Sokal automatic window, c = 5): tau = 1/2 + sum_{t<=M} rho(t),
    smallest M >= c tau(M). Returns (tau, error, M); error = tau sqrt(2(2M+1)/n) (Madras-Sokal)."""
    r = acf(x)
    n = r.size
    s = 0.5
    for M in range(1, n // 2):
        s += r[M]
        if M >= c * s:
            break
    s = max(s, 0.5)
    return float(s), float(s * math.sqrt(2 * (2 * M + 1) / n)), M


def block_err(x, L):
    """Error of the mean from blocks of L consecutive samples (std of block means / sqrt(n_b))."""
    x = np.asarray(x, float)
    nb = x.size // L
    if nb < 2:
        return np.nan
    b = x[:nb * L].reshape(nb, L).mean(1)
    return float(b.std(ddof=1) / math.sqrt(nb))


def blocking(x, min_blocks=32):
    """Flyvbjerg-Petersen blocking: error of the mean at each halving level; plateau = maximum over
    levels with >= min_blocks blocks. Returns (plateau, list of (level, error))."""
    x = np.asarray(x, float)
    out, lev = [], 0
    while x.size >= min_blocks:
        out.append((lev, float(x.std(ddof=1) / math.sqrt(x.size))))
        x = 0.5 * (x[:x.size // 2 * 2:2] + x[1:x.size // 2 * 2:2])
        lev += 1
    return max(e for _, e in out), out


def mser5(x):
    """MSER-5 truncation (White 1997): batch means of 5; d minimises sum_{i>d}(y_i - ybar_d)^2/(n-d)^2
    over d <= n/2. Returns the cut in samples (5 d)."""
    y = np.asarray(x, float)
    y = y[:y.size // 5 * 5].reshape(-1, 5).mean(1)
    n = y.size
    best, dbest = np.inf, 0
    cs, cs2 = np.cumsum(y[::-1])[::-1], np.cumsum((y ** 2)[::-1])[::-1]
    for d in range(n // 2):
        m = n - d
        ss = cs2[d] - cs[d] ** 2 / m
        v = ss / m ** 2
        if v < best:
            best, dbest = v, d
    return 5 * dbest


def jackknife(fun, groups):
    """Delete-one jackknife over groups (list of arrays/items): (value, error, bias)."""
    full = fun(groups)
    n = len(groups)
    vals = np.array([fun(groups[:i] + groups[i + 1:]) for i in range(n)])
    ok = np.isfinite(vals)
    if ok.sum() < 3:
        return full, np.nan, np.nan
    vals = vals[ok]
    n = vals.size
    m = vals.mean()
    return full, float(math.sqrt((n - 1) / n * np.sum((vals - m) ** 2))), float((n - 1) * (m - full))


def seed_stats(x, e):
    """Pool seed values x with per-seed errors e: mean, sigma_seed, sigma_block, R, chi2, dof, p."""
    from scipy import stats as st
    x, e = np.asarray(x, float), np.asarray(e, float)
    ok = np.isfinite(x) & np.isfinite(e) & (e > 0)
    x, e = x[ok], e[ok]
    n = x.size
    m = float(x.mean())
    ss = float(x.std(ddof=1) / math.sqrt(n))
    sb = float(math.sqrt(np.sum(e ** 2)) / n)
    chi = float(np.sum((x - m) ** 2 / e ** 2))
    return {"mean": m, "s_seed": ss, "s_block": sb, "R": ss / sb, "chi2": chi, "dof": n - 1,
            "inside": bool(st.chi2.ppf(0.00135, n - 1) <= chi <= st.chi2.ppf(0.99865, n - 1)), "n": n}


def sigma_stat(s):
    """Final rule (B.1.3, approved): n >= 10 seeds -> seed scatter; else larger of block and seed."""
    return s["s_seed"] if s["n"] >= 10 else max(s["s_seed"], s["s_block"])


# =============================================================================
# Readers
# =============================================================================

def read(path, keep=("current", "stats", "blocks", "phase_summary"), series=False):
    return existing().read_light(path, keep=keep, series=series)


def arr(o, sec):
    return np.array(o[sec][1], dtype=float)


def qty(o, name):
    return existing().quantity(o, name)[0]


def statv(o, name):
    for r in o["stats"][1]:
        if r[0] == name:
            return float(r[1])
    raise KeyError(name)


def exact_mod():
    return load("tasep2_exact", os.path.join(STAGE[5], "tasep2_exact.py"))


def loop_obs(p1, p2):
    """Spread and mean lobe area |A| = (|A1| + |A2|)/2 of the per-period stroboscopic samples
    p1, p2 (P x 100); nan area if the mean loop has not exactly two diagonal crossings."""
    sp = math.sqrt(np.mean(p1.var(0, ddof=1) + p2.var(0, ddof=1)))   # = sqrt(sum_i/100) for 100 phases
    try:
        A1, A2, _ = exact_mod().lobe_areas(p1.mean(0), p2.mean(0))
        A = 0.5 * (abs(A1) + abs(A2))
    except AssertionError:                     # not exactly two diagonal crossings
        A = np.nan
    return sp, A


def pmap(fun, items, workers=WORKERS):
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(fun, items, chunksize=1))


# =============================================================================
# EB1 / EB6: honesty of the error bars, tau_int, transient, run length (A.2, A.3, B.1)
# =============================================================================

OBS = ("n1", "n2", "J1", "J2", "spread", "A")


def eb1_file(path):
    """Compact per-period arrays of one EB1/EB6 run (blocks = periods, one stroboscopic sample per t_i)."""
    o = read(path, keep=("blocks", "stats"), series=True)
    b, se = arr(o, "blocks"), o["series"]
    N, tau = existing().hval(o, "N"), existing().hval(o, "tau")
    P = int(round(existing().hval(o, "periods")))
    k = P // b.shape[0]
    return {"path": path, "tau": tau, "N": N, "k": k, "n1": b[:, 7], "n2": b[:, 8],
            "J1": b[:, 3], "J2": b[:, 5], "p1": se[:20 * P, 1].reshape(P, 20), "p2": se[:20 * P, 2].reshape(P, 20),
            "cpu": statv(o, "cpu_seconds"), "t": statv(o, "t_final")}


def seed_obs(d, c, end=None, nbmax=50):
    """Six observables of one seed over periods [c, end) (rounded to whole blocks of k periods) with
    jackknife errors over groups of L = max(ceil(5 tau_int), B/nbmax) blocks. n, J from the [blocks]
    rows; spread and area from the 20 stroboscopic [series] samples per period (20-phase versions).
    tau_int in periods (block value times k). Returns (values, errors, tau_int dict, L in periods)."""
    k = d["k"]
    cb = -(-c // k)
    eb = None if end is None else end // k
    s = {q: d[q][cb:eb] for q in ("n1", "n2", "J1", "J2")}
    B = s["n1"].size
    ph = {q: d[q][cb * k:cb * k + B * k].reshape(B, k, 20) for q in ("p1", "p2")}
    m = (s["n1"] - s["n2"]) / d["N"]
    ti = {"m": tau_int(m)[0] * k, "sign": tau_int(np.sign(m))[0] * k, "n1": tau_int(s["n1"])[0] * k,
          "J1": tau_int(s["J1"])[0] * k}
    L = max(math.ceil(5 * max(ti["m"], ti["n1"], ti["J1"]) / k), math.ceil(B / nbmax))
    nb = B // L
    idx = [np.arange(i * L, (i + 1) * L) for i in range(nb)] if nb >= 2 else [np.arange(B)]

    def fun(groups):
        g = np.concatenate(groups)
        sp, A = loop_obs(ph["p1"][g].reshape(-1, 20), ph["p2"][g].reshape(-1, 20))
        return np.array([s["n1"][g].mean(), s["n2"][g].mean(), s["J1"][g].mean(), s["J2"][g].mean(), sp, A])

    full = fun(idx)
    if nb < 2:                                 # too short for a block error (run-length subsets only)
        return full, np.full(full.size, np.nan), ti, L * k
    vals = np.array([fun(idx[:i] + idx[i + 1:]) for i in range(nb)])
    with np.errstate(invalid="ignore"):
        err = np.sqrt((nb - 1) / nb * np.nansum((vals - np.nanmean(vals, 0)) ** 2, 0))
    err[~np.isfinite(full)] = np.nan
    return full, err, ti, L * k


def cut0(tau):
    """Stage-9 warm-up rule in periods: >= 20 periods and >= 5e4 time units."""
    return max(20, math.ceil(5e4 / tau - 1e-9))


def eb1_point(files):
    ds = pmap(eb1_file, files)
    tau = ds[0]["tau"]
    c0 = cut0(tau)
    res = {"tau": tau, "N": ds[0]["N"], "c0": c0, "seeds": len(ds)}
    V, E, TI = [], [], []
    for d in ds:
        v, e, ti, L = seed_obs(d, c0)
        V.append(v); E.append(e); TI.append(ti)
    V, E = np.array(V), np.array(E)
    res["stats"] = {k: seed_stats(V[:, j], E[:, j]) for j, k in enumerate(OBS)}
    res["tau_int"] = {k: (float(np.mean([t[k] for t in TI])), float(np.std([t[k] for t in TI], ddof=1) / math.sqrt(len(TI))))
                      for k in TI[0]}
    res["values"] = V
    # transient: MSER-5 per seed on n1 + n2 and |m|, point cut = max over seeds
    ms = [d["k"] * max(mser5(d["n1"] + d["n2"]), mser5(np.abs(d["n1"] - d["n2"]))) for d in ds]
    res["mser"] = ms
    cm = max(ms)
    res["cut_mser"] = cm
    for nm, c in (("mser", cm), ("c100", 100), ("c0", c0), ("c_zero", 0)):
        Vc = np.array([seed_obs(d, c)[0] for d in ds])
        res[f"mean_{nm}"] = np.nanmean(Vc, 0)
    # run length: sigma_seed against T = T_full / 2^k (k = 0..4)
    P = ds[0]["n1"].size * ds[0]["k"] - c0
    rl = []
    for k in range(5):
        end = c0 + P // 2 ** k
        Vk = np.array([seed_obs(d, c0, end)[0] for d in ds])
        rl.append((P // 2 ** k, np.nanstd(Vk, 0, ddof=1) / math.sqrt(len(ds))))
    res["runlength"] = rl
    # seed-stream independence: corr of per-period m between seeds 2j, 2j+1
    cors = []
    for j in range(0, len(ds) - 1, 2):
        a = (ds[j]["n1"] - ds[j]["n2"])[-(-c0 // ds[j]["k"]):]
        b = (ds[j + 1]["n1"] - ds[j + 1]["n2"])[-(-c0 // ds[j]["k"]):]
        n = min(a.size, b.size)
        cors.append((float(np.corrcoef(a[:n], b[:n])[0, 1]), n))
    res["cross_corr"] = cors
    res["cpu_per_t"] = float(np.mean([d["cpu"] / d["t"] for d in ds]))
    return res


def eb1_all():
    out = {}
    for db, tau in EB1_POINTS:
        files = sorted(glob.glob(run_path(f"EB1_db{db:g}_tau{tau}_s*")))
        out[(db, tau)] = eb1_point(files)
        print(f"EB1 db={db} tau={tau}: R = " + ", ".join(f"{k} {out[(db, tau)]['stats'][k]['R']:.2f}" for k in OBS), flush=True)
    files = sorted(glob.glob(run_path("EB6_db0.1_tau610_s*")))
    out["EB6"] = eb1_point(files)
    return out


# =============================================================================
# EB2: static flip time (ACF of d = n1 - n2)
# =============================================================================

def eb2_file(path):
    o = read(path, keep=("stats",), series=True)
    s = o["series"]
    d = s[:, 1] - s[:, 2]
    dt = s[1, 0] - s[0, 0]
    r = acf(d)
    lags = np.arange(r.size) * dt
    sel = (r > 0.2) & (r < 0.8) & (np.arange(r.size) < np.argmax(r < 0.2))
    t_acf = -1 / np.polyfit(lags[sel], np.log(r[sel]), 1)[0] if sel.sum() >= 3 else np.nan
    return {"t_acf": float(t_acf), "tau_int": tau_int(d)[0] * dt, "absm": float(np.mean(np.abs(d))) / existing().hval(o, "N")}


def eb2_all():
    out = {}
    for N in (100, 200):
        r = pmap(eb2_file, sorted(glob.glob(run_path(f"EB2_N{N}_static_s*"))))
        out[N] = {k: (float(np.nanmean([x[k] for x in r])), float(np.nanstd([x[k] for x in r], ddof=1) / math.sqrt(len(r))))
                  for k in r[0]}
        print(f"EB2 N={N}: t_acf {out[N]['t_acf'][0]:.4g} +- {out[N]['t_acf'][1]:.2g}", flush=True)
    return out


# =============================================================================
# EB3: hysteresis onset against N with several estimators (A.4, A.5 ii)
# =============================================================================

def _read3(path):
    return read(path)


def eb3_rows():
    """{(N, dbeta): rows} with point_row of stage 9 and per-seed areas."""
    D = existing().driven()
    files = sorted(glob.glob(run_path("EB3_*")))
    outs = pmap(_read3, files)
    rows = {}
    for o in existing().group(outs).values():
        r = D.point_row(o)
        a = np.array([0.5 * (abs(x) + abs(y)) if c == 2 else np.nan for x, y, c in zip(r["A1"], r["A2"], r["crossings"])])
        r["a_seed"] = a
        r["s_seed"] = np.array([0.5 * (x - y) if c == 2 else np.nan for x, y, c in zip(r["A1"], r["A2"], r["crossings"])])
        if np.isfinite(a).sum() >= 2:
            se = np.nanstd(a, ddof=1) / math.sqrt(np.isfinite(a).sum())
            r["A_err"] = se if r["seeds"] >= 10 else max(se, r["A_err_b"])
        else:
            r["A_err"] = np.nan
        rows.setdefault((r["N"], r["dbeta"]), []).append(r)
    return {k: sorted(v, key=lambda r: r["tau"]) for k, v in sorted(rows.items())}


def rise(x, a, lo=0.002, hi=0.01):
    """D29 rule (stage-9 test_driven.rise_onset); nan if fewer than 4 points in the window."""
    T = existing().test_driven()
    try:
        x0, e, n = T.rise_onset(x, a, lo, hi)
    except (IndexError, ValueError, np.linalg.LinAlgError, TypeError):
        return np.nan
    return x0 if n >= 4 else np.nan


def sigmoid_fit(x, a, e):
    from scipy.optimize import curve_fit
    f = lambda x, As, x0, w: As / (1 + np.exp(-(x - x0) / w))
    ok = np.isfinite(a)
    try:
        p, _ = curve_fit(f, x[ok], a[ok], p0=(np.nanmax(a), np.median(x), 1.0),
                         sigma=np.where(np.isfinite(e[ok]) & (e[ok] > 0), e[ok], np.nanmax(e)), maxfev=20000)
    except (RuntimeError, ValueError):
        return np.nan, np.nan, np.nan
    return p[1], p[0], abs(p[2])


def threshold(x, a, level):
    ok = np.isfinite(a)
    x, a = x[ok], a[ok]
    i = np.where(a >= level)[0]
    if i.size == 0 or i[0] == 0:
        return np.nan
    i = i[0]
    return x[i - 1] + (level - a[i - 1]) * (x[i] - x[i - 1]) / (a[i] - a[i - 1])


WIN_LO = np.round(np.arange(0.001, 0.00401, 0.0005), 4)
WIN_HI = np.round(np.arange(0.006, 0.02001, 0.002), 4)


def zero_cross(x, sa):
    """Window-free onset: last up-crossing of the signed one-lobe area (sign fixed by the largest tau),
    linear interpolation (the loop reverses below it; stage 14 exact tau*/N)."""
    ok = np.isfinite(sa)
    x, sa = x[ok], sa[ok] * np.sign(sa[ok][-1])
    i = np.where((sa[:-1] < 0) & (sa[1:] >= 0))[0]
    if i.size == 0:
        return np.nan
    i = i[-1]
    return x[i] - sa[i] * (x[i + 1] - x[i]) / (sa[i + 1] - sa[i])


def onsets(x, a, e):
    """All pre-registered onset estimators of one curve A/N^2(x). Points below the area minimum
    (reversed loop, |A| rising again towards small tau) are excluded from every estimator."""
    k = int(np.nanargmin(np.where(np.isfinite(a), a, np.inf)))
    x, a, e = x[k:], a[k:], e[k:]
    x0, As, w = sigmoid_fit(x, a, e)
    r = {"d29": rise(x, a), "inflection": x0, "As": As, "width": w}
    for q in (0.10, 0.25, 0.50):
        r[f"thr{int(100 * q)}"] = threshold(x, a, q * As) if np.isfinite(As) else np.nan
    for lv in (0.005, 0.01, 0.02):
        r[f"abs{lv:g}"] = threshold(x, a, lv)
    return r


def onset_study(rows, n_boot=500, seed=18):
    N = rows[0]["N"]
    x = np.array([r["tau"] / N for r in rows])
    a = np.array([r["A"] for r in rows]) / N ** 2
    e = np.array([r["A_err"] for r in rows]) / N ** 2
    sa = np.array([np.nanmean(r["s_seed"]) for r in rows]) / N ** 2
    best = onsets(x, a, e)
    best["zero"] = zero_cross(x, sa)
    k = int(np.nanargmin(np.where(np.isfinite(a), a, np.inf)))
    grid = np.full((WIN_LO.size, WIN_HI.size), np.nan)
    for i, lo in enumerate(WIN_LO):
        for j, hi in enumerate(WIN_HI):
            grid[i, j] = rise(x[k:], a[k:], lo, hi)
    rng = np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        ab, sb = [], []
        for r in rows:
            ii = rng.integers(0, r["a_seed"].size, r["a_seed"].size)
            pick, ps = r["a_seed"][ii], r["s_seed"][ii]
            ab.append(np.nanmean(pick) if np.isfinite(pick).any() else np.nan)
            sb.append(np.nanmean(ps) if np.isfinite(ps).any() else np.nan)
        o = onsets(x, np.array(ab) / N ** 2, e)
        o["zero"] = zero_cross(x, np.array(sb) / N ** 2)
        bs.append(o)
    err = {}
    for k in best:
        v = np.array([b[k] for b in bs], float)
        v = v[np.isfinite(v)]
        err[k] = float(0.5 * (np.percentile(v, 84) - np.percentile(v, 16))) if v.size > 20 else np.nan
    g = grid[np.isfinite(grid)]
    return {"N": N, "x": x, "a": a, "e": e, "best": best, "err": err, "grid": grid,
            "S2": float(0.5 * (g.max() - g.min())) if g.size else np.nan}


def fs_fits(Ns, xs, es):
    """x(N) = x_inf + a/N, x_inf + a/sqrt(N), x_inf + a N^-omega (>= 4 N)."""
    from scipy.optimize import curve_fit
    Ns, xs, es = map(lambda v: np.asarray(v, float), (Ns, xs, es))
    ok = np.isfinite(xs) & np.isfinite(es) & (es > 0)
    Ns, xs, es = Ns[ok], xs[ok], es[ok]
    out = {}
    for nm, f, p0 in (("1/N", lambda N, c, a: c + a / N, (5, 100)),
                      ("1/sqrtN", lambda N, c, a: c + a / np.sqrt(N), (5, 10)),
                      ("N^-w", lambda N, c, a, w: c + a * N ** -w, (5, 10, 0.7))):
        if Ns.size < len(p0) + 1 and nm == "N^-w" or Ns.size < 3:
            continue
        try:
            p, cov = curve_fit(f, Ns, xs, p0=p0, sigma=es, absolute_sigma=True, maxfev=20000)
        except (RuntimeError, ValueError):
            continue
        chi = float(np.sum(((xs - f(Ns, *p)) / es) ** 2) / max(Ns.size - len(p), 1))
        out[nm] = {"x_inf": float(p[0]), "err": float(math.sqrt(cov[0, 0])), "chi2dof": chi,
                   "params": [float(v) for v in p]}
    return out


def eb3_all():
    rows = eb3_rows()
    st = {k: onset_study(v) for k, v in rows.items()}
    for k, s in st.items():
        print(f"EB3 N={k[0]} db={k[1]}: d29 {s['best']['d29']:.3f}+-{s['err']['d29']:.3f} infl {s['best']['inflection']:.3f} "
              f"thr25 {s['best']['thr25']:.3f} S2 {s['S2']:.3f}", flush=True)
    fits = {}
    for db in (0.1, 0.05):
        keys = sorted(k for k in st if k[1] == db)
        Ns = [k[0] for k in keys]
        for m in ("d29", "zero", "inflection", "thr10", "thr25", "thr50"):
            xs = [st[k]["best"][m] for k in keys]
            es = [math.hypot(st[k]["err"][m], st[k]["S2"] if m == "d29" else 0) for k in keys]
            fits[(db, m)] = fs_fits(Ns, xs, es)
    return {"rows": rows, "study": st, "fits": fits}


# =============================================================================
# EB4: shock-speed estimators against N (A.5 i), using the stage-15 estimators read-only
# =============================================================================

def sdamp_mod():
    return load("sdamp", os.path.join(STAGE[15], "sdamp.py"))


def xcheck_mod():
    sdamp_mod()
    return load("xcheck", os.path.join(STAGE[15], "xcheck.py"))


def shock_point(N, db):
    s, x = sdamp_mod(), xcheck_mod()
    s.DATA, s.N, s.N_SEEDS = os.path.join(RUNS, "eb4", f"N{N}"), N, EB4_SEEDS
    tau, dt = 25 * N, EB4_DT
    p = s.point(db, tau, dt)
    rb = s.point_robust(db, tau, dt)
    prof, ps = x.profile(db, tau, dt)
    lo, hi = 0.2 * N, 0.8 * N
    fr = {}
    for lev in (0.4, 0.5, 0.6):
        v = abs(x.slope(prof, dt, lev, lo, hi))
        vs = np.abs([x.slope(q, dt, lev, lo, hi) for q in ps])
        fr[lev] = (float(v), float(np.nanstd(vs, ddof=1) / math.sqrt(np.isfinite(vs).sum())))
    return {"N": N, "db": db, "window": (p["speed"], p["err"]), "robust": (rb["v_up"], rb["e_up"]),
            "front": fr[0.5], "front_levels": fr, "V_dwt": p.get("V_dwt", np.nan),
            "rho_L": p.get("rho_L", np.nan), "rho_R": p.get("rho_R", np.nan), "n_window": p["n"]}


def eb4_all():
    pts = {(N, db): shock_point(N, db) for N in EB4_N for db in EB4_DB}
    for k, r in pts.items():
        print(f"EB4 N={k[0]} db={k[1]}: window {r['window'][0]:.4f} robust {r['robust'][0]:.4f} "
              f"front {r['front'][0]:.4f} Vdwt {r['V_dwt']:.4f}", flush=True)
    conv = {}
    for db in EB4_DB:
        for est in ("window", "robust", "front"):
            Ns = np.array(EB4_N, float)
            v = np.array([pts[(N, db)][est][0] for N in EB4_N])
            e = np.array([pts[(N, db)][est][1] for N in EB4_N])
            ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
            if ok.sum() >= 3:
                A = np.vstack([np.ones(ok.sum()), 1 / Ns[ok]]).T
                w = 1 / e[ok] ** 2
                cov = np.linalg.inv(A.T @ (A * w[:, None]))
                p = cov @ (A.T @ (w * v[ok]))
                chi = float(np.sum(w * (v[ok] - A @ p) ** 2) / max(ok.sum() - 2, 1))
                conv[(db, est)] = {"v_inf": float(p[0]), "err": float(math.sqrt(cov[0, 0])), "slope": float(p[1]), "chi2dof": chi}
        # differences to the window estimator (paired by N): intercept of a 1/N fit
        for est in ("robust", "front"):
            d = np.array([pts[(N, db)][est][0] - pts[(N, db)]["window"][0] for N in EB4_N])
            e = np.array([math.hypot(pts[(N, db)][est][1], pts[(N, db)]["window"][1]) for N in EB4_N])
            ok = np.isfinite(d) & np.isfinite(e) & (e > 0)
            if ok.sum() >= 3:
                A = np.vstack([np.ones(ok.sum()), 1 / np.array(EB4_N, float)[ok]]).T
                w = 1 / e[ok] ** 2
                cov = np.linalg.inv(A.T @ (A * w[:, None]))
                p = cov @ (A.T @ (w * d[ok]))
                conv[(db, est + "-window")] = {"intercept": float(p[0]), "err": float(math.sqrt(cov[0, 0])), "slope": float(p[1])}
    return {"points": pts, "conv": conv}


# =============================================================================
# EB5: BKL vs naive (A.6)
# =============================================================================

def eb5_file(path):
    o = read(path, keep=("current", "stats", "phase_summary", "p_joint"))
    r = {"J1": qty(o, "J1_exit"), "J2": qty(o, "J2_exit"), "n1": qty(o, "n1_mean"), "n2": qty(o, "n2_mean"),
         "cpu_per_t": statv(o, "cpu_seconds") / statv(o, "t_final")}
    if "phase_summary" in o:
        ps = existing().driven().phase_summary(o)
        r["spread"] = ps["spread"]
        r["A"] = 0.5 * (abs(ps["A1"]) + abs(ps["A2"])) if ps["crossings"] == 2 else np.nan
    if existing().hval(o, "N") <= 6:
        pj = np.array(o["p_joint"][1], float)
        r["p"] = pj[:, 2]
    return r


def eb5_all():
    out = {}
    for nm in ("N100_static", "N100_tau700", "N6_tau30"):
        res = {}
        for m in ("bkl", "naive"):
            res[m] = pmap(eb5_file, sorted(glob.glob(run_path(f"EB5_{nm}_{m}_s*"))))
        comp = {}
        for k in res["bkl"][0]:
            if k in ("cpu_per_t",):
                continue
            a = np.array([r[k] for r in res["bkl"]], float)
            b = np.array([r[k] for r in res["naive"]], float)
            if a.ndim == 1:
                ea, eb = np.nanstd(a, ddof=1) / math.sqrt(a.size), np.nanstd(b, ddof=1) / math.sqrt(b.size)
                comp[k] = (float(np.nanmean(b) - np.nanmean(a)), float(math.hypot(ea, eb)))
            else:                                 # p(n1, n2) at N = 6: chi2 over the reachable cells
                ma, mb = a.mean(0), b.mean(0)
                ea, eb = a.std(0, ddof=1) / math.sqrt(len(a)), b.std(0, ddof=1) / math.sqrt(len(b))
                ok = (ea > 0) | (eb > 0)
                chi = float(np.sum((ma[ok] - mb[ok]) ** 2 / (ea[ok] ** 2 + eb[ok] ** 2)))
                comp["p_chi2"] = (chi, int(ok.sum() - 1))
        ratio = np.mean([r["cpu_per_t"] for r in res["naive"]]) / np.mean([r["cpu_per_t"] for r in res["bkl"]])
        out[nm] = {"comp": comp, "cpu_ratio": float(ratio)}
        print(f"EB5 {nm}: " + ", ".join(f"{k} {v[0] / v[1]:+.2f}" if k != "p_chi2" else f"chi2 {v[0]:.1f}/{v[1]}"
                                        for k, v in comp.items()) + f"; naive/BKL CPU {ratio:.2f}", flush=True)
    return out


# =============================================================================
# Existing data (step 1): stage-9 honesty ratios, D29 regression, extremum-position methods
# =============================================================================

def extremum_methods(tau, y, err, near, kind, window=80.0):
    """Letter position by (i) stage-9 5-point parabola, (ii) 7-point parabola, (iii) weighted smoothing
    spline, (iv) 5-point parabola on the two half grids. Returns dict of positions."""
    from scipy.interpolate import UnivariateSpline
    D = existing().driven()
    out = {"p5": D.extremum(tau, y, err, near, kind, window)[0]}
    sel = np.where(np.abs(tau - near) <= window)[0]
    k = sel[np.argmin(y[sel]) if kind == "min" else np.argmax(y[sel])]
    kk = min(max(k, 3), len(tau) - 4)
    idx = np.arange(kk - 3, kk + 4)
    c = np.polyfit(tau[idx] - tau[kk], y[idx], 2)
    out["p7"] = float(tau[kk] - c[1] / (2 * c[0])) if c[0] != 0 else np.nan
    w = np.arange(max(k - 6, 0), min(k + 7, len(tau)))
    sp = UnivariateSpline(tau[w], y[w], w=1 / err[w], s=len(w))
    f = np.linspace(tau[max(k - 3, 0)], tau[min(k + 3, len(tau) - 1)], 2000)   # search near the grid extremum
    out["spline"] = float(f[np.argmin(sp(f)) if kind == "min" else np.argmax(sp(f))])
    for par in (0, 1):
        h = np.arange(par, len(tau), 2)
        try:
            out[f"half{par}"] = D.extremum(tau[h], y[h], err[h], near, kind, window)[0]
        except (IndexError, ValueError, np.linalg.LinAlgError):
            out[f"half{par}"] = np.nan
    return out


LETTERS = (("A", 140, "min", 30.0), ("B", 190, "max", 80.0), ("C", 300, "min", 80.0), ("D", 610, "max", 80.0))


def existing_all():
    E = existing()
    res = {}
    for fam in ("DR1", "DR2", "DR3"):
        rows = E.area_rows(E.cached(fam))
        R = [(r["N"], r["tau"], r["spread_err_s"] / r["spread_err_b"],
              r["A_err_s"] / r["A_err_b"] if r["A_err_b"] > 0 else np.nan) for r in rows]
        res[f"R_{fam}"] = R
        if fam == "DR1":
            res["d29_DR1"] = E.onset(rows)
            t = np.array([r["tau"] for r in rows]); y = np.array([r["spread"] for r in rows])
            e = np.array([E.driven().err_tot(r) for r in rows])
            res["letters"] = {L: extremum_methods(t, y, e, near, kind, win) for L, near, kind, win in LETTERS}
    return res


# =============================================================================
# Whole analysis
# =============================================================================

def analyse():
    res = {"existing": existing_all()}
    print("existing done", flush=True)
    res["EB2"] = eb2_all()
    res["EB1"] = eb1_all()
    res["EB5"] = eb5_all()
    res["EB4"] = eb4_all()
    res["EB3"] = eb3_all()
    with open(os.path.join(DATA, "results.pkl"), "wb") as f:
        pickle.dump(res, f, protocol=pickle.HIGHEST_PROTOCOL)
    write_products(res)
    return res


def write_csv(name, header, cols, rows):
    with open(os.path.join(DATA, name), "w", newline="") as f:
        f.write(f"# program = errbudget.py {VERSION}\n# {header}\n")
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in r])


def write_products(res):
    rows = []
    for k, p in res["EB1"].items():
        nm = f"db{k[0]:g}_tau{k[1]}" if k != "EB6" else "EB6_db0.1_tau610"
        for o in OBS:
            s = p["stats"][o]
            rows.append([nm, o, s["mean"], s["s_seed"], s["s_block"], s["R"], s["chi2"], s["dof"], int(s["inside"]),
                         p["tau_int"]["m"][0], p["tau_int"]["sign"][0], p["cut_mser"], p["c0"]])
    write_csv("TE22_honesty.csv", "EB1/EB6 (N = 200, 20 seeds): seed scatter vs block (jackknife, L = 5 tau_int) errors; tau_int in periods",
              ["point", "obs", "mean", "s_seed", "s_block", "R", "chi2", "dof", "inside", "tau_int_m", "tau_int_sign", "cut_mser", "cut_rule"], rows)
    rows = []
    for k, s in res["EB3"]["study"].items():
        for m in ("d29", "zero", "inflection", "thr10", "thr25", "thr50", "abs0.005", "abs0.01", "abs0.02"):
            rows.append([k[1], k[0], m, s["best"][m], s["err"][m], s["S2"] if m == "d29" else ""])
    for (db, m), f in res["EB3"]["fits"].items():
        for form, v in f.items():
            rows.append([db, "inf(" + form + ")", m, v["x_inf"], v["err"], f"chi2/dof={v['chi2dof']:.3g}"])
    write_csv("TE23_onset_methods.csv", "one-lobe onset tau_c/N per estimator (A.5 ii); err = seed bootstrap 68 %; S2 = half-range over fit windows",
              ["dbeta", "N", "method", "onset", "err", "S2_or_note"], rows)
    rows = []
    for k, p in res["EB4"]["points"].items():
        rows.append([k[1], k[0], *p["window"], *p["robust"], *p["front"], p["front_levels"][0.4][0], p["front_levels"][0.6][0], p["V_dwt"]])
    for (db, est), c in res["EB4"]["conv"].items():
        rows.append([db, "inf:" + est, c.get("v_inf", c.get("intercept")), c["err"], c["slope"], "", "", "", "", "", ""])
    write_csv("TE23_shock_estimators.csv", "shock speed estimators against N (tau = 25 N, 8 seeds, 10 periods); inf rows: 1/N extrapolation (or intercept of difference)",
              ["dbeta", "N", "window", "e_window", "robust", "e_robust", "front0.5", "e_front", "front0.4", "front0.6", "V_dwt"], rows)


# =============================================================================
# Part B.5 / F: final error table. Values of stages 9-17 are written here as they appear in their
# sources; build_table verifies each value string inside its source file (V30): not found -> "not verified".
# =============================================================================

S9 = "9) Two Species Large N Driven/data/test_report_driven.md"
HEADLINES = [  # id, stage, quantity, N, value, stat error, source (relative to code/), string to find, kind
    ("9-A", 9, "letter A position tau (D23)", 200, "140.7", "1.9", S9, "140.7 +- 1.9", "letterA"),
    ("9-B", 9, "letter B position tau (D23)", 200, "181.5", "7.0", S9, "181.5 +- 7.0", "letterB"),
    ("9-C", 9, "letter C position tau (D23)", 200, "310.0", "5.1", S9, "310.0 +- 5.1", "letterC"),
    ("9-D", 9, "letter D position tau (D23)", 200, "625.0", "52.0", S9, "625.0 +- 52.0", "letterD"),
    ("9-min", 9, "Delta-bar/N minimum tau/N (D26)", 200, "1.55", "0.03", S9, "minimum tau/N = 1.55 +- 0.03", "area"),
    ("9-max", 9, "Delta-bar/N maximum tau/N (D26)", 200, "3.12", "0.26", S9, "maximum tau/N = 3.12 +- 0.26", "area"),
    ("9-on1", 9, "one-lobe onset tau/N, dbeta 0.1 (D29)", 200, "6.64", "0.02", S9, "ours one lobe 6.64 +- 0.02", "onset0.1"),
    ("9-on2", 9, "one-lobe onset tau/N, dbeta 0.05 (D29)", 200, "7.41", "0.12", S9, "ours one lobe 7.41 +- 0.12", "onset0.05"),
    ("9-v1", 9, "shock speed tau 2000 (D30, n1 locator)", 200, "0.206", "0.010", S9, "0.206 +- 0.010", "shock"),
    ("9-v2", 9, "shock speed tau 5000 (D30, n1 locator)", 200, "0.278", "0.006", S9, "0.278 +- 0.006", "shock"),
    ("10-w", 10, "pulse end-of-period leg weight", 200, "0.461", "", "10) Two Species Pulse Response/data/test_report_pulse.md", "0.461", "model"),
    ("11-tc", 11, "MF tau_c/N, dbeta 0.1 (deterministic)", 200, "5.822", "0.002 (bisection)", "11) Two Species Mean Field/data/test_report_meanfield.md", "[5.8219, 5.8250]", "model"),
    ("11-v", 11, "MF front speed, dbeta 0.1 (deterministic)", "-", "0.2833", "", "11) Two Species Mean Field/data/test_report_meanfield.md", "0.2833", "model"),
    ("13-v1", 13, "steady shock speed dbeta 0.1 (H2 window)", 200, "0.298", "0.001", "13) Two Species C Round/data/test_report_cround.md", "0.298+-0.001", "shock"),
    ("13-v2", 13, "steady shock speed dbeta 0.05 (H2 window)", 200, "0.143", "0.001", "13) Two Species C Round/data/test_report_cround.md", "0.143+-0.001", "shock05"),
    ("13-J0", 13, "pulsed-initiation J0 (H7)", 200, "0.1499", "0.0003", "13) Two Species C Round/data/test_report_cround.md", "0.1499+-0.0003", "plain"),
    ("14-t", 14, "exact area sign change tau*/N, N = 10, dbeta 0.1", 10, "7.41", "exact", "14) Two Species Exact Small N/data/test_report_exactn.md", "N10 db0.1 7.41", "exact"),
    ("15-v", 15, "shock speed dbeta 0.1 (window, tau 4000)", 200, "0.289285", "0.00615157", "15) Two Species Drive Amplitude/data/AM1_speed_vs_dbeta.csv", "0.289285,0.00615157", "shock"),
    ("16-Q", 16, "<|Q_dyn|> half-way tau/N, dbeta 0.1", 100, "7.3", "", "16) Two Species Drive Protocols B/DRIVEPROT_B_2SPECIES.md", "half-way at τ/N = 7.3", "plain"),
    ("16-P", 16, "P_sw = 1/2 tau/N, N = 400, dbeta 0.1", 400, "8.0", "", "16) Two Species Drive Protocols B/DRIVEPROT_B_2SPECIES.md", "9.5, 8.9, 8.4, 8.1, 8.0", "plain"),
    ("17-on100", 17, "one-lobe onset tau/N, dbeta 0.1 (DR3, 2-4 seeds)", 100, "7.2619", "0.0728", "17) Two Species Existing Data/data/TE18_onset_vs_N.csv", "0.1,100,DR3,7.261932285,0.0728155615", "onset0.1"),
    ("17-on400", 17, "one-lobe onset tau/N, dbeta 0.1 (DR3)", 400, "6.2249", "0.0207", "17) Two Species Existing Data/data/TE18_onset_vs_N.csv", "0.1,400,DR3,6.224858021,0.02072163864", "onset0.1"),
]


def build_table():
    with open(os.path.join(DATA, "results.pkl"), "rb") as f:
        res = pickle.load(f)
    e1, e3, e4, e5, ex = res["EB1"], res["EB3"], res["EB4"], res["EB5"], res["existing"]
    # transient: largest shift between the rule cut and the 100-period cut, in units of sigma_stat
    sh = max(abs(p["mean_c0"][j] - p["mean_c100"][j]) / sigma_stat(p["stats"][o])
             for k, p in e1.items() for j, o in enumerate(OBS) if np.isfinite(p["mean_c0"][j]))
    s4 = f"<= {sh:.2f} sigma"
    pulls = [abs(v[0] / v[1]) for r in e5.values() for k, v in r["comp"].items() if k != "p_chi2" and v[1] > 0]
    s6 = f"0 (max naive-BKL pull {max(pulls):.1f})"
    RA = {k: p["stats"]["A"]["R"] for k, p in e1.items() if k != "EB6"}
    st200 = e3["study"].get((200, 0.1), {})
    foot = lambda s: 0.5 * np.ptp([s["best"][m] for m in ("d29", "thr10", "abs0.005") if np.isfinite(s["best"][m])])
    out = []
    for hid, stg, q, N, val, err, src, find, kind in HEADLINES:
        path = os.path.join(CODE, src)
        ok = os.path.exists(path) and find in open(path, encoding="utf-8", errors="ignore").read()
        S1 = S2 = S3 = fs = ""
        R = ""
        if kind.startswith("letter"):
            m = ex["letters"][kind[-1]]
            S3 = f"{0.5 * np.ptp([v for v in m.values() if np.isfinite(v)]):.1f}"
            R = f"{RA[(0.1, 140)]:.2f}" if kind[-1] in "AB" else f"{RA[(0.1, 300 if kind[-1] == 'C' else 610)]:.2f}"
        elif kind == "onset0.1":
            s = e3["study"].get((int(N), 0.1))
            if s:
                S2, S1 = f"{s['S2']:.2f}", f"{foot(s):.2f}"
            f1 = e3["fits"].get((0.1, "d29"), {})
            fs = "; ".join(f"x_inf({k}) = {v['x_inf']:.2f}+-{v['err']:.2f} (chi2/dof {v['chi2dof']:.2g})" for k, v in f1.items())
        elif kind == "onset0.05":
            s = e3["study"].get((200, 0.05))
            if s:
                S2, S1 = f"{s['S2']:.2f}", f"{foot(s):.2f}"
        elif kind in ("shock", "shock05"):
            db = 0.05 if kind == "shock05" else 0.1
            p = e4["points"][(200, db)]
            S1 = f"{0.5 * np.ptp([p['window'][0], p['robust'][0], p['front'][0]]):.3f}"
            c = e4["conv"].get((db, "window"))
            fs = f"v_inf(window) = {c['v_inf']:.3f}+-{c['err']:.3f}" if c else ""
        elif kind == "area":
            R = f"{RA[(0.1, 300)]:.2f}"
        out.append([hid, stg, q, N, val, err, R, S1, S2, S3, s4 if kind not in ("model", "exact") else "",
                    s6 if kind not in ("model", "exact") else "", fs, src, "verified" if ok else "not verified"])
    # stage-18 numbers
    for (N, db), s in sorted(e3["study"].items()):
        out.append([f"18-on{N}-{db:g}", 18, f"one-lobe onset tau/N (D29 rule), dbeta {db:g}", N, f"{s['best']['d29']:.3f}",
                    f"{s['err']['d29']:.3f}", "", f"{foot(s):.2f}", f"{s['S2']:.2f}", "", s4, s6, "", "18/data/TE23_onset_methods.csv", "this stage"])
    for (db, est), c in sorted(e4["conv"].items()):
        if "v_inf" in c:
            out.append([f"18-vinf-{est}-{db:g}", 18, f"shock speed N -> inf ({est}), dbeta {db:g}", "inf", f"{c['v_inf']:.4f}",
                        f"{c['err']:.4f}", "", "", "", "", "", s6, f"1/N fit chi2/dof {c['chi2dof']:.2g}", "18/data/TE23_shock_estimators.csv", "this stage"])
    cols = ["id", "stage", "quantity", "N", "value", "sigma_stat", "R_honesty", "S1_estimator", "S2_window", "S3_grid",
            "S4_transient", "S6_algorithm", "finite_size", "source", "status"]
    write_csv("TE22_error_budget.csv", "final error table (spec B.5): S-parts are half-ranges over pre-registered choices; R = sigma_seed/sigma_block at the nearest EB1 point", cols, out)
    with open(os.path.join(DATA, "TE22_error_budget.md"), "w", encoding="utf-8") as f:
        f.write("# Final error table (stage 18, E22/E23)\n\nGenerated by `errbudget.py table` from `data/results.pkl`; "
                "values of stages 9-17 verified in their source files (status column).\n\n")
        keep = [0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14]
        f.write("| " + " | ".join(cols[i] for i in keep) + " |\n|" + "---|" * len(keep) + "\n")
        for r in out:
            f.write("| " + " | ".join(str(r[i]) for i in keep) + " |\n")
    print(f"table: {len(out)} rows, {sum(r[-1] == 'not verified' for r in out)} not verified")
    return out


if __name__ == "__main__" and len(sys.argv) > 1:
    if sys.argv[1] == "analyse":
        analyse()
    elif sys.argv[1] == "table":
        build_table()
