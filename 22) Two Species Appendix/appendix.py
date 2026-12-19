"""appendix.py - stage 22 run drivers and analysis (APPENDIX_2SPECIES.md B, D). Version 1.0.

Items: 24 second RNG (family RA vs B0), 25 naive vs BKL under driving (NV vs B0),
27 Langmuir kinetics + drive (LK), 30 motor transport delta < 1 (MT).
Usage (py -3.12, from any folder):
  py -3.12 appendix.py time            time the longest task of each family (one at a time)
  py -3.12 appendix.py runs B0 RA ...  run families (<= 14 workers, normal priority; finished files skipped)
  py -3.12 appendix.py analyse         -> data/results_appendix.csv, data/results_appendix.pkl
Observables per driven run (project rules section 2): exit current J1, time-weighted <n1>, spread
Delta-bar, one-lobe area A = (|A1| + |A2|)/2 and signed s = (A1 - A2)/2 (both / N^2) from the
stroboscopic block means; errors: jackknife over the 20 blocks; two seeds combined as
mean +- max(sqrt(e1^2 + e2^2)/2, |x1 - x2|/2).
"""
import math
import os
import pickle
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"                                   # before NumPy (project rule)
import numpy as np                                          # noqa: E402

sys.dont_write_bytecode = True
VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = ".exe" if os.name == "nt" else ""
TASEP2 = os.path.join(HERE, "..", "6) Two-Species BKL Monte Carlo", "tasep2" + EXT)   # v1.2, MT
ALT = os.path.join(HERE, "tasep2_alt" + EXT)                # same source, xoshiro256** (item 24)
LKX = os.path.join(HERE, "tasep2_lk" + EXT)                 # Langmuir kinetics (item 27)
DATA = os.path.join(HERE, "data")
RUNS = os.path.join(DATA, "runs")                           # raw runs, not tracked by Git
WORKERS = 14

N = 50                                                      # ultra-quick size
B0, DB = 0.275, 0.1                                         # working point, drive amplitude
TAUN = (0.5, 1.5, 3, 5, 7, 10, 15, 30)                      # tau/N grid (8 points)
SEEDS = (0, 1)
BLOCKS = 20
OMEGAS = (0.0, 0.1, 0.3, 1.0)                               # Omega = omegaD N; omegaA = omegaD/2
DELTAS_DRV = (0.3, 0.7)                                     # motor: driven swap rates (1 = B0); 0.3 jammed, 0.7 free
DELTAS_ST = (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0)            # motor: static scan at N = 50
DELTAS_N6 = (0.1, 0.5)                                      # Z17 exact check at N = 6
T_DRIVE, T_WARM = 4e6, 2e5                                  # time units per driven run / warm-up
FAM_ID = {"B0": 0, "RA": 1, "NV": 2, "LK": 3, "MT": 4}


def seed(fam, point, k):
    return 22_000_000 + 100_000 * FAM_ID[fam] + 100 * point + k


def lengths(tau):
    """P measured periods (multiple of 20 blocks, >= 200) and W warm periods (>= 20)."""
    P = max(200, BLOCKS * math.ceil(T_DRIVE / tau / BLOCKS - 1e-9))
    W = max(20, math.ceil(T_WARM / tau - 1e-9))
    return P, W


def t2_drive(n, tau, sd, delta=1.0, extra=()):
    P, W = lengths(tau)
    return [n, 1.0, 1.0, B0, B0, delta, 0.0, 0.0, sd, "--drive", B0, DB, tau, "--periods", P,
            "--warm-periods", W, "--blocks", BLOCKS, "--init", "empty", *extra]


def t2_static(n, sd, T, delta=1.0, warm=1e4, extra=()):
    return [n, 1.0, 1.0, B0, B0, delta, warm, T, sd, "--blocks", BLOCKS, "--init", "empty", *extra]


def lk_drive(n, tau, sd, Om):
    P, W = lengths(tau)
    wD = Om / n
    return [n, 1.0, 1.0, B0, DB, tau, 1.0, wD / 2, wD, W, P, BLOCKS, sd]


def lk_static(n, sd, Om, T, warm):
    wD = Om / n
    return [n, 1.0, 1.0, B0, 0.0, 0.0, 1.0, wD / 2, wD, warm, T, BLOCKS, sd]


# ----------------------------------------------------------------------------- families (D)
def fam_B0():
    return [(f"B0_t{x}_s{k}", TASEP2, t2_drive(N, x * N, seed("B0", i, k)))
            for i, x in enumerate(TAUN) for k in SEEDS]


def fam_RA():
    r = [(f"RA_t{x}_s{k}", ALT, t2_drive(N, x * N, seed("RA", i, k))) for i, x in enumerate(TAUN) for k in SEEDS]
    r += [(f"RA_N6static_s{k}", ALT, t2_static(6, seed("RA", 50, k), 5e6)) for k in SEEDS]
    return r


def fam_NV():
    r = [(f"NV_t{x}_s{k}", TASEP2, t2_drive(N, x * N, seed("NV", i, k), extra=("--method", "naive")))
         for i, x in enumerate(TAUN) for k in SEEDS]
    P = BLOCKS * 5000                                       # N = 6, tau = 30: 1e5 periods (Z7)
    r += [(f"NV_N6tau30_s{k}", TASEP2, [6, 1.0, 1.0, B0, B0, 1.0, 0.0, 0.0, seed("NV", 50, k), "--drive", B0, DB,
           30.0, "--periods", P, "--warm-periods", 100, "--blocks", BLOCKS, "--init", "empty", "--method", "naive"])
          for k in SEEDS]
    return r


def fam_LK():
    r = [(f"LK_O{Om}_t{x}_s{k}", LKX, lk_drive(N, x * N, seed("LK", 10 * j + i, k), Om))
         for j, Om in enumerate(OMEGAS) for i, x in enumerate(TAUN) for k in SEEDS]
    r += [(f"LK_O{Om}_static", LKX, lk_static(N, seed("LK", 90 + j, 0), Om, T_DRIVE, T_WARM))
          for j, Om in enumerate(OMEGAS)]
    r += [("LK_N4static", LKX, lk_static(4, seed("LK", 95, 0), 1.0 * 4 / 4, 5e6, 1e4)),   # Omega/N = 0.25
          ("LK_N4tau30", LKX, [4, 1.0, 1.0, B0, DB, 30.0, 1.0, 0.125, 0.25, 100, 100000, BLOCKS, seed("LK", 96, 0)])]
    return r


def fam_MT():
    r = [(f"MT_d{d}_t{x}_s{k}", TASEP2, t2_drive(N, x * N, seed("MT", 10 * j + i, k), delta=d))
         for j, d in enumerate(DELTAS_DRV) for i, x in enumerate(TAUN) for k in SEEDS]
    r += [(f"MT_N50static_d{d}_s{k}", TASEP2, t2_static(N, seed("MT", 60 + j, k), T_DRIVE, d, T_WARM))
          for j, d in enumerate(DELTAS_ST) for k in SEEDS]
    r += [(f"MT_N6static_d{d}_s{k}", TASEP2, t2_static(6, seed("MT", 80 + j, k), 5e6, d))
          for j, d in enumerate(DELTAS_N6) for k in SEEDS]
    return r


FAMILIES = {"B0": fam_B0, "RA": fam_RA, "NV": fam_NV, "LK": fam_LK, "MT": fam_MT}


# ----------------------------------------------------------------------------- runner
def path(name):
    return os.path.join(RUNS, name + ".csv")


def args_line(exe, args):
    return f"# run_args = {os.path.basename(exe)} " + " ".join(str(a) for a in args)


def is_done(name, exe, args):
    p = path(name)
    if not os.path.exists(p):
        return False
    with open(p) as f:
        first = f.readline().rstrip("\n")
    return first == args_line(exe, args)


def run_one(name, exe, args):
    """Run one task into data/runs/<name>.csv; first line records the arguments (skip rule)."""
    os.makedirs(RUNS, exist_ok=True)
    tmp = path(name) + ".tmp"
    cmd = [exe] + [str(a) for a in args] + (["--out", tmp] if exe != LKX else [tmp])
    flags = subprocess.NORMAL_PRIORITY_CLASS if os.name == "nt" else 0     # Batur: normal priority
    t0 = time.time()
    subprocess.run(cmd, check=True, creationflags=flags, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    wall = time.time() - t0
    with open(tmp) as f:
        body = f.read()
    extra = "# rng = xoshiro256** (rng_alt.c; the init_genrand line above refers to it)\n" if exe == ALT else ""
    with open(path(name), "w", newline="\n") as f:
        f.write(args_line(exe, args) + f"\n# driver = appendix.py {VERSION}\n# wall_seconds = {wall:.2f}\n"
                + extra + body)
    os.remove(tmp)
    return wall


def cost(task):
    """Rough event count for largest-first ordering (naive x5, LK x2)."""
    _, exe, a = task
    n = float(a[0])
    if exe == LKX:
        tau = float(a[5])
        t = tau * (float(a[9]) + float(a[10])) if tau > 0 else float(a[9]) + float(a[10])
        return 2 * 0.2 * n * t
    t = float(a[a.index("--drive") + 3]) * (float(a[a.index("--periods") + 1]) + float(a[a.index("--warm-periods") + 1])) \
        if "--drive" in a else float(a[6]) + float(a[7])
    return 0.2 * n * t * (5 if "naive" in a else 1)


def execute(tasks, log):
    todo = sorted([t for t in tasks if not is_done(*t)], key=lambda t: -cost(t))
    done = [0]

    def one(t):
        w = run_one(*t)
        done[0] += 1
        with open(log, "a") as f:
            f.write(f"{done[0]}/{len(todo)} {t[0]} {w:.1f} s\n")

    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        list(pool.map(one, todo))
    return len(todo)


# ----------------------------------------------------------------------------- reading
def read(p):
    """Sections of a run file: {name: (columns, rows)}; '# key = value' header lines in 'hdr'."""
    sec, cur, hdr = {}, None, {}
    with open(p) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                cur = line[3:line.index("]")]
                sec[cur] = [None, []]
            elif line.startswith("#"):
                if " = " in line:
                    k, v = line[2:].split(" = ", 1)
                    hdr[k.strip()] = v.strip()
            elif cur is not None and line:
                parts = line.split(",")
                if sec[cur][0] is None:
                    sec[cur][0] = parts
                else:
                    sec[cur][1].append(parts)
    sec["hdr"] = hdr
    return sec


def table(sec, name):
    cols, rows = sec[name]
    return cols, np.array([[float(x) if x not in ("", "nan") else np.nan for x in r] for r in rows])


def kv(sec, name):
    """quantity,mean[,error] sections as {q: (mean, err)}."""
    cols, rows = sec[name]
    return {r[0]: (float(r[1]), float(r[2]) if len(r) > 2 else np.nan) for r in rows}


def exact2():
    import exact_lk
    return exact_lk.exact2()


def loop(n1, n2):
    """(A, s) per N^2 of the mean loop; nan if not exactly two diagonal crossings."""
    try:
        A1, A2, _ = exact2().lobe_areas(n1, n2)
    except AssertionError:
        return np.nan, np.nan
    return 0.5 * (abs(A1) + abs(A2)) / N ** 2, 0.5 * (A1 - A2) / N ** 2


def jack(fun, groups):
    """Jackknife over blocks of a function of block-mean arrays; returns (value, error)."""
    full = fun(np.ones(len(groups), bool))
    reps = []
    for b in range(len(groups)):
        m = np.ones(len(groups), bool); m[b] = False
        reps.append(fun(m))
    reps = np.array(reps, float)
    ok = np.isfinite(reps).all(axis=1) if reps.ndim > 1 else np.isfinite(reps)
    nb = ok.sum()
    if nb < 3:
        return full, np.full_like(np.atleast_1d(full), np.nan)
    r = reps[ok]
    err = np.sqrt((nb - 1) / nb * ((r - r.mean(0)) ** 2).sum(0))
    return full, err


def driven_obs(p):
    """Per-run observables {q: (value, err)} for tasep2 and tasep2_lk driven outputs."""
    s = read(p)
    cols, pb = table(s, "phase_blocks")
    lk = "periods" in cols
    off = 2 if lk else 1
    n1, n2 = pb[:, off:off + 100], pb[:, off + 100:off + 200]
    w = pb[:, 1] if lk else np.ones(len(pb))
    out = {}

    def area(m):
        ww = w[m][:, None]
        return np.array(loop((n1[m] * ww).sum(0) / ww.sum(), (n2[m] * ww).sum(0) / ww.sum()))

    v, e = jack(area, pb)
    out["A"], out["s"] = (v[0], e[0]), (v[1], e[1])
    cur = kv(s, "current")
    out["J1"] = cur["J1_exit"]
    out["J2"] = cur["J2_exit"]
    if lk:
        q1, q2 = pb[:, off + 200:off + 300], pb[:, off + 300:off + 400]

        def spread(m):
            ww = w[m][:, None] / w[m].sum()
            m1, m2 = (n1[m] * ww).sum(0), (n2[m] * ww).sum(0)
            v1, v2 = (q1[m] * ww).sum(0) - m1 ** 2, (q2[m] * ww).sum(0) - m2 ** 2
            return math.sqrt(np.mean(v1 + v2))

        out["spread"] = tuple(float(x) for x in np.ravel(jack(spread, pb)))
        out["n1"], out["n2"] = cur["n1"], cur["n2"]
        out["dn"] = ((cur["n1"][0] - cur["n2"][0]), math.hypot(cur["n1"][1], cur["n2"][1]))
    else:
        cb, bl = table(s, "blocks")
        i1, i2 = cb.index("n1_mean"), cb.index("n2_mean")
        x1, x2 = bl[:, i1], bl[:, i2]
        out["n1"] = (x1.mean(), x1.std(ddof=1) / math.sqrt(len(x1)))
        out["n2"] = (x2.mean(), x2.std(ddof=1) / math.sqrt(len(x2)))
        d = x1 - x2
        out["dn"] = (d.mean(), d.std(ddof=1) / math.sqrt(len(d)))
        cs, rows = s["phase_summary"]
        r0 = [r for r in rows if r[0] == "stroboscopic"][0]
        out["spread"] = (float(r0[cs.index("spread")]), float(r0[cs.index("spread_err")]))
    st = kv(s, "stats")
    out["cpu"] = (st["cpu_seconds"][0], np.nan)
    if "attempts" in st:
        out["rej_frac"] = (st["rejected"][0] / st["attempts"][0], np.nan)
    out["n1_phase"] = n1.mean(0)
    out["n1_phase_err"] = n1.std(0, ddof=1) / math.sqrt(len(n1))
    out["n2_phase"] = n2.mean(0)
    return out


def static_obs(p):
    s = read(p)
    cur = kv(s, "current")
    out = {"J1": cur["J1_exit"], "J2": cur["J2_exit"]}
    if "n1" in cur:
        out["n1"], out["n2"] = cur["n1"], cur["n2"]
    else:
        cb, bl = table(s, "blocks")
        x = bl[:, cb.index("n1_mean")]
        out["n1"] = (x.mean(), x.std(ddof=1) / math.sqrt(len(x)))
    cp, pr = table(s, "profile")
    out["rho1"], out["rho2"] = pr[:, 1], pr[:, 3]
    out["cpu"] = (kv(s, "stats")["cpu_seconds"][0], np.nan)
    return out


def combine(vals):
    """Two (or more) seeds: mean +- max(sqrt(sum e^2)/n, seed standard error)."""
    x = np.array([v[0] for v in vals], float)
    e = np.array([v[1] for v in vals], float)
    ok = np.isfinite(x)
    if ok.sum() == 0:
        return np.nan, np.nan
    x, e = x[ok], e[ok]
    m = x.mean()
    eb = math.sqrt(np.nansum(e ** 2)) / len(x)
    es = x.std(ddof=1) / math.sqrt(len(x)) if len(x) > 1 else np.nan
    return m, np.nanmax([eb, es])


LEVEL = 0.005                                               # A/N^2 level of the onset (stage 18 'abs0.005')


def threshold_onset(x, a, level=LEVEL):
    """abs0.005 onset (stage 18 errbudget.onsets): first crossing of the one-lobe area A/N^2 through
    `level` above the area minimum (points below the minimum = reversed loop are excluded); linear
    interpolation. nan if A never reaches the level on the grid (spec B.5, changed in step 1)."""
    x, a = np.asarray(x, float), np.asarray(a, float)
    ok = np.isfinite(a)
    x, a = x[ok], a[ok]
    if len(a) < 3:
        return np.nan
    k = int(np.argmin(a))
    x, a = x[k:], a[k:]
    i = np.where(a >= level)[0]
    if i.size == 0 or i[0] == 0:
        return np.nan
    i = i[0]
    return x[i - 1] + (level - a[i - 1]) * (x[i] - x[i - 1]) / (a[i] - a[i - 1])


def onset_with_error(x, a, e, n_boot=400, rng=np.random.default_rng(22)):
    """Onset and its bootstrap error (A resampled within its errors)."""
    a, e = np.asarray(a, float), np.asarray(e, float)
    val = threshold_onset(x, a)
    if not np.isfinite(val):
        return np.nan, np.nan
    boots = np.array([threshold_onset(x, a + rng.normal(0, 1, len(a)) * np.nan_to_num(e)) for _ in range(n_boot)])
    boots = boots[np.isfinite(boots)]
    return val, (boots.std(ddof=1) if boots.size > 10 else np.nan)


# ----------------------------------------------------------------------------- analysis
def series(prefix, tags=TAUN):
    """Per-point combined driven observables for runs '<prefix>_t<x>_s<k>'."""
    rows = []
    for x in tags:
        per = [driven_obs(path(f"{prefix}_t{x}_s{k}")) for k in SEEDS if os.path.exists(path(f"{prefix}_t{x}_s{k}"))]
        if not per:
            continue
        row = {"tauN": x, "seeds": per}
        for q in ("A", "s", "J1", "J2", "n1", "dn", "spread", "cpu"):
            row[q] = combine([o[q] for o in per])
        if "rej_frac" in per[0]:
            row["rej_frac"] = (np.mean([o["rej_frac"][0] for o in per]), np.nan)
        rows.append(row)
    return rows


def analyse():
    R = {"version": VERSION}
    R["B0"] = series("B0")
    R["RA"] = series("RA")
    R["NV"] = series("NV")
    for Om in OMEGAS:
        R[f"LK_O{Om}"] = series(f"LK_O{Om}")
    for d in DELTAS_DRV:
        R[f"MT_d{d}"] = series(f"MT_d{d}")
    R["MT_d1.0"] = R["B0"]
    for k in list(R):
        if k == "version" or not R[k]:
            continue
        x = [r["tauN"] for r in R[k]]
        R[k + "_onset"] = onset_with_error(x, np.array([r["A"][0] for r in R[k]]),
                                           np.array([r["A"][1] for r in R[k]]))
    st = {}
    for name in [f"RA_N6static_s{k}" for k in SEEDS] + [f"LK_O{Om}_static" for Om in OMEGAS] + \
            ["LK_N4static"] + [f"MT_N50static_d{d}_s{k}" for d in DELTAS_ST for k in SEEDS] + \
            [f"MT_N6static_d{d}_s{k}" for d in DELTAS_N6 for k in SEEDS]:
        if os.path.exists(path(name)):
            st[name] = static_obs(path(name))
    R["static"] = st
    dr = {}
    for name in [f"NV_N6tau30_s{k}" for k in SEEDS] + ["LK_N4tau30"]:
        if os.path.exists(path(name)):
            dr[name] = driven_obs(path(name))
    R["small_driven"] = dr
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, "results_appendix.pkl"), "wb") as f:
        pickle.dump(R, f)
    with open(os.path.join(DATA, "results_appendix.csv"), "w", newline="\n") as f:
        f.write(f"# program = appendix.py {VERSION}\n# driven N = {N}, dbeta = {DB}, beta0 = {B0}; A, s per N^2;"
                " errors: jackknife over 20 blocks, 2 seeds combined (spec B.5)\nfamily,tauN,quantity,value,error\n")
        for k, rows in R.items():
            if isinstance(rows, list):
                for r in rows:
                    for q in ("A", "s", "J1", "n1", "dn", "spread", "cpu"):
                        f.write(f"{k},{r['tauN']},{q},{r[q][0]:.8g},{r[q][1]:.4g}\n")
            elif k.endswith("_onset"):
                f.write(f"{k[:-6]},,onset_abs0.005,{rows[0]:.6g},{rows[1]:.4g}\n")
    return R


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "runs":
        log = os.path.join(DATA, "run_log.txt")
        os.makedirs(DATA, exist_ok=True)
        for fam in sys.argv[2:]:                            # one family at a time
            t0 = time.time()
            n = execute(FAMILIES[fam](), log)
            with open(log, "a") as f:
                f.write(f"family {fam}: {n} runs, {time.time() - t0:.0f} s wall\n")
            print(f"family {fam}: {n} runs, {time.time() - t0:.0f} s wall")
    elif cmd == "time":
        for fam, mk in FAMILIES.items():
            t = max(mk(), key=cost)
            w = run_one(t[0] + "_timing", t[1], t[2])
            os.remove(path(t[0] + "_timing"))
            print(f"{fam}: longest task {t[0]} {w:.1f} s")
    elif cmd == "analyse":
        R = analyse()
        print("analysed:", ", ".join(k for k in R if isinstance(R[k], list) and R[k]))
    else:
        print(__doc__)
