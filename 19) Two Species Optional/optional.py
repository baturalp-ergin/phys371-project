"""Stage 19 (OPTIONAL_2SPECIES.md): E26 one-species traffic light, E21 width against N.

Usage:  py -3.12 optional.py run26 | run21 | exact | mf | analyze
KMC = tasep2.c v1.2 of folder 6 (unchanged). 14 workers, normal priority.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import csv
import importlib.util
import math
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.linalg import expm

VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
DATA = os.path.join(HERE, "data")
EXE = os.path.join(CODE, "6) Two-Species BKL Monte Carlo", "tasep2.exe")
WORKERS = 14
LAMBDA_C = (2 - math.sqrt(2)) / 4                 # [PSS] Sec. III.3


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def cround():
    """Readers read_output() and table() of stage 13 (read-only)."""
    return sys.modules.get("cround") or load(
        "cround", os.path.join(CODE, "13) Two Species C Round", "cround.py"))


# ---------------------------------------------------------------- runs
def run_one(job):
    """One tasep2 call; skipped if the file already holds the same arguments."""
    path, args = job
    tag = "# run_args = " + " ".join(str(a) for a in args)
    if os.path.exists(path):
        with open(path) as f:
            if f.readline().rstrip("\n") == tag:
                return
    subprocess.run([EXE] + [str(a) for a in args] + ["--out", path + ".tmp"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(path + ".tmp") as f:
        body = f.read()
    with open(path, "w", newline="\n") as f:
        f.write(tag + "\n" + body)
    os.remove(path + ".tmp")


def execute(jobs, label):
    os.makedirs(os.path.join(DATA, "raw"), exist_ok=True)
    t0 = time.time()
    with ThreadPoolExecutor(WORKERS) as pool:
        list(pool.map(run_one, jobs))
    print(f"{label}: {len(jobs)} runs, {time.time() - t0:.0f} s wall", flush=True)


def raw(name):
    return os.path.join(DATA, "raw", name + ".csv")


# ---------------------------------------------------------------- E26 run list
def logT(lo, hi, n=15):
    """n log-spaced periods, rounded to even integers."""
    return sorted({2 * round(x / 2) for x in np.geomspace(lo, hi, n)})


def light_job(name, N, alpha, T, seed, init, meas=4e5, extra=()):
    """Green T/2 (beta1 = 1), red T/2 (beta1 = 0); species 2 never enters (a2 = 0)."""
    warm = max(20, math.ceil((5 * N / 0.35 + 20 * T) / T))
    periods = 20 * math.ceil(max(300, meas / T) / 20)
    sched = f"{T / 2:g}:1:1:{alpha:g}:0,{T / 2:g}:0:1:{alpha:g}:0"
    return (raw(name), [N, 1, 0, 1, 1, 1, 0, 0, seed, "--schedule", T, sched, "--periods", periods,
                        "--warm-periods", warm, "--blocks", 20, "--series", 0, "--init", init] + list(extra))


O1_T = {100: logT(2, 200) + [400, 1000], 400: logT(2, 200)}
O2_T = logT(4, 400)
O3_ALPHA = [0.08, 0.10, 0.12, 0.13, 0.14, 0.15, 0.16, 0.18, 0.20, 0.25, 0.30]
INITS = ["empty", "all1", "empty"]


def jobs26():
    """List of (family, N, alpha, T, seed index, job)."""
    out, seed = [], 1_900_000
    for fam, N, alpha, Ts in [("O1", 100, 1, O1_T[100]), ("O1", 400, 1, O1_T[400]),
                              ("O2", 100, 0.3, O2_T), ("O2", 400, 0.3, O2_T)]:
        for T in Ts:
            for k in range(3):
                seed += 1
                out.append((fam, N, alpha, T, k, light_job(f"{fam}_N{N}_a{alpha:g}_T{T}_s{k}",
                                                           N, alpha, T, seed, INITS[k])))
    for T in (100, 400):
        for alpha in O3_ALPHA:
            for k in range(2):
                seed += 1
                out.append(("O3", 400, alpha, T, k, light_job(f"O3_a{alpha:g}_T{T}_s{k}", 400, alpha, T,
                                                              seed, INITS[k], meas=1e6)))
    for T in (100, 200):
        for k in range(4):
            seed += 1
            out.append(("O4", 400, 1, T, k, light_job(f"O4_T{T}_s{k}", 400, 1, T, seed, "empty",
                                                      extra=["--phase-profile"])))
    for k, T in enumerate((10, 40, 100)):           # exact small-N check (test V1)
        for alpha in (1, 0.3):
            for s in range(3):
                seed += 1
                out.append(("V1", 8, alpha, T, s, light_job(f"V1_a{alpha:g}_T{T}_s{s}", 8, alpha, T,
                                                            seed, "empty", meas=1e6)))
    return out


# ---------------------------------------------------------------- E21 run list
G15 = [0.240, 0.255, 0.262, 0.266, 0.270, 0.2725, 0.275, 0.2775, 0.280, 0.283, 0.286, 0.290,
       0.295, 0.300, 0.310]
G11 = [0.240, 0.262, 0.266, 0.270, 0.2725, 0.275, 0.2775, 0.280, 0.285, 0.290, 0.310]
STATIC = {50: (G15, 3, 2e7), 100: (G15, 3, 2e7), 200: (G11, 2, 1.2e7), 400: (G11, 2, 1.2e7)}


def static_name(N, beta, k):
    return f"ST_N{N}_b{beta:g}_s{k}"


def jobs21(N):
    """Static runs; all1 and all2 starts cover both branches."""
    grid, seeds, T = STATIC[N]
    out = []
    for i, beta in enumerate(grid):
        for k in range(seeds):
            seed = 1_950_000 + 1000 * N + 10 * i + k
            init = ["all1", "all2", "empty"][k]
            out.append((raw(static_name(N, beta, k)),
                        [N, 1, 1, beta, beta, 1, 2e5, T, seed, "--series", 40000, "--blocks", 20,
                         "--init", init]))
    return out


# ---------------------------------------------------------------- tables
def write_csv(name, columns, rows):
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, name), "w", newline="") as f:
        f.write(f"# optional.py {VERSION}; OPTIONAL_2SPECIES.md\n")
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def read_csv(name):
    with open(os.path.join(DATA, name)) as f:
        r = list(csv.reader(line for line in f if not line.startswith("#")))
    return [dict(zip(r[0], row)) for row in r[1:]]


# ---------------------------------------------------------------- exact one-species small N
def exact_light(N, alpha, T):
    """Periodic state of the square-wave exit on 2^N states; returns time-averaged exit current."""
    n = 2 ** N

    def generator(beta):
        L = np.zeros((n, n))
        for c in range(n):
            moves = []
            if not c & 1:
                moves.append((c | 1, alpha))                    # entry at site 1
            if c >> (N - 1) & 1:
                moves.append((c ^ (1 << (N - 1)), beta))        # exit at site N
            for i in range(N - 1):
                if c >> i & 1 and not c >> (i + 1) & 1:
                    moves.append((c ^ (3 << i), 1.0))           # hop
            for c2, r in moves:
                L[c2, c] += r
                L[c, c] -= r
        return L

    green, red = generator(1.0), generator(0.0)
    # augmented state (P, q) with dq/dt = beta rho_N: q after the green half = particles that left
    A = np.zeros((n + 1, n + 1))
    A[:n, :n] = green
    A[n, :n] = [(c >> (N - 1)) & 1 for c in range(n)]
    Eg = expm(A * T / 2)
    M = expm(red * T / 2) @ Eg[:n, :n]
    w, v = np.linalg.eig(M)
    P0 = v[:, np.argmin(abs(w - 1))].real
    P0 /= P0.sum()
    return float(Eg[n, :n] @ P0) / T


def exact26():
    rows = [[alpha, T, exact_light(8, alpha, T)] for alpha in (1, 0.3) for T in logT(2, 400, 25)]
    write_csv("exact_light_N8.csv", ["alpha", "T", "J"], rows)


def exact21():
    """Exact static P_N(m) moments, N = 4..10 (tasep2_exact.py, folder 5)."""
    ex = load("tasep2_exact", os.path.join(CODE, "5) Two-Species TASEP Exact", "tasep2_exact.py"))
    rows = []
    for N in (4, 6, 8, 10):
        tau = ex.site_values(N)
        m = np.abs((tau == 1).sum(1) - (tau == 2).sum(1)) / N
        P = None
        for beta in G15:
            L = ex.build_generator(N, ex.article_rates(beta, beta))
            P = ex.steady_state_lu(L) if N <= 8 else ex.steady_state(L, tol=1e-13, P_start=P)
            P = P[0] if isinstance(P, tuple) else P
            rows.append([N, beta, P @ m, P @ m ** 2, P @ m ** 4])
        print("exact N =", N, flush=True)
    write_csv("exact_static.csv", ["N", "beta", "m1", "m2", "m4"], rows)


# ---------------------------------------------------------------- one-species lattice mean field
def mf_light(N, alpha, T, dt=0.1):
    """Lattice MF (D = 1/2, [PSS] Eq. 6) with the square-wave exit; returns (J, mean density)."""
    half = int(round(T / 2 / dt))
    h = T / 2 / half

    def f(r, beta):
        J = np.empty(N + 1)
        J[0] = alpha * (1 - r[0])
        J[1:N] = r[:-1] * (1 - r[1:])
        J[N] = beta * r[-1]
        return J[:-1] - J[1:], J[N]

    r = np.full(N, 0.5)
    last = None
    min_periods = math.ceil((8 * N) / T) + 10
    for p in range(100000):
        q, mass = 0.0, 0.0
        for beta in (1.0, 0.0):
            for _ in range(half):
                k1, j1 = f(r, beta)
                k2, j2 = f(r + h / 2 * k1, beta)
                k3, j3 = f(r + h / 2 * k2, beta)
                k4, j4 = f(r + h * k3, beta)
                r = r + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                q += h / 6 * (j1 + 2 * j2 + 2 * j3 + j4)
                mass += r.mean() * h
        J, rho = q / T, mass / T
        if last is not None and p >= min_periods and abs(J - last) < 1e-6:
            break
        last = J
        if p * T > 40000:
            break
    return J, rho


def mf_task(a):
    N, alpha, T = a
    return [N, alpha, T, *mf_light(N, alpha, T)]


def mf26():
    from concurrent.futures import ProcessPoolExecutor
    tasks = [(N, alpha, T) for N in (100, 400) for alpha, Ts in ((1, O1_T[N]), (0.3, O2_T))
             for T in Ts if T <= 400]
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(mf_task, tasks))
    write_csv("mf_light.csv", ["N", "alpha", "T", "J", "rho"], rows)


# ---------------------------------------------------------------- E26 analysis
def current(path):
    """J1 exit (mean, block error), mean density and its error, entry current."""
    out = cround().read_output(path)
    cur = {r[0]: (float(r[1]), float(r[2])) for r in out["current"][1]}
    N = int(out["header"]["N"])
    return (*cur["J1_exit"], cur["n1_mean"][0] / N, cur["n1_mean"][1] / N, cur["J1_entry"][0])


def analyze26():
    groups = {}
    for fam, N, alpha, T, k, job in jobs26():
        if fam != "O4":
            groups.setdefault((fam, N, alpha, T), []).append(current(job[0]))
    rows = []
    for (fam, N, alpha, T), v in sorted(groups.items()):
        v = np.array(v)
        n = len(v)
        J, rho = v[:, 0].mean(), v[:, 2].mean()
        eJ = max(np.sqrt(np.sum(v[:, 1] ** 2)) / n, v[:, 0].std(ddof=1) / np.sqrt(n))   # larger of the two
        er = max(np.sqrt(np.sum(v[:, 3] ** 2)) / n, v[:, 2].std(ddof=1) / np.sqrt(n))
        rows.append([fam, N, alpha, T, J, eJ, rho, er, v[:, 4].mean(), n])
    write_csv("E26_currents.csv", ["family", "N", "alpha", "T", "J", "eJ", "rho", "erho", "J_in", "seeds"], rows)


# ---------------------------------------------------------------- E21 analysis
def moments_blocks(N, beta, k, nblocks=20):
    """Block sums of |m|, m^2, m^4 from the [series] of one run: array (nblocks, 3)."""
    out = cround().read_output(raw(static_name(N, beta, k)))
    a = cround().table(out, "series")
    m = np.abs(a[:, 1] - a[:, 2]) / N
    return np.array([[b.mean(), (b ** 2).mean(), (b ** 4).mean()] for b in np.array_split(m, nblocks)])


def crossing(beta, phi, level):
    """First beta where the decreasing curve phi falls through level (linear interpolation)."""
    for i in range(len(beta) - 1):
        if phi[i] >= level > phi[i + 1]:
            return beta[i] + (phi[i] - level) / (phi[i] - phi[i + 1]) * (beta[i + 1] - beta[i])
    return np.nan


def markers(N, beta, mom, levels=(0.8, 0.2)):
    """beta_half, w80-20, beta_chi, w_chi from moments mom[j] = (m1, m2, m4) on the grid beta."""
    beta = np.asarray(beta)
    phi = mom[:, 0]
    norm = (phi - phi[-1]) / (phi[0] - phi[-1])                  # anchors: first and last beta
    half = crossing(beta, norm, 0.5)
    w = crossing(beta, norm, levels[1]) - crossing(beta, norm, levels[0])
    chi = N * (mom[:, 1] - mom[:, 0] ** 2)
    j = int(np.argmax(chi))
    bchi, wchi = beta[j], np.nan
    if 0 < j < len(beta) - 1:
        lo, hi = max(0, j - 2), min(len(beta), j + 3)
        c = np.polyfit(beta[lo:hi], chi[lo:hi], 2)
        if c[0] < 0 and beta[lo] < -c[1] / (2 * c[0]) < beta[hi - 1]:
            bchi = -c[1] / (2 * c[0])
    peak = chi[j]
    left = np.where(chi[:j] < peak / 2)[0]
    right = np.where(chi[j:] < peak / 2)[0]
    if len(left) and len(right):                                  # full width at half maximum
        i, r = left[-1], j + right[0]
        xl = np.interp(peak / 2, chi[i:i + 2], beta[i:i + 2])
        xr = np.interp(peak / 2, chi[[r, r - 1]], beta[[r, r - 1]])
        wchi = xr - xl
    return np.array([half, w, bchi, wchi, peak])


def fit_power(N, w, e):
    """Weighted fit ln w = ln A - omega ln N; returns omega, error, chi2/dof."""
    x, y, s = np.log(N), np.log(w), e / w
    c, cov = np.polyfit(x, y, 1, w=1 / s, cov="unscaled")
    chi2 = np.sum(((y - np.polyval(c, x)) / s) ** 2) / max(1, len(x) - 2)
    return -c[0], math.sqrt(cov[0, 0] * max(1, chi2)), chi2


def analyze21():
    rng = np.random.default_rng(19)
    points, summary = [], []
    for N, (grid, seeds, _) in STATIC.items():
        blocks = np.array([np.concatenate([moments_blocks(N, b, k) for k in range(seeds)]) for b in grid])
        per_seed = blocks.reshape(len(grid), seeds, 20, 3).mean(2)
        mom = blocks.mean(1)
        for j, b in enumerate(grid):
            m1, m2, m4 = mom[j]
            nb = blocks.shape[1]
            e1 = max(blocks[j, :, 0].std(ddof=1) / math.sqrt(nb), per_seed[j, :, 0].std(ddof=1) / math.sqrt(seeds))
            chib = N * (blocks[j, :, 1] - 2 * m1 * blocks[j, :, 0] + m1 ** 2)
            points.append([N, b, m1, e1, N * (m2 - m1 ** 2), chib.std(ddof=1) / math.sqrt(nb),
                           1 - m4 / (3 * m2 ** 2)])
        base = markers(N, grid, mom)
        boot = []
        for _ in range(400):
            idx = rng.integers(0, blocks.shape[1], (len(grid), blocks.shape[1]))
            boot.append(markers(N, grid, np.take_along_axis(blocks, idx[:, :, None], 1).mean(1)))
        err = np.nanstd(np.array(boot), axis=0, ddof=1)
        alt = [markers(N, grid, mom, lv)[1] for lv in ((0.85, 0.15), (0.75, 0.25))]
        summary.append([N, base[0], err[0], base[1], err[1], base[2], err[2], base[3], err[3], base[4], *alt])
        print("E21 N =", N, "done", flush=True)
    write_csv("E21_points.csv", ["N", "beta", "m1", "em1", "chi", "echi", "U"], points)
    cols = ["N", "beta_half", "e_half", "w8020", "e_w", "beta_chi", "e_bchi", "w_chi", "e_wchi", "chi_peak",
            "w8515", "w7525"]
    write_csv("E21_widths.csv", cols, summary)
    s = np.array(summary, float)
    fits = []
    for label, i in (("w8020", 3), ("w_chi", 7)):
        ok = np.isfinite(s[:, i]) & (s[:, i + 1] > 0)
        if ok.sum() < 3:                                # width not defined at enough sizes: no fit
            fits.append([label, "nan", "nan", "nan", "nan", "nan", int(ok.sum())])
            continue
        om, eo, chi2 = fit_power(s[ok, 0], s[ok, i], s[ok, i + 1])
        loo = [fit_power(np.delete(s[ok, 0], k), np.delete(s[ok, i], k), np.delete(s[ok, i + 1], k))[0]
               for k in range(ok.sum())]
        fits.append([label, om, eo, chi2, min(loo), max(loo), int(ok.sum())])
    for label, col in (("w8515", 10), ("w7525", 11)):
        om, eo, chi2 = fit_power(s[:, 0], s[:, col], s[:, 4] * s[:, col] / s[:, 3])
        fits.append([label, om, eo, chi2, om, om, len(s)])
    write_csv("E21_fits.csv", ["width", "omega", "e_omega", "chi2_dof", "loo_min", "loo_max", "points"], fits)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "run26":
        execute([x[5] for x in jobs26()], "E26")
    elif what == "run21":
        execute(jobs21(50) + jobs21(100), "ST1")
        execute(jobs21(200) + jobs21(400), "ST2")
    elif what == "exact":
        exact26()
        exact21()
    elif what == "mf":
        mf26()
    elif what == "analyze":
        analyze26()
        analyze21()
