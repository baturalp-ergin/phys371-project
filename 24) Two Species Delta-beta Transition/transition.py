"""transition.py - stage 24: where do the shock-speed estimators split as the drive amplitude grows?

Spec: TRANSITION_2SPECIES.md. Reuses stages 13, 15, 18, 21 read-only.
Usage: py -3.12 transition.py run | analyse | old | synth      (at most WORKERS processes)
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import pickle
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

VERSION = "1.0"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, "..")
DATA = os.path.join(HERE, "data")
RUNS = os.path.join(DATA, "runs")
EXE = os.path.join(CODE, "6) Two-Species BKL Monte Carlo", "tasep2.exe")


def _load(name, *rel):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, os.path.join(CODE, *rel))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


sd = _load("sdamp", "15) Two Species Drive Amplitude", "sdamp.py")
xc = _load("xcheck", "15) Two Species Drive Amplitude", "xcheck.py")
cr = sd.cr

B0 = 0.275                                             # mean exit rate
DBS = (0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12)  # drive amplitudes
NS = (200, 400)                                        # lattice sizes
SEEDS, WORKERS = 12, 7                                 # 7: the PC is shared with the MUTACO run
SN_PERIODS, SN_DT = 60, 10                             # snapshot runs: periods, snapshot spacing
SC_PERIODS, SC_SAMPLES = 200, 400                      # second-class runs: periods, samples per period
INITS = ("empty", "all1")


# ---------------------------------------------------------------- runs
def path(fam, N, db, k):
    return os.path.join(RUNS, f"{fam}_N{N}_db{db:g}_s{k}.csv")


def args(fam, N, db, k):
    p = NS.index(N) * len(DBS) + DBS.index(db)
    seed = 24_000_000 + 100_000 * (fam == "SC") + 100 * p + k
    tau, per = 25 * N, SN_PERIODS if fam == "SN" else SC_PERIODS
    a = [N, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", B0, db, tau, "--periods", per, "--warm-periods", 5,
         "--blocks", 10, "--init", INITS[k % 2]]
    return a + (["--series", 0, "--snapshots", tau // SN_DT, per] if fam == "SN"
                else ["--series", SC_SAMPLES * per, "--sc-leg"])


def run_all(fam):
    todo = [(fam, N, db, k) for N in NS[::-1] for db in DBS for k in range(SEEDS) if not os.path.exists(path(fam, N, db, k))]
    os.makedirs(RUNS, exist_ok=True)

    def one(q):
        tmp = path(*q) + ".tmp"                        # renamed only when the run has finished
        subprocess.run([EXE] + [str(a) for a in args(*q)] + ["--out", tmp], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.replace(tmp, path(*q))

    t0 = time.time()
    with ThreadPoolExecutor(WORKERS) as pool:
        list(pool.map(one, todo))
    print(f"{fam}: {len(todo)} runs, {time.time() - t0:.0f} s wall, {WORKERS} workers", flush=True)


# ---------------------------------------------------------------- walls
def locate(arr, chunk=20000):
    """Stage-13 step fit, in chunks (memory): returns d = n1 - n2 and the wall position."""
    q = [cr.locate(arr[c:c + chunk])[:2] for c in range(0, len(arr), chunk)]
    return np.concatenate([a for a, _ in q]), np.concatenate([b for _, b in q])


def walls(arr, h):
    """Folded half-periods (2M, h). XM: majority locator (stage 13). XO / XN: locator fixed on the old /
    new species (the other species is set to empty first, so `locate` cannot change species).
    D > 0: the new species is in the majority. Even rows = leg 1 (new species = 1), odd rows = leg 2."""
    d, xm = locate(arr)
    _, x1 = locate(np.where(arr == 1, arr, 0))
    _, x2 = locate(np.where(arr == 2, arr, 0))
    D, XM, X1, X2 = (np.array(v, float).reshape(-1, h) for v in (d, xm, x1, x2))
    XN, XO = X1.copy(), X2.copy()
    XN[1::2], XO[1::2] = X2[1::2], X1[1::2]
    D[1::2] *= -1
    return D, XM, XO, XN


def window_fits(X, win, dt, min_frac=0.6):
    """Straight-line slope of every half-period inside the window (nan = too few accepted fits)."""
    ja, jb = win["j0"] + win["a"], min(win["j0"] + win["b"], X.shape[1] - 1)
    t, out = dt * np.arange(ja, jb + 1), np.full(len(X), np.nan)
    for n, y in enumerate(X[:, ja:jb + 1]):
        ok = np.isfinite(y)
        if ok.sum() >= max(5, min_frac * y.size):
            out[n] = np.polyfit(t[ok], y[ok], 1)[0]
    return out


def passage(XN, N, dt):
    """0.4 N / <time from 0.6 N to 0.2 N> of the new wall (same definition as stage 21)."""
    ts = []
    for y in XN:
        a, b = np.where(y <= 0.6 * N)[0], np.where(y <= 0.2 * N)[0]
        if a.size and b.size and b[0] > a[0]:
            ts.append(dt * (b[0] - a[0]))
    return 0.4 * N / np.mean(ts) if len(ts) >= 10 else np.nan


def robust(XM, dt, trim=0.1):
    """Stage-15 point_robust, rising branch, mean over the half-periods of one seed."""
    v = []
    for y in XM:
        best = None
        for r in sd.runs_of(y):
            if len(r) >= 8 and y[r[-1]] - y[r[0]] >= sd.MIN_RISE and (best is None or len(r) > len(best)):
                best = r
        if best:
            k = max(1, int(trim * len(best)))
            r = best[k:len(best) - k]
            v.append(np.polyfit(dt * np.array(r), y[r], 1)[0])
    return np.mean(v) if len(v) >= 5 else np.nan


def profiles(arr, h, N):
    """Phase-averaged density of the new and the old species, folded (queue end on the right)."""
    a = arr.reshape(-1, h, N)
    e, o = a[0::2], a[1::2]
    new = ((e == 1).mean(0) + (o[:, :, ::-1] == 2).mean(0)) / 2
    old = ((e[:, :, ::-1] == 2).mean(0) + (o == 1).mean(0)) / 2
    return new, old


def cross_up(t, y):
    """First time y goes from <= 0 to > 0 (linear interpolation)."""
    i = np.where((y[:-1] <= 0) & (y[1:] > 0))[0]
    return t[i[0]] - y[i[0]] * (t[i[0] + 1] - t[i[0]]) / (y[i[0] + 1] - y[i[0]]) if i.size else np.nan


def analyse_arrays(arrs, N, dt, h, exit_new=np.nan):
    """All snapshot estimators, one value per seed. arrs: iterable of (2M h, N) configurations;
    exit_new = min(beta0 + dbeta, 1/2), the exit rate that empties the old queue (1/2: maximal current)."""
    warnings.filterwarnings("ignore")
    W = [(walls(a, h), profiles(a, h, N)) for a in arrs]
    wm = cr.speed_window(np.concatenate([w[0][1] for w in W]))
    wo = cr.speed_window(np.concatenate([w[0][2] for w in W]))
    wn = cr.speed_window(N - np.concatenate([w[0][3] for w in W]))
    keys = ("W", "R", "F", "F6", "O", "O1", "O2", "Nw", "Np", "flipfrac", "W_noflip", "t_flip", "t_exit", "t_start", "d1", "n_W", "V")
    res = {k: np.full(len(W), np.nan) for k in keys}
    t = dt * np.arange(h)
    ker = np.ones(9) / 9
    for s, ((D, XM, XO, XN), (new, old)) in enumerate(W):
        if wm:
            f = window_fits(XM, wm, dt)
            ja, jb = wm["j0"] + wm["a"], min(wm["j0"] + wm["b"], h - 1)
            flip = (D[:, ja:jb + 1] > 0).any(1) & (D[:, ja:jb + 1] < 0).any(1)   # majority changes inside the window
            ok = np.isfinite(f)
            res["W"][s], res["flipfrac"][s], res["n_W"][s] = f[ok].mean(), flip[ok].mean(), ok.sum()
            if (ok & ~flip).sum() >= 10:
                res["W_noflip"][s] = f[ok & ~flip].mean()
        if wo:
            f = window_fits(XO, wo, dt)
            res["O"][s], res["O1"][s], res["O2"][s] = np.nanmean(f), np.nanmean(f[0::2]), np.nanmean(f[1::2])
            jb = min(wo["j0"] + wo["b"], h - 1)              # domain-wall speed 1 - rho_L - rho_R, rho_R = 1 - beta(old species)
            res["V"][s] = exit_new - old[jb, 10:int(0.3 * N)].mean()
            res["t_start"][s] = dt * (wo["j0"] + wo["a"])
        if wn:
            res["Nw"][s] = np.nanmean(window_fits(N - XN, wn, dt))
        res["R"][s], res["Np"][s] = robust(XM, dt), passage(XN, N, dt)
        for key, lev in (("F", 0.5), ("F6", 0.6)):
            res[key][s] = abs(xc.slope(new, dt, lev, 0.2 * N, 0.8 * N))
        res["t_flip"][s] = cross_up(t, D.mean(0))
        g = np.array([np.convolve(r, ker, "same")[int(0.9 * N)] for r in old])   # old-species density at 0.9 N
        late = t > 100
        res["t_exit"][s] = cross_up(t[late], 0.4 - g[late])   # old wall has passed 0.9 N
        res["d1"][s] = D[0::2].mean()
    return res


def sn_point(q):
    N, db = q
    arrs = (cr.config_array(cr.read_output(path("SN", N, db, k)))[1] for k in range(SEEDS))
    return q, analyse_arrays(arrs, N, SN_DT, 25 * N // SN_DT // 2, min(B0 + db, 0.5))


def sc_point(q):
    """Second-class particle: v = 0.4 N / <passage 0.6 N -> 0.2 N> per seed (stage-21 definition)."""
    ni = _load("newideas", "21) Two Species New Ideas", "newideas.py")
    N, db = q
    v, d1 = [], []
    for k in range(SEEDS):
        u, X = ni.sc_run(path("SC", N, db, k), N, 25 * N)
        v.append(passage(X, N, u[1] - u[0]))
        _, sec = ni.read_sections(path("SC", N, db, k))
        d = (ni.col(sec, "series", "n1") - ni.col(sec, "series", "n2")).reshape(-1, SC_SAMPLES)
        d1.append(d[:, :SC_SAMPLES // 2].mean())
    return q, {"S": np.array(v), "d1_S": np.array(d1)}


def old_point(p):
    """Stage-15 run (N = 200, 6 seeds) analysed with all estimators."""
    db, tau, dt = p
    arrs = (cr.config_array(cr.read_output(os.path.join(sd.DATA, sd.tag(db, tau, k) + ".csv")))[1] for k in range(6))
    return p, analyse_arrays(arrs, 200, dt, tau // dt // 2, min(B0 + db, 0.5))


# ---------------------------------------------------------------- synthetic check (D3, D4)
def synth(v_old=0.25, v_new=0.25, t_old=400.0, t_new=400.0, N=200, dt=10, h=250, halves=200, seed=24):
    """Bernoulli configurations with two known walls (densities as measured at dbeta = 0.1): the old queue
    (0.62 | 0.12) retreats from x = 30 at v_old after t_old; the new queue grows from site N at v_new after t_new."""
    rng = np.random.default_rng(seed)
    t, i = dt * np.arange(h)[:, None], np.arange(1, N + 1)[None, :]
    xo = 30 + v_old * np.clip(t - t_old, 0, None)      # old wall, in the old species' own frame
    xn = np.maximum(N - v_new * np.clip(t - t_new, 0, None), 60)       # new wall, in the new species' own frame
    ro = np.where(i > xo, 0.62, 0.12)[:, ::-1]         # species 2 (old) seen in the species-1 frame
    rn = np.where(i > xn, 0.75, 0.21)
    tot = np.maximum(ro + rn, 1.0)                     # exclusion: at most one particle per site
    ro, rn = ro / tot, rn / tot
    out = np.zeros((halves, h, N), np.uint8)
    for n in range(halves):
        u = rng.random((h, N))
        out[n] = np.where(u < rn, 1, np.where(u < rn + ro, 2, 0))
        if n % 2:                                      # leg 2 = CP image: swap species and mirror
            out[n] = np.array([0, 2, 1], np.uint8)[out[n]][:, ::-1]
    return out.reshape(-1, N)


# ---------------------------------------------------------------- summary
def ms(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return (x.mean(), x.std(ddof=1) / np.sqrt(x.size)) if x.size > 2 else (np.nan, np.nan)


def gap(r, x):
    """W - X: paired per seed; the second-class value comes from other runs, so errors add."""
    if x != "S":
        return ms(r["W"] - r[x])
    (a, ea), (b, eb) = ms(r["W"]), ms(r["S"])
    return a - b, np.hypot(ea, eb)


def interp_cross(x, y, level):
    """First upward crossing of y = level, linear between grid points."""
    for a, b, p, q in zip(x[:-1], x[1:], y[:-1], y[1:]):
        if p < level <= q:
            return a + (level - p) * (b - a) / (q - p)
    return np.nan


def boot_cross(R, N, fun, level, n=1000):
    """Crossing of fun(seed-mean dict) = level with a seed bootstrap."""
    rng = np.random.default_rng(1)

    def one(idx):
        y = [fun({k: np.nanmean(v[i]) for k, v in R[(N, db)].items()}) for db, i in zip(DBS, idx)]
        return interp_cross(DBS, y, level)
    c = one([np.arange(SEEDS)] * len(DBS))
    b = np.array([one(rng.integers(0, SEEDS, (len(DBS), SEEDS))) for _ in range(n)])
    return c, np.nanstd(b), np.isfinite(b).mean()


EST = ("W", "R", "F", "S", "O", "Nw", "Np")


def summary(R):
    with open(os.path.join(DATA, "TR1_speeds.csv"), "w") as f:
        cols = EST + ("F6", "W_noflip", "flipfrac", "t_flip", "t_exit", "t_start", "V", "d1", "d1_S")
        f.write(f"# transition.py {VERSION}; beta0 {B0}, tau = 25 N, {SEEDS} seeds; mean and sem over seeds\n")
        f.write("N,dbeta," + ",".join(f"{c},e_{c}" for c in cols) + "\n")
        for (N, db), r in R.items():
            f.write(f"{N},{db}," + ",".join("%.5g,%.2g" % ms(r[c]) for c in cols) + "\n")
    for N in NS:
        print(f"N={N}  (speed, error in last digits x1e-4)")
        for db in DBS:
            r = R[(N, db)]
            print(f" {db:.2f} " + " ".join(f"{c}={ms(r[c])[0]:.4f}({1e4 * ms(r[c])[1]:.0f})" for c in EST)
                  + f" V={ms(r['V'])[0]:.3f} flip={ms(r['flipfrac'])[0]:.2f} Wnf={ms(r['W_noflip'])[0]:.3f} tf={ms(r['t_flip'])[0]:.0f} te={ms(r['t_exit'])[0]:.0f} ts={ms(r['t_start'])[0]:.0f}")
        for x in ("R", "F", "S", "O"):
            g = np.array([gap(R[(N, db)], x) for db in DBS])
            z = g[:, 0] / g[:, 1]
            on = [db for i, db in enumerate(DBS) if np.all(z[i:] > 2)]
            print(f"  T1 W-{x}: z = {np.round(z, 1)}  first lasting >2 sigma: {on[0] if on else None}")
        print("  T2 (W-O)/O = 10 %%: %.4f +- %.4f (found in %.0f %% of bootstraps)" % (lambda c: (c[0], c[1], 100 * c[2]))(
            boot_cross(R, N, lambda m: m["W"] / m["O"] - 1, 0.10)))
        print("  T3 t_exit = t_flip: %.4f +- %.4f (found in %.0f %% of bootstraps)" % (lambda c: (c[0], c[1], 100 * c[2]))(
            boot_cross(R, N, lambda m: m["t_exit"] / m["t_flip"], 1.0)))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "run":
        run_all("SN")
        run_all("SC")
    elif cmd == "analyse":
        pts = [(N, db) for N in NS for db in DBS]
        with ProcessPoolExecutor(14) as ex:
            R = dict(ex.map(sn_point, pts))
            for q, r in ex.map(sc_point, pts):
                R[q].update(r)
        pickle.dump(R, open(os.path.join(DATA, "results.pkl"), "wb"))
        summary(R)
    elif cmd == "old":
        with ProcessPoolExecutor(14) as ex:
            Q = dict(ex.map(old_point, sd.POINTS[:8]))
        pickle.dump(Q, open(os.path.join(DATA, "results_old.pkl"), "wb"))
        for (db, tau, dt), r in Q.items():
            print(f"{db:.3f} tau={tau} " + " ".join(f"{c}={ms(r[c])[0]:.4f}({1e4 * ms(r[c])[1]:.0f})" for c in ("W", "R", "F", "O", "Nw", "Np"))
                  + f" V={ms(r['V'])[0]:.3f} flip={ms(r['flipfrac'])[0]:.2f} Wnf={ms(r['W_noflip'])[0]:.3f} tf={ms(r['t_flip'])[0]:.0f} te={ms(r['t_exit'])[0]:.0f}")
    elif cmd == "synth":
        for tn in (400.0, 800.0):
            r = analyse_arrays([synth(t_new=tn, seed=s) for s in range(3)], 200, 10, 250)
            print(f"t_new={tn:.0f} true 0.25: " + " ".join(f"{c}={np.nanmean(r[c]):.4f}" for c in ("W", "R", "F", "O", "Nw", "Np", "flipfrac")))
