"""sdamp.py - stage 15: shock speed against drive amplitude (extension E13).

Spec: AMPLITUDE_2SPECIES.md. Reuses stage-13 cround.py read-only (locator, speed window, run helper).
Usage: py -3.12 sdamp.py run [first_n_points]   |   py -3.12 sdamp.py analyse
Every worker sets OMP_NUM_THREADS=1 before NumPy.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import csv
import importlib.util
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

VERSION = "0.1"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.dont_write_bytecode = True


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


cr = _load("cround_s13", os.path.join(HERE, "..", "13) Two Species C Round", "cround.py"))

N, B0 = 200, 0.275
N_SEEDS, PERIODS, WARM = 6, 60, 2
INITS = ("empty", "all1", "empty", "all1", "empty", "all1")
SEED0 = 1501000
# (dbeta, tau, dt): tau = 400/dbeta rounded to 100 (spec 4), then the two tau-independence checks
POINTS = [(0.02, 20000, 5), (0.03, 13300, 5), (0.05, 8000, 5), (0.075, 5300, 5), (0.1, 4000, 5),
          (0.15, 2700, 2), (0.2, 2000, 2), (0.25, 1600, 2), (0.02, 30000, 5), (0.25, 3200, 2),
          (0.25, 6400, 2), (0.25, 12800, 2), (0.15, 5400, 2), (0.15, 10800, 2)]


def tag(db, tau, k):
    return f"AM_db{db:g}_tau{tau}_s{k}"


def runs(points):
    out = []
    for p, (db, tau, dt) in enumerate(points):
        assert tau % dt == 0
        for k in range(N_SEEDS):
            seed = SEED0 + 10 * p + k
            out.append((tag(db, tau, k),
                        [N, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", B0, db, tau, "--periods", PERIODS,
                         "--warm-periods", WARM, "--blocks", 10, "--series", 0, "--init", INITS[k],
                         "--snapshots", tau // dt, PERIODS]))
    return out


def execute(rs, workers=14):
    todo = []
    for name, args in rs:
        path = os.path.join(DATA, name + ".csv")
        cur = False
        if os.path.exists(path):
            with open(path) as f:
                cur = any(f.readline().rstrip("\n") == cr.run_args_text(args) for _ in range(5))
        if not cur:
            todo.append((args, path))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda ap: cr.run_file(ap[0], ap[1]), todo))
    return len(todo)


def collect(db, tau, dt):
    """x-hat, rho_L, rho_R of all seeds: arrays (S, M, K) in the dominant-leg frame."""
    X, RL, RR = [], [], []
    K = tau // dt
    for k in range(N_SEEDS):
        o = cr.read_output(os.path.join(DATA, tag(db, tau, k) + ".csv"))
        t, arr = cr.config_array(o)
        xs, rls, rrs = [], [], []
        for c in range(0, arr.shape[0], 20000):
            d, xh, rl, rr = cr.locate(arr[c:c + 20000])
            xs.append(xh); rls.append(rl); rrs.append(rr)
        X.append(np.concatenate(xs).reshape(-1, K))
        RL.append(np.concatenate(rls).reshape(-1, K))
        RR.append(np.concatenate(rrs).reshape(-1, K))
    return np.array(X), np.array(RL), np.array(RR)


def point(db, tau, dt, min_frac=0.6):
    """Speed (H2 method, stage 13), errors, plateaus, DWT value, even/odd halves, excursion span."""
    X, RL, RR = collect(db, tau, dt)
    S, M, K = X.shape
    h = K // 2
    halves = np.concatenate([X[:, :, :h], X[:, :, h:]], axis=1)
    res = {"db": db, "tau": tau, "dt": dt, "accepted": float(np.isfinite(X).mean())}
    win = cr.speed_window(halves.reshape(-1, h))
    if win is None:
        res.update(speed=np.nan, err=np.nan, err_fit=np.nan, err_seed=np.nan, n=0, span=0.0)
        return res
    ja, jb = win["j0"] + win["a"], win["j0"] + win["b"]
    fits, par, per_seed, rl_w, rr_w = [], [], [], [], []
    for s in range(S):
        flat, frl, frr = X[s].reshape(-1), RL[s].reshape(-1), RR[s].reshape(-1)
        sl = []
        for n in range(2 * M - 2):
            lo, hi = n * h + ja, n * h + jb
            if hi >= flat.size:
                break
            y = flat[lo:hi + 1]
            ok = np.isfinite(y)
            if ok.sum() < max(5, min_frac * y.size):
                continue
            v = np.polyfit(dt * np.arange(lo, hi + 1)[ok], y[ok], 1)[0]
            sl.append(v); fits.append(v); par.append(n % 2)
            rl_w.append(np.nanmean(frl[lo:hi + 1][ok])); rr_w.append(np.nanmean(frr[lo:hi + 1][ok]))
        per_seed.append(np.mean(sl) if sl else np.nan)
    fits, par = np.array(fits), np.array(par)
    if fits.size < 3:
        res.update(speed=np.nan, err=np.nan, err_fit=np.nan, err_seed=np.nan, n=int(fits.size), span=win["span"])
        return res
    ef = fits.std(ddof=1) / np.sqrt(fits.size)
    ps = np.array(per_seed)
    es = np.nanstd(ps, ddof=1) / np.sqrt(np.isfinite(ps).sum())
    rl, rr = float(np.mean(rl_w)), float(np.mean(rr_w))
    J = lambda r: r * (1 - r)
    ev, od = fits[par == 0], fits[par == 1]
    res.update(speed=float(fits.mean()), err=float(max(ef, es)), err_fit=float(ef), err_seed=float(es),
               n=int(fits.size), span=win["span"], rho_L=rl, rho_R=rr,
               V_dwt=float((J(rr) - J(rl)) / (rr - rl)) if rr != rl else np.nan,
               v_even=float(ev.mean()), e_even=float(ev.std(ddof=1) / np.sqrt(ev.size)),
               v_odd=float(od.mean()), e_odd=float(od.std(ddof=1) / np.sqrt(od.size)),
               t_win0=dt * ja, t_win1=dt * jb)
    return res


COLS = ["db", "tau", "dt", "speed", "err", "err_fit", "err_seed", "n", "span", "accepted", "rho_L", "rho_R",
        "V_dwt", "v_even", "e_even", "v_odd", "e_odd", "t_win0", "t_win1"]


def analyse(points=POINTS):
    rows = [point(*p) for p in points]
    path = os.path.join(HERE, "data", "AM1_speed_vs_dbeta.csv")
    with open(path, "w", newline="") as f:
        f.write(f"# sdamp.py {VERSION}; N={N} beta0={B0} seeds={N_SEEDS} periods={PERIODS}; speed in sites/time unit\n")
        w = csv.writer(f)
        w.writerow(COLS)
        for r in rows:
            w.writerow([r.get(c, "") if not isinstance(r.get(c, ""), float) else f"{r[c]:.6g}" for c in COLS])
    return rows


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "run":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else len(POINTS)
        print("runs executed:", execute(runs(POINTS[:n])))
    else:
        for r in analyse():
            print(f"db={r['db']:<6g} tau={r['tau']:<6d} v={r['speed']:.4f}+-{r['err']:.4f} n={r['n']} "
                  f"span={r['span']:.0f} Vdwt={r.get('V_dwt', float('nan')):.4f}")


# =============================================================================
# Locator check (stage 15): jump-robust speeds. The stage-13 window (speed_window) assumes one wall
# moving monotonically between the lattice ends; for large Delta-beta x-hat jumps (two walls) and also
# has a leftward branch. Here: per CP-folded half-period, split the accepted x-hat into runs with
# |step| <= JUMP sites (and gaps <= 3 snapshots); take the longest run per direction with |total change|
# >= MIN_RISE sites; slope by a straight-line fit (10 % trimmed at both ends).
# =============================================================================
JUMP, MIN_RISE = 12.0, 30.0


def runs_of(y):
    ok = np.where(np.isfinite(y))[0]
    out, cur = [], [ok[0]] if ok.size else []
    for a, b in zip(ok[:-1], ok[1:]):
        if b - a <= 3 and abs(y[b] - y[a]) <= JUMP:
            cur.append(b)
        else:
            out.append(cur); cur = [b]
    if cur:
        out.append(cur)
    return out


def point_robust(db, tau, dt, trim=0.1):
    X, RL, RR = collect(db, tau, dt)
    S, M, K = X.shape
    h = K // 2
    H = np.concatenate([X[:, :, :h], X[:, :, h:]], axis=1).reshape(-1, h)
    sp = {+1: [], -1: []}
    ps = {+1: [[] for _ in range(S)], -1: [[] for _ in range(S)]}
    for n, y in enumerate(H):
        best = {+1: None, -1: None}
        for r in runs_of(y):
            if len(r) < 8:
                continue
            ch = y[r[-1]] - y[r[0]]
            if abs(ch) < MIN_RISE:
                continue
            dr = 1 if ch > 0 else -1
            if best[dr] is None or len(r) > len(best[dr]):
                best[dr] = r
        for dr, r in best.items():
            if r is None:
                continue
            k = max(1, int(trim * len(r)))
            r = r[k:len(r) - k]
            v = np.polyfit(dt * np.array(r), y[r], 1)[0]
            sp[dr].append(v)
            ps[dr][n // (2 * M)].append(v)
    res = {"db": db, "tau": tau}
    for dr, nm in ((+1, "up"), (-1, "down")):
        a = np.array(sp[dr])
        if a.size < 5:
            res.update({f"v_{nm}": np.nan, f"e_{nm}": np.nan, f"n_{nm}": a.size}); continue
        sm = np.array([np.mean(p) if len(p) else np.nan for p in ps[dr]])
        es = np.nanstd(sm, ddof=1) / np.sqrt(np.isfinite(sm).sum())
        res.update({f"v_{nm}": float(a.mean()), f"e_{nm}": float(max(a.std(ddof=1) / np.sqrt(a.size), es)),
                    f"n_{nm}": int(a.size)})
    return res
