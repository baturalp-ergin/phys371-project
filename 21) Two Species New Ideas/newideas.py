"""newideas.py - stage 21 drivers, readers and analysis (NEWIDEAS_2SPECIES.md).

Families (spec §D): TG telegraph drive (N1), OS one-species exit drive (N7), SB slow bond (N4),
DL swap rate delta (N10), SC second-class shock tracking (N3 + N9); N5 is a reanalysis of
stage-15 SP1 data. KMC = tasep2.c v1.3 in folder 6 (used by relative path, never copied).
Usage:  py -3.12 newideas.py run FAMILY [--workers 14] | time FAMILY | analyse | all
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"                        # project rules: pool workers single-threaded
import sys
import math
import time
import subprocess
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
FOLDER6 = CODE / "6) Two-Species BKL Monte Carlo"
EXE_NAME = "tasep2.exe" if os.name == "nt" else "tasep2"
EXE = Path(os.environ.get("TASEP2_EXE", FOLDER6 / EXE_NAME))
REF_EXE = Path(os.environ.get("TASEP2_REF_EXE", FOLDER6 / ("tasep2_plain.exe" if os.name == "nt" else "tasep2_plain")))
DATA = HERE / "data"
RAW = DATA / "raw"

# ---------------------------------------------------------------- constants (spec §0) ---
BETA0 = 0.275
N_QUICK = 100
TAU_N = np.logspace(np.log10(0.5), np.log10(50.0), 15)     # = protA.E34_TAUS / N (spec §0)
INITS = ("empty", "all1", "all2")                           # 3 seeds, base 2 100 000
SEED_BASE = 2_100_000
EVENTS_PER_S = 3e6                                          # planning throughput (spec §D)


def run_length(tau):
    """T = max(2000 tau, 1e6); warm-up >= 20 periods and >= 5e4 (spec §0)."""
    return max(2000.0 * tau, 1e6), max(20.0 * tau, 5e4)


# ---------------------------------------------------------------- reader -----------------
def read_sections(path):
    """Parse a tasep2 CSV: returns (meta, sections); meta = '# key = value' header lines,
    sections[name] = (column names, 2-D float array or list of rows)."""
    meta, sections = {}, {}
    name, cols, rows = None, None, []

    def close():
        if name is not None and cols is not None:
            try:
                arr = np.array(rows, dtype=float) if rows else np.zeros((0, len(cols)))
            except ValueError:
                arr = rows
            sections[name] = (cols, arr)

    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                close()
                name = line[3:line.index("]")]
                cols, rows = None, []
            elif line.startswith("#"):
                if name is None and " = " in line:
                    k, v = line[2:].split(" = ", 1)
                    meta[k.strip()] = v.strip()
            elif name is not None and cols is None:
                cols = line.split(",")
            elif name is not None:
                rows.append(line.split(","))
    close()
    return meta, sections


def col(sections, sec, name):
    cols, arr = sections[sec]
    return np.asarray(arr)[:, cols.index(name)].astype(float)


def stat(sections, quantity):
    cols, arr = sections["stats"]
    for row in arr:
        if row[0] == quantity:
            return float(row[1])
    return None


def run_kmc(args, out, exe=None):
    """Run tasep2 with a list of string arguments; output to `out`. Returns CPU seconds."""
    exe = Path(exe or EXE)
    cmd = [str(exe)] + [str(a) for a in args] + ["--out", str(out)]
    t0 = time.time()
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return time.time() - t0


def kv(sections, sec, quantity, column="mean"):
    """Value of a 'quantity,...' row (sections current, stats)."""
    cols, arr = sections[sec]
    for row in arr:
        if row[0] == quantity:
            return float(row[cols.index(column)])
    raise KeyError(quantity)


# ---------------------------------------------------------------- reused stage code -------
import importlib.util
from concurrent.futures import ThreadPoolExecutor


def _load(name, rel):
    """Import another stage's module by relative path, read-only."""
    spec = importlib.util.spec_from_file_location(name, CODE / rel)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


_PA = None


def protA():
    """Stage 15 protA.py (tau grid, stage-9 run lengths, args, one_run/pool_runs readers)."""
    global _PA
    if _PA is None:
        _PA = _load("protA_s15", "15) Two Species Drive Amplitude/protA.py")
    return _PA


def taus():
    """Integer tau grid = protA.E34_TAUS (15 log tau/N in [0.5, 50], multiples of 10)."""
    return list(protA().E34_TAUS)


# ---------------------------------------------------------------- families (spec §D) ------
FAMILY_OFFSET = {"TG": 10000, "OS": 20000, "SB": 30000, "DL": 40000, "SC": 50000,
                 "SBS": 60000, "DLS": 70000, "SCC": 80000}
TG_DB = (0.1, 0.05)
OS_DB = (0.1, 0.2)
SB_R = (0.8, 0.6, 0.4)
SB_BOND = N_QUICK // 2
DL_DELTA = (0.25, 0.5, 2.0)
SC_DB = (0.1, 0.15)                                  # 0.05 dropped: tracker tips the near-bistable state (step 1)
SC_N = (100, 200, 400)
SC_SEEDS, SC_PERIODS, SC_SAMPLES = 6, 200, 400       # samples per period for x1, x2


def seed_of(fam, item, k):
    return SEED_BASE + FAMILY_OFFSET[fam] + 10 * item + k


def family_runs(fam):
    """List of (name, args) for one family; names are file stems under data/raw/<fam>/."""
    pa = protA(); N = N_QUICK; runs = []
    if fam == "TG":
        for i, (db, tau) in enumerate((db, t) for db in TG_DB for t in taus()):
            T, warm = run_length(tau)
            for k, init in enumerate(INITS):
                runs.append((f"TG_db{db:g}_tau{tau}_s{k}",
                             [N, 1, 1, 0, 0, 1, warm, T, seed_of(fam, i, k), "--telegraph", BETA0, db, tau,
                              "--series", 0, "--init", init]))
    elif fam == "OS":                                     # beta1 driven, beta2 = beta0 fixed
        for i, (db, tau) in enumerate((db, t) for db in OS_DB for t in taus()):
            warm, per = pa.lengths(N, tau)
            pieces = [(tau / 2, BETA0 - db, BETA0), (tau / 2, BETA0 + db, BETA0)]
            for k, init in enumerate(INITS):
                runs.append((f"OS_db{db:g}_tau{tau}_s{k}",
                             pa.args_schedule(N, tau, pieces, seed_of(fam, i, k), init, warm, per)))
    elif fam == "SB":
        for i, (r, tau) in enumerate((r, t) for r in SB_R for t in taus()):
            warm, per = pa.lengths(N, tau)
            for k, init in enumerate(INITS):
                runs.append((f"SB_r{r:g}_tau{tau}_s{k}",
                             pa.args_drive(N, BETA0, 0.1, tau, seed_of(fam, i, k), init, warm, per)
                             + ["--slow-bond", SB_BOND, r]))
    elif fam == "SBS":                                    # slow bond, static profiles
        for i, r in enumerate((1.0,) + SB_R):
            for k, init in enumerate(INITS):
                runs.append((f"SBS_r{r:g}_s{k}", [N, 1, 1, BETA0, BETA0, 1, 5e4, 5e6, seed_of(fam, i, k),
                                                  "--slow-bond", SB_BOND, r, "--init", init, "--series", 0]))
    elif fam == "DL":
        for i, (dl, tau) in enumerate((d, t) for d in DL_DELTA for t in taus()):
            warm, per = pa.lengths(N, tau)
            for k, init in enumerate(INITS):
                a = pa.args_drive(N, BETA0, 0.1, tau, seed_of(fam, i, k), init, warm, per)
                a[5] = dl                                 # positional delta
                runs.append((f"DL_d{dl:g}_tau{tau}_s{k}", a))
    elif fam == "DLS":                                    # static flip time tau_K(delta)
        for i, dl in enumerate((1.0,) + DL_DELTA):
            for k, init in enumerate(INITS):
                runs.append((f"DLS_d{dl:g}_s{k}", [N, 1, 1, BETA0, BETA0, dl, 5e4, 1e7, seed_of(fam, i, k),
                                                   "--series", 200000, "--init", init]))
    elif fam in ("SC", "SCC"):                            # second class (SC) and control without X (SCC)
        Ns = SC_N if fam == "SC" else SC_N[:2]
        for i, (db, n) in enumerate((db, n) for db in SC_DB for n in Ns):
            tau = 25 * n
            for k in range(SC_SEEDS):
                init = INITS[k % 3]
                a = pa.args_drive(n, BETA0, db, tau, seed_of(fam, i, k), init, 5, SC_PERIODS, blocks=20)
                if fam == "SC":
                    a += ["--series", SC_SAMPLES * SC_PERIODS, "--sc-leg", "--phase-profile"]
                runs.append((f"{fam}_db{db:g}_N{n}_s{k}", a))
    else:
        raise KeyError(fam)
    return runs


def is_complete(path):
    """A run is complete when its file ends with the [stats] section (written last)."""
    if not path.exists():
        return False
    with open(path, "rb") as f:
        f.seek(max(0, path.stat().st_size - 400))
        return b"cpu_seconds" in f.read()


def run_family(fam, workers=14, only=None):
    """Run the missing runs of a family (normal priority, one process per worker)."""
    out_dir = RAW / fam
    out_dir.mkdir(parents=True, exist_ok=True)
    todo = [(a, out_dir / f"{n}.csv") for n, a in family_runs(fam) if not is_complete(out_dir / f"{n}.csv")]
    if only is not None:
        todo = todo[:only]
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda ap: run_kmc(ap[0], ap[1]), todo))
    with open(DATA / "run_log_newideas.txt", "a", encoding="utf-8") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {fam}: {len(todo)} runs, {time.time() - t0:.0f} s wall, {workers} workers\n")
    return len(todo), time.time() - t0


def time_family(fam):
    """Time the longest task of a family (largest tau, or largest N) on one core."""
    runs = family_runs(fam)
    name, args = runs[-1]
    out = DATA / "timing" / f"{name}.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    s = run_kmc(args, out)
    return name, s


# ---------------------------------------------------------------- mean field (spec §B) ----
class MFRates:
    def __init__(self, b1, b2, delta=1.0, a1=1.0, a2=1.0):
        self.alpha1, self.alpha2, self.beta1, self.beta2 = a1, a2, b1, b2
        self.delta, self.gamma1, self.gamma2 = delta, 1.0, 1.0


# BEGIN COPY 11) Two Species Mean Field/meanfield.py rhs (v1.0), changed: bond factor bf on bulk bonds
def mf_rhs(x, N, r, bf):
    """Lattice MF [MF A.1]; bf[k] = rate factor of bond (k+1, k+2), k = 0..N-2 (slow bond)."""
    p, m = x[:N], x[N:]
    h = 1.0 - p - m
    J1 = np.empty(N + 1)
    J2 = np.empty(N + 1)
    J1[0] = r.alpha1 * h[0]
    J1[N] = r.beta1 * p[N - 1]
    J1[1:N] = bf * p[:-1] * (r.gamma1 * h[1:] + r.delta * m[1:])
    J2[N] = r.alpha2 * h[N - 1]
    J2[0] = r.beta2 * m[0]
    J2[1:N] = bf * m[1:] * (r.gamma2 * h[:-1] + r.delta * p[:-1])
    return np.concatenate((J1[:-1] - J1[1:], J2[1:] - J2[:-1]))
# END COPY


def mf_rk4(x, dt, N, r, bf):
    k1 = mf_rhs(x, N, r, bf)
    k2 = mf_rhs(x + 0.5 * dt * k1, N, r, bf)
    k3 = mf_rhs(x + 0.5 * dt * k2, N, r, bf)
    k4 = mf_rhs(x + dt * k3, N, r, bf)
    return x + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def mf_evolve(x, r, d, bf, dt=0.2):
    """Integrate for time d with RK4 (n = ceil(d/dt) equal steps)."""
    N = x.size // 2
    n = max(1, int(math.ceil(d / dt)))
    h = d / n
    for _ in range(n):
        x = mf_rk4(x, h, N, r, bf)
    return x


def mf_static(r, N, bf, x0, t=2e4):
    return mf_evolve(x0, r, t, bf, dt=0.25)


def mf_m(x):
    N = x.size // 2
    return (x[:N].sum() - x[N:].sum()) / N


def bond_factors(N, sb=0, sb_r=1.0):
    bf = np.ones(N - 1)
    if sb:
        bf[sb - 1] = sb_r
    return bf


def mf_legs(case, db, delta=1.0):
    """Leg rates (leg 1 favours m > 0) for the drive cases: 'sym' (square wave), 'os' (beta1 only)."""
    if case == "os":
        return MFRates(BETA0 - db, BETA0, delta), MFRates(BETA0 + db, BETA0, delta)
    return MFRates(BETA0 - db, BETA0 + db, delta), MFRates(BETA0 + db, BETA0 - db, delta)


def mf_start(N, leg2, bf):
    """Locked start (IC 'L' of [PA]): the static state of leg 2 (m < 0), from a species-2-rich lattice."""
    x0 = np.r_[np.full(N, 0.05), np.full(N, 0.6)]
    return mf_static(leg2, N, bf, x0)


def mf_square_class(task):
    """MF orbit class at one tau: 'following' if m changes to the favoured sign at the end of
    both half-periods of the last period (8 periods), else 'locked'. task = (case, db, delta, sb_r, tau, N)."""
    case, db, delta, sb_r, tau, N = task
    bf = bond_factors(N, SB_BOND if sb_r != 1.0 else 0, sb_r)
    leg1, leg2 = mf_legs(case, db, delta)
    x = mf_start(N, leg2, bf)
    ends = []
    for _ in range(8):
        x = mf_evolve(x, leg1, tau / 2, bf); ends.append(mf_m(x))
        x = mf_evolve(x, leg2, tau / 2, bf); ends.append(mf_m(x))
    return "following" if (ends[-2] > 0 and ends[-1] < 0) else "locked"


def mf_onset(case, db, delta=1.0, sb_r=1.0, N=N_QUICK, lo=0.3, hi=100.0, tol=0.01, workers=1):
    """Grid classes at the 15 tau and the first locked -> following change refined by bisection."""
    grid = taus()
    tasks = [(case, db, delta, sb_r, t, N) for t in grid]
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as pool:
            cls = pool.map(mf_square_class, tasks)
    else:
        cls = [mf_square_class(t) for t in tasks]
    onset = None
    for i in range(1, len(grid)):
        if cls[i - 1] == "locked" and cls[i] == "following":
            a, b = grid[i - 1], grid[i]
            while (b - a) / N > tol:
                c = 0.5 * (a + b)
                if mf_square_class((case, db, delta, sb_r, c, N)) == "following":
                    b = c
                else:
                    a = c
            onset = 0.5 * (a + b) / N
            break
    return dict(zip(grid, cls)), onset


def mf_switch_time(db, N=N_QUICK, dt=0.2):
    """MF time d_c for m to cross 0 under leg-1 rates from the locked leg-2 static state."""
    bf = bond_factors(N)
    leg1, leg2 = mf_legs("sym", db)
    x = mf_start(N, leg2, bf); t = 0.0
    while mf_m(x) < 0 and t < 1e5:
        x = mf_rk4(x, dt, N, leg1, bf); t += dt
    return t


def mf_telegraph_pf(task):
    """Piecewise-deterministic MF: P_f = fraction of dwells that end with the favoured sign.
    task = (db, tau, n_dwell, seed, N)."""
    db, tau, n_dwell, seed, N = task
    rng = np.random.default_rng(seed)
    bf = bond_factors(N)
    leg1, leg2 = mf_legs("sym", db)
    x = mf_start(N, leg2, bf)
    hits = 0
    for k in range(n_dwell + 20):
        leg, fav = (leg1, 1) if k % 2 == 0 else (leg2, -1)
        x = mf_evolve(x, leg, rng.exponential(tau / 2), bf, dt=0.25)
        if k >= 20:
            hits += (np.sign(mf_m(x)) == fav)
    return hits / n_dwell


# ---------------------------------------------------------------- analysis (spec §B) ------
def write_csv(path, header, rows):
    import csv
    with open(path, "w", newline="\n", encoding="utf-8") as f:
        f.write(f"# newideas.py: {header}\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)


def read_csv(path):
    import csv
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(l for l in f if not l.startswith("#")))
    out = []
    for r in rows:
        d = {}
        for k, v in r.items():
            try:
                d[k] = float(v)
            except (TypeError, ValueError):
                d[k] = v
        out.append(d)
    return out


# BEGIN COPY 15) Two Species Drive Amplitude/an_protA.py boundary (onset rule of [PA]), N passed in
def boundary(rows, N=N_QUICK):
    """(a) onset x0 = zero of the straight-line fit of |A| against tau/N over 0.2 A_sat <= A <= 0.8 A_sat
    (A_sat = mean of the two largest-tau points; weights 1/A_err); (b) half-order tau_1/2/N where Q
    reaches 0.5 Q(tau_max) (linear in log tau). None where undefined (A_sat < 20)."""
    rows = sorted(rows, key=lambda r: r["tau"])
    x = np.array([r["tau_over_N"] for r in rows]); A = np.array([r["A"] for r in rows]); eA = np.array([r["A_err"] for r in rows])
    Q = np.array([r["Q"] for r in rows]); tau = np.array([r["tau"] for r in rows])
    ok = np.isfinite(A)
    Asat = float(np.mean(A[ok][-2:])) if ok.sum() >= 2 else np.nan
    out = {"x0": None, "x0_err": None, "n_fit": 0, "half": None, "A_sat": Asat, "Q_max": float(Q[-1])}
    if np.isfinite(Asat) and Asat >= 20:
        sel = ok & (A >= 0.2 * Asat) & (A <= 0.8 * Asat)
        if sel.sum() >= 3:
            w = 1.0 / np.maximum(eA[sel], 1e-6)
            c, cov = np.polyfit(x[sel], A[sel], 1, w=w, cov="unscaled")
            x0 = -c[1] / c[0]
            g = np.array([c[1] / c[0] ** 2, -1 / c[0]])
            out.update(x0=float(x0), x0_err=float(np.sqrt(g @ cov @ g)), n_fit=int(sel.sum()))
    h = 0.5 * Q[-1]
    above = np.where(Q >= h)[0]
    if Q[-1] > 0.1 and above.size and above[0] > 0:
        i = above[0]
        xc = np.log(tau[i - 1]) + (h - Q[i - 1]) / (Q[i] - Q[i - 1]) * (np.log(tau[i]) - np.log(tau[i - 1]))
        out["half"] = float(np.exp(xc) / N)
    return out
# END COPY


def drive_summary(fam, key_name, keys):
    """Pooled spread, one-lobe |A|, Q per (key, tau) for the square-schedule families OS, SB, DL."""
    pa = protA(); rows = []
    label = {"OS": "db", "SB": "r", "DL": "d"}[fam]
    for key in keys:
        for tau in taus():
            paths = [str(RAW / fam / f"{fam}_{label}{key:g}_tau{tau}_s{k}.csv") for k in range(len(INITS))]
            if not all(Path(p).exists() for p in paths):
                continue
            r = pa.pool_runs(paths, N_QUICK)
            if fam == "OS":                       # G broken: loop offset by eps -> lobes of d - eps
                As = []
                for x in r["runs"]:
                    try:
                        a1, a2 = pa.ex.lobe_areas(x["n1"], x["n2"] + x["eps"])[:2]
                        As.append(0.5 * (abs(a1) + abs(a2)))
                    except Exception:             # fewer than two crossings: no lobe
                        As.append(np.nan)
                As = np.array(As, float)
                r["A"] = float(np.nanmean(As)) if np.isfinite(As).any() else np.nan
                r["A_err"] = float(np.nanstd(As, ddof=1) / np.sqrt(np.isfinite(As).sum())) if np.isfinite(As).sum() > 1 else np.nan
            rows.append({key_name: key, "tau": tau, "tau_over_N": tau / N_QUICK,
                         "spread": r["spread"], "spread_err": r["spread_err"], "A": r["A"], "A_err": r["A_err"],
                         "Q": r["Q"], "Q_err": r["Q_err"],
                         "eps_mean": float(np.mean([x["eps"] for x in r["runs"]])),
                         "eps_err": float(np.std([x["eps"] for x in r["runs"]], ddof=1) / np.sqrt(len(r["runs"])))})
    write_csv(DATA / f"{fam}_summary.csv", f"{fam} N = {N_QUICK}, {len(INITS)} seeds; spread, one-lobe A, Q as protA; "
              "eps = period mean of n1 - n2 (seed mean, sem)", rows)
    return rows


def half_area_onset(rows, N=N_QUICK, draws=400, seed=3):
    """Fallback onset on the 15-point base grid (the [PA] linear fit needs >= 3 points with
    0.2 <= A/A_sat <= 0.8, which SP1 had only thanks to refined tau points): tau/N where the
    one-lobe area first crosses A_sat/2, linear interpolation in ln tau; error from 400 draws
    of A within its errors. Returns (x_half, err) or (None, None)."""
    rows = sorted(rows, key=lambda r: r["tau"])
    x = np.log([r["tau_over_N"] for r in rows]); A = np.array([r["A"] for r in rows], float)
    eA = np.array([r["A_err"] for r in rows], float)
    rng = np.random.default_rng(seed)

    def one(a):
        ok = np.isfinite(a)
        if ok.sum() < 3:
            return None
        xs, aa = x[ok], a[ok]
        sat = np.mean(aa[-2:])
        if not sat >= 20:
            return None
        h = 0.5 * sat
        i = np.argmax(aa >= h)
        if aa[i] < h or i == 0:
            return None
        return float(np.exp(xs[i - 1] + (h - aa[i - 1]) / (aa[i] - aa[i - 1]) * (xs[i] - xs[i - 1])))

    x0 = one(A)
    if x0 is None:
        return None, None
    bs = [one(A + np.nan_to_num(eA) * rng.standard_normal(A.size)) for _ in range(draws)]
    bs = [b for b in bs if b is not None]
    return x0, (float(np.std(bs, ddof=1)) if len(bs) > 10 else None)


def onsets(rows, key_name):
    out = {}
    for key in sorted({r[key_name] for r in rows}):
        sel = [r for r in rows if r[key_name] == key]
        out[key] = boundary(sel)
        out[key]["x_half"], out[key]["x_half_err"] = half_area_onset(sel)
    return out


def sp1_baseline():
    """Same half-area onset for [PA] SP1 (db 0.1, N 100) on the same 15 base tau points."""
    rows = [r for r in read_csv(CODE / "15) Two Species Drive Amplitude" / "data" / "SP1_summary.csv")
            if abs(r["dbeta"] - 0.1) < 1e-9 and int(r["tau"]) in set(taus())]
    return half_area_onset(rows)


def tg_run(path, N=N_QUICK):
    """Per-run telegraph observables: follow fraction P_f, dwell-mean |m|, age response."""
    _, sec = read_sections(path)
    st = col(sec, "dwells", "state"); n1 = col(sec, "dwells", "n1_end"); n2 = col(sec, "dwells", "n2_end")
    dur = col(sec, "dwells", "duration")
    m_end = n1 - n2
    fav = np.where(st == 0, 1, -1)
    hit = (np.sign(m_end) == fav) + 0.5 * (m_end == 0)
    md = (col(sec, "dwells", "int_n1") - col(sec, "dwells", "int_n2")) / np.maximum(dur, 1e-12) / N
    a_st = col(sec, "telegraph_age", "state"); a_t = col(sec, "telegraph_age", "time")
    a_m = np.nan_to_num(col(sec, "telegraph_age", "n1_mean") - col(sec, "telegraph_age", "n2_mean"))
    nb = int(a_st.size // 2)
    resp = (a_t[:nb] * a_m[:nb] - a_t[nb:] * a_m[nb:]) / np.maximum(a_t[:nb] + a_t[nb:], 1e-12) / N
    return dict(Pf=hit.mean(), Qd=np.abs(md).mean(), n=len(hit), resp=resp)


def q1_control():
    """Square-wave control of [PB] Q1 (N = 100, db 0.05, 0.1): P_sw, P_back, |Q| vs tau."""
    rows = read_csv(CODE / "16) Two Species Drive Protocols B" / "data" / "Q1_summary.csv")
    return [r for r in rows if r["fam"] == "Q1" and int(r["N"]) == N_QUICK]


def renewal_prediction(db, tau, draws=200, seed=1):
    """H1a: f = (1 - B)/(2 - S - B), S = E[P_sw(tau')], B = E[P_back(tau')], tau' = 2 d ~ Exp(mean tau);
    P_sw, P_back from the square-wave Q1 data (logit interpolation in ln tau', clamped at the ends).
    Error band: 200 draws of P_sw, P_back within their errors. Returns (f, f_err)."""
    rows = sorted([r for r in q1_control() if abs(r["dbeta"] - db) < 1e-9], key=lambda r: r["tau"])
    if not rows:
        return np.nan, np.nan
    lt = np.log([r["tau"] for r in rows])
    ps, es = np.array([r["Psw_m0.25"] for r in rows]), np.array([r["Psw_m0.25_err"] for r in rows])
    pb, eb = np.array([r["Pback_m0.25"] for r in rows]), np.array([r["Pback_m0.25_err"] for r in rows])
    u = np.linspace(1e-4, 12.0, 4000)            # tau'/tau, density e^{-u}
    tp = np.log(u * tau)
    rng = np.random.default_rng(seed)

    def interp(p):                               # NaN rows (no switch events) are skipped
        ok = np.isfinite(p)
        p = np.clip(p[ok], 1e-6, 1 - 1e-6)
        return 1 / (1 + np.exp(-np.interp(tp, lt[ok], np.log(p / (1 - p)))))

    fs = []
    for k in range(draws + 1):
        s_ = ps if k == 0 else ps + es * rng.standard_normal(ps.size)
        b_ = pb if k == 0 else pb + eb * rng.standard_normal(pb.size)
        S = np.trapezoid(interp(s_) * np.exp(-u), u); B = np.trapezoid(interp(b_) * np.exp(-u), u)
        fs.append((1 - B) / (2 - S - B))
    return fs[0], float(np.std(fs[1:], ddof=1))


def tg_summary():
    rows, resp = [], {}
    for db in TG_DB:
        for tau in taus():
            paths = [RAW / "TG" / f"TG_db{db:g}_tau{tau}_s{k}.csv" for k in range(len(INITS))]
            if not all(p.exists() for p in paths):
                continue
            rs = [tg_run(p) for p in paths]
            pf = np.array([r["Pf"] for r in rs]); qd = np.array([r["Qd"] for r in rs])
            n = sum(r["n"] for r in rs)
            pf_err = max(pf.std(ddof=1) / np.sqrt(len(pf)), np.sqrt(pf.mean() * (1 - pf.mean()) / n))
            f_ren, f_ren_err = renewal_prediction(db, tau)
            rows.append({"dbeta": db, "tau": tau, "tau_over_N": tau / N_QUICK, "Pf": float(pf.mean()), "Pf_err": float(pf_err),
                         "Qd": float(qd.mean()), "Qd_err": float(qd.std(ddof=1) / np.sqrt(len(qd))),
                         "Pf_renewal": f_ren, "Pf_renewal_err": f_ren_err, "dwells": n})
            resp[(db, tau)] = np.mean([r["resp"] for r in rs], axis=0)
    write_csv(DATA / "TG_summary.csv", "TG telegraph drive, N = 100, 3 seeds; Pf = P(sign at dwell end favoured), "
              "error = larger of seed sem and binomial; Qd = dwell-mean |n1-n2|/N; Pf_renewal = H1a from [PB] Q1 P_sw, P_back", rows)
    np.save(DATA / "TG_age_response.npy", {str(k): v for k, v in resp.items()}, allow_pickle=True)
    return rows


def sc_run(path, N, tau):
    """Leg-1 trajectories of X1 (species-1 shock moving left): array (half-periods, samples)."""
    meta, sec = read_sections(path)
    x = col(sec, "series", "x1"); t = col(sec, "series", "t")
    per = int(round((t[-1] - t[0] + (t[1] - t[0])) / tau))
    K = x.size // per
    X = x[:per * K].reshape(per, K)[:, :K // 2]          # first half of each period = leg 1
    X = X[np.all(X > 0, axis=1)]                          # periods with a tracker (lattice not full)
    u = (t[:K // 2] - t[0])
    return u, X


def sc_summary():
    """v_2c from the mean leg-1 trajectory in the window 0.8 N >= <x> >= 0.2 N (per-seed slopes ->
    mean, sem); 2D from the slope of var x(u) in the same window; DW check 2D = (j+ + j-)/(rho+ - rho-)
    and v = 1 - rho+ - rho- with plateau densities of the phase profile (species 1 is a single-species
    TASEP in the bulk at delta = 1, so j = rho(1 - rho))."""
    rows = []
    for db in SC_DB:
        for n in SC_N:
            tau = 25 * n; slopes, Ds, rho = [], [], []
            for k in range(SC_SEEDS):
                p = RAW / "SC" / f"SC_db{db:g}_N{n}_s{k}.csv"
                if not p.exists():
                    continue
                u, X = sc_run(p, n, tau)
                mx = X.mean(0)
                # per half-period first-passage times through 0.6 N and 0.2 N (the mean trajectory is
                # curved: slow start while the old species-2 domain dissolves, then a fast crossing);
                # drifted random walk over L = 0.4 N: v = L / <dt>, Var(dt) = 2 D L / v^3
                dts = []
                for xk in X:
                    a = np.argmax(xk <= 0.6 * n); b = np.argmax(xk <= 0.2 * n)
                    if xk[a] <= 0.6 * n and xk[b] <= 0.2 * n and b > a:
                        dts.append(u[b] - u[a])
                if len(dts) < 20:
                    continue
                dts = np.array(dts); L = 0.4 * n
                v = L / dts.mean()
                slopes.append(v)
                Ds.append(dts.var(ddof=1) * v ** 3 / (2 * L))
                _, sec = read_sections(p)
                if "phase_profile" in sec:
                    rho.append(sc_plateaus(sec, n, mx, u, tau))
            if not slopes:
                continue
            r = {"dbeta": db, "N": n, "tau": tau, "v2c": float(np.mean(slopes)),
                 "v2c_err": float(np.std(slopes, ddof=1) / np.sqrt(len(slopes))),
                 "D": float(np.mean(Ds)), "D_err": float(np.std(Ds, ddof=1) / np.sqrt(len(Ds)))}
            if rho:
                rm, rp = np.mean([q[0] for q in rho]), np.mean([q[1] for q in rho])
                r.update(rho_minus=float(rm), rho_plus=float(rp), v_dw=float(rm + rp - 1),   # leftward speed
                         D_dw=float(0.5 * (rm * (1 - rm) + rp * (1 - rp)) / (rp - rm)))
            rows.append(r)
    write_csv(DATA / "SC_summary.csv", "SC second-class shock tracking (leg 1, species-1 shock), tau = 25 N, 6 seeds, "
              "200 periods; v2c = 0.4 N / <first-passage time 0.6 N -> 0.2 N> (fast part of the crossing), D = Var(dt) v^3 / (0.8 N), per seed; DW columns from phase-profile plateaus", rows)
    return rows


def sc_plateaus(sec, N, mx, u, tau):
    """rho_- (left of the shock) and rho_+ (right) of species 1 at the phase point nearest to the
    time where <x1> = N/2 (phase profile, stroboscopic)."""
    t = col(sec, "phase_profile", "t"); i = col(sec, "phase_profile", "i"); r1 = col(sec, "phase_profile", "rho1")
    kmid = int(np.argmin(abs(mx - N / 2)))
    tp = np.unique(t); t_sel = tp[np.argmin(abs(tp - u[kmid]))]
    sel = t == t_sel
    i, r1 = i[sel], r1[sel]
    xs = mx[kmid]
    left = (i >= 5) & (i <= xs - 0.1 * N); right = (i >= xs + 0.1 * N) & (i <= N - 5)
    return r1[left].mean(), r1[right].mean()


def tau_K_from_series(path, N):
    """Static flip time: twice the integrated autocorrelation time of m(t) (telegraph: ACF = e^{-2t/tau_K}
    for mean dwell tau_K/2 ... here tau_K := mean dwell in one leg = 2 * integral of the ACF)."""
    _, sec = read_sections(path)
    t = col(sec, "series", "t"); m = (col(sec, "series", "n1") - col(sec, "series", "n2")) / N
    dt = t[1] - t[0]
    m = m - m.mean()
    f = np.fft.rfft(m, 2 * m.size)
    acf = np.fft.irfft(f * np.conj(f))[:m.size] / np.arange(m.size, 0, -1)
    acf /= acf[0]
    cut = np.argmax(acf < 0) if np.any(acf < 0) else m.size
    return 2.0 * dt * np.sum(acf[:cut]), float(np.mean(np.abs(m + 0)))


def static_summaries():
    rows = []
    for dl in (1.0,) + DL_DELTA:
        vals = [tau_K_from_series(RAW / "DLS" / f"DLS_d{dl:g}_s{k}.csv", N_QUICK)[0] for k in range(len(INITS))
                if (RAW / "DLS" / f"DLS_d{dl:g}_s{k}.csv").exists()]
        if vals:
            rows.append({"delta": dl, "tau_K": float(np.mean(vals)), "tau_K_err": float(np.std(vals, ddof=1) / np.sqrt(len(vals)))})
    if rows:
        write_csv(DATA / "DLS_tauK.csv", "static flip time tau_K(delta), N = 100, beta = 0.275; tau_K = 2 x integrated ACF of m(t)", rows)
    prof = []
    for r in (1.0,) + SB_R:
        ps = [RAW / "SBS" / f"SBS_r{r:g}_s{k}.csv" for k in range(len(INITS))]
        ps = [p for p in ps if p.exists()]
        if not ps:
            continue
        secs = [read_sections(p)[1] for p in ps]
        rho1 = np.mean([col(s, "profile", "rho1") for s in secs], 0); rho2 = np.mean([col(s, "profile", "rho2") for s in secs], 0)
        J1 = np.mean([kv(s, "current", "J1_exit") for s in secs])
        for i in range(N_QUICK):
            prof.append({"r": r, "i": i + 1, "rho1": float(rho1[i]), "rho2": float(rho2[i]), "J1": float(J1)})
    if prof:
        write_csv(DATA / "SBS_profiles.csv", "slow-bond static profiles (CP-mixed over 3 seeds), N = 100, beta = 0.275, bond 50", prof)
    return rows, prof


def n5_collapse():
    """N5: collapse of spread/N vs tau v(db)/N on [PA] SP1 (6 db), v = 3.9 db^1.13 ([AM]); letters = local
    extrema of each curve (parabola through 5 points in ln tau). Collapse measure: mean variance between
    curves on a common log grid, relative to the same for tau/N (lower = better collapse)."""
    rows = read_csv(CODE / "15) Two Species Drive Amplitude" / "data" / "SP1_summary.csv")
    dbs = sorted({r["dbeta"] for r in rows})
    v = lambda db: 3.9 * db ** 1.13
    curves = {}
    for db in dbs:
        rr = sorted([r for r in rows if r["dbeta"] == db], key=lambda r: r["tau"])
        curves[db] = (np.array([r["tau_over_N"] for r in rr]), np.array([r["spread"] / N_QUICK for r in rr]))
    out = []

    def spread_between(scale):
        xs = [np.log(c[0] * scale(db)) for db, c in curves.items()]
        lo, hi = max(x.min() for x in xs), min(x.max() for x in xs)
        g = np.linspace(lo, hi, 40)
        Y = np.array([np.interp(g, x, c[1]) for x, c in zip(xs, curves.values())])
        return float(np.mean(Y.var(0, ddof=1)))

    c_plain = spread_between(lambda db: 1.0)
    c_v = spread_between(v)
    for db, (x, y) in curves.items():
        lx = np.log(x)
        for j in range(2, len(y) - 2):
            if (y[j] > y[j - 1] and y[j] > y[j + 1]) or (y[j] < y[j - 1] and y[j] < y[j + 1]):
                c = np.polyfit(lx[j - 2:j + 3], y[j - 2:j + 3], 2)
                if c[0] != 0:
                    xe = -c[1] / (2 * c[0])
                    out.append({"dbeta": db, "kind": "max" if c[0] < 0 else "min", "tau_over_N": float(np.exp(xe)),
                                "x_v": float(np.exp(xe) * v(db)), "value": float(np.polyval(c, xe))})
    write_csv(DATA / "N5_letters.csv", f"N5 letter positions on SP1; collapse measure tau/N {c_plain:.4g}, tau v/N {c_v:.4g}", out)
    return c_plain, c_v, out


def mf_tables(workers=14):
    """MF predictions before KMC (spec §B): onset per family curve; telegraph PDMP P_f; switch time d_c."""
    from multiprocessing import Pool
    rows = []
    cases = [("os", db, 1.0, 1.0) for db in OS_DB] + [("sym", 0.1, 1.0, r) for r in (1.0,) + SB_R] + \
            [("sym", 0.1, d, 1.0) for d in DL_DELTA]
    for case, db, dl, r in cases:
        cls, on = mf_onset(case, db, dl, r, workers=workers)
        rows.append({"case": case, "dbeta": db, "delta": dl, "r": r, "mf_onset": on if on is not None else np.nan,
                     "classes": "".join("F" if cls[t] == "following" else "L" for t in taus())})
    write_csv(DATA / "MF_onsets.csv", "MF square-wave orbit class per tau of the grid (L locked, F following), IC L; "
              "onset = first L->F change refined by bisection (tol 0.01 tau/N)", rows)
    tasks = [(db, t, 400, 17 + i, N_QUICK) for db in TG_DB for i, t in enumerate(taus())]
    with Pool(workers) as pool:
        pfs = pool.map(mf_telegraph_pf, tasks)
    trow = []
    dcs = {db: mf_switch_time(db) for db in TG_DB}
    for (db, t, *_), pf in zip(tasks, pfs):
        dc = dcs[db]
        trow.append({"dbeta": db, "tau": t, "tau_over_N": t / N_QUICK, "Pf_mf": pf, "Pf_mf_err": float(np.sqrt(pf * (1 - pf) / 400)),
                     "d_c": dc, "Pf_nomemory": float(np.exp(-2 * dc / t))})
    write_csv(DATA / "MF_telegraph.csv", "MF piecewise-deterministic telegraph: Pf over 400 dwells; d_c = MF switch time from "
              "the locked state; Pf_nomemory = exp(-2 d_c / tau)", trow)
    return rows, trow


def analyse():
    out = {}
    for fam, key, keys in (("OS", "dbeta", OS_DB), ("SB", "r", SB_R), ("DL", "delta", DL_DELTA)):
        if (RAW / fam).exists():
            rows = drive_summary(fam, key, keys)
            out[fam] = onsets(rows, key) if rows else {}
    if (RAW / "TG").exists():
        out["TG"] = tg_summary()
    if (RAW / "SC").exists():
        out["SC"] = sc_summary()
    out["static"] = static_summaries()
    out["N5"] = n5_collapse()
    with open(DATA / "onsets_newideas.txt", "w", encoding="utf-8") as f:
        xb, eb = sp1_baseline()
        f.write(f"SP1 1: x_half = {xb} +- {eb} (stage 15 SP1, db 0.1, same 15 base taus)\n")
        for fam in ("OS", "SB", "DL"):
            for k, b in out.get(fam, {}).items():
                f.write(f"{fam} {k:g}: x_half = {b['x_half']} +- {b['x_half_err']}; onset x0 = {b['x0']} +- {b['x0_err']} "
                        f"(n_fit {b['n_fit']}), half-order {b['half']}, A_sat {b['A_sat']:.1f}\n")
    return out


FAMILIES = ("TG", "OS", "SB", "SBS", "DL", "DLS", "SC", "SCC")

if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 14
    DATA.mkdir(exist_ok=True)
    if cmd == "time":
        for fam in (sys.argv[2:3] or FAMILIES):
            if fam.startswith("--"):
                continue
            name, s = time_family(fam)
            print(f"{fam}: longest task {name} {s:.1f} s")
    elif cmd == "run":
        for fam in sys.argv[2].split(","):
            n, s = run_family(fam, workers)
            print(f"{fam}: {n} runs, {s:.0f} s wall")
    elif cmd == "mf":
        mf_tables(workers)
    elif cmd == "analyse":
        analyse()
    elif cmd == "all":
        mf_tables(workers)
        for fam in FAMILIES:
            n, s = run_family(fam, workers)
            print(f"{fam}: {n} runs, {s:.0f} s wall", flush=True)
        analyse()
    else:
        print(__doc__)
