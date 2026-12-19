"""protA.py - stage 15 part 2: drive protocols A (E9 other beta0, E10 sine drive + FFT, E34 dynamical phase
diagram, E41 FDT ratio). Library + command line.

Specification: DRIVEPROT_A_2SPECIES.md (quick mode: N = 100). Step 1 (v0.1): run builders for the square
wave (--drive) and any piecewise-constant schedule (--schedule, sine drive), readers/analysis of the phase table
(spread, one-lobe area, order Q, harmonics) and the mean-field prediction table. Production families are
NOT run here (STOP 2).
Imports, read-only, by relative path (no copies): 13) cround.py (run helper, readers), 9) driven.py (phase
tables, run-length rule), 5) tasep2_exact.py (lobe_areas, Floquet), 11) meanfield.py (periodic orbits).
Usage: py -3.12 protA.py mf [workers]   |   py -3.12 protA.py time
Every worker sets OMP_NUM_THREADS=1 (also MKL, OPENBLAS) before importing NumPy.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import importlib.util
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.dont_write_bytecode = True
VERSION = "0.1"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", rel))
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


cr = _load("cround_s13", "13) Two Species C Round/cround.py")
drv = _load("driven_s9", "9) Two Species Large N Driven/driven.py")
ex = cr.exact2()

N, B0, ALPHA = 100, 0.275, 1.0
N_SEEDS = 4                                           # quick mode (spec B.1); stage 9 used 2 seeds, stage 13 used 4
INITS = ("empty", "all1", "empty", "all1")
SEED_BASE = {"SP1": 1510000, "SP2": 1520000, "SP3": 1530000, "SP4": 1540000, "SP5": 1550000, "P": 1590000}
K_PHASE = 100


def tau_grid(lo, hi, n=15, N=N):
    """n log-spaced tau/N in [lo, hi] -> integer tau (multiples of 10)."""
    return sorted({int(round(x * N / 10.0)) * 10 for x in np.geomspace(lo, hi, n)})


# ------------------------------------------------------------------------------------------------ runs
def lengths(N, tau, blocks=20):
    """Stage-9 rule (driven.drive_lengths): warm >= 20 periods and >= 5e4 time units; run >= 2000 periods and
    >= 2e6 N/200 time units, a multiple of `blocks`."""
    return drv.drive_lengths(N, tau, blocks)


def args_drive(N, b0, db, tau, seed, init, warm, periods, blocks=20):
    return [N, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", b0, db, tau, "--periods", periods, "--warm-periods", warm,
            "--blocks", blocks, "--series", 0, "--init", init, "--phase-bins", K_PHASE]


def args_schedule(N, tau, pieces, seed, init, warm, periods, blocks=20):
    return [N, 1, 1, 0, 0, 1, 0, 0, seed, "--schedule", tau, drv.schedule_text(pieces), "--periods", periods,
            "--warm-periods", warm, "--blocks", blocks, "--series", 0, "--init", init, "--phase-bins", K_PHASE]


def sine_pieces(b0, amp, tau, M):
    """E10: M equal pieces per period; piece value = EXACT average of f(t) = sin(2 pi t / tau) over the piece
    (beta1 = b0 - amp f, beta2 = b0 + amp f); half-wave symmetry f(t + tau/2) = -f(t) holds for even M."""
    k = np.arange(M)
    f = (M / (2 * np.pi)) * (np.cos(2 * np.pi * k / M) - np.cos(2 * np.pi * (k + 1) / M))
    return [(tau / M, b0 - amp * fk, b0 + amp * fk) for fk in f]


def execute(runs, subdir="", workers=7):
    """runs: list of (name, args). Runs what is missing (file absent or run_args differ); returns n started."""
    todo = []
    for name, args in runs:
        path = os.path.join(DATA, subdir, name + ".csv")
        cur = False
        if os.path.exists(path):
            with open(path) as f:
                cur = any(f.readline().rstrip("\n") == cr.run_args_text(args) for _ in range(5))
        if not cur:
            todo.append((args, path))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda ap: cr.run_file(ap[0], ap[1]), todo))
    return len(todo)


# ------------------------------------------------------------------------------------------------ analysis
def read(path):
    return cr.read_output(path)


def one_run(out, Nn):
    """Per-run observables from [phase] (stroboscopic) and [phase_summary]."""
    ph = drv.phase(out)
    sm = drv.phase_summary(out, "stroboscopic")
    n1, n2 = ph["n1"], ph["n2"]
    d = n1 - n2
    A = 0.5 * (abs(sm["A1"]) + abs(sm["A2"]))
    return {"spread": sm["spread"], "spread_err": sm["spread_err"], "A": A, "A_err": 0.5 * (sm["A1_err"] + sm["A2_err"]),
            "Q": float(np.mean(np.abs(d)) / Nn), "d": d, "eps": float(d.mean()), "n1": n1, "n2": n2,
            "n1_err": ph["n1_err"], "n2_err": ph["n2_err"]}


def pool_runs(paths, Nn):
    """Mean over seeds of spread, |A| (one lobe), Q; error = larger of seed sem and block error / sqrt(seeds)."""
    rs = [one_run(read(p), Nn) for p in paths]
    out = {}
    for q in ("spread", "A", "Q"):
        v = np.array([r[q] for r in rs])
        es = v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else 0.0
        eb = np.sqrt(np.mean([r.get(q + "_err", 0.0) ** 2 for r in rs])) / math.sqrt(len(v)) if q != "Q" else 0.0
        out[q] = float(v.mean()); out[q + "_err"] = float(max(es, eb))
    out["runs"] = rs
    return out


def harmonics(d, kmax=7):
    """Amplitudes |A_k| = 2|c_k| of the 100-point periodic signal d(t_i) (k = 1..kmax), c_k = DFT / n."""
    c = np.fft.rfft(d - d.mean()) / len(d)
    return 2 * np.abs(c[1:kmax + 1])


# ------------------------------------------------------------------------------------------------ mean field
def mf_point(task):
    """Stage-11 periodic orbit for (beta0, dbeta, tau) at N, IC L (static broken state) and S (symmetric + kick);
    returns the MF class, Q/N and one-lobe area A of each; T_max reduced to max(20 tau, 2e4) (quick mode)."""
    mf = cr.mf_module()
    b0, db, tau = task
    res = {"b0": b0, "db": db, "tau": tau}
    for ic in ("L", "S"):
        x0, _ = mf.ic_state(N, b0, ic)
        orb = mf.periodic_orbit(x0, N, b0, db, tau, t_max=max(20 * tau, 2e4))
        c = mf.classify(orb, N, b0, db, tau)
        res[ic] = (orb["status"], c["class"], c["last_period_class"], c["Q"] / N, c["A"], orb["periods"])
    return res


def mf_table(tasks, workers=7):
    from multiprocessing import Pool
    with Pool(workers) as p:
        return p.map(_mf_call, tasks, chunksize=1)


def _mf_call(t):
    return mf_point(t)


E34_DB = (0.02, 0.04, 0.06, 0.08, 0.10, 0.12)
E9_B0 = (0.225, 0.25, 0.275, 0.30, 0.325, 0.35)
E34_TAUS = tau_grid(0.5, 50)
E9_TAUS = tau_grid(0.5, 60)


# ------------------------------------------------------------------------------------------------ production families (STOP 2)
def mf_classes(b0, db):
    """{tau: class} of the MF table (IC L) for one curve; '-' = not converged."""
    import csv
    path = os.path.join(DATA, "MF_prediction_table.csv")
    rows = [r for r in csv.DictReader(l for l in open(path) if not l.startswith("#"))]
    return {int(r["tau"]): (r["class"] if r["class"] in ("locked", "following") else "-")
            for r in rows if r["ic"] == "L" and abs(float(r["beta0"]) - b0) < 1e-9 and abs(float(r["dbeta"]) - db) < 1e-9}


def refine_taus(b0, db, per_gap=3):
    """Extra tau points inside every MF class change (locked <-> following, '-' counts as a change) of a curve:
    per_gap geometric points, tau a multiple of 10, not on the base grid."""
    cl = mf_classes(b0, db)
    ts = sorted(cl)
    extra = set()
    for a, b in zip(ts[:-1], ts[1:]):
        if cl[a] != cl[b]:
            for x in np.geomspace(a, b, per_gap + 2)[1:-1]:
                tt = int(round(x / 10.0)) * 10
                if a < tt < b:
                    extra.add(tt)
    return sorted(extra - set(ts))


def sp1_items():
    return [(B0, db, tau) for db in E34_DB for tau in sorted(set(E34_TAUS) | set(refine_taus(B0, db)))]


def sp2_items():
    return [(b0, 0.05, tau) for b0 in E9_B0 for tau in sorted(set(E9_TAUS) | set(refine_taus(b0, 0.05)))]


def item_runs(fam, items):
    runs = []
    for b0, db, tau in items:
        warm, per = lengths(N, tau)
        for k in range(N_SEEDS):
            seed = SEED_BASE[fam] + (int(round(b0 * 1000)) * 7 + int(round(db * 1000)) * 13 + tau) % 9000 * 10 + k
            runs.append((f"{fam}_N{N}_b0{b0:g}_db{db:g}_tau{tau}_s{k}", args_drive(N, b0, db, tau, seed, INITS[k], warm, per)))
    return runs


def family_table(fam, items):
    """Pooled spread, |A|, Q per item -> data/<fam>_summary.csv (error = larger of seed and block error)."""
    import csv
    rows = []
    for b0, db, tau in items:
        paths = [os.path.join(DATA, f"{fam}_N{N}_b0{b0:g}_db{db:g}_tau{tau}_s{k}.csv") for k in range(N_SEEDS)]
        r = pool_runs(paths, N)
        rows.append({"beta0": b0, "dbeta": db, "tau": tau, "tau_over_N": tau / N, "spread": r["spread"], "spread_err": r["spread_err"],
                     "A": r["A"], "A_err": r["A_err"], "Q": r["Q"], "Q_err": r["Q_err"],
                     "eps_rms": float(np.sqrt(np.mean([x["eps"] ** 2 for x in r["runs"]])))})
    with open(os.path.join(DATA, f"{fam}_summary.csv"), "w", newline="\n") as f:
        f.write(f"# protA.py {VERSION} {fam}: N = {N}, {N_SEEDS} seeds, stage-9 run lengths; A = one-lobe area; Q = mean |n1-n2|/N (stroboscopic)\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    return rows



# ------------------------------------------------------------------------------------------------ SP3: sine drive (E10)
SP3_AMPS = (0.05, 0.0637, 0.10)                          # sine amplitudes; 0.0637 = (4/pi) 0.05 (equal fundamental to the square wave 0.05)
SP3_TAUS = sorted(set(E34_TAUS) | {600, 800, 900, 1100, 1200, 1400, 1600})
M_SINE = 40


def sp3_items():
    """(kind, amplitude, tau): sine at 3 amplitudes plus the square wave 0.05 as the direct comparison."""
    return [(k, a, tau) for k, a in [("sin", x) for x in SP3_AMPS] + [("sq", 0.05)] for tau in SP3_TAUS]


def sp3_name(kind, a, tau, k):
    return f"SP3_N{N}_{kind}{a:g}_tau{tau}_s{k}"


def sp3_runs():
    runs = []
    for kind, a, tau in sp3_items():
        warm, per = lengths(N, tau)
        for k in range(N_SEEDS):
            seed = SEED_BASE["SP3"] + (int(round(a * 10000)) * 3 + tau + (0 if kind == "sin" else 5000)) % 9000 * 10 + k
            if kind == "sin":
                args = args_schedule(N, tau, sine_pieces(B0, a, tau, M_SINE), seed, INITS[k], warm, per)
            else:
                args = args_drive(N, B0, a, tau, seed, INITS[k], warm, per)
            runs.append((sp3_name(kind, a, tau, k), args))
    return runs


def harm_corrected(d, err, kmax=7):
    """Noise-corrected harmonic amplitudes of the 100-point signal d(t_i) with point errors err:
    A_k = sqrt(max(|2 c_k|^2 - 4 mean(err^2)/n, 0)); returns (A_k, raw |2 c_k|)."""
    n = len(d)
    c = np.fft.rfft(d - d.mean()) / n
    raw = 2 * np.abs(c[1:kmax + 1])
    noise = 4 * np.mean(err ** 2) / n
    return np.sqrt(np.maximum(raw ** 2 - noise, 0.0)), raw


def halfwave_z(d, err):
    """Half-wave symmetry: r_i = d_i + d_{i+50} - 2 mean(d) should vanish (even harmonics); returns z_i = r_i / (sqrt(2) err)."""
    h = len(d) // 2
    r = d[:h] + d[h:] - 2 * d.mean()
    return r / np.sqrt(err[:h] ** 2 + err[h:] ** 2)


def sp3_table():
    import csv
    rows = []
    for kind, a, tau in sp3_items():
        paths = [os.path.join(DATA, sp3_name(kind, a, tau, k) + ".csv") for k in range(N_SEEDS)]
        r = pool_runs(paths, N)
        H, zz = [], []
        for run in r["runs"]:
            err = np.hypot(run["n1_err"], run["n2_err"])
            H.append(harm_corrected(run["d"], err)[0]); zz.append(halfwave_z(run["d"], err))
        H = np.array(H); zz = np.concatenate(zz)
        row = {"kind": kind, "amp": a, "tau": tau, "tau_over_N": tau / N, "spread": r["spread"], "spread_err": r["spread_err"],
               "A": r["A"], "A_err": r["A_err"], "Q": r["Q"], "Q_err": r["Q_err"], "halfwave_chi2dof": float(np.mean(zz ** 2))}
        for k in range(7):
            row[f"H{k + 1}"] = float(H[:, k].mean()); row[f"H{k + 1}_err"] = float(H[:, k].std(ddof=1) / math.sqrt(len(H)))
        rows.append(row)
    with open(os.path.join(DATA, "SP3_summary.csv"), "w", newline="\n") as f:
        f.write(f"# protA.py {VERSION} SP3: N = {N}, {N_SEEDS} seeds; sin = M {M_SINE} pieces (exact piece averages), sq = square wave; H_k = noise-corrected "
                "harmonic amplitudes of d(t_i) (sites); halfwave_chi2dof = chi2/dof of d_i + d_(i+50) - 2 mean(d) (even harmonics)\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    return rows


# ------------------------------------------------------------------------------------------------ SP5: FDT ratio (E41)
SP5_TAUS = (100, 200, 300, 500, 800, 1300, 2100, 3400, 5500, 9000)
SP5_H0 = (0.01, 0.02)
SP5_SEEDS = 8
SP5_STATIC_T, SP5_STATIC_K = 5e6, 200000                  # dt = 25 time units


def sp5_runs():
    runs = []
    for k in range(SP5_SEEDS):
        runs.append((f"SP5_static_s{k}", [N, 1, 1, B0, B0, 1, 1e5, SP5_STATIC_T, SEED_BASE["SP5"] + k, "--series", SP5_STATIC_K, "--blocks", 20,
                                         "--init", INITS[k % 4]]))
    for h0 in SP5_H0:
        for tau in SP5_TAUS:
            per = max(500, int(math.ceil(1e6 / tau)))
            per = 20 * int(math.ceil(per / 20))
            for k in range(SP5_SEEDS):
                runs.append((f"SP5_h{h0:g}_tau{tau}_s{k}", args_schedule(N, tau, sine_pieces(B0, h0, tau, M_SINE),
                                                                        SEED_BASE["SP5"] + 100 + int(h0 * 1e4) + tau % 997 * 7 + k * 1000, INITS[k % 4], 40, per, 20)))
    return runs


def spectral_density(omegas, seg=2 ** 14):
    """S(omega) = int dt e^{i omega t} <dd(0) dd(t)> from the static series (Welch: Hann windows, 50 % overlap, seeds pooled);
    returns (S, error from the spread of the per-seed means). d = n1 - n2, dt = T/K."""
    dt = SP5_STATIC_T / SP5_STATIC_K
    win = np.hanning(seg); norm = dt / np.sum(win ** 2)
    tt = dt * np.arange(seg)
    E = np.exp(-1j * np.outer(omegas, tt))
    per_seed = []
    for k in range(SP5_SEEDS):
        o = read(os.path.join(DATA, f"SP5_static_s{k}.csv"))
        a = np.array([[float(x) for x in r] for r in o["series"][1]])
        d = a[:, 1] - a[:, 2]
        d = d - d.mean()
        acc = np.zeros(len(omegas)); n = 0
        for s in range(0, len(d) - seg + 1, seg // 2):
            x = d[s:s + seg] * win
            acc += np.abs(E @ x) ** 2 * norm; n += 1
        per_seed.append(acc / n)
    per_seed = np.array(per_seed)
    return per_seed.mean(0), per_seed.std(0, ddof=1) / math.sqrt(SP5_SEEDS)


def lockin(h0, tau):
    """chi(omega) = d~/h~ from the stroboscopic d(t_i) (100 points) pooled over seeds: complex first Fourier coefficient of
    d (response) divided by that of the applied h(t_i) (exact piece averages sampled at t_i); returns chi (complex per seed, mean, sem)."""
    ph_t = tau * np.arange(K_PHASE) / K_PHASE
    pcs = sine_pieces(B0, h0, tau, M_SINE)
    edges = np.arange(M_SINE + 1) * tau / M_SINE
    hval = np.array([-(pcs[min(int(t / (tau / M_SINE)), M_SINE - 1)][1] - B0) for t in ph_t])
    e = np.exp(-2j * np.pi * np.arange(K_PHASE) / K_PHASE)
    ht = (2 / K_PHASE) * np.sum(hval * e)
    chis = []
    for k in range(SP5_SEEDS):
        run = one_run(read(os.path.join(DATA, f"SP5_h{h0:g}_tau{tau}_s{k}.csv")), N)
        dt_ = (2 / K_PHASE) * np.sum(run["d"] * e)
        chis.append(dt_ / ht)
    chis = np.conj(np.array(chis))          # e^{-i omega t} convention of the projection -> standard chi = chi' + i chi'' (chi'' > 0 for a lagging response)
    return chis.mean(), np.std(chis.real, ddof=1) / math.sqrt(len(chis)), np.std(chis.imag, ddof=1) / math.sqrt(len(chis))


def sp5_table():
    import csv
    om = 2 * np.pi / np.array(SP5_TAUS, float)            # descending omega (ascending tau); stored table is sorted by omega ascending below
    S, eS = spectral_density(om)
    rows = []
    for j, tau in enumerate(SP5_TAUS):
        row = {"tau": tau, "omega": om[j], "S": S[j], "S_err": eS[j]}
        for h0 in SP5_H0:
            c, er, ei = lockin(h0, tau)
            row[f"re_chi_h{h0:g}"] = c.real; row[f"im_chi_h{h0:g}"] = c.imag; row[f"err_re_h{h0:g}"] = er; row[f"err_im_h{h0:g}"] = ei
            row[f"Teff_h{h0:g}"] = om[j] * S[j] / (2 * c.imag) if c.imag != 0 else np.nan
            row[f"Teff_err_h{h0:g}"] = abs(row[f"Teff_h{h0:g}"]) * math.hypot(eS[j] / S[j], ei / abs(c.imag)) if c.imag != 0 else np.nan
        rows.append(row)
    rows.sort(key=lambda r: r["omega"])                      # omega ascending: the LAST row is omega_hi
    with open(os.path.join(DATA, "SP5_fdt.csv"), "w", newline="\n") as f:
        f.write(f"# protA.py {VERSION} SP5: N = {N}, beta0 = {B0}, {SP5_SEEDS} seeds; S(omega) Welch (seg 2^14 samples, dt {SP5_STATIC_T / SP5_STATIC_K:g}), "
                "chi = lock-in of stroboscopic d/h (h = (beta2 - beta1)/2 sine); Teff = omega S / (2 Im chi)\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    return rows


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "mf"
    if cmd == "mf":
        w = int(sys.argv[2]) if len(sys.argv) > 2 else 7
        tasks = [(B0, db, tau) for db in E34_DB for tau in E34_TAUS] + \
                [(b0, 0.05, tau) for b0 in E9_B0 for tau in E9_TAUS]
        t0 = time.time()
        rows = mf_table(tasks, w)
        os.makedirs(DATA, exist_ok=True)
        with open(os.path.join(DATA, "MF_prediction_table.csv"), "w", newline="\n") as f:
            f.write(f"# protA.py {VERSION}: mean-field periodic orbits (stage-11 solver, RK4 dt<=0.1), N = {N}, alpha = 1; "
                    "IC L = static broken state at beta0, S = symmetric + CP-odd kick; T_max = max(20 tau, 2e4); wall "
                    f"{time.time() - t0:.0f} s\nbeta0,dbeta,tau,tau_over_N,ic,status,class,last_period_class,Q_over_N,A,periods\n")
            for r in rows:
                for ic in ("L", "S"):
                    s, c, lc, q, a, p = r[ic]
                    f.write(f"{r['b0']},{r['db']},{r['tau']},{r['tau'] / N:.3f},{ic},{s},{c},{lc},{q:.6g},{a:.6g},{p}\n")
        print("MF table:", len(rows), "points, wall", round(time.time() - t0), "s")
    elif cmd in ("sp1", "sp2"):
        fam = cmd.upper()
        items = sp1_items() if cmd == "sp1" else sp2_items()
        w = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        rs = item_runs(fam, items)
        t0 = time.time()
        n = execute(rs, "", w)
        rows = family_table(fam, items)
        print(f"{fam}: {len(items)} points, {len(rs)} runs ({n} started), wall {time.time() - t0:.0f} s")
    elif cmd in ("sp3", "sp5"):
        w = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        rs = sp3_runs() if cmd == "sp3" else sp5_runs()
        t0 = time.time()
        n = execute(rs, "", w)
        rows = sp3_table() if cmd == "sp3" else sp5_table()
        print(f"{cmd.upper()}: {len(rs)} runs ({n} started), wall {time.time() - t0:.0f} s")
    elif cmd == "time":
        # one timed task per family (spec B.1), data in data/timing/
        specs = {
            "SP1_tau5000": ("drive", 0.10, 5000),
            "SP2_tau6000": ("drive", 0.05, 6000),
            "SP3_sine_tau1000_M40": ("sine", 0.10, 1000),
            "SP5_static": ("static", 0, 0),
        }
        for k, (kind, a, tau) in specs.items():
            t0 = time.time()
            if kind == "static":
                args = [N, 1, 1, B0, B0, 1, 1e5, 5e6, SEED_BASE["P"] + 7, "--series", 20000, "--blocks", 20]
            else:
                warm, per = lengths(N, tau)
                if kind == "drive":
                    args = args_drive(N, B0 if k.startswith("SP1") else 0.30, a, tau, SEED_BASE["P"], "empty", warm, per)
                else:
                    args = args_schedule(N, tau, sine_pieces(B0, a, tau, 40), SEED_BASE["P"], "empty", warm, per)
            path = os.path.join(DATA, "timing", k + ".csv")
            cr.run_file(args, path)
            sz = os.path.getsize(path) / 1e6
            print(f"{k}: wall {time.time() - t0:.1f} s, file {sz:.1f} MB, args {' '.join(map(str, args))[:110]}")
