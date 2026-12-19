"""
fig_shock_1species.py -- runs, shock-position estimators, fits and figures of the
one-species shock stage. Specification: SHOCK_1SPECIES.md (Parts C-F, I, J).

Uses tasep1_shock.exe (build.bat in this folder), tasep1.exe ('2) One-Species BKL Monte
Carlo', its build.bat) and the run/read helpers of test_kmc_1species.py. Outputs in data/
with the same name are reused (same command and seed give the same file).
  python fig_shock_1species.py            runs (if missing), fits, all figures

Output
  data/*.csv                        program outputs, calibration tables calib_*.csv
  data/shock_fits.csv               v, D: value, bootstrap error, naive error, theory
                                    (the [fits] section of Part K, design choice: written
                                    here, by the fit script, not by the C program)
  data/fig_summary_shock.txt        numbers quoted with the figures and the caption text of
                                    the slide figures PS1-PS6 ("caption <file>: ...")
  Ref Figures/TS1-TS3 *_ours.png    thesis Figs. 4.3-4.5 reproduced (*_check.png next to
                                    the reference image when it is present)
  figures/PS1-PS7 *.png             presentation figures, PNG at 300 dpi (PS1, PS2: slide
                                    version E3 only, *_report.png with E2; PS7: E3 summary,
                                    PS7_*_report_full.png with all ensembles, E3 and E2)
                                    PS1-PS6 (slide versions) use the common slide style
                                    fkv.PRES_RC: no title, inward ticks with minor ticks,
                                    one set of font sizes, short frameless legend (8 pt), no
                                    numbers in the plot area (they go to the captions)

Design choices (not from the article or the thesis), as agreed:
  - E1 calibration: steady state at alpha = beta (8 seeds) for S-a and the thesis point
    N = 50; in-ensemble (conditioned profiles over the fit window, 8 groups of runs) for
    S-b, S-c, S-d, and at S-a as a cross-check. Midpoint of rho_n(i) between its own
    plateaus: plateau = mean of rho_n over sites [2, x0 - d] and [x0 + d, N - 1],
    d = max(5, 0.1 N), x0 = E2 guess, then solved once more with x0 = the crossing; the
    crossing nearest x0 by linear interpolation. Central value from the pooled profile,
    error = spread of the 8 seeds (groups) / sqrt(8). n missing in the table: linear
    interpolation in n (outside the table: straight line through its 10 outermost entries),
    counted and reported.
  - t_min measured: first grid time from which on the ensemble mean profile (moving average
    over 5 sites) stays inside [alpha - 0.05, 1 - beta + 0.05], i.e. the empty and the
    jammed region of the initial wall have disappeared.
  - Fit window: t_min <= t_k <= t_end, t_end = last grid time before which <x_s> (E2) stays
    in [0.15 N, 0.85 N] and fewer than 1 % of the runs are outside [0.1 N, 0.9 N].
  - E3 (least-squares step, computed by tasep1_shock) is the real test of v = beta - alpha;
    the report versions of PS1 and PS2 show E3 and E2, the slide versions E3 only (PS2
    slide: S-b at N = 400 from all 14 seed sets pooled, M = 5600).
  - E1 (calibrated) is applied here, to n(t_k) of every run (xs_converter); tasep1_shock
    has no E1 columns (removed in its version 1.2: no test read them).
    S-b, S-c, S-d: N = 400, Bernoulli start (bernoulli_plan); their t_min: t_min_bernoulli.
    S-b also at N = 800 with the same start rule (finite-size check of D, not in PS1/PS2).
    Domain-wall theory (DWT) is an approximate theory: v, D are compared with it, not
    tuned to it. The N = 200 sharp-start runs there are kept only for the
    in-ensemble E1 negative result (regression dilution).
  - Fits: weighted straight lines; weights from the per-point errors (mean: s^2/M;
    variance: from the 4th sample moment), kept fixed in the bootstrap (B = 200 resamples
    of the runs, numpy default_rng(371)).
"""

import contextlib
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KMC_DIR = os.path.join(HERE, "..", "2) One-Species BKL Monte Carlo")
sys.path.insert(0, KMC_DIR)
import test_kmc_1species as tk  # noqa: E402
import fig_validation_kmc_1species as fkv  # noqa: E402  (sci_ticks, save, Agg backend)
import matplotlib.pyplot as plt  # noqa: E402

EX = tk.EX
EXE_SHOCK = os.path.join(HERE, "tasep1_shock.exe")
EXE_KMC = tk.EXE
DATA = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
REF_DIR = os.path.join(HERE, "Ref Figures")

N_OBS, M_RUNS, B_BOOT, BOOT_SEED = 40, 400, 200, 371
N_GROUPS = 8
TOL_PLATEAU, SMOOTH_W = 0.05, 5          # t_min criterion (design choice)
POINTS = {"S-a": (0.1, 0.1), "S-b": (0.1, 0.2), "S-c": (0.1, 0.3), "S-d": (0.3, 0.1)}
COLORS = {"S-a": "C0", "S-b": "C1", "S-c": "C2", "S-d": "C3"}
# thesis point (TS1-TS3, S3, PS3-PS5) and the steady-state calibration point
TS_N, CAL_A, CAL_B = 50, 0.1, 0.1


def bernoulli_plan(p, N):
    """Drifting points, Bernoulli start (design choice, 2026-11-28): the longest T (multiple
    of 10) with |v| T/2 + 3 sqrt(2 D T) < 0.4 N, and the wall started at x0 = N/2 - v T/2,
    so that the mean wall moves from N/2 - vT/2 to N/2 + vT/2 and stays 0.1 N from both
    ends at 3 sigma."""
    v, D, _, _ = theory(*POINTS[p])
    T = 10.0
    while abs(v) * (T + 10) / 2 + 3 * math.sqrt(2 * D * (T + 10)) < 0.4 * N:
        T += 10
    return T, int(round(N / 2 - v * T / 2))


# ensembles: (point, N, T, seed0, x0 of the Bernoulli start or None = sharp wall, role)
# role "main": the v, D results; "e1neg": the first N = 200 sharp-wall runs at the drifting
# points (T from |v| T + 3 sqrt(2 D T) < 0.4 N), kept for the in-ensemble E1 negative result
ENSEMBLES = [("S-a", 100, 600.0, 100000, None, "main"),
             ("S-a", 200, 2400.0, 200000, None, "main"),
             ("S-a", 400, 9600.0, 300000, None, "main"),
             ("S-b", 200, 400.0, 400000, None, "e1neg"),
             ("S-c", 200, 230.0, 500000, None, "e1neg"),
             ("S-d", 200, 230.0, 600000, None, "e1neg"),
             # role "q5" (question 5, test S6): S-a at N = 50 for the in-ensemble calibration
             # slope at the thesis size; T = 0.06 N^2 as the S-a "main" runs
             ("S-a", 50, 150.0, 50000, None, "q5")]
# steady-state calibration at alpha = CAL_A, beta = CAL_B: N -> (t_warm, T, first seed)
CALIB_STEADY = {50: (1e5, 1e7, 9300), 100: (1e5, 1e7, 9310), 200: (4e5, 2e7, 9320),
                400: (1.6e6, 4e7, 9330)}
SUMMARY = []


def note(line):
    print(line)
    SUMMARY.append(line)


# ---- theory (Part B) ----------------------------------------------------------------------

def theory(a, b):
    """v, D of domain-wall theory, plateaus rho_L, rho_R."""
    return b - a, (a * (1 - a) + b * (1 - b)) / (2 * (1 - a - b)), a, 1 - b


ENSEMBLES += [(p, 400, *bernoulli_plan(p, 400)[:1], s0, bernoulli_plan(p, 400)[1], "main")
              for p, s0 in (("S-b", 700000), ("S-c", 800000), ("S-d", 900000))]
# S-b at N = 800, same Bernoulli start rule: finite-size check of D (round 3, 2026-11-28)
ENSEMBLES += [("S-b", 800, bernoulli_plan("S-b", 800)[0], 1000000,
               bernoulli_plan("S-b", 800)[1], "main")]
# S-b repeats with new seeds (role "rep", round 4): pooled with the "main" seeds of the same N
# to decide whether the D excess at S-b is a fluctuation (decision rule fixed beforehand)
ENSEMBLES += [("S-b", N, *bernoulli_plan("S-b", N)[:1], s0, bernoulli_plan("S-b", N)[1], "rep")
              for N, s0 in ((400, 1100000), (800, 1200000))]
# S-b validation sets (role "val", round 5): 12 more seed sets per N, pass 1 only, E2 and E3
# only; with the "main" and "rep" sets, 14 independent sets per N to check the bootstrap
# error of the curvature term c and to pool c (test S9)
ENSEMBLES += [("S-b", N, *bernoulli_plan("S-b", N)[:1], s0 + 1000 * k,
               bernoulli_plan("S-b", N)[1], "val")
              for N, s0 in ((400, 2000000), (800, 3000000)) for k in range(1, 13)]


def t_min_estimate(N, a, b):
    """Arrival of the slower plateau front at the wall: N / (2 (1 - max(alpha, beta)))."""
    return N / (2 * (1 - max(a, b)))


# ---- runs ------------------------------------------------------------------------------------

class Job:
    def __init__(self, name, exe, args):
        self.name, self.exe, self.args = name, exe, [str(x) for x in args]
        self.path = os.path.join(DATA, name + ".csv")


def run_jobs(jobs, reuse=True):
    os.makedirs(DATA, exist_ok=True)
    todo = [j for j in jobs if not (reuse and os.path.exists(j.path))]

    def one(j):
        subprocess.run([j.exe] + j.args + ["--out", j.path], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    with ThreadPoolExecutor(max_workers=max(1, (os.cpu_count() or 2))) as pool:
        list(pool.map(one, todo))
    return {j.name: tk.read_output(j.path) for j in jobs}


def ens_name(p, N, cw=False, s0=None, role="main"):
    """Ensemble name; repeats (role "rep") carry their first seed."""
    return (f"E_{p.replace('-', '')}_N{N}" + (f"_s{s0}" if role in ("rep", "val") else "")
            + ("_cw" if cw else ""))


def ensemble_jobs(window=None):
    """Pass 1: plain ensembles. Pass 2 (window = {name: (t_lo, t_hi)}): the same seeds with
    --cond-window over the fit window; trajectories are identical (checked in S1)."""
    jobs = []
    for p, N, T, s0, x0, role in ENSEMBLES:
        a, b = POINTS[p]
        init = ["wall"] if x0 is None else ["bernoulli", x0]
        args = [N, repr(a), repr(b), repr(T), N_OBS, M_RUNS, s0, "--init", *init,
                "--dump-traj", 0]
        if window is None:
            jobs.append(Job(ens_name(p, N, False, s0, role), EXE_SHOCK, args))
        elif role != "val":                       # validation sets: pass 1 only
            lo, hi = window[ens_name(p, N, False, s0, role)]
            extra = ["--cond-window", repr(float(lo)), repr(float(hi))]
            jobs.append(Job(ens_name(p, N, True, s0, role), EXE_SHOCK, args + extra))
    return jobs


def calib_jobs():
    return [Job(f"C_N{N}_s{k}", EXE_KMC, [N, repr(CAL_A), repr(CAL_B), repr(tw), repr(T), s + k,
                                          "--cond", "--series", 0])
            for N, (tw, T, s) in CALIB_STEADY.items() for k in range(N_GROUPS)]


def steady_jobs():
    """S2 (N = 10, alpha = beta = 0.2), S3/TS3 (thesis point): --steady with P(n) blocks."""
    pb = ["--series", 0, "--profile-blocks", tk.M_MICRO]
    return [Job("S2_N10", EXE_SHOCK, ["--steady", tk.M_MICRO, 10, "0.2", "0.2", "1e4", "1e6",
                                      9100] + pb),
            Job(f"S3_N{TS_N}", EXE_SHOCK, ["--steady", tk.M_MICRO, TS_N, repr(CAL_A),
                                          repr(CAL_B), "1e5", "1e7",
                                      9200] + pb)]


def s4_job(T):
    return Job(f"S4_N100_T{T:.0e}", EXE_KMC, [100, "0.1", "0.1", "1e5", repr(T), 9400,
                                              "--series", 0, "--profile-blocks", tk.M_MICRO])


# ---- reading ---------------------------------------------------------------------------------

def table(out, sec):
    return tk.table(out, sec)


def runs_table(out):
    """n(t_k) of every run: (t, n) with n of shape (runs, n_obs + 1)."""
    g = table(out, "grid")
    return g[:, 1], table(out, "runs")[:, 1:]


def runs_e3(out):
    """E3 x_s(t_k) of every run (least-squares step, computed by tasep1_shock)."""
    return table(out, "runs_E3")[:, 1:]


def cond_profiles_steady(out):
    """{n: (time, rho_n(i))} of a tasep1 --cond output (time from P(n) T)."""
    c = table(out, "cond")
    T = float(out["header"]["T"])
    P = {int(r[0]): r[1] for r in table(out, "P_n")}
    prof = {}
    for n in np.unique(c[:, 0]).astype(int):
        prof[n] = (P[n] * T, c[c[:, 0] == n, 2])
    return prof


def cond_profiles_groups(out):
    """[{n: (time, rho_n(i))} for each group] of a tasep1_shock --cond-window output."""
    c = table(out, "cond_groups")
    groups = [dict() for _ in range(N_GROUPS)]
    for r in c:
        groups[int(r[0])][int(r[1])] = (r[2], r[3:])
    return groups


# ---- E1 calibration --------------------------------------------------------------------------

def midpoint(rho, n, N, rL_th, rR_th):
    """x_s(n): midpoint crossing of rho_n(i) between its own plateaus (see docstring)."""
    d = max(5.0, 0.1 * N)
    x0 = (rR_th * N - n) / (rR_th - rL_th)
    i = np.arange(1, N + 1)
    x = np.nan
    for _ in range(2):
        left = rho[(i >= 2) & (i <= x0 - d)]
        right = rho[(i >= x0 + d) & (i <= N - 1)]
        rL = left.mean() if left.size >= 3 else rL_th
        rR = right.mean() if right.size >= 3 else rR_th
        mid = 0.5 * (rL + rR)
        s = rho - mid
        k = np.nonzero((s[:-1] < 0) & (s[1:] >= 0))[0]       # upward crossings i -> i+1
        if k.size == 0:
            return np.nan
        xs = i[k] + (mid - rho[k]) / (rho[k + 1] - rho[k])
        x = xs[np.argmin(np.abs(xs - x0))]
        x0 = x
    return x


def calib_table(profile_sets, N, rL_th, rR_th, min_time=0.0):
    """Calibration from G profile sets (seeds or groups of runs): pooled midpoint and the
    seed spread. Only n present (time > min_time) and solvable in every set."""
    ns = sorted(set.intersection(*[set(k for k, v in s.items() if v[0] > min_time)
                                   for s in profile_sets]))
    rows = []
    for n in ns:
        per = [midpoint(s[n][1], n, N, rL_th, rR_th) for s in profile_sets]
        if not np.all(np.isfinite(per)):
            continue
        w = np.array([s[n][0] for s in profile_sets])
        pooled = sum(wi * s[n][1] for wi, s in zip(w, profile_sets)) / w.sum()
        x = midpoint(pooled, n, N, rL_th, rR_th)
        if np.isfinite(x):
            rows.append((n, x, np.std(per, ddof=1) / math.sqrt(len(per)), per))
    return rows


def write_calib(path, rows, info):
    with open(path, "w", newline="\n") as f:
        f.write(f"# calibration table n -> x_s (estimator E1), {info}\n")
        f.write("# error = std over the 8 seeds (groups) / sqrt(8)\nn,x_s,error\n")
        for n, x, e, _ in rows:
            f.write(f"{n},{float(x)!r},{float(e)!r}\n")


def calib_slope(rows, N):
    """dn/dx_s from a straight line n(x_s) over 0.2 N <= x_s <= 0.8 N; error from the
    per-seed tables."""
    n = np.array([r[0] for r in rows], float)
    x = np.array([r[1] for r in rows])
    per = np.array([r[3] for r in rows])
    sel = (x >= 0.2 * N) & (x <= 0.8 * N)
    slope = np.polyfit(x[sel], n[sel], 1)[0]
    seeds = [np.polyfit(per[sel, g], n[sel], 1)[0] for g in range(per.shape[1])]
    return slope, np.std(seeds, ddof=1) / math.sqrt(len(seeds)), seeds


def xs_converter(rows):
    """Function n -> x_s(n): table, linear interpolation inside, outside a straight line
    through the 10 outermost entries. Returns (f, set of tabulated n)."""
    n = np.array([r[0] for r in rows], float)
    x = np.array([r[1] for r in rows])
    lo, hi = np.polyfit(n[:10], x[:10], 1), np.polyfit(n[-10:], x[-10:], 1)

    def f(m):
        m = np.asarray(m, float)
        y = np.interp(m, n, x)
        y = np.where(m < n[0], np.polyval(lo, m), y)
        return np.where(m > n[-1], np.polyval(hi, m), y)
    return f, set(n.astype(int))


def seed_converters(rows):
    """One converter per seed (group) table: for the systematic error of E1."""
    G = len(rows[0][3])
    return [xs_converter([(r[0], r[3][g], 0.0, r[3]) for r in rows])[0] for g in range(G)]


# ---- t_min, window, fits ---------------------------------------------------------------------

def measured_t_min(out, a, b):
    pt = table(out, "profile_t")
    t, rho = pt[:, 1], pt[:, 2:]
    ker = np.ones(SMOOTH_W) / SMOOTH_W
    sm = np.array([np.convolve(r, ker, mode="valid") for r in rho])
    ok = (sm.max(1) <= 1 - b + TOL_PLATEAU) & (sm.min(1) >= a - TOL_PLATEAU)
    bad = np.nonzero(~ok)[0]
    k = 0 if bad.size == 0 else bad[-1] + 1
    return (t[k] if k < t.size else np.nan), k


def t_min_bernoulli(out, N, a, b):
    """Measured t_min for the Bernoulli start (design choice): the plateaus exist from t = 0,
    only the wall shape relaxes. First grid time k0 from which on the E3 fits of v and D over
    [t_k0, t_end] agree within 2 sigma (paired bootstrap) with the fits over the second half
    [t_end/2, t_end] of the window."""
    t = runs_table(out)[0]
    x = runs_e3(out)
    k1 = window(out, N, a, b, 0)[1]
    late = (t >= t[k1] / 2) & (np.arange(t.size) <= k1)
    k_late = int(np.argmax(late))
    bl, idx = bootstrap(x, t, late)
    Fl = fit_vD(x, t, late)
    for k0 in range(0, k_late):
        sel = (np.arange(t.size) >= k0) & (np.arange(t.size) <= k1)
        F = fit_vD(x, t, sel)
        b, _ = bootstrap(x, t, sel, idx_all=idx)
        d = b - bl
        if abs(F["v"] - Fl["v"]) < 2 * d[:, 0].std(ddof=1) and \
                abs(F["D"] - Fl["D"]) < 2 * d[:, 1].std(ddof=1):
            return t[k0], k0
    return t[k_late], k_late


def window(out, N, a, b, k_min, inner=(0.15, 0.85), outer=(0.1, 0.9), frac=0.01):
    t, n = runs_table(out)
    x = e2(n, N, a, b)
    m = x.mean(0)
    out_frac = np.mean((x < outer[0] * N) | (x > outer[1] * N), axis=0)
    good = (m >= inner[0] * N) & (m <= inner[1] * N) & (out_frac < frac)
    k = k_min
    while k + 1 < t.size and good[k + 1]:
        k += 1
    if not good[k_min]:
        return k_min, k_min - 1
    return k_min, k


def e2(n, N, a, b):
    return ((1 - b) * N - n) / (1 - a - b)


def point_errors(x):
    """Per-time mean and variance of x (runs x times), and their naive standard errors."""
    M = x.shape[0]
    m = x.mean(0)
    v = x.var(0, ddof=1)
    m4 = np.mean((x - m) ** 4, axis=0)
    var_v = np.maximum((m4 - v ** 2 * (M - 3) / (M - 1)) / M, 1e-300)
    return m, v, np.sqrt(v / M), np.sqrt(var_v)


def wls(t, y, s):
    """Weighted straight line y = c0 + c1 t: (c0, c1, err c1)."""
    w = 1 / s ** 2
    A = np.vstack([np.ones_like(t), t]).T
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    c = C @ (A.T @ (w * y))
    return c[0], c[1], math.sqrt(C[1, 1])


def fit_vD(x, t, sel, idx=None):
    """v and D (slope of mean, half slope of variance) on the grid points sel; idx = run
    indices of a bootstrap resample (weights always from the full sample)."""
    m, v, sm, sv = point_errors(x)
    if idx is not None:
        xb = x[idx]
        m, v = xb.mean(0), xb.var(0, ddof=1)
    c0m, vel, ev = wls(t[sel], m[sel], sm[sel])
    c0v, s2, es = wls(t[sel], v[sel], sv[sel])
    return {"v": vel, "v_naive": ev, "D": s2 / 2, "D_naive": es / 2, "c0m": c0m, "c0v": c0v}


def bootstrap(x, t, sel, rng_seed=BOOT_SEED, idx_all=None):
    rng = np.random.default_rng(rng_seed)
    M = x.shape[0]
    idx_all = rng.integers(0, M, size=(B_BOOT, M)) if idx_all is None else idx_all
    res = [fit_vD(x, t, sel, idx) for idx in idx_all]
    return np.array([[r["v"], r["D"]] for r in res]), idx_all


def analyse_ensemble(out, N, a, b, conv=None, k_window=None, runs=None, step=1, e3=False):
    """Fits of one ensemble with estimator E2 (conv None), E1 (conv = n -> x_s) or E3."""
    t, n = runs_table(out)
    if e3:
        n = runs_e3(out)
    if runs is not None:
        n = n[:runs]
    x = n if e3 else (e2(n, N, a, b) if conv is None else conv(n))
    k0, k1 = k_window
    sel = np.zeros(t.size, bool)
    sel[k0:k1 + 1] = True
    if step > 1:
        sel &= (np.arange(t.size) - k0) % step == 0
    f = fit_vD(x, t, sel)
    boot, idx = bootstrap(x, t, sel)
    f.update(v_boot=boot[:, 0].std(ddof=1), D_boot=boot[:, 1].std(ddof=1), boot=boot, t=t,
             x=x, sel=sel, idx=idx)
    return f


def pool_sets(R, p, N, est, roles=("main", "rep", "val")):
    """All seed sets of point p at size N with the given roles pooled into one ensemble
    (runs stacked), fitted over the whole grid 0..T (common window: the t_min rule of a few
    single sets moves their own start by chance). Fit dict like analyse_ensemble, bootstrap
    over the pooled runs (default_rng(BOOT_SEED))."""
    Es = [E for E in R["ens"].values() if E["p"] == p and E["N"] == N and E["role"] in roles]
    x, t = np.vstack([E[est]["x"] for E in Es]), Es[0][est]["t"]
    sel = np.ones(t.size, bool)
    F = fit_vD(x, t, sel)
    boot, idx = bootstrap(x, t, sel)
    F.update(v_boot=boot[:, 0].std(ddof=1), D_boot=boot[:, 1].std(ddof=1), boot=boot, t=t,
             x=x, sel=sel, idx=idx, M=x.shape[0], K=len(Es), s0=[E["s0"] for E in Es])
    return F


# ---- the full analysis -----------------------------------------------------------------------

def analyse(reuse=True):
    """Runs everything (if missing) and returns a dict with all numbers for tests/figures."""
    R = {}
    # 1. steady-state calibration at alpha = CAL_A, beta = CAL_B
    cout = run_jobs(calib_jobs(), reuse)
    R["calib_steady"] = {}
    for N in CALIB_STEADY:
        sets = [cond_profiles_steady(cout[f"C_N{N}_s{k}"]) for k in range(N_GROUPS)]
        rows = calib_table(sets, N, CAL_A, 1 - CAL_B)
        write_calib(os.path.join(DATA, f"calib_steady_N{N}.csv"), rows,
                    f"steady state, N = {N}, alpha = {CAL_A:g}, beta = {CAL_B:g}, 8 seeds "
                    f"{CALIB_STEADY[N][2]}..{CALIB_STEADY[N][2] + 7}")
        R["calib_steady"][N] = {"rows": rows, "sets": sets, "slope": calib_slope(rows, N)}
    # 2. ensembles, pass 1: t_min and window
    e1 = run_jobs(ensemble_jobs(), reuse)
    R["ens"] = {}
    win = {}
    for p, N, T, s0, x0, role in ENSEMBLES:
        a, b = POINTS[p]
        name = ens_name(p, N, False, s0, role)
        if x0 is None:
            tmin, kmin = measured_t_min(e1[name], a, b)
        else:
            tmin, kmin = t_min_bernoulli(e1[name], N, a, b)
        k0, k1 = window(e1[name], N, a, b, kmin)
        t = runs_table(e1[name])[0]
        win[name] = (t[k0], t[k1])
        R["ens"][name] = {"p": p, "N": N, "T": T, "a": a, "b": b, "t_min": tmin, "x0": x0,
                          "role": role, "s0": s0, "x_ref": N / 2 if x0 is None else x0,
                          "t_min_est": t_min_estimate(N, a, b), "k": (k0, k1),
                          "pass1": e1[name]}
    # 3. pass 2: same seeds, conditioned profiles over the fit window
    e2out = run_jobs(ensemble_jobs(win), reuse)
    for p, N, T, s0, x0, role in ENSEMBLES:
        a, b = POINTS[p]
        name = ens_name(p, N, False, s0, role)
        E = R["ens"][name]
        if role == "val":                         # pass 1 only: E2, E3
            E["out"], E["same_traj"] = E["pass1"], None
            E["E2"] = analyse_ensemble(E["out"], N, a, b, None, E["k"])
            E["E3"] = analyse_ensemble(E["out"], N, a, b, None, E["k"], e3=True)
            continue
        o = e2out[ens_name(p, N, True, s0, role)]
        E["out"] = o
        E["same_traj"] = np.array_equal(table(o, "runs"), table(E["pass1"], "runs"))
        groups = cond_profiles_groups(o)
        rows = calib_table(groups, N, a, 1 - b)
        write_calib(os.path.join(DATA, f"calib_ens_{name[2:]}.csv"), rows,
                    f"in-ensemble, {name}, window t = {win[name][0]:g}..{win[name][1]:g}, "
                    "8 groups of runs (r mod 8)")
        E["calib_ens"] = {"rows": rows, "slope": calib_slope(rows, N)}
        use = R["calib_steady"][N]["rows"] if p == "S-a" else rows
        conv, tab = xs_converter(use)
        t, n = runs_table(o)
        k0, k1 = E["k"]
        nwin = n[:, k0:k1 + 1]
        E["e1_untabulated"] = int(np.sum(~np.isin(nwin, list(tab))))
        E["e1_points"] = nwin.size
        E["E2"] = analyse_ensemble(o, N, a, b, None, E["k"])
        E["E3"] = analyse_ensemble(o, N, a, b, None, E["k"], e3=True)
        E["E1"] = analyse_ensemble(o, N, a, b, conv, E["k"])
        E["E1_seeds"] = [analyse_ensemble(o, N, a, b, c, E["k"])
                         for c in seed_converters(use)]
        E["E1_sys"] = {q: float(np.std([f[q] for f in E["E1_seeds"]], ddof=1))
                       for q in ("v", "D")}
        if p == "S-a":                                    # cross-check: in-ensemble table
            E["E1_ens"] = analyse_ensemble(o, N, a, b, xs_converter(rows)[0], E["k"])
    # 4. thesis point N = 50 steady (S3, TS1-TS3) and S2
    R["steady"] = run_jobs(steady_jobs(), reuse)
    return R


# ---- output: fits table ----------------------------------------------------------------------

def write_fits(R):
    path = os.path.join(DATA, "shock_fits.csv")
    with open(path, "w", newline="\n") as f:
        f.write("# [fits] v and D from weighted straight-line fits over the window; "
                "err_bootstrap: B = 200 resamples of the runs; err_naive: least-squares "
                "error; err_calib (E1 only): spread of the 8 per-seed calibration tables\n")
        f.write("ensemble,estimator,quantity,value,err_bootstrap,err_naive,err_calib,"
                "theory_value,t_window_lo,t_window_hi\n")
        for name, E in R["ens"].items():
            v_th, D_th, _, _ = theory(E["a"], E["b"])
            t = E["E2"]["t"]
            lo, hi = t[E["k"][0]], t[E["k"][1]]
            for est in [e for e in ("E2", "E3", "E1") if e in E]:
                F = E[est]
                for q, th in (("v", v_th), ("D", D_th)):
                    cal = E["E1_sys"][q] if est == "E1" else float("nan")
                    vals = (F[q], F[q + "_boot"], F[q + "_naive"], cal, th, lo, hi)
                    f.write(f"{name},{est},{q}," + ",".join(repr(float(x)) for x in vals)
                            + "\n")
    print(f"wrote {path}")


# ---- figures ---------------------------------------------------------------------------------

def fmt(x, e):
    """x +/- e with 2 significant digits of the error."""
    if not np.isfinite(e) or e <= 0:
        return f"{x:.4g}"
    d = max(0, 1 - int(math.floor(math.log10(e))))
    return f"{x:.{d}f} \\pm {e:.{d}f}"


def steady_cond_pooled(R, N):
    sets = R["calib_steady"][N]["sets"]
    out = {}
    for n in set.intersection(*[set(s) for s in sets]):
        w = np.array([s[n][0] for s in sets])
        out[n] = (w.sum(), sum(wi * s[n][1] for wi, s in zip(w, sets)) / w.sum())
    return out


def P_n_steady(R):
    o = R["steady"][f"S3_N{TS_N}"]
    return table(o, "P_n")


def ab_label(a, b):
    """alpha, beta for a title ("alpha = beta = 0.1" when equal)."""
    return rf"$\alpha=\beta={a:g}$" if a == b else rf"$\alpha={a:g}$, $\beta={b:g}$"


def pres(ps):
    """Common slide style for the slide figures, the default style for the TS checks."""
    return plt.rc_context(fkv.PRES_RC) if ps else contextlib.nullcontext()


def caption(file, text):
    note(f"caption {file}: {text}")


def figure_TS1_PS3(R, ps=False):
    N, a, b = TS_N, CAL_A, CAL_B
    prof = steady_cond_pooled(R, N)
    rows = {r[0]: r[1] for r in R["calib_steady"][N]["rows"]}
    i = np.arange(1, N + 1)
    name = f"PS3_shock_profiles_fixed_n_N{N}.png"
    ns = list(range(round(0.2 * N), round(0.8 * N) + 1, round(0.1 * N)))   # thesis: 10..40
    with pres(ps):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        cmap = plt.get_cmap("viridis")
        for j, n in enumerate(ns):
            col = cmap(j / (len(ns) - 1))
            ax.plot(i, prof[n][1], "-" if ps else "-o", color=col, lw=1.1, ms=2.5,
                    label=f"$n={n}$")
            if ps and n in rows:
                ax.plot(rows[n], 0.5 * (a + 1 - b), "o", mfc="white", mec=col, ms=5, mew=1.2,
                        zorder=5)
        if ps:
            ax.set(xlim=(1, N), ylim=(0, 1), xlabel="site $i$", ylabel=r"$\rho_n(i)$")
            ax.plot([], [], "o", mfc="white", mec="k", ms=5, label="midpoint (E1)")
            ax.legend(loc="upper left", ncol=2)
            fkv.save(fig, os.path.join(FIG_DIR, name))
        else:
            ax.set(xlim=(1, N), ylim=(0, 1), xlabel="$i$", ylabel=r"$\rho_n(i)$",
                   title=rf"Shock profiles at fixed $n$, $N={N}$, {ab_label(a, b)}")
            ax.legend(fontsize=7, loc="upper left", ncol=2)
            fkv.save(fig, os.path.join(REF_DIR, "Yesil_thesis_fig4_3_ours.png"))
    if ps:
        caption(name, f"steady-state density profiles at fixed particle number n (lines; "
                f"n = {ns[0]}..{ns[-1]} in steps of {ns[1] - ns[0]}), N = {N}, alpha = {a:g}, "
                f"beta = {b:g} (8 seeds pooled); open dots: shock midpoint of estimator E1 "
                f"(crossing of rho = (alpha + 1 - beta)/2 = {0.5 * (a + 1 - b):g})")


def figure_TS2_PS4(R, ps=False):
    N, a, b = TS_N, CAL_A, CAL_B
    drho = 1 - a - b
    rows = R["calib_steady"][N]["rows"]
    n = np.array([r[0] for r in rows])
    x = np.array([r[1] for r in rows])
    e = np.array([r[2] for r in rows])
    slope, eslope, _ = R["calib_steady"][N]["slope"]
    name = f"PS4_n_vs_xs_N{N}.png"
    with pres(ps):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        if ps:
            ax.fill_betweenx(n, x - e, x + e, color="C0", alpha=fkv.BAND_ALPHA, lw=0)
            ax.plot(x, n, "o", color="C0", ms=3, label="KMC (E1)")
            xc = np.linspace(0, N, 50)
            sel = (x >= 0.2 * N) & (x <= 0.8 * N)
            c = np.polyfit(x[sel], n[sel], 1)
            ax.plot(xc, np.polyval(c, xc), "k-", lw=1.1, label="fit")
            x_mid = 0.5 * N
            n_mid = np.polyval(c, x_mid)
            ax.plot(xc, n_mid - drho * (xc - x_mid), "--", color="0.5", lw=1.1,
                    label=r"slope $-\Delta\rho$ (E2)")
            ax.legend(loc="upper right")
            ax.set(xlim=(0, N), ylim=(0, N), xlabel="shock position $x_s$ (sites)",
                   ylabel="particle number $n$")
            fkv.save(fig, os.path.join(FIG_DIR, name))
        else:
            ax.errorbar(x, n, xerr=e, fmt="o", ms=3, capsize=1.5)
            ax.set(xlim=(0, N), ylim=(0, N), xlabel="shock position $x_s$", ylabel="$n$",
                   title=rf"Particle number vs shock position, $N={N}$, {ab_label(a, b)}")
            fkv.save(fig, os.path.join(REF_DIR, "Yesil_thesis_fig4_4_ours.png"))
    if ps:
        caption(name, f"particle number n vs shock midpoint x_s of estimator E1 (dots, shaded: "
                f"+/- 1 sigma of x_s from the spread of the 8 seeds), steady state, N = {N}, "
                f"alpha = {a:g}, beta = {b:g}; solid line: straight-line fit over "
                f"0.2 N <= x_s <= 0.8 N, dn/dx_s = {slope:.4f} +/- {eslope:.4f} (error from 8 seeds); dashed: the "
                f"slope -Delta rho = {-drho:g} assumed by estimator E2 (approximate theory)")


def figure_TS3_PS5(R, ps=False):
    N, a, b = TS_N, CAL_A, CAL_B
    P = P_n_steady(R)
    plateau = 1 / (N * (1 - a - b))              # 1/[N(1 - 2 alpha)] at alpha = beta
    name = f"PS5_P_n_N{N}.png"
    with pres(ps):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        if ps:
            ax.axhline(plateau, color="0.4", ls="--", lw=1.0, label="flat plateau")
            ax.fill_between(P[:, 0], P[:, 1] - P[:, 2], P[:, 1] + P[:, 2], color="C0",
                            alpha=fkv.BAND_ALPHA, lw=0)
            ax.plot(P[:, 0], P[:, 1], "o", color="C0", ms=3, label="KMC")
            ax.legend(loc="lower center")
            ax.set(xlim=(0, N), ylim=(0, 1.4 * plateau), xlabel="particle number $n$",
                   ylabel="$P(n)$")
            fkv.save(fig, os.path.join(FIG_DIR, name))
        else:
            ax.errorbar(P[:, 0], P[:, 1], yerr=P[:, 2], fmt="o-", ms=3, capsize=1.5)
            ax.set(xlim=(0, N), ylim=(0, 1.4 * plateau), xlabel="$n$", ylabel="$P(n)$",
                   title=rf"Particle-number distribution, $N={N}$, {ab_label(a, b)}")
            fkv.save(fig, os.path.join(REF_DIR, "Yesil_thesis_fig4_5_ours.png"))
    if ps:
        caption(name, f"steady-state particle-number distribution P(n) (dots, shaded: +/- 1 "
                f"sigma), N = {N}, alpha = beta = {a:g}; dashed: flat plateau "
                f"1/[N(1 - alpha - beta)] = {plateau:.4g} of a uniformly distributed shock "
                "position (approximate theory)")


def check_figures():
    for k in (3, 4, 5):
        ref = os.path.join(REF_DIR, f"Yesil_thesis_fig4_{k}.png")
        ours = os.path.join(REF_DIR, f"Yesil_thesis_fig4_{k}_ours.png")
        if os.path.exists(ref):
            fkv.side_by_side(ref, ours, os.path.join(REF_DIR, f"Yesil_thesis_fig4_{k}_check.png"))
        else:
            print(f"reference image {ref} not found: no check figure")


def ps12_ensembles(R):
    """S-a at N = 200 (sharp start) and the drifting points at N = 400 (Bernoulli start)."""
    return ["E_Sa_N200"] + [n for n, E in R["ens"].items()
                            if E["role"] == "main" and E["p"] != "S-a" and E["N"] == 400]


def tlab(slide):
    return "$t$ (1/hop rate)" if slide else "$t$"


def figure_PS1_PS2(R):
    """E3 (least-squares step, the real test) as filled dots with the fit line and its
    bootstrap band; E2 (from n, an identity for v) as open circles. PS1 and PS2 come twice:
    the slide version (E3 only; no title, no numbers or text in the plot, legend = the point
    names only, 8 pt; PS2 slide: S-b at N = 400 from all 14 seed sets pooled, M = 5600,
    whole grid; the numbers go to the captions in data/fig_summary_shock.txt) and the report
    version (E3 and E2, first seeds, numbers in the legend)."""
    t_max = max(R["ens"][n]["T"] for n in ps12_ensembles(R) if R["ens"][n]["p"] != "S-a")
    files = {"PS1": "PS1_shock_mean_position.png", "PS1r": "PS1_shock_mean_position_report.png",
             "PS2": "PS2_shock_variance.png", "PS2r": "PS2_shock_variance_report.png"}
    pooled = pool_sets(R, "S-b", 400, "E3")
    for which in ("PS1", "PS1r", "PS2", "PS2r"):
        slide, mean = not which.endswith("r"), which.startswith("PS1")
        with pres(slide):
            fig, ax = plt.subplots(figsize=(5, 3.8))
            caption = []
            for name in ps12_ensembles(R):
                E = R["ens"][name]
                F3, F2 = E["E3"], E["E2"]
                p, col = E["p"], COLORS[E["p"]]
                v_th, D_th, _, _ = theory(E["a"], E["b"])
                pool = slide and not mean and p == "S-b"
                if pool:
                    F3 = pooled
                t, sel = F3["t"], F3["sel"]
                show = t <= t_max
                ys = []
                for F in (F3, F2):
                    m, v, _, _ = point_errors(F["x"])
                    ys.append((m - E["x_ref"]) if mean else v)
                if not slide:
                    ax.plot(t[show], ys[1][show], "o", mfc="none", mec=col, ms=3, mew=0.7)
                ax.plot(t[show], ys[0][show], "o", color=col, ms=2.6, zorder=5)
                tl = np.linspace(t[sel][0], min(t[sel][-1], t_max), 50)
                NM = rf"$N={E['N']}$" + (rf", $M={F3['M']}$" if pool else "")
                if mean:
                    line = F3["c0m"] + F3["v"] * tl - E["x_ref"]
                    band = np.std(fit_band(F3, tl, "m"), ddof=1, axis=0)
                    lab = (rf"{p}, {NM}: $v_3={fmt(F3['v'], F3['v_boot'])}$, "
                           rf"$v_2={fmt(F2['v'], F2['v_boot'])}$ ($\beta-\alpha={v_th:g}$)")
                    caption.append(f"{p} (N = {E['N']}, M = {F3['x'].shape[0]}): v = "
                                   f"{F3['v']:.5f} +/- {F3['v_boot']:.5f} (beta - alpha = {v_th:g})")
                else:
                    line = F3["c0v"] + 2 * F3["D"] * tl
                    band = np.std(fit_band(F3, tl, "v"), ddof=1, axis=0)
                    lab = (rf"{p}, {NM}: $2D_3={fmt(2 * F3['D'], 2 * F3['D_boot'])}$"
                           rf", $2D_2={fmt(2 * F2['D'], 2 * F2['D_boot'])}$"
                           rf" (DWT, approx.: {2 * D_th:.3f})")
                    caption.append(f"{p} (N = {E['N']}, M = {F3['x'].shape[0]}"
                                   + (f", {F3['K']} seed sets pooled, whole grid" if pool else "")
                                   + f"): 2D = {2 * F3['D']:.4f} +/- {2 * F3['D_boot']:.4f} "
                                   f"(DWT, approximate theory: {2 * D_th:.4f})")
                ax.fill_between(tl, line - band, line + band, color=col, alpha=0.18, lw=0)
                ax.plot(tl, line, "-", color=col, lw=1.1, label=p if slide else lab)
            if not slide:
                ax.plot([], [], "o", color="k", ms=2.6, label="E3: least-squares step (fit: line)")
                ax.plot([], [], "o", mfc="none", mec="k", ms=3, mew=0.7, label="E2: from $n$")
            if mean:
                ax.set(xlim=(0, t_max), ylim=(-220, 420), xlabel=tlab(slide),
                       ylabel=r"$\langle x_s\rangle - x_s(0)$" + (" (sites)" if slide else ""))
            else:
                ax.set(xlim=(0, t_max), ylim=(0, 1200 if not slide else 700), xlabel=tlab(slide),
                       ylabel=r"${\rm Var}[x_s]$" + (r" (sites$^2$)" if slide else ""))
            if not slide:
                ax.set_title("Shock position" if mean else "Shock wandering")
                if not mean:
                    ax.text(0.98, 0.03, "S-c and S-d coincide (particle-hole symmetry)",
                            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.6)
            ax.legend(fontsize=8 if slide else 5.6, loc="upper left", frameon=False)
            fkv.sci_ticks(ax)
            fkv.save(fig, os.path.join(FIG_DIR, files[which]))
            if slide:
                note(f"caption {files[which]}: KMC (dots, estimator E3: least-squares step), "
                     "weighted straight-line fit (line) and its bootstrap band (B = 200); "
                     + "; ".join(caption)
                     + ("" if mean else "; S-c and S-d coincide (particle-hole symmetry)"))


def figure_PS7(R):
    """Slide/report summary: E3 D/D_DWT at five points, S-a = weighted mean over N = 100,
    200, 400 (as S9), S-b = 14 seed sets pooled at N = 400 and 800, S-c and S-d at N = 400;
    dot inside a light box of +/- 1 sigma (bootstrap), line at 1 labelled DWT (approximate
    theory); no title, no legend (caption in data/fig_summary_shock.txt)."""
    D_a = theory(*POINTS["S-a"])[1]
    r = np.array([R["ens"][f"E_Sa_N{N}"]["E3"]["D"] / D_a for N in (100, 200, 400)])
    e = np.array([R["ens"][f"E_Sa_N{N}"]["E3"]["D_boot"] / D_a for N in (100, 200, 400)])
    w = 1 / e ** 2
    pts = [("S-a", "S-a", np.sum(w * r) / np.sum(w), 1 / math.sqrt(np.sum(w)))]
    D_b = theory(*POINTS["S-b"])[1]
    for N in (400, 800):
        P = pool_sets(R, "S-b", N, "E3")
        pts.append(("S-b", f"S-b\n$N={N}$", P["D"] / D_b, P["D_boot"] / D_b))
    for p in ("S-c", "S-d"):
        F = R["ens"][f"E_{p.replace('-', '')}_N400"]["E3"]
        D_th = theory(*POINTS[p])[1]
        pts.append((p, f"{p}\n$N=400$", F["D"] / D_th, F["D_boot"] / D_th))
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    ax.axhline(1, color="0.3", lw=1.0, zorder=1)
    for k, (p, _, y, ey) in enumerate(pts):
        ax.add_patch(plt.Rectangle((k - 0.22, y - ey), 0.44, 2 * ey, color=COLORS[p],
                                   alpha=0.25, lw=0, zorder=2))
        ax.plot(k, y, "o", color=COLORS[p], ms=5, zorder=3)
    ax.text(len(pts) - 0.45, 1.003, "DWT", ha="right", va="bottom", fontsize=8, color="0.3")
    ax.set_xticks(range(len(pts)))
    ax.set_xticklabels([lab for _, lab, _, _ in pts], fontsize=8)
    ax.set(ylabel=r"$D/D_{\rm DWT}$", xlim=(-0.6, len(pts) - 0.4), ylim=(0.85, 1.12))
    ax.minorticks_on()
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.tick_params(which="both", direction="in", right=True)
    fkv.save(fig, os.path.join(FIG_DIR, "PS7_D_over_DWT_report.png"))
    note("caption PS7_D_over_DWT_report.png: D/D_DWT of estimator E3 (dot) with +/- 1 sigma "
         "(bootstrap, shaded box); line: domain-wall theory (approximate theory); "
         + "; ".join(f"{lab.replace(chr(10), ' ').replace('$', '')}: {y:.3f} +/- {ey:.3f}"
                     for _, lab, y, ey in pts)
         + " (S-a: weighted mean over N = 100, 200, 400; S-b: 14 seed sets pooled, M = 5600)")


def figure_PS7_full(R):
    """D/D_DWT of every "main" ensemble (E3 filled, E2 open) and of S-b with all 14 seed
    sets pooled (E3, diamonds), bootstrap error bars, line at 1 = DWT (approximate theory).
    Report figure (PS7_D_over_DWT_report_full.png)."""
    rows = []
    for name, E in R["ens"].items():
        if E["role"] == "main":
            rows.append((E["p"], E["N"], E["E3"], E["E2"], False))
    for N in (400, 800):
        rows.append(("S-b", N, pool_sets(R, "S-b", N, "E3"), pool_sets(R, "S-b", N, "E2"),
                     True))
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    ax.axhline(1, color="0.3", lw=1.0, label="DWT (approximate theory)")
    for k, (p, N, F3, F2, pool) in enumerate(rows):
        D_th = theory(*POINTS[p])[1]
        col = COLORS[p]
        ax.errorbar(k - 0.12, F3["D"] / D_th, F3["D_boot"] / D_th, fmt="D" if pool else "o",
                    color=col, ms=4, capsize=0, lw=1)
        ax.errorbar(k + 0.12, F2["D"] / D_th, F2["D_boot"] / D_th, fmt="D" if pool else "o",
                    mfc="white", mec=col, color=col, ms=4, capsize=0, lw=1)
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels([f"{p}\n$N={N}$" + ("\npooled" if pool else "")
                        for p, N, _, _, pool in rows], fontsize=7)
    ax.plot([], [], "o", color="k", ms=4, label="E3")
    ax.plot([], [], "o", mfc="white", mec="k", ms=4, label="E2")
    ax.plot([], [], "D", color="k", ms=4, label="S-b, 14 seed sets pooled ($M=5600$)")
    ax.set(ylabel=r"$D/D_{\rm DWT}$", title="Shock diffusion coefficient vs domain-wall theory",
           xlim=(-0.6, len(rows) - 0.4), ylim=(0.6, 1.5))
    ax.minorticks_on()
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.tick_params(which="both", direction="in", right=True)
    ax.legend(fontsize=7, loc="upper right", frameon=False)
    fkv.save(fig, os.path.join(FIG_DIR, "PS7_D_over_DWT_report_full.png"))


def fit_band(F, tl, kind):
    """Bootstrap lines (mean or variance fit) at times tl: B x len(tl)."""
    x, t, sel = F["x"], F["t"], F["sel"]
    _, _, sm, sv = point_errors(x)
    lines = []
    for idx in F["idx"]:
        xb = x[idx]
        if kind == "m":
            c0, c1, _ = wls(t[sel], xb.mean(0)[sel], sm[sel])
        else:
            c0, c1, _ = wls(t[sel], xb.var(0, ddof=1)[sel], sv[sel])
        lines.append(c0 + c1 * tl)
    return np.array(lines)


def figure_PS6(R, name="E_Sc_N400"):
    """One trajectory: occupations (bars), the least-squares step of E3 (line) and the E2
    position from n (dashed), at 6 of the grid times."""
    E = R["ens"][name]
    tr = table(E["out"], "traj")
    N, a, b = E["N"], E["a"], E["b"]
    times = np.unique(tr[:, 1])
    pick = times[np.linspace(0, times.size - 1, 6).round().astype(int)]
    x3_all = runs_e3(E["out"])[0]
    t_grid = runs_table(E["out"])[0]
    i = np.arange(1, N + 1)
    name_png = "PS6_single_trajectory.png"
    with pres(True):
        fig, axs = plt.subplots(2, 3, figsize=(7.5, 4.2), sharex=True, sharey=True)
        for ax, tt in zip(axs.ravel(), pick):
            tau = tr[tr[:, 1] == tt, 3]
            x3 = x3_all[np.argmin(np.abs(t_grid - tt))]
            ax.plot(i, tau, "|", color="0.65", ms=3)
            ax.step([0, x3, x3, N], [a, a, 1 - b, 1 - b], where="post", color=COLORS[E["p"]],
                    lw=1.2)
            ax.axvline(e2(tau.sum(), N, a, b), color="k", ls="--", lw=0.9)
            ax.set_title(rf"$t={tt:g}$", fontsize=8)
        axs[0, 0].plot([], [], "-", color=COLORS[E["p"]], lw=1.2, label="E3")
        axs[0, 0].plot([], [], "k--", lw=0.9, label="E2")
        axs[0, 0].legend(loc="center left")
        for ax in axs[1]:
            ax.set_xlabel("site $i$")
        for ax in axs[:, 0]:
            ax.set_ylabel(r"$\tau_i$")
        fig.tight_layout()
        fkv.save(fig, os.path.join(FIG_DIR, name_png))
    caption(name_png, f"one trajectory at {E['p']}: N = {N}, alpha = {a:g}, beta = {b:g}, "
            f"Bernoulli start at x0 = {E['x0']}; panels at t = "
            + ", ".join(f"{tt:g}" for tt in pick) + " (1/hop rate); grey ticks: occupations "
            "tau_i (0 or 1); coloured step: least-squares step of estimator E3 (levels alpha "
            "and 1 - beta); dashed: shock position of estimator E2 (from the particle number n)")


def main():
    R = analyse(True)
    write_fits(R)
    for name, E in R["ens"].items():
        est = "" if E["x0"] is None else ", Bernoulli start: no front, estimate n/a"
        note(f"{name}: t_min measured {E['t_min']:g} (N/(2(1-max(alpha,beta))) = "
             f"{E['t_min_est']:.4g}{est}); window t = {E['E2']['t'][E['k'][0]]:g}.."
             f"{E['E2']['t'][E['k'][1]]:g}")
    figure_TS1_PS3(R)
    figure_TS2_PS4(R)
    figure_TS3_PS5(R)
    check_figures()
    figure_TS1_PS3(R, True)
    figure_TS2_PS4(R, True)
    figure_TS3_PS5(R, True)
    figure_PS1_PS2(R)
    figure_PS6(R)
    figure_PS7(R)
    figure_PS7_full(R)
    with open(os.path.join(DATA, "fig_summary_shock.txt"), "w") as f:
        f.write("\n".join(SUMMARY) + "\n")
    return R


if __name__ == "__main__":
    main()
