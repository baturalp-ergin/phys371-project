"""Validation tests K2-K16 for the one-species KMC tasep1.exe (KMC_1SPECIES.md, Part G).

Runs tasep1.exe (built by build.bat; build.bat also runs K1) at the test points, compares
with the exact results of '-- Plain Codes/tasep1_exact.py', prints the test table and
writes it to data/test_report.md.

  python test_kmc_1species.py              all tests
  python test_kmc_1species.py K5 K6        only these tests
  python test_kmc_1species.py --reuse      reuse existing data/*.csv outputs
  python test_kmc_1species.py --fixed-blocks=200    profile tests with B forced (FIXED)

Pass rules (KMC_1SPECIES.md Part G):
  single number      |z| < 3, z = (KMC - exact) / sigma
  K4, K13            chi^2 inside the two-sided 99.73 % interval of chi^2_dof AND no point
                     with |z| > Z_MAX (K4, sigma from B = 20 blocks: Z_MAX_BLOCK = 5.10;
                     K13: 4); dof = points - constraints (sum P = 1). K13: sigma from
                     the exact p, sigma^2 = p(1-p)/runs; points with runs p(1-p) < 5 are
                     not Gaussian and are left out (count reported).
  profiles           Hotelling T^2 with the site covariance from block profiles
  (K3 K6 K7 K8       (B - p) T^2 / [p (B - 1)] ~ F(p, B - p), two-sided 99.73 % interval,
   K11 K14)          AND no point with |z| > Z_MAX_BLOCK = 5.10 (quoted B = 20 errors).
                     5.10 = t(19) quantile with the same two-sided tail as a Gaussian
                     4 sigma (6.3e-5), since z = d/sigma with sigma from 20 blocks is
                     t-distributed with 19 dof. The block length
                     comes from the automatic rule in block_rule(); the diagonal chi^2/dof
                     is printed as a diagnostic only.
"""

import importlib.util
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import chi2
from scipy.stats import f as f_dist

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "tasep1.exe")
EXE_PLAIN = os.path.join(HERE, "tasep1_plain.exe")      # compact version, built by build.bat
DATA = os.path.join(HERE, "data")
EXACT_PATH = os.path.join(HERE, "..", "-- Plain Codes", "tasep1_exact.py")

PHASES = {"LD": (0.2, 0.6), "HD": (0.6, 0.2), "MC": (0.8, 0.8), "coex": (0.2, 0.2)}
T_WARM = {"LD": 1e4, "HD": 1e4, "MC": 1e4, "coex": 1e5}    # approved run lengths
T_MEAS = {"LD": 1e6, "HD": 1e6, "MC": 1e6, "coex": 1e7}
T_COEX_N100 = 2e7       # rule v2: coex N = 100 profile runs, so that tau_int error <= 10 %


def t_meas(N, phase):
    return T_COEX_N100 if (N == 100 and phase == "coex") else T_MEAS[phase]

P_LO, P_HI = 0.00135, 0.99865                               # two-sided 3-sigma interval
Z_MAX_BLOCK = 5.10      # outlier limit when sigma comes from 20 blocks: t(19) value with the
                        # two-sided tail of a Gaussian 4 sigma (6.33e-5); exact 5.102

# Block-length rule for the profile tests. Design choices (standard practice, not from the
# article): c = 6, 10 % accuracy of tau_int, L = 10 tau_int, 4096 micro-blocks, B = 200.
M_MICRO = 4096          # micro-blocks written by --profile-blocks
SOKAL_C = 6.0           # Sokal window: smallest W with W >= c tau_int(W)
TAU_REL_MAX = 0.10      # accept tau_int only if sqrt(2(2W+1)/M) <= 10 %
L_OVER_TAU = 10.0       # block length L = 10 tau_int
FALLBACK_B = 200        # target number of blocks when tau_int is not accepted
R1_FIT = 0.55           # expected lag-1 corr. of block means = 0.55 tau_int/L (our fit,
                        # single-exponential model, design choice); INVESTIGATE flag only
OPTS = {"fixed_B": None}
PB = ("--profile-blocks", M_MICRO)


def load_exact():
    spec = importlib.util.spec_from_file_location("tasep1_exact", EXACT_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


EX = load_exact()


# ---- running and reading tasep1.exe ------------------------------------------------------

class Run:
    """One call of tasep1.exe: positional N alpha beta t_warm T seed, plus options."""

    def __init__(self, name, N, alpha, beta, t_warm, T, seed, *options):
        self.name, self.path = name, os.path.join(DATA, name + ".csv")
        self.args = [str(N)] + [repr(float(x)) for x in (alpha, beta, t_warm, T)] + [str(seed)]
        self.args += [str(o) for o in options]


RUNSTATS = {"fresh": set(), "reused": set()}


def execute(runs, reuse):
    todo = [r for r in runs if not (reuse and os.path.exists(r.path))]
    for r in runs:                                   # bookkeeping for the runtime line
        RUNSTATS["fresh" if r in todo else "reused"].add(r.name)

    def one(r):
        subprocess.run([getattr(r, "exe", EXE)] + r.args + ["--out", r.path], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    with ThreadPoolExecutor(max_workers=max(1, (os.cpu_count() or 2) - 2)) as pool:
        list(pool.map(one, todo))
    return {r.name: read_output(r.path) for r in runs}


def read_output(path):
    """Return {'header': {key: value}, section: (columns, rows)} for a tasep1 CSV."""
    out, section, columns, rows = {"header": {}}, None, None, []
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
                    out["header"][key.strip()] = value
            elif columns is None:
                columns = line.split(",")
            else:
                rows.append(line.split(","))
    if section:
        out[section] = (columns, rows)
    return out


def table(out, section):
    """Numeric array of a section (all columns as float)."""
    return np.array([[float(x) for x in row] for row in out[section][1]])


def quantity(out, name):
    """(mean, error) of a row of the [current] section whose name starts with `name`."""
    for row in out["current"][1]:
        if row[0].startswith(name):
            return float(row[1]), float(row[2])
    raise KeyError(name)


def stat(out, name):
    for row in out["stats"][1]:
        if row[0] == name:
            return float(row[1])
    raise KeyError(name)


# ---- statistics and reporting ------------------------------------------------------------

RESULTS = []


def report(test, expected, measured, passed):
    """passed: True, False, or a string such as 'reported' (no pass criterion)."""
    status = passed if isinstance(passed, str) else ("pass" if passed else "FAIL")
    RESULTS.append((test, expected, measured, status))


def check_single(test, value, err, exact, label=None):
    z = (value - exact) / err
    report(test, f"{label or ''}{exact:.6g}", f"{value:.6g} +/- {err:.2g} (z = {z:+.2f})",
           abs(z) < 3)


def check_many(test, z, constraints=0, what="", zmax=4.0):
    """chi^2 rule for many simultaneous comparisons (see module docstring); zmax = outlier
    limit (4 for exact sigma, Z_MAX_BLOCK for sigma from 20 blocks)."""
    z = np.asarray(z, dtype=float)
    dof = z.size - constraints
    c2 = float(np.sum(z ** 2))
    lo, hi = chi2.ppf([P_LO, P_HI], dof)
    n3, n4 = int(np.sum(np.abs(z) > 3)), int(np.sum(np.abs(z) > zmax))
    passed = lo <= c2 <= hi and n4 == 0
    report(test, f"chi2/dof in [{lo / dof:.2f}, {hi / dof:.2f}], none > {zmax:g} sigma",
           f"chi2/dof = {c2:.1f}/{dof} = {c2 / dof:.2f}; abs(z)>3: {n3} "
           f"(exp. {0.0027 * z.size:.2f}); abs(z)>{zmax:g}: {n4}; max abs(z) = {np.max(np.abs(z)):.2f}"
           + (f"; {what}" if what else ""), passed)


def ring_J(N, M):
    return M * (N - M) / (N * (N - 1))


# ---- profile tests: automatic block length and Hotelling T^2 ------------------------------

DETAILS = []     # one row per profile test: mode, tau_int, W, L, B, r1, flags


def sokal_tau(y, c=SOKAL_C):
    """tau_int of a series in units of its spacing, with Sokal's automatic window:
    tau(W) = 1/2 + sum_{k=1..W} rho(k), W = smallest window with W >= c tau(W).
    Returns (tau, W), or (nan, nan) if no window up to n/2 qualifies."""
    y = np.asarray(y, dtype=float) - np.mean(y)
    n = y.size
    f = np.fft.rfft(y, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    tau_W = 0.5 + np.cumsum(acf[1:n // 2])
    W = np.arange(1, n // 2)
    ok = np.nonzero(W >= c * tau_W)[0]
    return (tau_W[ok[0]], int(W[ok[0]])) if ok.size else (np.nan, np.nan)


def micro_blocks(out):
    """(lengths, profiles M x N) of the --profile-blocks section."""
    pb = table(out, "profile_blocks")
    return pb[:, 1], pb[:, 2:]


def var_n(out):
    """Exact time-weighted Var(n) of the run, from P(n)."""
    P = table(out, "P_n")
    m = np.sum(P[:, 0] * P[:, 1])
    return np.sum(P[:, 0] ** 2 * P[:, 1]) - m * m


def slow_observable(out, prof):
    """Block series of the slow observable and its exact variance.
    Open chain: n = sum_i rho_i, Var(n) from P(n). Ring (n = M conserved): n_half = number
    of particles on sites 1..N/2, which follows the travelling density mode; the ring's
    steady state is uniform over configurations, so n_half is hypergeometric:
    Var = K (M/N)(1 - M/N)(N - K)/(N - 1), K = N/2."""
    if out["header"].get("M") is None:
        return prof.sum(axis=1), var_n(out)
    N, Mp = prof.shape[1], float(out["header"]["M"].split()[0])
    K, q = N // 2, Mp / N
    return prof[:, :K].sum(axis=1), K * q * (1 - q) * (N - K) / (N - 1)


def block_rule(out):
    """Choose the number m of micro-blocks merged into one block, for one run (rule v2).

    tau_int of the slow observable (n, or n_half on the ring) comes from the series of its
    micro-block means (batch means): tau = tau_blocks * l_micro * Var(block means) / Var(n).
    Both sides equal lim T Var(mean n) / (2 Var(n)), so this holds for any micro-block
    length, also longer than tau_int. AUTO if the Sokal window converges and
    sqrt(2(2W+1)/M) <= 10 %: then L = 10 tau_int, m = ceil(L / l_micro). Otherwise FALLBACK
    with m = M // 200 (INCONCLUSIVE). --fixed-blocks=B forces m = M // B (FIXED).
    Ring: the slow mode is a travelling density wave, so its autocorrelation oscillates and
    tau_int underestimates it; L = 10 max(tau_int, P) with the circulation period
    P = N/|1 - 2 rho|, rho = M/N (no rule at rho = 1/2)."""
    lens, prof = micro_blocks(out)
    M, l = lens.size, lens.mean()
    n_micro, var_obs = slow_observable(out, prof)
    tau_b, W_b = sokal_tau(n_micro)
    ring = out["header"].get("M") is not None
    period = np.nan
    if ring:
        N, Mp = prof.shape[1], float(out["header"]["M"].split()[0])
        if abs(1 - 2 * Mp / N) < 1e-12:
            sys.exit("no block rule at rho = 1/2")
        period = N / abs(1 - 2 * Mp / N)
    info = {"l_micro": l, "T": lens.sum(), "M": M, "n_micro": n_micro, "ring": ring,
            "period": period, "tau": np.nan, "W": np.nan, "relerr": np.nan}
    if np.isfinite(tau_b):
        info.update(tau=tau_b * l * n_micro.var() / var_obs, W=W_b * l,
                    relerr=math.sqrt(2 * (2 * W_b + 1) / M))
    if not np.isfinite(tau_b):
        mode, why = "FALLBACK", "Sokal window did not converge"
    elif info["relerr"] > TAU_REL_MAX:
        mode, why = "FALLBACK", f"tau_int error {info['relerr']:.0%} > 10 %"
    else:
        mode, why = "AUTO", ""
    scale = max(info["tau"], period) if ring else info["tau"]
    m = max(1, math.ceil(L_OVER_TAU * scale / l)) if mode == "AUTO" else M // FALLBACK_B
    if OPTS["fixed_B"]:
        mode, why, m = "FIXED", "manual --fixed-blocks", M // OPTS["fixed_B"]
    info.update(mode=mode, why=why, m=m)
    return info


def merged_blocks(out, m):
    """Merge m consecutive micro-blocks (time-weighted); a remainder of M mod m is dropped."""
    lens, prof = micro_blocks(out)
    B = lens.size // m
    w = lens[:B * m]
    return (prof[:B * m] * w[:, None]).reshape(B, m, -1).sum(1) / w.reshape(B, m).sum(1)[:, None]


def lag1(y):
    y = np.asarray(y, dtype=float) - np.mean(y)
    return float(np.sum(y[:-1] * y[1:]) / np.sum(y * y))


def hotelling(X, mu):
    """One-sample Hotelling T^2 of the B x p block data X against mu: (F, p-value, interval)."""
    B, p = X.shape
    d = X.mean(axis=0) - mu
    S = np.cov(X, rowvar=False)
    T2 = B * d @ np.linalg.solve(S, d)
    F = (B - p) * T2 / (p * (B - 1))
    return F, f_dist.sf(F, p, B - p), f_dist.ppf([P_LO, P_HI], p, B - p)


def profile_test(test, outs, make_X, mu, z, k7=False):
    """T^2 profile test (KMC_1SPECIES G). outs: one run, or two runs that are paired block
    by block with a common block length (m = max over the runs). make_X turns the list of
    merged block profiles into the B x p data; z: per-site z-values from the quoted errors."""
    infos = [block_rule(o) for o in outs]
    modes = {i["mode"] for i in infos}
    mode = "FIXED" if "FIXED" in modes else ("FALLBACK" if "FALLBACK" in modes else "AUTO")
    m = max(i["m"] for i in infos)
    blocks = [merged_blocks(o, m) for o in outs]
    X = make_X(blocks)
    B, p = X.shape
    r1 = [lag1(slow_observable(o, b)[0]) for b, o in zip(blocks, outs)]   # ring: n_half
    z = np.asarray(z, dtype=float)
    n4, diag = int(np.sum(np.abs(z) > Z_MAX_BLOCK)), float(np.mean(z ** 2))
    flags = [i["why"] for i in infos if i["why"]]
    L = m * infos[0]["l_micro"]
    # expected r1 of block means: open chain R1_FIT tau_int / L (our fit, single-exponential
    # model, design choice); ring: 0 (L >= 10 circulation periods)
    r1_exp = [0.0 if i["ring"] else R1_FIT * i["tau"] / L for i in infos]
    if mode == "AUTO" and max(abs(r - e) for r, e in zip(r1, r1_exp)) > 3 / math.sqrt(B):
        flags.append("INVESTIGATE: abs(r1 - r1_expected) > 3/sqrt(B)")
    if mode == "FALLBACK":
        pl = plateau(infos[0]["n_micro"], infos[0]["T"])
        flags.append("FP plateau of n: " + " ".join(f"B{int(b)}:{e:.2g}"
                                                    for _, b, e in pl[::2]))
    pval = None
    if B <= p:
        need = 10 * p * np.nanmax([i["tau"] for i in infos])
        status = "RUN TOO SHORT"
        measured = f"B = {B} <= p = {p}: need T >= 10 N tau_int = {need:.3g}"
    else:
        F, pval, (lo, hi) = hotelling(X, mu)
        measured = (f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pval:.3f}; abs(z)>{Z_MAX_BLOCK:g}: {n4}; "
                    f"diag chi2/dof = {diag:.2f} (diagnostic, not a criterion)")
        if mode == "FALLBACK":
            status = "INCONCLUSIVE"
        elif n4 > 0 or F > hi:
            status = "FAIL"
        elif F >= lo:
            status = "pass"
        elif k7:                    # product measure: low side = conservative errors
            status = ("INVESTIGATE (p > 0.999: possible error-bar bug)" if pval > 0.999
                      else "pass (low side: errors conservative)")
        else:
            status = "FAIL"
    report(test, f"T^2: F({p},{B - p}) two-sided 99.73 %; none > {Z_MAX_BLOCK:g} sigma", measured, status)
    taus = [i["tau"] for i in infos]
    if infos[0]["ring"]:
        flags.append(f"ring: circulation period P = {infos[0]['period']:.4g}, L = 10 max(tau, P)")
    DETAILS.append((test, mode,
                    " / ".join(f"{t:.4g} +/- {i['relerr']:.0%}" for t, i in zip(taus, infos)),
                    " / ".join(f"{i['W']:.4g}" for i in infos), f"{L:.4g}",
                    " / ".join(f"{L / t:.3g}" for t in taus), str(B),
                    " / ".join(f"{r:+.3f} (exp. {e:+.3f})" for r, e in zip(r1, r1_exp)),
                    "; ".join(flags)))
    return pval


# ---- the tests ---------------------------------------------------------------------------

def test_K2(reuse):
    runs = [Run(f"K2_{p}", 1, *PHASES[p], 1e4, 1e6, 200 + k, "--series", 0)
            for k, p in enumerate(["LD", "MC"])]
    out = execute(runs, reuse)
    for p in ["LD", "MC"]:
        a, b = PHASES[p]
        o = out[f"K2_{p}"]
        check_single(f"K2 N=1 {p} J", *quantity(o, "J_exit"), a * b / (a + b), "J = ")
        rho = table(o, "profile")[0]
        check_single(f"K2 N=1 {p} rho_1", rho[1], rho[2], a / (a + b), "rho = ")


def test_K3(reuse):
    cases = [(10, 3), (100, 30)]
    runs = [Run(f"K3_N{N}_M{M}", N, 1.0, 1.0, 1e4, 1e6, 300 + k, "--ring", M, "--series", 0,
                *PB) for k, (N, M) in enumerate(cases)]
    out = execute(runs, reuse)
    for N, M in cases:
        o = out[f"K3_N{N}_M{M}"]
        check_single(f"K3 ring N={N} M={M} J", *quantity(o, "J_ring"), ring_J(N, M), "J = ")
        prof = table(o, "profile")
        # sum_i rho_i = M exactly in every block: drop site N, p = N - 1
        profile_test(f"K3 ring N={N} M={M} rho_i = M/N (p = N-1)", [o],
                     lambda bl: bl[0][:, :-1], M / N, (prof[:, 1] - M / N) / prof[:, 2])


def test_K4(reuse):
    runs = [Run(f"K4_{p}", 4, *PHASES[p], T_WARM[p], T_MEAS[p], 400 + k, "--series", 0)
            for k, p in enumerate(PHASES)]
    out = execute(runs, reuse)
    for p, (a, b) in PHASES.items():
        P_exact = EX.steady_state(EX.build_generator(4, a, b))
        cfg = table(out[f"K4_{p}"], "config")
        check_many(f"K4 N=4 {p} P(config), 16 configs", (cfg[:, 1] - P_exact) / cfg[:, 2],
                   constraints=1, what="constraint: sum P = 1", zmax=Z_MAX_BLOCK)


def steady_runs():
    """K5/K6/K9 runs: N = 10, 50, 100 at the four phase points."""
    return [Run(f"K5_N{N}_{p}", N, *PHASES[p], T_WARM[p], t_meas(N, p), 500 + 10 * j + k,
                "--series", 0, *PB)
            for j, N in enumerate([10, 50, 100]) for k, p in enumerate(PHASES)]


def test_K5_K6_K9(reuse, which):
    out = execute(steady_runs(), reuse)
    for N in [10, 50, 100]:
        for p, (a, b) in PHASES.items():
            o = out[f"K5_N{N}_{p}"]
            if "K5" in which:
                check_single(f"K5 J N={N} {p}", *quantity(o, "J_exit"), EX.current(N, a, b),
                             "J = ")
            if "K6" in which:
                prof, rho_ex = table(o, "profile"), EX.density_profile(N, a, b)
                profile_test(f"K6 rho_i N={N} {p}", [o], lambda bl: bl[0], rho_ex,
                             (prof[:, 1] - rho_ex) / prof[:, 2])
            if "K9" in which:
                blk = table(o, "blocks")
                d = blk[:, 4] - blk[:, 3]                  # J_entry - J_exit per block
                check_single(f"K9 J_entry - J_exit N={N} {p}", d.mean(),
                             d.std(ddof=1) / np.sqrt(d.size), 0.0)


def test_K7(reuse):
    pts = [(0.5, 0.5), (0.3, 0.7)]
    runs = [Run(f"K7_a{a}_b{b}", 50, a, b, 1e4, 1e6, 700 + k, "--series", 0, *PB)
            for k, (a, b) in enumerate(pts)]
    out = execute(runs, reuse)
    for a, b in pts:
        o = out[f"K7_a{a}_b{b}"]
        check_single(f"K7 N=50 a={a} b={b} J = ab", *quantity(o, "J_exit"), a * b, "J = ")
        prof = table(o, "profile")
        profile_test(f"K7 N=50 a={a} b={b} rho_i = a", [o], lambda bl: bl[0], a,
                     (prof[:, 1] - a) / prof[:, 2], k7=True)


def test_K8(reuse):
    out = execute(steady_runs(), reuse)
    for N in [10, 50, 100]:
        o_ld, o_hd = out[f"K5_N{N}_LD"], out[f"K5_N{N}_HD"]
        ld, hd = table(o_ld, "profile"), table(o_hd, "profile")
        diff = ld[:, 1] - (1.0 - hd[::-1, 1])             # rho_i(a,b) - [1 - rho_{N+1-i}(b,a)]
        profile_test(f"K8 particle-hole N={N} (LD vs HD, paired blocks)", [o_ld, o_hd],
                     lambda bl: bl[0] - (1.0 - bl[1][:, ::-1]), 0.0,
                     diff / np.hypot(ld[:, 2], hd[::-1, 2]))
    # check requested after p = 0.004 at N = 10: three new independent seed pairs
    pairs = [(Run(f"K8chk_N10_LD_{k}", 10, *PHASES["LD"], T_WARM["LD"], T_MEAS["LD"], 800 + 2 * k,
                  "--series", 0, *PB),
              Run(f"K8chk_N10_HD_{k}", 10, *PHASES["HD"], T_WARM["HD"], T_MEAS["HD"], 801 + 2 * k,
                  "--series", 0, *PB)) for k in range(3)]
    out = execute([r for pair in pairs for r in pair], reuse)
    pvals = []
    for k, (r_ld, r_hd) in enumerate(pairs):
        o_ld, o_hd = out[r_ld.name], out[r_hd.name]
        ld, hd = table(o_ld, "profile"), table(o_hd, "profile")
        pvals.append(profile_test(f"K8 N=10 recheck, seed pair {k + 1} (seeds {800 + 2 * k}, "
                                  f"{801 + 2 * k})", [o_ld, o_hd],
                                  lambda bl: bl[0] - (1.0 - bl[1][:, ::-1]), 0.0,
                                  (ld[:, 1] - (1.0 - hd[::-1, 1])) / np.hypot(ld[:, 2], hd[::-1, 2])))
    repeat = any(p is not None and p < 0.01 for p in pvals)
    report("K8 N=10 recheck summary (original p = 0.004)", "p < 0.01 does not repeat",
           "p = " + ", ".join(f"{p:.3f}" for p in pvals if p is not None),
           "INVESTIGATE (p < 0.01 repeats)" if repeat
           else "reported (original p = 0.004 was a chance fluctuation)")


def test_K10(reuse):
    a, b = PHASES["MC"]
    Ts = 10.0 ** np.arange(3.0, 6.01, 0.5)
    runs = [Run(f"K10_T{T:.0f}_s{s}", 100, a, b, 1e4, T, 10000 + 100 * j + s, "--series", 0)
            for j, T in enumerate(Ts) for s in range(20)]
    out = execute(runs, reuse)
    J_ex = EX.current(100, a, b)
    rms, quoted = [], []
    for T in Ts:
        J = np.array([quantity(out[f"K10_T{T:.0f}_s{s}"], "J_exit") for s in range(20)])
        rms.append(np.sqrt(np.mean((J[:, 0] - J_ex) ** 2)))
        quoted.append(np.mean(J[:, 1]))
    rms = np.array(rms)
    # weighted fit of log(rms) vs log(T): sigma(log rms) = 1/sqrt(2*20) for 20 samples
    w = np.full(Ts.size, 2 * 20.0)
    X = np.vstack([np.ones(Ts.size), np.log(Ts)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    coef = cov @ X.T @ (w * np.log(rms))
    slope, err = coef[1], np.sqrt(cov[1, 1])
    report("K10 slope of rms(J - J_exact) vs T, MC N=100", "-0.5",
           f"{slope:.3f} +/- {err:.3f} (z = {(slope + 0.5) / err:+.2f}); "
           f"rms/quoted at T=1e6: {rms[-1] / quoted[-1]:.2f}", abs(slope + 0.5) < 3 * err)
    np.savetxt(os.path.join(DATA, "K10_summary.csv"), np.c_[Ts, rms, quoted], delimiter=",",
               header="T,rms_dev_from_exact,mean_quoted_error (MC, N=100, 20 seeds)")


def test_K11(reuse):
    runs = [Run(f"K11_{p}", 100, *PHASES[p], 2 * T_WARM[p], t_meas(100, p), 1100 + k,
                "--series", 0, *PB) for k, p in enumerate(PHASES)]
    out = execute(runs + steady_runs(), reuse)
    for p in PHASES:
        o1, o2 = out[f"K5_N100_{p}"], out[f"K11_{p}"]
        for q in ["J_exit", "rho_bulk"]:
            (m1, e1), (m2, e2) = quantity(o1, q), quantity(o2, q)
            z = (m2 - m1) / np.hypot(e1, e2)
            report(f"K11 {q} N=100 {p}: 2 t_warm vs t_warm", "difference 0",
                   f"{m2 - m1:+.3g} +/- {np.hypot(e1, e2):.2g} (z = {z:+.2f})", abs(z) < 3)
        p1, p2 = table(o1, "profile"), table(o2, "profile")
        profile_test(f"K11 rho_i N=100 {p}: 2 t_warm vs t_warm (paired blocks)", [o1, o2],
                     lambda bl: bl[1] - bl[0], 0.0,
                     (p2[:, 1] - p1[:, 1]) / np.hypot(p1[:, 2], p2[:, 2]))


def plateau(values, T):
    """Block-averaging error of the mean vs block length, by pairwise re-binning."""
    x, rows = np.asarray(values, dtype=float), []
    while x.size >= 10:
        rows.append((T / x.size, x.size, x.std(ddof=1) / np.sqrt(x.size)))
        x = 0.5 * (x[0::2][: x.size // 2] + x[1::2][: x.size // 2])
    return np.array(rows)


def tau_int(series, dt):
    """Integrated autocorrelation time of a time series, summed to the first zero."""
    y = series - series.mean()
    n = y.size
    f = np.fft.rfft(y, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    c /= c[0]
    first_zero = np.argmax(c <= 0) if np.any(c <= 0) else n
    return dt * (c[:first_zero].sum() - 0.5), c      # trapezoid: C(0) counted half


def test_K12(reuse):
    a, b = PHASES["coex"]
    runs = [Run(f"K12_coex_s{s}", 100, a, b, 1e5, 1e7, 1200 + s, "--series", 0)
            for s in range(20)]
    runs += [Run(f"K12_MC_s{s}", 100, *PHASES["MC"], 1e4, 1e6, 1250 + s, "--series", 0)
             for s in range(20)]
    runs += [Run("K12_coex_plateau", 100, a, b, 1e5, 1e7, 1299, "--blocks", 2560,
                 "--series", 100000)]
    out = execute(runs, reuse)
    for case, (aa, bb) in [("coex", (a, b)), ("MC", PHASES["MC"])]:
        J_ex = EX.current(100, aa, bb)
        for q in ["J_exit", "rho_bulk"]:
            v = np.array([quantity(out[f"K12_{case}_s{s}"], q) for s in range(20)])
            mean = np.average(v[:, 0], weights=v[:, 1] ** -2)
            c2 = np.sum(((v[:, 0] - mean) / v[:, 1]) ** 2)
            lo, hi = chi2.ppf([P_LO, P_HI], 19)
            report(f"K12 {case} N=100 {q}: scatter of 20 seeds vs quoted errors",
                   f"chi2/19 in [{lo / 19:.2f}, {hi / 19:.2f}]",
                   f"chi2/dof = {c2:.1f}/19 = {c2 / 19:.2f}; std/mean quoted = "
                   f"{v[:, 0].std(ddof=1) / v[:, 1].mean():.2f}", lo <= c2 <= hi)
            if q == "J_exit":
                check_single(f"K12 {case} N=100 J, mean of 20 seeds", mean,
                             np.sum(v[:, 1] ** -2) ** -0.5, J_ex, "J = ")
    # block-length plateau at the coexistence point (one run, 2560 blocks re-binned)
    o = out["K12_coex_plateau"]
    blk, T = table(o, "blocks"), 1e7
    rows = []
    for col, q in [(3, "J_exit"), (6, "n_mean"), (7, "rho_bulk")]:
        pl = plateau(blk[:, col], T)
        rows += [(q, L, B, e) for L, B, e in pl]
        e20 = pl[pl[:, 1] == 20, 2][0]
        report(f"K12 plateau coex {q}: error at B=20 / max over block lengths",
               "plateau (no criterion; see tau_int check)",
               " ".join(f"B{int(B)}:{e:.2g}" for _, B, e in pl[::-1][:8]),
               "reported")
    ser = table(o, "series")
    tau, _ = tau_int(ser[:, 1], ser[1, 0] - ser[0, 0])
    var_n = ser[:, 1].var()
    e_tau = np.sqrt(2 * tau * var_n / T)
    e_blk = plateau(blk[:, 6], T)
    e20 = e_blk[e_blk[:, 1] == 20, 2][0]
    rel = 1 / np.sqrt(2 * 19)
    report("K12 coex n_mean: block error (B=20) vs sqrt(2 tau_int Var(n)/T)",
           f"ratio 1 within 3 x {rel:.2f}",
           f"tau_int = {tau:.4g}, ratio = {e20 / e_tau:.2f}", abs(e20 / e_tau - 1) < 3 * rel)
    with open(os.path.join(DATA, "K12_plateau.csv"), "w") as f:
        f.write(f"# coexistence N=100, T=1e7, tau_int(n) = {tau!r}, Var(n) = {var_n!r}\n")
        f.write("quantity,block_length,B,error\n")
        f.writelines(f"{q},{L!r},{int(B)},{e!r}\n" for q, L, B, e in rows)


def test_K13(reuse):
    cases = [(1, "LD", 10.0), (1, "MC", 10.0), (4, "LD", 20.0), (4, "MC", 20.0),
             (10, "LD", 50.0), (10, "MC", 50.0)]
    runs = [Run(f"K13_N{N}_{p}", N, *PHASES[p], 0, 1, 1300 + k, "--transient", 100000, tm, 50)
            for k, (N, p, tm) in enumerate(cases)]
    out = execute(runs, reuse)
    for N, p, tm in cases:
        a, b = PHASES[p]
        o = out[f"K13_N{N}_{p}"]
        tr, R = table(o, "transient"), float(o["header"]["runs"])
        t, rho_kmc = tr[:, 0], tr[:, 3::2]
        if N == 1:
            rho_ex = EX.rho_N1_analytic(t, a, b)[:, None]
            label = "analytic"
        else:
            _, _, rho_ex, _ = EX.transient(N, a, b, tm, 50)
            label = "exp(Lt)P(0)"
        var = rho_ex * (1 - rho_ex) / R
        keep = R * rho_ex * (1 - rho_ex) >= 5
        z = (rho_kmc - rho_ex)[keep] / np.sqrt(var[keep])
        check_many(f"K13 transient rho_i(t) N={N} {p} vs {label}", z,
                   what=f"{keep.sum()} of {keep.size} (site,time) points used")


def test_K14(reuse):
    a, b = PHASES["LD"]
    runs = [Run("K14_naive_LD", 100, a, b, 1e4, 1e6, 1400, "--method", "naive",
                "--series", 0, *PB)]
    out = execute(runs + steady_runs(), reuse)
    nv, bk = out["K14_naive_LD"], out["K5_N100_LD"]
    check_single("K14 naive J, LD N=100", *quantity(nv, "J_exit"), EX.current(100, a, b),
                 "J = ")
    (m1, e1), (m2, e2) = quantity(nv, "J_exit"), quantity(bk, "J_exit")
    z = (m1 - m2) / np.hypot(e1, e2)
    report("K14 J naive - J bkl, LD N=100", "0", f"{m1 - m2:+.3g} +/- {np.hypot(e1, e2):.2g}"
           f" (z = {z:+.2f})", abs(z) < 3)
    p1, p2 = table(nv, "profile"), table(bk, "profile")
    profile_test("K14 rho_i naive vs bkl, LD N=100 (paired blocks)", [bk, nv],
                 lambda bl: bl[1] - bl[0], 0.0,
                 (p1[:, 1] - p2[:, 1]) / np.hypot(p1[:, 2], p2[:, 2]))
    report("K14 cost (recorded, no criterion)", "-",
           f"naive: {stat(nv, 'attempts'):.3g} attempts, {stat(nv, 'rejected'):.3g} rejected, "
           f"{stat(nv, 'cpu_seconds'):.3g} s; bkl: {stat(bk, 'events'):.3g} events, "
           f"{stat(bk, 'cpu_seconds'):.3g} s", "reported")


def test_K15(reuse):
    a, b = PHASES["LD"]
    variants = {"K15_plain": (), "K15_cond": ("--cond",), "K15_pblocks": PB,
                "K15_both": ("--cond",) + PB}
    runs = [Run(name, 50, a, b, 1e3, 1e5, 1500, "--series", 0, *opt)
            for name, opt in variants.items()]
    out = execute(runs, reuse)
    for name in ["K15_cond", "K15_pblocks", "K15_both"]:
        same = all(out["K15_plain"][s] == out[name][s]
                   for s in ["current", "profile", "P_n", "blocks"])
        extra = [len(out[name][s][1]) for s in ("cond", "profile_blocks") if s in out[name]]
        flags = " ".join(str(x) for x in variants[name] if str(x).startswith("--"))
        report(f"K15 {flags} vs plain, same seed: J, rho_i, P(n), blocks", "bit-identical text",
               f"identical = {same}; extra section rows: {extra}", same and all(extra))


def test_K16(reuse):
    a, b = PHASES["MC"]
    runs = [Run(f"K16_rep{k}", 20, a, b, 0, 1e4, 1600, "--series", 100) for k in (1, 2)]
    out = execute(runs, False)
    keys = [k for k in out["K16_rep1"] if k not in ("header", "stats")]
    same = all(out["K16_rep1"][k] == out["K16_rep2"][k] for k in keys)
    report("K16 reproducibility: same seed twice, all sections but cpu time",
           "bit-identical text", f"identical = {same}", same)


def test_K17(reuse):
    """Compact version ('-- Plain Codes/tasep1.c') vs teaching version: same input and seed
    must give identical output, all sections except the CPU time (KMC_1SPECIES, file 2)."""
    cases = {"open_LD_all_options": (50, 0.2, 0.6, 1e3, 1e5, 1700, "--series", 1000, "--cond",
                                     "--profile-blocks", 256),
             "naive_MC": (30, 0.8, 0.8, 1e3, 1e5, 1701, "--method", "naive"),
             "ring": (20, 1.0, 1.0, 1e3, 1e5, 1702, "--ring", 7, "--profile-blocks", 64),
             "wall_coex_blocks": (40, 0.2, 0.2, 0, 1e5, 1703, "--init", "wall", "--blocks", 37),
             "config_N4": (4, 0.6, 0.2, 1e3, 1e5, 1704),
             "N1": (1, 0.2, 0.6, 10, 1e4, 1705),
             "transient_N4": (4, 0.8, 0.8, 0, 1, 1706, "--transient", 1000, 20.0, 50),
             "transient_naive": (6, 0.2, 0.6, 0, 1, 1707, "--method", "naive", "--transient",
                                 500, 10.0, 11)}
    runs = []
    for name, args in cases.items():
        for tag, exe in [("teach", EXE), ("plain", EXE_PLAIN)]:
            r = Run(f"K17_{name}_{tag}", *args)
            r.exe = exe
            runs.append(r)
    out = execute(runs, False)
    bad = []
    for name in cases:
        o1, o2 = out[f"K17_{name}_teach"], out[f"K17_{name}_plain"]
        keys = set(o1) | set(o2)
        if any(o1.get(k) != o2.get(k) for k in keys if k != "stats") or \
                [r for r in o1["stats"][1] if not r[0].startswith(("cpu", "events_per"))] != \
                [r for r in o2["stats"][1] if not r[0].startswith(("cpu", "events_per"))]:
            bad.append(name)
    report(f"K17 compact vs teaching version, {len(cases)} cases (all options, both methods, "
           "ring, transient)", "identical output except CPU time",
           f"differing cases: {bad if bad else 'none'}", not bad)


TESTS = {"K2": test_K2, "K3": test_K3, "K4": test_K4, "K7": test_K7, "K8": test_K8,
         "K10": test_K10, "K11": test_K11, "K12": test_K12, "K13": test_K13, "K14": test_K14,
         "K15": test_K15, "K16": test_K16, "K17": test_K17}


RULE_NOTE = """\
## Note: profile pass rule changed after the first full run

The first full run (2026-11-27) judged density profiles with a diagonal chi^2 over the sites
of one run. It produced seven failures: K6 N=50 HD chi2/dof = 4.91, K6 N=50 MC 2.17,
K6 N=100 coex 0.55, K7 a=b=0.5 0.36, K8 N=10 2.93, K8 N=50 3.91, K11 LD 1.89 (no point
beyond 4 sigma; every single-number test passed). Independent seeds showed no bias: over
20 seeds at coex N=100 the per-run diagonal chi2/dof ranged 0.05-4.06; for 20 fresh seeds
at N=50 HD the seed-averaged profile had max|z| = 2.21 and n_mean z rms = 0.97. Cause: the
sites of one run are correlated (shock position, total particle number), so a diagonal
chi^2 is far too narrow. Replaced (KMC_1SPECIES.md Part G) by Hotelling's T^2 with the site
covariance from block profiles, plus "no point beyond 4 sigma"; the diagonal chi2/dof is
still printed as a diagnostic, not a criterion.

Block-length rule v2 (design choices, standard practice, not from the article): tau_int of
the slow observable (n on the open chain, n_half = particles on sites 1..N/2 on the ring)
from its 4096 micro-block means (batch means), Sokal window c = 6, converted to time with
tau = tau_blocks * l_micro * Var(block means) / Var(observable), the variance exact (P(n);
hypergeometric on the ring); accepted if sqrt(2(2W+1)/M) <= 10 %; then L = 10 tau_int,
m = ceil(L/l_micro), B = floor(4096/m); B <= p -> RUN TOO SHORT. Otherwise FALLBACK: m = 20
(B = 204, last 16 micro-blocks unused), result INCONCLUSIVE. Paired tests use m = max over
both runs. Ring: the slow mode is a travelling density wave, so its autocorrelation
oscillates and tau_int underestimates it; there L = 10 max(tau_int, P), with the circulation
period P = N/|1-2 rho|, rho = M/N (no block rule at rho = 1/2). r1 = lag-1 autocorrelation
of the B block means of the slow observable: diagnostic only; INVESTIGATE in AUTO mode if
abs(r1 - 0.55 tau_int/L) > 3/sqrt(B) on the open chain (0.55: our fit, single-exponential
model, design choice), and if abs(r1) > 3/sqrt(B) on the ring.

Changes from rule v1 (same day, after the first T^2 run, in which all 24 profile tests came
out INCONCLUSIVE under v1):
- condition "micro-block length <= tau_int" removed: micro-blocks longer than tau_int are
  already independent, and the batch-means estimate above does not need finer resolution
  (checked: micro-block tau_int agrees with a fine n(t) series within 8 %);
- ring observable n_half instead of site 1: n is conserved on the ring, and a single site
  misses the slow travelling density mode (period N/(1-2 rho) = 250 at N = 100, M = 30),
  which gave r1 = -0.049 > 3/sqrt(4096) (INVESTIGATE) under v1;
- coexistence N = 100 profile runs (K5/K6 and K11) lengthened to T = 2e7, because at
  T = 1e7 the tau_int error was 11 % > 10 %; the 10 % threshold was kept;
- ring block length L = 10 max(tau_int, P): with n_half alone tau_int = 7.3 at N = 100,
  M = 30 (the oscillating autocorrelation cancels in the integral), L = 244 and r1 = -0.129
  (INVESTIGATE); re-binning showed T^2 passing at every block length (p = 0.40-0.64);
- INVESTIGATE flag on the open chain compares r1 with its expected value 0.55 tau_int/L:
  at B = 4096 the bare limit 3/sqrt(B) = 0.047 is below the r1 expected at L/tau = 10-20
  (0.03-0.055), so it fired on correct data (K8 N=10 recheck pair 3, r1 = +0.061).
"""


def main(argv):
    reuse = "--reuse" in argv
    for a in argv:
        if a.startswith("--fixed-blocks="):
            OPTS["fixed_B"] = int(a.split("=", 1)[1])
    chosen = [a for a in argv if not a.startswith("--")] or \
        ["K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9", "K10", "K11", "K12", "K13", "K14",
         "K15", "K16", "K17"]
    os.makedirs(DATA, exist_ok=True)
    t0 = time.perf_counter()
    k569 = [k for k in ("K5", "K6", "K9") if k in chosen]   # share one set of runs
    if k569:
        test_K5_K6_K9(reuse, k569)
    for name in chosen:
        if name in TESTS:
            TESTS[name](reuse)
    wall = time.perf_counter() - t0
    variant = f"FIXED B = {OPTS['fixed_B']}" if OPTS["fixed_B"] else "default rule v2"
    lines = [RULE_NOTE, f"Block rule used in this report: {variant}.", "",
             "| test | expected | measured +/- error | pass/fail |", "|---|---|---|---|"]
    lines += [f"| {t} | {e} | {m} | {p} |" for t, e, m, p in RESULTS]
    if DETAILS:
        lines += ["", "Profile tests: block-length rule (paired tests list run 1 / run 2)", "",
                  "| test | mode | tau_int +/- rel. err. | W | L | L/tau_int | B | r1 | notes |",
                  "|---|---|---|---|---|---|---|---|---|"]
        lines += ["| " + " | ".join(row) + " |" for row in DETAILS]
    counts = {}
    for r in RESULTS:
        key = r[3].split(" ")[0]
        counts[key] = counts.get(key, 0) + 1
    lines += ["", ", ".join(f"{v} {k}" for k, v in counts.items())
              + f"; wall time {wall:.0f} s for {len(RUNSTATS['fresh'])} fresh runs "
              f"({len(RUNSTATS['reused'] - RUNSTATS['fresh'])} outputs reused with --reuse)",
              "Runtime reference: a fresh full run (no --reuse) regenerates all 226 runs "
              "(K10: 140, K12: 41 incl. the T = 1e7 coexistence seeds, two T = 2e7 coexistence "
              "runs, 24 runs with 4096 micro-blocks) in 303 s wall, 1443 s CPU on 18 workers "
              "(2026-11-28); a run with --reuse only regenerates the runs whose outputs are "
              "missing, hence the much shorter times."]
    text = "\n".join(lines)
    print(text)
    name = f"test_report_fixed{OPTS['fixed_B']}.md" if OPTS["fixed_B"] else "test_report.md"
    with open(os.path.join(DATA, name), "w") as f:
        f.write(text + "\n")
    return 0 if set(counts) <= {"pass", "reported"} else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
