"""Validation tests S1-S9 and unit tests U1-U4 of the one-species shock stage
(SHOCK_1SPECIES.md, Part H).

Uses the runs and the analysis of fig_shock_1species.py (which runs whatever is missing in
data/), the Hotelling T^2 test and block rule v2 of test_kmc_1species.py, and the exact
solver '-- Plain Codes/tasep1_exact.py'. Prints the test table and writes it to
data/test_report_shock.md.
  python test_shock_1species.py            all tests (reuses existing outputs)
  python test_shock_1species.py --s1       S1 and the unit tests U1-U4 only, fresh runs,
                                           under a minute (Windows check; prints the
                                           table, writes no report)

Pass rules: [K] Part G. Single numbers |z| < 3; correlated points by Hotelling T^2
(two-sided 99.73 %) with the block length of rule v2 and no point beyond the t(B-1) value
with the two-sided tail of a Gaussian 4 sigma (6.33e-5).
"""

import faulthandler
import math
from fractions import Fraction
import os
import subprocess
import sys

import numpy as np
from scipy.stats import chi2 as chi2_dist, norm, t as t_dist

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig_shock_1species as fs  # noqa: E402

tk, EX = fs.tk, fs.EX
TAIL_4SIGMA = 2 * norm.sf(4)                 # 6.33e-5
S4_T_MAX = 4e8                               # longer than ~5 min: ask first (project rule)


def report(test, expected, measured, status):
    tk.RESULTS.append((test, expected, measured, status if isinstance(status, str)
                       else ("pass" if status else "FAIL")))


def z_limit(B):
    return float(t_dist.isf(TAIL_4SIGMA / 2, B - 1))


# ---- S1: the core is unchanged -------------------------------------------------------------

def strip(path, drop_blocks=False):
    keep = []
    for line in open(path):
        if drop_blocks and line.startswith("# [P_n_blocks]"):
            break
        if line.startswith(("# command", "# driver", "cpu_seconds", "events_per_cpu")):
            continue
        keep.append(line)
    return keep


def test_S1(R):
    sh, km = fs.EXE_SHOCK, fs.EXE_KMC
    cases = [("LD_cond", ["100", "0.2", "0.6", "1e4", "1e5", "9001", "--series", "100",
                          "--cond"]),
             ("coex_wall", ["50", "0.1", "0.1", "1e3", "1e5", "9002", "--init", "wall",
                            "--profile-blocks", "64", "--series", "0"])]
    for name, args in cases:
        a, b = [os.path.join(fs.DATA, f"S1_{name}_{w}.csv") for w in ("shock", "tasep1")]
        subprocess.run([sh, "--steady", "64"] + args + ["--out", a], check=True,
                       stderr=subprocess.DEVNULL)
        subprocess.run([km] + args + ["--out", b], check=True, stderr=subprocess.DEVNULL)
        same = strip(a, True) == strip(b)
        report(f"S1 --steady vs tasep1, {name} ({' '.join(args[:6])})",
               "identical output (J, rho_i, P(n), all sections) except command/CPU lines",
               f"{len(strip(b))} lines compared: {'identical' if same else 'DIFFERENT'}", same)
    N, a, b, T, nobs, runs, s0 = 200, "0.1", "0.3", "230", 40, 5, 9010
    for init in ("wall", "empty"):
        out = os.path.join(fs.DATA, f"S1_ens_{init}.csv")
        subprocess.run([sh, str(N), a, b, T, str(nobs), str(runs), str(s0), "--init", init,
                        "--out", out], check=True, stderr=subprocess.DEVNULL)
        n_ens = tk.table(tk.read_output(out), "runs")[:, 1:]
        bad = 0
        for r in range(runs):
            o = os.path.join(fs.DATA, f"S1_ens_{init}_r{r}.csv")
            subprocess.run([km, str(N), a, b, "0", T, str(s0 + r), "--init", init,
                            "--series", str(nobs), "--out", o], check=True,
                           stderr=subprocess.DEVNULL)
            ser = tk.table(tk.read_output(o), "series")[:, 1]
            bad += int(not np.array_equal(ser, n_ens[r, :nobs]))
        report(f"S1 ensemble runs vs tasep1 (t_warm = 0, --series), init {init}, N = {N}",
               f"n(t_k) identical, k = 0..{nobs - 1}, {runs} runs (seed0 + r)",
               f"differing runs: {bad}", bad == 0)
    if R is None:                     # --s1: one small fresh ensemble, with and without
        outs = []                     # the --cond-window measurement
        for extra in ([], ["--cond-window", "50", "200"]):
            o = os.path.join(fs.DATA, f"S1_ens_cw{len(extra) // 3}.csv")
            subprocess.run([sh, "200", "0.1", "0.3", "230", "40", "20", "9020", "--init",
                            "bernoulli", "106", "--out", o] + extra, check=True,
                           stderr=subprocess.DEVNULL)
            outs.append(tk.read_output(o))
        same = all(np.array_equal(tk.table(outs[0], q), tk.table(outs[1], q))
                   for q in ("runs", "runs_E3"))
        report("S1 --cond-window vs without, N = 200 S-c Bernoulli start, 20 runs",
               "n(t_k) and E3 of all runs identical (measurement does not touch the "
               "trajectory)", "identical" if same else "DIFFERENT", same)
        return
    two = {n: E for n, E in R["ens"].items() if E["same_traj"] is not None}
    diff = [n for n, E in two.items() if not E["same_traj"]]
    report(f"S1 pass 2 (--cond-window) vs pass 1, all {len(two)} ensembles with a pass 2",
           "n(t_k) of all runs identical (measurement does not touch the trajectory)",
           f"differing ensembles: {diff or 'none'}", not diff)


# ---- U1-U4: unit tests of E3 and of the Bernoulli start ---------------------------------

def e3_c(a, b, cfg):
    """E3 of one configuration by tasep1_shock --e3."""
    r = subprocess.run([fs.EXE_SHOCK, "--e3", repr(a), repr(b), cfg], check=True,
                       capture_output=True, text=True)
    return float(r.stdout)


def e3_exact(a, b, tau):
    """Reference E3 in exact rational arithmetic: s(x) = m(x) - c (N - x), c = (a + 1 - b)/2
    with a, b the decimal numbers as written; mean of the first and last argmax."""
    c = (Fraction(repr(a)) + 1 - Fraction(repr(b))) / 2
    N = len(tau)
    m = np.concatenate([np.cumsum(tau[::-1])[::-1], [0]])     # m(x) = sum_{i>x} tau_i
    s = [m[x] - c * (N - x) for x in range(N + 1)]
    best = max(s)
    xs = [x for x in range(N + 1) if s[x] == best]
    return 0.5 * (xs[0] + xs[-1])


def test_U():
    N = 50
    bad = []
    for p, (a, b) in fs.POINTS.items():
        for x in (0, 1, 17, 37, 49, 50):
            got = e3_c(a, b, "0" * x + "1" * (N - x))
            if got != x:
                bad.append(f"{p} x={x}: {got:g}")
    report("U1 E3 sharp wall (sites 1..x empty, x+1..N full), N = 50, x = 0, 1, 17, 37, 49, 50, "
           "points S-a..S-d", "E3 = x exactly", f"wrong: {bad or 'none'} (24 cases)", not bad)
    cases = [((0.1, 0.1), "001011", 3.0, "c = 0.5 (exact in binary)"),
             ((0.1, 0.3), "11000", 2.5, "c = 0.4: s(0) = s(5) = 0; version 1.1 gave 5.0"),
             ((0.3, 0.1), "11010", 2.5, "c = 0.6: s(0) = s(5) = 0; version 1.1 gave 0.0")]
    res = [(cfg, e3_c(a, b, cfg), want, why) for (a, b), cfg, want, why in cases]
    report("U2 E3 ties (two argmax): mean of the first and last argmax",
           "; ".join(f"{cfg}: {want:g} ({why})" for cfg, _, want, why in res),
           "; ".join(f"{cfg}: {got:g}" for cfg, got, _, _ in res),
           all(got == want for _, got, want, _ in res))
    rng = np.random.default_rng(9040)
    N, x0, K = 200, 80, 100
    bad, dev = 0, []
    for p, (a, b) in fs.POINTS.items():
        for _ in range(K):
            tau = (rng.random(N) < np.where(np.arange(1, N + 1) <= x0, a, 1 - b)).astype(int)
            got, want = e3_c(a, b, "".join(map(str, tau))), e3_exact(a, b, tau)
            bad += got != want
            dev.append(got - x0)
    report(f"U3 E3 noisy wall: Bernoulli plateaus alpha, 1 - beta split at x0 = {x0}, N = {N}, "
           f"{K} configurations per point S-a..S-d", "E3 = exact rational-arithmetic reference "
           "(argmax of m(x) - c(N - x), ties: mean of first and last)",
           f"differing: {bad} of {4 * K}; E3 - x0: mean {np.mean(dev):+.2f}, rms "
           f"{math.sqrt(np.mean(np.square(dev))):.2f}", bad == 0)
    N, a, b, x0, M = 200, 0.1, 0.3, 60, 20000
    o = os.path.join(fs.DATA, "U4_bernoulli_start.csv")
    subprocess.run([fs.EXE_SHOCK, str(N), repr(a), repr(b), "1", "1", str(M), "9030", "--init",
                    "bernoulli", str(x0), "--out", o], check=True, stderr=subprocess.DEVNULL)
    out = tk.read_output(o)
    g = tk.table(out, "grid")
    m, v = g[0, 2], g[0, 3]
    mu, var = a * x0 + (1 - b) * (N - x0), a * (1 - a) * x0 + b * (1 - b) * (N - x0)
    z = (m - mu) / math.sqrt(v / M)
    zv = (v - var) / (var * math.sqrt(2 / (M - 1)))
    rho = tk.table(out, "profile_t")[0, 2:]
    rl, rr = rho[:x0].mean(), rho[x0:].mean()
    zl = (rl - a) / math.sqrt(a * (1 - a) / (M * x0))
    zr = (rr - (1 - b)) / math.sqrt(b * (1 - b) / (M * (N - x0)))
    report(f"U4 init_bernoulli: n(0), N = {N}, alpha = {a:g}, beta = {b:g}, x0 = {x0}, "
           f"{M} runs (seeds 9030 + r)",
           f"mean n(0) = alpha x0 + (1-beta)(N-x0) = {mu:g} within 3 sigma",
           f"{m:.3f} +/- {math.sqrt(v / M):.3f} (z = {z:+.2f}); also var n(0) = {v:.2f} vs "
           f"{var:.2f} (z = {zv:+.2f}), mean density sites 1..x0 = {rl:.4f} (z = {zl:+.2f}), "
           f"x0+1..N = {rr:.4f} (z = {zr:+.2f})", abs(z) < 3)


# ---- S2, S3: P(n) ------------------------------------------------------------------------

def pn_merged(out, m):
    pb = tk.table(out, "P_n_blocks")
    lens, P = pb[:, 1], pb[:, 2:]
    B = lens.size // m
    w = lens[:B * m]
    return (P[:B * m] * w[:, None]).reshape(B, m, -1).sum(1) / w.reshape(B, m).sum(1)[:, None]


def test_S2(R):
    o = R["steady"]["S2_N10"]
    info = tk.block_rule(o)
    X = pn_merged(o, info["m"])
    exact = EX.master_observables(10, 0.2, 0.2)["P_n"]
    Xd, mu = X[:, :-1], exact[:-1]                       # constraint sum P = 1: drop n = N
    B, p = Xd.shape
    mean, err = Xd.mean(0), Xd.std(0, ddof=1) / math.sqrt(B)
    z = (mean - mu) / err
    lim = z_limit(B)
    if B <= p:
        report("S2 P(n) N=10 a=b=0.2 vs master equation", "T^2", "B <= p", "RUN TOO SHORT")
        return
    F, pval, (lo, hi) = tk.hotelling(Xd, mu)
    n_out = int(np.sum(np.abs(z) > lim))
    status = "INCONCLUSIVE" if info["mode"] == "FALLBACK" else \
        (lo <= F <= hi and n_out == 0)
    report("S2 P(n) N=10 alpha=beta=0.2 vs master equation (n = 0..9; n = 10 dropped)",
           f"T^2: F({p},{B - p}) two-sided 99.73 %; none > t({B - 1}) limit {lim:.2f}",
           f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pval:.3f}; max abs(z) = "
           f"{np.max(np.abs(z)):.2f}; rule v2 {info['mode']}: tau_int = {info['tau']:.4g} "
           f"+/- {info['relerr']:.0%}, B = {B}", status)


def test_S3(R):
    N, a = fs.TS_N, fs.CAL_A
    o = R["steady"][f"S3_N{N}"]
    lo_n, hi_n = 15, 35
    margin = 2 * math.sqrt(N)
    while lo_n < N * a + margin:          # window must lie 2 sqrt(N) inside [N a, N(1-a)]
        lo_n += 1
    while hi_n > N * (1 - a) - margin:
        hi_n -= 1
    info = tk.block_rule(o)
    X = pn_merged(o, info["m"])
    plat = X[:, lo_n:hi_n + 1].mean(1)
    m, e = plat.mean(), plat.std(ddof=1) / math.sqrt(plat.size)
    ref = 1 / (N * (1 - 2 * a))
    report(f"S3 P(n) plateau N={N} alpha=beta={a:g}, mean over n = {lo_n}..{hi_n} "
           f"(15..35 shrunk: 2 sqrt(N) = {margin:.1f} inside [{N * a:g}, {N * (1 - a):g}])",
           f"within 10 % of 1/[N(1-2a)] = {ref:.4f} (thesis Fig. 4.5: ~0.024)",
           f"{m:.5f} +/- {e:.5f} ({100 * (m / ref - 1):+.1f} %); B = {plat.size} (rule v2 "
           f"{info['mode']})", abs(m / ref - 1) < 0.10)


# ---- S4: linear profile on the coexistence line --------------------------------------------

def test_S4(R):
    rho_ex = EX.density_profile(100, 0.1, 0.1)
    T = 5e7
    while True:
        o = fs.run_jobs([fs.s4_job(T)])[fs.s4_job(T).name]
        prof = tk.table(o, "profile")
        n_before = len(tk.RESULTS)
        tk.profile_test(f"S4 rho_i N=100 alpha=beta=0.1 vs exact finite-N profile, T = {T:.0e}",
                        [o], lambda bl: bl[0], rho_ex, (prof[:, 1] - rho_ex) / prof[:, 2])
        status = tk.RESULTS[n_before][3]
        if status != "RUN TOO SHORT" or 2 * T > S4_T_MAX:
            break
        T *= 2
    return status


# ---- S5-S9: velocity and diffusion ---------------------------------------------------------

def v_line(F, est, extra=""):
    s = f"{F['v']:+.5f} +/- {F['v_boot']:.5f} (boot; naive {F['v_naive']:.5f}{extra})"
    return s


def test_S5(R):
    for name, E in R["ens"].items():
        if E["p"] == "S-a" or E["role"] == "val":
            continue
        v_th = E["b"] - E["a"]
        tag = f"{E['p']} N={E['N']}"
        if E["role"] == "main":
            for est, what in (("E2", "identity: current conservation"),
                              ("E3", "least-squares step: the real test of v = beta - alpha")):
                F = E[est]
                z = (F["v"] - v_th) / F["v_boot"]
                report(f"S5 v {tag} {est} ({what}), Bernoulli start x0 = {E['x0']}",
                       f"beta - alpha = {v_th:+g}, within 3 sigma",
                       v_line(F, est) + f"; z = {z:+.2f}; {100 * (F['v'] / v_th - 1):+.1f} %",
                       abs(z) < 3)
        F1 = E["E1"]
        rel = (F1["v"] - v_th) / abs(v_th)
        neg = E["role"] == "e1neg"
        report(f"S5 v {tag} E1, in-ensemble calibration"
               + (" (sharp start; negative result, kept)" if neg else " (reported)"),
               f"beta - alpha = {v_th:+g}, within 10 % (theory, not tuned)",
               v_line(F1, "E1", f"; calib {E['E1_sys']['v']:.5f}") + f"; {100 * rel:+.1f} %",
               "reported (negative result)" if neg else "reported")
        if neg:
            note_e1 = ("outside 10 %: regression dilution, plateau number noise flattens "
                       "x_s(n)" if abs(rel) >= 0.10 else "within 10 %")
            tk.RESULTS[-1] = tk.RESULTS[-1][:2] + (tk.RESULTS[-1][2] + "; " + note_e1,
                                                    tk.RESULTS[-1][3])


def test_S6(R):
    for N, C in R["calib_steady"].items():
        s, e, _ = C["slope"]
        report(f"S6 calibration slope dn/dx_s, steady state N={N} alpha=beta=0.1",
               "assumed -drho = -0.8; thesis N=50: ~ -1.1",
               f"{s:.4f} +/- {e:.4f} (fit over 0.2N..0.8N; error from 8 seeds)", "reported")
    for name, E in R["ens"].items():
        if "calib_ens" not in E:
            continue
        s, e, _ = E["calib_ens"]["slope"]
        d = 1 - E["a"] - E["b"]
        report(f"S6 calibration slope dn/dx_s, in-ensemble {E['p']} N={E['N']}",
               f"assumed -drho = {-d:g}", f"{s:.4f} +/- {e:.4f} (8 groups of runs)",
               "reported")
    test_S6_Q5(R)


def test_S6_Q5(R):
    """Question 5: is the thesis slope ~ -1.1 at N = 50 an in-ensemble calibration? The
    in-ensemble slope at S-a, N = 50 vs -1.1 and vs the straight line s(N) = s_inf + A/N
    through the in-ensemble S-a slopes at N = 100, 200, 400 (weighted), extrapolated to 50."""
    Ns = (100, 200, 400)
    sl = np.array([R["ens"][f"E_Sa_N{N}"]["calib_ens"]["slope"][:2] for N in Ns])
    A = np.vstack([np.ones(3), 1 / np.array(Ns, float)]).T
    w = 1 / sl[:, 1] ** 2
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    coef = C @ (A.T @ (w * sl[:, 0]))
    chi2 = float(np.sum(w * (sl[:, 0] - A @ coef) ** 2))
    j = np.array([1, 1 / 50])
    pred, epred = float(j @ coef), math.sqrt(j @ C @ j)
    E = R["ens"]["E_Sa_N50"]
    s50, e50, _ = E["calib_ens"]["slope"]
    s_st = R["calib_steady"][50]["slope"]
    z_ex = (s50 - pred) / math.hypot(e50, epred)
    report("S6 Q5: in-ensemble calibration slope dn/dx_s, S-a N=50 (sharp wall, T = 150, "
           "seeds 50000 + r)", "thesis N=50: ~ -1.1 (read off Fig. 4.4, no error); 1/N "
           f"extrapolation of the in-ensemble S-a slopes N = 100, 200, 400: {pred:.4f} +/- "
           f"{epred:.4f} (s_inf = {coef[0]:.4f}, chi2 = {chi2:.2f} for 1 dof)",
           f"{s50:.4f} +/- {e50:.4f} (8 groups of runs); vs -1.1: {s50 + 1.1:+.4f} "
           f"({100 * (s50 / -1.1 - 1):+.1f} %); vs extrapolation: z = {z_ex:+.2f}; steady state "
           f"N=50: {s_st[0]:.4f} +/- {s_st[1]:.4f}", "reported")


def paired_variant(E, est, sel=None, step=1):
    """Variant fit with the bootstrap resamples of the baseline: (variant, sigma_diff)."""
    F = E[est]
    t, x = F["t"], F["x"]
    s = F["sel"].copy() if sel is None else sel
    if step > 1:
        k = np.nonzero(s)[0]
        s = np.zeros_like(s)
        s[k[::step]] = True
    V = fs.fit_vD(x, t, s)
    boot = np.array([[r["v"], r["D"]] for r in (fs.fit_vD(x, t, s, idx) for idx in F["idx"])])
    d = boot - F["boot"]
    return V, d[:, 0].std(ddof=1), d[:, 1].std(ddof=1)


def s7_variants(R, name, ests):
    """Window, sampling and run-number variants of one ensemble (paired / nested bootstrap)."""
    E = R["ens"][name]
    t = E["E2"]["t"]
    k0, k1 = E["k"]
    o = E["out"]
    for est in ests:
        F = E[est]
        base = f"{est}: v = {F['v']:+.4f}, D = {F['D']:.4f}"
        variants = []
        s = np.zeros(t.size, bool)
        if E["t_min"] > 0:
            s[(t >= 1.5 * E["t_min"]) & (np.arange(t.size) <= k1)] = True
            variants.append(("window start 1.5 t_min", s, 1))
        else:                             # Bernoulli start, t_min = 0: start at t_end / 4
            s[(t >= 0.25 * t[k1]) & (np.arange(t.size) <= k1)] = True
            variants.append((f"window start t_end/4 = {0.25 * t[k1]:g} (t_min = 0)", s, 1))
        s = np.zeros(t.size, bool)        # (the 0.15N..0.85N / 1 % rule cuts nothing here)
        s[k0:k1 + 1] = True
        s &= t <= 0.5 * t[k1]
        variants.append((f"window end halved (t <= {0.5 * t[k1]:g})", s, 1))
        variants.append(("n_obs = 20 (every 2nd grid point)", None, 2))
        for label, sel, step in variants:
            V, dv, dD = paired_variant(E, est, sel, step)
            zv, zD = (V["v"] - F["v"]) / dv, (V["D"] - F["D"]) / dD
            report(f"S7 {name} {est}: {label}", f"baseline {base}; |z| < 3 (paired bootstrap)",
                   f"v = {V['v']:+.4f} (z = {zv:+.2f}), D = {V['D']:.4f} (z = {zD:+.2f})",
                   abs(zv) < 3 and abs(zD) < 3)
        conv = None if est != "E1" else fs.xs_converter(R["calib_steady"][E["N"]]["rows"])[0]
        H = fs.analyse_ensemble(o, E["N"], E["a"], E["b"], conv, E["k"], runs=E["out_M"] // 2,
                                e3=est == "E3")
        sv = math.sqrt(abs(H["v_boot"] ** 2 - F["v_boot"] ** 2))
        sD = math.sqrt(abs(H["D_boot"] ** 2 - F["D_boot"] ** 2))
        zv, zD = (H["v"] - F["v"]) / sv, (H["D"] - F["D"]) / sD
        report(f"S7 {name} {est}: M = {E['out_M'] // 2} (first half of the runs)",
               f"baseline {base}; |z| < 3 (nested: var(diff) = var(M/2) - var(M))",
               f"v = {H['v']:+.4f} (z = {zv:+.2f}), D = {H['D']:.4f} (z = {zD:+.2f})",
               abs(zv) < 3 and abs(zD) < 3)


def test_S7(R):
    for name, E in R["ens"].items():
        E["out_M"] = E["E2"]["x"].shape[0]
    s7_variants(R, "E_Sa_N200", ("E2", "E3", "E1"))
    for name in ("E_Sb_N400", "E_Sc_N400", "E_Sd_N400"):
        s7_variants(R, name, ("E3", "E2"))
    E = R["ens"]["E_Sa_N200"]
    for est in ("E2", "E3", "E1"):
        Fb = E[est]
        for N in (100, 400):
            G = R["ens"][f"E_Sa_N{N}"][est]
            z = (G["D"] - Fb["D"]) / math.hypot(G["D_boot"], Fb["D_boot"])
            zv = G["v"] / G["v_boot"]
            report(f"S7 S-a {est}: N = {N} vs N = 200 (independent ensembles)",
                   "D equal within 3 sigma; v = 0 within 3 sigma",
                   f"D = {G['D']:.4f} +/- {G['D_boot']:.4f} vs {Fb['D']:.4f} +/- "
                   f"{Fb['D_boot']:.4f} (z = {z:+.2f}); v = {G['v']:+.5f} (z = {zv:+.2f})",
                   abs(z) < 3 and abs(zv) < 3)
        zv = Fb["v"] / Fb["v_boot"]
        report(f"S7 S-a {est}: N = 200, v = 0 on the coexistence line", "v = 0 within 3 sigma",
               v_line(Fb, est) + f"; z = {zv:+.2f}", abs(zv) < 3)
    Ec = E["E1_ens"]
    z = (Ec["D"] - E["E1"]["D"]) / math.hypot(Ec["D_boot"], E["E1"]["D_boot"])
    report("S7 E_Sa_N200 E1: in-ensemble vs steady-state calibration (Part L weak point)",
           "D consistent (reported; same runs, so the z is conservative)",
           f"D = {Ec['D']:.4f} vs {E['E1']['D']:.4f} (z = {z:+.2f}); v = {Ec['v']:+.5f} vs "
           f"{E['E1']['v']:+.5f}", "reported")


def test_S8(R):
    c, d = R["ens"]["E_Sc_N400"], R["ens"]["E_Sd_N400"]
    for est in ("E2", "E3"):
        Fc, Fd = c[est], d[est]
        zv = (Fc["v"] + Fd["v"]) / math.hypot(Fc["v_boot"], Fd["v_boot"])
        zD = (Fc["D"] - Fd["D"]) / math.hypot(Fc["D_boot"], Fd["D_boot"])
        report(f"S8 particle-hole symmetry S-c vs S-d, N=400 (mirrored Bernoulli starts), {est}",
               "v(a,b) = -v(b,a), D(a,b) = D(b,a), within 3 sigma",
               f"v: {Fc['v']:+.5f} / {Fd['v']:+.5f} (z = {zv:+.2f}); D: {Fc['D']:.4f} / "
               f"{Fd['D']:.4f} (z = {zD:+.2f})", abs(zv) < 3 and abs(zD) < 3)


def test_S9(R):
    for name, E in R["ens"].items():
        if E["role"] != "main":
            continue
        D_th = fs.theory(E["a"], E["b"])[1]
        for est in ("E2", "E3") + (("E1",) if E["p"] == "S-a" else ()):
            F = E[est]
            extra = f", calib {E['E1_sys']['D'] / D_th:.3f}" if est == "E1" else ""
            report(f"S9 D {E['p']} N={E['N']} {est}",
                   f"D_DWT = {D_th:.4f} (approximate theory)",
                   f"D = {F['D']:.4f} +/- {F['D_boot']:.4f} (naive {F['D_naive']:.4f}); "
                   f"D/D_DWT = {F['D'] / D_th:.3f} +/- {F['D_boot'] / D_th:.3f}{extra}",
                   "reported")
    # weighted mean of E3 D/D_DWT at S-a over N = 100, 200, 400 (independent ensembles)
    D_th = fs.theory(*fs.POINTS["S-a"])[1]
    r = np.array([R["ens"][f"E_Sa_N{N}"]["E3"]["D"] / D_th for N in (100, 200, 400)])
    e = np.array([R["ens"][f"E_Sa_N{N}"]["E3"]["D_boot"] / D_th for N in (100, 200, 400)])
    w = 1 / e ** 2
    m, em = np.sum(w * r) / np.sum(w), 1 / math.sqrt(np.sum(w))
    chi2 = float(np.sum(w * (r - m) ** 2))
    report("S9 S-a E3: weighted mean of D/D_DWT over N = 100, 200, 400",
           "1 (approximate theory); chi2 for 2 dof",
           f"{m:.3f} +/- {em:.3f}; chi2 = {chi2:.2f} for 2 dof (p = {chi2_dist.sf(chi2, 2):.3f})",
           "reported")
    test_S9_Sb(R)


def half_fits(F, sel):
    """D from the first and the second half of the window (disjoint grid points), paired
    bootstrap z of the difference."""
    k = np.nonzero(sel)[0]
    h = k.size // 2
    out = []
    for kk in (k[:h + 1], k[h + 1:]):
        s = np.zeros_like(sel)
        s[kk] = True
        V = fs.fit_vD(F["x"], F["t"], s)
        b = np.array([fs.fit_vD(F["x"], F["t"], s, idx)["D"] for idx in F["idx"]])
        out.append((V["D"], b, F["t"][kk[0]], F["t"][kk[-1]]))
    d = out[1][1] - out[0][1]
    return out, (out[1][0] - out[0][0]) / d.std(ddof=1)


def ctest(ok):
    """Status of a row whose criterion is on the curvature c (not on D/D_DWT)."""
    return "pass (c test)" if ok else "FAIL (c test)"


def quad_fit(F, sel):
    """Var[x_s] = a + 2 D t + c t^2 (weighted, weights of fit_vD): D, c and bootstrap errors."""
    x, t = F["x"], F["t"]
    _, v, _, sv = fs.point_errors(x)
    tt, w = t[sel], 1 / sv[sel] ** 2
    A = np.vstack([np.ones_like(tt), tt, tt ** 2]).T
    C = np.linalg.inv(A.T @ (A * w[:, None]))

    def coef(var):
        return C @ (A.T @ (w * var[sel]))
    c = coef(v)
    b = np.array([coef(x[idx].var(0, ddof=1)) for idx in F["idx"]])
    return c[1] / 2, b[:, 1].std(ddof=1) / 2, c[2], b[:, 2].std(ddof=1)


def test_S9_Sb(R):
    """S-b: D/D_DWT = 1.15 at N = 400. (a) first vs second half of the window, (b) quadratic
    term of Var[x_s], (c) D/D_DWT vs N (N = 800 with the same Bernoulli start rule)."""
    D_th = fs.theory(*fs.POINTS["S-b"])[1]
    for N in (400, 800):
        E = R["ens"][f"E_Sb_N{N}"]
        for est in ("E3", "E2"):
            F = E[est]
            (h1, h2), z = half_fits(F, F["sel"])
            report(f"S9 S-b N={N} {est}: D, first vs second half of the window",
                   "equal within 3 sigma (paired bootstrap)",
                   f"t = {h1[2]:g}..{h1[3]:g}: D/D_DWT = {h1[0] / D_th:.3f} +/- "
                   f"{h1[1].std(ddof=1) / D_th:.3f}; t = {h2[2]:g}..{h2[3]:g}: "
                   f"{h2[0] / D_th:.3f} +/- {h2[1].std(ddof=1) / D_th:.3f}; z = {z:+.2f}",
                   abs(z) < 3)
            Dq, eDq, c, ec = quad_fit(F, F["sel"])
            report(f"S9 S-b N={N} {est}: Var[x_s] = a + 2Dt + ct^2",
                   "c = 0 within 3 sigma (bootstrap)",
                   f"c = {c:.3e} +/- {ec:.3e} (z = {c / ec:+.2f}); D/D_DWT = "
                   f"{Dq / D_th:.3f} +/- {eDq / D_th:.3f} (linear fit: "
                   f"{F['D'] / D_th:.3f} +/- {F['D_boot'] / D_th:.3f})", ctest(abs(c / ec) < 3))
    rows = []
    for name, E in R["ens"].items():
        if E["p"] == "S-b" and E["role"] not in ("rep", "val"):
            F = E["E3"]
            start = "sharp wall N/2, T = %g" % E["T"] if E["x0"] is None else \
                "Bernoulli x0 = %d, T = %g" % (E["x0"], E["T"])
            rows.append(f"N={E['N']} ({start}): {F['D'] / D_th:.3f} +/- "
                        f"{F['D_boot'] / D_th:.3f}")
    a, b = R["ens"]["E_Sb_N400"]["E3"], R["ens"]["E_Sb_N800"]["E3"]
    z = (b["D"] - a["D"]) / math.hypot(a["D_boot"], b["D_boot"])
    report("S9 S-b E3: D/D_DWT vs N (first seeds)", "approximate theory: 1; no N trend expected",
           "; ".join(rows) + f"; N=800 vs N=400: z = {z:+.2f}", "reported")
    test_S9_Sb_pooled(R, D_th)
    cpool = test_S9_Sb_val(R, D_th)
    syn = {N: test_S9_synthetic(R, N, cpool) for N in (400, 800)}
    for i, (test, exp, meas, st) in enumerate(tk.RESULTS):   # note on the S-b FAIL rows
        for N, (verdict, r, er, zr, zc) in R["Sb_verdict"].items():
            if st.startswith("FAIL") and (test.startswith(f"S7 E_Sb_N{N}") or
                                          test.startswith(f"S9 S-b N={N}")):
                c, ec = cpool[(N, "E3")]
                f, ef, K, kurt, ekurt, nval, kval = syn[N]
                tk.RESULTS[i] = (test, exp, meas + f"; all seeds pooled at N={N}: D/D_DWT = "
                                 f"{r:.3f} +/- {er:.3f}, {verdict}; error validated over 14 seed "
                                 "sets; isolated 3-sigma values; heavier-tailed c than Gaussian: "
                                 "hypothesis, not supported by the test (Gaussian synthetic "
                                 f"ensembles: abs(z) > 3 in {100 * f:.2f} +/- {100 * ef:.2f} % of "
                                 f"{K}, normal 0.27 %; measured excess kurtosis of the displacement "
                                 f"{kurt:+.3f} +/- {ekurt:.3f}; the {nval} validation sets, run after "
                                 f"this FAIL, have abs(z) > 3 in {kval}); pooled c: {c:.2e} +/- "
                                 f"{ec:.2e} (z = {c / ec:+.2f})", st)
    test_S9_E2_bias(R)


def pooled(R, N, est):
    """All seeds of S-b at N pooled (main + rep ensembles): fit dict like analyse_ensemble."""
    Es = [E for E in R["ens"].values() if E["p"] == "S-b" and E["N"] == N
          and E["role"] in ("main", "rep")]
    sel = Es[0][est]["sel"]
    assert all(np.array_equal(E[est]["sel"], sel) for E in Es), "windows differ"
    x, t = np.vstack([E[est]["x"] for E in Es]), Es[0][est]["t"]
    F = fs.fit_vD(x, t, sel)
    boot, idx = fs.bootstrap(x, t, sel)
    F.update(v_boot=boot[:, 0].std(ddof=1), D_boot=boot[:, 1].std(ddof=1), x=x, t=t, sel=sel,
             idx=idx, M=x.shape[0], seeds=[E["s0"] for E in Es])
    return F


def test_S9_Sb_pooled(R, D_th):
    """Decision rule fixed before the new-seed runs (2026-11-28): pool all seeds per N; if the
    pooled E3 D/D_DWT is within 2 sigma of 1 and c is consistent with 0 (|z| < 3): 'S-b excess
    not reproduced; consistent with a fluctuation'; if still >= 3 sigma: open result
    (question 6 in SHOCK_1SPECIES.md)."""
    for N in (400, 800):
        rep = [E for E in R["ens"].values() if E["p"] == "S-b" and E["N"] == N
               and E["role"] == "rep"]
        for est in ("E3", "E2"):
            for E in rep:
                F = E[est]
                Dq, eDq, c, ec = quad_fit(F, F["sel"])
                report(f"S9 S-b N={N} {est}: new seeds (seed0 = {E['s0']})",
                       "D/D_DWT = 1 (approximate theory); c = 0 within 3 sigma",
                       f"D/D_DWT = {F['D'] / D_th:.3f} +/- {F['D_boot'] / D_th:.3f} "
                       f"(z = {(F['D'] / D_th - 1) / (F['D_boot'] / D_th):+.2f}); "
                       f"c = {c:.3e} +/- {ec:.3e} (z = {c / ec:+.2f})", ctest(abs(c / ec) < 3))
            P = pooled(R, N, est)
            r, er = P["D"] / D_th, P["D_boot"] / D_th
            Dq, eDq, c, ec = quad_fit(P, P["sel"])
            zr, zc = (r - 1) / er, c / ec
            if est == "E3":
                verdict = ("S-b excess not reproduced; consistent with a fluctuation"
                           if abs(zr) < 2 and abs(zc) < 3 else
                           "open result (question 6)" if abs(zr) >= 3 else
                           "between 2 and 3 sigma: not covered by the rule, kept open")
                R.setdefault("Sb_verdict", {})[N] = (verdict, r, er, zr, zc)
            report(f"S9 S-b N={N} {est}: all seeds pooled (M = {P['M']})",
                   "decision rule: |D/D_DWT - 1| < 2 sigma and |z_c| < 3 -> fluctuation; "
                   ">= 3 sigma -> open result",
                   f"D/D_DWT = {r:.3f} +/- {er:.3f} (z = {zr:+.2f}); c = {c:.3e} +/- {ec:.3e} "
                   f"(z = {zc:+.2f})" + (f"; verdict: {verdict}" if est == "E3" else ""),
                   "reported")


def test_S9_Sb_val(R, D_th):
    """S-b, 14 independent seed sets per N (main, rep and the 12 val sets): (1) the bootstrap
    error of c against the seed-to-seed spread of c; (2) c (and D) from all 14 sets pooled,
    the final curvature test at S-b; (3) the spread of the measured t_min (Bernoulli rule)
    over the sets. Common window for (1), (2): the whole grid 0..T (the window of the main
    and rep sets; the t_min rule of a few val sets moves their own start by chance, which
    would change the error of c from set to set). Returns {(N, est): (c, err)} of the pooled
    fits."""
    out = {}
    for N in (400, 800):
        Es = [E for E in R["ens"].values() if E["p"] == "S-b" and E["N"] == N
              and E["role"] in ("main", "rep", "val")]
        K = len(Es)
        for est in ("E3", "E2"):
            sel = np.ones(Es[0][est]["t"].size, bool)
            q = np.array([quad_fit(E[est], sel) for E in Es])
            c, ec = q[:, 2], q[:, 3]
            z = c / ec
            ratio = c.std(ddof=1) / ec.mean()
            report(f"S9 S-b N={N} {est}: error of c validated over {K} independent seed sets",
                   "sd of c over the sets / mean bootstrap error = 1 within the sd's own "
                   f"uncertainty (+/- {100 / math.sqrt(2 * (K - 1)):.0f} %); RMS z ~ 1",
                   f"sd(c) = {c.std(ddof=1):.2e}, mean error {ec.mean():.2e}: ratio = "
                   f"{ratio:.2f}; RMS z = {math.sqrt(np.mean(z ** 2)):.2f}; max |z| = "
                   f"{np.max(np.abs(z)):.2f}; z: " + " ".join(f"{v:+.1f}" for v in z),
                   "reported")
            P = fs.pool_sets(R, "S-b", N, est)
            Dq, eDq, cp, ecp = quad_fit(P, P["sel"])
            out[(N, est)] = (cp, ecp)
            report(f"S9 S-b N={N} {est}: all {K} seed sets pooled (M = {P['M']}), final "
                   "curvature test", "c = 0 within 3 sigma (reported); D/D_DWT = 1 "
                   "(approximate theory)",
                   f"c = {cp:.2e} +/- {ecp:.2e} (z = {cp / ecp:+.2f}); D/D_DWT = "
                   f"{P['D'] / D_th:.3f} +/- {P['D_boot'] / D_th:.3f} (linear), "
                   f"{Dq / D_th:.3f} +/- {eDq / D_th:.3f} (with c t^2)", "reported")
        tm = np.array([E["t_min"] for E in Es])
        T = Es[0]["T"]
        report(f"S9 S-b N={N}: measured t_min (Bernoulli rule, unchanged) over the {K} seed "
               "sets", "spread reported; rule kept as measured (no change after the fact)",
               f"mean {tm.mean():.1f}, sd {tm.std(ddof=1):.1f}, min {tm.min():g}, max "
               f"{tm.max():g} (T = {T:g}); t_min = 0 in {int(np.sum(tm == 0))} of {K}; values: "
               + " ".join(f"{v:g}" for v in tm), "reported")
    return out


SYN_K = 2000                     # synthetic ensembles per N (heavy-tail check of c)


def test_S9_synthetic(R, N, cpool):
    """Heavy-tail check of the c test at S-b, N: K synthetic ensembles of M = 400 Gaussian
    random walkers with the pooled E3 v and D, a Gaussian start offset and white Gaussian
    E3-sized position noise, on the same grid, with the same fit (whole grid) and the same
    bootstrap resamples (default_rng(BOOT_SEED)) as one seed set. Noise variance from the
    pooled data: s_eta^2 = (mean_k Var[x(t_k+1) - x(t_k)] - 2 D dt)/2; start offset
    variance Var[x(0)] - s_eta^2. Reports the fraction of |z_c| > 3 and, for comparison,
    the measured sets. Returns (fraction, its binomial error, K, excess kurtosis of the
    measured displacement, its error, number of val sets, val sets with abs(z) > 3)."""
    P = fs.pool_sets(R, "S-b", N, "E3")
    x, t = P["x"], P["t"]
    dt = t[1] - t[0]
    s_eta2 = max(0.0, (np.diff(x, axis=1).var(0, ddof=1).mean() - 2 * P["D"] * dt) / 2)
    s_0 = math.sqrt(max(0.0, x[:, 0].var(ddof=1) - s_eta2))
    M, nk = 400, t.size
    idx = np.random.default_rng(fs.BOOT_SEED).integers(0, M, size=(fs.B_BOOT, M))
    sel = np.ones(nk, bool)
    rng = np.random.default_rng(37100 + N)
    z = np.empty(SYN_K)
    for k in range(SYN_K):
        steps = rng.normal(0.0, math.sqrt(2 * P["D"] * dt), (M, nk - 1))
        walk = np.concatenate([np.zeros((M, 1)), np.cumsum(steps, axis=1)], axis=1)
        xs = (rng.normal(0.0, s_0, (M, 1)) + P["v"] * t + walk
              + rng.normal(0.0, math.sqrt(s_eta2), (M, nk)))
        _, _, c, ec = quad_fit({"x": xs, "t": t, "idx": idx}, sel)
        z[k] = c / ec
    f = float(np.mean(np.abs(z) > 3))
    ef = math.sqrt(max(f, 1 / SYN_K) * (1 - f) / SYN_K)
    Es = [E for E in R["ens"].values() if E["p"] == "S-b" and E["N"] == N
          and E["role"] in ("main", "rep", "val")]
    zr = np.array([q[2] / q[3] for q in (quad_fit(E["E3"], sel) for E in Es)])
    val = np.array([E["role"] == "val" for E in Es])
    kval = int(np.sum(np.abs(zr[val]) > 3))
    kr = int(np.sum(np.abs(zr) > 3))
    p_ge = float(1 - sum(math.comb(zr.size, j) * f ** j * (1 - f) ** (zr.size - j)
                         for j in range(kr)))
    d = x[:, -1] - x[:, 0]
    d = d - d.mean()
    kurt = float(np.mean(d ** 4) / np.mean(d ** 2) ** 2 - 3)
    report(f"S9 S-b N={N} E3: c test on {SYN_K} synthetic Gaussian ensembles (M = 400, same "
           "grid, fit and bootstrap)", "heavy-tail check (reported): a normal z_c gives "
           "abs(z) > 3 in 0.27 %, sd(z) = 1",
           f"abs(z) > 3: {100 * f:.2f} +/- {100 * ef:.2f} %; sd(z) = {z.std(ddof=1):.3f}; "
           f"max abs(z) = {np.max(np.abs(z)):.2f}; input v = {P['v']:.4f}, D = {P['D']:.4f}, "
           f"s_eta = {math.sqrt(s_eta2):.2f}, start sd {s_0:.2f}; measured sets: abs(z) > 3 in "
           f"{kr} of {zr.size} (P(>= {kr}) = {p_ge:.3f} at the synthetic rate), in {kval} of "
           f"the {int(val.sum())} validation sets; excess kurtosis of x_E3(T) - x_E3(0), "
           f"pooled M = {d.size}: {kurt:+.3f} +/- {math.sqrt(24 / d.size):.3f}", "reported")
    return f, ef, SYN_K, kurt, math.sqrt(24 / d.size), int(val.sum()), kval


def test_S9_E2_bias(R):
    """E2 - E3 in D: the plateau number noise [x a(1-a) + (N-x) b(1-b)]/drho^2 in Var[x_E2]
    changes as the wall moves at speed v: predicted shift v[a(1-a) - b(1-b)]/(2 drho^2)."""
    for name in ("E_Sb_N400", "E_Sb_N800", "E_Sc_N400", "E_Sd_N400"):
        E = R["ens"][name]
        a, b = E["a"], E["b"]
        v, D_th, _, _ = fs.theory(a, b)
        dr = 1 - a - b
        pred = v * (a * (1 - a) - b * (1 - b)) / (2 * dr ** 2) / D_th
        F2, F3 = E["E2"], E["E3"]
        assert np.array_equal(F2["idx"], F3["idx"])
        d = (F2["boot"][:, 1] - F3["boot"][:, 1]) / D_th
        meas = (F2["D"] - F3["D"]) / D_th
        z = (meas - pred) / d.std(ddof=1)
        report(f"S9 E2 bias {E['p']} N={E['N']}: (D_E2 - D_E3)/D_DWT",
               f"predicted v[a(1-a)-b(1-b)]/(2 drho^2 D_DWT) = {pred:+.3f}",
               f"{meas:+.3f} +/- {d.std(ddof=1):.3f} (paired bootstrap); z = {z:+.2f}",
               "reported")


def notes(R):
    lines = ["", "Ensembles: start, boundary pre-check (sharp start: |v| T + 3 sqrt(2 D T) < 0.4 N; "
             "Bernoulli start at x0 = N/2 - vT/2: |v| T/2 + 3 sqrt(2 D T) < 0.4 N), measured "
             "t_min (sharp start: plateau fronts gone, N/(2(1-max(alpha,beta))) in brackets; "
             "Bernoulli start: E3 fits from t_min on agree with the second half within 2 sigma), "
             "fit window, E1 points outside the calibration table", "",
             "| ensemble | role | start | T | pre-check | t_min measured (estimate) | window | "
             "E1 untabulated points | CPU s |", "|---|---|---|---|---|---|---|---|---|"]
    for name, E in R["ens"].items():
        v, D, _, _ = fs.theory(E["a"], E["b"])
        sharp = E["x0"] is None
        chk = abs(v) * E["T"] * (1 if sharp else 0.5) + 3 * math.sqrt(2 * D * E["T"])
        t = E["E2"]["t"]
        cpu = E["out"]["header"].get("run_time_cpu_seconds", "?")
        lines.append(f"| {name} | {E['role']} | {'wall N/2' if sharp else 'Bernoulli x0 = %d' % E['x0']} "
                     f"| {E['T']:g} | {chk:.1f} < {0.4 * E['N']:g} | {E['t_min']:g} "
                     f"({E['t_min_est']:.4g}{'' if sharp else ', n/a'}) | {t[E['k'][0]]:g}..{t[E['k'][1]]:g} "
                     f"({E['k'][1] - E['k'][0] + 1} points) | "
                     + (f"{E['e1_untabulated']} of {E['e1_points']}" if "e1_points" in E
                        else "n/a (pass 1 only)") + f" | {cpu} |")
    return lines


def row(r):
    """One markdown table row; a '|' inside a cell (e.g. |z|) is escaped as '\\|'."""
    return "| " + " | ".join(str(c).replace("|", "\\|") for c in r) + " |"


def main():
    faulthandler.enable()             # a native crash (e.g. in BLAS/LAPACK) prints a stack
    if "--s1" in sys.argv[1:]:
        os.makedirs(fs.DATA, exist_ok=True)
        print("S1 and U1-U4 only (fresh runs)", flush=True)
        test_S1(None)
        test_U()
        print("\n".join(["| test | expected | measured +/- error | pass/fail |", "|---|---|---|---|"]
                        + [row(r) for r in tk.RESULTS]))
        return 0 if all(r[3] == "pass" for r in tk.RESULTS) else 1
    print("full run: calibration, ensembles, tests S1-S9, U1-U4 (about 10 min on 4 cores with "
          "a fresh data/)",
          flush=True)
    R = fs.analyse(True)
    print("analysis done, running the tests", flush=True)
    test_S1(R)
    test_U()
    test_S2(R)
    test_S3(R)
    test_S4(R)
    test_S5(R)
    test_S6(R)
    test_S7(R)
    test_S8(R)
    test_S9(R)
    lines = ["| test | expected | measured +/- error | pass/fail |", "|---|---|---|---|"]
    lines += [row(r) for r in tk.RESULTS]
    if tk.DETAILS:
        lines += ["", "S4: block-length rule", "",
                  "| test | mode | tau_int +/- rel. err. | W | L | L/tau_int | B | r1 | notes |",
                  "|---|---|---|---|---|---|---|---|---|"]
        lines += ["| " + " | ".join(row) + " |" for row in tk.DETAILS]
    lines += notes(R)
    counts = {}
    for r in tk.RESULTS:
        k = r[3].split(" ")[0]
        counts[k] = counts.get(k, 0) + 1
    lines += ["", ", ".join(f"{v} {k}" for k, v in counts.items())]
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(fs.DATA, "test_report_shock.md"), "w", newline="\n") as f:
        f.write(text + "\n")
    return 0 if set(counts) <= {"pass", "reported"} else 1


if __name__ == "__main__":
    sys.exit(main())
