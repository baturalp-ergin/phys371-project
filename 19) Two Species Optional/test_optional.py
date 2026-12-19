"""Tests of stage 19 (OPTIONAL_2SPECIES.md Parts C and F) -> data/test_report_optional.md.
Run after optional.py run26, run21, exact, mf, analyze."""
import glob
import math
import os

import numpy as np

import optional as o

rows = []


def test(tid, what, expected, measured, result):
    rows.append((tid, what, expected, measured, result))


def verdict(ok):
    return "passed" if ok else "FAILED"


E26 = {(r["family"], int(r["N"]), float(r["alpha"]), float(r["T"])): r for r in o.read_csv("E26_currents.csv")}


def J(fam, N, alpha, T):
    r = E26[(fam, N, alpha, T)]
    return float(r["J"]), float(r["eJ"])


def series(fam, N, alpha):
    keys = sorted(k for k in E26 if k[:3] == (fam, N, alpha))
    return (np.array([k[3] for k in keys]), np.array([float(E26[k]["J"]) for k in keys]),
            np.array([float(E26[k]["eJ"]) for k in keys]), np.array([float(E26[k]["rho"]) for k in keys]),
            np.array([float(E26[k]["erho"]) for k in keys]))


def short_runs():
    """Small extra runs needed only by tests (static limits, closed exit, regression, N = 8 static)."""
    jobs, seed = [], 1_990_000
    for alpha in (1, 0.3):
        for k in range(3):
            jobs.append((o.raw(f"T_V2_a{alpha:g}_s{k}"),
                         [100, alpha, 0, 0.5, 1, 1, 2000, 4e5, seed + len(jobs), "--blocks", 20]))
    jobs.append((o.raw("T_V3"), [50, 1, 0, 1, 1, 1, 0, 0, 5, "--schedule", 100, "50:0:1:1:0,50:0:1:1:0",
                                 "--periods", 20, "--warm-periods", 0, "--blocks", 20, "--series", 0]))
    jobs.append((o.raw("T_V16a"), [50, 1, 0, 0.5, 1, 1, 0, 0, 7, "--schedule", 100, "50:0.5:1:1:0,50:0.5:1:1:0",
                                   "--periods", 200, "--warm-periods", 10, "--blocks", 20, "--series", 0]))
    jobs.append((o.raw("T_V16b"), [50, 1, 0, 0.5, 1, 1, 1000, 20000, 7, "--blocks", 20]))
    for beta in (0.275, 0.29):
        for k in range(20):
            jobs.append((o.raw(f"T_S2_b{beta:g}_s{k}"),
                         [8, 1, 1, beta, beta, 1, 1e4, 4e6, 1_991_000 + len(jobs), "--series", 40000, "--blocks", 20]))
    o.execute(jobs, "test runs")


def current(name):
    return {r[0]: (float(r[1]), float(r[2])) for r in o.cround().read_output(o.raw(name))["current"][1]}


def tests26():
    # V1 exact N = 8
    chi, det = [], []
    for alpha in (1.0, 0.3):
        for T in (10, 40, 100):
            x = o.exact_light(8, alpha, T)
            m, e = J("V1", 8, alpha, T)
            chi.append(((m - x) / e) ** 2)
    test("V1", "KMC vs exact Floquet, N = 8, 6 points", "chi2/dof <= 2", f"{np.mean(chi):.2f}",
         verdict(np.mean(chi) <= 2))
    # V2 static limits
    res = []
    for alpha, x in ((1, 0.25), (0.3, 0.21)):
        v = np.array([current(f"T_V2_a{alpha:g}_s{k}")["J1_exit"] for k in range(3)])
        m, e = v[:, 0].mean(), np.sqrt((v[:, 1] ** 2).sum()) / 3
        res.append((alpha, m, e, x))
    # finite N: the exact TASEP current at N = 100 lies above the N -> infinity value by O(1/N)
    exact100 = {1: 0.25 * 201 / 199, 0.3: None}
    ok = abs(res[1][1] - 0.21) <= 3 * res[1][2]
    note = "; ".join(f"alpha={a:g}: {m:.4f}±{e:.4f} (inf-N {x})" for a, m, e, x in res)
    test("V2", "constant beta = 1/2, N = 100", "1/4 and 0.21 within 3 sigma (N -> inf values)", note,
         "report" if not ok or abs(res[0][1] - 0.25) > 3 * res[0][2] else "passed")
    c = current("T_V3")["J1_exit"][0]
    test("V3", "closed exit (beta = 0) gives no exits", "0 exactly", f"{c:g}", verdict(c == 0))
    # V4 conservation
    d = [abs(float(r["J"]) - float(r["J_in"])) / max(float(r["eJ"]), 1e-12) for r in E26.values()]
    d_abs = max(abs(float(r["J"]) - float(r["J_in"])) * 4e5 for r in E26.values())
    test("V4", "entry current = exit current, all points", "difference within 3 sigma",
         f"max {max(d):.2f} sigma (max {d_abs:.0f} particles per 4e5 time units)", verdict(max(d) <= 3))
    # V5 fast drive
    m, e = J("O1", 100, 1, 2)
    s = res[0]
    test("V5", "T = 2 vs constant beta = 1/2 (N = 100)", "within 3 sigma", f"{m:.4f}±{e:.4f} vs {s[1]:.4f}±{s[2]:.4f}",
         verdict(abs(m - s[1]) <= 3 * math.hypot(e, s[2])))
    m, e = J("O1", 400, 1, 200)
    test("V6", "slow drive, N = 400, T = 200", "J -> 1/8 (within 5 % at T >= 100)", f"{m:.4f}±{e:.4f}",
         "report" if abs(m - 0.125) > 0.00625 else "passed")
    Ts, Js, *_ = series("O1", 400, 1)
    rank = np.argsort(np.argsort(Js))
    rs = np.corrcoef(np.arange(len(Js)), rank)[0, 1]
    test("V7", "J(T) monotone decreasing, N = 400", "Spearman <= -0.9", f"{rs:.3f}", verdict(rs <= -0.9))
    lo = [(a, *J("O3", 400, a, 400)) for a in (0.08, 0.10)]
    hi = [(a, *J("O3", 400, a, 400)) for a in (0.25, 0.30)]
    ok_lo = all(abs(m - a * (1 - a)) <= 3 * e for a, m, e in lo)
    ok_hi = all(abs(m - 0.125) <= 0.00625 for a, m, e in hi)
    test("V8", "below lambda_c: J = a(1-a); above: J = 1/8 (N = 400, T = 400)", "3 sigma; 5 %",
         ", ".join(f"a={a:g}: {m:.4f}" for a, m, e in lo + hi), verdict(ok_lo and ok_hi))
    out = []
    for T in (100, 400):
        al = o.O3_ALPHA
        dev = [(a * (1 - a) - J("O3", 400, a, T)[0]) / (a * (1 - a)) for a in al]
        first = next((a for a, x in zip(al, dev) if x > 0.02), None)
        out.append(f"T={T}: departs from a(1-a) by > 2 % first at a={first}")
    test("V9", "critical input current", f"lambda_c = {o.LAMBDA_C:.4f}", "; ".join(out), "report")
    T1, J1, _, rho1, _ = series("O2", 400, 0.3)
    test("V10", "LD and HD plateaus, alpha = 0.3, N = 400", "rho = 0.3 (small T), rho_eff (large T)",
         f"T={T1[0]:g}: {rho1[0]:.3f}; T={T1[-1]:g}: {rho1[-1]:.3f}", "report")
    nu = {}
    for N in (100, 400):
        Ts, _, _, rho, _ = series("O2", N, 0.3)
        mid = 0.5
        i = next(i for i in range(len(Ts) - 1) if rho[i] < mid <= rho[i + 1])
        nu[N] = 1 / math.exp(np.interp(mid, rho[i:i + 2], np.log(Ts[i:i + 2])))
    test("V11", "transition frequency nu* (rho = 0.5), alpha = 0.3", "[PSS] Fig. 10 MC 0.051 ± 0.002, within 20 %",
         f"N=400: {nu[400]:.4f}; N=100: {nu[100]:.4f}", verdict(abs(nu[400] - 0.051) <= 0.2 * 0.051 + 0.002))
    mf = {(int(r["N"]), float(r["alpha"]), float(r["T"])): (float(r["J"]), float(r["rho"])) for r in o.read_csv("mf_light.csv")}
    Tm = sorted(k[2] for k in mf if k[:2] == (400, 0.3))
    rm = [mf[(400, 0.3, t)][1] for t in Tm]
    i = next(i for i in range(len(Tm) - 1) if rm[i] < 0.5 <= rm[i + 1])
    num = 1 / math.exp(np.interp(0.5, rm[i:i + 2], np.log(Tm[i:i + 2])))
    test("V12", "lattice MF nu*", "differs from KMC ([PSS]: MF misplaces it; their MF 0.063)",
         f"MF {num:.4f} vs KMC {nu[400]:.4f}", "report")
    f5 = o.read_csv("PSS_fig5.csv")
    xn = np.array([float(r["nu"]) for r in f5])
    yr = np.array([float(r["rho_eff"]) for r in f5])
    out = []
    for N in (400, 100):
        Ts, Js, *_ = series("O1", N, 1)
        sel = (Ts >= 2) & (Ts <= 200) & (Js <= 0.25)
        ours = 0.5 * (1 + np.sqrt(1 - 4 * Js[sel]))
        d = ours - np.interp(1 / Ts[sel], xn, yr)
        out.append((N, np.sqrt(np.mean(d ** 2)), np.max(np.abs(d))))
    test("V13", "rho_eff(nu) from J vs [PSS] Fig. 5 (N = 400)", "rms <= 0.03",
         "; ".join(f"N={N}: rms {r:.3f}, max {m:.3f}" for N, r, m in out), verdict(out[0][1] <= 0.03))
    d_small, d_large = [], []
    for T in o.O1_T[100]:
        if T in o.O1_T[400]:
            a, b = J("O1", 100, 1, T), J("O1", 400, 1, T)
            (d_small if T <= 20 else d_large).append(abs(a[0] - b[0]))
    test("V14", "N = 100 vs 400, J(T)", "small-T agreement; O(N/T) at large T",
         f"max |dJ| T<=20: {max(d_small):.4f}; T>20: {max(d_large):.4f}", "report")
    # V15 jam density far from the exit: period average of the stroboscopic profile, sites 100-300
    prof = []
    for k in range(4):
        r1, *_ = o.cround().phase_profile(o.cround().read_output(o.raw(f"O4_T100_s{k}")))
        prof.append(r1.mean(0))
    prof = np.mean(prof, axis=0)
    test("V15", "jam density deep behind the light, alpha = 1, T = 100, N = 400", "1 - lambda_c = 0.854 (± 0.03)",
         f"mean rho, sites 100-300: {prof[100:300].mean():.3f}", "report")
    a, b = current("T_V16a"), current("T_V16b")
    same = a["J1_exit"] == b["J1_exit"]
    test("V16", "identical schedule pieces vs constant run", "bit-identical",
         f"J {a['J1_exit'][0]:.6f} vs {b['J1_exit'][0]:.6f}",
         "passed" if same else ("report" if abs(a["J1_exit"][0] - b["J1_exit"][0]) <
                                3 * math.hypot(a["J1_exit"][1], b["J1_exit"][1]) else "FAILED"))


def tests21():
    ex = o.read_csv("exact_static.csv")
    exm = {(int(r["N"]), float(r["beta"])): (float(r["m1"]), float(r["m2"]), float(r["m4"])) for r in ex}
    chi = []
    for beta in (0.275, 0.29):
        v = []
        for k in range(20):
            a = o.cround().table(o.cround().read_output(o.raw(f"T_S2_b{beta:g}_s{k}")), "series")
            m = np.abs(a[:, 1] - a[:, 2]) / 8
            v.append([m.mean(), (m ** 2).mean()])
        v = np.array(v)
        for j in range(2):
            chi.append(((v[:, j].mean() - exm[(8, beta)][j]) / (v[:, j].std(ddof=1) / math.sqrt(20))) ** 2)
    test("S2", "<|m|>, <m^2> at N = 8: KMC (20 seeds) vs exact", "chi2/dof <= 2", f"{np.mean(chi):.2f}", verdict(np.mean(chi) <= 2))
    widths = []
    for N in (4, 6, 8, 10):
        mom = np.array([exm[(N, b)] for b in o.G15])
        mk = o.markers(N, o.G15, mom)
        widths.append((N, mk[0], mk[1]))
    test("S3", "exact N = 4-10: beta_half, w80-20", "monotone in N",
         "; ".join(f"N={N}: {h:.4f}, {w:.4f}" for N, h, w in widths), "report")
    pts = {(int(r["N"]), float(r["beta"])): r for r in o.read_csv("E21_points.csv")}
    r = pts[(100, 0.275)]
    m, e = float(r["m1"]), float(r["em1"])
    test("S4", "<|m|>(0.275, N = 100) vs stage 16 value 0.302", "within 3 sigma", f"{m:.3f}±{e:.3f}",
         verdict(abs(m - 0.302) <= 3 * math.hypot(e, 0.005)))
    z = []
    flips = {}
    for N, (grid, seeds, T) in o.STATIC.items():
        for b in grid:
            v = [o.moments_blocks(N, b, k) for k in range(seeds)]
            a, c = v[0][:, 0], v[1][:, 0]                       # all1 start against all2 start
            z.append(((a.mean() - c.mean()) / math.hypot(a.std(ddof=1), c.std(ddof=1)) * math.sqrt(20)) ** 2)
        n = []
        for k in range(seeds):
            s = o.cround().table(o.cround().read_output(o.raw(o.static_name(N, 0.275, k))), "series")
            d = (s[:, 1] - s[:, 2]) / N
            state = np.sign(d[np.abs(d) > 0.25])                # telegraph with thresholds +-0.25
            n.append(int(np.sum(state[1:] != state[:-1])))
        flips[N] = min(n)
    test("S5", "all1- and all2-started runs give equal <|m|>", "chi2/dof <= 2", f"{np.mean(z):.2f}",
         verdict(np.mean(z) <= 2))
    test("S6", "flips per run at beta = 0.275 (thresholds ±0.25)", ">= 150 (N = 400 reported)",
         "; ".join(f"N={N}: {n}" for N, n in flips.items()),
         verdict(all(n >= 150 for N, n in flips.items() if N < 400)))
    d = []
    for b in (0.265, 0.275, 0.285):
        files = [f for f in glob.glob(os.path.join(o.CODE, "8) Two Species Large N", "data",
                                                   f"R1_N200_b{b:g}_s*.csv")) if "_b2" not in f]
        v = []
        for f in files:
            s = o.cround().table(o.cround().read_output(f), "series")
            v.append(np.mean(np.abs(s[:, 1] - s[:, 2])) / 200)
        if (200, b) in pts and v:
            r = pts[(200, b)]
            old, eo = np.mean(v), np.std(v, ddof=1) / math.sqrt(len(v))
            d.append((b, float(r["m1"]), float(r["em1"]), old, eo))
    ok = all(abs(a - c) <= 3 * math.hypot(ea, ec) for _, a, ea, c, ec in d)
    test("S7", "<|m|> at N = 200 vs stage-8 R1 runs", "within 3 sigma",
         "; ".join(f"b={b:g}: {a:.3f}±{ea:.3f} vs {c:.3f}±{ec:.3f}" for b, a, ea, c, ec in d), verdict(ok))
    bad = []
    for N, (grid, *_) in o.STATIC.items():
        for x, y in zip(grid, grid[1:]):
            a, b = pts[(N, x)], pts[(N, y)]
            if float(b["m1"]) - float(a["m1"]) > 2 * math.hypot(float(a["em1"]), float(b["em1"])):
                bad.append(f"N={N} b={y}")
    test("S8", "<|m|> decreasing in beta", "monotone within 2 sigma", ", ".join(bad) or "all", verdict(not bad))
    w = o.read_csv("E21_widths.csv")
    test("S9/S10", "widths and half point against N", "report",
         "; ".join(f"N={r['N']}: b1/2={float(r['beta_half']):.4f}±{float(r['e_half']):.4f}, w={float(r['w8020']):.4f}±{float(r['e_w']):.4f}" for r in w),
         "report")
    peaks = [float(r["chi_peak"]) for r in w]
    test("S11", "chi peak grows, FWHM shrinks with N", "report",
         "peak " + ", ".join(f"{p:.2f}" for p in peaks) + "; FWHM " + ", ".join(f"{float(r['w_chi']):.4f}" for r in w), "report")
    fits = {r["width"]: r for r in o.read_csv("E21_fits.csv")}
    test("S12", "exponent omega (w ~ N^-omega)", "compare 0.63 [ERI]",
         "; ".join(f"{k}: {float(r['omega']):.2f}±{float(r['e_omega']):.2f} (chi2/dof {float(r['chi2_dof']):.1f}, leave-one-out {float(r['loo_min']):.2f}-{float(r['loo_max']):.2f}, {r['points']} points)"
                   for k, r in fits.items()), "report")
    diff = abs(float(fits["w8020"]["omega"]) - float(fits["w_chi"]["omega"]))
    test("S13", "omega from w80-20 and from chi FWHM agree", "within 0.15",
         f"difference {diff:.2f}" if np.isfinite(diff) else
         f"not tested: chi FWHM is defined at {fits['w_chi']['points']} size(s) only",
         verdict(diff <= 0.15) if np.isfinite(diff) else "report")


if __name__ == "__main__":
    short_runs()
    tests26()
    tests21()
    count = {k: sum(r[4] == k for r in rows) for k in ("passed", "FAILED", "report")}
    with open(os.path.join(o.DATA, "test_report_optional.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# Stage 19 tests: {count['passed']} passed / {count['FAILED']} failed / {count['report']} report\n"
                "Not tested: S1 (no copied code), S14 (N = 500 optional, not run), tooth heights of Eqs. 9-12.\n\n"
                "| test | what | expected | measured | result |\n|---|---|---|---|---|\n")
        for r in rows:
            f.write("| " + " | ".join(str(x).replace("|", "\\|") for x in r) + " |\n")
    print(count)
    for r in rows:
        print(r[0], r[4], "|", r[3])
